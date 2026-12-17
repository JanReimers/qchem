// File: Calculation/Imp/DeckResolve.C  deck::Resolve: the deck's structure becomes a Material (an inline cell, an inlined basis, Nelec and species)
// One job of qchem.Deck's implementation (D-DECK-SRP, lane A 2026-12-17; the jobs are listed in Internal/Deck.C).
module;
#include <cstdio>
#include <fcntl.h>
#include <unistd.h>
module qchem.Deck;
import qchem.Deck.Internal;   // the deck's shared implementation (D-DECK-SRP); its Imp units only
import std.compat;
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)

import qchem.BasisSet.Lattice.BasisSet;    // CellImages, GPWTolerances
import qchem.Hamiltonian.Factory;           // VxcFit, HubbardManifold
import qchem.SCFAccelerator.Factory;        // SCFAccelerators::Type
import qchem.SCFRecipe;                     // SCFRecipe, AdmitRecipe, FillRecipeKnobs, ResolveStageMixer: `scf.recipe` and the stage's mixer, refused at --check
import qchem.ChargeDensity.Seed;            // SeedStrategy
import qchem.LASolver;                      // qchem::Ortho
import qchem.LASolver.OverlapConditioning;  // ConditioningFloor (MakeBasisContractions' default floor)
import qchem.Types;
import qchem.Materials;
import qchem.SolidCalculation;
import qchem.Lattice_3D;
import qchem.BasisSet;
import qchem.BasisSet.Gaussian.Point.BasisFiles;   // BasisFileOfName / BasisFileChecksum: a basis is named by its file stem
import qchem.Reporting;
import qchem.Pseudopotential.Set;           // PseudopotentialSet -- the run's PP, which the basis file's provenance is checked against
import qchem.Outcome;
import qchem.BasisSet.Lattice.BasisSet;   // VetStageTrim, GPWParams
import qchem.BasisSet.Gaussian.Point.LMultipletTrim;
import qchem.RunPolicy;
import qchem.Policy;                        // policy::Report: the two-run split files its row
import qchem.PartitionPolicy;               // policy::PartitionForcesRefusal: the Vet pre-flight of a gradient / relax
import qchem.PeriodicTable;                 // the material's element symbols, for an inlined basis
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94Import;   // SubsetBasis: the elements a deck inlines
import qchem.XCRhoPolicy;                   // RefuseUnroutedGradient: Vet refuses a GGA as the setup will
import qchem.SetupDecisions;                // ResolveAcceleratorParams / SolidAcceleratorDefaults: the record's resolved accelerator chain
import qchem.SolidSetup;                    // SolidQuadratureMesh: the cell's XC mesh, defaulted as the setup does
import qchem.SCFState;                      // AddLMultiplets: the basis as a saved state identifies it
import qchem.Mesh.XCPolicy;                 // QuadratureMeshDefault
import qchem.XCRoutePolicy;                 // policy::RefuseRecipeUnderAuto (a recipe field under cellKind Auto is refused at resolve)
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.StructureData;   // KindOf
import qchem.MoleculeSetup;        // MoleculeSetup::Admit, MoleculeQuadratureMesh: a molecule deck's setup (P0c)
import qchem.MoleculeCalculation;  // MoleculeCalculation::Prepare
import qchem.AtomCalculation;      // AtomCalculation::Prepare, kAtomMeshDefault: an atom deck's (P0c)
import qchem.GeometryOptimizer;    // GeometryOptimizer, OptimizerOptions: the relax action

namespace qchem::deck
{

//=== The basis block: an inline basis as a file, a shipped file stays a path, the block as the setup's recipe ==========



//=== Resolve: the structure as a material ==========================================================================
static Materials::Material ResolveUnfiled(RunSpec& spec)
{
    if (!spec.inlineStructure.is_null() && !spec.structure.empty())
        throw std::runtime_error("deck: a structure NAME ("+spec.structure+") AND an inline structure -- state one, not both");
    Materials::Material m;
    if (!spec.inlineStructure.is_null())
    {
        try { m=Materials::Inline(spec.inlineStructure.dump(), spec.opts.pp.value_or(kSolidDefaultPP)); }
        catch (const std::runtime_error& e) { throw std::runtime_error("deck: structure (inline) -- "+std::string(e.what())); }
    }
    else
    {
        if (StructureData::KindOf(spec.structure)==StructureData::Kind::Molecule)      // KindOf THROWS, listing every known name, on a miss
            throw std::runtime_error("deck: structure '"+spec.structure+"' is a molecule (molecules.json): this door (deck::Build, the cell's "
                                     "prepare) builds a cell -- deck::Prepare, Run, Vet and View take a molecule or an atom");
        m=Materials::Get(spec.structure);
    }
    // A NON-SHIPPED BASIS FILE IS INLINED (user ruling 2026-11-10): the elements this material uses, the attribution in the preamble,
    // so the resolved deck -- the revision record -- runs anywhere without the per-user file.
    if (!spec.basis.file.empty() && !ShippedBasisFile(spec.basis.file))
    {
        std::ifstream in(spec.basis.file);
        if (!in) throw std::runtime_error("deck: basis.file '"+spec.basis.file+"' cannot be read");
        const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        std::vector<std::string> elements;
        m.cell->ForEachSite([&](int z, const rvec3_t&, bool){ elements.push_back(thePeriodicTable().GetSymbol(z)); });
        const auto sub=BasisSet::Gaussian::SubsetBasis(text, elements);
        if (!sub) throw std::runtime_error("deck: basis.file '"+spec.basis.file+"' -- "+sub.Error());
        std::istringstream ls(sub.Value());
        spec.basis.inlineBsd.clear();
        for (std::string l; std::getline(ls, l);) spec.basis.inlineBsd.push_back(l);
        spec.basis.file.clear();
    }
    if (spec.basis.autoTrim && !spec.basis.trim.empty())
        throw std::runtime_error("deck: basis.autoTrim and basis.trim are exclusive (an autoTrim computes the trim; a stated trim is the A/B for it)");
    if (spec.basis.autoTrim && spec.opts.orthoTol<=0.0)
        throw std::runtime_error("deck: basis.autoTrim needs an orthoTol > 0 to trim at -- at 0 it would drop nothing");
    // THE SPHERICAL VIEW ON A CARTESIAN-ONLY BLOCK (OpenWork, 2026-11-14): judged on the FILE the run reads -- the inlined text, a stated
    // basis.file, or the registered basis.data -- by what that file declares (`CARTESIAN-ONLY <elements>`), never by the label in
    // basis.data (which, beside a basis.file, is only a label: a spherical-safe file under the SR label used to be refused, and an SR
    // span under any other label passed).
    if (spec.basis.angular==BasisSet::Gaussian::Angular::Spherical)
    {
        std::set<std::string> cartesianOnly;
        std::string which;
        if (!spec.basis.inlineBsd.empty())
        {
            std::string text; for (const auto& l : spec.basis.inlineBsd) text+=l+"\n";
            std::istringstream is(text);
            cartesianOnly=BasisSet::Gaussian::CartesianOnlyElements(is);
            which="the inlined basis";
        }
        else
        {
            which=spec.basis.file.empty() ? BasisSet::Gaussian::BasisFileOfName(spec.basis.data) : spec.basis.file;
            cartesianOnly=BasisSet::Gaussian::CartesianOnlyElements(which);
        }
        std::set<std::string> hit;
        m.cell->ForEachSite([&](int z, const rvec3_t&, bool)
        {
            std::string sym=thePeriodicTable().GetSymbol(z); for (char& c : sym) c=(char)std::toupper((unsigned char)c);
            if (cartesianOnly.count(sym)) hit.insert(thePeriodicTable().GetSymbol(z));
        });
        if (!hit.empty())
        {
            std::string list; for (const auto& h : hit) list+=(list.empty() ? "" : ", ")+h;
            throw std::runtime_error("deck: basis.angular \"spherical\" with "+which+", whose "+list+" block is CARTESIAN-ONLY (its preamble says so): "
                                     "its s span lives in the Cartesian d contaminants, which the spherical view removes -- use a spherical-safe file "
                                     "(VALENCE_LOWQ_VA, VALENCE_LOWQ_SPH) or basis.angular \"cartesian\"");
        }
    }
    // THE MAGNETIC ORDERING IS STATED (OpenWork §3, 2026-10-26): the facade's own check, run here so a deck is refused BEFORE a revision is claimed.
    // Each refusal names its own deck key (OOD [G5] (d)) and has filed its policy row: it travels on as a filed DeckRefused (no Deck row too).
    try { RequireStatedMagneticOrdering(spec.opts, *m.cell); }
    catch (const policy::Refused& e) { throw DeckRefused("deck: "+std::string(e.what())); }
    try { RequireConsistentSiteCharges(spec.opts, *m.cell); }
    catch (const policy::Refused& e) { throw DeckRefused("deck: "+std::string(e.what())); }
    // AUTO PICKS THE KIND, NOT THE RECIPE (OpenWork §3, 2026-10-26): the mesh policy's own refusal, run here so --check catches it too.
    try { policy::RefuseRecipeUnderAuto(spec.opts.quadratureMesh.value_or(qcMesh::QuadratureMeshDefault())); }
    catch (const policy::Refused& e) { throw DeckRefused("deck: "+std::string(e.what())); }

    // PRE-FLIGHT of the postSCF list (each message names the action and what to change): the old probes found these out AFTER the SCF.
    {
        size_t i=0;
        bool displaced=false;
        for (const auto& a : spec.postSCF)
        {
            const std::string who="deck: postSCF."+std::to_string(i++)+" ("+PostName(a.kind)+"): ";
            if (a.kind==PostAction::Kind::CoulombAudit)   // a molecule's Hartree routes; a cell's J is the plane-wave Poisson solve, exact on its raster
                throw std::runtime_error(who+"a molecule's audit (its Hartree route against the four-centre J): a cell's J is the G-space Poisson "
                                         "solve on its raster, audited by gridAudit");
            if (a.kind==PostAction::Kind::GridAudit)   // the one action that is not about +U: it needs a raster, and a different one
            {
                if (spec.basis.family!=RunOptions::Solid::OrbitalBasis::GPW) throw std::runtime_error(who+"a plane-wave run has no raster to audit");
                if (!(a.referenceMargin>0.0)) throw std::runtime_error(who+"referenceMargin must be > 0 (the reference is FINER than the run)");
                continue;
            }
            if (a.kind==PostAction::Kind::MeshAudit) // the run's converged D on a reference Becke mesh: a Gaussian run with a positive mesh
            {
                if (spec.basis.family!=RunOptions::Solid::OrbitalBasis::GPW) throw std::runtime_error(who+"a plane-wave run samples XC on its FFT grid, not a Becke mesh");
                if (a.xcRefNRadial<=0 || a.xcRefAngularDegree<=0) throw std::runtime_error(who+"nRadial and angularDegree must be > 0");
                // displace runs in its own session, so this run's D stays on the deck's positions: after one, the audit would read as the displaced point's.
                if (displaced) throw std::runtime_error(who+"it audits the deck's own positions, not a displaced point -- list it before displace, or state the displaced structure in the deck");
                continue;
            }
            if (a.kind==PostAction::Kind::EggBox)      // a rigid translation of a free, U = 0 Gaussian run at a nonzero shift
            {
                if (spec.basis.family!=RunOptions::Solid::OrbitalBasis::GPW) throw std::runtime_error(who+"a plane-wave basis is translation-invariant by construction");
                if (spec.opts.imposeSymmetry) throw std::runtime_error(who+"an imposed group's SALC phases follow the origin -- gate the free twin (imposeSymmetry false)");
                if (!spec.opts.solid.hubbard.empty()) throw std::runtime_error(who+"the +U projectors would not follow the shift -- gate the U = 0 twin");
                if (norm(a.shift)==0.0) throw std::runtime_error(who+"a zero shift measures nothing");
                continue;
            }
            if (a.kind==PostAction::Kind::Relax)       // a geometry relaxation from the converged run (lane H items 2 and 4)
            {
                if (i!=spec.postSCF.size())
                    throw std::runtime_error(who+"it must be the LAST postSCF action: the converged run moves into the geometry session as its first point");
                if (!a.positions)
                    throw std::runtime_error(who+"positions false (a cell-only relax) needs a map over the strains alone, not built yet -- relax both (the default)");
                if (a.pressureGPa!=0.0)
                    throw std::runtime_error(who+"a nonzero target pressure is not implemented (the enthalpy's PV term) -- relax at pressure_GPa 0");
                if (a.maxSteps<1) throw std::runtime_error(who+"maxSteps must be >= 1");
                if (a.eps && !(*a.eps>0.0)) throw std::runtime_error(who+"eps must be > 0 (the optimizer's thresholds scale with it)");
                if (!a.eps && !(spec.opts.accuracy.eps>0.0))
                    throw std::runtime_error(who+"the deck's accuracy.eps is 0 (stated grids), so the optimizer has no thresholds -- state relax.eps");
                if (a.group==PostAction::RelaxGroup::None && spec.opts.imposeSymmetry)
                    throw std::runtime_error(who+"group none moves atoms off the imposed group -- relax a free run (imposeSymmetry false), or keep group detected");
                // The session's own refusal (SolidSession throws it), run here so the deck fails before its SCF.
                if (!spec.opts.imposeSymmetry && spec.basis.family==RunOptions::Solid::OrbitalBasis::GPW && spec.opts.solid.quadratureMeshSymmetric.value_or(false))   // unstated resolves plain here: no little-group response on a path
                    throw std::runtime_error(who+"a free Gaussian run's XC mesh follows the group detected at EACH geometry, so the surface jumps "
                                             "as the atoms move -- set solid.meshSymmetric false (the plain atom-centred mesh)");
            }
            if (a.kind==PostAction::Kind::Gradient || a.kind==PostAction::Kind::Relax)   // forces need a STATIONARY density
            {
                // policy PartitionForces (user ruling 2026-12-08): Laqua's kink refuses forces and stress -- the sessions' own refusal, here
                // so the deck fails before its SCF.
                if (spec.opts.quadratureMesh)
                    if (auto why=policy::PartitionForcesRefusal(*spec.opts.quadratureMesh)) throw std::runtime_error(who+*why);
                // Controller ruling 2026-12-01 (priority 1): an energy-only stage stays energy-only for an ENERGY run (user 2026-11-30), but a
                // gradient at an energy-converged D can be wrong in its leading order, so the final stage must certify stationarity.
                const SCFParams fin=spec.Stages().back().scf;   // a COPY: Stages() returns its vector by value, so a reference would dangle
                if (!fin.MinFD && !fin.MinΔρPerElectron)
                    throw std::runtime_error(who+"forces need a stationary density, and the final SCF stage gates neither [F,D] nor the density change "
                                             "-- To fix this, please state scf.minFD (or minDeltaRhoPerElectron)");
                // Known statically: these +U projectors have no derivative yet (Hubbard_U::MissingGradient names them at run time too).
                for (size_t k=0;k<spec.opts.solid.hubbard.size();++k)
                {
                    const auto& M=spec.opts.solid.hubbard[k];
                    if (M.orthoAtomic || M.projector==qchem::Hamiltonian::HubbardProjectorKind::SiteLMultiplets)
                        throw std::runtime_error(who+"solid.hubbard."+std::to_string(k)+" uses the "+(M.orthoAtomic ? "orthoAtomic" : "siteLMultiplets")
                                                 +" +U projector, which has no force or stress yet (OpenWork 3I) -- use the default pseudo-atomic projector");
                }
                continue;
            }
            if (a.kind==PostAction::Kind::Displace)    // geometry points through ONE SolidSession (its own setup, sized on max|dH_ij|)
            {
                if (a.points.empty()) throw std::runtime_error(who+"no points -- list {\"atoms\":[i,...], \"delta\":[x,y,z]} (bohr)");
                displaced=true;
                // The session's own refusal, run here so a deck fails before its SCF: a free mesh made invariant under the group detected at
                // EACH geometry switches along a path that breaks it (OpenWork, closed 2026-10-30).
                if (!spec.opts.imposeSymmetry && spec.basis.family==RunOptions::Solid::OrbitalBasis::GPW && spec.opts.solid.quadratureMeshSymmetric.value_or(false))   // unstated resolves plain here
                    throw std::runtime_error(who+"a free Gaussian run's XC mesh must be the plain one along a path -- set solid.meshSymmetric false");
                for (size_t k=0;k<a.points.size();++k)
                {
                    const auto& mv=a.points[k];
                    if (norm(mv.delta)==0.0) throw std::runtime_error(who+"points."+std::to_string(k)+": a zero delta is the reference itself");
                    for (size_t at : mv.atoms)
                        if (at>=m.cell->GetNumAtoms())
                            throw std::runtime_error(who+"points."+std::to_string(k)+": atom "+std::to_string(at)+" is past the structure's "
                                                     +std::to_string(m.cell->GetNumAtoms())+" atoms");
                }
                continue;
            }
            const bool needsU = true;   // every action works on the Hubbard manifolds (list them at U=0 to probe a run without +U)
            if (needsU && spec.opts.solid.hubbard.empty())
                throw std::runtime_error(who+"the run carries no Hubbard manifold -- list the channels in solid.hubbard (at U_eV=0 to probe without +U)");
            const bool lrLoop = a.kind==PostAction::Kind::HubbardLoop && a.estimator==SolidCalculation::HubbardLoop::Estimator::LinearResponse;
            const bool isResponse = a.kind==PostAction::Kind::IndependentResponse || a.kind==PostAction::Kind::HubbardLinearResponse || lrLoop;
            // NOT an error: whether an imposed group REDUCES the k-mesh depends on the group and the mesh (the NiO AFM-II 2x2x2 Shubnikov group maps 8 k-points onto 8
            // irreducible ones, and its chi0 ran).  A blanket refusal would reject decks the library accepts; the response itself THROWS at run time if the mesh was
            // really reduced (D5).  Vet() says so in a note.
            // A smeared (metal) response at q != 0 needs ONE Fermi level across the k-mesh (Reference::Gap refuses it at run time --
            // after the SCF; SrVO3 2026-10-05 ran two hours to find that out).  The FINAL stage's kT is the response's occupancy rule.
            if (isResponse && spec.Stages().back().scf.SmearingkT>0.0 && spec.opts.solid.perKFermiLevels)
            {
                const ivec3_t q = a.nq;
                if (q.x*q.y*q.z>1)
                    throw std::runtime_error(who+"a SMEARED final stage (kT "+std::to_string(spec.Stages().back().scf.SmearingkT)+" Ha) with per-k "
                                             "Fermi levels: a metal's response at q != 0 needs ONE Fermi level -- drop solid.perKFermiLevels");
            }
            // littleGroupK MEASURES the ground state's group on the reference's orbitals to 1e-6 (KAxisPlan §5 ruling 1): a reference
            // stopped at Δρ/N 1e-6 sits AT that tolerance and keeps a random subset of ops (TiO2 k221 2026-10-28: 4..16 of 16 at 1e-6;
            // 16 of 16, worst 9e-9, at 1e-9).  Not floored by ρ_lost/N: Δρ is a difference on ONE quadrature, the charge error cancels.
            if (a.kind==PostAction::Kind::HubbardLinearResponse && a.littleGroupK && LooserThan(spec.Stages().back().scf.MinΔρPerElectron, kResponseReferenceMinΔρ))
                throw std::runtime_error(who+"littleGroupK measures the reference's symmetry to 1e-6, so the final SCF stage must converge to "
                                         "scf.minDeltaRhoPerElectron <= 1e-9 (it is "+GateJson(spec.Stages().back().scf.MinΔρPerElectron).dump()+")");
            // (No complex demand: the setup decides the ansatz ONCE from k and q -- PlannedResponseQMeshes, below -- and a real
            //  ground state hands a response its state through the two-run split, user ruling 2026-11-18.)
            if (isResponse)             // the q points loop INSIDE the response, on the k-mesh's own differences
            {
                const ivec3_t& q=a.nq;
                if (q.x<1 || q.y<1 || q.z<1) throw std::runtime_error(who+"every nq division must be >= 1");
                if (spec.kmesh.x%q.x || spec.kmesh.y%q.y || spec.kmesh.z%q.z)
                    throw std::runtime_error(who+"the q-mesh "+QMeshJson(q).dump()+" is incommensurate with kmesh ["+std::to_string(spec.kmesh.x)+","
                                             +std::to_string(spec.kmesh.y)+","+std::to_string(spec.kmesh.z)+"] (each k division must be a multiple of nq's)");
            }
            if (a.kind==PostAction::Kind::HubbardFiniteDifference && a.alpha==0.0)
                throw std::runtime_error(who+"alpha_eV must be nonzero (the +-alpha step)");
            if (a.kind==PostAction::Kind::HubbardLoop && (a.maxOuter<1 || a.tolU_eV<=0.0))
                throw std::runtime_error(who+"needs maxOuter >= 1 and tolU_eV > 0");
            if ((a.kind==PostAction::Kind::HubbardLinearResponse || lrLoop) && (a.maxIter<1 || a.restart<1 || a.tol<=0.0))
                throw std::runtime_error(who+"needs maxIter >= 1, restart >= 1 and tol > 0");
            for (size_t j : a.perturb)
                if (j>=spec.opts.solid.hubbard.size())
                    throw std::runtime_error(who+"perturb index "+std::to_string(j)+" is past the "+std::to_string(spec.opts.solid.hubbard.size())+" manifolds in solid.hubbard");
        }
    }
    // The material NAMES its pseudopotential set; a deck that left `pp` at the facade default takes the material's.  `species` (the
    // per-element overrides) is filled with the resolved vocabulary so the record states every valence actually used.
    if (!spec.opts.pp) spec.opts.pp=m.pp;   // unstated: the material's set
    if (spec.opts.species.empty()) spec.opts.species=m.species;
    // The electron count of the species the RUN uses: a stated override (Na q9) changes it.  Until 2026-10-31 this read the
    // material's own species, so a deck stating Na q9 ran NaF with 8 electrons instead of 16 -- a cell charged +8, silently.
    if (spec.opts.Nelec==0)
    {
        Materials::Material used=m;
        for (auto& [el,q] : used.species)
            for (const auto& [el2,q2] : spec.opts.species) if (el2==el) q=q2;
        spec.opts.Nelec=used.Nelec()-spec.opts.charge;   // a STATED net charge (RunOptions::charge)
    }
    // THE SPIN BOOKKEEPING on the resolved count (the setup's own decision 2, run here so --check refuses an impossible request:
    // multiplicity 1 on an odd count once ran a silent doublet).
    try { (void)SpinChannelCounts(spec.opts, spec.opts.Nelec); }
    catch (const std::invalid_argument& e) { throw std::runtime_error("deck: multiplicity -- "+std::string(e.what()).substr(std::string("RunOptions: ").size())); }
    // THE STAGE'S MIXER (policy StageMixer, qchem.SCFRecipe ResolveStageMixer), run here so --check refuses what the run would: Pulay with
    // no pulayDepth, Kerker with no kerkerG0, a density history beside a STATED Fock extrapolator (DIIS, Ladder).  A deck run is periodic
    // (gSpace).  An Auto accelerator is judged as the cold- or carried-stage policy's choice (ChooseAccelerator: Null); on a RESTORED stage the
    // run may pick DIIS / Ladder (MakeAccelerator), and only the run can say so -- the one case --check leaves to it (the run refuses it there).
    // Each refusal has filed its policy row: it travels on as a filed DeckRefused naming the stage (no Deck row too).
    {
        const auto stages=spec.Stages();
        for (size_t i=0; i<stages.size(); ++i)
        {
            const std::string where = spec.schedule.empty() ? std::string("scf") : "schedule."+std::to_string(i)+".scf";
            // THE RECIPE'S ADMISSION (qchem.SCFRecipe): MagneticInsulator / Metal refuse kT = 0.  Then the mixer as the recipe fills it.
            try { AdmitRecipe(stages[i].recipe, stages[i].scf.SmearingkT, /*molecule*/false); }
            catch (const std::invalid_argument& e) { throw std::runtime_error("deck: "+where+".recipe -- "+e.what()); }
            const SCFStageKind kind = i==0 ? SCFStageKind::Cold : SCFStageKind::Carried;
            const SCFAccelerators::Type chosen=ChooseAccelerator(stages[i].recipe, kind, stages[i].accelerator, stages[i].scf.SmearingkT,
                                                                 int(spec.opts.solid.numBands)).type;
            try { (void)ResolveStageMixer(FillRecipeKnobs(stages[i].recipe, kind, stages[i].scf).params, /*gSpace*/true, chosen,
                                          AutoMixingRecipe(), "a periodic run, "+where); }
            catch (const policy::Refused& e) { throw DeckRefused("deck: "+where+".mixer -- "+e.what()); }
        }
    }
    return m;
}

//! The public reader: a deck refusal is filed (FilingDeckRefusals).
Materials::Material Resolve(RunSpec& spec) { return FilingDeckRefusals([&]{ return ResolveUnfiled(spec); }); }

} // namespace qchem::deck
