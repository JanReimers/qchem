// File: Calculation/Imp/SolidSetup.C  The periodic run setup: every decision made ONCE, before a geometry point is built.
module;
#include <cassert>
module qchem.SolidSetup;
import std.compat;
import qchem.Constants;   // Pi
import qchem.Hamiltonian.Factory;   // the builder half (PPFunctionalChecks on a PP set, ConsumesDensityGradient): the interface imports only Model

import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;   // ToleranceBinding (the recipe binds the run's pair-loop tolerances)
import qchem.BasisSet.Gaussian.Lattice.RasterLadder;   // ExponentAtCutoff, kResolutionEps: alpha_max from the basis's Resolution
import qchem.Pseudopotential.GTH_Potentials;   // GetGTH -> HGH local PP -> alpha_pp
import qchem.PeriodicTable;                    // thePeriodicTable().GetZ (element symbol -> Z)
import qchem.Mesh.XCPolicy;                    // QuadratureMeshSharpness, the recipes and the cost model the grid decision reads
import qchem.XCRoutePolicy;                    // policy::ResolveQuadratureMesh, the point-count selector (the grid decision)
import qchem.SetupDecisions;   // the structure-neutral decisions (spin channels, seed, Vxc admission), shared with MoleculeSetup
import qchem.BasisSet.Gaussian.Lattice.SphericalLatticeView;   // MakeSphericalLatticeView (GaussianBasisRecipe::angular)
import qchem.Policy;                           // policy::Refuse: each refusal files its row where it fires
import qchem.PartitionPolicy;                  // policy::RequirePartitionRadii: a size-adjusted partition needs every radius
import qchem.Reporting;                         // report::Scope: the vet-stage trim files under basisTrim
import qchem.XCRhoPolicy;                      // ReportSolidXCRho: the XC rho-axis decision
import qchem.KindDefaultsPolicy;               // ReportKindDefaults: each unstated option the solid fills, named
import qchem.DispersionPolicy;                 // ResolveSolidDispersion: the D3 model's parameters and refusals
import qchem.BasisCoverage;                    // RequireBasisCovers: a basis lacking an element is refused before the build
import qchem.PPBasisCorePolicy;                // ReportPPBasisCoreMismatch: a basis describing the core its PP removed (WARN)
import qchem.BasisTrimPolicy;                  // JudgeStatedTrim, JudgeAutoTrimCut: no trim empties an occupied channel
import qchem.BasisKindPolicy;                  // JudgeBasisKind: the KIND the basis file states, judged against the run
import qchem.Structure.MeshFactory;   // MakeMeshMaker (a GPW basis demands its cell's mesh maker, V-MESH-FACTORY §4.4); kMeshGeometryTol
import qchem.Lattice_3D.SymmetrySnap; // SnapToSpaceGroup: the symmetry snap policy
import qchem.Lattice_3D.Imposition;    // WhyNotSubgroupOf: a stated subgroup (policy ImposedGroup)
import qchem.Symmetry.Molecule.AbelianGroup;   // AbelianOpsInFrame, IsAbelianGroupName: a stated subgroup's ops

namespace qchem
{


//---------------------------------------------------------------------------------------------------
//  The run's SHARPNESS -- an above-SCFIterator decision input.
//
//  Both sources come off ABSTRACT capability faces via the sanctioned abstract->abstract cross-cast, so
//  nothing here touches a concrete basis or a concrete PP model:
//    alpha_max -- BasisSet::Gaussian::LatticeSum1E::MaxExponent(), documented there as "the GPW
//                 density-grid cutoff floor".
//    alpha_pp  -- BasisSet::SpeciesRadialField_Gaussian::AsGaussians(Z, Short), whose terms carry
//                 alpha = 1/(2 r_loc^2).  A model with no closed-Gaussian short part does not implement
//                 the face; that leaves alpha_pp at 0, which the selector reads as "not measurable" --
//                 NOT as "smooth".
//---------------------------------------------------------------------------------------------------
static qcMesh::QuadratureMeshSharpness GatherSharpness(const Lattice_3D& lat, const BasisSet::Real_BS& mol,
                                               const Pseudopotential::PseudopotentialSet& pp, bool invariantMesh)
{
    qcMesh::QuadratureMeshSharpness s;
    s.cellEdge = lat.GetUnitCell().GetMaximumCellEdge();
    s.nAtoms   = int(lat.GetUnitCell().GetNumAtoms());
    s.invariantMesh=invariantMesh;   // SolidSetup::InvariantQuadratureMesh, from the RESOLVED imposition (CP2K_COMPAT can veto it): the grid cost follows
    // The basis's own answer (V-BS-RASTER): the sharpest function exponent read off its density's resolution, as the ladder reads it --
    // no cast to a Gaussian face, and every block counted (it was the first block that answered).
    {
        const double eps=BasisSet::Gaussian::GpwRasterLadder::kResolutionEps;
        s.alphaMax = BasisSet::Gaussian::ExponentAtCutoff(mol.MakeResolution(eps).cutoff, eps);
    }
    for (const auto& [element, valence] : pp.Species(*lat.GetStructure()))   // the structure's elements, never the whole set
    {
        const int Z = int(thePeriodicTable().GetZ(element));
        const Pseudopotential::HGH_LocalPotential loc = Pseudopotential::GetGTH(element,pp.Functional(),valence).local;
        const auto* g = static_cast<const BasisSet::SpeciesRadialField_Gaussian*>(&loc);
        for (const auto& t : g->AsGaussians(Z, BasisSet::FieldRange::Short)) s.alphaPP = std::max(s.alphaPP, t.alpha);
    }
    return s;
}

//---------------------------------------------------------------------------------------------------
//  THE MAGNETIC ORDERING IS STATED (OpenWork §3 "The magnetic decoration is DERIVED FROM THE SEED", 2026-10-26).
//  The message names the sites, not a derived guess: the ordering is the caller's chemistry.
void RequireStatedMagneticOrdering(const RunOptions& o, const Structure& st)
{
    std::string sites;
    st.ForEachSite([&](int Z, const rvec3_t&, bool){ sites+=(sites.empty()?"":" ")+thePeriodicTable().GetSymbol(Z); });
    const size_t nAtoms=st.GetNumAtoms();
    if (!o.spins.empty())
    {
        if (o.spins.size()!=nAtoms)
            policy::RefuseAs("SiteSpins", "spins (siteSpins) has "+std::to_string(o.spins.size())
                                        +" entries for "+std::to_string(nAtoms)+" sites ("+sites+") -- To fix this, please state one of +1 / -1 / 0 per site");
        for (int s : o.spins)
            if (s<-1 || s>1) policy::RefuseAs("SiteSpins", "spins (siteSpins) entries are -1, 0 or +1, got "+std::to_string(s)+" -- To fix this, please state one of those per site");
        return;
    }
    // R2.5 (doc/SCFRobustnessPlan.md P2, 2026-10-30): an IMPOSED polarized run states it too, +U or not -- the imposition IS
    // the decoration (the Shubnikov group), and deriving it from the seed let SAD impose a ferrimagnet on MnO AFM-II.
    const bool polarized = ResolveSpinGroup(o.spin, o.multiplicity)==SpinGroup::Polarized;
    if (polarized && (!o.solid.hubbard.empty() || o.imposeSymmetry || o.subgroup) && !o.solid.greyImposition)
        policy::RefuseAs("StatedMagneticOrdering", "a polarized run with a Hubbard manifold (solid.hubbard) or imposeSymmetry and no stated magnetic ordering -- it is no longer derived"
                                    " from the seed (doc/OpenWork.md §3, R2.5) -- To fix this, please state spins, one of +1/-1/0 per site ("+sites+");"
                                    " all zeros for a non-magnetic cell");
}

// POLICY ImposedGroup on a SOLID (user ruling 2026-12-17, "(A) build both keys, for all kinds"): a STATED abelian subgroup, built in the
// Cartesian frame (z = (0,0,1), x = (1,0,0) unless stated), must be a subgroup of the cell's detected group -- every op's linear part a
// detected op's (the spin-preserving ones under a magnetic decoration) -- or the run is REFUSED, naming the op.  Its fractional W are what
// the imposition keeps.  Reports the imposed group, stated or detected.
static void ResolveStatedSubgroup(SolidSetup& s, const Lattice_3D& lat)
{
    const RunOptions& o=s.opts;
    if (!o.occupations.empty())   // policy StatedOccupations: a solid has no irrep blocks to hold a fill in yet (OpenWork §2, the Gamma-irrep row)
        policy::Refuse("StatedOccupations", "occupations stated per irrep on a cell",
                       "a cell's blocks are its k-points: they are not split into point-group irreps (OpenWork row \"solid symmetry-adapted blocks\"), "
                       "so there is no irrep to hold a fill in -- To fix this, please state a subgroup instead (\"subgroup\": \"D2h\" pins a degenerate "
                       "shell's axis: the Si atom-in-box triplet converged in 23 iterations) and/or starting moments (\"spins\"), and leave occupations unstated");
    if (!o.subgroup)
    {
        if (s.imposed) policy::Report("ImposedGroup", "impose the detected space group (its "+std::to_string(lat.GetSpaceGroup().DirectOps().size())+" ops)",
                                      policy::Verdict::Choose, "imposeSymmetry: the whole group the cell's geometry has (a stated subgroup would keep fewer)");
        return;
    }
    if (!s.imposed)
        policy::Refuse("ImposedGroup", "a stated subgroup "+o.subgroup->group+" on a run whose policy forbids symmetry imposition",
                       "the run policy (cp2kCompat) imposes no symmetry -- To fix this, please drop the subgroup, or the policy that forbids imposition");
    namespace SM=Symmetry::Molecule;
    if (!SM::IsAbelianGroupName(o.subgroup->group))
        policy::Refuse("ImposedGroup", "the stated subgroup "+o.subgroup->group+" on a cell",
                       "\""+o.subgroup->group+"\" is not one of the abelian groups C1, Ci, Cs, C2, C2h, C2v, D2, D2h (the groups whose irreps have blocks) "
                       "-- To fix this, please state an abelian subgroup (D2h, C2v, ...), with its axes z and x when the Cartesian frame is not the one meant");
    const rvec3_t z=o.subgroup->z.value_or(rvec3_t(0,0,1));
    // An unstated x: the first of the cell's axes and face diagonals perpendicular to z whose frame gives a lattice symmetry (the
    // checks below refuse a stated frame that does not).
    const SM::CharacterTable t0=SM::AbelianCharacterTable(o.subgroup->group);
    const Matrix3D<double> A0=lat.GetUnitCell().GetCellMatrix(), A0i=Invert(A0);
    auto latticeFrame=[&](const rvec3_t& xx)
    {
        for (const auto& op : SM::AbelianOpsInFrame(t0, z, xx))
        {
            const Matrix3D<double> w=A0i*op.W*A0;
            for (int a=1;a<=3;a++) for (int b=1;b<=3;b++) if (std::fabs(w(a,b)-std::round(w(a,b)))>1e-6) return false;
        }
        return true;
    };
    rvec3_t x=o.subgroup->x.value_or(rvec3_t(0,0,0));
    if (!o.subgroup->x)
    {
        for (const rvec3_t& c : {rvec3_t(1,0,0),rvec3_t(0,1,0),rvec3_t(0,0,1),rvec3_t(1,-1,0),rvec3_t(1,1,0),rvec3_t(0,1,-1),rvec3_t(0,1,1),
                                 rvec3_t(1,0,-1),rvec3_t(1,0,1)})
            if (std::fabs(z*c)<=1e-3*std::sqrt((z*z)*(c*c)) && latticeFrame(c)) { x=c; break; }
        if (x*x==0.0)   // none: the first perpendicular candidate, so the refusal below names the op that fails
            for (const rvec3_t& c : {rvec3_t(1,0,0),rvec3_t(0,1,0),rvec3_t(0,0,1)}) if (std::fabs(z*c)<=1e-3*std::sqrt((z*z)*(c*c))) { x=c; break; }
        if (x*x==0.0) x=Cross(z, std::fabs(z.x)<0.9*std::sqrt(z*z) ? rvec3_t(1,0,0) : rvec3_t(0,1,0));
    }
    if (std::fabs(z*x)>1e-3*std::sqrt((z*z)*(x*x)))
        policy::Refuse("ImposedGroup", "the stated subgroup "+o.subgroup->group+"'s axes", "its z and x are not perpendicular -- To fix this, please "
                       "state perpendicular axes (z the principal axis, x the secondary one)");
    const SM::CharacterTable t=SM::AbelianCharacterTable(o.subgroup->group);
    const std::string cellGroup="the cell's space group ("+std::to_string(lat.GetSpaceGroup().DirectOps().size())+" ops)";
    const Matrix3D<double> A=lat.GetUnitCell().GetCellMatrix(), Ai=Invert(A);
    std::vector<Matrix3D<double>> W;
    for (const auto& op : SM::AbelianOpsInFrame(t, z, x)) W.push_back(Ai*op.W*A);   // fractional: W_f = A^-1 R A
    for (size_t i=0;i<W.size();i++)
        for (int a=1;a<=3;a++) for (int b=1;b<=3;b++)
            if (std::fabs(W[i](a,b)-std::round(W[i](a,b)))>1e-6)
                policy::Refuse("ImposedGroup", "the stated subgroup "+o.subgroup->group+" on this cell",
                               "its operation "+t.opTags[i]+" does not map the lattice onto itself -- To fix this, please state a subgroup of "
                               +cellGroup+", with its axes z and x along the cell's symmetry axes");
    for (auto& w : W) for (int a=1;a<=3;a++) for (int b=1;b<=3;b++) w(a,b)=std::round(w(a,b));
    if (const std::string why=WhyNotSubgroupOf(lat, W, s.spins); !why.empty())
        policy::Refuse("ImposedGroup", "the stated subgroup "+o.subgroup->group+" is not a subgroup of "+cellGroup,
                       why+" -- To fix this, please state a subgroup of "+cellGroup+", with its axes z and x along the cell's symmetry axes");
    s.subgroupW=W;
    s.subgroupName=o.subgroup->group;
    std::string irreps; for (const auto& i : t.irreps) irreps+=(irreps.empty()?"":", ")+i;
    policy::Report("ImposedGroup", "impose the STATED subgroup "+o.subgroup->group+std::format(" (frame z=({:.4g},{:.4g},{:.4g}) x=({:.4g},{:.4g},{:.4g}))",
                   z.x,z.y,z.z,x.x,x.y,x.z)+", "+std::to_string(W.size())+" of "+cellGroup,
                   policy::Verdict::Choose, "a stated subgroup lets levels the whole group holds degenerate split (its irreps: "+irreps+")");
}

//  THE CHARGE ORDER IS STATED OR DERIVED (OpenWork §3 "Spinel charge order is CHOSEN by atom index", 2026-10-30).
void RequireConsistentSiteCharges(const RunOptions& o, const Structure& st)
{
    if (o.solid.siteCharges.empty()) return;
    std::string sites;
    st.ForEachSite([&](int Z, const rvec3_t&, bool){ sites+=(sites.empty()?"":" ")+thePeriodicTable().GetSymbol(Z); });
    if (o.solid.siteCharges.size()!=st.GetNumAtoms())
        policy::RefuseAs("SiteCharges", "solid.siteCharges has "+std::to_string(o.solid.siteCharges.size())
                                    +" entries for "+std::to_string(st.GetNumAtoms())+" sites ("+sites+") -- To fix this, please state one formal charge per site");
    int sum=0; for (int q : o.solid.siteCharges) sum+=q;
    if (sum!=0) policy::RefuseAs("SiteCharges", "solid.siteCharges sum to "+std::to_string(sum)+", not 0: formal charges conserve the"
                                            " cell's charge ("+sites+") -- To fix this, please state charges that sum to 0");
    if (o.seed!=ChargeDensity::SeedStrategy::IonicSAD && o.seed!=ChargeDensity::SeedStrategy::Default)   // Default: the Auto rule takes IonicSAD
        policy::RefuseAs("SiteCharges", "solid.siteCharges is stated but the seed is not IonicSAD: only the ionic seed reads a"
                                    " charge order, so nothing would consume it -- To fix this, please state seed IonicSAD, or drop solid.siteCharges");
}

//  THE SPIN BOOKKEEPING (decision 2).  0 = minimal spin (ζ = 0 for an even count, a doublet for an odd one); > 1 = 2S+1 as stated;
//  1 = the EXPLICIT two-channel singlet, nUp = nDown, which an odd count cannot hold.  Until 2026-11-01 1 mapped to nel%2 like 0, so
//  the parity check could never fire on it: bcc Li (1 e/cell) ran a fully spin-up doublet, 53 mHa off, and reported CONVERGED
//  (OpenWork §3).  Under spinsShareFermi the counts are only the split the occupations start from -- one Fermi level decides them --
//  so an odd count keeps the nel%2 split there.
//---------------------------------------------------------------------------------------------------
//  ROUTES THE CODE DOES NOT REALIZE YET, refused from the options alone -- so BEFORE the basis is built (priority 3: refuse
//  before spending).  The words are the deck's (xc.fit, basis.ecut), with the C++ field beside them.
static void RefuseUnrealizedRoutes(const RunOptions& o)
{
    // (A GGA's route -- the periodic point route of GGA stage 3 -- is decided by RouteSolidGradient, once the XC mesh is resolved.)
    const bool gga=Hamiltonian::IsDFT(*o.model) && Hamiltonian::ConsumesDensityGradient(Hamiltonian::ModelToXC(*o.model));
    if (*o.model!=Hamiltonian::Model::LDA && *o.model!=Hamiltonian::Model::PADE && !gga)
        policy::Refuse("SolidFunctional", "model "+Hamiltonian::Name(*o.model)+" on a periodic cell",
                       "a periodic run is Kohn-Sham DFT with a pseudopotential; its functionals are LDA (Dirac + VWN5), PADE and the GGAs "
                       "(PBE, PBEsol, BLYP) -- state one");
    // (xc.fit Auxiliary on a periodic cell was refused here until V-XC-ONE-TERM step 6 realized the periodic A1 fit, 2026-11-15.)
    if (o.solid.orbitalBasis==RunOptions::Solid::OrbitalBasis::PlaneWave && !(o.solid.planeWaveEcut>0.0))
        policy::Refuse("PlaneWaveEcut", "basis.family planeWave with no basis.ecut",
                       "a plane-wave basis is its cutoff -- To fix this, please state basis.ecut > 0 Ha");
}

// THE PERIODIC GGA ROUTE (declared in the interface): the density gradient sampled through the δ basis's gradient 3-centre overlap over its
// dense Φ tables; every other periodic route refuses with what to state instead.  An admitted GGA files a "choose" row.
// SELECTOR A, THE ENTRY (user ruling 2026-11-25, relayed: "I agree for 1. uniform first for LDA energy runs"; the rule, kept neutral to the
// structure and the functional: THE CHEAPEST ROUTE THAT CAN MEET EPS, the uniform route tried first where it is the cheap one).  Under an
// unstated xc.mesh the point-count selector (policy::ResolveQuadratureMesh) picks Becke for every system with sharp cores, but its count is not the
// run's cost: the uniform XC rides the raster the Hartree term builds anyway.  MEASURED (lane B, same decks, the uniform route against
// the Becke climb): on main fb77 MnO eps 1e-5 179 vs 992 s, eps 1e-6 394 vs 2605 s; on main 6002b2492 (lane A's routing) NaF Γ eps 1e-5
// 181 s NOT SETTLED vs 79 s, so the claim is per system and re-measured on the six-case table (doc: the selector-A design note) before
// it is relied on.  RE-MEASURED on main 8b37c715f (lane A's one-arm L0 demand, 4 threads): MnO 1e-5 165 vs 893 s and the O2 box pilot 65 vs
// 228 s favour uniform; NaF 1e-5 SETTLES on uniform but at 123 vs 46 s (1e-6: 975 vs 337 s); Si switches at round 1, cost neutral.  Every
// pair meets eps against its Becke-stated twin.  So "uniform first" is a FIXED RULE, not a cost prediction, and point counts do not rank the
// routes (NaF 3.1x the points and slower, MnO 5.9x and faster): the predictor is OpenWork §4 (controller 2026-11-28, land with the row).
// Where uniform CANNOT meet eps, the pilot sees it: the XC term stays over eps with no uniform knob left, and the pilot
// switches to the Becke mesh (SolidCalculation::CalibrateRasters, qchem.XCRoutePolicy, policy SolidXCRouteSwitched).  So:
//   - a pilot will measure the run (the rasters unresolved: eps > 0 and no stated calibration) -- without one there is no measurement and no
//     fallback, so the point-count selector stays;
//   - the functional's route admits uniform: a gradient functional's Auto is the Becke delta route (ggaChoseBecke).  The raster GGA exists
//     since lane S 2026-12-09 (a stated uniform mesh, or the CP2K veto, takes it), but a GGA's AUTO stays on Becke until the GGA selector is
//     measured (OpenWork §3B "XC route selector for GGA: unmeasured": uniform aliasing of |grad rho|^2 is expected to be worse);
//   - the Becke mesh is admitted (policy.beckeXC), so the fallback exists (under the CP2K veto the route is uniform anyway);
//   - the basis sharpness is known (the uniform cutoff is sized from it).
// A GEOMETRY run's factory still switches an unstated mesh to Becke afterwards (the XC must follow the atoms) and clears the fallback.
// POLICY QuadratureMeshInvariance (OpenWork row "GGA XC-mesh cost" item 4; lane S 2026-12-02, PARKED for the user's ruling on the default): a FREE
// run's unstated RunOptions::quadratureMeshSymmetric.  The invariant mesh gives symmetric NUMERICS (E and forces equivariant to roundoff), never fewer
// k blocks on an SCF (Li bcc PBE k222: 8 real blocks either way); its one consumer is a little-group response (KAxisPlan ruling 1), which
// measures the ops on the orbitals and finds none on a non-invariant mesh.  It costs 2.6-3.1x the plain mesh's points (MnBox Γ 9480 -> 24672,
// LiCoO₂ PBE+U k222 255k -> 788k).  So: INVARIANT when RunOptions::littleGroupResponse, else PLAIN.  A stated value wins; an imposed run's
// mesh is its group's, and a plane-wave run's XC is its FFT raster, so neither decides anything here (resolved false, no row).  Resolved in
// place, so every reader after Resolve sees a value.  Returns whether the policy decided (its row is filed once the recipe is known).
//! POLICY QECompat (user ruling 2026-12-22: "It is too easy to get far into the comparison campaign and suddenly realize all your data
//! points are not actually comparable, because of some setting you forgot about."; the inventory is doc/Records/QECompatInventory.md).
//! One row naming every route the umbrella resolved and every one a statement overruled, so a comparison row can show it ran at QE's
//! settings.  A route pw.x has and we cannot match yet is REFUSED by name here, never run differently in silence.
static void ReportQECompat(SolidSetup& s)
{
    report::json routes=report::json::object();
    for (const Deviation& d : s.policy.Deviations())
        if (d.qeValue)
            routes[d.knob]={{"value", d.value}, {"qe", *d.qeValue}, {"source", d.stated ? "stated (wins over qeCompat)" : "qeCompat"}};
    if (s.planeWave)
        policy::Refuse("QECompat", "qeCompat on basis.family planeWave",
                       "qeCompat cannot match pw.x's dense FFT grid (nr1, nr2, nr3: per axis, the smallest FFT-friendly grid holding the "
                       "ecutrho sphere) yet: the plane-wave route samples v_xc on its own isotropic grid, about twice QE's per axis "
                       "(OpenWork, the qeCompat rows) -- To fix this, please drop policy.qeCompat and compare at a converged XC grid");
    if (*s.opts.model==Hamiltonian::Model::LDA)   // pw.x's "LDA" ('sla+pz') is Perdew-Zunger 81: an unstated LDA correlation takes it
    {
        auto& c=s.opts.ldaCorrelation;
        const bool stated=c.has_value();
        if (!stated) c=Hamiltonian::LDACorrelation::PZ81;
        routes["xc.ldaCorrelation"]={{"value", Hamiltonian::Name(*c)}, {"qe", "PZ81"},
                                     {"source", stated ? "stated (wins over qeCompat; state QE's input_dft to match it)" : "qeCompat"}};
    }
    policy::Report("QECompat", "every unstated route with a pw.x setting takes QE's value", policy::Verdict::Choose,
                   "policy.qeCompat: beckeXC off (pw.x integrates V_xc on its dense uniform FFT grid), an LDA's correlation PZ81 "
                   "(pw.x's 'sla+pz'), hubbardEigen on (QE's "
                   "rotationally invariant Dudarev form), imposeSymmetry as the caller states (pw.x uses symmetry); the CP2K-only "
                   "exact-math accelerations keep the qchem default (no pw.x setting); a stated route wins",
                   std::nullopt, {{"routes", routes}});
}

static bool ResolveQuadratureMeshInvariance(SolidSetup& s)
{
    auto& sym=s.opts.solid.quadratureMeshSymmetric;
    if (sym) return false;
    const bool decides = !s.imposed && !s.planeWave;
    sym = decides && s.opts.solid.littleGroupResponse;
    return decides;
}
static void ReportQuadratureMeshInvariance(const SolidSetup& s, qcMesh::QuadratureMeshSharpness sharp)
{
    const bool inv=s.opts.solid.quadratureMeshSymmetric.value();
    const std::string decided = inv ? "the INVARIANT XC mesh (built under the detected space group, the density not averaged)"
                                    : "the PLAIN atom-centred XC mesh";
    const std::string reason  = inv
        ? "a planned response solves on its little group (littleGroupK), which measures the ops on the orbitals: only an invariant mesh lets them pass"
        : "no consumer of the invariance (no little-group response): a free SCF keeps every k block on either mesh, and the invariant one "
          "costs 2.6-3.1x the points (measured); state solid.meshSymmetric true for symmetric numerics";
    report::json detail={{"consumer", s.opts.solid.littleGroupResponse ? "littleGroupK response" : "none"}};
    if (s.quadratureMesh.cellKind==qcMesh::UnitCellKind::Becke && sharp.nAtoms>0)
    {   // the point model's two arms on the resolved recipe (BeckeMeshCost: a 2x model; measured 2.6-3.1x)
        sharp.invariantMesh=false; detail["pointsPlainModel"]    =qcMesh::BeckeMeshCost(s.quadratureMesh, sharp);
        sharp.invariantMesh=true;  detail["pointsInvariantModel"]=qcMesh::BeckeMeshCost(s.quadratureMesh, sharp);
    }
    policy::Report("QuadratureMeshInvariance", decided, policy::Verdict::Choose, reason, std::nullopt, detail);
}

static void ResolveXCRoute(SolidSetup& s, const qcMesh::MeshParams& asked, const qcMesh::QuadratureMeshSharpness& sharp, bool beckeKindOnly, bool homeCellOnly)
{
    using qcMesh::UnitCellKind;
    if (beckeKindOnly)
    {
        const std::string entry="(nR="+std::to_string(s.quadratureMesh.nRadial)+", L="+std::to_string(s.quadratureMesh.angularDegree)+")";
        const std::string decided="the Becke XC route (stated); its mesh sized by eps from "+entry;
        const std::string reason = !s.rastersResolved
            ? "mesh states cellKind Becke and no recipe field: the raster pilot climbs the mesh from its entry until both axes meet eps, as it climbs an unstated one"
            : "mesh states cellKind Becke and no recipe field, and no pilot measures this run (accuracy 0, or a stated calibration): the entry recipe is the mesh";
        policy::Report("SolidXCRoute", decided, policy::Verdict::Choose, reason);
        return;
    }
    const bool decidedElsewhere = asked.cellKind!=UnitCellKind::Auto || s.ggaChoseBecke || s.planeWave;   // stated, a GGA's Becke, or PW's FFT raster
    if (decidedElsewhere) return;
    const bool pilotWillMeasure = !s.rastersResolved;
    const bool beckeIsAFallback = s.policy.BeckeXC();
    // A HOME-CELL-ONLY basis (solid.images HomeCellOnly, the finite-molecule mode) keeps the Becke route: the uniform XC raster is periodic
    // and does not honour that model.  MEASURED 2026-11-28 (lane B, selector A's landing sweep, GPW_SiBox.Γ_Imp_Smear_eqFinite's deck,
    // ~/Code/qchem6-runs/anchors/selA/sibox): each route converged on its own grid, uniform -3.7817315 Ha (eps 1e-5 and 1e-7 agree to
    // 0.9 uHa), Becke -3.7818825 ((120, L29) and (150, L59) agree to 0.3 uHa): 151 uHa apart, the finite molecule's -3.781860 beside Becke;
    // with Periodic images the two routes agree to 0.4 uHa.  A STATED uniform mesh is honoured (OpenWork §3 row on the raster's images).
    if (homeCellOnly && beckeIsAFallback)
    {
        if (s.quadratureMesh.cellKind!=UnitCellKind::Becke) s.quadratureMesh=qcMesh::BeckeXCParams(s.quadratureMesh.partition);
        const std::string decided="the Becke XC route";
        const std::string reason ="mesh is unstated and the orbital basis is home-cell-only (solid.images HomeCellOnly): the uniform XC raster "
                                  "is periodic and does not honour that model (the Si atom in a box: 151 uHa from Becke, which the finite molecule "
                                  "confirms; with Periodic images the routes agree to 0.4 uHa, 2026-11-28)";
        policy::Report("SolidXCRoute", decided, policy::Verdict::Choose, reason);
        return;
    }
    const long nUniform=sharp.Known() ? qcMesh::UniformMeshCost(sharp) : 0, nBecke=sharp.Known() ? qcMesh::BeckeMeshCost(qcMesh::BeckeXCParams(), sharp) : 0;
    const std::string counts="uniform "+std::to_string(nUniform)+" vs Becke "+std::to_string(nBecke)+" points";
    if (pilotWillMeasure && beckeIsAFallback && sharp.Known())
    {
        if (s.quadratureMesh.cellKind!=UnitCellKind::Uniform)
        {
            qcMesh::MeshParams u=asked;   // as the selector's own uniform branch sizes it
            u.cellKind=UnitCellKind::Uniform;
            u.eCut    =qcMesh::RequiredUniformCutoff(sharp);
            s.quadratureMesh=u;
        }
        s.xcUniformFirst=true;
        const bool planeWaveFit = s.opts.vxcFit==Hamiltonian::VxcFit::Auto || s.opts.vxcFit==Hamiltonian::VxcFit::PlaneWave;
        const std::string decided=policy::UniformXCRouteName(planeWaveFit, s.quadratureMesh.eCut)+", measured by the raster pilot";
        const std::string reason ="mesh is unstated and a pilot will measure this energy run: the uniform route is tried first, a FIXED rule "
                                  "and not yet a cost prediction (the XC rides the Hartree raster: measured faster on MnO 165 vs 893 s and the "
                                  "O2 box 65 vs 228 s, slower on NaF 123 vs 46 s, eps 1e-5, 2026-11-28; the point counts do not rank the routes: "
                                  +counts+"); if its XC term stays over eps with no uniform knob left, the pilot switches to the Becke mesh";
        policy::Report("SolidXCRoute", decided, policy::Verdict::Choose, reason);
        return;
    }
    const std::string kind = s.quadratureMesh.cellKind==UnitCellKind::Becke ? "Becke" : "uniform";
    policy::Report("SolidXCRoute", "the "+kind+" XC route", policy::Verdict::Choose,
                   std::string("mesh is unstated and ")+(!beckeIsAFallback ? "the Becke mesh is vetoed (policy.beckeXC)"
                                                          : !pilotWillMeasure ? "no pilot measures this run (accuracy 0, or a stated calibration)"
                                                          :                     "the basis sharpness is unknown")
                   +": the point-count selector picks ("+counts+", uniform must win by "+std::to_string(policy::kUniformMargin)+"x)");
}

void ResolveInvariantAngularRule(SolidSetup& s)
{
    qcMesh::MeshParams& m=s.quadratureMesh;
    if (s.planeWave || m.cellKind!=qcMesh::UnitCellKind::Becke || !s.InvariantQuadratureMesh()) return;
    const bool degreeUnset = m.angularDegree<=0;
    if (degreeUnset) m.angularDegree=qcMesh::BeckeXCParams().angularDegree;   // the calibrated Becke degree (qcMesh XCPolicy)
    const std::string scheme = m.angular==qcMesh::AngularKind::Lebedev ? "Lebedev" : m.angular==qcMesh::AngularKind::GaussLegendre ? "GaussLegendre" : "radial-only";
    const std::string L=std::to_string(m.angularDegree);
    // A STATED recipe's scheme is the user's, so not honouring it is a warning; the calibrated recipe's scheme was the code's own pick.
    const bool recipeStated = s.opts.quadratureMesh && s.opts.quadratureMesh->cellKind!=qcMesh::UnitCellKind::Auto && !s.opts.quadratureMeshKindOnly;
    const std::string because = s.imposed ? "imposed symmetry (the density is averaged over the ops' orbits)"
                                          : "symmetric numerics on a FREE run (solid.meshSymmetric; the density is not averaged)";
    const std::string decided="the site-adapted invariant angular rule of degree "+L+", in place of the recipe's "+scheme+" rule";
    const std::string reason = because+": each site's angular set must be invariant under the site's own group, which a "+scheme+" rule is "
        "not in general, so the invariant rule of the same degree stands in (a pilot that climbs this mesh climbs that degree)"
        +(degreeUnset ? "; the recipe's degree was unset, so it is the calibrated Becke degree "+L : std::string());
    report::json detail={{"replaced", scheme}, {"degree", m.angularDegree}, {"because", s.imposed ? "imposed symmetry" : "symmetric numerics"},
                         {"recipeStated", recipeStated}, {"degreeWasUnset", degreeUnset}};
    policy::Report("InvariantAngularRule", decided, recipeStated ? policy::Verdict::Warn : policy::Verdict::Choose, reason, std::nullopt, detail);
}

void ResolveRasterRouting(SolidSetup& s, Hamiltonian::VxcFit asked)
{
    using Hamiltonian::VxcFit; using BasisSet::PlaneWave::RasterFields;
    const bool becke=s.quadratureMesh.cellKind==qcMesh::UnitCellKind::Becke;
    const VxcFit fit= asked==VxcFit::Auto ? (becke ? VxcFit::Delta : VxcFit::PlaneWave) : asked;   // as the Hamiltonian resolves it (Ham_PW_DFT)
    const bool hartreeOnly = becke && fit==VxcFit::Delta;
    if (hartreeOnly)
        policy::Report("RasterRouting", "the GPW raster serves V_H only: every pair routes on its own bound, SpectralReach(p, L, eps)",
                       policy::Verdict::Choose, "V_xc is sampled on the Becke points through the delta fit, so no field on the raster "
                       "is sharper than the pair itself (V_H(G) ~ rho(G)/G^2)");
    else
        policy::Report("RasterRouting", "the GPW raster serves V_H + V_xc: the V_xc core floor seats every pair on the reference grid or finer",
                       policy::Verdict::Choose, "V_xc ~ rho^{1/3} is gathered through the raster, and its core sharpness ~ (2/3) alpha_max "
                       "outruns a diffuse pair's own bandwidth");
    s.rasterFields  = hartreeOnly ? RasterFields::HartreeOnly : RasterFields::HartreeXC;
    s.xcFitOnRaster = fit==VxcFit::PlaneWave;
}

void RouteSolidGradient(const RunOptions& o, const qcMesh::MeshParams& quadratureMesh, bool imposed, bool choseBecke)
{
    using Hamiltonian::VxcFit; using M=SCFParams::Mixing;
    if (!Hamiltonian::IsDFT(*o.model) || !Hamiltonian::ConsumesDensityGradient(Hamiltonian::ModelToXC(*o.model))) return;
    const std::string what=Hamiltonian::Describe(Hamiltonian::ModelToXC(*o.model))+" on a periodic cell";
    auto refuse=[&](const std::string& with, const std::string& why){policy::Refuse("GGARoute", what+" "+with, why);};
    if (o.solid.orbitalBasis==RunOptions::Solid::OrbitalBasis::PlaneWave)
        refuse("with plane-wave orbitals", "a GGA reads the density gradient, and the plane-wave route does not sample it yet (GGA stage 4) "
               "-- state the Gaussian (GPW) orbital basis");
    if (quadratureMesh.cellKind!=qcMesh::UnitCellKind::Becke)
    {   // THE RASTER GGA (lane S 2026-12-09; OpenWork §3B): grad rho spectrally on the GPW raster, v - div w gathered back as one scalar field.
        const VxcFit rasterFit= o.vxcFit==VxcFit::Auto ? VxcFit::PlaneWave : o.vxcFit;   // as Ham_PW_DFT resolves it off a Becke mesh
        if (rasterFit!=VxcFit::PlaneWave)
            refuse("on a uniform XC mesh with a non-raster Vxc fit", "a GGA on the uniform mesh samples the density gradient on the raster itself "
                   "(the plane-wave Vxc fit, the default there) -- leave the Vxc fit unstated, or state the Becke XC mesh for the delta route");
        if (imposed)
            refuse("imposed on the uniform XC raster", "the raster route does not star-average rho or grad rho (it answers no group residual), "
                   "so an imposed GGA there would feed XC an unprojected density (OpenWork §3B) -- state the Becke XC mesh for an imposed GGA");
        if (!o.solid.responseQMeshes.empty())
            refuse("with linear response on the uniform XC raster", "the GGA response kernel on the raster is not built (OpenWork §3B) -- state "
                   "the Becke XC mesh for GGA linear response");
        policy::Report("GGARoute", what+": the uniform XC raster samples grad rho spectrally"
                       +std::string(choseBecke ? " (the GGA's Becke choice was vetoed by policy.beckeXC)" : ""), policy::Verdict::Choose,
            "grad rho is FFT^-1[iG rho(G)] of the collocated rho on the raster and v_xc - div w is gathered back as ONE scalar field (CP2K's "
            "xc_vxc_pw_create, XC_DERIV PW): the spectral gradient and divergence are exact adjoints on the raster (Nyquist bins zeroed), so "
            "H = dE/dD there; the force is the LDA pullback at v_xc - div w, the stress adds the strained spectral operator's term (lane S step R3)");
        return;
    }
    const VxcFit fit= o.vxcFit==VxcFit::Auto ? VxcFit::Delta : o.vxcFit;
    if (fit!=VxcFit::Delta)
        refuse("with a non-delta Vxc fit", "only the delta Vxc fit samples the density gradient on a Becke mesh (GGA stage 3) -- state the delta "
               "fit (the default)");
    if (o.scf.Mixer==M::Kerker || o.scf.KerkerG0>0.0)
        refuse("with Kerker mixing", "a Kerker-mixed density reaches XC as rho_mix + a cusp-deficit G-series, whose gradient no field gives "
               "yet -- state Pulay on D (the default: mixer Auto, KerkerG0 0)");
    // ONE row names the route taken.  Imposed (lane S 2026-12-02): the fold rotates grad rho; forces, response and the raster/PW routes stay
    // refused by name (MeshDerivativeGap, the response setup, the checks above).
    const std::string route= imposed ? "the imposed Becke delta point route (grad rho star-averaged as a vector)"
                                     : "the free Becke delta point route";
    const std::string fold= !imposed ? "" :
        "; the fold averages grad rho with rho over each orbit: each member's gradient rotated back by its op, the representative's projected "
        "onto its stabiliser's invariant subspace (a Shubnikov flip signs grad m); the {v, w} gather needs no projection (Q is self-adjoint on "
        "the invariant mesh), and the run reports how far w sits from it as health";
    if (choseBecke)
        policy::Report("GGARoute", what+": chose "+route+" (the XC mesh was not stated)", policy::Verdict::Choose,
            "a GGA needs grad rho at the XC points; with the mesh unstated the run takes the Becke delta route (sized from eps by the pilot): "
            "grad rho through the delta basis's gradient 3-centre overlap, H = dE/dD by the {v, w} gather (the uniform raster route is the "
            "stated alternative)"+fold);
    else
        policy::Report("GGARoute", what+": "+route+" samples grad rho (GGA stage 3)", policy::Verdict::Choose,
            "grad rho through the delta basis's gradient 3-centre overlap over its dense Phi tables, H = dE/dD by the {v, w} gather"+fold);
}

std::pair<int,int> SpinChannelCounts(const RunOptions& o, int nel)
{
    const SpinChannels c=ResolveSpinChannels(o.multiplicity, nel, o.solid.spinsShareFermi, "RunOptions");   // THE rule, every structure
    return {c.nUp, c.nDown};
}

//---------------------------------------------------------------------------------------------------
//  THE RESOLVE PHASE.  What used to be the decision half of SolidCalculation::BuildBasis, in the order it decided them; the
//  build half (the Bloch basis, its report, the electron configuration) is SolidCalculation::BuildPoint.
namespace
{
//! THE SNAP's WARNING THRESHOLD (bohr; user ruling 2026-11-30 via the controller, "WARN above ~1e-6 bohr"): a snap that moves an atom or a
//! lattice vector further than this changes the model the user stated (a deck typed to 6 digits moves by ~1e-6 a.u.), so it is said
//! out loud.  Below it the snap only completes what the deck's digits could not state (a √3 ratio to 8 digits moves by ~1e-8).
inline constexpr double kSnapWarnMove = 1e-6;

//! The cell's lengths (bohr) and angles (degrees), for the snap's report.
qchem::report::json CellParameters(const UnitCell& c)
{
    const Matrix3D<double>& A=c.GetCellMatrix();
    auto col=[&](size_t j){ return A.GetCol(j); };
    auto deg=[](const rvec3_t& u, const rvec3_t& v){ return std::acos(u*v/(norm(u)*norm(v)))*180.0/Pi; };
    // The units travel with the values (Reporting split R4): the leaf's field table labelled any "alpha" an exponent in a.u., so the
    // angle alpha printed "a.u." and beta, gamma none.
    return qchem::report::WithUnits({{"a",norm(col(1))},{"b",norm(col(2))},{"c",norm(col(3))},
                                     {"alpha",deg(col(2),col(3))},{"beta",deg(col(1),col(3))},{"gamma",deg(col(1),col(2))}},
                                    {{"a",{"bohr",6}},{"b",{"bohr",6}},{"c",{"bohr",6}},{"alpha",{"deg",6}},{"beta",{"deg",6}},{"gamma",{"deg",6}}});
}

//! \brief THE SYMMETRY SNAP POLICY (user ruling 2026-11-30: "I agree I think we should snap.  99% of time this works towards priority 1
//! not against it. Especially for root(x) lattice constant relations."; "(I think we can set and override in the in GUI app if the user
//! does not like the result)").  The cell is moved onto the exact geometry of the space group it carries within \c symmetryTol
//! (\c SnapToSpaceGroup) before anything is built, so every consumer of the group -- the site-adapted mesh, the imposition's star
//! average, the k fold, the +U site groups -- sees it exact.  The lattice comes back carrying \c symmetryTol as its own tolerance.
//!
//! Reported under policy: the group's order, the largest atom move and lattice-vector change, and the cell before and after; a move
//! above \c kSnapWarnMove WARNS.  A cell that moved is printed at full precision (an oracle deck copies it).
//!
//! NOT SNAPPED (\c snapToSymmetry false, or \a basisBuilt: a caller-built basis is centred on the stated atoms, so they cannot move): a
//! cell exactly symmetric anyway (within \c kMeshGeometryTol) runs as usual.  Otherwise an IMPOSED run is refused naming the measured
//! error (it would enforce a group the cell does not carry), and a FREE run's XC mesh is the plain one (\a opts.solid.quadratureMeshSymmetric is
//! cleared: no exact invariant rule exists for inexact ops, so the symmetric numerics would fail to build).
Lattice_3D SnappedToSymmetry(const Lattice_3D& lat0, RunOptions& opts, bool basisBuilt)
{
    const double tol=opts.symmetryTol;
    const UnitCell& stated=lat0.GetUnitCell();
    const SymmetrySnap snap=SnapToSpaceGroup(stated, tol);
    const double moved=std::max(snap.maxAtomMove, snap.maxCellMove);
    const bool exact = moved<=kMeshGeometryTol;
    std::ostringstream measured;
    measured<<std::setprecision(3)<<"the group of order "<<snap.order<<" at symmetryTol "<<tol<<" bohr; snapping onto it moves an atom by "
            <<snap.maxAtomMove<<" bohr and a lattice vector by "<<snap.maxCellMove<<" bohr";
    const qchem::report::json detail={{"order",snap.order},{"symmetryTol",tol},{"maxAtomMove",snap.maxAtomMove},
                                      {"maxLatticeVectorMove",snap.maxCellMove},{"cellStated",CellParameters(stated)},
                                      {"cellSnapped",CellParameters(snap.cell)}};
    if (opts.snapToSymmetry && !basisBuilt)
    {
        if (!exact)
        {
            // The snapped cell at full precision, as a deck states it (vectors_bohr: one lattice vector per row; fractional atoms).
            const Matrix3D<double>& A=snap.cell.GetCellMatrix();
            std::cout<<std::setprecision(17)<<"[symmetry snap] the snapped cell, vectors_bohr (one lattice vector per row):"<<std::endl;
            for (size_t j=1;j<=3;j++) std::cout<<"[symmetry snap]   ["<<A(1,j)<<", "<<A(2,j)<<", "<<A(3,j)<<"]"<<std::endl;
            const Structure& st=snap.cell;
            for (const Site& s : st.Sites())
            {
                const rvec3_t f=snap.cell.ToFractional(s.R);
                std::cout<<"[symmetry snap]   Z "<<s.Z<<" at fractional ("<<f.x<<", "<<f.y<<", "<<f.z<<")"<<std::endl;
            }
            std::cout<<std::setprecision(6);
        }
        if (moved>kSnapWarnMove)
        {
            const std::string decided="snapped onto the detected group: the structure moved by more than "+std::to_string(kSnapWarnMove)+" bohr";
            const std::string reason=measured.str()+" -- this changes the model the deck states; tighten symmetryTol to keep the lower group, "
                                     "or state snapToSymmetry false";
            policy::Report("SymmetrySnap", decided, policy::Verdict::Warn, reason, std::nullopt, detail);
        }
        else
            policy::Report("SymmetrySnap", "snapped onto the detected group", policy::Verdict::Choose,
                           measured.str()+" (every consumer of the group needs it exact)", std::nullopt, detail);
        return Lattice_3D(snap.cell, lat0.GetLimits(), tol);
    }
    const Lattice_3D lat(stated, lat0.GetLimits(), tol);
    const std::string why = basisBuilt ? "the caller built the basis over the stated atoms" : "snapToSymmetry is false";
    if (exact)
    {
        policy::Report("SymmetrySnap", "not snapped: the cell is exactly symmetric", policy::Verdict::Choose, why+"; "+measured.str(), std::nullopt, detail);
        return lat;
    }
    if (opts.imposeSymmetry)
        policy::Refuse("SymmetrySnap", "imposeSymmetry on a cell that is not exactly symmetric",
                       why+", and "+measured.str()+": imposing would enforce a group the cell carries only to that.  Snap it (snapToSymmetry "
                       "true), state it symmetric to full precision, or run without imposeSymmetry");
    if (opts.solid.quadratureMeshSymmetric.value_or(true))   // stated true, or unstated (which QuadratureMeshInvariance could resolve invariant)
    {
        opts.solid.quadratureMeshSymmetric=false;
        policy::Report("SymmetrySnap", "not snapped: the FREE run's XC mesh is the plain one", policy::Verdict::Choose,
                       why+", and "+measured.str()+": no exact invariant mesh exists for ops the cell carries only that far", std::nullopt, detail);
    }
    else
        policy::Report("SymmetrySnap", "not snapped", policy::Verdict::Choose, why+"; "+measured.str(), std::nullopt, detail);
    return lat;
}

//! THE STRAIN-ALLOWANCE POLICY (the cell half's frozen rule): the reference lattice with its sizing box set to (1+s) A_ref, reported
//! under policy.  s = 0 returns the lattice untouched (every size decided on the cell itself, bit for bit as before).
Lattice_3D SizedForStrain(const Lattice_3D& lat, const RunOptions& opts)
{
    const double s=opts.solid.cellStrainAllowance;
    if (!(s>=0.0)) policy::RefuseAs("CellStrainAllowance", "solid.cellStrainAllowance must be >= 0 (a linear fraction, 0.03 = 3%) -- To fix this, please state 0 or more");
    if (s==0.0) return lat;
    if (s>0.25) policy::RefuseAs("CellStrainAllowance", "solid.cellStrainAllowance "+std::to_string(s)+" > 0.25: the sets sized for a cell that "
                                            "much larger cost (1+s)^3 in every grid -- To fix this, please relax in stages, re-resolving the setup at the new cell");
    UnitCell cell=lat.GetUnitCell();
    cell.SetSizingCell((1.0+s)*cell.GetCellMatrix());
    std::ostringstream why;
    why<<"every G set, raster and mesh count is decided on the reference cell grown by "<<100.0*s<<"% and held as the cell strains (the frozen "
         "rule; CP2K's CELL_REF): E(cell) stays smooth for any cell whose largest principal stretch is <= "<<1.0+s<<", and the reference point "
         "runs on sets ~"<<std::setprecision(3)<<std::pow(1.0+s, 3.0)<<"x the fixed-cell size";
    policy::Report("SolidSetup.CellStrainAllowance", "sizing box (1+"+std::to_string(s)+") A_ref", policy::Verdict::Choose, why.str());
    return lat.WithCell(cell);
}
}

std::vector<Hamiltonian::PPFunctionalCheck> SolidSetup::PPFunctionalChecks() const
{
    return Hamiltonian::PPFunctionalChecks(*pp, *structure, Functional());
}

Hamiltonian::XCFunctional SolidSetup::Functional() const
{
    return Hamiltonian::ModelToXC(*opts.model, 2.0/3.0, opts.ldaCorrelation.value_or(Hamiltonian::LDACorrelation::VWN5));
}

// THE DOORS.  Admit is the one for user input; Resolve, its throwing twin, is for code that states its own options.  Every refusal on
// the way (the setup's own option checks, and the factories it calls) travels as a policy::Refused, which AdmitBy turns into a value.
// THE SOLID'S VIEW OF THE ONE OPTIONS TREE: its per-kind defaults (each a `policy` row where it is a choice) and its refusals of what
// it does not consume.  The grid calibrations' eps is the run's ONE accuracy target.
BasisSet::Gaussian::GridAccuracy GridAccuracyOf(const RunOptions& o)
{
    const double eps=o.accuracy.eps;
    if (!(eps>=0.0)) policy::RefuseAs("AccuracyTarget", "accuracy must be >= 0 (0 = no target: the stated rasters) -- To fix this, please state 0 or a positive target");
    const bool noTarget = eps==0.0;
    return noTarget ? BasisSet::Gaussian::GridAccuracy::NoTarget(o.solid.accuracyCalibration)
                    : BasisSet::Gaussian::GridAccuracy(eps, o.solid.accuracyCalibration);
}
BasisSet::Gaussian::ErrorMeasure MeasureOf(ClientConsumes c)
{
    return c==ClientConsumes::MatrixElements ? BasisSet::Gaussian::ErrorMeasure::MatrixElements : BasisSet::Gaussian::ErrorMeasure::Energy;
}

RunOptions SolidOptions(const RunOptions& asked)
{
    RunOptions o=asked;
    const RunOptions def;
    auto refuse=[](const std::string& what, const std::string& why)
    { policy::Refuse("ForeignOption", what+" stated for a PERIODIC run", why); };
    if (!(asked.molecule==def.molecule)) refuse("the `molecule` block", "a periodic run's basis is its recipe (deck `basis`) -- drop it");
    if (!(asked.atom==def.atom))         refuse("the `atom` block", "it holds the radial atom's options -- drop it");
    if (asked.xalpha!=def.xalpha)        refuse("xalpha", "a periodic run is LDA or PADE; Xalpha is the molecular facade's");
    if (asked.exactExchange)             refuse("xc.exactExchange", "a hybrid's exact exchange is a molecule's (no periodic exact exchange)");
    if (!(asked.coulomb==def.coulomb))   refuse("coulomb", "a periodic run's Hartree route is its density ball, not a stated route");
    if (asked.lambdaMinColumn)           refuse("lambdaMinColumn", "the per-iteration λmin column reads a molecule's orbital Hessian; a periodic run's is not built (MinimumCheckPlan M6) -- drop it");
    if (!(asked.symmetryTol>0.0)) policy::RefuseAs("SymmetryTol", "symmetryTol must be > 0 (bohr) -- To fix this, please state a positive tolerance");
    std::vector<policy::KindDefault> filled;
    if (!o.model)
    {
        o.model=kSolidDefaultModel;
        filled.push_back({"model", Hamiltonian::Name(kSolidDefaultModel), "the functional the GTH-LDA pseudopotentials and the seed library were made for"});
    }
    if (asked.ldaCorrelation && *o.model!=Hamiltonian::Model::LDA)
        policy::RefuseAs("LDACorrelation", "xc.ldaCorrelation "+Hamiltonian::Name(*asked.ldaCorrelation)+" names the LDA's correlation; model "
                         +Hamiltonian::Name(*o.model)+" carries its own -- To fix this, please drop xc.ldaCorrelation, or state model LDA");
    const bool modelIsAHybrid = Hamiltonian::IsDFT(*o.model) && Hamiltonian::ModelToXC(*o.model).exactExchange!=0.0;
    if (modelIsAHybrid)
        refuse("model "+Hamiltonian::Name(*o.model), "a hybrid's exact exchange is a molecule's (no periodic exact exchange) -- state its "
                                                    "semilocal parent (PBE0 -> PBE)");
    if (!o.pp)
    {
        o.pp=std::string(kSolidDefaultPP);
        filled.push_back({"pp", kSolidDefaultPP, "a periodic run is valence-only (no all-electron periodic route)"});
    }
    if (!o.quadratureMesh)
    {
        o.quadratureMesh=qcMesh::QuadratureMeshDefault();
        filled.push_back({"mesh", "Auto", "the calibrated Becke recipe; the raster pilot audits it at the converged density"});
    }
    if (!o.ortho)
    {
        o.ortho=kSolidDefaultOrtho;
        filled.push_back({"ortho", "Cholesky", "the basis's conditioning is vetted at setup, so the solver truncates nothing of its own"});
    }
    {   // POLICY DensityBall (user ruling 2026-12-10, "cutoffFactor counts (Recommended)"; OpenWork G2 "`accuracy 0` with an AUTO
        // density ball"): accuracy 0 means "my grids are stated, run no pilot", but an AUTO ball (neither key stated) is the pilot's START,
        // cutoffFactor 2 x alpha_max, which only the pilot judges.  Nothing would judge it here: Si SIPP_SR's start is 4 Ha, 2.6 mHa off CP2K,
        // and its cell relaxation stops 1.1e-2 bohr short.  A stated factor is a stated, transferable choice, so it counts as stating the ball.
        const bool gpw = asked.solid.orbitalBasis==RunOptions::Solid::OrbitalBasis::GPW;   // a plane-wave run has no density ball
        const bool ballIsUnstated = asked.solid.densityEcut<0.0 && !asked.solid.cutoffFactor;
        if (gpw && asked.accuracy.eps==0.0 && ballIsUnstated)
            policy::RefuseAs("DensityBall", "accuracy 0 (stated grids, no pilot) with an automatic density ball: the ball would be the "
                             "pilot's unjudged START (cutoffFactor "+std::format("{}", kSolidDefaultCutoffFactor)+" x the basis's steepest "
                             "exponent), and nothing judges it without a pilot -- To fix this, please state solid.densityEcut (Ha) or "
                             "solid.cutoffFactor, or a positive accuracy so the pilot sizes the ball");
        if (asked.solid.cutoffFactor && !(*asked.solid.cutoffFactor>0.0))
            policy::RefuseAs("DensityBall", "solid.cutoffFactor must be > 0 (the ball is cutoffFactor x the basis's steepest exponent) "
                             "-- To fix this, please state a positive factor");
    }
    if (!o.solid.cutoffFactor)
    {
        o.solid.cutoffFactor=kSolidDefaultCutoffFactor;
        if (o.solid.densityEcut<0.0)   // a stated densityEcut sets the ball itself: the factor is then unused, so not named
            filled.push_back({"cutoffFactor", std::format("{}", kSolidDefaultCutoffFactor), "the auto density ball's START (2 x alpha_max, the "
                              "density's own product exponent); the raster pilot judges it"});
    }
    policy::ReportKindDefaults("solid", filled);
    o.coulomb.route=Hamiltonian::HartreeRoute::Fit;   // the density ball is a fit: resolved HERE, the library never sees HartreeRoute::Auto
    {   // POLICY CollocationTaskList (lane S 2026-12-08): the GPW collocation's task list is qchem's (the product-prefactor screen) or CP2K's
        // (per-primitive radii: policy.prefactorTaskList off, which cp2kCompat implies).  Resolved HERE, onto the tolerances every basis build
        // binds, so a regrid or a vet-stage rebuild carries the same list.
        const RunPolicy rp(o.solid.policy);
        o.solid.tolerances.cp2kTaskList.on=!rp.PrefactorTaskList();
        const std::string why=o.solid.policy.prefactorTaskList ? "stated (policy.prefactorTaskList)"
                             : rp.CP2KCompat()                  ? "cp2kCompat: CP2K's task_list_methods.F list (kind / set / primitive radii at EPS_PGF_ORB, "
                                                                  "geometry-only boxes at EPS_RHO), so cube counts and kernel times compare with grid_collocate_task_list; the gather "
                                                                  "pullback / jets / virial and the static local-PP gathers still walk qchem's list (OpenWork §3I row)"
                             :                                    "the qchem default: images and boxes screened on the Gaussian product prefactor at the density tolerance";
        if (o.solid.tolerances.cp2kTaskList.on && rp.DAwareScreen())
            policy::Report("CollocationTaskList", "CP2K's task list; the D-aware screener (policy.dAwareScreen) is NOT consulted by it",
                           policy::Verdict::Warn, "the CP2K list sizes every cube from geometry alone; state policy.dAwareScreen false to say so");
        policy::Report("CollocationTaskList", o.solid.tolerances.cp2kTaskList.on
                           ? "CP2K's (epsPgfOrb "+std::to_string(o.solid.tolerances.cp2kTaskList.epsPgfOrb)+", epsRho "
                             +std::to_string(o.solid.tolerances.cp2kTaskList.epsRhoRspace)+")"
                           : "qchem's (product-prefactor screen)", policy::Verdict::Choose, why);
    }
    {   // POLICY LevelGSet (lane S 2026-12-10): under cp2kCompat every ladder level keeps its raster's whole cube, as CP2K's grids do ("spherical
        // cutoff: NO"); the user: "When CP2K-compat==true then we have to be compatible."  A cube in index space is not closed under a
        // non-orthogonal cell's point group, so an imposed run is refused rather than handed a G set its star average would leave.
        const RunPolicy rp(o.solid.policy);
        o.solid.tolerances.levelCube=rp.CP2KCompat();
        const bool imposedRun = o.imposeSymmetry && rp.SymmetryImposition();
        if (o.solid.tolerances.levelCube && imposedRun)
            policy::Refuse("LevelGSet", "cp2kCompat with imposed symmetry",
                           "under cp2kCompat every multigrid level keeps its FFT raster's whole cube of G vectors, as CP2K's grids do, and a cube "
                           "in index space is not mapped onto itself by the crystal's operations (a non-orthogonal cell's point group), so the "
                           "imposed star average has no closed G set to act on.  CP2K imposes no symmetry: drop policy.imposeSymmetry, or drop "
                           "policy.cp2kCompat");
    }
    RefuseUntabulatedAngularRule(*o.quadratureMesh, "a cell");   // policy AngularRule (the default is filled above)
    return o;
}

Outcome<std::shared_ptr<const SolidSetup>, SetupRefusal> SolidSetup::Admit(const Lattice_3D& lat, std::shared_ptr<const BasisSet::Real_BS> mol,
                                                                           const RunOptions& opts,
                                                                           const AcceleratorOptions& acc)
{
    return AdmitBy([&]{ return Resolve(lat, std::move(mol), opts, acc); });
}
Outcome<std::shared_ptr<const SolidSetup>, SetupRefusal> SolidSetup::Admit(const Lattice_3D& lat, const GaussianBasisRecipe& recipe,
                                                                           const RunOptions& opts,
                                                                           const AcceleratorOptions& acc)
{
    return AdmitBy([&]{ return Resolve(lat, recipe, opts, acc); });
}

//! The image-tail calibrations' alpha_min: the most diffuse exponent of the basis FILE AS WRITTEN (\a r with its trim cleared), read off its
//! grid-resolution answer as GatherSharpness reads alpha_max.  Untrimmed because a trim drops LMultiplets, so the file's alpha_min is the
//! smaller (the tighter screen), and because it is then the SAME number before the vet decides the trim (\c Resolve) and after
//! (\c ForClient).  The build is a probe, unscreened: binding is cheap (the lattice-point norms).
static double ImageTailAlphaMin(GaussianBasisRecipe r, const Structure& cell, const CellGeometry& box,
                                const Pseudopotential::PseudopotentialSet& pp)
{
    r.trim={}; r.autoTrim=false; r.tolerances.imageTailEps=0.0;
    const double resEps=BasisSet::Gaussian::GpwRasterLadder::kResolutionEps;
    return BasisSet::Gaussian::ExponentAtCutoff(r.Make(cell, box, pp)->MakeResolution(resEps).coarseCutoff, resEps);
}

//! A Γ-only k sampling (one k point, unshifted): the image-tail energy calibration's second variable (doc/Records/ImageTailEtaStudy.md H2).
static bool IsGammaOnly(const Lattice_3D& lat, const RunOptions& o)
{
    return o.solid.kShift==rvec3_t(0,0,0) && lat.MakeKMesh(o.solid.kShift).size()==1;
}

//! The image-tail bound's slack: the circumradius of the CENTRED cell, the delta \c Orbital_IBS::BindImageScreen binds (the same corners).
static double ImageTailCellRadius(const CellGeometry& A)
{
    const rvec3_t ctr=A.ToCartesian(rvec3_t(0.5,0.5,0.5));
    double delta=0.0;
    for (int cx=0;cx<=1;cx++) for (int cy=0;cy<=1;cy++) for (int cz=0;cz<=1;cz++)
        delta=std::max(delta, norm(A.ToCartesian(rvec3_t(double(cx),double(cy),double(cz)))-ctr));
    return delta;
}

//! \brief THE CALIBRATED VOID RATIO (empirical, a named calibration): a cell whose largest empty sphere is wider than this many nearest-
//! neighbour distances reads the VACUUM η_tail,H curve (\c ImageTailRegime; user ruling 2026-12-15: "treat molecules in big boxes separately").
//! MEASURED 2026-12-15 (lane S, the image-tail survey's 31 cells; doc/Records/ImageTailEtaStudy.md §9.8): void radius / nearest-neighbour
//! distance, every crystal 0.64 (Li bcc) .. 1.00 (Si 2x2x2), every molecule in a box 4.8 (F2, 16 bohr) .. 6.8 (H2O, 16 bohr).  2.5 sits in the
//! gap.  A misread is one-sided: a vacuum cell read as FILLED gets the tighter curve (its x_delta is large, where the filled curve is the
//! lower), which costs time, not accuracy -- so a lone atom in a box (its nearest neighbour is its own image, ratio 0.87) is FILLED, safely.
//! A slab with a vacuum gap wider than ~2.5 bonds reads VACUUM: unmeasured, re-calibrate when one is.
constexpr double kVacuumCellVoidRatio=2.5;

//! What \c ImageTailRegimeOf measured, for the policy row.
struct CellVoid { double voidRadius=0.0, nearestNeighbour=0.0; double Ratio() const {return voidRadius/nearestNeighbour;} };

//! The cell's largest empty sphere (the farthest any point is from its nearest atom, sampled on a 24^3 fractional grid -- a heuristic's
//! measure, coarse by design) and its nearest-neighbour distance (two sites, or a site and its own image: a one-site cell's shortest lattice
//! vector).
static CellVoid MeasureCellVoid(const Structure& st, const CellGeometry& A)
{
    std::vector<rvec3_t> images, sites;
    for (const Site& a : st.Sites()) sites.push_back(a.R);
    for (int i=-2;i<=2;i++) for (int j=-2;j<=2;j++) for (int k=-2;k<=2;k++)
    {
        const rvec3_t R=A.ToCartesian(rvec3_t(double(i),double(j),double(k)));
        for (const rvec3_t& r : sites) images.push_back(r+R);
    }
    CellVoid v;
    v.nearestNeighbour=std::numeric_limits<double>::max();
    for (const rvec3_t& r : sites) for (const rvec3_t& q : images)
        if (const double d=norm(q-r); d>1e-8) v.nearestNeighbour=std::min(v.nearestNeighbour, d);
    constexpr int n=24;
    for (int i=0;i<n;i++) for (int j=0;j<n;j++) for (int k=0;k<n;k++)
    {
        const rvec3_t p=A.ToCartesian(rvec3_t((i+0.5)/n,(j+0.5)/n,(k+0.5)/n));
        double d2=std::numeric_limits<double>::max();
        for (const rvec3_t& q : images) d2=std::min(d2, (p-q)*(p-q));
        v.voidRadius=std::max(v.voidRadius, std::sqrt(d2));
    }
    return v;
}

//! THE SELECTOR (policy ImageTailScreen): which η_tail,H curve the cell reads -- named for what the calibration consumes (is the bound's
//! slack delta filled by atoms or by empty space), measured off the structure the setup already holds.
static BasisSet::Gaussian::ImageTailRegime ImageTailRegimeOf(const CellVoid& v)
{
    return v.Ratio()>kVacuumCellVoidRatio ? BasisSet::Gaussian::ImageTailRegime::VacuumCell : BasisSet::Gaussian::ImageTailRegime::FilledCell;
}

//! What the image-tail calibrations read off this run (\c BasisSet::Gaussian::ImageTailInputs): alpha_min off a probe build (\c
//! ImageTailAlphaMin), delta and the regime off the cell, the sampling off the lattice.  \a v receives the void measure for the report.
static BasisSet::Gaussian::ImageTailInputs ReadImageTailInputs(const GaussianBasisRecipe& r, const Structure& st, const Lattice_3D& lat,
                                                             const Pseudopotential::PseudopotentialSet& pp, const RunOptions& o, CellVoid& v)
{
    v=MeasureCellVoid(st, lat.GetUnitCell());
    return {.alphaMin=ImageTailAlphaMin(r, st, lat.GetUnitCell(), pp), .cellRadius=ImageTailCellRadius(lat.GetUnitCell()),
            .gammaOnly=IsGammaOnly(lat, o), .regime=ImageTailRegimeOf(v)};
}

//! \brief POLICY ImageTailScreen (lane S 2026-12-14; user 2026-12-13: "I agree that image cutoff should be derived from ε. Again this
//! keeps things 'balanced'"): the bound each orbital's dropped lattice images are held to in the XC tables (\c GPWTolerances::imageTailEps;
//! the bound at \c PG_Cart_MnD::ImageTailBound).  Resolved BEFORE the basis is built, since the recipe binds it (GaussianBasisRecipe::Make):
//! a stated value wins; with an accuracy target it is eps / eta for the client \a c (η_tail,E for an energy, η_tail,H for matrix elements: user
//! 2026-12-14, "I thought η_E < η_H in order to account for the much tougher max|ΔH_ij| ≤ ε. condition."); otherwise, or on a PRE-BUILT
//! basis (which carries the screen it was built with and cannot be re-bound), the pointwise 1e-10 floor.  \a derivedOnly: a re-bind for
//! another client (\c SolidSetup::ForClient) touches only a DERIVED screen.  Returns whether it changed the tolerances; files
//! its row when it decides.  \a in: what the calibrations are formulas in (η_tail,H(x_delta, regime), η_tail,E(alpha_min, Γ): user rulings
//! 2026-12-15, doc/Records/ImageTailEtaStudy.md §7, §9.7-9.8), and \a v the void measure that chose the regime.  Read only when the screen is
//! derived, which needs a recipe, so the caller reads them off a basis built from it.
static bool ResolveImageTailScreen(RunOptions& opts, bool recipeBuilds, ClientConsumes c, bool derivedOnly,
                                   const BasisSet::Gaussian::ImageTailInputs& in, const CellVoid& v)
{
    if (opts.solid.orbitalBasis==RunOptions::Solid::OrbitalBasis::PlaneWave) return false;
    BasisSet::Gaussian::GPWTolerances& t=opts.solid.tolerances;
    const BasisSet::Gaussian::GridAccuracy a=GridAccuracyOf(opts);
    const bool onH = c==ClientConsumes::MatrixElements;
    const BasisSet::Gaussian::ErrorMeasure m=MeasureOf(c);
    const char* client = onH ? "a client that consumes matrix elements (a geometry run: max|ΔH_ij| <= eps per element), so eta_tail,H"
                             : "an energy run (|ΔE| <= eps per atom), so eta_tail,E";
    if (derivedOnly && !(t.ImageTailEpsDerived() && recipeBuilds && a.eps>0.0)) return false;
    std::string why;
    if (t.imageTailEps>0.0 && !derivedOnly) why="stated solid.tolerances.imageTailEps";
    else if (!(a.eps>0.0))  why="no accuracy target: each image is kept where its own bound exceeds 1e-10 (the pointwise floor)";
    else if (!recipeBuilds) why="a PRE-BUILT basis keeps the screen it was built with (the pointwise floor): only a basis the setup builds from "
                                "a GaussianBasisRecipe can be bound to the eps-derived screen";
    else
    {
        if (!(a.cal.ImageTailEta(m, in)>0.0))
            policy::RefuseAs("AccuracyTarget", std::string("solid.accuracyCalibration.")+(onH ? "imageTailMatrix" : "imageTailEnergy")
                                               +" (delivered / bound) must be > 0 -- To fix this, please state a positive calibration");
        const double tau=a.ImageTailEps(m, in);
        if (derivedOnly && tau==t.imageTailEps) return false;
        t.imageTailEps=tau;
        t.imageTailEpsRigorous=a.RigorousImageTailEps();   // the two pieces, report-only
        t.imageTailEta=a.cal.ImageTailEta(m, in);
        const bool stated = onH ? a.cal.etaTailMatrix>0.0 : a.cal.etaTailEnergy>0.0;
        const bool vac = in.regime==BasisSet::Gaussian::ImageTailRegime::VacuumCell;
        const std::string regime = std::format("a {} cell (void radius {:.3g} bohr = {:.3g} nearest-neighbour distances, {} {:.3g}: {})",
            vac ? "VACUUM" : "FILLED", v.voidRadius, v.Ratio(), vac ? "above" : "within", kVacuumCellVoidRatio,
            vac ? "a molecule in a box, its own measured curve" : "the crystals' measured curve");
        const std::string calibration = stated ? std::format("{:.3g} (stated)", t.imageTailEta)
            : onH ? std::format("{:.3g} = max(eta_tail,H, eta_tail,E): eta_tail,H {:.3g} = {:.3g} max(x_delta, {:.3g})^-{:.3g} at x_delta = delta sqrt(alpha_min) "
                                "= {:.4g} x sqrt({:.4g}) = {:.3g}, for {}; eta_tail,E {:.3g}{}",
                                t.imageTailEta, a.cal.EtaTailMatrix(in), vac ? a.cal.etaTailMatrixVacuumCoef : a.cal.etaTailMatrixCoef,
                                vac ? a.cal.etaTailMatrixVacuumXMin : a.cal.etaTailMatrixXMin, vac ? a.cal.etaTailMatrixVacuumPower : a.cal.etaTailMatrixPower,
                                in.cellRadius, in.alphaMin, in.XDelta(), regime, a.cal.EtaTailEnergy(in.alphaMin, in.gammaOnly),
                                a.cal.EtaTailEnergy(in.alphaMin, in.gammaOnly)>a.cal.EtaTailMatrix(in)
                                    ? " -- the ENERGY calibration binds: a geometry run also consumes its energy, so its screen is never looser than an "
                                      "energy run's (the user's rule, 2026-12-14)" : "")
            : std::format("{:.3g} = {:.3g} alpha_min^-{:.3g}{} at the basis's most diffuse exponent alpha_min {:.4g}, {} (provisional{}; the same in either regime)",
                          t.imageTailEta, a.cal.etaTailEnergyCoef, a.cal.etaTailEnergyPower,
                          in.gammaOnly ? std::format(" x {:.3g}", a.cal.etaTailEnergyGammaFactor) : std::string(),
                          in.alphaMin, in.gammaOnly ? "a Gamma-only sampling" : "a k mesh",
                          in.gammaOnly ? "" : ": the k-mesh branch is a cover over unexplained scatter");
        why=std::format("derived for {}: rigorous {:.3g} (= eps) / calibration {} = {:.3g}; the images each orbital drops from the XC tables "
                        "add to at most that, every point and every k (all phases equal, the Gamma case, is the worst)",
                        client, t.imageTailEpsRigorous, calibration, tau);
    }
    policy::Report("ImageTailScreen", t.imageTailEps>0.0 ? std::format("image tail <= {:.3g} per orbital", t.imageTailEps)
                                                         : std::string("pointwise 1e-10 floor"),
                   policy::Verdict::Choose, why);
    return true;
}

//! \brief POLICY MagnitudeScreens (user 2026-12-26: "Yes, go ahead under those conditions"; lane S): the two screens that decide which pairs, images and
//! box points are computed at all, \c GPWTolerances::densityEps and \c screenEps, from the accuracy target.  Three named pieces, combined HERE:
//!   - the matrix elements: eps / eta_screen, EMPIRICAL (\c GridAccuracy::MatrixScreenEps), for BOTH screens and every client, since each run's
//!     H_ij are held to eps, so \c ForClient has nothing to re-derive;
//!   - the overlap, for \c screenEps: tightened until the RIGOROUS norm of what S drops (\c DroppedSeries) is under \c GridAccuracy::OverlapDropLimit,
//!     and with no orthoTol held at or under kScreenEpsNoTarget (\c GridAccuracy::ScreenBeforeOverlapCheck);
//!   - a STATED value wins, each screen on its own; with no target, or a pre-built basis (bound when it was built), \c kScreenEpsNoTarget.
//! \a probe builds the basis file as written, untrimmed: a trim only removes functions, so its bound covers the run's.
static void ResolveMagnitudeScreens(RunOptions& opts, bool recipeBuilds, const std::function<std::shared_ptr<const BasisSet::Real_BS>()>& probe,
                                    const UnitCell& cell)
{
    namespace G=BasisSet::Gaussian;
    if (opts.solid.orbitalBasis==RunOptions::Solid::OrbitalBasis::PlaneWave) return;
    G::GPWTolerances& t=opts.solid.tolerances;
    const G::GridAccuracy a=GridAccuracyOf(opts);
    const bool statedS=t.screenEps>0.0, statedD=t.densityEps>0.0;
    std::string why;
    if (statedS && statedD) why="stated solid.tolerances.screenEps and densityEps";
    else if (!a.HasTarget() || !recipeBuilds)
        why=std::format("{}: {:.3g} where not stated", a.HasTarget() ? "a PRE-BUILT basis keeps the screens it was built with" : "no accuracy target", G::kScreenEpsNoTarget);
    else
    {
        const double matrix=a.MatrixScreenEps();
        if (!(matrix>0.0 && matrix<1.0))
            policy::RefuseAs("AccuracyTarget", std::format("accuracy {:.3g} over solid.accuracyCalibration.screens {:.3g} gives a magnitude screen of {:.3g}, which must "
                             "be in (0, 1) -- To fix this, please state a positive calibration, or solid.tolerances.screenEps and densityEps", a.eps, a.cal.screenEta, matrix));
        t.screenTarget=a.eps; t.screenEta=a.cal.screenEta;   // the pieces, report-only
        why=std::format("matrix elements: max|dH_ij| <= {:.3g} / eta {:.4g} (EMPIRICAL, max|dH_ij| delivered per unit of screen; no bound is claimed) = {:.3g}", a.eps, a.cal.screenEta, matrix);
        if (statedD) why+="; densityEps stated";
        else         t.densityEps=matrix;
        if (statedS) why+="; screenEps stated";
        else
        {
            const auto basis=probe();
            const G::LatticeSum1E* lat=nullptr;
            for (auto ibs : basis->Iterate<BasisSet::Real_OIBS>()) if ((lat=dynamic_cast<const G::LatticeSum1E*>(ibs))) break;   // abstract -> abstract
            if (!lat) throw std::logic_error("ResolveMagnitudeScreens: the recipe's basis offers no lattice sums (LatticeSum1E)");
            const bool truncates = opts.orthoTol>0.0;
            auto overlapNorm=[&](double e){ return lat->DroppedSeriesBound(G::SeriesKernel::Overlap, cell, e).norm; };
            t.overlapDropLimit = truncates ? a.OverlapDropLimit(opts.orthoTol) : a.eps;
            t.screenEps=G::TightenScreenForOverlap(a.ScreenBeforeOverlapCheck(opts.orthoTol), t.overlapDropLimit, overlapNorm);
            t.overlapDropBound=overlapNorm(t.screenEps);
            const double kinetic=lat->DroppedSeriesBound(G::SeriesKernel::Kinetic, cell, t.screenEps).element;
            why+=std::format("; overlap: ||dS|| <= {:.3g} (RIGOROUS, the dropped images' summed kernel bounds, every k) against the limit {:.3g} = {}; the dropped "
                             "kinetic images <= {:.3g} Ha per element (RIGOROUS)", t.overlapDropBound, t.overlapDropLimit,
                             truncates ? std::format("min(eps, {:.3g} x orthoTol {:.3g}){}", a.cal.screenOverlapShare, opts.orthoTol, t.screenEps<matrix ? ", which BINDS screenEps" : "")
                                       : std::format("eps; no orthoTol is stated, so screenEps is held at or under {:.3g}: a looser one can hide a singular overlap", G::kScreenEpsNoTarget),
                             kinetic);
        }
    }
    policy::Report("MagnitudeScreens", std::format("densityEps {:.3g}, screenEps {:.3g}", G::DensityEps(t), G::ScreenEps(t)), policy::Verdict::Choose, why);
}

std::shared_ptr<const SolidSetup> SolidSetup::Resolve(const Lattice_3D& lat0, std::shared_ptr<const BasisSet::Real_BS> mol,
                                                      const RunOptions& asked,
                                                      const AcceleratorOptions& acc)
{
    RunOptions opts=SolidOptions(asked);   // the kind's defaults filled, what a solid does not consume refused (P0b-2)
    RefuseUnrealizedRoutes(opts);
    ResolveImageTailScreen(opts, /*recipeBuilds=*/false, ClientConsumes::Energy, /*derivedOnly=*/false, {}, {});   // pre-built: never derived
    ResolveMagnitudeScreens(opts, /*recipeBuilds=*/false, {}, lat0.GetUnitCell());
    const Lattice_3D lat1=SnappedToSymmetry(lat0, opts, /*basisBuilt=*/true);
    return Decide(SizedForStrain(lat1, opts), std::move(mol), opts, acc);
}

//! \brief POLICY PairRoutingEps (user ruling 2026-12-12, "Yes, have lane A code the alpha_max rule"): the pair->level routing tolerance
//! (\c GPWTolerances::pairRoutingEps; the bound at \c SpectralReach).  Resolved BEFORE the basis is built, since the recipe binds it: a
//! stated value wins; with an accuracy target it is eps / eta(alpha_max) for the client \a c (\c GridAccuracy::PairRoutingEps, the
//! rigorous per-pair bound over the measured envelope law, one law per client measure); otherwise the calibration \c kPairRoutingEps.
//! \a alphaMax: the basis file's steepest primitive over the run's species.  \a derivedOnly: a re-derivation for another client
//! (\c SolidSetup::ForClient) touches only a DERIVED value.  Returns whether it changed the tolerances; files its row when it decides.
static bool ResolvePairRouting(RunOptions& opts, double alphaMax, ClientConsumes c, bool derivedOnly)
{
    namespace G=BasisSet::Gaussian;
    if (opts.solid.orbitalBasis==RunOptions::Solid::OrbitalBasis::PlaneWave) return false;
    G::GPWTolerances& t=opts.solid.tolerances;
    const G::GridAccuracy a=GridAccuracyOf(opts);
    const bool onE = c==ClientConsumes::Energy;
    const G::ErrorMeasure m=MeasureOf(c);
    if (derivedOnly && !(t.PairRoutingEpsDerived() && a.eps>0.0)) return false;
    std::string why;
    if (t.pairRoutingEps>0.0 && !derivedOnly) why="stated solid.tolerances.pairRoutingEps";
    else if (!(a.eps>0.0)) why=std::format("no accuracy target: the calibration kPairRoutingEps {:.3g} (CP2K's REL_CUTOFF 60 Ry class)", G::kPairRoutingEps);
    else if (!(alphaMax>0.0)) why=std::format("the basis file names no steepest primitive for the run's species, so eta(alpha_max) cannot be read: "
                                             "the calibration kPairRoutingEps {:.3g}", G::kPairRoutingEps);
    else
    {
        const double eta=a.cal.PairRoutingEta(m, alphaMax), eps=a.PairRoutingEps(m, alphaMax);
        if (!(eta>0.0) || !(eps>0.0 && eps<1.0))
            policy::RefuseAs("PairRoutingEps", std::format("solid.accuracyCalibration.pairRouting{} gives eta {:.3g} and eps_route {:.3g} at alpha_max {:.4g}: "
                             "the route needs eta > 0 and eps_route in (0, 1) -- To fix this, please state a positive calibration coefficient, or "
                             "solid.tolerances.pairRoutingEps", onE ? "E" : "H", eta, eps, alphaMax));
        if (derivedOnly && eps==t.pairRoutingEps) return false;
        t.pairRoutingEps=eps;
        t.pairRoutingEpsRigorous=a.RigorousPairRoutingEps();   // the pieces, report-only
        t.pairRoutingEta=eta;
        t.pairRoutingAlphaMax=alphaMax;
        const G::PairRoutingEtaLaw& law=onE ? a.cal.pairRoutingEtaE : a.cal.pairRoutingEtaH;
        why=std::format("derived for {}: rigorous {:.3g} (= eps; a pair's dropped spectral tail relative to its own spectral peak, ecut >= SpectralReach(p, L, eps_route)) "
                        "/ calibration eta = {:.3g} alpha_max^{:.3g} = {:.3g} at the basis's steepest primitive alpha_max {:.4g} bohr^-2 "
                        "(the envelope of lane A's 13-case eps_route campaign, 2026-12-12) = {:.3g}",
                        onE ? "an energy run (|dE| <= eps per atom), so eta_E" : "a client that consumes matrix elements (a geometry run: max|dH_ij| <= eps per element), so eta_H",
                        t.pairRoutingEpsRigorous, law.coefficient, law.exponent, eta, alphaMax, eps);
    }
    policy::Report("PairRoutingEps", std::format("pairRoutingEps {:.3g}", G::PairRoutingEps(t)), policy::Verdict::Choose, why);
    return true;
}

//! The pair-routing calibration's alpha_max: the basis FILE's steepest primitive over the run's species (a trim never adds a sharper one).
static double PairRoutingAlphaMax(const GaussianBasisRecipe& recipe, const Pseudopotential::PseudopotentialSet& pp, const Structure& cell)
{
    const std::string file=recipe.file.empty() ? BasisSet::Gaussian::BasisName(recipe.data)+".bsd" : recipe.file;
    double alphaMax=0.0;
    for (const auto& [element, a] : policy::SteepestExponents(file, pp.Species(cell))) alphaMax=std::max(alphaMax, a);
    return alphaMax;
}

std::shared_ptr<SolidSetup> SolidSetup::ForClient(ClientConsumes c) const
{
    if (planeWave || !recipe) return nullptr;
    RunOptions o=opts;
    CellVoid v;
    const auto in=ReadImageTailInputs(*recipe, *structure, lattice, *pp, opts, v);
    const bool tail =ResolveImageTailScreen(o, /*recipeBuilds=*/true, c, /*derivedOnly=*/true, in, v);
    const bool route=ResolvePairRouting(o, o.solid.tolerances.pairRoutingAlphaMax, c, /*derivedOnly=*/true);
    if (!tail && !route) return nullptr;
    auto s=std::make_shared<SolidSetup>(*this);
    s->opts.solid.tolerances=o.solid.tolerances;
    auto& r=s->recipe->tolerances;   // frozen with the recipe: every later geometry binds them
    const auto& t=o.solid.tolerances;
    r.imageTailEps=t.imageTailEps; r.imageTailEpsRigorous=t.imageTailEpsRigorous; r.imageTailEta=t.imageTailEta;
    r.pairRoutingEps=t.pairRoutingEps; r.pairRoutingEpsRigorous=t.pairRoutingEpsRigorous; r.pairRoutingEta=t.pairRoutingEta;
    r.pairRoutingAlphaMax=t.pairRoutingAlphaMax;
    s->mol=s->recipe->Make(*structure, lattice.GetUnitCell(), *pp);   // the reference basis, its trim frozen, bound to the client's tolerances
    return s;
}

std::shared_ptr<SolidSetup> SolidSetup::WithPairRouting(double eps) const
{
    if (planeWave || !recipe) throw std::logic_error("SolidSetup::WithPairRouting: a plane-wave or pre-built setup cannot remake its basis at a new routing");
    if (!(eps>0.0 && eps<1.0)) throw std::logic_error(std::format("SolidSetup::WithPairRouting: eps {:.3g} is not in (0, 1)", eps));
    auto s=std::make_shared<SolidSetup>(*this);
    s->opts.solid.tolerances.pairRoutingEps=eps;
    s->recipe->tolerances.pairRoutingEps=eps;   // frozen with the recipe: every later geometry binds it
    s->mol=s->recipe->Make(*structure, lattice.GetUnitCell(), *pp);   // the reference basis, its trim frozen, bound to eps
    return s;
}

//! The .bsd file \a recipe reads, and the word a message names it by.
static std::pair<std::string,std::string> BasisFileAndName(const GaussianBasisRecipe& recipe)
{
    const std::string name=recipe.file.empty() ? BasisSet::Gaussian::BasisName(recipe.data) : recipe.file;
    return {recipe.file.empty() ? name+".bsd" : recipe.file, name};
}

//! \brief autoTrim's basis maker, as \c VetStageTrim calls it: the trim so far is JUDGED (policy BasisTrim) before its basis is built, so the loop
//! stops at a cut that would take several Contractions at once, or an atom's last function of an l it occupies.  \a rec: the UNTRIMMED recipe.
static std::function<std::shared_ptr<const BasisSet::Real_BS>(const BasisSet::Gaussian::LMultipletTrim&)>
AutoTrimMake(const GaussianBasisRecipe& rec, const Lattice_3D& lat, std::shared_ptr<const Structure> cell, const Pseudopotential::PseudopotentialSet& pp,
             const RunOptions& opts, double orthoTol)
{
    return [&rec,&lat,cell,&pp,&opts,orthoTol](const BasisSet::Gaussian::LMultipletTrim& t)
    {
        // What a candidate trim does to S, measured only when a cut is refused: one untrimmed basis, then rows and columns of its S.
        std::unique_ptr<BasisSet::Lattice::ContractionConditioning> table;
        auto conditioning=[&](const BasisSet::Gaussian::LMultipletTrim& candidate) -> policy::CutConditioning
        {
            if (!table) table=std::make_unique<BasisSet::Lattice::ContractionConditioning>(lat, MakeMeshMaker(lat.GetUnitCell()), rec.Make(*cell, lat.GetUnitCell(), pp),
                BasisSet::Lattice::GPWParams{.images=opts.solid.images, .kShift=opts.solid.kShift, .tol=rec.tolerances});
            const auto w=table->Worst(table->KeptBy(candidate), orthoTol);
            return {w.lambdaMin, w.worstK, w.aoDrops};
        };
        const auto [file, name]=BasisFileAndName(rec);
        policy::JudgeAutoTrimCut(t, file, name, pp.Species(*cell), orthoTol, conditioning);
        GaussianBasisRecipe trimmed=rec; trimmed.trim=t;
        return trimmed.Make(*cell, lat.GetUnitCell(), pp);
    };
}

std::shared_ptr<const SolidSetup> SolidSetup::Resolve(const Lattice_3D& lat0, const GaussianBasisRecipe& recipe,
                                                      const RunOptions& asked,
                                                      const AcceleratorOptions& acc)
{
    RunOptions opts=SolidOptions(asked);   // the kind's defaults filled, what a solid does not consume refused (P0b-2)
    RefuseUnrealizedRoutes(opts);      // before the basis is built: nothing is spent on a run that cannot go
    const Lattice_3D lat=SizedForStrain(SnappedToSymmetry(lat0, opts, /*basisBuilt=*/false), opts);   // snapped before anything is built   // the vet loop's Bloch blocks are sized as every later point's will be
    const auto pp=Pseudopotential::PseudopotentialSet::Get(*opts.pp).With(opts.species);
    // POLICY PPBasisCoreMismatch (a WARN, pin 31): a basis with core Contractions the PP removed is computable, but its steepest exponent sets the
    // raster floor.  Once per setup, before the basis is built (the recipe's Make runs again at every geometry point and vet pass).
    {
        const std::string name=recipe.file.empty() ? BasisSet::Gaussian::BasisName(recipe.data) : recipe.file;
        // POLICY BasisKind first: a fit file as the orbital basis, or a pp-valence file made for another q, is refused here.
        policy::JudgeBasisKind(recipe.file.empty() ? name+".bsd" : recipe.file, name, pp.Name(), pp.Species(*lat.GetStructure()));
        policy::ReportPPBasisCoreMismatch(recipe.file.empty() ? name+".bsd" : recipe.file, name, pp.Species(*lat.GetStructure()), pp.Functional(),
            "the GPW density raster's floor follows the steepest exponent (densityEcut ~ alpha_max), so the rasters and their memory grow "
            "with it -- the run's own raster admission (RunRastersAndTablesMemory) names the floor if it cannot fit");
    }
    const std::shared_ptr<const Structure> cell=lat.GetStructure();
    // POLICY ImageTailScreen, before the basis is built (the recipe binds it; a geometry client re-binds, ForClient).  Its calibration
    // reads alpha_min off a probe build of the file as written (ImageTailAlphaMin), only when the screen will be derived.
    {
        const bool derives = opts.solid.tolerances.imageTailEps<=0.0 && opts.accuracy.eps>0.0;
        GaussianBasisRecipe probe=recipe; probe.tolerances=opts.solid.tolerances;
        CellVoid v;
        const auto in = derives ? ReadImageTailInputs(probe, *cell, lat, pp, opts, v) : BasisSet::Gaussian::ImageTailInputs{};
        ResolveImageTailScreen(opts, /*recipeBuilds=*/true, ClientConsumes::Energy, /*derivedOnly=*/false, in, v);
    }
    // THE BASIS, made over a structure the setup will hold (Decide's setup keeps its own copy of the same cell, and the basis is
    // built over THAT copy below so it cannot outlive its atoms).
    // POLICY PairRoutingEps, before the basis is built (the recipe binds it; a geometry client re-derives it, ForClient).
    ResolvePairRouting(opts, PairRoutingAlphaMax(recipe, pp, *cell), ClientConsumes::Energy, /*derivedOnly=*/false);
    // POLICY MagnitudeScreens, the last tolerance the recipe binds.  Its overlap check asks a basis built from the file as written.
    ResolveMagnitudeScreens(opts, /*recipeBuilds=*/true, [&]{
        GaussianBasisRecipe probe=recipe; probe.trim={}; probe.autoTrim=false; probe.tolerances=opts.solid.tolerances;
        return probe.Make(*cell, lat.GetUnitCell(), pp); }, lat.GetUnitCell());
    GaussianBasisRecipe rec=recipe;
    rec.tolerances=opts.solid.tolerances;   // the options are the one source of the run's tolerances; the recipe binds them on every build
    rec.tolerances.relCutoffSafety=opts.solid.accuracyCalibration.relCutoffSafety;   // the pair rule's stiffness is a calibration: Decide writes the same value
    GaussianBasisRecipe frozen=rec;
    std::shared_ptr<const BasisSet::Real_BS> mol;
    if (recipe.autoTrim)
    {
        if (!recipe.trim.empty())
            policy::RefuseAs("BasisTrim", "basis.autoTrim beside a stated basis.trim: they are exclusive -- To fix this, please state one");
        if (opts.orthoTol<=0.0)
            policy::RefuseAs("BasisTrim", "basis.autoTrim with orthoTol 0: at 0 it would drop nothing -- To fix this, please state orthoTol > 0 to trim at");
        // THE VET-STAGE TRIM, ONCE, at the reference geometry (pin 22); frozen below so a geometry step rebuilds the SAME LMultiplets.
        const auto make=AutoTrimMake(rec, lat, cell, pp, opts, opts.orthoTol);
        BasisSet::Lattice::VetTrimResult r;
        {
            qchem::report::Scope here("basisTrim");   // the vet stage files its passes and its verdict one level in
            r=BasisSet::Lattice::VetStageTrim(lat, MakeMeshMaker(lat.GetUnitCell()), make, {.images=opts.solid.images, .kShift=opts.solid.kShift, .tol=rec.tolerances}, opts.orthoTol);   // the tolerances make() binds
        }
        frozen.trim=std::move(r.trim);
        frozen.autoTrim=false;
        // THE RUN'S BASIS, from the frozen recipe, inside the "basis" scope: its build files basis.elements one level in, as the plain
        // build's below does.  The vet's trials stay silent under basisTrim (the reader files only inside "basis"); r.mol is make(trim),
        // this same recipe, so the rebuild is the basis every later geometry point builds (OpenWork G5 "shells per element", the
        // autoTrim half of the solid remainder).
        qchem::report::Scope basis("basis");
        mol=frozen.Make(*cell, lat.GetUnitCell(), pp);
    }
    else
    {
        const auto [file, name]=BasisFileAndName(recipe);
        policy::JudgeStatedTrim(recipe.trim, file, name, pp.Species(*cell));
        if (!recipe.trim.empty()) { std::cout<<"[basis trim] STATED (no vet loop): "; recipe.trim.Write(std::cout); std::cout<<std::endl; }
        qchem::report::Scope basis("basis");   // the build files its rows (basis.elements) one level in, as the molecule's does
        mol=rec.Make(*cell, lat.GetUnitCell(), pp);
    }
    std::shared_ptr<SolidSetup> s=Decide(lat, std::move(mol), opts, acc);
    s->structure=cell;   // the structure the basis was built over: the setup holds it as long as it holds the basis
    s->recipe=std::move(frozen);
    return s;
}

//---------------------------------------------------------------------------------------------------
//  THE k-SAMPLING POLICY (controller ruling 2026-11-13, from the NiO GUI report: a Γ-only 4-atom AFM cell "withered" the moment to
//  0.26 μB).  The RIGOROUS half is a definition, no constant in it; the EMPIRICAL half is a named calibration with its measurement
//  record; the policy below combines them in one visible comparison and reports all three numbers (CLAUDE.md, rigorous vs empirical).
//---------------------------------------------------------------------------------------------------

//! THE k-POINT SPACING of the run's mesh, bohr^-1 (the 2π included, as in B = 2π A^-T): the largest distance between neighbouring
//! mesh points along a reciprocal axis, \f$\Delta k=\max_i |b_i|/N_i\f$ with \f$|b_i| = 2\pi\sqrt{(M^{-1})_{ii}}\f$, M the cell
//! metric.  A shift moves the points, not their spacing.  Structure-neutral: it reads the cell and the mesh, never the material.
static double KPointSpacing(const Lattice_3D& lat, ivec3_t& meshMeeting, double threshold)
{
    const rvec3_t inv=lat.GetUnitCell().InverseInterplanarSpacings();   // |b_i| / 2π
    const ivec3_t N=lat.GetLimits();
    const double b[3]={2*Pi*inv.x, 2*Pi*inv.y, 2*Pi*inv.z};
    const int    n[3]={N.x, N.y, N.z};
    double dk=0.0;
    int meet[3];
    for (int i=0;i<3;i++)
    {
        dk=std::max(dk, b[i]/n[i]);
        meet[i]=std::max(n[i], int(std::ceil(b[i]/threshold - 1e-12)));   // the smallest mesh along this axis at or under the threshold
    }
    meshMeeting=ivec3_t(meet[0],meet[1],meet[2]);
    return dk;
}

//! THE CALIBRATED k-SPACING (empirical, a named expert calibration): a run whose mesh is coarser than this is WARNED, and runs.
//! MEASURED 2026-11-13 (lane B; NiO AFM-II, the 4-atom rhombohedral cell, |b_i| = 1.322 bohr^-1; the complete-basis route QE pw.x,
//! GTH-PZ Ni q10 / O q6, 160 Ry, ~/Code/qe-runs/NiO/laneB-NiO-lda-k*.out), against the 3x3x3 mesh:
//!   Δk 1.322 (Γ only)  E +182 mHa (45 mHa/atom), Ni moment 0.42 against 1.55 μB -- the GUI user's collapsed moment;
//!   Δk 0.661 (2x2x2)   E  +17 mHa (4 mHa/atom),  moment 1.49 (4 % low);
//!   Δk 0.441 (3x3x3)   the reference.
//! 0.5 bohr^-1 sits between the 2x2x2 and the 3x3x3 on that cell.  ONE gapped magnetic insulator: a metal needs a denser mesh, an
//! isolated molecule in a box none (its bands are flat, and Γ is exact) -- re-calibrate as more systems are measured.  NOT the energy
//! of a Gaussian basis: on VALENCE_LOWQ_VA the basis error is itself k-dependent (OpenWork §3 NiO row), so this was calibrated on QE.
constexpr double kKSpacingWarnCalibrated = 0.5;

//! Report the mesh against the calibration, one `policy` row per run (KSampling): Choose when it meets it, WARN (and a console line)
//! when coarser, with the mesh that would meet it -- the burden is on the code to say what to change, not on the user to know.
static void ReportKSampling(const Lattice_3D& lat)
{
    ivec3_t meet;
    const double dk=KPointSpacing(lat, meet, kKSpacingWarnCalibrated);
    const ivec3_t N=lat.GetLimits();
    std::ostringstream mesh, suggest, numbers;
    mesh<<N.x<<"x"<<N.y<<"x"<<N.z; suggest<<meet.x<<"x"<<meet.y<<"x"<<meet.z;
    numbers<<std::setprecision(3)<<"spacing "<<dk<<" bohr^-1 (rigorous: max_i |b_i|/N_i), threshold "<<kKSpacingWarnCalibrated
           <<" bohr^-1 (calibrated: NiO AFM-II vs QE, 2026-11-13)";
    const qchem::report::json detail={{"spacing",dk},{"threshold",kKSpacingWarnCalibrated},{"mesh",{N.x,N.y,N.z}},{"meetsAt",{meet.x,meet.y,meet.z}}};
    if (dk<=kKSpacingWarnCalibrated)
    {
        policy::Report("KSampling", "k mesh "+mesh.str()+": "+numbers.str()+" -- within it", policy::Verdict::Choose,
                       "the k-point spacing meets the calibrated threshold", std::nullopt, detail);
        return;
    }
    const std::string decided="k mesh "+mesh.str()+" is COARSE: "+numbers.str()+"; a "+suggest.str()+" mesh meets it";
    const std::string reason="a coarse mesh mis-samples the Brillouin zone: on NiO a Γ-only cell lost 3/4 of the Ni moment and 45 mHa/atom; "
                             "the run goes on as stated (ignore this for an isolated molecule in a box, whose bands are flat)";
    policy::Report("KSampling", decided, policy::Verdict::Warn, reason, std::nullopt, detail);
}

// THE FIRST ITERATE'S LOWER BOUND (policy FirstIterateFloor; OpenWork "The periodic first-iterate refusal is a SCALE": it was ONE-SIDED).
// The RIGOROUS part is the REFERENCE: the sum of the cell's free pseudo-atom energies, read from the seed library's neutral entry for each
// site at the run's own q (the entry's Etot, the converged atom run that made its density, judged on CP2K ATOM).  The EMPIRICAL part is
// the MARGIN per atom (kFirstIterateMargin, its measurement record at its declaration): how far below the free atoms a healthy first
// iterate sits.  They combine HERE and nowhere else: floor = reference - margin x atoms, and the row prints all three.  A site with no
// library energy leaves the run without a floor, said in the row: a missing reference is not a reason to refuse a run.
static FirstIterateFloor ResolveFirstIterateFloor(const Structure& st, const ChargeDensity::SeedKey& key, double marginPerAtom)
{
    double reference=0.0;
    size_t atoms=0;
    std::string missing;
    st.ForEachSite([&](int Z, const rvec3_t&, bool)
    {
        atoms++;
        const int q=key.Q(Z);
        const std::optional<double> E=ChargeDensity::GetAtomicEnergy(Z, key.functional, ChargeDensity::SeedLibrary(key, Z), q, q);
        if (E) reference+=*E;
        else if (missing.find(" "+thePeriodicTable().GetSymbol(Z)+" ")==std::string::npos)
            missing+=" "+thePeriodicTable().GetSymbol(Z)+" ";
    });
    FirstIterateFloor floor;
    if (!missing.empty())
    {
        floor.basis="no first-iterate floor: the seed library has no free-atom energy for"+missing;
        policy::Report("FirstIterateFloor", "no floor", policy::Verdict::Choose, floor.basis);
        return floor;
    }
    floor.energy=reference-marginPerAtom*double(atoms);
    std::ostringstream os;
    os << std::setprecision(8) << "the free pseudo-atoms' " << reference << " Ha (" << key.functional << " seed library) less the "
       << marginPerAtom << " Ha per atom margin x " << atoms;
    floor.basis=os.str();
    qchem::report::json detail=qchem::report::json::object();
    detail["referenceHa"]=reference;
    detail["marginHaPerAtom"]=marginPerAtom;
    detail["atoms"]=atoms;
    detail["floorHa"]=*floor.energy;
    policy::Report("FirstIterateFloor", "first iterate refused below "+std::to_string(*floor.energy)+" Ha", policy::Verdict::Choose,
                   floor.basis, std::nullopt, detail);
    return floor;
}

std::shared_ptr<SolidSetup> SolidSetup::Decide(const Lattice_3D& lat, std::shared_ptr<const BasisSet::Real_BS> mol,
                                               const RunOptions& opts,
                                               const AcceleratorOptions& acc)
{
    std::shared_ptr<SolidSetup> s(new SolidSetup(Pseudopotential::PseudopotentialSet::Get(*opts.pp).With(opts.species), lat));
    s->opts=opts;
    s->policy=RunPolicy(opts.solid.policy);
    s->dispersion=policy::ResolveSolidDispersion(opts.dispersion, *opts.model, lat, opts.accuracy.eps);   // REFUSES what cannot run
    {   // THE DENSITY ROUTE (group E): a stated policy.dmLowRank, else cp2kCompat's Direct (CP2K evaluates rho as the full quadratic form),
        // else the factored route, O(npts n r) where D has rank r.  The maker only carries it out; nothing switches it during the run.
        // A Methfessel-Paxton fill (order >= 1) puts small NEGATIVE occupations in D, so D is not PSD and a pivoted Cholesky cannot
        // factor it (doc/Pins.md pin 7): the unstated route is then Direct, decided here once, not discovered by LowRankFactor's PSD
        // guard on every block of every iteration.  A stated dmLowRank still wins (the guard keeps its numbers right, and says so).
        const bool indefiniteD=opts.scf.SmearingFunction().NegativeOccupations();
        const bool factored=s->policy.DMLowRank() && (opts.solid.policy.dmLowRank || !indefiniteD);
        s->densityMaker=ChargeDensity::DensityMaker(factored ? ChargeDensity::RhoRoute::PivotedCholesky : ChargeDensity::RhoRoute::Direct);
        const std::string why=opts.solid.policy.dmLowRank ? "stated (policy.dmLowRank)"
                             : s->policy.CP2KCompat()    ? "cp2kCompat: CP2K evaluates rho as the full quadratic form"
                             : indefiniteD               ? opts.scf.SmearingFunction().Name()+" smearing gives negative occupations: D is not "
                                                           "positive semi-definite, so it has no pivoted-Cholesky factor (doc/Pins.md pin 7)"
                             :                             "the qchem default: rho = ||L^dag Phi||^2 from the pivoted-Cholesky factor of D";
        policy::Report("DensityRoute", factored ? "rho from D: factored (pivoted Cholesky)" : "rho from D: direct (the full quadratic form)",
                       policy::Verdict::Choose, why);
    }
    s->acc      =acc;
    s->accParams=ResolveAcceleratorParams(acc, SolidAcceleratorDefaults());   // the solid's defaults: the GPW production recipe
    s->accelerator=opts.accelerator;   // its one home: Auto lets each stage decide
    s->mol =std::move(mol);
    const std::shared_ptr<const Structure> st=s->structure;
    RequireStatedMagneticOrdering(opts, *st);
    RequireConsistentSiteCharges(opts, *st);
    // THE ELECTRON COUNT IS THE SPECIES' (2026-10-31): sum of the run's per-atom valence minus the STATED net charge.  Derived when
    // unstated; a stated count that disagrees is REFUSED, naming both -- the class of the silent +8 (a stated Na q9 run with the
    // material's q1 count), where nothing downstream could tell a mis-derived count from an intended charge.
    {
        int sumQ=0;
        lat.GetUnitCell().ForEachSite([&](int Z, const rvec3_t&, bool){ sumQ+=s->pp->Valence(thePeriodicTable().GetSymbol(Z)); });
        const int derived=sumQ-opts.charge;
        // ONE HOME (OOD G4 "The common Setup", 2026-12-15): the resolved count is Setup::Ne; opts.Nelec stays as STATED (0 = derive).
        if (opts.Nelec==0 || opts.Nelec==derived) s->Ne=derived;
        else
            policy::RefuseAs("ElectronCount", "Nelec "+std::to_string(opts.Nelec)+" disagrees with the species: the cell's valence "
                                        "sums to "+std::to_string(sumQ)+(opts.charge!=0 ? " and the stated charge is "+std::to_string(opts.charge) : "")
                                        +", so a neutral"+(opts.charge!=0 ? "-at-that-charge" : "")+" cell holds "+std::to_string(derived)
                                        +" -- To fix this, please leave Nelec 0 to derive it; a charged cell is legal only when its charge is STATED");
    }
    // THE MAGNETIC ORDERING HAS ONE SOURCE (controller ruling 2026-11-12, OpenWork §3 "One magnetic ordering has TWO sources of truth"):
    // a STATED siteSpins is the run's ordering, and the seed reads it as the imposition does; the structure's per-atom spins are only the
    // default when siteSpins is absent.  Before, an inline cell without atom spins seeded every site +m, which the imposed AFM Shubnikov
    // group projected to m = 0 -- silently.  A stated ordering whose flips differ from the structure's is reported as the override it is.
    if (!opts.spins.empty())
    {
        std::string fromStructure, differs;
        size_t i=0;
        st->ForEachSite([&](int Z, const rvec3_t&, bool spinFlip)
        {
            const int stated=opts.spins[i++];
            fromStructure+=spinFlip ? " -" : " +";
            if ((stated<0)!=spinFlip) differs+=" "+thePeriodicTable().GetSymbol(Z)+std::to_string(i)+(stated<0 ? "(-)" : stated>0 ? "(+)" : "(0)");
        });
        if (!differs.empty())
        {
            std::string stated;
            for (int v : opts.spins) stated+=v<0 ? " -" : v>0 ? " +" : " 0";
            const std::string decided="seed spins: the stated siteSpins ["+stated+" ] override the structure's flips ["+fromStructure+" ] at"+differs;
            const std::string reason="a stated magnetic ordering is the run's ONE source: the seed reads it, as the imposition does";
            policy::Report("SeedSpins", decided, policy::Verdict::Choose, reason);
        }
    }
    // THE SEED: a stated one is honoured; Default takes THE Auto rule both setups share (qchem.SeedPolicy) -- a lattice seeds from the
    // valence library's superposition at its formal charges (stated, else derived: its Madelung field holds them), and a species the
    // library lacks takes the core guess with a WARN (it threw at seed time until 2026-11-12).
    // The library key carries the stated charge order and magnetic ordering (qchem.SetupDecisions, shared with MoleculeSetup).
    {
        const RunSeed seed=ResolveRunSeed(opts.seed, *st, &*s->pp, /*densityFock: a periodic run is Kohn-Sham*/true, opts.solid.siteCharges, opts.spins);
        s->opts.seed=seed.seed;
        s->seedKey  =seed.key;
    }
    s->firstIterateFloor=ResolveFirstIterateFloor(*st, s->seedKey, opts.solid.firstIterateMargin);
    ReportKSampling(lat);   // the k mesh against the calibrated spacing: a WARN names the mesh that meets it

    // THE RESOLVED IMPOSITION (doc/OpenWork.md N5, user 2026-08-26).  The caller's flag AND the policy's
    // permission: CP2K parity forbids the capability outright, because CP2K does no symmetry work at all
    // (see RunPolicy::SymmetryImposition for the evidence), and every banked recipe asks for it -- so the
    // veto has to live here rather than in each recipe.  ONE name from here on; nothing below reads
    // opts.imposeSymmetry again, or the two would drift.
    s->imposed = (opts.imposeSymmetry || opts.subgroup) && s->policy.SymmetryImposition();
    // THE ANSATZ (OpenWork "LR on REAL TRIM blocks", option 1, user ruling 2026-11-18: "decide once based on k and q").  Every term of
    // the GPW stack preserves realness, so a TRIM block runs real unless the run plans a response.  No knob forces complex (user
    // 2026-11-19, OpenWork G4: "we can prove rigorously whether it is needed or not"; forceComplex retired).
    // POLICY MinimumCheckSolid (doc/MinimumCheckPlan.md M6, controller ruling 2026-12-22 option (B)): the orbital Hessian's response face is
    // complex-only, so a STATED minimum check makes every Bloch block complex too; an unstated one leaves the blocks real and is NOT checked
    // (the real-block response sibling is OpenWork's row; default-on is the user's decision).
    const bool minimumCheckStated = opts.minimumCheck.value_or(false);
    s->realTRIMBlocks = opts.solid.responseQMeshes.empty() && !minimumCheckStated;
    if (minimumCheckStated && opts.solid.responseQMeshes.empty())
        policy::Report("Ansatz", "every Bloch block COMPLEX, TRIM ones included (the stated minimum check)", policy::Verdict::Choose,
                       "the orbital Hessian is built on the complex response face only (the real-block sibling is not built), so the check needs "
                       "complex blocks: a TRIM block that would run real runs complex (the same numbers to roundoff, a complex block's cost)");
    if (!opts.minimumCheck.has_value())
        policy::Report("MinimumCheckSolid", "NOT checked: a periodic run checks its minimum only when minimumCheck is stated", policy::Verdict::Choose,
                       "the check needs every Bloch block complex (the response face is complex-only; a real TRIM block has no response sibling "
                       "yet), which changes the run's blocks and pays the screen's cost, so an UNSTATED solid keeps its real TRIM blocks and "
                       "is not checked -- state minimumCheck true to check it (whether solids default to checked is a pending user decision)");
    if (!opts.solid.responseQMeshes.empty())
    {
        std::string qs;
        for (const ivec3_t& q : opts.solid.responseQMeshes)
            qs+=" ["+std::to_string(q.x)+","+std::to_string(q.y)+","+std::to_string(q.z)+"]";
        const std::string decided="every Bloch block COMPLEX, TRIM ones included (a linear response is planned on q-mesh"+qs+")";
        const std::string reason="the ansatz is decided once from k and q: a response's dD at q != 0 couples k to k+q through a complex "
                                 "phase, and the response face is complex-only at q = 0 too (route B, per-object typing, is a hub change)";
        policy::Report("Ansatz", decided, policy::Verdict::Choose, reason);
    }
    // THE MAGNETIC DECORATION (S3).  An imposition is only SHUBNIKOV if the factory is told which sites
    // carry which spin; without it an "imposed AFM" run star-averages under the SPATIAL group and the
    // order is erased.  ALWAYS STATED (siteSpins) on an imposed polarized run -- RequireStatedMagneticOrdering above
    // refused the run otherwise (R2.5, 2026-10-30: the seed-derived decoration is gone; with SeedStrategy::SAD it
    // labelled neutral O (2p4) magnetic and MnO AFM-II imposed a ferrimagnet, 12 Shubnikov ops, not 24).
    //   greyImposition -> {} DELIBERATELY: that arm is the erasure NEGATIVE CONTROL
    if (s->imposed && !opts.solid.greyImposition) s->spins = opts.spins;   // {} on an unpolarized run that states none
    s->decoration=s->spins;
    if (s->decoration.empty()) s->decoration.assign(lat.GetUnitCell().GetNumAtoms(), 0);
    ResolveStatedSubgroup(*s, lat);   // policy ImposedGroup: a stated subgroup's ops, or its refusal

    s->planeWave = opts.solid.orbitalBasis==RunOptions::Solid::OrbitalBasis::PlaneWave;
    const bool xcInvarianceDecided=ResolveQuadratureMeshInvariance(*s);   // policy QuadratureMeshInvariance: the free run's unstated quadratureMeshSymmetric
    // THE RASTER DEMANDS (C2 step 3, doc/GridEpsilonPlan.md §1): eps = 0 states them (the tolerances as given); a stated calibration
    // derives them here; otherwise the run's own pilot audit sizes them after its SCF (rastersResolved false: the pilot starts on the
    // ball's own rasters).  Stating a demand beside a target would be two answers to one question.
    {
        const BasisSet::Gaussian::GridAccuracy a=GridAccuracyOf(opts);   // refuses a negative accuracy
        const auto& t=opts.solid.tolerances;
        const bool stated = t.rasterX!=0.0 || t.vlocRasterX!=0.0 || t.xcRasterX!=0.0;
        if (stated && a.eps>0.0)
            policy::RefuseAs("AccuracyTarget", "solid.tolerances states a raster demand (rasterX / vlocRasterX / xcRasterX) beside an accuracy "
                                        "target, which derives them -- To fix this, please state accuracy 0 to give the rasters yourself, or drop them");
        if (!s->planeWave && a.eps>0.0)
        {
            if (a.cal.eta) {s->opts.solid.tolerances=a.Stated(t); s->rasterSource=SolidSetup::RasterSource::Calibration;}
            else       {s->rastersResolved=false;       s->rasterSource=SolidSetup::RasterSource::Pilot;}
            // V_loc long's routing tolerance from the same target (a STATED vlocEps is honoured, like a stated densityEcut)
            if (s->opts.solid.tolerances.vlocEps==0.0)
            {
                if (!(a.cal.vlocRoutingEta>0.0)) policy::RefuseAs("AccuracyTarget", "solid.accuracyCalibration.vlocRouting (delivered / bound) must be > 0 -- To fix this, please state a positive calibration");
                s->opts.solid.tolerances.vlocEps=a.VlocEps();
                s->opts.solid.tolerances.vlocEpsRigorous=a.RigorousVlocEps();   // the two pieces, report-only
                s->opts.solid.tolerances.vlocRoutingEta=a.cal.vlocRoutingEta;
            }
        }
        if (!(a.cal.rungGateC>=0.0)) policy::RefuseAs("AccuracyTarget", "solid.accuracyCalibration.rungGateC must be >= 0 (0 = no completion rung) -- To fix this, please state 0 or more");
        s->opts.solid.tolerances.rungGateC=a.cal.rungGateC;   // with or without a target: the ladder's gate is not derived from eps
        if (!(a.cal.relCutoffSafety>0.0)) policy::RefuseAs("AccuracyTarget", "solid.accuracyCalibration.relCutoffSafety (the pair->level rule's stiffness) must be > 0 -- To fix this, please state a positive value");
        s->opts.solid.tolerances.relCutoffSafety=a.cal.relCutoffSafety;   // nor is the pair rule's stiffness
    }
    if (s->planeWave)
    {
        // THE PLANE-WAVE FAMILY (OpenWork §2 PW-1).  The factory builds ONE Γ block and knows no symmetry, so
        // anything else is refused here rather than silently run as Γ / unimposed.
        assert(opts.solid.planeWaveEcut>0.0 && "RefuseUnrealizedRoutes refused a plane-wave run with no cutoff");
        if (lat.MakeKMesh(opts.solid.kShift).size()!=1 || opts.solid.kShift!=rvec3_t(0,0,0))
            policy::Refuse("PlaneWaveGammaOnly", "basis.family planeWave off Γ (a k-mesh or a kShift)",
                           "the plane-wave factory builds one Γ block so far -- state kmesh [1,1,1] and no kShift");
        // A MAGNETIC imposition is the (D_up, D_dn) pair projection on the one Γ block (PW_BasisSet, OpenWork §2 PW-5).  A
        // grey / spatial imposition would need the per-channel density star-average the plane-wave route does not have.
        const bool magnetic=std::any_of(s->spins.begin(), s->spins.end(), [](int v){return v!=0;});
        if (s->imposed && !magnetic)
            policy::Refuse("PlaneWaveMagneticOnly", "basis.family planeWave with an imposed grey / spatial group",
                           "the plane-wave route imposes only a MAGNETIC (Shubnikov) group so far -- state spins, or "
                           "imposeSymmetry false");
        // Plane waves ARE orthonormal: the default Cholesky would factor an identity S into two dense identity
        // factors per spin block.  A stated non-default ortho is obeyed (an A/B door).
        if (s->opts.ortho==qchem::Cholesky) s->opts.ortho=qchem::Orthonormal;
    }
    if (s->policy.QECompat()) ReportQECompat(*s);

    // DECISION 1 -- the XC quadrature.  Resolve Auto HERE, once, from facts about the run.  Downstream
    // consumers compare ==Becke, so an unresolved Auto would silently read as Uniform; resolving it at the
    // point the spec enters the Hamiltonian is what makes that impossible.
    // The XC-mesh route is a DECLARED CP2K deviation (RunPolicy::BeckeXC), resolved here beside the
    // imposition for the same reason: the policy belongs to the run, the sizing belongs to qcMesh.
    // A plane-wave run's Auto is its own FFT raster (QE's route): the sharpness gather prices Gaussians, and a
    // delta fit would collocate every PW at every mesh point.  A STATED grid is obeyed, as for GPW.
    // GEOMETRY-INDEPENDENT by construction: the sharpness is exponents (basis, PP) and the cell, never positions.
    if (s->planeWave && opts.quadratureMesh->cellKind==qcMesh::UnitCellKind::Auto)
        s->quadratureMesh = qcMesh::MeshParams{.cellKind=qcMesh::UnitCellKind::Uniform};
    else
    {
        // A GGA with the XC mesh UNSTATED: the code picks the route that samples grad rho, the Becke delta point route (GGA stage 3),
        // rather than make the user state it (CLAUDE.md priority 3, controller 2026-11-21); RouteSolidGradient reports the choice.
        qcMesh::MeshParams asked=*opts.quadratureMesh;
        // THE KIND STATED, THE RECIPE SIZED (RunOptions::quadratureMeshKindOnly, controller ruling 2026-11-26): the Becke route at its calibrated
        // recipe, which the pilot then climbs as it climbs an unstated mesh (the pilot's role reads the same flag).
        const bool beckeKindOnly = opts.quadratureMeshKindOnly && asked.cellKind==qcMesh::UnitCellKind::Becke && !s->planeWave;
        if (beckeKindOnly) asked=qcMesh::BeckeXCParams(asked.partition);   // the partition is not a size: it stays
        const bool gga=Hamiltonian::IsDFT(*opts.model) && Hamiltonian::ConsumesDensityGradient(Hamiltonian::ModelToXC(*opts.model));
        if (gga && !s->planeWave && asked.cellKind==qcMesh::UnitCellKind::Auto) {asked.cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke); s->ggaChoseBecke=true;}   // the default IS the Becke recipe under Auto
        const qcMesh::QuadratureMeshSharpness sharp=GatherSharpness(lat, *s->mol, *s->pp, s->InvariantQuadratureMesh());
        const bool planeWaveFit = opts.vxcFit==Hamiltonian::VxcFit::Auto || opts.vxcFit==Hamiltonian::VxcFit::PlaneWave;   // what a uniform route resolves to
        s->quadratureMesh = policy::ResolveQuadratureMesh(asked, sharp, s->policy.BeckeXC(), planeWaveFit);
        if (xcInvarianceDecided) ReportQuadratureMeshInvariance(*s, sharp);   // its row, with both meshes' point counts on the resolved recipe
        ResolveXCRoute(*s, asked, sharp, beckeKindOnly, opts.solid.images==BasisSet::Gaussian::CellImages::HomeCellOnly);   // selector A: an energy run with a pilot tries the uniform route first (policy SolidXCRoute)
        // ...AND SIZED FROM EPS (controller ruling 2026-11-21, pin 31): a pilot to come climbs this mesh as a geometry run's does, so it ENTERS at
        // the calibrated rung for the per-element target, not at the energy-calibrated (40, 29), which left NaF PBE 29 uHa short (L47 vs L65).
        const bool ggaBeckeSizedByEps = s->ggaChoseBecke || (gga && beckeKindOnly);
        if (ggaBeckeSizedByEps && !s->rastersResolved && opts.accuracy.eps>0.0 && s->quadratureMesh.cellKind==qcMesh::UnitCellKind::Becke)
        {
            s->quadratureMesh=qcMesh::BeckeEntryRung(s->quadratureMesh, opts.accuracy.Target(ClientConsumes::MatrixElements, lat.GetUnitCell().GetNumAtoms()),
                                             opts.solid.beckeLadder);
            std::cout<<"[XC grid choice] a GGA on the chosen Becke mesh: it enters at nR="<<s->quadratureMesh.nRadial<<" L="<<s->quadratureMesh.angularDegree
                     <<" (the calibrated rung for eps "<<opts.accuracy.eps<<" per matrix element); the pilot's climb sizes it from there"<<std::endl;
        }
    }
    // The Vxc product space's admission (pin 30), asked of the Hamiltonian's rule HERE, before the Hamiltonian is built: the
    // Factory would throw the same reason later, after the basis and its fits.
    RequireVxcAdmitted(*st, opts.vxcFit, s->quadratureMesh, "cell");
    {   // policy PartitionRadii: a size-adjusted partition needs every element's Bragg-Slater radius (the Becke mesh's and the site shares')
        std::vector<int> Z; for (const Site& a : st->Sites()) Z.push_back(a.Z);
        policy::RequirePartitionRadii(s->quadratureMesh, Z);
        policy::PeriodicPartitionCost(s->quadratureMesh);   // WARN AND RUN: a size adjustment widens the image gather
    }
    RouteSolidGradient(opts, s->quadratureMesh, s->imposed, s->ggaChoseBecke);   // a GGA: the Becke delta point route, the uniform raster, or a named refusal
    {   // the rho axis, on the fit the Hamiltonian RESOLVES (Ham_PW_DFT: Auto -> Delta on a Becke mesh, else the plane-wave fit)
        using Hamiltonian::VxcFit;
        const bool becke=s->quadratureMesh.cellKind==qcMesh::UnitCellKind::Becke;
        const VxcFit fit= opts.vxcFit==VxcFit::Auto ? (becke ? VxcFit::Delta : VxcFit::PlaneWave) : opts.vxcFit;
        ReportSolidXCRho(fit, opts.xcRho, s->planeWave, becke);
        s->xcMeshBuilt = becke || fit!=VxcFit::PlaneWave;   // the plane-wave fit on a uniform route samples L0's raster: no mesh
        // THE RASTER'S FIELDS (policy RasterRouting): which terms the GPW raster gathers decides the pair routing's field floor.
        if (!s->planeWave) ResolveRasterRouting(*s, opts.vxcFit);
    }
    ResolveInvariantAngularRule(*s);   // policy InvariantAngularRule: an invariant Becke mesh's angular rule, said

    // DECISION 2 -- the spin bookkeeping.  multiplicity -> (nUp,nDown), with the parity check that catches
    // a singlet asked of an odd electron count BEFORE integer division silently empties a channel.
    const int nel  = s->Ne;   // the RESOLVED count (above)
    s->opts.spin = ResolveSpinGroup(opts.spin, opts.multiplicity);   // THE rule, every structure (R6), resolved in place
    std::tie(s->nUp, s->nDown)=SpinChannelCounts(opts, nel);
    // A partial eigensolve must leave EMPTY bands above the fuller channel (smearing and the gap need them).
    // The partial eigensolve is built for an ORTHONORMAL basis only (LASolver::Factory, which keeps a guard): decided here, with its row
    // (OOD-SOLID G5 (c): the library's throw was the only refusal, reachable from a deck with no row).
    if (opts.solid.numBands>0 && s->opts.ortho!=qchem::Orthonormal)
        policy::RefuseAs("NumBands", "solid.numBands "+std::to_string(opts.solid.numBands)+" asks a partial eigensolve, which is built for an "
                                    "orthonormal basis (ortho Orthonormal: a plane-wave basis) only, and this run solves with ortho "
                                    +std::string(s->opts.ortho==qchem::Cholesky ? "Cholesky" : "other than Orthonormal")
                                    +" -- To fix this, please state numBands 0 (every band), or a plane-wave basis (basis.family planeWave)");
    if (opts.solid.numBands>0 && opts.solid.numBands<=size_t(s->nUp))
        policy::RefuseAs("NumBands", "solid.numBands "+std::to_string(opts.solid.numBands)+" must exceed the larger spin channel's "
                                    +std::to_string(s->nUp)+" electrons -- To fix this, please state more bands, or 0 for every band");
    return s;
}

const char* RasterSourceName(SolidSetup::RasterSource r)
{
    using R=SolidSetup::RasterSource;
    switch (r)
    {
        case R::Stated:       return "stated";
        case R::Calibration:  return "calibration";
        case R::Pilot:        return "pilot";
        case R::SavedState:   return "savedState";
        case R::Conditioning: return "conditioning";
    }
    return "?";
}


std::shared_ptr<SolidSetup> SolidSetup::Regridded(const GridEdit& edit) const
{
    // Every check here guards a CALLER (the pilot, a restart, a factory), never a user's deck: a failure is a defect, so it throws.
    if (planeWave) throw std::logic_error("SolidSetup::Regridded: a plane-wave setup has no GPW raster to edit");
    if (edit.Empty()) throw std::logic_error("SolidSetup::Regridded: an empty grid edit ("+edit.why+")");
    auto s=std::make_shared<SolidSetup>(*this);
    std::ostringstream what;
    const char* sep="";
    if (edit.tolerances)
    {
        const BasisSet::Gaussian::GPWTolerances& t=*edit.tolerances;
        if (t.rasterX<0.0 || t.vlocRasterX<0.0 || t.xcRasterX<0.0)
            throw std::logic_error("SolidSetup::Regridded: a negative raster demand ("+edit.why+")");
        const auto& h=opts.solid.tolerances;
        if (t.pairRoutingEps!=h.pairRoutingEps || t.imageTailEps!=h.imageTailEps || t.screenEps!=h.screenEps || t.densityEps!=h.densityEps)
            throw std::logic_error("SolidSetup::Regridded: the pair routing, the image-tail screen and the magnitude screens are BOUND on the basis, so a grid edit cannot "
                                   "move them -- re-derive them for a client with ForClient ("+edit.why+")");
        if (t.rasterX!=h.rasterX || t.vlocRasterX!=h.vlocRasterX || t.xcRasterX!=h.xcRasterX)
        {
            what<<sep<<"rasters x(density, V_long, XC L0) ("<<h.rasterX<<", "<<h.vlocRasterX<<", "<<h.xcRasterX<<") -> ("
                <<t.rasterX<<", "<<t.vlocRasterX<<", "<<t.xcRasterX<<")";
            sep="; ";
        }
        s->opts.solid.tolerances=t;
    }
    if (edit.source && *edit.source!=rasterSource)
    {
        what<<sep<<"raster source "<<RasterSourceName(rasterSource)<<" -> "<<RasterSourceName(*edit.source); sep="; ";
        s->rasterSource=*edit.source;
    }
    if (edit.cutoffFactor)
    {
        if (opts.solid.densityEcut>0.0)
            throw std::logic_error("SolidSetup::Regridded: the density ball is STATED (densityEcut): an edit of cutoffFactor would override the user's ("+edit.why+")");
        if (!(*edit.cutoffFactor>0.0)) throw std::logic_error("SolidSetup::Regridded: a non-positive density ball ("+edit.why+")");
        if (*edit.cutoffFactor!=opts.solid.cutoffFactor.value()) {what<<sep<<"density ball cutoffFactor "<<opts.solid.cutoffFactor.value()<<" -> "<<*edit.cutoffFactor; sep="; ";}
        s->opts.solid.cutoffFactor=*edit.cutoffFactor;
    }
    if (edit.rastersResolved)
    {
        if (*edit.rastersResolved!=rastersResolved) {what<<sep<<(*edit.rastersResolved ? "rasters final" : "rasters to be measured"); sep="; ";}
        s->rastersResolved=*edit.rastersResolved;
    }
    // THE XC-MESH HALF, after the rasters and the ball (the order its callers patched in).
    if (edit.quadratureMesh)
    {
        auto name=[](const qcMesh::MeshParams& m)
        {
            std::ostringstream o;
            o<<(m.cellKind==qcMesh::UnitCellKind::Becke ? "Becke" : m.cellKind==qcMesh::UnitCellKind::Uniform ? "uniform" : "Auto")
             <<" (nR "<<m.nRadial<<", L "<<m.angularDegree<<")";
            return o.str();
        };
        if (!(*edit.quadratureMesh==quadratureMesh)) {what<<sep<<"XC mesh "<<name(quadratureMesh)<<" -> "<<name(*edit.quadratureMesh); sep="; ";}
        s->quadratureMesh=*edit.quadratureMesh;
    }
    if (edit.xcUniformFirst)
    {
        if (*edit.xcUniformFirst!=xcUniformFirst) {what<<sep<<(*edit.xcUniformFirst ? "uniform-first XC fallback on" : "no uniform-first XC fallback"); sep="; ";}
        s->xcUniformFirst=*edit.xcUniformFirst;
    }
    if (edit.reRoute)
    {
        what<<sep<<"the XC route re-routed on the edited mesh"; sep="; ";
        ResolveRasterRouting(*s, s->opts.vxcFit);
        ResolveInvariantAngularRule(*s);   // policy InvariantAngularRule: the switched-to Becke mesh, if invariant, says its angular rule
    }
    const std::string decided=what.str().empty() ? std::string("no grid change") : what.str();
    policy::Report("SetupRegrid", decided, policy::Verdict::Choose, edit.why);
    return s;
}

std::shared_ptr<const BasisSet::Real_BS> GaussianBasisRecipe::Make(const Structure& cell, const CellGeometry& box,
                                                                  const Pseudopotential::PseudopotentialSet& pp) const
{
    using namespace BasisSet::Gaussian;
    // D-BASIS-PP: the basis file's declared pseudopotential q per element must be the q this run's terms use.
    const auto species=pp.Species(cell);
    if (file.empty()) CheckPPProvenance(data, species); else CheckPPProvenance(file, species);
    {   // ... and the file must hold every element (the policy row names the bases that do), before anything is read from it
        const std::string name=file.empty() ? BasisName(data) : file;   // the deck's own word: the registered name, or the stated file
        RequireBasisCovers(file.empty() ? name+".bsd" : file, name, cell);
    }
    std::unique_ptr<BasisSet::Real_BS> built(file.empty() ? Factory(data, &cell, Engine::MnD, Angular::Cartesian, trim)
                                                          : FactoryFromFile(file, &cell, Engine::MnD, Angular::Cartesian, trim));
    // D-ENV-TOL option A: bind the run's pair-loop tolerances while the basis is still OURS and mutable -- before a view wraps it and
    // before anything computes from it (a MnD Cartesian basis can take them; anything else is a build defect, not an input).
    auto* bind=dynamic_cast<ToleranceBinding*>(built.get());
    if (!bind) throw std::logic_error("GaussianBasisRecipe::Make: the built basis cannot bind GPW tolerances (not a MnD Cartesian set)");
    bind->BindTolerances(tolerances);
    // The image-tail screen at this cell (policy ImageTailScreen, decided and reported by the setup; 0 = the pointwise floor).
    bind->BindImageScreen(box, tolerances.imageTailEps);
    std::shared_ptr<const BasisSet::Real_BS> b(std::move(built));
    if (angular==Angular::Spherical) b=PG_Spherical::MakeSphericalLatticeView(std::move(b));
    return b;
}

std::vector<Symmetry::SymOp> SolidSetup::KeptOps(const Lattice_3D& at) const
{
    if (!imposed) return {Symmetry::SymOp{Matrix3D<double>(1,0,0, 0,1,0, 0,0,1), rvec3_t(0,0,0)}};
    return DetectedOps(at);
}

std::vector<Symmetry::SymOp> SolidSetup::DetectedOps(const Lattice_3D& at) const
{
    std::vector<Symmetry::SymOp> ops;
    if (!spins.empty()) ops=at.ShubnikovOps(spins);
    else for (const auto& op : at.GetSpaceGroup().Ops()) ops.push_back({op.W, op.tau});
    if (!subgroupW.empty())   // a STATED subgroup: the detected ops it lists (its spin-preserving ones), as every imposition keeps
        std::erase_if(ops, [&](const Symmetry::SymOp& op)
        {
            if (op.sigma!=Symmetry::SpinAction::None) return true;
            for (const auto& W : subgroupW)
            {
                bool same=true;
                for (int i=1;i<=3 && same;i++) for (int j=1;j<=3;j++) if (std::fabs(W(i,j)-op.W(i,j))>1e-6) { same=false; break; }
                if (same) return false;
            }
            return true;
        });
    return ops;
}

//! The recipe with its trim cleared: the basis every what-if question starts from.
static GaussianBasisRecipe Untrimmed(const std::optional<GaussianBasisRecipe>& recipe, bool planeWave, const char* who)
{
    if (planeWave) throw std::invalid_argument(std::string(who)+": a plane-wave setup has no Gaussian LMultiplets to trim");
    if (!recipe)   throw std::invalid_argument(std::string(who)+": a setup from a pre-built basis has no recipe to clear the trim of");
    GaussianBasisRecipe bare=*recipe;
    bare.trim={};
    bare.autoTrim=false;
    return bare;
}

std::unique_ptr<BasisSet::Lattice::ContractionConditioning> SolidSetup::MakeContractionConditioning() const
{
    const GaussianBasisRecipe bare=Untrimmed(recipe, planeWave, "SolidSetup::MakeContractionConditioning");
    return std::make_unique<BasisSet::Lattice::ContractionConditioning>(lattice, MakeMeshMaker(lattice.GetUnitCell()), bare.Make(*structure, lattice.GetUnitCell(), *pp),
                                                                  BasisSet::Lattice::GPWParams{.images=opts.solid.images, .kShift=opts.solid.kShift, .rasterFields=rasterFields,
                                                                                              .tol=bare.tolerances,
                                                                                              .screener=BasisSet::Gaussian::MakeLatticeScreener(policy.DAwareScreen(), BasisSet::Gaussian::DensityEps(bare.tolerances)),
                                                                                              .streamFold=policy.StreamFold()});
}

BasisSet::Gaussian::LMultipletTrim SolidSetup::MakeVetTrim(double orthoTol) const
{
    const GaussianBasisRecipe bare=Untrimmed(recipe, planeWave, "SolidSetup::MakeVetTrim");
    if (!(orthoTol>0.0)) throw std::invalid_argument("SolidSetup::MakeVetTrim: an orthoTol > 0 to trim at -- at 0 it would drop nothing");
    const auto make=AutoTrimMake(bare, lattice, structure, *pp, opts, orthoTol);
    return BasisSet::Lattice::VetStageTrim(lattice, MakeMeshMaker(lattice.GetUnitCell()), make, {.images=opts.solid.images, .kShift=opts.solid.kShift, .tol=bare.tolerances}, orthoTol).trim;
}

} //namespace qchem
