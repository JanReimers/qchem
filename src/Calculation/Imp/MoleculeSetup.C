// File: Calculation/Imp/MoleculeSetup.C  The molecular run setup: every decision made ONCE, before a geometry point is built.
module qchem.MoleculeSetup;
import std.compat;
import qchem.Hamiltonian.Factory;   // the builder half (PPFunctionalChecks on a PP set, ConsumesDensityGradient): the interface imports only Model
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)

import qchem.PeriodicTable;   // thePeriodicTable (Z -> element symbol, for the PP lookup)
import qchem.Policy;          // policy::Refuse / Report: each policy files its row where it fires
import qchem.PartitionPolicy; // policy::RequirePartitionRadii: a size-adjusted partition needs every radius
import qchem.XCRhoPolicy;     // ReportXCRho: the XC ρ-axis decision
import qchem.ChargeDensity.AtomicDensity;   // HasAtomicDensity: the SAD seed's coverage
import qchem.SetupDecisions;  // the structure-neutral decisions (spin channels, seed, accelerator, Vxc admission), shared with SolidSetup
import qchem.BasisSet.Gaussian.Point.Factory; // Angular (the Coulomb route's size prediction)
import qchem.BasisSet.Gaussian.PG_Cart.SymmetryAdapt;   // DetectSortingGroup
import qchem.BasisSet.Gaussian.Point.BasisFiles; // BasisFileOfName: the basis name's file, for the coverage pre-flight
import qchem.BasisCoverage;   // RequireBasisCovers, BasisCovers, ElementsOf: a basis lacking an element is refused before anything is built
import qchem.PPBasisCorePolicy;   // ReportPPBasisCoreMismatch: a basis describing the core its PP removed (WARN)
import qchem.KindDefaultsPolicy;    // ReportKindDefaults: each unstated option the molecule fills, named
import qchem.BasisKindPolicy;     // JudgeBasisKind: the KIND the basis file states, judged against the run
import qchem.GeneratedFitPolicy;   // policy GeneratedCoulombFit: a generated fit set's settings from the accuracy
import qchem.IntegralEnginePolicy;   // policy IntegralEngines: every group of integrals the run uses has an engine
import qchem.CoulombRoutePolicy;   // policy CoulombRoute: the molecular Hartree route's cost heuristic and its calibration
import qchem.ERI4MemoryPolicy;     // PredictERI4Bytes / CountERI4Bytes: the exact-J tensor's count
import qchem.AuditFootprint;       // QueryMemoryBudget: the deterministic RAM the exact-J tensor is judged against
import qchem.Reporting;            // report::json: the candidates' detail
import qchem.MeshFactory;   // StructureMeshMaker<S>: each geometry point's mesh maker, typed where S is known (V-MESH-FACTORY)
import qchem.StatedOccupationPolicy;   // policy StatedOccupations: a stated per-irrep fill
import qchem.Symmetry.Molecule.SymmetryAxes;   // how far the atoms are from that group
import qchem.Symmetry.Molecule.SortingGroup;   // its D2h-type subgroup, the ops the mesh is made invariant under

namespace qchem
{

// THE HYBRID (policy Hybrid; V-HAM-COMPOSE step 3, lane S 2026-11-26; GGA hybrids 2026-11-29): xc.exactExchange a builds a*K_HF + (1-a)*E_x^DFT
// + E_c^DFT -- the DFT term with its exchange part scaled inside the one composite (LDA or GGA), and a*K beside it (the mixer term).  A HYBRID
// MODEL (PBE0) carries its own a: unstated, the model's a is written into the options here, so everything downstream (the ERI4 RAM row, the
// factory) reads ONE a; stated, it must be the model's (PBE0 at another a is a different functional: state model PBE with that a).  REFUSED
// where the combination has no meaning: a outside (0,1]; a model whose exchange is already exact or absent; a model with no SEPARATE exchange
// part to scale (PADE, one exchange-correlation formula).  The ERI4 RAM row is the HF one (MoleculeCalculation: policy ERI4Memory), which
// counts both tensors although a hybrid with a fitted J reads only K's -- conservative.
static void ResolveHybrid(RunOptions& o)
{
    const Hamiltonian::Model m=*o.model;
    const std::string name=Hamiltonian::Name(m);
    const double modelsOwnA = Hamiltonian::IsDFT(m) ? Hamiltonian::ModelToXC(m).exactExchange : 0.0;
    if (modelsOwnA!=0.0)
    {
        if (o.exactExchange && *o.exactExchange!=modelsOwnA)
            policy::Refuse("Hybrid", std::format("xc.exactExchange {} stated on {}, whose own a is {}", *o.exactExchange, name, modelsOwnA),
                           "the model names its exact-exchange fraction -- drop the key, or state its semilocal parent (PBE0 -> PBE) with that a");
        o.exactExchange=modelsOwnA;
    }
    if (!o.exactExchange) return;
    const double a=*o.exactExchange;
    if (!(a>0.0 && a<=1.0))
        policy::Refuse("Hybrid", std::format("xc.exactExchange {} is outside (0, 1]", a),
                       "a is the fraction of exact exchange: 0 is pure DFT (drop the key), 1 all exact exchange");
    if (!Hamiltonian::IsDFT(m))
        policy::Refuse("Hybrid", "xc.exactExchange stated on the "+name+" model",
                       "a hybrid mixes exact exchange into a DENSITY model's exchange; "+name+" has no DFT exchange to mix -- drop the key, or state a DFT model");
    if (m==Hamiltonian::Model::PADE)
        policy::Refuse("Hybrid", "xc.exactExchange stated on PADE",
                       "PADE (Teter 93) is ONE exchange-correlation formula with no separate exchange part to scale by 1-a -- state model LDA");
    policy::Report("Hybrid", std::format("hybrid exchange: {} K_HF + {} E_x^{} + E_c", a, 1.0-a, name), policy::Verdict::Choose,
                   std::string(modelsOwnA!=0.0 ? "the model's own a" : "xc.exactExchange stated")+": the DFT term's exchange part scaled by 1-a inside its one composite, the exact exchange a*K beside it; "
                   "K builds the HF ERI4 tensors (policy ERI4Memory)");
}

// THE MOLECULE'S VIEW OF THE ONE OPTIONS TREE: its per-kind defaults (each a `policy` row) and its refusals of what it does not consume.
RunOptions MoleculeOptions(const RunOptions& asked)
{
    RunOptions o=asked;
    const RunOptions def;
    auto refuse=[](const std::string& what, const std::string& why)
    { policy::Refuse("ForeignOption", what+" stated for a MOLECULE", why); };
    if (asked.dispersion!=def.dispersion)
        refuse("dispersion "+Hamiltonian::Name(asked.dispersion), "the D3 term is wired into the SOLID Hamiltonian only so far (OpenWork §2 D3 row) -- drop it");
    if (asked.ldaCorrelation)
        refuse("xc.ldaCorrelation", "the LDA correlation option is wired into the SOLID route only so far (policy.qeCompat, doc/Records/QECompatInventory.md) "
                                    "-- drop it");
    if (!(asked.atom==def.atom))   refuse("the `atom` block", "it holds the radial atom's options (its exponent pool, its pseudo-atom) -- drop it");
    if (!asked.solid.hubbard.empty())   // the GUI's copy (lane G's survey #17) named it; so does the library (OOD-SOLID G5 (b))
        refuse("DFT+U (solid.hubbard)", "the Hubbard +U term is built on the periodic Hamiltonian only (no molecular DFT+U yet) -- "
                                        "To fix this, please drop solid.hubbard, or run the system as a cell (a structure with a lattice)");
    if (!(asked.solid==def.solid))
        refuse("the `solid` block", "it holds periodic-only options a molecule cannot run -- To fix this, please drop it");
    if (asked.Nelec!=0)     refuse("Nelec", "a molecule counts its electrons from the structure and its charge -- drop it");
    if (asked.charge!=0)    refuse("charge", "a molecule's charge is its structure's -- state it on the structure");
    // `spins` is accepted: it seeds an unpolarized state restored into a polarized run (policy SpinWiden); a run that widens nothing
    // refuses it there (Calculation::JudgeRestart) or at its cold door (MoleculeCalculation::Prepare).
    if (asked.generatedFit.AnyStated())   // the block names its set: the one the run makes
    {
        const std::string& named=asked.coulomb.auxBasis;
        if (!named.empty() && named!=kGeneratedCoulombFit)
            policy::Refuse("GeneratedCoulombFit", "coulomb.generated beside coulomb.auxBasis \""+named+"\"",
                           "the block sets how a fit set is made from the orbital basis, and that file is read as it is -- To fix this, please drop one of "
                           "the two");
        o.coulomb.auxBasis=kGeneratedCoulombFit;
    }
    if (asked.snapToSymmetry!=def.snapToSymmetry)
        refuse("snapToSymmetry", "a molecule's geometry is used as stated; only a solid is snapped to its group so far");
    std::vector<policy::KindDefault> filled;
    if (!o.model)
    {
        o.model=kMoleculeDefaultModel;
        filled.push_back({"model", Hamiltonian::Name(kMoleculeDefaultModel), "a molecule's default hybrid (user ruling 2026-11; gated against PySCF)"});
    }
    if (!o.pp)
    {
        o.pp=std::string();
        filled.push_back({"pp", "all-electron", "a molecule keeps its core unless it states a pseudopotential set"});
    }
    if (!o.quadratureMesh)
    {
        o.quadratureMesh=kMolecularMeshDefault;
        filled.push_back({"mesh", "Becke MHL x Lebedev", "both counts unstated: the mesh climbs to eps from its entry rung"});
    }
    if (!o.molecule.engine)
    {
        o.molecule.engine=kMoleculeDefaultEngine;
        filled.push_back({"basis.engine", "LibCint", "the faster engine; both give a molecule's energy to roundoff (user ruling 2027-01-01)"});
    }
    policy::ReportKindDefaults("molecule", filled);
    if (o.quadratureMesh) RefuseUntabulatedAngularRule(*o.quadratureMesh, "molecule");   // policy AngularRule
    ResolveHybrid(o);
    return o;
}

// THE COULOMB FIT (policy CoulombFit; OpenWork "The Coulomb-fit default is a hidden policy", lane S 2026-11-21/22).  A density model's
// Hartree route and, on the Auxiliary route, WHICH Gaussian fit basis are policies: before this row A1 was hard-wired in the orbital
// families (PG_Cart / PG_Spherical CreateCDFitBasisSet read A1_coul.bsd), against "policies live only in the policy layer".
// USER RULING 2026-11-22 ("Yes, δ default"):
//  - an unstated route is DELTA (rho on the XC mesh, radial Poisson) for every Gaussian orbital basis: the one route that meets eps.
//    Measured (lane-s-CoulombFit-step3.md): the DGauss fits miss eps on every molecule tried, DGauss's own all-electron dzvp included --
//    A1 0.4-5 mHa, A2 0.08-1.2 mHa on Cartesian orbitals, up to 0.1 Ha on spherical ones (H2S) -- while delta is 0.4 uHa from PySCF's
//    exact J (OH-).  Its price is the mesh climb its mesh-borne Hartree needs: 2.2x (TeF6) to 8.6x (SF6) an A fit's wall.
//  - Auxiliary stated without a file takes A2 (kMolecularCoulombFitDefault), the best Gaussian fit measured; where A2 does not cover the
//    structure (it stops at Zn and has no K, Ca) A1 (H-Te) instead, said so.
//  - any stated file runs, on Cartesian or spherical orbitals; MoleculeCalculation's CoulombFitResidual check WARNs when it misses eps.
// MoleculeCalculation builds a named fit into the run's CoulombFitSlot before the first Hamiltonian asks.
constexpr const char* kMolecularCoulombFitDefault ="A2_coul";
constexpr const char* kMolecularCoulombFitFallback="A1_coul";
//! The Vxc fit file of xc.fit Auxiliary: DGauss A1.  No deck key names another.
constexpr const char* kMolecularVxcFit="A1_exch";

//! What the route heuristic counts (policy CoulombRoute): the orbital basis file and its angular form, the mesh's entry rung, all-electron or not.
struct RouteSizes { std::string bsdFile; bool spherical=false; int nRadial=0, angularDegree=0; bool allElectron=true; };

//! THE COULOMB-ROUTE HEURISTIC's door (policy CoulombRoute, src/Calculation/CoulombRoutePolicy.C): the counts from the basis FILE (no basis is
//! built yet: one block, so the exact-J count is an upper bound on a symmetry-blocked run's) and the entry mesh, the calibration's pick, and
//! the row with every candidate.  Sets \a c to the pick.
static void ChooseCoulombRoute(Hamiltonian::CoulombRoute& c, const Structure& point, const RouteSizes& z)
{
    using CF=Hamiltonian::CoulombFit;
    policy::CoulombRouteInputs in;
    size_t N=0; int Zmax=0; size_t atoms=0;
    point.ForEachSite([&](int Z, const auto&, bool){ N+=CountBasisFunctions(z.bsdFile, Z, z.spherical); Zmax=std::max(Zmax,Z); atoms++; });
    in.blockSizes={N};
    const double L=z.angularDegree;
    in.meshPoints=double(atoms)*z.nRadial*(L+1.0)*(L+1.0)/3.0;   // predicted: a Lebedev rule of degree L has about (L+1)^2/3 points
    in.allElectron=z.allElectron; in.Zmax=Zmax;
    in.exactBytes=policy::PredictERI4Bytes(in.blockSizes, policy::ERI4Tensors::DirectOnly).high;
    // The DETERMINISTIC budget (QueryMemoryBudget: the nearest cgroup limit, else MemTotal), never the live figure: this choice changes the
    // numbers, so the same deck must pick the same route whatever else the box is running (controller 2026-11-27).
    const MemoryBudget budget=QueryMemoryBudget();
    in.availableBytes=budget.bytes;
    const policy::CoulombRouteCalibration& cal=policy::kCoulombRouteCalibration;
    const policy::CoulombRouteChoice pick=policy::PredictRouteCosts(in, policy::CountERI4Bytes(in.blockSizes, policy::ERI4Tensors::DirectOnly), cal);
    qchem::report::json cands=qchem::report::json::array();
    for (const auto& x : pick.candidates)
        cands.push_back({{"route",x.name},{"predictedOps",x.ops},{"predictedSeconds",x.seconds},{"predictedBytes",x.bytes},
                         {"eligible",x.eligible},{"whyNot",x.whyNot}});
    const qchem::report::json detail={{"candidates",cands},{"functions",N},{"meshPointsEntry",in.meshPoints},{"Zmax",Zmax},
        {"allElectron",in.allElectron},{"budgetBytes",in.availableBytes},{"budgetSource",budget.source},
        {"calibration",{{"secondsPerReferenceOp",cal.secondsPerReferenceOp},
                        {"quartetBuildRatio",cal.quartetBuildRatio},{"quartetBuildRatioStatus",cal.quartetBuildRatioMeasured ? "measured" : "uncalibrated"},
                        {"xcPerMeshPoint",cal.xcPerMeshPoint},{"poissonPerMeshPoint",cal.poissonPerMeshPoint},{"poissonMeshGrowth",cal.poissonMeshGrowth},
                        {"iterationsGuess",cal.iterationsGuess},{"poissonAllElectronZCeiling",cal.poissonAllElectronZCeiling},
                        {"exactRamFraction",cal.exactRamFraction},{"record","src/Calculation/CoulombRoutePolicy.C (Q2, busy box)"}}}};
    const bool exact=pick.route==policy::PickedCoulombRoute::Exact;
    const auto& chosen=pick.candidates[exact ? 0 : 1];
    if (exact) c.route=Hamiltonian::HartreeRoute::Exact;
    else { c.route=Hamiltonian::HartreeRoute::Fit; c.fit=CF::Delta; }
    std::string costs;
    for (size_t i=0;i<2;i++) costs+=(i ? ", " : "")+pick.candidates[i].name+" ~"+std::to_string(int(std::lround(pick.candidates[i].seconds)))+" s"
                                    +(pick.candidates[i].eligible ? "" : " (not eligible: "+pick.candidates[i].whyNot+")");
    policy::Report("CoulombRoute", "the Hartree term: "+chosen.name+", the heuristic's pick (no route stated)",
                   pick.warn ? policy::Verdict::Warn : policy::Verdict::Choose,
                   pick.why+"; predicted "+costs+" (build ratio uncalibrated: "+std::string(cal.quartetBuildRatioMeasured ? "no" : "yes")
                   +"); state coulomb.route Exact or coulomb.fit Delta / Auxiliary to choose",
                   policy::Cost{.wallSeconds=chosen.seconds, .memoryBytes=exact ? std::optional<double>(chosen.bytes) : std::nullopt}, detail);
}

static void ResolveCoulombFit(Hamiltonian::CoulombRoute& c, const Structure& point, bool densityModel, const RouteSizes& sizes)
{
    using CF=Hamiltonian::CoulombFit;
    const std::string stated=c.auxBasis;
    // HARTREE-FOCK (V-HAM-COMPOSE step 2, controller ruling 2026-11-25): its J is the exact four-centre one unless a Gaussian fit is stated,
    // which makes the run RI-J HF (a fitted J, the exchange exact) and resolves as a density model's Auxiliary fit does below.
    const bool gaussianFitStated=c.fit==CF::Auxiliary || !stated.empty()
                              || c.metric!=Hamiltonian::CoulombMetric::Auto || c.constraint!=Hamiltonian::ChargeConstraint::Auto;
    if (!densityModel)
    {
        if (c.solver!=Hamiltonian::CoulombSolver::Auto)
            policy::Refuse("CoulombSolverUnused", "coulomb.solver stated on a Hartree-Fock run",
                           "the solvers are the δ route's, which an HF run does not take -- drop coulomb.solver (state coulomb.fit Auxiliary for RI-J HF)");
        if (c.route!=Hamiltonian::HartreeRoute::Auto)
            policy::Refuse("CoulombRouteUnused", "coulomb.route stated on a Hartree-Fock run",
                           "HF's J is already the exact four-centre one; the key chooses a density model's Hartree -- drop coulomb.route");
        if (c.fit==CF::Delta || c.fit==CF::Multipole)
            policy::Refuse("CoulombRouteForHF", std::string("coulomb.fit ")+(c.fit==CF::Delta ? "Delta" : "Multipole")+" on a Hartree-Fock run",
                           "that route puts rho on the XC mesh, and an HF run sizes no mesh -- state coulomb.fit Auxiliary for RI-J HF, or drop coulomb.fit "
                           "for the exact J");
        if (!gaussianFitStated) { c.route=Hamiltonian::HartreeRoute::Exact; return; }   // the model's own J: no choice was made, nothing to report
        c.route=Hamiltonian::HartreeRoute::Fit;   // RI-J HF: the stated fit, resolved below
    }
    if (c.route==Hamiltonian::HartreeRoute::Exact)   // AdmitCoulomb refused every fit key beside it; the cost row is MoleculeCalculation's (ExactCoulomb)
    {
        policy::Report("CoulombFit", "the Hartree term: exact-J DFT (the four-centre J), as stated", policy::Verdict::Choose,
                       "coulomb.route Exact: HF's J in the density model, no fit, the accuracy oracle of the fitted routes (Q2)");
        return;
    }
    // THE HEURISTIC (policy CoulombRoute, user 2026-11-27): a density model with NOTHING about its Hartree stated gets the predicted
    // cheapest route that meets eps.  A stated route or fit key is honoured below as before.
    const bool anyFitKey=c.fit!=CF::Auto || !stated.empty() || c.metric!=Hamiltonian::CoulombMetric::Auto
                      || c.constraint!=Hamiltonian::ChargeConstraint::Auto || c.solver!=Hamiltonian::CoulombSolver::Auto
                      || c.lMax!=0 || c.nRadial!=0;   // a stated Hartree grid (lMax, nRadial) is a statement about a fit
    if (c.route==Hamiltonian::HartreeRoute::Auto && !anyFitKey) { ChooseCoulombRoute(c, point, sizes); return; }
    c.route=Hamiltonian::HartreeRoute::Fit;   // a fit key or route Fit stated: the fit resolution below
    if (c.fit==CF::Delta || c.fit==CF::Multipole)
    {
        if (!stated.empty())
            policy::Refuse("CoulombAuxBasisUnused", "coulomb.auxBasis \""+stated+"\" on the "+(c.fit==CF::Delta ? "Delta" : "Multipole")+" Hartree route",
                           "that route puts rho on the XC mesh and has no fit basis -- drop coulomb.auxBasis, or state coulomb.fit Auxiliary");
        // THE MULTIPOLE HARTREE IS AN EXPERT ROUTE (user ruling 2026-12-08, "Multipole. b) expert option", after the multipole plan's
        // step 4): a deck may state it and it runs as stated, but it is never a default and the route heuristic never picks it (it is
        // not among ChooseCoulombRoute's candidates).  The run says so, with what step 4 measured against delta, the default fitted route.
        if (c.fit==CF::Multipole)
            policy::Report("CoulombFit", "the Hartree term: site multipoles (an EXPERT route, as stated)", policy::Verdict::Choose,
                           "coulomb.fit Multipole is an expert option, never a default (user ruling 2026-12-08): it reaches exact J jointly with "
                           "delta in (Hartree nRadial, lMax), at 1.3-12x delta's wall for equal accuracy (TeF6 / SF6 / water, "
                           "doc/Records/MultipoleHartreeTrial.md step 4); drop coulomb.fit for the default route");
        return;
    }
    // A stated fit axis (V-FIT-AXES) implies the Gaussian route, as a stated fit file does: only that fit has the axes to choose.
    const bool axesStated=c.metric!=Hamiltonian::CoulombMetric::Auto || c.constraint!=Hamiltonian::ChargeConstraint::Auto;
    if (c.fit==CF::Auto && stated.empty() && !axesStated)
    {
        c.fit=CF::Delta;
        const bool analytic=c.solver==Hamiltonian::CoulombSolver::Analytic;
        policy::Report("CoulombFit", std::string("the Hartree term: delta (rho on the XC mesh, ")+(analytic ? "analytic (ij|delta), as stated)" : "radial Poisson)"),
                       policy::Verdict::Choose,
                       "coulomb.route Fit with no fit stated (or only coulomb.solver): the delta fit, the fitted route that meets eps -- the "
                       "DGauss fits are mHa low on every molecule measured; state coulomb.fit Auxiliary (A2) or coulomb.auxBasis for the faster fit");
        return;
    }
    const bool fitStated=c.fit==CF::Auxiliary;
    c.fit=CF::Auxiliary;
    // THE FIT AXES (V-FIT-AXES): unstated, Dunlap's fit -- the Coulomb metric, charge-constrained (AdmitCoulomb refused what is not built).
    if (c.metric==Hamiltonian::CoulombMetric::Auto)        c.metric=Hamiltonian::CoulombMetric::Coulomb;
    if (c.constraint==Hamiltonian::ChargeConstraint::Auto) c.constraint=Hamiltonian::ChargeConstraint::Charge;
    const std::string axes=std::string(" (Coulomb metric, ")+(c.constraint==Hamiltonian::ChargeConstraint::Charge ? "charge-constrained" : "unconstrained")
                           +(axesStated ? ", as stated)" : ": the Dunlap default; state coulomb.constraint None for the plain fit)");
    auto uncovered=[&](const std::string& file)
    {
        std::string missing;
        for (int Z : ElementsOf(point)) if (!BasisCovers(file, Z)) missing+=(missing.empty() ? "" : ", ")+thePeriodicTable().GetSymbol(Z);
        return missing;
    };
    std::string fallbackWhy;
    if (stated.empty())
    {
        c.auxBasis=kMolecularCoulombFitDefault;
        if (const std::string m=uncovered(c.auxBasis+".bsd"); !m.empty())
        {
            fallbackWhy="A2 has no block for "+m+", so A1 (H-Te) instead";
            c.auxBasis=kMolecularCoulombFitFallback;
        }
    }
    const bool generated=c.auxBasis==kGeneratedCoulombFit;   // made from the orbital basis: no file to find or to cover the elements
    const std::string file=c.auxBasis+".bsd";
    if (!generated && !std::filesystem::is_regular_file(BasisSet::Gaussian::BasisFile(file)))
    {
        std::string fits;
        for (const std::string& n : BasisSet::Gaussian::BasisNames())
            if (n.size()>5 && n.substr(n.size()-5)=="_coul") fits+=(fits.empty() ? "" : ", ")+n;
        policy::Refuse("CoulombAuxBasisUnknown", "coulomb.auxBasis \""+c.auxBasis+"\": no "+file+" in the basis data directory",
                       "state a Coulomb fit file by its stem: "+fits+"; or \"generated\", made from the orbital basis");
    }
    if (const std::string missing=generated ? std::string() : uncovered(file); !missing.empty())
        policy::Refuse("CoulombAuxBasisCoverage", "Coulomb fit basis "+c.auxBasis+" has no block for "+missing,
                       std::string(stated.empty() ? "neither A2 nor A1 (H-Te) covers this structure" : "the stated fit does not cover this structure")
                       +" -- state coulomb.fit Delta (rho on the XC mesh, every element), or a fit file that covers it");
    // RI-J HF always reports its row, so the literature name is on every such run (controller ruling 2026-11-25).
    const std::string hfName=densityModel ? "" : "RI-J HF (a fitted J, the exchange exact): ";
    if (!stated.empty() && fitStated && densityModel) return;   // fit and file stated: as asked, nothing decided (unstated axes are the long-standing Dunlap default)
    const std::string route = fitStated ? "" : (stated.empty() ? "a stated fit axis implies the Auxiliary route; " : "coulomb.auxBasis stated: its route is the Auxiliary fit; ");
    policy::Report("CoulombFit", hfName+"the Hartree term: a Gaussian density fit on "+c.auxBasis+axes, policy::Verdict::Choose,
                   route+(stated.empty()
                     ? "no fit file stated: the fastest-good fit, DGauss A2 (user ruling 2026-11-22)"
                       +(fallbackWhy.empty() ? std::string() : " -- "+fallbackWhy)+"; its residual is checked against eps (CoulombFitResidual)"
                     : generated ? std::string("made from the orbital basis, as stated") : "the stated file "+c.auxBasis));
}

//! A GENERATED FIT SET's settings (policy GeneratedCoulombFit), once the route is known to use one: what cannot be made is refused here, before
//! anything is built.
static void ResolveGeneratedCoulombFit(RunOptions& o, const BasisSet::Gaussian::IntegralHandles& integrals)
{
    if (!Hamiltonian::UsesCoulombFitBasis(o.coulomb) || o.coulomb.auxBasis!=kGeneratedCoulombFit) return;
    o.generatedFit=policy::ResolveGeneratedFit(o.generatedFit, o.accuracy.eps, integrals.MaxCoulombFitL());
}

//! WHICH FILE an Auxiliary Vxc fit is read from (policy VxcFitSet): named here, so no library chooses one.  Empty for every other fit.
static std::string ResolveVxcFitFile(const RunOptions& o, const Structure& point)
{
    if (!Hamiltonian::IsDFT(*o.model) || o.vxcFit!=BasisSet::VxcFit::Auxiliary) return {};
    const std::string file=std::string(kMolecularVxcFit)+".bsd";
    const std::string missing=ElementsNotIn(file, point);
    if (!missing.empty())
        policy::Refuse("VxcFitSet", "xc.fit Auxiliary: the Vxc fit basis "+std::string(kMolecularVxcFit)+" has no block for "+missing,
                       "To fix this, please state xc.fit Delta, which needs no fit basis (the default)");
    policy::Report("VxcFitSet", "the Vxc fit's functions: "+std::string(kMolecularVxcFit), policy::Verdict::Choose, "xc.fit Auxiliary stated: a run's Gaussian Vxc fit is always this set");
    return kMolecularVxcFit;
}

//! A group stated to come from an engine that has none is refused, whether the run reads it or not (policy IntegralEngines).
static void RequireStatedEnginesProvide(const BasisSet::Gaussian::EngineChoice& choice)
{
    for (const auto& [group, engine] : choice.groups)
        if (!BasisSet::Gaussian::MakeIntegrals(engine).Engines().contains(group))
            policy::Refuse("IntegralEngines", "the "+BasisSet::Gaussian::GroupName(group)+" integrals stated for an engine without them",
                           "that engine computes no "+BasisSet::Gaussian::GroupName(group)+" integrals -- To fix this, please state another engine for them in basis.engine");
}

//! The groups of integrals a molecule with these RESOLVED options reads from its basis set.
static std::vector<policy::IntegralNeed> IntegralsRead(const RunOptions& o)
{
    using enum BasisSet::Gaussian::IntegralGroup;
    std::vector<policy::IntegralNeed> r{{OneElectron, "every run"}};
    const bool hartreeFock  = *o.model==Hamiltonian::Model::HF || *o.model==Hamiltonian::Model::DHF;
    const bool density      = Hamiltonian::IsDFT(*o.model);
    const bool exactHartree = density && o.coulomb.route==Hamiltonian::HartreeRoute::Exact;
    if (hartreeFock)                                r.push_back({FourCentre, "Hartree-Fock's exact exchange"});
    if (o.exactExchange)                            r.push_back({FourCentre, "a hybrid's exact exchange"});
    if (exactHartree)                               r.push_back({FourCentre, "the exact Hartree term (coulomb.route Exact)"});
    if (Hamiltonian::UsesCoulombFitBasis(o.coulomb))
    {
        r.push_back({TwoCentre,   "a Gaussian Coulomb fit"});
        r.push_back({ThreeCentre, "a Gaussian Coulomb fit"});
    }
    if (density && o.vxcFit==BasisSet::VxcFit::Auxiliary) r.push_back({ThreeCentre, "a Gaussian Vxc fit (xc.fit Auxiliary)"});
    if (o.coulomb.solver==Hamiltonian::CoulombSolver::Analytic) r.push_back({PointCoulomb, "the analytic Hartree potential (coulomb.solver Analytic)"});
    if (!o.pp->empty())                             r.push_back({Pseudopotential, "a pseudopotential"});
    return r;
}

// THE DOORS (as SolidSetup's): Admit for user input, Resolve its throwing twin for code that states its own options.
Outcome<std::shared_ptr<const MoleculeSetup>, SetupRefusal> MoleculeSetup::Admit(const Molecule& st, const RunOptions& opts, const AcceleratorOptions& acc)
{
    return AdmitBy([&]{ return Resolve(st, opts, acc); });
}

// THE TYPED POINT BUILDER (V-MESH-FACTORY §8 step 2): made here, where the reference's concrete type S is known, so every geometry point
// is a copy of an S (never a Clone through the abstract face) and its mesh maker is StructureMeshMaker<S> over THAT point -- no cast.
// A pseudopotential run re-expresses the point as its VALENCE ions: each atom keeps its true species Z (so the PP lookup and the true
// geometry are intact) but ADDS the core charge Z-Zion (its own element, from the run's chosen set) to the net charge the site states,
// so GetNumElectrons() reports the Zion valence count minus the stated charge (OH- with GTH: 6 + 1 + 1), the count the EC + FittedVee
// charge constraint consume.
template <class S> static auto TypedPointBuilder(std::shared_ptr<const S> ref)
{
    return [ref](const std::vector<rvec3_t>* R, const Pseudopotential::PseudopotentialSet* pp)
    {
        auto point=std::make_shared<S>(*ref);
        if (R) point->MoveSites(*R);
        if (pp) point->AddNetCharges([pp](int Z){return double(Z - pp->Valence(thePeriodicTable().GetSymbol(Z)));});   // + the core Z - Zion: a stated ion stays one
        return MoleculeSetup::Point{point, std::make_shared<const StructureMeshMaker<S>>(point)};
    };
}

MoleculeSetup::Point MoleculeSetup::MakePoint() const
{
    Point p=itsPointBuilder(nullptr, pp ? &*pp : nullptr);
    p.imposedGroup=itsImposedGroup;
    p.meshSymmetry=MeshSymmetryAt(p, /*report*/false);
    return p;
}
MoleculeSetup::Point MoleculeSetup::MakePoint(const std::vector<rvec3_t>& R) const
{
    Point p=itsPointBuilder(&R, pp ? &*pp : nullptr);
    if (itsImposedGroup) p.imposedGroup=ImposedGroupAt(*p.structure);
    p.meshSymmetry=MeshSymmetryAt(p, /*report*/false);
    return p;
}

std::string MoleculeSetup::WholeGroupImposed() const
{
    return itsImposedGroup && !Symmetry::Molecule::IsSortingGroup(itsImposedGroup->Name()) ? itsImposedGroup->Name() : std::string();
}
void MoleculeSetup::RefuseUnderAWholeGroup(const std::string& what) const
{
    if (const std::string group=WholeGroupImposed(); !group.empty())
        policy::Refuse("WholeGroup", what+" with the whole group "+group+" imposed",
                       "it is not built yet for the blocks of such a group, where one block stands for several equal orbitals -- To fix this, please state one of the abelian "
                       "groups (C1, Ci, Cs, C2, C2h, C2v, D2, D2h) as the subgroup, or imposeSymmetry true, which takes the largest of them, or impose none");
}

Symmetry::Molecule::SortingGroup MoleculeSetup::ImposedGroupAt(const Structure& point) const
{
    using Symmetry::Molecule::SortingGroup;
    const SortingGroup&         reference=*itsImposedGroup;
    const Molecule              atoms(point);
    std::optional<int> highestL;
    if (reference.TurnsOfALine()) highestL=(*reference.TurnsOfALine()-1)/2;   // the highest l that the reference's group holds for
    Symmetry::Molecule::StatedGroup asked{reference.Name(), {}, {}, highestL};
    if (opts.subgroup) {asked.z=opts.subgroup->z; asked.x=opts.subgroup->x;}
    auto here=BasisSet::Gaussian::PG_Cart::DetectSortingGroup(atoms, asked, opts.symmetryTol);
    if (!here)
        throw std::invalid_argument("MoleculeSetup::MakePoint: at these positions the atoms no longer have the imposed group "+reference.Name()+": "+here.Error()
                                    +" -- step through a map given the group's operations (CartesianMap), or resolve a new setup without the symmetry");
    // Atoms that have gained symmetry on the way can offer the group on several axes.  The reference's are the ones that the irreps are named on.
    auto along=[](const rvec3_t& a, const rvec3_t& b) {return std::fabs(a*b)>1.0-1e-6;};
    const bool OnOtherAxesThanTheReference = !along(here.Value().AxisZ(), reference.AxisZ()) || !along(here.Value().AxisX(), reference.AxisX());
    if (OnOtherAxesThanTheReference)
        if (auto same=BasisSet::Gaussian::PG_Cart::DetectSortingGroup(atoms, {reference.Name(), reference.AxisZ(), reference.AxisX(), highestL}, opts.symmetryTol)) return same.TakeValue();
    return here.TakeValue();
}

//! The names of a molecule's whole group and of the largest abelian subgroup, the one with irrep blocks.
struct GroupNames
{
    std::string symbol, abelian;
    bool        trivial;           //!< does the molecule have the identity alone?
    GroupNames(const Symmetry::StructureSymmetry& whole, const Symmetry::Molecule::SortingGroup& largest)
        : symbol(whole.PointGroupName()), abelian(largest.Name()), trivial(whole.NumOps()==1) {}

    //! The group \a mesh that the meshes respect, as the report prints it.
    std::string OfTheMesh(const std::string& mesh, bool stated) const
    {
        if (stated) return symbol+" (the STATED subgroup "+mesh+")";
        return mesh==symbol ? symbol : symbol+" (its D2h-type subgroup "+mesh+")";
    }
};

// POLICY ImposedGroup (user ruling 2026-12-17, "(A) build both keys, for all kinds"; 2027-01-01, "Yes build R3."): a STATED group must be one -- an abelian
// group whose every operation, in its frame, maps the molecule onto itself, or the molecule's whole group -- or the run is REFUSED, naming the operation that
// fails and the detected group.  \a highestL: of the basis, which the whole group of a linear molecule needs; empty when no file says it.
// An imposed run reports which group it imposes, stated or detected, and its frame.  Returns that group; none on a free run.
static std::optional<Symmetry::Molecule::SortingGroup> ImposedGroupPolicy(const RunOptions& opts, const Molecule& atoms, const GroupNames& pg,
                                                                          const Symmetry::Molecule::SortingGroup& largest, bool imposed, std::optional<int> highestL)
{
    if (!imposed) return std::nullopt;   // a stated subgroup imposes, so none is stated here
    Symmetry::Molecule::SortingGroup H=largest;
    if (opts.subgroup)
    {
        auto stated=BasisSet::Gaussian::PG_Cart::DetectSortingGroup(atoms, {opts.subgroup->group, opts.subgroup->z, opts.subgroup->x, highestL}, opts.symmetryTol);
        if (!stated)
            policy::Refuse("ImposedGroup", "the stated subgroup "+opts.subgroup->group+" is not a subgroup of the molecule's group "+pg.symbol,
                           stated.Error()+" -- To fix this, please state the whole group "+pg.symbol+", or an abelian subgroup of it (its largest is "+pg.abelian+"), with its "
                           "principal axis z (and secondary axis x) when the frame taken from the molecule is not the one meant");
        H=stated.TakeValue();
    }
    std::string irreps;
    for (const auto& i : H.Irreps()) irreps+=(irreps.empty()?"":", ")+i.name+(i.partners>1 ? " x"+std::to_string(i.partners) : "");
    const bool IsTheWholeGroup = !Symmetry::Molecule::IsSortingGroup(H.Name());
    const std::string turns = H.TurnsOfALine() ? " (by turns of 2pi/"+std::to_string(*H.TurnsOfALine())+", exact for l up to "+std::to_string((*H.TurnsOfALine()-1)/2)+")" : std::string();
    const rvec3_t z=H.AxisZ(), x=H.AxisX();
    policy::Report("ImposedGroup", "impose "+H.Name()+turns+(opts.subgroup ? " (STATED)" : " (the detected group "+pg.symbol+"'s D2h-type subgroup)")
                   +std::format(", frame z=({:.4g},{:.4g},{:.4g}) x=({:.4g},{:.4g},{:.4g})",z.x,z.y,z.z,x.x,x.y,x.z),
                   policy::Verdict::Choose,
                   "the orbital basis is blocked into the irreps of the imposed group ("+irreps+"); "+(IsTheWholeGroup
                       ? std::string("the whole group: the equal orbitals of a level (x2, x3, ...) share one block, and a run whose converged state fills a level partly fails")
                       : opts.subgroup ? std::string("a stated subgroup lets levels the full group holds degenerate split (each irrep's fill can be stated: `occupations`)")
                       : std::string("the detected group's largest abelian subgroup, the one with irrep blocks")));
    return H;
}

// POLICY MeshSymmetry (OOD-SOLID V-FOLD-NEUTRAL; user ruling 2026-11-23: D1 the abelian SALC subgroup H now, D2 free runs too, D3 a C1
// molecule stays in the lab frame).  The mesh is made invariant under H -- the one shared angular set rotated into H's frame, which
// removes the deck's orientation from the answer -- and folded when the run imposes symmetry.  Three cases keep the lab frame, each a
// reported choice: an angular rule that cannot carry H (Lebedev below degree 9, GaussLegendre), and a geometry that carries H only to
// the detection tolerance (the oriented mesh needs kMeshGeometryTol: its members' grids sit on their own nuclei).
qcMesh::MeshSymmetry MoleculeSetup::MeshSymmetryAt(const Point& point, bool report) const
{
    const qcMesh::MeshSymmetry none;
    const bool dft=Hamiltonian::IsDFT(*opts.model);   // a pseudopotential run is LDA, PADE or HF (PseudopotentialModel, Resolve)
    if (!dft) return none;   // no XC mesh: HF, all-electron or under a PP (its SAD seed Fock's mesh stays plain)
    namespace SM=Symmetry::Molecule;
    const Molecule         atoms(*point.structure);
    const SM::SortingGroup largest=BasisSet::Gaussian::PG_Cart::DetectSortingGroup(atoms, opts.symmetryTol);
    const GroupNames       pg(*atoms.DetectSymmetry(opts.symmetryTol), largest);
    if (pg.trivial) return none;            // D3: no group, no frame to orient to
    // What the run imposes is also what the mesh is invariant under and folds over: an imposed density is invariant under that group only.
    const SM::SortingGroup& H=point.imposedGroup ? *point.imposedGroup : largest;
    const std::string       group=pg.OfTheMesh(H.Name(), opts.subgroup.has_value());
    auto row=[&](const std::string& what, const std::string& why)
    {
        if (report) policy::Report("MeshSymmetry", what, policy::Verdict::Choose, why);
        else if (group!=itsMeshGroup)   // a later point: only a change of group
            policy::Report("MeshSymmetry", what+" (this geometry point; the reference's group was "+(itsMeshGroup.empty() ? "C1" : itsMeshGroup)+")",
                           policy::Verdict::Choose, why);
    };
    if (H.Symmetry()->NumOps()<=1) return none;            // a group with no D2h-type element beyond E (C3, ...): nothing to orient to
    // The angular rule must carry the frame's reflections (MolecularPointGroupMesh.EveryLebedevRuleFromDegree9CarriesTheFrame).
    if (quadratureMesh.angular!=qcMesh::AngularKind::Lebedev || quadratureMesh.angularDegree<9)
    {
        row("point group "+group+" detected; the XC mesh stays in the lab frame",
            "its angular rule (degree "+std::to_string(quadratureMesh.angularDegree)+") cannot carry the group's frame reflections: only a Lebedev rule of "
            "degree 9 or more does -- the answer then depends on how the deck orients the molecule, at the mesh's orientation error");
        return none;
    }
    // A ROTATED angular rule (angRot, the cubic-site calibration that steers Lebedev's special orbits off a crystal's bonds) is a stated
    // orientation of its own: the group's frame would undo it, so it is kept, and the mesh with it in the lab frame.
    if (quadratureMesh.angRot!=0.0)
    {
        std::ostringstream a; a << quadratureMesh.angRot;
        row("point group "+group+" detected; the XC mesh stays in the lab frame",
            "its angular rule is stated ROTATED (angRot "+a.str()+" rad), an orientation of its own that the group's frame would undo -- the "
            "answer then depends on how the deck orients the molecule, at the mesh's orientation error.  To fix this, please state angRot 0");
        return none;
    }
    // The geometry must carry H to the mesh's precision, not just to the detection tolerance (measured on axes taken from the atoms, as the maker does).
    std::vector<int>     species;
    std::vector<rvec3_t> places;
    for (const Site& site : atoms.Sites()) {species.push_back(site.Z); places.push_back(site.R);}
    const auto   axes=SM::SymmetryAxes::Detect(species, places, *H.Symmetry());
    const double d=axes ? axes->LargestMiss() : std::numeric_limits<double>::infinity();
    if (d>kMeshGeometryTol)
    {
        std::ostringstream o; o << std::scientific << std::setprecision(1) << d;
        row("point group "+group+" detected; the XC mesh stays in the lab frame",
            "the geometry carries the group only to "+o.str()+" bohr, and an invariant mesh needs "+[]{std::ostringstream t; t<<std::scientific
            <<std::setprecision(0)<<kMeshGeometryTol; return t.str();}()+" -- the answer then depends on how the deck orients the "
            "molecule, at the mesh's orientation error.  To fix this, please state the coordinates symmetric to more digits");
        return none;
    }
    // THE FOLD (OpenWork §3, the per-orbit consumer, lane H 2026-11-24): engaged on an IMPOSED DFT run whose Vxc fit is δ.  There the basis is
    // SALC-blocked into 1-D real irreps, so every XC integrand (ρ, v χ_iχ_j, |∇ρ|², ∇ρ·∇(χ_iχ_j)) is invariant pointwise and the XC term
    // samples ONE point per orbit at the orbit's summed weight -- exact, not an approximation (FoldAudit, to 1e-12), with the force through
    // the A1 projection (HamiltonianForces.TheFoldedXCForceIsTheUnfoldedOne).  A free run's ρ is not invariant; a Gaussian (A1) or multipole
    // Vxc fit's functions are not invariant (their projection needs the orbit-summed table, a follow-up), and HF has no XC term to fold.
    const bool deltaFit=opts.vxcFit==Hamiltonian::VxcFit::Auto || opts.vxcFit==Hamiltonian::VxcFit::Delta;
    const bool fold=imposed && dft && deltaFit;
    const std::string frame="the one angular set is rotated into the group's frame (reported as nonlinearMesh.frame), so the deck's orientation "
        "does not reach the answer"+std::string(pg.abelian==pg.symbol ? "" : "; invariance under the full group "+pg.symbol+" is the follow-up "
        "(OOD-SOLID V-FOLD-NEUTRAL)");
    std::string what="point group "+group+" detected; the XC mesh is made invariant under "+H.Name()+" ("+std::to_string(H.Symmetry()->NumOps())+" ops)";
    std::string why=frame;
    if (fold)
    {
        what+=", FOLDED: the XC term samples one point per orbit (counted as perOrbit in the XC mesh's report)";
        why+="; on an imposed run every XC integrand is invariant under the group (a SALC basis of 1-D real irreps), so one point per orbit at "
             "the orbit's summed weight gives the same energy, matrix and force as the whole mesh, at about 1/|group| of the collocation";
    }
    else if (!imposed) what+=", not folded (a free run: its density is not invariant under the group)";
    else
    {
        what+=", NOT folded on this imposed run";
        why+=!dft ? std::string("; HF has no XC term to sample per orbit")
                  : std::string("; its Vxc fit is not the delta fit, and a Gaussian or multipole fit function is not invariant under the group, so "
                                "one point per orbit would mis-project it (the orbit-summed fit table is a follow-up, OpenWork §3) -- state the delta "
                                "Vxc fit (the default) for the per-orbit XC");
    }
    row(what, why);
    // The group AS THE SEARCH FOUND IT, not as made exact on these atoms: a SALC block knows the operations it was built with, and by their very numbers.
    const Symmetry::StructureSymmetryPtr& found=axes->AsGiven();
    return {.mesh=found, .density=fold ? found : nullptr};
}

std::shared_ptr<const MoleculeSetup> MoleculeSetup::Resolve(const Molecule& st, const RunOptions& asked, const AcceleratorOptions& acc)
{
    auto s=std::make_shared<MoleculeSetup>();
    auto ref=std::make_shared<const Molecule>(st);   // deep copy, TRUE charges
    s->structure=ref;
    s->itsPointBuilder=TypedPointBuilder(ref);
    return Decide(std::move(s), asked, acc);
}

std::shared_ptr<const MoleculeSetup> MoleculeSetup::Decide(std::shared_ptr<MoleculeSetup> s, const RunOptions& asked, const AcceleratorOptions& acc)
{
    s->opts=MoleculeOptions(asked);   // the kind's defaults filled, what a molecule does not consume refused (V-FACADE-PARITY P0b-2)
    s->acc =acc;
    const RunOptions& opts=s->opts;   // from here on, the RESOLVED options
    // An open shell (2S>0) is unrestricted: it needs distinct up/down densities, so promote to polarized.
    s->opts.spin = ResolveSpinGroup(s->opts.spin, s->opts.multiplicity);   // THE rule, every structure (R6)
    // The pseudopotential front door builds the valence Hamiltonian of the run's model: LDA (Dirac + VWN5), PADE (the GTH-PADE PPs' own,
    // 2026-11-12), or Hartree-Fock (exact exchange on the pseudized one-electron part, lane G 2026-12-11).  Any other model has no PP
    // route here yet, and building one of the three in its place would be a SILENT substitution: refuse it, before anything is built.
    RouteMolecularGradient(*opts.model, opts.vxcFit);   // a GGA: the delta route samples grad rho (GGA stage 2); other fits refuse
    const bool ModelHasAMolecularPPRoute = *opts.model==Model::LDA || *opts.model==Model::PADE || *opts.model==Model::HF;
    if (!opts.pp->empty() && !ModelHasAMolecularPPRoute)
        policy::Refuse("PseudopotentialModel", "a pseudopotential run with a model other than LDA, PADE or HF",
                       "the molecular pseudopotential route builds the valence Hamiltonian of LDA, PADE or Hartree-Fock only, so "+Hamiltonian::Name(*opts.model)
                       +" would not be what ran -- To fix this, please state model LDA, PADE or HF, or run all-electron (no pseudopotential)");
    if (!opts.pp->empty()) s->pp=Pseudopotential::PseudopotentialSet::Get(*opts.pp).With(opts.species);
    s->imposed=opts.imposeSymmetry || opts.subgroup.has_value();   // a molecule's imposition has no policy veto: as asked (a stated subgroup imposes)
    // The reference point's STRUCTURE only (its mesh symmetry is decided below, once the mesh recipe is resolved).
    const std::shared_ptr<const Structure> point=s->itsPointBuilder(nullptr, s->pp ? &*s->pp : nullptr).structure;
    s->Ne=int(point->GetNumElectrons());
    RequireBasisStated(opts.molecule.basis, *point);   // no default basis: an unstated one is refused, naming the bases that cover this structure
    // Coverage, when the name is a basis file (an unknown name is the build's refusal, which lists every name there).
    std::string basisFile;   // the .bsd the run reads, when the name is one ("" for a name the build resolves another way)
    if (!opts.molecule.basisFile.empty())
        basisFile=opts.molecule.basisFile;
    else
    {
        std::string stem=opts.molecule.basis;
        for (char& c : stem) c=char(std::tolower((unsigned char)c));
        const auto names=BasisSet::Gaussian::BasisNames();
        if (std::find(names.begin(), names.end(), stem)!=names.end()) basisFile=BasisSet::Gaussian::BasisFileOfName(opts.molecule.basis);
    }
    if (!basisFile.empty())
        RequireBasisCovers(basisFile, opts.molecule.basis, *point);   // it must cover every element (a missing one throws)
    // POLICY BasisKind: a fit file as the orbital basis, or a pp-valence file without its pseudopotential, is refused before anything is built.
    if (!basisFile.empty())
        policy::JudgeBasisKind(basisFile, opts.molecule.basis, s->pp ? s->pp->Name() : std::string(),
                               s->pp ? s->pp->Species(*point) : std::vector<std::pair<std::string,int>>{});
    // POLICY PPBasisCoreMismatch (a WARN, pin 31; it replaced ValenceBasisUnderPP, a list of registered all-electron names, 2026-12-01): a
    // basis whose core Contractions describe electrons the pseudopotential removed is computable (the core Contractions sit high and empty), but it
    // is not the valence calculation the PP was generated for.  MEASURED per species off the file, so any file is judged, not a list.
    if (s->pp && !basisFile.empty())
        policy::ReportPPBasisCoreMismatch(basisFile, opts.molecule.basis, s->pp->Species(*point), s->pp->Functional(),
            "the core Contractions add functions and steep exponents (a larger basis, a worse-conditioned overlap, finer XC grids)");

    // The multiplicity 2S+1 -> (nUp, nDown): THE rule every structure shares (qchem.SetupDecisions), refusing an unrealisable one.
    // A molecule has no shared Fermi level to offer (nullopt).
    {
        const SpinChannels c=ResolveSpinChannels(opts.multiplicity, s->Ne, std::nullopt, "qchem::MoleculeCalculation");
        s->nUp=c.nUp; s->nDown=c.nDown;
    }

    // Seed: an explicit opts.seed wins; otherwise THE Auto rule both setups share (qchem.SeedPolicy: a model whose iteration-0 Fock reads a
    // density -- DFT, or any pseudopotential run -- seeds from the SAD superposition when the run's seed library has every element,
    // neutral here because the structure does not repeat, ionic on a lattice).  The library is the run's own atoms' (SeedKeyOf, as the
    // solid): a pseudopotential run reads the VALENCE densities at its q, an all-electron run the all-electron ones (before 2026-11-12 a
    // PP molecule read the all-electron densities, core included, and a species with no all-electron entry, Si, took the core guess).
    using qchem::ChargeDensity::SeedStrategy;
    // HF+PP reaches this point (PseudopotentialModel admits it, lane G 2026-12-11) and is NOT a density model: its J is HF's own
    // (ResolveCoulombFit below), it sizes no XC mesh, and its seed reads the PP set's valence densities like any pseudopotential run's.
    const bool dft = qchem::Hamiltonian::IsDFT(*opts.model);
    {
        // The Auto rule's "density Fock" fact (SeedFacts::densityFock): DFT, or ANY pseudopotential run, HF+PP included -- its SAD seed
        // reaches HF through the PP's own LDA sibling (MoleculeCalculation's SeedSibling).  The core guess of a pseudized Hamiltonian
        // took HF+PP's O2 triplet into an excited UHF state 0.245 Ha above the SAD start's (lane G 2026-12-11; PySCF's '1e' guess lands
        // on the same excited state, its 'minao' / 'atom' on the ground state).
        const bool SeedsFromTheAtomLibraryByDefault = dft || s->pp.has_value();
        const RunSeed seed=ResolveRunSeed(opts.seed, *point, s->pp ? &*s->pp : nullptr, SeedsFromTheAtomLibraryByDefault);   // no charge order stated
        s->opts.seed=seed.seed;
        s->seedKey=seed.key;
        RefuseMatrixFreeSeedUnderDirac(*opts.model, seed.seed);   // policy DiracSeed: DHF has no matrix-free bootstrap
    }

    // THE XC MESH (pin 31; doc/GeometryOptimizationPlan.md §14.1): an axis left at 0 is unstated and takes the entry rung's; a mesh with
    // neither stated climbs from there at the converged D (MoleculeCalculation's pilot), only up.  A stated one is honoured and audited.
    s->quadratureMesh=*opts.quadratureMesh;
    const bool statedR=opts.quadratureMesh->nRadial>0, statedL=opts.quadratureMesh->angularDegree>0;
    s->meshStated=statedR || statedL;
    if (!statedR) s->quadratureMesh.nRadial      =kMolecularMeshEntryRadial;
    if (!statedL) s->quadratureMesh.angularDegree=kMolecularMeshEntryDegree;
    if (dft)
    {
        const std::string rung="("+std::to_string(s->quadratureMesh.nRadial)+", "+std::to_string(s->quadratureMesh.angularDegree)+")";
        // POLICY MolecularMeshAtAccuracy0 (OpenWork "A molecule deck with accuracy 0 and a STATED mesh dies in the mesh pilot", lane B
        // 2026-12-11): accuracy 0 means "my grids are stated, run no pilot", as on a solid (SolidSetup's stated-grid convention).  The pilot
        // judges a mesh against eps, so at eps 0 it has no target: before this row it ran anyway, AFTER the SCF converged, and threw
        // ("ClimbBeckeLadder: the target must be > 0"), losing the run.  A stated mesh is taken as it is; an unstated one would be the
        // pilot's entry rung, judged by nobody, so it is refused here, before any work (the solid's DensityBall refusal is the twin).
        const bool noTargetToPilotAgainst = !(s->opts.accuracy.eps>0.0);
        if (noTargetToPilotAgainst)
        {
            if (!s->meshStated)
                policy::Refuse("MolecularMeshAtAccuracy0", "accuracy 0 with an unstated XC mesh",
                               "accuracy 0 runs no pilot, and the pilot is what sizes an unstated mesh: the entry rung "+rung+" would be judged by "
                               "nobody -- To fix this, please state the mesh (mesh.nRadial and mesh.angularDegree), or give an accuracy (eps > 0)");
            policy::Report("MolecularMeshAtAccuracy0", "accuracy 0: the stated mesh "+rung+" is taken as is, no pilot", policy::Verdict::Choose,
                           std::string("accuracy 0 states the grids and runs no pilot (no eps to audit against)")
                           +(statedR && statedL ? "" : "; the unstated axis takes the entry rung's"));
        }
        else if (!s->meshStated)
            policy::Report("MolecularQuadratureMeshClimbs", "the Becke XC mesh climbs from "+rung+" to eps at the converged density", policy::Verdict::Choose,
                           "no XC mesh stated: the run sizes it from the accuracy target (pin 31), from the entry rung and only up");
        else if (!statedR || !statedL)
            policy::Report("MolecularQuadratureMeshPartlyStated", "the Becke XC mesh "+rung+": the unstated axis takes the entry rung's", policy::Verdict::Choose,
                           std::string("the mesh states only its ")+(statedR ? "radial count" : "angular degree")+"; a stated mesh is audited, never raised");
    }

    // An HF run seeded from SAD reaches its first density matrix through ONE LDA (Xalpha) Fock (exact exchange needs a matrix, SAD has
    // none), built on THIS mesh: the entry rung when none is stated, the mesh a DFT user gets (lane A 2026-11-10: the old hidden
    // 12-direction rule split O2's pi_g by 13 mHa at the seed, and a stated Shared fill converged to the broken state).
    if (!dft && s->opts.seed==SeedStrategy::SAD)
        policy::Report("HFSeedFockMesh", "the SAD seed reaches HF through one LDA Fock on the XC mesh ("+std::to_string(s->quadratureMesh.nRadial)+", "
                       +std::to_string(s->quadratureMesh.angularDegree)+")", policy::Verdict::Choose,
                       std::string(s->meshStated ? "the stated mesh" : "the molecular entry rung, no mesh stated")
                       +": a seed Fock coarser than the run's mesh can break the molecule's symmetry before the first iteration");

    // The Vxc product space's admission (pin 30) and the Hartree route's, asked of the Hamiltonian's rules HERE, before the basis
    // and the Hamiltonian are built: the Factory throws the same reason, but only once the work is done.
    if (dft)
    {
        RequireVxcAdmitted(*point, opts.vxcFit, s->quadratureMesh, "molecule");
        {   // policy PartitionRadii: a size-adjusted partition needs every element's Bragg-Slater radius
            std::vector<int> Z; for (const Site& a : point->Sites()) Z.push_back(a.Z);
            policy::RequirePartitionRadii(s->quadratureMesh, Z);
        }
        if (const auto a=Hamiltonian::AdmitCoulomb(*point, opts.coulomb, s->quadratureMesh, opts.vxcFit); !a)
            policy::Refuse("AdmitCoulomb", "the stated Hartree route on this molecule", a.Error());
        ReportXCRho(opts.vxcFit, opts.xcRho);   // the ρ axis (user ruling 2026-11-09): warns on the Gaussian x δ cell
    }
    {
        RouteSizes sizes;
        sizes.bsdFile=!opts.molecule.basisFile.empty() ? opts.molecule.basisFile : BasisSet::Gaussian::BasisFileOfName(opts.molecule.basis);
        sizes.spherical=opts.molecule.angular==Angular::Spherical;
        sizes.nRadial=s->quadratureMesh.nRadial; sizes.angularDegree=s->quadratureMesh.angularDegree;
        sizes.allElectron=opts.pp->empty();
        ResolveCoulombFit(s->opts.coulomb, *point, dft, sizes);   // policies CoulombFit / CoulombRoute: named here, never in a library
        RequireStatedEnginesProvide(*opts.molecule.engine);
        s->integrals=BasisSet::Gaussian::MakeIntegrals(*opts.molecule.engine);
        ResolveGeneratedCoulombFit(s->opts, s->integrals);
        s->vxcFitFile=ResolveVxcFitFile(s->opts, *point);
        const auto needs=IntegralsRead(s->opts);   // policy IntegralEngines, both
        policy::RequireIntegrals(needs, s->integrals.Engines(), asked.molecule.engine ? policy::EngineOrigin::Stated : policy::EngineOrigin::Default);
        policy::RequireContractionsFit(needs, s->integrals, LongestContraction(sizes.bsdFile, *point), opts.molecule.basis);
    }

    // THE MESHES' SYMMETRY (policy MeshSymmetry): decided per geometry point by MakePoint; the reference's files its row here, and
    // its group is kept so a later point reports only a CHANGE of group.
    {
        const Molecule atoms(*point);
        const auto     largest=BasisSet::Gaussian::PG_Cart::DetectSortingGroup(atoms, opts.symmetryTol);
        const GroupNames pg(*atoms.DetectSymmetry(opts.symmetryTol), largest);
        std::optional<int> highestL;
        if (!basisFile.empty()) highestL=HighestL(basisFile, ElementsOf(*point));
        s->itsImposedGroup=ImposedGroupPolicy(opts, atoms, pg, largest, s->imposed, highestL);   // policy ImposedGroup: refuse a stated subgroup that is not one; report what is imposed
        // POLICY WholeGroup: what the blocks of a whole group cannot do yet (doc/SymmetryGroupTheory.md F5).
        const bool NeedsAnXCMesh = dft || opts.exactExchange.value_or(0.0)!=0.0;
        if (NeedsAnXCMesh)                     s->RefuseUnderAWholeGroup("the density functional or hybrid "+Hamiltonian::Name(*opts.model));
        if (!opts.saveStateTo.empty())         s->RefuseUnderAWholeGroup("saving the state (saveStateTo)");
        if (opts.minimumCheck.value_or(false)) s->RefuseUnderAWholeGroup("the minimum check (minimumCheck)");
        if (opts.lambdaMinColumn)              s->RefuseUnderAWholeGroup("the column of the orbital Hessian's lowest eigenvalue (lambdaMinColumn)");
        if (!opts.occupations.empty())                    // policy StatedOccupations: the stated fill, judged against the imposed group's irreps
        {
            if (!s->imposed)
                policy::Refuse("StatedOccupations", "occupations stated per irrep on a molecule run that imposes no symmetry",
                               "a free run has one block (irrep A), so there is no irrep to hold a fill in -- To fix this, please state imposeSymmetry "
                               "true, or a subgroup, e.g. \"subgroup\": \""+pg.abelian+"\"");
            std::vector<policy::IrrepToFill> irreps;
            for (const auto& irrep : s->itsImposedGroup->Irreps()) irreps.push_back({irrep.name, irrep.equalPairs ? 2 : int(irrep.partners)});
            for (const auto& [l,c] : policy::ResolveStatedOccupations(opts.occupations, irreps, s->itsImposedGroup->Name(), s->nUp, s->nDown,
                                                                       s->Polarized(), "molecule"))
                s->statedFill[l]={c.up,c.down};
        }
        (void)s->MeshSymmetryAt({.structure=point, .meshMaker=nullptr, .meshSymmetry={}, .imposedGroup=s->itsImposedGroup}, /*report*/true);
        s->itsMeshGroup=pg.trivial ? std::string() : pg.OfTheMesh(s->itsImposedGroup ? s->itsImposedGroup->Name() : pg.abelian, opts.subgroup.has_value());
    }

    AdmitRecipe(opts.recipe, /*kT: not read for a molecule*/0.0, /*molecule*/true);   // Auto | Insulator only (R4.1 ruling (c))
    s->accelerator = s->AdmitAccelerator(opts.accelerator, "qchem::MoleculeCalculation");   // Auto = DIIS; Null refused; pin 32
    // Policies DensityMixerGSpace and DensityMixer, before anything is built: the run's own resolve (no G space; the accelerator admitted).
    (void)ResolveStageMixer(opts.scf, /*gSpace: a molecule mixes its density matrix*/false, s->accelerator, AutoMixingRecipe(), "a molecule");
    const double eMax=DIISEngageGate(acc.diis.engageBelowFD.value_or(0.0), point->GetNuclearCharge(), dft);   // DIIS from the start on a density Fock
    const double gdmGate=DIISEngageGate(0.0, point->GetNuclearCharge(), /*GDM keeps the Z-scaled gate, DFT too*/false);
    s->accParams = ResolveAcceleratorParams(acc, MolecularAcceleratorDefaults(eMax, gdmGate));   // a stated gdm.engageBelowFD still wins
    ReportEngageGates("molecule", s->accParams.diis->EngageBelowFD, s->accParams.gdm->EngageBelowFD, acc, dft);
    return s;
}

std::shared_ptr<MoleculeSetup> MoleculeSetup::Remeshed(const MeshEdit& edit) const
{
    if (edit.Empty()) throw std::logic_error("MoleculeSetup::Remeshed: an empty mesh edit ("+edit.why+")");
    if (edit.quadratureMesh && meshStated)
        throw std::logic_error("MoleculeSetup::Remeshed: the XC mesh is STATED: a mesh edit would override the user's ("+edit.why+")");
    auto s=std::make_shared<MoleculeSetup>(*this);
    std::ostringstream what;
    const char* sep="";
    if (edit.quadratureMesh)
    {
        const auto& m=*edit.quadratureMesh;
        if (!(m==quadratureMesh))
        {
            what<<sep<<"XC mesh (nR "<<quadratureMesh.nRadial<<", L "<<quadratureMesh.angularDegree<<") -> (nR "<<m.nRadial<<", L "<<m.angularDegree<<")";
            sep="; ";
        }
        s->quadratureMesh=m;
    }
    if (edit.meshResolved)
    {
        if (*edit.meshResolved!=meshResolved) {what<<sep<<(*edit.meshResolved ? "XC mesh final" : "XC mesh to be measured"); sep="; ";}
        s->meshResolved=*edit.meshResolved;
    }
    policy::Report("SetupRegrid", what.str().empty() ? std::string("no grid change") : what.str(), policy::Verdict::Choose, edit.why);
    return s;
}

SCFAccelerators::Type MoleculeSetup::AdmitAccelerator(SCFAccelerators::Type asked, const std::string& who) const
{
    const SCFAccelerators::Type t=MolecularAcceleratorType(asked, who);   // Auto = DIIS; Null refused
    const bool densityFock=Hamiltonian::IsDFT(*opts.model);   // HF+PP is not (PseudopotentialModel admits LDA, PADE and HF)
    if (densityFock) RefuseGradientConsumers(opts.vxcFit, opts.xcRho, NameOf(t));   // GDM needs H = dE/dD (pin 32)
    return t;
}

std::vector<Hamiltonian::PPFunctionalCheck> MoleculeSetup::PPFunctionalChecks() const
{
    if (!pp) return {};
    return Hamiltonian::PPFunctionalChecks(*pp, *structure, *opts.model, opts.xalpha);   // HF: a mismatch with every fit (warn and run)
}


} // namespace qchem
