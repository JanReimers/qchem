// File: Hamiltonian/Imp/Factory.C  Construct and return various Hamiltonian types.
module;
#include <cassert>
module qchem.Hamiltonian.Factory;
import std.compat;
import qchem.Hamiltonian.Internal.Hamiltonians;
import qchem.Hamiltonian.Internal.TermFactories;          // MolecularTermContext + XCChoice: the molecular ctors' inputs (V-HAM-COMPOSE step 2)
import qchem.Pseudopotential.GTH_Potentials;              // the molecular PP model: GetGTH / the per-species routers
import qchem.PeriodicTable;                               // the per-species nonlocal router's key
import qchem.Hamiltonian.Internal.Libxc_LDA;             // XC::LibXC selector (one libxc LDA functional)
import qchem.Hamiltonian.Internal.Libxc_GGA;             // XC::LibXCGGA: the GGA functional the factory asks
import qchem.Hamiltonian.Internal.SlaterExchange;        // the DiracVWN functional list
import qchem.Hamiltonian.Internal.VWN_Correlation;
import qchem.Reporting;                                   // MakeXCQuadrature times its build
import qchem.Symmetry.Group;                             // the pre-flight asks the structure's group (HasLattice, Contains O(3))
import qchem.Hamiltonian.Internal.Dispersion;            // Edisp_D3: the dispersion term the solid door adds (DispersionTerm)

namespace qchem::Hamiltonian
{

    bool IsDFT(Model m) {return m==Model::Xalpha || m==Model::LDA || m==Model::PADE || m==Model::PBE || m==Model::PBEsol || m==Model::BLYP || m==Model::PBE0;}

    //! libxc's id for the Goedecker-Teter-Hutter Padé LDA (LDA_XC_TETER93): CP2K's XC_FUNCTIONAL PADE, the GTH-PADE PPs' own.
    static constexpr int kLibxcPADE=20;
    //! The GGAs' libxc ids (xc_funcs.h): PBE = GGA_X_PBE 101 + GGA_C_PBE 130; PBEsol = GGA_X_PBE_SOL 116 + GGA_C_PBE_SOL 133;
    //! BLYP = GGA_X_B88 106 + GGA_C_LYP 131 -- the same pairs the GTH table's "fitted" names map to (LibxcIDsOfFitted).
    static constexpr int kLibxcPBEx=101, kLibxcPBEc=130, kLibxcPBEsolx=116, kLibxcPBEsolc=133, kLibxcB88=106, kLibxcLYP=131;
    //! PBE0's exact-exchange fraction (Perdew, Ernzerhof & Burke, J. Chem. Phys. 105, 9982 (1996): a = 1/4 from fourth-order perturbation theory).
    static constexpr double kPBE0ExactExchange=0.25;

    std::string Name(Model m)
    {
        switch (m)
        {
            case Model::E1: return "E1"; case Model::HF: return "HF"; case Model::DE1: return "DE1"; case Model::DHF: return "DHF";
            case Model::Xalpha: return "Xalpha"; case Model::LDA: return "LDA"; case Model::PADE: return "PADE";
            case Model::PBE: return "PBE"; case Model::PBEsol: return "PBEsol"; case Model::BLYP: return "BLYP";
            case Model::PBE0: return "PBE0";
        }
        throw std::logic_error("Hamiltonian::Name: a Model with no name");
    }
    std::optional<Model> ModelFromName(const std::string& n)
    {
        for (Model m : {Model::E1, Model::HF, Model::DE1, Model::DHF, Model::Xalpha, Model::LDA, Model::PADE, Model::PBE, Model::PBEsol, Model::BLYP, Model::PBE0})
            if (Name(m)==n) return m;
        return std::nullopt;
    }
    std::string Describe(const XCFunctional& xc)
    {
        switch (xc.kind)
        {
            case XC::SlaterXalpha: return "Slater Xalpha (alpha "+std::to_string(xc.alpha)+")";
            case XC::DiracVWN:     return "LDA (Dirac + VWN5)";
            case XC::LibXC:        return xc.libxcId==kLibxcPADE ? "PADE (libxc LDA_XC_TETER93)" : "libxc LDA id "+std::to_string(xc.libxcId);
            case XC::LibXCGGA:
                if (xc.exactExchange!=0.0)
                {
                    XCFunctional pure=xc; pure.exactExchange=0.0;
                    if (xc.libxcId==kLibxcPBEx && xc.libxcCorrId==kLibxcPBEc && xc.exactExchange==kPBE0ExactExchange)
                        return "PBE0 (0.25 K_HF + 0.75 libxc GGA_X_PBE + GGA_C_PBE)";
                    return "hybrid "+std::to_string(xc.exactExchange)+" K_HF + "+Describe(pure);
                }
                if (xc.libxcId==kLibxcPBEx    && xc.libxcCorrId==kLibxcPBEc)    return "PBE (libxc GGA_X_PBE + GGA_C_PBE)";
                if (xc.libxcId==kLibxcPBEsolx && xc.libxcCorrId==kLibxcPBEsolc) return "PBEsol (libxc GGA_X_PBE_SOL + GGA_C_PBE_SOL)";
                if (xc.libxcId==kLibxcB88     && xc.libxcCorrId==kLibxcLYP)     return "BLYP (libxc GGA_X_B88 + GGA_C_LYP)";
                return "libxc GGA ids "+std::to_string(xc.libxcId)+(xc.libxcCorrId ? " + "+std::to_string(xc.libxcCorrId) : std::string());
        }
        throw std::logic_error("Hamiltonian::Describe: an XC kind with no description");
    }
    std::string GTHFittedName(const XCFunctional& xc)
    {
        if (xc.kind==XC::LibXC && xc.libxcId==kLibxcPADE) return "PADE";
        if (xc.kind==XC::LibXCGGA)
        {
            if (xc.libxcId==kLibxcPBEx    && xc.libxcCorrId==kLibxcPBEc)    return "PBE";
            if (xc.libxcId==kLibxcPBEsolx && xc.libxcCorrId==kLibxcPBEsolc) return "PBESOL";
            if (xc.libxcId==kLibxcB88     && xc.libxcCorrId==kLibxcLYP)     return "BLYP";
        }
        return "";
    }
    std::vector<int> LibxcIDs(const XCFunctional& xc)
    {
        std::vector<int> ids;
        switch (xc.kind)
        {
            case XC::SlaterXalpha: ids = xc.alpha==2.0/3.0 ? std::vector<int>{1} : std::vector<int>{1, 6}; break;
            case XC::DiracVWN:     ids = {1, 7}; break;
            case XC::LibXC:        ids = Libxc_LDA(xc.libxcId).IsExchangeCorrelation() ? std::vector<int>{xc.libxcId} : std::vector<int>{1, xc.libxcId}; break;
            case XC::LibXCGGA:     ids = xc.libxcCorrId ? std::vector<int>{xc.libxcId, xc.libxcCorrId} : std::vector<int>{xc.libxcId}; break;
        }
        std::sort(ids.begin(), ids.end());
        return ids;
    }
    std::vector<int> LibxcIDsOfFitted(const std::string& fitted)
    {
        // The CP2K names in the GTH table (src/Pseudopotential/Data, "fitted"), each as libxc builds it (ids from libxc's xc_funcs.h).
        static const std::vector<std::pair<std::string,std::vector<int>>> map{
            {"PADE",{20}}, {"PBE",{101,130}}, {"BLYP",{106,131}}, {"BP",{106,132}}, {"OLYP",{110,131}}, {"PBESOL",{116,133}},
            {"HCTH120",{162}}, {"HCTH407",{164}}};
        for (const auto& [name,ids] : map) if (name==fitted) return ids;
        std::string known;
        for (const auto& [name,ids] : map) known+=(known.empty() ? "" : ", ")+name;
        throw std::invalid_argument("Hamiltonian::LibxcIDsOfFitted: a pseudopotential fitted with '"+fitted+"', a functional with no libxc "
                                    "mapping here (known: "+known+"); add it to the map, never treat it as a match");
    }
    std::optional<Model> ModelForGTHFitted(const std::string& fitted)
    {
        const std::vector<int> ids=LibxcIDsOfFitted(fitted);
        for (Model m : {Model::LDA, Model::PADE, Model::PBE, Model::PBEsol, Model::BLYP}) if (LibxcIDs(ModelToXC(m))==ids) return m;
        return std::nullopt;
    }
    //! The checks against a run described by its label and libxc ids (none for Hartree-Fock, which then matches no fit).
    static std::vector<PPFunctionalCheck> PPFunctionalChecks(const std::vector<std::pair<std::string,std::string>>& elementFitted,
                                                             const std::string& runLabel, const std::vector<int>& runIDs)
    {
        std::vector<PPFunctionalCheck> out;
        for (const auto& [el,fitted] : elementFitted)
        {
            PPFunctionalCheck c{.element=el, .fittedLabel=fitted, .fittedIDs=LibxcIDsOfFitted(fitted), .runLabel=runLabel, .runIDs=runIDs};
            c.match = c.fittedIDs==c.runIDs;
            if (!c.match) if (const auto m=ModelForGTHFitted(fitted)) c.matchingModel=Name(*m);
            out.push_back(std::move(c));
        }
        return out;
    }
    std::vector<PPFunctionalCheck> PPFunctionalChecks(const std::vector<std::pair<std::string,std::string>>& elementFitted, const XCFunctional& run)
    {
        return PPFunctionalChecks(elementFitted, Describe(run), LibxcIDs(run));
    }
    static std::vector<std::pair<std::string,std::string>> FittedOf(const Pseudopotential::PseudopotentialSet& pp, const Structure& st)
    {
        std::vector<std::pair<std::string,std::string>> fitted;
        for (const auto& [el,q] : pp.Species(st)) fitted.emplace_back(el, pp.FittedFunctional(el));
        return fitted;
    }
    std::vector<PPFunctionalCheck> PPFunctionalChecks(const Pseudopotential::PseudopotentialSet& pp, const Structure& st, const XCFunctional& run)
    {
        return PPFunctionalChecks(FittedOf(pp, st), run);
    }
    std::vector<PPFunctionalCheck> PPFunctionalChecks(const Pseudopotential::PseudopotentialSet& pp, const Structure& st, Model run, double xalpha)
    {
        if (IsDFT(run)) return PPFunctionalChecks(pp, st, ModelToXC(run, xalpha));
        if (run!=Model::HF)
            throw std::invalid_argument("Hamiltonian::PPFunctionalChecks: "+Name(run)+" has no pseudopotential route (HF and the DFT models have)");
        return PPFunctionalChecks(FittedOf(pp, st), "Hartree-Fock (exact exchange, no correlation)", {});
    }

    //! THE functional's parts, the ONE place an XCFunctional becomes ExFunctionals (every DFT build below takes them from here).
    //! A libxc id of kind EXCHANGE-CORRELATION (PADE) is the whole functional; any other libxc id is a correlation added to Dirac
    //! exchange (LDA_X, id 1) -- the historical XC::LibXC meaning, which would count exchange twice for an XC id.
    static std::vector<std::shared_ptr<ExFunctional>> MakeXCParts(const XCFunctional& xc)
    {
        switch (xc.kind)
        {
            case XC::SlaterXalpha: return {std::make_shared<SlaterExchange>(xc.alpha)};
            case XC::DiracVWN:     return {std::make_shared<SlaterExchange>(2.0/3.0), std::make_shared<VWN_Correlation>()};
            case XC::LibXC:
            {
                auto f=std::make_shared<Libxc_LDA>(xc.libxcId);
                if (f->IsExchangeCorrelation()) return {f};
                return {std::make_shared<Libxc_LDA>(1), f};
            }
            case XC::LibXCGGA:
                // A GGA is not a list of ExFunctional parts (it is a GGAFunctional, with sigma in its input TYPE), and no Hamiltonian
                // term takes one until GGA stage 2: the setups refuse it first (policy GGARoute), so reaching here is a broken invariant.
                throw std::logic_error("Hamiltonian::MakeXCParts: "+Describe(xc)+" is a GGA, which has no LDA parts and no XC term yet -- "
                                       "the setup should have refused it (policy GGARoute)");
        }
        throw std::logic_error("Hamiltonian::MakeXCParts: an XC kind with no functional");
    }

    //! A CORRECTNESS LIMIT, NOT A POLICY (user ruling 2026-11-06; the one exception to "every combination").
    static const std::string thePeriodicMultipole="site multipoles have no periodic form.  The lattice sum of their potentials is "
        "conditionally convergent, so an answer would depend on the order of summation -- To fix this, please state Delta on a periodic structure";


    //! \brief THE CHEAP PRE-FLIGHT (Group face step 3b; controller rulings 2026-11-21).  Admission AUTHORITY is on the built objects (USER
    //! RULING 2026-11-21, (A)): the Vxc builder asks G to contain the realization's and the point set's \c Forces.  Those answer from the same
    //! two descriptors this asks -- \c BasisSet::Forces(VxcFit, Frame) for the fit family, \c qcMesh::Forces(MeshParams, Frame) for the
    //! point set -- because the KIND of a representation fixes its group's type and the frame only says where (user 2026-11-21).  So this
    //! asks them of the structure's group's frame (\c Group::MakeFrame: a cell's lattice, the atom's site, nothing for a molecule) before
    //! anything is built, and a setup or deck::Vet refuses a bad deck without paying for a basis or a mesh.  A descriptor that fails (the
    //! frame lacks what the kind needs) is the refusal; one that answers is admitted iff G contains its group.
    Outcome<AdmittedVxc,std::string> AdmitVxc(const Structure& st, VxcFit fit, const qcMesh::MeshParams& mp)
    {
        using R=Outcome<AdmittedVxc,std::string>;
        // A MESH OPTION COMBINATION, not a symmetry refusal: a uniform cell mesh reads no angular rule, so a stated angular none
        // (the radial-only set) would be silently ignored -- refused, never substituted (CLAUDE.md, user-reachable choices).
        if (mp.cellKind==qcMesh::UnitCellKind::Uniform && mp.angular==qcMesh::AngularKind::None)
            return R::Fail("the XC mesh: angular none (the radial-only point set) on a uniform cell mesh -- a uniform cell mesh reads no "
                           "angular rule, so the stated angular would be ignored -- To fix this, please state cellKind Becke or Auto for the radial-only set, "
                           "or drop angular none for the uniform mesh");
        const Symmetry::GroupPtr G=st.MakeSymmetry(Symmetry::kAdmissionTolerance);
        if (G->HasLattice() && fit==VxcFit::Multipole) return R::Fail("the multipole Vxc fit: "+thePeriodicMultipole);
        const Symmetry::Frame frame=G->MakeFrame();
        // THE RULE: H_fit within G and H_points within G.
        for (const auto& H : {BasisSet::Forces(fit, frame), qcMesh::Forces(mp, frame)})
        {
            if (!H) return R::Fail(H.Error()+"; this structure's G is "+G->Describe()+" (doc/Pins.md pin 30)");
            if (!G->Contains(*H.Value()))
                return R::Fail("a representation imposes H_R = "+H.Value()->Describe()+", and this structure's G ("+G->Describe()+
                               ") does not contain it (doc/Pins.md pin 30)");
        }
        return R::Ok({fit, mp.cellKind});
    }
    Outcome<CoulombRoute,std::string> AdmitCoulomb(const Structure& st, const CoulombRoute& coulomb, const qcMesh::MeshParams& mp, VxcFit fit)
    {
        using R=Outcome<CoulombRoute,std::string>;
        if (coulomb.route==HartreeRoute::Exact)
        {
            // Exact J has none of a fit's choices: each stated one is refused by its deck key, so nothing stated is silently unused.
            std::string unused;
            auto add=[&](bool stated, const char* key){ if (stated) unused+=(unused.empty() ? "" : ", ")+std::string(key); };
            add(coulomb.fit!=CoulombFit::Auto, "coulomb.fit");             add(coulomb.solver!=CoulombSolver::Auto, "coulomb.solver");
            add(coulomb.metric!=CoulombMetric::Auto, "coulomb.metric");    add(coulomb.constraint!=ChargeConstraint::Auto, "coulomb.constraint");
            add(coulomb.lMax!=0, "coulomb.lMax");                          add(coulomb.nRadial!=0, "coulomb.nRadial");
            add(!coulomb.auxBasis.empty(), "coulomb.auxBasis");
            if (!unused.empty())
                return R::Fail("coulomb.route Exact is the four-centre J, which fits nothing, and "+unused+" choose a fit -- To fix this, please "
                               "drop "+unused+", or state coulomb.route Fit");
            if (st.MakeSymmetry(Symmetry::kAdmissionTolerance)->HasLattice())
                return R::Fail("coulomb.route Exact on a periodic structure: the four-centre J has no lattice sum -- To fix this, please drop coulomb.route");
            return R::Ok(coulomb);
        }
        const bool multipole=coulomb.fit==CoulombFit::Multipole;
        if (multipole)
        {
            if (st.MakeSymmetry(Symmetry::kAdmissionTolerance)->HasLattice()) return R::Fail("the multipole Coulomb fit: "+thePeriodicMultipole);
            if (coulomb.solver==CoulombSolver::DirectSum || coulomb.solver==CoulombSolver::Analytic)
                return R::Fail("a multipole fit's potential is the radial Poisson solve of its channels; a "
                               +std::string(coulomb.solver==CoulombSolver::DirectSum ? "direct sum" : "analytic (ij|delta)")+" runs over points -- "
                               "state the solver RadialPoisson or Auto, or the fit Delta");
        }
        if (coulomb.solver==CoulombSolver::Analytic)
        {
            if (coulomb.fit!=CoulombFit::Delta)
                return R::Fail("coulomb.solver Analytic is the delta fit's (ij|delta_g) potential, and this Hartree route is not the delta fit -- "
                               "To fix this, please state coulomb.fit Delta, or drop coulomb.solver");
            if (st.MakeSymmetry(Symmetry::kAdmissionTolerance)->HasLattice())
                return R::Fail("coulomb.solver Analytic on a periodic structure: the point-charge integrals (ij|delta_g) are the bare 1/r, "
                               "with no lattice sum -- To fix this, please state coulomb.solver Auto");
        }
        const int degree=qcMesh::ExactAngularDegree(mp.angular, mp.angularDegree);   // 0 on the radial-only set
        if ((multipole || fit==VxcFit::Multipole) && coulomb.lMax>MultipoleLMaxBound(degree))
            return R::Fail("lMax "+std::to_string(coulomb.lMax)+" on an angular rule of degree "+std::to_string(degree)+": a multipole fit's "
                           "channels are orthonormal only for 2 lMax <= degree -- state lMax <= "+std::to_string(MultipoleLMaxBound(degree))+
                           " or raise the degree");
        // THE FIT AXES (V-FIT-AXES): which metric x constraint combinations are built, and where each axis exists at all.
        const bool pointFit=coulomb.fit==CoulombFit::Delta || multipole;
        if (pointFit && coulomb.metric!=CoulombMetric::Auto)
            return R::Fail("a stated coulomb.metric on the "+std::string(multipole ? "multipole" : "delta")+" Hartree route: that fit's metric "
                           "is its own diagonal one (and the Coulomb metric of delta functions is singular) -- To fix this, please state "
                           "coulomb.metric Auto, or coulomb.fit Auxiliary for a Gaussian fit in a chosen metric");
        if (pointFit && coulomb.constraint==ChargeConstraint::Charge)
            return R::Fail("a charge constraint on the "+std::string(multipole ? "multipole" : "delta")+" Hartree fit: constraining its charges "
                           "q_g shifts rho uniformly over the mesh and changes the two-term Fock derivation (user ruling 2026-11-25, "
                           "\"the delta basis has special needs\") -- To fix this, please state coulomb.constraint None or Auto");
        if (coulomb.metric==CoulombMetric::Overlap)
            return R::Fail("coulomb.metric Overlap: the overlap-metric Gaussian fit (its Fock needs the dc/dD leg through the overlap "
                           "3-centre tensor) is V-FIT-AXES step 2, not built yet -- To fix this, please state coulomb.metric Coulomb or Auto");
        return R::Ok(coulomb);
    }
    //! The factories' half of \c AdmitCoulomb.
    bool UsesCoulombFitBasis(const CoulombRoute& coulomb) {return coulomb.route==HartreeRoute::Fit && coulomb.fit!=CoulombFit::Delta && coulomb.fit!=CoulombFit::Multipole;}

    //! An unresolved route is a caller that skipped the policy layer (MoleculeSetup / AtomSetup resolve it): a broken invariant, so a throw.
    static void RequireResolvedRoute(const CoulombRoute& coulomb, const char* who)
    {
        if (coulomb.route==HartreeRoute::Auto)
            throw std::logic_error(std::string(who)+": the Coulomb route is unresolved (HartreeRoute::Auto) -- the caller must resolve it first "
                                   "(the policy layer, policy CoulombRoute, or a stated coulomb.route Fit / Exact)");
    }
    static void RequireAdmitted(const Structure& st, const CoulombRoute& coulomb, const qcMesh::MeshParams& mp, VxcFit fit)
    {
        RequireResolvedRoute(coulomb, "Hamiltonian::Factory");
        const auto a=AdmitCoulomb(st,coulomb,mp,fit);
        if (!a) throw std::invalid_argument("Hamiltonian::Factory: refused Coulomb route -- "+a.Error());
    }
    //! The factories' half of \c AdmitVxc: a refused cell is a caller that did not ask first.
    static void RequireAdmitted(const Structure& st, VxcFit fit, const qcMesh::MeshParams& mp)
    {
        const auto a=AdmitVxc(st,fit,mp);
        if (!a) throw std::invalid_argument("Hamiltonian::Factory: refused Vxc cell -- "+a.Error());
    }

    // DFT models can't be built without a mesh + orbital basis; reached only if a caller wrongly routes
    // them through the non-DFT overload.  Shared by both SpinGroup switches below.
    [[noreturn]] static void NeedsResolver()
    {
        throw std::runtime_error("Factory(Model,SpinGroup,st): DFT models (Xalpha/LDA) need the resolver overload "
                                 "Factory(Model,SpinGroup,st,MeshParams,orbitalBasis,xalpha).");
    }

    rHamiltonian* Factory(Model m,SpinGroup p, const st_t& st)
    {
        switch (m)
        {
            case Model::E1:  return new Ham_1E(st, p);
            case Model::HF:
            {
                const CoulombFitSlot<double> noFit;   // the exact J reads no fit; the slot lives for the ctor only
                MolecularTermContext ctx(st, nullptr);
                return new Ham_HF(ctx, CoulombRoute{.route=HartreeRoute::Exact}, noFit, p);
            }
            // Dirac: ALWAYS Polarized -- spin lives inside the double group's (κ,m_j) blocks and the tree
            // has no folded form for them, so the requested subgroup cannot be honoured and is not
            // pretended to be (see the namespace note in Internal/Hamiltonians.C).
            case Model::DE1: return new Ham_DHF_1E(st);
            case Model::DHF: return new Ham_DHF(st);
            case Model::Xalpha:
            case Model::LDA:
            case Model::PADE:
            case Model::PBE:
            case Model::PBEsol:
            case Model::BLYP:
            case Model::PBE0:
                NeedsResolver();
        }
        assert(false); return nullptr;
    }
    // Map a DFT Model token to its XCFunctional.  The friendly Model shorthand is just a default-parameter
    // XCFunctional; finer control (libxc ids, non-default correlation) goes through XCFunctional directly.
    XCFunctional ModelToXC(Model m, double xalpha)
    {
        switch (m)
        {
            case Model::Xalpha: return {XC::SlaterXalpha, xalpha};
            case Model::LDA:    return {XC::DiracVWN};
            case Model::PADE:   return {.kind=XC::LibXC, .libxcId=kLibxcPADE};
            case Model::PBE:    return {.kind=XC::LibXCGGA, .libxcId=kLibxcPBEx,    .libxcCorrId=kLibxcPBEc};
            case Model::PBEsol: return {.kind=XC::LibXCGGA, .libxcId=kLibxcPBEsolx, .libxcCorrId=kLibxcPBEsolc};
            case Model::BLYP:   return {.kind=XC::LibXCGGA, .libxcId=kLibxcB88,     .libxcCorrId=kLibxcLYP};
            //! PBE0 (Adamo & Barone 1999; Perdew, Ernzerhof & Burke 1996): a = 1/4, the PBE exchange's coefficient from the adiabatic
            //! connection argument.  libxc's HYB_GGA_XC_PBEH is the same sum; ours is built from its parts so the 0.75 scales OUR exchange.
            case Model::PBE0:   return {.kind=XC::LibXCGGA, .libxcId=kLibxcPBEx,    .libxcCorrId=kLibxcPBEc, .exactExchange=kPBE0ExactExchange};
            default: throw std::invalid_argument("Hamiltonian::ModelToXC: "+Name(m)+" is not a DFT model, so it has no functional");
        }
    }

    //! A GGA choice as its functional: one \c Libxc_GGA per part (THROWS for an id that is not a pure GGA), summed.  GGA stage 2's term
    //! factory takes it from here; until then only the query below asks it.
    //! A GGA HYBRID (exactExchange a != 0) scales its EXCHANGE part by 1-a here (ScaledGGAFunctional, one composite, one gather); the
    //! exact a*K is the term factory's mixer beside it.  An exchange-correlation id has no separable exchange to scale: THROWS (the
    //! setup's policy Hybrid refuses it first; the factory checks again because the id is user-reachable).
    static std::shared_ptr<const GGAFunctional> MakeGGAFunctional(const XCFunctional& xc)
    {
        auto x=std::make_shared<Libxc_GGA>(xc.libxcId);
        if (xc.exactExchange!=0.0 && x->IsExchangeCorrelation())
            throw std::invalid_argument("Hamiltonian::MakeGGAFunctional: "+Describe(xc)+": libxc id "+std::to_string(xc.libxcId)+" is a whole "
                                        "exchange-correlation functional, with no separable exchange part for a hybrid's (1-a)");
        std::vector<std::shared_ptr<const GGAFunctional>> parts{
            xc.exactExchange==0.0 ? std::shared_ptr<const GGAFunctional>(x) : std::make_shared<ScaledGGAFunctional>(1.0-xc.exactExchange, x)};
        if (xc.libxcCorrId) parts.push_back(std::make_shared<Libxc_GGA>(xc.libxcCorrId));
        return std::make_shared<CompositeGGAFunctional>(std::move(parts));
    }

    //! THE FACTORY ASKS THE FUNCTIONAL (user, 2026-11-20: "the sampler should know (or be able to ask) Exc if σ are needed or not"):
    //! the choice is built as its functional, of the face its kind names, and that object answers.
    bool ConsumesDensityGradient(const XCFunctional& xc)
    {
        if (xc.kind==XC::LibXCGGA) return MakeGGAFunctional(xc)->ConsumesDensityGradient();
        return CompositeExFunctional(MakeXCParts(xc)).ConsumesDensityGradient();
    }

    LDAResponse MakeLDAResponse(const XCFunctional& xc, const rvec_t& up, const rvec_t& dn)
    {
        if (xc.kind==XC::LibXCGGA)
            throw std::invalid_argument("Hamiltonian::MakeLDAResponse: "+Describe(xc)+" is a GGA -- its response needs grad rho");
        if (up.size()!=dn.size()) throw std::invalid_argument("Hamiltonian::MakeLDAResponse: the two spin channels differ in length");
        const CompositeExFunctional f(MakeXCParts(xc));
        const size_t n=up.size();
        LDAResponse r{rvec_t(n),rvec_t(n),rvec_t(n),rvec_t(n),rvec_t(n),rvec_t(n)};
        for (size_t g=0;g<n;g++)
        {
            const double u=up[g], d=dn[g];
            r.e  [g]=f.GetExcDensity(u,d);
            r.vUp[g]=f.GetVxc(u,d,Spin::Up);
            r.vDn[g]=f.GetVxc(u,d,Spin::Down);
            r.fUU[g]=f.GetFxc(u,d,Spin::Up,  Spin::Up);
            r.fUD[g]=f.GetFxc(u,d,Spin::Up,  Spin::Down);
            r.fDD[g]=f.GetFxc(u,d,Spin::Down,Spin::Down);
        }
        return r;
    }

    // THE single DFT build site: an XCFunctional choice -> the concrete polymorphic Hamiltonian, building
    // the Internal ExFunctional where one is needed.  Every other DFT entry point (the Model resolver, the
    // alpha convenience) funnels through here, so the functional->Hamiltonian mapping lives in ONE place.
    // The functional internals never leak past this switch; if/else returns keep the U/P pointer types clean.
    //! The XC choice as the term factory takes it: a GGA as its functional, any other kind as its parts (Slater X\f$\alpha\f$ is the one
    //! part; each part contributes its OWN eps, so E_c is the correct integral eps_c rho, not the 3/4 exchange virial; libxc is spin-native
    //! through its XC_POLARIZED contract, 2026-10-21).
    //! THE HYBRID's DFT side: the parts with the EXCHANGE one scaled by 1-a (ScaledExFunctional: one composite, one gather).  The exchange
    //! part is the separable one MakeXCParts puts FIRST (Slater / Xalpha / libxc's LDA_X); a single exchange-correlation id has none to scale.
    //! The setup refuses what has none (policy Hybrid), so reaching a throw here is a broken invariant.
    static std::vector<std::shared_ptr<ExFunctional>> HybridParts(const XCFunctional& xc)
    {
        const double a=xc.exactExchange;
        std::vector<std::shared_ptr<ExFunctional>> parts=MakeXCParts(xc);
        const bool combinedXC = xc.kind==XC::LibXC && parts.size()==1;
        if (combinedXC)
            throw std::logic_error("Hamiltonian::MakeXCChoice: "+Describe(xc)+" has no separable exchange part for a hybrid's (1-a) -- the setup "
                                   "should have refused it (policy Hybrid)");
        parts[0]=std::make_shared<ScaledExFunctional>(1.0-a, parts[0]);
        return parts;
    }
    static XCChoice MakeXCChoice(const XCFunctional& xc)
    {
        if (xc.kind==XC::LibXCGGA) return XCChoice{.gga=MakeGGAFunctional(xc), .exactExchange=xc.exactExchange};   // GGA stage 2; PBE0
        if (xc.exactExchange!=0.0) return XCChoice{.parts=HybridParts(xc), .exactExchange=xc.exactExchange};
        return XCChoice{.parts=MakeXCParts(xc)};
    }

    //! A handed-in molecular share, checked against this call's inputs (\c RequireBuiltFrom THROWS on any difference) and reported where the
    //! build rows would be, when a Hamiltonian before this one filled it; passed through untouched when it is empty (this one fills it) or null.
    static std::shared_ptr<MolecularXCShare> CheckedShare(std::shared_ptr<MolecularXCShare> share, const qcMesh::MeshParams& mp,
                                                          const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry)
    {
        if (!share || !share->quadrature) return share;
        const XCQuadrature& q=*share->quadrature;
        RequireBuiltFrom(q, mp, meshMaker, symmetry);
        const bool withFit=share->delta || share->repDelta;
        {
            qchem::report::Scope here("nonlinearMesh");
            qchem::report::Set("xcQuadrature", "handed in, built by "+q.builtBy);
            qchem::report::Set("deltaFit", withFit ? "handed in with its Phi tables" : "not built yet");
        }
        std::cout<<"[XC quadrature] handed in, built by "<<q.builtBy<<" ("<<q.quadrature.size()<<" points"
                 <<(withFit ? ", with its δ fit and Phi tables" : "")<<"): not rebuilt"<<std::endl;
        return share;
    }

    rHamiltonian* Factory(SpinGroup p, const st_t& st, const XCFunctional& xc, const qcMesh::MeshParams& mp, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const rbs_t* bs,
                          const CoulombFitSlot<double>& coulombFit, XCRoute fit, const CoulombRoute& coulomb, std::shared_ptr<MolecularXCShare> share)
    {
        RequireAdmitted(*st,fit.fit,mp);
        RequireAdmitted(*st,coulomb,mp,fit.fit);
        MolecularTermContext ctx(st, bs, mp, meshMaker, symmetry, CheckedShare(std::move(share), mp, meshMaker, symmetry));   // ONE per Hamiltonian: the XC quadrature + δ fit both terms share (P2)
        return new Ham_DFT(ctx, MakeXCChoice(xc), fit, coulomb, coulombFit, p);
    }

    //! \brief HARTREE-FOCK ON THE MOLECULAR FACTORY'S INPUTS: the exact four-centre J (the model's own Coulomb term), or -- a stated
    //! Gaussian fit -- RI-J HF (a fitted J, the exchange exact).  An UNRESOLVED route THROWS (\c RequireResolvedRoute); route Fit with the
    //! fit unstated is the model's own J, exact (the pre-2026-11-27 spelling of "nothing stated").  A δ or multipole Hartree puts ρ on a mesh, so the context then carries the one \a mp names (the policy layer
    //! refuses that pairing for now: an HF run sizes no mesh; the library builds it).
    static rHamiltonian* FactoryHF(SpinGroup p, const st_t& st, const qcMesh::MeshParams& mp, const qcMesh::MeshMaker& meshMaker,
                                   const qcMesh::SymmetrySource& symmetry, const rbs_t* bs, const CoulombFitSlot<double>& coulombFit, CoulombRoute coulomb)
    {
        RequireResolvedRoute(coulomb, "Hamiltonian::Factory (HF)");
        if (coulomb.route==HartreeRoute::Fit && coulomb.fit==CoulombFit::Auto) coulomb.route=HartreeRoute::Exact;
        const bool onMesh=coulomb.route==HartreeRoute::Fit && !UsesCoulombFitBasis(coulomb);
        if (onMesh)
        {
            RequireAdmitted(*st,coulomb,mp,VxcFit::Delta);
            MolecularTermContext ctx(st, bs, mp, meshMaker, symmetry);
            return new Ham_HF(ctx, coulomb, coulombFit, p);
        }
        MolecularTermContext ctx(st, bs);
        return new Ham_HF(ctx, coulomb, coulombFit, p);
    }

    // The unified one-call resolver: HF/1-e/Dirac build directly; DFT Models map to an XCFunctional and
    // delegate to the single build site above -- so the Model token never leaks past here, and the DFT
    // build logic is NOT duplicated between this and the XCFunctional resolver.
    rHamiltonian* Factory(Model m,SpinGroup p,const st_t& st, const qcMesh::MeshParams& mp, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const rbs_t* bs,
                          const CoulombFitSlot<double>& coulombFit, double xalpha, XCRoute fit, const CoulombRoute& coulomb, std::shared_ptr<MolecularXCShare> share)
    {
        if (m==Model::HF) return FactoryHF(p, st, mp, meshMaker, symmetry, bs, coulombFit, coulomb);   // exact J, or RI-J HF
        if (!IsDFT(m)) return Factory(m,p,st);                       // the other non-DFT models: mp/bs/xalpha unused
        return Factory(p, st, ModelToXC(m,xalpha), mp, meshMaker, symmetry, bs, coulombFit, fit, coulomb, std::move(share));    // DFT: Model -> XCFunctional -> Hamiltonian
    }

    // Convenience: the Slater-Xalpha functional by alpha alone.
    rHamiltonian* Factory(SpinGroup p,const st_t& st,double alpha, const qcMesh::MeshParams& mp, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const rbs_t* bs,
                          const CoulombFitSlot<double>& coulombFit)
    {
        return Factory(p, st, XCFunctional{XC::SlaterXalpha, alpha}, mp, meshMaker, symmetry, bs, coulombFit);
    }

    // Pseudopotential front door: the all-electron nuclear attraction -> GTH local + KB nonlocal PP, LDA XC.
    rHamiltonian* Factory(SpinGroup p, const st_t& st, const std::string& element, int valence,
                         const qcMesh::MeshParams& mp, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const rbs_t* bs, const CoulombFitSlot<double>& coulombFit, XCRoute fit,
                         const CoulombRoute& coulomb, const XCFunctional& xc, std::shared_ptr<MolecularXCShare> share)
    {
        RequireAdmitted(*st,fit.fit,mp);
        RequireAdmitted(*st,coulomb,mp,fit.fit);
        const Pseudopotential::GTH_PP gth=Pseudopotential::GetGTH(element,"LDA",valence);
        MolecularTermContext ctx(st, bs, mp, meshMaker, symmetry, CheckedShare(std::move(share), mp, meshMaker, symmetry));
        return new Ham_PP(ctx, std::make_shared<const Pseudopotential::HGH_LocalPotential>(gth.local),
                          std::make_shared<const Pseudopotential::HGH_SeparablePotential>(gth.nonlocal), MakeXCChoice(xc), fit, coulomb, coulombFit, p);
    }

    //! The molecular PP model of the run's set over \a st's species: the per-Z local router and the per-Z KB router, each species at the
    //! set's valence variant for the set's functional.  The ONE place both molecular PP doors (XC and HF) look it up.
    struct MolecularPP
    {
        std::shared_ptr<const Pseudopotential::LocalPotential>          local;
        std::shared_ptr<const BasisSet::SpeciesProjectorSet_R>          projectors;
    };
    static MolecularPP MolecularPPOf(const Pseudopotential::PseudopotentialSet& pp, const Structure& st)
    {
        const auto species=pp.Species(st);
        auto sep=std::make_shared<Pseudopotential::MultiSpecies_SeparablePotential>();   // the per-Z KB router
        for (const auto& [element, q] : species)
            sep->Add(thePeriodicTable().GetZ(element),
                     std::make_shared<const Pseudopotential::HGH_SeparablePotential>(Pseudopotential::GetGTH(element,pp.Functional(),q).nonlocal));
        return {Pseudopotential::MakeMultiSpeciesLocal(species, pp.Functional()), std::move(sep)};
    }

    //! HARTREE-FOCK ON A PSEUDIZED ONE-ELECTRON PART, both PP doors' (the molecule's per-species routers, the pseudo-atom's one element):
    //! HF's own J, resolved as FactoryHF resolves it (route Fit with the fit unstated is the exact four-centre J; a δ / multipole J needs
    //! the mesh), and exact exchange.  The context carries the mesh for a PP term a block cannot assemble in closed form (a radial basis).
    static rHamiltonian* HartreeFockOnPP(SpinGroup p, const st_t& st, const MolecularPP& model, const qcMesh::MeshParams& mp,
                                         const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const rbs_t* bs,
                                         const CoulombFitSlot<double>& coulombFit, CoulombRoute coulomb)
    {
        RequireResolvedRoute(coulomb, "Hamiltonian::Factory (HF + pseudopotential)");
        if (coulomb.route==HartreeRoute::Fit && coulomb.fit==CoulombFit::Auto) coulomb.route=HartreeRoute::Exact;
        if (coulomb.route==HartreeRoute::Fit && !UsesCoulombFitBasis(coulomb)) RequireAdmitted(*st,coulomb,mp,VxcFit::Delta);
        MolecularTermContext ctx(st, bs, mp, meshMaker, symmetry);
        return new Ham_PP(ctx, model.local, model.projectors, coulomb, coulombFit, p);
    }

    // Multi-species pseudopotential front door: per-Z router PP so each atom gets its own GTH pseudopotential.
    rHamiltonian* Factory(SpinGroup p, const st_t& st, const Pseudopotential::PseudopotentialSet& pp,
                         const qcMesh::MeshParams& mp, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const rbs_t* bs, const CoulombFitSlot<double>& coulombFit, XCRoute fit,
                         const CoulombRoute& coulomb, const XCFunctional& xc, std::shared_ptr<MolecularXCShare> share)
    {
        RequireAdmitted(*st,fit.fit,mp);
        RequireAdmitted(*st,coulomb,mp,fit.fit);
        const MolecularPP model=MolecularPPOf(pp, *st);
        MolecularTermContext ctx(st, bs, mp, meshMaker, symmetry, CheckedShare(std::move(share), mp, meshMaker, symmetry));
        return new Ham_PP(ctx, model.local, model.projectors, MakeXCChoice(xc), fit, coulomb, coulombFit, p);
    }

    // The pseudopotential door for a MODEL: HF on the pseudized one-electron part, or a DFT model through the XC door above.
    rHamiltonian* Factory(Model m, SpinGroup p, const st_t& st, const Pseudopotential::PseudopotentialSet& pp,
                         const qcMesh::MeshParams& mp, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const rbs_t* bs,
                         const CoulombFitSlot<double>& coulombFit, double xalpha, XCRoute fit, const CoulombRoute& coulomb,
                         std::shared_ptr<MolecularXCShare> share)
    {
        if (IsDFT(m)) return Factory(p, st, pp, mp, meshMaker, symmetry, bs, coulombFit, fit, coulomb, ModelToXC(m, xalpha), std::move(share));
        if (m!=Model::HF)
            throw std::invalid_argument("Hamiltonian::Factory: "+Name(m)+" has no pseudopotential route (HF and the DFT models have)");
        const MolecularPP model=MolecularPPOf(pp, *st);
        return HartreeFockOnPP(p, st, model, mp, meshMaker, symmetry, bs, coulombFit, coulomb);
    }

    // The single-element pseudopotential door for a MODEL (the radial pseudo-atom's): HF, or a DFT model through the single-element XC door.
    rHamiltonian* Factory(Model m, SpinGroup p, const st_t& st, const std::string& element, int valence,
                         const qcMesh::MeshParams& mp, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const rbs_t* bs,
                         const CoulombFitSlot<double>& coulombFit, double xalpha, XCRoute fit, const CoulombRoute& coulomb,
                         std::shared_ptr<MolecularXCShare> share)
    {
        if (IsDFT(m)) return Factory(p, st, element, valence, mp, meshMaker, symmetry, bs, coulombFit, fit, coulomb, ModelToXC(m, xalpha), std::move(share));
        if (m!=Model::HF)
            throw std::invalid_argument("Hamiltonian::Factory: "+Name(m)+" has no pseudopotential route (HF and the DFT models have)");
        const Pseudopotential::GTH_PP gth=Pseudopotential::GetGTH(element,"LDA",valence);   // the XC door's entry
        const MolecularPP model{std::make_shared<const Pseudopotential::HGH_LocalPotential>(gth.local),
                                std::make_shared<const Pseudopotential::HGH_SeparablePotential>(gth.nonlocal)};
        return HartreeFockOnPP(p, st, model, mp, meshMaker, symmetry, bs, coulombFit, coulomb);
    }

    // The SOLID front door (Step 4): the cHamiltonian twin of the PP factory above.
    // The solid door's term stack without the dispersion term (the body below Factory); Factory adds Edisp_D3 when asked.
    cHamiltonian* SolidHamiltonian(SpinGroup p, const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons,
                          const Pseudopotential::PseudopotentialSet& pp, const qcMesh::MeshParams& quadratureMesh, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, XCRoute fit,
                          std::vector<HubbardManifold> hubbard, const XCFunctional& xc,
                          ChargeDensity::LatticeSummedSet vxcAux, const TermInputs& given);
    cHamiltonian* Factory(SpinGroup p, const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons,
                          const Pseudopotential::PseudopotentialSet& pp, const qcMesh::MeshParams& quadratureMesh, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, XCRoute fit,
                          std::vector<HubbardManifold> hubbard, const XCFunctional& xc,
                          ChargeDensity::LatticeSummedSet vxcAux, const TermInputs& given, const DispersionTerm& dispersion)
    {
        cHamiltonian* h=SolidHamiltonian(p, st, bs, coulombFit, numElectrons, pp, quadratureMesh, meshMaker, symmetry, std::move(fit), std::move(hubbard), xc,
                                         std::move(vxcAux), given);
        if (dispersion.model!=Dispersion::None)
        {
            qchem::report::Timed timed("setup: D3 dispersion");
            h->Add(new Edisp_D3<dcmplx>(st, dispersion.lattice, dispersion.params, dispersion.epsPerAtom));
        }
        return h;
    }
    cHamiltonian* SolidHamiltonian(SpinGroup p, const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons,
                          const Pseudopotential::PseudopotentialSet& pp, const qcMesh::MeshParams& quadratureMesh, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, XCRoute fit,
                          std::vector<HubbardManifold> hubbard, const XCFunctional& xc,
                          ChargeDensity::LatticeSummedSet vxcAux, const TermInputs& given)
    {
        RequireAdmitted(*st,fit.fit,quadratureMesh);
        // A hybrid needs its a*K beside the (1-a)-scaled exchange; the periodic route has no exact exchange, so building the DFT side alone
        // would be a SILENT substitution (0.75 E_x and nothing else).  The setup refuses it first (SolidOptions); this is the library's check.
        if (xc.exactExchange!=0.0)
            throw std::invalid_argument("Hamiltonian::Factory (solid): "+Describe(xc)+" is a hybrid, and there is no periodic exact exchange");
        if (xc.kind==XC::LibXCGGA)   // GGA stage 3: the periodic point route (the setup admitted it: policy GGARoute)
            return new Ham_PW_DFT(st, bs, coulombFit, numElectrons, meshMaker, symmetry, pp.Species(*st), pp.Functional(), quadratureMesh, fit, p, std::move(hubbard), {},
                                  std::move(vxcAux), MakeGGAFunctional(xc), given.xcQuadrature);
        return new Ham_PW_DFT(st, bs, coulombFit, numElectrons, meshMaker, symmetry, pp.Species(*st), pp.Functional(), quadratureMesh, fit, p, std::move(hubbard), MakeXCParts(xc),
                              std::move(vxcAux), {}, given.xcQuadrature);
    }

    // The solid door's XC quadrature, built as the factory above would build it (the same parts, recipe and builder), for a caller to hand in.
    std::shared_ptr<const XCQuadrature> MakeXCQuadrature(const qcMesh::MeshParams& quadratureMesh, const XCRoute& route, const XCFunctional& xc,
                                                         const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry,
                                                         std::string builtBy)
    {
        if (!BuildsXCQuadrature(quadratureMesh, route.fit)) return nullptr;
        // The GGA door hands the term no LDA parts (its fit-grid density is then the default LDA's), exactly as the factory above.
        const qcMesh::MeshParams mp=XCQuadratureParams(quadratureMesh, xc.kind==XC::LibXCGGA ? std::vector<std::shared_ptr<ExFunctional>>{} : MakeXCParts(xc));
        auto q=std::make_shared<XCQuadrature>();
        {
            qchem::report::Timed timed("setup: XC quadrature build (mesh + fold are its children)");
            q->quadrature=BuildMeshQuadrature(meshMaker, symmetry, mp);
        }
        q->params  =mp;
        q->ops     =symmetry.MeshOps();
        q->averaged=symmetry.AveragesDensityOverOrbits();
        q->geometry=meshMaker.Geometry();
        q->builtBy =std::move(builtBy);
        return q;
    }

    std::string XCQuadratureDiffers(const XCQuadrature& q, const qcMesh::MeshParams& quadratureMesh, const XCRoute& route, const XCFunctional& xc,
                                    const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry)
    {
        if (!BuildsXCQuadrature(quadratureMesh, route.fit)) return " the route builds no XC quadrature;";
        const qcMesh::MeshParams mp=XCQuadratureParams(quadratureMesh, xc.kind==XC::LibXCGGA ? std::vector<std::shared_ptr<ExFunctional>>{} : MakeXCParts(xc));
        return QuadratureDifferences(q, mp, meshMaker, symmetry);
    }

}