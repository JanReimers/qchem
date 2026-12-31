// File: Hamiltonian/Imp/Model.C  The model vocabulary's names, libxc identities and admission rules (moved from Imp/Factory.C, D-BUILD-BLAST).
module qchem.Hamiltonian.Model;
import std.compat;
import qchem.MeshFactory.Maker;   // qcMesh::Forces: the group that a stated set of points forces
import qchem.Hamiltonian.Internal.Libxc_LDA;   // LibxcIDs: is a libxc LDA id exchange-correlation?
import qchem.Symmetry.Group;                   // the pre-flight asks the structure's group (HasLattice, Contains O(3))

namespace qchem::Hamiltonian
{

    bool IsDFT(Model m) {return m==Model::Xalpha || m==Model::LDA || m==Model::PADE || m==Model::PBE || m==Model::PBEsol || m==Model::BLYP || m==Model::PBE0;}

    //! libxc's id for the Goedecker-Teter-Hutter Padé LDA (LDA_XC_TETER93): CP2K's XC_FUNCTIONAL PADE, the GTH-PADE PPs' own.
    static constexpr int kLibxcPADE=20;
    static constexpr int kLibxcPZ81=9;   // LDA_C_PZ: Perdew & Zunger, PRB 23, 5048 (1981)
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
            case XC::LibXC:        return xc.libxcId==kLibxcPADE ? "PADE (libxc LDA_XC_TETER93)"
                                        : xc.libxcId==kLibxcPZ81 ? "LDA (Dirac + PZ81, libxc LDA_X + LDA_C_PZ)" : "libxc LDA id "+std::to_string(xc.libxcId);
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
    std::vector<PPFunctionalCheck> PPFunctionalChecks(const std::vector<std::pair<std::string,std::string>>& elementFitted,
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

    std::string Name(LDACorrelation c) {return c==LDACorrelation::PZ81 ? "PZ81" : "VWN5";}
    std::optional<LDACorrelation> LDACorrelationFromName(const std::string& n)
    {
        if (n=="VWN5") return LDACorrelation::VWN5;
        if (n=="PZ81") return LDACorrelation::PZ81;
        return std::nullopt;
    }
    XCFunctional ModelToXC(Model m, double xalpha, LDACorrelation c)
    {
        if (c==LDACorrelation::VWN5) return ModelToXC(m, xalpha);
        if (m!=Model::LDA)
            throw std::invalid_argument("Hamiltonian::ModelToXC: the LDA correlation "+Name(c)+" names LDA's correlation; "+Name(m)+" carries its own");
        return {.kind=XC::LibXC, .libxcId=kLibxcPZ81};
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

} // namespace
