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
import qchem.Timing;      // the timing ledger
import qchem.Symmetry.Group;                             // the pre-flight asks the structure's group (HasLattice, Contains O(3))
import qchem.Hamiltonian.Internal.Hubbard;               // Hubbard_U::MakeSet / SetDiffers: the +U set a caller hands in (TermInputs)
import qchem.Hamiltonian.Internal.Dispersion;            // Edisp_D3: the dispersion term the solid door adds (DispersionTerm)

namespace qchem::Hamiltonian
{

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
                          const CoulombFitSlot<double>& coulombFit, XCRoute fit, const CoulombRoute& coulomb, std::shared_ptr<MolecularXCShare> share,
                          std::shared_ptr<NuclearShare> nuclear)
    {
        RequireAdmitted(*st,fit.fit,mp);
        RequireAdmitted(*st,coulomb,mp,fit.fit);
        MolecularTermContext ctx(st, bs, mp, meshMaker, symmetry, CheckedShare(std::move(share), mp, meshMaker, symmetry), std::move(nuclear));   // ONE per Hamiltonian: the XC quadrature + δ fit both terms share (P2)
        return new Ham_DFT(ctx, MakeXCChoice(xc), fit, coulomb, coulombFit, p);
    }

    //! \brief HARTREE-FOCK ON THE MOLECULAR FACTORY'S INPUTS: the exact four-centre J (the model's own Coulomb term), or -- a stated
    //! Gaussian fit -- RI-J HF (a fitted J, the exchange exact).  An UNRESOLVED route THROWS (\c RequireResolvedRoute); route Fit with the
    //! fit unstated is the model's own J, exact (the pre-2026-11-27 spelling of "nothing stated").  A δ or multipole Hartree puts ρ on a mesh, so the context then carries the one \a mp names (the policy layer
    //! refuses that pairing for now: an HF run sizes no mesh; the library builds it).
    static rHamiltonian* FactoryHF(SpinGroup p, const st_t& st, const qcMesh::MeshParams& mp, const qcMesh::MeshMaker& meshMaker,
                                   const qcMesh::SymmetrySource& symmetry, const rbs_t* bs, const CoulombFitSlot<double>& coulombFit, CoulombRoute coulomb,
                                   std::shared_ptr<NuclearShare> nuclear)
    {
        RequireResolvedRoute(coulomb, "Hamiltonian::Factory (HF)");
        if (coulomb.route==HartreeRoute::Fit && coulomb.fit==CoulombFit::Auto) coulomb.route=HartreeRoute::Exact;
        const bool onMesh=coulomb.route==HartreeRoute::Fit && !UsesCoulombFitBasis(coulomb);
        if (onMesh)
        {
            RequireAdmitted(*st,coulomb,mp,VxcFit::Delta);
            MolecularTermContext ctx(st, bs, mp, meshMaker, symmetry, {}, std::move(nuclear));
            return new Ham_HF(ctx, coulomb, coulombFit, p);
        }
        MolecularTermContext ctx(st, bs, std::move(nuclear));
        return new Ham_HF(ctx, coulomb, coulombFit, p);
    }

    // The unified one-call resolver: HF/1-e/Dirac build directly; DFT Models map to an XCFunctional and
    // delegate to the single build site above -- so the Model token never leaks past here, and the DFT
    // build logic is NOT duplicated between this and the XCFunctional resolver.
    rHamiltonian* Factory(Model m,SpinGroup p,const st_t& st, const qcMesh::MeshParams& mp, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const rbs_t* bs,
                          const CoulombFitSlot<double>& coulombFit, double xalpha, XCRoute fit, const CoulombRoute& coulomb, std::shared_ptr<MolecularXCShare> share,
                          std::shared_ptr<NuclearShare> nuclear)
    {
        if (m==Model::HF) return FactoryHF(p, st, mp, meshMaker, symmetry, bs, coulombFit, coulomb, std::move(nuclear));   // exact J, or RI-J HF
        if (!IsDFT(m)) return Factory(m,p,st);                       // the other non-DFT models: mp/bs/xalpha unused
        return Factory(p, st, ModelToXC(m,xalpha), mp, meshMaker, symmetry, bs, coulombFit, fit, coulomb, std::move(share), std::move(nuclear));    // DFT: Model -> XCFunctional -> Hamiltonian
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
    Ham_PW_DFT* SolidHamiltonian(SpinGroup p, const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons,
                          const Pseudopotential::PseudopotentialSet& pp, const qcMesh::MeshParams& quadratureMesh, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, XCRoute fit,
                          std::vector<HubbardManifold> hubbard, const XCFunctional& xc,
                          ChargeDensity::LatticeSummedSet vxcAux, const TermInputs& given);
    BuiltHamiltonian<dcmplx> Factory(SpinGroup p, const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons,
                          const Pseudopotential::PseudopotentialSet& pp, const qcMesh::MeshParams& quadratureMesh, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, XCRoute fit,
                          std::vector<HubbardManifold> hubbard, const XCFunctional& xc,
                          ChargeDensity::LatticeSummedSet vxcAux, const TermInputs& given, const DispersionTerm& dispersion)
    {
        Ham_PW_DFT* concrete=SolidHamiltonian(p, st, bs, coulombFit, numElectrons, pp, quadratureMesh, meshMaker, symmetry, std::move(fit), std::move(hubbard), xc,
                                              std::move(vxcAux), given);
        BuiltHamiltonian<dcmplx> out{std::unique_ptr<cHamiltonian>(concrete), concrete->MakeHubbardHandle()};
        if (dispersion.model!=Dispersion::None)
        {
            qchem::report::Timed timed("setup: D3 dispersion");
            out.hamiltonian->Add(new Edisp_D3<dcmplx>(st, dispersion.lattice, dispersion.params, dispersion.epsPerAtom));
        }
        return out;
    }
    Ham_PW_DFT* SolidHamiltonian(SpinGroup p, const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons,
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
                                  std::move(vxcAux), MakeGGAFunctional(xc), given);
        return new Ham_PW_DFT(st, bs, coulombFit, numElectrons, meshMaker, symmetry, pp.Species(*st), pp.Functional(), quadratureMesh, fit, p, std::move(hubbard), MakeXCParts(xc),
                              std::move(vxcAux), {}, given);
    }

    // The +U projector set, built as the +U term builds its own (Hubbard_U::MakeSet), for a caller to build once per point and hand in.
    std::shared_ptr<const BasisSet::GaussianAtomCentredSet> MakeHubbardSet(const Structure& st, const std::vector<HubbardManifold>& manifolds)
    {return Hubbard_U::MakeSet(st, manifolds);}
    std::string HubbardSetDiffers(const BasisSet::GaussianAtomCentredSet* set, const Structure& st, const std::vector<HubbardManifold>& manifolds)
    {return Hubbard_U::SetDiffers(set, st, manifolds);}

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