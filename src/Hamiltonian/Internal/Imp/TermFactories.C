// File: Hamiltonian/Internal/Imp/TermFactories.C  The molecular term factories' bodies (V-HAM-COMPOSE step 1: moved unchanged from
// Imp/Hamiltonians.C; step 2: each returns a Term record; see the interface for the map).
module qchem.Hamiltonian.Internal.TermFactories;
import std.compat;
import qchem.Hamiltonian.Internal.Terms;
import qchem.Hamiltonian.Internal.Mixed;            // the hybrid: 1*V_xc^DFT + a*V_xc^HF (V-HAM-COMPOSE step 3)
import qchem.Types;                               // rsmat_t / rmat_t (RequireInvariantPairProducts)
import qchem.Symmetry.Unit;                       // UnitQN: the molecular fit lineage's trivial irrep
import qchem.Hamiltonian.Types;
import qchem.Fitting.ExactHartree;               // the Gaussian fit's own error, measured
import qchem.Fitting.CoulombOperator;            // the δ-fit Hartree route: the fitter (the operators are qcMesh's, re-exported)
import qchem.BasisSet.CoulombDeltaFit_IBS;       // a δ basis with its Coulomb integrals
import qchem.Mesh.Radial;                         // MakeRadial: the radial rule the Poisson operator shares with the mesh
import qchem.Mesh.Angular;                        // MakeAngular: the site multipoles' angular rule, from the same recipe
import qchem.Structure;
import qchem.Reporting;                           // the nonlinearMesh route announcement, the term scopes and their fitbasis rows
import qchem.ChargeDensity.DensitySampler;        // MakeAuxiliaryFitSampler
import qchem.Symmetry.Group;                      // admission on the built objects: G->Contains(*Forces()) (step 3b)
import qchem.Hamiltonian.Internal.Vxc_DFT_GGA;    // the GGA XC term (GGA stage 2)
import qchem.Hamiltonian.Internal.PWTerms;        // tVxc_DFT: the LDA XC term
import qchem.BasisSet.ImplicitAngular_IBS;        // the radial capability (NeedsPPQuadrature)
import qchem.Mesh.Recipe;                         // ExactAngularDegree (the XC term's lMax)

namespace qchem::Hamiltonian
{
InvariantOnly::InvariantOnly(const qcMesh::SymmetrySource& s) : itsS(s) {}
std::vector<Symmetry::SymOp> InvariantOnly::MeshOps() const {return itsS.MeshOps();}
bool InvariantOnly::AveragesDensityOverOrbits() const {return false;}

MolecularTermContext::MolecularTermContext(const st_t& st, const rbs_t* bs, const qcMesh::MeshParams& mp, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry,
                                           std::shared_ptr<MolecularXCShare> share, std::shared_ptr<NuclearShare> nuclear)
    : itsSt(st), itsBs(bs), itsMp(mp), itsMeshMaker(&meshMaker), itsSymmetry(&symmetry), itsShare(share ? std::move(share) : std::make_shared<MolecularXCShare>())
    , itsNuclear(std::move(nuclear))
{
    if (itsShare->basis && itsShare->basis!=bs)
        throw std::logic_error("MolecularTermContext: the handed-in XC share's δ fits tabulate another orbital basis -- a share is handed only "
                               "to Hamiltonians on the basis it was built for");
}
MolecularTermContext::MolecularTermContext(const st_t& st, const rbs_t* bs, std::shared_ptr<NuclearShare> nuclear)
    : itsSt(st), itsBs(bs), itsNuclear(std::move(nuclear)) {}

void MolecularTermContext::RequireMesh(const char* what) const
{
    if (!HasMesh()) throw std::logic_error(std::string("MolecularTermContext::")+what+": this Hamiltonian builds no nonlinear mesh (a Hartree-Fock "
                                           "run); a factory that asked for one was handed a route the policy layer should have refused");
}
qcMesh::MeshParams      MolecularTermContext::Params   () const {RequireMesh("Params");    return itsMp;}
const qcMesh::MeshMaker&      MolecularTermContext::MeshMaker() const {RequireMesh("MeshMaker"); return *itsMeshMaker;}
const qcMesh::SymmetrySource& MolecularTermContext::Symmetry () const {RequireMesh("Symmetry");  return *itsSymmetry;}

const BasisSet::FitQuadrature& MolecularTermContext::Quadrature()
{
    RequireMesh("Quadrature");
    if (!itsShare->quadrature)
    {
        auto q=std::make_shared<qchem::Hamiltonian::XCQuadrature>();   // qualified: the member XCQuadrature() hides the struct here
        q->quadrature=BuildMeshQuadrature(*itsMeshMaker, *itsSymmetry, itsMp);
        q->params    =itsMp;
        q->ops       =itsSymmetry->MeshOps();
        q->averaged  =itsSymmetry->AveragesDensityOverOrbits();
        q->geometry  =itsMeshMaker->Geometry();
        q->builtBy   =itsShare->owner.empty() ? std::string("the first Hamiltonian on this share") : itsShare->owner;
        itsShare->quadrature=std::move(q);
    }
    return itsShare->quadrature->quadrature;
}

// Does any block of \a bs fall back to the PP terms' quadrature?  The same questions PP_Local and PP_NonLocal ask.
static bool NeedsPPQuadrature(const rbs_t* bs, const BasisSet::SpeciesRadialField& vloc, const BasisSet::SpeciesProjectorSet* sep)
{
    for (auto ibs : const_cast<rbs_t&>(*bs).Iterate<BasisSet::Real_OIBS>())
    {
        const auto* pp=dynamic_cast<const BasisSet::Orbital_PP_IBS<double>*>(ibs);
        if (!pp || !pp->CanAssembleField(vloc)) return true;
        if (sep && !dynamic_cast<const BasisSet::ImplicitAngular_IBS*>(ibs) && !pp->CanAssembleProjectors(*sep)) return true;
    }
    return false;
}

//! WHICH BLOCKS FOLD (D-IRREPFOLD-SALC, lane B 2026-12-05; the molecular twin of the plane-wave Hamiltonian's \c FoldPlanOf): this factory
//! holds the run's basis, so it is the one place that knows which blocks are irrep blocks of one raw basis (a SALC-blocked molecule's
//! irreps); it hands the XC sampler their fold faces, and no client discovers one on a block.  The cross-cast is abstract -> abstract (onto
//! the fold face), the factory's.  An unblocked molecule or an atom: no block has the face, so the plan is empty and every block goes alone.
static BasisSet::FoldPlan FoldPlanOf(const rbs_t* bs)
{
    BasisSet::FoldPlan plan;
    if (!bs) return plan;
    for (size_t i=0;i<bs->GetNumIBS();++i)
        if (const auto* f=dynamic_cast<const BasisSet::IrrepFoldAdjoint<double>*>((*bs)[i])) plan.Add(*(*bs)[i], *f);
    return plan;
}

std::shared_ptr<const qcMesh::Mesh> MolecularTermContext::PPQuadrature(const BasisSet::SpeciesRadialField& vloc, const BasisSet::SpeciesProjectorSet* sep)
{
    if (itsPPAsked) return itsPPMesh;
    itsPPAsked=true;
    // ONE quadrature for both PP terms, built HERE -- in the Hamiltonian's own build phase, under a scope naming it -- and shared.  The
    // terms used to build it lazily at their first matrix request, which happens inside the SCF iterator's construction, so the run report
    // filed it under the facade's basis scope (CLAUDE.md "the run report": fix the run sequence, never the path); and once per term per
    // basis block.  Geometry-only, so one mesh serves every block.  Null when every block assembles the PP terms in closed form.
    if (!NeedsPPQuadrature(itsBs, vloc, sep)) return nullptr;
    RequireMesh("PPQuadrature");
    qchem::report::Scope here("ppQuadrature");
    // INVARIANT under the run's ops, never folded: the PP terms' integrands are linear in the density, nothing averages on this mesh --
    // but a molecule's mesh must not carry the deck's orientation into the answer (policy MeshSymmetry, V-FOLD-NEUTRAL).
    itsPPMesh=itsMeshMaker->Make(itsMp, InvariantOnly(*itsSymmetry)).GetMesh();
    return itsPPMesh;
}

rTerm MakePPLocalTerm(MolecularTermContext& ctx, std::shared_ptr<const Pseudopotential::LocalPotential> vloc, const BasisSet::SpeciesProjectorSet* sep)
{
    auto mesh=ctx.PPQuadrature(*vloc, sep);
    return rTerm::Of(new PP_Local(ctx.St(), std::move(vloc), std::move(mesh)));   // pseudized replacement for Ven (combined model -> _R view)
}
rTerm MakePPNonLocalTerm(MolecularTermContext& ctx, const Pseudopotential::LocalPotential& vloc, std::shared_ptr<const BasisSet::SpeciesProjectorSet_R> sep)
{
    auto mesh=ctx.PPQuadrature(vloc, sep.get());
    return rTerm::Of(new PP_NonLocal(ctx.St(), std::move(sep), ctx.Params(), std::move(mesh)));   // KB separable projectors
}

std::shared_ptr<const BasisSet::rFIT_SF_ABS> MolecularTermContext::Delta(bool& built)
{
    built=!itsShare->delta;
    if (built)
    {
        itsShare->delta.reset(BasisSet::RequireDFT(itsBs, "MolecularTermContext").CreateVxcFitBasisSet(itsSt.get(), VxcFit::Delta, {.quad=&Quadrature(), .raster={.cover=itsMp.relCutoff}}));
        itsShare->basis=itsBs;
    }
    return itsShare->delta;
}

const BasisSet::FitQuadrature& MolecularTermContext::XCQuadrature()
{
    if (!Quadrature().HasFold()) return Quadrature();
    if (!itsShare->representatives.GetMesh())
    {
        RequireInvariantPairProducts();
        const BasisSet::FitQuadrature& q=Quadrature();
        itsShare->representatives=q.MakeRepresentatives();   // no fold left to average; the folded mesh rides along for the geometry derivative
        qchem::report::Set("perOrbit", std::to_string(q.size())+" points in "+std::to_string(q.NumOrbits())
                                       +" orbits: the δ routes (XC, δ-fit Hartree) sample one point per orbit");
    }
    return itsShare->representatives;
}

std::shared_ptr<const BasisSet::rFIT_SF_ABS> MolecularTermContext::XCDelta(bool& built)
{
    if (!Quadrature().HasFold()) return Delta(built);
    built=!itsShare->repDelta;
    if (built)
    {
        itsShare->repDelta.reset(BasisSet::RequireDFT(itsBs, "MolecularTermContext").CreateVxcFitBasisSet(itsSt.get(), VxcFit::Delta, {.quad=&XCQuadrature(), .raster={.cover=itsMp.relCutoff}}));
        itsShare->basis=itsBs;
    }
    return itsShare->repDelta;
}

void MolecularTermContext::RequireInvariantPairProducts() const
{
    const std::vector<Symmetry::SymOp> ops=Symmetry().MeshOps();
    size_t b=0;
    for (auto ibs : itsBs->Iterate<BasisSet::Real_OIBS>())
    {
        const size_t n=ibs->GetNumFunctions();
        rsmat_t M(n);
        for (size_t i=0;i<n;i++) for (size_t j=0;j<=i;j++) M(i,j)=1.0/double(1+i+2*j)+0.01*double(i==j);
        for (size_t k=0;k<ops.size();k++)
        {
            std::string why;
            try
            {
                const rmat_t I=ibs->Image(ops[k], M);
                for (size_t i=0;i<n && why.empty();i++) for (size_t j=0;j<n;j++)
                    if (std::abs(I(i,j)-M(i,j))>1e-12) {why="its image under the op is not the identity"; break;}
            }
            catch (const std::logic_error& e) {why=std::string("it does not know the op (")+e.what()+")";}
            if (!why.empty())
                throw std::logic_error("MolecularTermContext: the folded XC mesh samples one point per orbit, which is exact only when every orbital "
                                       "block is a 1-D irrep of the fold's group, and block "+std::to_string(b)+" is not under op "
                                       +std::to_string(k)+": "+why+".  Only a SALC-imposed run folds (policy MeshSymmetry).");
        }
        ++b;
    }
}

//! THE MOLECULAR / ATOM Vxc DEFAULT (user ruling 2026-10-31, "δ default, A1 kept"): an unresolved \c Auto is the δ basis on the
//! run's own XC mesh -- exact XC quadrature, no fit; PySCF agrees to ~10 μHa where the Gaussian A1 fit is 1-6 mHa off
//! (doc/Records/OpenWork_History5.md, the δ-vs-A1 table).  The fit stays one stated choice away (\c VxcFit::Auxiliary).
VxcFit MolecularVxcFit(VxcFit fit) {return fit==VxcFit::Auto ? VxcFit::Delta : fit;}


//! The site structure of an atom-centred mesh built from \a mp, in the structure's own site order.
std::shared_ptr<const qcMesh::SiteMultipoles> MakeSiteMultipoles(const st_t& st, const qcMesh::Mesh& mesh, const qcMesh::MeshParams& mp, int lMax)
{
    rvec3vec_t centres(st->GetNumAtoms());
    for (size_t a=0; a<centres.size(); a++) centres[a]=st->Sites()[a].R;
    return std::make_shared<const qcMesh::SiteMultipoles>(mesh, centres, qcMesh::MakeRadial(mp), qcMesh::MakeAngular(mp), lMax);
}

//! \brief THE NONLINEAR MESH'S CLIENTS, listed under its report scope (V-NONLINEAR-MESH, user rulings 2026-11-20 1(a), 2(a)): the XC
//! term, and the Hamiltonian's own two questions on it -- the SCF's Δρ and the integrated site moments.  \a ppQuadrature: the PP terms
//! built their own quadrature on a radial-numeric block (same \c MeshParams, D-independent, no ρ, no fold): ruling 2(a) keeps it OUT of
//! this change and lists it as the NEXT client here, so the overlap is visible in every run that has it.  Writes one level into the
//! caller's context (the facade's "hamiltonian").
void ReportMeshClients(bool ppQuadrature, const char* xcClient, const char* siteMoments, const std::string& siteMomentsWhat)
{
    qchem::report::Scope here("nonlinearMesh");
    qchem::report::Set("clients", qchem::report::json::array({xcClient, "DeltaRho", "SiteMoments"}));
    // WHICH partition produces the integrated site moments (controller 2026-11-28): a token a reader can test, and its description
    qchem::report::Set("siteMoments", qchem::report::json{{"source",siteMoments},{"what",siteMomentsWhat}});
    if (ppQuadrature) qchem::report::Set("nextClient", "ppQuadrature (PP_Local / PP_NonLocal on a radial-numeric block: its own mesh, same "
                                         "MeshParams; ruling 2(a): not in this change)");
}


//! \brief The run's nonlinear-integral quadrature at \a mp: the mesh \a meshMaker builds over the point, made what \a symmetry asks (invariant,
//! and orbit-folded when the run averages the density; V-MESH-FACTORY §4.1 as built: the setup injects the MAKER and the SOURCE, so the
//! route still decides whether and at which recipe a quadrature is built), under the "nonlinearMesh" scope.
//! The accuracy a Fourier series sampled on THIS quadrature must meet (\c MeshParams::sampling) is NOT recorded here: it seeds the XC
//! sampler's own slot (\c MakeDensitySampler's \a accuracy), so the mesh stays an immutable, shareable geometry value (2026-11-30).
BasisSet::FitQuadrature BuildMeshQuadrature(const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const qcMesh::MeshParams& mp)
{
    qchem::report::Scope here("nonlinearMesh");   // the mesh builder reports one level in (V-NONLINEAR-MESH 3(a): was "xcQuadrature")
    return meshMaker.Make(mp, symmetry);
}


//! THE MOLECULAR / ATOM NONLINEAR INTEGRATION MESH (V-NONLINEAR-MESH, user ruling 2026-11-20 1(a)): the sampler the Hamiltonian holds and
//! the ONE XC term (\c tVxc_DFT<double>, V-XC-ONE-TERM 2026-10-31) runs on as a client -- E_xc by a quadrature on the run's XC mesh, H by
//! the sampler's Matrix; the cell is chosen by the sampler.
//! THE \f$\rho\f$ AXIS (\c XCρ, user ruling 2026-11-09):
//!   - a δ basis on the XC points has an exact \f$P\f$, so both values are the one singles term;
//!   - an incomplete fit (A1, multipole) at \c XCρ::Fit is REFUSED (pin 28; the ρ axis retired 2026-11-15: its projected cell is deleted);
//!   - the A1 fit at \c XCρ::Exact, and the multipole fit, are the FITTED-POTENTIAL cell (target W): \f$E=\sum_g w_g e(\rho[D])\f$ by the δ
//!     quadrature, \f$v\f$ fitted for H (not variational, pin 32; the policy layer warns).  Until 2026-11-15 this was \c FittedVxc, which
//!     fitted \f$\varepsilon\f$ for E as well, on the fit's own mesh (lane S: retired, the cell is the periodic one's decorator now).
rmesh_t MolecularNonlinearMesh(const st_t& st, const rbs_t* bs, MolecularTermContext& share, XCRoute xc, int lMax)
{
    const qcMesh::MeshParams& mp=share.Params();
    const VxcFit resolved=MolecularVxcFit(xc.fit);
    if (xc.rho==XCρ::Fit && (resolved==VxcFit::Multipole || resolved==VxcFit::Auxiliary))
        throw std::invalid_argument(std::string("MolecularVxcTerm: xc.rho fit on the ")+(resolved==VxcFit::Multipole ? "multipole" : "A1")
                                    +" Vxc fit -- the fit is incomplete, so P rho is not rho[D], and XC must see rho[D] (doc/Pins.md pin 28; "
                                     "the rho axis retired 2026-11-15)");
    const auto& orbitals=BasisSet::RequireDFT(bs, "MolecularNonlinearMesh");
    BasisSet::FitQuadrature quad=share.Quadrature();   // shared with a δ-fit Hartree term on the same mesh (P2)
    // The δ basis on the XC points: the whole term on the δ cell, the inner strategy of a fitted-potential one.  It is the share's:
    // one Φ table per block for the whole Hamiltonian (P2).
    auto makeDelta=[&]
    {
        bool built=false;
        auto d=share.Delta(built);
        if (!built) qchem::report::Set("sharedWith", "Vee_Fit");   // the δ-fit Hartree term built it on the same mesh
        return d;
    };
    if (resolved==VxcFit::Multipole)
    {
        const auto delta=BuildTermFit<BasisSet::rFIT_SF_ABS>("Vxc_DFT", "Vxc fit", [&]
        {
            qchem::report::Set("lMax", lMax);
            return makeDelta();
        });
        auto sampler=ChargeDensity::MakeMultipoleFittedPotentialSampler(orbitals, delta, quad, MakeSiteMultipoles(st, *quad.GetMesh(), mp, lMax));
        RequireForcedWithinG(*sampler, quad.GetMesh().get(), *st);
        return sampler;
    }
    const auto fb=BuildTermFit<BasisSet::rFIT_SF_ABS>("Vxc_DFT", "Vxc fit", [&]() -> std::shared_ptr<const BasisSet::rFIT_SF_ABS>
    {
        if (resolved==VxcFit::Delta)
        {   // the δ route samples one point per orbit on a folded run (MolecularTermContext::XCQuadrature), on the shared mesh otherwise
            quad=share.XCQuadrature();
            bool built=false;
            auto d=share.XCDelta(built);
            if (!built) qchem::report::Set("sharedWith", "Vee_Fit");
            return d;
        }
        return std::shared_ptr<const BasisSet::rFIT_SF_ABS>(orbitals.CreateVxcFitBasisSet(st.get(), resolved, {.quad=&quad, .raster={.cover=mp.relCutoff}}));
    });
    const auto points=quad.GetMesh();   // held past the move: the point set answers for itself
    // THE METRIC picks the sampler (R1.0, a visitor: no type test).  Diagonal: the fit's points ARE the sampling (δ singles).  A solve:
    // the fitted-potential cell, rho[D] sampled through a δ basis on the same points and v fitted onto the auxiliary basis.
    struct Pick : BasisSet::FitMetricVisitor<double>
    {
        bool diagonal=false;
        void Diagonal(const BasisSet::rFIT_SF_Ortho&) override {diagonal=true;}
        void Solve   (const BasisSet::FIT_SF_NonOrtho&) override {}
    } metric;
    fb->AcceptMetric(metric);
    if (metric.diagonal)
    {
        auto sampler=ChargeDensity::MakeDensitySampler(orbitals, fb, std::move(quad), FoldPlanOf(bs));   // a SALC basis's irreps fold (D-IRREPFOLD-SALC)
        RequireForcedWithinG(*sampler, points.get(), *st);
        return sampler;
    }
    const auto delta=BuildTermFit<BasisSet::rFIT_SF_ABS>("Vxc_DFT", "Vxc points", makeDelta);
    auto sampler=ChargeDensity::MakeFittedPotentialSampler(orbitals, delta, quad, fb);
    RequireForcedWithinG(*sampler, points.get(), *st);
    return sampler;
}

//! THE MOLECULAR DENSITY-GRADIENT MESH (GGA stage 2): the same nonlinear integration mesh, realized by the density-gradient strategy on
//! the δ Vxc fit -- the only fit whose route samples \f$\nabla\rho\f$.  Any other fit THROWS (the setup refuses it first, policy GGARoute).
rgmesh_t MolecularGradientMesh(const st_t& st, MolecularTermContext& share, XCRoute xc)
{
    const VxcFit resolved=MolecularVxcFit(xc.fit);
    if (resolved!=VxcFit::Delta)
        throw std::invalid_argument("MolecularGradientMesh: a GGA samples the density gradient on the delta Vxc fit only (GGA stage 2) -- the "
                                    "setup should have refused this fit (policy GGARoute)");
    BasisSet::FitQuadrature quad;
    const auto fb=BuildTermFit<BasisSet::rFIT_SF_ABS>("Vxc_DFT_GGA", "Vxc fit", [&]
    {
        quad=share.XCQuadrature();   // one point per orbit on a folded run: |∇ρ|² and ∇ρ·∇(χ_iχ_j) are invariant scalars (MolecularTermContext)
        bool built=false;
        auto d=share.XCDelta(built);
        if (!built) qchem::report::Set("sharedWith", "Vee_Fit");
        return d;
    });
    const auto points=quad.GetMesh();   // held past the move
    auto sampler=ChargeDensity::MakeDensityGradientSampler(BasisSet::RequireDFT(share.Basis(), "MolecularGradientMesh"), fb, std::move(quad), FoldPlanOf(share.Basis()));   // as the LDA's
    RequireForcedWithinG(*sampler, points.get(), *st);
    return sampler;
}


//! Ha the fit-error probe may leave out of its exact Hartree energy (a counted Schwarz bound, so the measure is right to this): a hundredth of the
//! target of one atom at ε 1e-5.
constexpr double kExactHartreeTolerance=1e-7;

//! THE MOLECULAR / ATOM HARTREE TERM.  This is where a δ-fit route's fit basis and operator are paired, so nothing below knows
//! which it got.  An unresolved \c Auto is the Gaussian fit; the δ route is one stated choice away (\c CoulombFit::Delta).
//! \a coulombFit: the run's Coulomb-fit slot (S2b): filled here on the first build, read on every later one.
rTerm MakeCoulombTerm(MolecularTermContext& share, const CoulombRoute& coulomb, const CoulombFitSlot<double>& coulombFit)
{
    if (coulomb.route==HartreeRoute::Auto)   // a broken invariant: the policy layer resolves the route, never this library
        throw std::logic_error("MakeCoulombTerm: the Coulomb route is unresolved (HartreeRoute::Auto) -- the caller must resolve it first "
                               "(the policy layer, policy CoulombRoute, or a stated coulomb.route Fit / Exact)");
    if (share.HasMesh()) share.Quadrature();   // the nonlinear mesh's points, built BEFORE its first client term (its report scope first)
    const st_t& st=share.St();
    const rbs_t* bs=share.Basis();
    if (coulomb.route==HartreeRoute::Exact)   // HF's own four-centre J: a whole-system term, so the Hamiltonian then RequiresDensityMatrix
    {
        // Filed as a TERM under its rule name, as the fitted routes are (a member of the Hamiltonian's report is a mesh or a term): its
        // operator and route, and no fit basis, for it fits nothing (D-REPORT-TREE-REVIEW D4, user 2026-12-04: Vee_Exact).
        qchem::report::Scope term("Vee_Exact");
        qchem::report::Set("operator", "Vee");
        qchem::report::Set("coulombRoute", "exact four-centre J");
        return rTerm::Of(new Vee_HF);
    }
    const auto& orbitals=BasisSet::RequireDFT(bs, "MakeCoulombTerm");
    if (UsesCoulombFitBasis(coulomb))
    {
        Vee_FitDunlap::fbs_t fb=BuildTermFit<BasisSet::rFIT_CD_ABS>("Vee_Fit_Dunlap", "Hartree ρ fit",
            [&]{return OneCoulombFit(coulombFit, [&]{return orbitals.CreateCDFitBasisSet(st.get(), {});});});
        // Dunlap needs a Coulomb METRIC, so a δ basis (none) cannot reach it: the route enum picks the fit, and this branch only
        // ever builds the Gaussian one.  Ruling (g)'s "refuse Dunlap on a δ basis" has no deck path to fire on today.
        // The constraint axis (V-FIT-AXES), resolved by the policy layer; an unresolved Auto (an atom, a test) is Dunlap's, constrained.
        const auto con=coulomb.constraint==ChargeConstraint::None ? Fitting::DensityFitConstraint::None : Fitting::DensityFitConstraint::Charge;
        std::unique_ptr<const Fitting::ExactHartree> exact;
        if (Fitting::ExactHartree::CanMeasure(*bs)) exact=std::make_unique<const Fitting::ExactHartree>(*bs, kExactHartreeTolerance);
        return rTerm::Of(new Vee_FitDunlap(Fitting::MakeDunlapDensityFitter(orbitals, fb, con), st->GetNumElectrons(), std::move(exact)));
    }
    const qcMesh::MeshParams& mp=share.Params();
    qcMesh::MeshParams hmp=mp;
    if (coulomb.nRadial>0) hmp.nRadial=coulomb.nRadial;
    const bool direct=coulomb.solver==CoulombSolver::DirectSum, multipole=coulomb.fit==CoulombFit::Multipole;
    const bool analytic=coulomb.solver==CoulombSolver::Analytic;   // AdmitCoulomb: on the δ fit of a finite structure only
    const int  lMax=ResolvedLMax(coulomb, multipole, qcMesh::ExactAngularDegree(hmp.angular, hmp.angularDegree));
    BasisSet::FitQuadrature quad;      // the operator's mesh: every point
    BasisSet::FitQuadrature fitQuad;   // the δ basis's points: the representatives on a folded δ run (one per orbit), else quad
    const auto fb=BuildTermFit<BasisSet::rFIT_SF_ABS>("Vee_Fit", "Hartree ρ fit", [&]
    {
        qchem::report::Set("coulombFit", multipole ? "multipole" : "delta");
        qchem::report::Set("coulombOperator", direct ? "direct sum" : analytic ? "analytic (ij|delta)" : "radial Poisson");
        if (!direct && !analytic) qchem::report::Set("lMax", lMax);
        // Ruled 2026-11-06: a quadrature route's energy is first order.  A multipole's second leg cancels its l truncation, not the mesh's error.
        // The analytic route's E = ½(ρ|ρ̃) keeps one leg of the mesh's error, in the charges (DeltaProjectionDensityFitter).
        qchem::report::Set("energyOrder", "first");
        // On the XC mesh's own parameters the quadrature and the δ fit are the Hamiltonian's ONE pair (P2), shared with the Vxc term.
        // A FOLDED mesh (an imposed run, policy MeshSymmetry): the δ basis is one point per orbit and the operator scatters over the
        // orbits (exact for the invariant density such a run has; MolecularTermContext's per-orbit route).  The multipole operator keeps
        // the full δ: its two-leg energy reads every point's charge, and the fold wraps only a potential (MakeCoulombOnRepresentatives).
        if (hmp.nRadial==mp.nRadial)
        {
            bool built=false;
            quad=share.Quadrature();
            auto d= quad.HasFold() && !multipole ? share.XCDelta(built) : share.Delta(built);
            fitQuad= quad.HasFold() && !multipole ? share.XCQuadrature() : quad;
            if (!built) qchem::report::Set("sharedWith", "Vxc_DFT");
            return d;
        }
        quad=BuildMeshQuadrature(share.MeshMaker(), share.Symmetry(), hmp).WithRole("Hartree mesh");   // the Hartree route's OWN mesh, named so
        fitQuad=quad;
        if (quad.HasFold() && !multipole)
        {
            share.RequireInvariantPairProducts();
            fitQuad=quad.MakeRepresentatives();
            qchem::report::Set("perOrbit", std::to_string(quad.size())+" points in "+std::to_string(quad.NumOrbits())
                                           +" orbits: the δ-fit Hartree samples one point per orbit");
        }
        return std::shared_ptr<const BasisSet::rFIT_SF_ABS>(orbitals.CreateVxcFitBasisSet(st.get(), VxcFit::Delta, {.quad=&fitQuad, .raster={.cover=hmp.relCutoff}}));
    });
    const qcMesh::Mesh& mesh=*quad.GetMesh();
    // The δ basis carries its Coulomb integrals (V-ONE-OF-N 3b-ii, ruling (f)): the operator is the BASIS's physics, chosen here.
    auto withCoulomb=[&](std::unique_ptr<qcMesh::CoulombOperator> op)
        {return std::make_shared<const BasisSet::CoulombDeltaFit_IBS>(std::make_shared<BasisSet::BasisCache>(),
                                                                    BasisSet::RequireDiagonalMetric(fb, "the δ-fit Hartree"), std::move(op), sym_t(new UnitQN));};
    // On the representatives the full-mesh operator is wrapped: the orbits' charges scattered to every point, v read back per orbit.
    auto onFitPoints=[&](std::unique_ptr<qcMesh::CoulombOperator> op, const qcMesh::ChannelAverage& average)
        {return fitQuad.IsRepresentatives() ? qcMesh::MakeCoulombOnRepresentatives(std::move(op), mesh, quad.RepresentativeOfEach(), average) : std::move(op);};
    const BasisSet::FoldPlan folds=FoldPlanOf(share.Basis());   // a SALC basis's irreps walk the raw basis once in the force (D-IRREPFOLD-SALC)
    if (direct) return rTerm::Of(new Vee_Fit<double>(Fitting::MakeDeltaDensityFitter(orbitals, withCoulomb(onFitPoints(qcMesh::MakeDirectSumCoulomb(mesh), {})), fitQuad, folds), st->GetNumElectrons()));
    // The analytic route needs no operator: the δ basis's own points (the representatives on a folded run, each weight its orbit's) ARE
    // where ρ̃'s potential is taken, from the orbital blocks' (ij|δ_g).  Exact per orbit for the invariant density such a run has.
    // A matrix-free seed (SAD) has no (ρ|δ_g): the fitter says so (CanProjectField false), the term then RequiresDensityMatrix, and the
    // SCF's existing bootstrap (SCFIterator: one iteration-0 step through an LDA sibling) manufactures D0 before this term sees a density.
    if (analytic) return rTerm::Of(new Vee_Fit<double>(Fitting::MakeDeltaProjectionDensityFitter(orbitals, fb, fitQuad.GetMesh()), st->GetNumElectrons()));
    const auto sites=MakeSiteMultipoles(st, mesh, hmp, lMax);
    qcMesh::ChannelAverage average;   // the group's mean of the sites' channels, in the harmonics the sites use
    if (fitQuad.IsRepresentatives() && quad.RelatedAtoms())
        average=quad.RelatedAtoms()->MakeExpansionAverage(sites->LMax(), [&](const rvec3_t& u){return sites->Harmonics(u);});
    if (!multipole) return rTerm::Of(new Vee_Fit<double>(Fitting::MakeDeltaDensityFitter(orbitals, withCoulomb(onFitPoints(qcMesh::MakeRadialPoissonCoulomb(sites), average)), fitQuad, folds), st->GetNumElectrons()));
    // The multipole route is an OPERATOR on the same δ fit (X-a, lane B 2026-12-06): the radial solve with its two-leg energy.
    return rTerm::Of(new Vee_Fit<double>(Fitting::MakeDeltaDensityFitter(orbitals, withCoulomb(qcMesh::MakeMultipoleCoulomb(sites)), quad, folds), st->GetNumElectrons()));
}

namespace
{
//! The DFT XC term (LDA parts or a GGA) and its nonlinear mesh: \c MakeXCTerms without the hybrid's exact exchange.
rTerm MakeDFTXCTerm(MolecularTermContext& ctx, const XCChoice& xc, XCRoute fit, const CoulombRoute& coulomb, SpinGroup g)
{
    if (bool(xc.gga)==!xc.parts.empty())
        throw std::logic_error("MakeXCTerms: an XC choice holds "+std::string(xc.gga ? "both a GGA and LDA parts" : "neither a GGA nor LDA parts")+" (exactly one)");
    rTerm t;
    if (xc.gga)
    {
        // The nonlinear mesh, realized by the density-gradient strategy, and the GGA term on it (V-NONLINEAR-MESH: the Hamiltonian holds it).
        rgmesh_t mesh=MolecularGradientMesh(ctx.St(), ctx, fit);
        ReportMeshClients(ctx.HasPPQuadrature(), "Vxc_DFT_GGA");
        t=rTerm::Of(new tVxc_DFT_GGA<double>(xc.gga, mesh, g));
        t.mesh=std::move(mesh);
        return t;
    }
    // The Hamiltonian's nonlinear mesh, then ONE XC term on it over the SUM of functionals (the gather is linear, so gather(a+b) is
    // gather(a)+gather(b) for half the work); its energy is the functionals' own eps -- correlation's is NOT the exchange virial.
    const qcMesh::MeshParams& mp=ctx.Params();
    rmesh_t mesh=MolecularNonlinearMesh(ctx.St(), ctx.Basis(), ctx, fit, ResolvedLMax(coulomb, true, qcMesh::ExactAngularDegree(mp.angular, mp.angularDegree)));
    ReportMeshClients(ctx.HasPPQuadrature());
    t=rTerm::Of(new tVxc_DFT<double>(std::make_shared<CompositeExFunctional>(xc.parts), mesh, g));
    t.mesh=std::move(mesh);
    return t;
}
} //anon

// THE XC AXIS, the one place the XC terms are chosen.  Pure DFT: one term.  A HYBRID (exactExchange a != 0): the same DFT term, already carrying
// (1-a)*E_x inside its one composite (MakeXCChoice scaled the exchange part), PLUS a*V_xc^HF as a one-child mixer.  TWO top-level terms, not
// one cross-family mixer, so the DFT term stays where the grid audits and the mesh pilot read it (they leave whole-system terms out).
std::vector<rTerm> MakeXCTerms(MolecularTermContext& ctx, const XCChoice& xc, XCRoute fit, const CoulombRoute& coulomb, SpinGroup g)
{
    std::vector<rTerm> out;
    out.push_back(MakeDFTXCTerm(ctx, xc, fit, coulomb, g));
    if (xc.exactExchange==0.0) return out;
    qchem::report::Set("exactExchange", xc.exactExchange);
    std::vector<tWeightedTerm<double>> k;
    k.push_back({xc.exactExchange, rTerm::Of(new Vxc_HF)});
    out.push_back(Mix(std::move(k)));
    return out;
}
} //namespace
