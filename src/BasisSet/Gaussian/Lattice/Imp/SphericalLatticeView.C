// File: BasisSet/Gaussian/Lattice/Imp/SphericalLatticeView.C  (see the interface unit for the design)
//
// Everything here is UNEXPORTED: consumers see only MakeSphericalLatticeView -> Real_BS.  The view
// holds its inner basis through the ABSTRACT faces alone (Gaussian::Orbital_1E_IBS + LatticeSum1E),
// so it is engine-blind (MnD today, libCint tomorrow) and family-loose by construction.
module;
#include <cassert>
module qchem.BasisSet.Gaussian.Lattice.SphericalLatticeView;
import std.compat;
import qchem.BasisSet;                        // Real_BS / tBasisSet<double>
import qchem.BasisSet.Orbital_1E_IBS;         // Real_OIBS faces (IDs, 1E integrals, VectorFunction)
import qchem.BasisSet.Gaussian.Point.IBS;           // Gaussian::Orbital_1E_IBS (GetAoLMultiplets -- the inner LMultiplet source)
import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;  // the periodic capability the view answers
import qchem.BasisSet.Internal.BasisSetImp;   // the one-block Real_BS container
import qchem.BasisSet.Internal.IrrepBasisSetImp;   // the view block's cache, index and token (S3a)
import qchem.BasisSet.Internal.CachedIntegrals;   // the Cached* mixins the family lists beside its Make* (D-BASISCACHE-FANIN)
import qchem.Symmetry.Molecule.OperationRep;  // AoLMultiplet (+ LMultipletRep::Monomials soft capability)
import qchem.Symmetry.Molecule.SphericalRep;  // SphericalLMultipletRep -- the view's own LMultiplet reps (GetAoLMultiplets)
import qchem.BasisSet.AoLMultipletSource;          // the face the inner block answers and this view forwards
import qchem.BasisSet.BareCoulombSource;      // idem, TRANSFORMED through T (ACBN0, +U increment 3)
import qchem.Math.Angular;                    // Math::SphericalLMultiplet / Monomial (the C_l source of truth)
import qchem.Structure;
import qchem.UnitCell;
import qchem.Blaze;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem::BasisSet::Gaussian::PG_Spherical
{
using Symmetry::Molecule::AoLMultiplet;

//--------------------------------------------------------------------------------------------------
// The cart->sphere transform T (nCart x nSph), block-diagonal per LMultiplet.  An LMultiplet whose monomial
// degree is <=1 (s, p) passes through as identity -- a Cartesian s/p IS a spherical s/p (kept in the
// basis's own component order).  A degree-L>=2 Cartesian LMultiplet ((L+1)(L+2)/2 components) maps to its
// 2L+1 real solid harmonics: column coefficients c_t/N_c from Math::SphericalLMultiplet's RAW expansion
// (the code's single source of truth for the m-convention), then each column is normalised against
// the INNER LMultiplet's own overlap block -- so the normalisation convention is measured, not re-derived.
// \a colNorm receives each view column's normalisation N in the AoLMultiplet convention (AO = N x raw):
// the inner N_c for a pass-through s/p component, 1/nrm for a harmonic -- what the view's OWN AoLMultiplet
// table reports, so BuildOperationRep's N_a/N_b ratio turns the RAW harmonic rep into the rep on the
// view's unit-normalised functions.  (2026-09-21: the table used to say "all ones", which is false for the
// raw harmonics -- their angular norms differ 1 : 3 : 4 across m -- and made the +U site-group rep
// non-orthogonal: a d LMultiplet under O_h came out as THREE irreps.)
static rmat_t BuildCartToSphere(const std::vector<AoLMultiplet>& lMultiplets, const hmat_t<double>& S, size_t nCart, rvec_t& colNorm)
{
    // Pass 1: the spherical column count.
    size_t nSph=0;
    std::vector<int> lMultipletL(lMultiplets.size());
    for (size_t s=0;s<lMultiplets.size();s++)
    {
        const auto monos=lMultiplets[s].rep->Monomials();
        if (monos.empty())
            throw std::runtime_error("SphericalLatticeView: inner LMultiplet "+std::to_string(s)
                +" does not expose Cartesian monomials (LMultipletRep::Monomials) -- only a Cartesian-monomial "
                 "basis can be viewed spherically");
        const int L=monos.front().n+monos.front().l+monos.front().m;
        for (const auto& m : monos)
            if (m.n+m.l+m.m != L)
                throw std::runtime_error("SphericalLatticeView: mixed-degree LMultiplet (not a pure-L Cartesian LMultiplet)");
        lMultipletL[s]=L;
        if (L<=1) nSph+=monos.size();
        else
        {
            if (size_t((L+1)*(L+2)/2)!=monos.size())
                throw std::runtime_error("SphericalLatticeView: degree-"+std::to_string(L)
                    +" LMultiplet with "+std::to_string(monos.size())+" components is not a full Cartesian LMultiplet");
            nSph+=size_t(2*L+1);
        }
    }

    // Pass 2: fill the blocks.
    rmat_t T(nCart,nSph,0.0);
    colNorm=rvec_t(nSph,0.0);
    size_t col=0;
    for (size_t s=0;s<lMultiplets.size();s++)
    {
        const AoLMultiplet& sh=lMultiplets[s];
        const auto monos=sh.rep->Monomials();
        const size_t nc=monos.size(), off=sh.offset;
        const int L=lMultipletL[s];
        if (L<=1)
        {
            for (size_t c=0;c<nc;c++) { T(off+c,col+c)=1.0; colNorm[col+c]=sh.norm[c]; }
            col+=nc;
            continue;
        }
        const Math::HarmonicC2S c2s=Math::SphericalLMultiplet(L);      // 2L+1 harmonics, RAW relative weights
        for (const auto& harmonic : c2s)
        {
            rvec_t v(nc,0.0);
            for (const auto& t : harmonic)
            {
                size_t c=nc;                                       // find the term's component in THIS LMultiplet's order
                for (size_t i=0;i<nc;i++) if (monos[i]==t.p) { c=i; break; }
                if (c==nc) throw std::runtime_error("SphericalLatticeView: harmonic monomial missing from LMultiplet");
                v[c]=t.c/sh.norm[c];                               // AO_c = N_c (mono_c radial)  =>  mono_c radial = AO_c/N_c
            }
            double nrm2=0.0;                                       // S-block normalisation: nrm^2 = v^T S_block v
            for (size_t a=0;a<nc;a++)
                for (size_t b=0;b<nc;b++) nrm2+=v[a]*S(off+a,off+b)*v[b];
            assert(nrm2>0.0);
            const double inv=1.0/std::sqrt(nrm2);
            for (size_t c=0;c<nc;c++) T(off+c,col)=v[c]*inv;
            colNorm[col]=inv;                                      // view function = inv x (raw harmonic radial)
            ++col;
        }
    }
    assert(col==nSph);
    return T;
}

//--------------------------------------------------------------------------------------------------
// The view block: Real_OIBS + GetAoLMultiplets + LatticeSum1E in the spherical span, everything by
// congruence/forward over the inner faces.  Hermitian/symmetric packing is explicit (upper triangle,
// real diagonal), mirroring the GPW evaluator's own convention.
class SphericalView_IBS
    : public virtual Gaussian::Orbital_1E_IBS
    , public virtual Gaussian::Periodic_Gaussian_IBS   // all four faces (ISP split 2026-09-08): this view FORWARDS every one
    , public virtual Gaussian::TransitionCollocation   // forwarded through T like the ground-state pair (LinearResponsePlan B1)
    , public virtual ::qchem::BasisSet::BareCoulombSource       // the inner block's bare (ab|cd) through T (ACBN0, 2026-09-21)
    , public         Symmetry::IdentityRepresentation<double>   // identity at E only: no imposed spherical-view run (S3)
    , public         ::qchem::BasisSet::IrrepBasisSetImp<double>         // its cache (the view set's), index and instance token (S3a)
{
public:
    SphericalView_IBS(const std::shared_ptr<::qchem::BasisSet::BasisCache>& cache, std::shared_ptr<const Real_BS> holder, const Gaussian::Orbital_1E_IBS* obs,
                      const Gaussian::Periodic_Gaussian_IBS* lat, rmat_t T, rvec_t colNorm)
        : ::qchem::BasisSet::IrrepBasisSetImp<double>(obs->GetSymt(), cache)
        , itsHolder(std::move(holder)), itsObs(obs), itsLat(lat), itsT(std::move(T)), itsColNorm(std::move(colNorm))
        , itsTc(itsT.rows(),itsT.columns())
    {
        for (size_t i=0;i<itsT.rows();i++)
            for (size_t j=0;j<itsT.columns();j++) itsTc(i,j)=dcmplx(itsT(i,j),0.0);
        // T's NONZEROS, per spherical function (2026-08-20).  T is block-diagonal per LMultiplet and IDENTITY
        // for every s/p LMultiplet, so a dense trans(T)*v does ~nCart*nSph flops to compute what is, per output,
        // a 1-to-6 term sum.  On the GPW mesh path that dense product ran once per LATTICE IMAGE per mesh
        // point -- ~150x more often than the physics needs, and it was 10.6% of the whole run's cycles.
        // Ascending c, so the accumulation order matches the dense product's exactly (the skipped terms
        // contribute a hard 0.0): same values, bit for bit.
        itsTnz.resize(itsT.columns());
        for (size_t s=0;s<itsT.columns();s++)
            for (size_t c=0;c<itsT.rows();c++)
                if (itsT(c,s)!=0.0) itsTnz[s].push_back({c,itsT(c,s)});
        itsCartRun.assign(itsT.rows(), {itsT.columns(), 0});   // per Cartesian function, the view functions its row of T touches
        for (size_t s=0;s<itsTnz.size();s++)
            for (const auto& [c,v] : itsTnz[s]) { itsCartRun[c].first=std::min(itsCartRun[c].first,s); itsCartRun[c].second=std::max(itsCartRun[c].second,s+1); }
    }

    // ---- IDs / symmetry / bookkeeping (forward; the ID suffix keeps every cache identity distinct) ----
    virtual std::string Name      () const override {return itsObs->Name()+"_sph";}
    virtual std::string BasisSetID() const override {return itsObs->BasisSetID()+"|sph";}
    virtual const Symmetry::Symmetry& GetSymmetry() const override {return itsObs->GetSymmetry();}
    virtual const sym_t& GetSymt  () const override {return itsObs->GetSymt();}
    virtual Irrep GetIrrep(const Spin& s) const override {return itsObs->GetIrrep(s);}
    virtual size_t GetNumFunctions() const override {return itsT.columns();}
    //! SALC over the view is doc/SphericalLatticePlan.md I4 (needs spherical AoLMultiplets); loud until then.
    //! The view's OWN LMultiplet table (2026-09-19 -- it used to throw "plan I4"): one LMultiplet per inner LMultiplet, same
    //! centre and lMultipletType, offset in the VIEW's column order (the order BuildCartToSphere assigns), and the
    //! rep that describes what the view's functions ARE -- the inner Cartesian rep for \f$l\le1\f$ (those
    //! columns are the inner functions unchanged) and the \f$2l+1\f$ real solid harmonics above it.  Every
    //! view function is unit-normalised (T's columns are S-normalised), and \c norm says so IN THE AoLMultiplet
    //! CONVENTION (AO = N x raw component): the inner N for a pass-through s/p, 1/nrm for a harmonic -- the
    //! raw harmonics' angular norms differ across m, so "all ones" would hand a NON-orthogonal rep to
    //! BuildOperationRep and to +U's site-group table.  What a +U manifold selection reads; what a
    //! lattice-SALC induction (I4) would read too.
    //! \copydoc BasisSet::BareCoulombSource::BareCoulomb
    //! The view function \f$\phi'_n=\sum_cT(c,n)\phi_c\f$ is a fixed linear combination of the inner Cartesian
    //! functions, so its bare integrals are the inner block's over EVERY Cartesian component the chosen view
    //! columns touch, carried through \f$T\f$ on all four indices (exact -- no fit, no lattice sum).
    virtual ::qchem::BasisSet::ERI4Block BareCoulomb(const std::vector<size_t>& cols) const override
    {
        const auto& src=RequireFace<::qchem::BasisSet::BareCoulombSource>(*itsObs, "SphericalLatticeView", "the viewed orbital block");
        std::vector<size_t> cart;                                   // the inner components these columns touch
        for (size_t s : cols) for (const auto& [c,t] : itsTnz[s]) if (std::find(cart.begin(),cart.end(),c)==cart.end()) cart.push_back(c);
        rmat_t Tsub(cart.size(), cols.size(), 0.0);
        for (size_t n=0;n<cols.size();n++)
            for (const auto& [c,t] : itsTnz[cols[n]])
                for (size_t i=0;i<cart.size();i++) if (cart[i]==c) Tsub(i,n)=t;
        return src.BareCoulomb(cart).Transform(Tsub);
    }
    virtual std::vector<AoLMultiplet> GetAoLMultiplets() const override
    {
        const auto& src=RequireFace<::qchem::BasisSet::AoLMultipletSource>(*itsObs, "SphericalLatticeView", "the viewed orbital block");
        const std::vector<AoLMultiplet> inner=src.GetAoLMultiplets();
        std::vector<AoLMultiplet> out; out.reserve(inner.size());
        size_t col=0;
        for (const AoLMultiplet& sh : inner)
        {
            const int L=sh.rep->L();
            AoLMultiplet v;
            v.lMultipletType=sh.lMultipletType; v.center=sh.center; v.offset=col;
            v.exponents=sh.exponents; v.coefficients=sh.coefficients;          // the same radial
            if (L<=1) { v.rep=sh.rep; }
            else       { v.rep=std::make_shared<Symmetry::Molecule::SphericalLMultipletRep>(Math::SphericalLMultiplet(L)); }
            v.norm=rvec_t(v.rep->nComponents());
            for (size_t c=0;c<v.norm.size();c++) v.norm[c]=itsColNorm[col+c];
            col+=v.rep->nComponents();
            out.push_back(std::move(v));
        }
        assert(col==GetNumFunctions());
        return out;
    }

    // ---- point values (the GPW mesh path): v_sph = T^T v_cart ----
    // d/dR, forward (GeometryOptimizationPlan §13.2): no geometry derivative in this family yet.
    virtual Outcome<size_t,AD::NoGradient> Forward(const rvec3vec_t&, size_t, const Structure*, qchem::BasisSet::CentreJets<double>&) const override
        {return qchem::BasisSet::NoGeometryDerivativeYet<size_t>("the spherical lattice view", "function jets");}
    virtual rvec_t operator()(const rvec3_t& r) const override
    {
        const rvec_t v=(*itsObs)(r);
        rvec_t out(itsT.columns(), 0.0);          // v_sph = T^T v_cart, over T's nonzeros only (see itsTnz)
        for (size_t s=0;s<out.size();s++)
        {
            double a=0.0;
            for (const auto& [c,t] : itsTnz[s]) a+=t*v[c];
            out[s]=a;
        }
        return out;
    }
    virtual rvec3vec_t Gradient(const rvec3_t& r) const override
    {
        const rvec3vec_t g=itsObs->Gradient(r);
        const size_t nC=itsT.rows(), nS=itsT.columns();
        rvec3vec_t out(nS, rvec3_t(0,0,0));
        for (size_t c=0;c<nC;c++)
            for (size_t s=0;s<nS;s++)
                if (itsT(c,s)!=0.0) out[s]=out[s]+itsT(c,s)*g[c];
        return out;
    }

    // ---- finite 1E (the home-only mode + the vet): congruence over the WRAPPED basis's one cached S / T (BasisSet stage 2) ----
    virtual hmat_t<double> MakeOverlap() const override {return CongruenceR(itsHolder->GetOverlap().Of<double>()[SpatialIrrep(itsObs->GetSymt())].Ref());}
    virtual hmat_t<double> MakeKinetic() const override {return CongruenceR(itsHolder->GetKinetic().Of<double>()[SpatialIrrep(itsObs->GetSymt())].Ref());}
    virtual hmat_t<double> MakeNuclear(const Structure* cl) const override {return CongruenceR(itsObs->MakeNuclear(cl));}
    // d/dR (GeometryOptimizationPlan §13.2): no geometry derivative in this family yet.
    virtual bool CanPullbackOverlap() const override {return false;}
    virtual Outcome<rvec3vec_t,AD::NoGradient> MakeOverlapPullback(const ::qchem::BasisSet::PairWeights&, const Structure*) const override
        {return ::qchem::BasisSet::NoGeometryDerivativeYet<rvec3vec_t>("the spherical lattice view", "overlap pullback");}
    virtual bool CanPullbackKinetic() const override {return false;}
    virtual Outcome<rvec3vec_t,AD::NoGradient> MakeKineticPullback(const PairWeights&, const Structure*) const override
        {return ::qchem::BasisSet::NoGeometryDerivativeYet<rvec3vec_t>("the spherical lattice view", "kinetic pullback");}
    virtual bool CanPullbackNuclear() const override {return false;}
    virtual Outcome<rvec3vec_t,AD::NoGradient> MakeNuclearPullback(const PairWeights&, const Structure*) const override
        {return ::qchem::BasisSet::NoGeometryDerivativeYet<rvec3vec_t>("the spherical lattice view", "nuclear pullback");}

    // ---- LatticeSum1E: matrices/vectors by congruence, densities expanded, policy faces forwarded ----
    virtual chmat_t MakeOverlap(const cellphase_t& phase, const UnitCell& A) const override
    { return CongruenceC(itsLat->MakeOverlap(phase,A)); }
    virtual cvec_t  MakeOverlap(const cellphase_t& phase, const UnitCell& A, const GaussianFunction& g) const override
    { cvec_t b=itsLat->MakeOverlap(phase,A,g); cvec_t out=blazem::trans(itsTc)*b; return out; }
    virtual cvec_t  MakeOverlap(const GaussianFunction& g) const override
    { cvec_t b=itsLat->MakeOverlap(g); cvec_t out=blazem::trans(itsTc)*b; return out; }
    //! Two caller functions: the inner engine's kernel as is (no view function enters, so no transform).
    virtual dcmplx  MakeOverlap(const cellphase_t& phase, const UnitCell& A, const GaussianFunction& g, const GaussianFunction& h) const override
    { return itsLat->MakeOverlap(phase,A,g,h); }
    virtual double  MakeOverlap(const GaussianFunction& g, const GaussianFunction& h) const override
    { return itsLat->MakeOverlap(g,h); }
    // ★ THE POINT OF THE POINT-SET SEAM.  The transform is LINEAR, so
    //       Sum_R phase_R T^T v_R  ==  T^T Sum_R phase_R v_R,
    // and the right-hand side applies T ONCE PER POINT where operator() applied it once per IMAGE (~150x
    // on the MnO benchmark cell).  This override is only expressible because the inner basis does the
    // image sum: with the sum in the periodic CALLER, the caller holds an abstract basis and cannot know
    // a transform is hiding inside it (doc/OpenWork.md Step 3).  Same nonzero-only contraction as
    // operator() -- T is block-diagonal per LMultiplet and IDENTITY for every s/p LMultiplet.
    virtual void BlochPointValues(const rvec3vec_t& pts, const cellphase_t& phase, const UnitCell& A,
                                  mat_t<dcmplx>& Phi) const override
    {
        mat_t<dcmplx> C;                                  // the inner CARTESIAN Bloch table
        itsLat->BlochPointValues(pts,phase,A,C);
        const size_t npts=C.rows(), nS=itsT.columns();
        Phi=mat_t<dcmplx>(npts,nS,dcmplx(0.0));
        for (size_t q=0;q<npts;q++)
            for (size_t s=0;s<nS;s++)
            {
                dcmplx a(0.0);
                for (const auto& [c,t] : itsTnz[s]) a+=t*C(q,c);
                Phi(q,s)=a;
            }
    }
    //! Its gradient, the same way: the inner Cartesian sum, then T once per POINT over T's nonzeros (the pointwise \c Gradient above
    //! transforms once per image, through every entry of T).
    virtual void BlochPointGradients(const rvec3vec_t& pts, const cellphase_t& phase, const UnitCell& A,
                                     std::array<mat_t<dcmplx>,3>& G) const override
    {
        std::array<mat_t<dcmplx>,3> C;                    // the inner CARTESIAN Bloch gradient tables
        itsLat->BlochPointGradients(pts,phase,A,C);
        const size_t npts=C[0].rows(), nS=itsT.columns();
        for (size_t a=0;a<3;a++)
        {
            G[a]=mat_t<dcmplx>(npts,nS,dcmplx(0.0));
            for (size_t q=0;q<npts;q++)
                for (size_t s=0;s<nS;s++)
                {
                    dcmplx v(0.0);
                    for (const auto& [c,t] : itsTnz[s]) v+=t*C[a](q,c);
                    G[a](q,s)=v;
                }
        }
    }
    //! The inner CARTESIAN images with my sparse transform on top, applied after the phase sum exactly as \c BlochPointValues
    //! above applies it -- so the record's Bloch rows equal that table bit for bit.
    virtual double ImageScreenReach() const override {return itsLat->ImageScreenReach();}   // its images are the inner basis's
    virtual ::qchem::BasisSet::PointImages MakePointImages(const rvec3vec_t& pts, const UnitCell& A) const override
    {
        ::qchem::BasisSet::PointImages im=itsLat->MakePointImages(pts,A);
        im.SetTransform(itsTnz, itsT.columns());
        return im;
    }
    //! The gradient's records, the same way: the inner Cartesian ones with my transform on each.
    virtual std::array<::qchem::BasisSet::PointImages,3> MakePointGradientImages(const rvec3vec_t& pts, const UnitCell& A) const override
    {
        std::array<::qchem::BasisSet::PointImages,3> im=itsLat->MakePointGradientImages(pts,A);
        for (auto& r : im) r.SetTransform(itsTnz, itsT.columns());
        return im;
    }
    virtual chmat_t MakeKinetic(const cellphase_t& phase, const UnitCell& A) const override
    { return CongruenceC(itsLat->MakeKinetic(phase,A)); }
    //! Through T: Φ_sph = Φ_cart T, so Re Tr(D_sph M_sph) = Re Tr((T D_sph T†) M_cart); T is geometry-free.
    virtual PointPullback BlochPointPullback(const rvec3vec_t& pts, const rvec_t& c, const chmat_t& D, const cellphase_t& phase,
                                             const UnitCell& A, const Structure* st) const override
    { return itsLat->BlochPointPullback(pts,c,Expand(D),phase,A,st); }
    virtual PointPullback BlochPointPullbackFolded(const rvec3vec_t& pts, const rvec_t& c,
                                                   const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                                   const UnitCell& A, const Structure* st) const override
    {
        std::vector<chmat_t> expanded; expanded.reserve(terms.size());   // reserved: the pointers below stay valid
        for (const auto& t : terms) expanded.push_back(Expand(*t.first));
        std::vector<std::pair<const chmat_t*, const cellphase_t*>> cart;
        for (size_t b=0;b<terms.size();b++) cart.push_back({&expanded[b], terms[b].second});
        return itsLat->BlochPointPullbackFolded(pts,c,cart,A,st);
    }
    //! Through T, as BlochPointPullback: ∇Φ_sph = ∇Φ_cart T too, so the GGA term's trace is the Cartesian one at T D T†.
    virtual PointPullback BlochPointPullbackGGA(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b, const chmat_t& D,
                                                const cellphase_t& phase, const UnitCell& A, const Structure* st) const override
    { return itsLat->BlochPointPullbackGGA(pts,c,b,Expand(D),phase,A,st); }
    //! Through T per term, as BlochPointPullbackFolded.
    virtual PointPullback BlochPointPullbackGGAFolded(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b,
                                                      const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                                      const UnitCell& A, const Structure* st) const override
    {
        std::vector<chmat_t> expanded; expanded.reserve(terms.size());   // reserved: the pointers below stay valid
        for (const auto& t : terms) expanded.push_back(Expand(*t.first));
        std::vector<std::pair<const chmat_t*, const cellphase_t*>> cart;
        for (size_t k=0;k<terms.size();k++) cart.push_back({&expanded[k], terms[k].second});
        return itsLat->BlochPointPullbackGGAFolded(pts,c,b,cart,A,st);
    }
    //! Through T, as IntegratePotentialPullback: Re Tr(Ā_sph† TᵀMT) = Re Tr((TĀTᵀ)† M), and T is geometry-free.
    //! The adjoint arrives as PAIR WEIGHTS on the view's functions (V-BLOCK-DENSITY-SEAL); \c CartesianWeights expands them per chunk.
    virtual GeometryPullback MakeLatticeOverlapPullback(const PairWeights& w, const UnitCell& A, const Structure* st) const override
    { return itsLat->MakeLatticeOverlapPullback(CartesianWeights(w, *this),A,st); }
    virtual GeometryPullback MakeLatticeKineticPullback(const PairWeights& w, const UnitCell& A, const Structure* st) const override
    { return itsLat->MakeLatticeKineticPullback(CartesianWeights(w, *this),A,st); }
    //! \f$\mathrm{Re\,Tr}(D_{sph}^\dagger T^TST)=\mathrm{Re\,Tr}((TDT^T)^\dagger S)\f$: the inner block's trace at the expanded weights.
    virtual double MakeLatticeOverlapTrace(const PairWeights& w, const UnitCell& A) const override
    { return itsLat->MakeLatticeOverlapTrace(CartesianWeights(w, *this),A); }
    virtual chmat_t MakeNuclear(const cellphase_t& phase, const UnitCell& A, const Structure* cl) const override
    { return CongruenceC(itsLat->MakeNuclear(phase,A,cl)); }
    virtual chmat_t MakeLocalGaussian(const cellphase_t& phase, const UnitCell& A, const Structure* cl,
                                      const std::function<GaussianFunction(int)>& opForZ) const override
    { return CongruenceC(itsLat->MakeLocalGaussian(phase,A,cl,opForZ)); }
    virtual chmat_t MakeLocalGaussian(const Structure* cl,
                                      const std::function<GaussianFunction(int)>& opForZ) const override
    { return CongruenceC(itsLat->MakeLocalGaussian(cl,opForZ)); }
    //! Through T, as the S/T pullbacks: b_sph = Tᵀ b_cart, so Re Σ ū_sph* b_sph = Re Σ (T ū_sph)* b_cart (T real), and M_sph = Tᵀ M T, so
    //! the adjoint expands; T is geometry-free.
    virtual GeometryPullback MakeLatticeOverlapPullback(const cellphase_t& phase, const UnitCell& A, const GaussianFunction& g, size_t gSite,
                                                        const cvec_t& ubar, const Structure* st) const override
    { const cvec_t uc=itsTc*ubar; return itsLat->MakeLatticeOverlapPullback(phase,A,g,gSite,uc,st); }
    virtual GeometryPullback MakeLatticeLocalGaussianPullback(const PairWeights& w, const UnitCell& A, const Structure* cl,
                                                              const std::function<GaussianFunction(int)>& opForZ) const override
    { return itsLat->MakeLatticeLocalGaussianPullback(CartesianWeights(w, *this),A,cl,opForZ); }
    virtual double MaxExponent    () const override {return itsLat->MaxExponent();}
    virtual double MinExponent    () const override {return itsLat->MinExponent();}
    virtual const GPWTolerances& Tolerances() const override {return itsLat->Tolerances();}   // bound on the wrapped basis, before wrapping
    virtual std::vector<rvec_t> CollocateDensity(const chmat_t& D, const cellphase_t& phase, const UnitCell& A,
                                                 const std::vector<ivec3_t>& N_L,
                                                 const std::vector<double>& ecut_L,
                                                 const LatticeScreener& screener,
                                                 double relFieldSharp=-1.0, const StreamFold* fold=nullptr) const override
    { return itsLat->CollocateDensity(Expand(D),phase,A,N_L,ecut_L,screener,relFieldSharp,fold); }   // the fold is the INNER (Cartesian) basis's
    virtual std::vector<rvec_t> CollocateDensityFolded(const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms, const UnitCell& A,
                                                       const std::vector<ivec3_t>& N_L,
                                                       const std::vector<double>& ecut_L,
                                                       const LatticeScreener& screener,
                                                       double relFieldSharp=-1.0, const StreamFold* fold=nullptr) const override
    {
        std::vector<chmat_t> expanded; expanded.reserve(terms.size());   // reserved: the pointers below stay valid
        for (const auto& t : terms) expanded.push_back(Expand(*t.first));
        std::vector<std::pair<const chmat_t*, const cellphase_t*>> cart;
        for (size_t b=0;b<terms.size();b++) cart.push_back({&expanded[b], terms[b].second});
        return itsLat->CollocateDensityFolded(cart,A,N_L,ecut_L,screener,relFieldSharp,fold);
    }
    virtual chmat_t IntegratePotential(const std::vector<rvec_t>& V_L, const cellphase_t& phase, const UnitCell& A,
                                       const std::vector<ivec3_t>& N_L,
                                       const std::vector<double>& ecut_L,
                                       const LatticeScreener& screener, double absRelCutoff=0.0,
                                       const chmat_t* screenD=nullptr, double fieldSharpness=0.0,
                                       double relFieldSharp=-1.0,
                                       const StaticFieldRoute* staticField=nullptr, const StreamFold* fold=nullptr) const override
    {
        chmat_t Dexp; const chmat_t* sd=nullptr;
        if (screenD) { Dexp=Expand(*screenD); sd=&Dexp; }
        // staticField and the screener are stateless RULES (no function-pair index in either), so they pass straight through.
        return CongruenceC(itsLat->IntegratePotential(V_L,phase,A,N_L,ecut_L,screener,absRelCutoff,sd,
                                                      fieldSharpness,relFieldSharp,staticField,fold));
    }
    //! Through T: Tr(D_sph h_sph) = Tr(D_cart h_cart) with D_cart = T D_sph T^T, and T is geometry-free (a fixed cart->sphere map on
    //! each LMultiplet), so the pullback is the inner block's at the expanded density.
    virtual rvec3vec_t IntegratePotentialPullback(const std::vector<rvec_t>& V_L, const chmat_t& D, const cellphase_t& phase,
                                                  const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                  const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                                  double relFieldSharp, const Structure* st,
                                                  const StaticFieldRoute* staticField=nullptr) const override
    { return itsLat->IntegratePotentialPullback(V_L,Expand(D),phase,A,N_L,ecut_L,screener,relFieldSharp,st,staticField); }   // staticField: a rule, passed through
    //! Through T as the pullback: T is geometry-free, so the strain derivative is the inner block's at the expanded density.
    virtual rmat3d_t IntegratePotentialVirial(const std::vector<rvec_t>& V_L, const chmat_t& D, const cellphase_t& phase,
                                              const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                              const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                              double relFieldSharp, const StaticFieldRoute* staticField=nullptr) const override
    { return itsLat->IntegratePotentialVirial(V_L,Expand(D),phase,A,N_L,ecut_L,screener,relFieldSharp,staticField); }
    //! The k-folds through T: each term's D expanded, the phases passed through.
    virtual rvec3vec_t IntegratePotentialPullbackFolded(const std::vector<rvec_t>& V_L, const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                                        const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                        const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                                        double relFieldSharp, const Structure* st,
                                                        const StaticFieldRoute* staticField=nullptr) const override
    {
        std::vector<chmat_t> expanded; expanded.reserve(terms.size());   // reserved: the pointers below stay valid
        for (const auto& t : terms) expanded.push_back(Expand(*t.first));
        std::vector<std::pair<const chmat_t*, const cellphase_t*>> cart;
        for (size_t b=0;b<terms.size();b++) cart.push_back({&expanded[b], terms[b].second});
        return itsLat->IntegratePotentialPullbackFolded(V_L,cart,A,N_L,ecut_L,screener,relFieldSharp,st,staticField);
    }
    virtual rmat3d_t IntegratePotentialVirialFolded(const std::vector<rvec_t>& V_L, const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                                    const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                    const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                                    double relFieldSharp, const StaticFieldRoute* staticField=nullptr) const override
    {
        std::vector<chmat_t> expanded; expanded.reserve(terms.size());
        for (const auto& t : terms) expanded.push_back(Expand(*t.first));
        std::vector<std::pair<const chmat_t*, const cellphase_t*>> cart;
        for (size_t b=0;b<terms.size();b++) cart.push_back({&expanded[b], terms[b].second});
        return itsLat->IntegratePotentialVirialFolded(V_L,cart,A,N_L,ecut_L,screener,relFieldSharp,staticField);
    }
    //! The pair-weight forms through T, as the (D, phase) ones: the inner block's walk at the expanded weights.
    virtual rvec3vec_t IntegratePotentialPullback(const std::vector<rvec_t>& V_L, const PairWeights& w,
                                                  const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                  const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                                  double relFieldSharp, const Structure* st,
                                                  const StaticFieldRoute* staticField=nullptr) const override
    { return itsLat->IntegratePotentialPullback(V_L,CartesianWeights(w, *this),A,N_L,ecut_L,screener,relFieldSharp,st,staticField); }
    virtual rmat3d_t IntegratePotentialVirial(const std::vector<rvec_t>& V_L, const PairWeights& w,
                                              const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                              const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                              double relFieldSharp, const StaticFieldRoute* staticField=nullptr) const override
    { return itsLat->IntegratePotentialVirial(V_L,CartesianWeights(w, *this),A,N_L,ecut_L,screener,relFieldSharp,staticField); }
    virtual double IntegratePotentialTrace(const std::vector<rvec_t>& V_L, const PairWeights& w,
                                           const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                           const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                           double relFieldSharp, const StaticFieldRoute* staticField=nullptr) const override
    { return itsLat->IntegratePotentialTrace(V_L,CartesianWeights(w, *this),A,N_L,ecut_L,screener,relFieldSharp,staticField); }
    //! A view function's level is its Cartesian LMultiplet's (\c itsTnz[s] lists one LMultiplet's components): the inner assignment read at one
    //! component of each view function's LMultiplet.
    virtual std::vector<size_t> DensityPairLevels(const std::vector<double>& ecut_L, double relFieldSharp) const override
    {
        const std::vector<size_t> inner=itsLat->DensityPairLevels(ecut_L,relFieldSharp);
        const size_t nc=itsT.rows(), ns=itsT.columns();
        std::vector<size_t> lv(ns*ns, 0);
        for (size_t a=0;a<ns;a++)
            for (size_t b=0;b<ns;b++)
            {
                if (itsTnz[a].empty() || itsTnz[b].empty()) throw std::logic_error("SphericalLatticeView: a view function with no Cartesian component");
                lv[a*ns+b]=inner[itsTnz[a].front().first*nc+itsTnz[b].front().first];
            }
        return lv;
    }
    //! Through T: |dS_sph| <= |T|^T B |T| elementwise, so an element is within (max column 1-norm)^2 of the Cartesian one and the norm within
    //! ||T||_1 ||T||_inf of the Cartesian norm.
    virtual DroppedSeries DroppedSeriesBound(SeriesKernel K, const UnitCell& A, double eps) const override
    {
        double col=0.0, row=0.0;
        for (size_t s=0;s<itsT.columns();s++) {double x=0.0; for (size_t c=0;c<itsT.rows();c++)    x+=std::abs(itsT(c,s)); col=std::max(col,x);}
        for (size_t c=0;c<itsT.rows();c++)    {double x=0.0; for (size_t s=0;s<itsT.columns();s++) x+=std::abs(itsT(c,s)); row=std::max(row,x);}
        const DroppedSeries b=itsLat->DroppedSeriesBound(K,A,eps);
        return {.element=col*col*b.element, .norm=col*row*b.norm};
    }
    virtual void EmitLatticeSumReport(const UnitCell& A) const override {itsLat->EmitLatticeSumReport(A);}
    virtual std::shared_ptr<const StreamFold> MakeStreamFold(const std::vector<Symmetry::Lattice_3D::DirectOp>& ops,
                                                             const UnitCell& A, const rvec3_t& kFrac=rvec3_t(0,0,0)) const override
    { return itsLat->MakeStreamFold(ops,A,kFrac); }   // the fold acts on the INNER Cartesian streams
    //! The transition pair through T: δD_cart = T δD T^T in, h_sph = T^T h_cart T out (T real, so the same
    //! congruence both ways; δD is NOT Hermitian, so no packing).  THROWS if the inner block has no such face.
    virtual std::vector<cvec_t> CollocateTransition(const mat_t<dcmplx>& dD, const cellphase_t& ketPhase, const rvec3_t& q,
                                                    const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                    const std::vector<double>& ecut_L, double relFieldSharp=-1.0) const override
    { return InnerTransition().CollocateTransition(mat_t<dcmplx>(itsTc*dD*blazem::trans(itsTc)),ketPhase,q,A,N_L,ecut_L,relFieldSharp); }
    virtual mat_t<dcmplx> IntegrateTransition(const std::vector<cvec_t>& v_L, const cellphase_t& ketPhase, const rvec3_t& q,
                                              const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                              const std::vector<double>& ecut_L, double relFieldSharp=-1.0) const override
    { return mat_t<dcmplx>(blazem::trans(itsTc)*InnerTransition().IntegrateTransition(v_L,ketPhase,q,A,N_L,ecut_L,relFieldSharp)*itsTc); }

private:
    const Gaussian::TransitionCollocation& InnerTransition() const
    {
        auto* t=dynamic_cast<const Gaussian::TransitionCollocation*>(itsLat);   // abstract -> abstract
        if (!t) throw std::logic_error("SphericalLatticeView: the inner Cartesian block has no TransitionCollocation face");
        return *t;
    }
    // T^T M T, packed (upper triangle, real diagonal for the complex case).
    hmat_t<double> CongruenceR(const hmat_t<double>& M) const
    {
        const size_t nS=itsT.columns();
        rmat_t A=blazem::trans(itsT)*rmat_t(M)*itsT;
        hmat_t<double> H(nS);
        for (size_t i=0;i<nS;i++) for (size_t j=i;j<nS;j++) H(i,j)=0.5*(A(i,j)+A(j,i));
        return H;
    }
    chmat_t CongruenceC(const chmat_t& M) const
    {
        const size_t nS=itsTc.columns();
        mat_t<dcmplx> A=blazem::trans(itsTc)*mat_t<dcmplx>(M)*itsTc;
        chmat_t H=blazem::zeroH<dcmplx>(nS);
        for (size_t i=0;i<nS;i++)
        {
            H(i,i)=dcmplx(std::real(A(i,i)),0.0);
            for (size_t j=i+1;j<nS;j++) H(i,j)=0.5*(A(i,j)+std::conj(A(j,i)));
        }
        return H;
    }
    //! \brief A view block's PAIR WEIGHTS seen on the inner Cartesian functions (V-BLOCK-DENSITY-SEAL): \f$w^{cart}(n)=T\,w^{sph}(n)\,T^T\f$,
    //! T real and geometry-free, so the weight of image n expands as the matrix did (\c Expand), per chunk: a Cartesian chunk's rows reach
    //! a contiguous run of view functions (T is block-diagonal per LMultiplet), whose weights are asked once and contracted with T's
    //! nonzeros.  Roundoff differs from expanding D first (the phase is applied before T, not after).
    class CartesianWeights : public PairWeights
    {
    public:
        CartesianWeights(const PairWeights& w, const SphericalView_IBS& v) : itsW(w), itsV(v)
        {
            if (w.NumFunctions()!=v.itsT.columns())
                throw std::invalid_argument("SphericalView_IBS: pair weights on "+std::to_string(w.NumFunctions())+" functions for a "
                                            +std::to_string(v.itsT.columns())+"-function view");
        }
        size_t NumFunctions() const override {return itsV.itsT.rows();}
        void Fill(size_t i0, size_t ni, size_t j0, size_t nj, const ivec3_t& n, double* W) const override
        {
            const auto [s0,s1]=itsV.SphericalRun(i0, ni);
            const auto [t0,t1]=itsV.SphericalRun(j0, nj);
            for (size_t k=0;k<ni*nj;k++) W[k]=0.0;
            if (s1<=s0 || t1<=t0) return;
            const size_t ns=s1-s0, nt=t1-t0;
            std::vector<double> ws(ns*nt);
            itsW.Fill(s0, ns, t0, nt, n, ws.data());
            for (size_t s=s0;s<s1;s++)
                for (size_t t=t0;t<t1;t++)
                {
                    const double x=ws[(s-s0)*nt+(t-t0)];
                    if (x==0.0) continue;
                    for (const auto& [c,Tcs] : itsV.itsTnz[s])
                    {
                        if (c<i0 || c>=i0+ni) continue;
                        for (const auto& [d,Tdt] : itsV.itsTnz[t])
                            if (d>=j0 && d<j0+nj) W[(c-i0)*nj+(d-j0)]+=Tcs*x*Tdt;
                    }
                }
        }
        void Fill(size_t, size_t, size_t, size_t, dcmplx*) const override
        {throw std::logic_error("SphericalView_IBS: a Gaussian lattice walk asks real weights only");}
        FoldBlockD Lend() const override {return itsW.Lend();}   // the view's own block: what the density lent
    private:
        const PairWeights& itsW;
        const SphericalView_IBS& itsV;
    };
    //! The view functions whose T columns touch Cartesian rows [c0, c0+nc): a contiguous run, T being block-diagonal per LMultiplet.
    std::pair<size_t,size_t> SphericalRun(size_t c0, size_t nc) const
    {
        size_t lo=itsT.columns(), hi=0;
        for (size_t c=c0;c<c0+nc;c++) { lo=std::min(lo,itsCartRun[c].first); hi=std::max(hi,itsCartRun[c].second); }
        return {lo,hi};
    }
    chmat_t Expand(const chmat_t& Dsph) const   // D_cart = T D_sph T^T
    {
        const size_t nC=itsTc.rows();
        mat_t<dcmplx> A=itsTc*mat_t<dcmplx>(Dsph)*blazem::trans(itsTc);
        chmat_t H=blazem::zeroH<dcmplx>(nC);
        for (size_t i=0;i<nC;i++)
        {
            H(i,i)=dcmplx(std::real(A(i,i)),0.0);
            for (size_t j=i+1;j<nC;j++) H(i,j)=0.5*(A(i,j)+std::conj(A(j,i)));
        }
        return H;
    }

    std::shared_ptr<const Real_BS> itsHolder;   //!< keeps the inner basis (and its evaluator) alive
    const Gaussian::Orbital_1E_IBS* itsObs;     //!< the inner orbital faces (abstract)
    const Gaussian::Periodic_Gaussian_IBS* itsLat;   //!< the inner periodic capability (abstract, all four faces)
    rmat_t        itsT;                         //!< cart->sphere, nCart x nSph
    rvec_t        itsColNorm;                   //!< per view column: its normalisation N (AoLMultiplet convention)
    mat_t<dcmplx> itsTc;                        //!< the same T, complex, for the chmat congruences
    //! T's nonzeros per spherical function: (cartesian index, coefficient), ascending index.  The
    //! POINTWISE path only -- the matrix congruences keep the dense form, where blaze's blocked kernels
    //! are the right tool and the call count is O(1) per run rather than O(points x images).
    std::vector<std::vector<std::pair<size_t,double>>> itsTnz;
    std::vector<std::pair<size_t,size_t>> itsCartRun;   // per Cartesian function, [first, last+1) of the view functions T maps it into
};

//--------------------------------------------------------------------------------------------------
// The one-block Real_BS container (mirrors PG_Cart::BasisSet's shape).
class ViewBS
    : public virtual ::qchem::BasisSet::tBasisSet<double>
    , public ::qchem::BasisSet::BasisSetImp<double>
{
public:
    ViewBS() {}
    virtual void Insert(obs_t* bs) { ::qchem::BasisSet::BasisSetImp<double>::Insert(bs); }
};

std::shared_ptr<const Real_BS> MakeSphericalLatticeView(std::shared_ptr<const Real_BS> cart)
{
    const Gaussian::Orbital_1E_IBS* obs=nullptr;
    for (auto ibs : const_cast<Real_BS&>(*cart).Iterate<Gaussian::Orbital_1E_IBS>()) { obs=ibs; break; }
    if (!obs) throw std::runtime_error("MakeSphericalLatticeView: no Gaussian::Orbital_1E_IBS block in the wrapped basis");
    const auto* lat=dynamic_cast<const Gaussian::Periodic_Gaussian_IBS*>(obs);
    if (!lat) throw std::runtime_error("MakeSphericalLatticeView: the wrapped orbital block has no Periodic_Gaussian_IBS capability");
    rvec_t colNorm;
    const rmat_t T=BuildCartToSphere(obs->GetAoLMultiplets(), cart->GetOverlap().Of<double>()[SpatialIrrep(obs->GetSymt())].Ref(), obs->GetNumFunctions(), colNorm);
    auto* bs=new ViewBS;
    bs->Insert(new SphericalView_IBS(bs->BlockCache(), cart, obs, lat, T, colNorm));
    return std::shared_ptr<const Real_BS>(bs);
}

} //namespace
