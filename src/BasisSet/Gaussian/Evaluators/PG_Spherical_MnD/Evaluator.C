// File: BasisSet/Gaussian/Evaluators/PG_Spherical_MnD/Evaluator.C
//! \file BasisSet/Gaussian/Evaluators/PG_Spherical_MnD/Evaluator.C
//! \brief The spherical-Gaussian evaluator (transform-on-Cartesian).
//! \ingroup qcGaussian_BS
//
// The spherical-Gaussian evaluator (transform-on-Cartesian).  Each basis component is one real solid
// harmonic chi_{l,m} on one radial; its Cartesian expansion (SolidHarmonics) lets every integral reduce
// to the SAME Cartesian kernels PG_Cart_MnD already provides (GaussianRF::Overlap2C/Grad2/Nuclear, all
// oracle-verified).  So the spherical 1E element is just those kernels summed over the two components'
// Cartesian monomials with the solid-harmonic coefficients and per-component normalisations folded in --
// no new integral math, only the transform.  (The primitive caches are the host's PARENT's PrimitiveStore, given to Init; S5.)
export module qchem.BasisSet.Gaussian.Evaluators.PG_Spherical_MnD;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators;                                  // Evaluator + concepts
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;           // Cartesian kernels (reused)
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;
export import qchem.BasisSet.Gaussian.FunctionList;                          // the list SphData builds (engine-free)
import qchem.Math.SolidHarmonics;                                           // CartGaussian
import qchem.Structure;
import qchem.Types;
import qchem.BasisSet.Internal.PrimitiveStore;   // S5: the store the kernels take (an Internal module: imported directly, never re-exported)

export namespace qchem::BasisSet::Gaussian::Evaluators::PG_Spherical_MnD
{
namespace Cart = ::qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD;

// Flattened spherical components.  Each is one real solid harmonic on one radial: the radial (shared
// with the same LMultiplet's other m's) plus that harmonic's Cartesian-monomial expansion.
struct SphData
{
    struct Component { const Cart::GaussianRF* radial; std::vector<qchem::Math::CartTerm> terms; };

    std::vector<Component> comps;
    rvec_t                 ns;      // per-component normalisation (1/sqrt(raw self-overlap))

    size_t      size() const {return comps.size();}
    //! Fills ns from the raw self-overlaps (the Cartesian kernel) and takes \a store, the host's parent's PrimitiveStore (S5).
    void        Init(std::shared_ptr<const PrimitiveStore> store);
    //! From a list, Cartesian or spherical, whose radials this then owns, at the list's centres and with its norms.
    void        Init(const FunctionList& list, std::shared_ptr<const PrimitiveStore> store);
    //! The store this evaluator's lookups over its own (and its parent's other blocks') primitives land in.
    const PrimitiveStore& Primitives() const [[clang::lifetimebound]] {return *itsStore;}
    std::shared_ptr<const PrimitiveStore> itsStore=std::make_shared<PrimitiveStore>();
    std::string BasisSetID() const;  // geometry-aware cache identity (the integral cache key)

    //! \brief ONE SPHERICAL LMULTIPLET (lane S 2026-12-09, L2 of the 3C census): a run of consecutive components on one radial (its 2l+1
    //! harmonics), the Cartesian monomials of degree l they expand on, and the solid-harmonic matrix S (rows: the harmonics, columns: the
    //! monomials, row-major).  Built by \c Init (geometry-fixed, read from threaded fills).  CLIENT: the block routes below, which run the
    //! Cartesian kernels once per monomial tuple of an LMultiplet tuple and transform once, instead of once per harmonic tuple.
    struct LMultipletData
    {
        size_t begin=0, end=0;
        const Cart::GaussianRF*         radial=nullptr;
        std::vector<Cart::Polarization> cart;
        std::vector<double>             S;
    };
    std::vector<LMultipletData>           itsLMultiplets;
    //! These functions as plain data, for an integral engine: one entry per \c itsLMultiplets.  Built by \c Init.
    const FunctionList& Functions() const [[clang::lifetimebound]] {return itsFunctions;}
    //! Maximal runs of consecutive LMultiplets of one l on one ExponentSet, so the Cartesian group blocks serve them.
    const std::vector<std::pair<size_t,size_t>>& LContractionGroups() const [[clang::lifetimebound]] {return itsFunctions.Sets().LContractionGroups();}
private:
    void BuildLMultiplets();
    FunctionList itsFunctions;
    std::vector<std::shared_ptr<const Cart::GaussianRF>> itsOwnRadials;   //!< empty when a host owns them
};

class NR_Evaluator : public virtual Evaluator, public SphData
{
public:
    NR_Evaluator() = default;
    //! Over any list, for an integral engine: SphData::Init(list, store).
    NR_Evaluator(const FunctionList& list, std::shared_ptr<const PrimitiveStore> store) {SphData::Init(list, std::move(store));}

    virtual size_t        size    () const {return SphData::size();}
    virtual rvec_t        Norm    () const {return ns;}
    virtual std::string   Name    () const {return "SphericalGaussian";}

    double Norm   (size_t i) const {return ns[i];}
    double Overlap(size_t i,size_t j) const
    {
        return TransformSum(i,j,[this](const Cart::GaussianRF& a,const Cart::GaussianRF& b,
                                   const Cart::Polarization& pa,const Cart::Polarization& pb)
                                  {return a.Overlap2C(Primitives(),b,pa,pb);});
    }
    double Grad2(size_t i,size_t j) const   // <p^2>=<-nabla^2> block, no 1/2
    {
        return TransformSum(i,j,[this](const Cart::GaussianRF& a,const Cart::GaussianRF& b,
                                   const Cart::Polarization& pa,const Cart::Polarization& pb)
                                  {return a.Grad2(Primitives(),b,pa,pb);});
    }
    double Nuclear(size_t i,size_t j,const Structure* cl=0) const
    {
        return TransformSum(i,j,[this,cl](const Cart::GaussianRF& a,const Cart::GaussianRF& b,
                                     const Cart::Polarization& pa,const Cart::Polarization& pb)
                                    {return a.Nuclear(Primitives(),b,pa,pb,cl);});
    }

    // --- 3-centre (DFT) and 4-centre (HF): same Cartesian kernels, summed over every slot's monomials.
    // \a eC is the FIT (another owner): a fill passes ONE scratch store \a ps, the bare forms make one per call (S5).
    double OverlapThreeC(const PrimitiveStore& ps,size_t iA,const NR_Evaluator& eB,size_t iB,const NR_Evaluator& eC,size_t iC) const
    {
        return ThreeCSum(iA,eB,iB,eC,iC,[&ps](const Cart::GaussianRF& rc,const Cart::GaussianRF& ra,const Cart::GaussianRF& rb,
                                           const Cart::Polarization& pa,const Cart::Polarization& pb,const Cart::Polarization& pc)
                                          {return rc.Overlap3C(ps,ra,rb,pa,pb,pc);});
    }
    double RepulsionThreeC(const PrimitiveStore& ps,size_t iA,const NR_Evaluator& eB,size_t iB,const NR_Evaluator& eC,size_t iC) const
    {
        return ThreeCSum(iA,eB,iB,eC,iC,[&ps](const Cart::GaussianRF& rc,const Cart::GaussianRF& ra,const Cart::GaussianRF& rb,
                                           const Cart::Polarization& pa,const Cart::Polarization& pb,const Cart::Polarization& pc)
                                          {return rc.Repulsion3C(ps,ra,rb,pa,pb,pc);});
    }
    double OverlapThreeC  (size_t iA,const NR_Evaluator& eB,size_t iB,const NR_Evaluator& eC,size_t iC) const
        {const PrimitiveStore scratch; return OverlapThreeC  (scratch,iA,eB,iB,eC,iC);}
    double RepulsionThreeC(size_t iA,const NR_Evaluator& eB,size_t iB,const NR_Evaluator& eC,size_t iC) const
        {const PrimitiveStore scratch; return RepulsionThreeC(scratch,iA,eB,iB,eC,iC);}
    double FourC(size_t iA,const NR_Evaluator& eB,size_t iB,const NR_Evaluator& eC,size_t iC,
                 const NR_Evaluator& eD,size_t iD) const
    {
        double s = 0.0;
        for (const auto& ta : comps[iA].terms)
            for (const auto& tb : eB.comps[iB].terms)
                for (const auto& tc : eC.comps[iC].terms)
                    for (const auto& td : eD.comps[iD].terms)
                        s += ta.c*tb.c*tc.c*td.c
                           * eD.comps[iD].radial->Repulsion4C(Primitives(), *comps[iA].radial, *eB.comps[iB].radial,   // one parent's blocks
                                                              *eC.comps[iC].radial, ta.p, tb.p, tc.p, td.p);
        return s * ns[iA]*eB.ns[iB]*eC.ns[iC]*eD.ns[iD];
    }

    // --- the three kernels of an analytic species field (isPP_Evaluator): g is integrated RAW.
    double OverlapWith(size_t i,const qchem::Math::CartGaussian& g) const
    {
        Cart::GaussianRF gr(g.alpha,g.center,Degree(g));
        const PrimitiveStore scratch;   // gr is a temporary of this call
        double s = 0.0;
        for (const auto& ta : comps[i].terms)
            for (const auto& tg : g.terms)
                s += ta.c*tg.c * comps[i].radial->Overlap2C(scratch,gr,Cart::Polarization(ta.p),Cart::Polarization(tg.p));
        return s * ns[i];
    }
    double OperatorThreeC(size_t i,size_t j,const qchem::Math::CartGaussian& g) const
    {
        Cart::GaussianRF gr(g.alpha,g.center,Degree(g));
        const PrimitiveStore scratch;   // gr is a temporary of this call
        double s = 0.0;
        for (const auto& ta : comps[i].terms)
            for (const auto& tb : comps[j].terms)
                for (const auto& tg : g.terms)
                    s += ta.c*tb.c*tg.c * gr.Overlap3C(scratch,*comps[i].radial,*comps[j].radial,Cart::Polarization(ta.p),
                                                       Cart::Polarization(tb.p),Cart::Polarization(tg.p));
        return s * ns[i]*ns[j];
    }
    double RepulsionThreeC(size_t i,size_t j,const rvec3_t& c,double alpha) const
    {
        Cart::GaussianRF gr(alpha,c,0);
        const Cart::Polarization s0(qchem::Math::Monomial{0,0,0});
        const PrimitiveStore scratch;   // gr is a temporary of this call
        double s = 0.0;
        for (const auto& ta : comps[i].terms)
            for (const auto& tb : comps[j].terms)
                s += ta.c*tb.c * gr.Repulsion3C(scratch,*comps[i].radial,*comps[j].radial,Cart::Polarization(ta.p),
                                                Cart::Polarization(tb.p),s0);
        return s * ns[i]*ns[j];
    }

    // --- fit-basis support (DFT): the 2-centre Coulomb metric and the per-component charge, transform-
    // summed like everything else.  Repulsion2C has a cross-evaluator form (this fit x another fit).
    double Repulsion2C(size_t i,const NR_Evaluator& e,size_t j) const
    {
        // A fit x fit metric: \a e is this fit or another, so a scratch store (another fit's primitives never enter this one's).
        const PrimitiveStore scratch;
        double s = 0.0;
        for (const auto& ta : comps[i].terms)
            for (const auto& tb : e.comps[j].terms)
                s += ta.c*tb.c * comps[i].radial->Repulsion2C(scratch, *e.comps[j].radial, ta.p, tb.p);
        return s * ns[i]*e.ns[j];
    }
    double Repulsion2C(size_t i,size_t j) const {return Repulsion2C(i,*this,j);}
    // sum_a c_a <monomial_a> ; for l>0 harmonics this cancels to 0 (only the s-component carries charge).
    double Charge(size_t i) const
    {
        double s = 0.0;
        for (const auto& t : comps[i].terms) s += t.c * comps[i].radial->GetCharge(t.p);
        return s * ns[i];
    }

    // --- THE BLOCK ROUTES (lane S 2026-12-09, L2 of the 3C census: TeF6 DZVP-MOLOPT-SR spent 89 % of its run in the per-element
    // ThreeCSum / OperatorThreeC above, every Cartesian kernel re-run for every harmonic tuple).  Each block runs the Cartesian group / set
    // kernel once per LMultiplet tuple over the full monomial lists, then transforms with the solid-harmonic matrices and the norms.  The
    // same integrals summed in another order: every element is the per-element kernel's to roundoff (tests/M_Spherical.C).
    std::vector<std::pair<size_t,size_t>>        LMultipletRanges  () const;
    using SphData::LContractionGroups;
    using GroupPairΩ=std::vector<Cart::PrimitivePairTable>;
    //! Every group pair (gA <= gB) of this block against itself, its primitive pairs' Ω through this block's store: SERIAL ONLY (the
    //! store is single-thread), then read by the table overload of \c RepulsionThreeCGroupBlock on workers.
    GroupPairΩ MakeGroupPairΩ() const;
    //! A GROUP TRIPLE at once (this is the A slot, \a eC the fit): \a out[m*n+q], m=(ia*mb+ib)*mc+ic over member LMultiplets, q=(a*nb+b)*nc+c
    //! over their harmonics, each value \c RepulsionThreeC / \c OverlapThreeC of those functions to roundoff.
    void RepulsionThreeCGroupBlock(size_t gA,const NR_Evaluator& eB,size_t gB,const NR_Evaluator& eC,size_t gC,double* out) const;
    void RepulsionThreeCGroupBlock(const GroupPairΩ& t,size_t gA,size_t gB,const NR_Evaluator& eC,size_t gC,double* out) const;
    void OverlapThreeCGroupBlock  (size_t gA,const NR_Evaluator& eB,size_t gB,const NR_Evaluator& eC,size_t gC,double* out) const;
    //! A GROUP PAIR of the Coulomb metric (this is the A slot): \a out[m*n+q], m=ia*mb+ib over member LMultiplets and q=a*nb+b over their
    //! harmonics, is \c Repulsion2C of those functions to roundoff.  No store is touched, so a worker may call it.
    void RepulsionTwoCGroupBlock  (size_t gA,const NR_Evaluator& eB,size_t gB,double* out) const;
    static int GroupBlockThreads();

    // --- THE 4-CENTRE BLOCK ROUTES (lane G 2026-12-12, OpenWork §4 "The spherical ERI4 build costs 10-600× the Cartesian one"): the
    // per-element FourC above re-runs the Cartesian Repulsion4C for every monomial quartet of every harmonic quartet, so each primitive
    // quartet is evaluated once per (harmonic quartet x monomial quartet); water HF on DZVP-MOLOPT-GTH spent 640 s there.  These run the
    // Cartesian group kernel (GaussianRF::Repulsion4CGroupBlock) ONCE per LContractionGroup quartet over the members' full monomial lists,
    // then transform each member quartet with the four solid-harmonic matrices and the four norms: the L2 shape of the 3-centre blocks.
    // The same integrals summed in another order, so every element is FourC's to roundoff (tests/M_ERI4Blocks.C), not bit for bit.
    //! An LMultiplet QUARTET: \a out[((a*nb+b)*nc+c)*nd+d] is FourC(a0+a, eB, b0+b, eC, c0+c, eD, d0+d) to roundoff.  Each of a0..
    //! must start an LMultiplet of na.. harmonics; THROWS otherwise.
    void FourCBlock(size_t a0,size_t na,const NR_Evaluator& eB,size_t b0,size_t nb,
                    const NR_Evaluator& eC,size_t c0,size_t nc,const NR_Evaluator& eD,size_t d0,size_t nd,double* out) const;
    //! A GROUP QUARTET: \a out[m*n+q], m=((ia*mb+ib)*mc+ic)*md+id over member LMultiplets, q=((a*nb+b)*nc+c)*nd+d over their harmonics.
    void FourCGroupBlock(size_t gA,const NR_Evaluator& eB,size_t gB,const NR_Evaluator& eC,size_t gC,const NR_Evaluator& eD,size_t gD,double* out) const;
    //! The same, this block against itself (gA <= gB, gC <= gD), the Ω read from \a t (\c MakeGroupPairΩ()): no store is touched, so a
    //! worker may call it.
    void FourCGroupBlock(const GroupPairΩ& t,size_t gA,size_t gB,size_t gC,size_t gD,double* out) const;
    //! Every group pair (gA of \a eA, gB of \a eB), [gA*nGroups(eB)+gB], looked up through THIS evaluator's store: SERIAL ONLY; read by
    //! the table overload below on workers (the cross-block J / K fills).
    GroupPairΩ MakeGroupPairΩ(const NR_Evaluator& eA,const NR_Evaluator& eB) const;
    //! The same with both pairs' Ω handed in (\a ab: slots A and B, \a cd: slots C and D, from \c MakeGroupPairΩ(eA,eB)): no store is
    //! touched, so a worker may call it.
    void FourCGroupBlock(const Cart::PrimitivePairTable& ab,size_t gA,const NR_Evaluator& eB,size_t gB,const NR_Evaluator& eC,size_t gC,
                         const NR_Evaluator& eD,size_t gD,const Cart::PrimitivePairTable& cd,double* out) const;
    //! \brief The species-field 3-centre matrix by LMultiplet pair: \a sink(i, j, v) for every j >= i with v = \c OperatorThreeC(i, j, g)
    //! (to roundoff), one Cartesian set block (GaussianRF::Overlap3CSetBlock) per LMultiplet pair instead of one kernel per harmonic pair
    //! and monomial tuple.  CLIENT: the PP IBS's species-field matrix (Point/IrrepBasisSet.C EOrbital_PP_IBS).
    template <class Sink> void ForOperatorThreeC(const qchem::Math::CartGaussian& g, Sink&& sink) const
    {
        const Cart::GaussianRF gr(g.alpha,g.center,Degree(g));
        std::vector<Cart::Polarization> pg; std::vector<double> wg;
        for (const auto& t : g.terms) { pg.push_back(Cart::Polarization(t.p)); wg.push_back(t.c); }
        std::vector<double> T;
        ForLMultipletPairs(sink, T, [&](const LMultipletData& A, const LMultipletData& B, double* raw)
        {
            const Cart::GaussianRF* ra=A.radial; const Cart::GaussianRF* rb=B.radial;
            const Cart::Polarization* pa=A.cart.data(); const Cart::Polarization* pb=B.cart.data();
            const size_t na=A.cart.size(), nb=B.cart.size();
            Cart::GaussianRF::Overlap3CSetBlock(&ra,&pa,&na,1, &rb,&pb,&nb,1, gr, pg.data(), wg.data(), pg.size(), raw);
        });
    }
    //! The same for \c RepulsionThreeC(i, j, c, alpha), the point-charge-like Gaussian Coulomb of the field's long range: one Cartesian
    //! group block per LMultiplet pair (one scratch store for the whole matrix: gr is this call's own).
    template <class Sink> void ForRepulsionThreeC(const rvec3_t& c, double alpha, Sink&& sink) const
    {
        const Cart::GaussianRF gr(alpha,c,0);
        const Cart::GaussianRF* rc=&gr;
        const Cart::Polarization s0(qchem::Math::Monomial{0,0,0});
        const PrimitiveStore scratch;
        std::vector<double> T;
        ForLMultipletPairs(sink, T, [&](const LMultipletData& A, const LMultipletData& B, double* raw)
        {
            const Cart::GaussianRF* ra=A.radial; const Cart::GaussianRF* rb=B.radial;
            Cart::GaussianRF::Repulsion3CGroupBlock(scratch, &ra,1, &rb,1, &rc,1, A.cart.data(),A.cart.size(), B.cart.data(),B.cart.size(), &s0,1, raw);
        });
    }

private:
    //! Every LMultiplet pair sa <= sb: \a raw(A, B, T) fills the Cartesian (na x nb) block (zeroed first), transformed here with both
    //! solid-harmonic matrices and the two norms, and \a sink(i, j, v) gets each harmonic pair j >= i.
    template <class Sink, class Raw> void ForLMultipletPairs(Sink& sink, std::vector<double>& T, Raw raw) const
    {
        std::vector<double> U;
        for (size_t sa=0;sa<itsLMultiplets.size();sa++)
            for (size_t sb=sa;sb<itsLMultiplets.size();sb++)
            {
                const LMultipletData &A=itsLMultiplets[sa], &B=itsLMultiplets[sb];
                const size_t na=A.cart.size(), nb=B.cart.size(), ha=A.end-A.begin, hb=B.end-B.begin;
                T.assign(na*nb, 0.0);
                raw(A, B, T.data());
                U.assign(ha*nb, 0.0);                                   // U = S_A T
                for (size_t x=0;x<ha;x++) for (size_t a=0;a<na;a++) { const double s=A.S[x*na+a]; if (s!=0.0) for (size_t b=0;b<nb;b++) U[x*nb+b]+=s*T[a*nb+b]; }
                for (size_t x=0;x<ha;x++)
                    for (size_t y=0;y<hb;y++)
                    {
                        const size_t i=A.begin+x, j=B.begin+y;
                        if (j<i) continue;
                        double v=0.0;
                        for (size_t b=0;b<nb;b++) v+=U[x*nb+b]*B.S[y*nb+b];   // (S_A T S_B^T)(x, y)
                        sink(i, j, v*ns[i]*ns[j]);
                    }
            }
    }
    //! The Cartesian group triple \a raw(ra,ma, rb,mb, rc,mc, pa,na, pb,nb, pc,nc, T) transformed to harmonics with the three norms.
    template <class Raw> void SphGroupTriple(size_t gA,const NR_Evaluator& eB,size_t gB,const NR_Evaluator& eC,size_t gC,double* out, Raw raw) const;
    //! The member LMultiplets of group \a g of \a e (THROWS on an out-of-range group).
    static std::vector<const LMultipletData*> GroupMembers(const NR_Evaluator& e, size_t g);
    //! The Cartesian quartet \a raw(ra,ma, rb,mb, rc,mc, rd,md, pa,na, pb,nb, pc,nc, pd,nd, T) over the member lists \a MA.., transformed
    //! to harmonics with the four solid-harmonic matrices and the four norms (in FourC's order).
    template <class Raw> void SphQuartet(const std::vector<const LMultipletData*>& MA,const NR_Evaluator& eB,const std::vector<const LMultipletData*>& MB,
                                         const NR_Evaluator& eC,const std::vector<const LMultipletData*>& MC,
                                         const NR_Evaluator& eD,const std::vector<const LMultipletData*>& MD,double* out, Raw raw) const;
    static int Degree(const qchem::Math::CartGaussian& g)
    {
        int L=0;
        for (const auto& t : g.terms) L=std::max(L, t.p.n+t.p.l+t.p.m);
        return L;
    }
    // <ab|O|c> over the three harmonics' monomials.  `kernel` is invoked as kernel(rc, ra, rb, pa, pb, pc)
    // -- `this`/centre-C convention of the Cartesian 3-centre kernels.
    template <class Kernel>
    double ThreeCSum(size_t iA,const NR_Evaluator& eB,size_t iB,const NR_Evaluator& eC,size_t iC,Kernel kernel) const
    {
        double s = 0.0;
        for (const auto& ta : comps[iA].terms)
            for (const auto& tb : eB.comps[iB].terms)
                for (const auto& tc : eC.comps[iC].terms)
                    s += ta.c*tb.c*tc.c
                       * kernel(*eC.comps[iC].radial, *comps[iA].radial, *eB.comps[iB].radial, ta.p, tb.p, tc.p);
        return s * ns[iA]*eB.ns[iB]*eC.ns[iC];
    }

    // <chi_i | O | chi_j> = (sum over the two harmonics' Cartesian monomials of c_a c_b <a|O|b>) * n_i n_j.
    template <class Kernel> double TransformSum(size_t i,size_t j,Kernel kernel) const
    {
        double s = 0.0;
        for (const auto& ta : comps[i].terms)
            for (const auto& tb : comps[j].terms)
                s += ta.c * tb.c * kernel(*comps[i].radial, *comps[j].radial, ta.p, tb.p);
        return s * ns[i] * ns[j];
    }
};

static_assert(is1E_Evaluator <NR_Evaluator>, "PG_Spherical_MnD::NR_Evaluator must satisfy is1E_Evaluator");
static_assert(isDFT_Evaluator<NR_Evaluator>, "PG_Spherical_MnD::NR_Evaluator must satisfy isDFT_Evaluator");
static_assert( isHF_Evaluator<NR_Evaluator>, "PG_Spherical_MnD::NR_Evaluator must satisfy isHF_Evaluator");
static_assert(isLMultipletBlock_DFT_Evaluator<NR_Evaluator>, "PG_Spherical_MnD::NR_Evaluator must deliver the 3C group blocks (lane S L2)");
static_assert(isLMultipletBlock_HF_Evaluator <NR_Evaluator>, "PG_Spherical_MnD::NR_Evaluator must deliver the 4C group blocks (the ERI4 fills)");

} //namespace
