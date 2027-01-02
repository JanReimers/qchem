// File: GaussianRF.C  The single radial-function type: a contracted Gaussian.
//! \file BasisSet/Gaussian/Evaluators/PG_Cart_MnD/GaussianRF.C
//! \brief The single radial-function type: a contracted Gaussian.
//! \ingroup qcGaussian_BS
//
// Stage-1 collapse of the old 4-way virtual dispatch.  There is now exactly ONE RadialFunction
// implementation, GaussianRF, which always holds a list of primitive Gaussians (an uncontracted
// function is just a 1-primitive contraction with coefficient 1.0).  The per-primitive Gaussian
// math lives in the internal PrimGaussian helper (data + the named M&D kernels Overlap2C/Repulsion2C/
// Grad2/Nuclear/Overlap3C/Repulsion3C/Repulsion4C); it is NOT a RadialFunction and is never dispatched
// on.  Each GaussianRF named kernel is the explicit contraction loop over primitive pairs/triples/quads
// calling the matching PrimGaussian kernel -- no enum/switch, no dynamic_cast, no re-dispatch.
export module qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Internal.Hermite;   // Hermite1/2/3
import qchem.BasisSet.Gaussian.Evaluators.Internal.MnD;                   // RNLM (Ω self-auxiliary)
import qchem.BasisSet.Internal.Cache2;                                    // Cacheable2 (Ω is cached)
import qchem.BasisSet.Internal.PrimitiveStore;                            // the owner's Ω / RNLM / H3 caches every looking-up kernel takes (S5; imported, never re-exported)
import qchem.Constants;   // π, π52

import qchem.ScalarFunction;
import qchem.Structure;

//
//  MODULE-INTERNAL implementation of the radial integrals -- none of this is exported, and only the
//  PrimGaussian kernels (same module) touch it:
//    GData -- one primitive's content (exponent, centre, max-L): what a store interns into its key (PrimitiveStore::KeyOf).
//    Ω     -- the McMurchie-Davidson charge distribution of a PRIMITIVE PAIR (Hermite coeffs + the
//             auxiliary RNLM); cached in the CALLER's PrimitiveStore (S5: the owner's, or a fill's scratch).
//    findΩ/findRNLM/findH3 -- the store lookups (the store is always an explicit argument).
//  (Previously these were the separate Internal.GData / Internal.Omega modules; folded in here since
//  nothing else uses them -- which also lets findH3 build the block directly, no cycle-breaker lambda.)
//
export namespace qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD
{
//! \brief THE GAUSSIAN PRODUCT THEOREM, in ONE place (user, 2026-08-27: "it is a shame that we are
//! duplicating the code inside the Ω structure").
//!
//! Two primitive Gaussians \f$a@A\f$ and \f$b@B\f$ collapse to a SINGLE Gaussian of exponent
//! \f$p=a+b\f$ about \f$P=(aA+bB)/p\f$, times the constant \f$E_{ij}=e^{-\frac{ab}p|A-B|^2}\f$.
//!
//! BOTH consumers need exactly this and used to derive it separately: the analytic M&D path (\c Ω, which
//! then builds \c H2 on top) and the collocation contraction kernel
//! (\c NR_Evaluator::MakePairPoly, which then builds the per-axis binomials on top).  Two copies of one
//! identity is how they drift, and the drift would have been silent -- both would still have produced
//! plausible numbers.  \c Ω keeps its own members and layout; it just stops re-deriving them.
//!
//! ⚠ NOTE WHAT IS *NOT* HERE: the contraction coefficients.  \c Ω is a PRIMITIVE-pair object, so
//! \f$E_{ij}\f$ carries no \f$g_i g_j\f$; a caller working with contracted radials folds those in itself.
struct GaussProduct
{
    double  a, b, ab, p;   //!< the two exponents, their product, and their sum
    rvec3_t AB;            //!< \f$A-B\f$
    rvec3_t P;             //!< the product centre
    double  Eij;           //!< \f$e^{-\frac{ab}p|AB|^2}\f$
    rvec3_t PA, PB;        //!< \f$P-A\f$ and \f$P-B\f$ -- the Hermite / binomial shifts

    inline GaussProduct(double aExp, const rvec3_t& A, double bExp, const rvec3_t& B)   // inline: an Enzyme leaf (KetGradient)
        : a(aExp), b(bExp), ab(a*b), p(a+b)
        , AB(A-B), P((a*A + b*B)/p), Eij(std::exp(-ab/p*(AB*AB)))
        , PA(P-A), PB(P-B) {}
};

} // export namespace

namespace qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD
{
using ::qchem::BasisSet::Gaussian::Evaluators::Internal::MnD::RNLM;  // Ω's self-auxiliary

struct GData
{
    double   α;   // exponent
    rvec3_t  R;       // centre
    int      L;       // actually a maximum L
};

struct Ω;   // the charge distribution of a primitive pair (defined below); 4C takes two by ref

class PrimGaussian
{
public:
    PrimGaussian(double Exp, const rvec3_t& Center, int L);
    ~PrimGaussian();

    double          GetExponent() const {return itsExponent;}
    rvec3_t         GetCenter  () const {return itsCenter;}
    int             GetL       () const {return itsL;}
    GData           GetGData   () const {return GData{itsExponent,itsCenter,itsL};}
    const Hermite1& GetH1      () const [[clang::lifetimebound]];                              // Hermite1(exp,L), built at construction
    Hermite3*       GetH3      (const PrimGaussian&, const PrimGaussian&) const; // this is centre C

    double          GetNormalization(const Polarization&) const;
    double          GetCharge       (const Polarization&) const;
    double          operator()(const rvec3_t&) const;   //!< a value leaf of GaussianRF::Gradient: inline below

    // M&D integral kernels over primitives -- one named function per integral, no enum/switch dispatch
    // (that was residue of the retired multiple-dispatch gauntlet).  a/b/c/d are primitive Gaussians.
    static double Overlap2C  (const PrimitiveStore& s, const PrimGaussian* a, const PrimGaussian* b,
                              const Polarization& pa, const Polarization& pb);
    static double Repulsion2C(const PrimitiveStore& s, const PrimGaussian* a, const PrimGaussian* b,
                              const Polarization& pa, const Polarization& pb);
    static double Grad2      (const PrimitiveStore& s, const PrimGaussian* a, const PrimGaussian* b,        // <p^2> block, no 1/2
                              const Polarization& pa, const Polarization& pb);
    static double Nuclear    (const PrimitiveStore& s, const PrimGaussian* a, const PrimGaussian* b,
                              const Polarization& pa, const Polarization& pb, const Structure* cl);
    //! 3-centre overlap: builds/caches the Hermite3 block in \a s (keyed by the primitive triple).  The third primitive is usually
    //! another owner's (a fit basis, a lattice image), so the caller passes a SCRATCH store it drops at the end of its fill (S5).
    static double Overlap3C  (const PrimitiveStore& s, const PrimGaussian* a, const PrimGaussian* b, const PrimGaussian* c,
                              const Polarization& pa, const Polarization& pb, const Polarization& pc);
    static double Repulsion3C(const PrimitiveStore& s, const PrimGaussian* a, const PrimGaussian* b, const PrimGaussian* c,
                              const Polarization& pa, const Polarization& pb, const Polarization& pc);
    //! The same with the pair's charge distribution \a ab and the triple's RNLM table \a R handed in: what a GROUP block
    //! (\c GaussianRF::Repulsion3CGroupBlock) calls once per component triple, having looked both up ONCE per primitive triple.
    static double Repulsion3C(const Ω& ab, const RNLM& R, const PrimGaussian* c,
                              const Polarization& pa, const Polarization& pb, const Polarization& pc);
    // (ab|cd) given the two charge distributions directly: the caller (GaussianRF::Repulsion4C) hoists the
    // findΩ lookups out of the inner contraction loop, so this hot kernel does no cache descent for Ω.
    static double Repulsion4C(const PrimitiveStore& s, const Ω& ab, const Ω& cd,
                              const Polarization& pa, const Polarization& pb,
                              const Polarization& pc, const Polarization& pd);
    //! The same with the primitive quartet's RNLM table and prefactor \f$\lambda\f$ (\c Lambda4C) handed in: what an LMultiplet-QUARTET block
    //! (\c GaussianRF::Repulsion4CBlock) calls once per component quartet, having looked the table up ONCE per primitive quartet.
    static double Repulsion4C(const Ω& ab, const Ω& cd, const RNLM& rnlm, double lambda,
                              const Polarization& pa, const Polarization& pb,
                              const Polarization& pc, const Polarization& pd);
    //! \f$\lambda=2\pi^{5/2}E_{ab}E_{cd}/(p\,q\sqrt{p+q})\f$ of a primitive quartet (M&D 3.31, 2.25): ONE definition.
    static double Lambda4C(const Ω& ab, const Ω& cd);
    //! The same sum with both Hermite expansions TABULATED (\a hab over the Hermite triples of \a Pab = pa + pb, \a hcd over those of
    //! \a Pcd, each in the (n, l, m) loop order of \c Repulsion4C): what the LMultiplet-quartet block calls, its tables built once per primitive
    //! pair.  The loops, the zero skips and the arithmetic are \c Repulsion4C's, so the value is bit-identical to it.
    static double Repulsion4CTab(const double* hab, const Polarization& Pab, const double* hcd, const Polarization& Pcd,
                                 const RNLM& rnlm, double lambda);

private:
    double            itsExponent;
    rvec3_t           itsCenter;
    int               itsL;
    // Built in the constructor, never lazily: GetH1 is read from threaded fills (the 3C group blocks), and a lazy write raced there
    // (TSan weekly, 2026-12-07).  A pure function of (exponent, L).  Null for L > Hermite1::LMax (GetH1 then throws).
    std::unique_ptr<const Hermite1> itsH1;
};

// Ω: the M&D charge distribution of a primitive pair (a,b).  Lives in the PrimitiveStore that built it (findΩ), under that store's
// key \a key (PrimitiveStore::NewKey): the RNLM lookups key on it, so they check \a owner is the store they are handed.
struct Ω : public Cacheable2
{
    Ω(const GData&,const GData&, size_t key, const PrimitiveStore& owner);
    //! Delegated-to by the above: the (a,b,ab,p,AB,P,Eij) block comes from the SHARED GaussProduct so
    //! that the Gaussian product theorem has one definition in the codebase, not two.
    Ω(const GData&,const GData&,const GaussProduct&, size_t key, const PrimitiveStore& owner);
    ~Ω();
    GData GetGData() const {return GData{αₚ,P,Ltotal};}   //!< the product Gaussian's content (an RNLM build's input)
    //! This pair's key in \a s; THROWS when \a s is not the store that built it (a key means nothing in another store).
    size_t KeyIn(const PrimitiveStore& s) const;

    virtual bool   isSupported(const Cache2_Client*) const {return false;} // never auto-evicted
    virtual size_t RAMsize() const;

    // The 2-centre self-auxiliary RNLM(this) is 1:1 with the charge distribution, so it is a lazy
    // member rather than a separate cache entry.  Used by the 2-centre Coulomb (Repulsion2C).
    const RNLM& SelfRNLM() const [[clang::lifetimebound]];

    size_t   itsIndex;     // its key in its owner's store (the RNLM cache keys on it); set first
    const PrimitiveStore* itsOwner;   // the store that built it: compared, never a key (KeyIn)
    int      Ltotal;       // total angular momentum
    double   a,b;          // exponents
    double   ab,αₚ;    // a*b, a+b
    rvec3_t  AB,P;         // A-B, new centre
    double   Eij;          // scale factor
    HeapHermite2 H2;       // Hermite coefficients (the block owns its storage: Ω keeps it)

    //! All (n,l,m) with n+l+m <= LMax, for LMax 0..2*Hermite1::LMax: a FIXED table, built once on first use (thread-safe), const after; throws past it.
    static const std::vector<Polarization>& GetNMLs(int LMax);
private:
    //! The 2-centre self-auxiliary, built on first use and PUBLISHED ONCE (lane B 2026-12-12): a cache of a pure function of this Ω's fixed
    //! inputs (CLAUDE.md lazy-caching rule), immutable once set.  Atomic because an Ω lives in a PrimitiveStore shared by the threads of one
    //! fill (the per-irrep Fock assembly): two threads that both find it empty both build it, one compare-exchange publishes, and the loser
    //! drops its copy -- the same numbers either way.  Until 2026-12-12 a plain pointer, written unsynchronized.
    mutable std::atomic<const RNLM*> itsSelfRNLM{nullptr};
};


//! \brief THE 2-CENTRE OVERLAP AND \f$\langle p^2\rangle\f$ OF ONE PRIMITIVE PAIR, from its Gaussian product (exponent sum \a p, prefactor
//! \a Eij) and its Hermite block \a H2: ONE definition each.  Two paths call them: the cached one (\c PrimGaussian::Overlap2C / \c Grad2 on
//! the Ω of a PrimitiveStore) and the cache-free one Enzyme differentiates (\c GaussianRF::KetGradient, which builds the product and the
//! block per primitive pair, so the derivative sees every geometry dependence).  INLINE, so the AD unit sees the bodies.
inline double PairOverlap(double p, double Eij, const Hermite2& H2, const Polarization& pa, const Polarization& pb)
{
    return std::pow(π/p,1.5)*Eij*H2(Polarization(0,0,0),pa,pb);
}
//  Symmetric "gradient-dot-gradient" form of the kinetic-energy building block for a pair of
//  Cartesian Gaussians \f$\phi_a,\phi_b\f$.  The (non-relativistic) kinetic-energy operator is
//  \f$\hat T = -\tfrac12\nabla^2\f$, so the matrix element ultimately wanted is
//  \f[ T_{ab} = -\tfrac12\,\langle\phi_a|\nabla^2|\phi_b\rangle . \f]
//  Integrating by parts (the surface term vanishes for localized Gaussians) gives the symmetric,
//  manifestly positive-definite form returned here:
//  \f[ \texttt{Grad2}_{ab} \;=\; \langle\phi_a|-\nabla^2|\phi_b\rangle
//        \;=\; \int \nabla\phi_a\cdot\nabla\phi_b \, d^3r . \f]
//  So \b Grad2 is the matrix of \f$-\nabla^2\f$ (NOT \f$+\nabla^2\f$) -- the name reads as
//  \f$\nabla\!\cdot\!\nabla\f$, which is why it is positive.  The factor \f$\tfrac12\f$ is applied
//  later, at the boundary where the word "Kinetic" is introduced: \f$T = \tfrac12\,\texttt{Grad2}\f$.
//
//  Per Cartesian axis (x shown; y,z analogous) with \f$l_a=\f$ p1.n, \f$l_b=\f$ p2.n,
//  \f$\alpha=\f$ a, \f$\beta=\f$ b, and \f$S(\cdot,\cdot)=\f$ H2.OverlapOrZero(\f$\cdot,\cdot\f$) the
//  overlap building block:
//  \f[ t_{xx} = l_a l_b\,S(l_a\!-\!1,l_b\!-\!1) - 2\beta l_a\,S(l_a\!-\!1,l_b\!+\!1)
//             - 2\alpha l_b\,S(l_a\!+\!1,l_b\!-\!1) + 4\alpha\beta\,S(l_a\!+\!1,l_b\!+\!1) , \f]
//  and \f$\texttt{Grad2}=t_{xx}+t_{yy}+t_{zz}\f$.  \a ab = a*b, passed as the caller holds it.
inline double PairGrad2(double p, double Eij, double a, double b, double ab, const Hermite2& H2, const Polarization& P1, const Polarization& P2)
{
    const Polarization x(1,0,0), y(0,1,0), z(0,0,1);

    // OverlapOrZero, not H2(...): an index lowered from 0 names no coefficient.
    double txx =   P1.n * P2.n * H2.OverlapOrZero(P1-x,P2-x)
                 - 2*P1.n * b * H2.OverlapOrZero(P1-x,P2+x)
                 - 2*P2.n * a * H2.OverlapOrZero(P1+x,P2-x)
                 + 4*ab        * H2.OverlapOrZero(P1+x,P2+x);

    double tyy =   P1.l * P2.l * H2.OverlapOrZero(P1-y,P2-y)
                 - 2*P1.l * b * H2.OverlapOrZero(P1-y,P2+y)
                 - 2*P2.l * a * H2.OverlapOrZero(P1+y,P2-y)
                 + 4*ab        * H2.OverlapOrZero(P1+y,P2+y);

    double tzz =   P1.m * P2.m * H2.OverlapOrZero(P1-z,P2-z)
                 - 2*P1.m * b * H2.OverlapOrZero(P1-z,P2+z)
                 - 2*P2.m * a * H2.OverlapOrZero(P1+z,P2-z)
                 + 4*ab        * H2.OverlapOrZero(P1+z,P2+z);

    // NO "h != 0 ? ... : 0" here (the cached kernel had one): the derivative of a branch is the branch's, so where the value vanishes by
    // symmetry (an image on an axis through the bra) AD read a zero derivative that is not zero -- the 2026-11-13 lattice-virial failure.
    // The prefactor is finite, so the product is the same 0 there.
    const double h = txx+tyy+tzz;
    return std::pow(π/p,1.5)*Eij*h;
}

//! \brief THE NUCLEAR ATTRACTION OF ONE PRIMITIVE PAIR, from its product (\a p, \a Eij), its Hermite block \a H2 and the nuclei's summed
//! Hermite-Coulomb table \a R (\f$\sum_C -Z_C R_{NLM}(p, P-C)\f$, read through \a R(NLM)), over the Hermite indices \a NLMs (Ω::GetNMLs):
//! ONE definition, shared by the cached \c PrimGaussian::Nuclear and the cache-free twin Enzyme differentiates (GaussianRF::NuclearGradient).
//! NO zero-value skip on the Hermite coefficient (the cached kernel had one): a coefficient zero by symmetry has a derivative that is not.
template <class Rfn>
inline double PairNuclear(double p, double Eij, const Hermite2& H2, const Polarization& pa, const Polarization& pb,
                          const std::vector<Polarization>& NLMs, Rfn&& R)
{
    const Polarization Pab = pa + pb;
    double s = 0.0;
    for (const Polarization& bNLM : NLMs)
    {
        if (bNLM > Pab) continue;   // an INDEX guard: safe under AD
        s += H2(bNLM,pa,pb)*R(bNLM);
    }
    return s * 2*π/p*Eij;
}

//! The prefactor of \c PairRepulsion2C, \f$(-1)^{l_b}\,2\pi^{5/2}/(ab\sqrt p)\f$.
inline double PairRepulsion2CFactor(double ab, double p, int lb)
{
    const double factor = 1.0/(ab*std::sqrt(p));
    return 2*π52*(lb%2 ? -factor : factor);
}

//! \brief THE 2-CENTRE COULOMB (a|b) OF ONE PRIMITIVE PAIR, exponents with product \a ab and sum \a p, from the two Hermite1 tables
//! through \a Ha(NLM) (a's, at its component \a pa) and \a Hb(NLM') (b's, at \a pb) and the pair's self Hermite-Coulomb table through
//! \a R(NLM) (\f$\alpha=ab/p\f$ at \f$A-B\f$, \c Ω::SelfRNLM): ONE definition, for the cached \c PrimGaussian::Repulsion2C and the cache-free
//! twin Enzyme differentiates (\c GaussianRF::KetGradient, \c TwoCentre::Repulsion).  No zero-value skips (the cached kernel skipped zero
//! Hermite1 coefficients: harmless under AD, since they depend on the exponents alone, but dropped so the 2- and 3-centre formulas read alike).
template <class Ha_t, class Hb_t, class R_t>
inline double PairRepulsion2C(double ab, double p, const std::vector<Polarization>& NLMs, const Polarization& pa, const Polarization& pb,
                              Ha_t&& Ha, Hb_t&& Hb, R_t&& R)
{
    double s = 0.0;
    for (const Polarization& bNLM : NLMs)
    {
        if (bNLM > pa) continue;   // an INDEX guard
        double RR = 0.0;
        for (int n=0; n<=pb.n; n++)
            for (int l=0; l<=pb.l; l++)
                for (int m=0; m<=pb.m; m++)
                {
                    const Polarization NLMp(n,l,m);
                    RR += Hb(NLMp)*R(bNLM+NLMp);
                }
        s += Ha(bNLM)*RR;
    }
    return s * PairRepulsion2CFactor(ab, p, pb.GetTotalL());
}

//! \brief THE THREE-CENTRE GAUSSIAN PRODUCT of primitives a at A, b at B, c at C: exponent sum, the shifts Q-A, Q-B, Q-C and the prefactor
//! \f$E_{abc}=(\pi/\alpha_Q)^{3/2}e^{-(ab|AB|^2+ac|AC|^2+bc|BC|^2)/\alpha_Q}\f$.  ONE definition: PrimGaussian::GetH3 (the cached
//! Hermite3) and the cache-free twin Enzyme differentiates (GaussianRF::ThreeCentreGradient) both build their Hermite3 from it.
struct ThreeCentreProduct { double alphaQ; rvec3_t QA, QB, QC; double Eabc; };
inline ThreeCentreProduct MakeThreeCentreProduct(double a, const rvec3_t& A, double b, const rvec3_t& B, double c, const rvec3_t& C)
{
    double alphaQ = a+b+c;
    rvec3_t AB = A-B;
    rvec3_t AC = A-C;
    rvec3_t BC = B-C;
    rvec3_t Q  = (a*A+b*B+c*C)/alphaQ;
    double Eabc = std::pow(π/alphaQ,1.5)*std::exp( -(a*b*AB*AB + a*c*AC*AC + b*c*BC*BC) / alphaQ );
    return {alphaQ, Q-A, Q-B, Q-C, Eabc};
}
//! \brief THE c-SIDE CONTRACTION of the 3-centre Coulomb (ab|c) at one Hermite index \a nlm of the pair:
//! \f$V_c(nlm)=\sum_{n'l'm'\le p_c} H_c(n'l'm')\,R(nlm+n'l'm')\f$.  It depends on the primitive TRIPLE (through R), c's component
//! \a pc and \a nlm -- never on the pair's components (pa, pb) -- so a block caller computes it ONCE per (triple, pc) and reuses it for
//! every (pa, pb) (lane S L3, 2026-12-10: 36x fewer contractions on a d-d pair).  ONE definition, for \c PairRepulsion3C (lazily, per
//! call) and the block kernels (hoisted).
//!
//! EACH AXIS STEPS BY 2, from \a pc's parity: \a Hc is c's \c Hermite1, the expansion of ONE function about its OWN centre, and its
//! coefficient \f$E^{i}_{t}\f$ is identically zero when \f$i-t\f$ is odd, for every exponent (M_ThreeCParity).  The skip is by INDEX, so it is safe
//! under AD: a skipped coefficient holds no position, its derivative is zero too.  \warning Never hand this a TWO-centre expansion
//! (\c Hermite2): off its product centre the unlike-parity coefficients are not zero.
template <class Hc_t, class R_t>
inline double Repulsion3CContractR(const Polarization& nlm, const Polarization& pc, Hc_t&& Hc, R_t&& R)
{
    double Rs = 0.0;
    for (int n=pc.n&1; n<=pc.n; n+=2)
        for (int l=pc.l&1; l<=pc.l; l+=2)
            for (int m=pc.m&1; m<=pc.m; m+=2)
            {
                const Polarization NLMp(n,l,m);
                Rs += Hc(NLMp)*R(nlm+NLMp);
            }
    return Rs;
}
//! The (ab|c) prefactor's c-dependent part, \f$\pm1/(p\,c\sqrt{p+c})\f$ (the sign of c's total angular momentum).
inline double Repulsion3CFactor(double p, double c, const Polarization& pc)
{
    double factor = 1.0/(p*c*std::sqrt(p+c));
    return (pc.GetTotalL()%2) ? -factor : factor;
}
//! \brief THE PAIR SIDE of (ab|c): \f$\sum_{nlm\le p_a+p_b} H_2(nlm,p_a,p_b)\,V_c(nlm)\f$ times \f$2\pi^{5/2}E_{ij}\f$ and \a factor, with
//! \a V(i) the c-side contraction at \a NLMs[i] (\c Repulsion3CContractR): called only for the nlm the index guard keeps, so a lazy \a V
//! does exactly the work the unsplit kernel did.  The summands and their order are the unsplit kernel's, so a hoisted \a V gives the SAME
//! bits.
template <class V_t>
inline double PairRepulsion3CDot(const Hermite2& H2, double Eij, double factor, const Polarization& pa, const Polarization& pb,
                                 const std::vector<Polarization>& NLMs, V_t&& V)
{
    const Polarization Pab = pa+pb;
    double s = 0.0;
    for (size_t i=0; i<NLMs.size(); i++)
    {
        const Polarization& nlm=NLMs[i];
        if (nlm > Pab) continue;   // an INDEX guard
        const double hab = H2(nlm,pa,pb);
        s += hab*V(i);
    }
    return s * 2*π52 * Eij*factor;
}
//! \brief THE 3-CENTRE COULOMB (ab|c) OF ONE PRIMITIVE TRIPLE, from the pair's Hermite block \a H2 (product exponent \a p, prefactor
//! \a Eij), c's exponent \a c, its Hermite1 coefficients through \a Hc(NLM'), and the Hermite-Coulomb table through \a R(NLM): ONE
//! definition, for the cached PrimGaussian::Repulsion3C and the cache-free twin Enzyme differentiates -- \c PairRepulsion3CDot over
//! \c Repulsion3CContractR, allocation-free.  NO zero-VALUE skips on \a H2 or on the R sum (the cached kernel
//! had them): a value zero by symmetry has a derivative that is not.  (Repulsion3CContractR's parity step is an INDEX skip of constants.)
template <class Hc_t, class R_t>
inline double PairRepulsion3C(const Hermite2& H2, double p, double Eij, double c, const Polarization& pa, const Polarization& pb,
                              const Polarization& pc, const std::vector<Polarization>& NLMs, Hc_t&& Hc, R_t&& R)
{
    // The pair sum of PairRepulsion3CDot written out, with the c-side contraction inline: NO closure over Hc and R.  A closure wrapping
    // them (as the lazy V of PairRepulsion3CDot) stores their pointers, and clang 23's Enzyme warns "Mismatched activity" on the cache-free
    // twin (land60, 2026-12-10; cf. 13ec4dc16).  The summands and their order are PairRepulsion3CDot's, so the two give the same bits:
    // M_ThreeCBlocks gates the block kernels against this one bit for bit over s..f.
    const Polarization Pab = pa+pb;
    double s = 0.0;
    for (size_t i=0; i<NLMs.size(); i++)
    {
        const Polarization& nlm=NLMs[i];
        if (nlm > Pab) continue;   // an INDEX guard
        s += H2(nlm,pa,pb)*Repulsion3CContractR(nlm, pc, Hc, R);
    }
    return s * 2*π52 * Eij*Repulsion3CFactor(p, c, pc);
}

//! \brief \f$\lambda=2\pi^{5/2}E_{ab}E_{cd}/(p\,q\sqrt{p+q})\f$ of a primitive quartet (M&D 3.31, 2.25), from the two pairs' exponent sums
//! \a p, \a q and prefactors \a Eab, \a Ecd: ONE definition, for the cached \c PrimGaussian::Lambda4C and the cache-free twin.
inline double QuartetLambda(double p, double Eab, double q, double Ecd)
{
    double lambda = 2*π52/(p*q*std::sqrt(p+q));   // M&D 3.31
    lambda *= Eab*Ecd;                              // M&D 2.25 (this rounding order: the cached kernel's, bit for bit)
    return lambda;
}
//! \brief THE 4-CENTRE COULOMB (ab|cd) OF ONE PRIMITIVE QUARTET, from the two pairs' Hermite blocks \a Hab and \a Hcd, the quartet's
//! Hermite-Coulomb table through \a R(N, L, M) (\f$\alpha=pq/(p+q)\f$ at \f$P-Q\f$) and its prefactor \a lambda (\c QuartetLambda): ONE
//! definition, for the cached \c PrimGaussian::Repulsion4C and the cache-free twin Enzyme differentiates (GaussianRF::FourCentreGradient).
//! NO zero-value skips on the Hermite or R values (the cached kernel had them): a value zero by symmetry has a derivative that is not.
//! Dropping them moves no value: a skipped term was an exact zero, and adding one leaves the sum's bits alone, so the tabulated
//! \c PrimGaussian::Repulsion4CTab (the hot path, which keeps its skips, same terms in the same order) is still this bit for bit.
template <class R_t>
inline double PairRepulsion4C(const Hermite2& Hab, const Polarization& pa, const Polarization& pb,
                              const Hermite2& Hcd, const Polarization& pc, const Polarization& pd, double lambda, R_t&& R)
{
    const Polarization Pab = pa + pb;
    const Polarization Pcd = pc + pd;
    double s = 0.0;
    for (int an=0; an<=Pab.n; ++an)
     for (int al=0; al<=Pab.l; ++al)
      for (int am=0; am<=Pab.m; ++am)
      {
          const double hab = Hab(Polarization(an,al,am), pa, pb);
          for (int cn=0; cn<=Pcd.n; ++cn)
           for (int cl=0; cl<=Pcd.l; ++cl)
            for (int cm=0; cm<=Pcd.m; ++cm)
            {
                const double hcd = Hcd(Polarization(cn,cl,cm), pc, pd);
                const double sign = ((cn+cl+cm)&1) ? -1.0 : 1.0;   // (-1)^(total of the cd term)
                s += hab*hcd*R(an+cn, al+cl, am+cm)*sign;
            }
      }
    return s*lambda;
}

// The store lookups (the only way the kernels reach Ω / the auxiliaries); the store is the caller's (S5).
const Ω&        findΩ   (const PrimitiveStore& s, const GData& a, const GData& b);                          // primitive pair
const RNLM&     findRNLM(const PrimitiveStore& s, const Ω& ab, const GData& c);                             // 3-centre RNLM
const RNLM&     findRNLM(const PrimitiveStore& s, const Ω& ab, const Ω& cd);                                // 4-centre RNLM
const Hermite3& findH3  (const PrimitiveStore& s, const PrimGaussian* a, const PrimGaussian* b, const PrimGaussian* c); // <ab|c>

// INLINE: a value leaf of the Enzyme-registered GaussianRF::Gradient (Imp/GaussianRF_AD.C differentiates its body).
inline double PrimGaussian::operator()(const rvec3_t& r) const
{
    const rvec3_t dr=itsCenter-r;
    return std::exp(-itsExponent*dr*dr);
}

} // namespace (module-internal: PrimGaussian, GData, Ω, find* are not exported)

export namespace qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD
{
//! \brief ONE RADIAL PAIR'S PRIMITIVE CHARGE DISTRIBUTIONS, OPAQUE: [i*nb+j] = Ω(a_i, b_j), collected through a PrimitiveStore by
//! \c GaussianRF::PairTable (SERIAL ONLY) and read back by its table overload of \c Repulsion4CGroupBlock, which touches no cache --
//! so a threaded fill builds these first and hands them to its workers (OpenWork §3).  Ω stays module-internal: a holder can only pass
//! the table back.
class PrimitivePairTable
{
    friend class GaussianRF;
    std::vector<const Ω*> itsΩ;
};



//
//  THE radial function: a contracted Gaussian.  itsPrims.size()==1 (coeff 1.0) is an uncontracted
//  primitive.  Contraction coefficients fold in each primitive's normalization (the overall
//  function normalization is supplied separately via the self-overlap, as before).
//
//! \brief ONE EXPONENTSET AT A POINT (lane S 2026-12-09, L1 of the 3C census; OpenWork §4): the members of a set share one centre and one
//! exponent list (any l), so the exponentials e_p = exp(-α_p |r-C|²) are computed ONCE per point and every member's radial
//! g_m = Σ_p c_mp e_p (its normalization-folded coefficients) and every component value ns·P(r-C)·g_m are read from them.  The members are
//! described by pointers into the evaluator's own flat tables; nothing is owned.  CLIENT: the lattice point-image tables
//! (PG_Cart::Orbital_IBS::MakePointImages / MakePointGradientImages), which evaluated each function on its own.
struct SetPointInput
{
    const double*  a=nullptr;  size_t np=0;   //!< the set's exponents (np of them)
    rvec3_t        C;                         //!< the set's centre
    size_t         M=0;                       //!< members
    const double* const*       c =nullptr;    //!< c[m]: member m's np coefficients (GaussianRF::GetCoeffs)
    const Polarization* const* p =nullptr;    //!< p[m]: member m's components
    const double* const*       ns=nullptr;    //!< ns[m]: member m's component normalizations
    const size_t*              n =nullptr;    //!< n[m]: member m's component count
    size_t                     N=0;           //!< Σ n[m]: the outputs, members in order
};

class GaussianRF
    : public virtual DifferentiableFunction<double>
{
public:
    typedef const GaussianRF    rf_t;
    typedef const Polarization  po_t;

    GaussianRF();
    GaussianRF(double Exp, const rvec3_t& Center, int L);                       // uncontracted
    GaussianRF(const rvec_t& coeffs, const rvec_t& exponents, const rvec3_t& Center, int L); // contracted
    //! The radial whose \c GetCoeffs are \a normed: the primitives' norms are in them already, so none is applied.
    static GaussianRF FromNormedCoeffs(const rvec_t& normed, const rvec_t& exponents, const rvec3_t& Center, int L);
    GaussianRF(const GaussianRF&);                       // deep-copies the primitives
    GaussianRF& operator=(const GaussianRF&);
    GaussianRF(GaussianRF&&) = default;
    GaussianRF& operator=(GaussianRF&&) = default;
    ~GaussianRF();

    inline rvec3_t GetCenter() const {return itsCenter;}   // explicit inline: GaussianRF_AD.C differentiates through it
    int            GetL     () const {return itsL;}

    // Raw primitive data, for an external integral engine (libcint) that packs its own atm/bas/env.
    // itsCoeff are the normalization-folded contraction coefficients (c_i * primitive-norm); since that
    // primitive norm has the SAME exponent-dependence as libcint's CINTgto_norm, feeding these straight to
    // libcint reproduces this radial's contracted shape (the per-component overall scale is then fixed by
    // renormalizing to unit self-overlap -- exactly what PGData::ns does for the M&D path).
    rvec_t         GetExponents() const;
    const rvec_t&  GetCoeffs   () const [[clang::lifetimebound]] {return itsCoeff;}

    GaussianRF  AtCenter(const rvec3_t& newCenter) const;   // same radial, placed at newCenter

    bool        operator==      (const GaussianRF&) const;  // ignores L (centre + prims)
    double      GetNormalization(const Polarization&) const;
    double      GetCharge       (const Polarization&) const;
    std::string TypeID          (                   ) const; // centre-independent identity (L+prims)

    // Named integral entry points (2C/3C/4C); each contracts its primitives over the matching named
    // PrimGaussian kernel.  No enum/switch -- the old peel-off dispatch and its IType tag are both gone.
    // Each looking-up entry point takes the PrimitiveStore its lookups land in (S5): the block's parent's for keys over the parent's own
    // primitives, a fill's scratch for keys that reach another owner (an image clone, a fit basis's primitive).
    double Overlap2C  (const PrimitiveStore& s, rf_t& rb, po_t& pa, po_t& pb                ) const;
    double Repulsion2C(const PrimitiveStore& s, rf_t& rb, po_t& pa, po_t& pb                ) const;
    //! \brief The component blocks of \c Repulsion2C, STORE-FREE, radial coefficients applied and norms not, for two GROUPS whose members share
    //! their primitives (\c SharesPrimitivesWith): \a out[m*n+q], m=ia*mb+ib the member pair
    //! and q=a*nb+b the component pair (n=na*nb).  Each primitive pair's integrals are computed ONCE for every member pair.  Nothing is
    //! kept, so its memory does not grow with the number of primitive pairs (a store keeps one Ω each).  \c PairRepulsion2C's formula, equal to
    //! it to roundoff.  On ONE centre a component pair of unlike parity along any axis is zero by symmetry and is not evaluated.  Worker-safe.
    //! CLIENTS: the evaluators' two-centre group blocks (the Coulomb-fit metric, \c MnD_Engine::Coulomb2C).
    static void Repulsion2CGroupBlock(const GaussianRF* const* ra, size_t ma, const GaussianRF* const* rb, size_t mb,
                                      const Polarization* pa, size_t na, const Polarization* pb, size_t nb, double* out);
    double Grad2      (const PrimitiveStore& s, rf_t& rb, po_t& pa, po_t& pb                ) const;   // <p^2> block, no 1/2
    //! The three 2-centre kernels \c KetGradient differentiates: Overlap2C, Grad2 and Repulsion2C.
    enum class TwoCentre {Overlap, Grad2, Repulsion};
    //! \brief The component blocks of \c Overlap2C, \c Grad2 and \c Nuclear with \a rb's primitives placed at \a B (rb's own centre is not read):
    //! \a out[p*nb+q] for this radial's component \a pa[p] and \a rb's \a pb[q], radial coefficients applied and norms not.  Each primitive pair's
    //! Hermite coefficients, and the nuclei's table, are built ONCE for all components; nothing is kept.  Equal to the per-component kernels to
    //! roundoff.  \a scratch is rewritten before every use.  Worker-safe.  \a K: Overlap or Grad2; THROWS on another.
    //! CLIENT: the lattice one-electron integrals (\c MnD_Engine), one call per contraction pair and image.
    void TwoCentreBlockAt(TwoCentre K, rf_t& rb, const rvec3_t& B, const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                          std::vector<double>& scratch, double* out) const;
    void NuclearBlockAt  (const Structure& nuclei, rf_t& rb, const rvec3_t& B, const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                          std::vector<double>& scratch, double* out) const;
    //! \brief The derivative w.r.t. the KET CENTRE \a B of a weighted LMultiplet-pair block of the 2-centre kernel \a K:
    //! \f$\partial_B \sum_{p<n_a,\,q<n_b} W_{pq}\,K(\text{this}, p_a[p];\ rb@B, p_b[q])\f$, \a W row-major \a na x \a nb, the bra at this
    //! radial's centre and the ket on \a rb's primitives placed at \a B (rb's own centre is not read).  Enzyme's reverse mode over the
    //! cache-free kernel (Imp/GaussianRF_AD.C): one pass per LMultiplet pair and weight set, which is what a pullback contracts.
    //! CLIENTS: the MnD S / T geometry pullbacks, lattice and molecular, and the Coulomb metric's (PG_Cart_MnD NR_Evaluator).
    rvec3_t KetGradient(TwoCentre K, rf_t& rb, const rvec3_t& B, const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                        const double* W) const;
    //! \brief The geometry derivative of a weighted LMultiplet-pair block of the NUCLEAR attraction, every centre moving: with
    //! \f$f=\sum_{pq}W_{pq}\langle a\,p_a[p]|\sum_C -Z_C/|r-R_C|\,|b\,p_b[q]\rangle\f$ (bra at this radial's centre A, ket at \a rb's centre B),
    //! \a gA = ∂f/∂A, \a gB = ∂f/∂B and \a gC[k] = ∂f/∂C_k for the nuclei \a C with charges \a Z.  Enzyme's reverse mode over the cache-free
    //! twin of \c Nuclear (Imp/GaussianRF_AD.C), one pass.  CLIENT: the molecular nuclear pullback (PG_Cart_MnD NR_Evaluator).
    void NuclearGradient(rf_t& rb, const Polarization* pa, size_t na, const Polarization* pb, size_t nb, const double* W,
                         const std::vector<rvec3_t>& C, const std::vector<double>& Z, rvec3_t& gA, rvec3_t& gB, std::vector<rvec3_t>& gC) const;
    //! The two 3-centre kernels \c ThreeCentreGradient differentiates (THIS radial is centre C, as in Overlap3C / Repulsion3C).
    enum class ThreeCentre {Overlap, Repulsion};
    //! \brief The geometry derivative of a weighted 3-centre block, every centre moving:
    //! \f$f=\sum_{pq}W_{pq}\sum_t c_t\,K(ra\,p_a[p],\ rb\,p_b[q];\ \text{this}\ p_t[t])\f$, K = Overlap3C or Repulsion3C, the three radials at their own
    //! centres; \a gA, \a gB, \a gC the derivatives w.r.t. ra's, rb's and this radial's centre.  Enzyme's reverse mode over the cache-free
    //! twins (Imp/GaussianRF_AD.C).  CLIENT: the molecular PP field pullbacks (PG_Cart_MnD NR_Evaluator).
    void ThreeCentreGradient(ThreeCentre K, rf_t& ra, rf_t& rb, const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                             const Polarization* pt, const double* ct, size_t nt, const double* W, rvec3_t& gA, rvec3_t& gB, rvec3_t& gC) const;
    //! \brief The geometry derivative of a weighted LMultiplet QUARTET of the 4-centre Coulomb, every centre moving (THIS radial is centre D, as in
    //! \c Repulsion4C): \f$f=\sum_{abcd}W_{abcd}\,(ra\,p_a[a],\ rb\,p_b[b]\,|\,rc\,p_c[c],\ \text{this}\ p_d[d])\f$, \a W at
    //! ((a*nb+b)*nc+c)*nd+d, the four radials at their own centres; \a gA .. \a gD the derivatives w.r.t. ra's, rb's, rc's and this radial's
    //! centre.  Enzyme's reverse mode over the cache-free twin of Repulsion4C (Imp/GaussianRF_AD.C), one pass.  CLIENT: the molecular HF
    //! ERI4 pullback (PG_Cart_MnD NR_Evaluator).
    void FourCentreGradient(rf_t& ra, rf_t& rb, rf_t& rc, const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                            const Polarization* pc, size_t nc, const Polarization* pd, size_t nd, const double* W,
                            rvec3_t& gA, rvec3_t& gB, rvec3_t& gC, rvec3_t& gD) const;
    double Nuclear    (const PrimitiveStore& s, rf_t& rb, po_t& pa, po_t& pb, const Structure* cl) const;
    double Overlap3C  (const PrimitiveStore& s, rf_t& ra, rf_t& rb, po_t& pa, po_t& pb, po_t& pc) const; // this is centre C
    double Repulsion3C(const PrimitiveStore& s, rf_t& ra, rf_t& rb, po_t& pa, po_t& pb, po_t& pc) const; // this is centre C
    double Repulsion4C(const PrimitiveStore& s, rf_t& ra, rf_t& rb, rf_t& rc, po_t& pa, po_t& pb, po_t& pc, po_t& pd) const; // this is D
    //! \brief An LMultiplet QUARTET at once (this is D): \a out[((a*nb+b)*nc+c)*nd+d] = \c Repulsion4C for components pa[a], pb[b], pc[c],
    //! pd[d] of the four LMultiplets (each LMultiplet shares its radial).  Per primitive quartet the Ω pair, the RNLM table and \f$\lambda\f$ are
    //! looked up ONCE (the per-component call looked them up per component quartet: 6⁴ times on a d quartet).  Each component's sum runs
    //! over the primitive quartets in the per-component call's order with its arithmetic, so the values are BIT-IDENTICAL to it.
    void   Repulsion4CBlock(const PrimitiveStore& s, rf_t& ra, rf_t& rb, rf_t& rc, const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                            const Polarization* pc, size_t nc, const Polarization* pd, size_t nd, double* out) const;

    //! \brief Whether \a o is built on EXACTLY this radial's primitives (the same centre, L and exponents, in order; the contraction
    //! coefficients may differ): two LMultiplets of one GENERAL CONTRACTION (MOLOPT's two s Contractions on one ExponentSet), whose primitive
    //! integrals are the same numbers.
    bool SharesPrimitivesWith(const GaussianRF& o) const;
    //! \brief A GENERAL-CONTRACTION GROUP QUARTET at once (McMurchie-Davidson "evaluation in blocks"; OpenWork §4, lane H 2026-11-11).
    //! Slot X holds \a mX radials \a rX[0..mX) that share their primitives (\c SharesPrimitivesWith) and one component list \a pX[0..nX).
    //! Each primitive quartet's integrals are computed ONCE, for every component quartet, and contracted into EVERY member quartet:
    //! \a out[m*n+q] with m=((ia*mb+ib)*mc+ic)*md+id the member quartet and q=((a*nb+b)*nc+c)*nd+d the component quartet (n=na*nb*nc*nd).
    //! Each member's value is \c Repulsion4CBlock's on those four radials BIT FOR BIT: the same primitive values, the same coefficient
    //! products, accumulated in the same primitive order.  \c Repulsion4CBlock IS this with one member per slot.
    static void Repulsion4CGroupBlock(const PrimitiveStore& s, const GaussianRF* const* ra, size_t ma, const GaussianRF* const* rb, size_t mb,
                                      const GaussianRF* const* rc, size_t mc, const GaussianRF* const* rd, size_t md,
                                      const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                                      const Polarization* pc, size_t nc, const Polarization* pd, size_t nd, double* out);
    //! The same with the two pairs' charge distributions HANDED IN: \a abΩ = \c PairTable of slot a's and slot b's primitives, \a cdΩ
    //! of slot c's and d's.  This overload touches NO store (it builds its RNLMs in a scratch
    //! and reads only \a abΩ / \a cdΩ), so a THREADED caller may run it on workers once it has built the tables serially (OpenWork §3,
    //! "thread-safe only by the serial-phase rule").  The overload above builds the tables and calls this: one body, bit for bit.
    static void Repulsion4CGroupBlock(const GaussianRF* const* ra, size_t ma, const GaussianRF* const* rb, size_t mb,
                                      const GaussianRF* const* rc, size_t mc, const GaussianRF* const* rd, size_t md,
                                      const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                                      const Polarization* pc, size_t nc, const Polarization* pd, size_t nd,
                                      const PrimitivePairTable& abΩ, const PrimitivePairTable& cdΩ, double* out);
    //! The charge distributions of every primitive pair of \a a and \a b, [i*nb+j] = Ω(a_i, b_j), through \a s (\c findΩ):
    //! callable from any thread (the store is worker-safe since 2026-12-12).  The pointers stay valid while \a s lives: a store never
    //! evicts (S5), so a threaded caller builds the table ONCE, before its region, and hands it to its workers (one lookup per pair).
    static PrimitivePairTable PairTable(const PrimitiveStore& s, const GaussianRF& a, const GaussianRF& b);
    //! The 3-centre <ab|c> twins of \c Repulsion4CGroupBlock (centre C is the third slot): \a out[m*n+q] with m=(ia*mb+ib)*mc+ic and
    //! q=(a*nb+b)*nc+c.  Each member's value is \c Repulsion3C / \c Overlap3C on its three radials BIT FOR BIT (per primitive triple
    //! one Ω and one RNLM lookup, or one Hermite3, instead of one per component triple and per member).
    static void Repulsion3CGroupBlock(const PrimitiveStore& s, const GaussianRF* const* ra, size_t ma, const GaussianRF* const* rb, size_t mb,
                                      const GaussianRF* const* rc, size_t mc,
                                      const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                                      const Polarization* pc, size_t nc, double* out);
    //! The same with the ab pair's charge distributions HANDED IN (\a abΩ = \c PairTable of slot a's and slot b's primitives): touches no
    //! store (the RNLM per triple is a scratch), so a worker may run it.  The overload above builds the table and calls this.
    static void Repulsion3CGroupBlock(const GaussianRF* const* ra, size_t ma, const GaussianRF* const* rb, size_t mb,
                                      const GaussianRF* const* rc, size_t mc,
                                      const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                                      const Polarization* pc, size_t nc, const PrimitivePairTable& abΩ, double* out);
    //! \brief THE POINT-CHARGE COULOMB GROUP BLOCK (lane S 2026-11-25, the δ-projection Hartree): \f$(ab|\delta_r)=\int\phi_a\phi_b(r')
    //! /|r'-r|\,dr'\f$ for every member pair of two LMultiplet groups and ONE point \a r: \a out[m*n+q] with m=ia*mb+ib, q=a*nb+b, the
    //! per-member radial coefficients applied, the norms NOT (the evaluator's).  It is \c Repulsion3CGroupBlock with the fit function a
    //! unit point charge (the reduced exponent \f$p\alpha/(p+\alpha)\to p\f$), i.e. \c Nuclear's kernel (\c PairNuclear) at a single unit
    //! positive charge, so the sign is +.  WORKER-SAFE: the ab Ω come in, \a R and \a t are the caller's scratch (one per worker).
    static void PointCoulombGroupBlock(const GaussianRF* const* ra, size_t ma, const GaussianRF* const* rb, size_t mb,
                                       const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                                       const PrimitivePairTable& abΩ, const rvec3_t& r, RNLM& R, std::vector<double>& t, double* out);
    //! \brief THE EXPONENT-SET 3-CENTRE OVERLAP BLOCK (lane S 2026-12-07, the local-PP SHORT lever, OpenWork §4): \f$\langle a|c|b\rangle\f$
    //! for EVERY component of every member of two ExponentSets against one operator radial.  An ExponentSet (CP2K's "set") is the radials on
    //! ONE centre built on ONE exponent vector, of any l: every MOLOPT contraction of an atom.  \a ra[ia] are set A's members, \a pa[ia] /
    //! \a na[ia] member ia's components; likewise B (at its image centre).  \a rc is the operator radial (centre C), whose \a nc monomial
    //! terms \a pc[t] carry weights \a wc[t].  \a out (row-major NA x NB, NA = sum na, members in order) ACCUMULATES
    //! \f$\sum_t wc_t\langle a|c_t|b\rangle\f$ with the radial coefficients applied and the norms NOT, i.e. \c Overlap3C's value summed over
    //! the terms.  ONE Hermite3 per primitive triple, built to the sets' lmax: the McMurchie-Davidson E coefficients depend on the exponents,
    //! the centres and the l bound only (never on a contraction coefficient or a member's own l), and a lower entry does not depend on the
    //! bound.  The per-function kernel built (or looked up in Cache3) the same block once per component pair and per term.  No store:
    //! worker-safe.  THROWS when a set's members differ in centre or exponents.  RETURNS the Hermite3 blocks it built (one per primitive
    //! triple: the census's gate).
    static size_t Overlap3CSetBlock(const GaussianRF* const* ra, const Polarization* const* pa, const size_t* na, size_t ma,
                                  const GaussianRF* const* rb, const Polarization* const* pb, const size_t* nb, size_t mb,
                                  const GaussianRF& rc, const Polarization* pc, const double* wc, size_t nc, double* out);
    //! WORKER-SAFE as it stands: each primitive triple's Hermite3 is built locally (the cold tensor meets each triple once, so the global
    //! Cache3 would only insert), and nothing else is shared.
    static void Overlap3CGroupBlock  (const GaussianRF* const* ra, size_t ma, const GaussianRF* const* rb, size_t mb,
                                      const GaussianRF* const* rc, size_t mc,
                                      const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                                      const Polarization* pc, size_t nc, double* out);

    //! \brief \a out[0..N) = every component value of the set \a s at \a r, members in order: ns·P(r-C)·g_m, the same products in the same
    //! order as \c PG_Cart::IrrepBasisSet::operator() per function (so the same bits), the exponentials once per point.  \a e: np scratch.
    static void SetPointValues   (const SetPointInput& s, const rvec3_t& r, double* out, double* e);
    //! \brief \a gx, \a gy, \a gz [0..N) = the gradient in r of every component value: Enzyme's FORWARD mode over the value kernel above,
    //! ONE pass of vector width 3 (the three Cartesian seeds together; GeometryOptimizationPlan, "DERIVATIVES ARE ENZYME'S"; gated against
    //! the central difference of the point-set values in GPW_UT).  \a out receives the values too.  \a e: np scratch; \a de: 3 np;
    //! \a dout: 3 N.
    static void SetPointGradients(const SetPointInput& s, const rvec3_t& r, double* out, double* gx, double* gy, double* gz,
                                  double* e, double* de, double* dout);

    //! \f$g(r)=\sum_k c_k e^{-\alpha_k|r-C|^2}\f$.  A VALUE LEAF of the gradients below, so inline (after the class).
    virtual double  operator()(const rvec3_t&) const;
    //! \f$\nabla_r g\f$ (the ScalarFunction face): the polarized gradient below with \f$p=(0,0,0)\f$.
    virtual rvec3_t Gradient  (const rvec3_t&) const;
    //! \f$\nabla_r[\,p(r-C)\,g(r)\,]\f$, one Cartesian component of this LMultiplet: Enzyme's reverse-mode derivative of exactly the
    //! value operator()(r) and Polarization::operator() compute (GeometryOptimizationPlan, "DERIVATIVES ARE ENZYME'S"; registered in
    //! Imp/GaussianRF_AD.C, gated against the central difference of the values in tests/M_GeometryDerivatives.C).  Every Cartesian
    //! evaluator (PG_Cart, PG_Spherical) takes its basis gradient from here; there is no hand derivative.
    rvec3_t         Gradient  (const Polarization& p, const rvec3_t& r) const;
    //! \brief THE HESSIAN-VECTOR PRODUCT \f$(\nabla_r\nabla_r\chi)\,\mathbf v\f$, \f$\chi=p(r-C)\,g(r)\f$ (GGA stage 5a, lane S 2026-11-27).
    //! It is \f$\nabla_r(\mathbf v\cdot\nabla_r\chi)\f$, the directional derivative of \c Gradient along \a v: Enzyme's FORWARD mode over the
    //! reverse-mode \c Gradient above (Imp/GaussianRF_AD.C), so it differentiates the same value leaves and there is no hand derivative.
    //! CLIENT: the GGA point-set pullback, where the density gradient's own geometry derivative needs \f$H_\chi\,\mathbf b_q\f$ at each
    //! point with \f$\mathbf b_q=\partial E/\partial\nabla\rho_q\f$ (one direction per point, so the product, never the 3x3 Hessian).
    //! Gated against the central difference of \c Gradient along \a v (tests/M_GeometryDerivatives.C).
    rvec3_t         HessianTimes(const Polarization& p, const rvec3_t& r, const rvec3_t& v) const;

private:
    rvec3_t                                    itsCenter;
    int                                        itsL;
    std::vector<std::unique_ptr<PrimGaussian>> itsPrims;
    rvec_t                                     itsCoeff;  // normalization-folded contraction coeffs
};

inline double GaussianRF::operator()(const rvec3_t& r) const
{
    double ret = 0.0;
    for (size_t i=0;i<itsPrims.size();++i) ret += itsCoeff[i]*(*itsPrims[i])(r);
    return ret;
}

} //namespace qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD  
