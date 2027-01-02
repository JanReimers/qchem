// File: GaussianRF.C  Implementation of the single radial type (contracted Gaussian) + the internal
// primitive helper PrimGaussian that carries the M&D integral kernels.
module;
#include <cassert>

module qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import std.compat;
import qchem.Constants;   // π
import qchem.Factorials;   // DoubleFactorial
import qchem.IntPow;   // intpow
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Internal.Hermite;   // Hermite1/2/3
import qchem.BasisSet.Gaussian.Evaluators.Internal.MnD;   // generic MnD core (RNLM, ...)
import qchem.BasisSet.Gaussian.Evaluators.Internal.MnD.Index3;   // Index3
import qchem.BasisSet.Internal.Cache2;     // Cache2, Cacheable2, Cache2_Client
import qchem.BasisSet.Internal.Cache3;     // Cache3, Cacheable3, Cache3_Client

import qchem.Structure;

namespace qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD
{
using Evaluators::Internal::MnD::RNLM;
using Evaluators::Internal::MnD::Index3;   // plain (n,l,m) Hermite index for the RNLM lookup

//#######################################################################
//
//   Charge distribution Ω + the store lookups (S5).  Every entry lives in the CALLER's PrimitiveStore, keyed by that store's CONTENT keys
//   (PrimitiveStore::KeyOf: a primitive's exact exponent, centre and L; ExponentSet S2):
//     - Ω keyed by the primitive pair (key a, key b); the Ω takes its own key from the store (NewKey) when it is built
//     - 3/4-centre RNLM keyed by the Ω's key and the third primitive's (or the second Ω's) key
//     - the 3-centre Hermite block keyed by the primitive triple
//   (The 2-centre self-RNLM is a lazy member of each Ω, not cached here.)
//
namespace
{
    // Cacheable2 wrapper so an RNLM can live in a Cache2 (RNLM itself is a low-level MnD type and
    // must not depend on the cache framework).
    struct RNLM_C2 : public Cacheable2
    {
        RNLM rnlm;
        RNLM_C2(int L, double alpha, const rvec3_t& R) : rnlm(L, alpha, R) {}
        bool   isSupported(const Cache2_Client*) const override {return false;}
        size_t RAMsize() const override {return sizeof(RNLM_C2) + rnlm.HeapBytes();}
    };
    // Cacheable3 wrapper holding the 3-centre Hermite block.
    struct H3_C3 : public Cacheable3
    {
        std::unique_ptr<Hermite3> h3;
        explicit H3_C3(Hermite3* p) : h3(p) {}
        bool   isSupported(const Cache3_Client*) const override {return false;}
        // Hermite3 is a fixed-layout by-value block (three Array4D + scalars, no heap) held off a
        // unique_ptr, so its whole size is heap -- count it, not just the ~pointer-sized wrapper.
        size_t RAMsize() const override {return sizeof(H3_C3) + sizeof(Hermite3);}
    };
}

namespace
{
    size_t KeyOf(const PrimitiveStore& store, const GData& g) {return store.KeyOf(g.α, g.R.x, g.R.y, g.R.z, g.L);}
    // The RNLM of the product Gaussian ab against c (a primitive, or a second product): its key pair, built on a miss.
    const RNLM& findRNLMKeyed(const PrimitiveStore& store, size_t kab, const GData& ab, size_t kc, const GData& c)
    {
        const Cacheable2& w = store.RNLM().get(kab, kc,
            [&ab,&c]() -> const Cacheable2*
            {
                double alpha = ab.α*c.α/(ab.α+c.α);
                return new RNLM_C2(ab.L+c.L, alpha, ab.R-c.R);
            });
        return static_cast<const RNLM_C2&>(w).rnlm;
    }
}

const Ω& findΩ(const PrimitiveStore& store, const GData& a,const GData& b)
{
    const size_t ka=KeyOf(store,a), kb=KeyOf(store,b);
    const Cacheable2& cd = store.Omega().get(ka, kb,
        [&]() -> const Cacheable2* { return new Ω(a,b,store.NewKey(),store); });
    return static_cast<const Ω&>(cd);
}

const RNLM& findRNLM(const PrimitiveStore& store, const Ω& ab, const GData& c)
{
    return findRNLMKeyed(store, ab.KeyIn(store), ab.GetGData(), KeyOf(store,c), c);
}
const RNLM& findRNLM(const PrimitiveStore& store, const Ω& ab, const Ω& cd)
{
    return findRNLMKeyed(store, ab.KeyIn(store), ab.GetGData(), cd.KeyIn(store), cd.GetGData());
}

//! findRNLM's entry built into \a out instead of a store (the same arguments, so the same numbers bit for bit): for a kernel
//! that meets each primitive quartet ONCE, where the cache is all insert and no hit (OpenWork §4: 99.4 % misses on a cold DZVP ERI4).
void BuildRNLM(const GData& ab,const GData& c, RNLM& out)
{
    double alpha = ab.α*c.α/(ab.α+c.α);
    out.Build(ab.L+c.L, alpha, ab.R-c.R);
}

// 3-centre Hermite block, cached by primitive triple.  Now that Ω lives in this module there is no
// Ω<->radial module cycle, so the block is built inline here (gc is centre C) -- no make-lambda.
const Hermite3& findH3(const PrimitiveStore& store, const PrimGaussian* ga, const PrimGaussian* gb, const PrimGaussian* gc)
{
    const size_t ka=KeyOf(store,ga->GetGData()), kb=KeyOf(store,gb->GetGData()), kc=KeyOf(store,gc->GetGData());
    const Cacheable3& w = store.H3().get(ka, kb, kc,
        [&]() -> const Cacheable3* { return new H3_C3(gc->GetH3(*ga,*gb)); });
    return *static_cast<const H3_C3&>(w).h3;
}

//--------------------------------------------------------------------------------------------------
//  Ω (charge distribution for a primitive pair) methods.
//--------------------------------------------------------------------------------------------------
Ω::~Ω() { delete itsSelfRNLM.load(); }

// 2-centre self-auxiliary: RNLM(Ltotal, ab/αₚ, AB) -- built once, owned by this Ω, published by one compare-exchange (see itsSelfRNLM).
const RNLM& Ω::SelfRNLM() const
{
    if (const RNLM* r=itsSelfRNLM.load(std::memory_order_acquire)) return *r;
    auto built=std::make_unique<const RNLM>(Ltotal, ab/αₚ, AB);
    const RNLM* published=nullptr;
    if (itsSelfRNLM.compare_exchange_strong(published, built.get(), std::memory_order_acq_rel, std::memory_order_acquire)) return *built.release();
    return *published;   // another thread published first: its build is the same numbers, ours is dropped
}

static std::vector<Polarization> MakeAllPolarizations(int Lmax)
{
    std::vector<Polarization> list;
    for (int n=0; n<=Lmax; n++)
        for (int l=0; l<=Lmax-n; l++)
            for (int m=0; m<=Lmax-n-l; m++)
                list.push_back(Polarization(n,l,m));
    return list;
}

static constexpr int theNMLMax=2*Hermite1::LMax;   // the pair of two functions at the Hermite1 table's largest L

const std::vector<Polarization>& Ω::GetNMLs(int LMax)
{
    // A cache of a pure function of fixed inputs (CLAUDE.md, mutable statics): const, and built by a C++11 thread-safe static
    // initialisation.  It was a mutable static member filled lazily by "size()==0 then push_back" in the Ω ctor and the AD routes,
    // so two threads making their first Ω together both filled it (D-MUTABLE-STATICS, 2026-11-23).
    static const std::vector<std::vector<Polarization>> theNMLs=[]
    {
        std::vector<std::vector<Polarization>> t;
        for (int L=0; L<=theNMLMax; L++) t.push_back(MakeAllPolarizations(L));
        return t;
    }();
    // Asked once per primitive pair or fill, never per element of a Hermite loop, so the bound is checked here and THROWS (an assert is
    // dead in Release: two L=6 orbitals read past the old 10-entry table).
    if (LMax<0 || LMax>theNMLMax)
        throw std::out_of_range("Ω::GetNMLs: L="+std::to_string(LMax)+" is outside the table [0,"+std::to_string(theNMLMax)+"]");
    return theNMLs[LMax];
}

// The (a,b,ab,p,AB,P,Eij) block is the GAUSSIAN PRODUCT THEOREM and now has exactly one definition --
// GaussProduct, shared with the collocation contraction kernel (user, 2026-08-27).  Ω keeps its own
// members and layout; it just stops re-deriving them.  Delegating ctor so the helper is built once.
Ω::Ω(const GData& g1,const GData& g2, size_t key, const PrimitiveStore& owner)
    : Ω(g1, g2, GaussProduct(g1.α, g1.R, g2.α, g2.R), key, owner)
{}

Ω::Ω(const GData& g1,const GData& g2,const GaussProduct& gp, size_t key, const PrimitiveStore& owner)
    : itsIndex(key)      // from the owner's counter (the same one its primitive keys come from, so an RNLM key pair never collides)
    , itsOwner(&owner)
    , Ltotal(g1.L + g2.L)
    , a     (gp.a)
    , b     (gp.b)
    , ab    (gp.ab)
    , αₚ(gp.p)
    , AB    (gp.AB)
    , P     (gp.P)
    , Eij   (gp.Eij)
    , H2    (αₚ, gp.PA, gp.PB, g1.L+1, g2.L+1)
{
}

size_t Ω::KeyIn(const PrimitiveStore& s) const
{
    if (!itsOwner->Is(s))
        throw std::logic_error("Ω::KeyIn: this primitive pair was built in another PrimitiveStore; its key means nothing in this one");
    return itsIndex;
}

// sizeof(Ω) + the Hermite2 block's heap vectors + the lazily-built 2-centre self-RNLM if present.
size_t Ω::RAMsize() const
{
    const RNLM* self=itsSelfRNLM.load(std::memory_order_acquire);
    return sizeof(Ω) + H2.HeapBytes() + (self ? sizeof(RNLM) + self->HeapBytes() : 0);
}

//#######################################################################
//
//   PrimGaussian: primitive Gaussian + M&D kernels
//

PrimGaussian::PrimGaussian(double theExponent, const rvec3_t& theCenter, int theL)
    : itsExponent(theExponent)
    , itsCenter  (theCenter)
    , itsL       (theL)
{
    if (itsExponent < 0)
    {
        throw std::domain_error("PrimGaussian: exponent "+std::to_string(itsExponent)+" is negative.  "
            "exp(-alpha r^2) with alpha<0 DIVERGES, so every integral over this primitive is infinite; "
            "the usual source is a mis-parsed basis file or a sign lost in a contraction.");
    }
    // Only an L the fixed Hermite1 table holds: a primitive past it may still be used where H1 is not asked for (an overlap), so an
    // unconditional build would refuse it.  GetH1 refuses such a primitive by name, as the lazy build did.
    if (itsL<=Hermite1::LMax) itsH1.reset(new Hermite1(itsExponent, itsL));
}

PrimGaussian::~PrimGaussian() = default;

const Hermite1& PrimGaussian::GetH1() const
{
    if (!itsH1)
        throw std::out_of_range("PrimGaussian::GetH1: L="+std::to_string(itsL)+" exceeds the fixed Hermite1 table (LMax="
                                +std::to_string(Hermite1::LMax)+")");
    return *itsH1;
}

// The 2-centre formulas (PairOverlap, PairGrad2) live inline in the module interface: the cache-free path Enzyme differentiates
// (GaussianRF::KetGradient) calls the same ones.
double PrimGaussian::Overlap2C(const PrimitiveStore& store, const PrimGaussian* a, const PrimGaussian* b,
                               const Polarization& pa, const Polarization& pb)
{
    const Ω& ab = findΩ(store, a->GetGData(), b->GetGData());
    return PairOverlap(ab.αₚ, ab.Eij, ab.H2, pa, pb);
}

double PrimGaussian::Repulsion2C(const PrimitiveStore& store, const PrimGaussian* a, const PrimGaussian* b,
                                 const Polarization& pa, const Polarization& pb)
{
    const Ω& ab = findΩ(store, a->GetGData(), b->GetGData());
    const Hermite1& H1a = a->GetH1();
    const Hermite1& H1b = b->GetH1();
    const RNLM& R = ab.SelfRNLM();
    return PairRepulsion2C(ab.ab, ab.αₚ, Ω::GetNMLs(a->GetL()), pa, pb,
                           [&](const Polarization& n){return H1a(n,pa);}, [&](const Polarization& n){return H1b(n,pb);},
                           [&R](const Polarization& n){return R(n);});
}

// <p^2>=<-nabla^2> building block (no 1/2; the Hamiltonian's).
double PrimGaussian::Grad2(const PrimitiveStore& store, const PrimGaussian* a, const PrimGaussian* b,
                           const Polarization& pa, const Polarization& pb)
{
    const Ω& ab = findΩ(store, a->GetGData(), b->GetGData());
    return PairGrad2(ab.αₚ, ab.Eij, ab.a, ab.b, ab.ab, ab.H2, pa, pb);
}

double PrimGaussian::Nuclear(const PrimitiveStore& store, const PrimGaussian* a, const PrimGaussian* b,
                             const Polarization& pa, const Polarization& pb, const Structure* cl)
{
    assert(cl);
    const Ω& ab = findΩ(store, a->GetGData(), b->GetGData());
    RNLM R;
    for (const Site& atom : cl->Sites())
        R.Add(RNLM(ab.Ltotal,ab.αₚ,ab.P-atom.R), -1.0*(atom.Z));

    return PairNuclear(ab.αₚ, ab.Eij, ab.H2, pa, pb, Ω::GetNMLs(ab.Ltotal), [&R](const Polarization& n){return R(n);});
}

// 3-centre overlap <ab|c>: the Hermite block, cached by primitive triple in the caller's store (the build
// logic stays here; findH3 just caches the result, no new/delete per call).
double PrimGaussian::Overlap3C(const PrimitiveStore& store, const PrimGaussian* ga, const PrimGaussian* gb, const PrimGaussian* gc,
                               const Polarization& pa, const Polarization& pb, const Polarization& pc)
{
    const Hermite3& H3 = findH3(store, ga, gb, gc);
    return H3(pa,pb,pc);
}
double PrimGaussian::Repulsion3C(const PrimitiveStore& store, const PrimGaussian* ga, const PrimGaussian* gb, const PrimGaussian* gc,
                                 const Polarization& pa, const Polarization& pb, const Polarization& pc)
{
    const Ω& ab(findΩ(store, ga->GetGData(), gb->GetGData()));
    return Repulsion3C(ab, findRNLM(store, ab, gc->GetGData()), gc, pa, pb, pc);
}
double PrimGaussian::Repulsion3C(const Ω& ab, const RNLM& R, const PrimGaussian* gc,
                                 const Polarization& pa, const Polarization& pb, const Polarization& pc)
{
    const Hermite1& Hc = gc->GetH1();
    return PairRepulsion3C(ab.H2, ab.αₚ, ab.Eij, gc->GetExponent(), pa, pb, pc, Ω::GetNMLs(ab.Ltotal),
                           [&](const Polarization& q){return Hc(q,pc);}, [&R](const Polarization& q){return R(q);});
}

double PrimGaussian::Lambda4C(const Ω& ab, const Ω& cd)
{
    return QuartetLambda(ab.αₚ, ab.Eij, cd.αₚ, cd.Eij);
}

double PrimGaussian::Repulsion4C(const PrimitiveStore& store, const Ω& ab, const Ω& cd,
                                 const Polarization& pa, const Polarization& pb,
                                 const Polarization& pc, const Polarization& pd)
{
    return Repulsion4C(ab, cd, findRNLM(store, ab, cd) /*M&D section 4A*/, Lambda4C(ab,cd), pa, pb, pc, pd);
}

double PrimGaussian::Repulsion4C(const Ω& ab, const Ω& cd, const RNLM& rnlm, double lambda,
                                 const Polarization& pa, const Polarization& pb,
                                 const Polarization& pc, const Polarization& pd)
{
    // The shared formula (PairRepulsion4C), the one the cache-free twin differentiates: the contributing Hermite (N,L,M) terms, each
    // component <= the bra/ket total, in the order Repulsion4CTab sums them.
    return PairRepulsion4C(ab.H2, pa, pb, cd.H2, pc, pd, lambda, [&rnlm](int n, int l, int m){ return rnlm(Index3{n,l,m}); });
}

//
//  Calculate 3 center hermite functions.  Here *this is treated as the third argument, center C.
//
Hermite3* PrimGaussian::GetH3(const PrimGaussian& g1, const PrimGaussian& g2) const
{
    const double  a = g1.itsExponent, b = g2.itsExponent, c = itsExponent;
    const rvec3_t A = g1.itsCenter,   B = g2.itsCenter,   C = itsCenter;
    const int    La = g1.itsL,       Lb = g2.itsL,       Lc = itsL;

    const ThreeCentreProduct t=MakeThreeCentreProduct(a,A,b,B,c,C);   // the one definition (the module interface)
    return new Hermite3(t.alphaQ,t.QA,t.QB,t.QC,La,Lb,Lc,t.Eabc);
}

double PrimGaussian::GetNormalization(const Polarization& p) const
{
    double s = pow(π/(2*itsExponent),1.5);
    double t = intpow(4*itsExponent,p.GetTotalL());
    double f = DoubleFactorial(2*p.n-1) * DoubleFactorial(2*p.l-1) * DoubleFactorial(2*p.m-1);
    return sqrt(t/(s*f));
}

double PrimGaussian::GetCharge(const Polarization& p) const
{
    if ((p.n%2) || (p.l%2) || (p.m%2)) return 0;
    double s = pow(π/itsExponent,1.5);
    double t = intpow(2*itsExponent,p.GetTotalL()/2);
    double f = DoubleFactorial(p.n-1) * DoubleFactorial(p.l-1) * DoubleFactorial(p.m-1);
    return s*f/t;
}

//#######################################################################
//
//   GaussianRF: the single radial function (a contraction of >=1 primitives)
//

GaussianRF::GaussianRF()
    : itsCenter(0,0,0)
    , itsL     (0)
{}

GaussianRF::GaussianRF(double theExponent, const rvec3_t& theCenter, int theL)
    : itsCenter(theCenter)
    , itsL     (theL)
{
    itsPrims.push_back(std::make_unique<PrimGaussian>(theExponent,theCenter,theL));
    itsCoeff.resize(1);
    itsCoeff[0]=1.0;
}

GaussianRF::GaussianRF(const rvec_t& coeffs, const rvec_t& exponents, const rvec3_t& theCenter, int theL)
    : itsCenter(theCenter)
    , itsL     (theL)
    , itsCoeff (coeffs)
{
    assert(coeffs.size()==exponents.size());
    for (size_t i=0;i<exponents.size();++i)
        itsPrims.push_back(std::make_unique<PrimGaussian>(exponents[i],theCenter,theL));
    // Absorb each primitive's normalization into its contraction coefficient.
    for (size_t i=0;i<itsPrims.size();++i)
        itsCoeff[i] *= itsPrims[i]->GetNormalization(Polarization(theL,0,0));
}

GaussianRF GaussianRF::FromNormedCoeffs(const rvec_t& normed, const rvec_t& exponents, const rvec3_t& Center, int L)
{
    if (normed.size()!=exponents.size())
        throw std::invalid_argument("GaussianRF::FromNormedCoeffs: "+std::to_string(normed.size())+" coefficients for "+std::to_string(exponents.size())+" exponents");
    GaussianRF r;
    r.itsCenter=Center;
    r.itsL     =L;
    r.itsCoeff =normed;
    for (size_t i=0;i<exponents.size();i++) r.itsPrims.push_back(std::make_unique<PrimGaussian>(exponents[i],Center,L));
    return r;
}

GaussianRF::~GaussianRF() {}

rvec_t GaussianRF::GetExponents() const
{
    rvec_t es(itsPrims.size());
    for (size_t i=0;i<itsPrims.size();++i) es[i]=itsPrims[i]->GetExponent();
    return es;
}

// Deep-copy the primitives (rebuilt from exponent/centre/L, so an equal copy has the SAME content key in any store, and shares its
// entries there).
GaussianRF::GaussianRF(const GaussianRF& o)
    : itsCenter(o.itsCenter)
    , itsL     (o.itsL)
    , itsCoeff (o.itsCoeff)
{
    for (auto& g:o.itsPrims)
        itsPrims.push_back(std::make_unique<PrimGaussian>(g->GetExponent(),o.itsCenter,o.itsL));
}

GaussianRF& GaussianRF::operator=(const GaussianRF& o)
{
    if (this!=&o)
    {
        itsCenter = o.itsCenter;
        itsL      = o.itsL;
        itsCoeff  = o.itsCoeff;
        itsPrims.clear();
        for (auto& g:o.itsPrims)
            itsPrims.push_back(std::make_unique<PrimGaussian>(g->GetExponent(),o.itsCenter,o.itsL));
    }
    return *this;
}

// The same radial (exponents + contraction) placed at a new centre.
GaussianRF GaussianRF::AtCenter(const rvec3_t& newCenter) const
{
    GaussianRF ret;
    ret.itsCenter = newCenter;
    ret.itsL      = itsL;
    ret.itsCoeff  = itsCoeff;
    for (auto& g:itsPrims)
        ret.itsPrims.push_back(std::make_unique<PrimGaussian>(g->GetExponent(),newCenter,itsL));
    return ret;
}

bool GaussianRF::operator==(const GaussianRF& g) const
{
    if (norm(itsCenter-g.itsCenter) >= 0.01) return false;          // same centre (0.01 a.u.)
    if (itsPrims.size()!=g.itsPrims.size()) return false;
    for (size_t i=0;i<itsPrims.size();++i)
    {
        double ea=itsPrims[i]->GetExponent(), eb=g.itsPrims[i]->GetExponent();
        if (fabs((ea-eb)/(ea+eb)*2.0) >= 0.001) return false;       // exponents within 0.1%
        if (itsCoeff[i]!=g.itsCoeff[i]) return false;
    }
    return true;
}

double GaussianRF::GetNormalization(const Polarization& p) const
{
    // Only meaningful for an uncontracted function; contracted normalization comes from the
    // self-overlap (see PGData).
    assert(itsPrims.size()==1);
    return itsPrims[0]->GetNormalization(p);
}

double GaussianRF::GetCharge(const Polarization& p) const
{
    double ret = 0.0;
    for (size_t i=0;i<itsPrims.size();++i) ret += itsCoeff[i]*itsPrims[i]->GetCharge(p);
    return ret;
}

// Centre-independent identity (L + per-primitive exponent,coeff): symmetry-equivalent LMultiplets on
// different atoms share it, so the symmetry code can match them without exposing raw exponents.
// EXACT (2026-11-12): std::to_string writes 6 fixed decimals, so an exponent below 5e-7 read "0.000000" and two radials agreeing to 6
// decimals shared an identity.  This is the radial half of every PG cache key (PGData / SphData::BasisSetID) and the SALC grouping key.
std::string GaussianRF::TypeID() const
{
    std::string key = std::to_string(itsL);
    for (size_t i=0;i<itsPrims.size();++i)
        key += ":" + KeyString(itsPrims[i]->GetExponent()) + "," + KeyString(itsCoeff[i]);
    return key;
}

// --- 2-centre: contract the primitive pairs over the matching named PrimGaussian kernel -------------
double GaussianRF::Overlap2C(const PrimitiveStore& store, rf_t& rb, po_t& pa, po_t& pb) const
{
    double s = 0.0;
    for (size_t i=0;i<itsPrims.size();++i)
        for (size_t j=0;j<rb.itsPrims.size();++j)
            s += itsCoeff[i]*rb.itsCoeff[j]
                 * PrimGaussian::Overlap2C(store, itsPrims[i].get(), rb.itsPrims[j].get(), pa, pb);
    return s;
}
double GaussianRF::Repulsion2C(const PrimitiveStore& store, rf_t& rb, po_t& pa, po_t& pb) const
{
    double s = 0.0;
    for (size_t i=0;i<itsPrims.size();++i)
        for (size_t j=0;j<rb.itsPrims.size();++j)
            s += itsCoeff[i]*rb.itsCoeff[j]
                 * PrimGaussian::Repulsion2C(store, itsPrims[i].get(), rb.itsPrims[j].get(), pa, pb);
    return s;
}
double GaussianRF::Grad2(const PrimitiveStore& store, rf_t& rb, po_t& pa, po_t& pb) const
{
    double s = 0.0;
    for (size_t i=0;i<itsPrims.size();++i)
        for (size_t j=0;j<rb.itsPrims.size();++j)
            s += itsCoeff[i]*rb.itsCoeff[j]
                 * PrimGaussian::Grad2(store, itsPrims[i].get(), rb.itsPrims[j].get(), pa, pb);
    return s;
}
double GaussianRF::Nuclear(const PrimitiveStore& store, rf_t& rb, po_t& pa, po_t& pb, const Structure* cl) const
{
    double s = 0.0;
    for (size_t i=0;i<itsPrims.size();++i)
        for (size_t j=0;j<rb.itsPrims.size();++j)
            s += itsCoeff[i]*rb.itsCoeff[j]
                 * PrimGaussian::Nuclear(store, itsPrims[i].get(), rb.itsPrims[j].get(), pa, pb, cl);
    return s;
}

// --- the component blocks with the ket's primitives placed at B ---
void GaussianRF::TwoCentreBlockAt(TwoCentre K, rf_t& rb, const rvec3_t& B, const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                                  std::vector<double>& scratch, double* out) const
{
    if (K==TwoCentre::Repulsion) throw std::invalid_argument("GaussianRF::TwoCentreBlockAt: the overlap and Grad2 only");
    const bool grad = K==TwoCentre::Grad2;
    const int La=itsL+grad, Lb=rb.itsL+grad;   // one order up for <p^2>
    scratch.resize(Hermite2::StorageSize(La,Lb));
    std::fill(out, out+na*nb, 0.0);
    for (size_t i=0;i<itsPrims.size();++i)
        for (size_t j=0;j<rb.itsPrims.size();++j)
        {
            const GaussProduct ab(itsPrims[i]->GetExponent(), itsCenter, rb.itsPrims[j]->GetExponent(), B);
            const Hermite2 H2(ab.p, ab.PA, ab.PB, La, Lb, scratch.data());
            const double c=itsCoeff[i]*rb.itsCoeff[j];
            double* o=out;
            for (size_t p=0;p<na;p++) for (size_t q=0;q<nb;q++)
                *o++ += c*(grad ? PairGrad2(ab.p, ab.Eij, ab.a, ab.b, ab.ab, H2, pa[p], pb[q]) : PairOverlap(ab.p, ab.Eij, H2, pa[p], pb[q]));
        }
}
void GaussianRF::NuclearBlockAt(const Structure& nuclei, rf_t& rb, const rvec3_t& B, const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                                std::vector<double>& scratch, double* out) const
{
    scratch.resize(Hermite2::StorageSize(itsL,rb.itsL));
    std::fill(out, out+na*nb, 0.0);
    const int Ltotal=itsL+rb.itsL;
    const std::vector<Polarization>& NLMs=Ω::GetNMLs(Ltotal);
    RNLM one;   // rebuilt per nucleus
    for (size_t i=0;i<itsPrims.size();++i)
        for (size_t j=0;j<rb.itsPrims.size();++j)
        {
            const GaussProduct ab(itsPrims[i]->GetExponent(), itsCenter, rb.itsPrims[j]->GetExponent(), B);
            const Hermite2 H2(ab.p, ab.PA, ab.PB, itsL, rb.itsL, scratch.data());
            RNLM R;
            for (const Site& atom : nuclei.Sites())
            {
                one.Build(Ltotal, ab.p, ab.P-atom.R);
                R.Add(one, -1.0*atom.Z);
            }
            const double c=itsCoeff[i]*rb.itsCoeff[j];
            double* o=out;
            for (size_t p=0;p<na;p++) for (size_t q=0;q<nb;q++)
                *o++ += c*PairNuclear(ab.p, ab.Eij, H2, pa[p], pb[q], NLMs, [&R](const Polarization& n){return R(n);});
        }
}

// --- 3-centre <ab|c> (this is centre C) -------------------------------------------------------------
double GaussianRF::Overlap3C(const PrimitiveStore& store, rf_t& ra, rf_t& rb, po_t& pa, po_t& pb, po_t& pc) const
{
    double s = 0.0;
    for (size_t i=0;i<ra.itsPrims.size();++i)
        for (size_t j=0;j<rb.itsPrims.size();++j)
            for (size_t k=0;k<itsPrims.size();++k)
                s += ra.itsCoeff[i]*rb.itsCoeff[j]*itsCoeff[k]
                     * PrimGaussian::Overlap3C(store, ra.itsPrims[i].get(), rb.itsPrims[j].get(), itsPrims[k].get(),
                                               pa, pb, pc);
    return s;
}
double GaussianRF::Repulsion3C(const PrimitiveStore& store, rf_t& ra, rf_t& rb, po_t& pa, po_t& pb, po_t& pc) const
{
    double s = 0.0;
    for (size_t i=0;i<ra.itsPrims.size();++i)
        for (size_t j=0;j<rb.itsPrims.size();++j)
            for (size_t k=0;k<itsPrims.size();++k)
                s += ra.itsCoeff[i]*rb.itsCoeff[j]*itsCoeff[k]
                     * PrimGaussian::Repulsion3C(store, ra.itsPrims[i].get(), rb.itsPrims[j].get(), itsPrims[k].get(),
                                                 pa, pb, pc);
    return s;
}

// --- 4-centre (ab|cd) (this is centre D) ------------------------------------------------------------
double GaussianRF::Repulsion4C(const PrimitiveStore& store, rf_t& ra, rf_t& rb, rf_t& rc, po_t& pa, po_t& pb, po_t& pc, po_t& pd) const
{
    const size_t ni=ra.itsPrims.size(), nj=rb.itsPrims.size(),
                 nk=rc.itsPrims.size(), nl=itsPrims.size();
    // Hoist the Ω (charge-distribution) lookups out of the inner contraction: ab is constant across the
    // (k,l) loop and the cd table is reused across every (i,j), so findΩ runs ni*nj+nk*nl times instead of
    // ni*nj*nk*nl (each is a cached red-black-tree lookup).  This holds nk*nl live Ω borrows at once, which is safe because a
    // PrimitiveStore never evicts (S5).
    std::vector<const Ω*> cdΩ(nk*nl);
    for (size_t k=0;k<nk;++k)
        for (size_t l=0;l<nl;++l)
            cdΩ[k*nl+l] = &findΩ(store, rc.itsPrims[k]->GetGData(), itsPrims[l]->GetGData());

    double s = 0.0;
    for (size_t i=0;i<ni;++i)
        for (size_t j=0;j<nj;++j)
        {
            const Ω& ab = findΩ(store, ra.itsPrims[i]->GetGData(), rb.itsPrims[j]->GetGData());
            const double cij = ra.itsCoeff[i]*rb.itsCoeff[j];
            for (size_t k=0;k<nk;++k)
                for (size_t l=0;l<nl;++l)
                    s += cij*rc.itsCoeff[k]*itsCoeff[l]
                         * PrimGaussian::Repulsion4C(store, ab, *cdΩ[k*nl+l], pa, pb, pc, pd);
        }
    return s;
}

double PrimGaussian::Repulsion4CTab(const double* habT, const Polarization& Pab, const double* hcdT, const Polarization& Pcd,
                                    const RNLM& rnlm, double lambda)
{
    // rnlm(i,j,k) read through the triangle's layout, its offset built up layer -> row -> element as the loops advance instead of from
    // scratch per term (that arithmetic was ~19 % of a cold DZVP ERI4, OpenWork §4): the same element, the same order, the same sum.
    using qchem::BasisSet::Gaussian::Evaluators::Internal::MnD::Triangle3D;
    const Triangle3D& T=rnlm.Table();
    const double* R=T.Data();
    const int N=T.MaxSum();
    double s = 0.0;
    size_t ia=0;
    for (int an=0; an<=Pab.n; ++an)
     for (int al=0; al<=Pab.l; ++al)
      for (int am=0; am<=Pab.m; ++am)
      {
          const double hab = habT[ia++];
          if (hab==0.0) continue;
          size_t ic=0;
          for (int cn=0; cn<=Pcd.n; ++cn)
          {
           const int xi=N-(an+cn);                    // the layer's remaining sum
           const double* Ri=R+Triangle3D::Layer(xi);
           for (int cl=0; cl<=Pcd.l; ++cl)
           {
            const int xj=xi-(al+cl);
            const double* Rij=Ri+Triangle3D::Row(xj);
            for (int cm=0; cm<=Pcd.m; ++cm)
            {
                const double hcd = hcdT[ic++];
                if (hcd==0.0) continue;
                const double r = Rij[xj-(am+cm)];
                if (r!=0.0)
                {
                    const double sign = ((cn+cl+cm)&1) ? -1.0 : 1.0;   // (-1)^(total of the cd term)
                    s += hab*hcd*r*sign;
                }
            }
           }
          }
      }
    return s*lambda;
}

namespace
{
//! One primitive pair's Hermite expansion coefficients H2(N; p1[a], p2[b]) for every component pair (a, b), each over the Hermite triples
//! of p1[a] + p2[b] in Repulsion4C's (n, l, m) order: off[a*n2+b] indexes h, sum[a*n2+b] is the pair's total polarization.
struct HermiteTable
{
    std::vector<double>       h;
    std::vector<size_t>       off;
    std::vector<Polarization> sum;
};
void BuildHermiteTable(const Ω& w, const Polarization* p1, size_t n1, const Polarization* p2, size_t n2, HermiteTable& t)
{
    t.h.clear(); t.off.assign(n1*n2, 0); t.sum.clear(); t.sum.reserve(n1*n2);
    for (size_t a=0;a<n1;a++)
        for (size_t b=0;b<n2;b++)
        {
            const Polarization P=p1[a]+p2[b];
            t.off[a*n2+b]=t.h.size();
            t.sum.push_back(P);
            for (int n=0;n<=P.n;++n) for (int l=0;l<=P.l;++l) for (int m=0;m<=P.m;++m)
                t.h.push_back(w.H2(Polarization(n,l,m), p1[a], p2[b]));
        }
}
}

void GaussianRF::Repulsion4CBlock(const PrimitiveStore& store, rf_t& ra, rf_t& rb, rf_t& rc, const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                                  const Polarization* pc, size_t nc, const Polarization* pd, size_t nd, double* out) const
{
    const GaussianRF *A=&ra, *B=&rb, *C=&rc, *D=this;
    Repulsion4CGroupBlock(store, &A,1, &B,1, &C,1, &D,1, pa,na, pb,nb, pc,nc, pd,nd, out);
}

bool GaussianRF::SharesPrimitivesWith(const GaussianRF& o) const
{
    if (itsL!=o.itsL || itsPrims.size()!=o.itsPrims.size()) return false;
    for (size_t i=0;i<itsPrims.size();++i)
    {
        // EXACT content, as a store's key compares it (PrimitiveStore::KeyOf): the same exponent and centre bit for bit (the L is the
        // radial's, compared above).
        const PrimGaussian &p=*itsPrims[i], &q=*o.itsPrims[i];
        if (p.GetExponent()!=q.GetExponent() || p.GetCenter().x!=q.GetCenter().x || p.GetCenter().y!=q.GetCenter().y
         || p.GetCenter().z!=q.GetCenter().z || p.GetL()!=q.GetL()) return false;
    }
    return true;
}

namespace
{
//! A group slot's members must share their primitives: the kernels read the primitives off member 0 for all of them.
void RequireSharedPrimitives(const GaussianRF* const* r, size_t m, const char* slot)
{
    if (m==0) throw std::invalid_argument(std::string("GaussianRF group block: slot ")+slot+" has no members");
    for (size_t i=1;i<m;i++)
        if (!r[0]->SharesPrimitivesWith(*r[i]))
            throw std::invalid_argument(std::string("GaussianRF group block: the members of slot ")+slot+" do not share their primitives");
}
}

void GaussianRF::Repulsion4CGroupBlock(const PrimitiveStore& store, const GaussianRF* const* ra, size_t ma, const GaussianRF* const* rb, size_t mb,
                                       const GaussianRF* const* rc, size_t mc, const GaussianRF* const* rd, size_t md,
                                       const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                                       const Polarization* pc, size_t nc, const Polarization* pd, size_t nd, double* out)
{
    RequireSharedPrimitives(ra,ma,"a"); RequireSharedPrimitives(rb,mb,"b"); RequireSharedPrimitives(rc,mc,"c"); RequireSharedPrimitives(rd,md,"d");
    // The Ω borrows as Repulsion4C hoists them (a store never evicts, so they stay alive for this call).
    const PrimitivePairTable abΩ=PairTable(store, *ra[0], *rb[0]), cdΩ=PairTable(store, *rc[0], *rd[0]);
    Repulsion4CGroupBlock(ra,ma, rb,mb, rc,mc, rd,md, pa,na, pb,nb, pc,nc, pd,nd, abΩ, cdΩ, out);
}

PrimitivePairTable GaussianRF::PairTable(const PrimitiveStore& store, const GaussianRF& a, const GaussianRF& b)
{
    PrimitivePairTable p;
    std::vector<const Ω*>& t=p.itsΩ;
    t.resize(a.itsPrims.size()*b.itsPrims.size());
    for (size_t i=0;i<a.itsPrims.size();++i)
        for (size_t j=0;j<b.itsPrims.size();++j)
            t[i*b.itsPrims.size()+j] = &findΩ(store, a.itsPrims[i]->GetGData(), b.itsPrims[j]->GetGData());
    return p;
}

void GaussianRF::Repulsion4CGroupBlock(const GaussianRF* const* ra, size_t ma, const GaussianRF* const* rb, size_t mb,
                                       const GaussianRF* const* rc, size_t mc, const GaussianRF* const* rd, size_t md,
                                       const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                                       const Polarization* pc, size_t nc, const Polarization* pd, size_t nd,
                                       const PrimitivePairTable& abT, const PrimitivePairTable& cdT_, double* out)
{
    // WORKER-SAFE: no store below -- the Ω come in, the RNLM is a scratch, the Hermite tables are locals.
    const GaussianRF &A=*ra[0], &B=*rb[0], &C=*rc[0], &D=*rd[0];   // the primitives, shared by every member of the slot
    const size_t ni=A.itsPrims.size(), nj=B.itsPrims.size(),
                 nk=C.itsPrims.size(), nl=D.itsPrims.size();
    if (abT.itsΩ.size()!=ni*nj || cdT_.itsΩ.size()!=nk*nl)
        throw std::invalid_argument("GaussianRF::Repulsion4CGroupBlock: a PrimitivePairTable is not the slots' primitive pairs");
    const Ω* const* abΩ=abT.itsΩ.data();
    const Ω* const* cdΩ=cdT_.itsΩ.data();
    const size_t n=na*nb*nc*nd, M=ma*mb*mc*md;
    for (size_t q=0;q<M*n;q++) out[q]=0.0;
    std::vector<HermiteTable> cdH(nk*nl);   // the cd side's Hermite tables, ONCE per primitive pair (not per ab primitive pair)
    for (size_t k=0;k<nk;++k)
        for (size_t l=0;l<nl;++l)
            BuildHermiteTable(*cdΩ[k*nl+l], pc, nc, pd, nd, cdH[k*nl+l]);
    HermiteTable abH;
    RNLM rnlm;                  // scratch, rebuilt per primitive quartet: each is met once here, so a store would only insert
    std::vector<double> t(n);   // one primitive quartet's integrals, every component quartet: computed ONCE for all members
    for (size_t i=0;i<ni;++i)
        for (size_t j=0;j<nj;++j)
        {
            const Ω& ab = *abΩ[i*nj+j];
            BuildHermiteTable(ab, pa, na, pb, nb, abH);   // ONCE per ab primitive pair
            for (size_t k=0;k<nk;++k)
                for (size_t l=0;l<nl;++l)
                {
                    const Ω& cd=*cdΩ[k*nl+l];
                    const HermiteTable& cdT=cdH[k*nl+l];
                    BuildRNLM(ab.GetGData(), cd.GetGData(), rnlm);   // ONCE per primitive quartet
                    const double lambda=PrimGaussian::Lambda4C(ab,cd);
                    size_t q=0;
                    for (size_t a=0;a<na;a++) for (size_t b=0;b<nb;b++)
                    {
                        const size_t ab_=a*nb+b;
                        for (size_t c=0;c<nc;c++) for (size_t d=0;d<nd;d++,q++)
                        {
                            const size_t cd_=c*nd+d;
                            t[q] = PrimGaussian::Repulsion4CTab(&abH.h[abH.off[ab_]], abH.sum[ab_], &cdT.h[cdT.off[cd_]], cdT.sum[cd_], rnlm, lambda);
                        }
                    }
                    // Contract into every member quartet: pref is the per-LMultiplet kernel's coefficient product, in its association order.
                    double* o=out;
                    for (size_t ia=0;ia<ma;ia++) for (size_t ib=0;ib<mb;ib++)
                    {
                        const double cij = ra[ia]->itsCoeff[i]*rb[ib]->itsCoeff[j];
                        for (size_t ic=0;ic<mc;ic++) for (size_t id=0;id<md;id++, o+=n)
                        {
                            const double pref=cij*rc[ic]->itsCoeff[k]*rd[id]->itsCoeff[l];
                            for (size_t q2=0;q2<n;q2++) o[q2] += pref * t[q2];
                        }
                    }
                }
        }
}

void GaussianRF::Repulsion2CGroupBlock(const GaussianRF* const* ra, size_t ma, const GaussianRF* const* rb, size_t mb,
                                       const Polarization* pa, size_t na, const Polarization* pb, size_t nb, double* out)
{
    RequireSharedPrimitives(ra,ma,"a"); RequireSharedPrimitives(rb,mb,"b");
    const GaussianRF &A=*ra[0], &B=*rb[0];   // the primitives, shared by every member of the slot
    const rvec3_t AB=A.itsCenter-B.itsCenter;
    const bool oneCentre = AB.x==0.0 && AB.y==0.0 && AB.z==0.0;
    const auto unlikeParity=[](const Polarization& a, const Polarization& b) {return (a.n+b.n)%2 || (a.l+b.l)%2 || (a.m+b.m)%2;};
    const size_t n=na*nb;
    for (size_t q=0;q<ma*mb*n;++q) out[q]=0.0;
    const std::vector<Polarization>& NLMs=Ω::GetNMLs(A.itsL);
    RNLM R;   // scratch, rebuilt per primitive pair
    std::vector<double> RR(NLMs.size());
    std::vector<double> t(n);          // one primitive pair's integrals, every component pair: computed ONCE for all members
    std::vector<double> half(mb*n);    // one primitive of a against every contracted member of b
    for (size_t i=0;i<A.itsPrims.size();++i)
    {
        std::ranges::fill(half,0.0);
        for (size_t j=0;j<B.itsPrims.size();++j)
        {
            const Hermite1& Ha=A.itsPrims[i]->GetH1();
            const Hermite1& Hb=B.itsPrims[j]->GetH1();
            const GaussProduct ab(A.itsPrims[i]->GetExponent(), A.itsCenter, B.itsPrims[j]->GetExponent(), B.itsCenter);
            R.Build(A.itsL+B.itsL, ab.ab/ab.p, AB);                       // as Ω::SelfRNLM
            // PairRepulsion2C's two sums, the ket's done once for every bra component.  A Hermite1 coefficient of unlike parity is zero, so
            // each axis steps by 2.
            for (size_t b=0;b<nb;++b)
            {
                const Polarization& q=pb[b];
                // the sign is the COMPONENT's: an SP block's radial (L = 1) carries an s component too
                const double factor=PairRepulsion2CFactor(ab.ab, ab.p, q.GetTotalL());
                for (size_t k=0;k<NLMs.size();++k)
                {
                    RR[k]=0.0;
                    if (oneCentre && unlikeParity(NLMs[k],q)) continue;   // R of an odd order at AB=0
                    for (int nn=q.n%2; nn<=q.n; nn+=2) for (int l=q.l%2; l<=q.l; l+=2) for (int m=q.m%2; m<=q.m; m+=2)
                    {
                        const Polarization N(nn,l,m);
                        RR[k]+=Hb(N,q)*R(NLMs[k]+N);
                    }
                }
                for (size_t a=0;a<na;++a)
                {
                    double s=0.0;
                    if (!(oneCentre && unlikeParity(pa[a],q)))
                        for (size_t k=0;k<NLMs.size();++k)
                            if (!(NLMs[k]>pa[a]) && !unlikeParity(NLMs[k],pa[a])) s+=Ha(NLMs[k],pa[a])*RR[k];
                    t[a*nb+b]=factor*s;
                }
            }
            for (size_t ib=0;ib<mb;ib++)
            {
                const double cb=rb[ib]->itsCoeff[j];
                for (size_t q=0;q<n;q++) half[ib*n+q]+=cb*t[q];
            }
        }
        for (size_t ia=0;ia<ma;ia++)
        {
            const double ca=ra[ia]->itsCoeff[i];
            for (size_t q=0;q<mb*n;q++) out[ia*mb*n+q]+=ca*half[q];
        }
    }
}

// --- 3-centre group blocks: per primitive triple the lookups and the component integrals ONCE, contracted into every member ---------
void GaussianRF::Repulsion3CGroupBlock(const PrimitiveStore& store, const GaussianRF* const* ra, size_t ma, const GaussianRF* const* rb, size_t mb,
                                       const GaussianRF* const* rc, size_t mc,
                                       const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                                       const Polarization* pc, size_t nc, double* out)
{
    RequireSharedPrimitives(ra,ma,"a"); RequireSharedPrimitives(rb,mb,"b"); RequireSharedPrimitives(rc,mc,"c");
    Repulsion3CGroupBlock(ra,ma, rb,mb, rc,mc, pa,na, pb,nb, pc,nc, PairTable(store, *ra[0], *rb[0]), out);
}
void GaussianRF::Repulsion3CGroupBlock(const GaussianRF* const* ra, size_t ma, const GaussianRF* const* rb, size_t mb,
                                       const GaussianRF* const* rc, size_t mc,
                                       const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                                       const Polarization* pc, size_t nc, const PrimitivePairTable& abT, double* out)
{
    // WORKER-SAFE: the Ω come in, the RNLM is a scratch.
    const GaussianRF &A=*ra[0], &B=*rb[0], &C=*rc[0];
    const size_t ni=A.itsPrims.size(), nj=B.itsPrims.size(), nk=C.itsPrims.size();
    if (abT.itsΩ.size()!=ni*nj)
        throw std::invalid_argument("GaussianRF::Repulsion3CGroupBlock: the PrimitivePairTable is not slots a and b's primitive pairs");
    const size_t n=na*nb*nc, M=ma*mb*mc;
    for (size_t q=0;q<M*n;q++) out[q]=0.0;
    std::vector<double> t(n);
    std::vector<double> V;     // c's side, Repulsion3CContractR at every nlm of the pair, per c component: ONCE per (triple, pc), not per (pa, pb)
    std::vector<double> fac(nc);
    RNLM R;   // scratch, rebuilt per primitive triple (each is met once here: a store would only insert)
    for (size_t i=0;i<ni;++i)
        for (size_t j=0;j<nj;++j)
        {
            const Ω& ab=*abT.itsΩ[i*nj+j];                                                   // ONCE per ab primitive pair
            const std::vector<Polarization>& NLMs=Ω::GetNMLs(ab.Ltotal);
            const size_t nN=NLMs.size();
            V.resize(nN*nc);
            for (size_t k=0;k<nk;++k)
            {
                const PrimGaussian* gc=C.itsPrims[k].get();
                BuildRNLM(ab.GetGData(), gc->GetGData(), R);                                 // ONCE per primitive triple
                const Hermite1& Hc=gc->GetH1();
                // THE HOIST (lane S L3, 2026-12-10): c's contraction is the same for every (pa, pb); the pair side reads it back.  Every
                // value is PrimGaussian::Repulsion3C's, bit for bit (PairRepulsion3CDot: the same summands in the same order).
                for (size_t c=0;c<nc;c++)
                {
                    fac[c]=Repulsion3CFactor(ab.αₚ, gc->GetExponent(), pc[c]);
                    for (size_t u=0;u<nN;u++)
                        V[c*nN+u]=Repulsion3CContractR(NLMs[u], pc[c], [&](const Polarization& q){return Hc(q,pc[c]);},
                                                       [&R](const Polarization& q){return R(q);});
                }
                size_t q=0;
                for (size_t a=0;a<na;a++) for (size_t b=0;b<nb;b++) for (size_t c=0;c<nc;c++,q++)
                {
                    const double* Vc=V.data()+c*nN;
                    t[q]=PairRepulsion3CDot(ab.H2, ab.Eij, fac[c], pa[a], pb[b], NLMs, [Vc](size_t u){return Vc[u];});
                }
                double* o=out;
                for (size_t ia=0;ia<ma;ia++) for (size_t ib=0;ib<mb;ib++) for (size_t ic=0;ic<mc;ic++, o+=n)
                {
                    const double pref=ra[ia]->itsCoeff[i]*rb[ib]->itsCoeff[j]*rc[ic]->itsCoeff[k];   // Repulsion3C's product, its order
                    for (size_t q2=0;q2<n;q2++) o[q2] += pref * t[q2];
                }
            }
        }
}
void GaussianRF::PointCoulombGroupBlock(const GaussianRF* const* ra, size_t ma, const GaussianRF* const* rb, size_t mb,
                                        const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                                        const PrimitivePairTable& abT, const rvec3_t& r, RNLM& R, std::vector<double>& t, double* out)
{
    const GaussianRF &A=*ra[0], &B=*rb[0];
    const size_t ni=A.itsPrims.size(), nj=B.itsPrims.size();
    if (abT.itsΩ.size()!=ni*nj)
        throw std::invalid_argument("GaussianRF::PointCoulombGroupBlock: the PrimitivePairTable is not slots a and b's primitive pairs");
    const size_t n=na*nb, M=ma*mb;
    for (size_t q=0;q<M*n;q++) out[q]=0.0;
    t.resize(n);
    for (size_t i=0;i<ni;++i)
        for (size_t j=0;j<nj;++j)
        {
            const Ω& ab=*abT.itsΩ[i*nj+j];
            R.Build(ab.Ltotal, ab.αₚ, ab.P-r);   // ONCE per primitive pair and point: Nuclear's table for one unit charge at r
            const std::vector<Polarization>& NLMs=Ω::GetNMLs(ab.Ltotal);
            size_t q=0;
            for (size_t a=0;a<na;a++) for (size_t b=0;b<nb;b++,q++)
                t[q]=PairNuclear(ab.αₚ, ab.Eij, ab.H2, pa[a], pb[b], NLMs, [&R](const Polarization& nlm){return R(nlm);});
            double* o=out;
            for (size_t ia=0;ia<ma;ia++) for (size_t ib=0;ib<mb;ib++, o+=n)
            {
                const double pref=ra[ia]->itsCoeff[i]*rb[ib]->itsCoeff[j];   // Nuclear's product, its order
                for (size_t q2=0;q2<n;q2++) o[q2] += pref * t[q2];
            }
        }
}
void GaussianRF::Overlap3CGroupBlock(const GaussianRF* const* ra, size_t ma, const GaussianRF* const* rb, size_t mb,
                                     const GaussianRF* const* rc, size_t mc,
                                     const Polarization* pa, size_t na, const Polarization* pb, size_t nb,
                                     const Polarization* pc, size_t nc, double* out)
{
    RequireSharedPrimitives(ra,ma,"a"); RequireSharedPrimitives(rb,mb,"b"); RequireSharedPrimitives(rc,mc,"c");
    const GaussianRF &A=*ra[0], &B=*rb[0], &C=*rc[0];
    const size_t ni=A.itsPrims.size(), nj=B.itsPrims.size(), nk=C.itsPrims.size();
    const size_t n=na*nb*nc, M=ma*mb*mc;
    for (size_t q=0;q<M*n;q++) out[q]=0.0;
    std::vector<double> t(n);
    for (size_t i=0;i<ni;++i)
        for (size_t j=0;j<nj;++j)
            for (size_t k=0;k<nk;++k)
            {
                // ONCE per primitive triple, built here rather than in a store (worker-safe; the same construction, the same bits)
                const std::unique_ptr<const Hermite3> h3(C.itsPrims[k]->GetH3(*A.itsPrims[i], *B.itsPrims[j]));
                const Hermite3& H3=*h3;
                size_t q=0;
                for (size_t a=0;a<na;a++) for (size_t b=0;b<nb;b++) for (size_t c=0;c<nc;c++,q++)
                    t[q]=H3(pa[a],pb[b],pc[c]);
                double* o=out;
                for (size_t ia=0;ia<ma;ia++) for (size_t ib=0;ib<mb;ib++) for (size_t ic=0;ic<mc;ic++, o+=n)
                {
                    const double pref=ra[ia]->itsCoeff[i]*rb[ib]->itsCoeff[j]*rc[ic]->itsCoeff[k];   // Overlap3C's product, its order
                    for (size_t q2=0;q2<n;q2++) o[q2] += pref * t[q2];
                }
            }
}

namespace
{
//! An ExponentSet slot's members must sit on one centre and one exponent vector (any l): the kernel reads them off member 0.
void RequireOneExponentSet(const GaussianRF* const* r, size_t m, const char* slot)
{
    if (m==0) throw std::invalid_argument(std::string("GaussianRF::Overlap3CSetBlock: slot ")+slot+" has no members");
    const rvec_t e0=r[0]->GetExponents();
    const rvec3_t c0=r[0]->GetCenter();
    for (size_t i=1;i<m;i++)
    {
        const rvec_t e=r[i]->GetExponents();
        const rvec3_t c=r[i]->GetCenter();
        bool same = e.size()==e0.size() && c.x==c0.x && c.y==c0.y && c.z==c0.z;
        for (size_t k=0; same && k<e.size(); k++) same = e[k]==e0[k];
        if (!same) throw std::invalid_argument(std::string("GaussianRF::Overlap3CSetBlock: the members of slot ")+slot
                                               +" are not one ExponentSet (one centre, one exponent vector)");
    }
}
}
size_t GaussianRF::Overlap3CSetBlock(const GaussianRF* const* ra, const Polarization* const* pa, const size_t* na, size_t ma,
                                   const GaussianRF* const* rb, const Polarization* const* pb, const size_t* nb, size_t mb,
                                   const GaussianRF& rc, const Polarization* pc, const double* wc, size_t nc, double* out)
{
    RequireOneExponentSet(ra,ma,"a"); RequireOneExponentSet(rb,mb,"b");
    int La=0, Lb=0;
    size_t NB=0;
    for (size_t ia=0;ia<ma;ia++) La=std::max(La,ra[ia]->itsL);
    for (size_t ib=0;ib<mb;ib++) { Lb=std::max(Lb,rb[ib]->itsL); NB+=nb[ib]; }
    const GaussianRF &A=*ra[0], &B=*rb[0];
    size_t builds=0;
    for (size_t ip=0;ip<A.itsPrims.size();++ip)
        for (size_t jp=0;jp<B.itsPrims.size();++jp)
            for (size_t k=0;k<rc.itsPrims.size();++k)
            {
                const PrimGaussian &ga=*A.itsPrims[ip], &gb=*B.itsPrims[jp], &gc=*rc.itsPrims[k];
                const ThreeCentreProduct t=MakeThreeCentreProduct(ga.GetExponent(),ga.GetCenter(),gb.GetExponent(),gb.GetCenter(),
                                                                  gc.GetExponent(),gc.GetCenter());   // GetH3's construction
                const Hermite3 H3(t.alphaQ,t.QA,t.QB,t.QC,La,Lb,rc.itsL,t.Eabc);                  // ONCE for the whole set pair
                ++builds;
                const double ck=rc.itsCoeff[k];
                size_t fa=0;
                for (size_t ia=0;ia<ma;ia++)
                {
                    const double ca=ra[ia]->itsCoeff[ip]*ck;
                    for (size_t a=0;a<na[ia];a++)
                    {
                        double* row=out+(fa+a)*NB;
                        size_t fb=0;
                        for (size_t ib=0;ib<mb;ib++)
                        {
                            const double cab=ca*rb[ib]->itsCoeff[jp];
                            for (size_t b=0;b<nb[ib];b++)
                            {
                                double v=0.0;
                                for (size_t q=0;q<nc;q++) v+=wc[q]*H3(pa[ia][a],pb[ib][b],pc[q]);
                                row[fb+b]+=cab*v;
                            }
                            fb+=nb[ib];
                        }
                    }
                    fa+=na[ia];
                }
            }
    return builds;
}

} //namespace qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD
