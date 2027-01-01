// File: Symmetry/Atom/Imp/AngularCoupling.C
module qchem.Symmetry.Atom.AngularCoupling;
import std.compat;
import qchem.Symmetry.Atom.Spherical;
import qchem.Symmetry.Atom.Internal.Wigner3j;
import qchem.Symmetry.Atom.Internal.AngularIntegrals;
import qchem.Symmetry.Atom.Internal.RelAngularIntegrals;
import qchem.Blaze;

namespace qchem::Symmetry::Atom
{
namespace
{

//! The mean over all pairs of \a pair(ma, mb).
template <class M, class F> rvec11_t MeanOverPairs(const M& as, const M& bs, const F& pair)
{
    rvec11_t Ak(0.0);
    for (const auto a : as) for (const auto b : bs) Ak+=pair(a, b);
    Ak/=(double)(as.size()*bs.size());
    return Ak;
}

//! Is the pair of lists the whole of both levels?  An empty list is a whole level; then the other one's average is over it.
bool WholeLevels(size_t numA, size_t numB, size_t fullA, size_t fullB) {return numA*numB==0 || numA*numB==fullA*fullB;}

rvec11_t DirectOrbital(int la, const ivec_t& as, int lc, const ivec_t& cs)
{
    if (WholeLevels(as.size(), cs.size(), 2*la+1, 2*lc+1)) return AngularIntegrals::Direct(la, lc);
    return MeanOverPairs(as, cs, [&](int ma, int mc) {return AngularIntegrals::Direct(la, lc, ma, mc);});
}

rvec11_t ExchangeOrbital(int la, const ivec_t& as, int lb, const ivec_t& bs)
{
    if (WholeLevels(as.size(), bs.size(), 2*la+1, 2*lb+1)) return AngularIntegrals::Exchange(la, lb);
    return MeanOverPairs(as, bs, [&](int ma, int mb) {return AngularIntegrals::Exchange(la, lb, ma, mb);});
}

rvec11_t DirectSpinor(int κa, const rvec_t& as, int κc, const rvec_t& cs)
{
    const size_t ga=size_t(2*SphericalSpinor::j(κa)+1), gc=size_t(2*SphericalSpinor::j(κc)+1);
    if (!WholeLevels(as.size(), cs.size(), ga, gc)) return MeanOverPairs(as, cs, [&](double mja, double mjc) {return RelAngularIntegrals::Direct(κa, κc, mja, mjc);});
    rvec11_t Ak=RelAngularIntegrals::Direct(κa, κc);   // the sum over both levels
    Ak/=(double)(ga*gc);
    return Ak;
}

rvec11_t ExchangeSpinor(int κa, const rvec_t& as, int κb, const rvec_t& bs)
{
    if (as.size()*bs.size()==0) return RelAngularIntegrals::Exchange(κa, κb);
    // WRONG beyond s levels, and kept as it was until step I5 (doc/IrrepDesign.md section 3): the pairs that are not zero are averaged, where all should be.
    size_t numPairs=0;
    rvec11_t Ak(0.0);
    for (const double mja : as) for (const double mjb : bs)
    {
        const rvec11_t pair=RelAngularIntegrals::Exchange(κa, κb, mja, mjb);
        if (blazem::max(blazem::abs(pair))>0.0) {Ak+=pair; ++numPairs;}
    }
    if (numPairs>0) Ak/=(double)numPairs;
    return Ak;
}

} // anonymous

// κ already holds the spin, so a label that carries it is a spinor's, and the reader of the other label refuses one of the other kind.
rvec11_t DirectCoupling(const Symmetry& a, const Symmetry& c)
{
    RequireCoupling(a); RequireCoupling(c);
    if (a.CarriesSpin() || c.CarriesSpin()) return DirectSpinor(Getκ(a), Getmjs(a), Getκ(c), Getmjs(c));
    return DirectOrbital((int)Getl(a), Getmls(a), (int)Getl(c), Getmls(c));
}

rvec11_t ExchangeCoupling(const Symmetry& a, const Symmetry& b)
{
    RequireCoupling(a); RequireCoupling(b);
    if (a.CarriesSpin() || b.CarriesSpin()) return ExchangeSpinor(Getκ(a), Getmjs(a), Getκ(b), Getmjs(b));
    return ExchangeOrbital((int)Getl(a), Getmls(a), (int)Getl(b), Getmls(b));
}

void RequireCoupling(const Symmetry& a) {Wigner3j::CheckL((int)Getl(a));}

} // namespace
