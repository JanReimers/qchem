// File: Symmetry/Atom/Internal/Imp/SphericalQNs.C  The concrete atomic (spherical / Dirac-spinor) symmetry containers.
//
// Implementations of the four m-resolved / m-degenerate angular-symmetry quantum-number carriers that the
// `qchem.Symmetry.Atom.Internal.SphericalQNs` module exports (all constructed via the Factory):
//   Yl    -- non-magnetic (m-degenerate) spherical harmonic Y_l                (l)
//   Ylm   -- m-resolved spherical harmonics                                    (l + a set of m_l)
//   Omega-kappa      -- non-magnetic Dirac spinor                              (kappa)
//   Omega-kappa-mj   -- m_j-resolved Dirac spinor                              (kappa + a set of m_j)
// Each is pure quantum-number storage: SequenceIndex() is just an ordering/caching key, GetLabel() the label.
// (Merged from the former Yl.C / Ylm.C / Okmj.C -- three impl units of one module.)
module;
#include <cassert>
module qchem.Symmetry.Atom.Internal.SphericalQNs;
import std.compat;
import qchem.Symmetry.Internal.Labels;   // LLabel / JLabel
import qchem.Blaze;             // iterating an ivec_t / rvec_t

namespace qchem::Symmetry::Atom::Internal
{

//================================================================================================
// Yl -- m-degenerate spherical harmonic symmetry (l only).
//================================================================================================
std::string Yl::GetLabel() const {return std::string(LLabel(static_cast<int>(itsL)));}

//================================================================================================
// Ylm -- m-resolved spherical harmonics (l + a set of m_l).
//================================================================================================
Ylm::Ylm(size_t l, const ivec_t& _mls)
: itsL(l), mls(_mls)
{
    assert(mls.size()>0);
};

//! The index of a SUBSET of an l or κ manifold's m values, one-to-one over manifolds and subsets: the manifold, then the number of members, then one bit
//! per member (its place in the manifold, of which there are at most 32).
static size_t SubsetIndex(size_t manifold, size_t members, uint32_t places) {return (manifold<<40) | (members<<32) | places;}

size_t Ylm::SequenceIndex() const //Used for op<
{
    uint32_t places=0;
    for (int m : mls) places|=1u<<(m+int(itsL));
    return SubsetIndex(itsL+1, mls.size(), places);   // l+1: after every Yl index
}

size_t Ylm::GetDegeneracy() const
{
    return mls.size();
}

std::string Ylm::GetLabel() const
{
    std::string s=std::format("{} ", LLabel(static_cast<int>(itsL)));
    if (mls.size()==2*itsL+1) return s;   // every m: the l letter alone
    s+="{";
    for (int ml:mls) s+=std::format("{} ", ml);
    return s+"}";
}

//================================================================================================
// Omega-kappa -- m-degenerate Dirac spinor (kappa only).
//================================================================================================
Ωκ::Ωκ(int _κ) : κ(_κ)
{
    assert(abs(κ)<10);
};

size_t Ωκ::SequenceIndex() const //Used for op<
{
    assert(size_t(abs(κ))<=LMax+1);
    return κ+int(LMax)+1;
}

size_t Ωκ::GetDegeneracy() const
{
    return Getj()+0.5; //!< \f$(2j+1)/2\f$ -- the degeneracy of one spin state of the NLManifold.
}

static std::string SpinorLabel(int l, double j, int κ) {return std::format("{}{} κ={:>2}", LLabel(l), JLabel(static_cast<int>(std::lround(2.0*j))), κ);}

std::string Ωκ::GetLabel() const {return SpinorLabel(static_cast<int>(Getl()), Getj(), κ);}

//================================================================================================
// Omega-kappa-mj -- m_j-resolved Dirac spinor (kappa + a set of m_j).
//================================================================================================
Ωκmj::Ωκmj(int κ, const rvec_t& _mjs) : κ(κ), mjs(_mjs) {};

size_t Ωκmj::SequenceIndex() const //Used for op<
{
    uint32_t places=0;
    for (double mj : mjs) places|=1u<<std::lround(mj+Getj());
    return SubsetIndex(κ+int(LMax)+2, mjs.size(), places);   // from 1: after every Ωκ index
}

size_t Ωκmj::GetDegeneracy() const
{
    return mjs.size();
}

std::string Ωκmj::GetLabel() const
{
    std::string s=SpinorLabel(static_cast<int>(Getl()), Getj(), κ)+" mj={";
    for (double mj:mjs) s+=std::format("{:4.1f} ", mj);
    return s+"}";
}

} // namespace
