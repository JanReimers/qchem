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
#include <blaze/math/dense/DenseIterator.h> // so std::sort can see the Blaze iterator op==/op!=
module qchem.Symmetry.Atom.Internal.SphericalQNs;
import std.compat;
import qchem.Symmetry.Labels;   // LLabel / JLabel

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

size_t Ylm::SequenceIndex() const //Used for op<
{
    constexpr size_t start=LMax+1;  //Start after all the Yl Sequence Indexes

    // Sort mls to get canonical ordering (lexicographic)
    auto sorted_mls = mls;
    std::sort(sorted_mls.begin(), sorted_mls.end());

    // Large offset per l value to ensure no collisions between different l values
    size_t l_offset = start + (size_t)itsL * 100000000UL;

    // Encode sorted_mls as a positional number with base (2*l+2)
    // This ensures each unique sorted_mls maps to a unique index
    size_t mls_code = 0;
    for (int ml : sorted_mls) {
        int ml_encoded = ml + (int)itsL + 1;  // Map [-l, +l] to [0, 2*l+1]
        mls_code = mls_code * (2*(int)itsL + 2) + ml_encoded;
    }

    return l_offset + mls_code;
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
    return κ+LMax;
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
    assert(size_t(abs(κ))<=LMax+1);

    // Keep Ωκmj indices separate from pure Ωκ indices.
    constexpr size_t pure_omega_offset = 1024;

    // Canonical κ code (non-negative)
    size_t kappa_code = static_cast<size_t>(κ + static_cast<int>(LMax) + 1);

    auto sorted_mjs = mjs;
    std::sort(sorted_mjs.begin(), sorted_mjs.end());

    double j_val = Getj();
    int mj_steps = static_cast<int>(lround(2.0 * j_val));
    size_t value_range = static_cast<size_t>(2 * mj_steps + 1);
    size_t size_range = 16;

    size_t code = kappa_code;
    code = code * size_range + sorted_mjs.size();
    for (double mj : sorted_mjs) {
        int mj_code = static_cast<int>(lround((mj + j_val) * 2.0));
        assert(mj_code >= 0 && static_cast<size_t>(mj_code) < value_range);
        code = code * value_range + static_cast<size_t>(mj_code);
    }

    return pure_omega_offset + code;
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
