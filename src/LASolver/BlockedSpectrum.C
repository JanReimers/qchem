// File: LASolver/BlockedSpectrum.C  Each block's overlap spectrum, keyed as the basis's S is (BasisSet stage 3b).
//! \file LASolver/BlockedSpectrum.C
//! \brief Each block's overlap spectrum, keyed as the basis's S is (BasisSet stage 3b).
//! \ingroup qcLASolver
//
// User ruling Q6 2026-12-13 ("I agree with your recommendations for Q{4,5,6}", on the BasisSet design note §2b): S is block-diagonal
// by symmetry, so its eigendecomposition is too, and the basis caches it per block beside S.  Only the PURE part lives here; the
// orthoTol-trimmed transform depends on a run setting, so it stays with whoever holds the tolerance (the block's LASolver).
//
// It lives in the LASolver library, beside the Blocked_LASolver built from it (user ruling Q3 2026-12-14, "yes", on lane B's blocked
// LASolver note: the BasisSet hub's re-export line follows it here).  Pure linear algebra keyed by symmetry: it knows no basis type.
export module qchem.LASolver.BlockedSpectrum;
import std.compat;
export import qchem.LASolver.OverlapSpectrum;   // OverlapSpectrum: S_Γ and its eigendecomposition, built on the block's first ask
export import qchem.Symmetry.Irrep;             // SpatialIrrep: the spin-free key (user ruling Q5 2026-12-13)

export namespace qchem
{

//! \brief Each block's \c OverlapSpectrum, keyed by its spatial symmetry as \c tBasisSet::GetOverlap is, a real block in the real map.
//! Each spectrum holds a SHARE of the basis's cached S_Γ and diagonalises it on the first ask, so a block nobody asks about (a plane-wave
//! block on an Orthonormal solver) is never diagonalised.  A lookup of a block the basis does not hold THROWS.
class SpatialBlockedSpectrum
{
    template <class U> using map_t = std::map<SpatialIrrep, std::shared_ptr<const OverlapSpectrum<U>>>;
public:
    //! The block \a g's spectrum, at the block's constructed scalar \a U.
    template <class U> const OverlapSpectrum<U>& Of(const SpatialIrrep& g) const
    {
        const map_t<U>& m=Blocks<U>();
        const auto i=m.find(g);
        if (i==m.end())
            throw std::out_of_range(std::string("SpatialBlockedSpectrum: the basis holds no ")+(std::is_same_v<U,double> ? "real" : "complex")
                                    +" block of this symmetry");
        return *i->second;
    }
    //! The blocks held at scalar \a U, in \c SpatialIrrep order: a view, valid while this spectrum lives.
    template <class U> auto Irreps() const {return std::views::keys(Blocks<U>());}
    //! Called once per block, by the basis that owns \a S (\c BasisSetImp::GetOverlapSpectrum).
    template <class U> void Add(const SpatialIrrep& g, ReadOnly<hmat_t<U>> S)
    {
        if constexpr (std::is_same_v<U,double>) itsReal   [g]=std::make_shared<const OverlapSpectrum<U>>(std::move(S));
        else                                    itsComplex[g]=std::make_shared<const OverlapSpectrum<U>>(std::move(S));
    }
private:
    template <class U> const map_t<U>& Blocks() const
    {
        if constexpr (std::is_same_v<U,double>) return itsReal; else return itsComplex;
    }
    map_t<double> itsReal;
    map_t<dcmplx> itsComplex;
};

} // namespace qchem
