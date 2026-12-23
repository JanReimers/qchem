// File: BasisSet/Gaussian/Lattice/SeparablePPStore.C  THE RUN'S SEPARABLE-PP (KB) MATRICES, shared by every GPW basis over one molecular
//! \file BasisSet/Gaussian/Lattice/SeparablePPStore.C
//! \brief THE RUN'S SEPARABLE-PP (KB) MATRICES, shared by every GPW basis over one molecular basis at one geometry (OpenWork row 288, lane
//! S 2026-12-16).
//! \ingroup qcGaussian_BS
// basis at one geometry (OpenWork row 288, lane S 2026-12-16).
//
// WHY.  The raster pilot builds REFERENCE bases over the run's molecular basis at the run's geometry (raised rasters, a bigger ball, a
// Becke rung up), and each one assembled the separable PP's channel matrices again: LiCoO2 U0 k222 ran `setup: separable PP (KB)` 128 times
// (16 bases x 8 k-blocks), 49 s of a 1232 s run (cloud 20261212-184558 licoo2-ret2).  The KB channel matrices are a PURE FUNCTION of
// (molecular basis, k-block, PP, geometry) and do not read the rasters, the ball or the XC mesh, so every such basis computes the same
// matrices.  CLAUDE.md allows lazy caching for exactly this (a pure function of fixed inputs); the store is filled on first use and
// never refreshed.
//
// SCOPE IS THE CALLER'S CONTRACT.  The facade makes ONE store per geometry point (BuildPoint) and hands it to the run's basis and to the
// references that keep the run's molecular basis at the run's geometry; it never hands it to a reference that remade the molecular basis or
// moved the atoms (the egg-box).  The key adds the molecular basis's serial, so a basis over another molecular basis can only MISS.
module;
export module qchem.BasisSet.Gaussian.Lattice.SeparablePPStore;
import std.compat;
import qchem.Types;      // chmat_t
import qchem.Blaze;

export namespace qchem::BasisSet::Gaussian
{

class SeparablePPStore
{
public:
    //! ONE BLOCK's key: \c source = the serial of the molecular basis behind the block (an ID, NOT a pointer: CLAUDE.md), \c block = the
    //! block's symmetry ordering key and label (k and irrep), unique among the blocks over one source.
    struct Key
    {
        uint64_t    source=0;
        std::string block;
        auto operator<=>(const Key&) const = default;
    };
    using Channels=std::map<int,chmat_t>;   //!< one Hermitian matrix per projector channel l (MakeSeparablePPByL's)

    SeparablePPStore() = default;
    SeparablePPStore(const SeparablePPStore&)            = delete;   // shared through one shared_ptr, never copied
    SeparablePPStore& operator=(const SeparablePPStore&) = delete;

    //! The block's channel matrices, built by \a build on the FIRST ask and shared after.  Thread-safe: blocks build their Hamiltonian terms
    //! from a parallel loop, and each slot fills once (std::call_once).  A hit whose matrices are not \a n x \a n THROWS (a key collision is a
    //! broken invariant, never a silent wrong matrix).
    template <class F> std::shared_ptr<const Channels> Get(const Key& k, size_t n, F&& build)
    {
        Slot& s=SlotFor(k);
        std::call_once(s.once, [&]{ s.ch=std::make_shared<const Channels>(build()); ++itsBuilds; });
        Check(*s.ch, k, n);
        return s.ch;
    }
    size_t Builds() const {return itsBuilds.load();}   //!< matrices built (one per distinct block), for the gate and the report
    size_t Asks  () const {return itsAsks.load();}     //!< every Get, hits included

private:
    struct Slot { std::once_flag once; std::shared_ptr<const Channels> ch; };
    Slot& SlotFor(const Key& k);
    static void Check(const Channels& ch, const Key& k, size_t n);
    std::mutex                               itsMutex;   //!< guards the map's insertions (a slot, once made, never moves: unique_ptr)
    std::map<Key, std::unique_ptr<Slot>>     itsSlots;
    std::atomic<size_t>                      itsBuilds{0}, itsAsks{0};
};

} // namespace qchem::BasisSet::Gaussian
