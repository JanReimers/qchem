// File: BasisSet/Gaussian/Lattice/LocalPPLongStore.C  THE POINT'S LOCAL-PP LONG MATRICES, shared by every GPW basis over one molecular
//! \file BasisSet/Gaussian/Lattice/LocalPPLongStore.C
//! \brief THE POINT'S LOCAL-PP LONG MATRICES, shared by every GPW basis over one molecular basis at one geometry whose V_loc long assembly
//! is the same (GridOwnershipDesign S3, lane S 2026-12-22).
//! \ingroup qcGaussian_BS
// basis at one geometry whose V_loc long assembly is the same (GridOwnershipDesign S3, lane S 2026-12-22).
//
// WHY.  The raster pilot builds a fresh GPW basis for each reference and each raised round (18 on the LiCoO2 k222 census deck), and each
// one assembled V_loc long again: `setup: local-PP LONG (custom G-ball)` ran 72 times (18 bases x 4 k-blocks), yet those 18 bases hold only
// 7 distinct V_long assemblies (side note lane-s-pilot-orbital-basis-design.md §4).  The matrix is a PURE FUNCTION of (molecular basis,
// k-block, geometry, PP, the V_long levels and their routing), so it is built once per distinct assembly and block.  CLAUDE.md allows lazy
// caching for exactly this (a pure function of fixed inputs): filled on first use, never refreshed.
//
// THE KEY IS THE ASSEMBLY'S CONTENT, not the basis: \c GPW_Evaluator::LocalPPLongContent names every level's raster, cutoff and G count,
// the field's sharpness, the routing tolerance, the screener and the sites.  Two bases on different density balls whose V_long levels
// coincide share one matrix; any difference in what the gather reads gives another key.
//
// SCOPE IS THE CALLER'S CONTRACT, as for the point's blocks (\c Lattice::GPW_PointBlocks): the facade makes ONE store per geometry point (BuildPoint) and hands it to
// the run's basis and to the references that keep the run's molecular basis at the run's geometry, never to one that remade the molecular
// basis or moved the atoms (the egg-box).  The key adds the molecular basis's serial, so a basis over another molecular basis can only MISS.
module;
export module qchem.BasisSet.Gaussian.Lattice.LocalPPLongStore;
import std.compat;
import qchem.Types;      // chmat_t
import qchem.Blaze;

export namespace qchem::BasisSet::Gaussian
{

class LocalPPLongStore
{
public:
    //! ONE matrix's key: \c source = the serial of the molecular basis behind the block (an ID, NOT a pointer: CLAUDE.md), \c block = the
    //! block's symmetry ordering key and label (k and irrep), \c content = the V_long assembly (\c GPW_Evaluator::LocalPPLongContent).
    struct Key
    {
        uint64_t    source=0;
        std::string block;
        std::string content;
        auto operator<=>(const Key&) const = default;
    };
    LocalPPLongStore() = default;
    LocalPPLongStore(const LocalPPLongStore&)            = delete;   // shared through one shared_ptr, never copied
    LocalPPLongStore& operator=(const LocalPPLongStore&) = delete;

    //! The stored matrix for \a k, built by \a build on the first ask.  Thread-safe: concurrent asks for one key build once (k-block
    //! workers).  \a n is the asking block's function count, checked against the stored matrix (a key collision would throw).
    template <class F> std::shared_ptr<const chmat_t> Get(const Key& k, size_t n, F&& build)
    {
        Slot& s=SlotFor(k);
        std::call_once(s.once, [&]{ s.m=std::make_shared<const chmat_t>(build()); ++itsBuilds; });
        Check(*s.m, k, n);
        return s.m;
    }
    size_t Builds() const {return itsBuilds.load();}   //!< matrices built (one per distinct assembly and block), for the gate and the report
    size_t Asks  () const {return itsAsks.load();}     //!< every Get, hits included

private:
    struct Slot { std::once_flag once; std::shared_ptr<const chmat_t> m; };
    Slot& SlotFor(const Key& k);
    static void Check(const chmat_t& m, const Key& k, size_t n);
    std::mutex                               itsMutex;   //!< guards the map's insertions (a slot, once made, never moves: unique_ptr)
    std::map<Key, std::unique_ptr<Slot>>     itsSlots;
    std::atomic<size_t>                      itsBuilds{0}, itsAsks{0};
};

} // namespace qchem::BasisSet::Gaussian
