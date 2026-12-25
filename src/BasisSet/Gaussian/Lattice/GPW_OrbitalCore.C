// File: BasisSet/Gaussian/Lattice/GPW_OrbitalCore.C  THE GRID-FREE TABLES OF A GPW BLOCK: S, T, nuclear, local-PP short, KB, each built
// once and owned by the one block over those functions (GridOwnershipDesign S4b, user 2026-12-23 "Core split first (Recommended)"; S4c step 4).
//! \file BasisSet/Gaussian/Lattice/GPW_OrbitalCore.C
//! \brief The grid-free tables of a GPW block (S, T, nuclear, local-PP short, KB): built once, owned by the block, and shared with every
//! raster recipe through the block itself.
//! \ingroup qcGaussian_BS
//
// S4c STEP 4 (the block IS the core).  S4b made this a per-point object shared by per-ladder blocks; once the ladder moved onto the fit
// (S4c steps 1-3) the block holds nothing per raster, so the POINT'S BLOCKS (\c Lattice::GPW_PointBlocks) are shared instead and each block
// owns its tables.  The class stays a separate member of the block (composition, not ~300 more lines in GPW_Evaluator): one owner, no
// \c Serves check, no per-point set of its own.
//
// WHY.  A GPW block (\c tGPW_IBS) is the periodic Gaussian functions of one k-block PLUS the collocation engine (the raster ladder, the
// screener, the stream fold).  The raster pilot builds REFERENCE bases at the run's geometry on other rasters, a bigger ball or a Becke rung
// up, and each reference built new blocks -- so the tables that read no grid (the analytic S, T, nuclear and local-PP short lattice sums,
// the KB channels) were built again per reference: the LiCoO2 k222 census counted 72 block builds for 4 k-blocks, and `SeparablePPStore`
// (OpenWork row 288) patched the KB part alone.  The core holds those tables, and every per-ladder block over the same functions forwards
// to it.  The end state moves the ladder onto the fit and dissolves the thin block, so the core IS the per-point orbital basis (S4c).
//
// WHAT IT CACHES, AND HOW (the user's conditions, 2026-12-23): ONLY tables over its own functions, each a pure function of fixed inputs
// (CLAUDE.md, lazy caching for what never changes).  A table with an external argument (the structure, the PP field, the projector set) is
// keyed by that argument's CONTENT (every site's Z and position, the closed-Gaussian form's numbers), never by its address, so a table
// asked with other inputs is built, never served.  The locks are MEMBERS: each slot fills once (std::call_once), from the k-block workers.
// The non-Gaussian fallbacks (the grid sweep for a local field, the mesh quadrature for a projector set) read the ladder's mesh, so they
// stay in the block and are never cached here.
export module qchem.BasisSet.Gaussian.Lattice.GPW_OrbitalCore;
import std.compat;
import qchem.Types;                                    // chmat_t, rvec3_t
import qchem.BasisSet;                                 // Real_BS (the molecular Gaussian basis the core owns)
import qchem.BasisSet.Orbital_1E_IBS;                  // Real_OIBS (its orbital block)
import qchem.BasisSet.Orbital_PP_IBS;                  // SpeciesRadialField(_Gaussian), SpeciesProjectorSet_Gaussian
import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;   // Periodic_Gaussian_IBS (the lattice sums), LatticeSum1E::GaussianFunction
import qchem.Math.Gaussian;                            // Math::Gaussian (a radial term c r^{2n} e^{-a r^2})
import qchem.Structure;
import qchem.UnitCell;

export namespace qchem::BasisSet::Gaussian
{
//! \brief One closed-Gaussian projector term \f$R(r)\,r^lY_{lm}\f$ centred at \a C, as the lattice seam's functions (one per radial term
//! \f$c\,r^{2n}e^{-\alpha r^2}\f$).  Shared by the core's KB channels and the block's atom-centred (+U) overlaps, so the two cannot drift.
std::vector<LatticeSum1E::GaussianFunction> GaussianYlmTerms(const rvec3_t& C, int l, int m, const std::vector<Math::Gaussian>& radial);

//! \brief The local-PP SHORT operator per species: a closed-Gaussian field's short terms as ONE lattice-seam function (one shared exponent,
//! \f$1/2r_{loc}^2\f$).  Shared by the core's \c LocalShort and the block's short pullback, so the two cannot drift.
std::function<LatticeSum1E::GaussianFunction(int)> LocalShortOperator(const SpeciesRadialField_Gaussian* gauss);

//! \brief The tables over one k-block's own periodic Gaussians that read no grid, built once and shared by every per-ladder block over it.
class GPW_OrbitalCore
{
public:
    using Channels=std::map<int,chmat_t>;   //!< one Hermitian matrix per KB projector channel l
    //! \param mol the molecular Gaussian basis (its single orbital block carries the functions; owned for lifetime).
    //! \param cell the direct cell (its geometry enters every lattice sum).
    //! \param k the block's fractional k.
    //! \param kIsReal the irrep's exact TRIM fact (its Bloch phases are then exactly ±1).
    //! \param homeOnly the finite-molecule MODE (no images: the molecular basis's own tables).
    //! THROWS when \a mol has no single Gaussian orbital block with the periodic-1E capability.
    GPW_OrbitalCore(std::shared_ptr<const Real_BS> mol, const UnitCell& cell, const rvec3_t& k, bool kIsReal, bool homeOnly);
    GPW_OrbitalCore(const GPW_OrbitalCore&)            = delete;   // shared through one shared_ptr, never copied (its slots hold locks)
    GPW_OrbitalCore& operator=(const GPW_OrbitalCore&) = delete;

    const chmat_t& Overlap() const [[clang::lifetimebound]];   //!< \f$\sum_R\langle i|j(\cdot-R)\rangle\f$ at k
    const chmat_t& Kinetic() const [[clang::lifetimebound]];   //!< \f$\sum_R\langle i|-\nabla^2|j(\cdot-R)\rangle\f$ (no 1/2)
    //! \f$\sum_R\langle i|\sum_c -Z_c/|r-R_c||j(\cdot-R)\rangle\f$ over \a cl's sites, keyed by their content.
    chmat_t Nuclear(const Structure* cl) const;
    //! The analytic local-PP SHORT matrix of a closed-Gaussian field (\a gauss is \a loc's closed-Gaussian face), its cell mean taken out
    //! for a periodic structure (the E_alphaZ convention; see the implementation).  Keyed by \a cl's sites and the field's numbers.
    chmat_t LocalShort(const Structure* cl, const SpeciesRadialField& loc, const SpeciesRadialField_Gaussian& gauss) const;
    //! The KB channel matrices of a closed-Gaussian projector set (\a gsep is \a sep's closed-Gaussian face), keyed by \a cl's sites and the
    //! set's numbers.  Bit-identical at any thread count (the in-order fold).
    std::shared_ptr<const Channels> KBChannels(const Structure* cl, const SpeciesProjectorSet& sep, const SpeciesProjectorSet_Gaussian& gsep) const;

    size_t Size() const {return itsN;}                     //!< the number of functions
    size_t KBBuilds() const {return itsKBBuilds.load();}   //!< KB channel sets built (one per distinct content), for the census gate
    size_t TableBuilds() const {return itsTableBuilds.load();}   //!< every table built (S, T, nuclear, short, KB)
private:
    LatticeSum1E::cellphase_t CellPhase() const;
    Channels BuildKB(const Structure* cl, const SpeciesProjectorSet& sep, const SpeciesProjectorSet_Gaussian& gsep) const;
    //! One content-keyed table: filled once by the first asker, read by every later one.
    template <class V> struct Slot { std::once_flag once; V value; };
    template <class V> using Slots=std::map<std::string, std::unique_ptr<Slot<V>>>;
    template <class V> Slot<V>& SlotFor(Slots<V>& slots, const std::string& key) const;

    std::shared_ptr<const Real_BS> itsMol;
    const Real_OIBS*             itsOrb=nullptr;
    const Periodic_Gaussian_IBS* itsLat=nullptr;
    UnitCell itsCell;
    rvec3_t  itsk;
    bool     itsTRIM=true, itsHomeOnly=false;
    size_t   itsN=0;

    mutable std::once_flag itsSOnce, itsTOnce;
    mutable chmat_t        itsS, itsT;
    mutable std::mutex     itsMutex;   //!< guards the slot maps' insertions (a slot, once made, never moves: unique_ptr)
    mutable Slots<chmat_t> itsNuclear, itsShort;
    mutable Slots<std::shared_ptr<const Channels>> itsKB;
    mutable std::atomic<size_t> itsKBBuilds{0}, itsTableBuilds{0};
};

} // namespace qchem::BasisSet::Gaussian
