// File: BasisSet/BlockedPairProjection.C  The <ab|f> tables of a whole orbital basis set against one fit basis: one PairProjection per irrep.
//
// V-DFT-BASISSET stage B (user 2026-12-29: "I think we want a BlockedProjector3 class that mirrors BlockedMatrix.  This will be easy for people to
// understand."; hub diffs approved 2026-12-30, "Approve.").  The tables belong to the orbital basis SET (BasisSet_DFT::Overlap3C / Repulsion3C /
// GradOverlap3C make this object), so a fitter, sampler or projector holds one of these and looks a block up; no block hands out a table itself.
//
//  - The two maps follow the ORBITAL block's scalar, as BlockedMatrix's do, so they line up with D's and H's key by key.  That is not always the
//    table's scalar: a real (TRIM) block has a real table against a delta fit and a complex one against a plane-wave fit.  So an entry is a
//    one-of-two record (V-ONE-OF-N) and Table<S> is its typed accessor.
//  - The tables are SHARED: a copy of this object costs handles, never integrals.
//  - It keeps the FIT alive too: a delta fit's tables call back into the fit they came from.
//  - It is D-free.  A density LENDS its D for the one call (FoldBlockD), as it did to the k-fold's forward.

//! \brief qchem.BasisSet.BlockedPairProjection: the integrals \f$\langle ab|f\rangle\f$ of a whole orbital basis set against one fit basis.
//! \ingroup qcBasisSet
//!
//! \anchor BlockedPairProjection_usage
//! \par Usage
//! \include BasisSet/examples/BlockedPairProjection.C
export module qchem.BasisSet.BlockedPairProjection;
import std.compat;
export import qchem.BasisSet.PairProjection;
export import qchem.BasisSet.Orbital_1E_IBS;
export import qchem.BasisSet.PairWeights;      // FoldBlockD (a block's D, lent sealed)
export import qchem.Symmetry.BlockedMatrix;    // SpatialBlockedMatrix, SpatialIrrep
export import qchem.Projections;
import qchem.InstanceToken;

export namespace qchem::BasisSet
{

//! \brief ONE BLOCK of a density, by the orbital block it is on: exactly one of the two is set, a real block or a complex (Bloch) one.
struct FoldBlockRef
{
    const Orbital_1E_IBS<double>* real =nullptr;
    const Orbital_1E_IBS<dcmplx>* bloch=nullptr;
};

//! \brief Which forward a table is asked for: the projections on the fit's functions (\c Ball: \f$\tilde\rho(G)\f$, or \f$\langle\rho|c\rangle\f$ for
//! a dense table), the values at its points or raster (\c Raw), or the collocated ladder levels both finish from (\c Levels).
enum class ProjectionRoute {Ball, Raw, Levels};

//! \brief \f$\langle ab|f\rangle\f$ for every block of an orbital basis set against ONE fit basis, keyed by spatial irrep.
//!
//! \ref BlockedPairProjection_usage "Sample"
template <class TFit> class BlockedPairProjection
{
    struct Entry      // one-of-two: the table's scalar is the producer's choice
    {
        uint64_t block=0;                                        // the block's instance serial
        std::shared_ptr<const PairProjection<double>> real;
        std::shared_ptr<const PairProjection<dcmplx>> cplx;
        template <class S> const std::shared_ptr<const PairProjection<S>>& Of() const
        {if constexpr (std::is_same_v<S,double>) return real; else return cplx;}
        template <class S> std::shared_ptr<const PairProjection<S>>& Of()
        {if constexpr (std::is_same_v<S,double>) return real; else return cplx;}
    };
    using map_t=std::map<SpatialIrrep, Entry>;
public:
    //! \a fit is the fit basis the tables are against: kept alive here, because a delta fit's tables call back into it.
    explicit BlockedPairProjection(std::shared_ptr<const IrrepBasisSet<TFit>> fit);

    //! The maker's step: \a block's table.  THROWS if the irrep is already held, in either map, or \a table is null.
    template <class U, class S> void Insert(const Orbital_1E_IBS<U>& block, std::shared_ptr<const PairProjection<S>> table);

    bool   Has   (const SpatialIrrep& irr) const {return itsReal.contains(irr) || itsBloch.contains(irr);}
    bool   IsReal(const SpatialIrrep& irr) const;   //!< is the ORBITAL block real?  THROWS if there is no such irrep
    size_t size  () const {return itsReal.size()+itsBloch.size();}
    bool   empty () const {return size()==0;}
    //! The irreps whose orbital block has scalar \a U.
    template <class U> auto Irreps() const {return std::views::keys(Of<U>());}

    //! \brief \a block's table at scalar \a S, for the fitters and samplers paired with it.  THROWS when the set has no such irrep, when \a block
    //! belongs to another basis set (the same label on another block instance), or when the table is on the other scalar.
    template <class S, class U> const PairProjection<S>& Table(const Orbital_1E_IBS<U>& block) const [[clang::lifetimebound]]
    {return *Handle<S>(block);}
    //! The same table, shared: for a client that outlives this object.
    template <class S, class U> std::shared_ptr<const PairProjection<S>> Share(const Orbital_1E_IBS<U>& block) const {return Handle<S>(block);}

    //! \name The whole run
    //! \a blocks names the density's blocks and \a Ds lends their D, in the same order.  Blocks whose tables share a k-fold collocate TOGETHER
    //! (their pair coefficients are summed before the grid); the rest go one by one.  The two agree to the collocation's own screen, which drops a term
    //! by its size AFTER the D it is weighted with (GPW: \c GPWTolerances::densityEps), and to roundoff once that is tight.
    //!@{
    //! Does every one of \a blocks' tables realize \a route?  False for an empty list.
    bool Realizes(ProjectionRoute route, const std::vector<FoldBlockRef>& blocks) const;
    //! \f$\langle f|\rho\rangle\f$ summed over the blocks.  Empty for an empty list.
    Projections Contract(const std::vector<FoldBlockRef>& blocks, const std::vector<FoldBlockD>& Ds, ProjectionRoute route=ProjectionRoute::Ball) const;
    //! \f$\langle a|\sum_f c_f f|b\rangle\f$ for every block of the set, a real block's matrix in the real map.
    SpatialBlockedMatrix ContractAdjoint(const Projections& c) const;
    //! Can the block's table differentiate its adjoint: with the atoms (\c Pullback), with the cell (\c Virial)?
    bool CanPullback(const FoldBlockRef& block) const;
    bool CanVirial  (const FoldBlockRef& block) const;
    //! \f$\sum_{ab} D_{ab}\,\partial\langle a|\sum_f c_f f|b\rangle\f$ per atom of \a st, summed over the blocks, at fixed \a c (a G-map).  An
    //! error if a block's table gives none.
    Outcome<rvec3vec_t,AutoDiff::NoGradient> ContractAdjointPullback(const Projections& c, const std::vector<FoldBlockRef>& blocks,
                                                                     const std::vector<FoldBlockD>& Ds, const Structure* st) const;
    //! The strain derivative, likewise.
    Outcome<rmat3_t,AutoDiff::NoGradient> ContractAdjointVirial(const Projections& c, const std::vector<FoldBlockRef>& blocks,
                                                                const std::vector<FoldBlockD>& Ds, const Structure* st) const;
    //!@}
private:
    template <class U> const map_t& Of() const {if constexpr (std::is_same_v<U,double>) return itsReal; else return itsBloch;}
    template <class U> const Entry& Find(const Orbital_1E_IBS<U>& block) const;
    const Entry& Find(const FoldBlockRef& block, const char* who) const;
    template <class S, class U> const std::shared_ptr<const PairProjection<S>>& Handle(const Orbital_1E_IBS<U>& block) const;
    std::vector<const Entry*> FindAll(const std::vector<FoldBlockRef>& blocks, const std::vector<FoldBlockD>& Ds, const char* who) const;

    std::shared_ptr<const IrrepBasisSet<TFit>> itsFit;
    map_t itsReal, itsBloch;     // by the ORBITAL block's scalar; a key is in exactly one
};

extern template class BlockedPairProjection<double>;
extern template class BlockedPairProjection<dcmplx>;

} //namespace
