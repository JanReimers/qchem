// File: src/BasisSet/Internal/BasisSetImp.C  Common implementation for a full basis set.
//! \file BasisSet/Internal/BasisSetImp.C
//! \brief Common implementation for a full basis set.
//! \ingroup qcBasisSet
module;
#include <cassert>
#include "forward.H"
export module qchem.BasisSet.Internal.BasisSetImp;
import std.compat;
export import qchem.Types;
export import qchem.BasisSet;
import qchem.StateSink;   // SaveBlock
export import qchem.BasisSet.BasisCache;   // the cache this set MAKES for its blocks (IntegralCacheOwnershipPlan S3a)

export namespace qchem::BasisSet
{

//! \brief THE CHILD SLOT AT THE DECISION POINT (doc/RealComplexPlan.md §4 item 1, Step 3b): one irrep
//! basis block, typed by ITS OWN orbital scalar rather than the whole set's face -- the basis is where
//! the realness decision is COMPUTED (`irrep.IsReal()`), so its container is where per-block variation
//! originates; the composite WF/CD slots (2a/2b) downstream inherit it.  Same idiom as those: the
//! alternatives are the ABSTRACT per-block face, ownership included; the aggregation that is
//! scalar-independent visits with one generic lambda; the T-typed face (`GetIBS`, feeding `Iterate<D>`)
//! sees only the same-scalar children, with the cross arm throwing until Step 3c re-threads the
//! consumers (the Hamiltonian terms, MakeIrrepWFs) per block.
//! SHARED ownership (GridOwnershipDesign S4c step 4): a periodic Gaussian point's blocks are shared by every basis over them (one per raster
//! recipe: the run's, a raised round's, each pilot reference's), so a set co-owns its blocks; a set that made its blocks is their only owner.
using ibs_child_t = std::variant<std::shared_ptr<Orbital_1E_IBS<double>>, std::shared_ptr<Orbital_1E_IBS<dcmplx>>>;

template <class T> class BasisSetImp
    : public virtual tBasisSet<T>
{
public:
    //! The imposition the concrete basis was built under (set by its ctor via \c SetImposition); nullptr = none.
    virtual const Symmetry::SymmetryImposition* GetImposition() const override {return itsImposition.get();}

    using obs_t = typename tBasisSet<T>::obs_t;

    virtual size_t GetNumFunctions() const override
    {
        size_t ret=0;
        for (auto& c:itsBasisSets)
            ret+=std::visit([](const auto& b){return b->GetNumFunctions();}, c);
        return ret;
    }
    //! THE WHOLE-BASIS RESOLUTION (\c BasisSet::MakeResolution): every block, a real TRIM child inside a complex set included, reduced
    //! to the finest cutoff, the coarsest coarse cutoff and the widest radius.
    virtual Resolution MakeResolution(double eps) const override;
    virtual irrepv_t GetIrreps(const Spin& ms) const override
    {
        irrepv_t irrepv;
        for (auto& c:itsBasisSets)
            irrepv.push_back(std::visit([&](const auto& b){return b->GetIrrep(ms);}, c));
        return irrepv;
    }
//
//  StreamableObject stuff.
//
    virtual std::ostream&  Write(std::ostream& os) const override
    {
        for (auto& c:itsBasisSets) std::visit([&](const auto& b){os << *b;}, c);
        return os;
    }

    //! Typed child view for MIXED-AWARE consumers (Step 3c) and the unit tests: the raw slot, both
    //! alternatives.  The tBasisSet<T> face's GetIBS below stays the same-scalar view.
    const ibs_child_t& GetChild(size_t i) const {return itsBasisSets[i];}

    //! The cache this set MADE (doc/IntegralCacheOwnershipPlan.md S3a; the user, 2026-11-12: "The actual BasisSet will make a cache."):
    //! every block built for this set is constructed with it, and the blocks co-own it.  PUBLIC (this class is Internal, so only the
    //! basis family and tests see it) because the builders that Insert blocks into a set they made need it at the block's construction:
    //! SphericalLatticeView's builder and the unit tests that assemble a set block by block.
    const std::shared_ptr<BasisCache>& BlockCache() const [[clang::lifetimebound]] {return itsBlockCache;}

protected:
    //! TAKES OWNERSHIP.  TWO overloads, one per block scalar (Step 3b): the child slot is typed by the
    //! BLOCK, not by this set's face T, so a complex-faced periodic set may hold a real TRIM block.
    void Insert(Orbital_1E_IBS<double>* bs)
    {
        assert(bs);
        itsBasisSets.push_back(ibs_child_t(std::shared_ptr<Orbital_1E_IBS<double>>(bs)));
    }
    void Insert(Orbital_1E_IBS<dcmplx>* bs)
    {
        assert(bs);
        itsBasisSets.push_back(ibs_child_t(std::shared_ptr<Orbital_1E_IBS<dcmplx>>(bs)));
    }
    //! A block SHARED with other sets (GridOwnershipDesign S4c step 4: a periodic point's blocks, one set per raster recipe over them).
    //! THROWS on null.  The set's blocks must all have been built with ONE cache: a set inserting shared blocks adopts their cache first
    //! (\c AdoptBlockCache), so its whole-basis tables report under the cache their blocks fill.
    void Insert(ibs_child_t shared)
    {
        if (std::visit([](const auto& b){return !b;}, shared)) throw std::invalid_argument("BasisSetImp::Insert: a null shared block");
        itsBasisSets.push_back(std::move(shared));
    }
    //! Use \a cache, the one the shared blocks this set will insert were built with, as this set's block cache.  THROWS once a block is in.
    void AdoptBlockCache(std::shared_ptr<BasisCache> cache)
    {
        if (!itsBasisSets.empty()) throw std::logic_error("BasisSetImp::AdoptBlockCache: the set already holds blocks built with its own cache");
        if (!cache) throw std::invalid_argument("BasisSetImp::AdoptBlockCache: a null cache");
        itsBlockCache=std::move(cache);
    }

    virtual size_t      GetNumIBS()      const override {return itsBasisSets.size();}
    //! The tBasisSet<T> face's storage primitive: the SAME-SCALAR view (Iterate<D> casts from it).  A
    //! cross-scalar child THROWS -- loud in Release -- until Step 3c makes the consumers per-block-typed;
    //! until then nothing builds a mixed set on a shipped path.
    virtual const obs_t* GetIBS(size_t i) const override
    {
        if (auto* p=std::get_if<std::shared_ptr<Orbital_1E_IBS<T>>>(&itsBasisSets[i])) return p->get();
        throw std::logic_error("tBasisSet: a basis block's scalar differs from the set's face -- the typed "
                               "Iterate view cannot reach it until RealComplexPlan Step 3c lands");
    }

    //! The concrete basis's ctor records the imposition it built its blocks under (V-BS-SYMMETRY S3).
    void SetImposition(std::shared_ptr<const Symmetry::SymmetryImposition> imp) {itsImposition=std::move(imp);}

public:
    //! \name tBasisSet's whole-basis one-electron matrices (rulings Q1/Q2/Q5 2026-12-13).  Bodies in Internal/Imp/BasisSetImp.C.
    //!@{
    //! Built once (a pure function of the basis: the lazy-cache rule), thread-safe (\c std::call_once), from each block's uncached
    //! \c MakeOverlap / \c MakeKinetic (Q1, stage 3): the ONE copy of S and of T.
    virtual const SpatialBlockedMatrix& GetOverlap() const override;
    virtual const SpatialBlockedMatrix& GetKinetic() const override;
    //! Each block's spectrum on a SHARE of the cached S (Q6, stage 3b): the container once, each eigendecomposition on its block's first ask.
    virtual const SpatialBlockedSpectrum& GetOverlapSpectrum() const override;
    //! Built per block, NOT cached (Q2), and COUNTED against \a st's value (\c NuclearBuilds).
    virtual SpatialBlockedMatrix MakeNuclear(const Structure& st) const override;
    //!@}
    //! \copydoc BasisSet::SaveBlock
    virtual void SaveBlock(const Irrep& irrep, StateSink& block) const override;
    //! How many times \c MakeNuclear was called for a structure with \a st's VALUE (its sites' Z and positions, compared exactly; never
    //! its address).  A run asks once per (basis, structure): its health gates read this (UTCalculation, UTBasisSet).
    size_t NuclearBuilds(const Structure& st) const;

protected:
    //! The cross-scalar view (Step 3c-2): the `<double>` alternative of a COMPLEX-faced set's child.  A
    //! real-faced set answers null (its double children are the same-scalar ones GetIBS already serves).
    virtual const Orbital_1E_IBS<double>* GetRealIBS(size_t i) const override
    {
        if constexpr (std::is_same_v<T,dcmplx>)
        {
            if (auto* p=std::get_if<std::shared_ptr<Orbital_1E_IBS<double>>>(&itsBasisSets[i])) return p->get();
        }
        return nullptr;
    }

    friend class ::SlaterRadialIntegralTests;
    friend class ::DiracIntegralTests;

    std::vector<ibs_child_t> itsBasisSets;
private:
    //! The cached whole-basis S and T (rulings Q1/Q5): a pure function of this basis, built on first use and kept for its life.
    mutable std::once_flag        itsOverlapOnce, itsKineticOnce, itsSpectrumOnce;
    mutable SpatialBlockedMatrix  itsOverlap, itsKinetic;
    mutable SpatialBlockedSpectrum itsSpectrum;   //!< Q6: each block's S eigendecomposition, beside S (stage 3b)
    //! THE NUCLEAR BUILD COUNT (user ruling Q2, 2026-12-13: "make sure that basisSet.MakeNuclear does not accidentally get called many
    //! time because of the some glitch in the client code"): per structure VALUE, the calls this basis answered.  A MEMBER, never a
    //! static: it is this basis's own record, it dies with it, and nothing leaks between runs or threads.  Guarded by its mutex (a call
    //! builds a whole-basis integral set, so the lock costs nothing beside it).
    struct NuclearCalls
    {
        std::vector<std::pair<int,rvec3_t>> sites;   //!< the structure's value: (Z, R) per site, in site order
        size_t                              calls=0;
    };
    mutable std::mutex                itsNuclearMutex;
    mutable std::vector<NuclearCalls> itsNuclearCalls;
    std::shared_ptr<BasisCache> itsBlockCache=std::make_shared<BasisCache>();
    std::shared_ptr<const Symmetry::SymmetryImposition> itsImposition;   //!< nullptr = none (molecules / atoms today)
};

} //namespace
