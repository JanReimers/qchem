// File: BasisSet/Internal/Imp/LevelCollocationProjector.C  The level projector's class (only this unit names it).
module qchem.BasisSet.Internal.LevelCollocationProjector;
import std.compat;
import qchem.BasisSet.PairProjection;          // PairProjection<dcmplx>::applyLevels
import qchem.SlotMap;                          // InstanceSlotMap: the per-block forwards, by the block's instance
import qchem.Parallel;                         // LazyLock
import qchem.Mesh.Integrator;                  // MatrixForward<U>

namespace qchem::BasisSet::Internal_Levels
{

namespace {

//! One block's forward: \f$D\mapsto\f$ its collocation on the ladder (\c applyLevels).  The factored overload is the face's default.
template <class U> class LevelsForward : public virtual qcMesh::MatrixForward<U>
{
public:
    explicit LevelsForward(const PairProjection<dcmplx>& g) : itsG(&g) {}
    using qcMesh::MatrixForward<U>::Forward;
    Projections Forward(const hmat_t<U>& D) const override {return Projections(itsG->applyLevels(D));}
    //! A level collocation has no coefficient axis of its own (its rasters are the ladder's); nothing sizes a vector from it.
    size_t NumCoefficients() const override {return 0;}
private:
    const PairProjection<dcmplx>* itsG;   //!< borrowed: the projector's tables hold it
};

class LevelCollocationProjector : public virtual PairProjector<dcmplx>
{
public:
    LevelCollocationProjector(std::shared_ptr<const cFIT_SF_ABS> sf, BlockedPairProjection<dcmplx> tables) : itsSF(std::move(sf)), itsTables(std::move(tables)) {}

    const qcMesh::MatrixForward<double>& Forward(const Orbital_1E_IBS<double>& orb) const override {return Levels<double>(orb);}
    const qcMesh::MatrixForward<dcmplx>& Forward(const Orbital_1E_IBS<dcmplx>& orb) const override {return Levels<dcmplx>(orb);}
    //! A field is not collocated on a ladder: a density with no D has no level collocation.
    Projections ProjectField(const DifferentiableFunction<double>&) const override
    {
        throw std::logic_error("LevelCollocationProjector: a density with no density matrix has no collocation on the ladder of '"+itsSF->Name()+"'");
    }
    bool CanProjectField() const override {return false;}
    size_t NumCoefficients() const override {return 0;}
    //! A zero density's collocation: the empty record (the additive identity; a finish of it is the finishing projector's Zero()).
    Projections Zero() const override {return Projections();}
    Projections ForwardBlocks(const std::vector<FoldBlockRef>& blocks, const std::vector<FoldBlockD>& Ds) const override
    {return itsTables.Contract(blocks, Ds, ProjectionRoute::Levels);}
    //! The collocation on my fit basis's ladder: a pure function of the density, so the density keeps it (\c ProjectionKey).
    //! KEYED BY THE GRID'S CONTENT, not its instance: the ρ̃ fitter and the XC raster each hold their OWN fit-basis object over the SAME
    //! grid (Si Γ: instances 7 and 8, one BasisSetID), and an instance key gave each finish a private stage -- every collocation
    //! twice (lane G 2026-12-06, Si 43 -> 78).  The ladder is a function of the grid alone (\c MakeLevels(grid)), as the transition
    //! pair's cached ladder already assumes ("O|"+BasisSetID, GPW_IBS.C).
    std::optional<ProjectionKey> ContentKey() const override {return ProjectionKey{"collocated levels|"+itsSF->BasisSetID(), 0};}
    // StarAverage: the default (none).  The finishing projector star-averages its finished answer; the levels are never read otherwise.

private:
    template <class U> const LevelsForward<U>& Levels(const Orbital_1E_IBS<U>& orb) const
    {
        auto& cache=Cache<U>();
        std::lock_guard<std::mutex> lock(itsCacheLock.m);
        return cache.GetOrFill(orb.Instance(), [&]
        {
            const PairProjection<dcmplx>& g=itsTables.template Table<dcmplx>(orb);
            if (!g.applyLevels)
                throw std::logic_error("LevelCollocationProjector: the orbital block '"+orb.Name()+"' does not collocate on a ladder over '"
                                       +itsSF->Name()+"' (no PairProjection::applyLevels) -- a projector named this stage without asking "
                                       "ProjectionRoute::Levels");
            return LevelsForward<U>(g);
        });
    }
    template <class U> InstanceSlotMap<LevelsForward<U>>& Cache() const
    { if constexpr (std::is_same_v<U,double>) return itsR; else return itsC; }

    std::shared_ptr<const cFIT_SF_ABS> itsSF;
    BlockedPairProjection<dcmplx>      itsTables;   //!< the orbital blocks' overlap tables against it
    mutable InstanceSlotMap<LevelsForward<double>> itsR;   //!< real TRIM blocks
    mutable InstanceSlotMap<LevelsForward<dcmplx>> itsC;   //!< Bloch blocks
    qchem::LazyLock itsCacheLock;
};

} //anon

std::shared_ptr<const PairProjector<dcmplx>> MakeLevelCollocationProjector(std::shared_ptr<const cFIT_SF_ABS> sf, BlockedPairProjection<dcmplx> tables)
{
    if (!sf) throw std::logic_error("MakeLevelCollocationProjector: no fit basis");
    return std::make_shared<LevelCollocationProjector>(std::move(sf), std::move(tables));
}

} //namespace
