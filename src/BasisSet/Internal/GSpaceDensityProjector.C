// File: BasisSet/Internal/GSpaceDensityProjector.C  The ρ̃ projector's CLASS (the face is BasisSet::PairProjector<dcmplx>).
//! \file BasisSet/Internal/GSpaceDensityProjector.C
//! \brief The ρ̃ projector's CLASS (the face is BasisSet::PairProjector\<dcmplx\>).
//! \ingroup qcBasisSet
//
// Internal by design (user 2026-11-08): every client only asks density.Project(p), a PairProjector<dcmplx> call, so only the
// factory (qchem.BasisSet.GSpaceDensityProjector) and this unit name the concrete type.  What it does: see the factory's header.
export module qchem.BasisSet.Internal.GSpaceDensityProjector;
import std.compat;
export import qchem.BasisSet.PairProjector;     // PairProjector<dcmplx>, AnalyticFourier
import qchem.BasisSet.PairProjection;           // GSpacePairProjectionIntegrator
import qchem.BasisSet.Internal.LevelCollocationProjector;   // my STAGE on a ladder basis (lane G option A step 2)
import qchem.BasisSet.Orbital_DFT_IBS;          // cFIT_SF_Ortho
import qchem.BasisSet.G_FieldEvaluator;         // G_RasterTransform (the raster a field is sampled on)
import qchem.BasisSet.GMap;                     // GMapStarField (ρ̃ as a field the group averages)
import qchem.Symmetry;                          // StarGroup
import qchem.SlotMap;                           // InstanceSlotMap: the per-block views, by the block's instance
import qchem.Parallel;                          // LazyLock
import qchem.Timing;      // report::Timed / TimingWindow (the timing ledger)

export namespace qchem::BasisSet
{

class GSpaceDensityProjector : public virtual PairProjector<dcmplx>
{
public:
    //! The constructor DEMANDS the fit basis \a sf (co-owned) and its raster face \a rt, of the same object (CLAUDE.md "Constructors
    //! pass concrete objects"); \c MakeGSpaceDensityProjector gathers them.  \a starAverageBucket names the ledger row the
    //! star-average is timed under (each client keeps its own, so the ledgers stay comparable across 3c).
    //! \a sf is a DIAGONAL-metric face by type (R1.0), so its projection is ρ̃.  \a tables: the orbital basis set's overlap tables against \a sf.
    GSpaceDensityProjector(std::shared_ptr<const cFIT_SF_Ortho> sf, const G_RasterTransform& rt, BlockedPairProjection<dcmplx> tables, std::string starAverageBucket)
        : itsSF(std::move(sf)), itsRT(&rt), itsTables(std::move(tables)), itsBucket(std::move(starAverageBucket))
        , itsLevels(itsSF ? Internal_Levels::MakeLevelCollocationProjector(itsSF, itsTables) : nullptr)
    {
        if (!itsSF) throw std::logic_error("GSpaceDensityProjector: no fit basis");
    }

    const qcMesh::MatrixForward<double>& Forward(const Orbital_1E_IBS<double>& orb) const override {return Integrator<double>(orb);}
    const qcMesh::MatrixForward<dcmplx>& Forward(const Orbital_1E_IBS<dcmplx>& orb) const override {return Integrator<dcmplx>(orb);}
    //! A density with no D: its own Fourier components when it knows them, else sampled on my raster and transformed.
    Projections ProjectField(const DifferentiableFunction<double>& f) const override
    {
        // A cross-cast between abstract faces, and the one seam there is: a density with no D reaches me as a ScalarFunction
        // through ρ::Project's default, and a second Project entry per capability is what ruling (e) declined.
        if (auto* af=dynamic_cast<const AnalyticFourier*>(&f)) return Projections(af->FourierComponents());
        return Projections(itsRT->FieldCoeffs(itsRT->ForwardFFT(itsRT->Sample(f))));
    }
    size_t NumCoefficients() const override {return itsSF->GetNumFunctions();}
    //! A zero density's ρ̃: the empty map (an absent G reads as 0).
    Projections Zero() const override {return Projections(ΔG_Map{});}
    //! \brief THE k-FOLD (user ruling 2026-11-22 "I agree A"): the blocks whose overlap tensors share a fold domain (GPW: one lattice basis
    //! on one ladder, at several k) collocate TOGETHER (\c BlockedPairProjection::Contract), through the first one's \c applyFolded -- one box walk for all of them; a block in
    //! no domain, or alone in its domain, contracts through its own forward as before (bit for bit).
    Projections ForwardBlocks(const std::vector<FoldBlockRef>& blocks, const std::vector<FoldBlockD>& Ds) const override
    {return itsTables.Contract(blocks, Ds, ProjectionRoute::Ball);}
    //! ρ̃ on my plane-wave fit basis: a pure function of the density, so a density may keep it (\c ProjectionKey).  The star-average
    //! bucket is a ledger label only, so it is not part of the key.
    std::optional<ProjectionKey> ContentKey() const override {return ProjectionKey{"rho tilde", itsSF->Instance().Serial()};}
    //! \copydoc PairProjector<dcmplx>::Stage -- the level collocation, when every block collocates on a ladder over my fit basis (GPW):
    //! ρ̃ is then its \c Ball finish, and the raw-raster projector finishes the same kept levels (one collocation per density for both).
    const PairProjector<dcmplx>* Stage(const std::vector<FoldBlockRef>& blocks) const override
    {
        return itsTables.Realizes(ProjectionRoute::Levels, blocks) ? itsLevels.get() : nullptr;
    }
    //! ρ̃ from the kept levels: FFT per level, combined over each level's own {G} (\c LevelFinish::Ball).
    Projections Finish(const Projections& staged) const override
    {
        if (staged.IsEmpty()) return Zero();
        return Projections(staged.Levels().Ball());
    }
    //! The IBZ star-average of ρ̃: my functions are plane waves, so a point op permutes their G's.
    void StarAverage(Projections& p, const Symmetry::StarGroup& group) const override
    {
        if (group.IsTrivial()) return;
        qchem::report::Timed timed(itsBucket);
        ΔG_Map rho=std::move(p).GMap();   // moved out, averaged in place, moved back
        GMapStarField f(rho);
        group.StarAverage(f);
        p=Projections(std::move(rho));
    }

private:
    //! The projection VIEW for one orbital block, over its OVERLAP table, by the block's instance (as every fitter).
    template <class U> const GSpacePairProjectionIntegrator<U>& Integrator(const Orbital_1E_IBS<U>& orb) const
    {
        auto& cache=Cache<U>();
        std::lock_guard<std::mutex> lock(itsCacheLock.m);
        return cache.GetOrFill(orb.Instance(), [&]{return GSpacePairProjectionIntegrator<U>(itsTables.template Table<dcmplx>(orb));});
    }
    template <class U> InstanceSlotMap<GSpacePairProjectionIntegrator<U>>& Cache() const
    { if constexpr (std::is_same_v<U,double>) return itsIntR; else return itsIntC; }

    std::shared_ptr<const cFIT_SF_Ortho> itsSF;   //!< the plane-wave fit basis (its overlap face)
    const G_RasterTransform*           itsRT;     //!< ...its raster
    BlockedPairProjection<dcmplx>      itsTables; //!< the orbital blocks' overlap tables against it
    std::string                        itsBucket; //!< the star-average's ledger row
    std::shared_ptr<const PairProjector<dcmplx>> itsLevels;   //!< my stage (the level collocation on itsSF)
    mutable InstanceSlotMap<GSpacePairProjectionIntegrator<double>> itsIntR;   //!< real TRIM blocks
    mutable InstanceSlotMap<GSpacePairProjectionIntegrator<dcmplx>> itsIntC;   //!< Bloch blocks
    qchem::LazyLock itsCacheLock;
};

} //namespace
