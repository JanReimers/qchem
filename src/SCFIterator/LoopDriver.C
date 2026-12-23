// File: LoopDriver.C  The LOOP-FACE seam of SCF convergence (doc/SCFStrategyPlan.md).
//! \file SCFIterator/LoopDriver.C
//! \brief The LOOP-FACE seam of SCF convergence (doc/SCFStrategyPlan.md).
//! \ingroup qchem
//
// One SCF macro-iteration's density update, as VIRTUAL DISPATCH instead of an `if (WantsLineSearch())`
// mode conditional.  Two concretes:
//   * FixedPointDriver -- diagonalise the (mixed-density) Fock, then density-mix (the classic SCF step).
//   * DirectMinDriver  -- a geodesic line search drives the energy down directly (GDM/OT), NO mixing.
// A future OT driver, or GDM+smearing, is just another concrete.
//
// WHY the driver lives at the ITERATOR level (not on the accelerator, where the mode `WantsLineSearch()`
// is queried): the accelerator sits BELOW the wavefunction / mixer / Hamiltonian in the library DAG (it
// imports only Symmetry.Irrep + LASolver), so it cannot see the objects a step drives.  The full
// Tell-Don't-Ask (the accelerator performs the step) would invert the DAG.  So the accelerator reports its
// MODE and the iterator selects the driver; the step BODY is polymorphic.
//
// The SCFIterator owns the density LIFECYCLE (SetWorkingCD / lineage, DirectMinStep); the driver reaches it
// through the LoopContext callbacks, so no iterator internals leak into the seam.
export module qchem.SCFIterator.LoopDriver;
import std.compat;
import qchem.Hamiltonian;
import qchem.Timing;      // report::Timed / TimingWindow (the timing ledger)
import qchem.WaveFunction.SCF;   // tSCFWaveFunction + OccupationPolicy (re-exported; the fill's policy arg)
export import qchem.DensityMixing.DensityMixer;   // tDensityMixer<T> (the density-face seam)
import qchem.ChargeDensity;                        // tDM_CD<T>

export namespace qchem::SCFIterator
{

//! The per-iteration handles + iterator callbacks a loop driver needs.  The SCFIterator populates it each
//! macro-iteration; \c cur / \c old point at itsCD / itsOldCD (so they reflect the installed density), and
//! the two callbacks keep the lineage-sensitive lifecycle behind the iterator's own code.
template <class T> struct LoopContext
{
    typedef std::shared_ptr<qchem::ChargeDensity::tDM_CD<T>> cd_t;
    qchem::Hamiltonian::tHamiltonian<T>*      H;
    qchem::WaveFunction::tSCFWaveFunction<T>* wf;
    qchem::OccupationPolicy<T>*               pol;    //!< the iterator's occupation slot (V1.11 inc 3)
    qchem::DensityMixing::tDensityMixer<T>*   mixer;
    cd_t*  cur;         //!< &itsCD   (reflects the newly installed working density)
    cd_t*  old;         //!< &itsOldCD
    double mergeTol;
    double Eold;
    std::function<void(cd_t)>          installNew;    //!< itsOldCD=itsCD; SetWorkingCD(x)  (lineage-safe)
    std::function<cd_t(double,double)> directMinStep; //!< the iterator's geodesic line-search step (Eold, mergeTol)
    //! THE convergence measure (D-MINDRHO, 2026-10-22): \f$\int|\rho_{out}-\rho_{in}|/N\f$ on the run's real-space quadrature
    //! (in, out); the driver writes it to \c *residualOut, evaluated where both densities still exist.
    std::function<double(const qchem::ChargeDensity::ρ&, const qchem::ChargeDensity::ρ&)> residual;
    double* residualOut = nullptr;
    //! THE LAST MOMENT BOTH OF THIS STEP'S DENSITIES EXIST AND ARE ACTIVE (2026-11-09): (D_in that built this Fock, D_out of its
    //! diagonalisation), called before installNew supersedes D_in, before the residual, and before Mix replaces D_in.  The iterator forms the first-order energy E_T there (see
    //! tSCFIterator::TaylorEnergy).  Optional: a null callback is skipped.
    std::function<void(const qchem::ChargeDensity::ρ& in, const qchem::ChargeDensity::tDM_CD<T>& out)> beforeMix;
    //! THE MIX of a fixed-point step (working D_out, old): the iterator's, which owns both the mixer and the accelerator and so can
    //! pass D_out through while the Fock accelerator extrapolates (\c tAdaptiveMixer::PassThrough).  Null: \c mixer->Mix.
    std::function<double(const qchem::ChargeDensity::tDM_CD<T>& working, const qchem::ChargeDensity::tDM_CD<T>& old)> mix;
};

//! The loop-face: perform one iteration's density update; returns ‖Δρ‖.
template <class T> class tLoopDriver
{
public:
    virtual ~tLoopDriver() {}
    virtual double Step(const LoopContext<T>&) const = 0;
};

//! After a mix: the field the NEXT Fock is built from remembers the exact DM density it was mixed FROM, so a
//! quadrature consumer (XC) can reach ρ[D] through tDM_Sourced_CD while Hartree keeps the preconditioned
//! field.  PROVENANCE, seated by the driver -- the one actor holding both -- through the density's own sink
//! face (V1.18: the mixer used to courier it).  A D-mixer's Fock density IS the DM density and has no sink,
//! so this is a no-op there.  Must follow Mix (that is what allocates the new field) and go through
//! FockDensity (a polarized view re-seats its channels in that call).
template <class T> void SeatDMSource(const qchem::DensityMixing::tDensityMixer<T>& mixer,
                                     const std::shared_ptr<qchem::ChargeDensity::tDM_CD<T>>& cur)
{
    if (auto* sink=dynamic_cast<const qchem::ChargeDensity::tDM_SourceSink<T>*>(mixer.FockDensity(*cur)))
        sink->SetDMSource(cur);
}

//! Classic fixed-point step: diagonalise the (mixed-density) Fock, refill, then fold rho_out into rho_in.
template <class T> class FixedPointDriver : public tLoopDriver<T>
{
public:
    double Step(const LoopContext<T>& c) const override
    {
        c.wf->DoSCFIteration(*c.H, c.mixer->FockDensity(**c.cur));  // eigen orbitals from the (mixed) Fock
        c.wf->FillOrbitals(*c.pol, c.mergeTol);
        typename LoopContext<T>::cd_t fresh;
        {
            qchem::report::Phase censusPhase("install"); qchem::report::Timed timed("scf: new density from D (install + lineage)");
            fresh=typename LoopContext<T>::cd_t(c.wf->MakeChargeDensity());
        }
        // BOTH DENSITIES LIVE AND ACTIVE: D_in (the working density, or the mixer's own copy) before installNew supersedes it and
        // before Mix replaces it; and before the residual, which samples D_out on the XC mesh -- that sampler caches one density,
        // so E[D_in] asked after it re-sampled D_in (MnO PulD: 27 -> 38 samplings, measured 2026-11-09).
        if (c.beforeMix) c.beforeMix(*c.mixer->FockDensity(**c.cur), *fresh);
        {
            qchem::report::Phase censusPhase("install"); qchem::report::Timed timed("scf: new density from D (install + lineage)");
            c.installNew(std::move(fresh));
        }
        // THE RESIDUAL, before Mix replaces the field: rho_in is the density THIS Fock was built from (the mixer's
        // presentation for Kerker/Pulay; the working D for linear mixing -- FockDensity of the previous working D).
        if (c.residualOut)
        {
            qchem::report::Phase censusPhase("residual"); qchem::report::Timed timed("scf: convergence residual");
            const auto pair=c.mixer->ResidualDensities(**c.cur);    // a field mixer's like-for-like pair; empty for a D-mixer
            *c.residualOut = pair.in ? c.residual(*pair.in, *pair.out)
                                     : c.residual(*c.mixer->FockDensity(**c.old), **c.cur);
        }
        qchem::report::Phase censusPhase("mix"); qchem::report::Timed timed("scf: density mix (Kerker/linear/Pulay)");
        const double d = c.mix ? c.mix(**c.cur, **c.old) : c.mixer->Mix(**c.cur, **c.old);   // fold rho_out into rho_in
        SeatDMSource(*c.mixer, *c.cur);
        return d;
    }
};

//! Direct minimisation (GDM / OT): a geodesic line search drives the energy down directly, NO mixing.
template <class T> class DirectMinDriver : public tLoopDriver<T>
{
public:
    double Step(const LoopContext<T>& c) const override
    {
        c.installNew(c.directMinStep(c.Eold, c.mergeTol));
        if (c.residualOut)   // no mixing: the distance between successive iterates
        {
            qchem::report::Phase censusPhase("residual"); qchem::report::Timed timed("scf: convergence residual");
            *c.residualOut=c.residual(**c.old, **c.cur);
        }
        return (*c.cur)->GetChangeFrom(**c.old)/(*c.cur)->GetTotalCharge();
    }
};

} //namespace
