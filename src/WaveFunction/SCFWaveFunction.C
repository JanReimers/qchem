// File: SCFWaveFunction.C  The SCF-driver face of a wave function.
//! \file WaveFunction/SCFWaveFunction.C
//! \brief The SCF-driver face of a wave function.
//! \ingroup qcWaveFunction
//
// Interface Segregation: WaveFunction is the const, queryable "what is the electronic state"
// interface that every client uses (testers, persistence, future property/post-HF code).
// SCFWaveFunction adds the mutating, iteration-driving methods that ONLY the SCFIterator
// calls.  A wave function that is not produced by an SCF loop (e.g. deserialized from disk,
// or a future post-HF result) implements WaveFunction but NOT SCFWaveFunction.
//
// Virtual inheritance: Blocked_WF reaches WaveFunction along more than one path, so
// SCFWaveFunction inherits it virtually to keep a single shared WaveFunction subobject.
export module qchem.WaveFunction.SCF;
import std.compat;
export import qchem.WaveFunction;
export import qchem.Hamiltonian;
export import qchem.ChargeDensity;
export import qchem.Orbitals;
export import qchem.SCFAccelerator.FDFloor;   // FDFloor: the [F,D] roundoff floor the run can deliver (FDFloor face below)
export import qchem.Symmetry.Irrep;
export import qchem.BasisSet.FunctionLabels;   // FunctionLabel (MakeBasisLabels: the usage heat map's row labels)
export import qchem.ElectronConfiguration.OccupationPolicy;  // the fills consume the iterator's policy (V1.11 inc 3)

namespace qchem::WaveFunction
{

using Hamiltonian::tHamiltonian;
using ChargeDensity::rDM_CD;
using ChargeDensity::tDM_CD;
using ChargeDensity::ρ;
using Orbitals::Orbitals;

//! \brief One block of a BASIS-USAGE record: the occupation-weighted Mulliken gross population per basis function,
//! \f$P_i=(DS)_{ii}\f$, of the functions of one irrep (one spin channel).  \a irrep is the block's REPORT label (\c Irrep::Label: "s↑",
//! "A1g", never padded); a crystal's k-blocks are SUMMED into one block per spin (\c MakeBasisUsage).
export struct BasisUsageBlock
{
    std::string irrep;   //!< the block's label (a crystal's k-sum: "Σk" plus the spin)
    rvec_t      pop;     //!< one entry per basis function, in the block's function order; sums to the block's electrons
};
//! A whole wave function's basis usage: every block, in the order the wave function holds them.
export using BasisUsage = std::vector<BasisUsageBlock>;
//! \brief The LABELS of one basis block's functions (the usage heat map's rows; user ruling 2026-12-03, option A), keyed by the block's
//! SPATIAL label (the usage block's label without its spin arrow; a crystal's k-sum "Σk").  \a labels empty = the block does not name
//! its functions (\c FunctionLabels_IBS not implemented: a plane-wave or δ-fit block), filed "none".
export struct BasisLabelBlock
{
    std::string                                           irrep;    //!< the spatial label ("s", "A1g", "Σk")
    std::optional<std::vector<BasisSet::FunctionLabel>>   labels;   //!< one per function, in the block's order; none = not named
};
export using BasisLabels = std::vector<BasisLabelBlock>;

export template <class T> class tSCFWaveFunction : public virtual tWaveFunction<T>
{
public:
    using tWaveFunction<T>::GetOrbitals; //keep the const overload visible alongside the mutable one

    virtual void       DoSCFIteration  (tHamiltonian<T>&,const ρ*)      =0;
    //! Iteration-0 seed step: build the Fock from a \a seed density, diagonalize, fill, and return the FIRST
    //! real (matrix-backed) density.  Bundles the DoSCFIteration+FillOrbitals+MakeChargeDensity the SCFIterator
    //! used to do by hand; the tDM_CD return makes explicit that a numeric/fit seed yields a genuine density
    //! matrix (the seam where a ScalarFunction seed / HF-bootstrap will land -- see project_numericcd_refactor).
    //! Iteration-0 seed: build the Fock from \a seed, diagonalize, fill, and hand back the first real
    //! density.  BUILDS it, hence the owning return (V1.25 -- it used to be a raw pointer the caller had to
    //! know to adopt).
    //! \a pol is the run's occupation policy (the SCFIterator's slot).  At seed time it is in its DEFAULT
    //! state -- prescribed integer fill, kT=0, no MOM -- which is what a seed fill SHOULD do (no
    //! self-consistent spectrum exists yet to redistribute over); the old implicit version of this fact
    //! lost charge on metals when anything assumed otherwise (the D11 lesson).
    virtual std::unique_ptr<tDM_CD<T>> Init(tHamiltonian<T>&,const ρ* seed,
                                            OccupationPolicy<T>& pol, double mergeTol)=0;
    //! \brief Direct-min hook: assemble every block's Fock from \a H, THE HAMILTONIAN AT the density the orbitals sit at, and ask each
    //! block's accelerator for its (un-taken) geodesic step; no orbital moves.  Returns false if any block wants to diagonalize (the
    //! seed step, or [F,D] above the engage gate): the caller then takes a fixed-point step.
    //! The CALLER owns the refresh (user ruling 2026-12-07, "yes approve lane A's signature change"; OpenWork [G7] "GDM below the
    //! energy floor"): \c RefreshFor(wholeBasis, cd) builds it, \c Read(wholeBasis, cd) reuses the refresh a line-search [F,D] trial
    //! already ran at that same density -- one collocation and one integrate-back saved per step.  A Read for a density the terms
    //! were not refreshed at throws (the DensityID stamp check), never a stale Fock.
    virtual bool       BuildFockAndComputeSteps(const Hamiltonian::tHamiltonianAt<T>& H) =0;
    //! \brief The orbital gradient [F,D] AT A LINE-SEARCH TRIAL, in BOTH measures (\c SCFAccelerators::FDReading: the stop gate's [F,D]_occ,
    //! every block's \c GradientNorm(OrbitalGradient(F', D')) folded by \c OccupiedNorm, and the worst block's, which the accelerators'
    //! own gates read; OpenWork row 386, hub face and its rename from GradientNormAt approved by the user 2026-12-21: "Yes to both, rename to FDAt"), with NO accelerator side effect: \a H is the Hamiltonian AT the
    //! trial's density (the orbitals already moved there by \c MoveOrbitals; the caller refreshed it, as for
    //! \c BuildFockAndComputeSteps), each block's Fock is read from it and measured against the block's current D' -- nothing is fed to
    //! an accelerator, nothing stored.  The direct minimiser's line search asks it once the energy can no longer resolve a step (its
    //! energy floor, OpenWork 3D).
    virtual SCFAccelerators::FDReading FDAt(const Hamiltonian::tHamiltonianAt<T>& H) =0;
    //! \brief THE [F,D] ROUNDOFF FLOOR this state can deliver (OpenWork row 381, ruling A; hub face approved by the user 2026-12-20: "1(a)
    //! and 2(a), both faces", named FDFloor to pair with the deck's MinFD): the rigorous roundoff bounds of every block's [F',D'] measure
    //! with their calibrations (\c SCFAccelerators::FDFloor), folded in the stop measure [F,D]_occ (\c SCFAccelerators::FoldedFloor; OpenWork
    //! row 386, user 2026-12-21).  The stop gate is max(MinFD, FDFloor().Floor()).
    //! The bounds are read at each block's Fock of the LAST build (\c CalculateH / \c BuildFockAndComputeSteps) and its CURRENT D', and the
    //! terms' own roundoff at \a H (the Hamiltonian at the state the caller judges); a magnitude bound, so the one step between the two
    //! densities does not matter.  Cost: three real O(n^3) products per block, plus the terms' bound (an O(N^4) J/K sum on an HF run).
    virtual SCFAccelerators::FDFloor FDFloor(const Hamiltonian::tHamiltonianAt<T>& H) const =0;
    //   move the orbitals to geodesic fraction t (commit=false is a line-search trial) and refill.
    //! Move the orbitals to geodesic fraction \a t (\a commit=false is a line-search trial) and REFILL
    //! under \a pol.  The direct-min driver passes a \c HeldOccupationPolicy (keep the stored occupied
    //! block) for its trials -- a POLICY, not a flag (V1.11 inc 5; the old \c holdBlock bool is gone).
    virtual void       MoveOrbitals    (OccupationPolicy<T>& pol, double t, bool commit, double mergeTol) =0;
    virtual void       FillOrbitals    (OccupationPolicy<T>&, double mergeTol)  =0;
    virtual Orbitals*  GetOrbitals     (const Irrep&)                           =0; //mutable access for the loop
    //! \brief BUILDS this fill's BASIS USAGE (CleanCode D-EMITAT-LOOP): per block, the occupation-weighted Mulliken population of
    //! every basis function, \f$P_i=(DS)_{ii}\f$ -- which functions carry the density, the GUI's heat map (holes, hopping).
    //! The SCF loop asks it once per iteration ROW (the row carries it; a facade files the committed one as \c scf.basisUsage.usage).
    //! A crystal's k-blocks (\c Symmetry::MergeAcrossIrreps) are SUMMED per spin, each weighted by \f$w_k\f$ (an IBZ block's occupations already carry its star), to one
    //! array the size of the cell's basis: the per-cell population of each Bloch sum's atomic function.  On an IBZ wedge a
    //! representative stands for its whole star, so functions a point operation permutes (p_x and p_y, equivalent sites) are
    //! not averaged; every (site, LMultiplet) total is exact.  Cost: one \f$(DS)_{ii}\f$ per block, nothing beside a Fock build.
    virtual BasisUsage MakeBasisUsage  () const =0;
    //! The labels of the blocks \c MakeBasisUsage reports, ONE per spatial block (the spin channels share their functions; a crystal's
    //! k-blocks share the cell's, filed once as "Σk").  Cost: a pass over the LMultiplets, once per run (the facade files it beside the usage).
    virtual BasisLabels MakeBasisLabels () const =0;

    // NB: the occupation face is GONE from the wave function (V1.11 increment 3; SCFStrategyPlan §5b).
    // SetMOM / SetSmearing / GetEntropyTerm / AdoptMOMReference / ReleaseMOMReference were post-ctor
    // configuration and side-channel state -- every concrete WF defended against the un-configured
    // window, and the seed fill lived inside it (the D11 charge loss).  All of it now lives on the
    // SCFIterator's OccupationPolicy slot: configuration arrives via OccupationPolicy::Configure, the
    // MOM references (grid-continuation adoption, the 0h guard's release) are policy state keyed by
    // Irrep, and the run's Mermin −TS is read from OccupationPolicy::EntropyTerm() after a fill.
};

export using SCFWaveFunction  = tSCFWaveFunction<double>;
export using cSCFWaveFunction = tSCFWaveFunction<dcmplx>;

} //namespace
