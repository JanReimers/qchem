// File: SCFIterator/SCFIterator.C  Interface for an object that manages SCF convergence.
//! \file SCFIterator/SCFIterator.C
//! \brief Interface for an object that manages SCF convergence.
//! \ingroup qchem
module;
#include <cassert>   // AdoptMOMReference's OrbitalView cross-cast guard
export module qchem.SCFIterator;
import std.compat;
import qchem.SCFIterator.Types;
import qchem.ElectronConfiguration;
export import qchem.SCFAccelerator;
export import qchem.SCFAccelerator.FDFloor;   // FDFloor: the stop floor the facade files as a policy row
export import qchem.WaveFunction;
import qchem.WaveFunction.SCF;
export import qchem.WaveFunction.Factory;   // the facade builds the wave function it hands the iterator (group E)
import qchem.ElectronConfiguration.OccupationPolicy;   // the iterator's occupation SLOT (V1.11 inc 3)
export import qchem.SCFParams;
export import qchem.ChargeDensity.Seed;   // SeedStrategy / MakeSeedDensity
export import qchem.UnitCell;   // UnitCell: what a SolidSCFIterator demands
import qchem.MeshFactory.Maker; // qcMesh::MeshParams + MeshMaker: the mesh a SAD seed integrates itself on
import qchem.LASolver.NearNullSubspace;   // NearNullSubspace: the nnW column's directions (TraceColumns::nearNull)
import qchem.LASolver;   // qchem::Ortho (the basis-overlap orthogonalisation knob, forwarded to the WF)
import qchem.BasisSet.Orbital_DFT_IBS;   // BasisSet::FIT_SF_ABS<T> (the G-space fit basis for Kerker rho-tilde extraction)
export import qchem.DensityMixing.DensityMixer;   // tDensityMixer<T> (the density-face of SCF convergence)
import qchem.SCFIterator.LoopDriver;   // tLoopDriver<T> + Fixed/DirectMin concretes (the loop-face seam)
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

export using qchem::EnergyBreakdown;
using qchem::ChargeDensity::tDM_CD;
using qchem::ChargeDensity::ρ;

export namespace qchem::SCFIterator
{

//! R2.7 (doc/SCFRobustnessPlan.md P2): NO DEAD GATE.  At the iteration that declares convergence, a LIVE [F,D] gate (MinFD set,
//! not off) reading EXACTLY 0.0 was never computed -- [F,D] arrives from the accelerator's GetError(), and a commutator
//! FDS-SDF is never exactly zero in floating point -- so the pass is the gate's absence, not its verdict (evidence G3: the Null
//! accelerator's [F,D] = 0 passed MinFD on every Kerker/Pulay run for months).  Throws.  Exported for the unit test.
//! NOT applied to Δρ/N: an exact 0 there is legitimate -- a density-INDEPENDENT Hamiltonian (a one-electron atom, A_*_E1/DE1)
//! reproduces its seed bit for bit at iteration 1 (measured 2026-10-30: 13 atom tests).
void RequireLiveGates(double FD, const Gate& minFD, size_t iteration);

//! \brief The line minimum a halving line search has bracketed (lane A 2026-11-13; doc/SCFRobustnessPlan.md B6(a)).
struct LineMinimum
{
    double t;    //!< the parabola's vertex t*
    bool   ok;   //!< the parabola is convex and t* lies inside the bracket (0, 2t); false = keep the halving t (the FALLBACK)
};
//! \brief The vertex of the parabola through (0, \a E0), (\a t, \a Et), (2\a t, \a E2t): a halving search that rejected 2t and
//! accepted t has E0 > Et < E2t, which brackets a minimum.  Not \c ok when the three points are not convex (curvature <= 0) or the
//! vertex falls outside (0, 2t); the caller then keeps t.  A pure function, exported for the unit test.
LineMinimum ParabolicLineMinimum(double E0, double t, double Et, double E2t);
//! \brief The longest step GDM's FLOOR PATH may commit, as a multiple of the model (diagonal-Hessian) step (OpenWork [G7], c9541f5d8).
//! Below the energy floor the line search judges on ||[F,D]||^2, which it can extrapolate past the model step; the energy path never
//! goes past t = 1 (its parabola is refused outside its bracket, and its start is the step memory, <= 1).  Exported so the trace test
//! can state each path's bound.
constexpr double GDMMaxFloorT=2.0;

//! \brief THE RIGOROUS HALF of GDM's energy floor (OpenWork 3D, lane B 2026-12-02): the orbital gradient G = ||[F',D']||_F below which
//! NO step on the occupied-virtual manifold can lower the energy by more than \a sigmaE, so an energy line search cannot judge it.
//!
//! Derivation (one block, occupancy capacity g per orbital: D' = gP; the energy expanded to second order in the anti-Hermitian
//! rotation kappa_ai, in the DIAGONAL approximation of the orbital Hessian, whose ai entry is g(e_a - e_i) >= g*Delta for an aufbau
//! fill with HOMO-LUMO gap Delta):
//!   E(kappa) - E(0) = 2g Re sum_ai F_ai kappa_ai^* + g sum_ai (e_a - e_i) |kappa_ai|^2 ,
//! minimised by kappa_ai = -F_ai/(e_a - e_i), a decrease of  g sum_ai |F_ai|^2/(e_a - e_i)  <=  g sum_ai |F_ai|^2 / Delta.
//! The gate's G: [F',D']_ai = g F_ai and [F',D']_ia = -g F_ia, so G^2 = 2 g^2 sum_ai |F_ai|^2, and the largest decrease is
//!   dE_max = G^2 / (2 g Delta) .
//! Several blocks (k points, spins) carry BZ weights summing to 1, and G is the WORST block, so dE_max bounds the total too.  The
//! true Hessian adds the density response (Coulomb: stiffer, so a smaller decrease; the measured NaF mode was 2.47x stiffer), which
//! makes dE_max an UPPER bound on what a step can buy.  E can resolve the step only when dE_max > sigmaE:
//!   G_floor = sqrt( 2 g Delta sigmaE ) .
//! \a sigmaE is the CALIBRATED half (\c SCFParams::GDMEnergyNoise x eps_mach x |E|); the two meet in \c tSCFIterator::DirectMinStep
//! only.  Returns 0 (no floor) when \a gap <= 0 (a metal or a non-aufbau fill: the diagonal model has no lower bound there).
double GDMEnergyFloorFD(double capacity, double gap, double sigmaE);

//! \brief What a direct-min stage's line search did at the ENERGY FLOOR (OpenWork 3D): below \c GDMEnergyFloorFD the energy cannot
//! judge a step, so the search accepts a trial on the DECREASE OF [F,D] instead (E has no vote; its drift is recorded).  The facade files it as policy
//! GDMEnergyFloor after the stage; the iterator prints it as a hand-off when it first fires.
//! \brief A DEGENERATE LEVEL FILLED BY INTEGERS at the stage's first fill (user ruling 2026-12-17, "(b) with (c), warn not refuse"): per
//! block, a level -- orbitals within the stage's \c MergeTol of its lowest -- that holds some electrons but not all, unevenly (orbital by
//! orbital).  Such a fill picks an orientation the Hamiltonian does not: the SCF then has a FLAT direction (rotations inside the shell)
//! and may crawl along it.  A FACT for the facade, which owns the policy (DegenerateIntegerFill): it warns and advises.
struct DegenerateFillRecord
{
    struct Level
    {
        std::string block;       //!< the block's label (Irrep::Label)
        double      energy=0;    //!< the level's lowest eigenvalue (Ha)
        size_t      orbitals=0;  //!< orbitals in the level
        double      electrons=0; //!< electrons the fill put in it
    };
    std::vector<Level> levels;   //!< empty = no degenerate level was split
};

struct EnergyFloorRecord
{
    bool   fired        = false;   //!< the stage reached the floor at least once
    size_t iteration    = 0;       //!< the first iteration it did
    double fd           = 0.0;     //!< [F,D] then (the gate's measure)
    double bound        = 0.0;     //!< GDMEnergyFloorFD: the rigorous half, evaluated
    double sigmaE       = 0.0;     //!< the calibrated half: GDMEnergyNoise x eps_mach x |E| (Ha)
    double calibration  = 0.0;     //!< SCFParams::GDMEnergyNoise
    double gap          = 0.0;     //!< the HOMO-LUMO gap Delta the bound read (Ha)
    double capacity     = 0.0;     //!< g, the level capacity (2 unpolarized, 1 per spin channel)
    size_t onFD         = 0;       //!< steps accepted on the [F,D] decrease
    double eDrift       = 0.0;     //!< E(0) of the last floor step minus E(0) of the first (Ha): what E did while it had no vote
    double curvature    = 1.0;     //!< kappa: the MEASURED step curvature over the gap model's (1/t* of the last line minimum), scaling Delta
    double unresolved   = -1.0;    //!< >= 0: the floor was MEASURED, not predicted -- an E-path accept lowered E by only this (Ha, < 10 sigmaE)
};

//! \brief ONE CELL of the SCF iteration row: one column of the trace, as the console prints it AND as a plot wants it.
struct IterationCell
{
    enum class Scale { Linear, Log };      //!< how a plot shows it: Log for a convergence measure (its |value|)
    std::string           title;           //!< the header label ("Etotal", "[F,D]", "Δρ", "ρ_mix", "m_site", ...)
    std::optional<double> tolerance;       //!< the gate shown as "(1e-07)" under the label; absent for a column that gates nothing
    double                value;           //!< the number plotted -- NaN when the cell has none (a "----", a blank cfg)
    std::string           text;            //!< the cell exactly as the console prints it, padding stripped (flags, tags kept)
    Scale                 scale = Scale::Linear;
    //! One of the SCF's CONVERGENCE GATES ([F,D], Δρ, ΔE/E, a stated Δ[F,D], the virial where it holds), whether or not the run
    //! turned it on: an absent \c tolerance on a gate cell is that gate OFF.  A run gated on the energy alone shows its [F,D]
    //! cell as a gate with no threshold -- what a front end needs to say "converged on energy only" (lane G, 2026-11-30).
    bool                  gate = false;
};

//! \brief ONE GATE AT ONE ITERATION, read off a row's gate cells (\c IterationRow::Gates): the one formatter both the console's
//! "the last iterate" text and the run report's \c result.gates are written from.
struct GateReading
{
    std::string           title;       //!< the column's title ("[F,D]", "Δρ", "ΔE/E", ...)
    std::optional<double> threshold;   //!< the gate; absent = this gate is OFF for the run
    double                last;        //!< |value| at this iteration; NaN when the cell has none
    //! |value| < threshold, the iterator's own test; absent when the gate is off or the cell has no number.
    std::optional<bool>   met;
};

//! \brief THE STOP GATE'S [F,D] AT THE STATE THE RUN RETURNS (user ruling 2026-12-27, "Yes to all three": option (b) of
//! doc/Records/ReturnedStateGate.md).  A row's [F,D] is read from the Fock its step STARTS with; the state that step makes is what a stop
//! returns.  So a row that meets every gate is judged once more, on [F,D] at that state (at most one Fock build), and the run goes on when
//! it misses.  Decided from the iterate alone, for every kind and accelerator.
struct ReturnedFD
{
    double fd;       //!< [F,D]_occ at the returned state: what the gate judged
    double fdMax;    //!< its worst block
    double gate;     //!< the gate it was held to: MinFD, or the roundoff floor above it
    //! What the row itself read, before its step.  Absent when the row had already measured the state it made (an exact resume's first row,
    //! a row whose accelerator computed none): then nothing was built twice.
    std::optional<double> rowFD;
    bool Met() const {return fd<gate;}   //!< false on a NaN: not measured is never met
};

//! \brief ONE SCF ITERATION AS THE TRACE SHOWS IT (2026-10-31, OpenWork "The SCF iteration row has two homes"): the cells of
//! THIS run's layout, in display order -- the console writes them, the Observer receives them, built from ONE column list,
//! so a column added to a layout appears in both with no second edit.  It retired \c SCFProgress, whose five numbers were
//! a hand-picked subset (no Δ[F,D], ρ_lost/N, ρ_mix, accel, gap, ... and no titles or tolerances) with an ABSOLUTE |ΔE| that
//! the solid console printed RELATIVE under the same name; the row is now exactly the console's (controller ruling).
//! A few cells are the observer's only (\c ColumnData::onConsole: the error/epsilon ratios, of which the console shows the largest).
//! Built every iteration of a run that prints a trace OR has an observer.
struct IterationRow
{
    size_t                     iteration;
    std::vector<IterationCell> cells;      //!< excludes "#": this layout's columns, in display order
    //! \brief THIS iteration's full energy breakdown, of which the "Etotal" cell is \c GetTotalEnergy().
    //!
    //! Carried because a total energy alone cannot tell a healthy run from a collapsed one, but its TERMS
    //! can: a low-G charge runaway roughly DOUBLES the Hartree term \c Eee while the total stays a
    //! plausible negative number (MnO 2026-08-25: 13.48 -> 29.0 -> 35.1 Ha across three collapse arms,
    //! ranked correctly by \c Eee alone) -- and the probes read terms (Eee, the site moments) that are not columns.
    EnergyBreakdown            eb;
    //! \brief THIS iteration's BASIS USAGE (CleanCode D-EMITAT-LOOP; the wave function's \c MakeBasisUsage), at full precision: per block
    //! (a crystal's k-blocks summed per spin) the population of every basis function -- the GUI's live heat map reads it here.  A
    //! facade files the last row's as \c scf.basisUsage.usage and a thinned history as \c scf.basisUsage.usageHistory.  The row's other per-iteration
    //! report fields ride on \c eb: the integrated site moments (\c eb.charge.siteMoments) and which rho XC was served from
    //! (\c eb.charge.xcRho), once \c scf.siteMoments and \c scf.xcRhoRoutes.
    qchem::WaveFunction::BasisUsage usage;
    //! The value of the cell titled \a title, NaN when this layout has no such column -- for a caller that consumes one
    //! number by NAME (the facade's detectors read "[F,D]" and "Δρ"; the density column's title is \c tHamiltonian::DeltaRhoLabel).
    double ValueOf(std::string_view title) const;
    //! Every gated cell with its value, its gate and whether it was met, in display order: "[F,D] 2.42e-04 > 1.00e-05 (missed),
    //! Δρ 3.01e-05 < 1.00e-04 (met)" -- what a run that stopped on this row still lacked, in the console's own titles (a
    //! facade's failure message reads it).  "no gated column" when the layout gates nothing.
    std::string GatesText() const;
    //! \brief This row now speaks for the state the run RETURNED: its [F,D] and [F,D]max cells take \a r's values, so every reader of the
    //! last iterate (the failure message, \c result.gates, a saved state's residual) judges that state.  \c GatesText keeps the row's own
    //! reading beside it.
    void TakeReturnedFD(const ReturnedFD& r);
    std::optional<ReturnedFD> returned;   //!< set by \c TakeReturnedFD
    //! Every GATE cell of this row (\c IterationCell::gate), off ones included, in display order -- what \c GatesText prints
    //! (the ones that are on) and what a facade files as the run report's \c result.gates.
    std::vector<GateReading> Gates() const;
    //! \brief The "Etotal" cell's KIND: true when it is the first-order Taylor E_T = E[D_in] + Re Tr(F[D_in](D_out-D_in)) (a
    //! D-mixer's row), false when it is the exact E_KS[D_out] (a pass-through step, a field mixer, the GDM line search).  The
    //! console marks the row T or K (user 2026-12-18: "Its header should say E_T plainly, and a failure message should print the
    //! true energy beside it").  The cell's key stays "Etotal": a front end plots it either way, and reads this to label it.
    bool energyIsTaylor=false;
};

//! \brief What a STOPPED SCF's energy is, for its failure message (user 2026-12-18; OpenWork §3 "An iteration column that says
//! BASIS CONDITIONING vs GRIDS"): the exact \a eKS = E_KS[D_out] and, when the last row printed the first-order \a rowET, that
//! number and |E_T - E_KS| beside it -- E_T was misread as "1 Ha below the answer" on LiCoO2 TZV2P (row -185.49, E_KS -183.476).
std::string StopEnergyText(double eKS, std::optional<double> rowET);

//! Everything one SCF step exposes to the per-system iteration display (doc/GPWPlan1.md item 2).  The base
//! \c Iterate builds a fully-populated trace each iteration -- all fields, all cheap -- and hands it to the
//! virtual \c DisplayColumns; each system's subclass renders only the columns it shows.  Real-valued
//! throughout (energies/residuals are real for both the rX and cX paths).  This bundle keeps the iterator's
//! members private: the display virtuals READ the trace, they do not reach back into the iterator.
struct IterationTrace
{
    size_t iteration;
    EnergyBreakdown eb;      //!< the full breakdown (Etotal, virial, per-term energies)
    double relax;            //!< the mixer step size α (the ρ_mix column's number)
    const char* mixTag;      //!< ρ_mix identity: "Lin"/"Ker"/"Pul"
    const char* accelTag;    //!< the accelerator that PRODUCED this iterate ("DIIS"/"GDM"), "----" when none did (a plain or mixed step)
    int    accelCount;       //!< accel number (DIIS projection depth; 0 when not meaningful)
    double accelMinSV;       //!< DIIS conditioning: smallest singular value of the bordered B (NaN if none)
    double FD;               //!< [F,D]: THE STOP MEASURE [F,D]_occ (SCFAccelerators::OccupiedNorm; OpenWork row 386)
    double dFD;              //!< Δ[F,D]max = [F,D]max − [F,D]max_old (the MinDeltaFD stagnation gate's measure; OpenWork row 386)
    double dRho;             //!< the density change per electron, \c tHamiltonian::DeltaRho
    double dE;               //!< relative total-energy change ΔE/|E|
    size_t idealVirial;      //!< 2 (non-relativistic) or 1 (relativistic): the virial column shows GetVirial()+idealVirial
    bool   configChanged;    //!< did the occupied configuration change since the previous iteration? (the cfg '*')
    double lineT=std::numeric_limits<double>::quiet_NaN();   //!< the geodesic step's t (fraction of the model step); NaN off a geodesic
    bool   lineFallback=false;   //!< the line minimum's safeguard fired: the halving t was kept (the t_ls cell's 'h')
    bool   lineSearch;       //!< a committed GEODESIC step (GDM/OT) produced this iterate: NO density mixing -> ρ_mix shows "----"
                             //!< (a direct-min iteration that fell back to a mixed step is false: it mixed)
    double gridLostRel;      //!< signed grid-charge leak per electron, (∫ρ̃ − Tr(DS))/N (solids; 0 with no grid)
    bool   gFilter;          //!< the mixer's step applies a G-dependent filter (tDensityMixer::HasGFilter; the XC ρ column)
    // Frontier spectrum -- the gap column (solids show it always; molecules only under QCHEM_DIAGNOSTICS=frontier):
    double eHomo=0, eLumo=0, gap=0;
    bool   haveHomo=false, haveLumo=false, metallic=false, hole=false;
    // The ORDER PARAMETER column (the signed max-|μ| integrated site moment): shown on every polarized run; "----" when the
    // run has no basins to integrate over.
    bool   hasOrder=false;           //!< this iteration's breakdown carried site moments
    double order=0;                  //!< the signed max-|μ| site moment
    bool   energyIsTaylor=false;     //!< eb's total is the first-order E_T, not E_KS[D_out] (\c IterationRow::energyIsTaylor)
    bool   lineOnFloor=false;    //!< [F,D] judged the step (GDM's floor path, t in (0, GDMMaxFloorT]); else E did (t in (0, 1]) -- the t_ls cell's 'f'
    // The nnW column (TraceColumns::nearNull): the largest near-null weight of a frontier orbital (HOMO, LUMO, every hole orbital), NaN
    // when the column is off; nnHole = a hole orbital's weight is over kNearNullHoleWeight (the cell's 'n').
    double nnW=std::numeric_limits<double>::quiet_NaN();
    bool   nnHole=false;
    double FDmax=std::numeric_limits<double>::quiet_NaN();   //!< the worst block's [F,D] (the accelerators' measure; the "[F,D]max" column)
    // The λmin column (TraceColumns::lambdaMin, MinimumCheckPlan M3b): the lowest eigenvalue of THIS iterate's orbital Hessian, NaN when the
    // column is off; lambdaMinLoose = Davidson did not reach its residual in the applications allowed (the value is then its last Ritz
    // value, an upper bound on λ_min; the cell's '~').
    double lambdaMin=std::numeric_limits<double>::quiet_NaN();
    bool   lambdaMinLoose=false;
};

//! \brief ONE column of the SCF trace, carrying ALL THREE of its cells together.
//!
//! A trace column appears in three places -- the header label, the \c (tolerance) cell beneath it, and the
//! per-iteration value -- and they must agree.  They used to be written by three separate pieces of code,
//! so dropping a column meant remembering to drop its threshold too, and the lines silently stopped lining
//! up when you forgot.  Holding the three in one object makes that structural rather than a matter of care.
//!
//! A layout is therefore a LIST: \c AccumulateColumns builds it, and a subclass chooses the ORDER by when
//! it delegates to its base (V1.27, user design 2026-08-12).
struct ColumnData
{
    std::string title;                    //!< header label, e.g. "Δ[F,D]", "2+V/K", "ρ_lost/N"
    int         width = 10;               //!< DISPLAY width; padding is UTF-8 aware (Δ, ρ count as one column)
    //! The convergence threshold shown as "(1e-07)" under the label.  ABSENT (not a sentinel) for the
    //! columns that gate nothing -- ρ_lost/N is a health diagnostic, the gap and order parameter are probes.
    std::optional<double> tolerance;
    //! The per-iteration cell.  A callable rather than a field so the value comes from the SAME list as the
    //! label: a parallel "write the row" path is exactly what let the two drift apart before.
    std::function<void(std::ostream&, const IterationTrace&)> value;
    //! The cell's NUMBER (the \c IterationCell::value an observer plots), from the same trace -- NaN-returning where the text
    //! is a "----".  Beside the text writer, so the number cannot come from a parallel path either.
    std::function<double(const IterationTrace&)> number;
    IterationCell::Scale scale = IterationCell::Scale::Linear;   //!< Log for a convergence measure
    bool gate = false;   //!< a convergence gate's column, on or off (\c IterationCell::gate)
    bool onConsole = true;   //!< false: too much for the console's row; the observer's row and the run report carry it (the error/epsilon columns)
};

// Templated on the matrix element type T (rX/cX); SCFIterator is the <double> alias (atoms/
// molecules), cSCFIterator the <dcmplx> instantiation that drives single-k plane-wave DFT through
// the same assemble->diagonalize->fill->build-density loop.
//! What an explicit seed IS to the iterator (OpenWork §3 "A carried density is re-filled at kT = 0", 2026-10-21).  The
//! caller says it: only the composition root knows whether a density is a converged state of THIS graph -- a matrix-backed
//! seed is not enough (the Uniform and plane-wave strategy seeds are matrix-backed, in other block layouts).
enum class SeedRole
{
    Guess,           //!< build the iteration-0 Fock from it; the first working density is that Fock's fill (every strategy seed)
    WorkingDensity,  //!< a CONVERGED density of this basis and block layout (a restored state, an anneal / +-alpha / U-loop
                     //!< stage): when the run's occupation policy is not the default (kT > 0 or MOM) its iteration-0 fill is
                     //!< REDONE under that policy at the top of the first Iterate -- so a restored fixed point refills to itself
    AtSavedState,    //!< a restored state the run starts AT (the facade's policy RestoredStart says which: an exact resume, and a warm
                     //!< restore of the same spins on density mixing): as WorkingDensity, and the
                     //!< carried D then IS the first working density -- the first Fock is built from the saved state itself, not
                     //!< from a diagonalization of it.  (OpenWork §3, 2026-10-29: as WorkingDensity, beta-MnO2's exact resume took
                     //!< two undamped steps before the mixer saw it -- the iteration-0 fill and iteration 1 -- and a 6e-6 residual
                     //!< came back as drho 1e-2; the fresh mixer then walked 0.25 Ha away.)  Not for a PERTURBED stage (+-alpha, a
                     //!< new U, an anneal): those need that first step (see Initialize).
    Adopted,         //!< a CONVERGED state whose ORBITALS the caller installs (\c AdoptConvergedOrbitals: promote-and-verify, the
                     //!< two-run split, user ruling 2026-11-18): the seed becomes the working density and NOTHING is built from it --
                     //!< no Fock, no diagonalisation, no fill.  Such an iterator never iterates (\c Iterate THROWS): its client
                     //!< reads the adopted state, and one that fails its check is restarted on a fresh iterator.
};

//! \brief THE TRACE'S OPTIONAL COLUMNS, a POLICY from what the run IS (V1.27, lane A 2026-12-04): the facade states it from its setup and
//! the iterator lays out what it is handed (\c SetTraceColumns).  Before, the iterator's CLASS chose them (the solid subclass inserted
//! its columns), so a molecule on a raster or a gapless periodic run would have needed a new class.  Display only: no refusal, gate or
//! number reads it (the first-iterate refusal is the iterator's own behaviour, \c FirstEnergyRefusal, never a layout choice).
//! The virial is not here: the Hamiltonian answers it (\c IsVirialValid), whatever the layout.
struct TraceColumns
{
    bool rasterColumns = false;   //!< ρ_lost/N, XC ρ and samp/τ after Δρ: a run that collocates its density on a raster (GPW, plane waves)
    bool gapAlways     = false;   //!< the frontier gap as a permanent column (a periodic run: near-gapless flapping is its pathology);
                                  //!< false: the optional QCHEM_DIAGNOSTICS=frontier block
    //! The nnW column (OpenWork §3 "An iteration column that says BASIS CONDITIONING vs GRIDS", user 2026-12-18): the basis's near-null
    //! overlap directions, built ONCE per basis by the policy layer (policy NearNullTrace, the level it chose) for EVERY kind (\c
    //! SetNearNullTrace).  Null, or a subspace with no direction: no column.  It reads the frontier orbitals the gap is computed from on
    //! every row, whether or not the gap is a shown column.
    std::shared_ptr<const NearNullSubspace> nearNull;
    //! \brief THE λmin COLUMN (MinimumCheckPlan M3b; user ruling 2026-12-20 (2): "Yes, add both.  This opt-in would one of the expert type
    //! flags."): the lowest eigenvalue of each ITERATE's orbital Hessian, for investigating a stuck or crawling run.  The facade builds the
    //! probe (it owns the Hamiltonian's response kernel and the policy that the deck stated the column; \c SetLambdaMinTrace) and the
    //! iterator calls it once per row, after the fill, and prints what it returns.  Unset (the default): no column and no cost.  Off
    //! convergence a NEGATIVE value is normal (a walk crosses negative curvature), so nothing reads it: no gate, no verdict.
    struct LambdaMinCell
    {
        double value=std::numeric_limits<double>::quiet_NaN();   //!< the lowest Ritz value (Hartree); NaN: the probe could not answer
        bool   converged=false;                                  //!< its residual met the probe's tolerance
    };
    std::function<LambdaMinCell()> lambdaMin;
    //! \brief THE ERROR/EPSILON COLUMNS (user 2026-12-29: "as many samp/τ columns as we can think of.  It gives us instant visibility"): one per
    //! approximation in \c sources, its estimated energy error (\c EnergyBreakdown::ErrorEstimate) over \c target.  Probes: '!' above 1, "----"
    //! when no term made the estimate, and nothing in the SCF reads them.  The console shows the largest, named (err/ε), and all of them once at
    //! the end; every row's are in the observer's cells and in the run report's \c errorOverEpsTrace (user 2026-12-29).  Every kind's, handed as the nnW column is (\c SetErrorTrace).
    struct ErrorColumns
    {
        std::vector<ErrorSource> sources;     //!< the approximations this run makes, in display order (the facade knows them)
        double                   target=0.0;  //!< Ha: eps x atoms; 0 = the run states no accuracy, and no column shows
    };
    ErrorColumns errors;
};

//! \brief THE ITERATOR'S SCALAR-FREE FACE (V-CALC-IMP, lane B 2026-12-15; the user's N ruling 2026-12-15, the iterator half: "(i) the
//! non-template SCFIterator::SCFIterator face").  What a calculation asks of ANY run's iterator, real or complex: drive it, wire its
//! telemetry, read how it ended.  So the structure-neutral \c CalculationImp owns the run's iterator through this face and runs the
//! common stage tail (\c Iterate, the observer and run-control wiring, the failure it reads), and only what carries the scalar \c T
//! (the wave function, the MOM reference, an adopted converged state) stays on \c tSCFIterator<T>.  Data-free; not a tier-1 hub.
//! The name was an alias for \c tSCFIterator<double> until then, used only for its \c Observer.
class SCFIterator
{
public:
    // Watch convergence live: the observer (if set) fires once per SCF iteration with that iteration's
    // IterationRow -- the console's own cells.  Read-only telemetry -- the observer must not drive the loop.
    using Observer = std::function<void(const IterationRow&)>;
    //! \brief THE RUN-CONTROL POLL (qchem.RunControl): called once at the END of every iteration -- the one safe point, nothing
    //! mid-build -- and TRUE ends this Iterate there (unconverged, NOT a cap hit: no cap report).  The facade installs it and owns what
    //! a command means (save, stop, threads); the iterator only stops.
    using BoundaryHook = std::function<bool(size_t iteration)>;   //!< \a iteration: the one that just ended (this Iterate's count)

    virtual ~SCFIterator() = default;
    //! Iterate on \a ipar, whose mixer is RESOLVED (\c Mixer never \c Auto, its knobs filled): the policy layer resolves it (qchem.SCFRecipe
    //! \c ResolveStageMixer, OOD-SOLID G5), and a direct driver (a library test) states Linear, Kerker or Pulay.  THROWS
    //! \c std::logic_error on \c Auto, on a G-space mixer this run cannot build, and on a density history beside an accelerator that keeps a
    //! Fock history (R1.1): broken invariants, since the policy layer refuses each of them before anything is built.
    virtual bool Iterate(const SCFParams& ipar) = 0;
    virtual void SetObserver(Observer obs) = 0;
    virtual void SetBoundaryHook(BoundaryHook hook) = 0;
    //! The trace's optional columns (\c TraceColumns), stated by the facade that builds this iterator, before \c Iterate (the header is
    //! printed there).  A setter like \c SetObserver: display wiring, never physics.  Unstated = the plain molecular layout.
    virtual void SetTraceColumns(const TraceColumns& c) = 0;
    //! The nnW column's near-null subspace (\c TraceColumns::nearNull), handed by the calculation every kind shares (\c CalculationImp::
    //! AdoptIterator) after the kind states its layout, so the column is the same on an atom, a molecule and a solid.  Null: no column.
    virtual void SetNearNullTrace(std::shared_ptr<const NearNullSubspace> nn) = 0;
    //! The λmin column's probe (\c TraceColumns::lambdaMin), handed by a facade whose deck stated the column, after \c SetTraceColumns.
    //! Empty: no column.
    virtual void SetErrorTrace(TraceColumns::ErrorColumns e) = 0;   //!< the error/epsilon columns, handed beside \c SetNearNullTrace
    virtual void SetLambdaMinTrace(std::function<TraceColumns::LambdaMinCell()> probe) = 0;
    //! Whether the last Iterate was ended by its boundary hook (a run-control stop), not by convergence or the cap.
    virtual bool StoppedByControl() const = 0;
    //! The labels of the basis blocks its rows' usage reports (the heat map's rows; \c tSCFWaveFunction::MakeBasisLabels), for the facade
    //! that files them once, as the build's \c basis.functions (the keys of every \c scf.basisUsage.usage block).
    virtual qchem::WaveFunction::BasisLabels MakeBasisLabels() const = 0;
    virtual EnergyBreakdown GetEnergy() const = 0;
    virtual size_t          GetIterationCount() const = 0;
    virtual bool            Converged() const = 0;
    //! \brief Why the last \c Iterate STOPPED on a physically impossible first energy instead of iterating (empty = it did not).
    //! The first iterate, the seed's Hamiltonian diagonalized once, lies close to the answer on any working Hamiltonian, so a first
    //! energy past the layout's bound (\c FirstEnergyRefusal) names a broken Hamiltonian (2026-11-01, beta-MnO2 on a dense-d basis:
    //! +4.19e4 Ha, an aliased raster amplified by an ill-conditioned S), and iterating it only turns the defect into a
    //! plausible-looking non-convergence.  The facade turns it into its failed Outcome.
    virtual const std::string& UnphysicalStop() const = 0;
    //! \brief Why the last \c Iterate STOPPED because the energy does not descend along [F,D] (empty = it did not).  A direct-min line
    //! search whose every trial failed to lower E, at a smallest trial where the step's own first-order prediction (\c SCFAccelerator::
    //! LinearΔE, with the measured curvature) promised a drop of at least \c ResolvedDescentSigmas x sigmaE, has an F that is not the
    //! derivative of the energy it reports (doc/Pins.md pin 32a): GDM has no exit there (OpenWork "Under an inconsistent H, GDM has no
    //! exit"), and a mixed bail-out followed by a zero step to the cap only hides it (user 2026-12-21: "It should stop and say \"E does not
    //! descend along [F,D]: suspect H ≠ dE/dD\"").  Keyed on the iterate, never on run history.  The facade turns it into its failed Outcome.
    virtual const std::string& NoDescentStop() const = 0;
    //! \brief What the last \c Iterate's line search did at GDM's energy floor (\c EnergyFloorRecord; \c fired false = never reached it).
    //! The facade, which owns policy, files it as policy GDMEnergyFloor after the stage.
    virtual const EnergyFloorRecord& EnergyFloor() const = 0;
    //! \brief The degenerate levels the last \c Iterate's FIRST fill split by integers (\c DegenerateFillRecord).  The facade files it as
    //! policy DegenerateIntegerFill after the stage.
    virtual const DegenerateFillRecord& DegenerateIntegerFills() const = 0;
    //! \brief The [F,D] roundoff floor that GOVERNED the last \c Iterate's stop (OpenWork row 381, ruling A 2026-12-20): set only when the
    //! run converged on the gate max(MinFD, floor) with the floor above MinFD, i.e. MinFD was below what this state can deliver.  The
    //! facade files it as policy FDFloor after the stage.
    virtual const std::optional<SCFAccelerators::FDFloor>& FDFloorAtStop() const = 0;
    //! \brief The last [F,D] floor the last \c Iterate MEASURED (on a row meeting every other gate with [F,D] >= MinFD), governing or not.
    //! The facade warns from it when the J/K contraction's indicative floor lies above MinFD (policy FDFloorContraction, ruling (c)).
    virtual const std::optional<SCFAccelerators::FDFloor>& LastFDFloor() const = 0;
    //! \brief [F,D] at the state the last \c Iterate returned (\c ReturnedFD): set when its LAST row met every gate, so the state itself was
    //! judged -- \c Met() is then what decided the stop.  Empty when the last row missed a gate of its own, or [F,D] is not gated.
    virtual const std::optional<ReturnedFD>& FDAtReturnedState() const = 0;
};

template <class T> class tSCFIterator : public virtual SCFIterator
{
public:
    typedef qchem::Hamiltonian::tHamiltonian<T>  ham_t;
    //! THE SAD BOOTSTRAP'S SIBLING, built by the CALLER (lane G 2026-12-11): a density model whose one iteration-0 Fock turns a
    //! matrix-free seed into a real D0 (see Initialize), for the spin group it is handed.  The iterator calls it, once, when a matrix-free
    //! seed meets a Hamiltonian that \c RequiresDensityMatrix() (HF, DHF, a density model on the exact four-centre J).  The facade knows
    //! the run's concrete model -- all-electron, or under a pseudopotential, whose sibling must carry the SAME pseudized one-electron part
    //! (the all-electron sibling the iterator used to build put the valence electrons in the full nuclear field) -- so it builds it.
    //! Empty from the explicit-seed ctor (its seeds are matrix-backed).
    using seed_sibling_t = std::function<std::unique_ptr<ham_t>(SpinGroup)>;
private:
    typedef qchem::WaveFunction::tWaveFunction<T>    wf_t;
    typedef qchem::WaveFunction::tSCFWaveFunction<T> scfwf_t;
    typedef qchem::SCFAccelerators::SCFAccelerator acc_t;   // NON-template manager (RealComplexPlan §6)
public:
    //! \brief A run seeded by STRATEGY (\c ChargeDensity::SeedStrategy; \c Default resolves to the molecular CoreGuess).  MOLECULAR only:
    //! the solid lineage resolves its strategy against the cell it demands.
    //! \param bs the orbital basis.
    //! \param ec the electron configuration.
    //! \param H the Hamiltonian.
    //! \param acc the SCF accelerator.
    //! \param wf the wave function, BUILT BY THE CALLER (\c WaveFunction::Factory, on THIS iterator's \a bs, \a ec, Hamiltonian and
    //!        accelerator, with the run's density maker and its orthogonalisation / band choices) and OWNED here from now on.
    //! \param seedMaker makes the seed's block density.  The iterator never holds a density maker (D-MUTABLE-STATICS-RUNPOLICY group E,
    //!        controller 2026-11-23): only a strategy-seeded one is handed it.
    //! \param seed the strategy.
    //! \param st the structure, needed only by the SAD seed (atom Z + positions); null is fine otherwise.
    //! \param seedMesh the mesh a SAD seed integrates itself on (the RUN's resolved mesh, which the facade states, lane A 2026-11-10).
    //! \param seedMeshMaker builds that mesh over \a st's geometry point (V-MESH-FACTORY §4.3); demanded, never null.
    //! \param seedKey the seed library's key: per Z, the pseudopotential q of the run's pseudo-atom (none all-electron).
    //! \param seedSibling the SAD bootstrap's density-model sibling (\c seed_sibling_t), the caller's, on the run's mesh too: a hidden
    //!        default mesh here was the 12-direction Lebedev rule, an icosahedron with no C4 axis, which split O2's pi_g by 13 mHa at the
    //!        seed, and a stated Shared fill then converged to the broken state 0.25 Ha below the shared one.  Called only when the seed
    //!        needs it.
    tSCFIterator(const tbs_t<T>*, const ElectronConfiguration*, ham_t*,acc_t*, std::unique_ptr<scfwf_t> wf,
                 const ChargeDensity::DensityMaker& seedMaker,
                 ChargeDensity::SeedStrategy seed,
                 const Structure* st,
                 const qcMesh::MeshParams& seedMesh,
                 std::shared_ptr<const qcMesh::MeshMaker> seedMeshMaker,
                 const ChargeDensity::SeedKey& seedKey,
                 seed_sibling_t seedSibling)
        requires std::is_same_v<T,double>;
    //! Grid-continuation / explicit-seed ctor (doc/GPWPlan §0e): seed the SCF from a PRE-BUILT density
    //! \a seedDensity (TAKES OWNERSHIP -- consumed building the iteration-0 Fock, then freed) instead of
    //! resolving a SeedStrategy enum.  The intended use is grid continuation: a density converged on a
    //! CHEAP coarse collocation grid seeds an expensive fine-grid run on the SAME orbital basis, so the
    //! fine SCF starts in the physical basin rather than wandering into the −39 density/grid basin.  The
    //! orbital one-body matrices are grid-independent (only the collocation grid differs), so the coarse
    //! density matrix transfers directly, with no re-projection.  \a seedDensity's own basis block must
    //! outlive this ctor (it is read once here, in Init).
    //! \a role: \c SeedRole::WorkingDensity when \a seedDensity is a converged state of this graph (THROWS if it is not
    //! matrix-backed); the default \c Guess is the old behaviour.
    tSCFIterator(const tbs_t<T>*, const ElectronConfiguration*, ham_t*,acc_t*, std::unique_ptr<scfwf_t> wf,
                 ρ* seedDensity,
                 const Structure* st=nullptr,
                 SeedRole role=SeedRole::Guess);

private:
    //! The shared construction body both public ctors delegate to; \a seedSibling is the SeedStrategy ctor's (empty from the other).
    tSCFIterator(const tbs_t<T>*, const ElectronConfiguration*, ham_t*,acc_t*, std::unique_ptr<scfwf_t> wf, ρ* seedDensity,
                 const Structure* st, seed_sibling_t seedSibling, SeedRole role);
public:
    virtual ~tSCFIterator();
    bool Iterate(const SCFParams& ipar) override;
    //! R1.3: print \a h in the one hand-off format; \a reseat re-seats the field mixer on the current D (history dropped).
    //! Returns whether anything was re-seated.
    bool HandOff(const HandOffRequest& h, bool reseat);
    //! Rebuild the (adaptive, linear) mixer under SCFParams::DeclinedDirectMinRelax and say why: the one place the waiting / declined
    //! direct minimiser's ceiling is installed (CLAUDE.md: 0.2-0.3, never 1.0).  Sets \c itsDeclinedRelaxApplied.
    void CapLinearStepForDirectMin(const SCFParams& ipar, const std::string& why);
    //! \c Iterate's demand on its params: a RESOLVED mixer this run can build (THROWS \c std::logic_error otherwise; see \c Iterate).
    void RequireResolvedMixer(const SCFParams& p) const;

    // The face's telemetry wiring (\c SCFIterator): display and run control, never physics.
    void SetObserver(Observer obs) override {itsObserver=std::move(obs);}
    void SetBoundaryHook(BoundaryHook hook) override {itsBoundaryHook=std::move(hook);}
    void SetTraceColumns(const TraceColumns& c) override {itsTraceColumns=c;}
    void SetNearNullTrace(std::shared_ptr<const NearNullSubspace> nn) override {itsTraceColumns.nearNull=std::move(nn);}
    void SetErrorTrace(TraceColumns::ErrorColumns e) override {itsTraceColumns.errors=std::move(e);}
    void SetLambdaMinTrace(std::function<TraceColumns::LambdaMinCell()> probe) override {itsTraceColumns.lambdaMin=std::move(probe);}
    bool StoppedByControl() const override {return itsStoppedByControl;}

    // (No SetOrderParameter any more -- 2026-09-14.  The order parameter is the INTEGRATED site moment the
    //  spin-native XC term writes into every iteration's EnergyBreakdown (R1.0h); the m_site column reads it
    //  from there.  A caller-supplied point probe cannot be a moment.)

    // SCFIterator drives the mutable SCFWaveFunction, but only ever hands clients the const
    // read view (they can query the converged state, never drive someone else's SCF loop).
    const wf_t* GetWaveFunction() const {return itsWaveFunction.get();}
    //! Forwarded: the row's usage comes from the SCF wave function, which only the iterator holds.
    qchem::WaveFunction::BasisLabels MakeBasisLabels() const override {return itsWaveFunction->MakeBasisLabels();}
    //! Grid-continuation MOM (doc/GPWPlan §0e): adopt \a from's converged occupied subspace as this run's FIXED
    //! MOM reference.  Call AFTER construction and BEFORE Iterate; takes effect with SCFParams::UseMOM (the
    //! reference is then held from iteration 1, never re-captured).  \a from must be a converged WF on the SAME
    //! orbital basis -- e.g. a coarse-density-grid solution seeding an expensive fine-grid run of the same
    //! system.  Seeding the DENSITY alone is not enough: on the fine grid a giant-response diffuse virtual sits
    //! at the frontier even at the physical density, so the occupied-subspace reference must transfer too.
    void AdoptMOMReference(const wf_t& from)
    {
        for (const auto& b : itsWaveFunction->OrbitalBlocks())
        {
            const Irrep& q=b.irrep;
            // Cross-cast to the policy's OrbitalView (abstract->abstract; TOrbitals implements it).
            auto* v=&RequireFace<qchem::OrbitalView<T>>(from.GetOrbitals(q), "AdoptMOMReference", "the source orbitals");
            itsOccState.AdoptReference(q, *v);   // R2.21: a reference is the STATE's memory, not the policy's
        }
    }
    //! \brief One block of a CONVERGED state (\c AdoptConvergedOrbitals): its irrep (matched by \c SequenceIndex), the AO
    //! coefficients \a C (n x m), the orthonormal-frame ones \a Cprime (m x m, C = V C' for the block's LASolver V), the
    //! eigenvalues \a e and the occupations \a f (each orbital's, its degeneracy included), all m long.
    struct AdoptedBlock {Irrep irrep; mat_t<T> C, Cprime; rvec_t e, f;};
    //! \brief THE INSTALL STEP OF PROMOTE-AND-VERIFY (the two-run split, user ruling 2026-11-18): set this iterator's wave function
    //! to a converged state's orbitals -- no Fock, no diagonalisation, no iteration.  Every block of the wave function is named exactly
    //! once in \a blocks; a real TRIM block of a complex run takes the real part of a block whose imaginary part is exactly zero.  The
    //! occupations are then FILLED under \a params' own rule at the saved energies, exactly as the SCF's last fill was (so D, the
    //! cross-k chemical potential and the Mermin -TS come from the one fill path), and the return is the largest |f_fill - f_saved|:
    //! the caller judges it.  THROWS on a missing, duplicated or mis-sized block, a real block handed a complex state, a MOM run (its
    //! fill depends on a reference the state does not carry), or an iterator not built with SeedRole::Adopted.  The caller (the
    //! facade) also VERIFIES the result against its own Fock (\c Response::EigenpairResidual) before it is used.
    double AdoptConvergedOrbitals(const std::vector<AdoptedBlock>& blocks, const SCFParams& params);
    EnergyBreakdown     GetEnergy() const override;
    size_t              GetIterationCount() const override {return itsIterationCount;}
    bool                Converged() const override {return itsConverged;}
    const std::string&  UnphysicalStop() const [[clang::lifetimebound]] override {return itsUnphysicalStop;}
    const std::string&  NoDescentStop() const [[clang::lifetimebound]] override {return itsNoDescentStop;}
    const EnergyFloorRecord& EnergyFloor() const [[clang::lifetimebound]] override {return itsEnergyFloor;}
    const DegenerateFillRecord& DegenerateIntegerFills() const [[clang::lifetimebound]] override {return itsDegenerateFills;}
    const std::optional<SCFAccelerators::FDFloor>& FDFloorAtStop() const [[clang::lifetimebound]] override {return itsFDFloorAtStop;}
    const std::optional<SCFAccelerators::FDFloor>& LastFDFloor  () const [[clang::lifetimebound]] override {return itsLastFDFloor;}
    const std::optional<ReturnedFD>& FDAtReturnedState() const [[clang::lifetimebound]] override {return itsReturnedFD;}

protected:
    // --- PER-SYSTEM iteration display (doc/GPWPlan1.md item 2) -------------------------------------------
    //! The verbose per-iteration trace: ONE layout, its optional columns the facade's \c TraceColumns (V1.27).  Plain:
    //! {#, Etotal, [F,D], ΔE/E, [Δ[F,D]], Δρ, [2+V/K], ρ_mix, accel, cfg} + the optional QCHEM_DIAGNOSTICS=frontier gap block;
    //! \c rasterColumns adds ρ_lost/N, XC ρ, samp/τ after Δρ, and \c gapAlways makes the gap a permanent column.
    //! Build this layout's VARIABLE columns, in display order: ΔE/E, Δ[F,D] only when MinΔFD gates, Δρ, the raster columns when
    //! stated, and -- iff the Hamiltonian says the virial theorem is meaningful (\c IsVirialValid) -- the virial.  The INVARIANT
    //! frame around them (Etotal, [F,D], ρ_mix / accel / svMin / cfg, gap, m_site) joins them in \c RowColumns (2026-10-31), each
    //! cell carrying its own alignment and flag glyphs inside its text writer.
    void AccumulateColumns(std::vector<ColumnData>&, const SCFParams&, size_t idealVirial) const;
    //! The density-change column's title: a subclass places its own columns relative to it.
    std::string DeltaRhoTitle() const {return itsHamiltonian->DeltaRhoLabel();}
    //! THE WHOLE ROW, in display order ("#" aside): the invariant frame around this layout's \c AccumulateColumns.  The ONE
    //! list both the console (\c DisplayColumns) and the observer (\c MakeRow) are built from.
    std::vector<ColumnData> RowColumns(const SCFParams&, size_t idealVirial) const;
    //! This iteration's row for the observer: every \c RowColumns cell's title, tolerance, number, text and scale.
    IterationRow MakeRow(const SCFParams&, const IterationTrace&) const;
    virtual void DisplayColumnHeaders(std::ostream&, const SCFParams&, size_t idealVirial) const;
    virtual void DisplayColumns      (std::ostream&, const SCFParams&, const IterationTrace&) const;
    //! Is the frontier gap a PERMANENT column, or an optional diagnostic behind QCHEM_DIAGNOSTICS=frontier?  The facade's
    //! \c TraceColumns::gapAlways.
    bool GapIsPermanent() const {return itsTraceColumns.gapAlways;}
    //! Is the nnW column shown?  When the calculation handed a near-null subspace with a direction in it, on every kind.
    bool NearNullColumn() const {return itsTraceColumns.nearNull && itsTraceColumns.nearNull->Directions()>0;}
    //! Is the λmin column shown?  When the facade handed a probe (\c SetLambdaMinTrace).
    bool LambdaMinColumn() const {return bool(itsTraceColumns.lambdaMin);}
    //! The iteration-1 refusal (\c UnphysicalStop): the reason \a eb (\a nElectrons in the system) is impossible for this layout's
    //! system, or empty.  A FINITE system's energy measured from the electrons dispersed to infinity, E minus the structure constants
    //! (rest mass and -TS included), is <= 0 for a ground state at any geometry and charge (the TOTAL can be positive: H2 at
    //! R = 0.1 bohr is +7 Ha) -- so a first iterate above 0 is refused.
    virtual std::string FirstEnergyRefusal(const EnergyBreakdown& eb, double nElectrons) const;
    // The frame cells are ColumnData now (RowColumns); the gap writer stays a member because the OPTIONAL frontier block
    // (QCHEM_DIAGNOSTICS=frontier) appends it after the row on a molecular layout, where it is not a column.
    void WriteGapColumn   (std::ostream&, const IterationTrace&) const; //!< row:    the frontier gap (+flags)
    //! Header cell for the order-parameter column ("m_site" on a polarized run, nothing otherwise), so
    //! both layouts announce the extra column the same way.
    void WriteHeadOrder   (std::ostream&) const;
    //! The Hamiltonian this run assembles, for the DISPLAY only: a layout has to ask it whether the virial
    //! theorem is meaningful (V1.27 IsVirialValid), and a subclass layout lives outside the base's privates.
    //! Const reference, not the pointer -- a layout may ASK the Hamiltonian, never re-seat it.
    const ham_t& Hamiltonian_() const [[clang::lifetimebound]] {return *itsHamiltonian;}

    // --- PER-SYSTEM density mixing (doc/CleanupCandidates.md V1.10b) ------------------------------------
    //! \brief Build this run's density mixer.  Called once at the top of \c Iterate, after the seed density
    //! exists.  The base answer is the structure-neutral LINEAR D-mixer; \c SolidSCFIterator overrides with
    //! the periodic Kerker/Pulay G-space mixer when \c SCFParams asks for it.
    //!
    //! This is a virtual rather than a runtime probe on the geometry: "periodic or molecular?" is known by
    //! the class, so asking it again at run time (the old \c MakeDensityMixer capability probe, which fell
    //! back to linear mixing with a warning) put the decision one layer too low.  Everything the override
    //! needs is passed in, so iterator state stays private.
    virtual std::unique_ptr<qchem::DensityMixing::tDensityMixer<T>>
        CreateMixer(const SCFParams& ipar, const tbs_t<T>* bs, const tDM_CD<T>* seed) const;
    //! Can this run mix the density in G space (Kerker, Kerker-preconditioned Pulay)?  \c Iterate's invariant check: the policy layer
    //! knows it by structure (a cell yes, a molecule or an atom no) and resolves the mixer from that.
    virtual bool MixesInGSpace(const tbs_t<T>*, const tDM_CD<T>*) const {return false;}

private:
    typedef std::shared_ptr<tDM_CD<T>> cd_t;   //!< std-managed WORKING density (matrix-backed); no manual delete
    //! Seed the SCF: build the iteration-0 Fock from \a seed (a DFT-face ρ -- may be a fit, e.g.
    //! the SAD seed; or null for the core guess), diagonalize, and take the first real (matrix) density.
    //! \a bs / \a st are forwarded for the HF/DHF bootstrap (build a DFT sibling when the seed has no matrix
    //! but the Hamiltonian needs one -- see project_numericcd_refactor); null is fine for the core guess.
    void Initialize(ρ* seed, const tbs_t<T>* bs, const Structure* st, SeedRole role=SeedRole::Guess);
    //! The Hamiltonian's total energy for \a cd, with the wavefunction's Mermin −TS stamped into
    //! EnergyBreakdown::MinusTS so GetTotalEnergy() reads the free energy A=E−TS under Fermi smearing
    //! (0 with no smearing => plain E).  The entropy is a WF-side scalar (the Hamiltonian terms never
    //! see occupations), so the iterator -- which owns both -- is the seam that joins them.  doc/GPWPlan1.md 4b.
    EnergyBreakdown TotalEnergy(const tDM_CD<T>* cd) const;
    EnergyBreakdown TotalEnergyRead(const tDM_CD<T>* cd) const;   //!< TotalEnergy at the density the Hamiltonian was last refreshed at (no refresh)
    //! \brief THE ENERGY'S DENSITY IS THIS ITERATION'S OUTPUT (an assert-level invariant, 2026-11-09): the working density -- what
    //! the energy pass, the saved state and the converged result read -- equals the wavefunction's own C f C† for the fill it
    //! assigned this iteration, to roundoff.  Fractional fills included (smearing, a shared degenerate level), where an
    //! idempotency test DSD = D would be wrong.  It fires when a driver or a mixer leaves anything else in the loop's hands (a
    //! mixed D made E first order in the mixing error).  One density build: asserted once per iteration, never in a hot loop.
    bool EnergyDensityIsTheOutput() const;
    //! \brief THE FIRST-ORDER ENERGY E_T of a mixed step (controller ruling 2026-11-09, option B): the energy TAYLOR-expanded about
    //! the density \a in that built this Fock, evaluated at the diagonalisation's output \a out,
    //! \f[ E_T=E[D_{in}]+\mathrm{Re}\,\mathrm{Tr}\big(F[D_{in}](D_{out}-D_{in})\big),\qquad E_{KS}[D_{out}]-E_T=O(\lVert D_{out}-D_{in}\rVert^2). \f]
    //! RIGOROUS, not calibrated: F = dE/dD (the terms' faces; PW_Terms.TheXCMatrixIsItsEnergysDerivative gates it), so the gap is the
    //! second-order remainder \f$\tfrac12\Delta D\,K\,\Delta D\f$ and nothing else.  F and D are spin-resolved block by block (the density's
    //! own contraction walks its spin and k blocks), so a polarized run stays second order.  Why: E_KS[D_out] needs \f$\rho[D_{out}]\f$
    //! collocated, a second collocation per iteration on a D-mixing run (+33 % per iteration on MnO PulD, measured 2026-11-09); E_T reuses
    //! the refresh the Fock already paid for.  Null when \a in is not a density matrix (a field mixer's ρ̃: E_KS[D_out] is free there).
    //! The entropy is added by the caller, as for \c TotalEnergy.
    std::optional<EnergyBreakdown> TaylorEnergy(const ρ& in, const tDM_CD<T>& out) const;
    //! One direct-min step (returns the new density; used by DirectMinDriver).  \a energyNoise: \c SCFParams::GDMEnergyNoise, the
    //! calibrated half of the energy floor (0 = the line search judges every step on E).
    cd_t DirectMinStep(double Ecur, double mergeTol, double energyNoise);

    void DisplayEigen   () const;

    //! \name The SCF's three collaborators, split by WHO MADE THEM (R2.22)
    //!
    //! The rule, and it is the whole of the ownership story here: **what this class is HANDED it does not
    //! delete; what this class MAKES it holds in a `unique_ptr`.**  Before R2.22 all three were raw and all
    //! three were deleted, which made the iterator destroy a Hamiltonian built by its own caller -- and
    //! THAT is why an anneal stage had to rebuild one (15.5 s/call, 19% of a threaded MnO run): the
    //! composition root could not keep the object it owned.
    //!@{
    //! NON-OWNING.  The composition root (SolidCalculation / MoleculeCalculation / AtomCalculation, or a test
    //! harness) owns the Hamiltonian and must outlive this iterator.  It is a pure function of
    //! (structure, basis, species, functional, quadratureMesh, vxcFit), so ONE serves a whole annealed run.
    ham_t*          itsHamiltonian;
    //! NON-OWNING, and deliberately REPLACED per anneal stage by the owner: a stage change invalidates the
    //! Pulay/DIIS history, and the accelerator TYPE itself changes (anneal on Ladder, finish on GDM).
    //! Cheap to construct, so rebuilding it is right -- it is the Hamiltonian that was never the problem.
    acc_t*          itsAccelerator;
    //! OWNED -- built by the caller (\c WaveFunction::Factory, with the run's density maker) and handed over at construction.
    std::unique_ptr<scfwf_t> itsWaveFunction;
    //!@}
    //! The occupation SLOT (V1.11 inc 3; SCFStrategyPlan §6), now a STATE + a POLICY over it (R2.21).
    //!
    //! The STATE is the run's persistent memory -- MOM references, fill clocks, the −TS aggregate -- and is
    //! declared FIRST so it outlives every policy built over it.  It survives construction,
    //! AdoptMOMReference, reconfiguration and staged Iterate calls; and because it is scalar-INDEPENDENT,
    //! a mixed real/complex mesh keeps ONE ledger across blocks of both scalars (the mixed-mesh MOM case).
    //! The POLICY is the decision function, built here in its default (seed) state -- prescribed integer
    //! fill, kT=0, no MOM -- and configured from SCFParams at the top of Iterate, like the density mixer.
    qchem::OccupationState                      itsOccState;
    std::unique_ptr<qchem::OccupationPolicy<T>> itsOccPolicy
        = qchem::MakeOccupationPolicy<T>(qchem::OccupationConfig{}, itsOccState);
    cd_t            itsCD;       //!< current charge density (shared_ptr: lifetime by std, no reuse)
    cd_t            itsOldCD;    //!< previous charge density
    //! The SCF density lineage (ChargeDensity::Lineage).  SetWorkingCD makes each new itsCD the head, so a
    //! superseded density (itsOldCD, a stale copy) reports isActive()==false and trips the Hamiltonian's
    //! assert if reused.  Created in Init; one per SCF run.
    qchem::ChargeDensity::LineagePtr itsLineage;
    //! Assign the new working density AND make it the head of itsLineage (so the previous one goes inactive).
    //! Every itsCD (re)assignment in the working loop goes through here.
    void SetWorkingCD(cd_t cd) {itsCD=std::move(cd); if (itsCD && itsLineage) itsCD->JoinLineage(itsLineage);}

    size_t          itsIterationCount;
    bool            itsConverged;
    bool            itsAdopting=false;   //!< built with SeedRole::Adopted: AdoptConvergedOrbitals installs the state, Iterate refuses
    bool            itsDeclinedRelaxApplied=false;   //!< the declined-GDM linear ceiling (SCFParams::DeclinedDirectMinRelax) is in force
    //! This Iterate began from a CARRIED density (SeedRole WorkingDensity / AtSavedState): its iteration 1 is no seed.  A RESTORED stage
    //! decides its first linear step from [F[D_out],D_out] at its first output, read BEFORE the mix (not [F[D_in],D_in], which needs a new
    //! WaveFunction hub face: the hub's FDAt reads only its own orbitals' D), and caps a direct-min bail's fallback step.
    bool            itsStageCarried=false;
    SCFParams       itsStageParams;          //!< this Iterate's resolved parameters (the restored stage's capped fallback rebuilds the mixer from them)
    bool            itsGeodesicTaken=false;   //!< the last \c DirectMinStep committed a geodesic (else it fell back to a MIXED step)
    //! THE ENERGY OF A COMMITTED GEODESIC POINT, ALREADY IN HAND (OpenWork [G7] "GDM below the energy floor", lane A 2026-12-07).  Set by the
    //! loop to the row's E when the iteration committed a geodesic step: the next \c DirectMinStep starts AT that point under the same held
    //! fill, so its E(t = 0) is this number and needs no density build.  Empty after any other step and at a stage's start.
    //! It carries the committed DENSITY with the energy: the carried E is used only when the next step's t = 0 density IS that density
    //! (exact D equality).  Anything that moves the t = 0 point between the two -- the GDM aufbau re-pick swapping columns into the
    //! occupied block (lane B review 2026-12-07), or any future change there -- then falls back to measuring E(0).
    //! \c fockRefreshed: the Hamiltonian's last refresh was over the whole basis AT \c cd (the commit was a line-search [F,D] trial's,
    //! \c FDAt), so the next step's Fock READS it instead of refreshing again (user ruling 2026-12-07 on the face).
    struct HeldE0 { double E; cd_t cd; bool fockRefreshed; };
    std::optional<HeldE0> itsHeldE0;
    //! The density \c DirectMinStep returned IS the one its last line-search evaluation refreshed the Hamiltonian at (the committed t was
    //! the last trial), so the row's energy is a READ of that refresh (\c tHamiltonian::Read), not a second one.  Cleared once read.
    bool            itsCDRefreshed=false;
    bool            itsCDRefreshedWithBasis=false;   //!< ...and that refresh was over the whole basis (an [F,D] trial): the next Fock may Read it
    //! THE [F,D] AT \a cd with a fresh refresh over the whole basis: the line-search trial's, the exact resume's and the returned state's measure.
    //! \a bucket: the timing row the refresh is billed to.
    SCFAccelerators::FDReading FDRefreshedAt(const ρ* cd, const std::string& bucket="scf: line-search [F,D] trial refresh (density-derived, k-independent)");
    //! [F,D] at the working density, the state a stop here returns.  READS the Hamiltonian when this row's line search already refreshed it
    //! there over the whole basis, and leaves the next geodesic step to do the same with this one's Fock (\c HeldE0::fockRefreshed).
    SCFAccelerators::FDReading FDAtTheOutput();
    std::optional<ReturnedFD> itsReturnedFD;   //!< \c FDAtReturnedState: reset by every row
    //! THE [F,D] ROUNDOFF FLOOR at \a cd (\c tSCFWaveFunction::FDFloor at a READ view: no term refreshes).
    SCFAccelerators::FDFloor FDFloorAt(const ρ* cd);
    std::optional<SCFAccelerators::FDFloor> itsFDFloorAtStop;   //!< \c FDFloorAtStop: reset by every Iterate
    std::optional<SCFAccelerators::FDFloor> itsLastFDFloor;     //!< the last floor measured in this Iterate (the cap message names it)
    bool itsContractionFloorSaid=false;                          //!< this Iterate printed the J/K indicative-floor line already
    double          itsLineT=std::numeric_limits<double>::quiet_NaN();   //!< that geodesic's t (NaN when none was committed)
    bool            itsLineFallback=false;    //!< ...and whether the line minimum's safeguard kept the halving t
    bool            itsLineOnFloor=false;     //!< ...and whether [F,D] judged it (the floor path), not E
    EnergyFloorRecord itsEnergyFloor;   //!< \c EnergyFloor: reset by every Iterate
    DegenerateFillRecord itsDegenerateFills;   //!< \c DegenerateIntegerFills: reset by every Iterate, recorded at its first fill
    bool itsDegenerateFillsRead=false;          //!< this Iterate read them already (a fresh seed's iteration-0 orbitals)
    //! STEP MEMORY (OpenWork [G7], lane A 2026-12-05): the geodesic t the last line search accepted; the next one starts its halving
    //! there, not at the model's t = 1 (reset to 1 by every Iterate).  See DirectMinStep.
    double          itsLineMemoryT=1.0;
    //! The floor path's own memory (an [F,D]-judged step measures no energy curvature): the t its last [F,D] line minimum committed;
    //! 0 = no floor step yet in this stage, which then starts at min(1, 1/kappa) (reset by every Iterate).  See DirectMinStep.
    double          itsFloorMemoryT=0.0;
    double          itsFloorStartE=0.0;    //!< E(t=0) at the stage's first floor step: EnergyFloorRecord::eDrift is measured from it
    //! kappa >= 1: the measured curvature along the last geodesic LINE MINIMUM over the gap model's, 1/t* (reset to 1 by every
    //! Iterate).  It scales Delta in the energy floor's bound (GDMEnergyFloorFD).  See DirectMinStep.
    double          itsStepCurvature=1.0;
    //! An E-path search HALVED to an accept that lowered E by less than 10 sigmaE (ResolvedDescentSigmas: a MEASURED floor, whatever the bound says): from then on the stage
    //! judges on [F,D] (reset to false by every Iterate).  See DirectMinStep.
    bool            itsENoiseLimited=false;
    double          itsUnresolvedDrop=0.0;   //!< ...and that accept's E0 - E(t) (Ha), for the hand-off and the policy record
    std::string     itsUnphysicalStop;   //!< \c UnphysicalStop: empty unless the last Iterate refused its first energy
    std::string     itsNoDescentStop;    //!< \c NoDescentStop: empty unless the last Iterate's line search found E not following [F,D]
    std::shared_ptr<tDM_CD<T>> itsCarried;   //!< a WorkingDensity / AtSavedState seed, held to the first Iterate (see SeedRole)
    bool            itsCarriedIsWorking=false;   //!< AtSavedState: the carried D becomes the working density there
    //! A FRESH seed's iteration-0 orbitals are pending a refill under the run's own degenerate-level rule (D-DEGEN-FILL): the
    //! constructor fills them on the policy's default, orbital by orbital, and on a symmetric seed that alone breaks the symmetry a
    //! Shared run exists to keep (boron LDA, 2026-11-08).  Cleared by the first Iterate.
    bool            itsFreshSeedFill=false;
    Observer        itsObserver;   //!< optional live-progress sink (default empty)
    BoundaryHook    itsBoundaryHook;              //!< optional run-control poll at each iteration's end (default empty)
    TraceColumns    itsTraceColumns;              //!< the trace's optional columns, the facade's (\c SetTraceColumns)
    bool            itsStoppedByControl=false;    //!< the last Iterate was ended by \c itsBoundaryHook

    // Density-face state.  The mixer (Linear / Kerker; see qchem.DensityMixing.DensityMixer) is built per-run
    // from SCFParams at the top of Iterate and owns the mixing policy + state (relax, the Kerker ρ̃, ...).
    //! The HF/DHF SAD bootstrap's sibling (the SeedStrategy ctor's \c seedSibling); empty from the explicit-seed ctor, whose seed is
    //! matrix-backed, so a matrix-free seed arriving there with no sibling THROWS rather than building one.
    seed_sibling_t itsSeedSibling;
    const tbs_t<T>*  itsBS = nullptr;         //!< orbital basis (for the Kerker G-space fit basis) -- from the ctor
    double             itsResidual=0.0;   //!< this iteration's \c tHamiltonian::DeltaRho (the driver writes it)
    std::unique_ptr<qchem::DensityMixing::tDensityMixer<T>> itsMixer;  //!< the density-face concrete for this run
    qchem::DensityMixing::tAdaptiveMixer<T>* itsAdaptive=nullptr;      //!< its step-adapting face, if it has one (cross-cast once)
    //! THE INPUT OF EVERY FOCK THE ACCELERATOR WAS FED, newest last (lane A, 2026-11-11): one entry per \c CalculateProjections, i.e.
    //! per Fock build (the seed's, a carried state's refill, every step's), so an age in \c SCFAccelerator::ExtrapolationWeights indexes
    //! it (0 = the newest).  A damped step under the Fock DIIS starts from their weighted mean \f$\bar D\f$ (\c ExtrapolatedInput,
    //! \c tAdaptiveMixer::ExtrapolatedStep has why).  Null = a Fock whose input is no density matrix of this run (a matrix-free seed, the
    //! core guess, the HF bootstrap's LDA sibling).  The iterator keeps it, not the mixer: the seed's Fock exists before any mixer does.
    std::deque<std::shared_ptr<const qchem::ChargeDensity::tMixableDensity<T>>> itsFockInputs;
    void RecordFockInput(std::shared_ptr<const qchem::ChargeDensity::tMixableDensity<T>> in);
    //! The input of the Fock the next build makes, \c itsMixer->FockDensity(*itsCD): itsCD itself shared, else (a damped linear step's
    //! mixed density, the mixer's own and replaced next step) a copy; null for a field that is no density matrix (Kerker's ρ̃).
    void RecordNextFockInput();
    //! \f$\bar D=\sum_k c_kD_{in,k}\f$ over \a weights (age, c), or null with \a why set when an age reaches a null entry or a Fock
    //! from before this run (an accelerator shared with an earlier stage).  Trims the history to the oldest age still weighted.
    std::unique_ptr<qchem::ChargeDensity::tMixableDensity<T>> ExtrapolatedInput(const std::vector<std::pair<size_t,double>>& weights, std::string& why);
    // The two loop-face concretes (stateless).  Iterate selects one per macro-iteration by the accelerator's
    // WantsLineSearch() and dispatches Step() -- virtual dispatch in place of the old mode `if`.
    FixedPointDriver<T> itsFixedDriver;
    DirectMinDriver<T>  itsDirectDriver;
};

using cSCFIterator = tSCFIterator<dcmplx>;

//! The SOLID / pseudopotential (GPW / plane-wave) SCF driver (doc/GPWPlan1.md item 2): the periodic BEHAVIOUR -- the G-space
//! mixers, the first iterate's periodic refusal and floor.  Its trace columns are NOT the class's: the facade states them
//! (\c TraceColumns, V1.27; the solid facade's raster columns + the permanent gap).  It DEMANDS its \c UnitCell at construction (user ruling, V-STRUCTURE-CELL-PROBE): there is no periodic
//! run without a cell, so whoever builds the iterator gathers it, and nothing below has to ask.
class SolidSCFIterator : public tSCFIterator<dcmplx>
{
public:
    //! The seed by strategy, resolved against \a cell (\c Default = \c Uniform); the other arguments are the base's.
    //! \a mixRhoM: the density mixer's channel basis, (ρ,m) or CP2K's (ρ↑,ρ↓) -- the run's policy.mixRhoM, resolved by its setup.
    //! \a floor: the first iterate's lower bound (\c FirstIterateFloor), DEMANDED -- the setup that knows the species derives it.
    SolidSCFIterator(const tbs_t<dcmplx>*, const ElectronConfiguration*, qchem::Hamiltonian::tHamiltonian<dcmplx>*,
                     qchem::SCFAccelerators::SCFAccelerator*, std::unique_ptr<qchem::WaveFunction::tSCFWaveFunction<dcmplx>> wf,
                     const ChargeDensity::DensityMaker& seedMaker,
                     const UnitCell& cell, bool mixRhoM, FirstIterateFloor floor,
                     ChargeDensity::SeedStrategy seed=ChargeDensity::SeedStrategy::Default);
    //! A pre-built \a seedDensity (TAKES OWNERSHIP), as the base's explicit-seed ctor.
    SolidSCFIterator(const tbs_t<dcmplx>*, const ElectronConfiguration*, qchem::Hamiltonian::tHamiltonian<dcmplx>*,
                     qchem::SCFAccelerators::SCFAccelerator*, std::unique_ptr<qchem::WaveFunction::tSCFWaveFunction<dcmplx>> wf,
                     const UnitCell& cell, bool mixRhoM, FirstIterateFloor floor, ρ* seedDensity,
                     SeedRole role=SeedRole::Guess);
protected:
    //! A periodic cell has NO electrons-at-infinity limit (Ewald: E_el +1.59 Ha on a healthy Si Γ GTH run), and even its TOTAL can be
    //! positive when healthy (Na q1 at the atomic density: +0.047 Ha), so there is no theorem here, only a stated SCALE: a first
    //! iterate above +1 Ha PER ELECTRON is refused.  Measured: healthy cells sit within a few Ha per electron below 0 to +0.05 above;
    //! the broken dense-d β-MnO₂ first iterates were +22 and +1100 Ha per electron (OpenWork row: a sounder periodic bound).
    //! BELOW: an iterate under the setup's \c FirstIterateFloor is a variational COLLAPSE (a near-singular overlap), refused too.
    std::string FirstEnergyRefusal(const EnergyBreakdown& eb, double nElectrons) const override;
    //! The resolved \c SCFParams::Mixer: the periodic Kerker or Kerker/Pulay G-space mixer, or the base linear D-mixer.
    //! A solid run HAS the periodic basis/cell/density by construction, so the G-space mixer factories treat them as
    //! preconditions -- no capability probe, no silent fallback.
    std::unique_ptr<qchem::DensityMixing::tDensityMixer<dcmplx>>
        CreateMixer(const SCFParams&, const tbs_t<dcmplx>*, const tDM_CD<dcmplx>*) const override;
    //! Yes when the G-space factories' precondition holds (a basis, a density with a Fourier face) -- GPW and PW alike.
    bool MixesInGSpace(const tbs_t<dcmplx>*, const tDM_CD<dcmplx>*) const override;
private:
    //! A PERSISTENT copy: the mixers read the cell at \c Iterate, long after the caller's argument may be gone.
    UnitCell          itsCell;
    bool              itsMixRhoM;   //!< the mixer's channel basis: (ρ,m) when true, CP2K's (ρ↑,ρ↓) when false (policy.mixRhoM)
    FirstIterateFloor itsFloor;     //!< the first iterate's lower bound, as the setup derived it
};

} //namespace


