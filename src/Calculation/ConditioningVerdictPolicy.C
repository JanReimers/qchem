// File: Calculation/ConditioningVerdictPolicy.C  POLICY ConditioningVerdict: is a GPW run's raster (and its density ball) fine enough for the
//! \file Calculation/ConditioningVerdictPolicy.C
//! \brief POLICY ConditioningVerdict: is a GPW run's raster (and its density ball) fine enough for the basis's NEAR-NULL overlap
//! directions?
//! \ingroup qchem
// basis's NEAR-NULL overlap directions?  User ruling 2026-12-17 ("1. yes"; the design: side-session note lane-s-conditioning-verdict-PROPOSAL.md).
//
// THE MEASURED QUANTITY.  An orthonormalised near-null direction u of S (eigenvalue λ_u) moves its level by δε_u = ⟨u|ΔH|u⟩/λ_u when H moves
// by ΔH.  The RIGOROUS worst case is ‖ΔH‖₂/λ_u (Weyl): its energy scale is the whole operator, so it is 10³-10⁸ loose (measured below) and
// never decides; it is printed beside the measurement.  A smooth ΔH gives ⟨u|ΔH|u⟩ ~ λ_u (no amplification); an alias does not, and it is.
//
// TWO COMPARISONS, one row:
//   STABILITY  max_u |δε_u| against the frontier scale / kConditioningStabilityMargin (the gap; the smearing width for a metal): a
//              level that moves by a sizeable part of the gap can reorder the frontier, which is how a coarse raster wrecks a first iterate.
//   ACCURACY   Σ_u n_u |δε_u| against the run's energy target: a first-order energy error on the near-null directions (no calibration).
// Each reading comes from BOTH rung kinds the pilot builds at its fixed D: the ALIAS pair (the run's rasters against x + 8) and the BALL pair
// (the run's density ball against the next, on one raster) -- LiCoO2 DZVP's ball 2 -> 4 at x 10 read 1.6e-2 where the alias read 4.8e-5.
export module qchem.ConditioningVerdictPolicy;
import std.compat;

export namespace qchem::policy
{
    //! \brief THE STABILITY MARGIN m_s: the near-null level shift is held to (gap / m_s).  A NAMED CALIBRATION (rigorous-vs-empirical rule:
    //! the comparison itself has no constant).  MEASURED (lane S 2026-12-17, ConditioningMeasure.* on lane-s-condmeasure, at a fixed converged
    //! D, max|δε_u| at the coarse rung / gap): NaF SR2 Gamma x0 0.27 / 0.23 (the run's own start; it converges, slowly), beta-MnO2 control x0
    //! 6.3e-3 / 3.6e-4, beta-MnO2 dense-d x4 0.135 / 6.7e-4 (its first iterate +923 Ha), NiO VA k222 x0 3.0e-3 / 6.7e-2 (healthy), LiCoO2 DZVP
    //! k222 x0 0.108 / 0.132 (slow, healthy at x5: 2.0e-2).  4 places the healthy NiO and LiCoO2-x5 inside and every wreck outside.
    inline constexpr double kConditioningStabilityMargin = 4.0;
    //! \brief THE DECAY FLOOR c_min of the near-null shift against the raster exponent x, δε(x) ~ e^{-c x}: the slope a prediction assumes
    //! when it has one pair, and the least it believes from two.  MEASURED (beta-MnO2 dense-d at Gamma, each x against x 30, lane S
    //! 2026-12-17): max|δε_u| 1.36e-1 / 6.30e-2 / 1.97e-3 / 4.29e-6 at x 4 / 9 / 14 / 22 -- a PLATEAU (c 0.15) to x ~9, then c 0.69 and
    //! 0.77; LiCoO2 DZVP: 1.2 from x 5 to 10.  ONE plateau-and-decay system: more systems may move it.
    inline constexpr double kConditioningDecayFloor = 0.7;
    //! \brief THE RASTER CAP: past x 22 a stability breach is the BASIS's, not the raster's (dense-d's x 22 reads 4.3e-6, its alias then
    //! e^-22 = 3e-10 of the raster); the verdict refuses there, naming the direction and the contraction trim (OpenWork §3J).
    inline constexpr double kConditioningXCap = 22.0;
    //! The step a raster takes when no slope can be trusted (the plateau): one rung of the pilot's ladder, in x.
    inline constexpr double kConditioningPlateauStep = 5.0;

    //! \brief WHICH near-null directions the verdict reads: the indices of the \a count smallest eigenvalues of S that lie ABOVE \a dropFloor
    //! (and above 0), from \a ascending (S's eigenvalues, ascending).  \a dropFloor is the run's eigenvalue drop floor -- an Eigen / SVD ortho's
    //! orthoTol, else 0 (a pivoted Cholesky keeps directions far below its pivot tolerance, so it has no eigenvalue floor) -- the SAME floor the
    //! quotient range audit reads (\c WeakDirectionsOf).  A direction the ortho dropped carries no level, so a shift read there is no reason to
    //! raise a grid: Li bcc ccGRB-Q under Eigen 1e-6 (lane H 2026-12-22, cloud 20261222-162235) read 4.2 Ha (alias) and 1.6e6 Ha (ball) at a
    //! DROPPED lambda 2.5e-13 and raised the rasters to x 15 and the ball x 2 for it.  Fewer than \a count above the floor: all of them.
    std::vector<size_t> NearNullDirections(std::span<const double> ascending, size_t count, double dropFloor);

    //! One rung kind's reading at the fixed D (a \c SolidCalculation::NearNullRow summary).
    struct NearNullReading
    {
        double maxShift=0.0;      //!< max_u |δε_u| (Ha)
        double occShift=0.0;      //!< Σ_u n_u |δε_u| (Ha)
        double lambda=0.0;        //!< λ_u of the max
        double weyl=0.0;          //!< the rigorous ‖ΔH‖₂/λ_u there
        std::string where;        //!< "spin up, block 3" of the max
    };
    struct ConditioningInputs
    {
        NearNullReading alias, ball;     //!< the two rung kinds (ball empty when the pilot built no ball pair)
        double xRun=0.0;                 //!< the run's raster exponent (the density / V_long raster the alias pair measured)
        std::optional<std::pair<double,double>> before;   //!< the previous round's (x, alias maxShift): two pairs give a slope
        double frontier=0.0;             //!< the gap (Ha), or the smearing width where a smeared run's gap closes below it; <= 0: none (a hole, a kT 0 metal)
        bool   smeared=false;            //!< \a frontier is the smearing width (the gap closed: a metal)
        double target=0.0;               //!< the run's energy target (eps x atoms)
        bool   rasterStated=false, ballStated=false;
        double lambdaMin=0.0;            //!< the basis's smallest S eigenvalue, for the refusal (and the [basis trim] floor, cited)
    };
    struct ConditioningDecision
    {
        double xRaster=0.0;      //!< the raster x the verdict demands (0 = none)
        bool   ballUp=false;     //!< the ball pair breached: the density ball doubles
    };
    //! \brief POLICY ConditioningVerdict: judges \a in, files ONE row (choose / warn / refuse) with the rigorous bound, the measured value, the
    //! scale and the decision, and returns what the pilot must do.  A REFUSAL (a stated raster that breaches, or the cap) THROWS policy::Refused
    //! with "-- To fix this, please ...": the run is not this basis's answer.
    ConditioningDecision JudgeConditioning(const ConditioningInputs& in);
    //! \brief A STATED raster judged ON FAILURE (user ruling 2026-12-17, "(A) on failure"): the run's first iterate was REFUSED (UnphysicalStop) on
    //! rasters the user stated, so the refusal becomes this policy's.  \a r5 / \a r10 are the alias pair readings at that D against x + 5 and x + 10
    //! (V_loc long + Hartree); \a frontier as \c ConditioningInputs (0: none -- the prediction then asks for x + 10, the finest measured).  Files the
    //! REFUSE row and RETURNS the run failure's sentence ("policy ConditioningVerdict: ..."), naming lambda_min, the measured shifts, the predicted x
    //! and the keys to state -- the stage's UnphysicalEnergy failure carries it (an Outcome, as the bare first-energy refusal was).  A stated run that converges is
    //! never judged (zero cost); (C), a warning for one that converges on lambda_min < 1e-6, is OpenWork's possible next step.
    std::string JudgeStatedRasterOnFailure(const NearNullReading& r5, const NearNullReading& r10, double x, double frontier, bool smeared,
                                                  double lambdaMin, const std::string& unphysical);
    //! The raster x that brings \a shift (measured at \a x) under \a limit: \a x + ln(shift/limit)/c, c the slope from \a before when it shows
    //! decay (>= the floor), else the floor; at least one plateau step when a pair shows the plateau.  0 when \a shift already meets \a limit.
    double PredictConditioningRaster(double shift, double x, double limit, const std::optional<std::pair<double,double>>& before);
}
