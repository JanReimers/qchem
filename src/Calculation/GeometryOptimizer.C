// File: Calculation/GeometryOptimizer.C
//! \file Calculation/GeometryOptimizer.C
//! \brief qchem::GeometryOptimizer -- the GEOMETRY CLIENT of qcOptimize (V-OPTIMIZE-DIP §8 step 2, doc/Records/VOptimizeDIP_Design.md; user
//! rulings 2026-11-07, doc/GeometryOptimizationPlan.md §12: Cartesian behind a coordinate map, the force threshold derived from eps by a
//! named calibration, no finite-difference forces).
//! \ingroup qchem
//
// qchem::GeometryOptimizer -- the GEOMETRY CLIENT of qcOptimize (V-OPTIMIZE-DIP §8 step 2, doc/Records/VOptimizeDIP_Design.md; user
// rulings 2026-11-07, doc/GeometryOptimizationPlan.md §12: Cartesian behind a coordinate map, the force threshold derived from eps by a
// named calibration, no finite-difference forces).  It holds what is GEOMETRY and nothing that is an algorithm:
//   - \c CoordinateMap: q <-> (cell, R), forces -> dE/dq, the step space.  A molecule maps Cartesian (\c CartesianMap, the external
//     modes projected out); a solid maps its free Wyckoff parameters (\c WyckoffMap, qchem.WyckoffMap);
//   - \c PESCost: THE ADAPTER that makes a PotentialEnergySurface seen through a map look like a cost of q (user ruling 2026-11-09,
//     decision 1): R = map.At(q), (E, F) = pes.ConvergeAt(R), g = map.Gradient(q, F);
//   - \c ForceThresholdCalibration and \c OptimizerOptions: the client's stopping rule, derived from eps;
//   - \c GeometryOptimizer: PESCost + the rule + a Stepper (BFGS-RFO or L-BFGS, a reported policy by size), run by Optimize::Minimize.
// The algorithm (BFGS + RFO + trust radius, and its noise rules) lives in qcOptimize, which knows no chemistry.
export module qchem.GeometryOptimizer;
import std.compat;
export import qchem.PotentialEnergySurface;   // the surface it drives, PESGeometry, PESFailure
export import qchem.Optimize.Minimize;        // the cost faces, the stepper, the stopping rule, the driver
export import qchem.Optimize.StepperOptions;  // TrustOptions
export import qchem.Types;                    // rvec_t, rmat_t, rvec3_t, rmat3_t
import qchem.Blaze;                           // eigen
import qchem.Reporting;                       // the point's SCF iterations, into the minimizer's row
import qchem.Policy;                          // the Auto algorithm choice reports itself

export namespace qchem
{

//! \brief How a geometry is parameterised for the optimizer: q <-> (cell, R), forces -> dE/dq, and the subspace a step may move in.
//! Data-free and abstract (CLAUDE.md design rule): the optimizer never sees R, a cell, or what the map does.
class CoordinateMap
{
public:
    virtual ~CoordinateMap() = default;
    virtual size_t Dimension() const = 0;
    virtual rvec_t Start() const = 0;                         //!< q of the reference geometry
    virtual PESGeometry At(const rvec_t& q) const = 0;        //!< the geometry q stands for
    //! What each point must carry for \c Gradient: forces always; the stress too when q holds cell coordinates.
    virtual PESRequest PointRequest() const = 0;
    //! dE/dq at \a q from the point's derivatives: −Jᵀ F (J = ∂R/∂q) for the positions, and the stress's share for a cell coordinate.
    //! THROWS when the point lacks what \c PointRequest names, or carries the wrong number of forces.
    virtual rvec_t Gradient(const rvec_t& q, const PESPoint& point) const = 0;
    //! \a v with the directions the map holds fixed at \a q removed: an ORTHOGONAL projection (P = Pᵀ = P²), applied to every gradient,
    //! step and Hessian-update vector, so the optimizer cannot move what the map fixes.
    virtual rvec_t Project(const rvec_t& q, const rvec_t& v) const = 0;
    //! H₀ v: the model curvature a quasi-Newton history starts from, in q (Ha/q²).  \a atomCurvature (Ha/bohr²) is the client's guess
    //! for a position coordinate; a map with other kinds of coordinate (a cell's strains) states its own model for those.
    virtual rvec_t ApplyModelHessian(const rvec_t& q, const rvec_t& v, double atomCurvature) const = 0;
};

//! One point-group operation for \c CartesianMap's symmetrization: atom a goes to atom \c perm[a], at \c rotation · R_a (about the origin).
struct SymmetryOperation
{
    rmat3_t            rotation;
    std::vector<size_t> perm;
};

//! \brief THE MOLECULAR MAP: q = the Cartesian positions (bohr), flattened atom by atom.
//!
//! \c External::Rigid (a molecule's default) removes the 3 translations and 3 rotations (2 for a linear molecule) about the current
//! centroid, so a step never moves the molecule as a whole; \c None keeps all 3N directions (a model surface that is not
//! translation invariant).  Given \a ops, the step space is also SYMMETRIZED onto the group's totally symmetric subspace,
//! (1/|G|) Σ_g g·v, so a symmetric start stays on the group whatever asymmetric noise its forces carry (level 1, imposed relaxation).
//! The rigid subspace is invariant under the group, so the two projections commute.
class CartesianMap : public virtual CoordinateMap
{
public:
    enum class External {Rigid, None};
    //! THROWS when the reference has no atoms, carries a cell (a solid needs its own map), or is not symmetric under \a ops to \a symTol.
    CartesianMap(const PESGeometry& reference, External external=External::Rigid, std::vector<SymmetryOperation> ops={}, double symTol=1e-8);
    size_t      Dimension() const override {return 3*itsRef.R.size();}
    rvec_t      Start() const override;
    PESGeometry At(const rvec_t& q) const override;
    PESRequest  PointRequest() const override {return PESRequest{.forces=true};}
    rvec_t      Gradient(const rvec_t& q, const PESPoint& point) const override;
    rvec_t      Project(const rvec_t& q, const rvec_t& v) const override;
    rvec_t      ApplyModelHessian(const rvec_t&, const rvec_t& v, double atomCurvature) const override {return atomCurvature*v;}
    //! The largest |g·R_a − R_{g(a)}| over the operations at \a q (bohr): 0 on the group.  A test and report quantity.
    double      Asymmetry(const rvec_t& q) const;
private:
    PESGeometry                    itsRef;
    External                       itsExternal;
    std::vector<SymmetryOperation> itsOps;
};

//! \brief The named calibration from eps to the force threshold (ruling §12.2).  RIGOROUS: none -- the XC mesh has no error bound.
//! EMPIRICAL: the grid's force error is ~ eta x max|ΔH_ij| (H₂O, LDA/GTH/DZVP-MOLOPT, five rungs, two coordinates: 7-14x; doc/
//! GeometryOptimizationPlan.md §8, ~/Code/qchem6-runs/H2O/fdforces).  ONE molecule: re-measure on analytic forces before trusting it.
struct ForceThresholdCalibration
{
    double eta    = 15.0;   //!< grid force error / max|ΔH_ij| (H₂O: 10, 14, 14, 7 on four rungs)
    double margin = 3.0;    //!< the threshold sits this far above the expected grid force error, so the optimizer never chases the grid
    double ForceThreshold(double eps) const {return margin*eta*eps;}   //!< Ha/bohr: 4.5e-4 at eps = 1e-5
};

//! \brief The geometry client's settings: its STOPPING RULE (converged when max|g| <= maxGradient, rms(g) <= rmsGradient, and either
//! max|step| <= maxStep or |ΔE| <= energyChange; units Ha, bohr -- q's units for a non-Cartesian map), the ENERGY NOISE its points
//! carry, and the default stepper's own knobs.
struct OptimizerOptions
{
    double maxGradient  = 4.5e-4;
    double rmsGradient  = 3.0e-4;
    double maxStep      = 1.8e-3;
    double energyChange = 1.0e-6;
    //! Ha: two evaluations of one geometry may differ by this much (\c PESCost's ValueNoise).  0: exact to roundoff (a model surface).
    double energyNoise  = 0.0;
    size_t maxSteps     = 200;
    //! The algorithm.  \c Auto is a POLICY (reported under \c policy): BFGS-RFO up to \c kDenseStepperMaxDimension parameters,
    //! L-BFGS above.  Either minimises the same PESCost under the same rule (V-OPTIMIZE-DIP §8 step 3).
    enum class Algorithm {Auto, BFGS_RFO, L_BFGS};
    Algorithm              algorithm = Algorithm::Auto;
    Optimize::TrustOptions trust;                    //!< the stepper's trust radii (both steppers)
    //! Ha/bohr²: the curvature guess for a POSITION coordinate.  BFGS-RFO starts from the map's model Hessian built on it (this x 1 for
    //! a positions-only map); L-BFGS's first step is 1/this.
    double                 initialCurvature = 0.5;
    size_t                 memory = 8;               //!< L-BFGS's (s, y) pairs
    //! The thresholds DERIVED from eps (ruling §12.2): max|g| from the calibration, rms 2/3 of it, the step 4x it (the conventional ratios,
    //! Gaussian's 4.5e-4 / 3.0e-4 / 1.8e-3), and the energy change eps.  The energy noise is eps too: the run's grids are sized per point
    //! from eps, so two nearby points' energies agree to about eps and no better.  The stepper keeps its defaults.
    static OptimizerOptions FromEps(double eps, const ForceThresholdCalibration& cal={});
    std::unique_ptr<Optimize::StoppingRule> Rule() const;   //!< the stopping rule these thresholds make
};

//! The \c Algorithm::Auto policy's switch: BFGS-RFO diagonalises the dense n x n step-space projector every step (O(n³): 1e9 flops at
//! 10³), so above this L-BFGS (O(memory · n), matrix-free) takes over (doc/Records/VOptimizeDIP_Design.md §5).
inline constexpr size_t kDenseStepperMaxDimension = 1000;

//! \brief THE ADAPTER: a PotentialEnergySurface seen through a CoordinateMap, as a cost of q.  Every evaluation asks for what the map's
//! \c PointRequest names (forces; and the stress for a cell map); a point that cannot give them (\c NoGradient) or fails its SCF is
//! the cost's failure, carried back typed (\c PESFailure).  Its capabilities come from what it holds: the step space and the model
//! Hessian from the map, the value noise and the atom curvature from the client.  Writes the point's SCF iterations into the caller's
//! report row.
class PESCost : public virtual Optimize::tCost<PESFailure>, public virtual Optimize::Projected, public virtual Optimize::ValueNoise,
                public virtual Optimize::ModelHessian
{
public:
    //! THROWS when \a energyNoise < 0 or \a atomCurvature <= 0.
    PESCost(PotentialEnergySurface& surface, const CoordinateMap& map, double energyNoise, double atomCurvature);
    size_t Dimension() const override {return itsMap.Dimension();}
    Outcome<Optimize::CostValue, PESFailure> EvaluateTyped(const rvec_t& q) override;
    rvec_t Project(const rvec_t& q, const rvec_t& v) const override {return itsMap.Project(q, v);}
    //! The larger of HALF the client's energy noise (one point's share) and the value's roundoff.
    double Noise(const rvec_t&, double value) const override;
    rvec_t ApplyH0(const rvec_t& q, const rvec_t& v) const override {return itsMap.ApplyModelHessian(q, v, itsAtomCurvature);}
private:
    PotentialEnergySurface& itsSurface;
    const CoordinateMap&    itsMap;
    double                  itsNoise;
    double                  itsAtomCurvature;
};

struct OptimizedGeometry : Optimize::Minimum
{
    PESGeometry geometry;
};
using OptimizeFailure = Optimize::MinimizeFailure<PESFailure>;   //!< \c why Cost carries the point's own \c PESFailure

//! \brief Minimise the surface over the map's coordinates: PESCost + the options' rule + a stepper.
class GeometryOptimizer
{
public:
    //! The stepper \a options.algorithm names (the \c Auto policy reports its choice).
    GeometryOptimizer(PotentialEnergySurface& surface, const CoordinateMap& map, const OptimizerOptions& options={});
    //! With a stepper of the caller's: any Stepper minimises the same cost (the LSP claim of V-OPTIMIZE-DIP §8 step 3).
    GeometryOptimizer(PotentialEnergySurface& surface, const CoordinateMap& map, const OptimizerOptions& options,
                      std::unique_ptr<Optimize::Stepper> stepper);
    Outcome<OptimizedGeometry, OptimizeFailure> Run();
    //! THE STEPPER'S CARRIED STATE (\c Optimize::CurvatureCarrier: curvature + trust radius), when its algorithm carries one: what a resumed
    //! run seeds from.  Empty otherwise.
    std::optional<Optimize::CarriedCurvature> Carried() const;
    //! Seed the run's stepper with \a c (a resumed relax).  False when the algorithm carries none (it then starts as ever).
    bool Seed(const Optimize::CarriedCurvature& c);
    //! Did \c Run's start take the seeded curvature (false: none seeded, the dimension differed, or the algorithm carries none)?
    bool CurvatureWasSeeded() const;
private:
    PESCost                            itsCost;
    const CoordinateMap&               itsMap;
    OptimizerOptions                   itsOpts;
    std::unique_ptr<Optimize::Stepper> itsStepper;
};

} // namespace qchem
