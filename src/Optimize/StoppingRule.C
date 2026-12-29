// File: Optimize/StoppingRule.C  When a run is done.
//
// Split from qchem.Optimize.Minimize (module review, 2026-12-28).  Design: doc/Records/VOptimizeDIP_Design.md §3 (user ruling 2026-11-09, decision 4: the CLIENT owns
// convergence and the budget; the geometry client derives its thresholds from ε through a named calibration that stays in Calculation).

//! \brief qchem.Optimize.StoppingRule: the client's word on when a minimization is done.
//! \ingroup qcOptimize
//!
//! The rule belongs to the client, not to the algorithm: it says how good an answer is needed and how many steps it may cost.  Two algorithms under one rule therefore give answers
//! of the same quality.  The \ref OptimizeFactory_usage "factory" makes the usual rule from
//! its thresholds (\ref OptimizeGradientStepValue "what it tests"); a client with other wishes writes its own.
//!
//! \anchor OptimizeStoppingRule_usage
//! \par Usage
//! \include Optimize/examples/StoppingRule.C
export module qchem.Optimize.StoppingRule;
import std.compat;
export import qchem.Types;      // rvec_t

export namespace qchem::Optimize
{

//! \brief What a stopping rule sees of one evaluated point.
struct IterationState
{
    size_t        index;                   //!< 0 at the start, then the number of steps tried
    double        value;
    const rvec_t& gradient;                //!< projected onto the step space
    const rvec_t* step        = nullptr;   //!< the step that led here; none at the start
    double        valueChange = 0.0;       //!< from the point the step was taken from
};

double MaxAbs(const rvec_t& v);           //!< the largest component by absolute value; NaN if any component is
double RootMeanSquare(const rvec_t& v);

//! \brief When to stop.  Asked about every point that was evaluated.
class StoppingRule
{
public:
    enum class Decision
    {
        Continue,
        Converged,   //!< this point is the answer
        Budget       //!< stop without an answer
    };
    virtual ~StoppingRule() = default;
    virtual Decision Judge(const IterationState&) const = 0;
};

} // namespace qchem::Optimize
