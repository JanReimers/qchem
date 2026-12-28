// File: Optimize/Cost.C  The cost face every minimizer drives, and the capability faces beside it.
//
// Design: doc/Records/VOptimizeDIP_Design.md §1, approved by the user 2026-11-09.  THE FACES ARE EMERGENT (user, 2026-11-09): a best guess, refactored
// freely; not tier-1 hubs, no hub-interfaces.snapshot entry.  Later faces, each with its first client: LeastSquares (the grid tool), Retraction (GDM),
// Curvature (Hv, the Newton family).
//
// Evaluate once took a Want{gradient} for a value-only ask.  Nothing asked for one and the one real cost ignored it, so it went (module review,
// 2026-12-28); a derivative-free algorithm brings its own ask.

//! \brief qchem.Optimize.Cost: what a function must offer to be minimized, and what it may offer besides.
//! \ingroup qcOptimize
//!
//! A cost is a function of its parameters \f$\mathbf{q}\f$ that gives back a value and a gradient (\c Cost).  That is all any algorithm needs.  What only some costs know
//! stands beside it as a separate face, and an algorithm that can use one asks whether the cost has it:
//!
//! | face | what the cost tells | a cost without it |
//! |---|---|---|
//! | \c Projected | the directions a step may take | may move in all of them |
//! | \c ModelHessian | a model of the curvature to start from | starts from a constant |
//! | \c ValueNoise | how far off its value may be | is exact to roundoff |
//!
//! \par A calculation is not a cost
//! A cost is a calculation together with its parameters: the energy of a crystal as a function of its free coordinates, say.  So a client writes a small class that holds both and
//! implements these faces.  The calculation then knows nothing of minimizers, and the minimizer nothing of the calculation.
//!
//! \anchor OptimizeCost_usage
//! \par Usage
//! A chain of springs as a cost that may fail, with the chain held in place by its step space:
//! \include Optimize/examples/Cost.C
export module qchem.Optimize.Cost;
import std.compat;
export import qchem.Types;      // rvec_t
export import qchem.Outcome;

export namespace qchem::Optimize
{

struct CostValue { double value = 0.0; rvec_t gradient; };   //!< what one evaluation gives
//! What the algorithm sees of a failed evaluation.  The client's own typed failure travels beside it (\c tCost).
struct CostFailure { std::string details; };

//! \brief A function to minimize: the one face every algorithm needs.
class Cost
{
public:
    virtual ~Cost() = default;
    virtual size_t Dimension() const = 0;   //!< the number of parameters
    //! The value and the gradient at \a q.  Not \c const: a calculation may carry its last solution on to the next point.
    virtual Outcome<CostValue, CostFailure> Evaluate(const rvec_t& q) = 0;
};

//! \brief The directions a step may take from \a q, as an orthogonal projector \f$P=P^T=P^2\f$.  It is applied to every gradient and every step, and never formed as a matrix by the cost.
class Projected
{
public:
    virtual ~Projected() = default;
    virtual rvec_t Project(const rvec_t& q, const rvec_t& v) const = 0;   //!< \f$P(\mathbf{q})\,\mathbf{v}\f$
};

//! \brief A model of the second derivatives, to start from.
class ModelHessian
{
public:
    virtual ~ModelHessian() = default;
    virtual rvec_t ApplyH0(const rvec_t& q, const rvec_t& v) const = 0;   //!< \f$H_0(\mathbf{q})\,\mathbf{v}\f$, with \f$H_0\f$ symmetric
};

//! \brief How far off the value may be.
//!
//! An iterative calculation stops at a tolerance and an integration grid has an error, so two evaluations can differ with no change in the true value.  A rise smaller than the
//! noise of the two points together is not taken for a rise.
class ValueNoise
{
public:
    virtual ~ValueNoise() = default;
    virtual double Noise(const rvec_t& q, double value) const = 0;   //!< a bound on the error of the \a value found at \a q, in the value's own units
};

//! The noise of a cost that states none is \c kRoundoffUnits \f$\times\,\epsilon\,|\mathrm{value}|\f$, where \f$\epsilon\f$ is the spacing of doubles at 1.
// EMPIRICAL: the rutile model's value rose by ~5 ε relative from one evaluation to the next at |g| 2e-9 (lane H, 2026-11-09); 16 units bounds a short sum's
// accumulated rounding.
inline constexpr double kRoundoffUnits = 16.0;
double RoundoffNoise(double value);   //!< the noise of a value that is exact to roundoff

//! \brief The base of a cost whose evaluations fail with a type of their own.
//!
//! The client implements \c EvaluateTyped.  The algorithms see only a \c CostFailure, and \c Minimize hands the client its own \a Fail back.
//! \tparam Fail the client's failure; it needs a \c std::string member \c details.
template <class Fail> class tCost : public virtual Cost
{
public:
    virtual Outcome<CostValue, Fail> EvaluateTyped(const rvec_t& q) = 0;   //!< \c Evaluate, with the client's own failure
    Outcome<CostValue, CostFailure> Evaluate(const rvec_t& q) final
    {
        auto r=EvaluateTyped(q);
        if (r) { itsFailure.reset(); return Outcome<CostValue, CostFailure>::Ok(r.TakeValue()); }
        itsFailure=r.Error();
        return Outcome<CostValue, CostFailure>::Fail(CostFailure{r.Error().details});
    }
    //! The failure of the last evaluation, if it failed.
    const std::optional<Fail>& LastFailure() const [[clang::lifetimebound]] {return itsFailure;}
private:
    std::optional<Fail> itsFailure;
};

} // namespace qchem::Optimize
