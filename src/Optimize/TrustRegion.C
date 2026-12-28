// File: Optimize/TrustRegion.C  The trust radius and its noise rules.
//
// Design: doc/Records/VOptimizeDIP_Design.md §4; below the noise, and after a collapse: doc/Records/ModuleReview_qcOptimize.md, F10 (user 2026-12-28, "Both changes").  In ONE place, so that BFGS-RFO and L-BFGS judge a rise identically (the LSP pair of §8 step 3).  Rule 3 of §4, that every
// evaluated point is judged by the stopping rule, is the driver's.
// WHY THE NOISE: the rutile model collapsed its radius at a converged point, because each retry rose by roundoff (lane H, 2026-11-09).
// The constants 1/4, 3/4, x2, x1/2, x1/4 are the textbook schedule (Nocedal & Wright, Alg. 4.1).

//! \brief qchem.Optimize.TrustRegion: how long a step may be, learned from how the last ones went.
//! \ingroup qcOptimize
//!
//! An algorithm works from a model of the cost, and the model is good only nearby.  The trust radius \f$\Delta\f$ is how far it is trusted.  After each trial the change of the
//! value, \f$\Delta f\f$, is compared with the change the model predicted, \f$m\f$, and with the noise \f$\delta\f$ of the two values together.  With \f$r\f$ the ratio of the change to the
//! prediction:
//!
//! | the trial | the step | the radius |
//! |---|---|---|
//! | the value rose beyond the noise, \f$\Delta f>\delta\f$ | rejected | \f$\Delta/4\f$; below the smallest radius the run is over |
//! | the model was good, \f$r>3/4\f$, and the radius had cut the step | accepted | \f$2\Delta\f$, up to the largest |
//! | the model was poor, \f$r<1/4\f$ | accepted | \f$\Delta/2\f$, down to the smallest |
//! | anything else | accepted | kept |
//!
//! Where the prediction is larger than the noise, the change is that of the value: \f$r=\Delta f/m\f$.  Where it is lost in the noise, \f$\lvert m\rvert\le\delta\f$, a difference of
//! values says nothing, and the change is taken from the gradients \f$\mathbf{g}\f$ and \f$\mathbf{g}'\f$ at the two ends of the step \f$\mathbf{s}\f$:
//! \f[ r=\frac{\tfrac12(\mathbf{g}+\mathbf{g}')\cdot\mathbf{s}}{m} . \f]
//! It is exact for a quadratic cost.  So a radius that has become small can grow again however small the changes of the value are.  The report's row of the trial says which of the two was used
//! (\c judgedBy).
//!
//! There is no line search: one evaluation may be a whole self-consistent calculation, and a radius needs none beyond the steps themselves.
//!
//! \anchor OptimizeTrustRegion_usage
//! \par Usage
//! \include Optimize/examples/TrustRegion.C
export module qchem.Optimize.TrustRegion;
import std.compat;
export import qchem.Optimize.Stepper;   // Verdict

export namespace qchem::Optimize
{

//! \brief The radii, in the units of the cost's parameters.
struct TrustOptions
{
    double initial = 0.3;
    double max     = 1.0;
    double min     = 1.0e-6;   //!< a rejection that cuts the radius below this ends the run
};

//! \brief What an algorithm knows of a step it tried.
struct Trial
{
    double change      = 0.0;   //!< of the value
    double slopeChange = 0.0;   //!< the same change from the gradients at the two ends, \f$\tfrac12(\mathbf{g}+\mathbf{g}')\cdot\mathbf{s}\f$
    double predicted   = 0.0;   //!< the change the model promised
    double noise       = 0.0;   //!< a change smaller than this is none
    double length      = 0.0;   //!< of the step
    bool   limited     = false; //!< the radius had cut the step
    bool   learned     = true;  //!< the trial changed the model, so the next proposal differs by itself
};

//! \brief The radius, and the judge of a trial.
class TrustRegion
{
public:
    //! Throws unless 0 < min <= initial <= max.
    explicit TrustRegion(const TrustOptions& options);
    void    Reset() {itsRadius=itsOpts.initial;}
    void    ResetTo(double radius) {itsRadius=std::clamp(radius, itsOpts.min, itsOpts.max);}   //!< go on from \a radius, held between the smallest and the largest
    double  Radius() const {return itsRadius;}
    Verdict Judge(const Trial&);   //!< the table above: gives the verdict and changes the radius
private:
    TrustOptions itsOpts;
    double       itsRadius;
};

} // namespace qchem::Optimize
