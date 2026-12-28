// File: Optimize/TrustRegion.C  The trust radius every no-line-search stepper shares, with the noise rules of
//! \file Optimize/TrustRegion.C
//! \brief The trust radius every no-line-search stepper shares, with the noise rules of doc/Records/VOptimizeDIP_Design.md §4 in ONE place
//! (so BFGS-RFO and L-BFGS judge a rise identically: the LSP pair of §8 step 3).
//! \ingroup qcOptimize
// doc/Records/VOptimizeDIP_Design.md §4 in ONE place (so BFGS-RFO and L-BFGS judge a rise identically: the LSP pair of §8 step 3).
//
//   RULE 1: only a rise beyond the noise (δ(here) + δ(there)) is a rise.  It rejects the step and cuts the radius x 1/4; a radius cut
//           below its minimum COLLAPSES the run.
//   RULE 2: the ratio actual / predicted means something only when the prediction exceeds the noise.  Above it: grow x2 on a
//           well-predicted step the radius held back (ratio > 3/4), shrink x1/2 on a poor one (ratio < 1/4).  Below it: HOLD.
// The constants 1/4, 3/4, x2, x1/2, x1/4 are the textbook trust-region schedule (Nocedal & Wright, Alg. 4.1), carried over unchanged
// from GeometryOptimizer (lane B, 2026-11-07).
export module qchem.Optimize.TrustRegion;
import std.compat;
export import qchem.Optimize.Minimize;   // Verdict

export namespace qchem::Optimize
{

struct TrustOptions
{
    double initial = 0.3;
    double max     = 1.0;
    double min     = 1.0e-6;   //!< a rejection that cuts the radius below this ends the run: Verdict Collapsed
};

//! What a stepper knows of a step it tried.
struct Trial
{
    double change    = 0.0;     //!< value(there) - value(here)
    double predicted = 0.0;     //!< the model's change
    double noise     = 0.0;     //!< bounds the part of \c change that is not a change
    double length    = 0.0;     //!< |step|
    bool   limited   = false;   //!< the step was cut to the radius
    bool   learned   = true;    //!< the trial changed the stepper's model
};

class TrustRegion
{
public:
    //! THROWS unless 0 < min <= initial <= max.
    explicit TrustRegion(const TrustOptions& options);
    void   Reset() {itsRadius=itsOpts.initial;}
    //! Continue from \a radius (a resumed run, \c CurvatureCarrier), held to [min, max].
    void   ResetTo(double radius) {itsRadius=std::clamp(radius, itsOpts.min, itsOpts.max);}
    double Radius() const {return itsRadius;}
    //! Judge a trial (rules 1 and 2) and update the radius.
    Verdict Judge(const Trial&);
private:
    TrustOptions itsOpts;
    double       itsRadius;
};

} // namespace qchem::Optimize
