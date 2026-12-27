// File: Calculation/SamplerTightening.C  The rho-tilde sampler's audited error over a run: one SCF's record, and the run's one tightening.
//
// The sampler's tolerance tau is fixed from the seed and never changes inside an SCF; what it delivers is the samp/τ column (delivered error
// over tau, > 1 = over target).  When an SCF of the run ends with a row over target, the NEXT SCF BOUNDARY that rebuilds the Hamiltonian (the
// pilot's next round, a re-seat) scales tau by 1/(kSamplerTighteningMargin x worst), ONCE PER RUN and TIGHTEN-ONLY, so it can neither oscillate
// nor creep (user rulings 2026-11-04).  An annealed stage that keeps its Hamiltonian, or the last SCF of the run, cannot be re-sized: its
// over-target is reported, never silent.
//
// A NON-FINITE READING IS A FAILED MEASUREMENT, NOT AN ERROR SIZE (lane S 2026-12-27).  A NaN says the sampled series or its check went NaN;
// it carries no size to scale tau by, and 1/(1.5 x inf) = 0 would UNSET tau (the sampler reads tau 0 as "no target").  So it is counted and
// reported apart, and the tightening reads the finite rows only.  Until then std::max(worst, NaN) kept worst and NaN > 1 is false: the row
// looked like no error at all.

//! \brief qchem.SamplerTightening: the audited error of the \f$\tilde\rho\f$ sampler over a run, and the run's ONE tightening of its tolerance.
//! \ingroup qchem
//!
//! \anchor SamplerTightening_usage
//! \par Usage
//! \include Calculation/examples/SamplerTightening.C
//!
//! \par The rule
//! Each SCF iteration reads the sampler's delivered error over its tolerance \f$\tau\f$; above 1 it is over target.  The first SCF that ends
//! with a finite reading \f$w>1\f$ makes the next Hamiltonian build scale \f$\tau\f$ by \f$1/(1.5\,w)\f$, once per run.  A reading that is not
//! finite is a failed measurement: it is counted apart and never scales \f$\tau\f$.
export module qchem.SamplerTightening;
import std.compat;

export namespace qchem
{

//! \brief THE MARGIN of the one tightening: tau is scaled by 1/(margin x worst), so the re-sized sampler lands under target, not on it.
inline constexpr double kSamplerTighteningMargin = 1.5;

class SamplerTightening
{
public:
    //! One SCF's audit, as its end reports it.
    struct SCFRecord
    {
        double worst=0.0;           //!< the worst FINITE delivered/tau (0: none read)
        size_t firstOver=0;         //!< the first iteration over target (0: none)
        size_t failed=0;            //!< rows whose reading was not finite
        size_t firstFailed=0;       //!< the first of them (0: none)
        bool   alreadyTightened=false;
        bool   IsOverTarget() const {return worst>1.0;}
        bool   HasFailedMeasurement() const {return failed>0;}
    };
    //! The one tightening, when a boundary makes it.
    struct Tightening { double worst=0.0, scaleOld=1.0, scaleNew=1.0; };

    //! A new SCF starts: its record is empty.
    void BeginSCF();
    //! One iteration's delivered/tau.
    void Read(size_t iteration, double deliveredOverTau);
    //! The SCF ended: its record.  Over target, and not tightened before, it is what the next boundary acts on.
    SCFRecord EndSCF();
    //! An SCF boundary that rebuilds the Hamiltonian: tightens (once per run) for the last over-target SCF, else nullopt.
    std::optional<Tightening> AtBoundary();
    //! The factor on tau at every Hamiltonian build (the recipe's \c SamplingAccuracy::tauScale); never rises.
    double TauScale() const {return itsTauScale;}
private:
    SCFRecord itsSCF;
    double    itsPending   = 0.0;     //!< a finished SCF's over-target worst awaiting the next boundary (0 = none)
    double    itsTauScale  = 1.0;
    bool      itsTightened = false;
};

} // namespace qchem
