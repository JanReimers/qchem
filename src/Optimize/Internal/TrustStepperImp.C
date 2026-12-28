// File: Optimize/Internal/TrustStepperImp.C  What every quasi-Newton algorithm with a trust radius does the same way.
//
// Both steppers wrote the incumbent's bookkeeping, the projection, the curvature test and the call to the trust radius out in full until the module review of 2026-12-28.

//! \brief qchem.Optimize.Internal.TrustStepperImp: the common half of the quasi-Newton algorithms that limit their steps by a trust radius.
//! \ingroup qcOptimize
//!
//! Such an algorithm keeps a model of the cost, \f$ m(\mathbf{s})=\mathbf{g}\cdot\mathbf{s}+\tfrac12\,\mathbf{s}^TH\,\mathbf{s} \f$, and learns \f$H\f$ from its own steps: a step
//! \f$\mathbf{s}\f$ that changed the gradient by \f$\mathbf{y}\f$ says that \f$H\mathbf{s}=\mathbf{y}\f$.  \c TrustStepperImp holds the \ref OptimizeTrustRegion_rules "trust radius", projects
//! every step and every \f$\mathbf{y}\f$ onto the cost's step space, tests whether a pair is a curvature at all (\f$\mathbf{s}\cdot\mathbf{y}>0\f$), and judges the trial.
//! A new algorithm derives from it, supplies the three parts that are its own, \c Begin, \c Move and \c Learn, and gets a name and a line in \ref OptimizeFactory_usage "Factory".
//! Nothing here, nor in what this imports, knows the list of the algorithms.
//!
//! A rejected step teaches as much as an accepted one: its evaluation is paid for, and what it measured holds.
//!
//! A run whose radius collapses is the exception.  Its last steps were all rejected and ever shorter, and a small error of a gradient, divided by a tiny step, is a large error of \f$H\f$.
//! So the model goes back to what it was at the last accepted point (\c Keep, \c Restore) and the radius to its initial value; the run is over, and this is what a later run can go on from.
export module qchem.Optimize.Internal.TrustStepperImp;
import std.compat;
export import qchem.Optimize.Internal.TrustRegion;

export namespace qchem::Optimize
{

//! \brief A quasi-Newton algorithm with a trust radius, up to its model.
class TrustStepperImp : public virtual Stepper
{
public:
    std::optional<std::string> Refuse(const Cost&) const override {return std::nullopt;}   //!< needs nothing beyond \c Cost
    void     Start  (const Cost&, const rvec_t& q) final;
    Proposal Propose(const rvec_t& q, const CostValue& here) final;
    Verdict  Tell   (const rvec_t& step, const CostValue& there, double noise) final;
protected:
    //! \brief A step no longer than the radius, and what the model promises of it.  An empty \c step means that nothing can move.
    struct Step
    {
        rvec_t s;
        double predicted = 0.0;     //!< the model's change of the value
        bool   limited   = false;   //!< the radius cut it
    };
    explicit TrustStepperImp(const TrustOptions& options) : itsTrust(options) {}
    //! Make the first model, at \a q.  The radius has been set to its initial value.
    virtual void Begin(const Cost&, const rvec_t& q) = 0;
    //! The step from \a q, where the projected gradient is \a g.
    virtual Step Move(const rvec_t& q, const rvec_t& g, double radius) = 0;
    //! Take in that the step \a s changed the gradient by \a y; \a sy is their product, and positive.
    virtual void Learn(const rvec_t& s, const rvec_t& y, double sy) = 0;
    //! The run stands at a new point: remember the model as it is.  An algorithm that hands nothing on to a later run needs neither this nor \c Restore.
    virtual void Keep() {}
    //! Go back to the model last kept.
    virtual void Restore() {}

    const Projected* StepSpace() const {return itsProjected;}                  //!< null when every direction is free
    rvec_t           Project(const rvec_t& q, const rvec_t& v) const;          //!< onto the cost's step space at \a q
    TrustRegion&       Trust()       [[clang::lifetimebound]] {return itsTrust;}
    const TrustRegion& Trust() const [[clang::lifetimebound]] {return itsTrust;}
private:
    TrustRegion      itsTrust;
    const Projected* itsProjected = nullptr;   // the cost's, not owned: the cost outlives the run
    rvec_t           itsQ, itsG;               // where the last step was proposed from, and the projected gradient there
    double           itsValue     = 0.0;
    double           itsPredicted = 0.0;       // of the last step proposed
    bool             itsLimited   = false;
};

} // namespace qchem::Optimize
