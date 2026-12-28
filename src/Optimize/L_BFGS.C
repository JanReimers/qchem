// File: Optimize/L_BFGS.C  Limited-memory BFGS + a trust radius.
//
// The second algorithm of V-OPTIMIZE-DIP §8 step 3: that it SUBSTITUTES for BFGS-RFO on the same cost is the LSP proof of the faces.

//! \brief qchem.Optimize.L_BFGS: the minimizer for many parameters.
//! \ingroup qcOptimize
//!
//! It keeps no matrix, only the last few steps \f$\mathbf{s}_k\f$ and the changes \f$\mathbf{y}_k\f$ of the gradient they made, and builds the product of the inverse second derivatives with
//! the gradient from them (the two-loop recursion; Nocedal and Wright, *Numerical Optimization*, algorithm 7.4).  The recursion starts from
//! \f$ \gamma=\mathbf{s}\cdot\mathbf{y}/\mathbf{y}\cdot\mathbf{y} \f$ of the newest pair times the unit matrix.  The step \f$-H^{-1}\mathbf{g}\f$ is cut to the
//! \ref OptimizeTrustRegion_usage "trust radius".
//!
//! A step costs \f$O(n)\f$ times the number of pairs kept, so a hundred thousand parameters are no burden.  It takes no \c ModelHessian, since it would need its inverse, and it hands no curvature
//! on to a later run.  With few parameters \ref OptimizeBFGSRFO_usage "BFGS_RFO" often needs fewer evaluations.
//!
//! \anchor OptimizeLBFGS_usage
//! \par Usage
//! \include Optimize/examples/L_BFGS.C
export module qchem.Optimize.L_BFGS;
import std.compat;
export import qchem.Optimize.TrustStepper;

export namespace qchem::Optimize
{

//! \brief Limited-memory BFGS: see \ref OptimizeLBFGS_usage "qchem.Optimize.L_BFGS".
class L_BFGS : public TrustStepper
{
public:
    struct Options
    {
        TrustOptions trust;
        double       initialCurvature = 0.5;   //!< the first step is the gradient divided by this
        size_t       memory           = 8;     //!< pairs kept
    };
    //! Throws unless the radii are in order (\c TrustRegion) and the curvature and the memory are positive.
    explicit L_BFGS(const Options& options);
    L_BFGS();   //!< the default options
    std::string Name() const override {return "L-BFGS";}
protected:
    void Begin(const Cost&, const rvec_t& q) override;
    Step Move (const rvec_t& q, const rvec_t& g, double radius) override;
    void Learn(const rvec_t& s, const rvec_t& y, double sy) override;
private:
    rvec_t InverseHessianTimes(const rvec_t& g) const;
    double             itsInitialCurvature;
    size_t             itsMemory;
    std::deque<rvec_t> itsS, itsY;   // the pairs, newest last
};

} // namespace qchem::Optimize
