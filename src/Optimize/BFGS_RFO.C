// File: Optimize/BFGS_RFO.C  BFGS + a rational-function step + a trust radius.
//
// Moved from qchem::GeometryOptimizer (lane B, 2026-11-07) with the noise rules of doc/Records/VOptimizeDIP_Design.md §4 (lane H, 2026-11-09).

//! \brief qchem.Optimize.BFGS_RFO: the minimizer for few parameters and costly evaluations.
//! \ingroup qcOptimize
//!
//! It keeps the whole matrix of second derivatives \f$H\f$ and corrects it after each step \f$\mathbf{s}\f$ from the change \f$\mathbf{y}\f$ of the gradient (Broyden, Fletcher, Goldfarb, Shanno):
//! \f[ H \leftarrow H+\frac{\mathbf{y}\mathbf{y}^T}{\mathbf{y}\cdot\mathbf{s}}-\frac{(H\mathbf{s})(H\mathbf{s})^T}{\mathbf{s}^TH\mathbf{s}}. \f]
//! The first \f$H\f$ comes from a run before (\c Seed), or from the cost (\c ModelHessian), or is a constant.  The step is the rational-function step: with
//! \f$(\mathbf{v},v_0)\f$ the eigenvector of the lowest eigenvalue of
//! \f[ \begin{pmatrix} H & \mathbf{g}\\ \mathbf{g}^T & 0\end{pmatrix}, \qquad \mathbf{s}=\mathbf{v}/v_0 . \f]
//! It goes downhill whatever the signs of the eigenvalues of \f$H\f$, and is cut to the \ref OptimizeTrustRegion_usage "trust radius".
//!
//! Each step costs \f$O(n^3)\f$: nothing beside the evaluation of an energy for up to about a thousand parameters.  Beyond that use \ref OptimizeLBFGS_usage "L_BFGS".
//!
//! \anchor OptimizeBFGSRFO_usage
//! \par Usage
//! A run that stops when its budget is spent, and a second that goes on with what the first had learned:
//! \include Optimize/examples/BFGS_RFO.C
export module qchem.Optimize.BFGS_RFO;
import std.compat;
export import qchem.Optimize.TrustStepper;

export namespace qchem::Optimize
{

//! \brief BFGS with rational-function steps: see \ref OptimizeBFGSRFO_usage "qchem.Optimize.BFGS_RFO".
class BFGS_RFO : public TrustStepper, public virtual CurvatureCarrier
{
public:
    struct Options
    {
        TrustOptions trust;
        double       initialCurvature = 0.5;   //!< the first \f$H\f$ is this times the unit matrix, when nobody offers a better one
    };
    //! Throws unless the radii are in order (\c TrustRegion) and the curvature is positive.
    explicit BFGS_RFO(const Options& options);
    BFGS_RFO();   //!< the default options
    std::string      Name() const override {return "BFGS-RFO";}
    CarriedCurvature Carried() const override;
    void             Seed(CarriedCurvature c) override {itsSeed=std::move(c);}
    bool             Seeded() const override {return itsSeeded;}
protected:
    void Begin(const Cost&, const rvec_t& q) override;
    Step Move (const rvec_t& q, const rvec_t& g, double radius) override;
    void Learn(const rvec_t& s, const rvec_t& y, double sy) override;
    void Keep   () override {itsKeptH=itsH;}
    void Restore() override {itsH=itsKeptH;}
private:
    double                          itsInitialCurvature;
    rmat_t                          itsH;
    rmat_t                          itsKeptH;    // that of the last accepted point
    std::optional<CarriedCurvature> itsSeed;     // handed in, and not yet taken by a Begin
    bool                            itsSeeded = false;
};

} // namespace qchem::Optimize
