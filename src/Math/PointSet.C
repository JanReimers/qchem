// File: Math/PointSet.C  A set of points that can evaluate a Fourier series on itself.
//
// WHY (doc/OpenWork.md §4, the rho-tilde sampler; user rulings 2026-11-04): a density held as Fourier coefficients is sampled on a quadrature
// mesh every Kerker/Pulay iteration.  HOW is a property of the POINTS, not of the field and not of its client, so the point set MAKES the
// sampler, and no caller asks what kind of mesh it holds.  The module was qchem.PointSampling, and the overload of ScalarFunction's op() was
// SampleOn, until 2026-12-27.
// The samplers themselves are in Imp/PointSet.C: a mesh face needs none of the FFT machinery, and every importer of qchem.Mesh imports this
// module (D-BUILD-BLAST, lane B 2026-11-18: FFT's blast 514 -> 5 TUs).
// SamplingTarget is OWNED BY THE CONSUMER, never by the point set (controller ruling 2026-11-30): it is run state, and a mesh is a geometry
// value that two Hamiltonians may share.  Until then every copy of a mesh shared one, so two Hamiltonians on one mesh wrote into each other
// through it.  An over-target is reported, never acted on inside the SCF (user ruling 2026-11-04).  The run's policy half of the slot is
// qchem::SamplingSlot (qchem.Mesh.Recipe).

//! \brief qchem.PointSet: a set of points that knows the best way to evaluate a Fourier series on itself.
//! \ingroup qcMath
//!
//! \par The problem
//! A plane-wave or a mixed density is stored as Fourier coefficients, and the exchange-correlation energy needs its values at the points of a mesh, in every
//! iteration:
//! \f[ f(\mathbf{r}_p)=\mathrm{Re}\sum_{\mathbf{m}}c_{\mathbf{m}}\,e^{i\mathbf{G}_{\mathbf{m}}\cdot\mathbf{r}_p}\qquad\text{for all points }p. \f]
//! The direct sum is slow.  The fast way depends on how the points lie, and on nothing else:
//!
//! | the points | the fast way | error |
//! |---|---|---|
//! | the regular grid of the unit cell | an inverse \ref FFT_usage "FFT" | none |
//! | anything else, for example grids around the atoms | a \ref NUFFT_usage "non-uniform FFT" | as small as you ask |
//!
//! \par The solution
//! So the *points* choose.  A mesh is a \c PointSet, and a \c PointSet makes the right \c FourierSampler for its own points.  The caller does not need to
//! ask what kind of mesh it has, and with a new kind of mesh no caller changes.
//!
//! \par The types
//! - `PointSet`: the points, and \c MakeFourierSampler.  A mesh derives from it.
//! - \c FourierBox and \c FourierTerms describe the series: its three reciprocal vectors and range of \f$\mathbf{m}\f$, and its coefficients.
//! - \c FourierSampler does the work: \c Load the coefficients once, then ask for the value at each point.
//! - \c FourierSamplingStrategy, with its one implementation `MidpointRasterSampling`: how the builder of a mesh tells it "your points are the regular grid".
//! - \c SamplingTarget and `SizedPoints`: for a caller that wants to choose the error itself.
//!
//! \par Why this is not part of qchem.FFT
//! Every mesh is a \c PointSet, so several hundred files depend on this module.  Those files do not call an FFT; if the two were one module, a
//! change to the FFT would recompile them all.
//!
//! \anchor PointSet_usage
//! \par Usage
//! \include Math/examples/PointSet.C
export module qchem.PointSet;
import std.compat;
import qchem.Types;   // rvec3_t, rvec3vec_t, ivec3_t, dcmplx

export namespace qchem
{

//! The coefficients of a Fourier series, as pairs \f$(\mathbf{m},c_{\mathbf{m}})\f$.
using FourierTerms = std::vector<std::pair<ivec3_t,dcmplx>>;

//! The vectors a series is written in, \f$\mathbf{G}_{\mathbf{m}}=m_1\mathbf{b}_1+m_2\mathbf{b}_2+m_3\mathbf{b}_3\f$, and the range of its \f$\mathbf{m}\f$.
struct FourierBox
{
    rvec3_t b1, b2, b3;   //!< the reciprocal lattice vectors, Cartesian, in 1/bohr
    ivec3_t lo, hi;       //!< every \f$\mathbf{m}\f$ of the series has \f$lo\le m\le hi\f$ along each axis
};

//! \brief Evaluates the real part of a Fourier series on one fixed set of points.
class FourierSampler
{
public:
    virtual ~FourierSampler() = default;
    virtual void   Load   (const FourierTerms&) =0;   //!< Takes a set of coefficients and does the work that all points share.
    virtual double ValueAt(size_t p) const      =0;   //!< \f$\mathrm{Re}\,f(\mathbf{r}_p)\f$ for the coefficients last loaded.  Only reads: threads may share the loop over \a p.
    virtual std::string Method() const          =0;   //!< What it does, in words, for the run report.
};

//! \brief The error a caller allows in the sampled values, and what it got.
//!
//! The caller owns one of these and passes it along with the points (see \c SizedPoints).  When \c tau is set, the sampler uses the narrowest bump
//! that keeps the error below it: the smallest \f$w\f$ with
//! \f[ \eta\,B(w)\sum_{\mathbf{m}}|c_{\mathbf{m}}|\le\tau, \f]
//! where \f$B\f$ is the rigorous bound \c NUFFT::Type2::Bound and \f$\eta\f$ is how far real errors stay below that bound.  After each \c Load it compares about 200
//! points with the direct sum and records the result here.  It reports an error that is too large, and does not correct it.
struct SamplingTarget
{
    double      eta     = 1.0;     //!< \f$\eta\f$, a measured ratio; 1 trusts the bound alone
    double      tau     = 0.0;     //!< \f$\tau\f$, the largest error allowed; 0 means not set, and then the relative error is \c kNUFFTTolerance
    double      tauTarget = 0.0;   //!< what the measured error is compared with, when that is not \c tau itself: a caller may ask for more than it needs
    std::string tauFrom;           //!< where \c tau came from, for the report
    size_t      loads   = 0;       //!< how many times a sampler has used this target
    int         wMin    = 99, wMax = 0;   //!< the narrowest and the widest bump used
    double      worstDeliveredOverTau = 0.0;   //!< the largest measured error, divided by the target
    double      windowWorst = 0.0;             //!< the same, since the last \c TakeWindow
    double TakeWindow() {const double w=windowWorst; windowWorst=0.0; return w;}   //!< Returns \c windowWorst and sets it to zero.
};

//! \brief A set of points that knows the best way to evaluate a Fourier series on itself.
class PointSet
{
public:
    virtual ~PointSet() = default;
    virtual const rvec3vec_t& Points() const =0;   //!< the points, Cartesian, in bohr
    virtual SamplingTarget* FourierTarget() const {return nullptr;}   //!< the caller's error target, or null when there is none (see \c SizedPoints)
    //! A sampler for these points, with the error of \c FourierTarget().
    std::unique_ptr<FourierSampler> MakeFourierSampler(const FourierBox& b) const {return MakeFourierSampler(b, FourierTarget());}
    //! A sampler for these points, with the error of \a target; null means \c kNUFFTTolerance.  This default is a non-uniform FFT, which is right for any points.
    //! A set that knows a better way overrides it.
    virtual std::unique_ptr<FourierSampler> MakeFourierSampler(const FourierBox&, SamplingTarget* target) const;
};

//! \brief The same points, together with one caller's error target.
//!
//! Several callers may share a mesh, each with a target of its own.  So the target is not stored in the mesh: a caller wraps the mesh in one of these for a
//! single evaluation.
class SizedPoints : public PointSet
{
public:
    //! Refers to \a points, which must outlive this object.  \a target may be null.
    SizedPoints(const PointSet& points, SamplingTarget* target) : itsPoints(points), itsTarget(target) {}
    const rvec3vec_t& Points() const override {return itsPoints.Points();}
    SamplingTarget* FourierTarget() const override {return itsTarget;}
    using PointSet::MakeFourierSampler;
    std::unique_ptr<FourierSampler> MakeFourierSampler(const FourierBox& b, SamplingTarget* target) const override
        {return itsPoints.MakeFourierSampler(b, target);}
private:
    const PointSet& itsPoints;
    SamplingTarget* itsTarget;
};

//! The relative error of a non-uniform FFT for which nobody set a target: close to the limit of double precision.
inline constexpr double kNUFFTTolerance=1e-13;

//! A non-uniform FFT sampler for bare \a points, with relative error \a tol.
std::unique_ptr<FourierSampler> MakeNUFFTSampler(const rvec3vec_t& points, const FourierBox&, double tol);

// HELD by a mesh rather than subclassed: a qcMesh::Mesh is a value type, returned and copied by value, and a subclass would slice.
//! \brief A better way than the non-uniform FFT, for points with a known arrangement.  The builder of a mesh installs it in the mesh.
class FourierSamplingStrategy
{
public:
    virtual ~FourierSamplingStrategy() = default;
    virtual std::unique_ptr<FourierSampler> Make(const rvec3vec_t& points, const FourierBox&) const =0;
};

//! \brief The strategy for a regular grid whose points are the *midpoints* of the \f$n_1\times n_2\times n_3\f$ boxes of a cell: one inverse FFT, without error.
//!
//! The points are \f$\mathbf{r}=\sum_a\frac{i_a+1/2}{n_a}\mathbf{a}_a\f$, the last index running fastest.  The result is exact for any \f$n\f$, also when the series has more terms
//! than the grid has points: at these points two terms whose \f$m\f$ differ by \f$n\f$ are equal up to a sign, so they can be added before the transform.
class MidpointRasterSampling : public FourierSamplingStrategy
{
public:
    //! \a n the divisions, \a a1 to \a a3 the vectors of the cell.
    MidpointRasterSampling(const ivec3_t& n, const rvec3_t& a1, const rvec3_t& a2, const rvec3_t& a3) : itsN(n), itsA{a1,a2,a3} {}
    //! Throws \c std::logic_error when the series belongs to another cell, or when \a points are not \f$n_1n_2n_3\f$ in number.
    std::unique_ptr<FourierSampler> Make(const rvec3vec_t& points, const FourierBox&) const override;
    ivec3_t  Divisions() const {return itsN;}
private:
    ivec3_t itsN;
    rvec3_t itsA[3];
};

} //namespace
