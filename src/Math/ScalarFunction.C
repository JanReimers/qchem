// File: ScalarFunction.C  The faces of a scalar function of position, with and without a gradient.
//
// The gradient face is V-SCALARFUNCTION-GRADIENT (user ruling 2026-12-09): a consumer DEMANDS the type, so a field without a gradient is a
// compile error, never a run-time throw.  No bulk Gradient(points): its one mesh loop is DeltaGradientProjector::ProjectField, and the one field that
// would gain, a Fourier mixed density, is refused by a GGA (policy GGARoute).  Add the pair of overloads when that refusal goes.

//! \brief qchem.ScalarFunction: abstract faces for a scalar function of position, \f$f:\mathbb{R}^3\to\mathbb{R}\f$ or \f$\mathbb{C}\f$.
//! \ingroup qcMath
//!
//! - `ScalarFunction<T>`: a function \f$f(\mathbf{r})\f$ that can be evaluated;
//! - `DifferentiableFunction<T>`: one that also has a gradient \f$\nabla f(\mathbf{r})\f$;
//! - `SizedField<T>`: a small wrapper that adds an error target to an existing function.
//!
//! Densities, orbitals and potentials implement these faces; mesh integrators, fits and plots use them.
//!
//! \par Three ways to evaluate
//! All three are \c operator(), and differ in what you give them:
//!
//! | call | returns | |
//! |---|---|---|
//! | \c f(r) | \f$f(\mathbf{r})\f$ | one point |
//! | \c f(points) | \f$f(\mathbf{r}_p)\f$ for a list of positions | a function that can share work between points overrides it |
//! | \c f(mesh) | the same, for a \ref PointSet_usage "PointSet" | a function stored as a Fourier series overrides it: see below |
//!
//! \par Why a mesh is more than its list of points
//! The fastest way to evaluate depends on two things: what kind of function it is, and how the points lie.  The function knows the first, the mesh knows the
//! second, and neither knows both.  So the call is made in two steps, a pattern called *double dispatch*:
//!
//! 1. \c f(mesh) is a virtual function of \a f.  An ordinary function does not care how the points lie, and takes the default: `f(mesh.Points())`.
//! 2. A function that is stored as a Fourier series overrides it, and calls \c mesh.MakeFourierSampler(...), a virtual function of the *mesh*.  The regular grid of a
//!    cell answers with an inverse FFT, any other mesh with a non-uniform FFT.
//!
//! Neither one asks what the other is, so a new kind of function or a new kind of mesh needs no change elsewhere.
//!
//! \anchor ScalarFunction_usage
//! \par Usage
//! \include Math/examples/ScalarFunction.C
export module qchem.ScalarFunction;
export import qchem.Types;
import qchem.PointSet;

export namespace qchem
{

//! \brief A scalar function of position, \f$f(\mathbf{r})\f$, with values of type \a T: \c double or \c dcmplx.
//!
//! An implementation must supply the first operator.  A class that declares one of the three hides the others, so calls go through a reference to this
//! base class, or the class says `using ScalarFunction<T>::operator();`.
template <class T> class ScalarFunction
{
public:
    virtual ~ScalarFunction()  {};

    virtual T         operator()(const rvec3_t&) const=0;   //!< \f$f(\mathbf{r})\f$

    //! \f$f(\mathbf{r}_p)\f$ for every position in \a rs.  The default evaluates them one by one.
    virtual vec_t<T> operator()(const rvec3vec_t& rs) const
    {
        vec_t<T> v(rs.size());
        for (size_t q=0;q<rs.size();q++) v[q]=(*this)(rs[q]);
        return v;
    }
    //! \f$f(\mathbf{r}_p)\f$ for every point of \a ps, which may choose how a Fourier series is evaluated (\ref ScalarFunction_usage "why").  The default is `f(ps.Points())`.
    virtual vec_t<T> operator()(const PointSet& ps) const {return (*this)(ps.Points());}
};

//! \brief A scalar function that also has a gradient,
//! \f[ \nabla f=\left(\frac{\partial f}{\partial x},\frac{\partial f}{\partial y},\frac{\partial f}{\partial z}\right). \f]
//!
//! Code that needs a gradient takes this type as its argument.  A function without one is then refused by the compiler.
template <class T> class DifferentiableFunction
    : public virtual ScalarFunction<T>
{
public:
    virtual vec3_t<T> Gradient(const rvec3_t&) const=0;   //!< \f$\nabla f(\mathbf{r})\f$
};

//! \brief A function \a f together with the error its caller allows when it is evaluated on a mesh.
//!
//! It *is* a \c ScalarFunction, and it *holds* one.  That is the decorator pattern: it can be passed wherever a function is expected, it gives the values of
//! \a f, and it changes one thing on the way.
//!
//! The reason is a caller that does not evaluate \a f itself.  The XC term hands \a f to a fit, the fit hands it to its basis, and the basis finally calls
//! \c f(mesh).  The error the XC term allows (a \ref qchem::SamplingTarget "SamplingTarget") must reach that last call, but the functions in between have no argument for it,
//! and most of their callers have no such number.  So the XC term passes `SizedField(f, &target)` instead of \a f, and the wrapper adds the target to the mesh
//! at the moment of the call.
template <class T> class SizedField : public ScalarFunction<T>
{
public:
    //! Refers to \a f, which must outlive this object.  \a target may be null.
    SizedField(const ScalarFunction<T>& f, SamplingTarget* target) : itsF(f), itsTarget(target) {}
    T         operator()(const rvec3_t& r)    const override {return itsF(r);}
    vec_t<T>  operator()(const rvec3vec_t& r) const override {return itsF(r);}
    vec_t<T>  operator()(const PointSet& ps)  const override {return itsF(SizedPoints(ps, itsTarget));}   //!< \c f(ps), with the error target added
private:
    const ScalarFunction<T>& itsF;
    SamplingTarget*          itsTarget;
};
}
