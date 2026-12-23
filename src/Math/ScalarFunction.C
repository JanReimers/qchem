// File: ScalarFunction.C  Mixin interface for real-space scalar functions.
//! \file Math/ScalarFunction.C
//! \brief Mixin interface for real-space scalar functions.
//! \ingroup qcMath
module;
export module qchem.ScalarFunction;
export import qchem.Types;
import qchem.PointSampling;   // PointSampling (SampleOn's argument)

export namespace qchem
{
template <class T> class ScalarFunction
{
public:
    virtual ~ScalarFunction()  {};

    virtual T         operator()(const rvec3_t&) const=0;

    //! \brief Batch evaluation: \f$f(r)\f$ at every point at once.  The default just loops the pointwise
    //! \c op(); an overrider that can beat \f$O(N_\text{pts})\f$ pointwise cost (e.g. an FFT-backed field:
    //! inverse-transform once, then apply the functional) does so here.  The fitter samples a field on its
    //! own quadrature mesh via \c f(mesh.Points()) -- so the points are always that mesh, by construction.
    virtual vec_t<T> operator()(const rvec3vec_t& rs) const
    {
        vec_t<T> v(rs.size());
        for (size_t q=0;q<rs.size();q++) v[q]=(*this)(rs[q]);
        return v;
    }
    //! \brief Sample me on a POINT SET -- the double dispatch that lets the point set choose HOW (qchem.PointSampling).
    //! The default evaluates me at its \c Points(), bit-identical to \c f(points); a field held as a Fourier series
    //! overrides it to ask the point set for its sampler (a NUFFT on any set, an exact inverse FFT on the uniform
    //! raster), so neither side ever asks what kind the other is.
    virtual vec_t<T> SampleOn(const PointSampling& ps) const {return (*this)(ps.Points());}
};

//! \brief THE GRADIENT FACE: a field that can differentiate itself (V-SCALARFUNCTION-GRADIENT, user ruling 2026-12-09: "H1: densities all
//! differentiate", name "DifferentiableFunction<T>").  \c ScalarFunction is the VALUE face every field answers; a consumer that needs
//! \f$\nabla f\f$ DEMANDS this type (an argument or a constructor), so a field without a gradient is a compile error, never a run-time throw.
//! Every charge density is one (\c ρ), as is every orbital (\c TOrbital) and a Gaussian radial function (\c GaussianRF).
template <class T> class DifferentiableFunction
    : public virtual ScalarFunction<T>
{
public:
    virtual vec3_t<T> Gradient(const rvec3_t&) const=0;
};

//! \brief A field sampled for a CONSUMER that owns a sampling slot (\c SamplingTarget): everything forwards to \a f, and a sampling on a
//! point set goes through the consumer's slot (\c SizedPoints).  How the XC sampler hands its slot down a projection it does not drive
//! itself (the fitter's \c Project -> the fit basis's \c Overlap -> \c SampleOn) without the slot riding on the shared mesh.
template <class T> class SizedField : public ScalarFunction<T>
{
public:
    //! \a f must outlive the decorator; \a target may be null.
    SizedField(const ScalarFunction<T>& f, SamplingTarget* target) : itsF(f), itsTarget(target) {}
    T         operator()(const rvec3_t& r)    const override {return itsF(r);}
    vec_t<T>  operator()(const rvec3vec_t& r) const override {return itsF(r);}
    vec_t<T>  SampleOn(const PointSampling& ps) const override {return itsF.SampleOn(SizedPoints(ps, itsTarget));}
private:
    const ScalarFunction<T>& itsF;
    SamplingTarget*          itsTarget;
};
}
