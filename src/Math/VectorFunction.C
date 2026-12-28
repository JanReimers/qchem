// File: VectorFunction.C  The face of a set of functions of position.
//
// The batch forms exist because a pointwise loop cannot share work.  A periodic (Bloch) basis sums over lattice images per point, so a
// TRANSFORMED view of one (the spherical lattice view) applied its cart->sphere transform once per IMAGE where once per POINT would do, and the caller
// holds an abstract basis and cannot know a transform is inside it.  Gradients: lane S 2026-12-01, the GGA tables, 442 s per k-block on
// LiCoO₂'s 255k-point Becke mesh when taken pointwise, ~19x its Φ build.

//! \brief qchem.VectorFunction: the abstract face of a vector function of position, \f$\mathbf{f}:\mathbb{R}^3\to\mathbb{R}^n\f$ or \f$\mathbb{C}^n\f$.
//! \ingroup qcMath
//!
//! In practice the \f$n\f$ components are the functions of a basis set, \f$\phi_1(\mathbf{r})\dots\phi_n(\mathbf{r})\f$, or a set of orbitals.  They are evaluated together because they share
//! most of the work.
//!
//! | call | returns |
//! |---|---|
//! | \c f(r) | the vector \f$\phi_i(\mathbf{r})\f$ |
//! | \c f.Gradient(r) | the vector \f$\nabla\phi_i(\mathbf{r})\f$ |
//! | \c f(points) | the matrix \f$\Phi_{pi}=\phi_i(\mathbf{r}_p)\f$: a row for each point, a column for each function |
//! | \c f.Gradients(points) | three such matrices, \f$\partial_x\phi_i\f$, \f$\partial_y\phi_i\f$ and \f$\partial_z\phi_i\f$ |
//!
//! With \f$\Phi\f$ in hand, an integral over a mesh is a matrix product, \f$S=\Phi^\dagger W\Phi\f$: \f$S_{ij}=\sum_p(\Phi^\dagger)_{ip}\,w_p\,\Phi_{pj}\f$.
//!
//! \anchor VectorFunction_usage
//! \par Usage
//! \include Math/examples/VectorFunction.C
export module qchem.VectorFunction;
export import qchem.Types;

namespace qchem {

//! \brief A set of \f$n\f$ functions of position, with values of type \a T: \c double or \c dcmplx.
export template <class T> class VectorFunction
{
public:
    virtual ~VectorFunction()  {};

    virtual size_t       GetVectorSize()             const=0;   //!< \f$n\f$
    virtual vec_t<T>     operator() (const rvec3_t&) const=0;   //!< \f$\phi_i(\mathbf{r})\f$ for every \f$i\f$
    virtual vec3vec_t<T> Gradient   (const rvec3_t&) const=0;   //!< \f$\nabla\phi_i(\mathbf{r})\f$ for every \f$i\f$

    //! \f$\Phi_{pi}=\phi_i(\mathbf{r}_p)\f$ for every position in \a rs.  The default goes point by point; a basis set that can share work between points
    //! overrides it.
    virtual mat_t<T> operator()(const rvec3vec_t& rs) const
    {
        mat_t<T> P(rs.size(), GetVectorSize());
        for (size_t q=0;q<rs.size();q++)
        {
            const vec_t<T> v=(*this)(rs[q]);
            for (size_t i=0;i<v.size();i++) P(q,i)=v[i];
        }
        return P;
    }
    //! \f$\partial_a\phi_i(\mathbf{r}_p)\f$, one matrix for each direction \f$a=x,y,z\f$.  The default goes point by point, and throws \c std::logic_error if \c Gradient does not return
    //! \f$n\f$ values.
    virtual std::array<mat_t<T>,3> Gradients(const rvec3vec_t& rs) const
    {
        const size_t n=GetVectorSize();
        std::array<mat_t<T>,3> G{mat_t<T>(rs.size(),n), mat_t<T>(rs.size(),n), mat_t<T>(rs.size(),n)};
        for (size_t q=0;q<rs.size();q++)
        {
            const vec3vec_t<T> g=Gradient(rs[q]);
            if (g.size()!=n) throw std::logic_error("VectorFunction::Gradients: a point's gradient is not one 3-vector per function");
            for (size_t i=0;i<n;i++) {G[0](q,i)=g[i].x; G[1](q,i)=g[i].y; G[2](q,i)=g[i].z;}
        }
        return G;
    }
};

} // namespace qchem
