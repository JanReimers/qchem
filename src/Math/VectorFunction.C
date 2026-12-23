// File: VectorFunction.C  Mixin interface for real-space vector (basis) functions.
//! \file Math/VectorFunction.C
//! \brief Mixin interface for real-space vector (basis) functions.
//! \ingroup qcMath
//
// When evaluated at a point r it returns a vector of values
// [phi_i(r)].  
module;
export module qchem.VectorFunction;
export import qchem.Types;

namespace qchem {

export template <class T> class VectorFunction
{
public:
    virtual ~VectorFunction()  {};

    virtual size_t       GetVectorSize()             const=0;
    virtual vec_t<T>     operator() (const rvec3_t&) const=0;
    virtual vec3vec_t<T> Gradient   (const rvec3_t&) const=0;

    //! \brief Batch evaluation: \f$[\phi_i(r_q)]\f$ at every point at once, as an
    //! (\a rs.size() \f$\times\f$ \c GetVectorSize()) table -- the MATRIX mirror of
    //! \c ScalarFunction::operator()(const rvec3vec_t&), which returns a vector because its pointwise
    //! form returns a scalar where this one returns a vector.  The default just loops the pointwise
    //! \c op(); an overrider that can beat \f$O(N_\text{pts})\f$ pointwise cost does so here.
    //! THE CASE THAT MOTIVATED IT: a periodic (Bloch) basis sums over lattice images per point, so a
    //! TRANSFORMED view of one (the spherical lattice view) applies its cart->sphere transform once per
    //! IMAGE where the transform is linear and once per POINT would do -- unfixable pointwise, because
    //! the caller holds an abstract basis and cannot know a transform is inside it (doc/OpenWork.md
    //! Step 3).  It is also the seam the \f$\Phi\f$-SPARSITY increment extends.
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
    //! \brief Batch GRADIENT: \f$[\partial_a\phi_i(r_q)]\f$ at every point at once, one (\a rs.size() \f$\times\f$ \c GetVectorSize()) table per
    //! Cartesian direction a -- the derivative beside the batch \c op() above, for the same reason (lane S 2026-12-01, the GGA \f$\nabla\Phi\f$
    //! tables: pointwise, a periodic basis paid its image sum, a spherical view its transform, and the reach screen nothing, once per IMAGE per
    //! point -- 442 s per k-block on LiCoO₂'s 255k-point Becke mesh, ~19x its \f$\Phi\f$ build).  The default loops the pointwise
    //! \c Gradient; an overrider that can beat it does so here.  Named apart from \c Gradient so an overrider of the pointwise form does not
    //! hide it.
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