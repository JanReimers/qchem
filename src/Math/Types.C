// File: Types.C  The project's names for matrices, vectors and 3-vectors.

//! \brief qchem.Types: the names of the matrix and vector types every library uses.
//! \ingroup qcMath
//!
//! Import this module when your code only names the types.  To compute with them, import \ref Blaze_usage "qchem.Blaze" instead, which re-exports
//! this one (\ref blaze_levels compares the levels).  It also re-exports the standard library and \c Vector3D and \c Matrix3D.
//!
//! \par How the names are built
//! The end says what it is; a letter in front says what it holds.  Without a letter it is a template that takes the element type.
//!
//! | any element type \c T | \c double | \c dcmplx | what it is |
//! |---|---|---|---|
//! | `vec_t<T>` | \c rvec_t | \c cvec_t | a vector (\c ivec_t holds \c int) |
//! | `mat_t<T>` | \c rmat_t | | a matrix, stored column by column |
//! | `smat_t<T>` | \c rsmat_t | | a symmetric matrix |
//! | `hmat_t<T>` | \c rhmat_t | \c chmat_t | a Hermitian matrix: see below |
//! | \c vec3_t<T> | \c rvec3_t | | three numbers x, y, z (\c ivec3_t holds \c int) |
//! | \c vec3vec_t<T> | \c rvec3vec_t | \c cvec3vec_t | a vector of those, for example a list of points |
//! | \c mat3d_t<T> | \c rmat3d_t | | a 3 x 3 matrix |
//!
//! \par hmat_t\<T\>: one name for "Hermitian", real or complex
//! An overlap or a Hamiltonian is Hermitian: \f$H_{ij}=\overline{H_{ji}}\f$.  When its elements are real, the conjugate does nothing and "Hermitian" is the
//! same as "symmetric".  Blaze has a different class for each case, and `hmat_t<T>` picks the right one:
//!
//! | \c T | `hmat_t<T>` is | an assignment to \c H(i,j) also sets |
//! |---|---|---|
//! | \c double | \c blaze::SymmetricMatrix | \f$H_{ji}=H_{ij}\f$ |
//! | \c dcmplx | \c blaze::HermitianMatrix | \f$H_{ji}=\overline{H_{ij}}\f$ (and a diagonal element must be real) |
//!
//! So a template written for `hmat_t<T>` serves a real block and a complex block alike.  (`smat_t<dcmplx>` would be the unusual thing: a complex matrix with
//! \f$H_{ij}=H_{ji}\f$ and no conjugate.)
//!
//! \par A new matrix is not zero
//! `hmat_t<T>`(n) and \c rmat_t(m,n) leave their elements unset.  Write `hmat_t<T>`(n, 0.0) and \c rmat_t(m,n, 0.0).
//!
//! \anchor Types_usage
//! \par Usage
//! \include Math/examples/Types.C
export module qchem.Types;
// std as a MODULE, RE-EXPORTED: every importer of Types sees std's operators on dcmplx (operator*, std::conj).  A plain import would leave
// them reachable but not VISIBLE to an importer (lane G import-std study, 2026-11-25).  std.compat, not std: the code uses ::size_t, ::abs.
export import std.compat;
import qchem.Blaze.Core;   // the one copy of Blaze (BlazeCore.C); the aliases below name its exported types
export import qchem.Vector3D;
export import qchem.Matrix3D;   // fixed 3x3 (brings Vector3D too)

export
{
using std::size_t;

using dcmplx=std::complex<double>;                                //!< a complex number

template <typename T> using vec3_t = qchem::Vector3D<T>;          //!< three numbers x, y, z
template <typename T> using mat3d_t = qchem::Matrix3D<T>;         //!< a 3 x 3 matrix
template <typename T> using  mat_t = blaze::DynamicMatrix<T,blaze::columnMajor>;   //!< a matrix, stored column by column
template <typename T> using smat_t = blaze::SymmetricMatrix<mat_t<T>>;             //!< a symmetric matrix, \f$S_{ij}=S_{ji}\f$
//! A Hermitian matrix, \f$H_{ij}=\overline{H_{ji}}\f$: Blaze's symmetric matrix for a real \c T, its Hermitian matrix for a complex one.
template <typename T> using hmat_t = std::conditional_t<
    std::is_floating_point_v<T>,
    blaze::SymmetricMatrix<mat_t<T>>,
    blaze::HermitianMatrix<mat_t<T>>>;
template <typename T> using  vec_t = blaze::DynamicVector<T>;     //!< a vector
template <typename T> using row_t = blaze::DynamicVector<T,blaze::rowVector>;   //!< a row vector: what \c trans(v) of a vector gives
template <typename T> using vec3vec_t = vec_t<vec3_t<T>>;         //!< a vector of 3-vectors

using  rvec_t= vec_t<double>;         //!< a real vector
using  ivec_t= vec_t<int>;            //!< a vector of integers
using  rrow_t= row_t<double>;         //!< a real row vector
using  rmat_t= mat_t<double>;         //!< a real matrix
using rsmat_t=smat_t<double>;         //!< a real symmetric matrix
using rhmat_t=hmat_t<double>;         //!< a real Hermitian matrix, which is a symmetric one: the same type as \c rsmat_t
using rvec3_t=vec3_t<double>;         //!< a point or a direction in space
using rmat3d_t=mat3d_t<double>;       //!< a real 3 x 3 matrix: a rotation, a unit cell, an inertia tensor
using rvec3vec_t=vec3vec_t<double>;   //!< a list of points
using ivec3_t = vec3_t<int>;          //!< three integers: a lattice translation, a grid's divisions

using chmat_t=hmat_t<dcmplx>;         //!< a complex Hermitian matrix
using cvec_t=vec_t<dcmplx>;           //!< a complex vector
using cvec3vec_t=vec3vec_t<dcmplx>;   //!< a vector of complex 3-vectors: gradients of complex functions

using rvec11_t=blaze::StaticVector<double,11>;           //!< one number for each multipole \f$k=0\dots10\f$ of an angular integral: enough for i orbitals
using iv_t=std::ranges::iota_view<size_t,size_t>;        //!< a range of indices to loop over: `for (auto i : iv_t(0,n))`
}
