// File: Math/matrix2d.C  A 2 x 2 matrix.
module;
#include <cassert>

//! \brief qchem.Matrix2D: a 2 x 2 matrix, with the usual arithmetic.
//! \ingroup qcMath
//!
//! The two-dimensional partner of \ref Matrix3D_usage "Matrix3D", with the same conventions: elements \c M(i,j) count from 0, a new matrix is the *identity*
//! and not zero, and \c * multiplies matrices, vectors and numbers.  The short names \c rmat2_t and \c rvec2_t are defined here, not in \c qchem.Types.
//!
//! \anchor Matrix2D_usage
//! \par Usage
//! \include Math/examples/Matrix2D.C
export module qchem.Matrix2D;
import std.compat;
export import qchem.Vector2D;

export namespace qchem {
//! \brief The elements \f$M_{00},M_{01},M_{10},M_{11}\f$, given to the constructor row by row.  A new one is the identity.
template <class T> class Matrix2D
{
public:
   Matrix2D() : Matrix2D(T(1),T(0),T(0),T(1)) {}
   Matrix2D(const T& m00,const T& m01,const T& m10,const T& m11) : itsM{{m00,m01},{m10,m11}} {}

   Vector2D<T> GetRow(size_t i) const {return Vector2D<T>((*this)(i,0),(*this)(i,1));}   //!< row \a i, 0 or 1
   Vector2D<T> GetCol(size_t j) const {return Vector2D<T>((*this)(0,j),(*this)(1,j));}   //!< column \a j, 0 or 1

   //! \f$M_{ij}\f$, with \a i and \a j counted from 0.
   const T& operator()(size_t i, size_t j) const {assert(i<2 && j<2); return itsM[i][j];}   // an internal index, inside hot loops: an assert, not a throw
         T& operator()(size_t i, size_t j)       {assert(i<2 && j<2); return itsM[i][j];}

   friend bool operator==(const Matrix2D&, const Matrix2D&) = default;   //!< exact comparison of the four elements
private:
   T itsM[2][2];
};

//! \f$M^T\f$; \c ~M is the same.
template <class T> inline Matrix2D<T> Transpose(const Matrix2D<T>& m) {return Matrix2D<T>(m(0,0),m(1,0),m(0,1),m(1,1));}
template <class T> inline Matrix2D<T> operator~(const Matrix2D<T>& m) {return Transpose(m);}

//
//  Algebra
//
template <class T1, class T2> inline
auto operator+(const Matrix2D<T1>& a,const Matrix2D<T2>& b) {return Matrix2D(a(0,0)+b(0,0),a(0,1)+b(0,1),a(1,0)+b(1,0),a(1,1)+b(1,1));}
template <class T1, class T2> inline
auto operator-(const Matrix2D<T1>& a,const Matrix2D<T2>& b) {return Matrix2D(a(0,0)-b(0,0),a(0,1)-b(0,1),a(1,0)-b(1,0),a(1,1)-b(1,1));}
template <class T1, class T2> inline
Matrix2D<T1>& operator+=(Matrix2D<T1>& a,const Matrix2D<T2>& b) {a(0,0)+=b(0,0);a(0,1)+=b(0,1);a(1,0)+=b(1,0);a(1,1)+=b(1,1);return a;}
template <class T1, class T2> inline
Matrix2D<T1>& operator-=(Matrix2D<T1>& a,const Matrix2D<T2>& b) {a(0,0)-=b(0,0);a(0,1)-=b(0,1);a(1,0)-=b(1,0);a(1,1)-=b(1,1);return a;}

template <class T> inline Matrix2D<T> operator*(const Matrix2D<T>& m,const T& c) {return Matrix2D<T>(m(0,0)*c,m(0,1)*c,m(1,0)*c,m(1,1)*c);}
template <class T> inline Matrix2D<T> operator*(const T& c,const Matrix2D<T>& m) {return m*c;}
template <class T> inline Matrix2D<T> operator/(const Matrix2D<T>& m,const T& c) {return Matrix2D<T>(m(0,0)/c,m(0,1)/c,m(1,0)/c,m(1,1)/c);}
template <class T> inline Matrix2D<T> operator-(const Matrix2D<T>& m) {return Matrix2D<T>(-m(0,0),-m(0,1),-m(1,0),-m(1,1));}

//
//  Matrix algebra
//
template <class T1, class T2> inline
auto operator*(const Matrix2D<T1>& a, const Matrix2D<T2>& b)
{
   return Matrix2D
   (
      a(0,0)*b(0,0) + a(0,1)*b(1,0),  a(0,0)*b(0,1) + a(0,1)*b(1,1),
      a(1,0)*b(0,0) + a(1,1)*b(1,0),  a(1,0)*b(0,1) + a(1,1)*b(1,1)
   );
}

template <class T1, class T2> inline
auto operator*(const Matrix2D<T2>& m, const Vector2D<T1>& v) {return Vector2D(m(0,0)*v.x + m(0,1)*v.y, m(1,0)*v.x + m(1,1)*v.y);}
template <class T1, class T2> inline
auto operator*(const Vector2D<T1>& v, const Matrix2D<T2>& m) {return Vector2D(m(0,0)*v.x + m(1,0)*v.y, m(0,1)*v.x + m(1,1)*v.y);}

//! The outer product \f$M_{ij}=a_ib_j\f$.
template <class T> inline Matrix2D<T> Outer(const Vector2D<T>& a, const Vector2D<T>& b)
{ return Matrix2D<T>(a.x*b.x, a.x*b.y, a.y*b.x, a.y*b.y); }

//! \f$\det M\f$.
template <class T> inline T Determinant(const Matrix2D<T>& m) {return m(0,0)*m(1,1) - m(0,1)*m(1,0);}

//! \f$M^{-1}\f$.  There is no check for a zero determinant.
template <class T> inline Matrix2D<T> Invert(const Matrix2D<T>& m)
{
   T d=(T)(1.0/Determinant(m));
   return Matrix2D<T>(m(1,1)*d, -m(0,1)*d, -m(1,0)*d, m(0,0)*d);
}

template <class T> std::ostream& operator<<(std::ostream& os,const Matrix2D<T>& a)
{
   std::streamsize prec=os.precision(), wid=os.width();
   os << std::setw(0);
   os << "[ " << std::setw(wid) << std::setprecision(prec) << a(0,0) << " " << std::setw(wid) << std::setprecision(prec) << a(0,1) << " ]" << std::endl;
   os << "[ " << std::setw(wid) << std::setprecision(prec) << a(1,0) << " " << std::setw(wid) << std::setprecision(prec) << a(1,1) << " ]" << std::endl;
   return os;
}

} // namespace qchem

// The 2D aliases live with the type, not in qchem.Types: their one client (the LAPW basis) imports this module, so an edit here rebuilds
// it alone instead of every importer of Types (module review of qcMath, M1).
export
{
template <typename T> using vec2_t = qchem::Vector2D<T>;    //!< two numbers
template <typename T> using mat2_t = qchem::Matrix2D<T>;   //!< a 2 x 2 matrix
using rvec2_t=vec2_t<double>;     //!< two real numbers, e.g. the matching coefficients of an augmented plane wave
using rmat2_t=mat2_t<double>;    //!< a real 2 x 2 matrix
}
