// File: Math/matrix2d.C  A 2 x 2 matrix.
module;
#include <cassert>

//! \brief qchem.Matrix2D: a 2 x 2 matrix, with the usual arithmetic.
//! \ingroup qcMath
//!
//! The two-dimensional partner of \ref Matrix3D_usage "Matrix3D", with the same conventions: element \c M(i,j) counts from 1, a new matrix is the *identity*
//! and not zero, and \c * multiplies matrices, vectors and numbers.  The short names \c rmat2d_t and \c rvec2d_t are defined here, not in \c qchem.Types.
//!
//! \anchor Matrix2D_usage
//! \par Usage
//! \include Math/examples/Matrix2D.C
export module qchem.Matrix2D;
import std.compat;
export import qchem.Vector2D;

export namespace qchem {
//! \brief The elements \f$M_{11},M_{12},M_{21},M_{22}\f$, given to the constructor row by row.  A new one is the identity.
template <class T> class Matrix2D
{
public:
   T M11,M12;
   T M21,M22;

   Matrix2D() : M11(1),M12(0),M21(0),M22(1) {}
   Matrix2D(const T& m11,const T& m12,const T& m21,const T& m22) : M11(m11),M12(m12),M21(m21),M22(m22) {}
   Matrix2D(const Matrix2D<T>& m) : M11(m.M11),M12(m.M12),M21(m.M21),M22(m.M22) {}

   Matrix2D& operator =(const Matrix2D<T>& m) {M11=m.M11;M12=m.M12;M21=m.M21;M22=m.M22;return *this;}

   Vector2D<T> GetRow(size_t r) const {return Vector2D<T>((*this)(r,1),(*this)(r,2));}   //!< row \a r, 1 or 2
   Vector2D<T> GetCol(size_t c) const {return Vector2D<T>((*this)(1,c),(*this)(2,c));}   //!< column \a c, 1 or 2

   // Through a table of pointers-to-member, not by stepping from &M11: the members are separate objects, so pointer arithmetic between
   // them is undefined (qcMath review M11); the table costs one load, as the offset did.
   //! \f$M_{ij}\f$, with \a i and \a j counted from 1.
   const T& operator()(size_t i, size_t j) const {return this->*At(i,j);}
         T& operator()(size_t i, size_t j)       {return this->*At(i,j);}
private:
   static constexpr T Matrix2D::* kElement[4]={&Matrix2D::M11, &Matrix2D::M12, &Matrix2D::M21, &Matrix2D::M22};
   static constexpr T Matrix2D::* At(size_t i, size_t j)
   {
       assert(1<=i && i<=2 && 1<=j && j<=2);   // an internal index, inside hot loops: an assert, not a throw
       return kElement[2*(i-1)+j-1];
   }
};


template <class T> inline bool operator==(const Matrix2D<T>& a,const Matrix2D<T>& b)
{ return a.M11==b.M11 && a.M12==b.M12 && a.M21==b.M21 && a.M22==b.M22; }
template <class T> inline bool operator!=(const Matrix2D<T>& a,const Matrix2D<T>& b) {return !(a==b);}

//! \f$M^T\f$; \c ~M is the same.
template <class T> inline Matrix2D<T> Transpose(const Matrix2D<T>& m) {return Matrix2D<T>(m.M11,m.M21,m.M12,m.M22);}
template <class T> inline Matrix2D<T> operator~(const Matrix2D<T>& m) {return Transpose(m);}

//
//  Algebra
//
template <class T1, class T2> inline
auto operator+(const Matrix2D<T1>& a,const Matrix2D<T2>& b) {return Matrix2D(a.M11+b.M11,a.M12+b.M12,a.M21+b.M21,a.M22+b.M22);}
template <class T1, class T2> inline
auto operator-(const Matrix2D<T1>& a,const Matrix2D<T2>& b) {return Matrix2D(a.M11-b.M11,a.M12-b.M12,a.M21-b.M21,a.M22-b.M22);}
template <class T1, class T2> inline
Matrix2D<T1>& operator+=(Matrix2D<T1>& a,const Matrix2D<T2>& b) {a.M11+=b.M11;a.M12+=b.M12;a.M21+=b.M21;a.M22+=b.M22;return a;}
template <class T1, class T2> inline
Matrix2D<T1>& operator-=(Matrix2D<T1>& a,const Matrix2D<T2>& b) {a.M11-=b.M11;a.M12-=b.M12;a.M21-=b.M21;a.M22-=b.M22;return a;}

template <class T> inline Matrix2D<T> operator*(const Matrix2D<T>& m,const T& c) {return Matrix2D<T>(m.M11*c,m.M12*c,m.M21*c,m.M22*c);}
template <class T> inline Matrix2D<T> operator*(const T& c,const Matrix2D<T>& m) {return m*c;}
template <class T> inline Matrix2D<T> operator/(const Matrix2D<T>& m,const T& c) {return Matrix2D<T>(m.M11/c,m.M12/c,m.M21/c,m.M22/c);}
template <class T> inline Matrix2D<T> operator-(const Matrix2D<T>& m) {return Matrix2D<T>(-m.M11,-m.M12,-m.M21,-m.M22);}

//
//  Matrix algebra
//
template <class T1, class T2> inline
auto operator*(const Matrix2D<T1>& a, const Matrix2D<T2>& b)
{
   return Matrix2D
   (
      a.M11*b.M11 + a.M12*b.M21,  a.M11*b.M12 + a.M12*b.M22,
      a.M21*b.M11 + a.M22*b.M21,  a.M21*b.M12 + a.M22*b.M22
   );
}

template <class T1, class T2> inline
auto operator*(const Matrix2D<T2>& m, const Vector2D<T1>& v) {return Vector2D(m.M11*v.x + m.M12*v.y, m.M21*v.x + m.M22*v.y);}
template <class T1, class T2> inline
auto operator*(const Vector2D<T1>& v, const Matrix2D<T2>& m) {return Vector2D(m.M11*v.x + m.M21*v.y, m.M12*v.x + m.M22*v.y);}

//! The outer product \f$M_{ij}=a_ib_j\f$.
template <class T> inline Matrix2D<T> Outer(const Vector2D<T>& a, const Vector2D<T>& b)
{ return Matrix2D<T>(a.x*b.x, a.x*b.y, a.y*b.x, a.y*b.y); }

//! \f$\det M\f$.
template <class T> inline T Determinant(const Matrix2D<T>& m) {return m.M11*m.M22 - m.M12*m.M21;}

//! \f$M^{-1}\f$.  There is no check for a zero determinant.
template <class T> inline Matrix2D<T> Invert(const Matrix2D<T>& m)
{
   T d=(T)(1.0/Determinant(m));
   return Matrix2D<T>(m.M22*d, -m.M12*d, -m.M21*d, m.M11*d);
}

template <class T> std::ostream& operator<<(std::ostream& os,const Matrix2D<T>& a)
{
   std::streamsize prec=os.precision(), wid=os.width();
   os << std::setw(0);
   os << "[ " << std::setw(wid) << std::setprecision(prec) << a.M11 << " " << std::setw(wid) << std::setprecision(prec) << a.M12 << " ]" << std::endl;
   os << "[ " << std::setw(wid) << std::setprecision(prec) << a.M21 << " " << std::setw(wid) << std::setprecision(prec) << a.M22 << " ]" << std::endl;
   return os;
}

} // namespace qchem

// The 2D aliases live with the type, not in qchem.Types: their one client (the LAPW basis) imports this module, so an edit here rebuilds
// it alone instead of every importer of Types (module review of qcMath, M1).
export
{
template <typename T> using vec2_t = qchem::Vector2D<T>;    //!< two numbers
template <typename T> using mat2d_t = qchem::Matrix2D<T>;   //!< a 2 x 2 matrix
using rvec2d_t=vec2_t<double>;     //!< two real numbers, e.g. the matching coefficients of an augmented plane wave
using rmat2d_t=mat2d_t<double>;    //!< a real 2 x 2 matrix
}
