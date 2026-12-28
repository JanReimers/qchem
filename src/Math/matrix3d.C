// File: Math/matrix3d.C  A 3 x 3 matrix, and the eigenvalues of a symmetric one.
module;
#include <cassert>

//! \brief qchem.Matrix3D: a 3 x 3 matrix with the usual arithmetic, and \c SymEigen3, the eigenvalues of a symmetric one.
//! \ingroup qcMath
//!
//! For rotations, unit cells, strains and inertia tensors.  Like \ref Vector3D_usage "Vector3D" it is a plain bundle of numbers, and most code uses it through a
//! short name of \ref Types_usage "qchem.Types", \c rmat3d_t.
//!
//! - Elements count from 1: \c M(1,3) is the last one of the first row.  (A Blaze matrix counts from 0.)
//! - A new matrix is the *identity*, not zero.
//! - \c * multiplies two matrices, a matrix and a column vector (\c M*v), a row vector and a matrix (\c v*M), or a matrix and a number.
//! - \c Transpose(M) or \c ~M, \c Determinant(M), \c Invert(M).
//!
//! \anchor Matrix3D_usage
//! \par Usage
//! \include Math/examples/Matrix3D.C
export module qchem.Matrix3D;
import std.compat;
export import qchem.Vector3D;

export namespace qchem {
//! \brief Nine elements \f$M_{11}\dots M_{33}\f$ of type \a T: see \ref Matrix3D_usage "qchem.Matrix3D".
template <class T> class Matrix3D
{
public:
   T M11,M12,M13;
   T M21,M22,M23;
   T M31,M32,M33;


  Matrix3D();   //!< the identity
  //! From its elements, row by row.
  Matrix3D(const T&,const T&,const T&,
 	   const T&,const T&,const T&,
	   const T&,const T&,const T&
	  );
  explicit Matrix3D(const T& all);   //!< every element equal to \a all
  Matrix3D(const T& diag, const T& offdiag);   //!< \a diag on the diagonal and \a offdiag elsewhere
  Matrix3D(const Matrix3D<T>& m);

  Matrix3D& operator =(const Matrix3D<T>&);
  Vector3D<T> GetRow(size_t) const;   //!< a row, 1 to 3
  Vector3D<T> GetCol(size_t) const;   //!< a column, 1 to 3

  // Through a table of pointers-to-member, not by stepping from &M11: the members are separate objects, so pointer arithmetic between
  // them is undefined (qcMath review M11); the table costs one load, as the offset did.
  //! \f$M_{ij}\f$, with \a i and \a j counted from 1.
  const T& operator()(size_t i, size_t j) const {return this->*At(i,j);}
        T& operator()(size_t i, size_t j)       {return this->*At(i,j);}
private:
  static constexpr T Matrix3D::* kElement[9]={&Matrix3D::M11, &Matrix3D::M12, &Matrix3D::M13, &Matrix3D::M21, &Matrix3D::M22, &Matrix3D::M23, &Matrix3D::M31, &Matrix3D::M32, &Matrix3D::M33};
  static constexpr T Matrix3D::* At(size_t i, size_t j)
  {
      assert(1<=i && i<=3 && 1<=j && j<=3);   // an internal index, inside hot loops: an assert, not a throw
      return kElement[3*(i-1)+j-1];
  }
};

//------------------------------------------------------------------------
//
//  Construction zone.
//
template <class T> inline Matrix3D<T>::Matrix3D() :
  M11(1),M12(0),M13(0),
  M21(0),M22(1),M23(0),
  M31(0),M32(0),M33(1)
  {}

template <class T> inline Matrix3D<T>::Matrix3D
  (const T& m11,const T& m12,const T& m13,
   const T& m21,const T& m22,const T& m23,
   const T& m31,const T& m32,const T& m33) :
  M11(m11),M12(m12),M13(m13),
  M21(m21),M22(m22),M23(m23),
  M31(m31),M32(m32),M33(m33)
  {}

template <class T> inline Matrix3D<T>::Matrix3D(const T& all) :
  M11(all),M12(all),M13(all),
  M21(all),M22(all),M23(all),
  M31(all),M32(all),M33(all)
  {}

template <class T> inline Matrix3D<T>::Matrix3D(const T& diag, const T& offdiag) :
  M11(diag   ),M12(offdiag),M13(offdiag),
  M21(offdiag),M22(diag   ),M23(offdiag),
  M31(offdiag),M32(offdiag),M33(diag   )
  {}

template <class T> inline Matrix3D<T>::Matrix3D(const Matrix3D<T>& m) :
  M11(m.M11),M12(m.M12),M13(m.M13),
  M21(m.M21),M22(m.M22),M23(m.M23),
  M31(m.M31),M32(m.M32),M33(m.M33)
  {}

template <class T> inline Matrix3D<T>& Matrix3D<T>::operator=(const Matrix3D<T>& m)
{
  M11=m.M11; M12=m.M12; M13=m.M13;
  M21=m.M21; M22=m.M22; M23=m.M23;
  M31=m.M31; M32=m.M32; M33=m.M33;
  return *this;
}

template <class T> inline Vector3D<T> Matrix3D<T>::GetRow(size_t r) const
{
   return Vector3D<T>((*this)(r,1),(*this)(r,2),(*this)(r,3));
}

template <class T> inline Vector3D<T> Matrix3D<T>::GetCol(size_t c) const
{
   return Vector3D<T>((*this)(1,c),(*this)(2,c),(*this)(3,c));
}

//------------------------------------------------------------------------
//
//  Comparison
//
template <class T> inline
bool operator==(const Matrix3D<T>& a,const Matrix3D<T>& b)
{
  return a.M11==b.M11 && a.M12==b.M12 && a.M13==b.M13 &&
         a.M21==b.M21 && a.M22==b.M22 && a.M23==b.M23 &&
         a.M31==b.M31 && a.M32==b.M32 && a.M33==b.M33   ;
}
template <class T> inline
bool operator!=(const Matrix3D<T>& a,const Matrix3D<T>& b)
{
	return !(a==b);
}

//------------------------------------------------------------------------
//
//  Container stuff.
//
//! \f$M^T\f$; \c ~M is the same.
template <class T> inline Matrix3D<T> Transpose(const Matrix3D<T>& m)
{
	return Matrix3D<T>
     (
      m.M11 , m.M21 , m.M31,
      m.M12 , m.M22 , m.M32,
      m.M13 , m.M23 , m.M33
      );
}

template <class T> inline Matrix3D<T> operator~(const Matrix3D<T>& m)
{
	return Transpose(m);
}


//------------------------------------------------------------------------
//
//  Algebra
//
template <class T1, class T2> inline
auto operator+(const Matrix3D<T1>& a,const Matrix3D<T2>& b)
{
  return Matrix3D
  (
    a.M11+b.M11, a.M12+b.M12, a.M13+b.M13,
    a.M21+b.M21, a.M22+b.M22, a.M23+b.M23,
    a.M31+b.M31, a.M32+b.M32, a.M33+b.M33
  );
}

template <class T1, class T2> inline
Matrix3D<T1>& operator+=(Matrix3D<T1>& a,const Matrix3D<T2>& b)
{
  a.M11+=b.M11; a.M12+=b.M12; a.M13+=b.M13;
  a.M21+=b.M21; a.M22+=b.M22; a.M23+=b.M23;
  a.M31+=b.M31; a.M32+=b.M32; a.M33+=b.M33;
  return a;
}

template <class T1, class T2> inline
auto operator-(const Matrix3D<T1>& a,const Matrix3D<T2>& b)
{
  return Matrix3D
  (
    a.M11-b.M11, a.M12-b.M12, a.M13-b.M13,
    a.M21-b.M21, a.M22-b.M22, a.M23-b.M23,
    a.M31-b.M31, a.M32-b.M32, a.M33-b.M33
  );
}

template <class T1, class T2> inline
Matrix3D<T1>& operator-=(Matrix3D<T1>& a,const Matrix3D<T2>& b)
{
  a.M11-=b.M11; a.M12-=b.M12; a.M13-=b.M13;
  a.M21-=b.M21; a.M22-=b.M22; a.M23-=b.M23;
  a.M31-=b.M31; a.M32-=b.M32; a.M33-=b.M33;
  return a;
}


template <class T> inline
Matrix3D<T> operator*(const Matrix3D<T>& m, const T& c)
{
   return Matrix3D<T>
     (
      m.M11*c , m.M12*c , m.M13*c,
      m.M21*c , m.M22*c , m.M23*c,
      m.M31*c , m.M32*c , m.M33*c
      );
}

template <class T> inline
Matrix3D<T> operator*(const T& c, const Matrix3D<T>& m)
{
   return m*c;
}

template <class T> inline
Matrix3D<T> operator/(const Matrix3D<T>& m, const T& c)
{
   return Matrix3D<T>
     (
      m.M11/c , m.M12/c , m.M13/c,
      m.M21/c , m.M22/c , m.M23/c,
      m.M31/c , m.M32/c , m.M33/c
      );
}

//! \f$-M\f$.
template <class T> inline Matrix3D<T> operator-(const Matrix3D<T>& m)
{
   return Matrix3D<T>
     (
      -m.M11 , -m.M12 , -m.M13,
      -m.M21 , -m.M22 , -m.M23,
      -m.M31 , -m.M32 , -m.M33
      );
}

//------------------------------------------------------------------------
//
//  Matrix Algebra
//
template <class T1, class T2> inline
auto operator*(const Matrix3D<T1>& a, const Matrix3D<T2>& b)
{
  return Matrix3D
  (
    a.M11*b.M11 + a.M12*b.M21 + a.M13*b.M31,
    a.M11*b.M12 + a.M12*b.M22 + a.M13*b.M32,
    a.M11*b.M13 + a.M12*b.M23 + a.M13*b.M33,
    a.M21*b.M11 + a.M22*b.M21 + a.M23*b.M31,
    a.M21*b.M12 + a.M22*b.M22 + a.M23*b.M32,
    a.M21*b.M13 + a.M22*b.M23 + a.M23*b.M33,
    a.M31*b.M11 + a.M32*b.M21 + a.M33*b.M31,
    a.M31*b.M12 + a.M32*b.M22 + a.M33*b.M32,
    a.M31*b.M13 + a.M32*b.M23 + a.M33*b.M33
  );
}



template <class T1, class T2> inline
auto operator*(const Matrix3D<T2>& m, const Vector3D<T1>& v)
{
   return Vector3D
   (
	m.M11*v.x + m.M12*v.y + m.M13*v.z,
	m.M21*v.x + m.M22*v.y + m.M23*v.z,
	m.M31*v.x + m.M32*v.y + m.M33*v.z
   );
}

template <class T1, class T2> inline
auto operator*(const Vector3D<T1>& v, const Matrix3D<T2>& m)
{
   return Vector3D
   (
      m.M11*v.x + m.M21*v.y + m.M31*v.z,
      m.M12*v.x + m.M22*v.y + m.M32*v.z,
      m.M13*v.x + m.M23*v.y + m.M33*v.z
   );
}

//! \f$\det M\f$.
template <class T> inline T Determinant(const Matrix3D<T>& a)
{
  return
    a.M11*(a.M22*a.M33-a.M32*a.M23) +
    a.M12*(a.M23*a.M31-a.M33*a.M21) +
    a.M13*(a.M21*a.M32-a.M31*a.M22)
  ;
}

//! \f$M^{-1}\f$.  There is no check for a zero determinant.
template <class T> inline Matrix3D<T> Invert(const Matrix3D<T>& m)
{
  T d=(T)(1.0/Determinant(m));
  return Matrix3D<T>
  (
    (m.M22*m.M33-m.M32*m.M23)*d, (m.M32*m.M13-m.M12*m.M33)*d, (m.M12*m.M23-m.M22*m.M13)*d,
    (m.M31*m.M23-m.M21*m.M33)*d, (m.M11*m.M33-m.M31*m.M13)*d, (m.M21*m.M13-m.M11*m.M23)*d,
    (m.M21*m.M32-m.M31*m.M22)*d, (m.M31*m.M12-m.M11*m.M32)*d, (m.M11*m.M22-m.M21*m.M12)*d
  );
}

//------------------------------------------------------------------------
//
//  Real symmetric 3x3 eigendecomposition.  double-only on purpose: the cyclic-Jacobi algorithm below is
//  real-symmetric-specific (a complex matrix would need the Hermitian variant), so it is NOT a member of
//  the generic Matrix3D<T>.
//
//! \brief The result of `SymEigen3`: \f$M=\sum_{i}\lambda_i\,\mathbf{v}_i\mathbf{v}_i^T\f$.
struct Eigen3
{
    double           eval[3];   //!< the eigenvalues \f$\lambda_i\f$, in ascending order
    Vector3D<double> evec[3];   //!< the unit eigenvectors \f$\mathbf{v}_i\f$
};

// Dependency-free (no LAPACK): the matrix is tiny.  Equal eigenvalues keep a fixed order (a selection sort on Jacobi's diagonal, the order
// PointGroup's ClassifyTop used).  The stop is relative (off-diagonal sum <= 1e-15 of the diagonal's), so a tensor of any magnitude converges to the
// same precision, and roundoff off-diagonals of an already-diagonal tensor are left alone (its axes come back exact).
//! \brief The eigenvalues and eigenvectors of a real symmetric matrix, by Jacobi rotations.
//!
//! \a M is assumed to be symmetric; this is not checked.  A diagonal \a M gives back its axes exactly.  Throws \c std::invalid_argument if an element is not
//! finite, and \c std::runtime_error if the rotations do not converge.
Eigen3 SymEigen3(const Matrix3D<double>& M);

template <class T> std::ostream& operator<<(std::ostream& os,const Matrix3D<T>& a);

//------------------------------------------------------------------------
//
//  Matrix IO
//
template <class T> std::ostream& operator<<(std::ostream& os,const Matrix3D<T>& a)
{
      std::streamsize prec=os.precision();
      std::streamsize wid =os.width();
      os << std::setw(0);
      os << "[ " << std::setw(wid) << std::setprecision(prec) << a.M11
         << " "  << std::setw(wid) << std::setprecision(prec) << a.M12
         << " "  << std::setw(wid) << std::setprecision(prec) << a.M13
         << " ]" << std::endl;
      os << "[ " << std::setw(wid) << std::setprecision(prec) << a.M21
         << " "  << std::setw(wid) << std::setprecision(prec) << a.M22
         << " "  << std::setw(wid) << std::setprecision(prec) << a.M23
         << " ]" << std::endl;
      os << "[ " << std::setw(wid) << std::setprecision(prec) << a.M31
         << " "  << std::setw(wid) << std::setprecision(prec) << a.M32
         << " "  << std::setw(wid) << std::setprecision(prec) << a.M33
         << " ]" << std::endl;
  return os;
}

} // namespace qchem

