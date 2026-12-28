// File: Math/matrix3d.C  A 3 x 3 matrix, and the eigenvalues of a symmetric one.
module;
#include <cassert>

//! \brief qchem.Matrix3D: a 3 x 3 matrix with the usual arithmetic, and \c SymEigen3, the eigenvalues of a symmetric one.
//! \ingroup qcMath
//!
//! For rotations, unit cells, strains and inertia tensors.  Like \ref Vector3D_usage "Vector3D" it is a plain bundle of numbers, and most code uses it through a
//! short name of \ref Types_usage "qchem.Types", \c rmat3_t.
//!
//! - Elements count from 0, as in a Blaze matrix: \c M(0,2) is the last one of the first row.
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
//! \brief Nine elements \f$M_{ij}\f$ of type \a T, with \f$i,j=0,1,2\f$: see \ref Matrix3D_usage "qchem.Matrix3D".
template <class T> class Matrix3D
{
public:
  Matrix3D() : Matrix3D(T(1),T(0)) {}   //!< the identity
  //! From its elements, row by row.
  Matrix3D(const T& m00,const T& m01,const T& m02,
           const T& m10,const T& m11,const T& m12,
           const T& m20,const T& m21,const T& m22) : itsM{{m00,m01,m02},{m10,m11,m12},{m20,m21,m22}} {}
  explicit Matrix3D(const T& all) : Matrix3D(all,all) {}   //!< every element equal to \a all
  //! \a diag on the diagonal and \a offdiag elsewhere.
  Matrix3D(const T& diag, const T& offdiag)
      : itsM{{diag,offdiag,offdiag},{offdiag,diag,offdiag},{offdiag,offdiag,diag}} {}

  Vector3D<T> GetRow(size_t i) const {return Vector3D<T>((*this)(i,0),(*this)(i,1),(*this)(i,2));}   //!< row \a i: 0, 1 or 2
  Vector3D<T> GetCol(size_t j) const {return Vector3D<T>((*this)(0,j),(*this)(1,j),(*this)(2,j));}   //!< column \a j: 0, 1 or 2

  //! \f$M_{ij}\f$, with \a i and \a j counted from 0.
  const T& operator()(size_t i, size_t j) const {assert(i<3 && j<3); return itsM[i][j];}   // an internal index, inside hot loops: an assert, not a throw
        T& operator()(size_t i, size_t j)       {assert(i<3 && j<3); return itsM[i][j];}

  friend bool operator==(const Matrix3D&, const Matrix3D&) = default;   //!< exact comparison of the nine elements
private:
  T itsM[3][3];
};
static_assert(std::is_trivially_copyable_v<Matrix3D<double>>, "Matrix3D is a plain bundle of nine T, as Vector3D is of three");

//! \f$M^T\f$; \c ~M is the same.
template <class T> inline Matrix3D<T> Transpose(const Matrix3D<T>& m)
{
   return Matrix3D<T>(m(0,0),m(1,0),m(2,0),
                      m(0,1),m(1,1),m(2,1),
                      m(0,2),m(1,2),m(2,2));
}
template <class T> inline Matrix3D<T> operator~(const Matrix3D<T>& m) {return Transpose(m);}

//
//  Element by element
//
template <class T1, class T2> inline Matrix3D<T1>& operator+=(Matrix3D<T1>& a,const Matrix3D<T2>& b)
{
   for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) a(i,j)+=b(i,j);
   return a;
}
template <class T1, class T2> inline Matrix3D<T1>& operator-=(Matrix3D<T1>& a,const Matrix3D<T2>& b)
{
   for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) a(i,j)-=b(i,j);
   return a;
}
template <class T1, class T2> inline auto operator+(const Matrix3D<T1>& a,const Matrix3D<T2>& b)
{
   Matrix3D<decltype(T1()+T2())> r;
   for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) r(i,j)=a(i,j)+b(i,j);
   return r;
}
template <class T1, class T2> inline auto operator-(const Matrix3D<T1>& a,const Matrix3D<T2>& b)
{
   Matrix3D<decltype(T1()-T2())> r;
   for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) r(i,j)=a(i,j)-b(i,j);
   return r;
}
template <class T> inline Matrix3D<T> operator*(const Matrix3D<T>& m, const T& c)
{
   Matrix3D<T> r;
   for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) r(i,j)=m(i,j)*c;
   return r;
}
template <class T> inline Matrix3D<T> operator*(const T& c, const Matrix3D<T>& m) {return m*c;}
template <class T> inline Matrix3D<T> operator/(const Matrix3D<T>& m, const T& c)
{
   Matrix3D<T> r;
   for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) r(i,j)=m(i,j)/c;
   return r;
}
//! \f$-M\f$.
template <class T> inline Matrix3D<T> operator-(const Matrix3D<T>& m)
{
   Matrix3D<T> r;
   for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) r(i,j)=-m(i,j);
   return r;
}

//
//  Matrix products
//
template <class T1, class T2> inline auto operator*(const Matrix3D<T1>& a, const Matrix3D<T2>& b)
{
   Matrix3D<decltype(T1()*T2())> r;
   for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) r(i,j)=a(i,0)*b(0,j) + a(i,1)*b(1,j) + a(i,2)*b(2,j);
   return r;
}
template <class T1, class T2> inline auto operator*(const Matrix3D<T2>& m, const Vector3D<T1>& v)
{
   return Vector3D(m(0,0)*v.x + m(0,1)*v.y + m(0,2)*v.z,
                   m(1,0)*v.x + m(1,1)*v.y + m(1,2)*v.z,
                   m(2,0)*v.x + m(2,1)*v.y + m(2,2)*v.z);
}
template <class T1, class T2> inline auto operator*(const Vector3D<T1>& v, const Matrix3D<T2>& m)
{
   return Vector3D(m(0,0)*v.x + m(1,0)*v.y + m(2,0)*v.z,
                   m(0,1)*v.x + m(1,1)*v.y + m(2,1)*v.z,
                   m(0,2)*v.x + m(1,2)*v.y + m(2,2)*v.z);
}

//! \f$\det M\f$.
template <class T> inline T Determinant(const Matrix3D<T>& a)
{
  return
    a(0,0)*(a(1,1)*a(2,2)-a(2,1)*a(1,2)) +
    a(0,1)*(a(1,2)*a(2,0)-a(2,2)*a(1,0)) +
    a(0,2)*(a(1,0)*a(2,1)-a(2,0)*a(1,1))
  ;
}

//! \f$M^{-1}\f$.  There is no check for a zero determinant.
template <class T> inline Matrix3D<T> Invert(const Matrix3D<T>& m)
{
  T d=(T)(1.0/Determinant(m));
  return Matrix3D<T>
  (
    (m(1,1)*m(2,2)-m(2,1)*m(1,2))*d, (m(2,1)*m(0,2)-m(0,1)*m(2,2))*d, (m(0,1)*m(1,2)-m(1,1)*m(0,2))*d,
    (m(2,0)*m(1,2)-m(1,0)*m(2,2))*d, (m(0,0)*m(2,2)-m(2,0)*m(0,2))*d, (m(1,0)*m(0,2)-m(0,0)*m(1,2))*d,
    (m(1,0)*m(2,1)-m(2,0)*m(1,1))*d, (m(2,0)*m(0,1)-m(0,0)*m(2,1))*d, (m(0,0)*m(1,1)-m(1,0)*m(0,1))*d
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

//! Three lines, one for each row.  The stream's width and precision apply to each element.
template <class T> std::ostream& operator<<(std::ostream& os,const Matrix3D<T>& a)
{
   const std::streamsize prec=os.precision(), wid=os.width();
   os << std::setw(0);
   for (size_t i=0;i<3;i++)
   {
      os << "[ ";
      for (size_t j=0;j<3;j++) os << std::setw(wid) << std::setprecision(prec) << a(i,j) << " ";
      os << "]" << std::endl;
   }
   return os;
}

} // namespace qchem

