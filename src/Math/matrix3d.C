export module qchem.Matrix3D;
import std.compat;   // std as a module; std.compat because the code uses ::size_t, ::abs
export import qchem.Vector3D;

//------------------------------------------------------------------------
//
//  Hard coded 3x3 matrix.  Most algeabraic operators have
//  been overloaded. Also has convenient methods for making
//  3D rotation matricies.
//
export namespace qchem {
template <class T> class Matrix3D
{
public:
   T M11,M12,M13;
   T M21,M22,M23;
   T M31,M32,M33;


  Matrix3D();
  Matrix3D(const T&,const T&,const T&,
 	   const T&,const T&,const T&,
	   const T&,const T&,const T&
	  );
  explicit Matrix3D(const T& all);   //!< every element \a all (explicit: a scalar never converts to a matrix in an expression)
  Matrix3D(const T& diag, const T& offdiag);
  Matrix3D(const Matrix3D<T>& m);

  Matrix3D& operator =(const Matrix3D<T>&);
  Vector3D<T> GetRow(size_t) const;
  Vector3D<T> GetCol(size_t) const;

  const T& operator()(size_t i, size_t j) const {return (&M11)[3*(i-1)+j-1];}
        T& operator()(size_t i, size_t j)       {return (&M11)[3*(i-1)+j-1];}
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

template <class T> inline T SumSquares(const Matrix3D<T>& a)
{
  return
     a.M11*a.M11 + a.M12*a.M12 + a.M13*a.M13 +
     a.M21*a.M21 + a.M22*a.M22 + a.M23*a.M23 +
     a.M31*a.M31 + a.M32*a.M32 + a.M33*a.M33
     ;
}

//! -m, element by element (not transposed: the 9-argument constructor is row-major).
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

template <class T> inline T Determinant(const Matrix3D<T>& a)
{
  return
    a.M11*(a.M22*a.M33-a.M32*a.M23) +
    a.M12*(a.M23*a.M31-a.M33*a.M21) +
    a.M13*(a.M21*a.M32-a.M31*a.M22)
  ;
}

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
//! Result of SymEigen3: eigenvalue eval[i] with (unit) eigenvector evec[i];  M = sum_i eval[i] evec[i] evec[i]^T.
struct Eigen3
{
    double           eval[3];
    Vector3D<double> evec[3];   //!< the columns of the orthogonal V (M = V diag(eval) V^T)
};

//! Symmetric 3x3 eigendecomposition by cyclic Jacobi.  Dependency-free (no LAPACK) -- the matrix is tiny.
//! \c M is ASSUMED symmetric (only the upper triangle's symmetry is relied on).
inline Eigen3 SymEigen3(const Matrix3D<double>& M)
{
    double a[3][3], v[3][3]={{1,0,0},{0,1,0},{0,0,1}};
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) a[i][j]=M(i+1,j+1); // Matrix3D is 1-indexed
    for (int sweep=0; sweep<100; ++sweep)
    {
        if (fabs(a[0][1])+fabs(a[0][2])+fabs(a[1][2]) < 1e-15) break;
        for (int p=0;p<3;p++) for (int q=p+1;q<3;q++)
        {
            if (fabs(a[p][q]) < 1e-300) continue;
            double theta = (a[q][q]-a[p][p])/(2.0*a[p][q]);
            double t = ((theta>=0)?1.0:-1.0)/(fabs(theta)+sqrt(theta*theta+1.0));
            double c = 1.0/sqrt(t*t+1.0), s = t*c;
            double app=a[p][p], aqq=a[q][q], apq=a[p][q];
            a[p][p]=c*c*app - 2*s*c*apq + s*s*aqq;
            a[q][q]=s*s*app + 2*s*c*apq + c*c*aqq;
            a[p][q]=a[q][p]=0.0;
            for (int k=0;k<3;k++) if (k!=p && k!=q)
            {
                double akp=a[k][p], akq=a[k][q];
                a[k][p]=a[p][k]=c*akp - s*akq;
                a[k][q]=a[q][k]=s*akp + c*akq;
            }
            for (int k=0;k<3;k++)
            {
                double vkp=v[k][p], vkq=v[k][q];
                v[k][p]=c*vkp - s*vkq;
                v[k][q]=s*vkp + c*vkq;
            }
        }
    }
    Eigen3 e;
    for (int i=0;i<3;i++) { e.eval[i]=a[i][i]; e.evec[i]=Vector3D<double>(v[0][i],v[1][i],v[2][i]); }
    return e;
}

//------------------------------------------------------------------------
//
//  Matrix Rotations.
//
template <class T> inline void RotateX(Matrix3D<T>& a,T theta)
{
  a.M12=a.M13=a.M21=a.M31=0;
  a.M11=1;
  a.M32=-(a.M23=(T)sin(theta));
  a.M22= a.M33=(T)cos(theta);
}

template <class T> inline void RotationY(Matrix3D<T>& a,T theta)
{
  a.M21=a.M23=a.M12=a.M32=0;
  a.M22=1;
  a.M31=-(a.M13=(T)sin(theta));
  a.M11= a.M33=(T)cos(theta);
}

template <class T> inline void RotationZ(Matrix3D<T>& a,T theta)
{
  a.M13=a.M23=a.M31=a.M32=0;
  a.M33=1;
  a.M21=-(a.M12=(T)sin(theta));
  a.M11= a.M22=(T)cos(theta);
}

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

