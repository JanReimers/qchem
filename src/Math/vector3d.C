export module qchem.Vector3D;
import std.compat;   // std as a module; std.compat because the code uses ::size_t, ::abs
export import qchem.CMath;


//-----------------------------------------------------------------------------
/*! \class Vector3D vector3d.h oml/vector3d.h
  \brief Very light weight 3D %Vector class with lots of overloaded operators.

  Structure for real space three vectors.  Most algeabraic operators have
  been overloaded.  So Vector3Ds should behave like any intrinsic data type.
  Lots of overloaded operators form 3 element vectors.
  - +, -, +=, -=, ==, !=
  - \c Cross(\a a, \a b) is the vector cross product (there is no \c %: it read as a cross product and was an element-wise modulo; D-VEC3-PERCENT).
  - \c * is a dot product.
  - /, *=, /= for scalers.
  - <, >, <=, >= all compare magnitudes.
  - Unary + and -
  - \a a| \a b returns the angle in radians between \a a and \a b.
  - \a a|| \a b returns the angle in degrees between \a a and \a b.
  - ! \a a returns the magnitude of \a a.
  - ~ \a a returns a unit vector in the direction of \a a.
  - For complex values \c conj, \c real, \c imag and \c norm are defined.

  This class is much more efficient that \c Vector<double>(3) would be.
  You will need to include \c io3d.h to get \c op<< and \c op>> for IO.
  \nosubgrouping
*/
export namespace qchem {
template <class T> class Vector3D
{
 public:
  /*! \name Constructors/Assignment*/
  //@{

  //! Default contructor, \c x=y=z=0.
  Vector3D(                 ): x(  0),y(  0),z(  0) {};
  //! Contruct from individual components.
  Vector3D(T _x,T _y,T _z   ): x( _x),y( _y),z( _z) {};
  //! Construct from another data type.
  template <class T1> Vector3D(T1 _x,T1 _y,T1 _z    ) : x( _x),y( _y),z( _z) {}
  //! Construct form another Vector3D type.
  template <class T1> Vector3D(const Vector3D<T1>& v) : x(v.x),y(v.y),z(v.z) {}

  //! Assign form another Vector3D type.
  template <class T1> Vector3D& operator =(const Vector3D<T1>& v) {x=v.x;y=v.y;z=v.z;return *this;}
  //@}

  //! Element access
  // const T& operator()(index_t i) const {return (&x)[i-1];}
  //! Element access
  // T& operator()(index_t i)       {return (&x)[i-1];}

 


  /*! \name Coordinates*/
  //@{
  T x; //!< \a x coordinate.
  T y; //!< \a y coordinate.
  T z; //!< \a z coordinate.
  //@}
};
// The copy, move, assignment and destructor are the compiler's (user 2026-12-03: the 1991 hand-written ones did what the
// defaults do, and only made Vector3D non-trivially-copyable, which hid it from memcpy/vectorization and drew clang's
// -Wrange-loop-construct).  Keep it that way: a plain bundle of three T.
static_assert(std::is_trivially_copyable_v<Vector3D<double>>, "Vector3D must stay trivially copyable");
} // export namespace qchem (class Vector3D)

export namespace qchem {
//-----------------------------------------------------------------------------
//
//  Binary algeabra.
//


template <class T1, class T2> inline
auto operator +(const Vector3D<T1>& a,const Vector3D<T2>& b)
{
  return Vector3D(a.x+b.x,a.y+b.y,a.z+b.z);
}

template <class T1, class T2> inline
auto operator -(const Vector3D<T1>& a,const Vector3D<T2>& b)
{
  return Vector3D(a.x-b.x,a.y-b.y,a.z-b.z);
}

template <class T1, class T2> inline
auto operator *(const Vector3D<T1>& a,const Vector3D<T2>& b)
{
  return (a.x*b.x+a.y*b.y+a.z*b.z);
}

template <class T> inline
Vector3D<T> operator *(const Vector3D<T>& a,const T F)
{
  return Vector3D<T>(a.x*F,a.y*F,a.z*F);
}

template <class T1, class T2> inline
auto operator *(const T1 F,const Vector3D<T2>& a)
{
  return Vector3D(a.x*F,a.y*F,a.z*F);
}

template <class T> inline
Vector3D<T> operator /(const Vector3D<T>& a,const T F)
{
  return Vector3D<T>(a.x/F,a.y/F,a.z/F);
}

template <class T1, class T2> inline
auto Cross(const Vector3D<T1>& a,const Vector3D<T2>& b)
{
  return Vector3D( a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x );
}

//
//  A operator= B overloads for binary operators
//

template <class T1, class T2> inline
Vector3D<T1>& operator +=(Vector3D<T1>& a,const Vector3D<T2>& b)
{
  a.x+=b.x; a.y+=b.y; a.z+=b.z;
  return a;
}

template <class T1, class T2> inline
Vector3D<T1>& operator -=(Vector3D<T1>& a,const Vector3D<T2>& b)
{
  a.x-=b.x; a.y-=b.y; a.z-=b.z;
  return a;
}

template <class T> inline
Vector3D<T>& operator *=(Vector3D<T>& a,const T F)
{
  a.x*=F;a.y*=F;a.z*=F;
  return a;
}

template <class T> inline
Vector3D<T>& operator /=(Vector3D<T>& a,const T F)
{
  a.x/=F;a.y/=F;a.z/=F;
  return a;
}

//-----------------------------------------------------------------------------
//
//  Relational operators.
//
template <class T> inline
bool operator ==(const Vector3D<T>& a,const Vector3D<T>& b)
{
  return ((a.x==b.x)&&(a.y==b.y)&&(a.z==b.z));
}

template <class T> inline
bool operator !=(const Vector3D<T>& a,const Vector3D<T>& b)
{
  return !(a==b);
}

template <class T> inline
bool operator > (const Vector3D<T>& a,const Vector3D<T>& b)
{
  return (norm(a) > norm(b));
}

template <class T> inline
bool operator < (const Vector3D<T>& a,const Vector3D<T>& b)
{
  return (norm(a) < norm(b));
}

template <class T> inline
bool operator >=(const Vector3D<T>& a,const Vector3D<T>& b)
{
  return (norm(a) >= norm(b));
}

template <class T> inline
bool operator <=(const Vector3D<T>& a,const Vector3D<T>& b)
{
  return (norm(a) <= norm(b));
}

//-----------------------------------------------------------------------------
//
//  Unary operators
//
template <class T> inline
Vector3D<T>  operator -(const Vector3D<T>& a)
{
  return Vector3D<T>(-a.x,-a.y,-a.z);
}

template <class T> inline
Vector3D<T>  operator +(const Vector3D<T>& a)
{
  return a;
}

//-----------------------------------------------------------------------------
//
//  Angle between two vectors (Radians).
//
template <class T> inline
T angle(const Vector3D<T>& a,const Vector3D<T>& b)
{
  return (T)acos( normalize(a) * normalize(b) );
}

//-----------------------------------------------------------------------------
//
//  Angle between two vectors (Degrees).
//
template <class T> inline
T angle_degrees(const Vector3D<T>& a,const Vector3D<T>& b)
{
  return static_cast<T>(acos( normalize(a) * normalize(b) )/Pi*180.0);
}

//-----------------------------------------------------------------------------
//
//  Magnitude and normalize.
//
template <class T> inline
T norm(const Vector3D<T>& a)
{
  return (T)sqrt(a*a);
}

template <class T> inline
Vector3D<T>  normalize(const Vector3D<T>& a)  //normalize.
{
  return a/norm(a);
}

//--------------------------------------------------------------------
//
//  Specialized templates for complex data types.
//
template <class T> inline Vector3D<std::complex<T> > conj(const Vector3D<std::complex<T> >& v)
{
  return Vector3D<std::complex<T> >(conj(v.x),conj(v.y),conj(v.z));
}

template <class T> inline Vector3D<T> real(const Vector3D<std::complex<T> >& v)
{
  return Vector3D<T>(real(v.x),real(v.y),real(v.z));
}


template <class T> inline Vector3D<T> imag(const Vector3D<std::complex<T> >& v)
{
  return Vector3D<T>(imag(v.x),imag(v.y),imag(v.z));
}

//-----------------------------------------------------------------------------
//
//  Vector3D IO.
//
template <class T> std::ostream& operator<<(std::ostream& os,const Vector3D<T>& v)
{
    std::streamsize prec=os.precision();
    std::streamsize wid =os.width();
    os << std::setw(0) << "("; //g++ 15.2 workaround.
    os << std::setw(wid) << std::setprecision(prec) << v.x << ",";
    os << std::setw(wid) << std::setprecision(prec) << v.y << ",";
    os << std::setw(wid) << std::setprecision(prec) << v.z << ")";
  return os;
}


inline const Vector3D<double>& conj(const Vector3D<double>& v) {return v;}

//! \brief THE EXACT KEY FORM OF A DOUBLE: a cache key is exact, never a printed double (lane H, 2026-11-12).
//! \c "%.17g" (max_digits10) round-trips, so two doubles differ iff their key strings differ.  A STREAMED double does not: the
//! default 6 significant digits made two H₂O₂ geometries 3e-6 bohr apart share every integral-cache key (2.8e-5 Ha wrong, and a BFGS
//! relaxation that revisited within 1e-6 bohr took a spurious minimum).  Use these in every ID or key built from a double, never
//! \c operator<< or \c std::to_string (fixed 6 decimals: an exponent below 5e-7 prints "0.000000").  -0.0 and 0.0 key apart: a
//! harmless cache miss, never a wrong hit.
inline std::string KeyString(double x) {return std::format("{:.17g}", x);}
inline std::string KeyString(const Vector3D<double>& v) {return "("+KeyString(v.x)+","+KeyString(v.y)+","+KeyString(v.z)+")";}

} //export block
