// File: Math/vector3d.C  A three-component vector: a point, a direction or a gradient.
//
// There is no operator% (D-VEC3-PERCENT: it read as a cross product and was an element-wise modulo), and no operator< (it compared
// magnitudes, so two distinct vectors of one length were equivalent as map keys; removed, qcMath review M8).

//! \brief qchem.Vector3D: a vector of three components, with the usual arithmetic.
//! \ingroup qcMath
//!
//! For points in space, directions, gradients and, with integer components, lattice translations.  It is a plain bundle of three numbers, without
//! the memory allocation of a Blaze vector.  Most code uses it through the short names of \ref Types_usage "qchem.Types": \c rvec3_t and \c ivec3_t.
//!
//! | write | for |
//! |---|---|
//! | \c a+b, \c a-b, \c -a, \c +=, \c -= | sums |
//! | \c 2.0*a, \c a*2.0, \c a/2.0, \c *=, \c /= | scaling |
//! | \c a*b | the dot product \f$\mathbf{a}\cdot\mathbf{b}\f$ |
//! | \c Cross(a,b) | the cross product \f$\mathbf{a}\times\mathbf{b}\f$ |
//! | \c norm(a), \c normalize(a) | the length \f$|\mathbf{a}|\f$, the unit vector \f$\mathbf{a}/|\mathbf{a}|\f$ |
//! | \c a==b, \c a!=b | exact comparison of the three components |
//! | \c conj(a), \c real(a), \c imag(a) | each component, for complex vectors |
//!
//! The components have names, \c a.x, \c a.y and \c a.z, and no index: there is no \c a[i].  There is no \c < either, because vectors have no natural order; a \c std::map keyed by vectors needs a comparison of its own.
//!
//! \anchor Vector3D_usage
//! \par Usage
//! \include Math/examples/Vector3D.C
export module qchem.Vector3D;
import std.compat;

export namespace qchem {
//! \brief Three components \c x, \c y and \c z of type \a T: see \ref Vector3D_usage "qchem.Vector3D" for the arithmetic.
template <class T> class Vector3D
{
 public:
  //! The zero vector.
  Vector3D(                 ): x(  0),y(  0),z(  0) {};
  //! From its components.
  Vector3D(T _x,T _y,T _z   ): x( _x),y( _y),z( _z) {};
  //! From components of another type.
  template <class T1> Vector3D(T1 _x,T1 _y,T1 _z    ) : x( _x),y( _y),z( _z) {}
  //! From a vector of another type, for example integers to doubles.
  template <class T1> Vector3D(const Vector3D<T1>& v) : x(v.x),y(v.y),z(v.z) {}

  //! From a vector of another type.
  template <class T1> Vector3D& operator =(const Vector3D<T1>& v) {x=v.x;y=v.y;z=v.z;return *this;}

  T x; //!< the x component
  T y; //!< the y component
  T z; //!< the z component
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

//! The dot product \f$\mathbf{a}\cdot\mathbf{b}=a_xb_x+a_yb_y+a_zb_z\f$.  No complex conjugate is taken.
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

//! The cross product \f$\mathbf{a}\times\mathbf{b}\f$.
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
//  Magnitude and normalize.
//
//! The length \f$|\mathbf{a}|=\sqrt{\mathbf{a}\cdot\mathbf{a}}\f$.
template <class T> inline
T norm(const Vector3D<T>& a)
{
  return (T)sqrt(a*a);
}

//! The unit vector \f$\mathbf{a}/|\mathbf{a}|\f$.
template <class T> inline
Vector3D<T>  normalize(const Vector3D<T>& a)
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

// "%.17g" (max_digits10) round-trips, so two doubles differ iff their key strings differ (lane H, 2026-11-12).  A STREAMED double does not: the
// default 6 significant digits made two H₂O₂ geometries 3e-6 bohr apart share every integral-cache key (2.8e-5 Ha wrong, and a BFGS
// relaxation that revisited within 1e-6 bohr took a spurious minimum).  Never operator<< or std::to_string in an ID or a key (to_string has six
// fixed decimals: an exponent below 5e-7 prints "0.000000").  -0.0 and 0.0 key apart: a harmless cache miss, never a wrong hit.
//! \brief A number as text for use in a cache key: two different numbers always give two different texts.
//!
//! \c operator<< prints six digits, so two geometries that differ in the seventh would share a key, and one would get the other's integrals.  This
//! function prints all 17 digits.
inline std::string KeyString(double x) {return std::format("{:.17g}", x);}
inline std::string KeyString(const Vector3D<double>& v)   //!< The same for the three components.
    {return "("+KeyString(v.x)+","+KeyString(v.y)+","+KeyString(v.z)+")";}

} //export block
