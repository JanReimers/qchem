// File: Math/vector2d.C  A two-component vector.

//! \brief qchem.Vector2D: a vector of two components, with the usual arithmetic.
//! \ingroup qcMath
//!
//! The two-dimensional partner of \ref Vector3D_usage "Vector3D", with the same conventions: \c * between two vectors is the dot product, \c norm is the
//! length, \c normalize the unit vector, and \c conj, \c real and \c imag work for complex components.  For a point in space or a direction use \c Vector3D.
//!
//! \anchor Vector2D_usage
//! \par Usage
//! \include Math/examples/Vector2D.C
export module qchem.Vector2D;
import std.compat;

export namespace qchem {
//! \brief Two components \c x and \c y of type \a T.  A new one is zero.
template <class T> class Vector2D
{
public:
  Vector2D(                 ): x(0),y(0) {}
  Vector2D(T _x,T _y        ): x(_x),y(_y) {}
  Vector2D(const Vector2D& v): x(v.x),y(v.y) {}
  template <class T1> Vector2D(const Vector2D<T1>& v) : x(v.x),y(v.y) {}

  Vector2D& operator =(const Vector2D& v) {x=v.x;y=v.y;return *this;}
  template <class T1> Vector2D& operator =(const Vector2D<T1>& v) {x=v.x;y=v.y;return *this;}

  T x; //!< the first component
  T y; //!< the second component
};


template <class T1, class T2> inline
auto operator +(const Vector2D<T1>& a,const Vector2D<T2>& b) {return Vector2D(a.x+b.x,a.y+b.y);}

template <class T1, class T2> inline
auto operator -(const Vector2D<T1>& a,const Vector2D<T2>& b) {return Vector2D(a.x-b.x,a.y-b.y);}

//! The dot product \f$\mathbf{a}\cdot\mathbf{b}=a_xb_x+a_yb_y\f$.  No complex conjugate is taken.
template <class T1, class T2> inline
auto operator *(const Vector2D<T1>& a,const Vector2D<T2>& b) {return a.x*b.x+a.y*b.y;}

template <class T> inline
Vector2D<T> operator *(const Vector2D<T>& a,const T F) {return Vector2D<T>(a.x*F,a.y*F);}

template <class T1, class T2> inline
auto operator *(const T1 F,const Vector2D<T2>& a) {return Vector2D(a.x*F,a.y*F);}

template <class T> inline
Vector2D<T> operator /(const Vector2D<T>& a,const T F) {return Vector2D<T>(a.x/F,a.y/F);}

template <class T> inline Vector2D<T> operator -(const Vector2D<T>& a) {return Vector2D<T>(-a.x,-a.y);}

template <class T1, class T2> inline
Vector2D<T1>& operator +=(Vector2D<T1>& a,const Vector2D<T2>& b) {a.x+=b.x;a.y+=b.y;return a;}

template <class T1, class T2> inline
Vector2D<T1>& operator -=(Vector2D<T1>& a,const Vector2D<T2>& b) {a.x-=b.x;a.y-=b.y;return a;}

//! The length \f$\sqrt{\mathbf{a}\cdot\mathbf{a}}\f$.
template <class T> inline T          norm     (const Vector2D<T>& a) {return (T)sqrt(a*a);}
//! \f$\mathbf{a}/|\mathbf{a}|\f$.
template <class T> inline Vector2D<T> normalize(const Vector2D<T>& a) {return a/norm(a);}

//
//  Complex helpers (mirroring Vector3D).
//
template <class T> inline Vector2D<std::complex<T> > conj(const Vector2D<std::complex<T> >& v)
{ return Vector2D<std::complex<T> >(conj(v.x),conj(v.y)); }
template <class T> inline Vector2D<T> real(const Vector2D<std::complex<T> >& v) {return Vector2D<T>(real(v.x),real(v.y));}
template <class T> inline Vector2D<T> imag(const Vector2D<std::complex<T> >& v) {return Vector2D<T>(imag(v.x),imag(v.y));}
inline const Vector2D<double>& conj(const Vector2D<double>& v) {return v;}

template <class T> std::ostream& operator<<(std::ostream& os,const Vector2D<T>& v)
{
    std::streamsize prec=os.precision();
    std::streamsize wid =os.width();
    os << std::setw(0) << "(";
    os << std::setw(wid) << std::setprecision(prec) << v.x << ",";
    os << std::setw(wid) << std::setprecision(prec) << v.y << ")";
    return os;
}

} // namespace qchem
