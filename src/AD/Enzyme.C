// File: AD/Enzyme.C  Enzyme's entry points behind types: the one place that hands Enzyme an untyped function pointer.
//
// WHY A MODULE CAN HOLD THIS (checked 2026-12-27).  Enzyme works on the code of the file that asks for the derivative.  These are templates, so that file is the one
// that instantiates them, and only it needs the plugin; this unit is compiled without it.  A file that forgets the plugin leaves __enzyme_autodiff and the markers
// undefined, so it does not link.  What no compiler can catch is on the page below: active data read through the constant context gives a derivative without that term, and
// only a finite-difference test sees it.
//
// THE MARKERS (enzyme_dup, enzyme_const, ...) are global ints that Enzyme recognises by name, so each must stand in the call itself: they cannot be passed along as values.
module;
#include <enzyme/enzyme>
extern int enzyme_width;   // the header declares enzyme_dup and its like, but not these two
extern int enzyme_dupv;

//! \brief qchem.AD.Enzyme: exact derivatives of ordinary functions, made by the compiler.
//! \ingroup qcAD
//!
//! Enzyme is a plugin for the compiler.  Given a function written for plain numbers, it generates the function's derivative, exact to rounding and without finite
//! differences.  The templates here are how the code asks for one.  Each takes the function as its first template argument.
//!
//! \par Reverse or forward
//! Reverse mode gives all the derivatives of one result, \f$\partial f/\partial x_1,\dots,\partial f/\partial x_n\f$, for a few times the cost of \f$f\f$ itself, however
//! large \f$n\f$ is: the forces on many atoms from one energy.  Forward mode gives the derivative of any number of results along one direction \f$\mathbf{v}\f$,
//! \f$\sum_i v_i\,\partial\mathbf{f}/\partial x_i\f$.  Forward mode over a reverse-mode derivative gives a second derivative.
//!
//! | template | gives |
//! |---|---|
//! | \c Derivative | \f$f'(x)\f$ of a function of one number |
//! | \c Gradient2 | \f$(\partial f/\partial a,\;\partial f/\partial b)\f$ of a function of two numbers |
//! | \c ReverseInto | the gradient of a function of arrays, added into arrays |
//! | \c ForwardDerivative, \c ForwardPartial | as the first two, by forward mode: for second derivatives |
//! | \c ForwardInto, \c ForwardInto3 | the change of a function's output arrays along one direction, or along three at once |
//!
//! \par What a file that uses it must do
//! - Name itself in \c qchem_enzyme_sources in its \c CMakeLists.txt, so that it is compiled with the plugin.  Without it the program does not link.
//! - Differentiate a function whose whole body the compiler sees there: defined in the same file, or \c inline.  Not a virtual function.
//! - Take all \c double data that the function reads and that moves with \f$x\f$ through the active arguments.  What the context points to counts as constant.
//! - Have a test that compares the derivative with a finite difference.
//!
//! \anchor ADEnzyme_usage
//! \par Usage
//! \include AD/examples/Enzyme.C
export module qchem.AD.Enzyme;
import std.compat;

export namespace qchem::AD
{

//! \brief An array that takes part in a derivative, with its partner of the same length: see \ref ADEnzyme_usage "qchem.AD.Enzyme".
//!
//! In reverse mode \c d is \f$\partial f/\partial(\mathtt{value})\f$, and the derivative is ADDED to what is there.  For an array that the function writes, \c d goes in as
//! the derivative of the final result with respect to those entries, and comes back changed.  In forward mode \c d is the change of \c value along the direction.
template <class T> requires std::same_as<std::remove_const_t<T>,double> struct Active
{
    T*      value;
    double* d;
};
template <class T> Active(T*, double*) -> Active<T>;

// Enzyme sees only an address, so a function with other arguments would compile and read garbage.  Each template checks the signature first.  Enzyme also converts nothing:
// so an argument is exactly a double or a pointer to double (Active, and the constraint on A), and the context is converted here to the pointer the function takes.
template <auto F, class R, class... Args> concept Takes = std::is_invocable_r_v<R, decltype(F), Args...>;
template <class R, class... Args> auto LastParameter(R(*)(Args...)) -> std::tuple_element_t<sizeof...(Args)-1, std::tuple<Args...>>;
template <auto F> using ContextPointer = decltype(LastParameter(F));   // of F(..., const C* c)

//! \f$f'(x)\f$ for \c double \a F(double, A...).  The other arguments, \a c, are held constant.
template <auto F, class... A> requires (std::same_as<A,double> && ...) && Takes<F,double,double,A...> double Derivative(double x, A... c)
{
    static_assert(sizeof...(A)<=1, "Derivative: at most one constant argument");
    if constexpr (sizeof...(A)==0) return __enzyme_autodiff<double>(reinterpret_cast<void*>(F), x);
    else                           return __enzyme_autodiff<double>(reinterpret_cast<void*>(F), x, enzyme_const, c...);
}
//! \f$(\partial f/\partial a,\;\partial f/\partial b)\f$ for \c double \a F(double a, double b).
template <auto F> requires Takes<F,double,double,double> std::array<double,2> Gradient2(double a, double b)
{
    const auto g=__enzyme_autodiff<enzyme::tuple<double,double>>(reinterpret_cast<void*>(F), enzyme_out, a, enzyme_out, b);
    return {enzyme::get<0>(g), enzyme::get<1>(g)};
}

//! \f$f'(x)\f$ by forward mode, for \c double \a F(double, A...).  \a F may itself call \c Derivative.
template <auto F, class... A> requires (std::same_as<A,double> && ...) && Takes<F,double,double,A...> double ForwardDerivative(double x, A... c)
{
    static_assert(sizeof...(A)<=1, "ForwardDerivative: at most one constant argument");
    if constexpr (sizeof...(A)==0) return __enzyme_fwddiff<double>(reinterpret_cast<void*>(F), enzyme_dup, x, 1.0);
    else                           return __enzyme_fwddiff<double>(reinterpret_cast<void*>(F), enzyme_dup, x, 1.0, enzyme_const, c...);
}
//! \f$\partial f/\partial a\f$ (\a I = 0) or \f$\partial f/\partial b\f$ (\a I = 1) by forward mode, for \c double \a F(double a, double b).  \a F may itself call \c Gradient2.
template <auto F, int I> requires Takes<F,double,double,double> double ForwardPartial(double a, double b)
{
    static_assert(I==0 || I==1, "ForwardPartial: the argument is 0 or 1");
    if constexpr (I==0) return __enzyme_fwddiff<double>(reinterpret_cast<void*>(F), enzyme_dup, a, 1.0, enzyme_const, b);
    else                return __enzyme_fwddiff<double>(reinterpret_cast<void*>(F), enzyme_const, a, enzyme_dup, b, 1.0);
}

//! \name Reverse mode on arrays
//! The function takes the \c value of each active array in turn, then a pointer to its constant context \a c.
//!@{
//! For \c double \a F(const double* x, const C* c).
template <auto F, class X, class C> requires Takes<F,double,X*,const C*>
void ReverseInto(Active<X> x, const C& c)
{
    __enzyme_autodiff<void>(reinterpret_cast<void*>(F), enzyme_dup, x.value, x.d, enzyme_const, ContextPointer<F>(&c));
}
//! For \c void \a F(const double* x, double* y, const C* c).
template <auto F, class X, class Y, class C> requires Takes<F,void,X*,Y*,const C*>
void ReverseInto(Active<X> x, Active<Y> y, const C& c)
{
    __enzyme_autodiff<void>(reinterpret_cast<void*>(F), enzyme_dup, x.value, x.d, enzyme_dup, y.value, y.d, enzyme_const, ContextPointer<F>(&c));
}
//! For \c void \a F(const double* x, double* y, const double* z, const double* u, const C* c): four active arrays, any of which may be written.
template <auto F, class X, class Y, class Z, class U, class C> requires Takes<F,void,X*,Y*,Z*,U*,const C*>
void ReverseInto(Active<X> x, Active<Y> y, Active<Z> z, Active<U> u, const C& c)
{
    __enzyme_autodiff<void>(reinterpret_cast<void*>(F), enzyme_dup, x.value, x.d, enzyme_dup, y.value, y.d, enzyme_dup, z.value, z.d, enzyme_dup, u.value, u.d,
                            enzyme_const, ContextPointer<F>(&c));
}
//!@}

//! Forward mode, for \c void \a F(const double* x, double* y, const C* c): the outputs \a y and their change along \a x.d.  \a F may itself call \c ReverseInto.
template <auto F, class X, class Y, class C> requires Takes<F,void,X*,Y*,const C*>
void ForwardInto(Active<X> x, Active<Y> y, const C& c)
{
    __enzyme_fwddiff<void>(reinterpret_cast<void*>(F), enzyme_dup, x.value, x.d, enzyme_dup, y.value, y.d, enzyme_const, ContextPointer<F>(&c));
}
//! Forward mode along three directions in one pass, for \c void \a F(const double* x, double* y, double* z, const C* c) with array lengths \a nx, \a ny, \a nz.
//! Each \c d holds three arrays of its length, one direction after another.
template <auto F, class X, class Y, class Z, class C> requires Takes<F,void,X*,Y*,Z*,const C*>
void ForwardInto3(Active<X> x, size_t nx, Active<Y> y, size_t ny, Active<Z> z, size_t nz, const C& c)
{
    __enzyme_fwddiff<void>(reinterpret_cast<void*>(F), enzyme_width, size_t(3),   // enzyme_dupv's integer: the bytes from one direction's array to the next
                           enzyme_dupv, nx*sizeof(double), x.value, x.d,
                           enzyme_dupv, ny*sizeof(double), y.value, y.d,
                           enzyme_dupv, nz*sizeof(double), z.value, z.d,
                           enzyme_const, ContextPointer<F>(&c));
}

} // namespace qchem::AD
