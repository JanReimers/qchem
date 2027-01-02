// File: AutoDiff/Enzyme.C  Enzyme's entry points behind types: the one place that hands Enzyme an untyped function pointer.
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

//! \brief qchem.AutoDiff.Enzyme: exact derivatives of ordinary functions, made by the compiler.
//! \ingroup qcAutoDiff
//!
//! [Enzyme](https://enzyme.mit.edu) is a plugin for the compiler.  You write a function on plain numbers, the energy of some atoms for example, and ask for its gradient:
//! \snippet AutoDiff/examples/Enzyme.C gradient
//! While that line is compiled, Enzyme finds \c Energy, reads its instructions, applies the chain rule to each of them, and so writes a second function, the
//! gradient, which the line then calls.  You never see that function.  It is exact to rounding: no step size, no finite difference.  All of this is done before the
//! program runs: the running program calls a function like any other.
//!
//! | write | and get |
//! |---|---|
//! | `Gradient<F>(x)` | \f$f'(x)\f$ |
//! | `Gradient<F>(x, y, ...)` | \f$(\partial f/\partial x,\;\partial f/\partial y,\;\dots)\f$, of a function of a few numbers |
//! | `Gradient<F>(Active{x, dfdx}, c)` | \f$\partial f/\partial x_i\f$ for every element of an array, ADDED to \c dfdx |
//! | `Partial<F, I>(x, y, ...)` | the one derivative with respect to argument number \a I (from 0), the others held constant |
//! | `DirectionalDerivative<F>(Active{x, dx}, Active{y, dy}, c)` | how the output array \c y changes when \c x moves along \c dx |
//!
//! There is one name for the gradient, whatever the number of variables: the compiler counts the arguments.  For a second derivative, take \c Partial or
//! \c DirectionalDerivative of a function that calls \c Gradient.
//!
//! \par What you do
//! 1. Write the function: ordinary code on \c double and arrays of \c double.  Nothing in it says that it will be differentiated.
//! 2. Ask for the derivative with one of the lines above, in the same file.
//! 3. Name that file in \c qchem_enzyme_sources in its \c CMakeLists.txt, so that it is compiled with the plugin.  If you forget, the program does not link.
//! 4. Write a test that compares the derivative with a finite difference.
//!
//! \par What the file must contain
//! - The whole body of the function, and of every function that it calls: written in this file, or \c inline in a module that it imports.  Enzyme cannot read what the
//!   compiler does not see here, so a virtual function will not do.  The standard functions, \c exp and its like, it knows.
//! - Every variable that you differentiate with respect to as an argument of its own, an \c Active array or a number.  What the function reads through the constants \c c
//!   counts as constant.  <b>If a variable reaches the function that way, its part of the derivative is silently missing</b>, which is what the test is for.
//!
//! \section AutoDiffEnzyme_modes Forward and reverse
//! You do not need these two words to use the module, but you will meet them wherever automatic differentiation is discussed.  They have nothing to do with forward and
//! backward finite differences.  They are the two ends from which one can work through the chain rule.
//!
//! A program is a chain of steps, \f$\mathbf{y}=\mathbf{f}_3(\mathbf{f}_2(\mathbf{f}_1(\mathbf{x})))\f$, and its derivative is the product of their Jacobian matrices,
//! \f$J=J_3J_2J_1\f$.  Nobody wants that whole product.  One wants it times a vector, and the vector can stand at either end:
//!
//! | | works out | in the order | one pass gives |
//! |---|---|---|---|
//! | forward | \f$J\,\mathbf{v}=J_3(J_2(J_1\mathbf{v}))\f$ | of the program: inputs first | the change of every output, when the inputs move along \f$\mathbf{v}\f$: a directional derivative |
//! | reverse | \f$J^T\mathbf{w}=J_1^T(J_2^T(J_3^T\mathbf{w}))\f$ | backwards: outputs first | the gradient, with respect to every input, of the one number \f$\mathbf{w}\cdot\mathbf{y}\f$ |
//!
//! So reverse takes a vector too, but on the side of the outputs: a weight for each.  With one output, an energy, the weight is 1 and the result is the plain gradient.
//!
//! The choice changes the cost, not the answer.  The gradient of one energy with respect to 300 coordinates takes 300 forward passes, one along each axis, or one reverse
//! pass, which costs a few evaluations of the energy.  The price of the reverse pass is memory: it needs the values of the intermediate steps in the opposite order,
//! so it has to keep them.  \c Gradient works in reverse.  \c Partial and \c DirectionalDerivative work forward, because Enzyme can take a forward derivative of a
//! reverse one.
//!
//! \anchor AutoDiffEnzyme_usage
//! \par Usage
//! \include AutoDiff/examples/Enzyme.C
export module qchem.AutoDiff.Enzyme;
import std.compat;

export namespace qchem::AutoDiff
{

//! \brief An array to differentiate with respect to (or an output array), and beside it an array of the same length for its derivative.
//!
//! In a \c Gradient, \c d is \f$\partial f/\partial(\mathtt{value})\f$, and the derivative is ADDED to what is there.  For an array that the function writes, \c d goes in as
//! the weight of each output, and comes back changed.  In a \c DirectionalDerivative, \c d is the change of \c value along the direction.
template <class T> requires std::same_as<std::remove_const_t<T>,double> struct Active
{
    T*      value;
    double* d;
};
template <class T> Active(T*, double*) -> Active<T>;

//! \cond INTERNAL  (the checks and helpers of the templates below)
// Enzyme sees only an address, so a function with other arguments would compile and read garbage.  Each template checks the signature first.  Enzyme also converts nothing:
// so an argument is exactly a double or a pointer to double (Active, and the constraint on A), and the context is converted here to the pointer the function takes.
template <auto F, class R, class... Args> concept Takes = std::is_invocable_r_v<R, decltype(F), Args...>;
template <class R, class... Args> auto LastParameter(R(*)(Args...)) -> std::tuple_element_t<sizeof...(Args)-1, std::tuple<Args...>>;
template <auto F> using ContextPointer = decltype(LastParameter(F));   // of F(..., const C* c)
template <class... A> concept Numbers = sizeof...(A)>0 && (std::same_as<A,double> && ...);
// F with every argument held at x[], but for number I, which is t.
template <auto F, size_t I, size_t N> double AtArgument(double t, const double* x)
{
    return [&]<size_t... J>(std::index_sequence<J...>) {return F((J==I ? t : x[J])...);}(std::make_index_sequence<N>());
}
//! \endcond

//! \name The gradient
//!@{

//! \brief Of a function of numbers, \c double \a F(double, ...): \f$f'(x)\f$ for one, as a \c double; \f$(\partial f/\partial x,\;\partial f/\partial y,\;\dots)\f$ for more, as a
//! \c std::array.
template <auto F, class... A> requires Numbers<A...> && Takes<F,double,A...> auto Gradient(A... x)
{
    constexpr size_t N=sizeof...(A);
    if constexpr (N==1) return __enzyme_autodiff<double>(reinterpret_cast<void*>(F), x...);
    else   // no marker: a double is "enzyme_out" by default, one more number in the returned tuple
        return [&]<size_t... I>(const auto& g, std::index_sequence<I...>) {return std::array<double,N>{enzyme::get<I>(g)...};}
               (__enzyme_autodiff<enzyme::tuple<A...>>(reinterpret_cast<void*>(F), x...), std::make_index_sequence<N>());
}
//! \brief Of a function of an array, \c double \a F(const double* x, const C* c): every \f$\partial f/\partial x_i\f$ is added to \a x.d.
template <auto F, class X, class C> requires Takes<F,double,X*,const C*>
void Gradient(Active<X> x, const C& c)
{
    __enzyme_autodiff<void>(reinterpret_cast<void*>(F), enzyme_dup, x.value, x.d, enzyme_const, ContextPointer<F>(&c));
}
//! \brief Of a weighted sum of outputs, \f$\sum_j w_j\,y_j(\mathbf{x})\f$, for \c void \a F(const double* x, double* y, const C* c).
//!
//! \a y.d holds the weights \f$w_j\f$ when the call starts, and is used up.
template <auto F, class X, class Y, class C> requires Takes<F,void,X*,Y*,const C*>
void Gradient(Active<X> x, Active<Y> y, const C& c)
{
    __enzyme_autodiff<void>(reinterpret_cast<void*>(F), enzyme_dup, x.value, x.d, enzyme_dup, y.value, y.d, enzyme_const, ContextPointer<F>(&c));
}
//! \brief The same with three arrays, for \c void \a F(const double* x, double* y, const double* z, const C* c).  Any of them may be an output.
template <auto F, class X, class Y, class Z, class C> requires Takes<F,void,X*,Y*,Z*,const C*>
void Gradient(Active<X> x, Active<Y> y, Active<Z> z, const C& c)
{
    __enzyme_autodiff<void>(reinterpret_cast<void*>(F), enzyme_dup, x.value, x.d, enzyme_dup, y.value, y.d, enzyme_dup, z.value, z.d, enzyme_const, ContextPointer<F>(&c));
}
//! \brief The same with four arrays, for \c void \a F(const double* x, double* y, const double* z, const double* u, const C* c).  Any of them may be an output.
template <auto F, class X, class Y, class Z, class U, class C> requires Takes<F,void,X*,Y*,Z*,U*,const C*>
void Gradient(Active<X> x, Active<Y> y, Active<Z> z, Active<U> u, const C& c)
{
    __enzyme_autodiff<void>(reinterpret_cast<void*>(F), enzyme_dup, x.value, x.d, enzyme_dup, y.value, y.d, enzyme_dup, z.value, z.d, enzyme_dup, u.value, u.d,
                            enzyme_const, ContextPointer<F>(&c));
}
//!@}

//! \brief \f$\partial f/\partial x_I\f$ of a function of numbers, \c double \a F(double, ...), the other numbers held constant.  \a F may itself call \c Gradient.
template <auto F, size_t I, class... A> requires Numbers<A...> && (I<sizeof...(A)) && Takes<F,double,A...> double Partial(A... x)
{
    const double at[]{x...};
    return __enzyme_fwddiff<double>(reinterpret_cast<void*>(AtArgument<F,I,sizeof...(A)>), enzyme_dup, at[I], 1.0, enzyme_const, static_cast<const double*>(at));
}

//! \name Along a direction
//!@{

//! \brief \f$\sum_i\mathtt{x.d}_i\,\partial y_j/\partial x_i\f$ for every output \f$j\f$, for \c void \a F(const double* x, double* y, const C* c).  \a F may itself call
//! \c Gradient: the result is then the matrix of second derivatives times the direction.
//!
//! \a y.value receives the outputs and \a y.d their derivatives.
template <auto F, class X, class Y, class C> requires Takes<F,void,X*,Y*,const C*>
void DirectionalDerivative(Active<X> x, Active<Y> y, const C& c)
{
    __enzyme_fwddiff<void>(reinterpret_cast<void*>(F), enzyme_dup, x.value, x.d, enzyme_dup, y.value, y.d, enzyme_const, ContextPointer<F>(&c));
}
//! \brief The same along \a K directions in one pass, which evaluates \a F once and not \a K times, for \c void \a F(const double* x, double* y, double* z, const C* c).
//!
//! The arrays have the lengths \a nx, \a ny, \a nz.  Each \c d holds \a K arrays of its length, one direction after another.
template <auto F, size_t K, class X, class Y, class Z, class C> requires Takes<F,void,X*,Y*,Z*,const C*>
void DirectionalDerivative(Active<X> x, size_t nx, Active<Y> y, size_t ny, Active<Z> z, size_t nz, const C& c)
{
    __enzyme_fwddiff<void>(reinterpret_cast<void*>(F), enzyme_width, K,   // enzyme_dupv's integer: the bytes from one direction's array to the next
                           enzyme_dupv, nx*sizeof(double), x.value, x.d,
                           enzyme_dupv, ny*sizeof(double), y.value, y.d,
                           enzyme_dupv, nz*sizeof(double), z.value, z.d,
                           enzyme_const, ContextPointer<F>(&c));
}
//!@}

} // namespace qchem::AutoDiff
