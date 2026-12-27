// File: Math/intpow.C  Integer powers of a double.
//
// Why not std::pow, or a library's own integer power (measured 2026-12-27, clang 23, exponents 0..6 at random): ours 9.2 ns, the compiler
// builtin __builtin_powi 9.3, std::pow 12.7, C23's pown (glibc 2.43) 14.4.  The builtin is not standard C++ and does not say what 0^-1 is.

//! \brief qchem.IntPow: \f$x^n\f$ for a \c double \f$x\f$ and an integer \f$n\f$.
//! \ingroup qcMath
//!
//! \par Does C++ really not have this?
//! Not as a separate function.  \c std::pow(x,n) accepts an integer, but since C++11 it converts \a n to \c double and calls the general
//! \f$x^y\f$, which must be ready for \f$y=0.5\f$.  The C language gained a true integer power, \c pown, in its 2023 standard; C++23 does not include it.
//! These functions multiply, and for the small powers of a basis function (\f$n\le4\f$) the compiler puts the multiplications straight into the loop.
//!
//! \par Which one
//! \c intpow takes any integer, also a negative one.  \c uintpow takes only \f$n\ge0\f$, and is the one for inner loops.
//!
//! \anchor IntPow_usage
//! \par Usage
//! \include Math/examples/IntPow.C
export module qchem.IntPow;
import std.compat;

// The n>4 tail of uintpow: binary powering, RECURSIVE.  Split out so that uintpow itself is NON-recursive and therefore INLINABLE -- clang
// will not inline a self-recursive function, and uintpow sits three deep in the collocation kernel's innermost loop (perf 2026-08-26: 7.3% of
// the uncached GPW box walk, half of it in the @plt stub).  Associations are those of the original single function, so every value is bit-identical.
export inline double uintpow_tail(double x, unsigned int n)
{
    if (n==1) return x;
    if (n==2) return x*x;
    if (n==3) return x*x*x;
    if (n==4) return (x*x)*(x*x);
    const double ret=uintpow_tail(x,n/2);
    return n%2 ? x*ret*ret : ret*ret;
}

export
{
    //! \f$x^n\f$ for \f$n\ge0\f$, by multiplication.  \f$x^0=1\f$ for every \f$x\f$, zero included.
    inline double uintpow(double x, unsigned int n)
    {
        if (n==0) return 1.0;
        if (x==0) return 0.0;
        if (n==1) return x;
        if (n==2) return x*x;
        if (n==3) return x*x*x;
        if (n==4) return (x*x)*(x*x);
        return uintpow_tail(x,n);
    }

    //! \f$x^n\f$ for any integer \f$n\f$; a negative power is a power of \f$1/x\f$.  Throws \c std::domain_error for \f$0^n\f$ with \f$n<0\f$.
    inline double intpow(double x, int n)
    {
        if (n==0) return 1.0;
        if (x==0.0)
        {
            if (n<0) throw std::domain_error("intpow: 0 raised to a negative power is a division by zero.");
            return 0.0;
        }
        return uintpow(n>0 ? x : 1.0/x, std::abs(n));
    }
} //export block
