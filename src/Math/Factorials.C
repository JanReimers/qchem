// File: Factorials.C  Factorials and double factorials, from tables the compiler builds.
//
// Built at COMPILE time by constexpr functions: no runtime initialisation pass, no static-initialisation order, no mutable global.  The factorial table
// stopped at 19 until 2026-12-28, "enough for f orbitals": a 3j symbol of the relativistic path needs (4l+2)!, so 18! for g and 22! for h.  Now it
// stops where double does, and no orbital's l sets it.  The double factorials replace five hand-written copies (the Gaussian norms, R^k).

//! \brief qchem.Factorials: \f$n!=n(n-1)(n-2)\cdots1\f$ and the double factorial \f$n!!=n(n-2)(n-4)\cdots\f$, which stops at 2 or 1.
//! \ingroup qcMath
//!
//! | function | \f$n\f$ | exact up to |
//! |---|---|---|
//! | \c Factorial(n) | 0 to 170 | \f$22!\f$ |
//! | \c DoubleFactorial(n) | -1 to 300 | \f$30!!\f$ |
//!
//! The largest \f$n\f$ is the last whose result a \c double can hold.  Beyond the last column the result is rounded to 16 digits, as any \c double is.  By convention
//! \f$0!=0!!=(-1)!!=1\f$; the last one makes the integral of a Gaussian, \f$(2l-1)!!\f$ times a power, right for \f$l=0\f$ too.
//!
//! Both read a table that the compiler built, and both check \a n, which costs one comparison.
//!
//! \par The table itself
//! \c Fact[n] does not check anything, and past the end it reads garbage.  It is for an inner loop whose largest index is known: check that index once,
//! before the loop, or with a \c static_assert against \c MaxFactorial.
//!
//! \anchor Factorials_usage
//! \par Usage
//! \include Math/examples/Factorials.C
export module qchem.Factorials;
import std.compat;

export namespace qchem
{
    inline constexpr int MaxFactorial=170;         //!< the largest \f$n\f$ whose \f$n!\f$ a \c double can hold
    inline constexpr int MaxDoubleFactorial=300;   //!< the largest \f$n\f$ whose \f$n!!\f$ a \c double can hold

    namespace detail
    {
        constexpr std::array<double,MaxFactorial+1> MakeFact()
        {
            std::array<double,MaxFactorial+1> a{};
            a[0]=1.0;
            for (int n=1; n<=MaxFactorial; n++) a[n]=a[n-1]*n;
            return a;
        }
        //! \f$n!!\f$ at index \f$n+1\f$, for \f$n\ge-1\f$.
        constexpr std::array<double,MaxDoubleFactorial+2> MakeDoubleFact()
        {
            std::array<double,MaxDoubleFactorial+2> a{};
            a[0]=a[1]=1.0;
            for (int n=1; n<=MaxDoubleFactorial; n++) a[n+1]=a[n-1]*n;
            return a;
        }
        inline constexpr std::array<double,MaxDoubleFactorial+2> DoubleFact=MakeDoubleFact();
    }

    inline constexpr std::array<double,MaxFactorial+1> Fact =detail::MakeFact();   //!< \f$n!\f$ at index \f$n\f$, unchecked

    //! \f$n!\f$.  Throws \c std::out_of_range unless \f$0\le n\le\f$ \c MaxFactorial.
    constexpr double Factorial(int n)
    {
        if (n<0 || n>MaxFactorial)
            throw std::out_of_range("qchem::Factorial: n="+std::to_string(n)+" outside the table [0,"+std::to_string(MaxFactorial)+"]");
        return Fact[n];
    }

    //! \f$n!!\f$.  Throws \c std::out_of_range unless \f$-1\le n\le\f$ \c MaxDoubleFactorial.
    constexpr double DoubleFactorial(int n)
    {
        if (n<-1 || n>MaxDoubleFactorial)
            throw std::out_of_range("qchem::DoubleFactorial: n="+std::to_string(n)+" outside the table [-1,"+std::to_string(MaxDoubleFactorial)+"]");
        return detail::DoubleFact[n+1];
    }
}
