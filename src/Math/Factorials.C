// File: Factorials.C  The compile-time factorial table and its checked runtime lookup.
//
// Built at COMPILE time by a constexpr function: no runtime initialisation pass, no static-initialisation order, no mutable global.  (The
// double-factorial and 2^n tables had no client and were removed, qcMath review M4.  A raw Fact[n] past the end reads garbage in Release: the
// Hermite3 failure mode, CLAUDE.md "Where to check".)

//! \brief qchem.Factorials: \f$n!\f$ for \f$0\le n\le19\f$, from a table built by the compiler.
//! \ingroup qcMath
//!
//! Use \c Factorial(n).  It checks \a n, which costs one comparison.
//!
//! \par The table itself
//! \c Fact[n] does not check anything, and past the end it reads garbage.  It is for an inner loop whose largest index is known: check that index once,
//! before the loop, or with a \c static_assert against \c NMax.
//!
//! \anchor Factorials_usage
//! \par Usage
//! \include Math/examples/Factorials.C
export module qchem.Factorials;
import std.compat;

export namespace qchem
{
    inline constexpr int NMax=19;   //!< the largest \f$n\f$ in the table: enough for the integrals of f orbitals

    namespace detail
    {
        constexpr std::array<double,NMax+1> MakeFact()
        {
            std::array<double,NMax+1> a{};
            a[0]=1.0;
            for (int n=1; n<=NMax; n++) a[n]=a[n-1]*n;
            return a;
        }
    }

    inline constexpr std::array<double,NMax+1> Fact =detail::MakeFact();   //!< \f$n!\f$ at index \f$n\f$, unchecked

    //! \f$n!\f$.  Throws \c std::out_of_range unless \f$0\le n\le\f$ \c NMax.
    constexpr double Factorial(int n)
    {
        if (n<0 || n>NMax)
            throw std::out_of_range("qchem::Factorial: n="+std::to_string(n)+" outside the table [0,"+std::to_string(NMax)+"]");
        return Fact[n];
    }
}
