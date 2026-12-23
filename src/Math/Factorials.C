// File: Factorials.C  The compile-time factorial table and its checked runtime lookup.
//! \file Math/Factorials.C
//! \brief The compile-time factorial table and its checked runtime lookup.
//! \ingroup qcMath
module;

export module qchem.Factorials;
import std.compat;   // std as a module; std.compat because the code uses ::size_t, ::abs

// These are pure integer/double recurrences of fixed size, so they are built at COMPILE time by constexpr
// functions and exposed as immutable constants -- no runtime "Initializing..." pass, no forced static-init-
// before-main hack, no mutable globals.  Index range is [0,NMax].  (The double-factorial and 2^n tables had no client
// and were removed, qcMath review M4.)
export namespace qchem
{
    inline constexpr int NMax=19; //Should enable up to f orbitals.

    namespace detail
    {
        constexpr std::array<double,NMax+1> MakeFact()    //!< n!  : 1,1,2,6,24,...
        {
            std::array<double,NMax+1> a{};
            a[0]=1.0;
            for (int n=1; n<=NMax; n++) a[n]=a[n-1]*n;
            return a;
        }
    }

    //! Factorials n! lookup table, n in [0,NMax].  For a hot loop whose index range is fixed at COMPILE time (guard it with a
    //! static_assert on Fact.size(), as Wigner3j does) or checked once at its entry.  Anything else asks Factorial(n).
    inline constexpr std::array<double,NMax+1> Fact =detail::MakeFact();

    //! \f$n!\f$ for a RUNTIME \a n: checks \a n against the table and THROWS outside [0,NMax] (a raw Fact[n] past the end reads
    //! garbage in Release -- the Hermite3 failure mode, CLAUDE.md "Where to check").  One compare per call.
    constexpr double Factorial(int n)
    {
        if (n<0 || n>NMax)
            throw std::out_of_range("qchem::Factorial: n="+std::to_string(n)+" outside the table [0,"+std::to_string(NMax)+"]");
        return Fact[n];
    }
}
