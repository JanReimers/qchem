// File: Math/Constants.C  Some commonly used math and physics constants.
//
// constexpr (CLAUDE.md: a constant is constexpr, not a dynamically initialised const; qcMath review M9).  The values are the SAME
// doubles as the runtime initialisers they replaced: Pi is M_PI, and Pi12 is the correctly rounded sqrt(pi) written as a hex literal
// (std::sqrt is not constexpr before C++26).  UTMath's Constants test checks each against its runtime expression, bit for bit.
// c_light was CODATA 2014's 137.035999139 until 2026-12.

//! \brief qchem.Constants: \f$\pi\f$ and its powers, the speed of light, and three one-line functions.
//! \ingroup qcMath
//!
//! Everything here is \c constexpr, and in the global namespace.
//!
//! \anchor Constants_usage
//! \par Usage
//! \include Math/examples/Constants.C
export module qchem.Constants;
import std.compat;

export
{
    constexpr double  Pi   = std::numbers::pi;          //!< \f$\pi\f$
    constexpr double  Pi12 = 0x1.c5bf891b4ef6ap+0;      //!< \f$\pi^{1/2}\f$, correctly rounded
    constexpr double  Pi32 = Pi*Pi12;                   //!< \f$\pi^{3/2}\f$
    constexpr double  Pi52 = Pi*Pi32;                   //!< \f$\pi^{5/2}\f$
    constexpr double  FourPi =4*Pi;                     //!< \f$4\pi\f$
    constexpr double  FourPi2=4*4*Pi*Pi;                //!< \f$(4\pi)^2\f$
    constexpr double  c_light = 137.035999084;          //!< the speed of light in atomic units, \f$1/\alpha\f$ (CODATA 2018)

    constexpr double Square(double x) {return x*x;}               //!< \f$x^2\f$
    constexpr double Cube  (double x) {return x*x*x;}             //!< \f$x^3\f$
    constexpr double Rad   (double degrees) {return degrees/180.0*Pi;}   //!< an angle in degrees, converted to radians
} //export
