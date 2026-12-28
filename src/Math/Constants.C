// File: Math/Constants.C  Some commonly used math and physics constants.
//
// constexpr (CLAUDE.md: a constant is constexpr, not a dynamically initialised const; qcMath review M9).  The names are the Greek letter since
// 2026-12-28 (user), Pi12 ... before.  π12 was std::sqrt(M_PI) until then, the root of the ROUNDED pi, one bit below the double nearest to the root
// of pi; ElectronConfigurations/Imp/Smearing.C kept a constant of its own because of it.  c_light was CODATA 2014's 137.035999139 until 2026-12.

//! \brief qchem.Constants: \f$\pi\f$ and its powers, the speed of light, and three one-line functions.
//! \ingroup qcMath
//!
//! Everything here is \c constexpr, and in the global namespace.  A name such as \c π32 means \f$\pi^{3/2}\f$: a C++ name cannot contain a raised digit or a slash.
//!
//! \anchor Constants_usage
//! \par Usage
//! \include Math/examples/Constants.C
export module qchem.Constants;
import std.compat;

export
{
    constexpr double  π    = std::numbers::pi;           //!< \f$\pi\f$
    constexpr double  π12  = 1.7724538509055160273;     //!< \f$\pi^{1/2}\f$
    constexpr double  π32  = π*π12;                      //!< \f$\pi^{3/2}\f$
    constexpr double  π52  = π*π32;                      //!< \f$\pi^{5/2}\f$
    constexpr double  Fourπ  = 4*π;                      //!< \f$4\pi\f$
    constexpr double  Fourπ2 = 4*4*π*π;                  //!< \f$(4\pi)^2\f$
    constexpr double  c_light = 137.035999084;           //!< the speed of light in atomic units, \f$1/\alpha\f$ (CODATA 2018)

    constexpr double Square(double x) {return x*x;}               //!< \f$x^2\f$
    constexpr double Cube  (double x) {return x*x*x;}             //!< \f$x^3\f$
    constexpr double Rad   (double degrees) {return degrees/180.0*π;}   //!< an angle in degrees, converted to radians
} //export
