// File: Math/Constants.cpp  Some commonly used math and physics constants.
//
// constexpr (CLAUDE.md: a constant is constexpr, not a dynamically initialised const; qcMath review M9).  The values are the SAME
// doubles as before: Pi is M_PI, and Pi12 is the correctly rounded sqrt(pi) written as a hex literal (std::sqrt is not constexpr
// before C++26), so every product below rounds exactly as the old runtime initialisers did.  UTMath's Constants test checks each
// against its old runtime expression, bit for bit.
export module qchem.Constants;
import std.compat;

export 
{
    constexpr double  Pi   = std::numbers::pi;          // == M_PI
    constexpr double  Pi12 = 0x1.c5bf891b4ef6ap+0;      // sqrt(pi), correctly rounded: == std::sqrt(Pi)
    constexpr double  Pi32 = Pi*Pi12;
    constexpr double  Pi52 = Pi*Pi32;
    constexpr double  FourPi =4*Pi;
    constexpr double  FourPi2=4*4*Pi*Pi;
    constexpr double  c_light = 137.035999084; // speed of light in atomic units, 1/alpha (CODATA 2018; was CODATA 2014 137.035999139)

    constexpr double Square(double x)
    {
        return x*x;
    }
    constexpr double Cube  (double x)
    {
        return x*x*x;
    }

    constexpr double Rad(double d)
    {
        return d/180.0*Pi;
    }
} //export
