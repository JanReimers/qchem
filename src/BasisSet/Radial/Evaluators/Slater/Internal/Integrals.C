// File: BasisSet/Radial/Evaluators/Slater/Internal/Integrals.C   Slater radial integral functions.
//! \file BasisSet/Radial/Evaluators/Slater/Internal/Integrals.C
//! \brief Slater radial integral functions.
//! \ingroup qcRadial_BS
export module qchem.BasisSet.Radial.Evaluators.Slater.Internal.Integrals; 
import std.compat;
import qchem.Constants;   // Fourπ
import qchem.Factorials;   // Factorial

export namespace qchem::Slater
{
//##############################################################################
//      /
//  4Pi |  r^l exp(-a*r) r^2 dr
//     /
inline double Integral(double a, int l)
{
    return Fourπ* qchem::Factorial(l+2)/pow(a,l+3);   // Factorial throws for l+2 outside [0,MaxFactorial] (l<-2, or a large power-m fit)
}

//--------------------------------------------------------------------
//
//  1/sqrt(<a|a>)
//
inline double Norm(double a, int n)
{
    return 1.0/sqrt(Slater::Integral(2*a,2*n-2));
}

} //namespace

