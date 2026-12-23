// File: CLIapps/Oracle/Imp/Oracle.C  See the interface.
module qchem.Oracle;
import std.compat;
import qchem.PeriodicTable;   // thePeriodicTable(): the reference energies
import qchem.FormatGuard;       // FormatGuard: put std::cout's precision back after the line

namespace qchem
{
double RelativeError(double E, double Eref, bool quiet)
{
    const double error = (Eref - E) / Eref;
    if (!quiet)
    {
        qchem::FormatGuard keep(std::cout);
        std::cout.precision(9);
        std::cout << "E relative error=" << error * 100.0 << "%, ";
        std::cout.precision(2);
        if (std::fabs(error) > 1e-7)       std::cout << error * 1e6  << "(ppm)" << std::endl;
        else if (std::fabs(error) > 1e-10) std::cout << error * 1e9  << "(ppb)" << std::endl;
        else                               std::cout << error * 1e12 << "(ppt)" << std::endl;
    }
    return error;
}

double RelativeHFError (double E, int Z, bool quiet) {return RelativeError(E, thePeriodicTable().GetEnergyHF (Z), quiet);}
double RelativeDFTError(double E, int Z, bool quiet) {return RelativeError(E, thePeriodicTable().GetEnergyDFT(Z), quiet);}
double RelativeDHFError(double E, int Z, bool quiet) {return RelativeError(E, thePeriodicTable().GetEnergyDHF(Z), quiet);}
}
