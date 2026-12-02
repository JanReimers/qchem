// File: Hamiltonian/Imp/Dispersion_absent.C  qchem.Hamiltonian.Dispersion WITHOUT simple-dftd3 (CMake compiles this unit when the
// shared prefix has no simple-dftd3; Dispersion_dftd3.C otherwise).  Every evaluation is REFUSED by name with the fix, never skipped
// (lane G's ruling 2026-12-02: a D3 term with the library absent is an Outcome refusal, "-- To fix this, please run scripts/deps-install").
module qchem.Hamiltonian.Dispersion;
import std;

namespace qchem::Hamiltonian
{
    namespace
    {
        const std::string kWhy="the D3 dispersion correction needs simple-dftd3, which this build did not find in the shared dependency prefix "
                               "-- To fix this, please run scripts/deps-install and reconfigure";
    }
    bool D3Available() {return false;}
    std::string D3Unavailable() {return kWhy;}
    Outcome<D3Result,std::string> EvaluateD3AtRadius(const D3Geometry&, const D3Params&, double, double, D3Radius)
    {return Outcome<D3Result,std::string>::Fail(kWhy);}
    Outcome<D3Result,std::string> EvaluateD3LibraryParams(const D3Geometry&, const std::string&, bool, double, double, D3Radius)
    {return Outcome<D3Result,std::string>::Fail(kWhy);}
}
