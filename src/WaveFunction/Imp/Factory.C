// File: WaveFunction/Factory.C  Create wavefunctions.
module;
import qchem.SCFAccelerator;

module qchem.WaveFunction.Factory;
import std.compat;
import qchem.WaveFunction.Internal.CompositeWF;

namespace qchem::WaveFunction
{

    template <class T> tSCFWaveFunction<T>* Factory(
        const qchem::Hamiltonian::tHamiltonian<T>* h,
        const tbs_t<T>* bs,
        const ElectronConfiguration* ec,
        SCFAccelerators::SCFAccelerator* acc,
        const ChargeDensity::DensityMaker& maker,
        const Blocked_LASolver& frames)
    {
        // ONE wave-function class (V1.37), built under the SAME imposed spin subgroup as the Hamiltonian,
        // for both lineages (SymmetryUpgradePlan §4 tier 4b: a polarized Ham_PW_DFT gets the two-channel
        // Bloch composite just like the molecular path).
        return new tCompositeWF<T>(bs,ec,h->GetSpinGroup(),acc,maker,frames);
    }

    template tSCFWaveFunction<double>* Factory(const qchem::Hamiltonian::tHamiltonian<double>*,
        const tbs_t<double>*, const ElectronConfiguration*, SCFAccelerators::SCFAccelerator*, const ChargeDensity::DensityMaker&,
        const Blocked_LASolver&);
    template tSCFWaveFunction<dcmplx>* Factory(const qchem::Hamiltonian::tHamiltonian<dcmplx>*,
        const tbs_t<dcmplx>*, const ElectronConfiguration*, SCFAccelerators::SCFAccelerator*, const ChargeDensity::DensityMaker&,
        const Blocked_LASolver&);
}


