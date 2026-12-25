// File: WaveFunction/Factory.H  Create wavefunctions.
//! \file WaveFunction/Factory.C
//! \brief Create wavefunctions.
//! \ingroup qcWaveFunction
module;
export module qchem.WaveFunction.Factory;
import qchem.WaveFunction.Types;
export import qchem.SCFAccelerator;
export import qchem.WaveFunction.SCF;
export import qchem.Hamiltonian;
export import qchem.ElectronConfiguration;
export import qchem.LASolver.Blocked;   // Blocked_LASolver: the run's solvers, which the caller builds, owns and lends (ruling Q4 2026-12-14)
export import qchem.ChargeDensity.Factory;   // DensityMaker: the facade builds the WF with its setup's maker

export namespace qchem::WaveFunction
{
    //! \brief Build the wave function for a run, polarized or not as \a h's spin group says.  \a T, the matrix element type, is deduced.
    //! \param h the Hamiltonian.
    //! \param bs the orbital basis.
    //! \param ec the electron configuration.
    //! \param acc the SCF accelerator.
    //! \param maker the run's density maker (its setup's resolved rho route; group E).
    //! \param frames the RUN's solvers on \a bs, one per spatial block, under the run's ortho choice: the caller builds and owns them
    //!        (user ruling Q4 2026-12-14, "calculation builds it and owns it") and they must outlive the wave function.
    template <class T> tSCFWaveFunction<T>* Factory(
            const qchem::Hamiltonian::tHamiltonian<T>*,
            const tbs_t<T>* bs,
            const ElectronConfiguration* ec,
            SCFAccelerators::SCFAccelerator* acc,
            const ChargeDensity::DensityMaker& maker,
            const Blocked_LASolver& frames
        );
}

