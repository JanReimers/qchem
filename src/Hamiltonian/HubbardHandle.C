// File: Hamiltonian/HubbardHandle.C  The run's handle on its +U term: the projectors (read), the writes, and ACBN0's estimator.
//! \file Hamiltonian/HubbardHandle.C
//! \brief The run's handle on its +U term: the projectors (read), the writes, and ACBN0's estimator.
//! \ingroup qcHamiltonian
//
// WHY A HANDLE, NOT HUB ACCESSORS (user ruling 2026-12-12, via the controller: "I agree on the factory returns the Hamiltonian plus an
// optional HubbardHandle. I think the same pattern applies to MakeACBN0Estimator.").  The +U capabilities were three accessors on the
// tier-1 tHamiltonian hub (GetHubbardChannels, GetHubbardUTarget, MakeACBN0Estimator), each a cross-cast over the terms that returned a
// raw pointer into the Hamiltonian, so a caller had to keep the Hamiltonian alive while it used one.  Now the FACTORY that builds the
// +U term hands the calculation this record beside the Hamiltonian; its shared_ptrs CO-OWN the term (aliasing pointers onto one object),
// so the handle is safe on its own, and the hub knows nothing of +U.
//
// STRUCTURE-NEUTRAL: any Calculation may hold one (the solid today; molecular DFT+U later), and it is EMPTY (std::nullopt where it is
// held) when the run has no +U term.
export module qchem.Hamiltonian.HubbardHandle;
import std.compat;
export import qchem.Hamiltonian.HubbardChannels;    // the +U projectors a linear response perturbs and measures (read)
export import qchem.Hamiltonian.HubbardUTarget;     // what a U estimator does TO the term (U, alpha, freeze)
export import qchem.Hamiltonian.HubbardEstimator;   // ACBN0Estimator

export namespace qchem::Hamiltonian
{

//! \brief The run's +U term, through its public faces.  All three co-own the ONE term the factory built.
struct HubbardHandle
{
    std::shared_ptr<const HubbardChannels> channels;   //!< the projectors and occupations (a read)
    std::shared_ptr<HubbardUTarget>        target;     //!< the writes: U per slot, alpha, the occupation freeze
    //! A FRESH ACBN0 estimator per call: ACBN0 is fed per pass (Accumulate), so it is never shared.  Each one co-owns the term too.
    //! The argument is the renormalisation (a model choice the caller states; the library holds no default).
    std::function<std::unique_ptr<ACBN0Estimator>(ACBN0Occupancy)> makeACBN0;
};

} // namespace
