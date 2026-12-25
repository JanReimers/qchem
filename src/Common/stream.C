// File: Common/stream.C  Make classes streamable with op<<.
//! \file Common/stream.C
//! \brief qchem.Streamable: a data-free face, \c Write(std::ostream&), and the \c operator<< that calls it.

//! \brief qchem.Streamable: the data-free \c Write(std::ostream&) face and its \c operator<<.  RETIRING: derive no new face from it.
//! \ingroup qcCommon
//!
//! \anchor Streamable_usage
//! \par Usage (existing faces only)
//! \code
//! import qchem.Streamable;
//! std::cout << *basisSet << "\n";   // calls basisSet->Write(std::cout)
//! \endcode
//!
//! \par Design
//! About 20 abstract faces derive from it (the Hamiltonian term faces, BasisSet, IrrepBasisSet, Orbitals, Structure, the lattices,
//! Symmetry, Irrep, the evaluators, the XC functionals), so an object can be printed for a test or while debugging.  It is RETIRED as
//! the Reporting split's last step (user 2026-12-22: "I think it has mostly been eclipsed by the Report concept" ... "Yes, retire it as
//! the last step"; doc/ReportingSplitDesign.md R7): an object shows itself through the run report.  Do not derive new faces from it.
export module qchem.Streamable;
import std.compat;

namespace qchem {
//! \brief The face behind \c operator<<: a class that implements \c Write can be streamed.  RETIRING: derive no new face from it.
//!
//! \ref Streamable_usage "Sample"
export class Streamable
{
public: 
    virtual ~Streamable() {};
    virtual std::ostream& Write(std::ostream&) const=0;   //!< print this object; returns the stream
};

//! Stream any \c Streamable through its \c Write.
export inline std::ostream& operator<<(std::ostream& os, const Streamable& o)
{
    return o.Write(os);
}
} // namespace qchem