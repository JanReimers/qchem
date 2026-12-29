// File: Orbital_QNs.C  Encapsulate and sort a group of QNs associated with Atom/Molecule/LAttice orbitals.

//! \brief qchem.Symmetry.Orbital: the name of one level: its block, its spin, and its number within the block.
//! \ingroup qcSymmetry
//!
//! \anchor SymmetryOrbital_usage
//! \par Usage
//! \include Symmetry/examples/Orbital.C
export module qchem.Symmetry.Orbital;
import std.compat;
export import qchem.Symmetry.Irrep;
export import qchem.Types;

namespace qchem {

//! \brief The name of one level: a block (\c Irrep, spin included) and the number \a n of the level in it.
//!
//! Levels sort by block, then by \a n, which has no upper limit.  The degeneracy is the block's.
// WHY NOT ONE PACKED NUMBER: the key was Irrep*300+(n-1) until 2026-11-12, behind an assert.  A plane-wave block with more than 300 bands
// then gave (block I, n 301) the key of (block I+1, n 1), and the level table paired the wrong levels in Release.
export struct Orbital_QNs
    : public Irrep
{
    Orbital_QNs() : Irrep(), n(0) {};
    Orbital_QNs(size_t n, Spin ms,const sym_t& sym);
    Orbital_QNs(size_t n, const Irrep&);
    ~Orbital_QNs();

    //! By block, then by \a n.  Seen as two \c Irrep, two levels compare by block alone.
    friend bool operator<(const Orbital_QNs& a, const Orbital_QNs& b)
    {
        const auto block=Compare(static_cast<const Irrep&>(a), static_cast<const Irrep&>(b));   // the index space too: two meshes' levels are two keys
        return block!=0 ? block<0 : a.n<b.n;
    }
    //size_t GetDegeneracy() const; //inherited from Irrep unchanged

    virtual std::string Label() const override;   //!< the principal number, then the irrep's label: "2p↑"

    size_t  n;                                  //!< principal quantum number of this symmetry block
};
} // namespace qchem