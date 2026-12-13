// File: Irrep.C  Combine Symmetry with Spin.
export module qchem.Symmetry.Irrep;
import std.compat;
export import qchem.Symmetry;
export import qchem.Symmetry.Spin;
import qchem.Streamable;

namespace qchem {

//! \brief A spatial \c Symmetry plus a \c Spin -- the second level of the orbital-QN hierarchy
//! (\c Symmetry ⊂ \c Irrep ⊂ \c Orbital_QNs, each adding one quantum number).  Value type: it holds the
//! spin channel \a ms and a polymorphic spatial-symmetry handle \a sym.  Ordered by a combined
//! \c SequenceIndex (spatial index interleaved with spin) so irreps sort/deduplicate; degeneracy folds the
//! spatial degeneracy with the spin degeneracy.
export struct Irrep
    : public virtual Streamable
{
    Irrep() : ms(Spin::None), sym(0) {};
    Irrep(Spin _ms,const sym_t& _sym);
    ~Irrep();

    virtual size_t  SequenceIndex() const;      //!< combined (spatial, spin) ordering key

    friend bool operator<(const Irrep& a, const Irrep& b)
    {
        return a.SequenceIndex()<b.SequenceIndex();
    }
    virtual size_t GetDegeneracy() const;       //!< spatial degeneracy times the spin degeneracy

    std::ostream& Write(std::ostream&) const;   //!< the CONSOLE form: an unpolarized block prints a blank where the spin arrow goes (column alignment)
    //! The REPORT form: the spatial label, plus the spin arrow when there is a spin -- never padded (lane G 2026-12-03: "No Symmetry "
    //! reached basis.usage, now scf.basisUsage.usage, with its console blank).  What a reader joins on (scf.basisUsage.usage to basis.functions).
    std::string   Label() const;

    Spin  ms;                                   //!< spin channel (Up/Down/None)
    sym_t sym;                                  //!< spatial symmetry (polymorphic \c Symmetry handle)

    static const size_t ms_max;                 //!< spin radix used to combine spin into \c SequenceIndex
};

//! \brief THE KEY OF A SPIN-FREE BLOCKED MATRIX: a basis block's SPATIAL symmetry alone (user ruling Q5, 2026-12-13, on lane B's
//! BasisSet design note: "I agree with your recommendations for Q{4,5,6}").
//!
//! The overlap, kinetic and nuclear matrices do not depend on spin (the user, Q3: "the basis functions don't change with spin, so why
//! Overlap() spin dependent?"), so they hold ONE block per spatial symmetry.  Keying them by \c Irrep(Spin::None, sym) would give them
//! the same keys as an UNPOLARIZED density, and then nothing could tell "spin-free, meets every spin" from "unpolarized, meets only
//! None".  As a key TYPE, spin-freeness is part of the matrix's type: \c tBlockedMatrix<T,SpatialIrrep> cannot be indexed by an
//! \c Irrep at all, and the mixed \c Tr(D, S) is the one place a density block {ms, Γ} meets its spatial block Γ.  A per-block client
//! indexes with its basis block's OWN symmetry (\c SpatialIrrep(ibs->GetSymt())), never by taking the spin off a density's irrep.
//!
//! Ordered by \c Symmetry::SequenceIndex (the symmetry, never the pointer: CLAUDE.md), as \c SymmetryOrder does for \c SymMap.
export struct SpatialIrrep
{
    explicit SpatialIrrep(sym_t s);
    size_t      SequenceIndex() const {return sym->SequenceIndex();}
    std::string Label() const;                  //!< the spatial label, as \c Irrep::Label() prints it with no spin
    friend bool operator<(const SpatialIrrep& a, const SpatialIrrep& b) {return a.SequenceIndex()<b.SequenceIndex();}
    sym_t sym;                                  //!< spatial symmetry (polymorphic \c Symmetry handle, never null)
};



} // namespace qchem