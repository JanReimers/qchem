// File: Irrep.C  Combine Symmetry with Spin.
//! \file Symmetry/Irrep.C
//! \brief Combine Symmetry with Spin.
//! \ingroup qcSymmetry
export module qchem.Symmetry.Irrep;
import std.compat;
export import qchem.Symmetry;
export import qchem.Symmetry.Spin;
import qchem.Streamable;

namespace qchem {

//! \brief A spatial \c Symmetry plus a \c Spin -- the second level of the orbital-QN hierarchy
//! (\c Symmetry ⊂ \c Irrep ⊂ \c Orbital_QNs, each adding one quantum number).  Value type: it holds the
//! spin channel \a ms and a polymorphic spatial-symmetry handle \a sym.  Ordered by \c Compare (spatial index, spin, index
//! space) so irreps sort/deduplicate; degeneracy folds the
//! spatial degeneracy with the spin degeneracy.
export struct Irrep
    : public virtual Streamable
{
    Irrep() : ms(Spin::None), sym(0) {};
    Irrep(Spin _ms,const sym_t& _sym);
    ~Irrep();

    virtual size_t  SequenceIndex() const;      //!< combined (spatial, spin) ordering key

    //! \brief THE KEY ORDER: spatial index, then spin, then the index space -- a strong lexicographic order (CleanCode
    //! D-IRREP-INDEX-COLLIDE; user ruling 2026-12-16).  Two families' or two meshes' irreps never merge, however their indices
    //! collide.  Within one space it is the old \c SequenceIndex order exactly; the space is compared LAST and lazily, so a map walk
    //! pays for it only on a tie.  DO NOT move the space first: it cost 95 -> 331 ns per map find (\c Symmetry::Compare has the record).
    friend std::strong_ordering Compare(const Irrep& a, const Irrep& b)
    {
        if (const auto c=qchem::SequenceIndex(a.ms)<=>qchem::SequenceIndex(b.ms); a.sym==b.sym) return c;   // one object: spin decides
        if (const auto c=a.sym->SequenceIndex()<=>b.sym->SequenceIndex(); c!=0) return c;
        if (const auto c=qchem::SequenceIndex(a.ms)<=>qchem::SequenceIndex(b.ms); c!=0) return c;
        return a.sym->Space()<=>b.sym->Space();
    }
    friend bool operator<(const Irrep& a, const Irrep& b) {return Compare(a,b)<0;}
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
//! Ordered by \c Symmetry::Compare (index, then index space: the symmetry, never the pointer: CLAUDE.md), as \c SymmetryOrder does for \c SymMap.
export struct SpatialIrrep
{
    explicit SpatialIrrep(sym_t s);
    size_t      SequenceIndex() const {return sym->SequenceIndex();}
    std::string Label() const;                  //!< the spatial label, as \c Irrep::Label() prints it with no spin
    friend bool operator<(const SpatialIrrep& a, const SpatialIrrep& b) {return Symmetry::Compare(*a.sym,*b.sym)<0;}   //!< (index, space)
    sym_t sym;                                  //!< spatial symmetry (polymorphic \c Symmetry handle, never null)
};



} // namespace qchem