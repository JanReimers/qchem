// File: Irrep.C  Combine Symmetry with Spin.

//! \brief qchem.Symmetry.Irrep: a symmetry label together with a spin, the key of a block of orbitals.
//! \ingroup qcSymmetry
//!
//! Three levels, each with one more quantum number: the spatial label (\c sym_t), \c Irrep with the spin, and \c Orbital_QNs with the number of the level
//! (\ref SymmetryOrbital_usage "qchem.Symmetry.Orbital").  \c SpatialIrrep is the key of a matrix that does not depend on spin.
//!
//! \anchor SymmetryIrrep_usage
//! \par Usage
//! \include Symmetry/examples/Irrep.C
export module qchem.Symmetry.Irrep;
import std.compat;
export import qchem.Symmetry;
export import qchem.Symmetry.Spin;

namespace qchem {

//! \brief A spatial label and a spin: the key of a block of orbitals.
export struct Irrep
{
    Irrep() : ms(Spin::None), sym(0) {};
    Irrep(Spin _ms,const sym_t& _sym);
    virtual ~Irrep();

    virtual size_t  SequenceIndex() const;      //!< the label's number and the spin in one number; unique only within one index space

    //! \brief By the label's number, then by spin, then by index space.  A strong order: labels of two families or two k meshes are never equal.
    // User ruling 2026-12-16 (D-IRREP-INDEX-COLLIDE).  The space comes LAST and is built only on a tie: first, it cost 95 -> 331 ns per map find (the
    // record is at Symmetry::Compare).
    friend std::strong_ordering Compare(const Irrep& a, const Irrep& b)
    {
        if (const auto c=qchem::SequenceIndex(a.ms)<=>qchem::SequenceIndex(b.ms); a.sym==b.sym) return c;   // one object: spin decides
        if (const auto c=a.sym->SequenceIndex()<=>b.sym->SequenceIndex(); c!=0) return c;
        if (const auto c=qchem::SequenceIndex(a.ms)<=>qchem::SequenceIndex(b.ms); c!=0) return c;
        return a.sym->Space()<=>b.sym->Space();
    }
    friend bool operator<(const Irrep& a, const Irrep& b) {return Compare(a,b)<0;}
    virtual size_t GetDegeneracy() const;       //!< spatial degeneracy times the spin degeneracy

    //! The label's text, followed by the arrow of the spin when there is one: "p↑", "A1".
    // Never padded: a padded one reached the run report's basisUsage and broke a join (2026-12-03).
    virtual std::string Label() const;

    Spin  ms;                                   //!< spin channel (Up/Down/None)
    sym_t sym;                                  //!< spatial symmetry (polymorphic \c Symmetry handle)
};

//! \brief A spatial label without a spin: the key of a matrix that is the same for both spins, such as the overlap.
//!
//! It is a type of its own because a matrix without spin and the density of an unpolarized calculation are different things: the first meets a block of any spin, the
//! second has the one channel \c Spin::None.  Take the label from the basis block, not by dropping the spin of an \c Irrep.
// User ruling Q5, 2026-12-13; Q3: "the basis functions don't change with spin, so why Overlap() spin dependent?"
export struct SpatialIrrep
{
    explicit SpatialIrrep(sym_t s);
    size_t      SequenceIndex() const {return sym->SequenceIndex();}
    std::string Label() const;                  //!< the spatial label, as \c Irrep::Label() prints it with no spin
    friend bool operator<(const SpatialIrrep& a, const SpatialIrrep& b) {return Symmetry::Compare(*a.sym,*b.sym)<0;}   //!< (index, space)
    sym_t sym;                                  //!< spatial symmetry (polymorphic \c Symmetry handle, never null)
};



} // namespace qchem