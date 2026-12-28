// File: BasisSet/Gaussian/Point/LMultipletTrim.C  The VET-STAGE basis trim, as a VALUE, and the reader decorator that
//! \file BasisSet/Gaussian/Point/LMultipletTrim.C
//! \brief The VET-STAGE basis trim, as a VALUE, and the reader decorator that applies it (doc/Pins.md pin 22; doc/OpenWork.md §2
//! "Diffuse-basis ACTUATOR").
//! \ingroup qcGaussian_BS
// applies it (doc/Pins.md pin 22; doc/OpenWork.md §2 "Diffuse-basis ACTUATOR").
//
// WHAT IT REPLACES.  A near-dependent diffuse LMultiplet used to be removed in one of two ways, both refuted: by
// hand-editing (or script-rewriting) the committed .bsd file -- the run could not say which span it used --
// or by the ORTHO-TIME pivoted Cholesky, which drops individual AOs PER k-BLOCK, greedily: on NiO AFM-II
// (2026-09-27) it dropped Ni1's alpha=0.06 s in some k-blocks, Ni2's in others, both or neither elsewhere --
// a basis that differs from k to k and treats symmetry-equivalent sites inequivalently.
//
// WHAT IT IS.  A trim names LMULTIPLETS the way a basis file does: (element, l, exponents).  It is applied WHILE
// the basis is READ, so it is decided once, before anything downstream is built (pin 22 ruling a), holds for
// every k-block alike (ruling b), and -- being per ELEMENT -- removes the LMultiplet from EVERY site of that
// species, a union of whole symmetry orbits under any group (ruling c).  This is exactly the hand practice
// it automates ("copy the atom's block, remove the diffuse function"), minus the edited file.
// ⚠ Per ELEMENT is coarser than per ORBIT: two crystallographically INEQUIVALENT sites of one species share
// the trim.  That is the conservative direction (both keep the same span), and it is what the .bsd format
// itself can express; a per-orbit trim is a later refinement if a material ever needs it.
export module qchem.BasisSet.Gaussian.Point.LMultipletTrim;
import std.compat;
export import qchem.BasisSet.Gaussian.Point.Reader;
import qchem.Types;

export namespace qchem::BasisSet::Gaussian
{

//! One LMultiplet removed from every site of element \a Z: angular momentum \a l of the Contraction whose exponents are \a exponents,
//! named the way a basis file names it.  In a GENERALLY contracted basis (MOLOPT) several Contractions of one l share one exponent list, so
//! the exponents name them all; \a number names ONE of them (user ruling 2026-12-27).
struct TrimmedLMultiplet
{
    int    Z=0;          //!< the element
    int    l=0;          //!< the angular momentum removed (an SP block loses only this l)
    rvec_t exponents;    //!< the primitive exponents: EVERY Contraction of \a l that carries them (unread when \a number is stated)
    //! The Contraction's number among those of \a l in the element's block, counted from 1 as the file lists them (an SP block counts once in
    //! s and once in p; a verbatim repeat, which the reader drops, takes the number of the first).  0 = named by \a exponents.
    size_t number=0;
};

//! \brief The LMultiplets a basis is read WITHOUT.  Empty = the file as written.
struct LMultipletTrim
{
    std::vector<TrimmedLMultiplet> removed;
    bool empty() const {return removed.empty();}
    //! Does this trim remove angular momentum \a l of the Contraction with \a exponents, the \a number'th of that l, on element \a Z?
    //! Exponents match to 1e-10 relative (they are read from the same file text).
    bool Removes(int Z, int l, const rvec_t& exponents, size_t number) const;
    //! "Ni l=0 {0.06}; Li s 2; ..." -- the decision reported as a BASIS, never as AO indices (pin 22).
    std::ostream& Write(std::ostream&) const;
};

//! \brief A \c Reader DECORATOR that skips the trimmed LMultiplets of the reader it wraps.  The basis classes
//! consume it through the unchanged \c Reader face, so no basis construction learns about trimming.
class TrimmingReader : public Reader
{
public:
    //! \a inner and \a trim must outlive this reader (it is a construction-time adaptor).
    TrimmingReader(Reader& inner, const LMultipletTrim& trim) : itsInner(inner), itsTrim(trim) {}
    virtual GaussianRF*      ReadNext(const Site&) override;
    virtual void             FindAtom(const Site& a) override {itsRead.clear(); itsInner.FindAtom(a);}
    virtual std::vector<int> GetLs   () const override {return itsLs;}
    //! The last Contraction's number in each of \c GetLs (\c TrimmedLMultiplet::number).
    const std::vector<size_t>& GetNumbers() const [[clang::lifetimebound]] {return itsNumbers;}
private:
    Reader&          itsInner;
    const LMultipletTrim& itsTrim;
    std::vector<int>    itsLs;        //!< the Ls of the last Contraction returned, minus the trimmed ones
    std::vector<size_t> itsNumbers;   //!< its number in each of itsLs
    struct Read { GaussianRF rf; std::vector<int> Ls; std::vector<size_t> numbers; };
    std::vector<Read>   itsRead;      //!< every Contraction of this atom's entry so far, trimmed or not: what the numbers count
};

} // namespace
