// File: BasisSet/Gaussian/Evaluators/ExponentSets.C  The basis's partition into ExponentSets: what every integral engine shares.
//! \file BasisSet/Gaussian/Evaluators/ExponentSets.C
//! \brief The basis's partition into ExponentSets: what every integral engine shares.
//! \ingroup qcGaussian_BS
//
// THE EXPONENTSET NOTE, step S1 (lane S 2026-12-08; note `lane-s-exponentset-DESIGN.md` in the session notes; user rulings the same day:
// the names, "Keep 0.1 % merge", geometry-life caches).  An ExponentSet is ONE list of Gaussian exponents shared by several contractions
// of any l on ONE centre (CP2K's "set"; Pople's SP block; every MOLOPT contraction of an atom).  Integral work that depends only on the
// exponents and the centres -- a primitive pair's product Gaussian, its Hermite expansion, a collocation cube -- is a property of the SET
// (pair), not of the contraction, so an engine that blocks by set does it once for every member.
//
// The table is built ONCE, from the basis as flattened (\c PGData::Init, every construction path: a file, code, a symmetry or lattice
// clone), by CONTENT: two contractions are in one set when they sit on the same centre with the same exponent list, BIT FOR BIT.  The
// reader has already made near-equal lists equal (\c ReadContractions: the 0.1 % merge, reported), so bitwise here is exact.
//
// ENGINE-FREE: this module imports no engine type.  Its input is plain data; MnD (\c PGData) builds it from its radials, and libcint
// (step S4) will read the same table, so no engine detects sets for itself (the MnD evaluator used to, twice: \c ExponentSets by
// content and \c LContractionGroups by \c SharesPrimitivesWith).
export module qchem.BasisSet.Gaussian.ExponentSets;
import std.compat;
import qchem.Types;

export namespace qchem::BasisSet::Gaussian
{
//! One contraction as the table's builder sees it: one radial function on one centre over \a exponents, carrying the basis functions
//! [\a begin, \a end) in the basis order.  An SP contraction is ONE entry (one radial, both l's).  \a components identifies the function
//! list (the angular components in order), so two contractions with the same exponents and the same components form an
//! L-contraction group (Raffenetti's general contraction).
struct ContractionInput
{
    rvec3_t          centre;
    rvec_t           exponents;
    size_t           begin=0, end=0;
    std::vector<int> components;   //!< an opaque key: equal lists = the same angular components in the same order
};

//! \brief THE BASIS'S PARTITION INTO EXPONENTSETS (and their one-l slices, the L-contraction groups).  Immutable once built.
//!
//! Contractions are indexed in the basis order (the order of the builder's input, one entry per radial function's function range: the
//! MnD evaluator's \c LMultiplets()).  Sets are numbered in order of their first member.
class ExponentSetTable
{
public:
    ExponentSetTable() = default;
    //! Partition \a in (basis order, contiguous function ranges): same centre and same exponents, bit for bit, is one set.
    //! THROWS when the ranges are not contiguous and increasing (a broken invariant of the flattened basis).
    explicit ExponentSetTable(std::vector<ContractionInput> in);

    size_t NumContractions() const {return itsSetOf.size();}
    size_t NumSets        () const {return itsMembers.size();}
    //! Each set's member contractions, ascending.  CLIENTS: the set-blocked kernels (the local-PP SHORT set block, the GPW set-pair
    //! collocation and gather).
    const std::vector<std::vector<size_t>>& Members() const [[clang::lifetimebound]] {return itsMembers;}
    size_t        SetOf    (size_t contraction) const {return itsSetOf.at(contraction);}
    const rvec_t& Exponents(size_t set        ) const [[clang::lifetimebound]] {return itsExponents.at(set);}
    const rvec3_t& Centre  (size_t set        ) const [[clang::lifetimebound]] {return itsCentres.at(set);}
    //! \brief THE L-CONTRACTION GROUPS (lane H 2026-11-11; name: user ruling 2026-12-08): maximal runs of CONSECUTIVE contractions of one
    //! set with the same components (so the same l) -- Raffenetti's general contraction, k coefficient vectors on one exponent list.
    //! Half-open ranges of contraction indices.  Consecutive only: a group-ordered loop visits the contractions in order (the ERI4
    //! callers' canonical-quartet logic relies on it).  CLIENTS: the MnD group blocks (3C, 4C), the 4C/3C IBS loops.
    const std::vector<std::pair<size_t,size_t>>& LContractionGroups() const [[clang::lifetimebound]] {return itsGroups;}

private:
    std::vector<size_t>                   itsSetOf;
    std::vector<std::vector<size_t>>      itsMembers;
    std::vector<rvec_t>                   itsExponents;
    std::vector<rvec3_t>                  itsCentres;
    std::vector<std::pair<size_t,size_t>> itsGroups;
};

//! \brief THE READER'S EXPONENT MERGE RULE (user ruling 2026-12-08, "Keep 0.1 % merge"): two exponent lists on one centre are ONE set
//! when they have the same length and every pair of exponents agrees to 0.1 % (relative to their mean).  The set keeps the list read
//! FIRST; a later near-equal list takes it (\c ReadContractions rebuilds that contraction on it and reports the merge).
bool SameExponentSet(const rvec_t& a, const rvec_t& b);
//! The largest relative difference |a-b|/((a+b)/2) over the two lists (same length): what the merge report prints.
double ExponentSetMismatch(const rvec_t& a, const rvec_t& b);

} // namespace qchem::BasisSet::Gaussian
