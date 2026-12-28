// File: Calculation/BasisTrimPolicy.C  Policy BasisTrim: what a basis trim may remove, and what it says when it may not.
//
// WHY (OpenWork "autoTrim REMOVES AN OCCUPIED CHANNEL", lane S 2026-12-17 and 2026-12-27).  A trim names LMultiplets by (element, l, exponents).
// In a GENERALLY contracted basis (MOLOPT) every s contraction of an element shares ONE exponent set, so one trimmed s LMultiplet is all of
// them.  LiCoO2 on TZV2P-MOLOPT lost every Li s function that way under Li q3 (1s^2 2s^1): min eig S rose 1.4e-6 -> 2.5e-5 as asked, and the
// energy moved 4 Ha, with no word to the user.  An answer to another model is REFUSED, not warned about (CLAUDE.md, the three outcomes).
//
// The rule reads two facts and holds no number: which l the atom occupies (PseudoAtom_EC at the run's q) and which l the file still gives it
// once the trim is applied (the build's own TrimmingReader).  It judges the TRIM only: an occupied l the file never held is the basis's own
// choice, not something the trim did.  An l the atom does not occupy (polarization) may go whole, when the deck states it.
//
// ONE CONTRACTION AT A TIME (user ruling 2026-12-27).  A stated trim may name one Contraction by its number in the file, so MOLOPT's can be
// told apart.  autoTrim still cuts by exponents, so it REFUSES a cut that several Contractions share, occupied l or not, and lists them.  It
// does not choose: min eig S does not say what a cut costs (Li bcc k444, the four s Contractions left out one at a time: 200, 3.8, 0.03 and
// 0.13 mHa, and three of them cure S alike; doc/OpenWork.md "Trim by CONTRACTION"), and a ranking that does has been tested on Li alone.
//! \brief Policy BasisTrim: a trim that takes an atom's last function of an angular momentum it occupies is refused, and so is an automatic cut
//! that would take several Contractions at once.
//!
//! \include Calculation/examples/BasisTrimPolicy.C
//! \ingroup qchem
export module qchem.BasisTrimPolicy;
import std.compat;
export import qchem.BasisSet.Gaussian.Point.LMultipletTrim;   // LMultipletTrim: the trim judged

export namespace qchem::policy
{

//! One channel a trim empties: every function of angular momentum \a l the basis file gives \a element is removed, and the atom occupies it.
struct EmptiedChannel
{
    std::string element;
    int         q = 0;           //!< the pseudopotential's valence electron count (the element's Z when no core is removed)
    int         l = 0;           //!< the angular momentum left with no function
    std::string configuration;   //!< what the atom occupies, in NIST's notation ("1s^2 2s^1")
};

//! The occupied channels \a trim empties in \a bsdFile (a bare name in the data directory, or a path), for the run's \a species
//! ((element, q)).  Empty: the trim keeps at least one function in every occupied channel it touches.
std::vector<EmptiedChannel> ChannelsEmptiedBy(const BasisSet::Gaussian::LMultipletTrim& trim, const std::string& bsdFile,
                                              const std::vector<std::pair<std::string,int>>& species);

//! Judge the trim a deck STATES (\c basis.trim), before its basis is built.  \c Refused when an entry's number names no Contraction of the file
//! (the message lists the ones that exist) or its element is not in the cell, and when \c ChannelsEmptiedBy finds any.  A \c warn row when it
//! leaves an occupied l fewer Contractions than the atom occupies levels of that l.  \a basisName is the deck's word for the basis.
void JudgeStatedTrim(const BasisSet::Gaussian::LMultipletTrim& trim, const std::string& bsdFile, const std::string& basisName,
                     const std::vector<std::pair<std::string,int>>& species);

//! What one trim leaves of the overlap over the whole k-mesh: its smallest eigenvalue, the k it is at, and the functions a pivoted Cholesky
//! still drops at the run's orthoTol (0 = clean).
struct CutConditioning { double lambdaMin; std::string k; size_t aoDrops; };

//! Judge the trim \c basis.autoTrim has reached, whose LAST entry is the cut it is about to make (none yet: nothing to judge).  \c Refused when
//! that cut would take several Contractions at once, because they share its exponents: the message gives, for each of them, what cutting it
//! ALONE does (\a conditioning), and the \c basis.trim line to state.  \c Refused too when it takes an atom's last function of an l it occupies.
void JudgeAutoTrimCut(const BasisSet::Gaussian::LMultipletTrim& trim, const std::string& bsdFile, const std::string& basisName,
                      const std::vector<std::pair<std::string,int>>& species, double orthoTol,
                      const std::function<CutConditioning(const BasisSet::Gaussian::LMultipletTrim&)>& conditioning);

//! The radial atom's trim: \c atom.ltrim drops 3 x \a ltrim exponents from every occupied l's copy of a list of \a nExponents.  Refuse one
//! that uses the list up.
void RequireLtrimLeavesExponents(size_t nExponents, size_t ltrim);

} // namespace qchem::policy
