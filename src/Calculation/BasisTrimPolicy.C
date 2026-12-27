// File: Calculation/BasisTrimPolicy.C  Policy BasisTrim's channel rule: a trim may not leave an atom without any function of an l it occupies.
//
// WHY (OpenWork "autoTrim REMOVES AN OCCUPIED CHANNEL", lane S 2026-12-17 and 2026-12-27).  A trim names LMultiplets by (element, l, exponents).
// In a GENERALLY contracted basis (MOLOPT) every s contraction of an element shares ONE exponent set, so one trimmed s LMultiplet is all of
// them.  LiCoO2 on TZV2P-MOLOPT lost every Li s function that way under Li q3 (1s^2 2s^1): min eig S rose 1.4e-6 -> 2.5e-5 as asked, and the
// energy moved 4 Ha, with no word to the user.  An answer to another model is REFUSED, not warned about (CLAUDE.md, the three outcomes).
//
// The rule reads two facts and holds no number: which l the atom occupies (PseudoAtom_EC at the run's q) and which l the file still gives it
// once the trim is applied (the build's own TrimmingReader).  It judges the TRIM only: an occupied l the file never held is the basis's own
// choice, not something the trim did.  An l the atom does not occupy (polarization) may go whole.
//! \brief Policy BasisTrim: a basis trim that takes an atom's last function of an angular momentum it occupies is refused.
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

//! Refuse \a trim when \c ChannelsEmptiedBy finds any: one \c BasisTrim row naming each channel, then \c Refused.  \a basisName is the
//! deck's word for the basis; \a fix completes "To fix this, please state ...".
void RequireTrimKeepsOccupied(const BasisSet::Gaussian::LMultipletTrim& trim, const std::string& bsdFile, const std::string& basisName,
                              const std::vector<std::pair<std::string,int>>& species, const std::string& fix);

//! The radial atom's trim: \c atom.ltrim drops 3 x \a ltrim exponents from every occupied l's copy of a list of \a nExponents.  Refuse one
//! that uses the list up.
void RequireLtrimLeavesExponents(size_t nExponents, size_t ltrim);

} // namespace qchem::policy
