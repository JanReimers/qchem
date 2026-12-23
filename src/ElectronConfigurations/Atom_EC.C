// File: ElectronConfigurations/Atom_EC.C  Electron configuration for atoms.
//! \file ElectronConfigurations/Atom_EC.C
//! \brief Electron configuration for atoms.
//! \ingroup qcElConfig
module;
#include "forward.H"

export module qchem.ElectronConfiguration.AtomNR;
import std.compat;
export import qchem.ElectronConfiguration;
export import qchem.Outcome;   // ParseConfiguration: a configuration TEXT is user input

import qchem.ElectronConfiguration.ElectronCounts;

namespace qchem {
const int NNobleGasFills=8;

//! One NLManifold of a configuration: principal number \c n, angular momentum \c l, and its \c count of electrons.
export struct NLManifoldOccupation { int n, l, count; };
export using NLManifoldOccupations = std::vector<NLManifoldOccupation>;

//! \brief An electron configuration as STATED in NIST's notation ("[Ar] 3d^6 4s^1"; the "^" is optional): the noble-gas core \c [X]
//! expanded, and the NLManifolds written after it (2026-11-14, OpenWork row "All-electron ION seeds": an ion is solved in a STATED
//! configuration, since Fe+ is 3d^6 4s^1 where its isoelectronic neutral Mn is 3d^5 4s^2).
export struct StatedConfiguration
{
    std::string      coreSymbol;   //!< the [X] noble gas ("Ar"), empty when none is written
    NLManifoldOccupations core;         //!< the [X] NLManifolds, expanded
    NLManifoldOccupations named;        //!< the NLManifolds written after it, as written
    int CoreElectrons () const;
    int NamedElectrons() const;
    NLManifoldOccupations All() const;  //!< core then named
};
//! Parse \a text (NIST's notation).  Refused (an Outcome: the text is user input): an unknown core, a token that is not n l count, l past f,
//! n <= l, a count past the NLManifold's capacity 2(2l+1), or an NLManifold written twice.
export Outcome<StatedConfiguration, std::string> ParseConfiguration(const std::string& text);
//! \brief Why the radial atom cannot hold \a manifolds, or empty when it can.  The radial solver fills each l block from its LOWEST level up,
//! so in each l only the highest occupied n may be open, every lower occupied n is full, and the occupied n's are consecutive (no hole
//! below an occupied level); \a fromLowestN (all-electron) also requires each l to start at n = l+1 (a pseudo-atom's l blocks start at its
//! valence).  At most one open NLManifold per l follows.
export std::string WhyNotRepresentable(const NLManifoldOccupations& manifolds, bool fromLowestN);
//! NIST's notation for \a manifolds, sorted by (n, l) ("1s^2 2s^2 ... 3d^6 4s^1").
export std::string ConfigurationText(const NLManifoldOccupations& manifolds);
//! The spin multiplicity 2S+1 that Hund's rule gives \a manifolds: each open NLManifold of k electrons carries min(k, 2(2l+1) - k) unpaired
//! (the count \c Atom_EC(const NLManifoldOccupations&) occupies; NIST's LSD atoms and ions are high-spin).
export int HundMultiplicity(const NLManifoldOccupations& manifolds);
//! \brief THE CATION REMOVAL RULE (OpenWork row 196 step 3, controller ruling 2026-11-16): the configuration of \a Z's cation of charge \a q
//! derived from the NEUTRAL's (the periodic table's, as \c Atom_EC(Z) occupies it) by removing \a q electrons from the VALENCE beyond its
//! noble-gas core (the largest noble gas below Z), the HIGHEST n first and, within one n, the HIGHEST l first.  The atom facade takes it for an unstated all-electron cation with q >= +2, or Z > 92; a first cation
//! (q = +1, Z <= 92) takes NIST's own configuration instead (\c thePeriodicTable().GetFirstCationConfiguration), since none of the rules
//! below reproduces those.
//!
//! Checked by hand against the known ground configurations: Fe2+ 3d^6, Fe3+ 3d^5, Mn4+ 3d^3, Cr3+ 3d^3, Cu2+ 3d^9, Ni2+ 3d^8, V2+ 3d^3,
//! Pd2+ 4d^8, Pt2+ 5d^8, Sn2+ 5s^2 (4d^10 kept), Pb4+ [Xe] 4f^14 5d^10, Ce3+ 4f^1, Ce4+ [Xe], Gd3+ 4f^7, U3+ 5f^3, Y2+ 4d^1; and the 11 oxide
//! cations scripts/gen-ae-seeds STATES (Mn2+/3+/4+, Fe2+/3+, Co2+, Ni2+, Ti4+, V3+/4+, Sr2+) come out as stated (a unit gate holds it).
//!
//! Past the valence the same order strips the noble-gas core: by n, then l, which is the hydrogenic order a HIGHLY charged ion's levels
//! follow (Nd20+ 4d^4, where the isoelectronic neutral Zr would say 4d^2 5s^2), and for N <= 18 electrons it is the isoelectronic neutral's
//! configuration (every one-electron ion is 1s^1).
//!
//! Rejected:
//!  - The removal rule for q = +1 too: wrong against NIST (our oracle) for V+, Co+, Ni+, Y+, La+, Hf+, U+ and more of its 91 first cations.
//!  - Removing s before d (the textbook transition-metal rule) at every charge: Sn2+ would be 5p^2, not 5s^2.
//!  - Starting q >= 2 from NIST's q = +1 configuration: Y2+ would be 5s^1 (from Y+ 5s^2), not 4d^1.
//!  - One (n, l) order over the WHOLE atom, core and valence alike: Ce4+ would be 4f^1 5p^5 (the core's 5p sits at a higher n than the
//!    valence 4f), not [Xe].  So the valence goes first, and only then the core.
//!
//! Refused (an Outcome: \a q comes from the caller's charge): q < 1 (not a cation) and q >= Z (no electrons left).  The result is always
//! representable (each l loses its highest n first), but a caller still checks \c WhyNotRepresentable before building the EC.
export Outcome<NLManifoldOccupations, std::string> CationByRemoval(int Z, int q);

export class Atom_EC : public virtual ElectronConfiguration
{
public:
    Atom_EC(int Z);
    //! \brief The atom in a STATED configuration \a manifolds -- every NLManifold the SCF carries (all-electron: the whole atom; a pseudo-atom:
    //! the manifolds beyond its pseudopotential's core).  Closed NLManifolds are core, each l's open one is valence, with Hund's maximal spin
    //! (min(k, 2(2l+1) - k) unpaired; NIST's LSD atoms and ions are high-spin).  \a manifolds must be representable (\c WhyNotRepresentable
    //! with fromLowestN false): a caller that did not check is a broken invariant, and THROWS std::logic_error.
    explicit Atom_EC(const NLManifoldOccupations& manifolds);
    //! The configuration this EC occupies, as NLManifolds: each l's \c N[l] electrons filled from n = l+1 + (that l's manifolds in the core
    //! the EC does not carry: none for an all-electron atom, the pseudopotential's for a pseudo-atom).  What the run report prints.
    NLManifoldOccupations NLManifolds() const;
    virtual int    GetN(const Irrep&) const;  //Core + Valance
    virtual syms_t GetIrreps() const;
    virtual void   Display() const;

    size_t GetLMax() const {return itsLMax;}
protected:
    struct NsOnly_t {};
    Atom_EC(int Z, NsOnly_t);       //Populate itsNs only; derived classes build their own occupations.
    struct ValenceOnly_t {};
    //Populate itsNs with the RAW valence manifolds only (no core, no full-NLManifold demotion) -- the pseudo-atom
    //(PseudoAtom_EC) config.  \a netCharge != 0 makes an ION: the neutral valence is adjusted by -netCharge
    //electrons (anion adds to the lowest open l, cation removes from the highest occupied l), e.g. F- -> s^2
    //p^6, Na+ -> empty valence.  Unpaired counts are recomputed by Hund's rule on the adjusted valence NLManifold.
    //\a zion is the pseudopotential's q: when it exceeds the neutral valence count the PP keeps SEMICORE manifolds, which are
    //added as closed manifolds (Nf) -- the outermost of the noble-gas core, highest n first (Na q9: 2s^2 2p^6; Mn q15: 3s^2 3p^6;
    //Li q3: 1s^2).  When it is SMALLER (rule B, 2026-11-15) the valence's closed NLManifolds go into the core, f^14 first then d^10
    //(I q7: 5s^2 5p^5 over [Kr] 4d^10).  A q reached by neither whole-NLManifold route THROWS.
    Atom_EC(int Z, int netCharge, int zion, ValenceOnly_t);
    void BuildNROccupations();
    void SetSplitOccupations(sym_t sp, sym_t su, int NCore, int gp, int gu, int Npair, int Nu);
    //! Distribute the atom's \a nup unpaired electrons into itsNs.Nu (Hund's rule on the valence NLManifold,
    //! spilling a single leftover into the next-lower partially-filled l).  Shared by both ctors.
    void AssignUnpaired(int Z, int nup);

    friend class ::ElectronConfigurationTests;

    static const int NobleGasFills[NNobleGasFills][LMax+2];
    ElCounts itsNs; //Total,core, valance and unpaired counts.
    //! Per l, how many whole NLManifolds lie BELOW the ones itsNs counts: 0 for an all-electron atom; for a pseudo-atom, that l's manifolds in
    //! the core its pseudopotential replaces (Kr q8: s 3, p 2, d 1 -- the core [Ar] 3d^10 is no prefix of the Madelung filling).
    int itsCoreNLManifolds[LMax+1]={0,0,0,0};
    size_t itsLMax,itsLValance;
    std::map<Irrep,size_t> itsOccupations; //Spin polarized list;
    std::map<Irrep,size_t> itsUnpolOccupations; //Spin un polarized list;
};

//! Pseudo-atom (NR) electron configuration: ONLY the valence manifolds are occupied, with NO core and NO
//! folding of a filled valence NLManifold into the core (e.g. Si -> s^2 p^2 over the s and p atomic irreps).
//! This is the configuration a pseudopotential atom wants -- the core electrons are replaced by the
//! pseudopotential, so the SCF carries only the Zion valence electrons over the (core-free) spectrum.
export class PseudoAtom_EC : public Atom_EC
{
public:
    //! \a netCharge is the pseudo-ion's net charge (0 = neutral, -1 = anion e.g. F-, +1 = cation e.g. Na+);
    //! the EC then carries (Zion - netCharge) valence electrons.  \a zion is the pseudopotential's q: a SEMICORE q (Na q9,
    //! Mn q15, Li q3) adds the closed manifolds it keeps (until 2026-10-31 it was ignored, so a q9 Na atom was solved with ONE
    //! electron: the valence was always the periodic table's neutral one).
    //! \a zion < 0 = the valence-only q (the neutral valence count -- every smallest-q GTH entry).
    PseudoAtom_EC(int Z, int netCharge=0, int zion=-1);
};


} // namespace qchem