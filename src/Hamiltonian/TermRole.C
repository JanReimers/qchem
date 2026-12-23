// File: Hamiltonian/TermRole.C  What a Hamiltonian term IS, in physics: the closed list of roles a term plays.
//! \file Hamiltonian/TermRole.C
//! \brief What a Hamiltonian term IS, in physics: the closed list of roles a term plays.
//! \ingroup qcHamiltonian
export module qchem.Hamiltonian.TermRole;
import std.compat;

export namespace qchem::Hamiltonian
{

//! \brief ONE PHYSICAL ROLE a Hamiltonian term plays (user rulings 2026-12-20, "Yes to both: eight roles, and Outcome from operator-";
//! CleanCode D-TERMS-OMIT-HF step 3; a ninth, RestMass, the same day: "I think rest mass should be its own Role").
//!
//! ★ WHY AN ENUM DOES NOT BREAK THE OPEN-CLOSED PRINCIPLE HERE (user, 2026-12-20): "In general an enum in the public ... breaks the
//! Open Closed Principle (SOLID::OCP).  IN specific cases it can be fine.  For example if we can imagine based purely on physics
//! (nothing about grids, approximations, PPs, fit basis sets, exchange functional types) what the complete list or Roles is then we can
//! use an enum without breaking SOLID::OCP.  New term types always implement *existing* roles."  So the list names PHYSICS only, and
//! a new term (a new grid, fit, PP flavour or functional) answers roles already here:
//!  - \c Kinetic          the electrons' kinetic energy (non-relativistic, or the Dirac c α·p);
//!  - \c RestMass         the Dirac rest-mass energy mc² (user, 2026-12-20: "I can sort of see that rational, but no, I think rest mass
//!                       should be its own Role.");
//!  - \c ElectronNuclear  the electrons in the nuclei's field, a pseudopotential (local or non-local) included;
//!  - \c NuclearNuclear   the nuclei's own repulsion (Ewald in a cell);
//!  - \c Hartree          the electrons' classical Coulomb repulsion, however it is built (exact J, a fit, the G-space field);
//!  - \c Exchange         exact exchange and DFT exchange alike;
//!  - \c Correlation      DFT correlation, and dispersion (D3) with it;
//!  - \c Hubbard          an on-site / inter-site occupation correction: +U, +V, +J;
//!  - \c External         anything from outside the system: an applied field, solvation, embedding.
//! A term may play SEVERAL roles (\c TermRoles): a jointly-coded exchange-correlation functional plays {Exchange, Correlation}, and a
//! periodic G = 0 combination, which only converges as a sum, would play {Hartree, ElectronNuclear, NuclearNuclear}.
enum class TermRole : std::uint8_t {Kinetic, RestMass, ElectronNuclear, NuclearNuclear, Hartree, Exchange, Correlation, Hubbard, External};
inline constexpr std::size_t NumTermRoles=9;   //!< how many TermRole values there are (the TermRoles bit set's width)

//! The role's name, as a report prints it.
constexpr std::string_view Name(TermRole r)
{
    switch (r)
    {
        case TermRole::Kinetic        : return "Kinetic";
        case TermRole::RestMass       : return "RestMass";
        case TermRole::ElectronNuclear: return "ElectronNuclear";
        case TermRole::NuclearNuclear : return "NuclearNuclear";
        case TermRole::Hartree        : return "Hartree";
        case TermRole::Exchange       : return "Exchange";
        case TermRole::Correlation    : return "Correlation";
        case TermRole::Hubbard        : return "Hubbard";
        case TermRole::External       : return "External";
    }
    return "?";
}

//! \brief THE SET OF ROLES one term plays (what \c Role() on a term face answers): a small value type over the closed \c TermRole list.
//! A filter asks \c Has (the climb's "leave out the Hartree term" is \c Has(TermRole::Hartree)); a composite term answers the union of
//! its parts (\c operator|).  One role converts implicitly, so a term playing one role writes `return TermRole::Kinetic;`.
class TermRoles
{
public:
    constexpr TermRoles() = default;   //!< no role (only a not-yet-filled value: every term answers at least one)
    constexpr TermRoles(TermRole r) : itsBits(Bit(r)) {}
    constexpr TermRoles(std::initializer_list<TermRole> rs) {for (TermRole r : rs) itsBits|=Bit(r);}

    constexpr bool Has    (TermRole r) const {return (itsBits & Bit(r))!=0;}
    constexpr bool IsEmpty()           const {return itsBits==0;}
    constexpr TermRoles& operator|=(const TermRoles& b)       {itsBits|=b.itsBits; return *this;}
    constexpr TermRoles  operator| (const TermRoles& b) const {TermRoles u(*this); return u|=b;}
    constexpr bool operator==(const TermRoles&) const = default;

private:
    static constexpr std::uint16_t Bit(TermRole r) {return static_cast<std::uint16_t>(1u << static_cast<unsigned>(r));}
    static_assert(NumTermRoles<=16, "TermRoles holds its roles in two bytes");
    std::uint16_t itsBits=0;
};

//! The set as a report prints it, e.g. "{Exchange, Correlation}"; "{}" when empty.
std::string ToString(const TermRoles& rs);

//! \brief ONE TERM WITHOUT A CAPABILITY (a response, a geometry gradient, a virial): what the Hamiltonian's \c MissingδF_δD,
//! \c MissingdE_dR and \c MissingdE_dε answer, one per term that lacks the face (user rulings 2026-12-20: "Yes, add
//! MissingδF_δD()", then "only if the Role enum can replace the std::string name", then "Right we can still keep the name for
//! reporting").  A caller DECIDES on \c roles (the closed physics list: rigid, no string matching); \c why is the term's own words for
//! the run report and a refusal message, never parsed.
struct TermGap
{
    TermRoles   roles;   //!< what the term IS: the roles it plays
    std::string why;     //!< the term's label and what it is missing, as a report prints it
};
using TermGaps=std::vector<TermGap>;
//! The union of every gap's roles: the set of roles with at least one term lacking the face (empty exactly when \a gs is).
TermRoles Roles(const TermGaps& gs);

} //namespace
