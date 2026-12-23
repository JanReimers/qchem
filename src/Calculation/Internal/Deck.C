// File: Calculation/Internal/Deck.C  qchem.Deck.Internal: what the deck's implementation units share (D-DECK-SRP, lane A 2026-12-17).
//! \file Calculation/Internal/Deck.C
//! \brief qchem.Deck.Internal: what the deck's implementation units share (D-DECK-SRP, lane A 2026-12-17).
//! \ingroup qchem
//
// qchem.Deck's implementation is one Imp unit per job (Imp/DeckJson: the schema; DeckResolve: a structure becomes a material;
// DeckFiles: the deck and revision files; DeckFactory: Vet, Setup, Prepare, View; DeckRun: Run).  What crosses between them is
// this module: declarations here, bodies in Internal/Imp/ (DeckHelpers, DeckAdmission: the factories' and Run's shared steps, DeckRelax:
// relax and displace).  Only those Imp units import it; qchem.Deck's interface never imports or re-exports it (a `.Internal.` module), so
// an edit here recompiles the deck's Imp units, never the deck's importers.  It imports qchem.Deck for the exported types it speaks.
export module qchem.Deck.Internal;
import std.compat;
import qchem.Deck;
import qchem.Json;
import qchem.Materials;
import qchem.SolidCalculation;
import qchem.SolidSetup;
import qchem.SetupRefusal;
import qchem.SCFParams;                     // Gate
import qchem.Outcome;

export namespace qchem::deck
{

//--- Deck refusals (every unit) -----------------------------------------------------------------------------------------------------

//! \brief A DECK REFUSED WHILE IT IS READ OR RESOLVED (OOD-SOLID G5 (a), lane A 2026-12-16): a key that does not parse, an unknown structure,
//! a restart that names no state.  The driver opens its run BEFORE the deck is read (the GUI bridge's `<name> build`, \c Run's
//! `<structure> resolve`), so the refusal files ONE `Deck` policy row at the cursor -- a refused deck's record says why, as a refused
//! setup's does -- then travels on as a \c std::runtime_error with the same text (what every caller and test already reads).  A
//! \c DeckRefused is already filed; a nested reader passes it through.  A \c policy::Refused (a setup's refusal) has its own row and is
//! not a runtime_error, so it is never filed twice.  Outside any run the row is inert, as every report write is.
class DeckRefused : public std::runtime_error { public: using std::runtime_error::runtime_error; };

[[noreturn]] void RefuseDeck(const std::string& message);   //!< files the `Deck` policy row, then throws a DeckRefused

//! \a read, with a deck refusal (a runtime_error, or the json library's type or range error on a malformed value) filed as a `Deck` row.
template<class F> decltype(auto) FilingDeckRefusals(F&& read)
{
    try { return read(); }
    catch (const DeckRefused&) { throw; }
    catch (const std::runtime_error& e) { RefuseDeck(e.what()); }
    catch (const json::exception& e)    { RefuseDeck(std::string("deck: ")+e.what()); }
}

//--- The schema's vocabulary a driver writes too (Imp/DeckJson.C holds the rest; bodies in Internal/Imp/DeckHelpers.C) -------------------------------------------------

using PostAction=RunSpec::PostAction;

template <class E> std::string NameOf(E v, std::initializer_list<std::pair<const char*,E>> names)
{ for (const auto& n : names) if (n.second==v) return n.first; throw std::runtime_error("deck: enum value has no name"); }

//! The density gate a response REFERENCE converges to (user ruling 2026-10-28; the [F,D] gate replaces it once [F,D] has one home).
inline constexpr double kResponseReferenceMinΔρ=1e-9;
//! The JSON speaks eV (what the literature quotes); RAM is atomic units.
inline constexpr double kHaToEV = 27.211386245988;

inline const std::initializer_list<std::pair<const char*,RunSpec::PostAction::RelaxGroup>> kRelaxGroup{
    {"detected",RunSpec::PostAction::RelaxGroup::Detected}, {"none",RunSpec::PostAction::RelaxGroup::None}};
inline const std::initializer_list<std::pair<const char*,SolidCalculation::HubbardLoop::Estimator>> kLoopEstimator{
    {"ACBN0",SolidCalculation::HubbardLoop::Estimator::ACBN0}, {"linearResponse",SolidCalculation::HubbardLoop::Estimator::LinearResponse}};

double      ToEV(double Ha);                        //!< \a Ha in eV, the shortest-printing double that reloads to \a Ha exactly
const char* PostName(PostAction::Kind k);           //!< a postSCF action's deck name
json        QMeshJson(const ivec3_t& q);            //!< `nq` as a deck writes it: n, or [n1,n2,n3]
bool        LooserThan(const Gate& g, double t);    //!< is \a g looser than \a t?  An OFF gate is looser than any threshold.
json        GateJson(const Gate& g);                //!< a gate as a deck spells it: a number, or "off"

//--- The basis block (Internal/Imp/DeckHelpers.C) ---------------------------------------------------------------------------------------------------

std::string         MaterializedBasis(const std::vector<std::string>& lines);   //!< an INLINE basis as a content-addressed file
bool                ShippedBasisFile(const std::string& file);                  //!< a stated basis.file is a SHIPPED one (stays a path)
GaussianBasisRecipe RecipeOf(const RunSpec::Basis& b);                          //!< the deck's basis block as the setup's RECIPE

//--- Admission: the factories' and Run's shared steps (Internal/Imp/DeckAdmission.C) ---------------------------------------------------------------------------------------

//! WHICH RUN of a deck a setup is admitted for (the two-run split, user ruling 2026-11-18).  The ansatz is decided ONCE per run, from k
//! and q: \c Whole and \c Response state the deck's planned linear responses (every block complex, \c SolidSetup::realTRIMBlocks);
//! \c GroundState states none, so its TRIM blocks run real.
enum class RunPart {Whole, GroundState, Response};

//! What a molecule or an atom deck cannot state, refused by name before anything is claimed: the reader refuses them in a deck FILE
//! (FromJson), and this guards a \c RunSpec built in code (the GUI, a test).  \a what names the door.
void RefuseCellOnly(const RunSpec& spec, RunKind kind, const std::string& what);
std::string Refusal(const SetupRefusal& r);   //!< the one wording of a setup's refusal
std::string Refusal(const BuildRefusal& r);   //!< the one wording of a build's refusal
//! \c Prepare's spec, ready for the setup: the structure resolved, the basis family copied into \c solid (the facade reads it there), a stated
//! \c state.save path made the facade's.  Shared by \c PrepareOf and \c Setup, so the setup a test compares is the one \c Prepare prepares.
Materials::Material ForBuild(RunSpec& spec);
//! Does the deck run as TWO runs (user ruling 2026-11-18)?  (The rule is at its definition.)
bool SplitsAtResponse(const RunSpec& spec);
//! THE SETUP, resolved ONCE, through \c SolidSetup::Admit: a refusal is the value.
Outcome<std::shared_ptr<const SolidSetup>, SetupRefusal> AdmitSetup(const RunSpec& spec, const Materials::Material& mat,
                                                                    const std::vector<SCFStage>& stages, RunPart part=RunPart::Whole);
//! \c AdmitSetup for the doors whose signatures carry no refusal: a refusal is the deck's throw.
std::shared_ptr<const SolidSetup> SetupOf(const RunSpec&, const Materials::Material&, const std::vector<SCFStage>&,
                                          RunPart part=RunPart::Whole);
//! A cell's \c Prepare with the setup's refusal as a value (Run reports it, Prepare throws it).
Outcome<std::unique_ptr<SolidCalculation>, SetupRefusal> PrepareOf(const RunSpec& specIn, SolidCalculation::Observer onIteration,
                                                                   RunPart part=RunPart::Whole);
//! Run #2 of the split: the deck's RESPONSE setup, the saved ground state at \a statePath adopted on it (SolidCalculation::Adopt).
std::unique_ptr<SolidCalculation> AdoptOf(const RunSpec& specIn, const std::string& statePath);

//--- Relax and displace (Internal/Imp/DeckRelax.C) --------------------------------------------------------------------------------------------------

struct DisplaceResult
{
    struct Point { std::optional<double> energy; size_t iterations=0; std::string failure; };
    std::optional<double> E0; size_t it0=0; std::string failure0;
    std::vector<Point> points;
    bool ok=false;
};
//! postSCF displace: the deck's own setup, the reference at the deck's positions, then each point, through ONE SolidSession.
DisplaceResult Displace(const RunSpec& specIn, const std::vector<RunSpec::PostAction::Move>& moves, std::shared_ptr<RunControl> control);
//! The relax's own policies on the deck before its setup (the cell's strain allowance).
void ApplyRelaxPolicies(RunSpec& spec);

struct RelaxResult
{
    bool        ok=false;
    std::string summary;
    json        record;   //!< the action's results entry (history, map, final point, the written deck)
};
//! postSCF relax from the converged \a calc.
RelaxResult RunRelax(const RunSpec& spec, const RunSpec::PostAction& a, std::unique_ptr<SolidCalculation> calc,
                     const std::vector<SCFStage>& stages, const std::filesystem::path& revision);

} // namespace qchem::deck
