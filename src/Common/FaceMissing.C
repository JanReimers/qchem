// File: Common/FaceMissing.C  THE checked cross-cast: RequireFace<To>(from, who, context), and the typed exception it throws.
//
// HISTORY (V-INTERFACE-TIERS (c), lane G 2026-12-12; the user's TODO "throw custom exceptions full of relevant information in the event
// they fail").  The survey found 418 production dynamic_casts: 49 checked by an assert alone (gone under NDEBUG, so a null dereference in
// every sweep build) and 63 reference casts whose failure is a bare std::bad_cast.  Neither says WHICH object lacked WHICH face, or who
// asked.  The house rules behind the page: CLAUDE.md "name a capability query for what the CLIENT consumes", "constructors pass concrete
// objects", and the getl / Getk exception.

//! \brief qchem.FaceMissing: \c RequireFace, the checked cast to a face an object MUST have, and the exception it throws.
//! \ingroup qcCommon
//!
//! A "face" is an abstract base class.  \c RequireFace returns the object as that face, or throws \c qchem::FaceMissing, whose message
//! names the object's actual type, the face that was wanted, who asked, and the context.
//!
//! \anchor FaceMissing_usage
//! \par Usage
//! \include Common/examples/FaceMissing.C
//!
//! \par A cast that MAY fail is a design smell, not a use for this
//! Asking an object "what type are you?" and branching on the answer (`if (auto* f = dynamic_cast<...>)`) breaks Liskov substitution: the
//! caller then depends on which concrete kinds exist, and a new kind silently takes the wrong branch.  The cure is in the design: a
//! question the face itself answers (a virtual function named for what the caller will do with the answer), or a constructor that takes the
//! specific object it needs.  \c RequireFace is for a cast that can fail only because the program was put together wrongly.
//!
//! \par Not for a user's mistake
//! Something a user can cause from an input deck is refused with a \ref Outcome_usage "qchem::Outcome", where the caller can return one.
export module qchem.FaceMissing;
import std.compat;

export namespace qchem
{

//! The demangled name of a type (an object's DYNAMIC type via \c typeid(obj)): "qchem::BasisSet::Gaussian::Point::IrrepBasisSet<...>",
//! not "N5qchem8BasisSet...".  Falls back to the mangled name if demangling fails.
std::string DemangledName(const std::type_info& t);

//! \brief A required interface face is MISSING: \c RequireFace found an object (or null) that does not provide the face its caller
//! depends on.  A broken wiring invariant, so a \c std::logic_error; it carries the four facts a reader needs, separately and in the
//! message: what was FOUND (the object's dynamic type, or "a null pointer"), the face WANTED, WHO asked, and the caller's CONTEXT
//! (a basis name, a block or irrep index, an element).  An optional \a fix ends the message in the refusal wording
//! ("-- To fix this, please ...").
//!
//! \ref FaceMissing_usage "Sample"
class FaceMissing : public std::logic_error
{
public:
    FaceMissing(std::string found, std::string wanted, std::string who, std::string context, std::string fix={});
    //! \name The four facts, each also in what()
    //!@{
    const std::string& Found  () const { return itsFound; }
    const std::string& Wanted () const { return itsWanted; }
    const std::string& Who    () const { return itsWho; }
    const std::string& Context() const { return itsContext; }
    //!@}
private:
    std::string itsFound, itsWanted, itsWho, itsContext;
};

//! \brief THE CHECKED CROSS-CAST: \a from as its face \a To, or a \c FaceMissing naming \a from's dynamic type, \a To, \a who and
//! \a context (and \a fix, if given).  For a REQUIRED face only; a face that may be missing is a design smell (the module page says why).
//!
//! \ref FaceMissing_usage "Sample"
template <class To, class From> requires (!std::is_pointer_v<From>)
const To& RequireFace(const From& from, std::string_view who, std::string_view context={}, std::string_view fix={})
{
    if (const To* to=dynamic_cast<const To*>(&from)) return *to;
    throw FaceMissing(DemangledName(typeid(from)), DemangledName(typeid(To)), std::string(who), std::string(context), std::string(fix));
}
//! ...the mutable form.
template <class To, class From> requires (!std::is_pointer_v<From> && !std::is_const_v<From>)
To& RequireFace(From& from, std::string_view who, std::string_view context={}, std::string_view fix={})
{
    if (To* to=dynamic_cast<To*>(&from)) return *to;
    throw FaceMissing(DemangledName(typeid(from)), DemangledName(typeid(To)), std::string(who), std::string(context), std::string(fix));
}
//! ...from a pointer: a NULL \a from is a missing face too (it says so).
template <class To, class From>
const To& RequireFace(const From* from, std::string_view who, std::string_view context={}, std::string_view fix={})
{
    if (!from) throw FaceMissing("a null pointer", DemangledName(typeid(To)), std::string(who), std::string(context), std::string(fix));
    return RequireFace<To>(*from, who, context, fix);
}
//! ...from a mutable pointer.
template <class To, class From> requires (!std::is_const_v<From>)
To& RequireFace(From* from, std::string_view who, std::string_view context={}, std::string_view fix={})
{
    if (!from) throw FaceMissing("a null pointer", DemangledName(typeid(To)), std::string(who), std::string(context), std::string(fix));
    return RequireFace<To>(*from, who, context, fix);
}

} //namespace qchem
