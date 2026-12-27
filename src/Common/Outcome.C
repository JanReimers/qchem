// File: Common/Outcome.C  The project's vocabulary type for a call that can LEGITIMATELY fail.
//
// HISTORY (user, 2026-08-25; doc/OpenWork.md N1).  Why not Barton & Nackman's Fallible, the obvious prior art: its value accessor ASSERTS
// when invalid, and an assert is compiled out under NDEBUG.  That is exactly the mechanism that kept the imposed-mesh site-blocks defect
// invisible in Release (doc/OpenWork.md item 3) until the assert was turned into a throw.

//! \brief qchem.Outcome: \c Outcome<T,E>, the result of a call that can legitimately fail: a value T, or the reason E.
//! \ingroup qcCommon
//!
//! \anchor Outcome_usage
//! \par Usage
//! \include Common/examples/Outcome.C
//!
//! \par When to return an Outcome, and when to throw
//!   - The call can fail on its INPUTS: a basis-set lookup that has no entry, a matrix that turns out not to be positive definite.  The
//!     caller can do something about it, so return an \c Outcome that carries the reason.
//!   - Something that must always hold does NOT: "the basis changed in the middle of the run".  No caller can do anything about it, so
//!     throw.
//!
//! Reading the value of a failed \c Outcome throws, in every build.  An \c assert would not do: it is compiled out of a release build.
//!
//! \par Not for a whole phase
//! "Did the SCF converge?" decides many later questions at once: the energy, the density, the moments.  Returning an \c Outcome from each
//! of them would make the caller check the same fact every time.  Return one \c Outcome instead, holding an object that exists only on
//! success, and put those questions on that object, as \c SolidCalculation::Converged does.
export module qchem.Outcome;
import std.compat;

export namespace qchem
{

//! \brief The result of a call that may legitimately fail: either a \a T or an \a E saying why not.
//!
//! Build with the named factories (never a converting constructor -- \c Outcome<double,double> would be
//! ambiguous, and the ambiguity would be silent).  \c [[nodiscard]] on the type, so DROPPING an Outcome is
//! a compile-time warning at every call site, which is the cheap half of "you must look at this".
//!
//! \ref Outcome_usage "Sample"
template <class T, class E> class [[nodiscard]] Outcome
{
public:
    //! In-place, NEVER via a default-constructed slot: \a T is often a proof type with no default ctor
    //! (that is rather the point of it -- \c SolidCalculation::Converged), and requiring one here would
    //! quietly rule out exactly the types this pairs best with.
    static Outcome Ok  (T v) {return Outcome(std::variant<T,E>(std::in_place_index<0>, std::move(v)));}
    static Outcome Fail(E e) {return Outcome(std::variant<T,E>(std::in_place_index<1>, std::move(e)));}

    //! Did the call succeed (a value is held)?
    bool IsOk() const {return itsSlot.index()==0;}
    //! Same as \c IsOk, for `if (auto r=Make())`.
    explicit operator bool() const {return IsOk();}

    //! The value.  THROWS (not asserts -- the module page says why) when this Outcome is a failure, so the check
    //! cannot be skipped by building with NDEBUG.
    const T& Value() const
    {
        if (!IsOk()) throw std::runtime_error("Outcome::Value() on a FAILED outcome -- check IsOk() (or "
                                              "operator bool) first, then read Error() for the reason.");
        return std::get<0>(itsSlot);
    }
    //! The value MOVED OUT, returned by value so that `auto&& x = Make().TakeValue();` cannot dangle.  THROWS on a failure,
    //! as \c Value does.
    T TakeValue()
    {
        if (!IsOk()) throw std::runtime_error("Outcome::TakeValue() on a FAILED outcome -- check IsOk() first.");
        return std::move(std::get<0>(itsSlot));
    }
    //! The reason.  Symmetrically, THROWS when this Outcome actually succeeded.
    const E& Error() const
    {
        if (IsOk()) throw std::runtime_error("Outcome::Error() on a SUCCESSFUL outcome -- there is no reason "
                                             "to read; check IsOk() first.");
        return std::get<1>(itsSlot);
    }
    //! \c Value, as a dereference (throws on a failure).
    const T& operator* () const {return Value();}
    //! \c Value's members (throws on a failure).
    const T* operator->() const {return &Value();}

private:
    explicit Outcome(std::variant<T,E> slot) : itsSlot(std::move(slot)) {}
    std::variant<T,E> itsSlot;
};

} //export namespace qchem
