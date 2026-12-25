//! \file Common/Outcome.C
//! \brief The project's vocabulary type for a call that can LEGITIMATELY fail.

//! \brief qchem.Outcome: \c Outcome<T,E>, the value of a call that can legitimately fail, a T or the reason E.
//! \ingroup qcCommon
//!
//! \anchor Outcome_usage
//! \par Usage
//! \code
//! import qchem.Outcome;
//! using R = qchem::Outcome<double, std::string>;
//! R Dispersion(const Geometry& g)
//! {
//!     if (g.Z.empty()) return R::Fail("Dispersion: the geometry has no atoms");
//!     return R::Ok(sum);
//! }
//! // The caller must act on it:
//! auto e = Dispersion(g);
//! if (!e) return Refuse(e.Error());        // operator bool == IsOk()
//! double ed3 = e.Value();                  // Value() on a failed Outcome THROWS, in every build
//! \endcode
//!
//! \par Design
//! THE RULE THIS ENCODES (user, 2026-08-25; doc/OpenWork.md N1).  Two different things get confused under
//! the word "error", and they want opposite treatments:
//!
//!   * A call that can LEGITIMATELY fail on its inputs -- a basis-set lookup that has no entry, a
//!     factorisation of a matrix that turns out not to be PSD, an SCF that does not converge.  The caller
//!     can and must act on it.  ==> `Outcome<T,E>`.  No exception; the failure is a VALUE and carries WHY.
//!   * A BROKEN INVARIANT -- "this atom-centred mesh has no site blocks", "the composite basis changed
//!     mid-run".  No caller can act on it and there is no sensible value to return.  ==> throw.
//!
//! ⛔ WHY NOT Barton & Nackman's Fallible, which is the obvious prior art.  Its value accessor ASSERTS when
//! invalid, and an assert is COMPILED OUT under NDEBUG.  That is exactly the mechanism that kept the
//! imposed-mesh site-blocks defect invisible in Release (doc/OpenWork.md item 3) until the assert was
//! turned into a throw.  A vocabulary type whose safety evaporates in the build we ship is not safety.
//! So: reading the value of a FAILED Outcome THROWS, in every build.
//!
//! ⚠ AND Outcome IS THE WRONG TOOL FOR A *PHASE*.  "Did the SCF converge?" is ONE fact governing a whole
//! FAMILY of queries (energy, terms, density, moments).  Wrapping each accessor in `Outcome<T,E>` repeats
//! that fact N times and asks the caller to check N times.  For a phase, hand back a type that only EXISTS
//! on success and put the accessors on IT (SolidCalculation::Converged) -- then there is no check to
//! forget, because the accessor is not reachable without the proof.  Outcome carries the WHY of the
//! transition; the proof type carries the capability.  (CLAUDE.md: give capabilities only to types that
//! have them.)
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
