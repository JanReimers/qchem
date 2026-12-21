// File: Hamiltonian/Difference.C  ΔH = H₁[D] − H₂[D]: the difference of two Hamiltonians at one density, term by term, as a value.
export module qchem.Hamiltonian.Difference;
import std.compat;
export import qchem.Hamiltonian.TermRole;   // what the terms pair on, and what Restricted / Without filter by
export import qchem.Symmetry.Spin;          // a channel's spin
export import qchem.Types;                  // hmat_t, dcmplx
export import qchem.Outcome;                // operator- answers an Outcome

export namespace qchem::Hamiltonian
{

template <class T> class ΔH;
//! Why two samples (or two ΔH) could not be subtracted: every unpaired term on each side, or the first channel whose layout differs.
struct ΔHRefusal { std::string details; };

//! \brief A HAMILTONIAN'S TERMS FROZEN AT ONE DENSITY MATRIX D (CleanCode D-TERMS-OMIT-HF step 3b; the design note's revision 3): each
//! term's roles, its display label and energy entries, its own energy, and its own block on every CHANNEL (spin outer, basis block inner).
//!
//! WHY A SAMPLE AND NOT TWO LIVE HAMILTONIANS.  The mesh climbs sample each rung ONCE at D, free its Hamiltonian (a rung's mesh can be
//! large), and compare rung pairs later.  A ΔH over two live Hamiltonians would keep every compared rung alive; a ΔH over two samples
//! does not.  Built by \c tHamiltonianAt::MakeTermValues (the one hub face, user rulings 2026-12-20); a unit test may build one by hand.
//!
//! OPAQUE: a client holds samples and subtracts them (\c operator-), and reads nothing else.  Every reading is ΔH's.  The whole-system HF
//! terms are IN (their block is a read of the J/K the refresh built).  A real TRIM block of a complex run is held widened to \c T (exact).
template <class T> class TermValues
{
public:
    //! One channel: a spin and a basis block (its position in the whole basis).
    struct Channel { Spin spin; std::size_t block; };
    //! One term's sample: its roles, how it labels itself, its energy entries (display), its energy, and its block on each channel.
    struct Term
    {
        TermRoles              roles;
        std::string            label;     //!< the term's own one-line description (display: it may carry point counts)
        std::string            entries;   //!< the energy-breakdown entries it writes (display)
        double                 E=0.0;
        std::vector<hmat_t<T>> blocks;    //!< one per channel, in the channels' order
    };
    //! THROWS when a term's block count is not the channel count, or a term plays no role (a broken invariant of the builder).
    TermValues(std::vector<Channel> channels, std::vector<Term> terms);

private:
    template <class U> friend Outcome<ΔH<U>,ΔHRefusal> operator-(const TermValues<U>& a, const TermValues<U>& b);
    std::vector<Channel> itsChannels;
    std::vector<Term>    itsTerms;
    std::uint64_t        itsSerial;   //!< which sample this is: a ΔH − ΔH needs both to share their first operand
};

//! \brief THE DIFFERENCE OF TWO HAMILTONIANS AT ONE D, TERM BY TERM: \c a − \c b, always in that order.  A VALUE: both Hamiltonians (and
//! both samples) may die.  NOT a Hamiltonian, and it does not derive from the hub.
//!
//! BUILT ONLY BY \c operator- (user, 2026-12-20: "friend op- puts that know-how in one place, permanently, *and* allows us to keep the
//! constructor private!"; "Yes to both: eight roles, and Outcome from operator-").  The two sides' terms PAIR BY ROLE: the k-th term
//! playing a role set on one side pairs with the k-th playing the same set on the other (so the two local-PP halves pair in order),
//! never by position or by a display string.  A term with no partner, or channels that differ in count, spin, block or size, is the
//! Outcome's failure, naming each.
template <class T> class ΔH
{
public:
    //! One term's energy difference.
    struct TermΔE { TermRoles roles; std::string label, entries; double ΔE=0.0; double E=0.0; };   //!< E: the first operand's own energy
    //! One term's largest |ΔH_ij| and where it sits (0 and no place when the term did not change).
    struct TermMaxAbs { TermRoles roles; std::string label; double maxAbs=0.0; Spin spin=Spin::None; std::size_t block=0, i=0, j=0; };

    std::vector<TermΔE>     MakeΔE() const;        //!< per term, in the first operand's term order
    double                  MakeTotalΔE() const;   //!< Σ_t ΔE_t
    std::vector<TermMaxAbs> MakeMaxAbs() const;    //!< per term, over every channel (the upper triangle: blocks are Hermitian)
    std::size_t             GetNumTerms() const {return itsTerms.size();}
    //! Only the terms that play \a r (the Coulomb-fit check's Hartree), and every term but those (a climb that leaves the Hartree out).
    ΔH Restricted(TermRole r) const;
    ΔH Without   (TermRole r) const;

    template <class U> friend Outcome<ΔH<U>,ΔHRefusal> operator-(const TermValues<U>& a, const TermValues<U>& b);
    //! \brief \c (A − B) − (A − C) = C − B: the climbs' "two references against one run" (the solid's ball climb takes the Hartree's ΔH to
    //! two references and compares them).  REFUSED unless both share their first operand (the same sample A), and the pairing of B with C
    //! is checked as \c operator- checks it.
    template <class U> friend Outcome<ΔH<U>,ΔHRefusal> operator-(const ΔH<U>& a, const ΔH<U>& b);

private:
    struct Term
    {
        TermRoles              roles;
        std::string            label, entries;
        double                 ΔE=0.0, E=0.0;
        std::vector<hmat_t<T>> blocks;   //!< ΔH on each channel
    };
    using Channel=typename TermValues<T>::Channel;
    ΔH(std::vector<Channel> channels, std::vector<Term> terms, std::uint64_t first, std::uint64_t second)
        : itsChannels(std::move(channels)), itsTerms(std::move(terms)), itsFirst(first), itsSecond(second) {}
    std::vector<Channel> itsChannels;
    std::vector<Term>    itsTerms;
    std::uint64_t        itsFirst, itsSecond;   //!< the two samples' serials: a − b
};

template <class T> Outcome<ΔH<T>,ΔHRefusal> operator-(const TermValues<T>& a, const TermValues<T>& b);
template <class T> Outcome<ΔH<T>,ΔHRefusal> operator-(const ΔH<T>& a, const ΔH<T>& b);

} //namespace
