// File: Hamiltonian/Difference.C  ΔH = H₁[D] − H₂[D]: the difference of two Hamiltonians at one density, term by term, as a value.
//! \file Hamiltonian/Difference.C
//! \brief ΔH = H₁[D] − H₂[D]: the difference of two Hamiltonians at one density, term by term, as a value.
//! \ingroup qcHamiltonian
export module qchem.Hamiltonian.Difference;
import std.compat;
export import qchem.Hamiltonian.TermRole;   // what the terms pair on, and what Restricted / Without filter by
export import qchem.Symmetry.Spin;          // a channel's spin
export import qchem.Types;                  // hmat_t, dcmplx
export import qchem.Outcome;                // operator- answers an Outcome
export import qchem.LASolver;               // the run's orthonormal frame, which MakeFold reads ΔH in

export namespace qchem::Hamiltonian
{

template <class T> class ΔH;
class ΔE;
//! Why two samples (or two ΔH) could not be subtracted: every unpaired term on each side, or the first channel whose layout differs.
struct ΔHRefusal { std::string details; };
//! \brief One term's energy difference (\c ΔH::MakeΔE and \c ΔE::MakeΔE).  \c E: the first operand's own energy.  \c scale: the ROUNDOFF
//! SCALE of the reading, the larger of the two sides' |E| when they differ (0 when bit-equal: a value no sum moved, e.g. an analytic term
//! between two meshes).
struct TermΔE { TermRoles roles; std::string label, entries; double ΔE=0.0; double E=0.0; double scale=0.0; };

//! \brief A HAMILTONIAN'S TERMS FROZEN AT ONE DENSITY MATRIX D (CleanCode D-TERMS-OMIT-HF step 3b; the design note's revision 3): each
//! term's roles, its display label and energy entries, its own energy, and its own block on every CHANNEL (spin outer, basis block inner).
//!
//! WHY A SAMPLE AND NOT TWO LIVE HAMILTONIANS.  The mesh climbs sample each rung ONCE at D, free its Hamiltonian (a rung's mesh can be
//! large), and compare rung pairs later.  A ΔH over two live Hamiltonians would keep every compared rung alive; a ΔH over two samples
//! does not.  Built by \c tHamiltonianAt::MakeTermValues (user rulings 2026-12-20); a unit test may build one by hand.  A client that
//! compares energies only samples a \c TermEnergyValues instead (no block built).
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
    using TermΔE=Hamiltonian::TermΔE;   //!< one term's energy difference (shared with the energy-only \c ΔE)
    //! \brief One term's largest |ΔH_ij| and where it sits (0 and no place when the term did not change).  \c scale: the largest |a_ij|
    //! or |b_ij| over the elements that DIFFER (the magnitude the sums moved: a reading's roundoff scale; a ΔH − ΔH keeps the larger of
    //! its two operands' scales, an upper bound: an element where B and C differ differs from A on at least one side).
    struct TermMaxAbs { TermRoles roles; std::string label; double maxAbs=0.0; Spin spin=Spin::None; std::size_t block=0, i=0, j=0; double scale=0.0; };

    std::vector<TermΔE>     MakeΔE() const;        //!< per term, in the first operand's term order
    double                  MakeTotalΔE() const;   //!< Σ_t ΔE_t
    std::vector<TermMaxAbs> MakeMaxAbs() const;    //!< per term, over every channel (the upper triangle: blocks are Hermitian)

    //! \brief WHAT THE FOLD READS ΔH AGAINST, one per channel in the samples' channel order (the design note's \c BlockContexts; CleanCode
    //! D-TERMS-OMIT-HF step 3c).  Built by the POLICY layer: the Hamiltonian library knows no saved state and no run frame.
    struct ChannelContext
    {
        mat_t<T>                 D;              //!< the channel's density matrix in the basis (physical, unweighted)
        double                   weight=1.0;     //!< its weight in Tr(D ΔH) (a k-point's BZ weight; 1 for a molecule or an atom)
        const LASolver<T>*       frame=nullptr;  //!< the run's orthonormal frame for this channel's block (borrowed, never null)
        std::optional<hmat_t<T>> Dframe;         //!< D in that frame (V⁻¹DV⁻†); given, the fold also reads ‖[ΔH', D']‖_F
    };
    //! One term's fold: its ΔE and largest |ΔH_ij| (as \c MakeΔE / \c MakeMaxAbs, with |D_ij| there), the weighted Re Tr(D ΔH) of EACH
    //! channel (signed: it cancels, and carries no verdict alone), the largest channel's S-metric norm ‖V†ΔHV‖_F in the run's frame (an
    //! explicit S⁻¹ loses digits at small λ_min and counts directions the run dropped), and the largest channel's ‖[ΔH', D']‖_F (0 when no
    //! channel states \c Dframe): what the REFERENCE's [F,D] reads at a D the run converged.
    //! \c fdΔByChannel: that commutator for EACH channel (0 where the term agrees exactly or no \c Dframe is given), so a policy can
    //! weight the channels as the SCF's stop gate weights its blocks (the per-occupied [F,D]_occ, OpenWork row 386).
    struct TermFold
    {
        TermRoles roles; std::string label, entries; double ΔE=0.0, E=0.0;
        double maxAbs=0.0; Spin spin=Spin::None; std::size_t block=0, i=0, j=0; double absD=0.0;
        std::vector<double> trDdH; double sNorm=0.0, fdΔ=0.0;
        std::vector<double> fdΔByChannel;
    };
    //! fdTotal: the largest channel's ‖[ΣΔH', D']‖_F; fdTotalByChannel: each channel's (as \c TermFold::fdΔByChannel).
    struct Fold { std::vector<TermFold> terms; double fdTotal=0.0; std::vector<double> fdTotalByChannel; };
    //! THROWS when \a ctx is not one context per channel, a D does not match its channel's blocks, a frame is null, or an element of ΔH is
    //! NaN (said where it is first seen: a NaN would otherwise read as "identical" and be skipped; D-NAN-SWALLOW-PROD).
    Fold MakeFold(const std::vector<ChannelContext>& ctx) const;

    //! \brief ΔH ALONG GIVEN DIRECTIONS (controller ruling on Q3, 2026-12-20: the near-null reading is its own face; its verdict stays
    //! the conditioning policy's).  \a directions: one matrix per channel, its columns the directions u_k (an empty matrix skips the
    //! channel).  Per channel: Re u_k†ΔH_t u_k for each direction k and term t, and ‖Σ_t ΔH_t‖₂, the largest any direction can read
    //! (Weyl).  The caller scales by its own metric (the near-null reading divides by λ_k).  THROWS on a count or size mismatch.
    struct ChannelAlong { std::vector<std::vector<double>> byTerm; double spectralNorm=0.0; };   //!< byTerm[k][t]
    std::vector<ChannelAlong> MakeAlong(const std::vector<mat_t<T>>& directions) const;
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
        double                 scaleE=0.0, scaleH=0.0;   //!< the readings' roundoff scales (TermΔE::scale, TermMaxAbs::scale)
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

//! \brief A HAMILTONIAN'S TERM ENERGIES AT ONE DENSITY MATRIX, AND NOTHING ELSE (user ruling 2026-12-21, option C: "For lane B: I agree with
//! you (C)"): each term's roles, label, energy entries and own energy, no block.  Built by \c tHamiltonianAt::MakeTermEnergyValues for a
//! client that compares ENERGIES only (the Coulomb-fit check's Hartree, the atom grid pilot, a mesh climb on |ΔE|): it pays for no Fock
//! block.  OPAQUE, as \c TermValues: a client subtracts another (\c operator-, an \c Outcome<ΔE>) and reads nothing else.
class TermEnergyValues
{
public:
    //! One term: its roles, how it labels itself, its energy entries (display), its energy.
    struct Term { TermRoles roles; std::string label, entries; double E=0.0; };
    //! THROWS when a term plays no role (a broken invariant of the builder).
    explicit TermEnergyValues(std::vector<Term> terms);
private:
    friend Outcome<ΔE,ΔHRefusal> operator-(const TermEnergyValues& a, const TermEnergyValues& b);
    std::vector<Term> itsTerms;
};

//! \brief THE DIFFERENCE OF TWO HAMILTONIANS' TERM ENERGIES AT ONE D: \c a − \c b, term by term, paired BY ROLE exactly as \c ΔH pairs
//! (the k-th term playing a role set with the k-th playing the same set).  A VALUE with NO BLOCK FACE: a client that sampled energies only
//! cannot ask for a block, at compile time (user ruling 2026-12-21, option C, over a runtime throw).  Built only by \c operator-.
class ΔE
{
public:
    std::vector<TermΔE> MakeΔE() const;        //!< per term, in the first operand's term order
    double              MakeTotalΔE() const;   //!< Σ_t ΔE_t
    std::size_t         GetNumTerms() const {return itsTerms.size();}
    //! Only the terms that play \a r (the Coulomb-fit check's Hartree), and every term but those (a climb that leaves the Hartree out).
    ΔE Restricted(TermRole r) const;
    ΔE Without   (TermRole r) const;

    friend Outcome<ΔE,ΔHRefusal> operator-(const TermEnergyValues& a, const TermEnergyValues& b);
private:
    explicit ΔE(std::vector<TermΔE> terms) : itsTerms(std::move(terms)) {}
    std::vector<TermΔE> itsTerms;
};

Outcome<ΔE,ΔHRefusal> operator-(const TermEnergyValues& a, const TermEnergyValues& b);

} //namespace
