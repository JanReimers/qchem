// File: Response/Reference.C  The UNPERTURBED STATE a linear response linearises about, and its
//! \file Response/Reference.C
//! \brief The UNPERTURBED STATE a linear response linearises about, and its independent-particle response R0 (doc/LinearResponsePlan.md
//! §1–§3, stage R0).
//! \ingroup qcResponse
// independent-particle response R0 (doc/LinearResponsePlan.md §1–§3, stage R0).
//
// WHAT IT ANSWERS.  Given a first-order Fock change on the block pairs a wave-vector shift q couples,
// (k, σ) -> (k+q, σ), what first-order density matrix does a system of INDEPENDENT particles produce?
//     δD_{mn} = W_{mn} δF_{mn},   W_{mn} = g (f_{nk} - f_{m,k+q}) / (ε_{nk} - ε_{m,k+q})
// in the orbital (MO) basis -- a dense SUM OVER STATES.  A Gaussian basis diagonalises the whole space at
// every k, so every virtual is at hand: no Sternheimer solve, no P_c projector, no k+q NSCF run (the plane-
// wave machinery of QE's `sternheimer_kernel` exists because a PW code cannot afford the empty states).
// A future large-cutoff PW code joins as another concrete of R0, not as a change here (§4b).
//
// THREE CONTRACTS, each a ruling of the plan's review round:
//  * THE WEIGHT COMES FROM THE RUN'S OWN OCCUPANCY RULE (E1).  The reference is built over the SAME rule the
//    ground state filled with (qchem::MakeOccupancyRule from the run's OccupationConfig), so integer vs
//    Fermi is decided once, for the ground state and its response alike.
//  * THE RESPONSE GAP IS MEASURED, AND GATED WHERE IT MUST BE (E1, review comment 2).  An integer rule's
//    weight diverges as a coupled occupied/empty pair closes.  Crystal_EC's insulator mode fills a FIXED
//    count per k-block with no aufbau across blocks, so across a (k, k+q) pair nothing orders the levels:
//    an occupied band at k+q can sit ABOVE an empty one at k.  Gap() returns the smallest
//    Δ = ε_empty - ε_occ over the pairs q couples and FAILS if it is <= 0 (inverted) or not resolved above
//    the reference's own eigenvalue noise.  A small POSITIVE gap is physics (a large χ0), never flagged.
//  * THE PARTNER BLOCK MUST BE STORED (D5): a full, unreduced k-mesh.  An IBZ-reduced reference (star > 1)
//    is refused at construction -- a broken precondition, so it throws.
export module qchem.Response.Reference;
import std.compat;
export import qchem.Symmetry.Irrep;
export import qchem.Symmetry.Lattice_3D.BlochQN;               // MeshShift (the lattice selection rule, and the q-mesh)
export import qchem.Symmetry.SelectionRule;                     // which block a perturbation couples to which (S1)
export import qchem.ElectronConfiguration.OccupationPolicy;    // OccupancyRule
export import qchem.Outcome;
export import qchem.Types;

export namespace qchem::Response
{
using Symmetry::Lattice_3D::MeshShift;
using Symmetry::SelectionRule;
using cmat_t=mat_t<dcmplx>;

//! \brief One stored block of the unperturbed state: a (k, σ) Bloch block of a FULL mesh.  A construction
//! VALUE (like OccupationConfig): the wave-function adapter fills it, and so can a unit test's model.
struct ReferenceBlock
{
    Irrep  irrep;          //!< the block's identity: (k, σ); \c irrep.sym is a BlochQN of star 1
    double w=0.0;          //!< BZ weight (\f$1/N_{\rm mesh}\f$ on a full mesh)
    double g=1.0;          //!< level capacity: the spin degeneracy (2 for a folded doublet, 1 per channel)
    rvec_t e;              //!< EVERY orbital's eigenvalue (Hartree), occupied and virtual, in stored order
    rvec_t f;              //!< the matching FRACTIONAL occupations, occupation/g (in [0,1] except under MP / cold smearing)
    int    reservoir=0;    //!< blocks sharing one chemical potential share an id -- the q=0 Fermi shift δμ
    //! The chemical potential the block was filled at (Hartree; absent for an integer fill).  The occupancy rule's degenerate weight
    //! \f$f'(\varepsilon)\f$ reads it for MP and cold smearing, whose \f$f\f$ does not determine \f$\varepsilon-\mu\f$ (OccupancyRule::ResponseWeight).
    std::optional<double> mu;
};

//! Matrices on the block pairs ONE selection rule couples, in the orbital basis: \c m[b] is
//! \f$n_{\rm orb}({\rm bra})\times n_{\rm orb}(b)\f$ for ket block \a b and its partner bra block (k+q for a
//! lattice shift, \a b itself for an \c Invariant perturbation).
struct BlockPairs
{
    std::vector<cmat_t> m;
};

//! WHY a response could not be computed.  A VALUE (an Outcome's error), never a throw: the caller chose
//! the state and the mesh and can choose again.
struct ResponseFailure
{
    //! Configuration: the run is set up so the response would be silently wrong (e.g. an imposed symmetry the
    //! perturbation breaks); the caller can run it differently.
    enum class Why {Inverted, Unresolved, Incommensurate, NotConverged, Configuration};
    Why         why=Why::Unresolved;
    std::string detail;
};

//! The measured response gap of one q, and what it implies.
struct ResponseGap
{
    double gap  =std::numeric_limits<double>::infinity();   //!< min Δ over the gated coupled pairs (Hartree); inf when none is gated
    std::optional<double> noise;                              //!< the reference's eigenvalue noise δε (Hartree); absent = unmeasured
    //! The relative bound on χ0 it implies, \f$\delta\chi_0/\chi_0\lesssim\delta\varepsilon/\Delta_{\min}\f$.
    std::optional<double> Bound() const {return noise ? std::optional<double>(*noise/gap) : std::nullopt;}
};

//! \brief What a block that stands for UNSTORED copies (\c Symmetry::GetDegeneracy > 1) may do.
//!  * \c Refuse (the default, D5): such a block is refused at construction.  On a lattice it is an IBZ star representative, and a k+q
//!    partner may be one of the points it stands for, which are not stored.
//!  * \c SelfPaired: accepted, and each such block may couple only to ITSELF (\c Partners throws otherwise).  For a caller whose copies
//!    are folded into the block's level capacity \c g, under perturbations that keep every block: an atom's \c Yl block folds its 2l+1
//!    m partners into g = 2(2l+1) (the within-block atom response door, lane A 2026-12-20).
enum class FoldedBlocks {Refuse, SelfPaired};

//! \brief One orbital ROTATION of a block onto itself, occupied-ish \a i -> emptier \a a (doc/MinimumCheckPlan.md M2): what an orbital
//! Hessian needs per pair.  \c weight = \f$w_b\,g\,(f_i-f_a)\f$ (BZ weight x the occupation difference in electrons) is the metric that
//! makes the energy's second variation \f$y^\dagger Hy\f$ with \f$y=\sqrt{\rm weight}\,\kappa\f$; \c gap = \f$\varepsilon_a-\varepsilon_i\f$.
struct OrbitalRotation
{
    size_t block=0, a=0, i=0;
    double weight=0.0;
    double gap=0.0;
    double fa=0.0, fi=0.0;   //!< the two orbitals' fractional occupations (in [0,1] at an integer or shared fill)
};

class Reference
{
public:
    //! \a rule: the run's own occupancy rule (\c MakeOccupancyRule of the run's configuration).
    //! \a eigenNoise: how well the reference's eigenvalues are converged (Hartree) -- MEASURED by the
    //! caller (the SCF's final [F,D] commutator), never a tunable: it is the threshold below which a gap
    //! is not resolved.  Absent = UNMEASURED (a recipe that computes no commutator): the gate then checks the
    //! gap's SIGN only, and every report says "unmeasured" rather than printing a false 0.
    //! THROWS if a block is not a star-1 Bloch block (D5).
    //! \a folded: what a block with copies may do (above).
    Reference(std::vector<ReferenceBlock> blocks, std::unique_ptr<OccupancyRule> rule, std::optional<double> eigenNoise,
              FoldedBlocks folded=FoldedBlocks::Refuse);

    size_t       NumBlocks  ()         const {return itsBlocks.size();}
    size_t       NumOrbitals(size_t b) const {return itsBlocks[b].e.size();}
    double       Weight     (size_t b) const {return itsBlocks[b].w;}
    const Irrep& BlockIrrep (size_t b) const {return itsBlocks[b].irrep;}
    std::optional<double> EigenNoise() const {return itsNoise;}

    //! The q-mesh of \a Nq divisions on this reference's k-mesh -- FAILS if incommensurate.
    Outcome<std::vector<MeshShift>,ResponseFailure> QMesh(ivec3_t Nq) const;
    //! For every ket block, the index of the ONE bra block \a rule couples it to (same spin): k+q for a
    //! \c MeshShift, itself for an \c Invariant perturbation.  THROWS unless exactly one partner is stored:
    //! for a lattice, the full-mesh precondition (D5) was broken, which no caller can repair here.
    //! (Exactly one: a point-group product rule that couples one ket to SEVERAL bra irreps generalises the
    //! BlockPairs layout, when it is built.)
    std::vector<size_t> Partners(const SelectionRule& rule) const;
    //! The RESPONSE GAP over the pairs \a rule couples (see the file header): FAILS on an inverted or
    //! unresolved pair when the rule needs a resolved gap; otherwise the measured gap (inf for a smeared rule).
    Outcome<ResponseGap,ResponseFailure> Gap(const SelectionRule& rule) const;
    //! \brief R0: a first-order Fock change \a dF on \a rule's block pairs (orbital basis) -> the independent-
    //! particle first-order density matrix.  When every block is its OWN partner (q = 0, or a totally
    //! symmetric perturbation) it adds the Fermi-level shift of each RESERVOIR,
    //! \f$\delta\mu_r=\sum_{b\in r}w_b\sum_n D_n\delta F_{nn}/\sum_{b\in r}w_b\sum_n D_n\f$ with \f$D_n=g f'_n\f$,
    //! so every reservoir keeps its electron count (\f$\delta f_n=f'_n(\delta\varepsilon_n-\delta\mu)\f$).
    //! An integer rule has \f$f'\equiv0\f$, so it shifts nothing.
    //! \warning Call Gap(rule) first: an ungated integer pair throws inside the weight (a broken invariant).
    BlockPairs ApplyR0(const SelectionRule& rule, const BlockPairs& dF) const;
    //! \f$\sum_b w_b\sum_{mn}\bar a_{b,mn}\,x_{b,mn}\f$ -- the BZ-weighted pairing of an operator with a
    //! first-order density: an expectation value's first-order change, per unit cell.
    dcmplx Contract(const BlockPairs& a, const BlockPairs& x) const;
    //! \brief The HERMITIAN part of \a x.  The response to a Hermitian perturbation lives in this subspace; a Krylov
    //! solver needs the projection because its late basis vectors come out of heavy Gram-Schmidt cancellation that
    //! AMPLIFIES rounding-level asymmetry (measured 1.4e-8 relative on the H2O LDA FD kernel).
    //!  * q = 0 / Invariant (every block its own partner): \f$(X+X^\dagger)/2\f$ per block.
    //!  * a TRIM q (q ≡ -q, so the (k+q, k) pair's conjugate partner (k, k+q) is in the same set):
    //!    \f$X_{k+q,k}\leftarrow(X_{k+q,k}+X_{k,k+q}^\dagger)/2\f$ -- the q = 0 rule is its c == b case.
    //!  * a non-TRIM q: the IDENTITY -- the partner lives in the -q problem, so nothing here constrains it.
    BlockPairs HermitianPart(const BlockPairs& x, const SelectionRule& rule) const;
    //! \brief Every orbital rotation of a block ONTO ITSELF that moves charge: the pairs (i, a) with \f$f_i-f_a\f$ above roundoff, in
    //! block order, then a, then i.  An integer fill gives the occupied -> virtual pairs; a rotation between two equally filled orbitals
    //! changes no density and is left out (it is redundant).  The eigenvalues must be the CANONICAL ones (F diagonal in the stored
    //! orbitals), which the orbital Hessian's diagonal assumes; every SCF solver here ends on a diagonalisation, so they are.
    //! A smeared fill's pairs are listed too, but an orbital Hessian at fixed occupations is not the free energy's Hessian there: that
    //! is the caller's policy (doc/MinimumCheckPlan.md M6).
    std::vector<OrbitalRotation> OrbitalRotations() const;
    //! \brief The FLAT vector a Krylov solver works on (ruling Q3): every block pair's matrix, in block order,
    //! column-major.  The orbital basis is orthonormal, so the solver's Euclidean inner product is the right one.
    cvec_t     Pack  (const BlockPairs& x) const;
    //! The inverse of Pack, on \a rule's pairs (it fixes each matrix's shape: bra orbitals x ket orbitals).
    BlockPairs Unpack(const cvec_t& v, const SelectionRule& rule) const;

private:
    std::vector<ReferenceBlock>    itsBlocks;
    std::unique_ptr<OccupancyRule> itsRule;
    std::optional<double>          itsNoise;
    FoldedBlocks                   itsFolded;
};

} // namespace
