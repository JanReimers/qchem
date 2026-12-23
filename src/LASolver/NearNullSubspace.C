// File: LASolver/NearNullSubspace.C  Each overlap block's near-null directions, and an orbital's weight in them (the SCF trace's nnW).
//! \file LASolver/NearNullSubspace.C
//! \brief Each overlap block's near-null directions, and an orbital's weight in them (the SCF trace's nnW).
//! \ingroup qcLASolver
//
// OpenWork §3 "An iteration column that says BASIS CONDITIONING vs GRIDS when an SCF fails" (user 2026-12-18: "Maybe we need another
// column in the iteration log.  Something that (immediatly) points us in the right direction (grids vs. orbital basis conditioning) when
// convergence fails."; on the nnW proposal: "yes this sounds like a very good idea").  LiCoO2 TZV2P k222 cost two days of probes to learn
// that its failing SCF parked frontier levels in S's near-null directions (lambda to 1.4e-6), where a level is junk.  This is the
// quantity those probes read, made cheap enough for every iteration.
//
// Pure linear algebra keyed by symmetry, beside the spectrum it is built from: it knows no basis type and holds no density.
export module qchem.LASolver.NearNullSubspace;
import std.compat;
export import qchem.LASolver.BlockedSpectrum;   // SpatialBlockedSpectrum, SpatialIrrep
export import qchem.LASolver.Blocked;           // Blocked_LASolver: the run's frames, whose KEPT spans the trace reads

export namespace qchem
{

//! \brief The NEAR-NULL SUBSPACE of a basis: in each overlap block S_Γ = U diag(λ) U^H, the eigenvectors whose λ_k lies below a stated
//! level, built ONCE per basis from the basis's cached spectrum (a pure function of the basis: it never changes in an SCF).
//!
//! THE WEIGHT of an orbital C of block Γ in it is the fraction of its S-norm carried by those directions:
//! \f[ w(C) = \frac{\sum_{\lambda_k<\lambda_{nn}} \lambda_k\,|u_k^H C|^2}{C^H S C}, \qquad 0\le w\le 1, \f]
//! since C = Σ_k a_k (u_k/√λ_k) with a_k = √λ_k u_k^H C, and C^H S C = Σ_k |a_k|².  w ≈ 1: the orbital lives in directions whose function
//! is a near-cancellation of basis functions, where any matrix error is amplified 1/λ (pin 32a's near-null symptom): suspect the BASIS.
//! w ≈ 0: the orbital lives where the basis is well conditioned, so a failure there points at the grids or the optimizer instead.
//! Cost: one m×n_nn product per orbital asked about (the trace asks for the frontier levels only).
class NearNullSubspace
{
public:
    //! The directions of every block of \a spectrum with λ below \a lambdaBelow (> 0, else THROWS).  Diagonalises each block once, on the
    //! spectrum's own cached eigendecomposition (shared with the run's LASolver frames).
    NearNullSubspace(const SpatialBlockedSpectrum& spectrum, double lambdaBelow);
    //! The directions of each block's KEPT span (\c Blocked_LASolver::Kept: S restricted to what the frame keeps) with lambda below
    //! \a lambdaBelow: what the SCF trace reads, so nnW means "the kept directions between the run's floor lambda_min and the level" for
    //! a canonical and a pivoted frame alike (user ruling 2026-12-19).  Orbitals of the run live in the kept span, so their weight is
    //! exact there.
    NearNullSubspace(const Blocked_LASolver& frames, double lambdaBelow);

    double LambdaBelow() const {return itsLambdaBelow;}
    size_t Directions () const;              //!< the near-null directions over all blocks (0: the basis has no near-null mode)
    double LambdaMin  () const;              //!< the smallest λ over all blocks (+inf for no block)
    //! The weight w(C) of \a C, an orbital of the block \a g: 0 for a block with no near-null direction.  THROWS when \a g is not a block
    //! of the basis or \a C does not match its size (a wiring defect no caller can act on).
    template <class U> double Weight(const SpatialIrrep& g, const vec_t<U>& C) const;

private:
    template <class U> struct Block
    {
        hmat_t<U> S;        //!< S_Γ, a copy (for C^H S C), so this object never depends on the basis outliving it; m² is small beside the run
        rvec_t    lambda;   //!< the near-null λ_k, ascending
        mat_t<U>  u;        //!< their eigenvectors, as columns (m × n_nn)
    };
    template <class U> using map_t = std::map<SpatialIrrep, Block<U>>;
    template <class U> void AddBlocks(const SpatialBlockedSpectrum& sp, map_t<U>& m);
    template <class U> const map_t<U>& Blocks() const {if constexpr (std::is_same_v<U,double>) return itsReal; else return itsComplex;}

    double        itsLambdaBelow;
    map_t<double> itsReal;
    map_t<dcmplx> itsComplex;
};

} // namespace qchem
