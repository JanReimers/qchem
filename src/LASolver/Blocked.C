// File: LASolver/Blocked.C  One LASolver per spatial block of a run, and the blocked eigen-solution it gives.
//! \file LASolver/Blocked.C
//! \brief One LASolver per spatial block of a run, and the blocked eigen-solution it gives.
//! \ingroup qcLASolver
//
// User rulings 2026-12-14 on lane B's blocked LASolver / WF / CD note:
//   Q1 "Blocked_LASolver, in general: Blocked_* everywhere, for one vocabulary";
//   Q2 "Yes BlockedEigen" (a record of its own, not a loosened BlockedMatrix);
//   Q3 "yes": a module of qcLASolver, NOT re-exported by the qchem.LASolver hub;
//   Q4 "calculation builds it and owns it": the facade builds one per run, and the frames on its basis borrow it.
// The user's idea (2026-12-13): "a BlockLASolver that mirrors LASolver but works on BlockedMatrix".  S is block-diagonal by symmetry, so
// one solver per SPATIAL block serves every spin channel of that block (both spins share V: a polarized run used to build each twice).
// The orthoTol-trimmed transform depends on a run setting, so it lives here, with the run's OrthoChoice, and nowhere else.
//
// Pure linear algebra keyed by symmetry: it knows no basis type.  Bodies in Imp/Blocked.C.
export module qchem.LASolver.Blocked;
import std.compat;
export import qchem.LASolver;                   // LASolver<U>, Ortho
export import qchem.LASolver.BlockedSpectrum;   // SpatialBlockedSpectrum: each block's S and its eigendecomposition
export import qchem.Symmetry.BlockedMatrix;     // BlockedMatrix: the Irrep-keyed (spin in the key) matrices it solves

export namespace qchem
{

//! \brief A run's orthogonalisation choice, the three numbers \c LASolver::Factory takes.  The POLICY layer states it once per run (the
//! facade's setup), and every frame on that run's basis reads it here instead of re-deriving it.
struct OrthoChoice
{
    Ortho  ortho    = Auto;
    double tol      = 0.0;   //!< \c LASolver::Factory's TruncationTolerance (>= 0: 0 keeps all, > 0 an absolute floor; Auto's lambda_min)
    size_t numBands = 0;     //!< keep the lowest \a numBands eigenpairs (Orthonormal only); 0 = all
    //! Per spatial block floors that override \c tol (the policy layer's per-block lambda_min: OrthoDropFloor's gap rule, user ruling
    //! 2026-12-19 "per block"); a block absent here takes \c tol.
    std::map<SpatialIrrep, double> blockTol;
    double TolFor(const SpatialIrrep& g) const {const auto i=blockTol.find(g); return i==blockTol.end() ? tol : i->second;}
    //! One block's solver with no overlap set yet (a frame on an S no basis caches: a saved state's): the uniform \c tol.
    template <class U> std::unique_ptr<LASolver<U>> MakeSolver() const {return std::unique_ptr<LASolver<U>>(LASolver<U>::Factory(ortho, tol, numBands));}
    //! Spatial block \a g's solver at its own floor.
    template <class U> std::unique_ptr<LASolver<U>> MakeSolver(const SpatialIrrep& g) const
    {return std::unique_ptr<LASolver<U>>(LASolver<U>::Factory(ortho, TolFor(g), numBands));}
};

//! \brief The overlap restricted to a frame's KEPT span, in that span's own directions: with V the frame (V^H S V = I, n x m), S on span(V)
//! in a Euclidean-orthonormal basis Q = V W diag(1/sigma) (V^H V = W diag(sigma^2) W^H) is diag(1/sigma^2).  So \c lambda = 1/sigma^2,
//! ascending, and \c u = Q (n x m, unit columns): for a canonical (Eigen) frame these are S's kept eigenpairs; for a pivoted one the
//! spectrum of the kept AOs' S_11.  \c lambda[0] is the kept block's actual lambda_min.
template <class U> struct KeptSpectrum
{
    rvec_t   lambda;
    mat_t<U> u;
};

//! \brief One block's eigen-solution: the AO coefficients \c C (columns), the eigenvalues \c e (ascending), and, from \c SolveOrtho
//! only, the orthonormal-frame coefficients \c Cprime (C = V C').  \c Solve back-transforms in one step and leaves \c Cprime empty (0x0).
template <class U> struct EigenBlock
{
    mat_t<U> C;
    mat_t<U> Cprime;
    rvec_t   e;
};

//! \brief A run's eigen-solution, one \c EigenBlock per \c Irrep (spin in the key), a real block in the real map.  Built by
//! \c Blocked_LASolver; read by irrep.  A lookup of an irrep not held, or held at the other scalar, THROWS naming it.
class BlockedEigen
{
    template <class U> using map_t = std::map<Irrep, EigenBlock<U>>;
public:
    template <class U> const EigenBlock<U>& Of(const Irrep& irr) const
    {
        const map_t<U>& m=Blocks<U>();
        const auto i=m.find(irr);
        if (i==m.end())
            throw std::out_of_range("BlockedEigen: no "+std::string(std::is_same_v<U,double> ? "real" : "complex")+" block for irrep "
                                    +irr.Label()+(Has(irr) ? " (it is held at the other scalar)" : ""));
        return i->second;
    }
    bool   Has (const Irrep& irr) const {return itsReal.contains(irr) || itsComplex.contains(irr);}
    size_t size()                 const {return itsReal.size()+itsComplex.size();}
    //! The irreps held at scalar \a U, in \c Irrep order: a view, valid while this record lives.
    template <class U> auto Irreps() const {return std::views::keys(Blocks<U>());}
private:
    friend class Blocked_LASolver;
    //! THROWS if \a irr is already held, in either map.
    template <class U> void Insert(const Irrep& irr, EigenBlock<U>&& b)
    {
        if (Has(irr)) throw std::logic_error("BlockedEigen: irrep "+irr.Label()+" solved twice");
        if constexpr (std::is_same_v<U,double>) itsReal.emplace(irr, std::move(b)); else itsComplex.emplace(irr, std::move(b));
    }
    template <class U> const map_t<U>& Blocks() const
    {
        if constexpr (std::is_same_v<U,double>) return itsReal; else return itsComplex;
    }
    map_t<double> itsReal;
    map_t<dcmplx> itsComplex;
};

//! \brief One \c LASolver per SPATIAL block of a run, built once from the blocked overlap spectrum under one \c OrthoChoice.
//!
//! Every block of an \c Irrep-keyed matrix {ms, Γ} is solved on its spatial block Γ's solver, so the spin channels of one spatial block
//! share one transform V.  The whole-run calls (\c Solve, \c SolveOrtho, \c Transform) run the blocks through \c qchem::OuterFor: each
//! block writes only its own slot and the record is filled in block order afterwards, so the answer is BIT-IDENTICAL for any thread
//! count.  A block of the matrix with no spatial block here, a size that differs from it, or a scalar that differs from it THROWS.
//!
//! Its own per-block clients (a frame on one block) read a block's solver with \c Of<U>(Γ); a scalar mismatch THROWS.  Move-only: the
//! run owns it (ruling Q4), and clients borrow it by reference.
class Blocked_LASolver
{
    template <class U> using map_t = std::map<SpatialIrrep, std::unique_ptr<const LASolver<U>>>;
public:
    //! A solver for every block of \a spectrum, built serially (a spectrum diagonalises on a solver's first ask and reports its bytes
    //! under the caller's report scope, which is one thread's).
    Blocked_LASolver(const SpatialBlockedSpectrum& spectrum, const OrthoChoice& choice);
    Blocked_LASolver(Blocked_LASolver&&) noexcept = default;
    Blocked_LASolver& operator=(Blocked_LASolver&&) noexcept = default;

    const OrthoChoice&            Choice  () const {return itsChoice;}
    //! The spectra the solvers were built on: a client that holds a basis block checks it against its block's size (the wave function).
    const SpatialBlockedSpectrum& Spectrum() const {return itsSpectrum;}
    //! Spatial block \a g's solver, at its constructed scalar \a U.  THROWS if absent or held at the other scalar.
    template <class U> const LASolver<U>& Of(const SpatialIrrep& g) const;
    bool Has(const SpatialIrrep& g) const {return itsReal.contains(g) || itsComplex.contains(g);}

    //! Every block of \a H: H' = V† H V, eigen-solve, back-transform (\c LASolver::Solve), on its spatial block's solver.
    BlockedEigen  Solve     (const BlockedMatrix& H) const;
    //! Every block of \a Hprime, already in the orthonormal frame (\c LASolver::SolveOrtho): \c C and \c Cprime both filled.
    BlockedEigen  SolveOrtho(const BlockedMatrix& Hprime) const;
    //! Every block of \a M: M' = V† M V (\c LASolver::Transform).
    BlockedMatrix Transform (const BlockedMatrix& M) const;

    //! THE RUN'S CONDITIONING, ONCE (user rulings Q1-Q4 2026-12-14; stage c1): cursor-relative report fields (the caller opens the
    //! scope) when any block's orthonormal frame is SMALLER than the block, i.e. the run's ortho dropped near-null overlap modes: the
    //! choice, the total dropped, and a row per dropping block {block, n, m}.  Silent when every frame keeps every direction (a
    //! well-conditioned basis, the common case).  The solver's own per-block evidence line on cerr ("[ortho] ...") is unchanged; a
    //! polarized run now prints it once per spatial block, not once per spin.  Returns the total number of dropped modes.
    size_t ReportConditioning() const;
    //! The near-null overlap modes the run's frames drop, over every block (0: every frame keeps every direction).  A caller opens its
    //! report scope for \c ReportConditioning only when this is nonzero.
    size_t DroppedModes() const;
    //! Spatial block \a g's \c KeptSpectrum, from its solver's frame (BackTransform of the identity).  THROWS if \a g is absent at \a U.
    template <class U> KeptSpectrum<U> Kept(const SpatialIrrep& g) const;
    //! Every block's kept lambda_min (\c Kept(g).lambda[0]), real blocks then complex, keyed by block.
    std::map<SpatialIrrep, double> KeptLambdaMin() const;

private:
    template <class U> const map_t<U>& Solvers() const
    {
        if constexpr (std::is_same_v<U,double>) return itsReal; else return itsComplex;
    }
    //! The spatial block of \a irr's solver, checked against the block's size \a n.  THROWS, naming the irrep.
    template <class U> const LASolver<U>& SolverFor(const Irrep& irr, size_t n, const char* who) const;
    SpatialBlockedSpectrum itsSpectrum;   //!< shares of the run's spectra (the sizes the blocks are checked against)
    OrthoChoice            itsChoice;
    map_t<double>          itsReal;
    map_t<dcmplx>          itsComplex;
};

} // namespace qchem
