// File: BasisSet/PlaneWave/Evaluators/Evaluator.C  Plane-wave grid evaluator.
//! \file BasisSet/PlaneWave/Evaluators/Evaluator.C
//! \brief Plane-wave grid evaluator.
//! \ingroup qcPlaneWave_BS
//
// The plane-wave analog of the molecular Evaluators (BasisSet/Gaussian/Evaluators): the pure grid
// geometry of a plane-wave block -- the reciprocal lattice, the crystal momentum k, the cutoff set
// {G} -- lives HERE, in one place, and the evaluator ANSWERS the grid-geometry questions (evaluate a
// plane wave at r, the overlap/kinetic matrices, the reusable G-space potential assembly).  A concrete
// lattice IBS then IS-A PW_Evaluator (a sibling base subobject reached by the templated Lattice::*_IBS
// mixins via dynamic_cast, exactly as EOrbital_1E_IBS<E> reaches its NR_Evaluator), so the ORBITAL
// plane-wave basis and its (density-fit) auxiliary basis SHARE this evaluator instead of duplicating
// op(r)/overlap/etc.  The spec it satisfies (isLattice_{1E,DFT}_Evaluator + the mixins) lives in the core,
// qchem.BasisSet.Lattice_IBS -- an engine knows nothing of the spec, it merely meets it (TaxonomyPlan §1.7).
//
// Scope note: the density-driven G-space assembly (rho-tilde -> Hartree, the FFT XC route) is currently
// kept on the concrete PlaneWave_IBS -- it is orbital-only (an auxiliary fit basis does not answer it) and
// the lattice regression tests drive those methods directly on the concrete basis.  The evaluator carries
// the grid DATA + the tier the fit basis reuses; the accessors below let the IBS's G-space methods read
// that shared data.
export module qchem.BasisSet.PlaneWave.Evaluators;
import std.compat;
export import qchem.ReciprocalLattice;   // ReciprocalLattice / UnitCell (the B cell; source of G, |k+G|)
export import qchem.BasisSet.PairProjection;   // ΔG_Map, PairProjection
export import qchem.BasisSet.G_FieldEvaluator;  // the abstract grid-engine seam PW_Evaluator implements
export import qchem.BasisSet.G_RasterSpectralDerivative;   // the raster's spectral gradient / divergence (GGA on the uniform XC grid)
export import qchem.Mesh.RasterGrid;     // the r-grid object a grid evaluator is BUILT FROM, and the registry (S3b, qcMesh)
import qchem.Types;                      // ivec3_t, rvec3_t, rvec_t, rvec3vec_t, cvec_t, cvec3vec_t, chmat_t, dcmplx
import qchem.Structure;                  // Structure, Atom (MakeFourierDensity's structure-factor sum)

export namespace qchem::BasisSet::PlaneWave
{

//! \brief The FFT-raster POLICY (doc/GPWPlan 0.5(a)) -- a policy enum, not a numeric dial:
//! \c AliasFree (default): divisions \f$4m+1\f$ resolve the full DIFFERENCE set \f$\{G-G'\}\f$, so the
//! product of ANY two ball waves is sampled exactly and the raster is a true quadrature for every
//! \f$\langle G|f|G'\rangle\f$ -- discretization error lives ONLY in the ball radius (N is never a physics
//! dial).  \c BallOnly (CP2K's bet): divisions \f$2m+1\f$ resolve the ball alone; products of two ball
//! waves ALIAS, the fold-back accepted as discretization error controlled by Ecut -- \f$\sim 8\times\f$
//! fewer raster points.  Under the 0.5(f2) RAW collocated XC feed the pointwise samples stay analytically
//! exact on ANY raster, so BallOnly's aliasing touches only the quadrature/Poisson accuracy -- exactly
//! CP2K's own arrangement; the A/B is the measurement.
enum class RasterPolicy { AliasFree, BallOnly };

//! \brief A raster STATED by its inscribed Nyquist radius \f$G_N\f$ (bohr\f$^{-1}\f$): on EVERY axis
//! \f$N=\max(2m+1,\max_i\lceil G_N|a_i|/\pi\rceil)\f$ (isotropic, as the policy rasters: the imposed star-average needs it) -- the ball's own raster (\c BallOnly's), raised until
//! \f$\min_i\pi N_i/|a_i|\ge G_N\f$.  GPW sizes its grids this way, from the accuracy target (doc/GridEpsilonPlan.md §1
//! row 1: \f$G_N^2\ge x\,p\f$ for the tightest pair \f$p\f$ a level serves); \f$G_N=0\f$ is the ball's own raster.  The plane-wave
//! orbital path keeps \c RasterPolicy (its products of two ball waves are what \c AliasFree resolves exactly).
struct NyquistRaster { double G=0.0; };
//! \brief A raster STATED by its FFT divisions \a N, exactly: \f$N\f$ must hold the ball's own raster (\f$2m+1\f$ per axis) and be
//! 5-smooth (the FFT menu), else the constructor's first \c FFTGrid() THROWS -- never a silent round-up.  CLIENT: the GPW completion rung
//! on an integer multiple of L0's raster (\c XCRungFeed::RungMultiple), whose points must CONTAIN L0's, so its N is the multiple and
//! nothing else (lane A 2026-11-26).
struct StatedRaster { ivec3_t N; };
//! \brief A raster STATED by its FFT divisions \a N (as \c StatedRaster) whose \f$\{G\}\f$ is the raster's WHOLE CUBE, not the cutoff
//! sphere: every index with \f$|m_i|\le\lfloor(N_i-1)/2\rfloor\f$, k = 0 only.  The set is closed under \f$m\to-m\f$ (a real field's
//! coefficients pair), so an even \f$N\f$ leaves out its unpaired Nyquist plane \f$m_i=-N_i/2\f$.  The cutoff then only names the level
//! (routing, reports); the G set keeps what the raster resolves along its diagonals too.  CLIENT: GPW's ladder under \c policy.cp2kCompat
//! (\c GPWTolerances::levelCube): CP2K's grids carry NO spherical cutoff (its \c PW_GRID| "spherical cutoff: NO"), and a level that drops
//! the cube's corners loses the sharpest pairs' density there -- 158 uHa of Hartree on NaF VALENCE-LOWQ-SR at 800 Ry (lane S 2026-12-10).
//! Not closed under a non-orthogonal cell's point group: a cube level never serves an imposed run.
struct CubeRaster { ivec3_t N; };

//! \brief WHICH terms the density raster serves -- the field-sharpness ROUTING policy (doc/GPWPlan1.md
//! "Becke XC grid").  \c HartreeXC (default): the raster feeds both Hartree and the pointwise XC, so the
//! grid-level routing floors every density pair at the XC field's core sharpness \f$\beta=\tfrac23
//! \alpha_{\max}\f$ (\f$V_{xc}\sim\rho^{1/3}\f$ -- the diving-ghost cure).  \c HartreeOnly: the XC runs
//! OFF-raster (the Becke atom-centred mesh), the raster serves only the G-space Poisson solve -- a
//! SMOOTHING operator -- so diffuse density pairs route by their OWN bandwidth onto coarse ladder levels
//! (small streams; the honest diffuse-basis setup speedup, no screening-tolerance games).  Selecting
//! \c HartreeOnly with the uniform (pair/raster) XC quadrature would under-resolve \f$V_{xc}\f$ -- it is the Becke-route partner.
enum class RasterFields { HartreeXC, HartreeOnly };

//! \brief The ORBITAL evaluator of a plane-wave block: holds \f$(B,k,E_{cut},\{G\})\f$ and answers the per-k,
//! orbital questions -- evaluate a wave at \a r, the overlap/kinetic/nuclear/potential matrices, the D-free
//! 3-centre tensors.  It is GRID-FREE by design: the FFT/Poisson density grid (a stored \c qcMesh::RasterGrid)
//! lives on \c PW_Grid_Evaluator below, carried only by the auxiliary density/fit basis -- so an orbital block
//! never drags the grid it does not use (and GPW's Gaussian orbital evaluator, a grid-free sibling, reuses that
//! same grid for its density).  A concrete IBS derives this as a base subobject and the Lattice::*_IBS mixins
//! forward the interface virtuals to it (\c dynamic_cast, the atom \c Cast() pattern), so the polymorphic dtor is required.
class PW_Evaluator
{
public:
    //! Build the cutoff set \f$\{G:\tfrac12|k+G|^2<E_{cut}\}\f$ from the reciprocal lattice, the fractional
    //! crystal momentum \a k, and the energy cutoff (Hartree).  \a raster selects the FFT-raster policy
    //! (\c AliasFree default; the enum doc above).
    PW_Evaluator(const ReciprocalLattice& recip, const rvec3_t& k, double Ecut,
                 RasterPolicy raster = RasterPolicy::AliasFree);
    //! The same cutoff set on a raster stated by its Nyquist radius (\c NyquistRaster).
    PW_Evaluator(const ReciprocalLattice& recip, const rvec3_t& k, double Ecut, NyquistRaster raster);
    //! The same cutoff set on a raster stated by its divisions (\c StatedRaster).
    PW_Evaluator(const ReciprocalLattice& recip, const rvec3_t& k, double Ecut, StatedRaster raster);
    //! The raster's whole cube as the \f$\{G\}\f$ (\c CubeRaster; \a k must be 0, else it THROWS).
    PW_Evaluator(const ReciprocalLattice& recip, const rvec3_t& k, double Ecut, CubeRaster raster);
    virtual ~PW_Evaluator() = default;

    // --- grid data + accessors (the shared state; the IBS G-space methods read through these) ---
    size_t                      size()          const {return itsG.size();}
    const std::vector<ivec3_t>& Gs()            const [[clang::lifetimebound]] {return itsG;}
    ivec3_t                     GetGIndex(size_t i) const {return itsG[i];}      //!< reciprocal index \f$m\f$ of wave \a i
    rvec3_t                     GetGCartesian(const ivec3_t& m) const;           //!< \f$G=B\,m\f$ (Cartesian a.u.)
    double                      Volume()        const {return itsVolume;}        //!< direct cell volume \f$V\f$
    double                      Ecut()          const {return itsEcut;}          //!< energy cutoff (Hartree)
    const ReciprocalLattice&    Recip()         const [[clang::lifetimebound]] {return itsRecip;}         //!< reciprocal cell (matrix \f$B\f$)
    rvec3_t               kFrac()         const {return itsk;}             //!< fractional crystal momentum \f$k\f$

    // --- the shared evaluation tier (an auxiliary fit basis reuses these unchanged) ---
    cvec_t     Eval        (const rvec3_t& r) const;   //!< \f$e^{i(k+G)\cdot r}/\sqrt V\f$ per wave (VectorFunction op())
    cvec3vec_t EvalGradient(const rvec3_t& r) const;   //!< \f$i(k+G)\,e^{i(k+G)\cdot r}/\sqrt V\f$ per wave

    // --- 1E matrices (matrix-delivery, orbital tier) ---
    chmat_t OverlapMatrix() const;   //!< Identity (plane waves orthonormal over the cell)
    chmat_t KineticMatrix() const;   //!< diagonal \f$|k+G|^2=\langle p^2\rangle\f$ (no 1/2)
    //! \brief Bare-Coulomb electron-nucleus attraction \f$\langle G|V|G'\rangle=-\frac{4\pi}\Omega\sum_a
    //! Z_a e^{-i\Delta G\cdot\tau_a}/|\Delta G|^2\f$ (\f$\Delta G=0\f$ dropped): the 1E nuclear block, the
    //! plane-wave analogue of the atom evaluator's \f$Z\langle a|1/r|b\rangle\f$.  Drives \c MakeNuclear.
    chmat_t NuclearMatrix(const Structure* cl) const;
    //! \brief Reusable local-potential assembly \f$\langle G|V|G'\rangle=\frac1\Omega\sum_a f(Z_a,|\Delta
    //! G|^2)e^{-i\Delta G\cdot\tau_a}\f$ (\f$\Delta G=0\f$ dropped) from a per-species form factor \a f.
    //! \c NuclearMatrix is this with \f$f=-4\pi Z/|\Delta G|^2\f$; a pseudopotential term reuses it verbatim.
    chmat_t LocalPotentialMatrix(const Structure* cl,
                                 const std::function<double(int Z, double g2)>& formFactor) const;

    //! \brief Assemble \f$\langle G|V|G'\rangle=\tilde V(m(G)-m(G'))\f$ from a caller-supplied G-space
    //! potential keyed by the reciprocal-index difference.  The plane-wave potential->orbital-matrix bridge
    //! (a Fourier lookup): the tensors' \c applyAdjoint closures use it (ex the Orbital_DFT_IBS<dcmplx>::MakeOverlap
    //! bridge).  NOT part of the lattice spec (\c isLattice_DFT_Evaluator): a G-vector lookup is a PW
    //! fit-family fact, not a T fact (TaxonomyPlan §1.7).  Named like its siblings \c OverlapMatrix / \c KineticMatrix /
    //! \c NuclearMatrix (an EVALUATOR method, distinct from the interface virtual it feeds -- as on the atom
    //! side -- so the concrete IBS inherits no name clash).  Also used internally by \c NuclearMatrix /
    //! \c LocalPotentialMatrix.
    chmat_t OverlapMatrix(const std::function<dcmplx(const ivec3_t&)>& Vtilde) const;

    // --- DFT 3-centre tensors (density-driven, orbital tier): the D-free reciprocal-space gathers over THIS
    //     engine's own {G}.  Drive the Orbital_DFT_IBS<dcmplx> MakeRepulsion3C/MakeOverlap3C (cached one level up). ---
    //! \brief Coulomb tensor \f$\langle G_iG_j|G_c\rangle=(4\pi/|G_c|^2)\,\delta_{G_c,G_i-G_j}/\Omega\f$: the
    //! delta support with the diagonal Poisson kernel filled (\f$\Delta m=0\to0\f$).
    PairProjection<dcmplx> Repulsion3CTensor() const;
    //! \brief Overlap tensor \f$\langle G_iG_j|G_c\rangle=\delta_{G_c,G_i-G_j}/\Omega\f$: the delta support,
    //! empty kernel (overlap metric).
    PairProjection<dcmplx> Overlap3CTensor() const;
    //! The tensors' applyAdjointPullback: identically zero (a plane wave has no centre).  §13.2, lane B.
    static std::function<rvec3vec_t(const std::function<dcmplx(const ivec3_t&)>&, const chmat_t&, const Structure*)> ZeroPullback();
    //! The tensors' applyAdjointVirial: identically zero (the pair counts are fixed by the G indices under the frozen rule).
    //! CellHalf_Design §5, lane H.
    static std::function<rmat3d_t(const std::function<dcmplx(const ivec3_t&)>&, const chmat_t&, const Structure*)> ZeroVirial();
private:
    //! The tensors' PairProjection<dcmplx>::applyAdjoint (field->matrix backward): \f$\langle i|f|j\rangle=f(m_i-m_j)\f$, the
    //! plane-wave Fourier lookup (== \c OverlapMatrix), self-contained so it survives in the tensor cache.
    std::function<chmat_t(const std::function<dcmplx(const ivec3_t&)>&)> AdjointLookup() const;
public:

    // --- FFT grid RESOLUTION N (derived from THIS block's {G}); the grid ITSELF (the FFT quadrature) is on
    //     PW_Grid_Evaluator, which is built FROM the r-grid object on FFTGrid() below. ---
    ivec3_t AutoGrid() const;   //!< divisions per the RasterPolicy: 4m+1 (AliasFree) / 2m+1 (BallOnly), or per the stated NyquistRaster
    ivec3_t FFTGrid()  const;   //!< AutoGrid padded to 5-smooth numbers (the mixed-radix FFT menu)
    RasterPolicy Raster() const {return itsRaster;}   //!< the FFT-raster policy (printed by ReportGrids)

    //! Cache-key fragment identifying this block: \c "|k=..|Ecut=..|nG=..".
    std::string IDFragment() const;

private:
    ReciprocalLattice    itsRecip;  //!< reciprocal cell (matrix \f$B\f$); source of \f$G\f$ and \f$|k+G|\f$
    rvec3_t              itsk;      //!< fractional crystal momentum \f$k\f$
    double               itsEcut;   //!< energy cutoff (Hartree)
    double               itsVolume; //!< direct cell volume \f$V\f$ (for the \f$1/\sqrt V\f$ norm)
    RasterPolicy         itsRaster=RasterPolicy::AliasFree;   //!< the FFT-raster policy (0.5(a))
    double               itsNyquistG=-1.0;  //!< a STATED raster's G_N (>= 0), or -1: the RasterPolicy decides
    ivec3_t              itsStatedN=ivec3_t(0,0,0);  //!< a STATED raster's divisions (\c StatedRaster), or 0: the rules above decide
    std::vector<ivec3_t> itsG;      //!< surviving reciprocal index triples \f$m\f$ (\f$G=B\,m\f$)
    // AutoGrid()/FFTGrid() derive the FFT resolution N from itsG (an O(nG) scan called O(n^2) times in matrix
    // assembly), so cache them lazily.  Sentinels: {0,0,0} == not yet computed.
    mutable ivec3_t      itsAutoGrid = ivec3_t(0,0,0);
    mutable ivec3_t      itsFFTGrid  = ivec3_t(0,0,0);
};

//! \brief THE FFT DIVISIONS a \c PW_Evaluator on (\a recip, k = 0, \a Ecut, \a raster) answers from \c FFTGrid(), WITHOUT building its
//! \f$\{G\}\f$ (lane B 2026-12-01).  \c AutoGrid reads only the sphere's extreme index \f$m=\max_{G}\max_i|m_i|\f$, and that extreme is
//! found exactly by the SAME predicate \c BuildGs keeps a G by (the box \c LatticePointBounds, \f$|G|\le G_{max}\f$ and
//! \f$\tfrac12|G|^2<E_{cut}\f$, the same \c GetDistance arithmetic): per axis, step down from the box's bound and ask whether any kept point
//! has that index, a 2-D convex integer search (the quadratic's minimiser over the third index, rounded, its neighbours checked) --
//! \f$O(m)\f$ distance evaluations, no list.  CLIENT: the GPW raster ladder's SIZES (\c GpwRasterLadder::PredictSizes), which a
//! resource policy admits BEFORE any level is built: on an all-electron basis under a PP the ladder's G spheres were 8.7 GB.  The
//! ladder checks every level it builds against this answer, and THROWS on a disagreement.
ivec3_t PredictFFTGrid(const ReciprocalLattice& recip, double Ecut, NyquistRaster raster);
//! The same for a raster stated by its divisions: \a raster.N, once it holds the ball's own raster and is 5-smooth (else it THROWS,
//! as the evaluator's \c FFTGrid() would).
ivec3_t PredictFFTGrid(const ReciprocalLattice& recip, double Ecut, StatedRaster raster);

//! \brief The DENSITY/FIT evaluator: a \c PW_Evaluator PLUS the FFT/Poisson grid (a held, k-independent
//! \c qcMesh::RasterGrid) and the \c G_FieldEvaluator face.  The auxiliary density/potential fit basis
//! (\c PlaneWaveFit_IBS) carries THIS; the orbital basis carries the grid-free \c PW_Evaluator.  (GPW's
//! density grid is a \c PW_Grid_Evaluator too -- the density lives on a plane-wave grid whatever the orbitals
//! are -- so this is shared across the plane-wave and GPW density paths.)  The grid virtuals delegate to the
//! held engine; \c FieldCoeffs / \c MakeFourierDensity iterate this block's own \f$\{G\}\f$ (from the base).
class PW_Grid_Evaluator
    : public PW_Evaluator
    , public virtual G_FieldEvaluator     // evaluate a fitted field (the ortho fitters' op(r))
    , public virtual G_RasterTransform    // the {r}<->{G} FFT pair (raster-only, by construction)
    , public virtual G_StructureFactor    // the SAD seed's analytic rho-tilde
    , public virtual G_SpectralFilter     // the mixer's raster Kerker step
    , public virtual G_PoissonKernel      // 4pi/|G|^2 for the matrix-free Hartree ENERGY
    , public virtual G_RasterSpectralDerivative   // the spectral gradient / divergence on my raster (GGA on the uniform XC grid)
{
public:
    //! \brief A grid evaluator BUILT FROM the r-grid object it is handed (GridOwnershipDesign S3b): \a ball is the plane-wave set (its
    //! \f$\{G\}\f$, which ANSWERS the raster it requires, \c FFTGrid()), \a grid the policy layer's r-grid object on that raster
    //! (\c qcMesh::RasterGridRegistry).  It never builds or resizes a grid.  THROWS when \a grid is null or is not on \a ball's cell and raster.
    PW_Grid_Evaluator(const PW_Evaluator& ball, std::shared_ptr<const qcMesh::RasterGrid> grid);
    //! The same, the r-grid object asked of \a grids for \a ball's answer (one object per distinct raster).
    PW_Grid_Evaluator(const PW_Evaluator& ball, qcMesh::RasterGridRegistry& grids) : PW_Grid_Evaluator(ball, RasterOf(ball, grids)) {}
    //! The r-grid object \a ball requires, asked of \a grids: the cell handed over as its matrices (qcMesh imports no lattice).
    static std::shared_ptr<const qcMesh::RasterGrid> RasterOf(const PW_Evaluator& ball, qcMesh::RasterGridRegistry& grids);

    //! \copydoc BasisSet::G_PoissonKernel::CoulombKernel
    //! The lattice metric owns the physics; this is the fit basis's seam onto it.
    double CoulombKernel(const ivec3_t& dm) const override      {return Recip().CoulombKernel(dm);}
    //! \copydoc BasisSet::G_PoissonKernel::CoulombKernelStrain
    rmat3d_t CoulombKernelStrain(const ivec3_t& dm) const override {return Recip().CoulombKernelStrain(dm);}

    //! Fractional \f$(i/n)\f$ FFT grid (exposed for the direct-grid unit-test oracles).
    std::vector<rvec3_t> UniformGrid(const ivec3_t& n) const {return itsGrid->UniformGrid(n);}

    // Quadrature / G_RasterTransform / G_SpectralFilter: the points+weights and the pure {r}<->{G} FFT
    // transforms, delegated to the held k-independent grid engine.
    //! The raster as points+weights (corners \f$i/N\f$, weight \f$\Omega/N_{pts}\f$).  NON-virtual and
    //! not a capability face: what a consumer may ask about the raster -- its size, a sampling, its
    //! quadrature rule, the FFT pair -- is on \c G_RasterTransform, so no consumer needs the mesh itself.
    const qcMesh::Mesh& Mesh() const                            {return itsGrid->Mesh();}
    //! The raster's points alone -- \c Mesh().Points(), the name the collocation paths ask by (non-virtual:
    //! it is a convenience over the Quadrature face, not a capability of its own).
    const rvec3vec_t& GridPoints() const                        {return itsGrid->GridPoints();}
    size_t   RasterSize () const override                       {return itsGrid->Mesh().size();}
    rvec_t   Sample     (const ScalarFunction<double>& f) const override {return f(itsGrid->GridPoints());}
    rvec_t   RhoOnGrid  (const ΔG_Map& rhoTilde) const override {return itsGrid->RhoOnGrid(rhoTilde);}
    cvec_t   ForwardFFT (const rvec_t& V) const override        {return itsGrid->ForwardFFT(V);}
    //! Complex-input forward FFT (general-k Bloch products); non-virtual sibling of the \c G_FieldEvaluator
    //! real overload above -- GPW's density collocation calls it directly on the concrete grid evaluator.
    cvec_t   ForwardFFT (const cvec_t& V) const                 {return itsGrid->ForwardFFT(V);}
    //! Dense inverse of \c ForwardFFT (physical coefficients -> real field, no normalisation); the raw-XC
    //! spectral transfers use the pair (doc/GPWPlan 0.5(f2)).  Non-virtual, like the complex \c ForwardFFT.
    rvec_t   BackwardFFT(const cvec_t& c) const                 {return itsGrid->BackwardFFT(c);}
    //! The complex siblings (no real part taken) -- a Bloch-q transition field's periodic part is complex.
    cvec_t   ComplexBackwardFFT(const cvec_t& c) const          {return itsGrid->ComplexBackwardFFT(c);}
    cvec_t   ComplexFieldOnGrid(const ΔG_Map& c) const          {return itsGrid->ComplexFieldOnGrid(c);}
    rvec_t   ApplySpectralFilter(const rvec_t& f, const std::function<double(double g2)>& k) const override
                                                                {return itsGrid->ApplySpectralFilter(f,k);}
    std::array<rvec_t,3> SpectralGradient  (const rvec_t& f) const override                {return itsGrid->SpectralGradient(f);}
    rvec_t               SpectralDivergence(const std::array<rvec_t,3>& w) const override  {return itsGrid->SpectralDivergence(w);}
    dcmplx   GridCoeff  (const cvec_t& Vt, const ivec3_t& dm) const override {return itsGrid->GridCoeff(Vt,dm);}
    //! \f$\int f\,d^3r\f$ by the raster's own uniform rule, \f$(\sum_g f_g)\,\Omega/N_{pts}\f$ -- the
    //! \c G_RasterTransform face's quadrature.  Algebraically \c qcMesh::Integrate over \c Mesh(); kept as
    //! this summation order because the periodic energies are pinned to 10 digits against it.
    double   Integral   (const rvec_t& f) const override        {return itsGrid->Integral(f);}
    //! \brief Announce THIS grid into the run report as \c <role>, one level into the caller's context -- \f$N\f$, total points, and
    //! the real-space spacing \f$\Delta r_i=|a_i|/N_i\f$ (a.u.).  Called by the OWNING fit basis at ITS construction with the role its
    //! factory knows ("vxcFitGrid" / "densityFit") -- providers self-report; no external trigger (user ruling 2026-08-16).  Non-virtual:
    //! reporting is the owning fit's own act, not a G_FieldEvaluator capability.  The cell does the formatting (UnitCell is the one owner).
    void     AnnounceGrid(const std::string& role) const;
    double   EvalField        (const ΔG_Map& c, const rvec3_t& r) const override {return itsGrid->EvalField(c,r);}
    rvec3_t  EvalFieldGradient(const ΔG_Map& c, const rvec3_t& r) const override {return itsGrid->EvalFieldGradient(c,r);}
    //! Gather \f$c(G)=\tilde V(G)\f$ over this evaluator's \f$\{G\}\f$ (the fitted field for op(r) plotting).
    ΔG_Map   FieldCoeffs(const cvec_t& Vt) const override;
    //! \copydoc BasisSet::G_FieldEvaluator::ProjectField
    ΔG_Map   ProjectField(const rvec3vec_t& pts, const rvec_t& w, const rvec_t& vals) const override;
    //! Analytic structure-factor density over this evaluator's \f$\{G\}\f$ (the SAD seed's \f$\tilde\rho\f$; grid-free).
    ΔG_Map   MakeFourierDensity(const Structure* atoms,
                          const std::function<double(int Z, double g2)>& formFactor) const override;

private:
    std::shared_ptr<const qcMesh::RasterGrid> itsGrid; //!< the r-grid object (A, B, Omega, N); shared across k and fits (S3b)
};

} //namespace
