// File: Mesh/RasterGrid.C  A periodic cell's FFT raster as an r-grid OBJECT, and the point's registry of them.
//! \file Mesh/RasterGrid.C
//! \brief A periodic cell's FFT raster as an r-grid OBJECT, and the point's registry of them.
//! \ingroup qcMesh
//
// The k-INDEPENDENT density/potential grid machinery shared by every periodic evaluator (plane waves and GPW).  Given the direct cell
// A, the reciprocal cell B, the direct-cell volume Omega, and an FFT grid resolution N, it answers the pure {r} <-> {G} FFT-quadrature
// questions -- sample points, forward/inverse transforms, coefficient lookup, real-space integration, and evaluating a G-space
// coefficient map as a real field.
//
// WHY IN qcMesh (user ruling 2026-12-22, "11 C, go with qcMesh"; GridOwnershipDesign S3b): a basis owns no grid object.  A plane-wave
// ball ANSWERS the raster it requires (PW_Evaluator::FFTGrid(), a value); the policy layer builds the r-grid OBJECT here from that
// answer and hands it to the fit (PW_Grid_Evaluator is built FROM it).  The raster is a mesh -- points, weights and the transforms that
// go with them -- so it lives beside qcMesh::Mesh.  It was PlaneWave::PeriodicGridEvaluator before S3b.
//
// THE CELL ARRIVES AS PLAIN NUMBERS (A, B as 3x3 matrices, Omega): qcStructure links qcMesh, so importing the lattice here would close a
// library cycle.  The caller (who holds a ReciprocalLattice) passes its matrices; G = B m and r = A f are the same products the cell's
// own ToCartesian forms, so every point and every G is the bits it was.  The grid ANNOUNCEMENT, which needs the cell's report
// formatting, stays with the owning fit (PW_Grid_Evaluator::AnnounceGrid).
//
// It knows NOTHING about the orbitals: no {G} cutoff set, no k, no Bloch phase.  Because it is k-independent, ONE instance is shared
// across the Brillouin-zone k-blocks of a calculation, and across every fit and GPW ladder level on the same raster (the registry).
export module qchem.Mesh.RasterGrid;
import std.compat;
export import qchem.Mesh;                     // qcMesh::Mesh -- the raster AS points+weights (the universal face)
export import qchem.Projections;              // ΔG_Map
export import qchem.Types;                    // ivec3_t, rvec3_t, rvec_t, rvec3vec_t, cvec_t, dcmplx, rmat3d_t
import qchem.Matrix3D;

export namespace qchem::qcMesh
{

//! \brief A periodic cell's FFT raster as an r-grid object: the direct cell \f$A\f$, the reciprocal cell \f$B\f$, the direct-cell volume
//! \f$\Omega\f$, and the real-space FFT grid \f$N\f$, plus the pure \f$\{r\}\leftrightarrow\{G\}\f$ quadrature on it.  A grid evaluator is
//! built from one and forwards the grid virtuals to it; the \f$\{G\}\f$-cutoff set, the crystal momentum \f$k\f$, and the orbital
//! matrices are NOT here.  Held by \c shared_ptr (from a \c RasterGridRegistry) so one object serves many k-blocks and fits.
class RasterGrid
{
public:
    //! \a A = direct cell matrix (columns \f$a_i\f$), \a B = reciprocal cell matrix \f$2\pi A^{-\top}\f$ (columns \f$b_i\f$), \a volume =
    //! \f$\Omega\f$, \a fftGrid = the FFT divisions \f$N\f$ (the plane-wave ball's answer, \c PW_Evaluator::FFTGrid()).
    RasterGrid(const rmat3d_t& A, const rmat3d_t& B, double volume, const ivec3_t& fftGrid)
        : itsA(A), itsB(B), itsVolume(volume), itsN(fftGrid) {}

    double             Volume()  const {return itsVolume;}   //!< direct cell volume \f$\Omega\f$
    ivec3_t            FFTGrid() const {return itsN;}        //!< FFT grid divisions \f$N\f$
    rvec3_t GetGCartesian(const ivec3_t& m) const;                 //!< \f$G=B\,m\f$ (Cartesian a.u.)

    //! Fractional \f$(i/n)\f$ grid (weight \f$\Omega/\prod n\f$), the raster order \c RhoOnGrid / \c ForwardFFT use.
    std::vector<rvec3_t> UniformGrid(const ivec3_t& n) const;
    //! \brief THE RASTER AS A MESH: points \f$r=A\,(i/N)\f$ in raster order, each with weight
    //! \f$\Omega/N_{pts}\f$ -- this object's answer to the universal \c BasisSet::Quadrature face.
    //! Built once, lazily (it is also the storage \c GridPoints reads from), and shared by every k-block
    //! that shares this object.  Thread-safe: built under a \c once_flag.  No site blocks: a uniform raster carries no atomic partition.
    const qcMesh::Mesh&  Mesh() const [[clang::lifetimebound]];
    //! Cartesian points of the FFT grid (raster order) -- \c Mesh().Points(), kept as its own name because
    //! the collocation/evaluation paths ask for points and nothing else.
    const rvec3vec_t&    GridPoints() const {return Mesh().Points();}
    //! \f$\rho(r)\f$ on the FFT grid = inverse-FFT of a G-space map keyed by \f$\Delta m\f$ (coefficients are physical, \f$/\Omega\f$).
    rvec_t   RhoOnGrid  (const ΔG_Map& rhoTilde) const;
    //! Forward-FFT a real-space grid field to the FULL, normalised (\f$/N_{pts}\f$) G-space grid (raster order).
    cvec_t   ForwardFFT (const rvec_t& V) const;
    //! \brief Forward-FFT a COMPLEX real-space grid field (general-k: the Bloch orbital product
    //! \f$\overline{\chi_i^k}\chi_j^k\f$ is complex) to the full normalised G-space grid.  Same convention as the
    //! real overload; that one is this composed with a real\f$\to\f$complex pack.
    cvec_t   ForwardFFT (const cvec_t& V) const;
    //! Look up \f$\tilde V(\Delta m)\f$ in a \c ForwardFFT grid, wrapping \f$\Delta m\f$ into \f$N\f$ (alias-free for \f$|\Delta m|<N/2\f$).
    dcmplx   GridCoeff  (const cvec_t& Vt, const ivec3_t& dm) const;
    //! \brief Inverse-FFT a FULL G-space coefficient grid (\c ForwardFFT layout, physical coefficients) back to
    //! the real field -- \c RhoOnGrid's core on a dense \c cvec_t instead of a sparse \f$\Delta m\f$ map, NO
    //! normalisation (the coefficients are already \f$/N_{pts}\f$-normalised physical amplitudes).  With
    //! \c ForwardFFT these are exact inverses; the raw-collocation XC feed (doc/GPWPlan 0.5(f2)) uses the pair
    //! for its spectral zero-pad/truncation transfers between rasters.
    rvec_t   BackwardFFT(const cvec_t& c) const;
    //! \brief The COMPLEX siblings of \c BackwardFFT / \c RhoOnGrid: the same inverse transform with NO real part
    //! taken.  A Bloch-q field's periodic part \f$e^{-iq\cdot r}\delta\rho(r)\f$ is complex (its coefficients are
    //! not Hermitian in G), so taking \f$\mathrm{Re}\f$ there would silently drop half of it
    //! (doc/LinearResponsePlan.md §3d, the transition collocation).  Same layout and truncation rules.
    cvec_t   ComplexBackwardFFT(const cvec_t& c) const;
    cvec_t   ComplexFieldOnGrid(const ΔG_Map& c) const;
    //! Isotropic spectral multiplier over the FULL box: \f$f\mapsto\mathcal F^{-1}[k(|G|^2)\mathcal F f]\f$
    //! (a smooth \a k truncates nothing -- the raster Kerker preconditioner, doc/GPWPlan 0.5(f2)).
    rvec_t   ApplySpectralFilter(const rvec_t& f, const std::function<double(double g2)>& k) const;
    //! \copydoc BasisSet::G_RasterSpectralDerivative::SpectralGradient
    std::array<rvec_t,3> SpectralGradient  (const rvec_t& f) const;
    //! \copydoc BasisSet::G_RasterSpectralDerivative::SpectralDivergence
    rvec_t               SpectralDivergence(const std::array<rvec_t,3>& w) const;
    //! \f$\int f\,d^3r\f$ on the FFT grid: uniform quadrature, weight \f$\Omega/N_{pts}\f$.
    double   Integral   (const rvec_t& f) const;
    //! \f$f(\vec r)=\mathrm{Re}\sum_{\Delta m} c(\Delta m)\,e^{i(B\Delta m)\cdot\vec r}\f$ (a sparse point eval, no FFT).
    double   EvalField        (const ΔG_Map& c, const rvec3_t& r) const;
    //! \f$\nabla f(\vec r)=\sum_{\Delta m}(B\Delta m)\,(-\mathrm{Im}[c(\Delta m)e^{i(B\Delta m)\cdot\vec r}])\f$.
    rvec3_t  EvalFieldGradient(const ΔG_Map& c, const rvec3_t& r) const;

private:
    rmat3d_t           itsA;          //!< direct cell \f$A\f$: the points \f$r=A\,(i/N)\f$
    rmat3d_t           itsB;          //!< reciprocal cell \f$B\f$: \f$G=B\,m\f$
    double             itsVolume;     //!< direct cell volume \f$\Omega\f$
    ivec3_t            itsN;          //!< FFT grid divisions \f$N\f$
    mutable qcMesh::Mesh itsMesh;     //!< the raster as points+weights (built once, on first ask; GridPoints reads it)
    mutable std::once_flag itsMeshOnce;   //!< guards that one build: the object is shared by k-block workers and by every fit on the raster
};

//! \brief THE POINT'S r-GRID REGISTRY (GridOwnershipDesign S3b, lane S 2026-12-22): one \c RasterGrid per distinct (cell, divisions)
//! content.  A basis owns no grid object: a plane-wave ball ANSWERS the raster it requires (\c PW_Evaluator::FFTGrid(), a value), and the
//! policy layer builds the r-grid OBJECT here from that answer, matched by CONTENT, so every fit and every GPW ladder level on the same
//! raster holds the same object (its mesh is built once).  Before S3b each \c PW_Grid_Evaluator built its own: the PW CD and Vxc fits two
//! equal ones, and each raster pilot reference a whole ladder's worth.
//!
//! NOT A GLOBAL: the facade makes one per geometry point and hands it down by \c shared_ptr; nothing here is static.
//!
//! The object is a pure function of (A, B, Omega, N), so sharing it is lazy caching of fixed inputs (CLAUDE.md).  SCOPE is the caller's: the
//! facade makes one per geometry point and hands it to the point's fits and ladders.  Thread-safe (k-block workers).
class RasterGridRegistry
{
public:
    RasterGridRegistry() = default;
    RasterGridRegistry(const RasterGridRegistry&)            = delete;   // shared through one shared_ptr, never copied
    RasterGridRegistry& operator=(const RasterGridRegistry&) = delete;

    //! The r-grid object on (\a A, \a B, \a volume, \a fftGrid): built on the first ask, the same instance on every later one.  The key is
    //! \a B (exact doubles; \a A is \f$2\pi B^{-\top}\f$), the volume and the divisions.
    std::shared_ptr<const RasterGrid> Get(const rmat3d_t& A, const rmat3d_t& B, double volume, const ivec3_t& fftGrid);
    size_t Builds() const {return itsBuilds.load();}   //!< r-grid objects built (one per distinct content), for the gates and the report
    size_t Asks  () const {return itsAsks.load();}     //!< every Get, hits included

private:
    //! The content: the reciprocal cell's three vectors (exact doubles), the volume and the divisions.
    using Key = std::tuple<std::array<double,9>, double, std::array<int,3>>;
    std::mutex                                       itsMutex;
    std::map<Key, std::shared_ptr<const RasterGrid>> itsGrids;
    std::atomic<size_t>                              itsBuilds{0}, itsAsks{0};
};

//! \brief HOW A RASTER IS ASKED FOR (GridOwnershipDesign S4a, lane S 2026-12-22): the raster part of a fit's recipe, plain numbers only (qcMesh
//! cannot see a basis).  Each fit recipe (\c BasisSet::FitRecipe_CD, \c FitRecipe_Vxc) holds one; a family that builds no raster ignores it.
//!  - \c grids: the point's r-grid registry, from which a plane-wave fit takes the r-grid OBJECT on the raster its ball requires.  The CALLER's
//!    (the facade's one per geometry point, S3b); a fit holds the object it was given, never the registry.  REQUIRED where a raster is built:
//!    a plane-wave fit refuses a null one, it never makes its own.
//!  - \c cover: a G-set fit's cover multiplier above the ball the family requires (CP2K REL_CUTOFF; the functional's GridCutoffFactor, set by
//!    the Hamiltonian, no deck key).  Was \c FitRecipe::cutoffFactor.
//!  - \c statedFFT: the raster's FFT divisions (N1, N2, N3), STATED: exactly these, never rounded.  Each N_i must hold the ball's own raster on
//!    THAT axis (N_i >= 2 m_i + 1) and be 5-smooth (the FFT menu), else the fit factory THROWS naming the axis.  Unstated = the family's own
//!    sizing.  Plane-wave fits only: a GPW fit's raster is its ladder's answer and REFUSES a stated one.  CLIENT: lane H's qeCompat step (b),
//!    pw.x's dense grid, and the deck's \c basis.fftGrid.
struct RasterRecipe
{
    RasterGridRegistry*    grids = nullptr;   //!< the point's r-grid registry (the caller's; not owned)
    double                 cover = 1.0;       //!< a G-set fit's cover multiplier (CP2K REL_CUTOFF)
    std::optional<ivec3_t> statedFFT;         //!< stated FFT divisions, or unstated: the family sizes its raster
};

} //namespace qchem::qcMesh
