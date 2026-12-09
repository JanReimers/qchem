// File: BasisSet/PlaneWave/Evaluators/PeriodicGridEvaluator.C  The reciprocal-cell FFT/Poisson grid engine.
//
// The k-INDEPENDENT density/potential grid machinery shared by every periodic evaluator (plane waves today,
// GPW next).  Given the reciprocal cell B, the direct-cell volume Omega, and an FFT grid resolution N, it
// answers the pure {r} <-> {G} FFT-quadrature questions -- sample points, forward/inverse transforms,
// coefficient lookup, real-space integration, and evaluating a G-space coefficient map as a real field.
//
// It knows NOTHING about the orbitals: no {G} cutoff set, no k, no Bloch phase.  A concrete evaluator
// (PW_Evaluator, later GPW_Evaluator) HOLDS one of these and forwards its G_FieldEvaluator grid virtuals to
// it, while supplying the orbital-specific part (Eval, overlap/kinetic, the potential->matrix bridge) itself
// -- the same "share the data + code, add only the functional form" split as the atom side's
// ExponentialEvaluator under Slater/Gaussian.  Because the engine is k-independent, ONE instance can be
// shared across the Brillouin-zone k-blocks of a calculation (the container hands each block a shared_ptr).
export module qchem.BasisSet.PlaneWave.Evaluators.PeriodicGrid;
import std.compat;
export import qchem.ReciprocalLattice;        // ReciprocalLattice / UnitCell (the B cell; source of G)
export import qchem.BasisSet.PairProjection;   // ΔG_Map
export import qchem.Mesh;                     // qcMesh::Mesh -- the raster AS points+weights (the universal face)
import qchem.Types;                           // ivec3_t, rvec3_t, rvec_t, rvec3vec_t, cvec_t, dcmplx

export namespace qchem::BasisSet::PlaneWave
{

//! \brief The k-independent FFT/Poisson grid engine of a periodic basis: the reciprocal cell \f$B\f$, the
//! direct-cell volume \f$\Omega\f$, and the real-space FFT grid \f$N\f$, plus the pure \f$\{r\}\leftrightarrow
//! \{G\}\f$ quadrature it needs.  A concrete evaluator holds one and forwards the grid virtuals to it; the
//! \f$\{G\}\f$-cutoff set, the crystal momentum \f$k\f$, and the orbital matrices are NOT here (they are the
//! per-k, orbital-specific part on the concrete evaluator).  Held by \c shared_ptr so one engine serves many
//! k-blocks.
class PeriodicGridEvaluator
{
public:
    //! \a recip = reciprocal cell \f$B\f$; \a volume = direct-cell volume \f$\Omega\f$; \a fftGrid = the FFT
    //! divisions \f$N\f$ (a concrete evaluator sizes \f$N\f$ from its own \f$\{G\}\f$ extent and hands it in).
    PeriodicGridEvaluator(const ReciprocalLattice& recip, double volume, const ivec3_t& fftGrid)
        : itsRecip(recip), itsVolume(volume), itsN(fftGrid) {}

    double                   Volume()  const {return itsVolume;}   //!< direct cell volume \f$\Omega\f$
    const ReciprocalLattice& Recip()   const [[clang::lifetimebound]] {return itsRecip;}    //!< reciprocal cell (matrix \f$B\f$)
    ivec3_t            FFTGrid() const {return itsN;}        //!< FFT grid divisions \f$N\f$
    rvec3_t GetGCartesian(const ivec3_t& m) const;                 //!< \f$G=B\,m\f$ (Cartesian a.u.)

    //! Fractional \f$(i/n)\f$ grid (weight \f$\Omega/\prod n\f$), the raster order \c RhoOnGrid / \c ForwardFFT use.
    std::vector<rvec3_t> UniformGrid(const ivec3_t& n) const;
    //! \brief THE RASTER AS A MESH: points \f$r=A\,(i/N)\f$ in raster order, each with weight
    //! \f$\Omega/N_{pts}\f$ -- this engine's answer to the universal \c BasisSet::Quadrature face.
    //! Built once, lazily (it is also the storage \c GridPoints reads from), and shared by every k-block
    //! that shares this engine.  No site blocks: a uniform raster carries no atomic partition.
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

    //! \brief Announce THIS grid into the run report as \c <role>, one level into the caller's context -- \f$N\f$, total points, and
    //! the real-space spacing \f$\Delta r_i=|a_i|/N_i\f$ (a.u.).  Called by the OWNING fit basis at ITS
    //! construction with the role its factory knows ("vxcFitGrid" / "densityFit") -- providers self-report;
    //! no external trigger (user ruling 2026-08-16).  a repeat renders nothing, and it is inert outside a run.
    void AnnounceGrid(const std::string& role) const;

private:
    ReciprocalLattice  itsRecip;      //!< reciprocal cell \f$B\f$; source of \f$G=B\,m\f$ and the direct cell \f$A\f$
    double             itsVolume;     //!< direct cell volume \f$\Omega\f$
    ivec3_t            itsN;          //!< FFT grid divisions \f$N\f$
    mutable qcMesh::Mesh itsMesh;     //!< the raster as points+weights (built once; GridPoints reads it)
};

} //namespace
