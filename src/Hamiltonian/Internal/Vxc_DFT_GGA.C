// File: Hamiltonian/Internal/Vxc_DFT_GGA.C  The GGA exchange-correlation term (GGA stage 2, the molecular point route; GGA design note §4).
//
// E_xc = Σ_g w_g e(ρ↑, ρ↓, σ↑↑, σ↑↓, σ↓↓) on the Hamiltonian's nonlinear integration mesh, and its KS matrix per spin
//     H^σ_ij = Σ_g w_g [ v_ρσ χ_iχ_j + w_σ · ∇(χ_iχ_j) ],   w_σ = 2 v_σσσ ∇ρ_σ + v_σ↑↓ ∇ρ_σ̄,
// the exact derivative of that E (the sampler's {v, w} gather is the transpose of its (ρ, ∇ρ) sampling).
//
// TWO TERMS, TWO CONSTRUCTORS (user, 2026-11-20: the gradient is a TYPE).  The LDA term is tVxc_DFT, untouched.  This one DEMANDS a
// GGAFunctional and a density-gradient sampler -- concrete faces, no default, no null -- so its density state is {ρ↑, ρ↓, ∇ρ↑, ∇ρ↓}
// always and its field {v, w} always: there is no "gradients present only when" branch.  An unpolarized run is the ρ/2, ∇ρ/2 collapse the
// sampler applies (pin 5), fed to the same spin-native libxc call.
//
// THE FORCE AT FIXED D (stage 5b, lane S 2026-11-27).  dE/dR|_D = Σ_g ∂w_g e_g + Σ_g w_g [v ∂ρ_g + 𝐰·∂∇ρ_g]: the second sum per block is the
// sampler's MakeMatrixPullbackGGA at the FIXED {v, 𝐰} the refresh built (the {v, 𝐰} gather's adjoint, so ∇∇φ enters through the block's
// Hessian), the first the mesh's weight response contracted with e.  Both lineages (stage 5c, lane S 2026-11-28: a GPW block's Bloch GGA
// pullback), a periodic run's real TRIM blocks through the sampler's periodic face.
//
// THE VIRIAL AT FIXED D (stage 5c).  On the atom-centred mesh the GGA route runs on, the points ride their owners: the orbital side is each
// block's GGA moment (the sampler's MakeMatrixVirialGGA), the quadrature side the weights' strain response against e.  Not yet here: the
// response kernel (stage 6, below).
//
// THE RESPONSE (GGA stage 6, lane S 2026-11-30).  The first-order change of H^σ under a transition density δD is the same {v, w} gather of
// the first-order field:  δv_σ = Σ_τ ∂²e/∂ρ_σ∂ρ_τ δρ_τ + Σ_c ∂²e/∂ρ_σ∂σ_c δσ_c,  δ𝐰_σ = δ(2v_σσσ)∇ρ_σ + 2v_σσσ δ∇ρ_σ + δv_σ↑↓ ∇ρ_σ̄ + v_σ↑↓ δ∇ρ_σ̄,
// with δσ_στ = ∇ρ_σ·δ∇ρ_τ + ∇ρ_τ·δ∇ρ_σ and δv_σc = Σ_τ ∂²e/∂ρ_τ∂σ_c δρ_τ + Σ_c' ∂²e/∂σ_c∂σ_c' δσ_c'.  δρ and δ∇ρ come off the sampler's
// transition faces (Sample, SampleGradient), complex Bloch-q functions; the kernel arrays (ρ0's ∇ρ, v_σ and libxc's second derivatives) are
// periodic, so the pointwise products are too, and the sampler's transition {v, W} adjoint gathers them.  So δF is the derivative of exactly
// the operator the SCF used, as the LDA term's ALDA response is.
// The Bloch axis (stage 3) is the same term on <dcmplx>, with the real TRIM blocks' cache beside it.
module;
#include <array>
#include <iosfwd>
#include <memory>
#include <optional>
#include <type_traits>
#include <complex>
#include <vector>
export module qchem.Hamiltonian.Internal.Vxc_DFT_GGA;
import qchem.Hamiltonian.Internal.Term;            // tDynamic_HT_Imp: the refresh-built block cache
import qchem.Hamiltonian.Internal.GeometryGradient; // the force face (stage 5b)
import qchem.ChargeDensity;                        // tStatic_PC: the per-block pullback client DM_Pullback walks
import qchem.Structure;
import qchem.Hamiltonian.Internal.GGAFunctional;   // GGAFunctional, GGAInput / GGAOutput, RequireGradientSampled
import qchem.ChargeDensity.DensitySampler;         // tDensityGradientSampler: the (ρ, ∇ρ) quadrature and its {v, w} gather
import qchem.Hamiltonian.Types;
import qchem.Parallel;                             // LazyLock: the Fock blocks record the pin-28 source concurrently
import qchem.Types;

export namespace qchem::Hamiltonian
{

//! \brief WHAT ONLY A BLOCH RUN HAS, on \c tVxc_DFT_GGA<dcmplx> (GGA stage 3): the real TRIM block's cache (Step 3c), its blocks the periodic
//! sampler's real {v, w} gather; and the response face (stage 6).  (The LDA term's twin is
//! \c Vxc_DFT_BlochFaces; a virtual cannot carry a \c requires clause, so the body is the term's, constrained, and this routes to it.)
template <class D> class GGA_BlochFaces
    : public Dynamic_HT_RealBlock_Imp
    , public virtual tResponse_HT<dcmplx>   // the GGA response kernel (stage 6): f_xc with its gradient terms, on the same quadrature
{
public:
    //! \name THE RESPONSE (GGA stage 6): see the file note.  The kernel arrays are built once per \a D0 serial, δv and δ𝐰 once per δ.
    //!@{
    virtual void RefreshForDensity(const cbs_t*, const cChargeDensity* D0, const TransitionDensity<dcmplx>& delta) const override
    {static_cast<const D&>(*this).RefreshResponse(D0, delta);}
    virtual mat_t<dcmplx> GetMatrix(const cobs_t* bra, const cobs_t* ket, const Spin& s, const TransitionDensity<dcmplx>& delta) const override
    {return static_cast<const D&>(*this).ResponseMatrix(bra, ket, s, delta);}
    //!@}
protected:
    virtual rsmat_t MakeMatrix(const robs_t* bs, const Spin& s, DensityID id) const override
    {return static_cast<const D&>(*this).RealBlock(bs, s, id);}
    void BuildRealBlocks(const cbs_t* bs, const cChargeDensity* cd) const {Dynamic_HT_RealBlock_Imp::BuildBlocks(bs, cd);}
};
//! The molecular instantiation's stand-in: one block cache.
struct NoGGABlochFaces { template <class B, class C> void BuildRealBlocks(const B*, const C*) const {} };
template <class T, class D> using GGA_BlochBase = std::conditional_t<std::is_same_v<T,dcmplx>, GGA_BlochFaces<D>, NoGGABlochFaces>;

template <class T> class tVxc_DFT_GGA
    : public virtual tDynamic_HT<T>
    , protected      tDynamic_HT_Imp<T>
    , public virtual tGeometryGradient_HT<T>           // its force at fixed D (stage 5b): Imp/Vxc_DFT_GGA.C
    , public virtual tStatic_PC<T>                     // the per-block pullback client DM_Pullback walks
    , public         RealPullbackBase<T,tVxc_DFT_GGA<T>> // ... and on <dcmplx> the real TRIM block's (stage 5c)
    , public virtual tStrainGradient_HT<T>             // its virial at fixed D (stage 5c): Imp/Vxc_DFT_GGA.C
    , public virtual tStatic_VC<T>                     // the per-block virial client DM_Virial walks
    , public         RealVirialBase<T,tVxc_DFT_GGA<T>>  // ... and on <dcmplx> the real TRIM block's
    , public         GGA_BlochBase<T,tVxc_DFT_GGA<T>>   // on <dcmplx>: the real TRIM block's cache
{
public:
    typedef std::shared_ptr<const GGAFunctional>                              gga_t;
    typedef std::shared_ptr<const ChargeDensity::tDensityGradientSampler<T>>  sampler_t;
    //! The real (molecular) term.  Both pointers are REQUIRED (THROWS \c invalid_argument on null).
    tVxc_DFT_GGA(gga_t xc, sampler_t sampler, SpinGroup g) requires std::is_same_v<T,double>;
    //! The Bloch (periodic) term: the same sampler, through its periodic face for the real TRIM blocks (GGA stage 3).
    tVxc_DFT_GGA(gga_t xc, std::shared_ptr<const ChargeDensity::DensityGradientSampler> sampler, SpinGroup g) requires std::is_same_v<T,dcmplx>;

    //! Warms ρ and ∇ρ for \a cd, and runs the forgotten-gradient detector on them (\c RequireGradientSampled): once per refresh, live.
    virtual void          RefreshForDensity(const tChargeDensity<T>* cd) const override;
    //! Builds the field {v, w} per channel for \a cd, then the blocks (which only read it).
    virtual void          BuildBlocks(const tbs_t<T>* bs, const tChargeDensity<T>* cd) const override;
    virtual void          GetEnergy(EnergyBreakdown&, const tDM_CD<T>*) const override;
    virtual std::vector<Spin> BlockSpins() const override {return SpinIrreps(itsGroup);}
    virtual std::ostream& Write(std::ostream&) const override;
    //! \name THE FORCE AT FIXED D (GGA stage 5b).  \f$E_{xc}=\sum_g w_g\,e(\rho,\sigma)\f$, so at fixed D
    //! \f[ \frac{\partial E_{xc}}{\partial R}=\sum_g \frac{\partial w_g}{\partial R}e_g+\sum_{g,\sigma}w_g\left[v^\sigma_g\frac{\partial\rho_{\sigma g}}{\partial R}
    //!     +\mathbf w^\sigma_g\cdot\frac{\partial\nabla\rho_{\sigma g}}{\partial R}\right],\qquad
    //!     \mathbf w_\sigma=\frac{\partial e}{\partial\nabla\rho_\sigma}=2v_{\sigma\sigma\sigma}\nabla\rho_\sigma+v_{\sigma\uparrow\downarrow}\nabla\rho_{\bar\sigma}, \f]
    //! the second sum block by block at the FIXED \f$\{v,\mathbf w\}\f$ the refresh built (the sampler's \c MakeMatrixPullbackGGA), the first
    //! the mesh's weight response against \f$e\f$.  A folded (unpolarized) block reads the Up field, as \c MakeMatrix does (\f$\zeta=0\f$).
    //! A periodic run's real TRIM block goes through the sampler's periodic face (\c PullbackBlock<double>).
    //!@{
    virtual std::string MissingGradient(const tbs_t<T>* bs, const Structure* st) const override;
    virtual void        AddForces(rvec3vec_t& F, const tDM_CD<T>* D, const Structure* st) const override;
    virtual rvec3vec_t  Pullback(const tobs_t<T>* bs, const Spin& s, const hmat_t<T>& D, const Structure* st) const override
    {return PullbackBlock<T>(bs, s, D, st);}
    template <class U> rvec3vec_t PullbackBlock(const tobs_t<U>* bs, const Spin& s, const hmat_t<U>& D, const Structure* st) const;
    //! The whole density's pullback at once (the PBE row's k-fold, lane S 2026-11-29; the LDA term's since 2026-11-22): the sampler's
    //! \c MakeMatrixPullbackBlocksGGA, which walks the blocks of one lattice basis and one spin together.
    virtual rvec3vec_t  PullbackBlocks(const ChargeDensity::DensityBlocks<T>& b, const Structure* st) const override;
    //!@}
    //! \name THE VIRIAL AT FIXED D (GGA stage 5c).  \f$\partial E_{xc}/\partial\varepsilon_{ab}\f$ = the weights' strain response against
    //! \f$e\f$ (\c MakeQuadraturePullback's virial) + every block's GGA moment at the fixed \f$\{v,\mathbf w\}\f$ (\c MakeMatrixVirialGGA).
    //! A quadrature whose weights give no response refuses by name (a GGA runs only on the atom-centred δ route, GGARoute).
    //!@{
    virtual std::string MissingVirial(const tbs_t<T>* bs, const Structure* st) const override;
    virtual void        AddVirial(rmat3d_t& V, const tDM_CD<T>* D, const Structure* st) const override;
    virtual rmat3d_t    Virial(const tobs_t<T>* bs, const Spin& s, const hmat_t<T>& D, const Structure* st) const override
    {return VirialBlock<T>(bs, s, D, st);}
    template <class U> rmat3d_t VirialBlock(const tobs_t<U>* bs, const Spin& s, const hmat_t<U>& D, const Structure* st) const;
    //! ... and its virial twin (\c MakeMatrixVirialBlocksGGA).
    virtual rmat3d_t    VirialBlocks(const ChargeDensity::DensityBlocks<T>& b, const Structure* st) const override;
    //!@}
protected:
    virtual hmat_t<T> MakeMatrix(const tobs_t<T>*, const Spin&, DensityID) const override;
    friend class GGA_BlochFaces<tVxc_DFT_GGA<T>>;
    //! A real TRIM block's {v, w} gather (Step 3c), through the periodic face.
    rsmat_t RealBlock(const robs_t* bs, const Spin& s, DensityID id) const requires std::is_same_v<T,dcmplx>;
    //! \name The response's bodies (\c GGA_BlochFaces routes to them; GGA stage 6)
    //!@{
    void          RefreshResponse(const cChargeDensity* D0, const TransitionDensity<dcmplx>& delta) const requires std::is_same_v<T,dcmplx>;
    mat_t<dcmplx> ResponseMatrix(const cobs_t* bra, const cobs_t* ket, const Spin& s, const TransitionDensity<dcmplx>& delta) const
        requires std::is_same_v<T,dcmplx>;
    //!@}
private:
    //! The functional's input at my points for \a cd: the sampler's channels and the σ triple built from their gradients.
    GGAInput InputAt(const tChargeDensity<T>* cd) const;
    //! The refreshed {v, w} channel a block of spin \a s reads (a folded doublet reads Up, as \c MakeMatrix); THROWS if the refresh built none.
    int  FieldChannel(const Spin& s, const char* who) const;
    //! Every block of \a b with the refreshed {v, w} its spin reads (\c FieldChannel): the k-fold's input.
    ChargeDensity::SampledBlocksGGA<T> SampledGGA(const ChargeDensity::DensityBlocks<T>& b, const char* who) const;
    //! Whether the sampler can pull back / strain this block (either scalar: a real TRIM block through the periodic face).
    template <class U> bool CanBlock(const tobs_t<U>* b) const;

    gga_t     itsXc;
    sampler_t itsSampler;   //!< the Hamiltonian's nonlinear integration mesh (V-NONLINEAR-MESH): I am one client of it
    std::shared_ptr<const ChargeDensity::DensityGradientSampler> itsPeriodic;   //!< the same sampler's periodic face (<dcmplx> only)
    SpinGroup itsGroup;
    //! What the Fock refresh built for one density, which every block then reads (V1.41 stage 2).
    struct Refreshed
    {
        DensityID  id=DensityID(static_cast<const tChargeDensity<T>*>(nullptr));
        rvec_t     v[2];
        rvec3vec_t w[2];
        std::optional<ChargeDensity::XCRhoSource> source;
        bool densityIsRhoD=false;
    };
    mutable Refreshed itsRefreshed;
    //! The pin-28 certificate of the last Fock build (as \c tVxc_DFT records it): what the energy pass reports.
    mutable std::optional<ChargeDensity::XCRhoSource> itsFockSource;
    mutable bool itsFockDensityIsRhoD=false;
    qchem::LazyLock itsFockSourceLock;   //!< every Fock block writes the source (the same value): concurrent blocks take turns
    //! The block path's read of \c itsRefreshed: throws if the refresh never saw the density; records the Fock pass's pin-28 source.
    const Refreshed& RefreshedFor(DensityID id) const;
    //! \brief The response state (GGA stage 6, <dcmplx> only): at the linearisation density, ∇ρ per channel, v_σ and the second derivatives;
    //! for the last δ, δv and δ𝐰 per channel and the wave vector they were sampled at.
    struct ResponseState
    {
        size_t                   kernelVersion=size_t(-1);
        rvec3vec_t               grad[2];
        rvec_t                   vs[3];          //!< v_σ: uu, ud, dd
        std::optional<GGAKernel> f;
        size_t                   deltaVersion=size_t(-1);
        cvec_t                   dv[2];
        std::array<cvec_t,3>     dW[2];
        rvec3_t                  deltaQ{0,0,0};
    };
    struct NoResponseState {};
    [[no_unique_address]] mutable std::conditional_t<std::is_same_v<T,dcmplx>, ResponseState, NoResponseState> itsResponse;
};

} //namespace
