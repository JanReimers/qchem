// File: FunctionFitterImp.C  Concrete least-squares fitters implementing the two Fitting faces.
//! \file Fitting/Internal/FunctionFitterImp.C
//! \brief Concrete least-squares fitters implementing the two Fitting faces.
//! \ingroup qcFitting
export module qchem.Fitting.Internal.FunctionFitterImp;
import std.compat;
export import qchem.Fitting.FunctionFitter;  // FunctionFitter_Scalar/_Density, the *FFClients, ScalarFunction
export import qchem.Fitting.CoulombOperator; // DunlapDensityFit (what ConstrainedFF realizes for Vee_FitDunlap)
import qchem.Fitting.Types;
import qchem.SlotMap;                // InstanceSlotMap -- the per-block integrator cache
import qchem.BasisSet.PairProjection;    // DensePairProjectionIntegrator (the analytic forward/adjoint pair)
import qchem.Parallel;               // LazyLock -- itsInt's guard
//--------------------------------------------------------------------------
//
//  The fit function and fit basis set are assumed to be real valued.
//  But the orbital basis set and coefficients can be complex (T).
//
export namespace qchem::Fitting
{

//! \brief Shared implementation of the coefficient + real-space machinery common to BOTH fitter faces.
//! Parametrised on the public face it implements (Face = FunctionFitter_Scalar<T> [the scalar CORE, since its
//! _NonOrtho collapsed] / FunctionFitter_Density_NonOrtho<T>) and the narrow fit-basis face it holds
//! (FBS = FIT_SF_NonOrtho / FIT_CD_NonOrtho).  Carries the fit coefficients and the shared ScalarFunction
//! (operator()/Gradient -- the AO real-space eval, now inherited from the core) and ReScale; the
//! metric-specific DoFit + contraction live in the leaf impls below.
template <class T, class Face, class FBS> class FitImpBase
    : public virtual Face
{
public:
    typedef std::shared_ptr<const FBS> fbs_t;

    FitImpBase(     ) : itsBasisSet( ), itsFitCoeff( ) {}
    FitImpBase(fbs_t& fbs) : itsBasisSet(fbs), itsFitCoeff(fbs->GetNumFunctions(),0.0) {}

    virtual void   ReScale         (double factor)            override; // Fit *= factor

public: // Client code needs read access to this data.
    fbs_t     itsBasisSet;
    vec_t<T> itsFitCoeff;
};

//---------------------------------------------------------------------- Scalar (overlap-metric) impl
//! The molecular (Gaussian/Slater/BSpline) scalar fit.  It declares \c FitContraction<T> and NOT the
//! other scalar: its basis has no Bloch 3-centre path, so "contract me against a complex orbital block"
//! is a question it cannot answer -- and now one it is never asked (ISP, 2026-08-22).  \c TFit==T is
//! written out rather than defaulted: on this lineage the fit basis IS real, and that is a fact about the
//! lineage, not a property of the face (2026-08-24).
template <class T> class FunctionFitterImp
    : public FitImpBase<T, FunctionFitter_Scalar, BasisSet::FIT_SF_NonOrtho>
    , public virtual ScalarFit<T>
{
    typedef FitImpBase<T, FunctionFitter_Scalar, BasisSet::FIT_SF_NonOrtho> Base;
public:
    typedef typename Base::fbs_t fbs_t;

    //! \a tables: the orbital basis set's \f$\langle O_i|f_a|O_j\rangle\f$ against \a fbs (\c BasisSet_DFT::Overlap3C).
    FunctionFitterImp(fbs_t& fbs, BasisSet::BlockedPairProjection<T> tables) : Base(fbs), itsTables(std::move(tables)) {}

    virtual void      DoFit  (const ProjectedScalar_R&) override;  // overlap-metric projection of the field f(r)
    virtual hmat_t<T> Overlap(const BasisSet::Orbital_1E_IBS<T>&) const override;  // Sum_a c_a <Oi|f_a|Oj>
private:
    BasisSet::BlockedPairProjection<T> itsTables;
};

//---------------------------------------------------------------- Density (Coulomb-metric) impl
//! \brief THE GAUSSIAN DUNLAP FIT (Dunlap-Connolly-Sabin): what \c Vee_FitDunlap holds, through \c DunlapDensityFit<double>.
//! ★ "Actor 2" on the analytic route (R1.0q, 2026-09-19): ONE \c DensePairProjectionIntegrator per orbital block over the
//! basis's Coulomb tensor \f$\langle ab|c\rangle\f$, whose FORWARD the density contracts its D into (\c Project) and whose
//! ADJOINT is the term's \c Repulsion.  Its projections are COULOMB ones; the solve \f$G^{-1}\f$ and the charge constraint are
//! its own, and its coefficients stay private (ruling (b); V-ONE-OF-N 3c retired the FunctionFitter_Density face it had).
template <class T> class ConstrainedFF
    : public virtual DunlapDensityFit<double>
{
    static_assert(std::is_same_v<T,double>, "ConstrainedFF: the Gaussian density fit is the REAL lineage");
public:
    typedef std::shared_ptr<const BasisSet::FIT_CD_NonOrtho> fbs_t;

    //! \a constrained: apply the charge constraint \f$g\cdot c=N\f$ after the Coulomb solve (\c DensityFitConstraint::Charge), or not.
    //! \a tables: the orbital basis set's \f$\langle ab|1/r_{12}|c\rangle\f$ against the fit (\c BasisSet_DFT::Repulsion3C), which my views borrow.
    ConstrainedFF(fbs_t&, BasisSet::BlockedPairProjection<T> tables, const vec_t<T>& g, bool constrained=true);

    // --- PairProjector<double>: the projections are COULOMB ones, ⟨f_a|1/r₁₂|ρ⟩
    virtual const qcMesh::MatrixForward<double>& Forward(const BasisSet::Orbital_1E_IBS<double>&) const override;
    virtual size_t NumCoefficients() const override {return itsBasisSet->GetNumFunctions();}
    //! \brief A field's COULOMB projections, the axis \c Forward uses: the field is overlap-fitted first
    //! (\f$c_0=S^{-1}\langle f|\rho\rangle\f$) and then pushed through the Coulomb metric, \f$G\,c_0\f$, so \c DoFit's
    //! \f$G^{-1}\f$ hands back \f$c_0\f$ (a matrix-free seed's honest fit, to roundoff in \f$G\f$'s conditioning).
    //! A COULOMB FIT HAS NO INTEGRATION GRID (user 2026-11-11, doc/Pins.md): \f$S\f$ and \f$G\f$ are the basis's exact operations,
    //! and \f$\langle f_a|\rho\rangle\f$ is the FIELD's to give -- a field that is only a function on space owns its quadrature
    //! and integrates itself (\c BasisSet::SelfIntegratingField).  A field that cannot is refused, never sampled on borrowed points.
    virtual Projections ProjectField(const DifferentiableFunction<double>&) const override;

    // --- DunlapDensityFit
    virtual void      DoFit        (const Projections& rho, double charge) override;   //!< \f$c=G^{-1}p\f$, then the constraint if it is on
    virtual hmat_t<T> Repulsion    (const BasisSet::Orbital_1E_IBS<T>&) const override;
    virtual double    SelfRepulsion() const override;   //!< \f$\tfrac12 c^TGc\f$
    virtual double    Integral     () const override;   //!< \f$\sum_a c_a\int f_a\f$
    //! \f$\delta c=G^{-1}\delta p\f$, then the constraint at \f$\Delta N=0\f$ if it is on (\c Constrain's one Lagrange step, on \f$\delta c\f$).
    virtual std::unique_ptr<const DensityResponseFit> FitResponse(const Projections& dp) const override;
    // d/dR (GeometryOptimizationPlan §13.2, lane B): the two pieces of the Dunlap force at fixed c, each forwarded to the basis face that owns it.
    virtual bool CanPullbackRepulsion(const BasisSet::Orbital_1E_IBS<T>&) const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeRepulsionPullback(const BasisSet::Orbital_1E_IBS<T>&, const hmat_t<T>& D, const Structure* st) const override;
    virtual bool CanPullbackSelfRepulsion() const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeSelfRepulsionPullback(const Structure* st) const override;
private:
    //! \brief THE CONSTRAINT AXIS (V-FIT-AXES): \f$g\cdot c=N\f$ exactly, by one Lagrange correction of the unconstrained fit.
    //!
    //! GENERIC IN THE METRIC \f$M\f$ (here \f$M=G=(f_k|f_l)\f$; the overlap metric \f$S\f$ is step 2 and uses the same step).  The fit
    //! minimizes \f$\tfrac12 c^TMc-c^Tp_M\f$ (\f$p_M\f$ the projections in that metric), i.e. \f$\|\rho-\tilde\rho\|_M^2\f$ up to a constant,
    //! subject to \f$g^Tc=N\f$ with \f$g_k=\int f_k\f$.  Stationarity of \f$\tfrac12c^TMc-c^Tp_M+\lambda(g^Tc-N)\f$:
    //! \f[ Mc=p_M-\lambda g\ \Rightarrow\ c=c_0-\lambda M^{-1}g,\qquad c_0=M^{-1}p_M, \f]
    //! and the constraint fixes \f$\lambda\f$:
    //! \f[ g^Tc_0-\lambda\,g^TM^{-1}g=N\ \Rightarrow\ \lambda=\frac{g^Tc_0-N}{g^TM^{-1}g}. \f]
    //! Here \c itsGinvg \f$=M^{-1}g\f$ and \c gSg \f$=g^TM^{-1}g\f$ are cached at construction (geometry-only).  \f$c\f$ is AFFINE in the
    //! density, \f$c=Ap_M+b\f$, \f$A=(I-M^{-1}gg^T/g^TM^{-1}g)M^{-1}\f$, \f$b=M^{-1}gN/g^TM^{-1}g\f$, so the robust energy
    //! \f$E=c^Tp_C-\tfrac12c^TGc\f$ has \f$\partial E/\partial D=\sum_kc_k(ij|f_k)+u^T\partial p_M/\partial D\f$ with \f$u=A^T(p_C-Gc)\f$.
    //! In the Coulomb metric \f$p_M=p_C\f$ and \f$p_C-Gc=\lambda g\f$, while \f$g^TA=0\f$: so \f$u=0\f$ constrained or not, and the Fock
    //! is \f$\sum_kc_k(ij|f_k)\f$ either way (Dunlap's variational result).  In the overlap metric \f$u\neq0\f$: that leg is step 2's.
    //! (Design note lane-s-V-FIT-AXES-design.md §0.)
    //! Applied to \a c in place: the ground-state fit's \f$c\f$ at \a N, or a response fit's \f$\delta c\f$ at \f$\Delta N=0\f$.
    void Constrain(vec_t<T>& c, T N) const;
    class Response;   //!< \c FitResponse's answer: \f$\delta c\f$, read through my integrators
    //! The (forward, adjoint) VIEW for one orbital block, built on first use over the orbital set's
    //! table and keyed by the block's instance -- the same idiom as \c DeltaScalarFitter::Integrator.
    const DensePairProjectionIntegrator<T>& Integrator(const BasisSet::Orbital_1E_IBS<T>&) const [[clang::lifetimebound]];
    fbs_t    itsBasisSet;
    BasisSet::BlockedPairProjection<T> itsTables;
    vec_t<T> itsFitCoeff;
    mutable InstanceSlotMap<DensePairProjectionIntegrator<T>> itsInt;   //!< by value, by the block's instance: no ownership question to get wrong
    qchem::LazyLock itsIntLock;   //!< itsInt is reached per block from the parallel Fock pass (DeltaScalarFitter::Integrator)
    vec_t<T> g;
    vec_t<T> itsGinvg;   //!< \f$G^{-1}g\f$
    T        gSg;
    bool     itsConstrained;   //!< the constraint axis (V-FIT-AXES): on for Dunlap's fit, off for the plain least-squares one
};

template <class T> class IntegralConstrainedFF
    : public ConstrainedFF<T>
{
public:
    typedef typename ConstrainedFF<T>::fbs_t   fbs_t;

    IntegralConstrainedFF(fbs_t&, BasisSet::BlockedPairProjection<T> tables, bool constrained=true);
};

} //namespace
