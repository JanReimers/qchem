// File: Hamiltonian/Internal/Kinetic.C  Non-relativistic kinetic ENERGY term.
//! \file Hamiltonian/Internal/Kinetic.C
//! \brief Non-relativistic kinetic ENERGY term.
//! \ingroup qcHamiltonian
//
// The T-templated collapse of the former Kinetic (double, molecular) and PW_Kinetic (dcmplx,
// plane-wave) terms -- they were the SAME term differing only in scalar type.  Both computed
// 1/2<p^2> and contracted it against the density; the only real difference was that the plane-wave
// one called the UNCACHED MakeKinetic() while the molecular one used the cached Kinetic() accessor.
// That difference rested on a stale claim ("the symmetric cache is bypassed by the complex path"):
// Integrals_Kinetic<dcmplx> is explicitly instantiated (BasisSet/Imp/Orbital_1E_IBS.C), and its own
// comment there says the periodic dcmplx bases -- plane waves and GPW -- use these cached accessors
// too.  So the cached accessor serves both, and the periodic path now gets the cache for free
// (<p^2> is geometry-fixed, and the PW/GPW BasisSetID carries k, Ecut and nG).
//
// Fully inline (no separate Imp TU): a template term must have its definition visible where it is
// instantiated -- Kinetic<double> in the molecular Hamiltonians, Kinetic<dcmplx> in the plane-wave
// ones.  Mirrors IonIon<T> (the first of these collapses).
export module qchem.Hamiltonian.Internal.Kinetic;
import std.compat;
import qchem.Hamiltonian.Internal.Term;   // tStatic_HT<T> / tStatic_HT_Imp<T> (+ Energy/Types via re-export)
// Needed for blaze's scalar*matrix below.  A module that DEFINES a template using blaze operators must
// import this ITSELF: ADL at instantiation consults the template's DEFINITION context, so it is not
// enough that the instantiating TU imports it.  (Non-template code in an Imp TU never hits this -- it
// is why the old non-template Kinetic needed nothing.)  No <blaze/Math.h> include required.
import qchem.Blaze;
import qchem.Hamiltonian.Internal.GeometryGradient;   // the term's force face (GeometryOptimizationPlan §13.2)

export namespace qchem::Hamiltonian
{

//! \brief Non-relativistic kinetic energy \f$T=-\tfrac12\nabla^2=\tfrac12\langle p^2\rangle\f$, for any
//! matrix element type \a T.
//!
//! Static (density-independent).  The basis supplies the \f$\langle p^2\rangle\f$ block with NO factor
//! \f$\tfrac12\f$ (see \c Integrals_Kinetic); this term applies the \f$\tfrac12\f$ -- i.e. the energy
//! boundary is where the factor lives.  \c Kinetic<double> is the molecular/atomic term,
//! \c Kinetic<dcmplx> the plane-wave/GPW one (diagonal in \f$|k+G|^2\f$ for a pure PW basis).
template <class T> class Kinetic
    : public virtual tStatic_HT<T>
    , private        tStatic_HT_Imp<T>
    , public         StaticRealBlockBase<T,Kinetic<T>>   // real-block capability on the dcmplx instantiation (Step 3c)
    , public virtual tGeometryGradient_HT<T>             // its force (GeometryOptimizationPlan §13.2), after the private base (the cross-cast trap)
    , public virtual tStatic_PC<T>                       // the per-block pullback client DM_Pullback walks
    , public         RealPullbackBase<T,Kinetic<T>>      // ... and on <dcmplx> the real TRIM block's (§13.2; lane B)
    , public virtual tStrainGradient_HT<T>               // its virial (CellHalf_Design §5; user ruling §6.2, 2026-11-10)
    , public virtual tStatic_VC<T>                       // the per-block virial client DM_Virial walks
    , public         RealVirialBase<T,Kinetic<T>>        // ... and on <dcmplx> the real TRIM block's
    , public virtual tHT_RangeAuditor<T>                 // the quotient range audit (user rulings 2026-11-25), after the private base
    , public         RealRangeAuditorBase<T,Kinetic<T>>  // ... and on <dcmplx> the real TRIM block's
{
public:
    //! \copydoc HT_BlockOwner::BuildBlocks
    //! ⚠ THE CONDITIONAL-BASE CASE.  On \c <dcmplx> this term carries BOTH caches (its own and the
    //! real-block mixin's) and must prepare both; on \c <double> \c StaticRealBlockBase is \c NoRealBlock,
    //! which has no slots and no such method -- so the second call is compiled out rather than guarded at
    //! run time.  The ambiguity that forces this override on the complex instantiation is the shared
    //! \c HT_BlockOwner base doing its job (see it).
    virtual void BuildBlocks(const tbs_t<T>* bs, const ρ* cd) const override
    {
        tStatic_HT_Imp<T>::BuildBlocks(bs, cd);
        if constexpr (std::is_same_v<T,dcmplx>) StaticRealBlockBase<T,Kinetic<T>>::BuildBlocks(bs, cd);
    }
    //! Kinetic energy is spin-blind: ONE cached block for every channel.
    virtual Spin CacheSpin(const Spin&) const override {return Spin::None;}
    Kinetic() : tStatic_HT_Imp<T>() {}

    virtual void GetEnergy(EnergyBreakdown& te, const tDM_CD<T>* cd) const override
    {
        const double t=cd->DM_Contract(this);   // <T> = integral rho (1/2 p^2)
        te.Add("Kinetic", t, EnergyRole::Kinetic, t);   // linear: E == Tr(D T), so its band correction is 0
    }

    virtual TermRoles Role() const override {return TermRole::Kinetic;}
    virtual std::string_view Name() const override {return "Kinetic";}   //!< my canonical name (CLAUDE.md term naming)
    virtual std::ostream& Write(std::ostream& os) const override
    {
        return os << "    Kinetic energy 1/2<p^2>." << std::endl;
    }

    // --- the force (GeometryOptimizationPlan §13.2): E = ½ Tr(D K) at fixed D, so ∂E/∂R = ½ Tr(D ∂K/∂R), each block's from its basis face ---
    virtual std::string MissingdE_dR(const tbs_t<T>* bs, const Structure*) const override
    {
        if (!bs) return "Kinetic: no basis to differentiate";
        std::string why;
        ForEachBlock(bs, [&](const auto* b)
            { if (why.empty() && !b->CanPullbackKinetic()) why="Kinetic: the basis block "+b->Name()+" gives no kinetic pullback"; });
        return why;
    }
    virtual rvec3vec_t Pullback(const tobs_t<T>* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override
    {return PullbackBlock<T>(bs, s, w, st);}
    virtual void AddForces(rvec3vec_t& F, const tDM_CD<T>* D, const Structure* st) const override
    {
        const rvec3vec_t g=D->DM_Pullback(this, st);
        if (g.size()!=F.size()) throw std::logic_error("Kinetic::AddForces: the pullback and the force array differ in atom count");
        for (size_t A=0;A<F.size();A++) F[A]-=0.5*g[A];
    }

    // --- the virial (CellHalf_Design §5): E = ½ Tr(D K) at fixed D, so ∂E/∂ε = ½ Σ_blocks MakeKineticVirial(D).  Kinetic carries no explicit
    // cell dependence beyond its functions' (channel A only: Gaussians keep their shape; a plane-wave block's channel B is its own face's).
    virtual std::string MissingdE_dε(const tbs_t<T>* bs, const Structure*) const override
    {
        if (!bs) return "Kinetic: no basis to differentiate";
        std::string why;
        ForEachBlock(bs, [&](const auto* b)
            { if (why.empty() && !b->CanVirialKinetic()) why="Kinetic: the basis block "+b->Name()+" gives no kinetic virial"; });
        return why;
    }
    virtual rmat3d_t Virial(const tobs_t<T>* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override
    {return VirialBlock<T>(bs, s, w, st);}
    virtual void AddVirial(rmat3d_t& V, const tDM_CD<T>* D, const Structure* st) const override
    {
        const rmat3d_t v=D->DM_Virial(this, st);
        for (size_t a=1;a<=3;a++) for (size_t b=1;b<=3;b++) V(a,b)+=0.5*v(a,b);
    }

    //! \brief THE QUOTIENT RANGE AUDIT: \f$\hat T=\tfrac12 p^2\ge0\f$, so every Rayleigh quotient of the kinetic operator is
    //! \f$\ge0\f$ and the range is \f$[0,\infty)\f$: a SIGN check, exact for any basis.  (The upper side is unbounded: a tight function
    //! has any kinetic energy.)
    virtual TermRangeAudit AuditRange(const tobs_t<T>* bs, const Spin& s, const mat_t<T>& v, const rvec_t& l) const override
    {return AuditBlock<T>(bs, s, v, l);}
    //! ONE body for both block scalars (the real TRIM block routes here through \c tHT_RangeAuditor_RealBlock_Of).
    template <class U> TermRangeAudit AuditBlock(const tobs_t<U>* bs, const Spin& s, const mat_t<U>& v, const rvec_t& l) const
    {return AuditAlong<U>(static_cast<const tStatic_CC<U>&>(*this).GetMatrix(bs, s).Ref(), 0.0, std::numeric_limits<double>::infinity(), v, l);}

private:
    virtual hmat_t<T> MakeMatrix(const tobs_t<T>* bs, const Spin& s) const override {return MakeBlock<T>(bs,s);}
    //! ONE body for both block scalars (V1.35): the native block, and on <dcmplx> the real TRIM block (Static_HT_RealBlock_Of).
    template <class U> hmat_t<U> MakeBlock(const tobs_t<U>* bs, const Spin&) const
    {
        // T = 1/2 <p^2>, built ONCE per block: this static term's own FillOnce cache is the one copy of ½T (BasisSet stage 2).  Not the
        // basis's GetKinetic: the block query holds only its block, and the quotient-range audit reads this term BEFORE the first refresh
        // (SolidCalculation: "Static blocks only, so it runs before the seed"), so a whole-basis capture at BuildBlocks would come too late.
        return 0.5*bs->MakeKinetic();
    }
    //! ONE pullback body for both block scalars: the native block, and on <dcmplx> the real TRIM block (tStatic_PC_RealBlock_Of).
    template <class U> rvec3vec_t PullbackBlock(const tobs_t<U>* bs, const Spin&, const BasisSet::PairWeights& w, const Structure* st) const
    {
        const auto r=bs->MakeKineticPullback(w, st);
        if (!r) throw std::logic_error("Kinetic::Pullback: "+r.Error().why+" (MissingdE_dR() names it before a force is asked)");
        return *r;
    }
    //! ONE virial body for both block scalars, as PullbackBlock.
    template <class U> rmat3d_t VirialBlock(const tobs_t<U>* bs, const Spin&, const BasisSet::PairWeights& w, const Structure* st) const
    {
        const auto r=bs->MakeKineticVirial(w, st);
        if (!r) throw std::logic_error("Kinetic::Virial: "+r.Error().why+" (MissingdE_dε() names it before a stress is asked)");
        return *r;
    }
    friend class Static_HT_RealBlock_Of<Kinetic<T>>;
    friend class tStatic_PC_RealBlock_Of<Kinetic<T>>;
    friend class tStatic_VC_RealBlock_Of<Kinetic<T>>;
};

} //namespace
