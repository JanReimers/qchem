// File: Hamiltonian/Internal/GGAFunctional.C  A GGA exchange-correlation functional: its own input type, sigma REQUIRED.
//! \file Hamiltonian/Internal/GGAFunctional.C
//! \brief A GGA exchange-correlation functional: its own input type, sigma REQUIRED.
//! \ingroup qcHamiltonian
export module qchem.Hamiltonian.Internal.GGAFunctional;
import std.compat;
export import qchem.Types;   // rvec_t -- the batch records
export import qchem.Hamiltonian.TermRole;   // TermRoles: what Role() answers

export namespace qchem::Hamiltonian
{

//! \brief THE INPUT of a GGA evaluation, spin-native: \f$\rho_\uparrow,\rho_\downarrow\f$ and the \f$\sigma\f$ triple
//! \f$\sigma_{\sigma\tau}=\nabla\rho_\sigma\cdot\nabla\rho_\tau\f$, one entry per point in the caller's order.
//!
//! THE GRADIENT IS A TYPE, NOT A RUN-TIME PROPERTY (user, 2026-11-20: "if GGA/PBE needs a gradient of object X, grad op is either
//! 1) In the X interface or b) not in the X interface.  If b the compile fails").  \f$\sigma\f$ is not optional here and there is no
//! "has gradient" query: the only constructor takes all five arrays, so code that cannot supply \f$\nabla\rho\f$ cannot make one, and
//! an LDA's input is a different type (\c LDAInput).  An unpolarized run is the term's \f$\rho/2\f$, \f$\sigma/4\f$ collapse (pin 5).
struct GGAInput
{
    //! THROWS if the five arrays are not one length (a caller's bookkeeping slip, caught at the record, not inside libxc).
    GGAInput(rvec_t up_, rvec_t dn_, rvec_t sigUU_, rvec_t sigUD_, rvec_t sigDD_)
        : up(std::move(up_)), dn(std::move(dn_)), sigUU(std::move(sigUU_)), sigUD(std::move(sigUD_)), sigDD(std::move(sigDD_))
    {
        const size_t n=up.size();
        if (dn.size()!=n || sigUU.size()!=n || sigUD.size()!=n || sigDD.size()!=n)
            throw std::invalid_argument("GGAInput: rho_up, rho_dn and the sigma triple must have one entry per point ("+std::to_string(n)+")");
    }
    size_t size() const {return up.size();}

    rvec_t up, dn;                 //!< \f$\rho_\uparrow,\rho_\downarrow\f$
    rvec_t sigUU, sigUD, sigDD;    //!< \f$\sigma_{\uparrow\uparrow},\sigma_{\uparrow\downarrow},\sigma_{\downarrow\downarrow}\f$
};

//! \brief THE OUTPUT of a GGA: \f$e\f$ per unit volume, \f$v_{\rho\sigma}=\partial e/\partial\rho_\sigma\f$ and
//! \f$v_{\sigma\sigma\tau}=\partial e/\partial\sigma_{\sigma\tau}\f$ (libxc's \c vsigma layout).  A composite SUMS outputs.
struct GGAOutput
{
    //! Zeroed, one entry per point of \a in: what an \c Evaluate accumulates into.
    explicit GGAOutput(const GGAInput& in)
        : e(in.size(),0.0), vUp(in.size(),0.0), vDn(in.size(),0.0), vsUU(in.size(),0.0), vsUD(in.size(),0.0), vsDD(in.size(),0.0) {}

    rvec_t e;                      //!< energy density per unit volume
    rvec_t vUp, vDn;               //!< \f$\partial e/\partial\rho_\uparrow,\ \partial e/\partial\rho_\downarrow\f$
    rvec_t vsUU, vsUD, vsDD;       //!< \f$\partial e/\partial\sigma_{\uparrow\uparrow},\ \partial e/\partial\sigma_{\uparrow\downarrow},\ \partial e/\partial\sigma_{\downarrow\downarrow}\f$
};

//! \brief THE SECOND DERIVATIVES of a GGA (GGA stage 6, the response kernel), in libxc's polarized layout: \f$\partial^2e/\partial\rho\partial\rho\f$
//! (\c rr: \f$\uparrow\uparrow,\uparrow\downarrow,\downarrow\downarrow\f$), \f$\partial^2e/\partial\rho_s\partial\sigma_c\f$ (\c rs, index \c RS(s,c): s = 0 up, 1 down;
//! c = 0 \f$\sigma_{\uparrow\uparrow}\f$, 1 \f$\sigma_{\uparrow\downarrow}\f$, 2 \f$\sigma_{\downarrow\downarrow}\f$) and \f$\partial^2e/\partial\sigma_c\partial\sigma_{c'}\f$ (\c ss, index \c SS(c,c'), symmetric).
//! A composite SUMS them, as \c GGAOutput.
//!
//! A CLAMPED CHANNEL (2026-12-27).  Every functional reads \f$\max(\rho_\sigma,0)\f$, so where \f$\rho_\sigma\le0\f$ no first derivative moves with
//! \f$\rho_\sigma\f$; the arrays above are the derivatives in the CLAMPED density (at its zero: finite, up to 1e12).  They are symmetric, and
//! \f$\partial v_\downarrow/\partial\rho_\uparrow\ne0=\partial v_\uparrow/\partial\rho_\downarrow\f$ there, so the clamp's own slope is kept beside them: a client
//! multiplies \f$\delta\rho_\sigma\f$ by \c moves[s] (the chain rule through the clamp).  AT zero it is the slope from below, as an LDA's.
struct GGAKernel
{
    //! Zeroed, one entry per point of \a in: what an \c EvaluateKernel accumulates into.
    explicit GGAKernel(const GGAInput& in)
    {
        for (auto& a : rr) a=rvec_t(in.size(),0.0);
        for (auto& a : rs) a=rvec_t(in.size(),0.0);
        for (auto& a : ss) a=rvec_t(in.size(),0.0);
        for (auto& a : moves) a=rvec_t(in.size(),0.0);
        for (size_t g=0; g<in.size(); g++) {moves[0][g]= in.up[g]>0.0 ? 1.0 : 0.0; moves[1][g]= in.dn[g]>0.0 ? 1.0 : 0.0;}
    }
    static constexpr size_t RS(size_t s, size_t c) {return 3*s+c;}
    static constexpr size_t SS(size_t c, size_t d) {return c<=d ? (c==0 ? d : c==1 ? 2+d : 5) : SS(d,c);}

    rvec_t rr[3];   //!< v2rho2: uu, ud, dd
    rvec_t rs[6];   //!< v2rhosigma, \c RS(s,c)
    rvec_t ss[6];   //!< v2sigma2, \c SS(c,c'): uu_uu, uu_ud, uu_dd, ud_ud, ud_dd, dd_dd
    rvec_t moves[2];   //!< \f$d\max(\rho_\sigma,0)/d\rho_\sigma\f$: 1, or 0 where the channel is clamped (up, down)
};

//! \brief A GGA exchange-correlation functional: ONE face, the batch over a \c GGAInput (GGA design note §2, revised 2026-11-20).
//!
//! It is deliberately NOT an \c ExFunctional: that face's scalar \f$\rho\mapsto v\f$ cannot be answered without \f$\sigma\f$, and a
//! face a class can only throw from is a run-time trap.  So no \f$\rho\f$-only call compiles on a GGA, and an XC term that takes
//! a \c GGAFunctional must also be handed something that produces \f$\nabla\rho\f$ (the term's constructor, stage 2).  Data-free.
class GGAFunctional
{
public:
    virtual ~GGAFunctional() = default;
    //! ADDS this functional's \f$e\f$, \f$v_\rho\f$, \f$v_\sigma\f$ to \a out (one entry per point of \a in), so a composite is a loop.
    virtual void Evaluate(const GGAInput& in, GGAOutput& out) const=0;
    //! ADDS this functional's second derivatives (\c GGAKernel) to \a out: the response kernel's input (GGA stage 6).
    virtual void EvaluateKernel(const GGAInput& in, GGAKernel& out) const=0;
    //! TRUE: what the factory asks (user, 2026-11-20: "the sampler should know (or be able to ask) Exc if σ are needed or not") to
    //! build the GGA term with a density-gradient sampler, which then builds and caches \f$\nabla\rho\f$ at \c RefreshForDensity.
    //! The TYPE already says it (an \c ExFunctional answers false); the query lets a factory or a report ask either face the same way.
    virtual bool ConsumesDensityGradient() const final {return true;}
    //! \copydoc ExFunctional::Role
    virtual TermRoles Role() const=0;
};

//! \brief THE FORGOTTEN-GRADIENT DETECTOR, a live check the GGA term runs once per refresh (user, 2026-11-20: "I have no problem if want to
//! check for σ = 0 everywhere just in case we have a bug and we forgot to calculate (and cache) σ").  THROWS, naming \a route, when
//! \f$\max_g(\sigma_{\uparrow\uparrow}+\sigma_{\downarrow\downarrow})=0\f$ over every point while the density is NOT uniform
//! (\f$\max\rho-\min\rho>10^{-12}\max\rho\f$): a varying density has a nonzero gradient somewhere, so an all-zero \f$\sigma\f$ is a
//! gradient that was never computed, not physics.  A uniform density (the electron gas) passes, as it must.  One pass over the batch:
//! cheap beside the libxc call it guards.  A throw, not an assert: an assert is dead in Release, where the bug would run as an LDA.
void RequireGradientSampled(const GGAInput& in, const std::string& route);   // body: Imp/GGAFunctional.C

//! \brief A SUM OF GGA PARTS behaving as one (PBE = GGA_X_PBE + GGA_C_PBE): the GGA twin of \c CompositeExFunctional, for the same
//! reason (one gather of the summed potential, not one per part).
class CompositeGGAFunctional
    : public virtual GGAFunctional
{
public:
    //! \a parts must be non-empty (THROWS otherwise: a sum of no functionals is not a functional).
    explicit CompositeGGAFunctional(std::vector<std::shared_ptr<const GGAFunctional>> parts) : itsParts(std::move(parts))
    {
        if (itsParts.empty()) throw std::invalid_argument("CompositeGGAFunctional: a sum of no functionals is not a functional");
    }
    virtual void Evaluate(const GGAInput& in, GGAOutput& out) const {for (const auto& p : itsParts) p->Evaluate(in,out);}
    virtual void EvaluateKernel(const GGAInput& in, GGAKernel& out) const {for (const auto& p : itsParts) p->EvaluateKernel(in,out);}
    //! The union of the parts' roles (GGA_X_PBE + GGA_C_PBE: {Exchange, Correlation}).
    virtual TermRoles Role() const {TermRoles r; for (const auto& p : itsParts) r|=p->Role(); return r;}

private:
    std::vector<std::shared_ptr<const GGAFunctional>> itsParts;
};

//! \brief \f$w\,f\f$: one GGA part at a FIXED weight, the GGA twin of \c ScaledExFunctional -- a GGA hybrid's \f$(1-a)E_x^{GGA}\f$ (PBE0:
//! \f$0.75\,E_x^{PBE}\f$), so the weighted parts stay inside ONE composite (one gather).  Every output is \a w times the part's: \f$e\f$,
//! \f$v_\rho\f$ and \f$v_\sigma\f$ are all linear in the weight.
class ScaledGGAFunctional
    : public virtual GGAFunctional
{
public:
    //! THROWS on a null part (a user-reachable choice builds it: a throw, not an assert).
    ScaledGGAFunctional(double w, std::shared_ptr<const GGAFunctional> part) : itsW(w), itsPart(std::move(part))
    {
        if (!itsPart) throw std::invalid_argument("ScaledGGAFunctional: no functional to scale");
    }
    //! The part's batch into a zeroed scratch record, then \a w times it into \a out (an Evaluate ACCUMULATES: \a out may already hold
    //! the composite's other parts, so the part cannot write it directly).
    virtual void Evaluate(const GGAInput& in, GGAOutput& out) const
    {
        GGAOutput mine(in);
        itsPart->Evaluate(in, mine);
        for (size_t g=0; g<in.size(); g++)
        {
            out.e  [g]+=itsW*mine.e  [g];
            out.vUp[g]+=itsW*mine.vUp[g];  out.vDn[g]+=itsW*mine.vDn[g];
            out.vsUU[g]+=itsW*mine.vsUU[g]; out.vsUD[g]+=itsW*mine.vsUD[g]; out.vsDD[g]+=itsW*mine.vsDD[g];
        }
    }
    //! The same for the second derivatives (linear in the weight too).
    virtual void EvaluateKernel(const GGAInput& in, GGAKernel& out) const
    {
        GGAKernel mine(in);
        itsPart->EvaluateKernel(in, mine);
        for (size_t g=0; g<in.size(); g++)
        {
            for (size_t i=0;i<3;i++) out.rr[i][g]+=itsW*mine.rr[i][g];
            for (size_t i=0;i<6;i++) {out.rs[i][g]+=itsW*mine.rs[i][g]; out.ss[i][g]+=itsW*mine.ss[i][g];}
        }
    }
    virtual TermRoles Role() const {return itsPart->Role();}   //!< a weight changes no role

private:
    double                               itsW;
    std::shared_ptr<const GGAFunctional> itsPart;
};

} //namespace
