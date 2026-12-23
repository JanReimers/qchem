// File: ExchangeFunctional.C   Exchange potential for DFT.
//! \file Hamiltonian/Internal/ExchangeFunctional.C
//! \brief Exchange potential for DFT.
//! \ingroup qcHamiltonian
module;
#include <cassert>
export module qchem.Hamiltonian.Internal.ExFunctional;
import std.compat;
import qchem.Streamable;
export import qchem.Symmetry.Spin;   // Spin -- the channel argument of the spin-native face
export import qchem.Types;           // rvec_t -- the batch records
export import qchem.Hamiltonian.TermRole;   // TermRoles: what Role() answers

export namespace qchem::Hamiltonian
{

//! \brief THE BATCH INPUT of an LDA evaluation, spin-native: \f$\rho_\uparrow,\rho_\downarrow\f$, one entry per point in the caller's order.
//! An LDA reads nothing else, so this record HAS nothing else: a GGA's input is its own type (\c GGAInput, \c qchem.Hamiltonian.Internal.GGAFunctional)
//! with \f$\sigma\f$ required, never an optional member of a shared record (user, 2026-11-20).  An unpolarized run is its
//! \f$\rho_\uparrow=\rho_\downarrow=\rho/2\f$ collapse, which the TERM supplies (pin 5).
struct LDAInput
{
    rvec_t up, dn;   //!< \f$\rho_\uparrow,\rho_\downarrow\f$
    size_t size() const {return up.size();}
};

//! \brief THE BATCH OUTPUT of an LDA: the energy density PER UNIT VOLUME \f$e\f$ (\f$E_{xc}=\sum_g w_g e_g\f$) and
//! \f$v_{\rho\sigma}=\partial e/\partial\rho_\sigma\f$.  A composite SUMS outputs.
struct LDAOutput
{
    rvec_t e;          //!< energy density per unit volume, \f$\sum_\sigma\rho_\sigma\varepsilon^\sigma\f$
    rvec_t vUp, vDn;   //!< \f$\partial e/\partial\rho_\uparrow,\ \partial e/\partial\rho_\downarrow\f$
    //! Zeroed, one entry per point of \a in: what an \c Evaluate accumulates into.
    explicit LDAOutput(const LDAInput& in) : e(in.size(),0.0), vUp(in.size(),0.0), vDn(in.size(),0.0) {}
};

//! \brief An XC functional as a pure VALUE face: \f$\rho\mapsto v_{xc}\f$ and \f$\rho\mapsto
//! \varepsilon_{xc}\f$.  Data-free, like every other abstract interface in the project.
//!
//! It used to ALSO be a \c ScalarFunction<double> -- a FIELD face \f$r\mapsto v_{xc}(\rho(r))\f$ -- which
//! forced it to carry a \c const ρ* and a \c bool isPolarized as protected data, and to have
//! that pointer injected AFTER construction by \c InsertChargeDensity (V1.13's hidden-init landmine: on the
//! PW/GPW path it was simply never set, so \c op()(r) would have dereferenced null).  Every implementation
//! of that face was literally \c GetVxc((*itsChargeDensity)(r)), i.e. the value face composed with a density
//! the object should never have owned.
//!
//! A field is now built where it is USED, by an adapter holding (functional, density) as CONSTRUCTOR
//! arguments -- \c VxcDensity / \c EpsXcDensity in Imp/FittedVxc.C, \c PolVcDensity / \c PolEpsCDensity in
//! Imp/FittedVxc.C, the sampled fields in Imp/PWTerms_XC.C.  So the density arrives as an argument, not as
//! latched state, and the "which density am I attached to?" question cannot be answered wrongly.
//! (\c isPolarized went with it, and so -- V1.37 step 3 -- did \c SlaterExchange's Spin tag: polarization
//! is not a property of a functional at all; the TERM supplies per-channel densities to the spin-native
//! face below, and the imposed subgroup decides what those densities are.)
class ExFunctional
    : public virtual Streamable
{
public:
    //! \brief WHICH PHYSICAL ROLES this functional plays: {Exchange}, {Correlation}, or both for a jointly-coded one (user rulings
    //! 2026-12-20; "[exchange and correlation as one role] this is not true!!").  The XC term that carries it answers this as its own
    //! \c Role(), so an exchange-only Xα run's term is not labelled a correlation term.  PURE: every functional knows what it is.
    virtual TermRoles Role() const=0;
    //! \name The \f$\zeta=0\f$ scalar face: the TOTAL density of a closed shell.
    //! The historical single-density formulation, and still the primitive a CHANNEL-SEPARABLE functional
    //! (exchange) is written in.  Both are pure: \f$\varepsilon_{xc}=\tfrac34 v_x\f$ is exact for Dirac/Slater exchange
    //! only, so a default would be a silently wrong answer for any other functional (OOD §I.1).
    //!@{
    virtual double GetVxc  (double rho) const=0;
    virtual double GetEpsXc(double rho) const=0;
    //!@}

    //! \name THE SPIN-NATIVE FACE -- what every term consumes (V1.37 step 3, 2026-09-14).
    //!
    //! \f$v_{xc}^\sigma(\rho_\uparrow,\rho_\downarrow)\f$ and the per-channel energy per particle
    //! \f$\varepsilon^\sigma(\rho_\uparrow,\rho_\downarrow)\f$, defined so that
    //! \f$E_{xc}=\sum_\sigma\int\rho_\sigma\,\varepsilon^\sigma\f$ -- the form a per-spin density
    //! CONTRACTS against (\f$\mathrm{Tr}(D_\sigma\langle i|\varepsilon^\sigma|j\rangle)\f$), and the form a
    //! composite of functionals SUMS.  Spin-native is THE formulation; an unpolarized run is its
    //! \f$\rho_\uparrow=\rho_\downarrow=\rho/2\f$ collapse, which the TERM supplies (the folded doublet
    //! block hands over \f$\rho/2\f$ per channel) -- no functional carries a polarization flag any more.
    //!
    //! The DEFAULTS are the CHANNEL-SEPARABLE (exchange) rule, \f$v^\sigma=v_x(\rho_\sigma)\f$ with
    //! \f$v_x^\sigma(\rho_\sigma)=v_x^{\zeta=0}(2\rho_\sigma)\f$ (spin scaling: the closed-shell formula at
    //! the density a channel would have if doubled).  At \f$\zeta=0\f$ they reproduce the scalar face
    //! BIT FOR BIT (\f$2\cdot\tfrac12\rho=\rho\f$ exactly).  A correlation functional -- which COUPLES the
    //! channels through \f$r_s\f$ and \f$\zeta\f$ -- overrides both; a scalar-only wrapper (libxc)
    //! overrides them to refuse \f$\zeta\neq0\f$.
    //!@{
    virtual double GetVxc  (double up, double dn, const Spin& s) const {return GetVxc  (2.0*(s==Spin::Down ? dn : up));}
    virtual double GetEpsXc(double up, double dn, const Spin& s) const {return GetEpsXc(2.0*(s==Spin::Down ? dn : up));}
    //! The XC energy density PER UNIT VOLUME, \f$e=\sum_\sigma\rho_\sigma\varepsilon^\sigma\f$ -- what a
    //! quadrature integrates.  Per volume, not per particle, because per-particle forms do not share a
    //! denominator across a composite (\f$\rho_{tot}\f$ is zero in vacuum).  Derived, never overridden.
    double GetExcDensity(double up, double dn) const
    {return up*GetEpsXc(up,dn,Spin::Up) + dn*GetEpsXc(up,dn,Spin::Down);}
    //!@}

    //! \brief THE XC KERNEL \f$f_{xc}^{\sigma\sigma'}=\partial v^\sigma/\partial\rho_{\sigma'}\f$ at
    //! \f$(\rho_\uparrow,\rho_\downarrow)\f$ -- the second derivative of \f$E_{xc}\f$ a LINEAR RESPONSE needs
    //! (doc/LinearResponsePlan.md row H3).  Spin-native from the first line, like the face above (pin 5).
    //!
    //! EVERY FUNCTIONAL ANSWERS WITH AN ANALYTIC KERNEL (2026-11-22): Slater and VWN differentiate their own energy with
    //! Enzyme, \c Libxc_LDA calls libxc's \c xc_lda_fxc.  There is no default: the four-point difference of \c GetVxc that
    //! stood here lost its last production user when libxc's kernel landed, and a finite difference lives only in the test
    //! tree, as the gate each analytic kernel keeps (\c UTHamiltonian \c XCKernel.*; LinearResponsePlan D6's rule).  A new
    //! functional states its kernel.  ITS DENSITY GUARD IS ITS OWN \c GetVxc's, NEVER A STRICTER ONE: the kernel must be the derivative of the
    //! potential the SCF builds, so where \c GetVxc moves with rho the kernel answers its derivative there (vanishing density means rho <= 0
    //! for Slater and VWN; libxc applies its own threshold to both calls).  A 1e-12 cutoff that \c GetVxc did not share once dropped the
    //! correlation kernel on an atom's far tail: Ne LDA's kernel missed the FD of its own Fock by 1.2e-7 on the diffuse p function, flat in h
    //! (lane A 2026-12-20, ResponseKernel.Ne_LDA_AtomDoorEqualsFiniteDifference_*).
    virtual double GetFxc(double up, double dn, const Spin& s, const Spin& t) const=0;

    //! \brief How much denser the \f$v_{xc}\f$-fit grid must be than the wavefunction bandwidth, as a
    //! multiplier on the fit-basis energy cutoff (the CP2K \c REL_CUTOFF idea).
    //!
    //! The gradient enhancement of a GGA adds bandwidth to \f$v_{xc}\f$, so its fit grid must out-resolve the
    //! density's own {G}.  *How much* denser is a property of the FUNCTIONAL TYPE, which only the Hamiltonian
    //! side knows.  The functional distils that appetite to a scalar here; the basis stays functional-agnostic
    //! (handing an \c ExFunctional& to a \c qcBasisSet method would be a library cycle -- pass the NUMBER).
    //! LDA is band-limited to the density's own bandwidth \f$\Rightarrow 1\f$; a GGA overrides with ~1.5--2.
    virtual double GridCutoffFactor() const {return 1.0;}

    //! \name THE BATCH FACE (GGA design note §2, revised 2026-11-20: an LDA batch, typed).
    //! One evaluation over many points, records in and out.  \c Evaluate ADDS this functional's contribution to \a out, so a composite
    //! is a loop.  The DEFAULT loops the spin-native scalar face above, so every LDA answers with the numbers it gives today, point for
    //! point (a COMPOSITE's e associates its sum differently from its point face: roundoff, measured 1 ulp).  A GGA is NOT an
    //! \c ExFunctional: it has no \f$\rho\f$-only face to give, and its batch takes a \c GGAInput (\c qchem.Hamiltonian.Internal.GGAFunctional).
    //!@{
    virtual void Evaluate(const LDAInput& in, LDAOutput& out) const
    {
        for (size_t g=0;g<in.size();++g)
        {
            const double u=in.up[g], d=in.dn[g];
            out.e  [g]+=GetExcDensity(u,d);
            out.vUp[g]+=GetVxc(u,d,Spin::Up);
            out.vDn[g]+=GetVxc(u,d,Spin::Down);
        }
    }
    //! FALSE: an LDA reads no \f$\nabla\rho\f$, so the factory builds its term with no gradient sampler (the \c GGAFunctional face
    //! answers true).  User, 2026-11-20: "the sampler should know (or be able to ask) Exc if σ are needed or not".
    virtual bool ConsumesDensityGradient() const final {return false;}
    //!@}
};

// (The separate SpinCorrelation capability face is GONE -- V1.37 step 3.  It existed because only
//  correlation had a two-channel formulation while exchange rode a Spin-TAGGED functional and a bool on the
//  term; with spin-native as THE face on every functional, a term needs one face and no cross-cast.)

//! \brief A SUM OF FUNCTIONALS behaving as ONE (user, 2026-09-04).
//!
//! ⛔ WHY IT EXISTS, AND IT IS NOT TIDINESS.  Exchange and correlation were separate Hamiltonian TERMS,
//! and each term does its own real-space GATHER of its potential onto the basis.  The gather is LINEAR in
//! the field, so
//! \f$\langle i|v_x|j\rangle+\langle i|v_c|j\rangle=\langle i|(v_x+v_c)|j\rangle\f$: summing the two
//! POTENTIALS pointwise and gathering ONCE is the same operator for half the work.  Measured on the MnO
//! parity row (2026-09-04): 16 of 23 integrate-back calls per 3 SCF iterations were this split, against a
//! gather that is 71% of the run (doc/OpenWork.md bin 1).
//!
//! ⚠ NOT BIT-IDENTICAL: \c gather(a)+gather(b) and \c gather(a+b) differ in the last bits, so pinned
//! energies move at roundoff scale.  The OPERATOR is unchanged.
//!
//! EVERY part answers the same spin-native face with its own rule (channel-separable exchange reads its
//! own channel; correlation couples both), so the sum is a plain loop and adding a third functional is a
//! \c push_back, not a new term and not a new branch.
class CompositeExFunctional
    : public virtual ExFunctional
{
public:
    //! \a parts must be non-empty; each is kept alive by the composite.
    explicit CompositeExFunctional(std::vector<std::shared_ptr<ExFunctional>> parts) : itsParts(std::move(parts))
    {
        assert(!itsParts.empty() && "CompositeExFunctional: a sum of no functionals is not a functional");
    }

    // ---- the scalar (zeta=0) face: a plain sum -------------------------------------------------------
    virtual double GetVxc(double rho) const
    {double v=0.0; for (const auto& p : itsParts) v+=p->GetVxc(rho); return v;}
    virtual double GetEpsXc(double rho) const
    {double e=0.0; for (const auto& p : itsParts) e+=p->GetEpsXc(rho); return e;}
    // ---- the spin-native face: a plain sum, each part answering with its own rule ---------------------
    virtual double GetVxc(double up, double dn, const Spin& s) const
    {double v=0.0; for (const auto& p : itsParts) v+=p->GetVxc(up,dn,s); return v;}
    virtual double GetEpsXc(double up, double dn, const Spin& s) const
    {double e=0.0; for (const auto& p : itsParts) e+=p->GetEpsXc(up,dn,s); return e;}
    //! Each part answers with its OWN kernel (an analytic override where it has one) -- never a difference of the sum.
    virtual double GetFxc(double up, double dn, const Spin& s, const Spin& t) const
    {double f=0.0; for (const auto& p : itsParts) f+=p->GetFxc(up,dn,s,t); return f;}
    //! The batch: each part adds its own contribution.
    virtual void Evaluate(const LDAInput& in, LDAOutput& out) const
    {for (const auto& p : itsParts) p->Evaluate(in,out);}
    //! The DENSEST part wins: a GGA in the mix sets the fit grid for the whole sum.
    virtual double GridCutoffFactor() const
    {double f=1.0; for (const auto& p : itsParts) f=max(f,p->GridCutoffFactor()); return f;}

    std::ostream& Write(std::ostream& os) const
    {for (const auto& p : itsParts) p->Write(os); return os;}
    //! The union of the parts' roles (Dirac exchange + VWN: {Exchange, Correlation}).
    virtual TermRoles Role() const {TermRoles r; for (const auto& p : itsParts) r|=p->Role(); return r;}

private:
    std::vector<std::shared_ptr<ExFunctional>> itsParts;
};

//! \brief \f$w\,f\f$: one functional at a FIXED weight, so a weighted sum of DFT parts on ONE mesh stays inside ONE composite (one gather)
//! -- the hybrid's \f$(1-a)E_x^{DFT}\f$ (V-HAM-COMPOSE step 3, lane S 2026-11-26).  A cross-FAMILY sum (\f$a\,K_{HF}\f$) is the mixer term's
//! (qchem.Hamiltonian.Internal.Mixed), never this.  Every face is \a w times the part's, the kernel included: \f$E_{xc}\f$ is linear in the
//! weight, so are its derivatives.
class ScaledExFunctional
    : public virtual ExFunctional
{
public:
    ScaledExFunctional(double w, std::shared_ptr<ExFunctional> part) : itsW(w), itsPart(std::move(part))
    {
        assert(itsPart && "ScaledExFunctional: no functional to scale");
    }
    virtual double GetVxc  (double rho) const {return itsW*itsPart->GetVxc  (rho);}
    virtual double GetEpsXc(double rho) const {return itsW*itsPart->GetEpsXc(rho);}
    virtual double GetVxc  (double up, double dn, const Spin& s) const {return itsW*itsPart->GetVxc  (up,dn,s);}
    virtual double GetEpsXc(double up, double dn, const Spin& s) const {return itsW*itsPart->GetEpsXc(up,dn,s);}
    virtual double GetFxc(double up, double dn, const Spin& s, const Spin& t) const {return itsW*itsPart->GetFxc(up,dn,s,t);}
    //! The part's batch into a zeroed scratch record, then \a w times it into \a out (an Evaluate ACCUMULATES, so the part cannot write
    //! \a out directly: \a out may already hold the other parts of a composite).
    virtual void Evaluate(const LDAInput& in, LDAOutput& out) const
    {
        LDAOutput mine(in);
        itsPart->Evaluate(in, mine);
        for (size_t g=0; g<in.size(); g++) {out.e[g]+=itsW*mine.e[g]; out.vUp[g]+=itsW*mine.vUp[g]; out.vDn[g]+=itsW*mine.vDn[g];}
    }
    virtual double GridCutoffFactor() const {return itsPart->GridCutoffFactor();}   //!< a weight adds no bandwidth
    virtual TermRoles Role() const {return itsPart->Role();}                       //!< a weight changes no role
    std::ostream& Write(std::ostream& os) const {os << itsW << " x "; return itsPart->Write(os);}
private:
    double                        itsW;
    std::shared_ptr<ExFunctional> itsPart;
};

} //namespace