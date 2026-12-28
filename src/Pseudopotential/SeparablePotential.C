// File: Pseudopotential/SeparablePotential.C  Separable (Kleinman-Bylander) NONLOCAL potential.
//! \file Pseudopotential/SeparablePotential.C
//! \brief Separable (Kleinman-Bylander) NONLOCAL potential.
//! \ingroup qcPseudopotential
//
// Rung 2 of "lineage A" (see doc/OldPlans/PlaneWavePlan.md): a norm-conserving pseudopotential's nonlocal part
// in Kleinman-Bylander separable form,
//     V_NL = Sum_{atom a} Sum_{projector p} |beta^a_p> D_p <beta^a_p| .
// In a plane-wave basis each projector contributes a reciprocal-space radial form factor
// beta-tilde_p(|q|) (q = k+G) and a KB coefficient D_p; the basis set (Orbital_PP_IBS::
// MakeProjectorMatrix) folds in 1/Omega and the structure-factor phase e^{-i(G-G').tau_a}.
//
// This is the nonlocal sibling of LocalPotential: the external one-body potential is V = V_loc +
// V_nonlocal, both model-parameterized contributions to the SAME external block.
//
// Angular channels: each projector carries an angular momentum l (L); MakeProjectorMatrix
// weights its rank-1 radial product by the addition-theorem factor (2l+1) P_l(cos gamma), gamma the angle
// between k+G and k+G' -- the SAME angular structure the APW/LAPW sphere terms use.  l=0 (P_0=1) is the
// spherically-symmetric s-channel.  The radial form factor beta-tilde_l(|q|) is a model input here (the
// production norm-conserving / PAW route obtains it from a spherical-Bessel transform j_l of beta_l(r)).
module;
#include <cassert>

export module qchem.Pseudopotential.SeparablePotential;
import std.compat;
export import qchem.BasisSet.Orbital_PP_IBS;   // SpeciesProjectorSet(+_R,+_Gaussian), Math::Gaussian
import qchem.Constants;   // FourPi, Pi
import qchem.Math.Gaussian;   // the closed-form terms the potentials hand out
import qchem.FaceMissing;   // RequireFace: a species model without the view the basis needs is said loudly, with its Z

export namespace qchem::Pseudopotential
{

using BasisSet::SpeciesProjectorSet;
using BasisSet::SpeciesProjectorSet_R;
using BasisSet::SpeciesProjectorSet_Gaussian;

//! \brief A separable (Kleinman-Bylander) nonlocal potential IS a species projector set -- the neutral face
//! carries everything the structural core used to (count, angular momenta, the diagonalised per-projector
//! weights, the reciprocal radial shape); the real-space and closed-Gaussian radial views are its optional
//! capability faces.  V1.2: the abstract faces this module used to define (SeparablePotential_Base/_R/
//! _Gaussian) live in qcBasisSet as those three; these names are kept as the pseudopotential-side words.
using SeparablePotential          = SpeciesProjectorSet;
using SeparablePotential_R        = SpeciesProjectorSet_R;
using SeparablePotential_Gaussian = SpeciesProjectorSet_Gaussian;

//! \brief A single Gaussian Kleinman-Bylander projector in channel \a l,
//! \f$\tilde\beta(q)=e^{-\sigma^2 q^2/2}\f$ with coefficient \f$D\f$ -- a minimal analytic demonstrator
//! of the separable nonlocal structure (each atom contributes a rank-1 \f$V_{NL}\f$ per channel).
//! Defaults to l=0 (the s-channel), so existing callers are unaffected.
class GaussianProjector : public virtual SeparablePotential, public virtual SeparablePotential_R,
                          public virtual SeparablePotential_Gaussian
{
public:
    GaussianProjector(double sigma, double D, int l=0) : itsSigma(sigma), itsD(D), itsL(l) {}
    virtual size_t Count  (int) const override {return 1;}
    virtual double Weight (int, size_t) const override {return itsD;}
    virtual double RadialQ(int, size_t, double q) const override {return std::exp(-0.5*itsSigma*itsSigma*q*q);}
    virtual bool   CanSlopeQ() const override {return true;}
    virtual double RadialQSlope(int, size_t, double q) const override {return -itsSigma*itsSigma*q*std::exp(-0.5*itsSigma*itsSigma*q*q);}
    virtual int    L      (int, size_t) const override {return itsL;}
    //! Real-space s-channel demonstrator: the Gaussian whose j_0 transform is sqrt(4pi) e^{-sigma^2 q^2/2},
    //! i.e. beta(r) = (2 sqrt2 / sigma^3) e^{-r^2/2 sigma^2}.  (Consistent for l=0, the default channel.)
    virtual double RadialR(int, size_t, double r) const override
    {
        return 2.0*std::sqrt(2.0)/(itsSigma*itsSigma*itsSigma) * std::exp(-0.5*r*r/(itsSigma*itsSigma));
    }
    virtual double SharpnessR(int, size_t) const override {return 0.5/(itsSigma*itsSigma);}   // the one exponent
    //! The same radial in closed Gaussian form (one term, n=0; BetaR == c e^{-alpha r^2} by construction).
    virtual std::vector<Math::Gaussian> AsGaussians(int, size_t) const override
    {
        return { { 2.0*std::sqrt(2.0)/(itsSigma*itsSigma*itsSigma), 0, 0.5/(itsSigma*itsSigma) } };
    }
private:
    double itsSigma; //!< Projector width (Bohr).
    double itsD;     //!< KB coefficient (energy).
    int    itsL;     //!< Angular-momentum channel.
};

//! \brief A real norm-conserving pseudopotential's nonlocal part in the analytic Goedecker / Hartwigsen-
//! Goedecker-Hutter (HGH) form.  Each angular channel \a l supplies a projector radius \f$r_l\f$ and a
//! symmetric coupling matrix \f$h^l_{ij}\f$ (1-3 projectors).  The reciprocal radial projectors are the
//! closed-form HGH momentum-space functions \f$\tilde\beta_i^l(q)=\frac{1}{4\pi}\,
//! \pi^{5/4} q^l \sqrt{r_l^{2l+3}}\,Q_i^l(qr_l)\,e^{-(qr_l)^2/2}\f$ (the \f$4\pi\f$ makes them the bare
//! spherical-Bessel transforms \f$\int\beta_i^l(r)j_l(qr)r^2dr\f$, cross-checked analytically).
//!
//! The coupled \f$h^l\f$ is diagonalised once into independent Kleinman-Bylander projectors: with
//! \f$h^l=\sum_\alpha\lambda_\alpha v_\alpha v_\alpha^T\f$, projector \f$\alpha\f$ has KB coefficient
//! \f$D_\alpha=\lambda_\alpha\f$ and form factor \f$\tilde\beta_\alpha(q)=\frac{1}{\sqrt{4\pi}}
//! \sum_i v_{\alpha,i}\,\pi^{5/4} q^l\sqrt{r_l^{2l+3}}Q_i^l e^{-(qr_l)^2/2}\f$, so the generic
//! (2l+1)P_l(cosγ) assembler in PlaneWave_IBS reproduces \f$\frac1\Omega(2l+1)P_l\sum_{ij}\tilde\beta_i
//! h_{ij}\tilde\beta_j\f$ exactly.
class HGH_SeparablePotential : public virtual SeparablePotential, public virtual SeparablePotential_R,
                               public virtual SeparablePotential_Gaussian
{
public:
    //! Build by adding channels (AddChannel) from real GTH parameters; the GTH database reader
    //! (GetGTH in GTH_Potentials.C) is the per-element source, replacing hardcoded factories.
    //! ONE species, \a Z: every \a Z-taking face THROWS for any other (OOD D13; see \c HGH_LocalPotential).
    explicit HGH_SeparablePotential(int Z) : itsZ(Z) {}

    virtual size_t Count  (int Z)           const override {RequireSpecies(Z); return itsProj.size();}
    virtual double Weight (int Z, size_t p) const override {RequireSpecies(Z); return itsProj[p].D;}
    virtual int    L      (int Z, size_t p) const override {RequireSpecies(Z); return itsProj[p].l;}
    virtual double RadialQ(int Z, size_t p, double q) const override
    {
        RequireSpecies(Z);
        const Proj& pr=itsProj[p];
        double s=0.0;                                          // (1/sqrt 4pi) Sum_i v_i projG_i(q)
        for (size_t i=0;i<pr.v.size();i++) s += pr.v[i]*ProjG(q, pr.l, static_cast<int>(i), pr.rl);
        return s/std::sqrt(FourPi);
    }
    //! \f$d\tilde\beta_p/dq\f$, the closed-form slope of \c RadialQ (CellHalf_Design §5): \c ProjGSlope term by term.
    virtual bool   CanSlopeQ() const override {return true;}
    virtual double RadialQSlope(int Z, size_t p, double q) const override
    {
        RequireSpecies(Z);
        const Proj& pr=itsProj[p];
        double s=0.0;
        for (size_t i=0;i<pr.v.size();i++) s += pr.v[i]*ProjGSlope(q, pr.l, static_cast<int>(i), pr.rl);
        return s/std::sqrt(FourPi);
    }
    //! Real-space radial projector \f$\beta_p(r)=\sum_i v_i\,p_i^l(r)\f$ (the diagonalised KB combination of
    //! the analytic HGH real-space radials).  Its \f$j_l\f$ transform reproduces \f$\mathrm{Projector}_p(q)/
    //! \sqrt{4\pi}\f$ (the SeparablePotential_R contract; checked in UTPseudopotential).
    virtual double RadialR(int Z, size_t p, double r) const override
    {
        RequireSpecies(Z);
        const Proj& pr=itsProj[p];
        double s=0.0;
        for (size_t i=0;i<pr.v.size();i++) s += pr.v[i]*ProjR(r, pr.l, static_cast<int>(i), pr.rl);
        return s;
    }
    //! Every term of channel \a p shares the exponent \f$1/2r_l^2\f$ (AsGaussians below), so that IS the sharpness.
    virtual double SharpnessR(int Z, size_t p) const override {RequireSpecies(Z); return 0.5/(itsProj[p].rl*itsProj[p].rl);}
    //! The same radial in CLOSED Gaussian form: ProjR is \f$\sqrt2\,r^{l+2i}e^{-r^2/2r_l^2}/(r_l^a\sqrt{\Gamma(a)})\f$,
    //! so \f$\beta_p(r)=\sum_i c_i\,r^{\,l+2i}\,e^{-\alpha r^2}\f$ with \f$c_i=v_i\sqrt2/(r_l^{a_i}\sqrt{\Gamma(a_i)})\f$,
    //! \f$\alpha=1/2r_l^2\f$ -- term-by-term identical to BetaR (exact, not a fit).
    virtual std::vector<Math::Gaussian> AsGaussians(int Z, size_t p) const override
    {
        RequireSpecies(Z);
        const Proj& pr=itsProj[p];
        std::vector<Math::Gaussian> terms;
        for (size_t i=0;i<pr.v.size();i++)
        {
            double a = pr.l + (4*i+3)/2.0;
            terms.push_back({ pr.v[i]*std::sqrt(2.0)/(std::pow(pr.rl,a)*std::sqrt(std::tgamma(a))),
                              static_cast<int>(i), 0.5/(pr.rl*pr.rl) });
        }
        return terms;
    }

    //! \brief Add an angular channel from its symmetric KB coefficient matrix \a h (the HGH h-matrix
    //! for momentum \a l, with projector radius \a rl): diagonalise into independent KB projectors
    //! \f$|\beta\rangle D\langle\beta|\f$.  A 0x0 \a h (a tabulated channel with no projectors) adds
    //! nothing.  Public so the GTH table reader can assemble a potential channel-by-channel.
    void AddChannel(int l, double rl, const std::vector<std::vector<double>>& h)
    {
        for (auto& [lambda,v] : SymEig(h)) itsProj.push_back(Proj{l, rl, lambda, std::move(v)});
    }

private:
    struct Proj { int l; double rl; double D; std::vector<double> v; };  //!< one diagonalised KB projector
    void RequireSpecies(int Z) const
    {
        if (Z!=itsZ) throw std::logic_error("HGH_SeparablePotential: the model of Z="+std::to_string(itsZ)+" asked about Z="+std::to_string(Z)+
                                            " -- a multi-species cell takes MultiSpecies_SeparablePotential");
    }
    int itsZ;
    std::vector<Proj> itsProj;

    //! Eigenpairs (lambda, normalised eigenvector) of a small symmetric matrix, by cyclic Jacobi.  The KB
    //! form needs the spectral decomposition Sum_p lambda_p v_p v_p^T, which is invariant to eigenvector
    //! sign and ordering -- so any correct symmetric eigensolver gives the same potential.  Handles n=0
    //! (no projectors) and n=1 (trivial) as well as the 2x2/3x3 HGH channels.
    static std::vector<std::pair<double,std::vector<double>>> SymEig(const std::vector<std::vector<double>>& h)
    {
        size_t n=h.size();
        std::vector<std::pair<double,std::vector<double>>> out;
        if (n==0) return out;

        std::vector<std::vector<double>> A=h;                              // working copy, diagonalised in place
        std::vector<std::vector<double>> V(n, std::vector<double>(n,0.0)); // accumulated eigenvectors (-> identity)
        for (size_t i=0;i<n;i++) V[i][i]=1.0;

        for (int sweep=0; sweep<100; sweep++)
        {
            double off=0.0;
            for (size_t p=0;p<n;p++) for (size_t q=p+1;q<n;q++) off+=A[p][q]*A[p][q];
            if (off<1e-30) break;
            for (size_t p=0;p<n;p++) for (size_t q=p+1;q<n;q++)
            {
                if (std::abs(A[p][q])<1e-300) continue;
                double theta=(A[q][q]-A[p][p])/(2*A[p][q]);
                double t=(theta>=0?1.0:-1.0)/(std::abs(theta)+std::sqrt(theta*theta+1.0));
                double c=1.0/std::sqrt(t*t+1.0), s=t*c;
                for (size_t k=0;k<n;k++) { double a=A[k][p],b=A[k][q]; A[k][p]=c*a-s*b; A[k][q]=s*a+c*b; }
                for (size_t k=0;k<n;k++) { double a=A[p][k],b=A[q][k]; A[p][k]=c*a-s*b; A[q][k]=s*a+c*b; }
                for (size_t k=0;k<n;k++) { double a=V[k][p],b=V[k][q]; V[k][p]=c*a-s*b; V[k][q]=s*a+c*b; }
            }
        }
        for (size_t i=0;i<n;i++)
        {
            std::vector<double> vec(n);
            for (size_t k=0;k<n;k++) vec[k]=V[k][i];
            out.push_back({A[i][i], std::move(vec)});
        }
        return out;
    }

    //! HGH momentum-space polynomial Q_i^l(x), x=q r_l (Goedecker/HGH; pyscf _qli, 0-indexed i).
    static double Qli(double x, int l, int i)
    {
        using std::sqrt;
        double x2=x*x;
        if (l==0 && i==0) return 4*sqrt(2.0);
        if (l==0 && i==1) return 8*sqrt(2.0/15)*(3-x2);
        if (l==0 && i==2) return (16.0/3)*sqrt(2.0/105)*(15-10*x2+x2*x2);
        if (l==1 && i==0) return 8*sqrt(1.0/3);
        if (l==1 && i==1) return 16*sqrt(1.0/105)*(5-x2);
        if (l==1 && i==2) return (32.0/3)*sqrt(1.0/1155)*(35-14*x2+x2*x2);
        if (l==2 && i==0) return 8*sqrt(2.0/15);
        if (l==2 && i==1) return (16.0/3)*sqrt(2.0/105)*(7-x2);
        if (l==3 && i==0) return 16*sqrt(1.0/105);
        if (l==3 && i==1) return (32.0/3)*sqrt(1.0/1155)*(9-x2);
        // The real-space ProjR is general in (l,i); these momentum-space polynomials Q_i^l are the matching
        // closed forms (Goedecker/HGH; pyscf _qli), each cross-checked numerically by the Bessel transform
        // int ProjR(r) j_l(qr) r^2 dr == ProjG (UTPseudopotential).  l<=3 covers all tabulated GTH/HGH species.
        assert(false && "HGH Q_i^l: channel not tabulated (l<=3 supported)"); return 0.0;
    }

    //! \f$dQ_i^l/dx\f$, the slope of \c Qli (each \f$Q\f$ a polynomial in \f$x^2\f$).
    static double QliSlope(double x, int l, int i)
    {
        using std::sqrt;
        double x3=x*x*x;
        if (l==0 && i==0) return 0.0;
        if (l==0 && i==1) return 8*sqrt(2.0/15)*(-2*x);
        if (l==0 && i==2) return (16.0/3)*sqrt(2.0/105)*(-20*x+4*x3);
        if (l==1 && i==0) return 0.0;
        if (l==1 && i==1) return 16*sqrt(1.0/105)*(-2*x);
        if (l==1 && i==2) return (32.0/3)*sqrt(1.0/1155)*(-28*x+4*x3);
        if (l==2 && i==0) return 0.0;
        if (l==2 && i==1) return (16.0/3)*sqrt(2.0/105)*(-2*x);
        if (l==3 && i==0) return 0.0;
        if (l==3 && i==1) return (32.0/3)*sqrt(1.0/1155)*(-2*x);
        throw std::logic_error("HGH Q_i^l slope: channel not tabulated (l<=3 supported)");
    }
    //! \f$d\,\mathrm{projG}_{li}/dq\f$: with \f$x=qr_l\f$, \f$\pi^{5/4}\sqrt{r_l^{2l+3}}e^{-x^2/2}[Q'(x)r_lq^l+Q\,l\,q^{l-1}-Q\,q^l x r_l]\f$.
    static double ProjGSlope(double q, int l, int i, double rl)
    {
        const double x=q*rl, ql=(l==0)?1.0:std::pow(q, static_cast<double>(l)), qlm=(l==0)?0.0:(l==1)?1.0:std::pow(q, static_cast<double>(l-1));
        const double Q=Qli(x,l,i);
        return std::pow(Pi,1.25)*std::sqrt(std::pow(rl,2*l+3))*std::exp(-0.5*x*x)*(QliSlope(x,l,i)*rl*ql + Q*l*qlm - Q*ql*x*rl);
    }
    //! Reciprocal HGH projector projG_li(q) = Q_i^l(q r_l) pi^{5/4} q^l sqrt(r_l^{2l+3}) e^{-(q r_l)^2/2}.
    static double ProjG(double q, int l, int i, double rl)
    {
        double x=q*rl, ql=(l==0)?1.0:std::pow(q, static_cast<double>(l));
        return Qli(x,l,i)*std::pow(Pi,1.25)*ql*std::sqrt(std::pow(rl,2*l+3))*std::exp(-0.5*x*x);
    }

    //! Real-space HGH radial projector (Goedecker/HGH normalised form, i 0-indexed):
    //! \f$p_i^l(r)=\sqrt2\,r^{\,l+2i}\,e^{-r^2/2r_l^2}\big/\big(r_l^{\,l+(4i+3)/2}\sqrt{\Gamma(l+(4i+3)/2)}\big)\f$.
    //! \f$\int_0^\infty p_i^l(r)\,j_l(qr)\,r^2\,dr = \mathrm{ProjG}(q,l,i,r_l)\f$ (the inverse of ProjG).
    static double ProjR(double r, int l, int i, double rl)
    {
        double a = l + (4*i+3)/2.0;                       // r_l exponent and Gamma argument
        double x = r/rl;
        return std::sqrt(2.0) * std::pow(r, l+2*i) * std::exp(-0.5*x*x)
             / ( std::pow(rl, a) * std::sqrt(std::tgamma(a)) );
    }
};

//! \brief A multi-species separable potential: the nonlocal sibling of MultiSpecies_LocalPotential -- a
//! router keyed by atomic number \a Z forwarding to the per-species projector model.  Every method takes
//! \a Z, so the basis assembly (which loops atoms and calls Count(a->itsZ) etc.) is unchanged.
//! Register every species (even a purely-local one, whose model simply reports 0 projectors).
class MultiSpecies_SeparablePotential : public virtual SeparablePotential, public virtual SeparablePotential_R,
                                        public virtual SeparablePotential_Gaussian
{
public:
    //! Register species \a Z's nonlocal projector model (atomic number, e.g. 53 for I).
    void Add(int Z, std::shared_ptr<const SeparablePotential> model) {itsByZ[Z]=std::move(model);}
    virtual size_t Count  (int Z)            const override {return Get(Z).Count(Z);}
    virtual double Weight (int Z, size_t p)  const override {return Get(Z).Weight(Z,p);}
    virtual double RadialQ(int Z, size_t p, double q) const override {return Get(Z).RadialQ(Z,p,q);}
    virtual double RadialQSlope(int Z, size_t p, double q) const override {return Get(Z).RadialQSlope(Z,p,q);}
    //! Every registered species model has its slope (vacuously true when empty).
    virtual bool   CanSlopeQ() const override
    {
        for (const auto& [Z,m] : itsByZ) if (!m->CanSlopeQ()) return false;
        return true;
    }
    virtual int    L      (int Z, size_t p)  const override {return Get(Z).L(Z,p);}
    //! The real-space view: cross-cast the sub-model to its real radial leaf (sanctioned abstract->abstract,
    //! via the shared SpeciesProjectorSet core) -- a dual-view model (HGH) is-a SeparablePotential_R too.
    virtual double RadialR(int Z, size_t p, double r) const override
    {
        return RequireFace<SeparablePotential_R>(Get(Z), "MultiSpecies_SeparablePotential::RadialR", Species(Z), kNeedsRealSpace)
            .RadialR(Z,p,r);
    }
    virtual double SharpnessR(int Z, size_t p) const override
    {
        return RequireFace<SeparablePotential_R>(Get(Z), "MultiSpecies_SeparablePotential::SharpnessR", Species(Z), kNeedsRealSpace)
            .SharpnessR(Z,p);
    }
    //! The closed-Gaussian view: forwarded the same way (every species model must supply it for the router
    //! to; today HGH and the Gaussian demonstrator both do).
    virtual std::vector<Math::Gaussian> AsGaussians(int Z, size_t p) const override
    {
        return RequireFace<SeparablePotential_Gaussian>(Get(Z), "MultiSpecies_SeparablePotential::AsGaussians", Species(Z),
                                                        kNeedsGaussianForm).AsGaussians(Z,p);
    }
private:
    //! The species' model; an unregistered Z throws (a broken wiring invariant: the factory registers every species).
    const SeparablePotential& Get(int Z) const
    {
        auto it=itsByZ.find(Z);
        if (it==itsByZ.end())
            throw std::logic_error("MultiSpecies_SeparablePotential: no projector model registered for "+Species(Z)
                                   +" (the factory registers every species of the structure, even a purely local one)");
        return *it->second;
    }
    static std::string Species(int Z) { return "species Z="+std::to_string(Z); }
    //! The two remedies a user can state when a species' model lacks a view the basis needs (refusal wording).
    static constexpr const char* kNeedsRealSpace   ="state a pseudopotential with a real-space projector form for this species (HGH/GTH)";
    static constexpr const char* kNeedsGaussianForm="state a pseudopotential with a closed-Gaussian projector form for this species "
                                                    "(HGH/GTH), or a plane-wave orbital basis";
    std::map<int, std::shared_ptr<const SeparablePotential>> itsByZ;   //!< atomic number -> that species' projector model
};

} //namespace
