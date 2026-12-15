// File: BasisSet/Radial/Evaluators/Gaussian/Evaluator.C
module;
#include <cassert>
#include "forward.H"
export module qchem.BasisSet.Radial.Evaluators.Gaussian.IBS;
import std.compat;
import qchem.BasisSet.Radial.Evaluators.Internal.ExponentialEvaluator;
import qchem.BasisSet.Radial.Evaluators.Internal.NR_Angular;
import qchem.BasisSet.Radial.Evaluators.Internal.RKBL_Angular;
import qchem.BasisSet.Radial.Evaluators.Gaussian.Internal.GaussianIntegrals;
import qchem.BasisSet.Radial.Evaluators.Gaussian.Internal.Rk;
import qchem.BasisSet.Radial.Evaluators.Internal.Grouper;
import qchem.BasisSet.Radial.Evaluators;
import qchem.BasisSet.Internal.Cache4;
import qchem.Symmetry.Atom.Spherical;
import qchem.IntPow;
import qchem.Blaze;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where


export namespace qchem::BasisSet::Radial::Evaluators::Gaussian
{

// Gaussian::Radial holds all Gaussian-specific 1e integrals and Rk machinery,
// shared between NR (Evaluator) and RKB large component (RKBL_Evaluator).
class Radial : public ExponentialEvaluator
{
public:
    Radial(const rvec_t& _es, const sym_t& ir, size_t ltrim=0)
        : ExponentialEvaluator(_es,ir,ltrim) 
        , l(Symmetry::Atom::Getl(ir))
        {ns=norms();}
    Radial(size_t N, double emin, double emax, const sym_t& ir, size_t ltrim=0)
        : ExponentialEvaluator(exponents(N,emin,emax,ir),ir,ltrim) 
        , l(Symmetry::Atom::Getl(ir))
        {ns=norms();}

    virtual std::ostream& Write   (std::ostream&) const;

    double Overlap(size_t i,size_t j) const
    {
        return ::qchem::Gaussian::Integral(es[i]+es[j],2*l)*ns[i]*ns[j]; //Already has 4*Pi and r^2 from dr.
    } 
    // Radial part of the kinetic building block \f$\langle i|-\nabla^2|j\rangle\f$ for spherical
    // Gaussians \f$r^{l}e^{-e r^2}Y_{lm}\f$ -- the gradient-dot-gradient form, positive-definite.
    // In spherical coordinates \f$-\nabla^2 = -\frac{1}{r^2}\frac{d}{dr}\!\big(r^2\frac{d}{dr}\big)
    // + \frac{l(l+1)}{r^2}\f$; this returns the radial-derivative piece -- the centrifugal term
    // \f$l(l+1)\langle i|r^{-2}|j\rangle\f$ is added in MakeKinetic.  With \f$t=e_i+e_j\f$ and
    // \f$I(t,p)\equiv\f$ ::qchem::Gaussian::Integral (the radial moment \f$\int_0^\infty r^p e^{-t r^2}\f$
    // with the \f$4\pi r^2 dr\f$ measure folded in):
    // \f[ \texttt{Grad2}_{ij} = (l\!+\!1)^2 I(t,2l\!-\!2) - 2(l\!+\!1)\,t\,I(t,2l)
    //                          + 4 e_i e_j\,I(t,2l\!+\!2) . \f]
    // Like every "Grad2" this is \f$-\nabla^2\f$ (not \f$+\nabla^2\f$); \f$T=\tfrac12\,\texttt{Grad2}\f$.
    double Grad2(size_t i,size_t j) const
    {
        double t=es[i]+es[j];
        size_t l1=l+1;
        return  (l1*l1         * ::qchem::Gaussian::Integral(t,2*l-2)
                -2*l1 * t      * ::qchem::Gaussian::Integral(t,2*l  )
                +4*es[i]*es[j] * ::qchem::Gaussian::Integral(t,2*l+2))*ns[i]*ns[j] ;
    }
    double Inv_r1(size_t i,size_t j) const
    {
        return ::qchem::Gaussian::Integral(es[i]+es[j],2*l-1)*ns[i]*ns[j]; //Already has 4*Pi
    }
    double Inv_r2(size_t i,size_t j) const
    {
        return ::qchem::Gaussian::Integral(es[i]+es[j],2*l-2)*ns[i]*ns[j]; //Already has 4*Pi
    }
    double Overlap(size_t i,size_t j, const Radial& c, size_t ic) const
    {
        return ::qchem::Gaussian::Integral(es[i]+es[j]+c.es[ic],2*l+c.l)*ns[i]*ns[j]*c.ns[ic]; //Already has 4*Pi and r^2 from dr.
    }
    double Repulsion(size_t i,size_t j, const Radial& c, size_t ic) const
    {
        ::qchem::Gaussian::RkEngine cd(es[i]+es[j],c.es[ic],max(l,c.l));
        return cd.DirectR0  (l,c.l)*FourPi2*ns[i]*ns[j]*c.ns[ic];
    }
    double Repulsion(size_t i,size_t j) const
    {
        ::qchem::Gaussian::RkEngine cd(es[i],es[j],l);
        return cd.DirectR0  (l,l)*FourPi2*ns[i]*ns[j];
    }
    double Repulsion(size_t i,size_t j, const Radial& b) const
    {
        ::qchem::Gaussian::RkEngine cd(es[i],b.es[j],max(l,b.l));
        return cd.DirectR0  (l,b.l)*FourPi2*ns[i]*b.ns[j];
    }

    double Charge(size_t i) const
    {
        return ::qchem::Gaussian::Integral(es[i],l)*ns[i];
    }
    double Norm(size_t i) const
    {
        return 1.0/sqrt(::qchem::Gaussian::Integral(2*es[i],2*l));
    }
    virtual  rvec_t Norm     () const {return ns;}

    virtual rvec_t     operator() (const rvec3_t&) const;
    virtual rvec3vec_t Gradient   (const rvec3_t&) const;

    virtual std::string Name() const;
    virtual std::string RadialType() const;
    virtual Cache4*    MakeCache4() const;
    using rvec11_t=rvec11_t;
    static double direct(const Cacheable4* c, size_t la, size_t lc,const rvec11_t& Ak)
    {
        // Survey fix 2026-09-08: was an unchecked dynamic_cast dereferenced on the next line --
        // a segfault, not a diagnosis, if a Cache4 from another radial family ever arrived.
        const ::qchem::Gaussian::RkEngine& cd = qchem::RequireEngine<::qchem::Gaussian::RkEngine>(c, "Gaussian::Evaluator::direct");
        return cd.DirectRk  (la,lc,Ak); // contract over k Rk*Ak
    }
    static double exchange(const Cacheable4* c, size_t la, size_t lc,const rvec11_t& Ak)
    {
        // Survey fix 2026-09-08: was an unchecked dynamic_cast dereferenced on the next line --
        // a segfault, not a diagnosis, if a Cache4 from another radial family ever arrived.
        const ::qchem::Gaussian::RkEngine& cd = qchem::RequireEngine<::qchem::Gaussian::RkEngine>(c, "Gaussian::Evaluator::exchange");
        return cd.ExchangeRk(la,lc,Ak); // contract over k Rk*Ak, exchange version is more complicated
    }

    int l;
protected:
    rvec_t norms() const; //assumes es,l are already initialized
    template <class v> static v gaussian(double r,size_t l,const v& e, const v& n)
    {
        return n*uintpow(r,l)*blazem::exp(-e*r*r);
    }
    template <class v> static v grad_gaussian(double r,size_t l,const v& e, const v& n)
    {
        double lr= r==0 ? 0 : l/r;
        return (lr-2*r*e)*gaussian(r,l,e,n);
    }

private:
    static rvec_t exponents(size_t N, double emin, double emax, const sym_t& ir);
};

// NR HF evaluator: Gaussian radial + NR angular.
class NR_Evaluator : public Radial, public NR_Angular
{
public:
    NR_Evaluator(const rvec_t& es, const sym_t& ir, size_t ltrim=0)
        : Radial(es,ir,ltrim)
        , NR_Angular(ir) {}
    NR_Evaluator(size_t N, double emin, double emax, const sym_t& ir)
        : Radial(N,emin,emax,ir)
        , NR_Angular(ir) {}

    NR_Evaluator Rescale(double scale_factor, sym_t s) const { return NR_Evaluator(scale_factor*es,s); }
    virtual int Getl() const override {return NR_Angular::Getl();}

};

static_assert(isOpr_Evaluator<NR_Evaluator>);
static_assert( is1E_Evaluator<NR_Evaluator>);
static_assert(isFit_Evaluator<NR_Evaluator>);
static_assert(isDFT_Evaluator<NR_Evaluator>);
static_assert( isHF_Evaluator<NR_Evaluator>);



class RKBL_Evaluator : public RKB_Angular, public Radial
{
public:
    RKBL_Evaluator(size_t N, double emin, double emax, const sym_t& ir)
        : RKB_Angular(ir)
        , Radial(N,emin,emax,ir)
        {}
    RKBL_Evaluator(const rvec_t& es, const sym_t& ir, size_t ltrim=0)
        : RKB_Angular(ir)
        , Radial(es,ir,ltrim)
        {}

    virtual int Getl() const override {return RKB_Angular::Getl();}
};

static_assert(isOpr_Evaluator<RKBL_Evaluator>);
static_assert( is1E_Evaluator<RKBL_Evaluator>);
static_assert( isHF_Evaluator<RKBL_Evaluator>);

// RKB small-component evaluator: shares Gaussian radial with NR Evaluator.
class RKBS_Evaluator :  public RKBL_Evaluator
{
public:
    RKBS_Evaluator(size_t N, double emin, double emax, const sym_t& ir)
        : RKBL_Evaluator(N,emin,emax,ir)
        {ns=norms();}
    RKBS_Evaluator(const rvec_t& es, const sym_t& ir, size_t ltrim=0)
        : RKBL_Evaluator(es,ir,ltrim)
        {ns=norms();}
    virtual rvec_t norms() const;

    virtual int Getl() const override {return RKB_Angular::Getl();}

    double Inv_r1(size_t i,size_t j) const
    {
        // Small-component nuclear attraction <Q|1/r|Q> with Q=((l+1+κ)/r - 2er)r^l e^-er^2.
        // The κ-dependent terms (spin-orbit) vanish for j=l+1/2 (κ<0, l+1+κ=0) and are
        // present for j=l-1/2 (κ>0, l+1+κ=2l+1), splitting e.g. 2p1/2 from 2p3/2.
        double ab=es[i]+es[j];
        double t=4*es[i]*es[j]*::qchem::Gaussian::Integral(ab,2*l+1);
        if (Getκ()>0)
        {
            double kt=l+1+Getκ();
            t += kt*kt*::qchem::Gaussian::Integral(ab,2*l-3) - 2*kt*ab*::qchem::Gaussian::Integral(ab,2*l-1);
        }
        return t*ns[i]*ns[j];
    }

    virtual rvec_t     operator() (const rvec3_t&) const override;
    virtual rvec3vec_t Gradient   (const rvec3_t&) const override;

    virtual std::string Name() const override;

private:
    rvec_t eval(const rvec3_t&) const;
};

static_assert(isOpr_Evaluator<RKBS_Evaluator>);
static_assert( is1E_Evaluator<RKBS_Evaluator>); 

class Gaussian_Cache4 : public  Cache4
{
public:
    // using Evaluator_t = Evaluator;
    virtual void Register(Cache4_Client * eval)
    {
        assert(eval);
        auto hfeval=&RequireFace<HF_Evaluator>(eval, "Gaussian Cache4 Register", "an evaluator of the cache's family");
        hfeval->Register(&grouper); //Look for new exponents and get indies for exponents in geval.
        //
        //  At this point we need sweep through all Cacheable4* (Rks) in Cache4::cache_t
        //  and check if geval is supported (geval.l <= Rk.LMax).
        //  All unsupport Rks will be removed.  These will then automatically be recreated next time
        //  loop_4 is called.
        //
        ::qchem::Cache4::Register(eval);
    }
    virtual Rk*  Create (size_t ia,size_t ic,size_t ib,size_t id) const
    {
        return new ::qchem::Gaussian::RkEngine(
            grouper.unique_esv[ia]+grouper.unique_esv[ib],
            grouper.unique_esv[ic]+grouper.unique_esv[id],
            grouper.LMax(ia,ib,ic,id));
    }
private:
    friend ::Cache4Tests;
    ExponentGrouper grouper;
};



} //namespace