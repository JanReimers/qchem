// File: src/Hamiltonian/Internal/Imp/Libxc_LDA.C  One LDA functional (exchange OR correlation) from libxc.
module;
#include <src/xc.h>
module qchem.Hamiltonian.Internal.Libxc_LDA;
import std.compat;

namespace qchem::Hamiltonian
{

// Two inits of the same id: the scalar face keeps the XC_UNPOLARIZED contract, the two-channel face uses
// XC_POLARIZED (see the header).
Libxc_LDA::Libxc_LDA(int id)
{
    // THROWS, not an assert: the id is user-reachable (XCFunctional::libxcId), and an assert is dead in Release.
    if (xc_func_init(&itsFunc, id, XC_UNPOLARIZED)!=0)
        throw std::invalid_argument("Libxc_LDA: libxc has no functional with id "+std::to_string(id));
    if (xc_func_init(&itsPol, id, XC_POLARIZED)!=0)
    {
        xc_func_end(&itsFunc);
        throw std::invalid_argument("Libxc_LDA: libxc cannot initialise functional id "+std::to_string(id)+" spin-polarized");
    }
    if (itsFunc.info->family!=XC_FAMILY_LDA)
    {
        xc_func_end(&itsFunc); xc_func_end(&itsPol);
        throw std::invalid_argument("Libxc_LDA: libxc functional id "+std::to_string(id)+" is not an LDA (this term evaluates rho alone)");
    }
    itsSeparable = itsFunc.info->kind==XC_EXCHANGE;
}

bool Libxc_LDA::IsExchangeCorrelation() const {return itsFunc.info->kind==XC_EXCHANGE_CORRELATION;}

TermRoles Libxc_LDA::Role() const
{
    switch (itsFunc.info->kind)
    {
        case XC_EXCHANGE            : return TermRole::Exchange;
        case XC_CORRELATION         : return TermRole::Correlation;
        case XC_EXCHANGE_CORRELATION: return {TermRole::Exchange, TermRole::Correlation};
    }
    throw std::logic_error("Libxc_LDA::Role: libxc functional "+std::string(itsFunc.info->name)+" is neither exchange nor correlation");
}

Libxc_LDA::~Libxc_LDA()
{
    xc_func_end(&itsFunc);
    xc_func_end(&itsPol);
}

double Libxc_LDA::GetVxc(double rho) const
{
    double v;
    xc_lda_vxc(&itsFunc, 1, &rho, &v);
    return v;
}

double Libxc_LDA::GetEpsXc(double rho) const
{
    double eps;
    xc_lda_exc(&itsFunc, 1, &rho, &eps);   // energy density per particle; E = integral eps rho
    return eps;
}

// A negative channel (band-limited ringing) is arithmetic, not physics: clamp EACH channel to >= 0, the rule
// libxc applies itself below its density threshold and the one SlaterExchange's spin face follows (a negative
// channel contributes nothing, the other channel is untouched).  The wrapper cannot tell an exchange id from a
// correlation id, so it does not use VWN5's total-preserving zeta clamp, which would move an exchange channel.
void Libxc_LDA::EvalPolarized(double up, double dn, double& eps, double v[2]) const
{
    double r[2]={up>0.0 ? up : 0.0, dn>0.0 ? dn : 0.0};
    if (r[0]+r[1]<=0.0) { eps=0.0; v[0]=v[1]=0.0; return; }
    xc_lda_exc_vxc(&itsPol, 1, r, &eps, v);
}

// Exact zeta=0 stays on the scalar path (byte-identical to the unpolarized-only wrapper); an EXCHANGE id is the
// exact spin-scaling relation (the base class's channel-separable face over the scalar libxc call); otherwise
// XC_POLARIZED.
double Libxc_LDA::GetVxc(double up, double dn, const Spin& s) const
{
    if (up==dn) return GetVxc(up+dn);
    if (itsSeparable) return ExFunctional::GetVxc(up<0.0 ? 0.0 : up, dn<0.0 ? 0.0 : dn, s);
    double eps, v[2]; EvalPolarized(up, dn, eps, v);
    return s==Spin::Down ? v[1] : v[0];
}
double Libxc_LDA::GetEpsXc(double up, double dn, const Spin& s) const
{
    if (up==dn) return GetEpsXc(up+dn);
    if (itsSeparable) return ExFunctional::GetEpsXc(up<0.0 ? 0.0 : up, dn<0.0 ? 0.0 : dn, s);
    double eps, v[2]; EvalPolarized(up, dn, eps, v);
    return eps;                                         // per particle of the TOTAL: the same for both channels
}

// libxc's analytic kernel; see the header for the split (it mirrors GetVxc's: separable exchange, XC_POLARIZED otherwise).
double Libxc_LDA::GetFxc(double up, double dn, const Spin& s, const Spin& t) const
{
    if (!(up+dn>0.0)) return 0.0;                       // GetVxc's guard, no stricter (the base class's rule): libxc thresholds both calls alike
    const double rt = t==Spin::Down ? dn : up;
    if (rt<0.0) return 0.0;                             // GetVxc clamps this channel: v does not move along it
    if (itsSeparable)
    {
        if (s!=t || rt==0.0) return 0.0;                // exchange: no cross-channel term; an empty channel has no v
        const double r2=2.0*rt;
        double f; xc_lda_fxc(&itsFunc, 1, &r2, &f);     // dv_x/drho at the doubled density
        return 2.0*f;                                   // chain rule: v^s = v_x(2 rho_s)
    }
    const double r[2]={up>0.0 ? up : 0.0, dn>0.0 ? dn : 0.0};
    double f[3]; xc_lda_fxc(&itsPol, 1, r, f);           // (uu, ud, dd)
    if (s!=t) return f[1];
    return s==Spin::Down ? f[2] : f[0];
}

std::ostream& Libxc_LDA::Write(std::ostream& os) const
{
    return os << itsFunc.info->name;
}

} //namespace
