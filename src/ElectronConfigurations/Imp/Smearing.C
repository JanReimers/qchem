// File: ElectronConfigurations/Imp/Smearing.C  The smearing functions' bodies (see the interface for the derivations).
module qchem.Smearing;
import std.compat;

namespace qchem
{

namespace
{
// sqrt(pi) and sqrt(2 pi) correctly rounded from the TRUE values (0x1.c5bf891b4ef6bp+0, 0x1.40d931ff62706p+1).  Not qchem.Constants'
// Pi12: that is std::sqrt(M_PI), the root of the ROUNDED pi, one ulp lower (0x...6ap+0) -- the same name, a different double.
constexpr double kSqrtPi  =1.7724538509055160273;
constexpr double kSqrt2   =std::numbers::sqrt2;   // == 1.4142135623730950488, bit for bit
constexpr double kSqrt2Pi =2.5066282746310005024;
constexpr double kGaussReach=8.0;    // e^{-64} ~ 1.6e-28: every Gaussian-weighted term is below double roundoff of 1
constexpr double kFermiReach=40.0;   // e^{-40} ~ 4e-18 (the old FermiOccupancy guard)

//! Physicists' Hermite polynomial \f$H_n(y)\f$: \f$H_0=1\f$, \f$H_1=2y\f$, \f$H_{n+1}=2yH_n-2nH_{n-1}\f$.
double Hermite(int n, double y)
{
    double h0=1.0, h1=2.0*y;
    if (n==0) return h0;
    for (int k=1;k<n;k++) { const double h2=2.0*y*h1-2.0*k*h0; h0=h1; h1=h2; }
    return h1;
}
//! Methfessel-Paxton's \f$A_n=(-1)^n/(n!\,4^n\sqrt\pi)\f$.
double MP_A(int n)
{
    double a=1.0/kSqrtPi;
    for (int k=1;k<=n;k++) a*=-1.0/(4.0*k);
    return a;
}
double Y(const Smearing& s, double e, double mu)
{
    if (!(s.width>0.0)) throw std::logic_error("Smearing: width "+std::to_string(s.width)+" -- an integer fill is not a smearing");
    if (s.kind==Smearing::Kind::MethfesselPaxton && s.order<0)
        throw std::logic_error("Smearing: Methfessel-Paxton order "+std::to_string(s.order)+" (N >= 0; 0 is Gaussian)");
    return (e-mu)/s.width;
}
} // namespace

double Smearing::Reach() const { return kind==Kind::FermiDirac ? kFermiReach : kGaussReach; }

double Smearing::Occupation(double e, double mu) const
{
    const double y=Y(*this,e,mu);
    if (y> Reach()) return 0.0;
    if (y<-Reach()) return 1.0;
    switch (kind)
    {
        case Kind::FermiDirac: return 1.0/(1.0+std::exp(y));
        case Kind::MethfesselPaxton:
        {
            // f_N = erfc(y)/2 + sum_{n=1}^{N} A_n H_{2n-1}(y) e^{-y^2}   (d/dy [H_m e^{-y^2}] = -H_{m+1} e^{-y^2})
            double f=0.5*std::erfc(y);
            const double g=std::exp(-y*y);
            for (int n=1;n<=order;n++) f+=MP_A(n)*Hermite(2*n-1,y)*g;
            return f;
        }
        case Kind::MarzariVanderbilt:
        {
            const double u=y+1.0/kSqrt2;   // f = erfc(u)/2 + e^{-u^2}/sqrt(2 pi)
            return 0.5*std::erfc(u)+std::exp(-u*u)/kSqrt2Pi;
        }
    }
    throw std::logic_error("Smearing::Occupation: unknown kind");
}

double Smearing::Delta(double e, double mu) const
{
    const double y=Y(*this,e,mu);
    if (std::fabs(y)>Reach()) return 0.0;
    switch (kind)
    {
        case Kind::FermiDirac: { const double f=1.0/(1.0+std::exp(y)); return f*(1.0-f); }
        case Kind::MethfesselPaxton:
        {
            double d=0.0;
            for (int n=0;n<=order;n++) d+=MP_A(n)*Hermite(2*n,y);
            return d*std::exp(-y*y);
        }
        case Kind::MarzariVanderbilt:
        {
            const double u=y+1.0/kSqrt2;   // delta = e^{-u^2} (1 + sqrt2 u) / sqrt(pi)
            return std::exp(-u*u)*(1.0+kSqrt2*u)/kSqrtPi;
        }
    }
    throw std::logic_error("Smearing::Delta: unknown kind");
}

double Smearing::MinusTS(double e, double mu) const
{
    const double y=Y(*this,e,mu);
    if (std::fabs(y)>Reach()) return 0.0;
    switch (kind)
    {
        case Kind::FermiDirac:
        {
            const double f=1.0/(1.0+std::exp(y));
            if (!(f>1e-15 && f<1.0-1e-15)) return 0.0;   // x ln x -> 0 at 0 and 1
            return width*(f*std::log(f)+(1.0-f)*std::log(1.0-f));
        }
        case Kind::MethfesselPaxton: return -0.5*width*MP_A(order)*Hermite(2*order,y)*std::exp(-y*y);
        case Kind::MarzariVanderbilt:
        {
            const double u=y+1.0/kSqrt2;
            return -width*u*std::exp(-u*u)/kSqrt2Pi;
        }
    }
    throw std::logic_error("Smearing::MinusTS: unknown kind");
}

double Smearing::SigmaToZeroWeight() const
{
    switch (kind)
    {
        case Kind::FermiDirac:        return 0.5;
        case Kind::MethfesselPaxton:  return order==0 ? 0.5 : 0.0;
        case Kind::MarzariVanderbilt: return 0.0;
    }
    throw std::logic_error("Smearing::SigmaToZeroWeight: unknown kind");
}

std::string Smearing::Name() const
{
    switch (kind)
    {
        case Kind::FermiDirac:        return "Fermi-Dirac";
        case Kind::MethfesselPaxton:  return order==0 ? "Gaussian" : "Methfessel-Paxton order "+std::to_string(order);
        case Kind::MarzariVanderbilt: return "Marzari-Vanderbilt (cold)";
    }
    throw std::logic_error("Smearing::Name: unknown kind");
}

} // namespace qchem
