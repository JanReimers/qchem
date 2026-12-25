module;
#include <cassert>

module qchem.Structure;
import std.compat;
import qchem.Blaze;   // Save: the element access of the vector and matrix it writes

namespace qchem {

// The finite site set's ion-ion energy: the direct Coulomb pair sum (moved verbatim from Ewald.C's
// NuclearRepulsion, V-STRUCTURE-ISP F3).  A periodic UnitCell overrides with the Ewald sum.
double Structure::IonIonEnergy(const std::function<double(int)>& zionOf) const
{
    double vnn=0.0;
    for (const Site& a1 : Sites())
        for (const Site& a2 : Sites())
        {
            rvec3_t r1=a1.R, r2=a2.R;
            if (r1!=r2) vnn += 0.5*zionOf(a1.Z)*zionOf(a2.Z)/norm(r1-r2);
        }
    return vnn;
}

// Its force: -∂/∂R_a of the pair sum, Σ_{b≠a} q_a q_b (R_a - R_b)/|R_a - R_b|³ (coincident sites skipped, as in the energy).
// Its virial: E = ½ Σ_{a≠b} q_a q_b / r_ab and ∂r/∂ε_ij = d_i d_j / r under R → (1+ε)R, so V_ij = −½ Σ_{a≠b} q_a q_b d_i d_j / r³.
rmat3d_t Structure::IonIonVirial(const std::function<double(int)>& zionOf) const
{
    const auto& S=Sites();
    rmat3d_t V(0,0,0, 0,0,0, 0,0,0);
    for (size_t a=0;a<S.size();a++)
        for (size_t b=0;b<S.size();b++)
        {
            const rvec3_t d=S[a].R-S[b].R;
            if (b==a || d==rvec3_t(0,0,0)) continue;
            const double r=norm(d), s=-0.5*zionOf(S[a].Z)*zionOf(S[b].Z)/(r*r*r);
            const double c[3]={d.x,d.y,d.z};
            for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) V(i,j)+=s*c[i-1]*c[j-1];
        }
    return V;
}

rvec3vec_t Structure::IonIonForces(const std::function<double(int)>& zionOf) const
{
    const auto& S=Sites();
    rvec3vec_t F(S.size(), rvec3_t(0,0,0));
    for (size_t a=0;a<S.size();a++)
        for (size_t b=0;b<S.size();b++)
        {
            const rvec3_t d=S[a].R-S[b].R;
            if (b==a || d==rvec3_t(0,0,0)) continue;
            const double r=norm(d);
            F[a]+=(zionOf(S[a].Z)*zionOf(S[b].Z)/(r*r*r))*d;
        }
    return F;
}

// The site visitor (V1.19): one place reads the atom fields, every seed/decoration consumer asks the
// question.  Index order matters -- consumers build tables parallel to the atom list.
void Structure::ForEachSite(const std::function<void(int, const rvec3_t&, bool)>& f) const
{
    for (const Site& a:Sites()) f(a.Z, a.R, a.spinFlip);
}

void Structure::Save(StateSink& s) const
{
    const size_t n=GetNumAtoms();
    rvec_t Z(n);
    rmat_t R(n,3);
    for (const auto& [a,site] : std::views::enumerate(Sites()))
    {
        Z[a]=site.Z;
        R(a,0)=site.R.x; R(a,1)=site.R.y; R(a,2)=site.R.z;
    }
    s.Write("Z",         Z);
    s.Write("positions", R);
}

std::string Structure::ID() const
{
    std::string id;   // one space BETWEEN sites, none trailing (a trailing byte doubled the space in "<ID> build" and rode every cache key)
    for(const Site& b:Sites()) id+=(id.empty() ? "" : " ")+SiteID(b);
    return id;
}


int Structure::GetNuclearCharge() const
{
    int chg=0;
    for(const Site& b:Sites()) chg+=b.Z;
    return chg;
}
double Structure::GetNetCharge() const
{
    double chg=0;
    for(const Site& b:Sites()) chg+=b.netCharge;
    return chg;
}

double Structure::GetNumElectrons() const
{
    return GetNuclearCharge()-GetNetCharge();
}


size_t Structure::GetAtomIndex(const rvec3_t& r, double tol) const
{
    size_t ret=0;
    for (const Site& a:Sites())
    {
        if (norm(r-a.R)<=tol)
            break;
        ret++;
    }
    assert(ret!=GetNumAtoms());
    return ret;
}

void Structure::MoveSites(const std::vector<rvec3_t>& R)
{
    assert(R.size()==GetNumAtoms() && "MoveSites: one position per site");
    for (size_t a=0; a<R.size(); a++) GetSite(a).R=R[a];
}

void Structure::AddNetCharges(const std::function<double(int)>& extraChargeOf)
{
    for (size_t a=0; a<GetNumAtoms(); a++) GetSite(a).netCharge+=extraChargeOf(GetSite(a).Z);
}

// Moved from the interface (D-BUILD-BLAST, lane B 2026-11-18): an edit here recompiles this TU, not the ~450 importers of qchem.Structure.
SiteRange::iterator& SiteRange::iterator::operator++()                  {++itsI; return *this;}
SiteRange::iterator  SiteRange::iterator::operator++(int)               {iterator t=*this; ++itsI; return t;}
bool                 SiteRange::iterator::operator!=(const iterator& b) const {return itsI!=b.itsI;}
bool                 SiteRange::iterator::operator==(const iterator& b) const {return itsI==b.itsI;}
SiteRange::iterator::iterator(const Structure* s, size_t i) : itsS(s), itsI(i) {}
SiteRange::iterator SiteRange::begin() const {return iterator(itsS,0);}
SiteRange::iterator SiteRange::end  () const {return iterator(itsS,size());}
SiteRange::SiteRange(const Structure& s) : itsS(&s) {}
Structure::~Structure() {}
double Structure::G0Background(const std::function<double(int Z)>&) const {return 0.0;}
std::optional<double> Structure::SumOverReciprocalLattice(const std::function<double(const rvec3_t&)>&) const {return std::nullopt;}
double Structure::SumAroundSite(size_t a, const std::function<double(int Z, double d)>& g) const
{
    if (a>=GetNumAtoms()) throw std::logic_error("Structure::SumAroundSite: no site "+std::to_string(a));
    const rvec3_t& ra=GetSite(a).R;
    double s=0.0;
    for (size_t b=0;b<GetNumAtoms();b++)
        if (b!=a)
        {
            const rvec3_t d=GetSite(b).R-ra;
            s+=g(GetSite(b).Z, std::sqrt(d.x*d.x+d.y*d.y+d.z*d.z));
        }
    return s;
}
SiteRange Structure::Sites() const {return SiteRange(*this);}
const Site& SiteRange::At(const Structure* s, size_t i) {return s->GetSite(i);}
const Site& SiteRange::iterator::operator*() const      {return At(itsS,itsI);}
size_t      SiteRange::size() const                     {return itsS->GetNumAtoms();}
const Site& SiteRange::operator[](size_t i) const       {return At(itsS,i);}

} // namespace qchem