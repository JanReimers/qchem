// File: Hamiltonian/Imp/Energy.C  The energy breakdown's sums, merges and display.
module qchem.Energy;
import std.compat;

namespace qchem
{

using std::cout;
using std::endl;

void EnergyBreakdown::Add(const std::string& name, double E, EnergyRole role, std::optional<double> TrDV)
{
    if (name=="Exc") throw std::logic_error("EnergyBreakdown::Add: an XC energy goes through AddXC, with its pin-28 certificate (doc/Pins.md pin 28)");
    AddTerm(name, E, role, TrDV);
}

void EnergyBreakdown::AddXC(double E, std::optional<double> TrDV, const std::string& rhoLabel, bool rhoIsRhoD)
{
    AddTerm("Exc", E, EnergyRole::Potential, TrDV);
    charge.xcRhoCertified = (charge.xcBuilt ? charge.xcRhoCertified : true) && rhoIsRhoD;   // every XC term must certify
    charge.xcBuilt=true;
    if (charge.xcRho.empty()) charge.xcRho=rhoLabel;
}

void EnergyBreakdown::AddEntropy(double minusTS, double w, const std::string& formula)
{
    if (itsSigmaToZeroWeight && *itsSigmaToZeroWeight!=w)
        throw std::logic_error("EnergyBreakdown::AddEntropy: a second sigma->0 weight "+std::to_string(w)+" beside "+
                               std::to_string(*itsSigmaToZeroWeight)+" -- one run has one occupation rule");
    AddTerm("MinusTS", minusTS, EnergyRole::Entropy, 0.0);   // Tr(D V) = 0: the entropy is in no eigenvalue
    itsSigmaToZeroWeight=w;
    itsSigmaToZeroFormula=formula;
}

// THE ONE PLACE the rule's weight meets the energy: E(sigma->0) = A - w (-TS).  The weight (and its derivation) is the
// occupation rule's; this line only combines (CLAUDE.md: a rigorous formula and a flavour's choice kept apart).
std::optional<double> EnergyBreakdown::GetSigmaToZeroEnergy() const
{
    if (!itsSigmaToZeroWeight) return std::nullopt;
    return GetTotalEnergy()-*itsSigmaToZeroWeight*(*this)["MinusTS"];
}

void EnergyBreakdown::AddTerm(const std::string& name, double E, EnergyRole role, std::optional<double> TrDV)
{
    for (auto& [n,t] : itsTerms)
        if (n==name)
        {
            if (t.role!=role) throw std::logic_error("EnergyBreakdown::Add: '"+name+"' re-added with a different role");
            t.E+=E;
            if (t.TrDV && TrDV) *t.TrDV+=*TrDV;   // both halves know their expectation -> the merged one does
            else                t.TrDV.reset();   // either half does not -> the merged entry cannot claim to
            return;
        }
    itsTerms.emplace_back(name, EnergyTerm{E, TrDV, role});
}

void EnergyBreakdown::AddDiagnostic(const std::string& name, double v)
{
    for (auto& [n,d] : itsDiagnostics) if (n==name) { d+=v; return; }
    itsDiagnostics.emplace_back(name, v);
}

double EnergyBreakdown::operator[](std::string_view name) const
{
    for (const auto& [n,t] : itsTerms) if (n==name) return t.E;
    return 0.0;
}
double EnergyBreakdown::Diagnostic(std::string_view name) const
{
    for (const auto& [n,d] : itsDiagnostics) if (n==name) return d;
    return 0.0;
}
bool EnergyBreakdown::Has(std::string_view name) const
{
    for (const auto& [n,t] : itsTerms) if (n==name) return true;
    return false;
}

double EnergyBreakdown::RoleSum(EnergyRole a) const
{
    double s=0.0;
    for (const auto& [n,t] : itsTerms) if (t.role==a) s+=t.E;
    return s;
}
double EnergyBreakdown::RoleSum(EnergyRole a, EnergyRole b) const { return RoleSum(a)+RoleSum(b); }

double EnergyBreakdown::GetTotalEnergy() const
{
    double s=0.0;
    for (const auto& [n,t] : itsTerms) s+=t.E;
    return s;
}
double EnergyBreakdown::GetPotentialEnergy () const { return RoleSum(EnergyRole::Potential, EnergyRole::Constant); }
double EnergyBreakdown::GetElectronicEnergy() const { return RoleSum(EnergyRole::Kinetic,   EnergyRole::Potential); }
double EnergyBreakdown::GetKineticEnergy   () const { return RoleSum(EnergyRole::Kinetic); }
double EnergyBreakdown::GetConstantEnergy  () const { return RoleSum(EnergyRole::Constant); }

double EnergyBreakdown::GetBandEnergy(double sumFEps) const
{
    double corr=0.0;
    for (const auto& [n,t] : itsTerms)
    {
        if (!t.TrDV) throw std::logic_error("EnergyBreakdown::GetBandEnergy: contribution '"+n+
                                            "' has no Tr(D V) -- the band-energy form is not available for it");
        corr+=t.E-*t.TrDV;
    }
    return sumFEps+corr;
}

void EnergyBreakdown::AddErrorEstimate(ErrorSource s, double Ha)
{
    const double e=std::fabs(Ha);
    const auto [it,isNew]=itsErrorEstimates.try_emplace(s,e);
    if (!isNew && !std::isnan(it->second) && !(e<=it->second)) it->second=e;   // the worst; a NaN is kept, never dropped (D-NAN-SWALLOW)
}

std::optional<double> EnergyBreakdown::ErrorEstimate(ErrorSource s) const
{
    const auto it=itsErrorEstimates.find(s);
    return it==itsErrorEstimates.end() ? std::nullopt : std::optional<double>(it->second);
}

EnergyBreakdown& EnergyBreakdown::operator+=(const EnergyBreakdown& e1)
{
    for (const auto& [n,t] : e1.itsTerms)       AddTerm(n, t.E, t.role, t.TrDV);   // e1's XC entry came through its AddXC
    for (const auto& [n,d] : e1.itsDiagnostics) AddDiagnostic(n, d);
    if (e1.itsSigmaToZeroWeight)   // the rule's weight: one run has one, so two sides that both carry it must agree
    {
        if (itsSigmaToZeroWeight && *itsSigmaToZeroWeight!=*e1.itsSigmaToZeroWeight)
            throw std::logic_error("EnergyBreakdown::operator+=: two different sigma->0 weights -- one run has one occupation rule");
        itsSigmaToZeroWeight=e1.itsSigmaToZeroWeight;
        itsSigmaToZeroFormula=e1.itsSigmaToZeroFormula;
    }
    for (const auto& [s,Ha] : e1.itsErrorEstimates) AddErrorEstimate(s, Ha);
    charge.lost+=e1.charge.lost;
    // The moments are ONE term's observable, not a sum: take them from whichever side has them (a run has
    // exactly one atom-partitioned XC term).
    if (charge.siteMoments.size()==0) charge.siteMoments=e1.charge.siteMoments;
    if (e1.charge.xcBuilt)   // the certificate MERGES fail-closed: certified only if every XC term on both sides certified
    {
        charge.xcRhoCertified = (charge.xcBuilt ? charge.xcRhoCertified : true) && e1.charge.xcRhoCertified;
        charge.xcBuilt=true;
        if (charge.xcRho.empty()) charge.xcRho=e1.charge.xcRho;
    }
    if (!charge.xcGroupResidual) charge.xcGroupResidual=e1.charge.xcGroupResidual;                         // ...and its R2.1 residual
    if (!charge.xcAdjointResidual) charge.xcAdjointResidual=e1.charge.xcAdjointResidual;                   // ...and the GGA adjoint's
    return *this;
}

void EnergyBreakdown::Display() const
{
    cout << endl;
    cout << "Total energy breakdown :" << endl;
    cout << "------------------------" << endl;
    for (const auto& [n,t] : itsTerms)       cout << std::left << std::setw(10) << n << ":" << t.E << endl;
    for (const auto& [n,d] : itsDiagnostics) cout << "  " << std::left << std::setw(8) << n << ":" << d << " (diagnostic)" << endl;
    cout << "------------------------" << endl << endl;
}

} //namespace
