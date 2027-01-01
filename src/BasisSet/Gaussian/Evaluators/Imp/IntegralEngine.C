// File: BasisSet/Gaussian/Evaluators/Imp/IntegralEngine.C
module qchem.BasisSet.Gaussian.IntegralEngine;
import std.compat;
import qchem.BasisSet.Internal.PrimitiveStore;

namespace qchem::BasisSet::Gaussian
{
std::string GroupName(IntegralGroup group)
{
    switch (group)
    {
        case IntegralGroup::OneElectron:              return "one-electron";
        case IntegralGroup::TwoCentre:                return "two-centre Coulomb";
        case IntegralGroup::ThreeCentre:              return "three-centre";
        case IntegralGroup::FourCentre:               return "four-centre";
        case IntegralGroup::Pseudopotential:          return "pseudopotential";
        case IntegralGroup::PointCoulomb:             return "point-charge Coulomb";
        case IntegralGroup::OneElectronGradients:     return "one-electron gradient";
        case IntegralGroup::TwoCentreGradients:       return "two-centre Coulomb gradient";
        case IntegralGroup::ThreeCentreGradients:     return "three-centre gradient";
        case IntegralGroup::FourCentreGradients:      return "four-centre gradient";
        case IntegralGroup::PseudopotentialGradients: return "pseudopotential gradient";
    }
    throw std::invalid_argument("GroupName: an unknown IntegralGroup");
}
void ThrowNotProvided(IntegralGroup group, std::string_view who)
{
    throw std::logic_error(std::string(who)+": this basis set was given no "+GroupName(group)+" integrals");
}
int IntegralHandles::MaxCoulombFitL() const
{
    return std::min(Provided(twoCentre, "the highest l of a Coulomb fit").MaxL(), Provided(threeCentre, "the highest l of a Coulomb fit").MaxL());
}
void IntegralHandles::Take(IntegralGroup group, const IntegralHandles& from)
{
    auto take=[group]<class Face>(std::shared_ptr<const Face>& handle, const std::shared_ptr<const Face>& other) {if (Face::Group==group) handle=other;};
    take(oneElectron, from.oneElectron);         take(oneElectronGradients, from.oneElectronGradients);
    take(twoCentre, from.twoCentre);             take(twoCentreGradients, from.twoCentreGradients);
    take(threeCentre, from.threeCentre);         take(threeCentreGradients, from.threeCentreGradients);
    take(fourCentre, from.fourCentre);           take(fourCentreGradients, from.fourCentreGradients);
    take(pseudopotential, from.pseudopotential); take(pseudopotentialGradients, from.pseudopotentialGradients);
    take(pointCoulomb, from.pointCoulomb);
}
std::map<IntegralGroup,std::string> IntegralHandles::Engines() const
{
    std::map<IntegralGroup,std::string> r;
    auto add=[&r]<class Face>(const std::shared_ptr<const Face>& handle) {if (handle) r[Face::Group]=handle->Name();};
    add(oneElectron);          add(twoCentre);          add(threeCentre);          add(fourCentre);          add(pseudopotential);
    add(oneElectronGradients); add(twoCentreGradients); add(threeCentreGradients); add(fourCentreGradients); add(pseudopotentialGradients);
    add(pointCoulomb);
    return r;
}
PairTable MakePairTable() {return std::make_shared<const PrimitiveStore>();}
} // namespace qchem::BasisSet::Gaussian
