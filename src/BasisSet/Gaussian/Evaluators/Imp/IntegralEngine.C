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
        case IntegralGroup::LatticeOneElectron:       return "lattice one-electron";
        case IntegralGroup::LatticePseudopotential:   return "lattice pseudopotential";
        case IntegralGroup::LatticeOneElectronGradients:     return "lattice one-electron gradient";
        case IntegralGroup::LatticePseudopotentialGradients: return "lattice pseudopotential gradient";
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
    take(pointCoulomb, from.pointCoulomb);       take(latticeOneElectron, from.latticeOneElectron);
    take(latticePseudopotential, from.latticePseudopotential);
    take(latticeOneElectronGradients, from.latticeOneElectronGradients);
    take(latticePseudopotentialGradients, from.latticePseudopotentialGradients);
}
//! \a of(engine) for each group \a h provides.
template <class Of> static auto ForEachGroup(const IntegralHandles& h, Of of)
{
    std::map<IntegralGroup,std::invoke_result_t<Of,const IntegralEngine&>> r;
    auto add=[&]<class Face>(const std::shared_ptr<const Face>& handle) {if (handle) r[Face::Group]=of(*handle);};
    add(h.oneElectron);          add(h.twoCentre);          add(h.threeCentre);          add(h.fourCentre);          add(h.pseudopotential);
    add(h.oneElectronGradients); add(h.twoCentreGradients); add(h.threeCentreGradients); add(h.fourCentreGradients); add(h.pseudopotentialGradients);
    add(h.pointCoulomb);         add(h.latticeOneElectron);   add(h.latticePseudopotential);
    add(h.latticeOneElectronGradients); add(h.latticePseudopotentialGradients);
    return r;
}
std::map<IntegralGroup,std::string> IntegralHandles::Engines()       const {return ForEachGroup(*this, [](const IntegralEngine& e){return e.Name();});}
std::map<IntegralGroup,size_t>      IntegralHandles::MaxPrimitives() const {return ForEachGroup(*this, [](const IntegralEngine& e){return e.MaxPrimitives();});}
PairTable MakePairTable() {return std::make_shared<const PrimitiveStore>();}
} // namespace qchem::BasisSet::Gaussian
