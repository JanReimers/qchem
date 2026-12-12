// File: Calculation/Imp/PPBasisCorePolicy.C  Policy PPBasisCoreMismatch: the statistic, and the one place it meets its threshold.
module qchem.PPBasisCorePolicy;
import std.compat;
import qchem.BasisSet.Gaussian.Point.BasisFiles;          // BasisFile: a bare name -> the data directory's path
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;  // Gaussian94Reader: the build's own reader of a .bsd block
import qchem.BasisSet.Gaussian.Point.Reader;              // GaussianRF (what ReadNext hands back), Site
import qchem.BasisSet.Orbital_PP_IBS;                     // SpeciesRadialField_GaussianCharge: r_loc read off the PP's long-range charge
import qchem.Pseudopotential.GTH_Potentials;              // GetGTH
import qchem.PeriodicTable;
import qchem.Policy;
import qchem.Reporting;
import qchem.Types;                                       // rvec_t (GetExponents)

namespace qchem::policy
{

namespace {
//! The steepest primitive exponent of \a Z's block in \a bsdFile; nothing when the file has no block for it.
std::optional<double> SteepestExponent(const std::string& bsdFile, int Z)
{
    try
    {
        BasisSet::Gaussian::Gaussian94Reader reader(BasisSet::Gaussian::BasisFile(bsdFile));
        const Site atom{Z};
        reader.FindAtom(atom);
        double a=0.0;
        while (std::unique_ptr<BasisSet::Gaussian::Evaluators::PG_Cart_MnD::GaussianRF> rf{reader.ReadNext(atom)})
        {
            const rvec_t e=rf->GetExponents();
            for (size_t i=0;i<e.size();++i) a=std::max(a, e[i]);
        }
        return a;
    }
    catch (const std::runtime_error&) { return std::nullopt; }   // no block: coverage is BasisCoverage's refusal
}
} //anon

std::vector<std::pair<std::string,double>> SteepestExponents(const std::string& bsdFile, const std::vector<std::pair<std::string,int>>& species)
{
    std::vector<std::pair<std::string,double>> out;
    for (const auto& [element, q] : species)
        if (const auto a=SteepestExponent(bsdFile, int(thePeriodicTable().GetZ(element)))) out.emplace_back(element, *a);
    return out;
}

std::vector<PPCoreRatio> MeasurePPCoreRatios(const std::string& bsdFile, const std::vector<std::pair<std::string,int>>& species,
                                             const std::string& functional)
{
    std::vector<PPCoreRatio> out;
    for (const auto& [element, q] : species)
    {
        const int Z=int(thePeriodicTable().GetZ(element));
        if (Z<=q) continue;   // no core removed: an all-electron basis is the matched one
        const std::optional<double> a=SteepestExponent(bsdFile, Z);
        if (!a || *a<=0.0) continue;
        const Pseudopotential::GTH_PP pp=Pseudopotential::GetGTH(element, functional, q);
        // r_loc from the long-range Gaussian charge, erf(r/(sqrt2 r_loc))/r: its exponent is 1/(2 r_loc^2) by the GTH form.
        const BasisSet::SpeciesRadialField_GaussianCharge& charge=pp.local;   // the face HGH_LocalPotential implements
        const double alphaCharge=charge.AsGaussianCharge(Z).alpha;
        out.push_back({.element=element, .q=q, .alphaMax=*a, .rLoc=std::sqrt(0.5/alphaCharge)});
    }
    return out;
}

std::vector<PPCoreRatio> ReportPPBasisCoreMismatch(const std::string& bsdFile, const std::string& basisName,
                                                   const std::vector<std::pair<std::string,int>>& species, const std::string& functional,
                                                   const std::string& consequence)
{
    std::vector<PPCoreRatio> over;
    qchem::report::json measured=qchem::report::json::array();
    for (const PPCoreRatio& r : MeasurePPCoreRatios(bsdFile, species, functional))
    {
        const bool isOver=r.Ratio()>kPPCoreExponentRatio;
        measured.push_back({{"element",r.element},{"q",r.q},{"alphaMax",r.alphaMax},{"rLoc",r.rLoc},{"ratio",r.Ratio()},{"over",isOver}});
        if (isOver) over.push_back(r);
    }
    if (over.empty()) return over;
    std::ostringstream names, why;
    for (const PPCoreRatio& r : over)
        names<<(names.tellp()>0 ? ", " : "")<<r.element<<" q"<<r.q;
    why<<"the basis describes the core its pseudopotential removed: per species, its steepest exponent alpha_max x r_loc^2 is";
    for (const PPCoreRatio& r : over)
        why<<" "<<r.element<<" "<<std::setprecision(4)<<r.alphaMax<<" x "<<std::setprecision(3)<<r.rLoc<<"^2 = "<<std::setprecision(3)<<r.Ratio()<<";";
    why<<" a basis matched to the PP reads at most 10 and an all-electron one at least 285, judged against "<<kPPCoreExponentRatio
       <<" (kPPCoreExponentRatio).  The run goes on (a model choice): the core Contractions sit high and empty; "<<consequence
       <<".  A valence basis for this PP set (sipp*, valence_lowq*, *_molopt_*) is the matched choice";
    Report("PPBasisCoreMismatch", "a basis ("+basisName+") with core Contractions for "+names.str()+" under a pseudopotential that removed them",
           Verdict::Warn, why.str(), std::nullopt,
           {{"basisFile",bsdFile},{"functional",functional},{"threshold",kPPCoreExponentRatio},{"species",measured}});
    return over;
}

} // namespace qchem::policy
