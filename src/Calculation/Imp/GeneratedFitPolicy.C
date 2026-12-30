// File: Calculation/Imp/GeneratedFitPolicy.C  Policy GeneratedCoulombFit: the starting table, the choice, the RAM row (the interface says why).
module qchem.GeneratedFitPolicy;
import std.compat;
import qchem.Policy;
import qchem.Reporting;

namespace qchem
{

BasisSet::AtomicCholeskyRecipe GeneratedFitOptions::Recipe() const
{
    if (!AllStated()) throw std::logic_error("GeneratedFitOptions::Recipe: a setting is still empty (policy ResolveGeneratedFit fills them)");
    return {.tau=*tau, .lMax=*lMax, .addedL=*addedL};
}

namespace policy
{
namespace
{
// THE CALIBRATION, loosest target first.  Fixed-density errors against the exact four-centre E_H, per atom (GeneratedFitBasis.md §8, §11, §15):
//   1e-3: met on all fifteen cases (I2 the closest, 5.2e-4 per atom);
//   1e-4: met on fourteen (I2 the closest, 9.0e-5); UF6 misses by a tenth (1.1e-4), its f x f products need l = 4;
//   1e-5: met on all fifteen cases (I2 the closest, 9.2e-6 per atom);
//   1e-6: met on thirteen; P4 (1.8e-6) and I2 (7.9e-6) miss, and neither a smaller tau nor a higher l brings them there.
constexpr std::array<GeneratedFitStart,4> kGeneratedFitStarts{{{{.tau=1e-3, .lMax=3, .addedL=1}, 1e-3},
                                                               {{.tau=1e-5, .lMax=3, .addedL=1}, 1e-4},
                                                               {{.tau=1e-6, .lMax=4, .addedL=1}, 1e-5},
                                                               {{.tau=1e-6, .lMax=6, .addedL=1}, 1e-6}}};
constexpr const char* kGeneratedFitRecord="doc/Records/GeneratedFitBasis.md, sections 8, 11 and 15";
} //anonymous namespace

GeneratedFitStart StartGeneratedFit(double eps)
{
    for (const GeneratedFitStart& s : kGeneratedFitStarts) if (eps>=s.measuredTo) return s;
    return kGeneratedFitStarts.back();
}

GeneratedFitOptions ResolveGeneratedFit(const GeneratedFitOptions& stated, double eps, int integralLMax)
{
    auto refuse=[](const std::string& what, const std::string& why){ Refuse("GeneratedCoulombFit", what, why); };
    if (stated.tau && !(*stated.tau>0.0 && std::isfinite(*stated.tau)))
        refuse(std::format("coulomb.generated.tau {}", *stated.tau), "it is the threshold below which a product is left out of the fit set, so it is "
               "positive -- To fix this, please state e.g. 1e-6, or drop it to have the accuracy choose");
    if (stated.lMax && (*stated.lMax<0 || *stated.lMax>integralLMax))
        refuse(std::format("coulomb.generated.lMax {}", *stated.lMax), std::format("the Coulomb integrals of this engine stop at l={} -- To fix this, "
               "please state 0 to {}, or drop it to have the accuracy choose", integralLMax, integralLMax));
    if (stated.addedL && *stated.addedL<0)
        refuse(std::format("coulomb.generated.addedL {}", *stated.addedL), "it counts the l added above each element's highest -- To fix this, please "
               "state 0 or more, or drop it (1)");
    const bool theAccuracyMustChoose = !stated.tau || !stated.lMax;
    if (theAccuracyMustChoose && !(eps>0.0))
        refuse("accuracy 0 with coulomb.generated.tau or lMax unstated", "there is no accuracy target to choose them from -- To fix this, please state "
               "both, or give an accuracy (eps > 0)");

    const GeneratedFitStart start=StartGeneratedFit(eps);
    GeneratedFitOptions r=stated;
    if (!r.tau)    r.tau   =start.recipe.tau;
    if (!r.lMax)   r.lMax  =std::min(start.recipe.lMax, integralLMax);
    if (!r.addedL) r.addedL=start.recipe.addedL;

    auto word=[](bool isStated){ return isStated ? "stated" : "chosen"; };
    const bool belowWhatWasMeasured = theAccuracyMustChoose && eps<start.measuredTo;
    std::string why = theAccuracyMustChoose
        ? std::format("the starting settings for {:g} Ha per atom; the error measured on the run's own density decides whether they were enough", eps)
        : std::string("tau and lMax as stated");
    if (belowWhatWasMeasured) why+=std::format(".  WARNING: no setting was measured to meet a target below {:g} Ha per atom", start.measuredTo);
    Report("GeneratedCoulombFit",
           std::format("the Coulomb fit set is made from the orbital basis: tau {:g} ({}), lMax {} ({}), addedL {} ({})",
                       *r.tau, word(stated.tau.has_value()), *r.lMax, word(stated.lMax.has_value()), *r.addedL,
                       stated.addedL ? "stated" : "default"),
           belowWhatWasMeasured ? Verdict::Warn : Verdict::Choose, why, std::nullopt,
           {{"tau",*r.tau},{"tauStated",stated.tau.has_value()},{"lMax",*r.lMax},{"lMaxStated",stated.lMax.has_value()},{"addedL",*r.addedL},
            {"addedLStated",stated.addedL.has_value()},{"eps",eps},{"measuredTo",start.measuredTo},{"integralLMax",integralLMax},
            {"record",kGeneratedFitRecord}});
    return r;
}

void GeneratedFitMemory(size_t nFit, size_t nOrbital, const std::vector<size_t>& blockSizes, const ResourceRoom& room)
{
    double perFitFunction=double(nOrbital)*double(nOrbital);   // a stored matrix keeps both triangles
    if (blockSizes.size()>1) for (size_t n : blockSizes) perFitFunction+=double(n)*double(n);   // a symmetry-adapted block keeps its own copy
    const double bytes=double(nFit)*perFitFunction*sizeof(double);
    const double GB=1024.0*1024.0*1024.0;
    const SwapExpectation swap=ExpectSwap(bytes, room);
    const std::string what=std::format("the three-index integrals of {} fit and {} orbital functions take {:.3f} GB; {}", nFit, nOrbital, bytes/GB,
                                       DescribeRoom(room));
    const report::json detail={{"fitFunctions",nFit},{"orbitalFunctions",nOrbital},{"blocks",blockSizes.size()},{"bytes",bytes},
                               {"ceilingBytes",room.Ceiling()},{"expectedSwapBytes",swap.bytes}};
    if (bytes>room.Ceiling())
    {
        Report("GeneratedCoulombFitMemory", "refused: the fit's three-index integrals cannot be held", Verdict::Resource,
               what+" -- over RAM + swap; To fix this, please state a larger coulomb.generated.tau or a smaller lMax, or a smaller orbital basis",
               Cost{.memoryBytes=bytes}, detail);
        throw std::runtime_error("REFUSED ON RESOURCES: "+what);
    }
    Report("GeneratedCoulombFitMemory", "the fit's three-index integrals are held in memory", swap.Swaps() ? Verdict::Warn : Verdict::Choose,
           what+(swap.Swaps() ? "; "+swap.line : std::string()), Cost{.memoryBytes=bytes}, detail);
}

} // namespace policy
} // namespace qchem
