// File: BasisSet/Gaussian/PG_Cart/Imp/BasisSet.C  Polarized Gaussian (Cartesian) basis set.
module;

// namespace qchem::BasisSet::Gaussian::PG_Cart{class Reader;} /* g++-15.2 BUG? not handling forward class decs as well as clang++ 20,21*/

module qchem.BasisSet.Gaussian.PG_Cart;
import std.compat;
import qchem.BasisSet.Gaussian.Point.Reader;
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;   // a fit file's reader
import qchem.BasisSet.Gaussian.Point.BasisFiles;           // where the fit files are
import qchem.BasisSet.Gaussian.AtomicCholeskyFit;   // the generated Coulomb fit set
import qchem.PeriodicTable;   // element symbols, for the report and a failure
import qchem.Reporting;
import qchem.Structure;

namespace qchem::BasisSet::Gaussian::PG_Cart
{


BasisSet::BasisSet(const IntegralHandles& integrals) : itsIntegrals(integrals) {}
BasisSet::BasisSet(const IntegralHandles& integrals, Reader* reader, const Structure* cl) : BasisSet(integrals)
{
    auto* block=new ::qchem::BasisSet::Gaussian::PG_Cart::Orbital_IBS(BlockCache(),itsIntegrals,reader,cl);
    Insert(block);
    itsReadBlock=block;
}

void BasisSet::BindTolerances(const GPWTolerances& t)
{
    for (auto& c : itsBasisSets)
        std::visit([&](auto& b){ if (auto* tb=dynamic_cast<Gaussian::ToleranceBinding*>(b.get())) tb->BindTolerances(t); }, c);
}

void BasisSet::BindImageScreen(const CellGeometry& cell, double tau)
{
    for (auto& c : itsBasisSets)
        std::visit([&](auto& b){ if (auto* tb=dynamic_cast<Gaussian::ToleranceBinding*>(b.get())) tb->BindImageScreen(cell, tau); }, c);
}

void BasisSet::Insert(obs_t* bs)
{
    ::qchem::BasisSet::BasisSetImp<double>::Insert(bs);
    // auto oibs=dynamic_cast<const Orbital_HF_IBS<double>*>(bs);
    // assert(oibs);
    // Append(oibs);
}

namespace
{
// "5s 4p 3d" and the function count of one atom's set.
std::pair<std::string,size_t> CountPerL(const std::vector<ElementLMultiplet>& set)
{
    std::map<int,size_t> n;
    for (const ElementLMultiplet& s : set) ++n[s.l];
    std::string text;
    size_t functions=0;
    for (const auto& [l,count] : n)
    {
        text+=(text.empty() ? "" : " ")+std::to_string(count)+std::string(1,"spdfghiklmnoqrtu"[size_t(l)]);
        functions+=count*size_t((l+1)*(l+2)/2);
    }
    return {text,functions};
}
} //anonymous namespace

std::unique_ptr<EFit_IBS> MakeGeneratedCoulombFit(const IntegralHandles& integrals, const Structure& cl, const FunctionList& orbitals, const AtomicCholeskyRecipe& recipe)
{
    const AtomicCholeskyFits fits(integrals.twoCentre, integrals.MaxCoulombFitL());   // every atom of an element shares one set
    std::vector<ContractedLMultiplet> placed;
    std::map<int,size_t> atoms;
    for (const Site& site : cl.Sites()) ++atoms[site.Z];
    std::set<int> reported;
    for (const Site& site : cl.Sites())
    {
        const std::string symbol=thePeriodicTable().GetSymbol(site.Z);
        const auto made=fits.Get(ElementLMultipletsAt(orbitals, site.R), recipe);
        if (!made) throw FitNotGenerated("no Coulomb fit set could be generated for "+symbol+": "+made.Error());
        // In order of l: the three-centre kernel shares its primitive work between consecutive functions of one l on one exponent list.
        std::vector<ElementLMultiplet> byL=*made.Value();
        std::ranges::stable_sort(byL, {}, &ElementLMultiplet::l);
        for (const ElementLMultiplet& s : byL)
            placed.push_back({site.R, s.l, s.exponents, GaussianRF(s.coefficients, s.exponents, rvec3_t(0,0,0), s.l).GetCoeffs()});
        if (!reported.insert(site.Z).second) continue;
        const auto [contractions, functions]=CountPerL(*made.Value());
        qchem::report::Row row("elements");
        qchem::report::Set("element",      symbol);
        qchem::report::Set("Z",            site.Z);
        qchem::report::Set("atoms",        atoms[site.Z]);
        qchem::report::Set("contractions", contractions);
        qchem::report::Set("nFunctions",   functions);
    }
    return std::make_unique<EFit_IBS>(std::make_shared<BasisCache>(), integrals.ForFit(), placed, "generated");   // a fit basis gets its OWN cache from its factory (S3a)
}

std::string RequireOneFitSource(const FitRecipe_CD& recipe, std::string_view who)
{
    if (recipe.generated.has_value()==!recipe.fitFile.empty())
        throw std::invalid_argument(std::string(who)+": the recipe names "+(recipe.generated ? "a fit file ("+recipe.fitFile+") and a generated set" : "no Coulomb fit set")
                                    +".  To fix: state exactly one of FitRecipe_CD::fitFile (a file's stem, \"A2_coul\") and FitRecipe_CD::generated");
    return recipe.fitFile;
}
std::string RequireOneFitSource(const FitRecipe_Vxc& recipe, std::string_view who)
{
    if (!recipe.quad)
        throw std::invalid_argument(std::string(who)+": an Auxiliary Vxc fit projects on the run's quadrature, and none was handed in.  To fix: state FitRecipe_Vxc::quad, the run's quadrature from the point's mesh maker");
    if (recipe.fitFile.empty())
        throw std::invalid_argument(std::string(who)+": the recipe names no Vxc fit set.  To fix: state FitRecipe_Vxc::fitFile (a file's stem, \"A1_exch\")");
    return recipe.fitFile;
}

rFIT_CD_ABS* BasisSet::CreateCDFitBasisSet(const Structure* cl, const FitRecipe_CD& recipe) const
{
    const std::string file=RequireOneFitSource(recipe, "PG_Cart::BasisSet::CreateCDFitBasisSet");
    if (recipe.generated)
    {
        if (!itsReadBlock) throw FitNotGenerated("no Coulomb fit set could be generated: this basis was not read from a basis file");
        return MakeGeneratedCoulombFit(itsIntegrals, *cl, itsReadBlock->Functions(), *recipe.generated).release();
    }
    Gaussian94Reader reader(BasisFile(file+".bsd"));
    return new EFit_IBS(std::make_shared<BasisCache>(),itsIntegrals.ForFit(),&reader,cl,file);   // a fit basis gets its OWN cache from its factory (S3a)
}
rFIT_SF_ABS* BasisSet::MakeLineageVxcFit(const Structure* cl, const FitRecipe_Vxc& recipe) const
{
    const std::string file=RequireOneFitSource(recipe, "PG_Cart::BasisSet::CreateVxcFitBasisSet");
    Gaussian94Reader reader(BasisFile(file+".bsd"));
    return new EFit_IBS(std::make_shared<BasisCache>(),itsIntegrals.ForFit(),&reader,cl,recipe.quad->GetMesh(),file);
}

} //namespace
