// File: BasisSet/Gaussian/PG_Cart/Imp/BasisSet.C  Polarized Gaussian (Cartesian) basis set.
module;

// namespace qchem::BasisSet::Gaussian::PG_Cart{class Reader;} /* g++-15.2 BUG? not handling forward class decs as well as clang++ 20,21*/

module qchem.BasisSet.Gaussian.PG_Cart;
import std.compat;
import qchem.BasisSet.Gaussian.Point.Reader;
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;   // the auto fit-basis reader
import qchem.BasisSet.Gaussian.Point.BasisFiles;           // the auto fit-basis files (path owned by BasisFiles)
import qchem.BasisSet.Gaussian.PG_Cart.AtomicCholeskyFit;   // the generated Coulomb fit set
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;
import qchem.FaceMissing;   // RequireFace
import qchem.PeriodicTable;   // element symbols, for the report and a failure
import qchem.Reporting;
import qchem.Structure;

namespace qchem::BasisSet::Gaussian::PG_Cart
{


BasisSet::BasisSet(const EngineHandle& engine) : itsEngine(RequireEngine(engine, "PG_Cart::BasisSet")) {}
BasisSet::BasisSet(const EngineHandle& engine, Reader* reader, const Structure* cl) : BasisSet(engine)
{
    auto* block=new ::qchem::BasisSet::Gaussian::PG_Cart::Orbital_IBS(BlockCache(),itsEngine,reader,cl);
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
// The LMultiplets of \a orbitals centred at \a R, in a basis file's convention: each l divides the radial's raw coefficients by its own
// primitives' norms (a block of several l on one radial, SP, comes as one entry per l).
std::vector<ElementLMultiplet> OrbitalLMultipletsAt(const std::vector<OrbitalRadial>& orbitals, const rvec3_t& R)
{
    std::vector<ElementLMultiplet> out;
    for (const auto& [r, l] : orbitals)
    {
        const rvec3_t C=r->GetCenter();
        if (C.x!=R.x || C.y!=R.y || C.z!=R.z) continue;
        ElementLMultiplet s{l, r->GetExponents(), r->GetCoeffs()};
        for (size_t i=0;i<s.exponents.size();i++)
            s.coefficients[i]/=GaussianRF(s.exponents[i], rvec3_t(0,0,0), l).GetNormalization(Polarization(l,0,0));
        out.push_back(std::move(s));
    }
    return out;
}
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

std::unique_ptr<EFit_IBS> MakeGeneratedCoulombFit(const EngineHandle& engine, const Structure& cl, const std::vector<OrbitalRadial>& orbitals, const AtomicCholeskyRecipe& recipe)
{
    const int maxL=RequireFace<CoulombFitIntegrals>(engine.get(), "MakeGeneratedCoulombFit", "the integral engine").MaxCoulombL();
    const AtomicCholeskyFits fits;   // every atom of an element shares one set
    std::vector<ContractedLMultiplet> placed;
    std::map<int,size_t> atoms;
    for (const Site& site : cl.Sites()) ++atoms[site.Z];
    std::set<int> reported;
    for (const Site& site : cl.Sites())
    {
        const std::string symbol=thePeriodicTable().GetSymbol(site.Z);
        const auto made=fits.Get(OrbitalLMultipletsAt(orbitals, site.R), recipe, maxL);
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
    return std::make_unique<EFit_IBS>(std::make_shared<BasisCache>(), engine, placed, "generated");   // a fit basis gets its OWN cache from its factory (S3a)
}

rFIT_CD_ABS* BasisSet::CreateCDFitBasisSet(const Structure* cl, const FitRecipe_CD& recipe) const
{
    if (recipe.generated)
    {
        if (!itsReadBlock) throw FitNotGenerated("no Coulomb fit set could be generated: this basis was not read from a basis file");
        const PGData& pg=*itsReadBlock;
        std::vector<OrbitalRadial> orbitals;
        for (const auto& [r, p] : std::views::zip(pg.radials, pg.pols))   // one entry per LMultiplet, not per component
            if (orbitals.empty() || orbitals.back().radial!=r || orbitals.back().l!=p.GetTotalL()) orbitals.push_back({r, p.GetTotalL()});
        return MakeGeneratedCoulombFit(itsEngine, *cl, orbitals, *recipe.generated).release();
    }
    // PLACEHOLDER (OpenWork "The Coulomb-fit default is a hidden policy"): reached by TESTS only.  A molecular run's Hartree is delta or exact by
    // default, and a stated Auxiliary is named in MoleculeSetup (policy CoulombFit) and pre-filled into the run's CoulombFitSlot.
    // The A1 files support Z=1-54 (H-Te)  A2 version only go up to Zn
    Gaussian94Reader reader(BasisFile("A1_coul.bsd"));
    return new EFit_IBS(std::make_shared<BasisCache>(),itsEngine,&reader,cl,"A1_coul");   // a fit basis gets its OWN cache from its factory (S3a)
}
rFIT_SF_ABS* BasisSet::MakeLineageVxcFit(const Structure* cl, const FitRecipe_Vxc& recipe) const
{
    const FitQuadrature* quad=recipe.quad;
    // PLACEHOLDER until G2 (the same OpenWork rows as CreateCDFitBasisSet above): reached by tests and by a deck stating xc.fit
    // Auxiliary (the default Vxc route is delta).  G2 derives it from the set's own exponents instead.
    // The A1 files support Z=1-54 (H-Te)  A2 version only go up to Zn
    if (!quad) throw std::invalid_argument("PG_Cart::BasisSet::CreateVxcFitBasisSet: an Auxiliary Vxc fit projects on the run's quadrature, and none was handed in.  To fix: state FitRecipe_Vxc::quad, the run's quadrature from the point's mesh maker");
    Gaussian94Reader reader(BasisFile("A1_exch.bsd"));
    return new EFit_IBS(std::make_shared<BasisCache>(),itsEngine,&reader,cl,quad->GetMesh(),"A1_exch");
}

} //namespace
