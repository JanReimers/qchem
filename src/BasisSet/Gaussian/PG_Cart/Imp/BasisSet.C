// File: BasisSet/Gaussian/PG_Cart/Imp/BasisSet.C  Polarized Gaussian (Cartesian) basis set.
module;

// namespace qchem::BasisSet::Gaussian::PG_Cart{class Reader;} /* g++-15.2 BUG? not handling forward class decs as well as clang++ 20,21*/

module qchem.BasisSet.Gaussian.PG_Cart;
import std.compat;
import qchem.BasisSet.Gaussian.Point.Reader;
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;   // the auto fit-basis reader
import qchem.BasisSet.Gaussian.Point.BasisFiles;           // the auto fit-basis files (path owned by BasisFiles)
import qchem.Structure;

namespace qchem::BasisSet::Gaussian::PG_Cart
{


BasisSet::BasisSet( Reader* reader, const Structure* cl)
{
    Insert(new ::qchem::BasisSet::Gaussian::PG_Cart::Orbital_IBS(BlockCache(),reader,cl));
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

rFIT_CD_ABS* BasisSet::CreateCDFitBasisSet(const Structure* cl, const FitRecipe_CD&) const
{
    // PLACEHOLDER until G2 step 1 (OpenWork "The Coulomb-fit default is a hidden policy" and G2 "An eps-sized Coulomb fit basis
    // SYNTHESIZED from the orbital basis"; user 2026-11-22).  The orbital basis is the factory for its own fit, and G2 replaces this
    // read with a fit DERIVED from the set's own exponents (products, thinned by pivoted Cholesky).  Until then this A1 read is
    // reached by TESTS only: a molecular run's Hartree is delta by default, and a stated Auxiliary is named in MoleculeSetup (policy
    // CoulombFit) and pre-filled into the run's CoulombFitSlot, so no production path asks here.
    // The A1 files support Z=1-54 (H-Te)  A2 version only go up to Zn
    Gaussian94Reader reader(BasisFile("A1_coul.bsd"));
    return new EFit_IBS(std::make_shared<BasisCache>(),&reader,cl,"A1_coul");   // a fit basis gets its OWN cache from its factory (S3a)
}
rFIT_SF_ABS* BasisSet::MakeLineageVxcFit(const Structure* cl, const FitRecipe_Vxc& recipe) const
{
    const FitQuadrature* quad=recipe.quad;
    // PLACEHOLDER until G2 (the same OpenWork rows as CreateCDFitBasisSet above): reached by tests and by a deck stating xc.fit
    // Auxiliary (the default Vxc route is delta).  G2 derives it from the set's own exponents instead.
    // The A1 files support Z=1-54 (H-Te)  A2 version only go up to Zn
    if (!quad) throw std::invalid_argument("PG_Cart::BasisSet::CreateVxcFitBasisSet: an Auxiliary Vxc fit projects on the run's quadrature, and none was handed in.  To fix: state FitRecipe_Vxc::quad, the run's quadrature from the point's mesh maker");
    Gaussian94Reader reader(BasisFile("A1_exch.bsd"));
    return new EFit_IBS(std::make_shared<BasisCache>(),&reader,cl,quad->GetMesh(),"A1_exch");
}

} //namespace
