// File: BasisSet/Gaussian/Point/PG_Spherical/Imp/BasisSet.C  Spherical-Gaussian basis-set container.
module qchem.BasisSet.Gaussian.Point.PG_Spherical;
import std.compat;
import qchem.BasisSet.Gaussian.Point.Reader;
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;   // the auto fit-basis reader
import qchem.BasisSet.Gaussian.Point.BasisFiles;           // the auto fit-basis files (path owned by BasisFiles)
import qchem.Structure;

namespace qchem::BasisSet::Gaussian::PG_Spherical
{

BasisSet::BasisSet(Reader* reader, const Structure* cl)
{
    Insert(new ::qchem::BasisSet::Gaussian::PG_Spherical::Orbital_IBS(BlockCache(),reader,cl));
}

void BasisSet::Insert(obs_t* bs)
{
    ::qchem::BasisSet::BasisSetImp<double>::Insert(bs);
}

rFIT_CD_ABS* BasisSet::CreateCDFitBasisSet(const Structure* cl, const FitRecipe_CD& recipe) const
{
    // The generated functions are whole Cartesian products (d x d holds r^2 d and r^4 s too); a spherical fit block keeps pure harmonics only.
    RefuseGeneratedFit(recipe, "PG_Spherical::BasisSet::CreateCDFitBasisSet");
    // PLACEHOLDER until G2 step 1 (OpenWork "The Coulomb-fit default is a hidden policy" and G2 "An eps-sized Coulomb fit basis
    // SYNTHESIZED from the orbital basis"; user 2026-11-22).  The orbital basis is the factory for its own fit, and G2 replaces this
    // read with a fit DERIVED from the set's own exponents (products, thinned by pivoted Cholesky).  Until then this A1 read is
    // reached by TESTS only: a molecular run's Hartree is delta by default, and a stated Auxiliary is named in MoleculeSetup (policy
    // CoulombFit) and pre-filled into the run's CoulombFitSlot, so no production path asks here.
    // The A1 files support Z=1-54 (H-Te); A2 only to Zn.  Same auxiliary data as PG_Cart, read spherically.
    Gaussian94Reader reader(BasisFile("A1_coul.bsd"));
    return new EFit_IBS(std::make_shared<BasisCache>(),&reader,cl,"A1_coul");   // a fit basis gets its OWN cache from its factory (S3a)
}
rFIT_SF_ABS* BasisSet::MakeLineageVxcFit(const Structure* cl, const FitRecipe_Vxc& recipe) const
{
    const FitQuadrature* quad=recipe.quad;
    // PLACEHOLDER until G2 (the same OpenWork rows as CreateCDFitBasisSet above): reached by tests and by a deck stating xc.fit
    // Auxiliary (the default Vxc route is delta).  G2 derives it from the set's own exponents instead.
    if (!quad) throw std::invalid_argument("PG_Spherical::BasisSet::CreateVxcFitBasisSet: an Auxiliary Vxc fit projects on the run's quadrature, and none was handed in.  To fix: state FitRecipe_Vxc::quad, the run's quadrature from the point's mesh maker");
    Gaussian94Reader reader(BasisFile("A1_exch.bsd"));
    return new EFit_IBS(std::make_shared<BasisCache>(),&reader,cl,quad->GetMesh(),"A1_exch");
}

} //namespace
