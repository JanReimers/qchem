// File: BasisSet/Gaussian/Point/PG_Spherical/Imp/BasisSet.C  Spherical-Gaussian basis-set container.
module qchem.BasisSet.Gaussian.Point.PG_Spherical;
import std.compat;
import qchem.BasisSet.Gaussian.Point.Reader;
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;   // a fit file's reader
import qchem.BasisSet.Gaussian.Point.BasisFiles;           // where the fit files are
import qchem.BasisSet.Gaussian.PG_Cart;                     // MakeGeneratedCoulombFit, RequireOneFitSource
import qchem.BasisSet.Gaussian.AtomicCholeskyFit;           // FitNotGenerated
import qchem.Structure;

namespace qchem::BasisSet::Gaussian::PG_Spherical
{

BasisSet::BasisSet(const IntegralHandles& integrals) : itsIntegrals(integrals) {}
BasisSet::BasisSet(const IntegralHandles& integrals, Reader* reader, const Structure* cl) : BasisSet(integrals)
{
    auto* block=new ::qchem::BasisSet::Gaussian::PG_Spherical::Orbital_IBS(BlockCache(),itsIntegrals,reader,cl);
    Insert(block);
    itsReadBlock=block;
}

void BasisSet::Insert(obs_t* bs)
{
    ::qchem::BasisSet::BasisSetImp<double>::Insert(bs);
}

rFIT_CD_ABS* BasisSet::CreateCDFitBasisSet(const Structure* cl, const FitRecipe_CD& recipe) const
{
    const std::string file=PG_Cart::RequireOneFitSource(recipe, "PG_Spherical::BasisSet::CreateCDFitBasisSet");
    if (recipe.generated)
    {
        if (!itsReadBlock) throw FitNotGenerated("no Coulomb fit set could be generated: this basis was not read from a basis file");
        // Cartesian beside spherical orbitals: a generated set is made of whole products (d x d holds r^2 d and r^4 s too), and pure harmonics would drop those.
        return PG_Cart::MakeGeneratedCoulombFit(itsIntegrals, *cl, itsReadBlock->Functions(), *recipe.generated).release();
    }
    Gaussian94Reader reader(BasisFile(file+".bsd"));
    return new EFit_IBS(std::make_shared<BasisCache>(),itsIntegrals.ForFit(),&reader,cl,file);   // a fit basis gets its OWN cache from its factory (S3a)
}
rFIT_SF_ABS* BasisSet::MakeLineageVxcFit(const Structure* cl, const FitRecipe_Vxc& recipe) const
{
    const std::string file=PG_Cart::RequireOneFitSource(recipe, "PG_Spherical::BasisSet::CreateVxcFitBasisSet");
    Gaussian94Reader reader(BasisFile(file+".bsd"));
    return new EFit_IBS(std::make_shared<BasisCache>(),itsIntegrals.ForFit(),&reader,cl,recipe.quad->GetMesh(),file);
}

} //namespace
