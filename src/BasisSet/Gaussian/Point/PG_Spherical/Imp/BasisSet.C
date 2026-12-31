// File: BasisSet/Gaussian/Point/PG_Spherical/Imp/BasisSet.C  Spherical-Gaussian basis-set container.
module qchem.BasisSet.Gaussian.Point.PG_Spherical;
import std.compat;
import qchem.BasisSet.Gaussian.Point.Reader;
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;   // the auto fit-basis reader
import qchem.BasisSet.Gaussian.Point.BasisFiles;           // the auto fit-basis files (path owned by BasisFiles)
import qchem.BasisSet.Gaussian.PG_Cart;                     // MakeGeneratedCoulombFit
import qchem.BasisSet.Gaussian.PG_Cart.AtomicCholeskyFit;   // FitNotGenerated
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
    if (recipe.generated)
    {
        if (!itsReadBlock) throw PG_Cart::FitNotGenerated("no Coulomb fit set could be generated: this basis was not read from a basis file");
        const Sph::SphData& block=*itsReadBlock;
        std::vector<PG_Cart::OrbitalRadial> orbitals;
        for (const auto& m : block.itsLMultiplets) orbitals.push_back({m.radial, m.cart.front().GetTotalL()});
        // Cartesian beside spherical orbitals: a generated set is made of whole products (d x d holds r^2 d and r^4 s too), and pure harmonics would drop those.
        return PG_Cart::MakeGeneratedCoulombFit(itsIntegrals, *cl, orbitals, *recipe.generated).release();
    }
    // PLACEHOLDER (OpenWork "The Coulomb-fit default is a hidden policy"): reached by TESTS only.  A molecular run's Hartree is delta or exact by
    // default, and a stated Auxiliary is named in MoleculeSetup (policy CoulombFit) and pre-filled into the run's CoulombFitSlot.
    // The A1 files support Z=1-54 (H-Te); A2 only to Zn.  Same auxiliary data as PG_Cart, read spherically.
    Gaussian94Reader reader(BasisFile("A1_coul.bsd"));
    return new EFit_IBS(std::make_shared<BasisCache>(),itsIntegrals.ForFit(),&reader,cl,"A1_coul");   // a fit basis gets its OWN cache from its factory (S3a)
}
rFIT_SF_ABS* BasisSet::MakeLineageVxcFit(const Structure* cl, const FitRecipe_Vxc& recipe) const
{
    const FitQuadrature* quad=recipe.quad;
    // PLACEHOLDER until G2 (the same OpenWork rows as CreateCDFitBasisSet above): reached by tests and by a deck stating xc.fit
    // Auxiliary (the default Vxc route is delta).  G2 derives it from the set's own exponents instead.
    if (!quad) throw std::invalid_argument("PG_Spherical::BasisSet::CreateVxcFitBasisSet: an Auxiliary Vxc fit projects on the run's quadrature, and none was handed in.  To fix: state FitRecipe_Vxc::quad, the run's quadrature from the point's mesh maker");
    Gaussian94Reader reader(BasisFile("A1_exch.bsd"));
    return new EFit_IBS(std::make_shared<BasisCache>(),itsIntegrals.ForFit(),&reader,cl,quad->GetMesh(),"A1_exch");
}

} //namespace
