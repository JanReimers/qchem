// File: BasisSet/Gaussian/Point/PG_Spherical/Imp/IrrepBasisSet.C  Spherical-Gaussian basis set, for MO calcs.
module qchem.BasisSet.Gaussian.Point.PG_Spherical;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;
import qchem.Math.Angular;                                                   // SphericalLMultiplet, CartTerm
import qchem.BasisSet.Gaussian.Point.Reader;
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;   // the auto fit-basis reader
import qchem.BasisSet.Gaussian.Point.BasisFiles;           // A1_coul/A1_exch path (owned by BasisFiles)
import qchem.Structure;
import qchem.Symmetry.Unit;
import qchem.BasisSet.Gaussian.Point.PG_Spherical.Symmetry;   // ExtractAoLMultiplets(const SphData&) -- for GetAoLMultiplets()
import qchem.Blaze;

namespace qchem::BasisSet::Gaussian::PG_Spherical
{
using Cart::GaussianRF;
using Cart::Polarization;
using qchem::Math::SphericalLMultiplet;

template <class T> T Max(const std::vector<T>& v) {return *std::max_element(v.begin(), v.end());}

//----------------------------------------------------------------
//
//  Orbital spherical-Gaussian basis set.
//
IrrepBasisSet::IrrepBasisSet(const std::shared_ptr<BasisCache>& cache, Reader* bsr, const Structure* cl)
    : IrrepBasisSetImp<double>(sym_t(new UnitQN), cache)
{
    //
    //  Read in all the radial functions and their l-sets -- the SAME ReadContractions as PG_Cart, so the
    //  (radial, Ls) set is identical; the only divergence is the angular expansion below.
    //
    std::vector<ReadContraction> contractions=ReadContractions(*bsr, *cl, true);
    std::vector<std::unique_ptr<GaussianRF>> radials;
    std::vector<std::vector<int> >    Ls;
    for (auto& sh : contractions) { radials.push_back(std::move(sh.rf)); Ls.push_back(sh.Ls); }
    //
    //  Expand each radial into the 2l+1 real solid harmonics for each of its L's.  itsRadials owns the
    //  GaussianRF objects; comps hold borrowed pointers (the heap objects never move as itsRadials grows).
    //
    int i=0;
    for (auto& r:radials)
    {
        itsRadials.push_back(std::move(r));
        const GaussianRF* rp=itsRadials.back().get();
        for (int L:Ls[i])
            for (auto& terms:SphericalLMultiplet(L))
                comps.push_back({rp, terms});
        i++;
    }
    SphData::Init(this->Cache().Primitives());   // the parent's primitive store (S5)
};

IrrepBasisSet::IrrepBasisSet(const std::shared_ptr<BasisCache>& cache, const rvec_t& es, size_t LMax, const Structure* cl)
    : IrrepBasisSetImp<double>(sym_t(new UnitQN), cache)
{
    for (const Site& atom:cl->Sites())
        for (size_t L=0;L<=LMax;L++)
            for (auto e:es)
            {
                itsRadials.push_back(std::make_unique<GaussianRF>(e,atom.R,L));
                const GaussianRF* rp=itsRadials.back().get();
                for (auto& terms:SphericalLMultiplet(L)) comps.push_back({rp, terms});
            }
    SphData::Init(this->Cache().Primitives());   // the parent's primitive store (S5)
}

IrrepBasisSet::~IrrepBasisSet() {};

// chi_i(r) = n_i * (sum_a c_a * monomial_a(r-R)) * radial(r).
rvec_t IrrepBasisSet::operator() (const rvec3_t& r) const
{
    rvec_t ret(size());
    for (size_t i=0;i<size();i++)
    {
        const GaussianRF& rf=*comps[i].radial;
        rvec3_t dr=r-rf.GetCenter();
        double ang=0.0;
        for (const auto& t:comps[i].terms) { const Polarization p(t.p); ang += t.c * p(dr); }
        ret[i]= ns[i]*ang*rf(r);
    }
    return ret;
}
rvec3vec_t IrrepBasisSet::Gradient (const rvec3_t& r) const
{
    rvec3vec_t ret(size());
    for (size_t i=0;i<size();i++)
    {
        const GaussianRF& rf=*comps[i].radial;
        rvec3_t g(0,0,0);
        for (const auto& t:comps[i].terms) g += t.c*rf.Gradient(Polarization(t.p), r);   // Enzyme's (GaussianRF_AD.C)
        ret[i]= ns[i]*g;
    }
    return ret;
}

std::ostream& IrrepBasisSet::Write(std::ostream& os) const
{
    return os << BasisSetID();
}

//----------------------------------------------------------------
//
// Orbital spherical-Gaussian basis set (1E + HF + DFT 3-centre fit).
//
Orbital_IBS::Orbital_IBS(const std::shared_ptr<BasisCache>& cache, Reader* bsr, const Structure* cl)            : IrrepBasisSet(cache,bsr,cl) {};
Orbital_IBS::Orbital_IBS(const std::shared_ptr<BasisCache>& cache, const rvec_t& es, size_t L, const Structure* cl) : IrrepBasisSet(cache,es,L,cl) {};

rFIT_CD_ABS* Orbital_IBS::CreateCDFitBasisSet(const Structure* cl, const FitRecipe_CD&) const
{
    // PLACEHOLDER until G2 step 1 (OpenWork "The Coulomb-fit default is a hidden policy" and G2 "An eps-sized Coulomb fit basis
    // SYNTHESIZED from the orbital basis"; user 2026-11-22).  The orbital basis is the factory for its own fit, and G2 replaces this
    // read with a fit DERIVED from the block's own exponents (products, thinned by pivoted Cholesky).  Until then this A1 read is
    // reached by TESTS only: a molecular run's Hartree is delta by default, and a stated Auxiliary is named in MoleculeSetup (policy
    // CoulombFit) and pre-filled into the run's CoulombFitSlot, so no production path asks here.
    // The A1 files support Z=1-54 (H-Te); A2 only to Zn.  Same auxiliary data as PG_Cart, read spherically.
    Gaussian94Reader reader(BasisFile("A1_coul.bsd"));
    return new EFit_IBS(std::make_shared<BasisCache>(),&reader,cl,"A1_coul");   // a fit basis gets its OWN cache from its factory (S3a)
}
rFIT_SF_ABS* Orbital_IBS::CreateVxcFitBasisSet(const Structure* cl, const FitRecipe_Vxc& recipe) const
{
    const FitQuadrature* quad=recipe.quad;
    // PLACEHOLDER until G2 (the same OpenWork rows as CreateCDFitBasisSet above): reached by tests and by a deck stating xc.fit
    // Auxiliary (the default Vxc route is delta).  G2 derives it from the block's own exponents instead.
    if (!quad) throw std::invalid_argument("PG_Spherical::Orbital_IBS::CreateVxcFitBasisSet: an Auxiliary Vxc fit projects on the run's quadrature, and none was handed in.  To fix: state FitRecipe_Vxc::quad, the run's quadrature from the point's mesh maker");
    Gaussian94Reader reader(BasisFile("A1_exch.bsd"));
    return new EFit_IBS(std::make_shared<BasisCache>(),&reader,cl,quad->GetMesh(),"A1_exch");
}
// Orbital_1E_IBS::GetAoLMultiplets: this orbital IBS IS-A SphData, so it hands its own spherical data to the extractor.
std::vector<Symmetry::Molecule::AoLMultiplet> Orbital_IBS::GetAoLMultiplets() const {return ExtractAoLMultiplets(*this);}

//----------------------------------------------------------------
//
//  Fit spherical-Gaussian basis set.
//
EFit_IBS::EFit_IBS(const std::shared_ptr<BasisCache>& cache, Reader* bsr, const Structure* cl, const std::string& name)
    : Fit_IBS(), IrrepBasisSet(cache,bsr,cl), itsName(name) {};
EFit_IBS::EFit_IBS(const std::shared_ptr<BasisCache>& cache, Reader* bsr, const Structure* cl, std::shared_ptr<const qcMesh::Mesh> projectionMesh, const std::string& name)
    : Fit_IBS(std::move(projectionMesh)), IrrepBasisSet(cache,bsr,cl), itsName(name) {};

} //namespace qchem::BasisSet::Gaussian::PG_Spherical
