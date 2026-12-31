// File: BasisSet/Gaussian/Point/PG_Spherical/Imp/IrrepBasisSet.C  Spherical-Gaussian basis set, for MO calcs.
module qchem.BasisSet.Gaussian.Point.PG_Spherical;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;
import qchem.Math.SolidHarmonics;                                                   // SphericalLMultiplet, CartTerm
import qchem.BasisSet.Gaussian.Point.Reader;
import qchem.Structure;
import qchem.FaceMissing;   // RequireFace
import qchem.BasisSet.Gaussian.Point.PG_Spherical.Symmetry;   // ExtractAoLMultiplets(const SphData&) -- for GetAoLMultiplets()
import qchem.Blaze;
import qchem.Symmetry.Factory;   // UnitFactory: the label of no symmetry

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
    : IrrepBasisSetImp<double>(Symmetry::UnitFactory(), cache)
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
    : IrrepBasisSetImp<double>(Symmetry::UnitFactory(), cache)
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

IrrepBasisSet::IrrepBasisSet(const std::shared_ptr<BasisCache>& cache, const Cart::PGData& cartesian)
    : IrrepBasisSetImp<double>(Symmetry::UnitFactory(), cache)
{
    for (const auto& [r, p] : std::views::zip(cartesian.radials, cartesian.pols)) comps.push_back({r, {{.p=p, .c=1.0}}});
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

//----------------------------------------------------------------
//
// Orbital spherical-Gaussian basis set (1E + HF + DFT 3-centre fit).
//
Orbital_IBS::Orbital_IBS(const std::shared_ptr<BasisCache>& cache, Reader* bsr, const Structure* cl)            : IrrepBasisSet(cache,bsr,cl) {};
Orbital_IBS::Orbital_IBS(const std::shared_ptr<BasisCache>& cache, const rvec_t& es, size_t L, const Structure* cl) : IrrepBasisSet(cache,es,L,cl) {};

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
EFit_IBS::EFit_IBS(const std::shared_ptr<BasisCache>& cache, const Cart::PGData& cartesian, const std::string& name)
    : Fit_IBS(), IrrepBasisSet(cache,cartesian), itsName(name) {};

CartesianEFit_IBS::CartesianEFit_IBS(const std::shared_ptr<BasisCache>& cache, const Cart::PGData& functions, std::unique_ptr<const FIT_CD_NonOrtho> fit)
    : EFit_IBS(cache, functions, fit->Name()), itsCartesian(std::move(fit))
    , itsValues(RequireFace<Evaluatable_IBS<double>>(*itsCartesian, "PG_Spherical::CartesianEFit_IBS", "the Cartesian fit")) {};

} //namespace qchem::BasisSet::Gaussian::PG_Spherical
