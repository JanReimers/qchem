// File: BasisSet/Gaussian/Point/PG_LibCint/Imp/IrrepBasisSet.C  Cartesian PG basis, integrated by libcint.
//
// The radial-read / de-dup loop and the Cartesian angular expansion (MakePolarizations) are copied verbatim
// from PG_Cart so the (radial, polarization) component set -- and therefore the component ORDER -- is
// identical; only the integral ENGINE differs.  After PGData::Init flattens the components, NR_Evaluator::
// Init(cl) packs them into libcint's atm/bas/env.
module qchem.BasisSet.Gaussian.Point.PG_LibCint;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Internal.Block;
import qchem.BasisSet.Gaussian.Point.Reader;
import qchem.BasisSet.Gaussian.PG_Cart.Symmetry;   // ExtractAoLMultiplets(const PGData&) -- libcint-Cartesian reuses it
import qchem.Structure;
import qchem.FaceMissing;   // RequireFace
import qchem.Blaze;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;
import qchem.Symmetry.Factory;   // UnitFactory: the label of no symmetry

namespace qchem::BasisSet::Gaussian::PG_LibCint
{
using Cart::GaussianRF;
using Cart::Polarization;
using Cart::Block;

template <class T> T Max(const std::vector<T>& v) {return *std::max_element(v.begin(), v.end());}

// Cartesian angular expansion -- verbatim from PG_Cart (m outer, l middle; n = L-m-l).
static std::vector<Polarization> MakePolarizations(const std::vector<int>& Ls)
{
    std::vector<Polarization> ret;
    for (int bl:Ls)
        for(int m=0; m<=bl; m++)
            for(int l=0; l<=bl-m; l++)
                ret.push_back(Polarization(bl-m-l,l,m));
    return ret;
}
static std::vector<Polarization> MakePolarizations(int L)
{
    std::vector<Polarization> ret;
    for(int m=0; m<=L; m++)
        for(int l=0; l<=L-m; l++)
            ret.push_back(Polarization(L-m-l,l,m));
    return ret;
}

//----------------------------------------------------------------
//  Orbital Cartesian-Gaussian basis set, read identically to PG_Cart.
//
IrrepBasisSet::IrrepBasisSet(const std::shared_ptr<BasisCache>& cache, Reader* bsr, const Structure* cl, bool spherical)
    : IrrepBasisSetImp<double>(Symmetry::UnitFactory(), cache), itsSpherical(spherical)
{
    // An ORBITAL basis only (no libcint fit tree): KeepEachL.  (The copy of the loop this replaces also erased-then-inserted
    // through an invalidated iterator and never broke out of its search.)
    std::vector<ReadContraction> contractions=ReadContractions(*bsr, *cl, spherical);
    std::vector<GaussianRF*> radials;
    std::vector<std::vector<int> >    Ls;
    for (auto& sh : contractions) { radials.push_back(sh.rf.release()); Ls.push_back(sh.Ls); }   // Block takes ownership below

    int i=0;
    for (auto r:radials)
    {
        Block* bfb=new Block(r);
        for (auto& p:MakePolarizations(Ls[i])) bfb->Add(p);
        itsBlocks.push_back(std::unique_ptr<Block>(bfb));
        i++;
    }
    std::vector<const Block*> bls;
    for (auto& bl:itsBlocks) bls.push_back(bl.get());
    PGData::Init(bls, this->Cache().Primitives());   // the parent's primitive store (S5)
    NR_Evaluator::Init(cl, spherical);   // pack the flattened components into libcint (cart or sph)
};

IrrepBasisSet::IrrepBasisSet(const std::shared_ptr<BasisCache>& cache, const rvec_t& es, size_t LMax, const Structure* cl, bool spherical)
    : IrrepBasisSetImp<double>(Symmetry::UnitFactory(), cache), itsSpherical(spherical)
{
    for (const Site& atom:cl->Sites())
        for (size_t L=0;L<=LMax;L++)
        {
            std::vector<Polarization> Ps=MakePolarizations((int)L);
            for (auto e:es)
            {
                Block* bfb=new Block(new GaussianRF(e,atom.R,(int)L));
                for (auto& p:Ps) bfb->Add(p);
                itsBlocks.push_back(std::unique_ptr<Block>(bfb));
            }
        }
    std::vector<const Block*> bls;
    for (auto& bl:itsBlocks) bls.push_back(bl.get());
    PGData::Init(bls, this->Cache().Primitives());   // the parent's primitive store (S5)
    NR_Evaluator::Init(cl, spherical);
}

IrrepBasisSet::~IrrepBasisSet() {};

// Grid-eval.  Cartesian: PGData's polarizations (the delivered order + unit norm).  Spherical: the delivered functions are
// libcint's real solid harmonics in libcint's own order/convention, so the evaluator builds them from libcint's own
// cart->sph map -- an HF run samples rho on a mesh for its convergence residual (D-MINDRHO), so HF needs this too.
rvec_t IrrepBasisSet::operator() (const rvec3_t& r) const
{
    if (itsSpherical) return NR_Evaluator::SphericalValues(r);
    rvec_t ret(size());
    for (size_t i=0;i<size();i++)
    {
        const GaussianRF& rf=*radials[i];
        rvec3_t dr=r-rf.GetCenter();
        ret[i]= ns[i]*pols[i](dr) * rf(r);
    }
    return ret;
}
rvec3vec_t IrrepBasisSet::Gradient (const rvec3_t& r) const
{
    if (itsSpherical) return NR_Evaluator::SphericalGradient(r);
    rvec3vec_t ret(size());
    for (size_t i=0;i<size();i++)
    {
        const GaussianRF& rf=*radials[i];
        ret[i]= ns[i]*rf.Gradient(pols[i], r);   // Enzyme's (GaussianRF_AD.C)
    }
    return ret;
}

//----------------------------------------------------------------
Orbital_IBS::Orbital_IBS(const std::shared_ptr<BasisCache>& cache, Reader* bsr, const Structure* cl, bool sph)                : IrrepBasisSet(cache,bsr,cl,sph) {};
Orbital_IBS::Orbital_IBS(const std::shared_ptr<BasisCache>& cache, const rvec_t& es, size_t L, const Structure* cl, bool sph) : IrrepBasisSet(cache,es,L,cl,sph) {};

// Orbital_1E_IBS::GetAoLMultiplets: libcint-Cartesian shares PG_Cart's Cartesian PGData layout, so it reuses that extractor.
// Spherical libcint carries libcint's own real-harmonic order/norm (S3b, not convention-matched) yet its
// PGData base still holds the Cartesian layout -- reading it as Cartesian is the silent trap, so throw.
std::vector<Symmetry::Molecule::AoLMultiplet> Orbital_IBS::GetAoLMultiplets() const
{
    if (IsSpherical())
        throw std::runtime_error("PG_LibCint::GetAoLMultiplets: libcint-spherical SALC is not wired (S3b) -- its "
                                 "real-harmonic convention is not matched; use engine=MnD for spherical symmetry.");
    return PG_Cart::ExtractAoLMultiplets(*this);   // *this IS-A PGData with Cartesian components
}

std::vector<FunctionLabel> Orbital_IBS::MakeFunctionLabels() const
{
    if (IsSpherical()) return {};                       // filed "none": see GetAoLMultiplets
    return LabelsFromAoLMultiplets(GetAoLMultiplets());
}

ERI4 Orbital_IBS::MakeDirect(const ::qchem::BasisSet::Orbital_ERI4_IBS<double>& c) const
{
    return DirectMatrix(RequireFace<LC::NR_Evaluator>(c, "PG_LibCint Orbital_IBS::MakeDirect", "the partner block"));
}
ERI4 Orbital_IBS::MakeExchange(const ::qchem::BasisSet::Orbital_ERI4_IBS<double>& b) const
{
    return ExchangeMatrix(RequireFace<LC::NR_Evaluator>(b, "PG_LibCint Orbital_IBS::MakeExchange", "the partner block"));
}

} //namespace qchem::BasisSet::Gaussian::PG_LibCint
