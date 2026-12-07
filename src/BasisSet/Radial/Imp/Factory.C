// File::BasisSet/Radial/Factory.C  Factory function for atom basis sets.
module;
#include <blaze/math/dense/DenseIterator.h> //In order for std::sort to work.

module qchem.BasisSet.Radial.Factory;
import std.compat;
import qchem.ElectronConfiguration.AtomNR;
import qchem.ElectronConfiguration.AtomDirac;
import qchem.BasisSet.Radial.BasisSet;
import qchem.BasisSet.Radial.Evaluators.BSpline.IBS;
import qchem.BasisSet.Radial.Evaluators.BSpline.IBS_r;
import qchem.BasisSet.Radial.Evaluators.Gaussian.IBS; 
import qchem.BasisSet.Radial.Evaluators.Slater.IBS;
import qchem.BasisSet.Orbital_DFT_IBS;   // ProvidesDFTIntegrals: the face a density fit reads
import qchem.Blaze;


namespace qchem::BasisSet::Radial
{

using namespace Evaluators;

Real_BS* Factory(const Spec& spec,size_t Z)
{
    if (spec.type==Type::Slater_RKB || spec.type==Type::Gaussian_RKB)
        return Factory(spec,AtomDirac_EC(Z));
    else
        return Factory(spec,Atom_EC(Z));
}

static const char* TypeName(Type t)
{
    switch (t)
    {
        case Type::Slater:       return "Slater";       case Type::Gaussian:   return "Gaussian";
        case Type::BSpline6:     return "BSpline6";     case Type::BSpliner6:  return "BSpliner6";
        case Type::Gaussian_RKB: return "Gaussian_RKB"; case Type::Slater_RKB: return "Slater_RKB";
    }
    return "?";
}

// The block class each family's basis is built from (the switch in Factory below) either derives the DFT face or does not.
template <class IBS> constexpr bool kDFTFace=std::derived_from<IBS, qchem::BasisSet::Orbital_DFT_IBS<double,double>>;
bool ProvidesDFTIntegrals(Type t)
{
    switch (t)
    {
    case Type::Slater:       return kDFTFace<BasisSet_HF<Slater::NR_Evaluator>::EOrbital_HF_IBS>;
    case Type::Gaussian:     return kDFTFace<BasisSet_HF<Gaussian::NR_Evaluator>::EOrbital_HF_IBS>;
    case Type::BSpline6:     return kDFTFace<BasisSet_1E_HF<BSpline::Evaluator<6>>::Orbital_1E_HF_IBS>;
    case Type::BSpliner6:    return kDFTFace<BasisSet_1E_HF<BSpline::Evaluator_r<6>>::Orbital_1E_HF_IBS>;
    case Type::Slater_RKB:   return kDFTFace<BasisSet_RKB<Slater::RKBL_Evaluator,Slater::RKBS_Evaluator>::EOrbital_RKB_IBS>;
    case Type::Gaussian_RKB: return kDFTFace<BasisSet_RKB<Gaussian::RKBL_Evaluator,Gaussian::RKBS_Evaluator>::EOrbital_RKB_IBS>;
    }
    throw std::invalid_argument("BasisSet::Radial::ProvidesDFTIntegrals: an unknown Type");
}

// The one reader of the one-of-N Spec: exactly one realization, and one this family can take, else a throw naming both.
Real_BS* Factory(const Spec& spec,const ElectronConfiguration& aec)
{
    const int filled=int(spec.evenTempered.has_value())+int(spec.exponents.has_value())+int(spec.exponentsByL.has_value())
                    +int(spec.knots.has_value());
    if (filled!=1)
        throw std::invalid_argument(std::string("BasisSet::Radial::Factory: a Spec states EXACTLY ONE of evenTempered, exponents, exponentsByL, knots; this one states ")
                                    +std::to_string(filled)+" (type "+TypeName(spec.type)+")");
    auto refuse=[&](const char* what)->Real_BS*
    {
        throw std::invalid_argument(std::string("BasisSet::Radial::Factory: the ")+TypeName(spec.type)+" family cannot be built from "+what);
    };
    auto list=[](const ExponentList& x){return rvec_t(x.exponents.size(),x.exponents.data());};
    const bool bspline = spec.type==Type::BSpline6 || spec.type==Type::BSpliner6;
    if (spec.knots && !bspline) return refuse("knots (a B-spline family's)");
    if (spec.exponentsByL && spec.type!=Type::Gaussian) return refuse("per-l exponent lists (the Gaussian NR family's)");
    if (bspline && !spec.knots) return refuse("exponents (a B-spline family takes knots)");

    switch (spec.type)
    {
    case Type::Slater:
        if (spec.exponents) return new BasisSet_HF<Slater::NR_Evaluator>(list(*spec.exponents),aec,spec.exponents->ltrim);
        return new BasisSet_HF<Slater::NR_Evaluator>(spec.evenTempered->N,spec.evenTempered->emin,spec.evenTempered->emax,aec);
    case Type::Gaussian:
        if (spec.exponentsByL)   // INDEPENDENT per-l exponent lists
        {
            std::map<int,rvec_t> esByL;
            for (const auto& [l,v] : *spec.exponentsByL) esByL[l]=rvec_t(v.size(),v.data());
            return new BasisSet_HF<Gaussian::NR_Evaluator>(esByL,aec);
        }
        if (spec.exponents) return new BasisSet_HF<Gaussian::NR_Evaluator>(list(*spec.exponents),aec,spec.exponents->ltrim);
        return new BasisSet_HF<Gaussian::NR_Evaluator>(spec.evenTempered->N,spec.evenTempered->emin,spec.evenTempered->emax,aec);
    case Type::BSpline6:
        return new BasisSet_1E_HF<BSpline::Evaluator<6>>(spec.knots->N,spec.knots->rmin,spec.knots->rmax,aec);
    case Type::BSpliner6:
        return new BasisSet_1E_HF<BSpline::Evaluator_r<6>>(spec.knots->N,spec.knots->rmin,spec.knots->rmax,aec);
    case Type::Slater_RKB:
        if (spec.exponents) return new BasisSet_RKB<Slater::RKBL_Evaluator,Slater::RKBS_Evaluator>(list(*spec.exponents),aec,spec.exponents->ltrim);
        return new BasisSet_RKB<Slater::RKBL_Evaluator,Slater::RKBS_Evaluator>(spec.evenTempered->N,spec.evenTempered->emin,spec.evenTempered->emax,aec);
    case Type::Gaussian_RKB:
        if (spec.exponents) return new BasisSet_RKB<Gaussian::RKBL_Evaluator,Gaussian::RKBS_Evaluator>(list(*spec.exponents),aec,spec.exponents->ltrim);
        return new BasisSet_RKB<Gaussian::RKBL_Evaluator,Gaussian::RKBS_Evaluator>(spec.evenTempered->N,spec.evenTempered->emin,spec.evenTempered->emax,aec);
    }
    throw std::invalid_argument("BasisSet::Radial::Factory: an unknown Type");
}

rvec_t stride(const rvec_t& v, size_t s)
{
    rvec_t ret((v.size()+1)/s);
    auto i=v.begin();
    for (auto& iret:ret)
    {
        iret=*i;
        i+=s;
    }
    return ret;
}

rvec_t SlaterExponents(BasisSetAccuracy acc,size_t Z)
{
    using enum BasisSetAccuracy;
    // beta               needs to be empircally adjusted to get non singular overlap matrices (smin>=tol) for acc=High.
    //    Using SVD     decomposition of S, we need beta >=1.27 for Slater functions (tol=1e-13).
    //    Using Eigen   decomposition of S, we need beta >=1.27 for Slater functions (tol=1e-13)..
    //    Using Cholesky decomposition of S, we need beta >=1.23 for Slater functions (tol=0.00043)..
    // These betas are too low fo actuall calculations.  They get lost iterating in noise.
    // tol, emin and emax needs to be empircally adjusted to get good HF ground state energies for *all* atoms!
    // 
    // Good for He emin=0.1, beta=1.30, emax=500. NZ=floor(N-14+Z*14/100.);
    // Good for Rn emin=0.1, beta=1.40, emax=1500. NZ=floor(N-14+Z*14/100.);
    // with these setting Cas Z=20 does not work well at all though!  Too much exponent trimming.  Switch to trimming
    // based on (1.-sqrt(Z/100.) which give Ca a few more exponents to play with.
    double emin=0.1, beta=1.44, emax=1500.; //Assume Z=100 for emax this gets a good cusp for 1s Z=100 orbital.
    size_t N=floor(log(emax/emin)/log(beta));
    rvec_t exponents(N);
    double e=emin;
    for (auto i:iv_t(0,N))
    {
        exponents[i]=e;
        e*=beta;
    }
    //  prune for Z
    
    size_t NZ=floor(N-14*(1.-sqrt(Z/100.)));
    // std::cout << "Z,N,NZ=" << Z << " " << N << " " << NZ << std::endl;
    exponents=blazem::subvector(exponents,0,NZ);  //Trim off all the large exponents for smaller Z
    if (acc==BasisSetAccuracy::Medium)
    {
        size_t N1= NZ/6.;
        exponents=blazem::subvector(exponents,N1,NZ-N1-1); //Take awau N1 small exponents, and one large exponent.
    }
    else if(acc==BasisSetAccuracy::Low)
    {
        exponents=stride(exponents,2); //pick every other 
    }
    return exponents;
}

rvec_t GaussianExponents(BasisSetAccuracy acc,size_t Z)
{
    using enum BasisSetAccuracy;
    // beta               needs to be empircally adjusted to get non singular overlap matrices (smin>=tol) for acc=Extreme.
    //    Using SVD     decomposition of S, we need beta >=1.27 for Slater functions (tol=1e-13).
    //    Using Eigen   decomposition of S, we need beta >=1.27 for Slater functions (tol=1e-13)..
    //    Using Cholesky decomposition of S, we need beta >=1.23 for Slater functions (tol=0.00043)..
    // tol, emin and emax needs to be empircally adjusted to get good HF ground state energies for *all* atoms!
    // 
    // Good for He emin=0.1, beta=1.30, emax=500. NZ=floor(N-14+Z*14/100.);
    // Good for Rn emin=0.1, beta=1.40, emax=1500. NZ=floor(N-14+Z*14/100.);
    // with these setting Ca Z=20 does not work well at all though!
    double emin=0.01, beta=1.6, emax=4e7; //Assume Z=100 for emax this gets a good cusp for 1s Z=100 orbital.
    size_t N=floor(log(emax/emin)/log(beta));
    rvec_t exponents(N);
    double e=emin;
    for (auto i:iv_t(0,N))
    {
        exponents[i]=e;
        e*=beta;
    }
    //  prune for Z
    
    size_t NZ=floor(N-18*(1.-sqrt(Z/100.)));
    // std::cout << "Z,N,NZ=" << Z << " " << N << " " << NZ << std::endl;
    exponents=blazem::subvector(exponents,0,NZ);  //Trim off all the large exponents for smaller Z
    if (acc==BasisSetAccuracy::Medium)
    {
        size_t N1=NZ/12.-2;
        exponents=blazem::subvector(exponents,N1,NZ-2*N1); //Take away N1 small exponents, and one large exponent.
    }
    else if(acc==BasisSetAccuracy::Low)
    {
        exponents=stride(exponents,2); //pick every other 
    }
    return exponents;
}

// The Spec of a canned (accuracy, type) preset at element Z (Z sets the exponent pool).
static Spec AccSpec(BasisSetAccuracy acc, Type type, size_t Z)
{
    using enum BasisSetAccuracy;
    auto vec=[](const rvec_t& v){return std::vector<double>(v.begin(),v.end());};
    switch (type)
    {
        case Type::Slater_RKB:
        case Type::Slater:
            return {.type=type, .exponents=ExponentList{vec(SlaterExponents(acc,Z)),1}};
        case Type::Gaussian_RKB:
        case Type::Gaussian:
            return {.type=type, .exponents=ExponentList{vec(GaussianExponents(acc,Z)),1}};
        case Type::BSpline6:
        case Type::BSpliner6:
            switch (acc)
            {
                case Low:    return {.type=type, .knots=Knots{15,0.03 ,20.0}};
                case Medium: return {.type=type, .knots=Knots{30,0.003,40.0}};
                case High:   return {.type=type, .knots=Knots{50,0.003,40.0}};
            }
    }
    throw std::invalid_argument("BasisSet::Radial::Factory: an unknown (accuracy, Type) preset");
}

Real_BS* Factory(BasisSetAccuracy acc, Type type,size_t Z)
{
    return Factory(AccSpec(acc,type,Z), Z);
}

Real_BS* Factory(BasisSetAccuracy acc, Type type, size_t Z, const ElectronConfiguration& ec)
{
    return Factory(AccSpec(acc,type,Z), ec);   // Z -> exponent pool; ec -> which angular irreps
}

} //namespace 
