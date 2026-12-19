// File: ChargeDensity/Imp/Carry.C  The carry rule's words and the one Löwdin step (V-PES-ISP step 5b).
module qchem.ChargeDensity.Carry;
import std.compat;
import qchem.Blaze;   // blazem::eigen, ctrans

namespace qchem::ChargeDensity
{

std::string CarryRuleName(CarryRule rule)
{
    switch (rule)
    {
        case CarryRule::AO:     return "as AO coefficients";
        case CarryRule::Lowdin: return "through the Löwdin frame";
    }
    throw std::logic_error("CarryRuleName: an unknown CarryRule");
}

namespace
{
//! \f$S^p\f$ of a Hermitian positive (semi)definite S, through its eigenpairs (the null-direction floor: \c LowdinFrame's doc).
template <class T> mat_t<T> HermitianPower(const hmat_t<T>& S, double p)
{
    const size_t n=S.rows();
    rvec_t w; mat_t<T> U;
    blazem::eigen(S, w, U);
    const double floor=1e-12*w[n-1];
    mat_t<T> Uf(U);
    for (size_t k=0;k<n;k++)
    {
        const double f = w[k]>floor ? std::pow(w[k], p) : 0.0;
        for (size_t a=0;a<n;a++) Uf(a,k)*=f;
    }
    return Uf*blazem::ctrans(U);
}
} //anonymous namespace

template <class T> mat_t<T> LowdinFrame(const hmat_t<T>& Sold, const hmat_t<T>& Snew)
{
    if (Sold.rows()!=Snew.rows())
        throw std::logic_error("LowdinFrame: the old overlap is "+std::to_string(Sold.rows())+" functions, the new "+std::to_string(Snew.rows()));
    return HermitianPower<T>(Snew, -0.5)*HermitianPower<T>(Sold, 0.5);
}

template mat_t<double> LowdinFrame(const hmat_t<double>&, const hmat_t<double>&);
template mat_t<dcmplx> LowdinFrame(const hmat_t<dcmplx>&, const hmat_t<dcmplx>&);

} //namespace qchem::ChargeDensity
