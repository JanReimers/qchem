// File: Symmetry/Imp/IrrepColumns.C  The sums over an irrep's partners.
module qchem.Symmetry.IrrepColumns;
import std.compat;
import qchem.Blaze;   // ctrans, the products

namespace qchem::Symmetry
{
namespace
{
template <class T> T Conj(const T& x) {if constexpr (std::is_same_v<T,dcmplx>) return std::conj(x); else return x;}   // blaze::conj leaves a complex scalar as it is

//! The mean of \a sum over \a d partners, which is Hermitian but for roundoff.  One partner is not divided: its numbers are those of the plain product.
template <class T> hmat_t<T> HermitianMean(mat_t<T> sum, size_t d)
{
    if (d>1) sum/=double(d);
    hmat_t<T> H(sum.rows());
    for (size_t i=0; i<sum.rows(); i++)
        for (size_t j=0; j<=i; j++)
        {
            const T x=0.5*(sum(i,j)+Conj(sum(j,i)));
            if constexpr (std::is_same_v<T,dcmplx>) H(i,j)= i==j ? T(x.real()) : x;
            else                                    H(i,j)=x;
        }
    return H;
}
void RequireSize(const char* what, size_t got, size_t want)
{
    if (got!=want) throw std::invalid_argument("IrrepColumns::"+std::string(what)+": a matrix over "+std::to_string(got)+" functions, where there are "+std::to_string(want));
}
} // namespace

template <class T> IrrepColumns<T>::IrrepColumns(std::vector<mat_t<T>> partners) : itsPartners(std::move(partners))
{
    if (itsPartners.empty()) throw std::invalid_argument("IrrepColumns: no partner (an irrep has at least one)");
    for (const auto& o : itsPartners)
        if (o.rows()!=NumUnsorted() || o.columns()!=NumFunctions()) throw std::invalid_argument("IrrepColumns: the partners differ in shape");
}

template <class T> hmat_t<T> IrrepColumns<T>::Unsorted(const hmat_t<T>& D) const
{
    RequireSize("Unsorted", D.rows(), NumFunctions());
    mat_t<T> sum=Partner(0)*D*blazem::ctrans(Partner(0));
    for (size_t m=1; m<NumPartners(); m++) sum+=Partner(m)*D*blazem::ctrans(Partner(m));
    return HermitianMean<T>(std::move(sum), NumPartners());
}

template <class T> hmat_t<T> IrrepColumns<T>::Block(const hmat_t<T>& F) const
{
    RequireSize("Block", F.rows(), NumUnsorted());
    mat_t<T> sum=blazem::ctrans(Partner(0))*F*Partner(0);
    for (size_t m=1; m<NumPartners(); m++) sum+=blazem::ctrans(Partner(m))*F*Partner(m);
    return HermitianMean<T>(std::move(sum), NumPartners());
}

template class IrrepColumns<double>;
template class IrrepColumns<dcmplx>;

} //namespace
