// File: SCFAccelerator/Imp/GradientFloor.C  The rigorous transform bound (derivation at the declaration, GradientFloor.C).
module qchem.SCFAccelerator.GradientFloor;
import std.compat;
import qchem.Blaze;

namespace qchem::SCFAccelerators
{

double RoundoffGamma(double k)
{
    const double u=std::numeric_limits<double>::epsilon()/2.0, ku=k*u;
    if (!(ku<1.0)) throw std::invalid_argument("RoundoffGamma: k u = "+std::to_string(ku)+" >= 1, no bound exists");
    return ku/(1.0-ku);
}

//! Elementwise magnitude of any (real or complex, dense or Hermitian) matrix, as a real dense matrix.
template <class M> static rmat_t Abs(const M& A)
{
    rmat_t out(A.rows(), A.columns());
    for (size_t i=0;i<A.rows();i++) for (size_t j=0;j<A.columns();j++) out(i,j)=std::abs(A(i,j));
    return out;
}

template <class T> double TransformRoundoffBound(const mat_t<T>& V, const hmat_t<T>& F, const hmat_t<T>& Dprime)
{
    const size_t n=V.rows(), m=V.columns();
    if (F.rows()!=n || Dprime.rows()!=m)
        throw std::invalid_argument("TransformRoundoffBound: V is "+std::to_string(n)+"x"+std::to_string(m)+", F "+std::to_string(F.rows())
                                    +", D' "+std::to_string(Dprime.rows())+" -- F must be n x n and D' m x m");
    const rmat_t aV=Abs(V);
    const rmat_t B=rmat_t(blaze::trans(aV)*Abs(F))*aV;   // |V|^dag |F| |V|
    const rmat_t Y=B*Abs(Dprime);
    double s=0.0;
    for (size_t i=0;i<m;i++) for (size_t j=0;j<m;j++) { const double y=Y(i,j)+Y(j,i); s+=y*y; }
    return RoundoffGamma(2.0*double(n))*std::sqrt(s);
}

template <class T> double TransformRoundoffBound(const LASolver<T>& s, const hmat_t<T>& F, const hmat_t<T>& Dprime)
{
    const size_t m=s.GetOrthoDim();
    mat_t<T> I(m,m,T(0)); for (size_t i=0;i<m;i++) I(i,i)=T(1);
    return TransformRoundoffBound<T>(s.BackTransform(I), F, Dprime);
}

template double TransformRoundoffBound<double>(const mat_t<double>&, const hmat_t<double>&, const hmat_t<double>&);
template double TransformRoundoffBound<dcmplx>(const mat_t<dcmplx>&, const hmat_t<dcmplx>&, const hmat_t<dcmplx>&);
template double TransformRoundoffBound<double>(const LASolver<double>&, const hmat_t<double>&, const hmat_t<double>&);
template double TransformRoundoffBound<dcmplx>(const LASolver<dcmplx>&, const hmat_t<dcmplx>&, const hmat_t<dcmplx>&);

} //namespace
