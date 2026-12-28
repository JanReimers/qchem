// File: SCFAccelerator/Imp/FDFloor.C  The rigorous transform bound (derivation at the declaration, FDFloor.C).
module qchem.SCFAccelerator.FDFloor;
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

template <class M> static rmat_t AbsAny(const M& A)
{
    rmat_t out(A.rows(), A.columns());
    for (size_t i=0;i<A.rows();i++) for (size_t j=0;j<A.columns();j++) out(i,j)=std::abs(A(i,j));
    return out;
}
template <class T> rmat_t AbsOf(const mat_t<T>& A)  {return AbsAny(A);}
template <class T> rmat_t AbsOf(const hmat_t<T>& A) {return AbsAny(A);}

double PropagatedFockBound(const rmat_t& absV, const rmat_t& E, const rmat_t& absDprime)
{
    const size_t n=absV.rows(), m=absV.columns();
    if (E.rows()!=n || E.columns()!=n || absDprime.rows()!=m || absDprime.columns()!=m)
        throw std::invalid_argument("PropagatedFockBound: V is "+std::to_string(n)+"x"+std::to_string(m)+", E "+std::to_string(E.rows())
                                    +", D' "+std::to_string(absDprime.rows())+" -- E must be n x n and D' m x m");
    const rmat_t B=rmat_t(blazem::trans(absV)*E)*absV;   // |V|^dag E |V|
    const rmat_t Y=B*absDprime;
    double s=0.0;
    for (size_t i=0;i<m;i++) for (size_t j=0;j<m;j++) { const double y=Y(i,j)+Y(j,i); s+=y*y; }
    return std::sqrt(s);
}

template <class T> double TransformRoundoffBound(const mat_t<T>& V, const hmat_t<T>& F, const hmat_t<T>& Dprime)
{
    if (F.rows()!=V.rows() || Dprime.rows()!=V.columns())
        throw std::invalid_argument("TransformRoundoffBound: V is "+std::to_string(V.rows())+"x"+std::to_string(V.columns())+", F "
                                    +std::to_string(F.rows())+", D' "+std::to_string(Dprime.rows())+" -- F must be n x n and D' m x m");
    return RoundoffGamma(2.0*double(V.rows()))*PropagatedFockBound(AbsOf<T>(V), AbsOf<T>(F), AbsOf<T>(Dprime));
}

template <class T> double TransformRoundoffBound(const LASolver<T>& s, const hmat_t<T>& F, const hmat_t<T>& Dprime)
{
    const size_t m=s.GetOrthoDim();
    mat_t<T> I(m,m,T(0)); for (size_t i=0;i<m;i++) I(i,i)=T(1);
    return TransformRoundoffBound<T>(s.BackTransform(I), F, Dprime);
}

template rmat_t AbsOf<double>(const mat_t<double>&);
template rmat_t AbsOf<dcmplx>(const mat_t<dcmplx>&);
template rmat_t AbsOf<double>(const hmat_t<double>&);
template rmat_t AbsOf<dcmplx>(const hmat_t<dcmplx>&);
template double TransformRoundoffBound<double>(const mat_t<double>&, const hmat_t<double>&, const hmat_t<double>&);
template double TransformRoundoffBound<dcmplx>(const mat_t<dcmplx>&, const hmat_t<dcmplx>&, const hmat_t<dcmplx>&);
template double TransformRoundoffBound<double>(const LASolver<double>&, const hmat_t<double>&, const hmat_t<double>&);
template double TransformRoundoffBound<dcmplx>(const LASolver<dcmplx>&, const hmat_t<dcmplx>&, const hmat_t<dcmplx>&);

} //namespace
