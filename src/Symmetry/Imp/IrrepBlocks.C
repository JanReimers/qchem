// File: Symmetry/Imp/IrrepBlocks.C  The irreps by clustering the eigenvalues of an averaged matrix, and the columns by projection.
module qchem.Symmetry.IrrepBlocks;
import std.compat;
import qchem.Blaze;   // eigen, potrf, inv
import qchem.NanMax;

namespace qchem::Symmetry
{
namespace
{
template <class T> T Conj(const T& x) {if constexpr (std::is_same_v<T,dcmplx>) return std::conj(x); else return x;}   // blaze::conj leaves a complex scalar as it is
double RealPart(double x) {return x;}
double RealPart(const dcmplx& x) {return x.real();}

//! The common size of the matrices.
template <class T> size_t SizeOf(const std::vector<mat_t<T>>& M)
{
    if (M.empty()) throw std::invalid_argument("FindIrreps: an empty group (the identity is an operation too)");
    const size_t n=M.front().rows();
    for (const auto& m : M) if (m.rows()!=n || m.columns()!=n) throw std::invalid_argument("FindIrreps: the matrices differ in size");
    return n;
}

//! Random and always the same, so that a run can be repeated.
template <class T> mat_t<T> GenericHermitian(size_t n)
{
    std::uint64_t x=88172645463325252ULL;
    auto next=[&] {x^=x<<13; x^=x>>7; x^=x<<17; return double(x%1000003)/1000003.0-0.5;};
    mat_t<T> A(n,n);
    for (size_t i=0; i<n; i++)
        for (size_t j=i; j<n; j++)
        {
            T a=next();
            if constexpr (std::is_same_v<T,dcmplx>) if (i!=j) a+=dcmplx(0,next());
            A(i,j)=a; A(j,i)=Conj(a);
        }
    return A;
}

template <class T> hmat_t<T> Hermitian(const mat_t<T>& A)   // A is, but for roundoff
{
    hmat_t<T> H(A.rows());
    for (size_t i=0; i<A.rows(); i++)
        for (size_t j=i; j<A.rows(); j++) H(i,j)= i==j ? T(RealPart(A(i,i))) : T(0.5*(A(i,j)+Conj(A(j,i))));
    return H;
}

//! The matrices on a basis where they are unitary.  Functions that are not orthonormal (x^2, y^2, z^2) have matrices that are not, but the mean of M^H M over the group is a
//! metric that every operation keeps.
template <class T> std::vector<mat_t<T>> Unitary(const std::vector<mat_t<T>>& M, size_t n)
{
    mat_t<T> metric(n,n,T(0));
    for (const auto& m : M) metric+=blazem::ctrans(m)*m;
    metric/=double(M.size());
    rvec_t w; mat_t<T> V;
    blazem::eigen(Hermitian(metric), w, V);   // the eigenvectors in the columns of V
    if (!(w[0]>1e-10*w[n-1])) throw std::logic_error("FindIrreps: the matrices are not those of a group: the mean of M^H M is singular");
    mat_t<T> up=blazem::ctrans(V), down=V;    // up = w^{1/2} V^H, down = V w^{-1/2}
    for (size_t i=0; i<n; i++)
    {
        const double r=std::sqrt(w[i]);
        for (size_t j=0; j<n; j++) {up(i,j)*=r; down(j,i)/=r;}
    }
    std::vector<mat_t<T>> U;
    for (const auto& m : M) U.push_back(mat_t<T>(up*m*down));
    return U;
}

template <class T> bool SameCharacters(const vec_t<T>& a, const vec_t<T>& b)
{
    for (size_t g=0; g<a.size(); g++) if (std::abs(a[g]-b[g])>1e-6) return false;
    return true;
}
template <class T> bool Before(const IrrepMatrices<T>& a, const IrrepMatrices<T>& b)
{
    if (a.Dimension()!=b.Dimension()) return a.Dimension()<b.Dimension();
    for (size_t g=0; g<a.characters.size(); g++)
    {
        const dcmplx x(a.characters[g]), y(b.characters[g]);
        if (std::abs(x.real()-y.real())>1e-6) return x.real()>y.real();
        if (std::abs(x.imag()-y.imag())>1e-6) return x.imag()>y.imag();
    }
    return false;
}

//! An orthonormal basis of a matrix's columns, and the length of the longest column it does not reach.
template <class T> struct ColumnSpace {std::vector<vec_t<T>> basis; double leftOver=0;};
//! Gram-Schmidt on a projector, column by column.  A column whose new part is SHORT is passed over: normalising a part of length x multiplies its roundoff by 1/x,
//! and the false direction then shows as one column too many.  A molecule turned a billionth of a radian from its axes has such columns (a p function's part in the
//! wrong irrep).  None is needed: while k columns are missing, the squares of the n new parts add up to at least k, so one of them is at least sqrt(k/n) long.
template <class T> ColumnSpace<T> OrthonormalColumns(const mat_t<T>& P)
{
    constexpr double kShort=1e-3;   // roundoff grows to 1e-13, and nothing is missed below a million functions
    ColumnSpace<T> c;
    auto newPart=[&](size_t j)
    {
        vec_t<T> v=blazem::column(P, j);
        for (const auto& b : c.basis) v-=T(blazem::dot(blazem::conj(b), v))*b;
        return v;
    };
    std::vector<size_t> passed;
    for (size_t j=0; j<P.columns(); ++j)
    {
        const vec_t<T> v=newPart(j);
        if (const double length=RealPart(blazem::norm(v)); length>kShort) c.basis.push_back(vec_t<T>(v/length)); else passed.push_back(j);
    }
    for (size_t j : passed) c.leftOver=NanMax(c.leftOver, RealPart(blazem::norm(newPart(j))));
    return c;
}
} // namespace

template <class T> std::vector<IrrepMatrices<T>> FindIrreps(const std::vector<mat_t<T>>& M)
{
    const size_t n=SizeOf(M), h=M.size();
    if (n==0) return {};
    const std::vector<mat_t<T>> U=Unitary(M, n);
    mat_t<T> mean(n,n,T(0));
    {
        const mat_t<T> A=GenericHermitian<T>(n);
        for (const auto& u : U) mean+=u*A*blazem::ctrans(u);
        mean/=double(h);
    }
    rvec_t w; mat_t<T> V;
    blazem::eigen(Hermitian(mean), w, V);

    std::vector<IrrepMatrices<T>> irreps;
    for (size_t first=0, end; first<n; first=end)
    {
        for (end=first+1; end<n && w[end]-w[end-1]<=1e-8*std::max(1.0, std::abs(w[end])); ) end++;
        const mat_t<T> v=blazem::submatrix(V, 0, first, n, end-first);
        IrrepMatrices<T> irrep;
        irrep.characters=vec_t<T>(h);
        double norm=0;
        for (size_t g=0; g<h; g++)
        {
            irrep.D.push_back(mat_t<T>(blazem::ctrans(v)*U[g]*v));
            T trace(0);
            for (size_t i=0; i<end-first; i++) trace+=irrep.D[g](i,i);
            irrep.characters[g]=trace;
            norm+=std::norm(trace)/double(h);
        }
        if (std::ranges::any_of(irreps, [&](const auto& seen) {return SameCharacters(seen.characters, irrep.characters);})) continue;
        // 1 for an irrep, and 2 for a real one that is two complex ones.
        irrep.conjugatePair= std::is_same_v<T,double> && irrep.Dimension()==2 && std::abs(norm-2.0)<1e-6;
        if (!irrep.conjugatePair && !(std::abs(norm-1.0)<1e-6))
            throw std::logic_error("FindIrreps: the matrices are not those of a group: a set of "+std::to_string(end-first)+" functions that stay together has the norm "
                                   +std::to_string(norm)+" of its characters, where an irrep has 1");
        if constexpr (std::is_same_v<T,double>)
            if (irrep.Dimension()==1)   // 1 or -1, without the eigenvector's roundoff
                for (size_t g=0; g<h; g++) irrep.D[g](0,0)=irrep.characters[g]=std::copysign(1.0, irrep.characters[g]);
        irreps.push_back(std::move(irrep));
    }
    std::ranges::stable_sort(irreps, Before<T>);
    return irreps;
}

template <class T> IrrepBlocks<T>::IrrepBlocks(const std::vector<mat_t<T>>& M) : IrrepBlocks(M, FindIrreps(M)) {}

template <class T> IrrepBlocks<T>::IrrepBlocks(const std::vector<mat_t<T>>& M, const std::vector<IrrepMatrices<T>>& irreps)
{
    const size_t n=SizeOf(M), h=M.size();
    size_t found=0;
    for (const auto& [r, irrep] : std::views::enumerate(irreps))
    {
        if (irrep.D.size()!=h) throw std::invalid_argument("IrrepBlocks: an irrep of "+std::to_string(irrep.D.size())+" operations for "+std::to_string(h)+" matrices");
        // P_m1, and for a pair the projector on both of its irreps: (1/h) sum_g chi(g) M(g).
        const size_t d= irrep.conjugatePair ? 1 : irrep.Dimension();
        auto projector=[&](size_t m)
        {
            mat_t<T> P(n,n,T(0));
            for (size_t g=0; g<h; g++) P+=Conj(irrep.conjugatePair ? irrep.characters[g] : irrep.D[g](m,0))*M[g];
            P/=double(h)/double(d);
            return P;
        };
        const mat_t<T> P=projector(0);
        double trace=0;
        for (size_t i=0; i<n; i++) trace+=RealPart(P(i,i));
        const size_t rank=size_t(std::max(0.0,std::round(trace)));   // the trace of a projector is its rank
        const ColumnSpace<T> c=OrthonormalColumns(P);
        // Checked before more is made of them: the ranks add up to n only for a group.
        if (std::fabs(trace-double(rank))>1e-6 || c.basis.size()!=rank || !(c.leftOver<=1e-9))
            throw std::logic_error("IrrepBlocks: irrep "+std::to_string(r)+": its projector's trace is "+std::to_string(trace)+", and "+std::to_string(c.basis.size())
                                   +" columns leave "+std::format("{:.1e}",c.leftOver)+" of it: the operations are not a group on these functions");
        mat_t<T> one(n, rank);
        for (const auto& [j, b] : std::views::enumerate(c.basis)) for (size_t i=0; i<n; i++) one(i,j)=b[i];
        std::vector<mat_t<T>> partners{one};
        for (size_t m=1; m<d; m++) partners.push_back(mat_t<T>(projector(m)*one));
        found+=rank*d;
        itsColumns   .emplace_back(std::move(partners));
        itsCharacters.push_back(irrep.characters);
    }
    if (found!=n) throw std::logic_error("IrrepBlocks: "+std::to_string(found)+" columns for "+std::to_string(n)+" functions: the irreps are not all, or the operations no group");
}

template std::vector<IrrepMatrices<double>> FindIrreps(const std::vector<mat_t<double>>&);
template std::vector<IrrepMatrices<dcmplx>> FindIrreps(const std::vector<mat_t<dcmplx>>&);
template class IrrepBlocks<double>;
template class IrrepBlocks<dcmplx>;

} //namespace
