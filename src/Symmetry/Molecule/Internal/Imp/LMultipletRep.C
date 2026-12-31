// File: Symmetry/Molecule/Internal/Imp/LMultipletRep.C  How the functions of one l turn, make the harmonics, and are named.
module;
#include <cassert>
module qchem.Symmetry.Molecule.Internal.LMultipletRep;
import std.compat;

namespace qchem::Symmetry::Molecule
{

namespace
{
using Math::Monomial;
using Math::HarmonicC2S;

[[noreturn]] void Refuse(const std::string& why) {throw std::invalid_argument("The functions of one l on an atom: "+why);}

int Degree(const Monomial& p) {return p.n+p.l+p.m;}

std::string NameOf(const Monomial& p)
{
    std::string s;
    for (int i=0;i<3;i++) s.append(size_t(std::max(0,p[i])), "xyz"[i]);
    return s.empty() ? "s" : s;
}
//! The harmonics of Math::SphericalLMultiplet(l), in its order.
std::string NameOfHarmonic(int l, size_t i)
{
    constexpr std::array<std::array<const char*,7>,4> names{{{"s"}, {"y","z","x"}, {"xy","yz","z2","xz","x2-y2"}, {"y(3x2-y2)","xyz","yz2","z3","xz2","z(x2-y2)","x(x2-3y2)"}}};
    return size_t(l)<names.size() ? names[size_t(l)][i] : "m_l="+std::to_string(int(i)-l);
}

std::vector<Monomial> AllOfDegree(int l)
{
    std::vector<Monomial> all;
    for (int a=l;a>=0;a--) for (int b=l-a;b>=0;b--) all.push_back({a,b,l-a-b});
    return all;
}

//! The x^a y^b z^c that the harmonics of a list are made of: in the order they appear, so that every sum keeps its order, then those that none has.
std::vector<Monomial> MonomialsOf(const HarmonicC2S& functions)
{
    std::vector<Monomial> all;
    auto add=[&](const Monomial& p) {if (std::ranges::find(all, p)==all.end()) all.push_back(p);};
    if (functions.empty()) Refuse("the list is empty");
    for (const auto& [i,f] : std::views::enumerate(functions))
    {
        if (f.empty()) Refuse("function "+std::to_string(i)+" has no terms");
        for (const auto& t : f) add(t.p);
    }
    const int l=Degree(all[0]);
    for (const Monomial& p : all)
        if (Degree(p)!=l) Refuse(NameOf(all[0])+" and "+NameOf(p)+" have different degrees");
    if (functions.size()!=size_t(2*l+1))
        Refuse("there are "+std::to_string(2*l+1)+" harmonics of l="+std::to_string(l)+", and the list has "+std::to_string(functions.size()));
    for (const Monomial& p : AllOfDegree(l)) add(p);
    return all;
}

// LMultiplets are small (7 harmonics for f), and qcSymmetry does without LAPACK.
rmat_t Transposed(const rmat_t& A)
{
    rmat_t T(A.columns(), A.rows(), 0.0);
    for (size_t i=0;i<A.rows();i++) for (size_t j=0;j<A.columns();j++) T(j,i)=A(i,j);
    return T;
}
rmat_t Product(const rmat_t& A, const rmat_t& B)
{
    assert(A.columns()==B.rows());
    rmat_t C(A.rows(), B.columns(), 0.0);
    for (size_t i=0;i<A.rows();i++)
        for (size_t p=0;p<A.columns();p++)
        {
            const double a=A(i,p); if (a==0.0) continue;
            for (size_t j=0;j<B.columns();j++) C(i,j)+=a*B(p,j);
        }
    return C;
}
//! Gauss-Jordan with partial pivoting, for the matrix C C^T of independent functions.
rmat_t Inverse(rmat_t A)
{
    const size_t n=A.rows();
    rmat_t I(n, n, 0.0);
    for (size_t i=0;i<n;i++) I(i,i)=1.0;
    for (size_t col=0;col<n;col++)
    {
        size_t piv=col; double best=std::abs(A(col,col));
        for (size_t r=col+1;r<n;r++)
            if (std::abs(A(r,col))>best) {best=std::abs(A(r,col)); piv=r;}
        if (piv!=col)
            for (size_t c=0;c<n;c++) {std::swap(A(col,c), A(piv,c)); std::swap(I(col,c), I(piv,c));}
        const double d=A(col,col);
        for (size_t c=0;c<n;c++) {A(col,c)/=d; I(col,c)/=d;}
        for (size_t r=0;r<n;r++) if (r!=col)
        {
            const double f=A(r,col);
            for (size_t c=0;c<n;c++) {A(r,c)-=f*A(col,c); I(r,c)-=f*I(col,c);}
        }
    }
    return I;
}
//! A function that the ones before it already make is refused.
void RequireIndependent(const rmat_t& C)
{
    std::vector<std::vector<double>> q;   // the functions so far, orthonormal
    for (size_t i=0;i<C.rows();i++)
    {
        std::vector<double> v(C.columns());
        double size=0.0, left=0.0;
        for (size_t c=0;c<v.size();c++) {v[c]=C(i,c); size+=v[c]*v[c];}
        for (int pass=0;pass<2;pass++)
            for (const auto& u : q)
            {
                double s=0.0;
                for (size_t c=0;c<v.size();c++) s+=u[c]*v[c];
                for (size_t c=0;c<v.size();c++) v[c]-=s*u[c];
            }
        for (double x : v) left+=x*x;
        if (!(left>1e-20*size)) Refuse("function "+std::to_string(i)+" is a sum of the ones before it, or repeats one");
        for (double& x : v) x/=std::sqrt(left);
        q.push_back(std::move(v));
    }
}
//! A function in each row, its x^a y^b z^c in the columns.
rmat_t Coefficients(const HarmonicC2S& functions, const CartesianLMultipletRep& monomials)
{
    rmat_t C(functions.size(), monomials.nComponents(), 0.0);
    for (size_t i=0;i<functions.size();i++) for (const auto& t : functions[i]) C(i, monomials.IndexOf(t.p))+=t.c;
    return C;
}
} //anonymous namespace

//------------------------------------------------------------------------------------------------ x^a y^b z^c
CartesianLMultipletRep::CartesianLMultipletRep(std::vector<Monomial> functions) : itsFunctions(std::move(functions)), itsL(0)
{
    if (itsFunctions.empty()) Refuse("the list is empty");
    itsL=Degree(itsFunctions[0]);
    for (size_t i=0;i<itsFunctions.size();i++)
    {
        const Monomial& p=itsFunctions[i];
        if (std::min({p.n,p.l,p.m})<0) Refuse("function "+std::to_string(i)+" has a negative power");
        if (Degree(p)!=itsL)           Refuse(NameOf(itsFunctions[0])+" and "+NameOf(p)+" have different degrees");
        if (!itsIndex.emplace(p,i).second) Refuse(NameOf(p)+" is there twice");
    }
    std::string missing;
    for (const Monomial& p : AllOfDegree(itsL)) if (!itsIndex.contains(p)) missing+=(missing.empty() ? "" : ", ")+NameOf(p);
    if (!missing.empty()) Refuse("the list lacks "+missing+", which a rotation makes of the others");
}

rmat_t CartesianLMultipletRep::Rep(const rmat3_t& R) const
{
    using Poly=std::map<Monomial,double>;
    const size_t nc=itsFunctions.size();
    rmat_t D(nc, nc, 0.0);
    for (size_t a=0;a<nc;a++)
    {
        // p_a(R^{-1}u) is a product of the forms L_i(u) = sum_j R(j,i) u_j, one for each power of x, y and z (R^{-1} = R^T).
        Poly poly; poly[Monomial{0,0,0}]=1.0;
        for (int i=0;i<3;i++)
            for (int k=0;k<itsFunctions[a][i];k++)
            {
                Poly next;
                for (const auto& [e,coef] : poly)
                    for (int j=0;j<3;j++)
                    {
                        const double c=R(j,i);
                        if (c==0.0) continue;
                        Monomial te=e; te[j]+=1;
                        next[te]+=coef*c;
                    }
                poly.swap(next);
            }
        for (const auto& [e,coef] : poly) D(IndexOf(e),a)=coef;
    }
    return D;
}

rmat_t CartesianLMultipletRep::Harmonics() const {return Transposed(Coefficients(Math::SphericalLMultiplet(itsL), *this));}

std::vector<std::string> CartesianLMultipletRep::Names() const
{
    std::vector<std::string> names;
    for (const Monomial& p : itsFunctions) names.push_back(NameOf(p));
    return names;
}

//------------------------------------------------------------------------------------------------ the harmonics
SphericalLMultipletRep::SphericalLMultipletRep(const HarmonicC2S& functions) : itsCartesian(MonomialsOf(functions)), itsC(Coefficients(functions, itsCartesian))
{
    RequireIndependent(itsC);
    itsGramInverse=Inverse(Product(itsC, Transposed(itsC)));
    // Y = H^T phi.  With as many independent functions as there are harmonics, H exists only when the functions are harmonics.
    const rmat_t Y=Coefficients(Math::SphericalLMultiplet(L()), itsCartesian);
    itsHarmonics=Product(itsGramInverse, Product(itsC, Transposed(Y)));
    const rmat_t back=Product(Transposed(itsHarmonics), itsC);
    for (size_t i=0;i<Y.rows();i++)
    {
        double size=0.0, miss=0.0;
        for (size_t c=0;c<Y.columns();c++) {size=std::max(size, std::fabs(Y(i,c))); miss=std::max(miss, std::fabs(Y(i,c)-back(i,c)));}
        if (miss>1e-9*size) Refuse("they are not the harmonics of l="+std::to_string(L())+": they do not make "+NameOfHarmonic(L(),i));
    }
}

rmat_t SphericalLMultipletRep::Rep(const rmat3_t& R) const
{
    return Product(itsGramInverse, Product(itsC, Product(itsCartesian.Rep(R), Transposed(itsC))));
}

std::vector<std::string> SphericalLMultipletRep::Names() const
{
    // phi_a = sum_m G(m,a) Y_m
    const rmat_t Y=Coefficients(Math::SphericalLMultiplet(L()), itsCartesian);
    const rmat_t G=Product(Inverse(Product(Y, Transposed(Y))), Product(Y, Transposed(itsC)));
    std::vector<std::string> names;
    for (size_t a=0;a<nComponents();a++)
    {
        double largest=0.0;
        for (size_t m=0;m<nComponents();m++) largest=std::max(largest, std::fabs(G(m,a)));
        std::vector<size_t> has;
        for (size_t m=0;m<nComponents();m++) if (std::fabs(G(m,a))>1e-9*largest) has.push_back(m);
        std::string name;
        if (has.size()==1)
        {
            name=NameOfHarmonic(L(), has[0]);
            if (G(has[0],a)<0.0) name= name.find_first_of("-=")==std::string::npos ? "-"+name : "-("+name+")";
        }
        else
            for (size_t m : has) name+=std::format("{}{:.3g} ({})", name.empty() ? "" : " + ", G(m,a), NameOfHarmonic(L(),m));
        names.push_back(std::move(name));
    }
    return names;
}

} //namespace
