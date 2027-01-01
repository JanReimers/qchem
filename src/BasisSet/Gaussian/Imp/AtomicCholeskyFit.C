// File: BasisSet/Gaussian/Imp/AtomicCholeskyFit.C  The atomic Cholesky fit generator.
module qchem.BasisSet.Gaussian.AtomicCholeskyFit;
import std.compat;
import qchem.Constants;   // π
import qchem.Factorials;   // DoubleFactorial
import qchem.IntPow;
import qchem.Math.SolidHarmonics;   // Monomial
import qchem.Blaze;

namespace qchem::BasisSet::Gaussian
{
using Math::Monomial;

namespace
{
const std::string theName="Atomic Cholesky fit set: ";   // opens every refusal

int Degree(const Monomial& p) {return p.n+p.l+p.m;}
Monomial Product(const Monomial& p, const Monomial& q) {return {p.n+q.n, p.l+q.l, p.m+q.m};}
std::vector<Monomial> ComponentsOf(int l)
{
    std::vector<Monomial> ps;
    for (int n=l; n>=0; n--) for (int k=l-n; k>=0; k--) ps.push_back({n,k,l-n-k});
    return ps;
}

//! 1/sqrt of the self-overlap of the component \a p of the radial sum_i c_i e^{-a_i r^2} (\a c on the raw primitives).
double UnitNorm(const rvec_t& a, const rvec_t& c, const Monomial& p)
{
    double s=0.0;
    for (size_t i=0;i<a.size();i++) for (size_t j=0;j<a.size();j++)
    {
        const double q=a[i]+a[j];
        s+=c[i]*c[j]*std::pow(π/q,1.5)/std::pow(2.0*q,Degree(p));
    }
    return 1.0/std::sqrt(s*DoubleFactorial(2*p.n-1)*DoubleFactorial(2*p.l-1)*DoubleFactorial(2*p.m-1));
}

//! The factor that gives x^l e^{-a r^2} unit self-overlap.
double PrimitiveNorm(double a, int l)
{
    return std::sqrt(intpow(4*a,l)/(std::pow(π/(2*a),1.5)*DoubleFactorial(2*l-1)));
}
rvec_t RawCoefficients(const ElementLMultiplet& s)
{
    rvec_t c(s.coefficients);
    for (size_t i=0;i<c.size();i++) c[i]*=PrimitiveNorm(s.exponents[i],s.l);
    return c;
}

//! The product of two LMultiplets on one centre: the LMultiplet of degree la+lb on the exponents a_i+b_j (\a ca, \a cb raw).
ElementLMultiplet ProductOf(const ElementLMultiplet& A, const rvec_t& ca, const ElementLMultiplet& B, const rvec_t& cb)
{
    std::vector<std::pair<double,double>> terms;   // exponent, raw coefficient
    for (size_t i=0;i<ca.size();i++) for (size_t j=0;j<cb.size();j++) terms.push_back({A.exponents[i]+B.exponents[j], ca[i]*cb[j]});
    std::sort(terms.begin(), terms.end(), std::greater<>());
    // a_i+b_j and a_j+b_i are one exponent up to the rounding of the sum: merge what agrees to 1e-12.
    std::vector<std::pair<double,double>> merged;
    for (const auto& t : terms)
        if (!merged.empty() && merged.back().first-t.first<=1e-12*t.first) merged.back().second+=t.second;
        else merged.push_back(t);
    ElementLMultiplet P{A.l+B.l, rvec_t(merged.size()), rvec_t(merged.size())};
    for (size_t k=0;k<merged.size();k++)
    {
        P.exponents[k]=merged[k].first;
        P.coefficients[k]=merged[k].second/PrimitiveNorm(P.exponents[k],P.l);
    }
    return P;
}

//! One candidate: a product LMultiplet, its components, and per component the norm product of the function pair it stands for.
struct Candidate
{
    ElementLMultiplet         product;
    std::vector<Monomial>     components;
    std::vector<double>       scale;
    size_t                    first;    //!< its first component's row in the Cholesky
};

//! The factor k with b = k a when the two products are ONE function up to scale, else nothing.  With an LMultiplet copied to several l this
//! happens: on single primitives s*d and p*p are both r^2 e^{-(a+b)r^2}.  Two copies kept would make the fit's metric exactly singular.
std::optional<double> ScaleBetween(const ElementLMultiplet& a, const ElementLMultiplet& b)
{
    if (a.l!=b.l || a.exponents.size()!=b.exponents.size()) return std::nullopt;
    size_t top=0;
    for (size_t i=0;i<a.exponents.size();i++)
    {
        if (std::fabs(a.exponents[i]-b.exponents[i])>1e-12*a.exponents[i]) return std::nullopt;
        if (std::fabs(a.coefficients[i])>std::fabs(a.coefficients[top])) top=i;
    }
    if (a.coefficients[top]==0.0) return std::nullopt;
    const double k=b.coefficients[top]/a.coefficients[top];
    for (size_t i=0;i<a.exponents.size();i++)
        if (std::fabs(b.coefficients[i]-k*a.coefficients[i])>1e-12*std::fabs(b.coefficients[top])) return std::nullopt;
    return std::fabs(k);
}

std::string Name(const ElementLMultiplet& s)
{
    std::ostringstream os;
    os<<"l="<<s.l<<" {";
    for (size_t i=0;i<s.exponents.size();i++) os<<(i ? " " : "")<<s.exponents[i];
    os<<"}";
    return os.str();
}

//! Why \a orbital and the recipe cannot be used with Coulomb integrals to l = \a limit, or empty.
std::string Malformed(const std::vector<ElementLMultiplet>& orbital, const AtomicCholeskyRecipe& r, int limit)
{
    if (orbital.empty()) return "the element has no orbital LMultiplets";
    if (r.lMax<0) return "the highest fit l is "+std::to_string(r.lMax);
    if (r.addedL<0) return "the parent cannot add "+std::to_string(r.addedL)+" l";
    if (!(r.tau>0.0) || !std::isfinite(r.tau)) return "the threshold tau must be positive";
    for (const ElementLMultiplet& s : orbital)
    {
        if (s.l<0) return "an orbital LMultiplet has l="+std::to_string(s.l);
        if (s.exponents.size()==0 || s.exponents.size()!=s.coefficients.size())
            return "the orbital LMultiplet "+Name(s)+" has "+std::to_string(s.coefficients.size())+" coefficients";
        for (double a : s.exponents) if (!(a>0.0) || !std::isfinite(a)) return "the orbital LMultiplet "+Name(s)+" has an exponent that is not positive";
        for (double c : s.coefficients) if (!std::isfinite(c)) return "the orbital LMultiplet "+Name(s)+" has a coefficient that is not finite";
    }
    const ElementLMultiplet& top=*std::ranges::max_element(orbital, {}, &ElementLMultiplet::l);
    if (r.addedL>limit-top.l)   // no fit function could use the copy
        return "addedL="+std::to_string(r.addedL)+" copies the orbital LMultiplet "+Name(top)+" beyond l="+std::to_string(limit)
               +", where the Coulomb integrals stop; the most it can add is "+std::to_string(std::max(0,limit-top.l));
    return {};
}

//! The candidates' components as an engine reads them, on one centre: the norm of each is the norm product it stands for.
FunctionList FunctionsOf(const std::vector<Candidate>& cs)
{
    std::vector<FunctionList::Input> in;
    for (const Candidate& c : cs)
    {
        FunctionList::Input x{rvec3_t(0,0,0), c.product.exponents, RawCoefficients(c.product), c.product.l, c.components, {}, rvec_t(c.scale.size())};
        std::ranges::copy(c.scale, x.norms.begin());
        in.push_back(std::move(x));
    }
    return FunctionList(std::move(in));
}
} //anonymous namespace

std::vector<ElementLMultiplet> PolarizedParent(const std::vector<ElementLMultiplet>& orbital, int addedL)
{
    std::vector<ElementLMultiplet> parent=orbital;
    int top=0;
    for (const ElementLMultiplet& s : orbital) top=std::max(top,s.l);
    for (int k=1;k<=addedL;k++) for (const ElementLMultiplet& s : orbital)
        if (s.l==top) parent.push_back({top+k, s.exponents, s.coefficients});
    return parent;
}

std::vector<ElementLMultiplet> ElementLMultipletsAt(const FunctionList& orbitals, const rvec3_t& site)
{
    std::vector<ElementLMultiplet> out;
    for (const auto& [k, m] : std::views::enumerate(orbitals.LMultiplets()))
    {
        const rvec3_t C=orbitals.Centre(size_t(k));
        if (C.x!=site.x || C.y!=site.y || C.z!=site.z) continue;
        std::vector<int> degrees;   // in the monomials' order
        for (const Monomial& p : m.monomials) if (degrees.empty() || degrees.back()!=Degree(p)) degrees.push_back(Degree(p));
        for (int l : degrees)
        {
            ElementLMultiplet s{l, orbitals.Exponents(size_t(k)), m.coefficients};
            for (size_t i=0;i<s.exponents.size();i++) s.coefficients[i]/=PrimitiveNorm(s.exponents[i],l);
            out.push_back(std::move(s));
        }
    }
    return out;
}

Outcome<std::vector<ElementLMultiplet>,std::string> MakeAtomicCholeskyFit(const std::vector<ElementLMultiplet>& orbital, const AtomicCholeskyRecipe& recipe,
                                                                        const TwoCentreIntegrals& coulomb, int maxL)
{
    using R=Outcome<std::vector<ElementLMultiplet>,std::string>;
    const std::string who=theName;
    const int limit=std::min(maxL,coulomb.MaxL());
    if (const std::string why=Malformed(orbital,recipe,limit); !why.empty()) return R::Fail(who+why);

    const std::vector<ElementLMultiplet> parent=PolarizedParent(orbital,recipe.addedL);
    std::vector<rvec_t> raw;
    for (const ElementLMultiplet& s : parent) raw.push_back(RawCoefficients(s));

    std::vector<Candidate> cs;
    size_t n=0;
    for (size_t i=0;i<parent.size();i++) for (size_t j=0;j<=i;j++)
    {
        const ElementLMultiplet &A=parent[i], &B=parent[j];
        const int l=A.l+B.l;
        if (l>recipe.lMax) continue;
        if (l>limit)
            return R::Fail(who+"the product of "+Name(A)+" and "+Name(B)+" has l="+std::to_string(l)+", and the Coulomb integrals stop at l="
                           +std::to_string(limit)+"; ask for fit functions to l="+std::to_string(limit)+" at most");
        ElementLMultiplet P=ProductOf(A,raw[i],B,raw[j]);
        Candidate c{std::move(P), ComponentsOf(l), {}, n};
        // Several function pairs can share a component (xx*yy and xy*xy).  They are one function up to scale, so the Cholesky needs only the
        // largest: it is met first, and the others are then spanned.
        c.scale.assign(c.components.size(),0.0);
        const std::vector<Monomial> pas=ComponentsOf(A.l), pbs=ComponentsOf(B.l);
        std::vector<double> na, nb;
        for (const Monomial& p : pas) na.push_back(UnitNorm(A.exponents,raw[i],p));
        for (const Monomial& p : pbs) nb.push_back(UnitNorm(B.exponents,raw[j],p));
        for (size_t a=0;a<pas.size();a++) for (size_t b=0;b<pbs.size();b++)
        {
            const auto at=std::find(c.components.begin(), c.components.end(), Product(pas[a],pbs[b]));
            double& s=c.scale[size_t(at-c.components.begin())];
            s=std::max(s,na[a]*nb[b]);
        }
        // The same function from another pair is one candidate, at the larger scale.
        std::optional<double> k;
        const auto twin=std::ranges::find_if(cs, [&](const Candidate& o){k=ScaleBetween(o.product,c.product); return k.has_value();});
        if (twin!=cs.end())
        {
            for (size_t a=0;a<c.scale.size();a++) twin->scale[a]=std::max(twin->scale[a], *k*c.scale[a]);
            continue;
        }
        n+=c.components.size();
        cs.push_back(std::move(c));
    }
    if (cs.empty()) return R::Fail(who+"no product of two orbital LMultiplets has l<="+std::to_string(recipe.lMax));

    std::vector<size_t> owner(n);
    for (size_t s=0;s<cs.size();s++) for (size_t a=0;a<cs[s].components.size();a++) owner[cs[s].first+a]=s;

    rsmat_t V;
    try {V=coulomb.Coulomb2C(FunctionsOf(cs));}
    catch (const std::invalid_argument& e) {return R::Fail(who+e.what());}   // a product this engine cannot take: its longest contractions
    rvec_t d(n);
    for (size_t k=0;k<n;k++) d[k]=V(k,k);
    const auto largest=[&]{return size_t(std::max_element(d.begin(),d.end())-d.begin());};
    // The updated diagonal carries the roundoff of up to n subtractions from entries of size max V: a pivot below it is noise.
    const double roundoff=double(n)*std::numeric_limits<double>::epsilon()*d[largest()];
    if (recipe.tau<=roundoff)
    {
        std::ostringstream os;
        os<<who<<"tau "<<recipe.tau<<" is below this element's Cholesky roundoff "<<roundoff;
        return R::Fail(os.str());
    }

    std::vector<ElementLMultiplet> fit;
    std::vector<bool>   kept(cs.size(),false);
    std::vector<rvec_t> L;
    for (size_t p=largest(); d[p]>recipe.tau && L.size()<n; p=largest())
    {
        rvec_t v(n);
        for (size_t k=0;k<n;k++) v[k]=V(k,p);
        for (const rvec_t& u : L) v-=u[p]*u;
        v/=std::sqrt(d[p]);
        for (size_t k=0;k<n;k++) d[k]-=v[k]*v[k];
        d[p]=0.0;
        L.push_back(std::move(v));
        if (!kept[owner[p]]) {kept[owner[p]]=true; fit.push_back(cs[owner[p]].product);}
    }
    return R::Ok(std::move(fit));
}

AtomicCholeskyFits::AtomicCholeskyFits(std::shared_ptr<const TwoCentreIntegrals> coulomb, int maxL) : itsCoulomb(std::move(coulomb)), itsMaxL(maxL)
{
    (void)Provided(itsCoulomb, "a generated Coulomb fit set");
}

Outcome<AtomicCholeskyFits::Set,std::string> AtomicCholeskyFits::Get(const std::vector<ElementLMultiplet>& orbital, const AtomicCholeskyRecipe& recipe) const
{
    using R=Outcome<Set,std::string>;
    // BEFORE the lookup: a NaN compares equivalent to anything in the map's order, so an unchecked key could find another recipe's set.
    if (const std::string why=Malformed(orbital,recipe,std::min(itsMaxL,itsCoulomb->MaxL())); !why.empty()) return R::Fail(theName+why);
    Key key{recipe.tau, double(recipe.lMax), double(recipe.addedL)};
    for (const ElementLMultiplet& s : orbital)
    {
        key.push_back(double(s.l));
        key.push_back(double(s.exponents.size()));
        key.insert(key.end(), s.exponents.begin(), s.exponents.end());
        key.push_back(double(s.coefficients.size()));
        key.insert(key.end(), s.coefficients.begin(), s.coefficients.end());
    }
    const std::lock_guard<std::mutex> lock(itsLock);
    if (const auto it=itsSets.find(key); it!=itsSets.end()) return R::Ok(it->second);
    auto made=MakeAtomicCholeskyFit(orbital,recipe,*itsCoulomb,itsMaxL);
    if (!made) return R::Fail(made.Error());
    return R::Ok(itsSets.emplace(std::move(key), std::make_shared<const std::vector<ElementLMultiplet>>(made.TakeValue())).first->second);
}

} //namespace
