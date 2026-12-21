// File: LASolver/Imp/NearNullSubspace.C  Each overlap block's near-null directions, and an orbital's weight in them.
module qchem.LASolver.NearNullSubspace;
import qchem.Blaze;
import qchem.NanMax;   // NanMax / NanMin: a max or min that keeps a NaN (D-NAN-SWALLOW-PROD)

namespace qchem
{

NearNullSubspace::NearNullSubspace(const SpatialBlockedSpectrum& spectrum, double lambdaBelow) : itsLambdaBelow(lambdaBelow)
{
    if (!(lambdaBelow>0.0))
        throw std::invalid_argument(std::format("NearNullSubspace: the near-null level {:.3g} must be > 0", lambdaBelow));
    AddBlocks<double>(spectrum, itsReal);
    AddBlocks<dcmplx>(spectrum, itsComplex);
}

NearNullSubspace::NearNullSubspace(const Blocked_LASolver& frames, double lambdaBelow) : itsLambdaBelow(lambdaBelow)
{
    if (!(lambdaBelow>0.0))
        throw std::invalid_argument(std::format("NearNullSubspace: the near-null level {:.3g} must be > 0", lambdaBelow));
    auto add=[&]<class U>(map_t<U>& m)
    {
        for (const SpatialIrrep& g : frames.Spectrum().Irreps<U>())
        {
            const KeptSpectrum<U> k=frames.Kept<U>(g);
            size_t n=0; while (n<k.lambda.size() && k.lambda[n]<itsLambdaBelow) n++;
            Block<U> b;
            b.S=frames.Spectrum().Of<U>(g).S();
            b.lambda.resize(n);
            b.u.resize(k.u.rows(), n);
            for (size_t j=0;j<n;j++)
            {
                b.lambda[j]=k.lambda[j];
                for (size_t r=0;r<k.u.rows();r++) b.u(r,j)=k.u(r,j);
            }
            m.emplace(g, std::move(b));
        }
    };
    add(itsReal);
    add(itsComplex);
}

template <class U> void NearNullSubspace::AddBlocks(const SpatialBlockedSpectrum& sp, map_t<U>& m)
{
    for (const SpatialIrrep& g : sp.Irreps<U>())
    {
        const OverlapSpectrum<U>& o=sp.Of<U>(g);
        const rvec_t& w=o.Eigenvalues();   // ascending
        const mat_t<U>& V=o.Eigenvectors();
        size_t n=0; while (n<w.size() && w[n]<itsLambdaBelow) n++;
        Block<U> b;
        b.S=o.S();
        b.lambda.resize(n);
        b.u.resize(V.rows(), n);
        for (size_t k=0;k<n;k++)
        {
            b.lambda[k]=w[k];
            for (size_t r=0;r<V.rows();r++) b.u(r,k)=V(r,k);
        }
        m.emplace(g, std::move(b));
    }
}

size_t NearNullSubspace::Directions() const
{
    size_t n=0;
    for (const auto& b : std::views::values(itsReal))    n+=b.lambda.size();
    for (const auto& b : std::views::values(itsComplex)) n+=b.lambda.size();
    return n;
}

double NearNullSubspace::LambdaMin() const
{
    double l=std::numeric_limits<double>::infinity();
    for (const auto& b : std::views::values(itsReal))    if (b.lambda.size()>0) l=qchem::NanMin(l, b.lambda[0]);   // a NaN λ is kept, never skipped
    for (const auto& b : std::views::values(itsComplex)) if (b.lambda.size()>0) l=qchem::NanMin(l, b.lambda[0]);
    return l;
}

template <class U> double NearNullSubspace::Weight(const SpatialIrrep& g, const vec_t<U>& C) const
{
    const map_t<U>& m=Blocks<U>();
    const auto i=m.find(g);
    if (i==m.end())
        throw std::out_of_range(std::format("NearNullSubspace::Weight: the basis holds no {} block {}", std::is_same_v<U,double> ? "real" : "complex",
                                            g.Label()));
    const Block<U>& b=i->second;
    if (C.size()!=b.S.rows())
        throw std::invalid_argument(std::format("NearNullSubspace::Weight: an orbital of {} coefficients for the block {} of {} functions",
                                                C.size(), g.Label(), b.S.rows()));
    if (b.lambda.size()==0) return 0.0;
    double num=0.0;
    for (size_t k=0;k<b.lambda.size();k++)
    {
        U p(0.0);
        for (size_t r=0;r<C.size();r++) p+=blazem::conjs(b.u(r,k))*C[r];
        num+=b.lambda[k]*std::norm(p);
    }
    const vec_t<U> SC=b.S*C;
    U den(0.0);
    for (size_t r=0;r<C.size();r++) den+=blazem::conjs(C[r])*SC[r];
    const double d=std::real(den);
    if (!(d>0.0)) throw std::invalid_argument(std::format("NearNullSubspace::Weight: an orbital of the block {} has C^H S C = {:.3g}", g.Label(), d));
    return num/d;
}

template double NearNullSubspace::Weight<double>(const SpatialIrrep&, const vec_t<double>&) const;
template double NearNullSubspace::Weight<dcmplx>(const SpatialIrrep&, const vec_t<dcmplx>&) const;

} // namespace qchem
