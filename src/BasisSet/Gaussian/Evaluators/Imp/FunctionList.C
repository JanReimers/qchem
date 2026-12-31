// File: BasisSet/Gaussian/Evaluators/Imp/FunctionList.C  A Gaussian basis as plain data (bodies).
module qchem.BasisSet.Gaussian.FunctionList;
import std.compat;

namespace qchem::BasisSet::Gaussian
{
namespace
{
bool IsExactIdentity(const std::vector<double>& S, size_t rows, size_t columns)
{
    if (rows!=columns) return false;
    for (size_t i=0;i<rows;i++) for (size_t c=0;c<columns;c++) if (S[i*columns+c]!=(i==c ? 1.0 : 0.0)) return false;
    return true;
}
} // namespace

int LMultiplet::MaxDegree() const
{
    int l=0;
    for (const auto& p : monomials) l=std::max(l, p.n+p.l+p.m);
    return l;
}

FunctionList::FunctionList() : itsData(std::make_shared<const Data>()) {}

FunctionList::FunctionList(std::vector<Input> in)
{
    auto data=std::make_shared<Data>();
    std::vector<ContractionInput>    contractions;
    std::vector<std::vector<double>> transforms;   // the different S: a group's contractions must have the same one
    size_t n=0;
    for (const Input& x : in) n+=x.norms.size();
    data->norms.resize(n);
    size_t begin=0;
    for (auto&& [i, x] : std::views::enumerate(in))
    {
        const size_t nf=x.norms.size(), nc=x.monomials.size();
        const bool sizesAgree = nf>0 && nc>0 && x.exponents.size()==x.coefficients.size() && x.S.size()==(x.S.empty() ? 0 : nf*nc);
        const bool identityIsSquare = !x.S.empty() || nf==nc;
        if (!sizesAgree || !identityIsSquare)
            throw std::invalid_argument("FunctionList: contraction "+std::to_string(i)+" has "+std::to_string(nf)+" functions, "+std::to_string(nc)
                                        +" monomials, a transform of "+std::to_string(x.S.size())+" numbers, "+std::to_string(x.exponents.size())
                                        +" exponents and "+std::to_string(x.coefficients.size())+" coefficients");
        LMultiplet m{begin, begin+nf, x.radialL, std::move(x.coefficients), std::move(x.monomials), std::move(x.S)};
        if (!m.S.empty() && IsExactIdentity(m.S, nf, nc)) m.S.clear();
        if (m.MaxDegree()>m.radialL)
            throw std::invalid_argument("FunctionList: contraction "+std::to_string(i)+" has a monomial of degree "+std::to_string(m.MaxDegree())
                                        +" on a radial of l = "+std::to_string(m.radialL));
        for (size_t f=0;f<nf;f++) data->norms[begin+f]=x.norms[f];

        const auto same=std::ranges::find(transforms, m.S);
        std::vector<int> key{m.radialL, int(same-transforms.begin())};
        if (same==transforms.end()) transforms.push_back(m.S);
        for (const auto& p : m.monomials) key.insert(key.end(), {p.n, p.l, p.m});
        contractions.push_back({x.centre, std::move(x.exponents), begin, begin+nf, std::move(key)});
        begin+=nf;
        data->multiplets.push_back(std::move(m));
    }
    data->sets=ExponentSetTable(std::move(contractions));
    itsData=std::move(data);
}

rvec3_t FunctionList::Centre(size_t contraction) const
{
    return Sets().Centre(Sets().SetOf(contraction))+itsOffset;
}

FunctionList FunctionList::Shifted(const rvec3_t& R) const
{
    FunctionList moved(*this);
    moved.itsOffset=itsOffset+R;
    return moved;
}

} // namespace qchem::BasisSet::Gaussian
