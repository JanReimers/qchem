// File: Symmetry/Imp/Representation.C  Which operations a set of functions knows, and what they do to matrices over plane waves.
module qchem.Symmetry.Representation;
import std.compat;
import qchem.Blaze;

namespace qchem::Symmetry
{

Stabiliser Stabiliser::OpList(std::shared_ptr<const std::vector<SymOp>> ops) {Stabiliser s; s.itsOps=std::move(ops); return s;}

Stabiliser Stabiliser::FixingPoint(const rvec3_t& centre) {Stabiliser s; s.itsFixesPoint=true; s.itsCentre=centre; return s;}

bool Stabiliser::Contains(const SymOp& g) const
{
    constexpr double tol=1e-10;
    if (itsOps) {for (const auto& op : *itsOps) if (SameSpatial(op,g)) return true; return false;}
    if (itsFixesPoint)
    {
        const Matrix3D<double> G=Transpose(g.W)*g.W;   // orthogonal (the Cartesian frame, A = 1)
        for (int i=0;i<3;i++) for (int j=0;j<3;j++) if (std::fabs(G(i,j)-(i==j?1.0:0.0))>tol) return false;
        const rvec3_t d=g.W*itsCentre+g.tau-itsCentre;
        return std::fabs(d.x)+std::fabs(d.y)+std::fabs(d.z)<=tol;
    }
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) if (std::fabs(g.W(i,j)-(i==j?1.0:0.0))>tol) return false;
    return std::fabs(g.tau.x)+std::fabs(g.tau.y)+std::fabs(g.tau.z)<=tol;
}

mat_t<dcmplx> MonomialRepresentation::Image(const SymOp& g, const hmat_t<dcmplx>& O) const
{
    const Monomial& m=GetMonomial(g);
    const size_t n=m.perm.size();
    mat_t<dcmplx> R(n,n);
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) R(i,j)=std::conj(m.phase[i])*m.phase[j]*O(m.perm[i],m.perm[j]);
    return R;
}

mat_t<dcmplx> MonomialRepresentation::AdjointImage(const SymOp& g, const hmat_t<dcmplx>& X) const
{
    const Monomial& m=GetMonomial(g);
    const size_t n=m.perm.size();
    mat_t<dcmplx> R(n,n);
    for (size_t i=0;i<n;i++)
        for (size_t j=0;j<n;j++)
        {
            const dcmplx f=m.phase[i]*std::conj(m.phase[j]);
            R(m.perm[i],m.perm[j])=f*X(i,j);
        }
    return R;
}

void MonomialRepresentation::AddAdjointImage(const SymOp& g, const hmat_t<dcmplx>& X, mat_t<dcmplx>& acc) const
{
    const Monomial& m=GetMonomial(g);
    const size_t n=m.perm.size();
    const mat_t<dcmplx> S(X);
    for (size_t i=0;i<n;i++)
    {
        const size_t pi=m.perm[i];
        for (size_t j=0;j<n;j++)
        {
            const dcmplx f=m.phase[i]*std::conj(m.phase[j]);
            acc(pi,m.perm[j])+=f*S(i,j);
        }
    }
}

const MonomialRepresentation::Monomial& MonomialRepresentation::GetMonomial(const SymOp& g) const
{
    for (const auto& [op,m] : itsCache) if (SameSpatial(op,g)) return m;
    itsCache.emplace_back(g, MakeMonomial(g));
    return itsCache.back().second;
}

} // namespace
