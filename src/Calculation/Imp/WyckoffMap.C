// File: src/Calculation/Imp/WyckoffMap.C  The bodies of qchem.WyckoffMap (CleanCode D-BODIES-TU-LOCAL: the interface holds declarations only, its anonymous-namespace helpers stay TU-local here).
module qchem.WyckoffMap;
import std.compat;
import qchem.GeometryOptimizer;                     // CoordinateMap, PESGeometry
import qchem.Symmetry.Lattice_3D.SpaceGroup;        // SpaceGroup, SymOp (the imposed group's {W|τ})
import qchem.Symmetry.SymmetryRelatedAtoms;         // which atoms are related, and by which rotations
import qchem.Symmetry.SymmetricMoves;               // the displacements and strains that keep the symmetry
import qchem.Symmetry.Lattice_3D.Fold;              // RequireClosedGroup
import qchem.Blaze;                                        // rmat_t

namespace qchem
{

namespace
{
double& Comp(rvec3_t& v, size_t k)       {return k==0 ? v.x : k==1 ? v.y : v.z;}
double  Comp(const rvec3_t& v, size_t k) {return k==0 ? v.x : k==1 ? v.y : v.z;}

//! The atoms \a ref related by \a ops.  THROWS, with the reason, when the map cannot be built from them.
Symmetry::SymmetryRelatedAtoms RelatedAtoms(const PESGeometry& ref, const std::vector<Symmetry::SymOp>& ops, double symTol)
{
    if (!ref.cell)     throw std::invalid_argument("WyckoffMap: the reference has no cell -- a molecule maps through CartesianMap");
    if (ref.R.empty()) throw std::invalid_argument("WyckoffMap: the reference has no atoms");
    if (ops.empty())   throw std::invalid_argument("WyckoffMap: no operations -- hand it the imposed group (the identity at least)");
    Symmetry::Lattice_3D::RequireClosedGroup(ops, "WyckoffMap");
    const rmat3_t Ainv=Invert(*ref.cell);
    std::vector<rvec3_t> f;
    for (const rvec3_t& r : ref.R) f.push_back(Ainv*r);
    auto atoms=Symmetry::SymmetryRelatedAtoms::Find(*ref.cell, ref.Z, f, ops, symTol);
    if (!atoms) throw std::invalid_argument("WyckoffMap: the reference is not symmetric under the group: "+atoms.Error());
    return atoms.TakeValue();
}

}

WyckoffMap::WyckoffMap(const PESGeometry& reference, const Symmetry::Lattice_3D::SpaceGroup& group, double symTol)
    : WyckoffMap(reference, group.Ops(), symTol) {}

WyckoffMap::WyckoffMap(const PESGeometry& reference, const std::vector<Symmetry::SymOp>& ops, double symTol)
    : itsRef(reference), itsAtoms(RelatedAtoms(reference, ops, symTol)), itsJ(Symmetry::SymmetricDisplacements(itsAtoms))
{
    const size_t N=itsRef.R.size();

    for (size_t a=0;a<N;++a) if (itsAtoms.RepresentativeOf(a)==a) ++itsOrbitCount;
    rvec_t R0(3*N);
    for (size_t a=0;a<N;++a) for (size_t k=0;k<3;++k) R0[3*a+k]=Comp(itsRef.R[a], k);
    itsQ0=blazem::trans(itsJ)*R0;

    // THE FLOATING ORIGIN: a rigid translation's component inside the step space (nonzero only along a polar axis).
    for (size_t k=0;k<3;++k)
    {
        rvec_t T(3*N, 0.0); for (size_t a=0;a<N;++a) T[3*a+k]=1.0/std::sqrt(double(N));
        rvec_t t=blazem::trans(itsJ)*T;
        for (const auto& h : itsHeld) t-=blazem::dot(h, t)*h;
        if (const double l=blazem::norm(t); l>1e-6) itsHeld.push_back(t/l);
    }
}

PESGeometry WyckoffMap::At(const rvec_t& q) const
{
    if (q.size()!=Dimension()) throw std::invalid_argument("WyckoffMap::At: q has "+std::to_string(q.size())+" entries for "+std::to_string(Dimension()));
    const rvec_t dR=itsJ*(q-itsQ0);
    PESGeometry g=itsRef;
    for (size_t a=0;a<g.R.size();++a) for (size_t k=0;k<3;++k) Comp(g.R[a], k)+=dR[3*a+k];
    return g;
}

rvec_t WyckoffMap::Gradient(const rvec_t&, const PESPoint& point) const
{
    if (!point.forces) throw std::invalid_argument("WyckoffMap::Gradient: the point carries no forces");
    return ForceGradient(*point.forces);
}

rvec_t WyckoffMap::ForceGradient(const std::vector<rvec3_t>& forces) const
{
    if (forces.size()!=itsRef.R.size()) throw std::invalid_argument("WyckoffMap::Gradient: "+std::to_string(forces.size())+" forces for "
                                                                    +std::to_string(itsRef.R.size())+" atoms");
    rvec_t F(3*forces.size());
    for (size_t a=0;a<forces.size();++a) for (size_t k=0;k<3;++k) F[3*a+k]=Comp(forces[a], k);
    return -(blazem::trans(itsJ)*F);
}

std::vector<rvec3_t> WyckoffMap::SymmetricPart(const std::vector<rvec3_t>& forces) const
{
    const rvec_t q=-ForceGradient(forces);   // Jᵀ F (THROWS on a wrong count)
    const rvec_t P=itsJ*q;
    std::vector<rvec3_t> out(forces.size());
    for (size_t a=0;a<forces.size();++a) out[a]=rvec3_t(P[3*a], P[3*a+1], P[3*a+2]);
    return out;
}

rvec_t WyckoffMap::Project(const rvec_t&, const rvec_t& v) const
{
    rvec_t out=v;
    for (const auto& h : itsHeld) out-=blazem::dot(h, out)*h;
    return out;
}

std::vector<rmat3_t> WyckoffMap::FreeStrains() const {return Symmetry::SymmetricStrains(itsAtoms.Rotations());}

double WyckoffMap::Asymmetry(const rvec_t& q) const
{
    const PESGeometry g=At(q);
    const rmat3_t Ainv=Invert(*itsRef.cell);
    std::vector<rvec3_t> f;
    for (const rvec3_t& r : g.R) f.push_back(Ainv*r);
    return itsAtoms.LargestMiss(f);
}

//------------------------------------------------------------------------------------------------------------------------------------
// CellWyckoffMap

namespace
{
rmat3_t Zero3() {return rmat3_t(0,0,0, 0,0,0, 0,0,0);}
rmat3_t One3()  {return rmat3_t(1,0,0, 0,1,0, 0,0,1);}
double Trace(const rmat3_t& a) {return a(0,0)+a(1,1)+a(2,2);}
}

CellWyckoffMap::CellWyckoffMap(const PESGeometry& reference, const Symmetry::Lattice_3D::SpaceGroup& group, const ElasticModel& model, double symTol)
    : CellWyckoffMap(reference, group.Ops(), model, symTol) {}

CellWyckoffMap::CellWyckoffMap(const PESGeometry& reference, const std::vector<Symmetry::SymOp>& ops, const ElasticModel& model, double symTol)
    : itsInternal(reference, ops, symTol)   // THROWS on every refusal the positions-only map makes (no cell among them)
    , itsAref(*reference.cell), itsE(itsInternal.FreeStrains()), itsModel(model)
{
    if (!(itsModel.bulkModulus>0.0) || !(itsModel.poisson>-1.0 && itsModel.poisson<0.5))
        throw std::invalid_argument("CellWyckoffMap: the elastic model needs B > 0 and −1 < ν < ½");
    itsOmegaRef=std::fabs(Determinant(itsAref));
    itsL=std::cbrt(itsOmegaRef);
}

rmat3_t CellWyckoffMap::Strain(const rvec_t& q) const
{
    if (q.size()!=Dimension()) throw std::invalid_argument("CellWyckoffMap: q has "+std::to_string(q.size())+" entries for "+std::to_string(Dimension()));
    rmat3_t eps=Zero3();
    for (size_t k=0;k<itsE.size();++k) eps+=(q[InternalDimension()+k]/itsL)*itsE[k];
    return eps;
}

rvec_t CellWyckoffMap::Start() const
{
    rvec_t q(Dimension(), 0.0);
    const rvec_t qi=itsInternal.Start();
    for (size_t i=0;i<qi.size();++i) q[i]=qi[i];
    return q;
}

namespace
{
rvec_t InternalPart(const rvec_t& q, size_t n) {rvec_t qi(n); for (size_t i=0;i<n;++i) qi[i]=q[i]; return qi;}
}

PESGeometry CellWyckoffMap::At(const rvec_t& q) const
{
    const rmat3_t F=One3()+Strain(q);   // THROWS on a wrong size
    PESGeometry g=itsInternal.At(InternalPart(q, InternalDimension()));
    for (auto& r : g.R) r=F*r;
    g.cell=F*itsAref;
    return g;
}

rvec_t CellWyckoffMap::Gradient(const rvec_t& q, const PESPoint& point) const
{
    if (!point.forces) throw std::invalid_argument("CellWyckoffMap::Gradient: the point carries no forces");
    if (!point.stress) throw std::invalid_argument("CellWyckoffMap::Gradient: the point carries no stress");
    const rmat3_t F=One3()+Strain(q), Ft=Transpose(F), Finv=Invert(F);
    std::vector<rvec3_t> f=*point.forces;
    for (auto& x : f) x=Ft*x;                      // −∂E/∂R_ref-metric = Fᵀ F_atoms
    const rvec_t gi=itsInternal.ForceGradient(f);   // THROWS on a wrong count
    rvec_t g(Dimension(), 0.0);
    for (size_t i=0;i<gi.size();++i) g[i]=gi[i];
    const double Omega=std::fabs(Determinant(F*itsAref));
    const rmat3_t FinvSigma=Finv*(*point.stress);
    for (size_t k=0;k<itsE.size();++k) g[InternalDimension()+k]=(Omega/itsL)*Trace(FinvSigma*itsE[k]);
    return g;
}

rmat3_t CellWyckoffMap::SymmetricStressPart(const rmat3_t& sigma) const
{
    rmat3_t out(0,0,0, 0,0,0, 0,0,0);
    for (const auto& E : itsE) out+=Trace(Transpose(E)*sigma)*E;
    return out;
}

rvec_t CellWyckoffMap::Project(const rvec_t& q, const rvec_t& v) const
{
    const size_t n=InternalDimension();
    const rvec_t pi=itsInternal.Project(InternalPart(q, n), InternalPart(v, n));
    rvec_t out=v;
    for (size_t i=0;i<n;++i) out[i]=pi[i];
    return out;
}

rvec_t CellWyckoffMap::ApplyModelHessian(const rvec_t& q, const rvec_t& v, double atomCurvature) const
{
    if (v.size()!=Dimension() || q.size()!=Dimension()) throw std::invalid_argument("CellWyckoffMap::ApplyModelHessian: wrong size");
    const size_t n=InternalDimension();
    rvec_t out(Dimension());
    for (size_t i=0;i<n;++i) out[i]=atomCurvature*v[i];
    const double B=itsModel.bulkModulus, nu=itsModel.poisson;
    const double lambda=3.0*B*nu/(1.0+nu), mu=3.0*B*(1.0-2.0*nu)/(2.0*(1.0+nu));
    const double scale=itsOmegaRef/(itsL*itsL);
    double tv=0.0;
    for (size_t k=0;k<itsE.size();++k) tv+=Trace(itsE[k])*v[n+k];
    for (size_t k=0;k<itsE.size();++k) out[n+k]=scale*(lambda*Trace(itsE[k])*tv+2.0*mu*v[n+k]);
    return out;
}

} // namespace qchem
