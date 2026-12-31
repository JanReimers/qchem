// File: Mesh/Internal/FoldedMesh.C  FoldedMesh -- the checked pairing of a mesh with its orbit partition.
module qchem.Mesh.Folded;
import std.compat;
import qchem.NanMax;   // NanMax / NanMin: a max or min that keeps a NaN (D-NAN-SWALLOW-PROD)

namespace qchem::qcMesh
{

FoldedMesh::FoldedMesh(std::shared_ptr<const Mesh> mesh, std::shared_ptr<const Symmetry::SymmetryRelatedPoints> points,
                       std::shared_ptr<const Symmetry::SymmetryRelatedAtoms> atoms)
    : itsMesh(std::move(mesh)), itsPoints(std::move(points)), itsAtoms(std::move(atoms))
{
    if (itsPoints && itsPoints->NumPoints()!=size())
        throw std::runtime_error("qcMesh::FoldedMesh: the fold indexes "+std::to_string(itsPoints->NumPoints())+" points but the mesh has "+std::to_string(size())
                                 +".  The orbit partition and the mesh must come from the same construction -- a fold built against a DIFFERENT point set produces silently "
                                  "wrong star averages wherever its indices happen to land in range.");
    if (itsAtoms && (!itsPoints || itsAtoms->NumAtoms()!=itsMesh->NSites()))
        throw std::runtime_error("qcMesh::FoldedMesh: "+std::to_string(itsAtoms->NumAtoms())+" atoms for "+(itsPoints ? "a mesh of "+std::to_string(itsMesh->NSites())+" site blocks"
                                 : std::string("a mesh without a fold"))+" -- both must come from the construction that built the mesh");
}

void FoldedMesh::Symmetrize(rvec_t& f) const
{
    if (itsPoints) itsPoints->Average(f);   // a free run: the projector is the identity
}

void FoldedMesh::SymmetrizeSpin(rvec_t& rho, rvec_t& m) const
{
    if (itsPoints) itsPoints->AverageSpin(rho, m);
}

void FoldedMesh::SymmetrizeGradSpin(rvec3vec_t& gUp, rvec3vec_t& gDn) const
{
    if (itsPoints) itsPoints->AverageGradients(gUp, gDn);
}

double FoldedMesh::VectorGroupResidual(const rvec3vec_t& wUp, const rvec3vec_t& wDn) const
{
    if (!HasFold()) return 0.0;
    rvec3vec_t pu=wUp, pd=wDn;
    SymmetrizeGradSpin(pu, pd);
    double num=0.0, den=0.0;
    for (size_t i=0; i<wUp.size(); ++i)
    {
        num=qchem::NanMax(num, qchem::NanMax(norm(pu[i]-wUp[i]), norm(pd[i]-wDn[i])));   // a NaN adjoint never reads as invariant
        den=qchem::NanMax(den, qchem::NanMax(norm(wUp[i]), norm(wDn[i])));
    }
    return den>0.0 ? num/den : 0.0;
}

const std::vector<size_t>& FoldedMesh::RepresentativeIndices() const
{
    static const std::vector<size_t> none;   // a constant: what a free run answers
    return itsPoints ? itsPoints->Representatives() : none;
}

std::vector<size_t> FoldedMesh::RepresentativeOfEach() const
{
    std::vector<size_t> r(size());
    for (size_t g=0; g<r.size(); g++) r[g]= itsPoints ? itsPoints->RepresentativeOf(g) : g;
    return r;
}

Mesh FoldedMesh::MakeRepresentativeMesh() const
{
    if (!HasFold()) throw std::logic_error("qcMesh::FoldedMesh::MakeRepresentativeMesh: no fold -- a free run has no orbits to represent");
    const Mesh& m=*itsMesh;
    const std::vector<size_t>& rep=itsPoints->Representatives();
    const size_t nr=rep.size();
    rvec3vec_t r(nr);
    for (size_t i=0; i<nr; ++i) r[i]=m.Points()[rep[i]];
    rvec_t w=itsPoints->SumOverSets(m.Weights());
    std::vector<size_t> siteStart;
    if (m.NSites()>0)
    {   // a site's block is the representatives inside its full block; the indices ascend, so the restriction stays contiguous
        siteStart.resize(m.NSites());
        for (size_t a=0; a<m.NSites(); ++a) siteStart[a]=size_t(std::lower_bound(rep.begin(), rep.end(), m.SiteBegin(a))-rep.begin());
    }
    rvec3vec_t u;
    if (m.OwnerOffsets().size()>0)
    {
        u.resize(nr);
        for (size_t i=0; i<nr; ++i) u[i]=m.OwnerOffsets()[rep[i]];
    }
    Mesh out=siteStart.empty() ? Mesh(std::move(r), std::move(w)) : Mesh(std::move(r), std::move(w), std::move(siteStart), std::move(u));
    out.InstallForces(m.Forces());   // a field sampled here is the invariant field's: the same group as the full set
    return out;
}

FoldedMesh FoldedMesh::MakeRepresentatives() const
{
    FoldedMesh r(std::make_shared<const Mesh>(MakeRepresentativeMesh()), nullptr);
    r.itsParent=std::make_shared<const FoldedMesh>(*this);
    r.itsRole=itsRole;   // the representatives serve the same role
    return r;
}

rvec_t FoldedMesh::ScatterToRepresentatives(const rvec_t& repValues) const
{
    if (!HasFold()) throw std::logic_error("qcMesh::FoldedMesh::ScatterToRepresentatives: no fold");
    if (repValues.size()!=NumOrbits())
        throw std::invalid_argument("qcMesh::FoldedMesh::ScatterToRepresentatives: "+std::to_string(repValues.size())+" values for "
                                    +std::to_string(NumOrbits())+" representatives");
    rvec_t full(itsMesh->size(), 0.0);
    for (size_t o=0; o<NumOrbits(); ++o) full[itsPoints->Representatives()[o]]=double(itsPoints->SizeOfSet(o))*repValues[o];
    return full;
}

void FoldedMesh::SymmetrizeTensor(rmat3_t& V) const
{
    if (!itsAtoms) throw std::logic_error("qcMesh::FoldedMesh::SymmetrizeTensor: no related atoms were supplied with this fold");
    itsAtoms->Average(V);
}

rvec_t FoldedMesh::CopyOut(const rvec_t& repValues) const
{
    return itsPoints ? itsPoints->ToAllPoints(repValues) : repValues;
}

void FoldedMesh::SymmetrizeSiteVectors(rvec3vec_t& g) const
{
    if (!itsAtoms) throw std::logic_error("qcMesh::FoldedMesh::SymmetrizeSiteVectors: no related atoms were supplied with this fold");
    itsAtoms->Average(g);
}

} // namespace
