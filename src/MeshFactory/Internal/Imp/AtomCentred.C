// File: MeshFactory/Internal/Imp/AtomCentred.C  The bodies.
module qchem.MeshFactory.Internal.AtomCentred;
import std.compat;
import qchem.MeshFactory.SymmetrizeMesh; // MakeInvariantAngularMesh + FoldPointsPeriodic + MakeInvariant (the §6a imposed builds)

namespace qchem
{

std::vector<size_t> SiteDirectionReps(const rvec3vec_t& dirs, const std::vector<Matrix3D<double>>* stab)
{
    if (stab && stab->size()>1) return StabilizerOrbitReps(dirs, *stab, kMeshMatchTol);
    std::vector<size_t> rep(dirs.size());
    for (size_t j=0; j<rep.size(); j++) rep[j]=j;
    return rep;
}

std::vector<size_t> OrbitRepresentativePoints(const std::vector<size_t>& rep, size_t nRadial)
{
    const size_t nA=rep.size();
    std::vector<size_t> todo;
    for (size_t i=0; i<nRadial; i++)
        for (size_t j=0; j<nA; j++) if (rep[j]==j) todo.push_back(i*nA+j);
    return todo;
}

void CopyFromOrbitRepresentatives(const std::vector<size_t>& rep, size_t nRadial, rvec_t& w, std::vector<char>& keep)
{
    const size_t nA=rep.size();
    for (size_t i=0; i<nRadial; i++)
        for (size_t j=0; j<nA; j++)
            if (rep[j]!=j) { w[i*nA+j]=w[i*nA+rep[j]]; keep[i*nA+j]=keep[i*nA+rep[j]]; }
}

void RequireSiteBlocks(const qcMesh::Mesh& m, const char* who)
{
    if (m.NSites()>0) return;
    throw std::runtime_error(std::string(who)+": the atom-centred (Becke) mesh came out with NO site "
        "blocks.  Its per-centre partition is what makes an integrated site moment/charge possible, so a "
        "mesh without them silently disables that instrument -- some rebuild of the point list dropped "
        "MeshBuilder::BeginSite.");
}

const char* RadialName(qcMesh::RadialKind r)
{
    switch (r)
    {
        case qcMesh::RadialKind::MHL:    return "MHL";
        case qcMesh::RadialKind::Log:    return "Log";
        case qcMesh::RadialKind::Linear: return "Linear";
        case qcMesh::RadialKind::DE2:    return "DE2";
    }
    return "?";
}
const char* AngularName(qcMesh::AngularKind a)
{
    switch (a)
    {
        case qcMesh::AngularKind::Lebedev:       return "Lebedev";
        case qcMesh::AngularKind::GaussLegendre: return "GaussLegendre";
        case qcMesh::AngularKind::None:          return "none (radial-only)";
    }
    return "?";
}

} //namespace qchem
