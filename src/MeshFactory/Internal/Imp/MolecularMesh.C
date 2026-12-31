// File: MeshFactory/Internal/Imp/MolecularMesh.C  The build of the molecular mesh, and the derivative of its weights.
module;
#include <cassert>
module qchem.MeshFactory.Internal.MolecularMesh;
import std.compat;
import qchem.Mesh.Builder;   // MeshBuilder (efficient incremental accumulation)
import qchem.Mesh.BeckePartition;   // BeckePartitionWeight / PeriodicBeckeWeight: the ONE partition (the build and its derivative)
import qchem.Symmetry.Group; // Symmetry::Frame, TrivialGroup, kAdmissionTolerance (what each mesh forces, pin 30)
import qchem.Reporting;      // the meshes' fields, one level into the caller's report scope (inert when no run is open)
import qchem.Timing;      // the timing ledger
import qchem.MeshFactory.Maker;   // Forces: what the point set forces
import qchem.MeshFactory.Internal.AtomCentred;

namespace qchem
{

// A STATED uniform cell mesh is refused: it would impose a translation group this structure lacks (a representation may not
// impose a symmetry the structure lacks -- UTHamiltonian VxcProductSpace).  \c Auto and \c Becke both mean the atom-centred mesh.
// Until 2026-10-31 \c cellKind was ignored here, so a uniform request ran Becke silently.
static void RefuseCellMesh(const qcMesh::MeshParams& mp, const char* what)
{
    if (mp.cellKind==qcMesh::UnitCellKind::Uniform)
        throw std::invalid_argument(std::string(what)+": a uniform CELL mesh imposes a translation group; this structure has none "
                                    "(point-group symmetry only) -- To fix this, please state cellKind Becke or Auto -- the atom-centred mesh.");
}

static void ReportMolecularMesh(size_t natom, const qcMesh::MeshParams& mp, const qcMesh::CellPartition* part, size_t nDirs, size_t total, size_t kept)
{
    namespace rpt=qchem::report;
    rpt::Set("kind", "Becke"); rpt::Set("natom", (long)natom); rpt::Set("radial", RadialName(mp.radial));
    rpt::Set("nRadial", mp.nRadial); if (mp.radial==qcMesh::RadialKind::DE2) { rpt::Set("de2_alpha", mp.de2_alpha); rpt::Set("de2_rMax", mp.de2_rMax); } else rpt::Set("mhl_alpha", mp.mhl_alpha); rpt::Set("angular", AngularName(mp.angular));
    rpt::Set("L", mp.angularDegree); rpt::Set("nDirs", (long)nDirs); rpt::Set("beckeOrder", mp.beckeOrder); rpt::Set("partition", part ? part->Name() : std::string("none (one site)"));
    rpt::Set("points", (long)kept); rpt::Set("dropped", (long)(total-kept));
}

//! \brief THE MOLECULAR BECKE MESH's WEIGHT RESPONSE (qcMesh::MeshWeightResponse; lane B 2026-11-22, the molecular twin of the periodic
//! one in UnitCell.C).  Installed by AtomCentredMesh (MakeMesh for an Atom or a Molecule), which alone knows how the weights were made: each kept point g of site a carries
//! w_g = w_q W_a(R_a + u_g), w_q its template weight, W_a the Becke partition (qcMesh::BeckePartitionWeight, order k).  For f held per point,
//! d(Σ_g f_g w_g)/dR_D = Σ_g f_g w_q dW_a/dR_D, the point riding its owner (qcMesh::BeckePartitionGradient, which sums to zero over D), and
//! the virial Σ_D (d/dR_D) ⊗ R_D.  ONE home for the partition: the build and this derivative call the same leaf.  A consumer is any term
//! whose energy is Σ_g w_g f_g on this mesh at fixed f: the δ XC energy (f = e_xc), and the outer quadrature of a δ Hartree.
class MolecularBeckeResponse : public qcMesh::MeshWeightResponse
{
public:
    MolecularBeckeResponse(std::vector<rvec3_t> R, std::shared_ptr<const qcMesh::CellPartition> part) : itsR(std::move(R)), itsPart(std::move(part)) {}
    Result Pullback(const qcMesh::Mesh& m, const rvec_t& f) const override;
private:
    std::vector<rvec3_t> itsR;
    std::shared_ptr<const qcMesh::CellPartition> itsPart;   //!< the build's partition
};

MolecularBeckeResponse::Result MolecularBeckeResponse::Pullback(const qcMesh::Mesh& m, const rvec_t& f) const
{
    const size_t natom=itsR.size();
    if (f.size()!=m.size()) throw std::invalid_argument("MolecularBeckeResponse: the field is "+std::to_string(f.size())+" for "+std::to_string(m.size())+" points");
    if (m.OwnerOffsets().size()!=m.size() || m.NSites()!=natom)
        throw std::logic_error("MolecularBeckeResponse: the mesh carries no owner offsets or not one site block per atom");
    qchem::report::Timed timed("force: becke weight response");
    Result out{rvec3vec_t(natom, rvec3_t(0,0,0)), rmat3_t(0,0,0, 0,0,0, 0,0,0)};
    if (natom==1) return out;   // one atom: W = 1 everywhere, no response
    const rvec3vec_t& U=m.OwnerOffsets();
    const rvec_t& W=m.Weights();
    for (size_t a=0; a<natom; a++)
        for (size_t g=m.SiteBegin(a); g<m.SiteEnd(a); g++)
        {
            if (f[g]==0.0) continue;
            const rvec3_t r=itsR[a]+U[g];
            const double wP=itsPart->Weight(itsR, a, r);
            // THE PLATEAUS (as the periodic response; measured there 2026-11-19): where W is 1 or 0 to 1e-14 its derivative is of that order.
            if (wP>1.0-1e-14 || wP<1e-14) continue;
            const double s=f[g]*W[g]/wP;   // f_g w_q
            const std::vector<rvec3_t> dW=itsPart->WeightGradient(itsR, a, r);
            for (size_t D=0; D<natom; D++) out.gradient[D]+=s*dW[D];
        }
    for (size_t D=0; D<natom; D++)
    {
        const double gg[3]={out.gradient[D].x, out.gradient[D].y, out.gradient[D].z}, xx[3]={itsR[D].x, itsR[D].y, itsR[D].z};
        for (int x=0;x<3;x++) for (int y=0;y<3;y++) out.virial(x,y)+=gg[x]*xx[y];
    }
    return out;
}

qcMesh::Mesh AtomCentredMesh(const Structure& atoms, const qcMesh::MeshParams& mp, const MolecularOrbitBuild* sym)
{
    RefuseCellMesh(mp, "the atom-centred (molecule / atom) mesh");
    // WHAT THIS MESH FORCES, from the one descriptor (qcMesh::Forces; doc/Pins.md pin 30, Group face step 3b) in the structure's own frame
    // (its group's: an atom offers its site, a molecule's finite point group offers no centre).  Only the radial-only set (angular none)
    // forces anything, O(3) about the one centre, so it exists only on the atom: elsewhere a CONSTRUCTION REFUSAL, the descriptor's reason.
    Symmetry::GroupPtr forced=Symmetry::TrivialGroup();
    if (mp.angular==qcMesh::AngularKind::None)
    {
        const auto H=qcMesh::Forces(mp, atoms.MakeSymmetry(Symmetry::kAdmissionTolerance)->MakeFrame());
        if (!H) throw std::invalid_argument("the atom-centred mesh: "+H.Error()+" (doc/Pins.md pin 30)");
        forced=H.Value();
    }
    const int beckeOrder=mp.beckeOrder;
    assert(beckeOrder>=0);
    size_t natom=atoms.GetNumAtoms();

    std::vector<rvec3_t> R(natom);
    std::vector<int>     Z(natom);
    for (size_t i=0; i<natom; i++) { R[i]=atoms.Sites()[i].R; Z[i]=atoms.Sites()[i].Z; }
    // ONE partition object (the recipe's): the build and its weight response.  One atom has no partition (its weight is 1): none is
    // built, so an atom never needs a size adjustment's radius.
    const std::shared_ptr<const qcMesh::CellPartition> part= natom>1 ? qcMesh::MakeCellPartition(mp.partition, beckeOrder, Z) : nullptr;

    qcMesh::RadialMesh  rad=qcMesh::MakeRadial(mp);   // one single-center template reused (ShiftOrigin per atom)
    qcMesh::AngularMesh ang=qcMesh::MakeAngular(mp);
    if (sym)   // the shared set, rotated into the point group's frame: invariant under every op of D2h type there (Lebedev is Oh-invariant)
    {
        rvec3vec_t d(ang.size());
        for (size_t i=0; i<ang.size(); i++) d[i]=sym->frame*ang.Dirs()[i];
        ang=qcMesh::AngularMesh(std::move(d), ang.W());
    }

    // The representatives' kept points (owner offset u, weight), for their orbit members to copy: filled only on the symmetric build.
    std::vector<std::vector<std::pair<rvec3_t,double>>> kept(sym ? natom : 0);
    qcMesh::MeshBuilder out;
    for (size_t ia=0; ia<natom; ia++)
    {
        out.BeginSite();   // one block per atom, in atom order (SiteIntegrals, the radial Poisson operator)
        if (sym && sym->repOf[ia]!=ia)   // an orbit member: its representative's points, carried by the edge op (the rep comes first)
        {
            const Matrix3D<double>& W=sym->edge[ia];
            for (const auto& [u, w] : kept[sym->repOf[ia]])
            {
                const rvec3_t uu=W*u;
                out.Append(R[ia]+uu, w, uu);
            }
            continue;
        }
        qcMesh::Mesh am=qcMesh::ProductMesh(rad,ang);
        am.ShiftOrigin(R[ia]);
        const rvec3vec_t& pts=am.Points();
        const rvec_t&     wts=am.Weights();
        const size_t      nq =am.size();
        rvec_t            P(nq, 0.0);
        std::vector<char> keep(nq, 0);
        // One partition per (RadialSphere, stabilizer orbit), copied to the orbit (the periodic build's twin; qchem::StabilizerOrbitReps).
        const std::vector<size_t> rep=SiteDirectionReps(ang.Dirs(), sym ? &sym->stab[ia] : nullptr);
        for (size_t q : OrbitRepresentativePoints(rep, rad.size()))
        {
            // The symmetric build drops ZERO-WEIGHT points: a radial node at r = 0 stacks one per direction on the nucleus, and coincident
            // points make the orbit fold ambiguous (one point would join two orbits).  They integrate nothing, so nothing else changes.
            if (sym && wts[q]==0.0) continue;
            // ONE home for the partition weight: the force's grid response differentiates exactly this (qchem.Mesh.BeckePartition)
            P[q]= natom==1 ? 1.0 : part->Weight(R, ia, pts[q]);
            keep[q]= P[q]>=kNegligiblePartitionWeight;
        }
        CopyFromOrbitRepresentatives(rep, rad.size(), P, keep);
        for (size_t q=0; q<nq; q++)
        {
            if (!keep[q]) continue;
            const rvec3_t& r=pts[q];
            out.Append(r, wts[q]*P[q], r-R[ia]);   // the owner offset: the point rides its atom (the weight response)
            if (sym) kept[ia].push_back({r-R[ia], wts[q]*P[q]});
        }
    }
    qcMesh::Mesh mesh=out.take();
    mesh.InstallWeightResponse(std::make_shared<MolecularBeckeResponse>(R, part));   // its weights' derivative (the XC grid response)
    mesh.InstallForces(forced);
    ReportMolecularMesh(natom, mp, part.get(), ang.size(), rad.size()*ang.size()*natom, mesh.size());
    return mesh;
}

} //namespace qchem
