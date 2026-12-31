// File: MeshFactory/Internal/Imp/InvariantMolecularMesh.C  The build, and the check that every operation maps the mesh onto itself.
module qchem.MeshFactory.Internal.InvariantMolecularMesh;
import std.compat;
import qchem.Vector3D;       // norm(rvec3_t)
import qchem.NanMax;         // a NaN weight must not read as no spread
import qchem.Mesh.BeckePartition;   // BeckePartitionWeight / PeriodicBeckeWeight: the ONE partition (the build and its derivative)
import qchem.MeshFactory.SymmetrizeMesh; // MakeInvariantAngularMesh + FoldPointsPeriodic + MakeInvariant (the §6a imposed builds)
import qchem.Symmetry.Molecule.SymmetryAxes;  // a molecule's group on perpendicular axes, sharpened on its atoms
import qchem.Symmetry.Lattice_3D.Fold;   // PointIndex (an angular rule's directions under the group)
import qchem.Reporting;      // the meshes' fields, one level into the caller's report scope (inert when no run is open)
import qchem.Timing;      // the timing ledger
import qchem.MeshFactory.Maker;   // kMeshGeometryTol
import qchem.MeshFactory.Internal.AtomCentred;
import qchem.MeshFactory.Internal.MolecularMesh;

namespace qchem
{

namespace {
//! The nearest point of \a pts within \a tol of \a r, or -1: \c Symmetry::Lattice_3D::PointIndex (a sparse bucket grid; the fold's matcher)
//! on a copy of the points.  It was a sorted-by-x window search, which scans the whole slab |x - x_r| <= tol: an invariant mesh's mirror
//! planes put thousands of points at one x (SF₆: as slow as the fold itself, on every mesh-pilot round).
class EuclideanIndex
{
public:
    EuclideanIndex(const rvec3vec_t& pts, double tol) : itsPts(Copy(pts)), itsIndex(itsPts, tol) {}
    long Find(const rvec3_t& r) const {return itsIndex.Find(r);}
private:
    //! An element loop: a Blaze iterator has no op== std's range constructor can see (CLAUDE.md, the Blaze exceptions).
    static std::vector<rvec3_t> Copy(const rvec3vec_t& pts) {std::vector<rvec3_t> v(pts.size()); for (size_t i=0;i<pts.size();i++) v[i]=pts[i]; return v;}
    std::vector<rvec3_t>                  itsPts;   //!< declared before the index, which holds it by reference
    Symmetry::Lattice_3D::PointIndex      itsIndex;
};

} //anon

InvariantMolecularBuild InvariantMolecularMesh(const Molecule& mol, const qcMesh::MeshParams& mp, const Symmetry::StructureSymmetry& group, const Symmetry::StructureSymmetry& density)
{
    // The molecular cost census (2026-12-05): a fifth of an H2O LDA pilot run (each candidate rung's mesh), and no bucket named it.
    qchem::report::Timed timed("setup: molecular XC mesh build (invariant points + the image check)");
    if (mp.angular==qcMesh::AngularKind::None)
        throw std::invalid_argument("MakeMesh(Molecule, group): the radial-only set exists only on an atom (doc/Pins.md pin 30)");

    // THE GEOMETRY IS THE MAKER'S (V-MESH-FACTORY): the group's operations are exact only to its search, and are taken again from these atoms.
    std::vector<Symmetry::Molecule::SymPoint> pts;
    for (const Site& s : mol.Sites()) pts.push_back({s.Z, s.R});
    const auto found=Symmetry::Molecule::SymmetryAxes::Detect(pts, group);
    if (!found)
        throw std::invalid_argument("MakeMesh(Molecule, "+std::to_string(group.NumOps())+" ops): a mesh invariant under this group is not built: "+found.Error()
                                    +".  The molecular mesh is built for groups of D2h type, the abelian subgroup the SALC blocking uses "
                                    "(OOD-SOLID V-FOLD-NEUTRAL; the full point group is its follow-up)");
    const Symmetry::Molecule::SymmetryAxes&      axes =*found;
    const Symmetry::SymmetryRelatedAtoms&        atoms=*axes.Symmetry();
    const rvec3_t                                centre=Symmetry::Molecule::Centroid(pts);
    MolecularOrbitBuild sym;
    sym.frame=axes.Axes();

    if (mp.angRot!=0.0)
        throw std::invalid_argument("MakeMesh(Molecule, group): the angular rule is stated ROTATED (angRot "+std::to_string(mp.angRot)+" rad), an "
                                    "orientation of its own that the group's frame would undo -- an invariant mesh is built from an unrotated "
                                    "rule (the molecule's setup keeps a rotated one in the lab frame, policy row MeshSymmetry)");
    // The angular set, oriented, must carry every op (as the frame's sign matrix).  Lebedev always does; a GaussLegendre product set
    // carries a frame reflection only when its azimuthal nodes are symmetric -- REFUSED by name, before any point is built.
    {
        const qcMesh::AngularMesh a=qcMesh::MakeAngular(mp);
        EuclideanIndex index(a.Dirs(), 1e-10);
        for (size_t k=0; k<group.NumOps(); k++)
        {
            for (size_t i=0; i<a.size(); i++)
            {
                const long j=index.Find(axes.Signs(k)*a.Dirs()[i]);
                if (j<0 || std::abs(a.W()[size_t(j)]-a.W()[i])>1e-12*std::abs(a.W()[i]))
                    throw std::invalid_argument(std::string("MakeMesh(Molecule, group): the ")+AngularName(mp.angular)+" angular rule of degree "
                                                +std::to_string(mp.angularDegree)+" ("+std::to_string(a.size())+" directions) does not carry the "
                                                "molecule's point group (op "+std::to_string(k)+": a reflection of the group's frame) -- To fix "
                                                "this, please state a Lebedev rule of degree 9 or more, each of which carries every op of D2h type "
                                                "(the 24- and 30-direction rules, degrees 7 and 8, do not)");
            }
        }
    }

    // The ATOM ORBITS and the edge op onto each member.  The geometry must carry the ops to the mesh match tolerance (a tenth of it, so the
    // carried points stay within it): a deck symmetric only to the detection tolerance (1e-4) cannot have an invariant mesh.
    const size_t natom=mol.GetNumAtoms();
    if (!(axes.LargestMiss()<=kMeshGeometryTol))
    {
        std::ostringstream o; o << std::scientific << std::setprecision(1) << axes.LargestMiss() << " bohr, and it needs " << kMeshGeometryTol;
        throw std::invalid_argument("MakeMesh(Molecule, group): the geometry does not carry this point group to the precision an invariant mesh needs: "
                                    "an atom misses its image by "+o.str());
    }
    std::vector<rvec3_t> Rv; std::vector<int> Z;
    for (const auto& p : pts) { Rv.push_back(p.r); Z.push_back(p.species); }
    sym.stab.assign(natom, {});
    for (size_t a=0; a<natom; a++)
    {
        sym.repOf.push_back(atoms.RepresentativeOf(a));
        sym.edge .push_back(atoms.RotationFromRepresentative(a));
        if (atoms.RepresentativeOf(a)==a) sym.stab[a]=atoms.RotationsAbout(a);
    }

    qcMesh::Mesh m=AtomCentredMesh(mol, mp, &sym);
    RequireSiteBlocks(m, "MakeMesh(Molecule, group)");

    // VERIFIED, not assumed: every op maps the mesh onto itself, weight for weight.  The members are carried copies (bit-equal); what this
    // checks is each representative's own stabilizer (an atom on a mirror, at the centre), whose image points carry INDEPENDENTLY computed
    // partition weights.  Those agree to ROUNDOFF, and roundoff here grows with the distance: the Becke cell variable is a difference of two
    // distances to the point over the atoms' separation, so at distance r from the nuclei it carries ~eps r / R_min, and the cell polynomial
    // amplifies that.  Measured: ~3e-14 relative near the nuclei (MolecularPointGroupMesh tests), 9e-9 on water's outermost RadialSphere
    // at r = 1e6 bohr (DZVP_H2O.LDA_eqRotated, 2026-11-23), i.e. ~1.7e-14 per unit of r / R_min.  So the spread is NORMALIZED
    // by max(1, r / R_min) before it is judged: a wrong frame or a mismatched edge op gives O(1) spreads at every r; past 1e-10 normalized
    // it is a broken invariant, not roundoff.  The normalized spread is reported.
    // The spread is that of the PARTITION, |ΔP| = |Δw| / (w_q), not |Δw| / w (lane H 2026-11-24): P ∈ [0,1] is what carries absolute
    // roundoff, and a point deep in another atom's cell has P down to 1e-26, whose RELATIVE roundoff is not bounded by anything.  Measured on
    // SF₆'s pilot-raised meshes (to 726k points): |Δw|/w reached 1.2e-10 normalized at P ~ 1e-15 and threw on a correct mesh; at P ~ 1 it
    // stays at the 1e-16..1e-14 above.  The template weight w_q = w / P, with P recomputed by the build's own qcMesh::BeckePartitionWeight.
    double rMin=std::numeric_limits<double>::infinity();
    for (size_t a=0; a<natom; a++)
        for (size_t b=a+1; b<natom; b++) rMin=std::min(rMin, norm(Rv[a]-Rv[b]));
    if (!std::isfinite(rMin)) rMin=1.0;
    // THE IMAGE IS MATCHED RADIUS-RELATIVE, on a copy of the mesh radially COMPRESSED about the centre: x -> c + x^ g(|x|), g(r) = r up to
    // R_min and R_min (1 + ln(r / R_min)) beyond.  An op about the centre preserves |x|, so it commutes with the compression: the compressed
    // mesh is invariant exactly when the mesh is.  A computed point's roundoff grows like eps |x|, and an absolute match does not survive the
    // outer RadialSpheres: an MHL m 3, nR 300 map puts its last RadialSphere at 5.3e7 bohr, where a GaussLegendre direction's ~1e-16 is 1.05e-8 bohr, so
    // TeF6's (300, GL77) mesh threw "no image" at a 1e-8 bohr match (lane B 2026-12-09).  The compression scales an error at radius r by at
    // most g(r) / r (tangentially; radially by g'(r) = R_min / r <= g(r) / r), i.e. to ~eps R_min (1 + ln(r / R_min)) at any radius, while
    // two DISTINCT points stay apart: by g(r) dTheta >= R_min dTheta in angle, and by R_min dr / r between RadialSpheres (dr / r >= 4m / (nR + 1)
    // for an MHL map: dr / r ~ m dx / (x (1 - x)), dx = 1 / (nR + 1)).  Inside R_min nothing changes.
    const auto compress=[&](const rvec3_t& p)
    {
        const rvec3_t x=p-centre;
        const double  r=norm(x);
        return r<=rMin ? p : rvec3_t(centre+x*(rMin*(1.0+std::log(r/rMin))/r));
    };
    std::vector<rvec3_t> compressed(m.size());
    for (size_t i=0; i<m.size(); i++) compressed[i]=compress(m.Points()[i]);
    auto points=[&]{ qchem::report::Timed foldTimed("setup: XC mesh orbit fold (FoldMesh)");
                     return axes.Symmetry()->RelatedPoints(compressed, kMeshMatchTol); }();
    if (!points) throw std::logic_error("MakeMesh(Molecule, group): the built mesh is not invariant: "+points.Error().message);
    double spread=0.0;
    {
        const rvec_t& w=m.Weights();
        const std::shared_ptr<const qcMesh::CellPartition> part=qcMesh::MakeCellPartition(mp.partition, mp.beckeOrder, Z);   // the build's
        std::vector<double> P(m.size(), 0.0);   // at the representatives
        for (size_t a=0; a<m.NSites(); a++)
            for (size_t i=m.SiteBegin(a); i<m.SiteEnd(a); i++)
                if ((*points)->RepresentativeOf(i)==i) P[i]=part->Weight(Rv, a, m.Points()[i]);
        for (size_t i=0; i<m.size(); i++)   // no weight is zero: the symmetric build drops those points
        {
            const size_t r=(*points)->RepresentativeOf(i);
            spread=NanMax(spread, std::abs(w[i]-w[r])*P[r]/std::abs(w[r])/std::max(1.0, norm(m.Points()[r]-centre)/rMin));   // |ΔP| = |Δw| / w_q, w_q = w / P
        }
    }
    if (!(spread<=1e-10))
    {
        std::ostringstream o; o << std::scientific << spread;
        throw std::logic_error("MakeMesh(Molecule, group): the weights differ across an orbit by "+o.str()+" relative (per unit of r / R_min) "
                               "-- not roundoff");
    }
    qchem::report::Set("orbitWeightSpread", spread);
    {
        std::ostringstream fs;
        fs << std::setprecision(6);
        for (size_t i=0; i<3; i++) fs << (i>0 ? "; " : "") << sym.frame(i,0) << ' ' << sym.frame(i,1) << ' ' << sym.frame(i,2);
        qchem::report::Set("pointGroupOps", (long)group.NumOps());
        qchem::report::Set("frame", fs.str());   // rows of the matrix whose columns are the frame axes
    }
    if (density.SameOperations(group)) return {std::move(m), points.TakeValue(), axes.Symmetry()};
    const auto part=Symmetry::Molecule::SymmetryAxes::Detect(pts, density);
    if (!part) throw std::invalid_argument("MakeFoldedMesh(Molecule): the density's group: "+part.Error());
    auto sorted=part->Symmetry()->RelatedPoints(compressed, kMeshMatchTol);
    if (!sorted) throw std::invalid_argument("MakeFoldedMesh(Molecule): the density's group is no part of the mesh's: "+sorted.Error().message);
    return {std::move(m), sorted.TakeValue(), part->Symmetry()};
}

} //namespace qchem
