// File: MeshFactory/Internal/InvariantMolecularMesh.C  A molecular mesh with the symmetry of a point group of D2h type.
//! \file MeshFactory/Internal/InvariantMolecularMesh.C
//! \brief A molecular mesh with the symmetry of a point group of D2h type.
//! \ingroup qcMeshFactory
export module qchem.MeshFactory.Internal.InvariantMolecularMesh;
import std.compat;
import qchem.Mesh.Product;   // Mesh, AngularMesh
import qchem.Mesh.Recipe;    // MeshParams
import qchem.Structure;
import qchem.Symmetry.StructureSymmetry;

export namespace qchem
{

//! The invariant molecular mesh with what its invariance check found: its points under the group.
struct InvariantMolecularBuild
{
    qcMesh::Mesh                   mesh;
    std::shared_ptr<const Symmetry::SymmetryRelatedPoints> points;   //!< its points under the density's group
    std::shared_ptr<const Symmetry::SymmetryRelatedAtoms>  atoms;    //!< the atoms (one site block each) under them
};

//! \brief The mesh of a molecule, invariant under a group (OOD-SOLID V-FOLD-NEUTRAL step 1; user ruling 2026-11-23, D1-D3 of lane H's design note)
//! A molecule's group is taken again from the MAKER's own atoms (Symmetry::Molecule::SymmetryAxes): its rotations act about their
//! CENTROID, the unweighted mean of the sites -- so a group resolved at one geometry never places the ops of
//! another (V-MESH-FACTORY's rule: the maker owns the geometry).  The group handled is of D2H TYPE: every op an
//! orthogonal involution diagonal in one common frame (the abelian subgroup the SALC blocking uses, Symmetry::Molecule::BuildAbelianGroup).
//! In that frame the one shared Lebedev set is invariant under every such op (a Lebedev rule is octahedrally invariant in its own frame),
//! so the mesh is invariant with NO new rule and no site adaptation; a group beyond D2h type (a C3, a C6) is refused by name -- the full
//! point group is the follow-up the design note lists, through the site-adapted builder the solid uses.
//! \a density: the group its points are sorted by in the answer, \a group or a part of it.
InvariantMolecularBuild InvariantMolecularMesh(const Molecule& mol, const qcMesh::MeshParams& mp, const Symmetry::StructureSymmetry& group, const Symmetry::StructureSymmetry& density);

} //namespace qchem
