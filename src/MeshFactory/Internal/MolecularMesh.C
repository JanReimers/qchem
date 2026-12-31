// File: MeshFactory/Internal/MolecularMesh.C  The atom-centred Becke mesh of an atom or a molecule.
//! \file MeshFactory/Internal/MolecularMesh.C
//! \brief The atom-centred Becke mesh of an atom or a molecule.
//! \ingroup qcMeshFactory
export module qchem.MeshFactory.Internal.MolecularMesh;
import std.compat;
import qchem.Mesh.Product;   // Mesh, AngularMesh
import qchem.Mesh.Recipe;    // MeshParams
import qchem.Structure;
import qchem.Matrix3D;

export namespace qchem
{

//! \brief THE POINT-GROUP BUILD of the atom-centred mesh (V-FOLD-NEUTRAL step 1): what AtomCentredMesh needs to build a mesh invariant
//! under a molecule's ops.  \c frame rotates the ONE shared angular set (its columns are the frame axes in Cartesian coordinates);
//! \c repOf names each atom's orbit representative (an atom index <= its own) and \c edge the Cartesian op that maps the representative
//! onto it.  A member's points are its representative's, carried by that op POINT FOR POINT with the weight copied: the Becke partition
//! depends only on distances, so the op leaves it invariant, and copying makes the orbit's weights agree bit for bit (the solid's V1.22
//! lesson, where an independently built member dropped eps-borderline points differently).
struct MolecularOrbitBuild
{
    Matrix3D<double>              frame;
    std::vector<size_t>           repOf;
    std::vector<Matrix3D<double>> edge;
    std::vector<std::vector<Matrix3D<double>>> stab;   //!< per REPRESENTATIVE, its stabilizer's Cartesian rotations about it (one partition per stabilizer orbit)
};

//! \brief The Becke molecular integration mesh, which MakeMesh(Atom) and MakeMesh(Molecule) return.
//!
//! A. D. Becke, J. Chem. Phys. 88(4), 2547 (1988).  Cell function for atom i at point r:
//!   p_i(r) = prod_{j != i} s(mu_ij),   mu_ij = (|r-R_i| - |r-R_j|) / |R_i - R_j|,   s(mu) = 1/2(1 - f_k(mu)).
//! mu is bounded in [-1,1] for ANY nonzero separation (reverse triangle inequality); the only singularity is
//! exactly coincident atoms (R_ij = 0), where we set mu = 0 (so s = 1/2 -> a coincident dimer integrates to
//! the single-atom result).  Serves both Atom (natom==1: just the shifted product grid) and Molecule.
//! \a sym: null for the plain mesh.
qcMesh::Mesh AtomCentredMesh(const Structure& atoms, const qcMesh::MeshParams& mp, const MolecularOrbitBuild* sym=nullptr);

} //namespace qchem
