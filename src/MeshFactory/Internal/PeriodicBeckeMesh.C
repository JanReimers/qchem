// File: MeshFactory/Internal/PeriodicBeckeMesh.C  The atom-centred Becke mesh of a crystal's cell.
//! \file MeshFactory/Internal/PeriodicBeckeMesh.C
//! \brief The atom-centred Becke mesh of a crystal's cell.
//! \ingroup qcMeshFactory
export module qchem.MeshFactory.Internal.PeriodicBeckeMesh;
import std.compat;
import qchem.Mesh.Product;   // Mesh, AngularMesh
import qchem.Mesh.Recipe;    // MeshParams
import qchem.UnitCell;
import qchem.Matrix3D;
import qchem.MeshFactory.Internal.PartitionWeightMemo;

export namespace qchem
{

//! Minimum interplanar spacing d_i = 1/sqrt((M^-1)_ii): a point in cell n0 is at least s*dPlane from anything at Chebyshev cell distance > s
//! (s whole cell layers in between) -- the periodic partition's layer-tail floor (the mesh build and the site partition).
double MinInterplanarSpacing(const UnitCell& cell);

//! \brief The mesh, the partition weight in every point's weight.
//! \a angPerAtom (optional) = per-atom angular sets -- the §6a W2b SITE-ADAPTED path (rep atoms carry
//! site-group-invariant sets, partners the op-rotated copies; the ops-taking MakeMesh(UnitCell)
//! overload builds them).
//! Null = the historical shared single-orientation angular grid.
//! \a repOf (optional, with \a angPerAtom): per atom, its ORBIT REPRESENTATIVE (an atom index <= its own).  A member's angular
//! set is its representative's rotated by the op that maps one onto the other, point for point, and the Becke partition is
//! invariant under that space-group op -- so member point q carries EXACTLY the representative's weight and keep decision
//! (V1.22, anchor batch 2026-10-21).  Partitioned once per orbit: the mesh is orbit-consistent BY CONSTRUCTION (the eps-tail
//! drops used to be bit-different per member, so the caller post-filtered orbit-incomplete points) and ~|orbit| x cheaper.
//! \a stabOf (optional, with \a repOf): per atom, its stabilizer's Cartesian rotations about it (filled on representatives): the drop
//! is then computed once per stabilizer orbit and copied (StabilizerOrbitReps), so the representative's own points stay invariant.
//! \a kept (optional): the weights of radial nodes an earlier mesh over the same cell computed; read, and added to.
qcMesh::Mesh MakePeriodicBeckeMesh(const UnitCell& cell, const qcMesh::MeshParams& mp,
                                   const std::vector<qcMesh::AngularMesh>* angPerAtom = nullptr,
                                   const std::vector<size_t>* repOf = nullptr,
                                   const std::vector<std::vector<Matrix3D<double>>>* stabOf = nullptr,
                                   PartitionWeightMemo* kept = nullptr);

} //namespace qchem
