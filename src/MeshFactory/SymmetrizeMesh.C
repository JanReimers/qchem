// File: MeshFactory/SymmetrizeMesh.C  Meshes with a symmetry: any mesh made invariant, and the angular rules of a site.
//! \file MeshFactory/SymmetrizeMesh.C
//! \brief Meshes with a symmetry: any mesh made invariant, and the angular rules of a site.
//! \ingroup qcMeshFactory
//
// It sits HERE, in qcMeshFactory, where Mesh, Symmetry and Structure meet without depending on a mesh themselves (user 2026-12-30: "give lane B
// the four-library arrangement as the target"): qcMesh is the quadrature, qcSymmetry the group theory, qcStructure the geometry, and the factory
// above the three is where quadrature meets group action.  Which points of a mesh go into each other, and the means over them, are qcSymmetry's
// (StructureSymmetry::RelatedPoints), and qcMesh::FoldedMesh pairs those with the mesh.
//
// The interface holds declarations only; every body (and the module-private helpers they call) is in Imp/SymmetrizeMesh.C (CLAUDE.md:
// bodies in Imp/).
export module qchem.MeshFactory.SymmetrizeMesh;
import std.compat;
export import qchem.Mesh;                            // qcMesh::Mesh
export import qchem.Outcome;                         // TryInvariantAngularMesh: no rule at a degree is a legitimate answer
export import qchem.Symmetry.StructureSymmetry;      // MakeInvariant's group

export namespace qchem
{

//! \brief Default coincidence tolerance for mesh-point matching, in FRACTIONAL coordinates (the torus
//! metric these routines work in), so it is cell-size independent by construction.
//!
//! Named once rather than repeated as a literal at each entry point: every routine here decides the SAME
//! question -- "are these two mesh points the same point?" -- so they must agree, and a reader should not
//! have to diff four default arguments to confirm that they do (R2.12).  1e-8 is far below any real mesh
//! spacing and far above the round-off of a fractional coordinate that has been through one W matrix.
inline constexpr double kMeshMatchTol = 1e-8;

//! \a m with every image that \a group gives its points, each weight shared out over the images (\c StructureSymmetry::WithAllImages): a mesh
//! with the symmetry.  Preserves \f$\sum w\f$ and the quadrature's polynomial exactness; the point count grows toward the group's order times
//! that of a generic mesh.  \a group is one of the cell with the vectors \a A.
qcMesh::Mesh MakeInvariant(const qcMesh::Mesh& m, const Matrix3D<double>& A, const Symmetry::StructureSymmetry& group, double tol=kMeshMatchTol);

//! \brief SITE-GROUP-INVARIANT angular quadrature of polynomial degree \a L (doc/SymmetryUpgradePlan.md
//! §6a W2 -- "the site group fixes both how many and which directions").  Directions = unions of
//! orbits of directions under the site ops, so the grid is op-invariant BY CONSTRUCTION with equal
//! weights within each orbit.  THE MIXED RULE (§6a W2 refinement): the candidate pool holds the
//! group's SPECIAL orbits first (op axes + mirror-plane directions -- the small Lebedev-like orbits),
//! filtered against \a avoid (the ATOM's actual bond directions -- only some special families are
//! poison, e.g. diamond T_d's bonded <111> tetrahedron, while <100>/<110>/the anti-bond tetrahedron
//! point between bonds and are safe), then generic Fibonacci-sphere seeds.  Orbit weights solve the
//! spherical-harmonic moment conditions \f$Q(\bar Y_{lm}) = \sqrt{4\pi}\,\delta_{l0}\,\delta_{m0},\
//! l\le L\f$ by NNLS (Lawson-Hanson, per-DIRECTION cost-biased column selection), which guarantees
//! nonnegative weights and picks a SPARSE orbit support -- plain least squares was measured to leave
//! a ~-5e-4 negative-weight floor at L=29 however many orbits were added.  Only the positive-weight
//! support is emitted; \f$\sum w = 4\pi\f$ (the \f$Y_{00}\f$ condition).  Deterministic.
//! \param ops   the site group as CARTESIAN orthogonal matrices (rotations + reflections; include E).
//!              Fractional \f$W\f$ ops convert via \f$A W A^{-1}\f$ upstream.
//! \param L     the polynomial exactness degree (GL-\a L quality class).
//! \param avoid unit directions (e.g. the atom's bonds) no quadrature point may lie on.
qcMesh::Mesh MakeInvariantAngularMesh(const std::vector<Matrix3D<double>>& ops, int L,
                                      const std::vector<rvec3_t>& avoid = {});
//! The same rule, or WHY there is none: a site group with no positive exact rule at \a L (the generic seed pool exhausted -- a low-symmetry
//! site at high L, MnO's 12-op site past 53, or ops orthogonal only to a deck's stated digits) is a LEGITIMATE answer, so it is the
//! Outcome's error.  \c MakeInvariantAngularMesh is this for a caller that DEMANDS the rule, and throws the reason.
Outcome<qcMesh::Mesh, std::string> TryInvariantAngularMesh(const std::vector<Matrix3D<double>>& ops, int L, const std::vector<rvec3_t>& avoid = {});

//! \brief EACH DIRECTION'S STABILIZER-ORBIT REPRESENTATIVE: the lowest direction index its site group maps it onto (lane S 2026-12-11).
//! The partition weight of an atom-centred point R_a + r d_j is invariant under the site's stabilizer (a symmetry of the structure fixing
//! R_a), so a representative site's build computes it once per (RadialSphere, orbit) and copies it to the orbit's other directions: |orbit| x
//! cheaper (NaF's O_h site: 15168 points in 446 orbits), and the weights and keep decisions are orbit-consistent BY CONSTRUCTION.  (A
//! build computing every point gets weights equal only to ROUNDOFF across an orbit, so a threshold can keep a point and drop its image;
//! lane B's 2026-12-08 closure of the keep set cured that after the fact, and was deleted 2026-12-12 once no build needed it.)  The copied
//! weight differs from the per-point one by roundoff only (BeckeMeshUT gates it on NaF's O_h Na and beta-MnO2's D_2h Mn).  The DIRECTIONS
//! are matched, on the unit sphere, so no radius reaches the match: matching POINTS at an absolute tolerance failed at the outer RadialSpheres
//! (a GaussLegendre direction's ~1e-16 roundoff is 1.05e-8 bohr on TeF6's (300, GL77, MHL m 3) outermost RadialSphere at 5.3e7 bohr; lane B 2026-12-09).
//! \param dirs the site's angular set (CARTESIAN unit vectors).
//! \param stab the stabilizer's Cartesian orthogonal matrices about the site (a GROUP, the identity included); an empty one is the identity.
//! \param tol  the match tolerance on the unit sphere: a direction with no image within it is a broken invariant, and throws.
//! \return rep[j] <= j for every direction j, with rep[rep[j]] == rep[j].
std::vector<size_t> StabilizerOrbitReps(const rvec3vec_t& dirs, const std::vector<Matrix3D<double>>& stab, double tol);

} // export namespace
