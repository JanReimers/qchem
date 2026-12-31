// File: MeshFactory/Internal/AtomCentred.C  What the periodic and the molecular build of an atom-centred mesh share.
//! \file MeshFactory/Internal/AtomCentred.C
//! \brief What the periodic and the molecular build of an atom-centred mesh share.
//! \ingroup qcMeshFactory
export module qchem.MeshFactory.Internal.AtomCentred;
import std.compat;
import qchem.Mesh.Product;   // Mesh, AngularMesh
import qchem.Mesh.Recipe;    // MeshParams
import qchem.Matrix3D;

export namespace qchem
{

//! \brief A point whose PARTITION weight is below this is dropped from an atom-centred mesh.  Not a calibration and not a screen of the
//! integral (such a point carries at most 1e-15 of its template weight): a SYMMETRY requirement.  A cell function near zero is
//! \f$s=\tfrac12(1-f)\f$ with \f$f\f$ rounding to 1: EXACTLY 0 at one point and \f$2^{-54}\approx5.6\times10^{-17}\f$ at its image
//! under a group op.  Dropping on w <= 0 kept the image and not the point, and the invariant molecular mesh threw "point has no image"
//! (lane B 2026-12-08, the partition table: N2 and TeF6 under SSF; measured P = 5.551115e-17 against 0).  So the threshold sits above that
//! roundoff floor (every other factor is <= 1, so the noise is at most \f$2^{-54}\f$), and far below anything that integrates.
inline constexpr double kNegligiblePartitionWeight=1e-15;

// The partition, and so the drop, is decided ONCE PER STABILIZER ORBIT on a representative site and copied to the orbit (qchem::StabilizerOrbitReps,
// lane S 2026-12-11; it replaced lane B's closure of the keep set, deleted 2026-12-12): a threshold applied to independently
// computed weights splits an orbit whose images carry roundoff-different weights.

//! Each direction's stabilizer-orbit representative on a site (qchem::StabilizerOrbitReps), or itself when there is no stabilizer.
std::vector<size_t> SiteDirectionReps(const rvec3vec_t& dirs, const std::vector<Matrix3D<double>>* stab);
//! The template points whose partition weight a site's build COMPUTES: one per (RadialSphere, orbit of directions), the orbit's representative.
//! The template is ProductMesh's, point q = i nA + j (RadialSphere i, direction j, radial-major).  Ascending, so a serial build keeps index order.
std::vector<size_t> OrbitRepresentativePoints(const std::vector<size_t>& rep, size_t nRadial);
//! The rest of each orbit: its representative's partition weight and keep decision, direction for direction.
void CopyFromOrbitRepresentatives(const std::vector<size_t>& rep, size_t nRadial, rvec_t& w, std::vector<char>& keep);

//! \brief An ATOM-CENTRED mesh must carry one site block per centre -- checked LIVE, not by \c assert.
//!
//! The Becke build's whole point is that each point belongs to a named centre and its weight already
//! carries that centre's partition \f$w_A\f$, which is what makes \f$\int w_A f\f$ a real atomic
//! integral (doc/OpenWork.md Step 0a).  A path that rebuilds the mesh and forgets to reopen the blocks
//! does not FAIL -- \c qcMesh::SiteIntegrals is simply never reached and the site-moment instrument
//! prints nothing.  That happened, in Release, on every imposed run, for as long as the invariant-mesh
//! filter walked orbits instead of sites; the \c assert that should have caught it is compiled out under
//! NDEBUG.  So this throws: a silently missing instrument is worse than a stopped run.
void RequireSiteBlocks(const qcMesh::Mesh& m, const char* who);

//! \brief The names in a mesh's report.  THE MESH REPORTS ITSELF as it is built (OpenWork §3 "A molecule's mesh never reports itself", 2026-11-02), ONE LEVEL IN:
//! the CALLER opens a report::Scope naming itself (the XC quadrature, a PP term, the auxiliary fit, the residual measure ...)
//! and this builder writes cursor-relative fields there -- the periodic builder's field names (PeriodicBeckeMesh), never a key or a
//! path of its own (user ruling: the caller sets the context, the callee reports one level in).  Inert outside a run.
const char* RadialName (qcMesh::RadialKind);
const char* AngularName(qcMesh::AngularKind);

} //namespace qchem
