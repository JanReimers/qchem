// File: MeshFactory/Internal/MeshPlaneWaveOrtho.C  How orthogonal plane waves are under a cell mesh's quadrature: a diagnostic.
//! \file MeshFactory/Internal/MeshPlaneWaveOrtho.C
//! \brief How orthogonal plane waves are under a cell mesh's quadrature: a diagnostic.
//! \ingroup qcMeshFactory
export module qchem.MeshFactory.Internal.MeshPlaneWaveOrtho;
import std.compat;
import qchem.Mesh;
import qchem.UnitCell;

export namespace qchem
{

//! \brief GPW_MESH_ORTHO=M: HOW ORTHOGONAL ARE PLANE WAVES UNDER THIS MESH'S QUADRATURE?
//!
//! WHY IT IS ONE FUNCTION AND NOT A MATRIX.  The discrete overlap of two plane waves on a mesh,
//! \f$S_{GG'}=\sum_g w_g e^{i(G'-G)\cdot r_g}\f$, depends only on the DIFFERENCE, so the whole
//! non-orthogonality is one scalar function \f$T(\Delta G)\f$ over the difference set -- O(npts) per
//! \f$\Delta G\f$, with no \f$N_G^2\f$ object anywhere.  \f$T(\Delta G)/\Omega\f$ IS the mesh's
//! quadrature error for a plane wave of wavevector \f$\Delta G\f$, and \f$T(0)/\Omega=1\f$ exactly by
//! construction -- a free correctness check on the census itself.
//!
//! WHAT IT IS FOR.  A plane-wave \c VxcFit on a Becke grid is asserted out (item I3 in Hamiltonians.C) and
//! the projection \f$\langle c_G|v_{xc}\rangle=\sum_g w_g v_{xc}(r_g)e^{-iG\cdot r_g}\f$ is a perfectly
//! ordinary real-space quadrature that takes any mesh (user, 2026-08-22) -- but on a UNIFORM raster the
//! plane waves are DISCRETELY ORTHOGONAL, so the fit is a projection with no metric, while on any other
//! mesh it becomes a genuine fit with an overlap to invert.  This measures how far from orthogonal.
//!
//! THE EXPECTATION, so the measurement can refute it: a Becke mesh is built for the OPPOSITE integrand --
//! dense RadialSpheres at the nuclei, sparse in the interstitial, tuned for sharp atom-centred cusps.  A
//! plane wave has uniform amplitude everywhere and oscillates fastest exactly where the mesh is thinnest,
//! and through a RadialSphere it is an ANGULAR oscillation -- so the error should be ~0 at small
//! \f$|\Delta G|\f$ (a near-constant integrand) and degrade once \f$|\Delta G|\f$ outruns the Lebedev
//! order.  Reported binned in \f$|\Delta G|\f$ so the onset is visible rather than averaged away.
void ReportMeshPlaneWaveOrtho(const UnitCell& cell, const qcMesh::Mesh& mesh);

} //namespace qchem
