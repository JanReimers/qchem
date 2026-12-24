// File: SCFAccelerator/GDMHistoryState.C  The GDM curvature history saves itself through the StateSink faces, and loads back.
//! \file SCFAccelerator/GDMHistoryState.C
//! \brief qchem.SCFAccelerator.GDMHistoryState: \c Save(const GDMHistory&, StateSink&) and \c LoadGDMHistory(const StateSource&).
//! \ingroup qcSCFAccelerator
//
// User ruling 2026-12-23 (OpenWork [G7], "Grid + small moves"): a restore keeps the L-BFGS history, so the state file carries it
// (qchem-state 2.1).  doc/StateSinkDesign.md: an object saves ITSELF through the abstract faces; the format (HDF5, memory) is a
// driver it never sees.  The caller opens the scope ("gdmHistory" at the state file's root, from SCFState's hook line) and hands it in.
//
// Layout, one level in from the scope handed in:
//   attrs model
//   blocks/<k>        attrs irrep, n, nocc, real; dataset frame (n x nocc, the block's scalar; absent for a passive block)
//   spaces/<j>        datasets blocks (int64), rho; pairs/<p>/s<i>, y<i> (the space's i-th block's tangent; absent when empty)
export module qchem.SCFAccelerator.GDMHistoryState;
export import qchem.SCFAccelerator;   // GDMHistory, BlockTangent
export import qchem.StateSink;        // StateSink, StateSource
import std.compat;

export namespace qchem::SCFAccelerators
{
//! Write \a gdm into \a sink (the scope the caller opened for it).
void Save(const GDMHistory& gdm, StateSink& sink);
//! Read a history \c Save wrote.  THROWS on a layout it cannot read: a space naming a block it does not hold, a tangent whose scalar
//! is not its block's (a real block's history never narrows a complex dataset), a dataset that is not a matrix.
GDMHistory LoadGDMHistory(const StateSource& src);
}
