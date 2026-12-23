// File: Calculation/StateDensity.C  The density on a run's blocks, from a blocked D: every kind's one builder.
//! \file Calculation/StateDensity.C
//! \brief The density on a run's blocks, from a blocked D: every kind's one builder.
//! \ingroup qchem
//
// WHY A MODULE OF ITS OWN (lane B 2026-12-17, the controller's two checks on V-FACADE-HOIST (1)): the builder needs the density stack
// (tBlocked_CD, DensityMaker), which qchem.SCFState does not import.  Adding it there was safe for the dependency direction (nothing in
// the density stack imports SCFState) but an edit of SCFState's interface recompiles 92 translation units; here only the three
// implementation units that build a density from a D import it (the atom's, the molecule's and the solid state's Imp), so an extension
// costs a handful.
export module qchem.StateDensity;
import std.compat;
import qchem.Types;
import qchem.SCFState;                        // StateBlock (the run's blocks), BlockedMatrix (the D)
import qchem.Blocked_CD;                      // tBlocked_CD (the answer)
import qchem.ChargeDensity.Factory;           // DensityMaker (the run's rho route)
import qchem.Symmetry.StarGroup;              // StarGroup (the density group)

export namespace qchem
{

//! \brief THE DENSITY ON A RUN'S BLOCKS, every kind (V-FACADE-HOIST (1), lane B 2026-12-17: the molecule's carry, the atom's restore and
//! the solid's restore were three copies of this loop): each of \a blocks made a block density from its D in \a D (the map of the block's
//! own scalar), on the block's basis and the run's overlap, by the run's \a maker, keyed by the block's \c Irrep, the whole under the
//! density group \a group (null: none).  A real-typed answer (\a T = double) holds real blocks only.  THROWS (a broken invariant: the
//! fingerprint and \c CheckedBlockedDensity judged the blocks) when \a D lacks a block, holds it at another size or scalar, or holds
//! blocks the run has not; \a who names the caller in the message.
template <class T> std::unique_ptr<ChargeDensity::tBlocked_CD<T>>
DensityOnBlocks(const BlockedMatrix& D, const std::vector<StateBlock>& blocks, std::shared_ptr<const Symmetry::StarGroup> group,
                const ChargeDensity::DensityMaker& maker, const std::string& who);

} //namespace qchem
