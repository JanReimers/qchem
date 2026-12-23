// File: BasisSet/Gaussian/Lattice/CellImages.C  The GPW lattice-image MODE, on its own.
//! \file BasisSet/Gaussian/Lattice/CellImages.C
//! \brief The GPW lattice-image MODE, on its own.
//! \ingroup qcGaussian_BS
//
// A two-value enum that the GPW factory takes as an argument and the run options and setups carry.  It lives apart from GPW_IBS so a
// client that only names the mode does not import the concrete GPW basis: Lattice.BasisSet re-exported all of GPW_IBS for this enum
// alone, which put GPW_IBS (and GPW_Evaluator, LatticeSum1E behind it) in 132-173 TUs' rebuild (CleanCode D-BUILD-BLAST, lane B 2026-12-12).
export module qchem.BasisSet.Gaussian.Lattice.CellImages;

export namespace qchem::BasisSet::Gaussian
{

//! \brief The lattice-image MODE.  \c Periodic (the default): every lattice sum is an
//! \f$\varepsilon\f$-CONVERGED SERIES enumerated internally per LMultiplet pair -- THERE IS NO CUT in r SPACE
//! direction and no radius parameter exists (user pin; doc/Pins.md pin 1).  \c HomeCellOnly: the
//! FINITE-molecule configuration (no images anywhere; 1E == the finite matrices, KB bra = the raw home
//! orbital) -- what the finite==lattice box gates compare against.  An \c enum \c class so a stray numeric
//! argument can never silently select a mode.
enum class CellImages { Periodic, HomeCellOnly };

} // namespace
