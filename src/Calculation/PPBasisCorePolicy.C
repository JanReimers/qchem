// File: Calculation/PPBasisCorePolicy.C  A pseudopotential meets a basis that describes the core it removed: WARN, never refuse.
//! \file Calculation/PPBasisCorePolicy.C
//! \brief A pseudopotential meets a basis that describes the core it removed: WARN, never refuse.
//! \ingroup qchem
//
// A GTH pseudopotential replaces an element's core by a smooth local field of radius r_loc; a basis built for the valence electrons
// of that PP has no function much steeper than 1/r_loc^2.  An ALL-ELECTRON basis keeps its core Contractions (Si DZVP: alpha_max 17,269 against
// Si q4's r_loc 0.44), and the run computes them anyway: the core Contractions sit high and empty, so the energy is a valid valence
// calculation, but the steepest exponent sets the GPW density raster's floor (densityEcut ~ alpha_max), and a 625^3 raster swapped a
// 14 GB box to death (lane S, Si diamond DZVP under gth-pbe-valence, 2026-12-01).  It is a MODEL choice (pin 31): the run goes on, and
// the row names the cost it causes.  Policy PPBasisCoreMismatch, filed by SolidSetup (the recipe's basis file) and MoleculeSetup.
//
// THE RULE IS TWO NAMED PIECES, kept apart (CLAUDE.md: a rigorous statistic and its empirical correction never fold together):
//   1. the STATISTIC (MeasurePPCoreRatios): per species whose PP removes a core (Z > q), alpha_max x r_loc^2 -- the basis's steepest
//      primitive measured in the PP's own length scale.  Dimensionless, read off the basis file and the GTH table, no fitting;
//   2. the THRESHOLD (kPPCoreExponentRatio): where a matched basis ends and a core-describing one begins, measured on every basis file
//      in the repo (the record is at its declaration).
// ReportPPBasisCoreMismatch combines them in the one place they meet, and its row prints the statistic, the threshold and the verdict.
export module qchem.PPBasisCorePolicy;
import std.compat;

export namespace qchem::policy
{

//! \brief THE STATISTIC for one species: its basis block's steepest primitive exponent against its GTH local radius.
struct PPCoreRatio
{
    std::string element;
    int         q        = 0;     //!< the PP's valence electron count (the GTH entry the run uses)
    double      alphaMax = 0.0;   //!< the steepest primitive exponent in the basis file's block for this element (bohr^-2)
    double      rLoc     = 0.0;   //!< the GTH local radius (bohr), read as the long-range Gaussian charge's exponent 1/(2 r_loc^2)
    double Ratio() const {return alphaMax*rLoc*rLoc;}
};

//! The steepest primitive exponent (bohr^-2) of each species' block in \a bsdFile, by element; a species the file lacks is absent.
//! What the GPW density raster's auto floor follows (cutoffFactor x alpha_max): policy RunRasterMemory names the species that sets it.
std::vector<std::pair<std::string,double>> SteepestExponents(const std::string& bsdFile, const std::vector<std::pair<std::string,int>>& species);

//! \brief THE STATISTIC, per species of \a species ((element, q), as \c PseudopotentialSet::Species names them) whose PP REMOVES a
//! core: Z > q.  A PP with no core removed (Li q3, H q1) pairs correctly with an all-electron basis, so it is not measured.
//! \a bsdFile is read by the build's own reader (a bare name in the data directory, or a path); an element the file lacks is skipped
//! (coverage is BasisCoverage's refusal, not this policy's).  \a functional is the PP set's ("LDA", "PBE").
std::vector<PPCoreRatio> MeasurePPCoreRatios(const std::string& bsdFile, const std::vector<std::pair<std::string,int>>& species,
                                             const std::string& functional);

//! \brief THE THRESHOLD: a species whose \c PPCoreRatio::Ratio exceeds it has a basis describing the core its PP removed.
//!
//! MEASUREMENT RECORD (lane B, 2026-12-01; every .bsd in BasisSetData/ with a KIND line, against src/Pseudopotential/Data/gth_potentials.json):
//!   - MATCHED valence files (KIND pp-valence, under their KIND's functional at that functional's default q): highest 10.1 (Cu q11,
//!     valence_lowq_tm), then 9.6 (Li q3, valence_lowq_va_liq3), 8.44 (V q13, valence_lowq_va), 7.99 (Mn q15, valence_lowq_sr_mnq15).
//!     The MOLOPT sets read 0.3-4.4, sipp 0.12-0.39.
//!   - ALL-ELECTRON files (KIND all-electron) under any core-removing GTH entry (Z > q, LDA and PBE): lowest 285 (Ne q8: dzvp, orb, orb1),
//!     Si q4 DZVP 3.3e3 (the case that swapped), highest 1.6e5 (Rb).  One exception: dzvp_test.bsd's Be at 0.55, the N3/N5
//!     ill-conditioned TEST pool (never an SCF basis).
//!   The gap is 10.1 -> 285; 50 sits at its geometric mean (54), about 5x clear of either side.
inline constexpr double kPPCoreExponentRatio = 50.0;

//! \brief POLICY PPBasisCoreMismatch: measure (\c MeasurePPCoreRatios), judge against \c kPPCoreExponentRatio, and file ONE Warn row
//! naming every species over it (its alpha_max, r_loc, ratio, and the threshold) when any is.  Never refuses (a model choice, pin 31).
//! \a basisName is the deck's word for the basis; \a consequence is the cost the caller's kind pays (a solid: the raster floor).
//! Returns the species over the threshold (empty: nothing filed).
std::vector<PPCoreRatio> ReportPPBasisCoreMismatch(const std::string& bsdFile, const std::string& basisName,
                                                   const std::vector<std::pair<std::string,int>>& species, const std::string& functional,
                                                   const std::string& consequence);

} // namespace qchem::policy
