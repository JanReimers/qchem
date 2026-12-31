// File: ChargeDensity/Seed.C  SCF seed-density strategy + factory (see doc/SCFSeedingPlan.md).
//! \file ChargeDensity/Seed.C
//! \brief SCF seed-density strategy + factory (see doc/SCFSeedingPlan.md).
//! \ingroup qcChargeDensity
export module qchem.ChargeDensity.Seed;
import std.compat;
export import qchem.ChargeDensity;   // tDM_CD<T>
export import qchem.ChargeDensity.AtomicDensity;   // SeedKey (the functional + per-Z PP variant the seeds are keyed by)
import qchem.BasisSet;               // tBasisSet<T>, and (re-exported) Structure
import qchem.ElectronConfiguration;
import qchem.UnitCell;               // UnitCell (the plane-wave seeds' cell)
export import qchem.ChargeDensity.Factory;   // DensityMaker: the run's rho route (the uniform seed's block density); its callers name one
import qchem.MeshFactory.Maker;             // qcMesh::MeshParams + MeshMaker (the molecular SAD seed's own quadrature, built over the run's point)

export namespace qchem::ChargeDensity
{

//! Structure-wide electronegativity heuristic for IonicSAD: given each atom's atomic number and valence
//! electron count (\c {Z, Nval}, e.g. NaF = {{11,1},{9,7}}), assign a charge-CONSERVING integer formal
//! charge per atom.  Electrons flow from the least- to the most-electronegative atoms (Pauling, from the
//! periodic table), each donor capped at its valence (down to the noble core) and each acceptor at the
//! next closed shell {2,8,18,32}; only across a real electronegativity gap.  Returns the formal charges in
//! the SAME order as \a atoms (Na -> +1, F -> -1); a single species / no EN gap gives all-zero (neutral).
std::vector<int> IonicFormalCharges(const std::vector<std::pair<int,int>>& atoms);

//! \brief The COLLINEAR magnetic decoration of a structure -- Shubnikov S3, doc/SymmetryUpgradePlan.md
//! §7 step 7: one label per atom, \f$\pm1\f$ = the site's majority-channel sign (the atom's
//! \c Site::spinFlip bit), \f$0\f$ = non-magnetic.  MAGNETIC-OR-NOT follows the SEED's OWN resolution rule
//! (\c SeedCD): a SITE is magnetic iff the library carries a spin-resolved pair at its TARGET
//! electron count (\a ionicNvalBySite entry, else the neutral valence count) -- so the decoration and the
//! seed that plants the moments cannot drift apart.  Assembled HERE, beside that rule, and threaded to
//! the basis factory's symmetry-policy resolution (\c GPWParams::siteSpins): the factory then imposes
//! the SHUBNIKOV group of this decoration instead of the grey group, which would erase the order.
std::vector<int> MagneticDecoration(const Structure* st, const SeedKey& key = SeedKey{},
                                    const std::vector<int>& ionicNvalBySite = {});

//! \brief The IonicSAD per-SITE TARGET valence counts (one per atom, in atom-index order), derived from the
//! structure exactly as the IonicSAD seed derives them (formal charges from \c IonicFormalCharges,
//! \f$N_{val}\f$ from the neutral valence density) -- the ONE resolution the seed and the S3
//! \c MagneticDecoration share, so a driver decorating an IonicSAD run passes \c IonicSADTargets(st) and
//! cannot drift from its seed.  PER SITE, not per species (OpenWork §3, 2026-10-26): a mixed-valence cell
//! (LiMn2O4: Mn3+ and Mn4+) keeps each atom's own charge state, and the targets sum to the cell's charge.
std::vector<int> IonicSADTargets(const Structure* st, const SeedKey& key = SeedKey{});


//! How the SCF loop is seeded with an initial charge density.
//!   - \c CoreGuess  : null density (today's \c cd=0) -- the density-independent core Hamiltonian
//!                     (kinetic + external only), free-electron / core guess.
//!   - \c Uniform    : \f$\rho(r)=N/V\f$, i.e. \f$D=(N/n)\,I\f$ on the first block.  The plane-wave
//!                     default (Hartree+XC active from iteration 0); centralizes the old per-test
//!                     boilerplate.
//!   - \c SAD        : superposition of NEUTRAL atomic densities (molecular: the all-electron library into
//!                     a NumericCD; periodic: the valence library's form factors, spin-resolved when the
//!                     run is polarized).
//!   - \c IonicSAD   : the SAD superposition at the structure's formal charges, from ONE charge rule on every
//!                     structure (stated charges, else \c IonicFormalCharges); periodic: the valence library
//!                     (\c IonicSADTargets), the solid facade's default (V2.2, \c Uniform has a stable wrong basin
//!                     for electron-sparse cells); molecular (2026-11-12): the all-electron library, a charge state
//!                     it lacks amplitude-scaled from the neutral atom.  All charges zero = \c SAD.
//!   - \c Default    : resolved per matrix-element type -- molecular (\c double) -> \c CoreGuess,
//!                     plane-wave (\c dcmplx) -> \c Uniform.  This is the RAW iterator's fallback (a
//!                     plane-wave run whose species may have no library entry); the facades choose above it.
enum class SeedStrategy { Default, CoreGuess, Uniform, SAD, IonicSAD };

//! Build the initial SCF density for basis \a bs / configuration \a ec under strategy \a s.  Returns a
//! heap density the caller owns (the SCFIterator wraps it in a \c shared_ptr), or \c nullptr for
//! \c CoreGuess.  The seed is a \c ρ (the DFT Fock-build face): \c Uniform/\c CoreGuess give
//! a matrix-backed \c tDM_CD, \c SAD a fit-backed \c NumericCD.  \a st is the molecular structure --
//! unused for \c CoreGuess/\c Uniform, read by the SAD seed.  The periodic overload demands its \a cell.
//!
//! \a polarized (the Hamiltonian's \c IsPolarized -- the SCFIterator passes it through) upgrades the
//! plane-wave SAD/IonicSAD seeds to the TWO-CHANNEL \c PolarizedSeedCD (doc/SCFSeedingPlan.md §10): the
//! library's per-species Hund pairs + the structure's per-atom \c Site::spinFlip bits assemble a genuinely
//! spin-resolved seed (an AFM staggering, a doublet's majority channel), instead of the spin-agnostic
//! total that collapses to rho/2 in the polarized terms.  Ignored (harmless) on unpolarized runs.
//!
//! \a key names the functional and, per Z, the pseudopotential variant q whose seed densities the
//! seeds read (the run setup builds it from its \c PseudopotentialSet; \c SeedLibrary picks the library per Z, the same rule
//! for a molecule and a solid); the default is unkeyed LDA (an all-electron run).
//! \a quadrature (molecular): the recipe of the mesh a matrix-free SAD seed integrates itself on -- a Coulomb fit has no grid of its own
//! (doc/Pins.md), so the field that is only a function on space brings one; the run passes its XC recipe.  \a meshMaker builds it over
//! the run's geometry point (\a st's; V-MESH-FACTORY §4.3), only when a SAD/IonicSAD seed needs it.
//!
//! \a polarized (molecular, the Hamiltonian's \c IsPolarized as for the periodic overload) upgrades the SAD/IonicSAD seeds to the
//! two-channel \c PolarizedNumericCD: each site plants its library Hund pair at its electron count (swapped on a flipped site, a STATED
//! \c key.siteSpins winning over the structure's flips), a pairless site rho/2.  THE SEED'S NET MOMENT IS THE RUN'S: where the
//! configuration fixes each channel's count (a molecule's multiplicity), every site's magnetization is scaled by one factor so the
//! planted moment equals nUp - nDown -- the twin of the fit's charge constraint, which scales the total to N.  So an O2 triplet plants
//! 2 (two O triplets would plant 4), and a closed-shell polarized run (moment 0) gets the plain spin-agnostic seed, as before; a pattern
//! that plants 0 itself (flipped sites, a broken-symmetry singlet) is kept as planted.
ρ* MakeSeedDensity(SeedStrategy s, const BasisSet::tBasisSet<double>* bs,
                                        const Structure* st, const ElectronConfiguration* ec, const qcMesh::MeshParams& quadrature,
                                        const qcMesh::MeshMaker& meshMaker, const SeedKey& key, const DensityMaker& maker, bool polarized=false);
ρ* MakeSeedDensity(SeedStrategy s, const BasisSet::tBasisSet<dcmplx>* bs,
                                        const UnitCell& cell, const ElectronConfiguration* ec, const DensityMaker& maker,
                                        bool polarized=false, const SeedKey& key=SeedKey{});

} //namespace
