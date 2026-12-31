// File: Calculation/ValenceBasisGen.C
//! \file Calculation/ValenceBasisGen.C
//! \brief qchem::GenerateValenceBasis -- generate a valence Gaussian basis for one element under its GTH pseudopotential, straight from an
//! atomic pseudo-atom SCF.
//! \ingroup qchem
//
// qchem::GenerateValenceBasis -- generate a valence Gaussian basis for one element under its GTH
// pseudopotential, straight from an atomic pseudo-atom SCF.  The dream (doc/GPWPlan.md sec 1): a grad
// student points this at an element and gets back a well-conditioned, GPW-usable valence .bsd.
//
// WHY the atom calc is the generator/validator (and canned bases are not):
//   * Canned contracted bases (CP2K SZV/DZVP) are optimised for the ANION (e.g. F-), not the neutral atom,
//     and uncontracting them variationally collapses -- so we do NOT copy them.
//   * The MOLECULAR isolated-atom SCF fails for open shells (a degenerate 2p^5 hole rotates freely -> no
//     convergence).  The ATOMIC solver is spherical with the correct l-occupation, so it is the right
//     validator: run the pseudo-atom in a candidate even-tempered window and check the (stable) energy.
//   * The element-wide accuracy pool (Low/Medium/High) spans CORE-scale exponents (~1e4) that are fine for
//     the analytic atomic solver but fatal for the GPW density grid.  So we bring our OWN valence window.
//
// The generated basis is emitted verbatim as the exponents that were validated (single source of truth), in
// Gaussian94 .bsd form -- ready to drop into BasisSetData/ and to transcribe to a CP2K BASIS_SET.
export module qchem.ValenceBasisGen;
import std.compat;


export namespace qchem
{
    //! A valence Gaussian basis to GENERATE for one element under its GTH pseudopotential.  The \c exponentSets are
    //! per-l exponent lists (l, exponents): the atomic pseudo-atom SCF is run in EXACTLY these ExponentSets to
    //! validate them (single source of truth -- validate what you emit), then they are emitted verbatim.  The
    //! atomic solver occupies only the l's the CHARGE STATE fills (\c electrons: F- 8, neutral F 7, Na 1), so
    //! higher-l polarization ExponentSets ride along un-validated (as intended).  Exponents MAY be SHARED across l (an
    //! SP-style set): the Gaussian94 reader keeps every l of a shared exponent (e7cd6cab, 2026-10-26; the old "keep them
    //! disjoint" rule worked around a reader bug since fixed).  Sharing is supported, and is what the ExponentSet-block integrals
    //! can exploit (OpenWork §4, shared-exponent superblocks; not yet measured).
    struct ValenceBasisRecipe
    {
        std::string  element;               //!< element symbol, e.g. "F", "Na"
        int          Zion        = 0;       //!< GTH valence charge (0 => the GTH database default)
        //! Valence electrons to occupy when validating: -1 (unset) => Zion, the neutral pseudo-atom.  0 means
        //! ZERO -- a fully-stripped ion (Sr2+ at q2) -- and is REFUSED: there is no density to validate a basis
        //! in or to sample a seed from, and none is needed (SeedCD seeds a target<=0 species as nothing,
        //! without asking the library).  Until 2026-10-21 0 was the "unset" sentinel, so Sr2+ silently came
        //! back NEUTRAL.
        int          electrons   = -1;
        std::string  functional  = "LDA";   //!< GTH parameter set (the GPW/PP stack is LDA today)
        //! The per-l ExponentSets: (l, exponents), one uncontracted primitive each.  Validated AND emitted verbatim.
        //! Exponents may be shared across l (see the class note).  Higher-l polarization ExponentSets go here too.
        std::vector<std::pair<int,std::vector<double>>> exponentSets;
        std::string  name;                  //!< reserved for future per-recipe naming (file title set at assembly)
        //! SPIN-RESOLVED seed density (doc/SCFSeedingPlan.md sec 10, GenerateSeedDensity only): run the
        //! pseudo-atom SCF POLARIZED (Hund ground state -- the atomic EC assigns the unpaired electrons) and
        //! emit the per-channel pair \c rho_up / \c rho_dn alongside the spin-summed \c rho, stored in the
        //! UP-MAJORITY convention.  Default off: spin-agnostic recipes stay bit-identical (closed shells and
        //! the pre-existing library entries).
        bool         spinResolved = false;
        //! The validating SCF's accelerator ("" = the default DIIS; "GDM", "Ladder" = DIIS then GDM).  F- (its 2p unbound in
        //! a finite window, eps +0.07 Ha) states "Ladder": under the old Dunlap Hartree DIIS jittered at 5e-6 Ha, and under the
        //! exact radial-Poisson Hartree (2026-11-14) standalone GDM cycles at its handoff (tests/ValenceBasisGen.C, Fluorine_q7).
        std::string  accelerator;
        //! Max SCF iterations for the validating pseudo-atom (0 => the SCFParams default, 100).  A heavier
        //! atom is a longer descent and the cap is not a basis verdict: neutral Ni q10 in the 16-exponent
        //! accuracy pool was still at Δρ = 2e-4 on iteration 20, DESCENDING smoothly, and reported
        //! \c converged=false -- which reads exactly like a bad window (2026-09-22).  Raise it before
        //! believing a "converged false" on anything past the first transition row.
        int          nMaxIter    = 0;
    };

    //! The outcome: the atomic pseudo-atom energy in the generated basis (the validation number) and the
    //! Gaussian94 element BLOCK (` El 0 <Contractions> ****`).  \c converged reports the density gate; the energy is
    //! stable regardless (the degenerate open-shell density need not settle -- see doc/GPWPlan.md).  Following
    //! the BasisSetData convention, a .bsd file is organised by basis-set TYPE (not element): one file holds
    //! many element blocks -- so callers ASSEMBLE the per-element blocks with AssembleBasisFile().
    struct GeneratedBasis { double energy; bool converged; std::string block; };

    //! Validate the recipe (run the pseudo-atom SCF in exactly \c exponents) and emit its element block.
    //! \a showIterations prints the SCF's per-iteration convergence trace (the driver's Verbose output).
    GeneratedBasis GenerateValenceBasis(const ValenceBasisRecipe&, bool showIterations=false);

    //! The variational FLOOR for a recipe's (element, PP, charge state): the SAME pseudo-atom run in a large
    //! accuracy-pool Gaussian basis (\c BasisSetAccuracy::High) -- the ~complete-basis energy this PP can reach.
    //! A recipe's window is judged by how close its energy sits to this floor (the gap is the incompleteness).
    //! Absent if the reference SCF fails (e.g. pool ill-conditioning for that element).  Only \c element,
    //! \c Zion, \c electrons and \c functional of the recipe are used (the \c exponentSets are ignored -- the pool
    //! basis is used instead).
    std::optional<double> GenerateFloorEnergy(const ValenceBasisRecipe&);

    //! A seed valence DENSITY generated from the SAME offline pseudo-atom SCF as the basis -- one tool, two
    //! products.  The spherical \f$\rho(r)\f$ is sampled on a log radial mesh into a library entry (the schema of
    //! \c atomic_valence_densities.json).  For an ION set \c recipe.electrons to the charge state's valence
    //! count (neutral F 7, F- 8, Na+ 0) -- an anion density comes out DIFFUSE, which is exactly what a good
    //! IonicSAD seed needs (a compact neutral-scaled density does not converge -- see doc/GPWPlan.md).  The atom
    //! SCF (and its convergence surprises) is confined HERE, offline; a lattice run only LOOKS UP the result.
    //! \c charge = 4π∫r²ρ dr (~ the charge state's electron count); \c meanR = ⟨r⟩ = 4π∫r·r²ρ dr / charge,
    //! the mean radius -- the DIFFUSENESS metric (an anion's ⟨r⟩ exceeds the neutral atom's).  \c jsonEntry is
    //! the library object to append to \c atomic_valence_densities.json (\c SpliceSeedEntry); it carries \c q, the
    //! pseudopotential variant the density was made under (the seed lookup's key beside Z and Nelec).
    //! \c moment = 4π∫r²(ρ↑−ρ↓)dr (≈ 2S, the Hund moment) -- 0 unless \c recipe.spinResolved.
    struct GeneratedSeedDensity { double charge; double meanR; bool converged; std::string jsonEntry;
                                  double moment = 0.0; };
    GeneratedSeedDensity GenerateSeedDensity(const ValenceBasisRecipe&,
                                             int Ngrid=400, double rmin=1e-4, double rmax=20.0);

    //! Wrap element \a blocks into a complete Gaussian94 .bsd file (the shared comment/`!`/`BASIS=` header,
    //! then every block).  \a name is the file's descriptive title + BASIS= tag.  \a ppValence = {element, q} of each
    //! block: written as the `PP-PROVENANCE` preamble line that \c BasisSet::Gaussian::CheckPPProvenance reads (D-BASIS-PP).
    //! \a ppSet = the pseudopotential set the blocks were generated under: written as the file's `KIND pp-valence <set>` line
    //! (\c BasisSet::Gaussian::KindOfBasisFile); "" writes no KIND line (a scratch file, not one to ship).
    std::string AssembleBasisFile(const std::string& name, const std::vector<std::string>& blocks,
                                  const std::vector<std::pair<std::string,int>>& ppValence={}, const std::string& ppSet="");

    //! \brief valgen --seed-into: INSERT or REPLACE one entry of a seed-density library (\c atomic_valence_densities.json) AS
    //! TEXT.  \a library is the file's text, \a entry one library object (\c GeneratedSeedDensity::jsonEntry).  The entry's
    //! identity is (Z, q, Nelec, functional): a library entry with the same four is REPLACED in place, else the entry is
    //! APPENDED after the last one.  Every other byte of \a library is kept -- re-serialising the 12.7k-line file re-formats all
    //! of it (OpenWork §3 "valgen cannot add a seed entry diff-friendly": a 26k-line diff for one entry).  The new entry is
    //! written in the file's tab indentation.  THROWS on an entry without the four keys (q included), on a library that is
    //! not a JSON array of objects, on a library that already holds the identity TWICE, and on replacing a SPIN-RESOLVED entry
    //! (rho_up/rho_dn) with one that is not -- the pair is data the IonicSAD seed reads.
    struct SplicedLibrary { std::string text; bool replaced = false; };
    SplicedLibrary SpliceSeedEntry(const std::string& library, const std::string& entry);

    //! A geometric (even-tempered) window: \a N exponents from \a emin to \a emax inclusive.
    std::vector<double> EvenTemperedWindow(int N, double emin, double emax);
}
