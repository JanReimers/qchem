// File: Calculation/BasisKindPolicy.C  Policy BasisKind: a run judges the KIND its orbital basis file states.
//! \file Calculation/BasisKindPolicy.C
//! \brief Policy BasisKind: a run judges the KIND its orbital basis file states.
//! \ingroup qchem
//
// A shipped basis file states what it is FOR on its KIND line (qchem.BasisSet.Gaussian.Point.BasisFiles: all-electron, pp-valence <set>,
// fit-coulomb, fit-exchange).  Until 2026-12-02 only the front ends' menu (qchem.BasisMenu) read it, so a deck or the facade could run a
// fit file as the orbital basis, or a molecule on a pseudopotential-valence file with no pseudopotential (OOD-SOLID-Cleanup row "The basis
// KIND is read by the menu only").  The policy, filed by SolidSetup and MoleculeSetup before the basis is built:
//   REFUSE  a fit file (fit-coulomb / fit-exchange) as the orbital basis: the answer would be meaningless;
//   REFUSE  a pp-valence file in a run with NO pseudopotential: it has no core functions, so every core electron would be lost;
//   REFUSE  a pp-valence file whose PP-PROVENANCE q disagrees with the run's q for an element (the set mismatch that changes the electron
//           count; \c CheckPPProvenance, D-BASIS-PP);
//   WARN    a pp-valence file made for another FUNCTIONAL's pseudopotentials than the run's (LDA exponents under GTH-PBE): a model
//           choice (pin 31), the q agree, the run goes on;
//   CHOOSE  otherwise, naming the kind (an all-electron file under a PP is PPBasisCoreMismatch's to judge, measured per species).
export module qchem.BasisKindPolicy;
import std.compat;

export namespace qchem::policy
{

//! \brief POLICY BasisKind: judge the orbital basis file \a bsdFile (resolved as \c BasisFile does; \a basisName is the deck's word for it)
//! against the run's pseudopotential.  \a ppSet is the run's pseudopotential set name ("" for an all-electron run); \a species its
//! (element, q) per species (empty for an all-electron run).  Refuses through \c policy::Refuse (throws \c Refused); otherwise files
//! one Warn or Choose row.
void JudgeBasisKind(const std::string& bsdFile, const std::string& basisName, const std::string& ppSet,
                    const std::vector<std::pair<std::string,int>>& species);

} // namespace qchem::policy
