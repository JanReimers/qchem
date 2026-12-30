// File: Calculation/GeneratedFitPolicy.C  Policy GeneratedCoulombFit: from the run's accuracy target to a generated Coulomb fit set's settings.
//
// WHERE IT SITS (user ruling 2026-12-29: "Somehow we need to decide τ, the maximum l, and the added l knob if that is a third parameter, from
// epsilon.  But that decision is up at the Calculation/Pilot level.").  The factory (BasisSet_DFT::CreateCDFitBasisSet, FitRecipe_CD::generated)
// receives finished numbers.  epsilon decides tau and the l cap; addedL is the expert's (user 2026-12-29: "We can added l as an advance user
// knob for now"), 1 unless stated.
//
// A STARTING POINT, NOT A BOUND: the table is a measured calibration (doc/Records/GeneratedFitBasis.md §8, §11 and §15), and the run's own measured
// fit error (CoulombFitResidual, and the fit/ε column) is what decides.
//! \brief qchem.GeneratedFitPolicy: which threshold, highest l and added l a generated Coulomb fit set starts from, given the run's accuracy target.
//! \ingroup qchem
//!
//! \anchor GeneratedFitPolicy_usage
//! \par Usage
//! \include Calculation/examples/GeneratedFitPolicy.C
//!
//! \par What a user may state
//! Each of the three settings on its own (\c GeneratedFitOptions, the deck's \c coulomb.generated).  A stated one wins; the accuracy target
//! fills the others.
export module qchem.GeneratedFitPolicy;
import std.compat;
export import qchem.BasisSet.Fit_Types;   // AtomicCholeskyRecipe: the finished numbers
import qchem.AuditFootprint;              // ResourceRoom

export namespace qchem
{

//! The Coulomb fit's reserved name: made from the run's own orbital basis instead of read from a file (\c coulomb.auxBasis).
inline constexpr const char* kGeneratedCoulombFit="generated";

//! \brief What the user states about a generated Coulomb fit set; an empty setting is chosen from the accuracy target.
struct GeneratedFitOptions
{
    std::optional<double> tau;      //!< the Cholesky threshold (Ha)
    std::optional<int>    lMax;     //!< the highest fit l
    std::optional<int>    addedL;   //!< EXPERT: how many l the parent adds above each element's highest (1 when empty)
    bool operator==(const GeneratedFitOptions&) const = default;
    bool AnyStated() const {return tau || lMax || addedL;}
    bool AllStated() const {return tau && lMax && addedL;}
    //! The finished numbers.  THROWS (logic_error) unless all three are set, as a resolved run's are.
    BasisSet::AtomicCholeskyRecipe Recipe() const;
};

} // namespace qchem

export namespace qchem::policy
{

//! \brief The settings the starting table gives a target of \a eps (Ha per atom), and the smallest target they were seen to meet on most of the
//! molecules measured.  Below that the same settings come back: nothing smaller was measured.
struct GeneratedFitStart { BasisSet::AtomicCholeskyRecipe recipe; double measuredTo; };
GeneratedFitStart StartGeneratedFit(double eps);

//! \brief Fill what \a stated leaves empty from \a eps, and file the `GeneratedCoulombFit` row: each setting, stated or chosen.
//!
//! \c Refused, naming the deck key: \c tau not positive, \c lMax outside 0..\a integralLMax (the highest l of the engine's Coulomb integrals), a
//! negative \c addedL, and \a eps = 0 with \c tau or \c lMax empty (there is no target to choose from).
GeneratedFitOptions ResolveGeneratedFit(const GeneratedFitOptions& stated, double eps, int integralLMax);

//! \brief Judge the RAM of the three-index table \f$\langle ab|c\rangle\f$ a fit of \a nFit functions needs: one full matrix per fit function
//! over the \a nOrbital raw orbital functions, and one per symmetry block of \a blockSizes when the run has several.  Files a row; REFUSED ON
//! RESOURCES (a throw) when it is over RAM + swap.
void GeneratedFitMemory(size_t nFit, size_t nOrbital, const std::vector<size_t>& blockSizes, const ResourceRoom& room);

} // namespace qchem::policy
