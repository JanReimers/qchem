// File: Calculation/IntegralEnginePolicy.C  Policy IntegralEngines: a run whose basis cannot compute an integral it needs is refused, and the engines are named.
//! \brief qchem.IntegralEnginePolicy: which engine computes each group of integrals a run uses, checked before anything is computed.
//! \ingroup qchem
//!
//! \anchor IntegralEnginePolicy_usage
//! \par Usage
//! \include Calculation/examples/IntegralEnginePolicy.C
export module qchem.IntegralEnginePolicy;
import std.compat;
export import qchem.BasisSet.Gaussian.IntegralEngine;   // IntegralGroup

export namespace qchem::policy
{
//! A group of integrals the run uses, and the part of the run that uses it ("the Coulomb fit").
struct IntegralNeed { BasisSet::Gaussian::IntegralGroup group; std::string neededBy; };

//! Whether the run states its engine or has the default.
enum class EngineOrigin { Stated, Default };

//! \brief REFUSE a run that needs a group its engines do not provide, naming the group and what needs it; else file the row `IntegralEngines`, with
//! the engine of each group used.
//!
//! \a provided: each group the run's basis can compute, with the name of its engine (\c BasisSet::Gaussian::IntegralHandles::Engines).  A missing group is never
//! taken from another engine.  The row and the refusal say whether the run states its engine or has the default (\a origin).
void RequireIntegrals(const std::vector<IntegralNeed>& needs, const std::map<BasisSet::Gaussian::IntegralGroup,std::string>& provided, EngineOrigin origin);

//! \brief REFUSE an orbital basis with a contraction of more primitives than an engine the run uses can take, naming the basis, the engine and its limit.
//!
//! \a longest: the number of primitives of the basis's longest contraction; \a basis: its name, for the message.
void RequireContractionsFit(const std::vector<IntegralNeed>& needs, const BasisSet::Gaussian::IntegralHandles& integrals, size_t longest, const std::string& basis);
} // namespace qchem::policy
