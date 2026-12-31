// File: BasisSet/Gaussian/Evaluators/Imp/IntegralEngine.C
module qchem.BasisSet.Gaussian.IntegralEngine;
import std.compat;
import qchem.BasisSet.Internal.PrimitiveStore;

namespace qchem::BasisSet::Gaussian
{
const EngineHandle& RequireEngine(const EngineHandle& engine, std::string_view who)
{
    if (!engine) throw std::invalid_argument(std::string(who)+": no integral engine");
    return engine;
}
PairTable MakePairTable() {return std::make_shared<const PrimitiveStore>();}
} // namespace qchem::BasisSet::Gaussian
