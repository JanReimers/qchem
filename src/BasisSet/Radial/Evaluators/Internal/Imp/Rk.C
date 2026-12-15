// File: BasisSet/Radial/Evaluators/Internal/Imp/Rk.C
module;
#include <cassert>
module qchem.BasisSet.Radial.Evaluators.Internal.Rk;
import std.compat;
import qchem.BasisSet.Radial.Evaluators;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem {

bool Rk::isSupported(const Cache4_Client* cl) const
{
    auto eval=&RequireFace<BasisSet::Radial::Evaluators::Evaluator>(cl, "Rk::Fits", "a Cache4 client");
    return size_t(eval->Getl())<=LMax();   // l >= 0
}

} // namespace qchem