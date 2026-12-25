// File: BasisSet/Imp/AoLMultipletSource.C  A block's LMultiplets as a saved state describes them.
module qchem.BasisSet.AoLMultipletSource;
import std.compat;
import qchem.Types;
import qchem.Blaze;        // VecBuilder
import qchem.StateSink;

namespace qchem::BasisSet
{

void AoLMultipletSource::SaveLMultiplets(StateSink& scope) const
{
    blazem::VecBuilder<double> L, components, primitives, centers, exponents, coefficients;
    for (const auto& m : GetAoLMultiplets())
    {
        L         .Append(m.rep->L());
        components.Append(double(m.nComponents()));
        primitives.Append(double(m.exponents.size()));
        for (double x : {m.center.x, m.center.y, m.center.z}) centers.Append(x);
        for (double e : m.exponents)    exponents   .Append(e);
        for (double c : m.coefficients) coefficients.Append(c);
    }
    scope.Write("shellL",          L.take());
    scope.Write("shellComponents", components.take());
    scope.Write("shellPrimitives", primitives.take());
    scope.Write("shellCenters",    centers.take());
    scope.Write("exponents",       exponents.take());
    scope.Write("coefficients",    coefficients.take());
}

} // namespace qchem::BasisSet
