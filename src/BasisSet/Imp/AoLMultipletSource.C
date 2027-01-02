// File: BasisSet/Imp/AoLMultipletSource.C  A block's LMultiplets as a saved state describes them.
module qchem.BasisSet.AoLMultipletSource;
import std.compat;
import qchem.Types;
import qchem.Blaze;        // VecBuilder
import qchem.StateSink;

namespace qchem::BasisSet
{

GaussianSeed::GaussianSeed(const rvec3_t& centre, Symmetry::SeedKind kind, Symmetry::Molecule::lrep_t angular, rvec_t norms, size_t first, rvec_t exponents, rvec_t coefficients)
    : StoredSeed(centre, kind, std::move(angular), std::move(norms)), itsFirst(first), itsExponents(std::move(exponents)), itsCoefficients(std::move(coefficients))
{
    if (itsExponents.size()==0 || itsCoefficients.size()!=itsExponents.size())
        throw std::invalid_argument("GaussianSeed: "+std::to_string(itsExponents.size())+" exponents with "+std::to_string(itsCoefficients.size())+" coefficients");
}

void AoLMultipletSource::SaveLMultiplets(StateSink& scope) const
{
    blazem::VecBuilder<double> L, components, primitives, centers, exponents, coefficients;
    for (const auto& m : GetAoLMultiplets())
    {
        const rvec3_t R=m.Centre();
        L         .Append(m.L());
        components.Append(double(m.NumFunctions()));
        primitives.Append(double(m.Exponents().size()));
        for (double x : {R.x, R.y, R.z}) centers.Append(x);
        for (double e : m.Exponents())    exponents   .Append(e);
        for (double c : m.Coefficients()) coefficients.Append(c);
    }
    scope.Write("shellL",          L.take());
    scope.Write("shellComponents", components.take());
    scope.Write("shellPrimitives", primitives.take());
    scope.Write("shellCenters",    centers.take());
    scope.Write("exponents",       exponents.take());
    scope.Write("coefficients",    coefficients.take());
}

} // namespace qchem::BasisSet
