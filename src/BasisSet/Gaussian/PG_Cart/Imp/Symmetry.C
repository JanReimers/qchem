// File: BasisSet/Gaussian/PG_Cart/Imp/Symmetry.C
module qchem.BasisSet.Gaussian.PG_Cart.Symmetry;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;
import qchem.Symmetry.Molecule.LMultipletRep;   // CartesianRepFactory
import qchem.Blaze;                   // blazem::VecBuilder (accumulate the per-LMultiplet norms into an rvec_t)

namespace qchem::BasisSet::Gaussian::PG_Cart
{
using namespace ::qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD;  // Cartesian glue moved out to PG_Cart_MnD
using Symmetry::SeedKind;

// A center-independent id for an LMultiplet (l + L + exponents + coefficients): symmetry-
// equivalent LMultiplets on different atoms share it, so the center permutation can match them.
static SeedKind KindOf(const GaussianRF* r, int l, std::map<std::string,SeedKind>& types)
{
    const std::string key = r->TypeID()+" l="+std::to_string(l);   // the s and the p functions of an SP contraction share the radial
    auto it = types.find(key);
    if (it != types.end()) return it->second;
    const SeedKind kind{int(types.size())};
    types[key] = kind;
    return kind;
}

std::vector<GaussianSeed> ExtractAoLMultiplets(const PGData& pg)
{
    std::vector<GaussianSeed> lMultiplets;
    std::map<std::string,SeedKind> types;
    const size_t n = pg.size();
    size_t i = 0;
    while (i < n)
    {
        const GaussianRF* r = pg.radials[i];   // one multiplet: consecutive functions of one radial and one l (an SP contraction makes two)
        const int         l = pg.pols[i].GetTotalL();
        std::vector<Math::Monomial> monomials;
        blazem::VecBuilder<double> norm;
        size_t j = i;
        for (; j < n && pg.radials[j] == r && pg.pols[j].GetTotalL() == l; ++j)
        {
            const Polarization& p = pg.pols[j];
            monomials.push_back({p.n, p.l, p.m});
            norm.Append(pg.ns[j]);
        }
        lMultiplets.emplace_back(r->GetCenter(), KindOf(r, l, types), Symmetry::Molecule::CartesianRepFactory(monomials), norm.take(), i, r->GetExponents(), r->GetCoeffs());
        i = j;
    }
    return lMultiplets;
}

} //namespace
