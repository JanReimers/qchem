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
using Symmetry::Molecule::AoLMultiplet;
using Symmetry::Molecule::SymPoint;

// A center-independent id for an LMultiplet (l + L + exponents + coefficients): symmetry-
// equivalent LMultiplets on different atoms share it, so the center permutation can match them.
static int LMultipletTypeId(const GaussianRF* r, int l, std::map<std::string,int>& types)
{
    const std::string key = r->TypeID()+" l="+std::to_string(l);   // the s and the p functions of an SP contraction share the radial
    auto it = types.find(key);
    if (it != types.end()) return it->second;
    int id = (int)types.size();
    types[key] = id;
    return id;
}

std::vector<AoLMultiplet> ExtractAoLMultiplets(const PGData& pg)
{
    std::vector<AoLMultiplet> lMultiplets;
    std::map<std::string,int> types;
    const size_t n = pg.size();
    size_t i = 0;
    while (i < n)
    {
        const GaussianRF* r = pg.radials[i];   // one multiplet: consecutive functions of one radial and one l (an SP contraction makes two)
        const int         l = pg.pols[i].GetTotalL();
        AoLMultiplet sh;
        sh.center    = r->GetCenter();
        sh.offset    = i;
        sh.lMultipletType = LMultipletTypeId(r, l, types);
        std::vector<Math::Monomial> monomials;
        blazem::VecBuilder<double> norm;
        size_t j = i;
        for (; j < n && pg.radials[j] == r && pg.pols[j].GetTotalL() == l; ++j)
        {
            const Polarization& p = pg.pols[j];
            monomials.push_back({p.n, p.l, p.m});
            norm.Append(pg.ns[j]);
        }
        sh.rep  = Symmetry::Molecule::CartesianRepFactory(monomials);
        sh.norm = norm.take();
        sh.exponents=r->GetExponents(); sh.coefficients=r->GetCoeffs();        // the radial, for recognition
        lMultiplets.push_back(std::move(sh));
        i = j;
    }
    return lMultiplets;
}

std::vector<SymPoint> StructureToSymPoints(const Structure& atoms)
{
    std::vector<SymPoint> pts;
    for (const Site& atom : atoms.Sites()) pts.push_back(SymPoint{atom.Z, atom.R});
    return pts;
}

} //namespace
