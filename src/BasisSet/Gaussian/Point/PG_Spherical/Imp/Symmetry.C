// File: BasisSet/Gaussian/Point/PG_Spherical/Imp/Symmetry.C
module qchem.BasisSet.Gaussian.Point.PG_Spherical.Symmetry;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;           // Cart::GaussianRF (TypeID/GetCenter)
import qchem.Symmetry.Molecule.SphericalRep;   // HarmonicC2S, CartTerm, SphericalLMultipletRep (the concrete LMultipletRep this basis produces)
import qchem.Blaze;                   // blazem::VecBuilder (accumulate the per-LMultiplet norms into an rvec_t)

namespace qchem::BasisSet::Gaussian::PG_Spherical
{
namespace Cart = ::qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD;
namespace Sph  = ::qchem::BasisSet::Gaussian::Evaluators::PG_Spherical_MnD;
using Symmetry::Molecule::AoLMultiplet;
using Symmetry::Molecule::IVec3;
using Symmetry::Molecule::HarmonicC2S;
using Symmetry::Molecule::SphericalLMultipletRep;

// A center-independent id for an LMultiplet (L + exponents + coefficients): symmetry-equivalent LMultiplets on
// different atoms share it, so the center permutation can match them.  (Same logic as PG_Cart's helper; the
// radial is the same Cart::GaussianRF type -- kept file-local, a shared bridge helper can wait for S3b.)
static int LMultipletTypeId(const Cart::GaussianRF* r, std::map<std::string,int>& types)
{
    const std::string& key = r->TypeID();
    auto it = types.find(key);
    if (it != types.end()) return it->second;
    int id = (int)types.size();
    types[key] = id;
    return id;
}

std::vector<AoLMultiplet> ExtractAoLMultiplets(const Sph::SphData& sph)
{
    std::vector<AoLMultiplet> lMultiplets;
    std::map<std::string,int> types;
    const size_t n = sph.size();
    size_t i = 0;
    while (i < n)
    {
        const Cart::GaussianRF* r = sph.comps[i].radial;   // all harmonics of one LMultiplet share this radial
        AoLMultiplet sh;
        sh.center    = r->GetCenter();
        sh.offset    = i;
        sh.lMultipletType = LMultipletTypeId(r, types);
        HarmonicC2S                c2s;
        blazem::VecBuilder<double> norm;
        size_t j = i;
        for (; j < n && sph.comps[j].radial == r; ++j)
        {
            // This harmonic's Cartesian expansion IS the basis's own c2s (comps[j].terms) -- now the SAME
            // shared CartTerm type on both sides, so it hands across directly, m-ordering preserved ->
            // the rep is built in the basis's exact convention (no re-derivation, no mismatch).
            c2s.push_back(sph.comps[j].terms);
            norm.Append(sph.ns[j]);                  // per-harmonic normalization (folded into the rep)
        }
        sh.rep  = std::make_shared<SphericalLMultipletRep>(std::move(c2s));   // this LMultiplet's spherical rep
        sh.norm = norm.take();
        sh.exponents=r->GetExponents(); sh.coefficients=r->GetCoeffs();   // the radial, for recognition
        lMultiplets.push_back(std::move(sh));
        i = j;
    }
    return lMultiplets;
}

} //namespace
