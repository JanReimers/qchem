// File: BasisSet/Gaussian/PG_Cart/Imp/SymmetryAdapt.C
// (Doc + the dataflow diagram live on the SymmetryAdapt declaration in the module interface.)
module qchem.BasisSet.Gaussian.PG_Cart.SymmetryAdapt;
import std.compat;
import qchem.BasisSet.Gaussian.PG_Cart.Symmetry;        // StructureToSymPoints, Centroid (+ the SALC pipeline)
import qchem.BasisSet.Gaussian.Point.IBS;                     // Gaussian::Orbital_1E_IBS::GetAoLMultiplets
import qchem.Symmetry.Molecule.SALC;                    // BuildSALCs
import qchem.Symmetry.Molecule.AbelianGroup;           // BuildAbelianGroup

namespace qchem::BasisSet::Gaussian::PG_Cart
{

::qchem::BasisSet::Gaussian::SymmetryAdaptedBasisSet*
SymmetryAdapt(std::shared_ptr<const ::qchem::BasisSet::tBasisSet<double>> rawBasis, const Structure& st, double tol,
              const std::optional<Symmetry::Molecule::AbelianChoice>& stated)
{
    // Iterate the evaluator-neutral molecular orbital interface directly: the iterator does the (encapsulated)
    // cast, and because Orbital_1E_IBS IS-A Real_OIBS we also get the raw IBS for the decorator with no
    // cast-back.  No client dynamic_cast, no PGData/SphData knowledge, no per-delivery branch.  A delivery
    // that can't honour a correct AO-LMultiplet layout (e.g. libcint-spherical, S3b) throws from GetAoLMultiplets.
    const ::qchem::BasisSet::Real_OIBS*  rawIBS = nullptr;
    std::vector<Symmetry::Molecule::AoLMultiplet>       lMultiplets;
    for (auto src : rawBasis->Iterate<const Gaussian::Orbital_1E_IBS>())
        { rawIBS = src; lMultiplets = src->GetAoLMultiplets(); break; }   // src IS-A Real_OIBS: plain upcast

    if (!rawIBS)
        throw std::runtime_error("PG::SymmetryAdapt: the orbital basis is not symmetry-adaptable "
                                 "(no molecular orbital 1E IBS in the basis).");

    auto pts    = StructureToSymPoints(st);
    auto grp    = Symmetry::Molecule::BuildAbelianGroup(pts, tol, stated);
    auto salc   = Symmetry::Molecule::BuildSALCs(lMultiplets, grp, Symmetry::Molecule::Centroid(pts), tol);

    // The raw S and <p^2> read ONCE, from the raw basis's one cached copy (user ruling Q1 2026-12-13), and handed to every irrep block.
    const SpatialIrrep rawSym(rawIBS->GetSymt());
    const auto rawS=rawBasis->GetOverlap().Of<double>()[rawSym], rawT=rawBasis->GetKinetic().Of<double>()[rawSym];
    // The adapted set serves density fits exactly when the raw one does (libcint's does not): the factory's choice of class.
    using namespace ::qchem::BasisSet::Gaussian;
    const auto* rawDFT=dynamic_cast<const ::qchem::BasisSet::BasisSet_DFT<double>*>(rawBasis.get());
    SymmetryAdaptedBasisSet* sab = rawDFT ? new SymmetryAdaptedBasisSet_DFT(rawIBS, rawS, rawT, salc, *rawDFT)
                                          : new SymmetryAdaptedBasisSet    (rawIBS, rawS, rawT, salc);
    sab->KeepAlive(rawBasis);                    // self-contained: holds the raw basis alive
    return sab;
}

} //namespace
