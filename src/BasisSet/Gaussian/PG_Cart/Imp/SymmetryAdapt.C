// File: BasisSet/Gaussian/PG_Cart/Imp/SymmetryAdapt.C
// (Doc + the dataflow diagram live on the SymmetryAdapt declaration in the module interface.)
module qchem.BasisSet.Gaussian.PG_Cart.SymmetryAdapt;
import std.compat;
import qchem.Structure;
import qchem.Types;
import qchem.BasisSet.Gaussian.Point.IBS;                     // Gaussian::Orbital_1E_IBS::GetAoLMultiplets

namespace qchem::BasisSet::Gaussian::PG_Cart
{
using Symmetry::Molecule::SortingGroup;

static std::pair<std::vector<int>,std::vector<rvec3_t>> SpeciesAndPositions(const Structure& atoms)
{
    std::pair<std::vector<int>,std::vector<rvec3_t>> both;
    for (const Site& s : atoms.Sites()) {both.first.push_back(s.Z); both.second.push_back(s.R);}
    return both;
}
SortingGroup DetectSortingGroup(const Structure& atoms, double tol)
{
    const auto [Z, R]=SpeciesAndPositions(atoms);
    return SortingGroup::Detect(Z, R, tol);
}
SortingGroup::Detected DetectSortingGroup(const Structure& atoms, const Symmetry::Molecule::StatedGroup& stated, double tol)
{
    const auto [Z, R]=SpeciesAndPositions(atoms);
    return SortingGroup::Stated(stated, Z, R, tol);
}

::qchem::BasisSet::Gaussian::SymmetryAdaptedBasisSet*
SymmetryAdapt(std::shared_ptr<const ::qchem::BasisSet::tBasisSet<double>> rawBasis, const Symmetry::Molecule::SortingGroup& group)
{
    // Iterate the evaluator-neutral molecular orbital interface directly: the iterator does the (encapsulated)
    // cast, and because Orbital_1E_IBS IS-A Real_OIBS we also get the raw IBS for the decorator with no
    // cast-back.  No client dynamic_cast, no PGData/SphData knowledge, no per-delivery branch.
    const ::qchem::BasisSet::Real_OIBS*  rawIBS = nullptr;
    std::vector<Symmetry::Molecule::AoLMultiplet>       lMultiplets;
    for (auto src : rawBasis->Iterate<const Gaussian::Orbital_1E_IBS>())
        { rawIBS = src; lMultiplets = src->GetAoLMultiplets(); break; }   // src IS-A Real_OIBS: plain upcast

    if (!rawIBS)
        throw std::runtime_error("PG::SymmetryAdapt: the orbital basis is not symmetry-adaptable "
                                 "(no molecular orbital 1E IBS in the basis).");

    const Symmetry::IrrepBlocks<double> sorted=group.Sort(lMultiplets);

    // The raw S and <p^2> read ONCE, from the raw basis's one cached copy (user ruling Q1 2026-12-13), and handed to every irrep block.
    const SpatialIrrep rawSym(rawIBS->GetSymt());
    const auto rawS=rawBasis->GetOverlap().Of<double>()[rawSym], rawT=rawBasis->GetKinetic().Of<double>()[rawSym];
    // The adapted set serves density fits exactly when the raw one does (libcint's does not): the factory's choice of class.
    using namespace ::qchem::BasisSet::Gaussian;
    const auto* rawDFT=dynamic_cast<const ::qchem::BasisSet::BasisSet_DFT<double>*>(rawBasis.get());
    SymmetryAdaptedBasisSet* sab = rawDFT ? new SymmetryAdaptedBasisSet_DFT(rawIBS, rawS, rawT, group, sorted, *rawDFT)
                                          : new SymmetryAdaptedBasisSet    (rawIBS, rawS, rawT, group, sorted);
    sab->KeepAlive(rawBasis);                    // self-contained: holds the raw basis alive
    return sab;
}

} //namespace
