// The Coulomb integrals <ab|1/r|f> of water's whole orbital basis set against a fit basis: project a density on the fit functions, and build the
// matrix of a fitted potential, without a loop over symmetry blocks.
import std;
import qchem.BasisSet;
import qchem.BasisSet.BlockedPairProjection;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.Structure;
import qchem.Blaze;
using namespace qchem;
using namespace qchem::BasisSet;

std::unique_ptr<Real_BS> Orbitals(const Molecule& m)
{
    using namespace qchem::BasisSet::Gaussian;
    return std::unique_ptr<Real_BS>(Factory(BasisSetData::DZVP, &m, Engine::MnD, Angular::Cartesian));
}
const Real_OIBS& FirstBlock(const Real_BS& bs)
{
    for (auto b : bs.Iterate<Real_OIBS>()) return *b;
    throw std::logic_error("a basis set with no blocks");
}

int main()
{
    Molecule water;
    water.Insert(Site{8, rvec3_t(0, 0, 0)});
    water.Insert(Site{1, rvec3_t(0, 1.43, 1.11)});
    water.Insert(Site{1, rvec3_t(0,-1.43, 1.11)});
    const auto orbitals = Orbitals(water), others = Orbitals(water);
    const auto& set = RequireDFT(&*orbitals, "the sample");
    const std::shared_ptr<const rFIT_CD_ABS> fit(set.CreateCDFitBasisSet(&water, {.fitFile="A1_coul"}));

    const auto tables = set.Repulsion3C(fit);                                // one table per irrep; copies share them
    const auto& block = FirstBlock(*orbitals);                               // no symmetry imposed, so this is the only block
    const std::size_t n = block.GetNumFunctions();
    hmat_t<double> D(n);                                                     // any density matrix: here one electron in each function
    for (std::size_t i = 0; i < n; i++) D(i,i) = 1;

    const rvec_t p = tables.Contract({{.real = &block}}, {FoldBlockD(D)}).Vector();   // (rho|f) for every fit function f
    rvec_t c(p.size());
    for (std::size_t f = 0; f < c.size(); f++) c[f] = 1.0/double(f+1);       // coefficients of some fitted density
    const auto J = tables.ContractAdjoint(Projections(c));                   // its Coulomb matrix, block by block
    const auto Jb = J.Of<double>()[SpatialIrrep(block.GetSymt())];

    double trace = 0, sum = 0;                                               // the two are one energy: Tr(D J) = c.p
    for (std::size_t i = 0; i < n; i++) trace += Jb(i,i);
    for (std::size_t f = 0; f < c.size(); f++) sum += c[f]*p[f];
    std::cout << tables.size() << " table, " << p.size() << " fit functions: Tr(DJ) = " << trace << " Ha, c.p = " << sum << " Ha\n";

    // The same irrep label on another basis set's block: its functions are not the ones the integrals were made of.
    bool refused = false;
    try {(void)tables.Table<double>(FirstBlock(*others));}
    catch (const std::logic_error& e) {refused = true; std::cout << "refused: " << e.what() << "\n";}

    return refused && std::abs(trace - sum) < 1e-12*std::abs(sum) ? 0 : 1;
}
