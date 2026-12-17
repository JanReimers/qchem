// File: Calculation/Internal/Imp/DeckHelpers.C  the deck's small shared helpers: its refusal, eV, postSCF names, q-meshes, gates, the basis block
// Part of qchem.Deck.Internal (D-DECK-SRP, lane A 2026-12-17): the deck's shared implementation, imported by qchem.Deck's Imp units only.
module;
#include <cstdio>
#include <fcntl.h>
#include <unistd.h>
module qchem.Deck.Internal;
import qchem.Deck;
import std.compat;
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)

import qchem.BasisSet.Lattice.BasisSet;    // CellImages, GPWTolerances
import qchem.Hamiltonian.Factory;           // VxcFit, HubbardManifold
import qchem.SCFAccelerator.Factory;        // SCFAccelerators::Type
import qchem.SCFRecipe;                     // SCFRecipe, AdmitRecipe, FillRecipeKnobs, ResolveStageMixer: `scf.recipe` and the stage's mixer, refused at --check
import qchem.ChargeDensity.Seed;            // SeedStrategy
import qchem.LASolver;                      // qchem::Ortho
import qchem.LASolver.OverlapConditioning;  // ConditioningFloor (MakeBasisContractions' default floor)
import qchem.Types;
import qchem.Materials;
import qchem.SolidCalculation;
import qchem.Lattice_3D;
import qchem.BasisSet;
import qchem.BasisSet.Gaussian.Point.BasisFiles;   // BasisFileOfName / BasisFileChecksum: a basis is named by its file stem
import qchem.Reporting;
import qchem.Pseudopotential.Set;           // PseudopotentialSet -- the run's PP, which the basis file's provenance is checked against
import qchem.Outcome;
import qchem.BasisSet.Lattice.BasisSet;   // VetStageTrim, GPWParams
import qchem.BasisSet.Gaussian.Point.LMultipletTrim;
import qchem.RunPolicy;
import qchem.Policy;                        // policy::Report: the two-run split files its row
import qchem.PartitionPolicy;               // policy::PartitionForcesRefusal: the Vet pre-flight of a gradient / relax
import qchem.PeriodicTable;                 // the material's element symbols, for an inlined basis
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94Import;   // SubsetBasis: the elements a deck inlines
import qchem.XCRhoPolicy;                   // RefuseUnroutedGradient: Vet refuses a GGA as the setup will
import qchem.SetupDecisions;                // ResolveAcceleratorParams / SolidAcceleratorDefaults: the record's resolved accelerator chain
import qchem.SolidSetup;                    // SolidQuadratureMesh: the cell's XC mesh, defaulted as the setup does
import qchem.SCFState;                      // AddLMultiplets: the basis as a saved state identifies it
import qchem.Mesh.XCPolicy;                 // QuadratureMeshDefault
import qchem.XCRoutePolicy;                 // policy::RefuseRecipeUnderAuto (a recipe field under cellKind Auto is refused at resolve)
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.StructureData;   // KindOf
import qchem.MoleculeSetup;        // MoleculeSetup::Admit, MoleculeQuadratureMesh: a molecule deck's setup (P0c)
import qchem.MoleculeCalculation;  // MoleculeCalculation::Prepare
import qchem.AtomCalculation;      // AtomCalculation::Prepare, kAtomMeshDefault: an atom deck's (P0c)
import qchem.GeometryOptimizer;    // GeometryOptimizer, OptimizerOptions: the relax action


namespace qchem::deck
{

[[noreturn]] void RefuseDeck(const std::string& message)
{
    policy::Report("Deck", "refused", policy::Verdict::Refuse, message);
    throw DeckRefused(message);
}

//! The JSON speaks eV (what the literature quotes); RAM is atomic units.  Writing back must give the SAME double on reload, or a record would not
//! reproduce bit-for-bit: pick the shortest-printing eV value whose conversion lands exactly on \a Ha.
double ToEV(double Ha)
{
    const double x=Ha*kHaToEV;
    double best=x; size_t bestLen=std::string::npos;
    double cand[5]={x, std::nextafter(x,1e300), std::nextafter(x,-1e300), std::nextafter(std::nextafter(x,1e300),1e300), std::nextafter(std::nextafter(x,-1e300),-1e300)};
    for (double c : cand)
        if (c/kHaToEV==Ha) { const size_t len=json(c).dump().size(); if (len<bestLen) { best=c; bestLen=len; } }
    return best;
}

const char* PostName(PostAction::Kind k)
{
    switch (k)
    {
    case PostAction::Kind::EstimateHubbardU:        return "estimateHubbardU";
    case PostAction::Kind::HubbardLoop:             return "hubbardLoop";
    case PostAction::Kind::IndependentResponse:     return "independentResponse";
    case PostAction::Kind::HubbardLinearResponse:   return "hubbardLinearResponse";
    case PostAction::Kind::HubbardFiniteDifference: return "hubbardFiniteDifference";
    case PostAction::Kind::GridAudit:               return "gridAudit";
    case PostAction::Kind::EggBox:                  return "eggBox";
    case PostAction::Kind::MeshAudit:             return "meshAudit";
    case PostAction::Kind::Displace:                return "displace";
    case PostAction::Kind::Gradient:                return "gradient";
    case PostAction::Kind::Relax:                   return "relax";
    case PostAction::Kind::CoulombAudit:            return "coulombAudit";
    }
    throw std::logic_error("deck: PostAction kind");
}

//! `nq`: an integer n (the cubic n x n x n shorthand, what most decks want) or [n1,n2,n3] like `kmesh` (a supercell gate's 2x1x1).  Written back
//! in the same two forms, so a cubic deck round-trips unchanged.
json QMeshJson(const ivec3_t& q)
{
    if (q.x==q.y && q.y==q.z) return q.x;
    return json::array({q.x,q.y,q.z});
}

//! Is \a g looser than \a t?  An OFF gate is looser than any threshold.
bool LooserThan(const Gate& g, double t) {return !g || *g>t;}

json GateJson(const Gate& g) {return g ? json(*g) : json("off");}   //!< a gate as a deck spells it: a number, or "off"

//! An INLINE basis as a file the reader can open: written once to <temp>/qchem-inline-bases/<FNV-1a of the text>.bsd (content-
//! addressed, so a second deck with the same text reuses it and the file's checksum IS the text's), via a temporary and a rename.
std::string MaterializedBasis(const std::vector<std::string>& lines)
{
    namespace fs=std::filesystem;
    std::string text;
    for (const std::string& l : lines) text+=l+"\n";
    unsigned long long h=1469598103934665603ULL;
    for (unsigned char c : text) { h^=c; h*=1099511628211ULL; }
    char hex[32]; std::snprintf(hex, sizeof hex, "%016llx", h);
    const fs::path dir=fs::temp_directory_path()/"qchem-inline-bases", path=dir/(std::string(hex)+".bsd");
    if (!fs::exists(path))
    {
        fs::create_directories(dir);
        const fs::path tmp=dir/(std::string(hex)+".tmp"+std::to_string(::getpid()));
        { std::ofstream out(tmp); out<<text; if (!out) throw std::runtime_error("deck: cannot write the inline basis to "+tmp.string()); }
        fs::rename(tmp, path);
    }
    return path.string();
}

//! Whether a stated basis.file is one of the SHIPPED BasisSetData files (a bare name, or a path into that directory): those stay a
//! path; any other file is inlined (user ruling 2026-11-10).
bool ShippedBasisFile(const std::string& file)
{
    if (file.find('/')==std::string::npos) return true;
    std::error_code ec;
    return std::filesystem::equivalent(std::filesystem::path(file).parent_path(),
                                       std::filesystem::path(BasisSet::Gaussian::BasisFile("dzvp.bsd")).parent_path(), ec);
}

//! The deck's basis block as the setup's RECIPE (the trim stated, or vetted once by SolidSetup::Resolve).
GaussianBasisRecipe RecipeOf(const RunSpec::Basis& b)
{
    GaussianBasisRecipe r{.file=b.inlineBsd.empty() ? b.file : MaterializedBasis(b.inlineBsd), .autoTrim=b.autoTrim, .angular=b.angular};
    // A REGISTERED name keeps its typed handle; any other stem in the data directory is read as that file.
    if (!BasisSet::Gaussian::RegisteredBasis(b.data, r.data) && r.file.empty()) r.file=BasisSet::Gaussian::BasisFileOfName(b.data);
    for (const auto& t : b.trim) r.trim.removed.push_back({t.Z, t.l, rvec_t(1,t.alpha)});
    return r;
}

} // namespace qchem::deck
