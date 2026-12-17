// File: Calculation/Imp/DeckFiles.C  a deck's files: --set, the revision claim and write, LoadDeck and the paths it resolves
// One job of qchem.Deck's implementation (D-DECK-SRP, lane A 2026-12-17; the jobs are listed in Internal/Deck.C).
module;
#include <cstdio>
#include <fcntl.h>
#include <unistd.h>
module qchem.Deck;
import qchem.Deck.Internal;   // the deck's shared implementation (D-DECK-SRP); its Imp units only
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

//=== --set =======================================================================================
void ApplySet(json& deck, std::string_view assignment)
{
    const size_t eq=assignment.find('=');
    if (eq==std::string_view::npos || eq==0) throw std::runtime_error("deck: --set needs path=value, got '"+std::string(assignment)+"'");
    const std::string path(assignment.substr(0,eq)), valueText(assignment.substr(eq+1));
    json value = json::parse(valueText, nullptr, /*exceptions*/false);
    if (value.is_discarded()) value=valueText;                       // a bare word is a string
    json* at=&deck;
    for (size_t b=0; b<=path.size();)
    {
        const size_t e=std::min(path.find('.',b), path.size());
        const std::string key=path.substr(b,e-b);
        if (key.empty()) throw std::runtime_error("deck: --set path '"+path+"' has an empty component");
        const bool last=e>=path.size();
        if (at->is_array())
        {
            const size_t idx=std::stoul(key);
            if (idx>=at->size()) throw std::runtime_error("deck: --set '"+path+"': index "+key+" is past the end of an array of "+std::to_string(at->size()));
            at=&(*at)[idx];
        }
        else
        {
            if (!at->is_object()) *at=json::object();
            at=&(*at)[key];
        }
        if (last) { *at=value; return; }
        b=e+1;
    }
}

//=== revisions ===================================================================================
std::filesystem::path ClaimRevision(const std::filesystem::path& dir, const std::string& name)
{
    std::filesystem::create_directories(dir);
    for (int n=1; n<=99999; ++n)
    {
        char num[16]; std::snprintf(num,sizeof num,"r%03d",n);
        const std::filesystem::path p=dir/(name+"."+num+".json");
        const int fd=::open(p.c_str(), O_WRONLY|O_CREAT|O_EXCL, 0644);   // atomic: exactly one claimant wins a number
        if (fd>=0) { ::close(fd); return p; }
    }
    throw std::runtime_error("deck: no free revision number for '"+name+"' in "+dir.string());
}

namespace
{
std::string Fnv1a(const std::filesystem::path& p)   // a checksum of the input deck, for the provenance block (identity, not security)
{
    std::ifstream in(p,std::ios::binary); unsigned long long h=1469598103934665603ULL; char c;
    while (in.get(c)) { h^=(unsigned char)c; h*=1099511628211ULL; }
    char b[32]; std::snprintf(b,sizeof b,"%016llx",h); return b;
}
}

void WriteRevision(const std::filesystem::path& path, const json& resolved, const Provenance& prov)
{
    json out;
    out["deck"]={{"schema",kSchemaVersion},{"codeVersion",prov.codeVersion}};
    json pv={{"commandLine",prov.commandLine},{"overrides",prov.overrides},{"ignoredEnvironment",prov.ignoredEnvironment},
                   {"activeEnvironment",prov.activeEnvironment}};
    if (!prov.policyResolved.empty()) pv["policyResolved"]=prov.policyResolved;
    if (!prov.restartedFrom.empty())  pv["restartedFrom"]=prov.restartedFrom;
    if (!prov.basisFile.empty())      { pv["basisFile"]=prov.basisFile; pv["basisChecksum"]=prov.basisChecksum; }
    if (!prov.inputDeck.empty())
    {
        pv["inputDeck"]=prov.inputDeck.string();
        if (std::filesystem::exists(prov.inputDeck))
        {
            pv["inputDeckChecksum"]=Fnv1a(prov.inputDeck);
            std::ifstream in(prov.inputDeck); const json src=json::parse(in,nullptr,false);
            if (src.is_object() && src.contains("deck") && src.contains("run")) pv["parent"]=prov.inputDeck.filename().string();   // started from a revision: the lineage
        }
    }
    out["provenance"]=pv;
    out["run"]=resolved;
    std::ofstream os(path,std::ios::trunc);
    if (!os) throw std::runtime_error("deck: cannot write "+path.string());
    os<<out.dump(2)<<"\n";
}

//! The repo this build reads its shipped data from: the parent of BasisSetData (BASISSET_DATA_PATH, fixed at configure time).
static std::filesystem::path RepoRoot()
{
    return std::filesystem::path(BasisSet::Gaussian::BasisFile("dzvp.bsd")).parent_path().parent_path();
}

//! Whether \a p lies inside \a root (both made canonical as far as they exist; neither need exist).
static bool IsUnder(const std::filesystem::path& p, const std::filesystem::path& root)
{
    std::error_code ec;
    const std::filesystem::path a=std::filesystem::weakly_canonical(p,ec), r=std::filesystem::weakly_canonical(root,ec);
    auto ai=a.begin();
    for (auto ri=r.begin(); ri!=r.end(); ++ri, ++ai)
        if (ri->empty()) break;                         // a trailing separator
        else if (ai==a.end() || *ai!=*ri) return false;
    return true;
}

//! A deck that states an ABSOLUTE path into the repo runs on one machine only: the 11 campaign decks that named
//! /home/janr/Code/qchem6/BasisSetData/... or a per-user states directory failed `Deck.EveryShippedDeckVets` on the cloud cpx62
//! (OpenWork §3, 2026-11-28).  Refused here, on the RAW payload, because ResolveBasisFile then makes a deck-relative path absolute.
//! A basis.file whose directory is ANY checkout's BasisSetData/ is refused too (another tree's copy of a shipped file).
static void RefuseAbsolutePathIntoTheRepo(const json& payload, const std::filesystem::path& deckPath)
{
    namespace fs=std::filesystem;
    const fs::path root=RepoRoot();
    auto refuse=[&](const std::string& key, const fs::path& p, const std::string& instead)
    {
        throw std::runtime_error("deck: "+deckPath.string()+": "+key+" '"+p.string()+"' is an absolute path into the repo, so the deck "
                                 "runs on this machine only -- To fix this, please state "+key+" "+instead);
    };
    if (payload.contains("basis") && payload["basis"].contains("file") && payload["basis"]["file"].is_string())
    {
        const fs::path f=payload["basis"]["file"].get<std::string>();
        const bool sharedFile = f.parent_path().filename()=="BasisSetData";
        if (f.is_absolute() && (sharedFile || IsUnder(f,root)))
            refuse("basis.file", f, sharedFile ? "\""+f.filename().string()+"\" (a bare name is a shipped BasisSetData file)"
                                               : "\""+fs::weakly_canonical(f).lexically_relative(fs::weakly_canonical(root)).string()+"\" (a relative path resolves from the deck's "
                                                 "directory, then the repo root)");
    }
    if (payload.contains("state") && payload["state"].is_object())
        for (const char* key : {"save","restartFrom"})
            if (payload["state"].contains(key) && payload["state"][key].is_string())
            {
                const fs::path s=payload["state"][key].get<std::string>();
                if (s.is_absolute() && IsUnder(s,root))
                    refuse(std::string("state.")+key, s, "\""+s.lexically_relative(deckPath.parent_path()).string()+"\" (relative to the deck), "
                           "or a bare name for <out>/states/<name>.h5");
            }
}

void ResolveBasisFile(json& payload, const std::filesystem::path& deckDir)
{
    if (!payload.contains("basis") || !payload["basis"].contains("file")) return;
    const std::filesystem::path f=payload["basis"]["file"].get<std::string>();
    if (!f.is_relative()) return;
    if (std::filesystem::exists(deckDir/f)) payload["basis"]["file"]=(deckDir/f).string();
    else if (f.has_parent_path() && std::filesystem::exists(RepoRoot()/f))
    {
        // A shipped file stays its BARE name, so the resolved deck (the revision record) never holds this machine's repo path.
        const bool shipped = f.parent_path()=="BasisSetData";
        payload["basis"]["file"] = shipped ? f.filename().string() : (RepoRoot()/f).string();
    }
}

//! A relative \c state.restartFrom PATH (it has a '/' or an .h5 suffix: restartFrom's rule) resolves from the DECK's directory, so
//! rundeck and --check find the same file from any working directory (OpenWork §3H, 2026-12-12: a campaign deck's "../../../<M>/states/x.h5"
//! read "no saved state" when rundeck ran elsewhere, because Run and Vet tested the path against the process cwd).  A bare NAME stays a
//! name: it means <out>/states/<name>.h5, which Run and Vet resolve against the run's output directory.
static void ResolveRestartFrom(json& payload, const std::filesystem::path& deckDir)
{
    if (!payload.contains("state") || !payload["state"].is_object() || !payload["state"].contains("restartFrom")) return;
    if (!payload["state"]["restartFrom"].is_string()) return;
    const std::string r=payload["state"]["restartFrom"].get<std::string>();
    const bool isPath = r.find('/')!=std::string::npos || (r.size()>3 && r.substr(r.size()-3)==".h5");
    const std::filesystem::path f=r;
    if (isPath && f.is_relative()) payload["state"]["restartFrom"]=(std::filesystem::absolute(deckDir)/f).lexically_normal().string();
}

json LoadDeck(const std::filesystem::path& path, const std::string& currentCodeVersion)
{
    std::ifstream in(path);
    if (!in) throw std::runtime_error("deck: cannot read "+path.string());
    json j;
    try { j=json::parse(in); } catch (const json::exception& e) { throw std::runtime_error("deck: "+path.string()+": "+e.what()); }
    if (!j.contains("run")) { RefuseAbsolutePathIntoTheRepo(j,path); ResolveBasisFile(j,path.parent_path()); ResolveRestartFrom(j,path.parent_path()); return j; }   // a hand-written deck: the payload IS the file
    const json& h=j.value("deck",json::object());
    if (h.value("schema",0) > kSchemaVersion)
        throw std::runtime_error("deck: "+path.string()+" has schema "+std::to_string(h.value("schema",0))+", newer than this code's "+std::to_string(kSchemaVersion));
    if (h.value("codeVersion",std::string()) != currentCodeVersion)
        std::fprintf(stderr,"[deck] WARNING: %s was written by code version '%s', this is '%s' -- the run may not reproduce\n",
                     path.c_str(), h.value("codeVersion",std::string()).c_str(), currentCodeVersion.c_str());
    json payload=j.at("run");
    RefuseAbsolutePathIntoTheRepo(payload,path);
    ResolveBasisFile(payload,path.parent_path());
    ResolveRestartFrom(payload,path.parent_path());
    return payload;
}

} // namespace qchem::deck
