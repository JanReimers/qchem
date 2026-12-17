// File: Calculation/Internal/Imp/DeckRelax.C  postSCF relax and displace: geometry moves from a deck's converged run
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


// postSCF displace: the deck's own setup (re-resolved: an UNSIZED one, so the session's reference pilot sizes it on max|dH_ij|), the
// reference at the deck's positions, then each point -- all through ONE SolidSession, so every point shares the reference's frozen
// basis recipe and rasters.  The main run is not reused: it was sized as an Energy.  No saved state (the main run's file is the deck's).
DisplaceResult Displace(const RunSpec& specIn, const std::vector<RunSpec::PostAction::Move>& moves, std::shared_ptr<RunControl> control)
{
    RunSpec spec=specIn;
    const Materials::Material mat=Resolve(spec);
    spec.opts.solid.orbitalBasis=spec.basis.family; spec.opts.solid.planeWaveEcut=spec.basis.ecut;
    spec.opts.saveStateTo.clear();
    std::vector<SCFStage> stages;
    for (const auto& st : spec.Stages()) stages.push_back({st.scf,st.accelerator,st.recipe});   // the whole recipe: the session seeds, it never restarts
    SolidSession S(SetupOf(spec, mat, stages), stages);
    S.Control(control);   // the front end's commands reach every displaced point (OpenWork "Run control" remainder 2)
    const PESGeometry ref=S.Reference();
    DisplaceResult out;
    std::cout<<"[displace] reference: the deck's positions ("<<ref.R.size()<<" atoms), one SolidSession for "<<moves.size()<<" point(s)"<<std::endl;
    // Each point in a row of its own: the point writes its timing breakdown (and anything else it reports) one level in.
    auto p0=[&]{ const qchem::report::Row row("displacePoints"); return S.ConvergeAt(ref.cell, ref.R); }();
    if (!p0) { out.failure0=p0.Error().details; return out; }
    out.E0=p0->energy; out.it0=p0->iterations;
    bool ok=true;
    for (size_t k=0;k<moves.size();++k)
    {
        std::vector<rvec3_t> R=ref.R;
        if (moves[k].atoms.empty()) for (auto& r : R) r+=moves[k].delta;
        else                        for (size_t a : moves[k].atoms) R[a]+=moves[k].delta;
        auto p=[&]{ const qchem::report::Row row("displacePoints"); return S.ConvergeAt(ref.cell, R); }();
        DisplaceResult::Point q;
        if (p) { q.energy=p->energy; q.iterations=p->iterations; }
        else   { q.failure=p.Error().details; ok=false; }
        std::ostringstream os;
        if (p) os<<"E "<<std::setprecision(12)<<p->energy<<" Ha, dE "<<std::scientific<<std::setprecision(6)<<p->energy-*out.E0<<" Ha, "<<p->iterations<<" iterations";
        else   os<<"FAILED: "<<q.failure;
        std::cout<<"[displace] point "<<k<<": "<<os.str()<<std::endl;
        out.points.push_back(std::move(q));
    }
    out.ok=ok;
    return out;
}

//=== relax: a geometry relaxation from the converged run (lane A 2026-12-02; lane H's battery plan, items 2-6) =========================
//! THE CELL RELAX'S STRAIN ALLOWANCE when the deck states none (policy "RelaxCellStrainAllowance"): every size of the run is decided on
//! the reference cell grown by it, so the session can follow the cell (doc/Records/CellHalf_Design.md §3).  5 %: a relaxed LDA/GGA(+U)
//! lattice constant sits within 1-3 % of the experimental one a deck starts from, so 5 % holds it with margin; the price is every raster
//! and G set sized ~5 % larger per axis (~16 % more points).  A stated value wins.
inline constexpr double kRelaxCellStrainAllowance = 0.05;
void ApplyRelaxPolicies(RunSpec& spec)
{
    for (const auto& a : spec.postSCF)
        if (a.kind==RunSpec::PostAction::Kind::Relax && a.cell && !(spec.opts.solid.cellStrainAllowance>0.0))
        {
            spec.opts.solid.cellStrainAllowance=kRelaxCellStrainAllowance;
            policy::Report("RelaxCellStrainAllowance", "solid.cellStrainAllowance "+std::to_string(kRelaxCellStrainAllowance)+" (a cell relax)",
                           policy::Verdict::Choose, "a cell relax follows the cell only within an allowance and the deck states none: every size "
                           "is decided on the reference cell grown by it, so the run's rasters and G sets are ~5% larger per axis (state "
                           "solid.cellStrainAllowance to choose)", policy::Cost{}, json{{"allowance",kRelaxCellStrainAllowance}});
        }
}

//! A PES that records every point the optimizer asks of the session (the history's E, iterations, rasters, time and geometry) and, after
//! each, writes the lowest-energy point so far back as a deck (\c onBest): the relax is resumable from that deck if it is killed.
class RecordingSurface : public virtual PotentialEnergySurface
{
public:
    struct Record
    {
        PESGeometry           geometry;
        std::optional<double> energy;
        size_t                iterations=0;
        std::string           rasters;   //!< "piloted" | "frozen" | "held" (the converged run itself, no SCF)
        double                seconds=0.0;
        std::string           failure;
    };
    RecordingSurface(SolidSession& s, std::function<void(const Record&)> onBest) : itsS(s), itsOnBest(std::move(onBest)) {}
    PESGeometry Reference() const override {return itsS.Reference();}
    Outcome<PESPoint, PESFailure> ConvergeAt(const std::optional<rmat3d_t>& cell, const std::vector<rvec3_t>& R, const PESRequest& want) override
    {
        Record r;
        r.geometry=itsS.Reference(); r.geometry.cell=cell; r.geometry.R=R;
        const auto t0=std::chrono::steady_clock::now();
        auto p=itsS.ConvergeAt(cell, R, want);
        r.seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
        if (p) { r.energy=p->energy; r.iterations=p->iterations; r.rasters= records.empty() ? "held" : itsS.LastPointRasters(); }
        else     r.failure=p.Error().details;
        records.push_back(r);
        if (r.energy && (!itsBest || *r.energy<*itsBest)) { itsBest=r.energy; if (itsOnBest) itsOnBest(r); }
        return p;
    }
    std::vector<Record> records;
private:
    SolidSession&                     itsS;
    std::function<void(const Record&)> itsOnBest;
    std::optional<double>             itsBest;
};

//! The deck's structure at \a g, as an inline materials.json entry: the run's own cell (its atom order and spin flips) with the lattice
//! and the positions replaced.  \a name names it, \a comment says where it came from.
static json RelaxedEntry(const Structure& st, const std::string& pp, const PESGeometry& g, const std::string& name, const std::string& comment)
{
    const rmat3d_t& A=*g.cell;
    json vecs=json::array();
    for (size_t j=1;j<=3;j++) vecs.push_back({A(1,j),A(2,j),A(3,j)});   // the lattice vectors are the cell matrix's COLUMNS
    const rmat3d_t Ainv=Invert(A);
    json atoms=json::array();
    size_t k=0;
    st.ForEachSite([&](int Z, const rvec3_t&, bool flip)
    {
        if (k>=g.R.size()) throw std::logic_error("relax: the geometry has fewer positions than the structure's atoms");
        const rvec3_t f=Ainv*g.R[k++];
        json at={{"el",thePeriodicTable().GetSymbol(Z)},{"frac",{f.x,f.y,f.z}}};
        if (flip) at["spin"]=-1;
        atoms.push_back(at);
    });
    json e={{"name",name},{"comment",comment},{"lattice",{{"vectors_bohr",vecs}}},{"atoms",atoms}};
    if (!pp.empty()) e["pp"]=pp;
    return e;
}

RelaxResult RunRelax(const RunSpec& spec, const RunSpec::PostAction& a, std::unique_ptr<SolidCalculation> calc,
                            const std::vector<SCFStage>& stages, const std::filesystem::path& revision)
{
    using PA=RunSpec::PostAction;
    RelaxResult out;
    const auto S=calc->SizedSetup();
    const Materials::Material mat=[&]{ RunSpec s=spec; return Resolve(s); }();
    // A RESUMED relax (its deck's state.restartFrom): how its point 0 came back -- an exact resume (the saved point's grids and density, one
    // Fock build or so) or a warm start, and its SCF iterations (lane H item 6's gate reads both).
    if (const auto& rs=calc->RestartedFrom())
    {
        const auto R0=calc->Result();
        out.record["resume"]={{"state",rs->path},{"exact",rs->exact},{"warm",rs->warm},{"scfIterations",R0 ? R0->IterationCount() : 0}};
    }
    // THE SESSION: the converged run is its first point (no second SCF); every later point carries D and samples on its rasters.
    SolidSession session(std::move(calc), stages);
    const PESGeometry ref=session.Reference();
    // THE MAP: the group the geometry keeps (DetectedOps on a free run, the setup's kept ops on an imposed one; P1 for group none).
    const std::vector<Symmetry::SymOp> ops= a.group==PA::RelaxGroup::None ? S->KeptOps(S->lattice)
                                          : S->imposed ? S->KeptOps(S->lattice) : S->DetectedOps(S->lattice);
    double aMax=0.0;   // the map's symmetry check at the detection tolerance, in bohr (as MakeSolidGeometryRun)
    for (size_t j=1;j<=3;j++) aMax=std::max(aMax, std::sqrt((*ref.cell)(1,j)*(*ref.cell)(1,j)+(*ref.cell)(2,j)*(*ref.cell)(2,j)+(*ref.cell)(3,j)*(*ref.cell)(3,j)));
    std::unique_ptr<const CoordinateMap> map;
    size_t nInt=0, nCell=0;
    if (a.cell)
    {
        if (!(S->opts.solid.cellStrainAllowance>0.0))
            throw std::logic_error("relax: a cell relax on a setup with no strain allowance (ApplyRelaxPolicies sets one)");
        auto m=std::make_unique<const CellWyckoffMap>(ref, ops, ElasticModel{}, 1e-4*aMax);
        nInt=m->InternalDimension(); nCell=m->CellDimension(); map=std::move(m);
    }
    else { auto m=std::make_unique<const WyckoffMap>(ref, ops, 1e-4*aMax); nInt=m->Dimension(); map=std::move(m); }
    out.record["map"]={{"groupOrder",ops.size()},{"wyckoffParameters",nInt},{"strains",nCell},
                       {"group",NameOf(a.group,kRelaxGroup)},{"strainAllowance",S->opts.solid.cellStrainAllowance}};
    std::cout<<"[relax] "<<nInt<<" Wyckoff parameter(s) + "<<nCell<<" strain(s) of a "<<ops.size()<<"-op group; the converged run is point 0"<<std::endl;

    // THE WRITE-BACK: after every point, the lowest-energy one so far as a deck that resumes the relax (and starts the next run from it).
    const std::string base=spec.StructureName();
    const std::string relaxedName= base.size()>8 && base.substr(base.size()-8)=="_relaxed" ? base : base+"_relaxed";
    const std::filesystem::path deckPath=revision.parent_path()/(revision.stem().string()+".relaxed.json");
    // THE RESUME (lane H item 6): beside the deck, the lowest point's SCF STATE (states/<stem>.relaxed.h5, which the deck's state.restartFrom
    // names, so its first SCF resumes exactly on the grids it ran on: PrepareGeometryRestart) and the optimizer's CURVATURE (relax.hessian).
    const std::string stateName=revision.stem().string()+".relaxed";
    const std::filesystem::path statePath=revision.parent_path()/"states"/(stateName+".h5");
    double bestE=0.0;
    std::optional<PESGeometry> bestGeometry;
    GeometryOptimizer* optimizer=nullptr;   // the run's, once built: the deck carries its current curvature
    auto writeDeck=[&]
    {
        if (!a.writeDeck || !bestGeometry) return;
        RunSpec d=spec;
        std::ostringstream c; c<<std::setprecision(12)<<"relaxed from "<<base<<" by "<<revision.stem().string()<<": E "<<bestE<<" Ha at this geometry";
        d.inlineStructure=RelaxedEntry(*S->structure, mat.pp, *bestGeometry, relaxedName, c.str());
        d.structure.clear();
        d.state.restartFrom=stateName;   // a bare name: <the run's outDir>/states/<stem>.relaxed.h5
        for (auto& p : d.postSCF)
            if (p.kind==PA::Kind::Relax)
            {
                p.hessian.clear(); p.trustRadius=0.0;
                if (const auto c= optimizer ? optimizer->Carried() : std::nullopt; c && c->curvature.rows()>0)
                {
                    const rmat_t& H=c->curvature;
                    for (size_t i=0;i<H.rows();++i) { std::vector<double> row; for (size_t j=0;j<H.columns();++j) row.push_back(H(i,j)); p.hessian.push_back(row); }
                    p.trustRadius=c->trustRadius;
                }
            }
        std::ofstream os(deckPath, std::ios::trunc);
        os<<ToJson(d).dump(2)<<"\n";
    };
    auto onBest=[&](const RecordingSurface::Record& r)
    {
        bestE=*r.energy;
        bestGeometry=r.geometry;
        if (!a.writeDeck) return;
        std::filesystem::create_directories(statePath.parent_path());
        session.Current()->SaveState(statePath.string());   // the point the surface just converged is the session's current one
        writeDeck();
    };
    RecordingSurface surface(session, onBest);

    OptimizerOptions o=OptimizerOptions::FromEps(a.eps.value_or(spec.opts.accuracy.eps));
    o.maxSteps=a.maxSteps;
    o.algorithm= a.algorithm==PA::RelaxAlgorithm::BFGS_RFO ? OptimizerOptions::Algorithm::BFGS_RFO
               : a.algorithm==PA::RelaxAlgorithm::L_BFGS   ? OptimizerOptions::Algorithm::L_BFGS : OptimizerOptions::Algorithm::Auto;
    GeometryOptimizer run(surface, *map, o);
    optimizer=&run;
    // A CARRIED CURVATURE (a deck the relax wrote): BFGS starts from what it learned, at the trust radius it had reached.  Its size must be the
    // map's, and the stepper must carry one (BFGS-RFO does, L-BFGS does not): else the model Hessian, said so (policy RelaxCurvature).
    if (!a.hessian.empty())
    {
        rmat_t H(a.hessian.size(), a.hessian.size());
        for (size_t i=0;i<a.hessian.size();++i) for (size_t j=0;j<a.hessian.size();++j) H(i,j)=a.hessian[i][j];
        const bool carries=run.Seed({H, a.trustRadius});
        if (!carries || a.hessian.size()!=map->Dimension())
            policy::Report("RelaxCurvature", "the carried relax.hessian is NOT used: the model Hessian starts the relax", policy::Verdict::Warn,
                           !carries ? "the algorithm keeps no curvature matrix (L-BFGS keeps pairs) -- state algorithm bfgsRfo to carry it"
                                    : "it is "+std::to_string(a.hessian.size())+" x "+std::to_string(a.hessian.size())+" and this relax's map has "
                                      +std::to_string(map->Dimension())+" coordinates (the deck's group or cell flag changed)");
    }
    auto r=run.Run();
    out.record["curvature"]= run.CurvatureWasSeeded() ? "carried" : "model";
    if (run.CurvatureWasSeeded())
        policy::Report("RelaxCurvature", "the relax starts from the carried curvature (relax.hessian)", policy::Verdict::Choose,
                       "a resumed relax keeps what BFGS learned before it stopped (lane H item 6): the "+std::to_string(map->Dimension())
                       +"-coordinate Hessian its deck carries, not the model Hessian");
    writeDeck();   // once more at the end: the deck carries the FINAL curvature (every BFGS update, the last step's too)
    const std::vector<Optimize::Iteration>& hist= r ? r->history : r.Error().history;

    // THE HISTORY TABLE: one row per evaluation, the optimizer's numbers beside the point's (lane H item 3; item 5: what each point paid).
    json h=json::array();
    for (size_t k=0;k<surface.records.size();++k)
    {
        const auto& rec=surface.records[k];
        json row={{"index",k},{"scfIterations",rec.iterations},{"rasters",rec.rasters},{"seconds",rec.seconds}};
        if (rec.energy) row["energy"]=*rec.energy; else row["failure"]=rec.failure;
        if (k<hist.size())
        {
            const auto& it=hist[k];
            row["maxAbsG"]=it.maxGradient; row["rmsG"]=it.rmsGradient; row["step"]=it.stepLength; row["accepted"]=it.accepted;
        }
        json cell=json::array(); for (size_t j=1;j<=3;j++) cell.push_back({(*rec.geometry.cell)(1,j),(*rec.geometry.cell)(2,j),(*rec.geometry.cell)(3,j)});
        json R=json::array(); for (const auto& x : rec.geometry.R) R.push_back({x.x,x.y,x.z});
        row["cell_bohr"]=cell; row["R_bohr"]=R;
        h.push_back(row);
        std::cout<<"[relax] "<<std::setw(3)<<k<<"  "<<(rec.energy ? [&]{ std::ostringstream e; e<<"E "<<std::fixed<<std::setprecision(10)<<*rec.energy; return e.str(); }() : "FAILED")
                 <<std::scientific<<std::setprecision(3)<<(k<hist.size() ? "  max|g| " : "")<<(k<hist.size() ? hist[k].maxGradient : 0.0)
                 <<(k<hist.size() ? "  |s| " : "")<<(k<hist.size() ? hist[k].stepLength : 0.0)<<std::defaultfloat
                 <<"  scf "<<rec.iterations<<"  rasters "<<rec.rasters<<(k<hist.size() && !hist[k].accepted ? "  rejected" : "")<<std::endl;
    }
    out.record["history"]=h;
    out.record["thresholds"]={{"maxGradient",o.maxGradient},{"rmsGradient",o.rmsGradient},{"maxStep",o.maxStep},{"energyChange",o.energyChange},
                              {"eps",a.eps.value_or(spec.opts.accuracy.eps)}};
    if (a.writeDeck && !surface.records.empty()) out.record["deck"]=deckPath.string();
    std::ostringstream os;
    if (r)
    {
        out.ok=true;
        out.record["energy"]=r->value;
        const rmat3d_t& A=*r->geometry.cell; const rmat3d_t& A0=*ref.cell;
        double strain=0.0; for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) strain=std::max(strain, std::fabs(A(i,j)-A0(i,j)));
        os<<std::setprecision(12)<<"CONVERGED in "<<r->Steps()<<" steps ("<<surface.records.size()<<" points): E "<<r->value<<" Ha, dE "
          <<std::scientific<<std::setprecision(4)<<r->value-*surface.records.front().energy<<" Ha from the deck's geometry";
        if (a.cell) os<<", max|dA| "<<strain<<" bohr";
    }
    else
    {
        out.record["failure"]=r.Error().details;
        os<<"NOT CONVERGED after "<<surface.records.size()<<" points: "<<r.Error().details;
        if (!surface.records.empty()) os<<std::setprecision(12)<<"; the lowest point E "<<bestE<<" Ha";
    }
    if (a.writeDeck && !surface.records.empty()) os<<"; resume / continue from "<<deckPath.filename().string();
    out.summary=os.str();
    std::cout<<"[relax] "<<out.summary<<std::endl;
    return out;
}

} // namespace qchem::deck
