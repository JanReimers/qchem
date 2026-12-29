// File: src/Common/tests/Reporting.C  Tests for qchem.Reporting (the schema-check +
//   render tests that stand in for the compile-time key-safety we trade for json).
#include "gtest/gtest.h"
#include <algorithm>
#include <chrono>
#include <ctime>
#include <sstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <sys/resource.h>
#include <thread>
#include <vector>
#include <nlohmann/json.hpp>
import qchem.Reporting;
import qchem.Reporting.Render;   // RenderConsole, RenderJson
import qchem.Timing;      // the timing ledger
import qchem.Parallel;    // OuterFor, ScopedWorkerThreads: the parallel-region refusal

using namespace qchem::report;

// Hand-build a report shaped like the doc/RunReportPlan.md schema and assert its
// shape.  This IS the "compile-time-check replacement": if a writer helper later
// produces the wrong key/shape, a test like this catches it.
static json SampleRun()
{
    json r = json::object();
    r["meta"]  = { { "title", "H2O / LDA" }, { "nElectrons", 8 }, { "spinPolarized", false } };
    r["scf"]   = { { "standard", { { "nMaxIter", 50 }, { "mixer", "Ker" }, { "smearingkT", 0.0 } } } };
    r["basis"] = { { "name", "valence_lowq" }, { "nFunctions", 23 },
                   { "perIrrep", json::array({
                        { { "irrep", "A1" }, { "nFunctions", 9 }, { "cond", 12.3 } },
                        { { "irrep", "B2" }, { "nFunctions", 5 }, { "cond", 4.5 } } }) } };
    return r;
}

//! The newest filed run that Begin(name, stamp) keyed: its key is "<name>@<stamp>#<seq>", and the object keeps End order.
static const json& Filed(const std::string& nameAtStamp)
{
    const json* last=nullptr;
    for (auto it=GlobalReport().begin(); it!=GlobalReport().end(); ++it)
        if (it.key().rfind(nameAtStamp+"#",0)==0) last=&it.value();
    if (!last) throw std::logic_error("no run filed as "+nameAtStamp);
    return *last;
}
static bool IsFiled(const std::string& nameAtStamp)
{
    for (auto it=GlobalReport().begin(); it!=GlobalReport().end(); ++it) if (it.key().rfind(nameAtStamp+"#",0)==0) return true;
    return false;
}

//! A section filed whole by a caller that holds its json: a Section scope and one Set per key.  It stands in for the retired
//! root-anchored EmitSection (lane G 2026-12-16) in the tests whose claim is about runs, nesting or the timeline, not about it.
static void FileSection(const std::string& name, const json& section)
{
    Section s(name);
    for (auto it=section.begin(); it!=section.end(); ++it) Set(it.key(), it.value());
}

// -- schema shape -----------------------------------------------------------

TEST(Reporting, SchemaShape)
{
    const json r = SampleRun();
    ASSERT_TRUE(r.contains("meta"));
    ASSERT_TRUE(r.contains("basis"));
    EXPECT_EQ(r["meta"]["nElectrons"].get<int>(), 8);
    ASSERT_TRUE(r["basis"]["perIrrep"].is_array());
    EXPECT_EQ(r["basis"]["perIrrep"].size(), 2u);
    EXPECT_EQ(r["basis"]["perIrrep"][0]["irrep"].get<std::string>(), "A1");
}

// -- ordered_json keeps insertion order (sections must not sort alphabetically) --

TEST(Reporting, SectionsKeepInsertionOrder)
{
    json r = json::object();
    r["zeta"] = 1; r["alpha"] = 2; r["mu"] = 3;
    std::vector<std::string> keys;
    for (auto it = r.begin(); it != r.end(); ++it) keys.push_back(it.key());
    EXPECT_EQ(keys, (std::vector<std::string>{ "zeta", "alpha", "mu" }));
}

// -- generic renderer: layout inferred from structure -----------------------

TEST(Reporting, RenderKeyValueBlock)
{
    json meta = { { "title", "H2O" }, { "nElectrons", 8 } };
    std::ostringstream os;
    RenderConsole(meta, os);
    const std::string out = os.str();
    EXPECT_NE(out.find("title"), std::string::npos);
    EXPECT_NE(out.find("H2O"), std::string::npos);
    EXPECT_NE(out.find("nElectrons"), std::string::npos);
    EXPECT_NE(out.find('8'), std::string::npos);
}

TEST(Reporting, RenderArrayOfObjectsAsTable)
{
    // >=2 uniform objects -> a multi-column table: every irrep + column appears.
    json perIrrep = json::array({
        { { "irrep", "A1" }, { "nFunctions", 9 } },
        { { "irrep", "B2" }, { "nFunctions", 5 } } });
    std::ostringstream os;
    RenderConsole(perIrrep, os);
    const std::string out = os.str();
    EXPECT_NE(out.find("irrep"), std::string::npos);
    EXPECT_NE(out.find("nFunctions"), std::string::npos);
    EXPECT_NE(out.find("A1"), std::string::npos);
    EXPECT_NE(out.find("B2"), std::string::npos);
}

// THE UNIT TRAVELS WITH THE VALUE (Reporting split R4, user ruling 2026-12-23 "Carried with value"): the writer states it beside the
// value, the json carries it in the node's "@units" sidecar for every reader, and the console renders it -- the unit after a key/value
// line, in a table column's header, at the stated precision -- and never prints the sidecar.  A field without one: no unit, 6 figures.
TEST(Reporting, AUnitStatedBesideTheValueIsFiledInTheSidecarAndRendered)
{
    std::ostringstream os;
    SetConsole(os, Detail::Normal);
    Begin("units", "t1");
    {
        Section s("grids");
        Set("densityEcut", 22.912345678, Unit{"Ha", 6});
        Set("ramMB", 1234.56789, Unit{"MB", 1, true});
        Set("plain", 0.123456789);
        json row1={{"level",0L},{"ecut",22.9}}, row2={{"level",1L},{"ecut",11.45}};
        AddUnit(row1, "ecut", {"Ha", 4}); AddUnit(row2, "ecut", {"Ha", 4});
        Set("ladder", json::array({row1, row2}));
    }
    End();
    ClearConsole();
    const json& g=Filed("units@t1")["grids"];
    ASSERT_TRUE(g.contains(kUnitsKey));
    EXPECT_EQ(g[kUnitsKey]["densityEcut"]["unit"], "Ha");
    EXPECT_EQ(g[kUnitsKey]["ramMB"]["precision"], 1);
    EXPECT_TRUE(g[kUnitsKey]["ramMB"]["fixed"].get<bool>());
    EXPECT_FALSE(g[kUnitsKey].contains("plain")) << "a value written without a unit carries none";
    EXPECT_EQ(g["densityEcut"].get<double>(), 22.912345678) << "the json keeps the value whole; precision is the console's";
    const std::string out=os.str();
    EXPECT_NE(out.find("22.9123 Ha"), std::string::npos) << out;
    EXPECT_NE(out.find("1234.6 MB"), std::string::npos) << out;
    EXPECT_NE(out.find("0.123457"), std::string::npos) << "the generic default: 6 significant figures\n" << out;
    EXPECT_NE(out.find("ecut (Ha)"), std::string::npos) << "a table column takes its rows' unit in its header\n" << out;
    EXPECT_NE(out.find("11.45"), std::string::npos) << out;
    EXPECT_EQ(out.find(kUnitsKey), std::string::npos) << "the sidecar is read, never printed\n" << out;
}

// A Scope renders only what it changed, and with it those members' units: the sidecar is an object, which the scope's "what changed"
// skips, so it is carried for the members rendered (the conditioning summary printed lambdaMin unrounded until it was).
TEST(Reporting, AScopeRendersTheUnitsOfWhatItChanged)
{
    std::ostringstream os;
    SetConsole(os, Detail::Normal);
    Begin("scopeunits", "t1");
    {
        Section s("basis");
        { Scope c("conditioning"); Set("lambdaMin", 0.0269802, Unit{"", 3}); Set("ecut", 12.5, Unit{"Ha", 6}); }
    }
    End();
    ClearConsole();
    const std::string out=os.str();
    EXPECT_NE(out.find("0.027"), std::string::npos) << out;
    EXPECT_EQ(out.find("0.0269802"), std::string::npos) << "the scope dropped the unit's precision\n" << out;
    EXPECT_NE(out.find("12.5 Ha"), std::string::npos) << out;
    EXPECT_EQ(out.find(kUnitsKey), std::string::npos) << out;
}

// WithUnits is AddUnit over a json literal: the object a caller builds in one expression (a policy row's detail).
TEST(Reporting, WithUnitsFilesEachUnitInTheObjectsSidecar)
{
    const json o=WithUnits({{"lambdaMin",1.5e-7},{"n",3L}}, {{"lambdaMin",{"",3}}});
    EXPECT_EQ(o["lambdaMin"].get<double>(), 1.5e-7);
    EXPECT_EQ(o[kUnitsKey]["lambdaMin"]["precision"], 3);
    EXPECT_EQ(o[kUnitsKey]["lambdaMin"]["unit"], "");
    EXPECT_FALSE(o[kUnitsKey].contains("n"));
}

TEST(Reporting, EmptySectionsAreSkipped)
{
    json r = { { "populated", { { "k", "v" } } }, { "empty", json::object() } };
    std::ostringstream os;
    RenderConsole(r, os);
    EXPECT_EQ(os.str().find("empty"), std::string::npos);
    EXPECT_NE(os.str().find("populated"), std::string::npos);
}

// -- the sink: Begin/End keying, nesting, Depth -----------------------------

// -- UpsertRow: a keyed row at the cursor, replaced in place, deduplicated (EmitFold's filing, the Reporting split R6) ----------
TEST(Reporting, UpsertRowFilesAKeyedRowReplacesItInPlaceAndSaysWhenNothingChanged)
{
    ClearConsole();
    EXPECT_TRUE(UpsertRow("folds", "site", {{"site","A"},{"reps",1}})) << "no run open: nothing filed, but the caller still prints";
    Begin("Upsert", "2026-12-22T00:00:00");
    {
        Section s("builder");
        EXPECT_TRUE (UpsertRow("folds", "site", {{"site","A"},{"reps",4}}));
        EXPECT_TRUE (UpsertRow("folds", "site", {{"site","B"},{"reps",2}}));
        EXPECT_FALSE(UpsertRow("folds", "site", {{"site","A"},{"reps",4}})) << "an identical row: nothing to announce";
        EXPECT_TRUE (UpsertRow("folds", "site", {{"site","A"},{"reps",8}})) << "new numbers for a known key";
    }
    End();
    const json& rows=Filed("Upsert@2026-12-22T00:00:00").at("builder").at("folds");
    ASSERT_EQ(rows.size(), 2u) << "one row per key";
    EXPECT_EQ(rows[0].at("site"), "A") << "first-announcement order kept";
    EXPECT_EQ(rows[0].at("reps"), 8)   << "replaced in place";
    EXPECT_EQ(rows[1].at("site"), "B");
    EXPECT_EQ(ClockStamp().rfind("  [t=",0), 0u);
}

TEST(Reporting, BeginEndKeysAndFilesTheRun)
{
    ClearConsole();
    EXPECT_EQ(Depth(), 0);
    Begin("H2O", "2026-07-26T10:00:00");
    EXPECT_EQ(Depth(), 1);
    FileSection("meta", { { "title", "H2O" } });
    EXPECT_TRUE(CurrentRunReport().contains("meta"));
    End();
    EXPECT_EQ(Depth(), 0);
    EXPECT_TRUE(IsFiled("H2O@2026-07-26T10:00:00"));
    EXPECT_EQ(Filed("H2O@2026-07-26T10:00:00")["meta"]["title"].get<std::string>(), "H2O");
    const json& filed=Filed("H2O@2026-07-26T10:00:00").at("filed");   // the run says what it is, so a copy of it keeps the stamp
    EXPECT_EQ(filed.at("name"), "H2O");
    EXPECT_EQ(filed.at("startTime"), "2026-07-26T10:00:00");
    EXPECT_GT(filed.at("seq").get<unsigned long long>(), 0u);
}

TEST(Reporting, BeginAutoStampsTimestamp)
{
    ClearConsole();
    Begin("Auto");                                  // no timestamp supplied
    FileSection("meta", { { "k", "v" } });
    End();
    // Exactly one key "Auto@<something-nonempty>" exists.
    bool found = false;
    for (auto it = GlobalReport().begin(); it != GlobalReport().end(); ++it)
        if (it.key().rfind("Auto@", 0) == 0 && it.key().size() > std::string("Auto@").size())
            found = true;
    EXPECT_TRUE(found);
}

// -- two runs of ONE name in ONE second both survive (OpenWork §3G, lane G 2026-12-09) -----------------------------------------------------
// The key was "<name>@<stamp>" at one-second resolution, so three GUI band-density queries in one second filed ONE record.  The key now
// carries the process's run sequence number; the stamp stays readable in the key and in the run's own `filed` field.
TEST(Reporting, TwoRunsOfOneNameInOneSecondBothSurvive)
{
    ClearConsole();
    ClearGlobal();
    for (int i=0; i<3; ++i)
    {
        const qchem::report::Run run("bandDensity");               // the production form: Begin stamps NowIso(), so these share a second (or two)
        Set("query", i);
    }
    Begin("same", "t9"); Set("which", 0); End();     // and the explicit stamp, made identical on purpose
    Begin("same", "t9"); Set("which", 1); End();
    std::vector<int> queries; std::vector<int> which; std::vector<unsigned long long> seqs;
    for (auto it=GlobalReport().begin(); it!=GlobalReport().end(); ++it)
    {
        seqs.push_back(it.value().at("filed").at("seq").get<unsigned long long>());
        if (it.key().rfind("bandDensity@",0)==0) queries.push_back(it.value().at("query").get<int>());
        if (it.key().rfind("same@t9#",0)==0)     which.push_back(it.value().at("which").get<int>());
    }
    EXPECT_EQ(queries, (std::vector<int>{0,1,2})) << "every query kept, in the order it ran";
    EXPECT_EQ(which, (std::vector<int>{0,1})) << "the same name AND stamp, both kept";
    for (std::size_t i=1; i<seqs.size(); ++i) EXPECT_LT(seqs[i-1], seqs[i]) << "the sequence number rises run by run";
    std::string newest;   // a reader taking the newest key by string comparison (the binding's band query) finds the last one
    for (auto it=GlobalReport().begin(); it!=GlobalReport().end(); ++it) if (it.key().rfind("same@t9#",0)==0 && it.key()>=newest) newest=it.key();
    EXPECT_EQ(GlobalReport().at(newest).at("which"), 1);
    ClearGlobal();
}

// -- a copy of a run carries the runs nested in it (lane B 2026-12-10): NestedRuns follows filed.parent -----------------------------------
TEST(Reporting, NestedRunsAreTheEndedDescendantsOfTheCurrentRunInEndOrder)
{
    ClearConsole();
    ClearGlobal();
    Begin("before", "t0"); End();                     // not nested: began before the run
    Begin("outer", "t0");
    EXPECT_TRUE(NestedRuns().empty());
    { const SubRun ref("pilot reference", "gridPilot"); { const SubRun deeper("its own reference", "coulombAudit"); } }
    Begin("bootstrap", "t0"); End();                  // a plain nested run counts too
    const json nested=NestedRuns();
    std::vector<std::string> names;
    for (auto it=nested.begin(); it!=nested.end(); ++it) names.push_back(it.value().at("filed").at("name").get<std::string>());
    EXPECT_EQ(names, (std::vector<std::string>{"its own reference", "pilot reference", "bootstrap"})) << "End order, grandchildren included";
    End();
    EXPECT_FALSE(Filed("outer@t0").at("filed").contains("parent")) << "a top-level run has no parent";
    EXPECT_FALSE(Filed("before@t0").at("filed").contains("parent"));
    std::string outerKey, pilotKey; const json* deeper=nullptr;
    for (auto it=GlobalReport().begin(); it!=GlobalReport().end(); ++it)
    {
        if (it.key().rfind("outer@t0#",0)==0) outerKey=it.key();
        if (it.key().rfind("pilot reference@",0)==0) pilotKey=it.key();
        if (it.key().rfind("its own reference@",0)==0) deeper=&it.value();
    }
    ASSERT_TRUE(deeper);
    EXPECT_EQ(GlobalReport().at(pilotKey).at("filed").at("parent"), outerKey) << "a nested run names the run it began in";
    EXPECT_EQ(deeper->at("filed").at("parent"), pilotKey);
    Begin("after", "t0");
    EXPECT_TRUE(NestedRuns().empty()) << "a new run starts with none";
    End();
    ClearGlobal();
}

TEST(Reporting, NestedRunsDoNotClobber)
{
    ClearConsole();
    Begin("outer", "t1");
    FileSection("meta", { { "which", "outer" } });
    EXPECT_EQ(Depth(), 1);

    Begin("innerSAD", "t2");                       // the HF/DHF SAD-bootstrap shape
    EXPECT_EQ(Depth(), 2);
    FileSection("meta", { { "which", "inner" } });
    EXPECT_EQ(CurrentRunReport()["meta"]["which"].get<std::string>(), "inner");
    End();

    EXPECT_EQ(Depth(), 1);                          // back in the outer run, unclobbered
    EXPECT_EQ(CurrentRunReport()["meta"]["which"].get<std::string>(), "outer");
    End();

    EXPECT_TRUE(IsFiled("outer@t1"));
    EXPECT_TRUE(IsFiled("innerSAD@t2"));   // both runs kept
}

TEST(Reporting, ConsoleRendersOnlyAtDepth1)
{
    std::ostringstream os;
    SetConsole(os, Detail::Normal);
    Begin("outer", "t1");
    FileSection("a", { { "x", 1 } });               // depth 1 -> renders
    Begin("inner", "t2");
    FileSection("b", { { "y", 2 } });               // depth 2 -> silent on console...
    End();
    End();
    ClearConsole();
    EXPECT_NE(os.str().find("a"), std::string::npos);
    EXPECT_EQ(os.str().find('y'), std::string::npos);   // ...but 'b'/y never hit the console
    // both are still in the json record:
    EXPECT_TRUE(Filed("inner@t2").contains("b"));
}

// A block of ROWS (an array of objects) set inside a Scope is RECORDED but not rendered at the scope's close: rows belong to their
// own scopes, and a bulky per-function table (scf.basisUsage.usage, filed from the run's last iterate) is for the json reader, not the console.
TEST(Reporting, RowsSetInAScopeAreRecordedNotRendered)
{
    const json block = json::array({ { { "irrep", "s" }, { "index", 0 }, { "pop", 1.25 } } });
    std::ostringstream os;
    SetConsole(os, Detail::Verbose);
    Begin("rowsInScope", "t");
    { Scope basis("basis"); Set("usage", block); }
    const json doc = CurrentRunReport();
    End();
    ClearConsole();
    EXPECT_EQ(doc["basis"]["usage"], block);                   // recorded, at full precision
    EXPECT_EQ(os.str().find("usage"), std::string::npos);      // and not on the console, even at Verbose
}

// -- the section cursor (context-free deep writes) --------------------------

TEST(Reporting, CursorSetLandsAtSectionAndRow)
{
    ClearConsole();
    Begin("cur", "t");
    {
        Section basis("basis");
        Set("name", "dzvp");                     // lands at basis level
        {
            Row r("perIrrep");
            Set("irrep", "A1");
            Set("cond", 12.3);                   // stand-in for a deep provider's write
        }
        {
            Row r("perIrrep");
            Set("irrep", "B2");
            Set("cond", 4.5);
        }
    }
    const json& b = CurrentRunReport()["basis"];
    End();

    EXPECT_EQ(b["name"].get<std::string>(), "dzvp");
    ASSERT_TRUE(b["perIrrep"].is_array());
    ASSERT_EQ(b["perIrrep"].size(), 2u);
    EXPECT_EQ(b["perIrrep"][0]["irrep"].get<std::string>(), "A1");
    EXPECT_EQ(b["perIrrep"][0]["cond"].get<double>(), 12.3);
    EXPECT_EQ(b["perIrrep"][1]["irrep"].get<std::string>(), "B2");
}

TEST(Reporting, CursorInertWithoutRun)
{
    ClearConsole();
    // No Begin: every cursor op must be a safe no-op (kernels used outside a report).
    Section s("basis");
    Set("name", "dzvp");
    Row r("perIrrep");
    Set("cond", 1.0);
    SUCCEED();                                    // reaching here without an assert/crash IS the test
}

TEST(Reporting, CursorRestoredAfterScopeAndException)
{
    ClearConsole();
    Begin("cur", "t");
    try
    {
        Section basis("basis");
        Row r("perIrrep");
        Set("irrep", "A1");
        throw std::runtime_error("mid-assembly boom");   // unwinds through Row + Section
    }
    catch (...) {}
    // Cursor unwound cleanly: a fresh top-level section is still addressable.
    { Section scf("scf"); Set("nMaxIter", 20); }
    const json doc = CurrentRunReport();          // COPY before End (End moves the doc out)
    End();
    EXPECT_EQ(doc["basis"]["perIrrep"][0]["irrep"].get<std::string>(), "A1");  // partial kept
    EXPECT_EQ(doc["scf"]["nMaxIter"].get<int>(), 20);                          // cursor not corrupted
}

TEST(Reporting, NestedRunCursorIsolated)
{
    ClearConsole();
    Begin("outer", "t1");
    Section basis("basis");
    Set("name", "outerBasis");                   // outer cursor at basis
    {
        Begin("inner", "t2");                    // nested run: outer cursor must be preserved
        { Section g("grids"); Set("raster", 5); }
        End();
    }
    Set("engine", "mnd");                        // still lands in outer basis, cursor intact
    const json outer = CurrentRunReport();       // COPY before End (End moves the doc out)
    End();
    EXPECT_EQ(outer["basis"]["name"].get<std::string>(), "outerBasis");
    EXPECT_EQ(outer["basis"]["engine"].get<std::string>(), "mnd");
    EXPECT_TRUE(Filed("inner@t2")["grids"].contains("raster"));
}

// -- RenderJson is the model verbatim ---------------------------------------

// -- THE RUN CLOCK: the report says WHEN, not only WHAT (doc/OpenWork.md item 5 / Step 0c) -------------
//
// The defect these guard: a report section RENDERS when its ENCLOSING section closes, so a block's
// POSITION in the console is NOT its construction time -- which once cost the better part of an hour
// chasing a grid that was built early and printed late.  Every emitted item now carries the run's own
// monotonic stamp, on the console and in the record's chronological `timeline`.

TEST(Reporting, RunElapsedIsInertOutsideARunAndAdvancesInside)
{
    ClearConsole();
    EXPECT_EQ(RunElapsed(), 0.0);                   // inert with no run open -- like every other cursor op
    Begin("clock", "t");
    const double t0 = RunElapsed();
    EXPECT_GE(t0, 0.0);
    double burn = 0.0;                              // burn a little wall time (no sleep in a unit test)
    for (int i = 1; i < 2000000; ++i) burn += 1.0/i;
    EXPECT_GT(burn, 0.0);                           // ...and consume it, so the loop cannot be elided
    EXPECT_GE(RunElapsed(), t0);                    // monotone -- steady_clock, never the wall clock
    End();
    EXPECT_EQ(RunElapsed(), 0.0);                   // ...and inert again once the run closes
}

TEST(Reporting, EveryEmittedItemLandsInTheTimelineInOrder)
{
    ClearConsole();
    Begin("tl", "t");
    FileSection("first", { { "x", 1 } });
    { Scope grids("grids"); Scope q("xcQuadrature"); Set("kind", "Becke"); }   // a scope stamps at its close, headed by its path
    {
        Section s("assembled");                     // renders (and stamps) at scope CLOSE, not here
        Set("k", 7);
    }
    const json doc = CurrentRunReport();            // COPY before End (End moves the doc out)
    End();

    ASSERT_TRUE(doc.contains("timeline"));
    ASSERT_TRUE(doc["timeline"].is_array());
    ASSERT_EQ(doc["timeline"].size(), 3u);
    EXPECT_EQ(doc["timeline"][0]["item"].get<std::string>(), "first");
    EXPECT_EQ(doc["timeline"][1]["item"].get<std::string>(), "grids ▸ xcQuadrature");
    EXPECT_EQ(doc["timeline"][2]["item"].get<std::string>(), "assembled");
    // Chronological by construction: the stamps never go backwards.
    for (std::size_t i = 1; i < doc["timeline"].size(); ++i)
        EXPECT_GE(doc["timeline"][i]["t"].get<double>(), doc["timeline"][i-1]["t"].get<double>());
    // A SCOPED section carries its whole SPAN (t0 = open), which is the half that answers "when was it
    // built" as opposed to "when was it printed".
    ASSERT_TRUE(doc["timeline"][2].contains("t0"));
    EXPECT_LE(doc["timeline"][2]["t0"].get<double>(), doc["timeline"][2]["t"].get<double>());
}

// ⚠ REGRESSION (2026-09-06): a scoped Section that closes as the run's FIRST emitted item.  Its stamp is
// then the first insert of the top-level "timeline" key, and ordered_json is vector-backed -- so that
// insert REALLOCATES the document's storage.  Section::~Section resolves `doc[itsName]` and renders
// through that reference, so stamping after resolving dangled it: a segfault in
// GPW_SCF.AlFCCDegenerateShellAufbauStalls, and ONLY there, because every other run happened to Emit
// something before its first Section closed.  Order matters; this test pins it.
TEST(Reporting, SectionClosingFirstDoesNotDangleTheDocument)
{
    std::ostringstream os;
    SetConsole(os, Detail::Normal);
    Begin("firstSection", "t");
    { Section sec("basis"); Set("nFunctions", 23); }   // NOTHING emitted before this closes
    const json doc = CurrentRunReport();
    End();
    ClearConsole();
    ASSERT_EQ(doc["timeline"].size(), 1u);
    EXPECT_EQ(doc["timeline"][0]["item"].get<std::string>(), "basis");
    EXPECT_EQ(doc["basis"]["nFunctions"].get<int>(), 23);
    EXPECT_NE(os.str().find("nFunctions"), std::string::npos);   // the render survived the reallocation
    EXPECT_NE(os.str().find("23"), std::string::npos);
}

// A Section opened INSIDE a row renders ITS OWN node, headed by its path (OpenWork §3G, lane B 2026-12-18): the raster pilot's
// re-converged point opens `grids` inside `gridPilot.reconvergences[i]`, and the console reprinted the ROOT's grids (round 0's ball).
TEST(Reporting, ASectionInsideARowRendersItsOwnNodeNotTheRootsOfItsName)
{
    std::ostringstream os;
    SetConsole(os, Detail::Normal);
    Begin("nestedSection", "t");
    { Section g("grids"); Set("cutoffFactor", 2); }
    std::string round0=os.str();
    {
        Scope pilot("gridPilot");
        Row r("reconvergences");
        Section g("grids"); Set("cutoffFactor", 4);
    }
    const json doc = CurrentRunReport();
    End();
    ClearConsole();
    const std::string round1=os.str().substr(round0.size());
    EXPECT_EQ(doc["grids"]["cutoffFactor"].get<int>(), 2);
    EXPECT_EQ(doc["gridPilot"]["reconvergences"][0]["grids"]["cutoffFactor"].get<int>(), 4);
    EXPECT_NE(round1.find("gridPilot ▸ reconvergences ▸ 0 ▸ grids  [t="), std::string::npos) << round1;
    EXPECT_NE(round1.find("4"), std::string::npos) << round1;
    EXPECT_EQ(round1.find("2  "), std::string::npos) << "round 0's value reprinted: " << round1;
}

TEST(Reporting, ConsoleHeadingsCarryTheStamp)
{
    std::ostringstream os;
    SetConsole(os, Detail::Normal);
    Begin("stamped", "t");
    FileSection("meta", { { "title", "H2O" } });
    { Scope grids("grids"); Scope q("xcQuadrature"); Set("kind", "Becke"); }
    { Section s("assembled"); Set("k", 7); }
    End();
    ClearConsole();
    const std::string out = os.str();
    EXPECT_NE(out.find("meta  [t="), std::string::npos);
    EXPECT_NE(out.find("grids ▸ xcQuadrature  [t="), std::string::npos);
    EXPECT_NE(out.find("assembled  [t="), std::string::npos);
    EXPECT_NE(out.find("→"), std::string::npos);    // the scoped section prints its SPAN, "t0→t1"
}

// The timeline is RUN-scoped, like every other part of the document: a nested run (the HF/DHF SAD
// bootstrap) keeps its own, and must not append to its parent's.
TEST(Reporting, TimelineIsRunScoped)
{
    ClearConsole();
    Begin("outerTL", "t1");
    FileSection("a", { { "x", 1 } });
    Begin("innerTL", "t2");
    FileSection("b", { { "y", 2 } });
    FileSection("c", { { "z", 3 } });
    End();
    End();
    EXPECT_EQ(Filed("outerTL@t1")["timeline"].size(), 1u);
    EXPECT_EQ(Filed("innerTL@t2")["timeline"].size(), 2u);
}

TEST(Reporting, RenderJsonRoundTrips)
{
    const json r = SampleRun();
    const std::string dumped = RenderJson(r);
    EXPECT_EQ(json::parse(dumped), r);
}

// The console layout of a whole sample run, rendered at once and section by section, and printed so a human can eyeball it (the
// test's output).  Was DISABLED_VisualDump, a zero-assert preview (CLAUDE.md DISABLED_ rule, lane B 2026-11-09): both renderings now
// must carry every value of the sample -- a section, a key/value line, every row of a table -- so a renderer that drops one goes red.
TEST(Reporting, TheConsoleRendersEveryValueOfASampleRunWholeAndSectionBySection)
{
    const json run = SampleRun();
    std::ostringstream whole;
    RenderConsole(run, whole);
    std::ostringstream inc;
    SetConsole(inc, Detail::Normal);
    Begin("H2O", "2026-07-26T10:00:00");
    for (auto it = run.begin(); it != run.end(); ++it) FileSection(it.key(), it.value());
    End();
    ClearConsole();
    for (const std::string want : {"H2O / LDA", "valence_lowq", "A1", "B2", "12.3", "4.5", "Ker"})
    {
        EXPECT_NE(whole.str().find(want), std::string::npos) << "the whole-run rendering lost " << want << ":\n" << whole.str();
        EXPECT_NE(inc.str().find(want),   std::string::npos) << "the section-by-section rendering lost " << want << ":\n" << inc.str();
    }
    std::cout << "\n===== whole-run RenderConsole =====\n" << whole.str()
              << "\n===== section by section (console) =====\n" << inc.str();
}

// THE NESTED-OBJECT SCOPE (user ruling 2026-11-02: the caller sets the context, the callee reports one level in).  Purely
// RELATIVE: a Scope opened under another lands under it, a callee's Set lands in the innermost scope, and on close a scope
// renders only the non-object members it ADDED OR CHANGED -- so an outer scope whose inner scopes rendered stays quiet.
TEST(Reporting, AScopeDescendsOneLevelAndRendersOnlyWhatItChanged)
{
    std::ostringstream os;
    SetConsole(os);
    Begin("scope", "t");
    FileSection("grids", { { "densityEcut", 22.9 } });   // an existing section the scope descends into
    {
        Scope grids("grids");
        {
            Scope self("xcQuadrature");          // the CALLER names itself...
            Set("points", 1234);                 // ...the callee writes one level in, choosing no key
        }
        Set("densityEcut", 22.9);                // unchanged: the outer scope must not re-render it
    }
    {
        Section basis("basis");
        Scope inner("probe");                    // relative to the Section, not the run root
        Set("x", 1);
    }
    const json doc = CurrentRunReport();
    End();
    ClearConsole();

    EXPECT_EQ(doc["grids"]["densityEcut"].get<double>(), 22.9);
    EXPECT_EQ(doc["grids"]["xcQuadrature"]["points"].get<long>(), 1234);
    EXPECT_EQ(doc["basis"]["probe"]["x"].get<long>(), 1);
    EXPECT_FALSE(doc.contains("xcQuadrature")) << "a scope is relative: nothing lands at the root";
    const std::string out=os.str();
    EXPECT_NE(out.find("grids ▸ xcQuadrature"), std::string::npos) << out;
    size_t n=0;
    for (size_t p=out.find("\ngrids"); p!=std::string::npos; p=out.find("\ngrids", p+1)) n++;
    EXPECT_EQ(n, 2u) << "the section once, its xcQuadrature block once; the outer scope changed nothing:\n" << out;
}

// The totals a window sums are its OPENER's (Reporting split R4): these mirror the policy layer's policy::RunTimingGroups, which this
// qcCommon test cannot import.
static const std::vector<TimingGroup> kRunGroups{{"setup:", "SETUP TOTAL (pre-SCF, s)", ""}, {"scf:", "SCF TOTAL (s)", "SCF s/ITERATION"}};

// -- a TimingWindow reports ITS share of the process-global ledger (user 2026-11-22: the breakdown at the end of every run) ------------
TEST(Reporting, ATimingWindowReportsItsOwnShareOfTheLedger)
{
    ClearGlobal();
    AddTime("setup: before", 1.0);                        // charged before either window: in neither share
    TimingWindow outer("outer", /*driver*/true, kRunGroups);
    EXPECT_TRUE(TimingWindow::DriverOpen());
    AddTime("setup: a", 2.0);
    {
        TimingWindow inner("inner", /*driver*/false, kRunGroups);
        AddTime("scf: b", 0.5); AddTime("scf: b", 0.25);
        const json j=inner.Breakdown(3);
        EXPECT_FALSE(j.contains("setup: a"))              << "charged before the inner window opened";
        ASSERT_TRUE(j.contains("scf: b")) << "keyed by the bucket's NAME, not its measurements: " << j.dump();
        EXPECT_DOUBLE_EQ(j.at("scf: b").at("seconds").get<double>(), 0.75);
        EXPECT_EQ(j.at("scf: b").at("calls").get<size_t>(), 2u);
        EXPECT_DOUBLE_EQ(j.at("scf: b").at("perCall").get<double>(), 0.375);
        EXPECT_DOUBLE_EQ(j.at("SCF TOTAL (s)").get<double>(), 0.75);
        EXPECT_DOUBLE_EQ(j.at("SCF s/ITERATION").get<double>(), 0.25);
        EXPECT_TRUE(j.contains("WALL (s)"));
        inner.Restart();
        EXPECT_FALSE(inner.Breakdown().contains("SCF s/ITERATION"));
        EXPECT_DOUBLE_EQ(inner.Breakdown().at("SCF TOTAL (s)").get<double>(), 0.0) << "a restarted window starts empty";
    }
    // The outer window holds both, and nothing was cleared under it.
    {
        const json j=outer.Breakdown();
        EXPECT_FALSE(j.contains("setup: before"));
        EXPECT_DOUBLE_EQ(j.at("SETUP TOTAL (pre-SCF, s)").get<double>(), 2.0);
        EXPECT_DOUBLE_EQ(j.at("SCF TOTAL (s)").get<double>(), 0.75);
    }
    // Report writes one level in, where the caller stands (a point's row), and restarts the window.
    Begin("timed run", "t0");
    { const Row r("points"); outer.Report(3); }
    const json run=CurrentRunReport();
    End();
    ASSERT_TRUE(run.at("points")[0].contains("timing"));
    EXPECT_DOUBLE_EQ(run.at("points")[0].at("timing").at("SETUP TOTAL (pre-SCF, s)").get<double>(), 2.0);
    EXPECT_DOUBLE_EQ(outer.Breakdown().at("SETUP TOTAL (pre-SCF, s)").get<double>(), 0.0);
    ClearGlobal();
}

// A window sums only the groups its opener names, in that order, and the per-iteration share only of a group that asks for one; with
// none it is the buckets alone.  The ledger itself names no phase (Reporting split R4).
TEST(Reporting, ATimingWindowTotalsTheGroupsItsOpenerNames)
{
    ClearGlobal();
    {
        TimingWindow w("groups", /*driver*/false, {{"build:", "BUILD (s)", ""}, {"loop:", "LOOP (s)", "LOOP s/STEP"}});
        AddTime("build: a", 1.0); AddTime("build: b", 2.0); AddTime("loop: c", 0.5); AddTime("other", 4.0);
        const json j=w.Breakdown(2);
        EXPECT_DOUBLE_EQ(j.at("BUILD (s)").get<double>(), 3.0);
        EXPECT_DOUBLE_EQ(j.at("LOOP (s)").get<double>(), 0.5);
        EXPECT_DOUBLE_EQ(j.at("LOOP s/STEP").get<double>(), 0.25);
        EXPECT_TRUE(j.contains("other")) << "a bucket in no group is still in the table";
        EXPECT_FALSE(j.contains("SCF TOTAL (s)")) << "the ledger names no phase of its own";
        std::vector<std::string> keys;
        for (auto it=j.begin(); it!=j.end(); ++it) keys.push_back(it.key());
        const auto at=[&](const std::string& k){return std::find(keys.begin(), keys.end(), k)-keys.begin();};
        EXPECT_LT(at("BUILD (s)"), at("LOOP (s)")) << "the totals print in the opener's order";
        EXPECT_LT(at("LOOP (s)"), at("LOOP s/STEP"));
    }
    {
        TimingWindow bare("bare", /*driver*/false);
        AddTime("setup: x", 1.0);
        const json j=bare.Breakdown(3);
        EXPECT_FALSE(j.contains("SETUP TOTAL (pre-SCF, s)"));
        EXPECT_FALSE(j.contains("SCF s/ITERATION"));
        EXPECT_TRUE(j.contains("setup: x"));
    }
}

// -- the census fields: first call vs the rest, and WHO asked (user 2026-12-05: spot the extra calls) ---------------------------------
// An average hid the LiCoO₂ local PP's one 2.1 ks build behind "[x2, 1048 s/call]"; the record now carries the first call and the rest
// apart, and each call's phase label (the open Phase path, "setup" with none open).
TEST(Reporting, TheLedgerSeparatesTheFirstCallAndCountsCallsByPhase)
{
    ClearGlobal();
    AddTime("scf: census", 7.0);                                   // before the window: its first call is not this window's
    TimingWindow w("census", /*driver*/false);
    AddTime("scf: census", 4.0);                                   // setup (no phase open)
    {
        const Phase scf("scf");
        { const Phase fock("fock"); AddTime("scf: census", 1.0); AddTime("scf: census", 0.5); }
        { const Phase energy("energy"); AddTime("scf: census", 0.5); }
    }
    const json j=w.Breakdown();
    ASSERT_TRUE(j.contains("scf: census")) << j.dump();
    const json& b=j.at("scf: census");
    EXPECT_EQ(b.at("calls").get<size_t>(), 4u);
    EXPECT_DOUBLE_EQ(b.at("first").get<double>(), 4.0)       << "the window's own first call, not the process's";
    EXPECT_DOUBLE_EQ(b.at("restPerCall").get<double>(), 2.0/3.0);
    EXPECT_DOUBLE_EQ(b.at("min").get<double>(), 0.5);
    EXPECT_DOUBLE_EQ(b.at("max").get<double>(), 4.0);
    const json& p=b.at("phases");
    EXPECT_EQ(p.at("setup").at("calls").get<size_t>(), 1u);
    EXPECT_EQ(p.at("scf/fock").at("calls").get<size_t>(), 2u);
    EXPECT_DOUBLE_EQ(p.at("scf/fock").at("seconds").get<double>(), 1.5);
    EXPECT_EQ(p.at("scf/energy").at("calls").get<size_t>(), 1u);
    EXPECT_FALSE(p.contains("scf"))                             << "a call is charged to the innermost path only";
    // Every phase's calls add up to the bucket's: the tally loses nothing.
    size_t n=0; for (const auto& [label,v] : p.items()) n+=v.at("calls").get<size_t>();
    EXPECT_EQ(n, b.at("calls").get<size_t>());
    ClearGlobal();
}

// -- a key is an array of rows OR an object scope, never re-typed (OpenWork G5, 2026-11-22) --------------------------------------
// A Scope("policy") in the GPW point build turned the setup's `policy` ROWS into an empty object, and the next Row turned that back into
// an array: both sides' entries vanished from every deck run's report, silently.  Now the collision throws, and rows and scopes still nest.
TEST(Reporting, ARowAndAScopeCannotShareAKey)
{
    ClearGlobal();
    Begin("collision", "t0");
    { const Row r("policy"); Set("name", "A"); }
    EXPECT_THROW({ const Scope s("policy"); }, std::logic_error) << "a Scope over an array of rows would erase them";
    { const Row r("policy"); Set("name", "B"); }                  // the rows are intact, and a second row appends
    { const Scope s("symmetry"); Set("kept", 4); }
    EXPECT_THROW({ const Row r("symmetry"); }, std::logic_error) << "a Row over an object scope would erase it";
    { const Scope s("symmetry"); Set("dropped", 2); }               // re-entering a scope keeps what it held
    { const Scope s("basis"); const Row r("policy"); Set("name", "C"); }   // rows one level in, beside a scope: no collision
    const json run = CurrentRunReport();
    End();
    ASSERT_TRUE(run.at("policy").is_array());
    ASSERT_EQ(run.at("policy").size(), 2u);
    EXPECT_EQ(run.at("policy")[0].at("name"), "A");
    EXPECT_EQ(run.at("policy")[1].at("name"), "B");
    EXPECT_EQ(run.at("symmetry").at("kept"), 4);
    EXPECT_EQ(run.at("symmetry").at("dropped"), 2);
    EXPECT_EQ(run.at("basis").at("policy")[0].at("name"), "C");
    ClearGlobal();
}

// -- a REFERENCE run says who started it, one level in (D-REPORT-TREE-REVIEW item 1, controller 2026-12-03) ------------------------------
// The pilots' and audits' reference Hamiltonians filed into hand-rolled nested runs that looked like ordinary runs.  A SubRun files
// `reference: {by, parent, at, ...about}` at its own root, keeps what it builds out of the starting run, and restores that run's cursor.
TEST(Reporting, ASubRunSaysWhoStartedItAndWhereOneLevelIn)
{
    ClearGlobal();
    Begin("outer", "t0");
    {
        const Scope pilot("gridPilot");
        const Row round("rounds");
        Set("round", 0);
        {
            const SubRun sub("mesh pilot reference m", "gridPilot", {{"mesh", "m"}});
            const Scope ham("hamiltonian");
            Set("points", 42);
        }
        Set("after", 1);   // the starting run's cursor is back where the SubRun found it
    }
    End();
    const json* outer=nullptr; const json* sub=nullptr;
    for (auto it=GlobalReport().begin(); it!=GlobalReport().end(); ++it)
    {
        if (it.key().rfind("outer@t0#",0)==0) outer=&it.value();
        if (it.key().rfind("mesh pilot reference m@",0)==0) sub=&it.value();
    }
    ASSERT_TRUE(outer && sub);
    const json& ref=sub->at("reference");
    EXPECT_EQ(ref.at("by"), "gridPilot");
    EXPECT_EQ(ref.at("parent").get<std::string>().rfind("outer@t0#",0), 0u) << ref.at("parent");
    EXPECT_EQ(ref.at("at"), "gridPilot/rounds[0]");
    EXPECT_EQ(ref.at("mesh"), "m");
    EXPECT_EQ(sub->at("hamiltonian").at("points"), 42);
    EXPECT_EQ(outer->at("gridPilot").at("rounds")[0].at("after"), 1);
    EXPECT_FALSE(outer->contains("hamiltonian")) << "what the reference built stays in its own run";
    ClearGlobal();
    { const SubRun alone("probe", "forcesProbe"); }   // no run open: no parent, no at
    const json& lone=GlobalReport().begin().value().at("reference");
    EXPECT_EQ(lone.at("by"), "forcesProbe");
    EXPECT_FALSE(lone.contains("parent") || lone.contains("at"));
    ClearGlobal();
}

// -- an OnClose row (a policy decision) is on the console wherever it was filed (OpenWork "setup-time policy rows ... the console does
// not render them", lane B 2026-11-24) ---------------------------------------------------------------------------------------------------
// SolidSetup's DensityRoute row was filed at the run's root, outside any Section, so it reached the json and never the console; a rundeck
// log did not say what the run decided.  An OnClose row renders itself when it closes, at the run root or one level into a Scope; inside a
// Section it waits for the Section's render (once, with its siblings); a default row stays quiet until a Section renders it.
TEST(Reporting, AnOnCloseRowRendersWhereverItWasFiledAndOnlyOnce)
{
    auto count=[](const std::string& s, const std::string& what)
    {
        std::size_t n=0;
        for (std::size_t p=s.find(what); p!=std::string::npos; p=s.find(what, p+1)) ++n;
        return n;
    };
    std::ostringstream os;
    SetConsole(os, Detail::Normal);
    ClearGlobal();
    Begin("announce", "t0");
    { const Row r("policy", RowConsole::OnClose); Set("name", "AtTheRoot"); }
    { const Scope s("hamiltonian"); const Row r("policy", RowConsole::OnClose); Set("name", "InAScope"); }
    { const Section sec("basis"); const Row r("policy", RowConsole::OnClose); Set("name", "InASection"); }
    { const Row r("rounds"); Set("name", "QuietRow"); }
    Begin("nested", "t1");
    { const Row r("policy", RowConsole::OnClose); Set("name", "NestedRun"); }
    End();
    End();
    ClearConsole();
    const std::string out=os.str();
    EXPECT_EQ(count(out, "AtTheRoot"), 1u) << out;
    EXPECT_EQ(count(out, "InAScope"), 1u) << out;
    EXPECT_NE(out.find("hamiltonian ▸ policy"), std::string::npos) << "an announced row is headed by its path: " << out;
    EXPECT_EQ(count(out, "InASection"), 1u) << "the Section renders it, the row does not render it twice: " << out;
    EXPECT_EQ(count(out, "QuietRow"), 0u) << "a default row outside a Section stays in the json: " << out;
    EXPECT_EQ(count(out, "NestedRun"), 0u) << "a nested run stays quiet on the console: " << out;
    const json& run=Filed("announce@t0");
    EXPECT_EQ(run.at("policy")[0].at("name"), "AtTheRoot") << "the json record is unchanged";
    EXPECT_EQ(run.at("rounds")[0].at("name"), "QuietRow");
    ClearGlobal();
}

// CleanCode D-CACHE-BYTES-MATRIXFREE (controller ruling 2026-12-15, option B): a PEAK keeps the largest value filed in a scope; a
// smaller one later does not lower it, a scope of its own keeps its own, and nothing is filed when no run is open.
TEST(Reporting, MaxKeepsThePeakFiledInItsScope)
{
    ClearGlobal();
    Max("cache", "peakBytes", 5.0);   // no run open: a no-op
    Begin("peak", "t0");
    Max("cache", "peakBytes", 3.0);
    Max("cache", "peakBytes", 7.0);
    Max("cache", "peakBytes", 4.0);
    { const Scope s("scf"); Max("cache", "peakBytes", 2.0); }
    Accumulate("cache", "totalBytes", 1.0);
    End();
    const json& run=Filed("peak@t0");
    EXPECT_EQ(run.at("cache").at("peakBytes"), 7.0) << "the peak, not the last or the sum";
    EXPECT_EQ(run.at("scf").at("cache").at("peakBytes"), 2.0) << "a scope keeps its own peak";
    EXPECT_EQ(run.at("cache").at("totalBytes"), 1.0) << "beside a running total";
    ClearGlobal();
}

// OpenWork "the densityFactor health counters are json-only": an AtRunEnd tally renders ONCE, in its final count, when its run ends,
// headed by its path; a Section on its path renders it instead; a JsonOnly tally and a nested run's tally stay off the console.
TEST(Reporting, AnAtRunEndTallyRendersOnceInItsFinalCount)
{
    auto count=[](const std::string& s, const std::string& what)
    {
        std::size_t n=0;
        for (std::size_t p=s.find(what); p!=std::string::npos; p=s.find(what, p+1)) ++n;
        return n;
    };
    std::ostringstream os;
    SetConsole(os, Detail::Normal);
    ClearGlobal();
    Begin("tally", "t0");
    for (int i=0; i<3; ++i) Accumulate("rootTally", "events", 1.0, TallyConsole::AtRunEnd);
    { const Scope s("scf"); Accumulate("scopedTally", "events", 2.0, TallyConsole::AtRunEnd); }
    { const Scope s("scf"); Accumulate("scopedTally", "events", 2.0, TallyConsole::AtRunEnd); }   // the same path: still one render
    { const Section sec("basis"); Accumulate("sectionTally", "events", 1.0, TallyConsole::AtRunEnd); }
    Accumulate("quietTally", "events", 1.0);
    Begin("nested", "t1");
    Accumulate("nestedTally", "events", 1.0, TallyConsole::AtRunEnd);
    End();
    const std::string beforeEnd=os.str();
    End();
    ClearConsole();
    const std::string out=os.str();
    EXPECT_EQ(count(beforeEnd, "rootTally"), 0u) << "a tally waits for its run's end: " << beforeEnd;
    EXPECT_EQ(count(out, "rootTally"), 1u) << out;
    EXPECT_NE(out.find("events  3"), std::string::npos) << "the FINAL count, not the first: " << out;
    EXPECT_EQ(count(out, "scf ▸ scopedTally"), 1u) << "headed by its path, once per path: " << out;
    EXPECT_NE(out.find("events  4"), std::string::npos) << out;
    EXPECT_EQ(count(out, "sectionTally"), 1u) << "the Section renders it; the run's end does not render it again: " << out;
    EXPECT_EQ(count(out, "quietTally"), 0u) << "a JsonOnly tally stays in the json: " << out;
    EXPECT_EQ(count(out, "nestedTally"), 0u) << "a nested run stays quiet on the console: " << out;
    const json& run=Filed("tally@t0");
    EXPECT_EQ(run.at("rootTally").at("events"), 3.0) << "the json record is unchanged";
    EXPECT_EQ(run.at("quietTally").at("events"), 1.0);
    ClearGlobal();
}

// -- THE CONSOLE: one sink (ReportingSplitDesign R5; user 2026-12-23, "Yes, one sink", and the GUI's log window "will have to be Liskov
//    substitutatble for std::cout") ------------------------------------------------------------------------------------------------
namespace
{
//! Points std::cout at a string for its lifetime (what a test reads as "what went to stdout").
struct CoutCapture
{
    std::ostringstream text;
    std::streambuf*    old;
    CoutCapture() : old(std::cout.rdbuf(text.rdbuf())) {}
    ~CoutCapture() { std::cout.rdbuf(old); }
};
}

TEST(Reporting, TheConsoleIsStdoutUntilAttachedAndSilentOnlyWhenSilenced)
{
    ClearConsole();
    EXPECT_EQ(&Console(), &std::cout) << "DEFAULT: a facade run from a test or a session prints on stdout";
    std::ostringstream a, b;
    SetConsole(a);
    EXPECT_EQ(&Console(), &a) << "ATTACHED";
    {
        const ConsoleScope scope(b);
        EXPECT_EQ(&Console(), &b);
    }
    EXPECT_EQ(&Console(), &a) << "a ConsoleScope hands back the stream that was attached before it";
    ClearConsole();
    EXPECT_EQ(&Console(), &std::cout) << "ClearConsole returns to DEFAULT, not to silence: a later run in the process keeps its lines";
    SilenceConsole();
    {
        const ConsoleScope scope(b);
        EXPECT_EQ(&Console(), &b);
    }
    {
        CoutCapture out;
        Console() << "dropped" << std::endl;
        EXPECT_TRUE(Console().good()) << "the discarding sink never enters a fail state";
        EXPECT_EQ(out.text.str(), "") << "SILENT, and a ConsoleScope restored silence";
    }
    ClearConsole();
}

TEST(Reporting, TheTimingTableGoesToTheAttachedConsoleAndNowhereElse)
{
    std::ostringstream attached;
    CoutCapture out;
    {
        const ConsoleScope scope(attached);
        TimingWindow w("one sink");
        w.Report(0);
    }
    EXPECT_NE(attached.str().find("[timing] one sink"), std::string::npos) << attached.str();
    EXPECT_EQ(out.text.str(), "") << "nothing reached std::cout while a console was attached";
    {
        TimingWindow w("default");
        w.Report(0);
    }
    EXPECT_NE(out.text.str().find("[timing] default"), std::string::npos) << "DEFAULT: the table prints on stdout, as it always did";
}

TEST(Reporting, AReportWriteFromInsideAParallelRegionIsRefused)
{
    const qchem::ScopedWorkerThreads two(2);
    ASSERT_EQ(qchem::WorkerThreads(), 2);
    Begin("parallel refusal", "t0");
    {
        EXPECT_THROW(qchem::OuterFor(2, [](size_t){ Set("fromAWorker", 1); }), std::logic_error)
            << "a cursor write on an outer-loop item would race and land wherever the schedule put it";
        EXPECT_THROW(qchem::OuterFor(2, [](size_t){ const Scope s("fromAWorker"); }), std::logic_error);
        EXPECT_THROW(qchem::OuterFor(2, [](size_t){ Console() << ""; }), std::logic_error);
        EXPECT_NO_THROW(qchem::OuterFor(2, [](size_t){ Accumulate("tally", "events", 1.0); }))
            << "Accumulate takes its own lock: the one report call a worker may make";
        EXPECT_NO_THROW(Set("fromTheRunThread", 1));
    }
    End();
    const json& run=Filed("parallel refusal@t0");
    EXPECT_EQ(run.at("tally").at("events"), 2.0);
    EXPECT_FALSE(run.contains("fromAWorker"));
    EXPECT_EQ(run.at("fromTheRunThread"), 1);
    ClearGlobal();
}

// A bucket is charged its own time only: what a Timed inside it took is the inner bucket's.  Every bound below holds on a loaded machine.
TEST(Reporting, ATimedBlockIsChargedItsOwnTimeNotItsChildrens)
{
    using clock=std::chrono::steady_clock;
    const auto sleep=[]{std::this_thread::sleep_for(std::chrono::milliseconds(20));};
    TimingWindow w("nested", /*driver*/false);
    const auto t0=clock::now();
    {
        const Timed outer("nest: outer");
        {const Timed a("nest: child"); sleep();}
        {const Timed b("nest: child"); sleep();}
    }
    const double elapsed=std::chrono::duration<double>(clock::now()-t0).count();
    const json j=w.Breakdown();
    const double child=j.at("nest: child").at("seconds").get<double>(), outer=j.at("nest: outer").at("seconds").get<double>();
    EXPECT_GE(child, 0.04) << "both sleeps";
    EXPECT_LE(outer+child, elapsed+1e-6) << "nothing is counted twice";
    EXPECT_LE(j.at("UNBUCKETED (wall - buckets, s)").get<double>()+child+outer, j.at("WALL (s)").get<double>()+1e-9);
}

TEST(Reporting, AParentsProcessorTimeExcludesItsChilds)
{
    const auto burn=[]{const std::clock_t c0=std::clock(); while (double(std::clock()-c0)<0.03*CLOCKS_PER_SEC) {}};
    TimingWindow w("cpu", /*driver*/false);
    const std::clock_t c0=std::clock();
    {
        const Timed outer("cpu: outer");
        {const Timed a("cpu: child"); burn();}
        {const Timed b("cpu: child"); burn();}
    }
    const double used=double(std::clock()-c0)/CLOCKS_PER_SEC;
    const json j=w.Breakdown();
    const double child=j.at("cpu: child").at("cpu").get<double>();
    EXPECT_GE(child, 0.06);
    const json& c=j.at("cpu: child");
    EXPECT_NEAR(c.at("cores").get<double>(), child/c.at("seconds").get<double>(), 1e-9) << "processor seconds for each second of the clock";
    if (j.at("cpu: outer").contains("cpu")) EXPECT_LE(j.at("cpu: outer").at("cpu").get<double>()+child, used+1e-6);
}

TEST(Reporting, TheLedgerListsTheDearestFirstAndCountsNoEmptyEntry)
{
    TimingWindow w("order", /*driver*/false);
    AddTime("order: a", 1.0); AddTime("order: b", 3.0); AddTime("order: c", 2.0);
    AddTime("order: b", 0.0);                                   // passed through: no work, so no call
    const json j=w.Breakdown();
    std::vector<std::string> names;
    for (const auto& [k,v] : j.items()) if (k.starts_with("order: ")) names.push_back(k);
    EXPECT_EQ(names, (std::vector<std::string>{"order: b","order: c","order: a"}));
    EXPECT_EQ(j.at("order: b").at("calls").get<size_t>(), 1u);
    EXPECT_DOUBLE_EQ(j.at("UNBUCKETED (wall - buckets, s)").get<double>(), j.at("WALL (s)").get<double>()-6.0);
}

TEST(Reporting, AfterAPhaseClosesACallIsSetupAgain)
{
    TimingWindow w("phases", /*driver*/false);
    {const Phase p("scf"); AddTime("phase: x", 1.0);}
    AddTime("phase: x", 1.0);
    const json p=w.Breakdown().at("phase: x").at("phases");
    EXPECT_TRUE(p.contains("scf") && p.contains("setup")) << p.dump();
}

TEST(Reporting, ADriverWindowIsOpenOnlyWhileItLives)
{
    EXPECT_FALSE(TimingWindow::DriverOpen()) << "an earlier window is still counted";
    {const TimingWindow w("driver", /*driver*/true); EXPECT_TRUE(TimingWindow::DriverOpen());}
    EXPECT_FALSE(TimingWindow::DriverOpen());
}

TEST(Reporting, ThePeakMemoryIsInMegabytes)
{
    const std::vector<char> block(size_t(64)<<20, 1);           // 64 MB, every page written
    rusage u{};
    ASSERT_EQ(getrusage(RUSAGE_SELF, &u), 0);
    EXPECT_GE(PeakRSS_MB(), 64.0) << int(block.back());
    EXPECT_NEAR(PeakRSS_MB(), u.ru_maxrss/1024.0, 0.1*PeakRSS_MB()) << "the kernel's own count, in kilobytes there";
}

// What a reader sees in a table: the unit once, in the heading; "-" where a row has no such entry; a list's items apart.
TEST(Reporting, ATableShowsTheUnitInItsHeadingAndADashForAMissingEntry)
{
    json rows=json::array();
    rows.push_back(WithUnits(json{{"irrep","A1"},{"gap",1.25}}, {{"gap",Unit{"eV",3,false}}}));
    rows.push_back(json{{"irrep","B2"},{"note","x"}});
    std::ostringstream os;
    RenderConsole(rows, os, Detail::Normal);
    const std::string out=os.str();
    EXPECT_NE(out.find("gap (eV)"), std::string::npos) << out;
    EXPECT_EQ(out.find("1.25 eV"), std::string::npos) << out;
    std::istringstream in(out);
    bool dashed=false;
    for (std::string line; std::getline(in,line); )
        if (line.find("B2")!=std::string::npos) dashed=line.find(" - ")!=std::string::npos;
    EXPECT_TRUE(dashed) << out;

    std::ostringstream list;
    RenderConsole(json{{"moments",json::array({1,2,3})}}, list, Detail::Normal);
    EXPECT_NE(list.str().find("1, 2, 3"), std::string::npos) << list.str();
}

// Rows that share their first entry read as one block: a rule stands between the blocks and nowhere else.
TEST(Reporting, ATableRulesOffItsGroups)
{
    const auto lines=[](std::vector<std::string> lead)
    {
        json rows=json::array();
        for (const auto& l : lead) rows.push_back(json{{"l",l},{"n",1}});
        std::ostringstream os;
        RenderConsole(rows, os, Detail::Normal);
        const std::string out=os.str();
        return std::count(out.begin(), out.end(), '\n');
    };
    EXPECT_EQ(lines({"s","s","p","p"}), lines({"s","p","d","f"})+1) << "one boundary, one rule more than a table without groups";
}

TEST(Reporting, TheRawBlocksPrintOnlyWhenAskedForInFull)
{
    for (const char* key : {"exponents","usage","result"})
    {
        const json node{{key,json{{"inside",7}}},{"shown",1}};
        std::ostringstream normal, full;
        RenderConsole(node, normal, Detail::Normal);
        RenderConsole(node, full,   Detail::Verbose);
        EXPECT_EQ(normal.str().find("inside"), std::string::npos) << key;
        EXPECT_NE(full  .str().find("inside"), std::string::npos) << key;
    }
}

TEST(Reporting, AConsoleScopeRestoresTheDetailToo)
{
    ClearGlobal();
    std::ostringstream outer, inner;
    const ConsoleScope quiet(outer, Detail::Normal);
    {const ConsoleScope full(inner, Detail::Verbose);}
    Begin("detail", "t0");
    {const Section s("basis"); Set("shown", 1); Set("usage", json{{"inside",7}});}
    End();
    EXPECT_NE(outer.str().find("shown"),  std::string::npos);
    EXPECT_EQ(outer.str().find("inside"), std::string::npos) << "the inner scope's detail stayed";
    ClearGlobal();
}

// Tallies in two rows of one array are two tallies, and each prints once however often it was added to.
TEST(Reporting, EachRowsTallyPrintsOnceAtTheEndOfTheRun)
{
    ClearGlobal();
    std::ostringstream os;
    const ConsoleScope console(os, Detail::Normal);
    Begin("tallies", "t0");
    for (int row=0; row<2; row++)
    {
        const Row r("points");
        for (int i=0; i<3; i++) Accumulate("calls", row==0 ? "first" : "second", 1.0, TallyConsole::AtRunEnd);
    }
    End();
    const std::string out=os.str();
    const auto count=[&out](const std::string& what) {size_t n=0; for (size_t at=out.find(what); at!=std::string::npos; at=out.find(what,at+1)) n++; return n;};
    EXPECT_EQ(count("first"),  1u) << out;
    EXPECT_EQ(count("second"), 1u) << out;
    ClearGlobal();
}

// A TableFile copies the rows of ONE array of the run it was opened in, as each closes: headed by their path, the titles repeated only when
// the path or the columns change.  The json keeps every row, the console prints none, and a run that files no such row leaves no file.
TEST(Reporting, ATableFileFollowsTheRowsOfOneArrayAsTheyClose)
{
    ClearGlobal();
    const std::filesystem::path dir=std::filesystem::temp_directory_path()/("qchem_tablefile_"+NowIso());
    std::filesystem::create_directories(dir);
    auto read=[](const std::filesystem::path& p) {std::ifstream in(p); std::ostringstream s; s<<in.rdbuf(); return s.str();};
    std::ostringstream console;
    const ConsoleScope attached(console, Detail::Normal);
    Begin("table", "t0");
    {
        const TableFile file("errors", dir/"errors.txt"), unused("nothing", dir/"unused.txt");
        EXPECT_EQ(TableFilePath("errors"), dir/"errors.txt");
        EXPECT_FALSE(TableFilePath("another"));
        EXPECT_FALSE(std::filesystem::exists(dir/"errors.txt")) << "no row yet";
        {const Row r("errors"); Set("iteration",1); Set("J∫ρ/ε",0.5); Set("inner",json{{"not","a column"}});}
        EXPECT_NE(read(dir/"errors.txt").find("0.5"), std::string::npos) << "on disk as the row closes";
        {const Row r("errors"); Set("iteration",2); Set("J∫ρ/ε",json());}
        {const Row r("others"); Set("iteration",99);}
        Begin("nested", "t0");
        EXPECT_FALSE(TableFilePath("errors")) << "a nested run's rows are not this table's";
        {const Row r("errors"); Set("iteration",77);}
        End();
        {const Row stage("stages"); const Row r("errors"); Set("iteration",1); Set("J∫ρ/ε",0.25);}
    }
    {const Row r("errors"); Set("iteration",3);}
    EXPECT_EQ(CurrentRunReport()["errors"].size(), 3u);
    End();
    EXPECT_EQ(read(dir/"errors.txt"),
              "# errors\n"
              "   iteration         J∫ρ/ε\n"
              "           1           0.5\n"
              "           2             -\n"
              "\n# stages ▸ 0 ▸ errors\n"
              "   iteration         J∫ρ/ε\n"
              "           1          0.25\n");
    EXPECT_FALSE(std::filesystem::exists(dir/"unused.txt"));
    EXPECT_EQ(console.str(), "") << "rows print nothing by themselves";

    Begin("unwritable", "t0");
    {
        const TableFile file("errors", dir/"no such directory"/"errors.txt");
        for (int i=0; i<2; i++) {const Row r("errors"); Set("iteration",i);}
        EXPECT_FALSE(TableFilePath("errors"));
    }
    End();
    const std::string said=console.str();
    EXPECT_NE(said.find("cannot write"), std::string::npos);
    EXPECT_EQ(said.find("cannot write"), said.rfind("cannot write")) << "said once";
    std::filesystem::remove_all(dir);
    ClearGlobal();
}
