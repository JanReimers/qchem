// The other ways to open a level of the run report, and to redirect its console.
import std;
import qchem.Reporting;
namespace rpt = qchem::report;

struct Element {std::string symbol; int functions;};

void BuildMesh() {rpt::Set("points", 1200);}

int main()
{
    std::ostringstream window;                       // stands in for a GUI's log window
    //! [console]
    {
        const rpt::ConsoleScope console(window);     // the text goes to window until this scope ends
        const rpt::Run run("NaF");
        const rpt::Section grids("grids");
        BuildMesh();
    }                                                // whatever console was there before is back
    //! [console]

    const rpt::Run run("scopes");
    //! [scope]
    {
        const rpt::Scope here("nonlinearMesh");      // descends into the object "nonlinearMesh"
        BuildMesh();                                 // writes "points" one level in; it chooses no path
    }
    //! [scope]
    //! [row]
    for (const Element& e : {Element{"Na", 13}, Element{"F", 14}})
    {
        const rpt::Row row("fitbasis");              // appends one object to the array "fitbasis"
        rpt::Set("element",   e.symbol);
        rpt::Set("functions", e.functions);
    }
    //! [row]
    //! [tablefile]
    const auto path = std::filesystem::temp_directory_path() / "qchem_ReportingScopes_errors.txt";
    {
        const rpt::TableFile file("errors", path);   // the driver: every row of "errors" goes to this file too, as it closes
        for (int iteration : {1, 2})
        {
            const rpt::Row row("errors");            // the code that files the rows does not know
            rpt::Set("iteration", iteration);
            rpt::Set("error",     0.1/iteration);
        }
    }
    //! [tablefile]
    const bool wrote = std::filesystem::remove(path);

    //! [subrun]
    {
        // A helper calculation: what it reports goes into a run of its own, not into this run's sections.
        const rpt::SubRun reference("atom pilot reference", "gridPilot", {{"round", 2}});
        BuildMesh();
    }
    //! [subrun]

    const rpt::json& mine = rpt::CurrentRunReport();
    return window.str().find("points") != std::string::npos && mine["nonlinearMesh"]["points"] == 1200
        && mine["fitbasis"].size() == 2 && wrote && mine["errors"].size() == 2 && !mine.contains("points") && rpt::NestedRuns().size() == 1 ? 0 : 1;
}
