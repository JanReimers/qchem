// Turn a finished record into text yourself.  Most code never needs this: the console prints each section as it closes.
import std;
import qchem.Reporting.Render;                   // brings qchem.Reporting with it
namespace rpt = qchem::report;

int main()
{
    {
        const rpt::Run run("NaF");
        const rpt::Section basis("basis");
        rpt::Set("functions", 24);
    }
    std::ostringstream table;
    rpt::RenderConsole(rpt::GlobalReport(), table, rpt::Detail::Verbose);   // as the console shows it
    const std::string text = rpt::RenderJson(rpt::GlobalReport());          // as json, for a file or a GUI

    std::cout << table.str() << text << "\n";
    return table.str().find("functions") != std::string::npos && rpt::json::parse(text) == rpt::GlobalReport() ? 0 : 1;
}
