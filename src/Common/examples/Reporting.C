// A whole run, recorded as json and printed as it goes.
import std;
import qchem.Reporting;
namespace rpt = qchem::report;

// Stand-ins for real code.  They take no report argument: they write one level inside whatever scope their caller opened.
void BuildBasis() {rpt::Set("functions", 24);}
void Iterate(int i)
{
    const double E = -76.0 - 0.0242*(1.0 - std::pow(0.1, i)), dE = 0.0242*std::pow(0.1, i);
    rpt::Set("E",  E,  {"Ha", 6, true});         // fixed: 6 decimal places, prints -76.024176
    rpt::Set("dE", dE, {"Ha", 2});               // not fixed: 2 significant figures, prints 2.4e-05
}

int main()
{
    rpt::SetConsole(std::cout);                  // print sections as they close
    {
        const rpt::Run run("H2O pbe0");          // opens the run; its end files it in GlobalReport()
        {
            const rpt::Section basis("basis");   // prints when it closes
            BuildBasis();
        }
        {
            const rpt::Section scf("scf");
            for (int i = 1; i <= 3; i++)
            {
                const rpt::Row row("iterations");   // one row of the "iterations" table
                Iterate(i);
            }
        }
    }
    std::cout << rpt::GlobalReport().dump(2) << std::endl;   // the run has ended: its record, as json

    const rpt::json& run = rpt::GlobalReport().begin().value();
    return run["basis"]["functions"] == 24 && run["scf"]["iterations"].size() == 3 ? 0 : 1;
}
