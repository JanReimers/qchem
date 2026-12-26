// Find out where a run's time went: charge named buckets, then print one table.
import std;
import qchem.Timing;
namespace rpt = qchem::report;

double Work(int n)
{
    double s = 0;
    for (int i = 1; i < n; i++) s += std::sin(double(i));
    return s;
}

int main()
{
    // A window sees only the buckets charged while it is open.  It also totals the buckets whose names start with "setup:" and "scf:".
    rpt::TimingWindow window("NaF", true, {{"setup:", "SETUP TOTAL (s)", ""}, {"scf:", "SCF TOTAL (s)", "SCF s/ITERATION"}});

    double total = 0;
    {
        const rpt::Timed t("setup: grid");       // charges this scope's wall time to the bucket
        total += Work(200000);
    }
    const int iterations = 3;
    for (int i = 0; i < iterations; i++)
    {
        //! [phase]
        const rpt::Phase asking("mix");           // who is asking
        const rpt::Timed t("scf: density mix");  // what it costs
        total += Work(100000);
        //! [phase]
    }

    const auto table = window.Breakdown(iterations);
    std::cout << table.dump(2) << "\n";
    return std::isfinite(total) && table.contains("SETUP TOTAL (s)") && table.contains("SCF s/ITERATION") ? 0 : 1;
}
