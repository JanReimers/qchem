// Print a trace only when the user asked for it, e.g. with QCHEM_DIAGNOSTICS=nl_per_l,mesh_ortho=4
import std;
import qchem.Diagnostics;

void Compute(std::ostream& os)
{
    if (qchem::Diagnostics::Enabled("nl_per_l")) os << "[nl] l=1 E=-0.25\n";    // a plain switch
    if (auto v = qchem::Diagnostics::Value("mesh_ortho"))                        // a switch with an argument
        os << "[mesh] depth " << std::stoi(*v) << "\n";
}

int main()
{
    std::ostringstream trace;
    {
        // A test switches diagnostics on for one scope instead of setting the environment.
        const qchem::Diagnostics::Scoped nl("nl_per_l"), mesh("mesh_ortho", "4");
        Compute(trace);
    }
    return trace.str() == "[nl] l=1 E=-0.25\n[mesh] depth 4\n" ? 0 : 1;
}
