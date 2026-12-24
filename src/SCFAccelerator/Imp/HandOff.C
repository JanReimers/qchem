// File: SCFAccelerator/Imp/HandOff.C  Implementation of qchem.HandOff: the hand-off line, on the run's console (ReportingSplitDesign R5).
module qchem.HandOff;
import std.compat;
import qchem.Reporting;   // Console: the one sink every always-on line goes to

namespace qchem
{
void PrintHandOff(std::size_t iteration, const HandOffRequest& h, const std::string& note)
{
    std::ostringstream os;   // composed whole, then one write: a sink sees the complete line
    os << "[handoff] iteration " << iteration << ": " << h.from << " -> " << h.to << " (" << h.why << ")" << note << "\n";
    report::Console() << os.str() << std::flush;
}
} // namespace qchem
