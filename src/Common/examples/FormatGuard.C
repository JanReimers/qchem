// Print one number in a special format and leave the stream as it was.
import std;
import qchem.FormatGuard;

void PrintEnergy(std::ostream& os, double E)
{
    const qchem::FormatGuard keep(os);           // remembers flags, precision and fill
    os << std::fixed << std::setprecision(2) << E;
}                                                // puts them back here, after an exception too

int main()
{
    std::ostringstream os;
    PrintEnergy(os, -76.0242);
    os << " " << 0.4567;                         // the stream's own format again
    return os.str() == "-76.02 0.4567" ? 0 : 1;
}
