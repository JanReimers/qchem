// A number from text: finite, or refused by name.
import qchem.ParseNumber;
import std.compat;

int main()
{
    const bool good = qchem::ParseNumber("1.5e-3")==1.5e-3 && !qchem::ParseNumber("nan") && !qchem::ParseNumber("1.5x");
    try { (void)qchem::StatedNumber("nan", "--rmin"); }
    catch (const std::invalid_argument& e) { std::cout<<e.what()<<"\n"; return good ? 0 : 1; }   // --rmin is not a number: 'nan'
    return 1;
}
