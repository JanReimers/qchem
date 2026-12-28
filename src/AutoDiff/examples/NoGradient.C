// The derivative of a pair energy: one model has it, the other says why it does not.
import std;
import qchem.AutoDiff;
import qchem.Outcome;

using Slope = qchem::Outcome<double, qchem::AutoDiff::NoGradient>;   // dE/dr, or the reason there is none

Slope CoulombSlope(double r)  {return Slope::Ok(-1/(r*r));}
Slope HardWallSlope(double r) {return Slope::Fail({std::format("the hard wall has a step, no slope at r = {}", r)});}

int main()
{
    double total = 0.0;
    bool   complete = true;
    for (const Slope& s : {CoulombSlope(2.0), HardWallSlope(2.0)})
    {
        if (s) total += s.Value();
        else {complete = false; std::cout << "no force: " << s.Error().why << "\n";}   // never count it as zero
    }
    return total == -0.25 && !complete ? 0 : 1;
}
