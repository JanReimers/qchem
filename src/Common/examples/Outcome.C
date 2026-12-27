// A call that can fail for a reason its caller should handle returns an Outcome: the value, or the reason there is none.
import std;
import qchem.Outcome;

using Energy = qchem::Outcome<double, std::string>;       // the value's type, then the reason's

Energy PairEnergy(double r)
{
    if (r <= 0) return Energy::Fail("PairEnergy: the two atoms sit on the same point");
    return Energy::Ok(1/r);
}

int main()
{
    const Energy good = PairEnergy(2.0);
    const Energy bad  = PairEnergy(0.0);

    if (!bad) std::cout << "refused: " << bad.Error() << "\n";
    const double E = good ? good.Value() : 0.0;           // Value() of a failed Outcome throws, in every build

    return E == 0.5 && !bad ? 0 : 1;
}
