// Ask an object for a face it must have.  If it does not have it, the exception says which object, which face and who asked.
import std;
import qchem.FaceMissing;

struct Basis                                     // the general face the caller is handed
{
    virtual ~Basis() = default;
};
struct HasPseudopotential : virtual Basis        // the special face one caller needs
{
    virtual double ProjectorNorm() const = 0;
};
struct GaussianBasis : virtual HasPseudopotential
{
    double ProjectorNorm() const override {return 1.5;}
};
struct PlainBasis : virtual Basis {};

double NonLocalEnergy(const Basis& b)
{
    const auto& pp = qchem::RequireFace<HasPseudopotential>(b, "NonLocalEnergy", "basis of atom 3");
    return 2*pp.ProjectorNorm();
}

int main()
{
    const double energy = NonLocalEnergy(GaussianBasis());   // 3.0
    try
    {
        NonLocalEnergy(PlainBasis());                   // has no pseudopotential face
        return 1;
    }
    catch (const qchem::FaceMissing& e)
    {
        std::cout << e.what() << "\n";
        return energy == 3.0 && e.Found() == "PlainBasis" && e.Who() == "NonLocalEnergy" ? 0 : 1;
    }
}
