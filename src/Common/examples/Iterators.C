// Let clients loop over a container's elements, or over one face of them, without seeing how they are stored.
import std;
import qchem.Iterators;

struct Block                                     // the general face of an element
{
    virtual ~Block() = default;
    virtual int Functions() const = 0;
};
struct RealBlock : virtual Block                 // a more special face
{
    virtual double Trace() const = 0;
};
struct LMultiplet : virtual RealBlock
{
    explicit LMultiplet(int n) : itsN(n) {}
    int    Functions() const override {return itsN;}
    double Trace    () const override {return 0.5*itsN;}
    int itsN;
};

class Basis
{
public:
    Basis() : itsMultiplets{LMultiplet(1), LMultiplet(3)} {}
    const Block* operator[](std::size_t i) const {return &itsMultiplets[i];}

    auto Iterate() const {return qchem::IndexProxy<const Basis>(this, itsMultiplets.size());}
    template <class D> auto Iterate() const {return qchem::D_IndexProxy<const D, const Basis>(this, itsMultiplets.size());}
private:
    std::vector<LMultiplet> itsMultiplets;           // private: clients see only the ranges
};

int main()
{
    const Basis basis;
    int    size  = 0;
    double trace = 0;
    for (const Block*     b : basis.Iterate())            size  += b->Functions();
    for (const RealBlock* b : basis.Iterate<RealBlock>()) trace += b->Trace();   // an element without that face throws FaceMissing
    return size == 4 && trace == 2.0 ? 0 : 1;
}
