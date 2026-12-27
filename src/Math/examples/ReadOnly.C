// Two producers of the same table: one computes it on every call, one keeps it.  The caller cannot tell them apart.
import std;
import qchem.Blaze;
using namespace qchem;

rsmat_t ComputeOverlap()
{
    rsmat_t S(2, 0.0);
    S(0,0) = S(1,1) = 1.0;
    S(0,1) = 0.6;
    return S;
}
struct Provider
{
    virtual ~Provider() = default;
    virtual ReadOnly<rsmat_t> Overlap() const = 0;
};
struct Direct : virtual Provider
{
    ReadOnly<rsmat_t> Overlap() const override {return ReadOnly<rsmat_t>(ComputeOverlap());}
};
struct Caching : virtual Provider
{
    Caching() : itsS(std::make_shared<const rsmat_t>(ComputeOverlap())) {}
    ReadOnly<rsmat_t> Overlap() const override {return ReadOnly<rsmat_t>(itsS);}
    std::shared_ptr<const rsmat_t> itsS;
};

int main()
{
    ReadOnly<rsmat_t> S;
    {
        const Caching provider;
        S = provider.Overlap();
    }                                            // the provider is gone; the table is not
    const ReadOnly<rsmat_t> T = Direct().Overlap();
    const rmat_t twice = S.Ref() + T.Ref();      // arithmetic goes through Ref()
    return S(1,0) == 0.6 && twice(0,1) == 1.2 ? 0 : 1;
}
