// Cache something about ANOTHER object: key it by that object's serial number, never by its address.
import std;
import qchem.InstanceToken;

class FitBasis
{
public:
    const qchem::InstanceToken& Instance() const {return itsInstance;}
private:
    qchem::InstanceToken itsInstance;            // every FitBasis, a copy included, gets its own serial
};

struct Entry
{
    std::weak_ptr<const std::uint64_t> alive;    // expires when the FitBasis dies
    double                             table;
};

int main()
{
    std::map<std::uint64_t, Entry> cache;
    auto       a = std::make_unique<FitBasis>();
    const auto b = std::make_unique<FitBasis>(*a);
    cache[a->Instance().Serial()] = {a->Instance().Alive(), 1.0};
    cache[b->Instance().Serial()] = {b->Instance().Alive(), 2.0};

    a.reset();                                   // its entry can never be asked for again, so drop it
    std::erase_if(cache, [](const auto& e) {return e.second.alive.expired();});

    return cache.size() == 1 && cache.at(b->Instance().Serial()).table == 2.0 ? 0 : 1;
}
