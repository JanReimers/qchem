// Thread a loop over independent items, and the loops inside each item, without ever threading both at once.
import std;
import qchem.Parallel;

std::vector<double> BuildBlock(std::size_t block)
{
    std::vector<double> out(1000);
    // An inner loop takes InnerThreads(): 1 when an outer loop is already running this item on a thread of its own.
    #pragma omp parallel for schedule(static) num_threads(qchem::InnerThreads())
    for (std::size_t i = 0; i < out.size(); i++) out[i] = std::sqrt(double(block*i));
    return out;
}

std::vector<std::vector<double>> BuildAll(std::size_t n)
{
    std::vector<std::vector<double>> blocks(n);
    qchem::OuterFor(n, [&](std::size_t b) { blocks[b] = BuildBlock(b); });   // each item writes only its own slot
    return blocks;
}

//! [lazylock]
class RootTable
{
public:
    double Root(int i) const                                                 // may be asked from inside an OuterFor item
    {
        const std::lock_guard<std::mutex> lock(itsLock.m);
        const auto [it, isNew] = itsRoots.try_emplace(i);
        if (isNew) it->second = std::sqrt(double(i));
        return it->second;
    }
private:
    mutable std::map<int, double> itsRoots;                                  // filled on the first ask
    qchem::LazyLock               itsLock;                                   // a copy of the RootTable gets its own lock
};
//! [lazylock]

int main()
{
    const auto serial = BuildAll(8);                                         // 1 thread unless QCHEM_OPENMP_THREADS says otherwise
    std::vector<std::vector<double>> threaded;
    {
        const qchem::ScopedWorkerThreads threads(4);                         // this scope's thread count
        threaded = BuildAll(8);
    }

    const RootTable table;
    std::vector<double> roots(8);
    qchem::OuterFor(8, [&](std::size_t i) { roots[i] = table.Root(int(i % 2)); });

    return threaded == serial && roots[7] == 1.0 ? 0 : 1;                    // bit for bit the same as the serial run
}
