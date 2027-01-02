// File: BasisSet/Gaussian/Lattice/LatticeSums.C  The Bloch matrices of a Gaussian basis, as sums of an engine's integrals over the images of a cell.
//
// The design: doc/Records/IntegralEngineDesign.md, section 8.  ENGINE-FREE: this module imports no engine.

//! \brief qchem.BasisSet.Gaussian.Lattice.LatticeSums: the Bloch matrices of a Gaussian basis, on any integral engine.
//! \ingroup qcGaussian_BS
//!
//! \par Usage
//! \include BasisSet/Gaussian/examples/LatticeSums.C
export module qchem.BasisSet.Gaussian.Lattice.LatticeSums;
import std.compat;
export import qchem.BasisSet.Gaussian.IntegralEngine;
export import qchem.BasisSet.Gaussian.Lattice.KernelBounds;
import qchem.BasisSet.PairWeights;
import qchem.Parallel;   // LazyLock
import qchem.Structure;
import qchem.UnitCell;
import qchem.Types;

export namespace qchem::BasisSet::Gaussian
{
//! \brief How many integrals one call to an engine returns, about: one size for every engine.  It bounds the memory of a call, and an engine shares
//! out one call's work among its threads.  PROVISIONAL, measured on one engine only.
// MEASURED 2027-01-01 (lane H) on our own engine, LiCoO2 in DZVP-MOLOPT-SR, eps 1e-10, overlap / kinetic / nuclear in seconds.  4 threads:
//   2^8  0.69 / 2.04 / 2.87     2^12 0.29 / 0.97 / 1.40     2^14 0.20 / 0.67 / 0.91     2^16 0.18 / 0.58 / 0.79
//   2^18 0.17 / 0.56 / 0.78     2^20 0.17 / 0.56 / 0.76     everything in one call 0.17 / 0.56 / 0.76
// 1 thread: no trend from 2^12 up (0.55 / 1.94 / 2.84).  2^20 integrals are 8 MB.  Lattice step 6 measures libcint and settles the number.
constexpr size_t kLatticeIntegralsPerCall=size_t(1)<<20;

//! \brief THE ONE-ELECTRON BLOCH MATRICES of one list of Cartesian functions in a crystal:
//! \f[ M_{ab}(k)=\sum_n\varphi_k(n)\,\langle a|O|b(\cdot-R_n)\rangle,\qquad\text{norms included.} \f]
//!
//! The integrals do not depend on k, so they are asked of the engine once for each operator and cell, kept, and each k only sums phases.  Which
//! images are summed follows from the screen \f$\varepsilon\f$ and \c KernelBounds: no radius is ever chosen.
//!
//! CLIENT: the Cartesian orbital block, which answers \c LatticeSum1E with it.  Safe to call from several threads; the first one that needs a
//! series builds it while the others wait.
class LatticeSums
{
public:
    //! The Bloch phase of cell n: who knows k gives it, and at Gamma it is 1.
    using cellphase_t=std::function<dcmplx(const ivec3_t&)>;
    //! \a integrals may be null: a matrix asked for then THROWS, naming the group of integrals.  \a perCall is there for the test that shows that
    //! the result does not depend on it.
    LatticeSums(const FunctionList& functions, std::shared_ptr<const LatticeOneElectronIntegrals> integrals, size_t perCall=kLatticeIntegralsPerCall);

    //! The screen: an image is left out when its integrals are below \a eps.  A new value drops every series kept.
    void   BindScreen(double eps);
    const KernelBounds& Bounds() const [[clang::lifetimebound]] {return itsBounds;}

    chmat_t Overlap(const cellphase_t& phase, const UnitCell& cell) const;
    chmat_t Kinetic(const cellphase_t& phase, const UnitCell& cell) const;   //!< \f$-\nabla^2\f$: no factor ½, which is the Hamiltonian's
    //! The attraction of the nuclei of \a nuclei, as they stand: their images are not added.
    chmat_t Nuclear(const cellphase_t& phase, const UnitCell& cell, const Structure* nuclei) const;
    //! \f$\sum_{ab}\sum_nw_{ab}(n)\langle a|b(\cdot-R_n)\rangle\f$ over both triangles.  For the weights of one Bloch block it is Re Tr(D† S(k)).
    double  OverlapTrace(const PairWeights& w, const UnitCell& cell) const;
private:
    enum class Operator {Overlap, Kinetic, Nuclear};
    //! Every integral of one operator in one cell, contraction pair by contraction pair (a <= b), image by image.
    struct Series
    {
        struct Pair { size_t a, b, firstEntry; };   //!< its entries run to the next pair's
        std::vector<ivec3_t>  cells;                //!< the images that occur
        std::vector<Pair>     pairs;                //!< one past the end last
        std::vector<unsigned> entryCell;            //!< each entry's image, in \a cells
        std::vector<double>   values;               //!< the entries' blocks, in order
    };
    //! What a series depends on, by value.
    struct Key
    {
        Operator op;
        std::array<double,9> edges;
        std::vector<std::array<double,4>> nuclei;
        auto operator<=>(const Key&) const = default;
    };
    const Series& Get  (Operator op, const UnitCell& cell, const Structure* nuclei) const;
    Series        Build(Operator op, const UnitCell& cell, const Structure* nuclei) const;
    chmat_t       Sum  (const Series& s, const cellphase_t& phase) const;
    //! f(pair, entry, its first integral) over every entry of \a s, in order.
    template <class F> void ForEntries(const Series& s, F f) const;

    FunctionList                                        itsFunctions;
    std::shared_ptr<const LatticeOneElectronIntegrals>  itsIntegrals;
    size_t                                              itsPerCall;
    double                                              itsEps=ScreenEps(GPWTolerances{});
    KernelBounds                                        itsBounds;
    mutable std::map<Key,std::shared_ptr<const Series>> itsSeries;
    qchem::LazyLock                                     itsLock;
};
} // namespace qchem::BasisSet::Gaussian
