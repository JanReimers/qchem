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
import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;   // GeometryPullback
import qchem.BasisSet.PairWeights;
import qchem.Parallel;   // LazyLock
import qchem.Math.SolidHarmonics;   // CartGaussian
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

//! \brief THE BLOCH MATRICES of one list of Cartesian functions in a crystal, for the one-electron operators and for a pseudopotential in closed form:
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
    //! The Gaussian that stands for an atom of charge Z in a field.  Its centre is not read.
    using field_t=std::function<Math::CartGaussian(int Z)>;
    //! A handle of \a integrals may be null: a matrix that needs it then THROWS, naming the group of integrals.  \a perCall is there for the test
    //! that shows that the result does not depend on it.
    LatticeSums(const FunctionList& functions, const LatticeIntegrals& integrals, size_t perCall=kLatticeIntegralsPerCall);

    //! The screen: an image is left out when its integrals are below \a eps.  A new value drops every series kept.
    void   BindScreen(double eps);
    const KernelBounds& Bounds() const [[clang::lifetimebound]] {return itsBounds;}

    chmat_t Overlap(const cellphase_t& phase, const UnitCell& cell) const;
    chmat_t Kinetic(const cellphase_t& phase, const UnitCell& cell) const;   //!< \f$-\nabla^2\f$: no factor ½, which is the Hamiltonian's
    //! The attraction of the nuclei of \a nuclei, as they stand: their images are not added.
    chmat_t Nuclear(const cellphase_t& phase, const UnitCell& cell, const Structure* nuclei) const;
    //! \brief \f$\langle a|\sum_{An'}g_A(\cdot-R_{n'})|b\rangle_k\f$: the field of \a ofZ on every atom of \a atoms and every image of it.  A term is left
    //! out when \f$e^{-x}<\varepsilon\f$, x being \c ThreeGaussianExponent of the most diffuse primitives and the field's Gaussian.
    chmat_t Field  (const cellphase_t& phase, const UnitCell& cell, const Structure* atoms, const field_t& ofZ) const;
    //! Its FINITE form: the atoms and the functions as they stand, no images.
    chmat_t Field  (const Structure* atoms, const field_t& ofZ) const;
    //! \f$\sum_n\varphi_k(n)\langle a|g(\cdot-R_n)\rangle\f$, \a g taken without a norm.  Not kept: each call computes its integrals.
    cvec_t  Overlap(const cellphase_t& phase, const UnitCell& cell, const Math::CartGaussian& g) const;
    cvec_t  Overlap(const Math::CartGaussian& g) const;   //!< the finite form
    //! \f$\sum_n\varphi_k(n)\langle g|h(\cdot-R_n)\rangle\f$, both without a norm.  This list's functions do not enter.
    dcmplx  Overlap(const cellphase_t& phase, const UnitCell& cell, const Math::CartGaussian& g, const Math::CartGaussian& h) const;
    double  Overlap(const Math::CartGaussian& g, const Math::CartGaussian& h) const;   //!< the finite form
    //! \f$\sum_{ab}\sum_nw_{ab}(n)\langle a|b(\cdot-R_n)\rangle\f$ over both triangles.  For the weights of one Bloch block it is Re Tr(D† S(k)).
    double  OverlapTrace(const PairWeights& w, const UnitCell& cell) const;

    //! \name THE DERIVATIVES of the sums above, with respect to the sites and to a homogeneous strain of cell and atoms
    //! They go over the same images, with the same screens, as the sum they differentiate: each pair of a sum and its derivative shares one walk.
    //! The virial is \f$\sum_X(\partial E/\partial X_a)X_b\f$ over every centre X where it stands, the images too.  THROW without a structure, on a
    //! function that sits on none of its sites, and on weights of another size.
    //!@{
    using GeometryPullback=LatticeSum1E::GeometryPullback;
    //! Of \f$\sum_{ab}\sum_nw_{ab}(n)\langle a|b(\cdot-R_n)\rangle\f$ over both triangles, as \c OverlapTrace.
    GeometryPullback OverlapPullback(const PairWeights& w, const UnitCell& cell, const Structure* sites) const;
    GeometryPullback KineticPullback(const PairWeights& w, const UnitCell& cell, const Structure* sites) const;
    //! The same for \c Field; each Gaussian moves with its atom.
    GeometryPullback FieldPullback  (const PairWeights& w, const UnitCell& cell, const Structure* atoms, const field_t& ofZ) const;
    //! Of \f$\mathrm{Re}\sum_a\bar u_a^*b_a\f$, b = \c Overlap(phase, cell, g), \a g on site \a on.
    GeometryPullback OverlapPullback(const cellphase_t& phase, const UnitCell& cell, const Math::CartGaussian& g, size_t on, const cvec_t& ubar,
                                     const Structure* sites) const;
    //!@}
private:
    enum class Operator {Overlap, Kinetic, Nuclear, Field};
    //! Every integral of one operator in one cell, for contraction pairs a <= b.
    struct Series
    {
        std::vector<ivec3_t>          cells;     //!< the images that occur
        std::vector<ImageList::Entry> entries;   //!< of one pair: in the order of the walk.  An entry's offset is a number in \a cells
        std::vector<double>           values;    //!< the entries' blocks, in order
    };
    using Key=std::vector<double>;   //!< what a series depends on, by value
    //! Some entries of a walk, as many as one call to an engine takes.
    struct Package;
    class  Collector;
    //! \name The two walks.  \a compute gets the entries, package by package; a sum and its derivative differ only there.
    //!@{
    void EachPackage     (Operator op, const UnitCell& cell, const std::function<void(const Package&)>& compute) const;
    void EachFieldPackage(const UnitCell* cell, const std::vector<Math::CartGaussian>& field,
                          const std::function<void(const Package&, const FieldLists&)>& compute) const;   //!< a null \a cell: the finite form
    //!@}

    static Key    KeyOf(Operator op, const UnitCell& cell, const Structure* atoms);
    const Series& Get  (const Key& key, const std::function<Series()>& build) const;
    Series        Build(Operator op, const UnitCell& cell, const Structure* nuclei) const;
    Series        BuildField(const UnitCell* cell, const Structure* atoms, const field_t& ofZ) const;   //!< a null \a cell: the finite form
    chmat_t       Sum  (const Series& s, const cellphase_t& phase) const;
    //! What weighs each integral of \a p when only pairs a <= b are computed: twice \a w off the diagonal, nothing below it.
    std::vector<double> Weights(const Package& p, const PairWeights& w) const;
    GeometryPullback OneElectronPullback(Operator op, const PairWeights& w, const UnitCell& cell, const Structure* sites) const;
    void                CheckWeights(const PairWeights& w, const char* who) const;
    std::vector<size_t> SitesOf(const Structure* sites, const char* who) const;   //!< the site each contraction sits on
    //! f(entry, its first integral) over every entry of \a s, in order.
    template <class F> void ForEntries(const Series& s, F f) const;

    FunctionList                                        itsFunctions;
    LatticeIntegrals                                    itsIntegrals;
    size_t                                              itsPerCall;
    double                                              itsEps=ScreenEps(GPWTolerances{});
    KernelBounds                                        itsBounds;
    mutable std::map<Key,std::shared_ptr<const Series>> itsSeries;
    qchem::LazyLock                                     itsLock;
};
} // namespace qchem::BasisSet::Gaussian
