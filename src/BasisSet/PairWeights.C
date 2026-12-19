// File: BasisSet/PairWeights.C  THE DENSITY'S BULK FACE TO A PAIR WALK: the weight of every (function pair, image) a derivative walk visits.
//
// ★ D STAYS IN THE DENSITY (user rulings 2026-12-19, OOD-SOLID V-BLOCK-DENSITY-SEAL: "Yes let's try the PairWeights idea and remove
// BlockDensity", and on what IrrepCD is: "It is a D contraction engine"; then "Approve PairWeights hubs").  A static term's geometry or
// strain derivative is a WALK over the function pairs of a basis and their lattice images; per (pair, image) it needs ONE number from the
// density, the weight \f$w_{PQ}(n)\f$ its kernel derivative is contracted with.  Until 2026-12-19 the density handed the term its D (the
// \c BlockDensity bag) and the walk formed the weight itself; now the density hands this face, and the walk asks it for a CHUNK of weights at
// a time (one LMultiplet pair x one image: a virtual call beside a kernel call, measured free: V-BLOCK-DENSITY-SEAL's probe table).
//
// WHAT A WEIGHT IS.  A walk's functions are its PARENT basis's (a lattice basis for its k-blocks, the raw AO basis for its SALC blocks, the
// block itself where nothing folds), and its derivative is \f$\sum_{PQ,n} w_{PQ}(n)\,\partial m_{PQ}(n)\f$ with m the parent's real-space
// matrix element at image n.  So w is how the DENSITY's blocks map onto the parent's pairs:
//   - a Bloch block at k (\c BlochPairWeights): \f$w_{PQ}(n)=\mathrm{Re}[\bar D_{PQ}\,e^{ik\cdot R_n}]\f$, the phase from its fold record
//     (\c KFoldable::FoldPhase, never a k vector);
//   - a SALC block (\c SALCPairWeights): \f$w_{PQ}=(O_\Gamma D_\Gamma O_\Gamma^T)_{PQ}\f$, at the one image n = 0;
//   - a block that is its own parent (\c DensePairWeights: a molecule's raw block, a plane-wave block): \f$w_{PQ}=D_{PQ}\f$.
// A real-function walk (Gaussians) asks the REAL fill; a complex-function basis (plane waves, no images) asks the COMPLEX fill, whose weight
// is the block's own D.  The arithmetic is the walks' own of 2026-12-18, so the face moved no number.
//
// THE SEALED LEND (V-PAIRPROJECTOR-D-BORROW, user ruling 2026-12-17; and 2026-12-19 (b): "the KB projector staying on the 12-17 seal with the
// samplers").  A reader that is NOT a pair walk -- the XC samplers (a GEMM of D with point tables), the KB projectors (D applied to projector
// columns), the Hartree fold's fitters -- still needs the block's D.  It gets it SEALED: \c Lend gives a \c FoldBlockD anyone may carry and
// only a \c FoldBorrower may open (\c grep LentD; ctest \c FoldBorrowerAudit holds the borrowers to the list ruled).  Each such reader is an
// OpenWork row for its own bulk face ("the density applies itself to X"), after which no lend survives.
export module qchem.BasisSet.PairWeights;
import std.compat;
export import qchem.Types;                 // hmat_t, rmat_t, ivec3_t, dcmplx
export import qchem.BasisSet.KFoldable;    // the Bloch realization's phase provider

export namespace qchem::BasisSet
{

class FoldBorrower;
//! \brief The density matrix of one block, LENT for one call (the density keeps its D).
//!
//! SEALED (OOD-SOLID V-PAIRPROJECTOR-D-BORROW, user ruling 2026-12-17 "(c) seal now, invert later").  The k-fold sums several blocks'
//! D before the grid, one collocation for the whole k mesh (lane H measured it 7-34x faster than block by block), so a density LENDS
//! its D to the fold's forward.  That lending must not become a door to D around the \c ChargeDensity hub ("I know I can get D through
//! that PairProjector struct ... and avoid the hub change bureaucracy").  So anyone may LEND (construct from a D they hold), and only a
//! \c FoldBorrower may READ, through its one accessor \c FoldBorrower::LentD.  \c grep LentD lists every read; ctest
//! \c FoldBorrowerAudit holds the borrowing classes to the list ruled.  To compute something else from D, ask the density (a hub change:
//! bring the diff), never a new borrower.  (Moved here from qchem.BasisSet.PairProjector 2026-12-19, so \c PairWeights can lend it.)
class FoldBlockD
{
public:
    explicit FoldBlockD(const hmat_t<double>& D) : real(&D) {}    //!< a real block's D
    explicit FoldBlockD(const hmat_t<dcmplx>& D) : bloch(&D) {}   //!< a complex (Bloch) block's D
private:
    friend class FoldBorrower;
    const hmat_t<double>* real =nullptr;
    const hmat_t<dcmplx>* bloch=nullptr;
};
//! \brief THE ONE DOOR TO A LENT D (V-PAIRPROJECTOR-D-BORROW): a class that reads a lent D derives from me, PRIVATELY, by name, and
//! reads each block's D through \c LentD.  The borrowers, ruled (ctest \c FoldBorrowerAudit, \c scripts/audit-fold-borrowers): the
//! projection fold and its per-block default (\c FoldedForward, \c PerBlockForward), the Hartree force/virial fold and its per-block
//! default (\c FoldedRepulsionTerms, \c PerBlockRepulsion), and -- 2026-12-19 (b), until each has its bulk face -- the terms whose
//! derivative is not a pair walk (the XC samplers' terms, the KB projector terms, the +U term, the Dunlap Hartree).  Data-free.
class FoldBorrower
{
protected:
    //! The lent D of one block: exactly one of the two is set, on the face its block has.
    struct Lent
    {
        const hmat_t<double>* real;
        const hmat_t<dcmplx>* bloch;
    };
    static Lent LentD(const FoldBlockD& d) {return {d.real, d.bloch};}
    //! The lent D on the scalar \a U the reader's block has; THROWS when the lend is on the other one (a block's D is on its own face).
    template <class U> static const hmat_t<U>& LentMatrix(const FoldBlockD& d, const char* who)
    {
        const hmat_t<U>* p=nullptr;
        if constexpr (std::is_same_v<U,double>) p=d.real; else p=d.bloch;
        if (!p) throw std::logic_error(std::string(who)+": the lent density matrix is not on the block's own scalar");
        return *p;
    }
    FoldBorrower() = default;
    ~FoldBorrower() = default;
};

//! \brief THE DENSITY'S WEIGHTS ON ONE PARENT BASIS'S PAIRS (see the file head): what a static term's derivative walk reads instead of D.
//! A density builds one for one derivative call (it holds a reference to that density's D: valid for the call); data-free face.
class PairWeights
{
public:
    virtual ~PairWeights() = default;
    //! The PARENT basis's function count: a walk checks it ONCE at its entry (a weight object for another basis is a broken invariant,
    //! which the walk THROWS on).
    virtual size_t NumFunctions() const=0;
    //! The REAL weights of a real-function walk at image \a n: \f$W[p\,n_j+q]=w_{i_0+p,\,j_0+q}(n)\f$, \a W holding \a ni x \a nj.  A weight
    //! object with no images (a SALC fold, a molecule) THROWS for n != 0.
    virtual void Fill(size_t i0, size_t ni, size_t j0, size_t nj, const ivec3_t& n, double* W) const=0;
    //! The COMPLEX weights of a complex-function basis (plane waves; no images): \f$W[p\,n_j+q]=D_{i_0+p,\,j_0+q}\f$, the block's own D.
    //! THROWS for a fold whose parent is not the block (a SALC block).
    virtual void Fill(size_t i0, size_t ni, size_t j0, size_t nj, dcmplx* W) const=0;
    //! The block's D, SEALED (see the file head): only a \c FoldBorrower opens it.  A FOLD (\c SummedPairWeights) has no one block, and THROWS.
    virtual FoldBlockD Lend() const=0;
};

//! The real weights of a whole image-0 table, \a w.NumFunctions() square: for a walk whose kernels take a dense real weight matrix (the
//! molecular species-field and nuclear walks).  \a who names the walk in a throw.
rmat_t RealWeightTable(const PairWeights& w, const char* who);
//! The complex weights of a whole table (a plane-wave basis's sums over every (G, G') pair).
mat_t<dcmplx> ComplexWeightTable(const PairWeights& w, const char* who);

//! \brief THE WEIGHTS OF A BLOCK THAT IS ITS OWN PARENT (no fold): a molecule's raw block, a plane-wave block, and a matrix that is not a
//! density at all (the Pulay W, a unit test's adjoint).  Real fill: \f$w=D_{PQ}\f$ (T double) or \f$\mathrm{Re}D_{PQ}\f$ (T complex), image 0.
template <class T> class DensePairWeights : public PairWeights
{
public:
    explicit DensePairWeights(const hmat_t<T>& D) : itsD(D) {}
    size_t NumFunctions() const override {return itsD.rows();}
    void Fill(size_t i0, size_t ni, size_t j0, size_t nj, const ivec3_t& n, double* W) const override;
    void Fill(size_t i0, size_t ni, size_t j0, size_t nj, dcmplx* W) const override;
    FoldBlockD Lend() const override {return FoldBlockD(itsD);}
private:
    const hmat_t<T>& itsD;
};
//! \brief THE WEIGHTS OF A BLOCH BLOCK (a k-block of a lattice basis, a real TRIM block): \f$w_{PQ}(n)=\mathrm{Re}[\bar D_{PQ}\,\varphi(n)]\f$,
//! \f$\varphi\f$ the block's own fold phase (\c KFoldable::FoldPhase).  The complex fill is the block's own D.
template <class T> class BlochPairWeights : public PairWeights
{
public:
    BlochPairWeights(const hmat_t<T>& D, const KFoldable& phases) : itsD(D), itsPhases(phases) {}
    size_t NumFunctions() const override {return itsD.rows();}
    void Fill(size_t i0, size_t ni, size_t j0, size_t nj, const ivec3_t& n, double* W) const override;
    void Fill(size_t i0, size_t ni, size_t j0, size_t nj, dcmplx* W) const override;
    FoldBlockD Lend() const override {return FoldBlockD(itsD);}
private:
    const hmat_t<T>& itsD;
    const KFoldable& itsPhases;
};
//! \brief THE WEIGHTS OF A SALC BLOCK: its D folded up to the raw basis, \f$O_\Gamma D_\Gamma O_\Gamma^T\f$ (built ONCE, here: a weight object
//! lives for one derivative call), at the one image n = 0.  No complex fill (the parent is not the block).
class SALCPairWeights : public PairWeights
{
public:
    SALCPairWeights(const hmat_t<double>& D, const rmat_t& O);
    size_t NumFunctions() const override {return itsDao.rows();}
    void Fill(size_t i0, size_t ni, size_t j0, size_t nj, const ivec3_t& n, double* W) const override;
    void Fill(size_t i0, size_t ni, size_t j0, size_t nj, dcmplx* W) const override;
    FoldBlockD Lend() const override {return FoldBlockD(itsD);}
private:
    const hmat_t<double>& itsD;
    hmat_t<double>        itsDao;   //!< O D Oᵀ on the raw basis
};

//! \brief THE FOLD OF SEVERAL BLOCKS' WEIGHTS ON ONE PARENT (V-BLOCK-DENSITY-SEAL step 2, user rulings 2026-12-19): \f$w=\sum_b w_b\f$, each
//! element summed member by member in the order given (the members' blocks share one parent: one \c IrrepFold domain).  A pair walk is
//! linear in its weights, so ONE walk over the sum is the sum of the members' walks: the k blocks of a lattice basis (and its real TRIM
//! blocks, and both spins) in one lattice walk, a molecule's SALC blocks in one raw-basis walk.  Real weights only: the complex fill and the
//! lend THROW (a plane-wave basis has no fold domain, and a borrower walks block by block).  Holds the members by reference: valid while they are.
class SummedPairWeights : public PairWeights
{
public:
    explicit SummedPairWeights(std::vector<const PairWeights*> members);
    size_t NumFunctions() const override {return itsMembers.front()->NumFunctions();}
    void Fill(size_t i0, size_t ni, size_t j0, size_t nj, const ivec3_t& n, double* W) const override;
    void Fill(size_t i0, size_t ni, size_t j0, size_t nj, dcmplx* W) const override;
    FoldBlockD Lend() const override;
private:
    std::vector<const PairWeights*> itsMembers;
};

} // namespace qchem::BasisSet
