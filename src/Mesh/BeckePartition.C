// File: BeckePartition.C  The site partition (Becke's fuzzy Voronoi cells and their published variants), and its GEOMETRY GRADIENT.
//! \file Mesh/BeckePartition.C
//! \brief The site partition (Becke's fuzzy Voronoi cells and their published variants), and its GEOMETRY GRADIENT.
//! \ingroup qcMesh
//
// One home for the weight an atom-centred mesh point carries, so the force's grid response differentiates exactly the weight the
// mesh was built with (doc/GeometryOptimizationPlan.md §4, the XC row's part (b); lane B, 2026-11-07).  qcStructure's mesh factory
// calls it; the gradient lives beside it, in qcMesh, because lane S's V-NONLINEAR-MESH takes the mesh away from the Hamiltonian term:
// whoever owns the mesh then, the weight's derivative is a property of the mesh.
//
// THE PARTITION (A. D. Becke, J. Chem. Phys. 88, 2547 (1988)).  For atoms at R_i, a point r owned by atom A:
//     w_A(r) = P_A(r) / Σ_i P_i(r),   P_i(r) = Π_{j≠i} s(ν_ij),   ν_ij = shift(μ_ij),   μ_ij = (|r − R_i| − |r − R_j|) / norm(R_ij).
// The published variants change ONE of three orthogonal concerns, so each concern is its own axis of classes (user ruling 2026-12-08,
// "Yes that like the clean approach", on the controller's three-axis reading of lane B's design note; doc/OpenWork.md "Partition classes"):
//   - the CELL FUNCTION s(ν):        BeckeCell (the iterated polynomial, order k) | SSFCell (Stratmann-Scuseria-Frisch, a = 0.64);
//   - the NORMALISATION of μ:        PlainNormalisation (R_ij) | LaquaNormalisation (min(R_cut, R_ij), clamped);
//   - the BOUNDARY SHIFT ν(μ):       NoShift | the size adjustments (Becke 1988 appendix with Bragg-Slater radii; Treutler-Ahlrichs).
// One class template, Partition<Cell, Normalisation, Shift>, composes one class from each axis: the pair's s(ν(μ)) is INLINE in the row
// loop, and the virtual dispatch (the abstract face CellPartition) is once per (point, atom i) -- the BULK ROW of the user's 2026-11-21
// ruling (a per-pair virtual cost ×1.3 against inline; a bulk row is free or faster, lane S's measurement).  No class enum, no bool.
//
// THE GRADIENT is Enzyme's (the user's ruling, 2026-11-08: derivatives are Enzyme's, not hand-coded; doc/GeometryOptimizationPlan.md, the
// AD verdict): each Partition's weight is a derivative LEAF, differentiated in place in this unit, with the point riding with its owner
// (r = R_A + a fixed offset).  The XC force's grid-response term is Σ_g (w_rad w_ang)_g e_xc(ρ_g) ∂w_g/∂R_D (Johnson, Gill and Pople,
// J. Chem. Phys. 98, 5612 (1993)), and translation invariance makes Σ_D ∂w/∂R_D = 0 exactly.  Enzyme is required (user ruling 2026-11-09),
// so the gradient never refuses.  The hand derivation it replaced (2026-11-07) is the unit test's ORACLE (src/Mesh/tests/BeckePartitionTests.C).
// EVERY gradient is instantiated in THIS unit (the explicit instantiations at its end, the extern ones below): it is the one TU the Enzyme
// plugin compiles (qchem_enzyme_sources in src/Mesh/CMakeLists.txt), so an importer must never instantiate a gradient itself.
module;
#include <cassert>
export module qchem.Mesh.BeckePartition;
import std.compat;
export import qchem.Mesh;      // BeckeCutoff (inline: a leaf this unit differentiates through), rvec3_t
export import qchem.Mesh.Recipe;   // PartitionRecipe: the tags MakeCellPartition turns into classes
import qchem.AutoDiff.Enzyme;             // the weight's gradient
import qchem.PeriodicTable;        // GetBraggSlaterRadius: the size-adjusted shifts' radii

export namespace qchem::qcMesh
{

//! One competitor image atom R_b + L at one mesh point (a molecule's atoms are the images at L = 0).
struct BeckeImage
{
    rvec3_t R;        //!< image position
    double  d;        //!< |r - R|
    bool    inPSet;   //!< cell-function bound >= eps: P is computed and enters the denominator
    size_t  atom;     //!< the cell atom b it images (the site index a boundary shift reads)
};

//! GPW_BECKE_COUNT=1: the per-point COST CENSUS of the partition (qcStructure's MakePeriodicBeckeMesh reads it; the counters' meaning is there).
struct BeckePointCost
{
    unsigned im=0, pset=0, layers=0, retest=0, final_=0, bound=0, dead=0, deadWork=0;
};

//------------------------------------------------------------------------------------------------------------------------------------------
// THE ABSTRACT FACE (no data).  A client holds a CellPartition and asks whole-row questions; it never sees which classes compose it.
//
class CellPartition
{
public:
    virtual ~CellPartition() = default;
    //! \brief The partition weight w_owner(r) over atoms \a R (one atom: 1; coincident atoms: μ = 0).
    virtual double Weight(const std::vector<rvec3_t>& R, size_t owner, const rvec3_t& r) const = 0;
    //! \brief Every atom's weight at \a r at once (the cell functions computed once, not once per owner).  One atom: {1}.
    virtual std::vector<double> Shares(const std::vector<rvec3_t>& R, const rvec3_t& r) const = 0;
    //! \brief ∂w_owner(r)/∂R_D for every atom D, the point riding with its owner (r = R_owner + a fixed offset): Enzyme's reverse mode of
    //! \c Weight.  Sums to zero over D.
    virtual std::vector<rvec3_t> WeightGradient(const std::vector<rvec3_t>& R, size_t owner, const rvec3_t& r) const = 0;

    //! \brief THE BULK ROW: the cell function \f$P_i=\prod_{j\ne i}s(\nu_{ij})\f$ of gathered image \a i over every gathered image.  \a census
    //! counts the inner loop into \a pc.  \a floor > 0: stop once the partial product falls to \a floor or below and return it (every factor
    //! is <= 1, so the full product is no larger): the RELATIVE SCREEN's early exit (\c kBeckeRelativeScreen).  0: the full product.
    virtual double CellFunction(const std::vector<BeckeImage>& im, size_t i, BeckePointCost& pc, bool census, double floor=0.0) const = 0;
    //! \brief An UPPER bound on any pair's s(ν(μ)) given only a LOWER bound \a muLow >= 0 on the plain μ = (d_i − d_j)/R_ij: the periodic
    //! gather's admission screen for an UNSEEN image (its bounds are on the plain μ, from the triangle inequality).
    virtual double MaxS(double muLow) const = 0;
    //! \brief The cell function's factors over a SUBSET only: \f$\prod_{j\in S,\,j\ne i}s(\nu_{ij})\f$ over the gathered images \a subset
    //! (\a n of them).  Every factor is in [0, 1], so it is a rigorous UPPER bound on \f$P_i\f$ (the gather's admission screen).
    virtual double PartialCellFunction(const std::vector<BeckeImage>& im, size_t i, const size_t* subset, size_t n) const = 0;
    //! \brief \c PartialCellFunction of every image in \a which, into \a P (resized to match): the same factors in the same order, so the
    //! same bits, evaluated in batches.
    virtual void PartialCellFunctions(const std::vector<BeckeImage>& im, const std::vector<size_t>& which, const size_t* subset, size_t n,
                                      std::vector<double>& P) const = 0;
    //! \brief \c MaxS for the pair of sites \a si, \a sj (its shift known): a gathered image's one factor against the nearest image.
    virtual double MaxS(double muLow, size_t si, size_t sj) const = 0;
    //! \brief The one-factor bound of every gathered image against the image \a near, into \a bound (resized to match): \c MaxS of the
    //! triangle inequality's \f$(d_b-d_{near})/(d_b+d_{near})\le\mu_{b,near}\f$, and 0 for a point on both nuclei (\c GatherBeckeImages says why).
    virtual void OneFactorBounds(const std::vector<BeckeImage>& im, size_t near, std::vector<double>& bound) const = 0;
    //! \brief A LOWER bound on any pair's s(ν(μ)) given only an UPPER bound \a muHigh on the plain μ.
    virtual double MinS(double muHigh) const = 0;
    //! \brief How far one unseen image at distance >= \a dLow could still move any gathered image that its one-factor bound admits:
    //! the largest \c loose[b] (1 - \c MinS of \f$(d_b-D_{low})/(d_b+D_{low})\f$) over the images with \c loose[b] >= \a eps, 0 with none.
    virtual double UnseenImageEffect(const std::vector<BeckeImage>& im, const std::vector<double>& loose, double dLow, double eps) const = 0;
    //! \brief ∂w/∂X for every gathered image X in \a im (P-set marked, as the periodic weight left them), the point riding its own centre
    //! im[\a target] at the fixed \a offset.  The competitor set and the P-set are HELD (their eps screens are step functions of the
    //! geometry: an eps-level term, dropped as every screen's is).  Enzyme over the weight's own product-and-sum.  Sums to zero over the
    //! images (translation).  CLIENT: an atom-centred quadrature's weight response (the XC term's grid response on a periodic mesh).
    virtual std::vector<rvec3_t> PeriodicWeightGradient(const std::vector<BeckeImage>& im, size_t target, const rvec3_t& offset) const = 0;
    //! \brief The partition as the literature names it, its calibrations included ("Becke 1988, order 3"): the run report's line.
    virtual std::string Name() const = 0;
};

//! \brief Today's production partition: Becke's cell function of order \a k, plain μ, no shift (Partition<BeckeCell, PlainNormalisation,
//! NoShift> below).  Built here, in the Enzyme TU, so no importer instantiates a partition's gradient.
std::shared_ptr<const CellPartition> MakeBeckePartition(int k);
//! \brief THE FACTORY: the partition \a recipe names, Becke order \a beckeOrder (read by the Becke cell only), over sites of atomic
//! numbers \a Z (read by a size-adjusted shift only: its radii).  The one place the recipe's tags become classes.  THROWS
//! \c std::invalid_argument when a shift needs a radius the table lacks (\c PeriodicTable::GetBraggSlaterRadius): the policy
//! layer refuses that structure first (qchem.PartitionPolicy), so the throw is a broken invariant.
std::shared_ptr<const CellPartition> MakeCellPartition(const PartitionRecipe& recipe, int beckeOrder, const std::vector<int>& Z);

} // export namespace qchem::qcMesh

// THE CLASSES are this unit's own (not exported): a client sees only CellPartition and the factories, and every Partition -- its Enzyme
// gradients included -- is instantiated HERE (the file header).
namespace qchem::qcMesh
{
//------------------------------------------------------------------------------------------------------------------------------------------
// AXIS 1, THE CELL FUNCTION s(ν): 1 at ν = −1, 0 at ν = +1, non-increasing.
//
// THE BATCH (lane S 2026-12-31): the row loops below evaluate their factors kBatch at a time, so the compiler vectorises the square root,
// the division and the polynomial.  Each lane is the SAME expression a single pair evaluates and the products are taken in the same order,
// so every result has the same bits (BeckePartitionTests, the Batched cases).  Not a calibration: any size gives the same numbers.
// 16, not 8: clang 23 unrolls an 8-lane loop completely before its vectoriser runs, and the square roots and divisions stayed scalar.  Mesh
// build against one image at a time, Si k222 serial: 8 gave x0.80-0.85, 16 gives x0.64-0.66 (2026-12-31).
inline constexpr size_t kBatch=16;
using Batch = std::array<double,kBatch>;
//! kBatch gathered images, member by member (the vectoriser loads whole registers from these; from the images it would gather lane by lane).
struct Lanes
{
    Batch x, y, z, d;
    std::array<size_t,kBatch> atom;
    void   Load(size_t q, const BeckeImage& b) {x[q]=b.R.x; y[q]=b.R.y; z[q]=b.R.z; d[q]=b.d; atom[q]=b.atom;}
    double Distance(size_t q, const rvec3_t& R) const {return norm(rvec3_t(x[q],y[q],z[q])-R);}
};

//! \brief Becke's iterated smoothing polynomial (A. D. Becke, J. Chem. Phys. 88, 2547 (1988)), order \a k: \c BeckeCutoff.
class BeckeCell
{
public:
    explicit BeckeCell(int k) : itsK(k) {}
    double S(double nu) const {return BeckeCutoff(nu,itsK);}
    //! S of every lane, in place.  The orders in use (2 molecules, 3 solids) are compile-time constants here: a run-time order's inner loop
    //! would keep the lanes scalar.
    void S(Batch& x) const
    {
        switch (itsK)
        {
        case 2:  for (double& v : x) v=BeckeCutoff(v,2);    break;
        case 3:  for (double& v : x) v=BeckeCutoff(v,3);    break;
        default: for (double& v : x) v=BeckeCutoff(v,itsK); break;
        }
    }
    std::string Name() const {return "Becke 1988 cell, order "+std::to_string(itsK);}
private:
    int itsK;
};

//! \brief Stratmann, Scuseria and Frisch's cell function (Chem. Phys. Lett. 257, 213 (1996), eq. 14): s = 1 for ν <= −a, 0 for ν >= a,
//! ½(1 − z(ν/a)) between, z(x) = (35x − 35x³ + 21x⁵ − 5x⁷)/16, a = 0.64.  EXACTLY 1 or 0 outside (−a, a), so an atom's weight is exactly
//! zero on a ball about every other nucleus.  It has no order.
class SSFCell
{
public:
    static constexpr double a=0.64;   //!< the paper's (eq. 14); a value of its formula, not a calibration of ours
    double S(double nu) const
    {
        if (nu<=-a) return 1.0;
        if (nu>= a) return 0.0;
        // THE FACTORED FORM: 1 - z(x) has a fourfold root at x = 1, 1 - z = (1-x)^4 (5x^3 + 20x^2 + 29x + 16)/16, so s goes to 0 smoothly
        // instead of leaving 2^-54 of 1 - z's cancellation where z rounds to just below 1 (an exact zero's image read 5.6e-17).
        const double x=nu/a, u=1.0-x, u2=u*u;
        return u2*u2*(16.0+x*(29.0+x*(20.0+5.0*x)))/32.0;
    }
    void S(Batch& x) const {for (double& v : x) v=S(v);}   //!< S of every lane, in place
    std::string Name() const {return "Stratmann-Scuseria-Frisch 1996 cell (a = 0.64)";}
};

//------------------------------------------------------------------------------------------------------------------------------------------
// AXIS 2, THE NORMALISATION of μ.
//
//! \brief Becke's confocal elliptical coordinate μ = (d_i − d_j)/R_ij; coincident atoms (R_ij = 0) give μ = 0.  The triangle inequality
//! keeps it in [−1, 1].
class PlainNormalisation
{
public:
    //! The denominator is floored at DBL_MIN: the vectorized select computes every lane, and a coincident pair's 0/0 lane trips the NaN
    //! trap (doc/Records/FPTrap.md site 6).  An interatomic distance is never subnormal, so every kept lane is unchanged.
    double Mu(double di, double dj, double Rij) const {return (Rij>0.0) ? (di-dj)/std::max(Rij, std::numeric_limits<double>::min()) : 0.0;}
    //! The interval of THIS μ given a bound \a x on the plain μ: the plain μ itself.
    double AtLeast(double x) const {return x;}
    double AtMost (double x) const {return x;}
    std::string Name() const {return "";}
};

//! \brief Laqua, Kussmann and Ochsenfeld's normalisation (J. Chem. Phys. 149, 204111 (2018), eqs. 7-8): μ = (d_i − d_j)/min(R_cut, R_ij),
//! clamped to [−1, 1].  Becke's own for R_ij <= R_cut; a pair farther apart sees a SHARPER boundary of fixed width, and a point more
//! than R_cut nearer one atom sees the other's factor at exactly 0 (the finite reach).  R_cut: \c kLaquaRCut, a named calibration.
//! ITS KINK: min() has a kink at R_ij = R_cut, so the weights' geometry derivative jumps there; a geometry run refuses this
//! normalisation (user ruling 2026-12-08, policy PartitionForces).
class LaquaNormalisation
{
public:
    explicit LaquaNormalisation(double rCut) : itsRCut(rCut)
    {
        if (!(rCut>0.0)) throw std::invalid_argument("LaquaNormalisation: R_cut must be > 0, got "+std::to_string(rCut));
    }
    double Mu(double di, double dj, double Rij) const
    {
        if (!(Rij>0.0)) return 0.0;   // coincident atoms, as Becke's
        // floored as PlainNormalisation's: a vectorized lane divides before the select, and a coincident pair's 0/0 trips the NaN trap
        const double m=(di-dj)/std::max(std::min(itsRCut,Rij), std::numeric_limits<double>::min());
        return m<-1.0 ? -1.0 : m>1.0 ? 1.0 : m;
    }
    //! The plain μ scaled by R_ij/min(R_cut, R_ij) >= 1, then clamped: a non-negative lower bound stays one (the admission screens' use:
    //! their x is >= 0), and a non-positive upper bound stays one.  A NEGATIVE lower bound bounds nothing, so it gives −1 (the gather only
    //! asks one for a point farther from every atom than a cell spacing, and adds layers until it is not).  A POSITIVE upper bound is the
    //! gather's tail test on a member farther out than the layer floor: there the plain partition's own value is not a rigorous bound
    //! either (it is the series' practical stop, the layers growing past every P-set member), and the whole interval would never stop it
    //! (measured 2026-12-08: the eps 1e-12 test cell did not finish), so it takes the plain value, as Becke's does.
    double AtLeast(double x) const {return x>=0.0 ? x : -1.0;}
    double AtMost (double x) const {return x;}
    std::string Name() const {return "Laqua-Kussmann-Ochsenfeld 2018 normalisation (R_cut "+std::to_string(itsRCut)+" bohr)";}
private:
    double itsRCut;
};

//------------------------------------------------------------------------------------------------------------------------------------------
// AXIS 3, THE BOUNDARY SHIFT ν(μ), indexed by the pair's SITES (a molecule's atoms; a cell's atoms, every image of one sharing its site).
//
//! \brief No shift: ν = μ (the production partition before 2026-12-08).
class NoShift
{
public:
    double Nu(double mu, size_t, size_t) const {return mu;}
    //! The largest |a_ij| a size adjustment adds (none here): the bounds' shift.
    double MaxA() const {return 0.0;}
    std::string Name() const {return "";}
};

//! \brief THE SIZE ADJUSTMENT's shared implementation (A. D. Becke, J. Chem. Phys. 88, 2547 (1988), appendix): ν = μ + a_ij(1 − μ²) with
//! a_ij = u/(u² − 1), u = (χ − 1)/(χ + 1), i.e. a_ij = ¼(1/χ − χ), clamped to |a_ij| <= ½ (so ν stays monotone in μ and ν(±1) = ±1).
//! a_ji = −a_ij.  χ_ij is the derived class's: Becke's R_i/R_j, Treutler-Ahlrichs' sqrt(R_i/R_j).  A larger atom (χ > 1) gets a < 0,
//! so ν < μ and its cell grows.
class SizeAdjustedShift
{
public:
    double Nu(double mu, size_t si, size_t sj) const {return mu+itsA[si*itsN+sj]*(1.0-mu*mu);}
    double MaxA() const {return itsMaxA;}
    std::string Name() const {return itsName;}
protected:
    //! \a chi(i, j): the radius ratio of sites i and j; \a n sites.
    template <class Chi> SizeAdjustedShift(size_t n, const Chi& chi, std::string name) : itsN(n), itsA(n*n, 0.0), itsName(std::move(name))
    {
        for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) if (i!=j)
        {
            const double x=chi(i,j), a=0.25*(1.0/x-x);
            itsA[i*n+j]= a<-0.5 ? -0.5 : a>0.5 ? 0.5 : a;
            itsMaxA=std::max(itsMaxA, std::fabs(itsA[i*n+j]));
        }
    }
    //! The radii of sites \a Z (bohr); THROWS naming an element the table lacks.
    static std::vector<double> Radii(const std::vector<int>& Z, const char* who)
    {
        std::vector<double> r;
        for (int z : Z)
        {
            const std::optional<double> x=thePeriodicTable().GetBraggSlaterRadius(size_t(z));
            if (!x) throw std::invalid_argument(std::string(who)+": no Bragg-Slater radius for "+thePeriodicTable().GetSymbol(size_t(z))
                                                +" (Z = "+std::to_string(z)+"; src/Common/Data/bragg_slater_radii.json)");
            r.push_back(*x);
        }
        return r;
    }
private:
    size_t              itsN;
    std::vector<double> itsA;     //!< a_ij, row-major by site
    double              itsMaxA=0.0;
    std::string         itsName;
};
//! \brief Becke's own size adjustment (1988, appendix) on the Bragg-Slater radii: χ = R_i/R_j.
class BraggSizeAdjusted : public SizeAdjustedShift
{
public:
    explicit BraggSizeAdjusted(const std::vector<int>& Z) : BraggSizeAdjusted(Radii(Z, "BraggSizeAdjusted")) {}
private:
    explicit BraggSizeAdjusted(const std::vector<double>& r)
        : SizeAdjustedShift(r.size(), [&r](size_t i, size_t j){return r[i]/r[j];}, "Becke 1988 size adjustment (Bragg-Slater radii)") {}
};
//! \brief Treutler and Ahlrichs' size adjustment (J. Chem. Phys. 102, 346 (1995)): χ = sqrt(R_i/R_j), on the same Bragg-Slater radii (as
//! PySCF's treutler_atomic_radii_adjust; the paper's own radii table is not checked against these).
class TreutlerAhlrichsSizeAdjusted : public SizeAdjustedShift
{
public:
    explicit TreutlerAhlrichsSizeAdjusted(const std::vector<int>& Z) : TreutlerAhlrichsSizeAdjusted(Radii(Z, "TreutlerAhlrichsSizeAdjusted")) {}
private:
    explicit TreutlerAhlrichsSizeAdjusted(const std::vector<double>& r)
        : SizeAdjustedShift(r.size(), [&r](size_t i, size_t j){return std::sqrt(r[i]/r[j]);}, "Treutler-Ahlrichs 1995 size adjustment (Bragg-Slater radii)") {}
};

//------------------------------------------------------------------------------------------------------------------------------------------
// THE COMPOSITION.  One class per combination, the pair function inline in every row loop.
//
template <class Cell, class Normalisation, class Shift> class Partition final : public virtual CellPartition
{
public:
    Partition(Cell c, Normalisation n, Shift s) : itsCell(std::move(c)), itsNorm(std::move(n)), itsShift(std::move(s)) {}

    //! The pair factor s(ν_ij(μ_ij)) of sites \a si, \a sj: the ONE formula every member below evaluates.
    double Pair(double di, double dj, double Rij, size_t si, size_t sj) const {return itsCell.S(itsShift.Nu(itsNorm.Mu(di,dj,Rij), si, sj));}

    //! The molecular weight's arithmetic, non-virtual: the Enzyme leaf.
    double WeightOf(const std::vector<rvec3_t>& R, size_t owner, const rvec3_t& r) const
    {
        const size_t natom=R.size();
        if (natom==1) return 1.0;
        std::vector<double> dist(natom), P(natom);
        for (size_t i=0; i<natom; i++) dist[i]=norm(r-R[i]);
        for (size_t i=0; i<natom; i++)
        {
            double Pi=1.0;
            for (size_t j=0; j<natom; j++) if (j!=i) Pi*=Pair(dist[i], dist[j], norm(R[i]-R[j]), i, j);
            P[i]=Pi;
        }
        double sum=0.0;
        for (size_t i=0; i<natom; i++) sum+=P[i];
        return (sum>0.0) ? P[owner]/sum : 0.0;
    }
    //! The periodic weight's final product-and-sum over the P-set \a inP, non-virtual: the screened Enzyme leaf (the early exit and the
    //! underflow guard as \c CellFunction has them, so Enzyme differentiates the arithmetic the weight returned).
    double ScreenedWeightOf(const std::vector<rvec3_t>& X, const size_t* site, const char* inP, size_t target, const rvec3_t& r) const
    {
        const size_t n=X.size();
        std::vector<double> d(n);
        for (size_t i=0;i<n;i++) d[i]=norm(r-X[i]);
        double sum=0, Pt=0;
        for (size_t i=0; i<n; i++)
        {
            if (!inP[i]) continue;
            double P=1.0;
            for (size_t j=0; j<n && P>0; j++)
            {
                if (j==i) continue;
                P*=Pair(d[i], d[j], norm(X[i]-X[j]), site[i], site[j]);
                if (P<1e-300) P=0.0;
            }
            sum+=P;
            if (i==target) Pt=P;
        }
        return (sum>0.0) ? Pt/sum : 0.0;
    }

    double Weight(const std::vector<rvec3_t>& R, size_t owner, const rvec3_t& r) const override {return WeightOf(R, owner, r);}
    std::vector<double> Shares(const std::vector<rvec3_t>& R, const rvec3_t& r) const override
    {
        const size_t natom=R.size();
        if (natom==1) return {1.0};
        std::vector<double> dist(natom), P(natom);
        for (size_t i=0; i<natom; i++) dist[i]=norm(r-R[i]);
        double sum=0.0;
        for (size_t i=0; i<natom; i++)
        {
            double Pi=1.0;
            for (size_t j=0; j<natom; j++) if (j!=i) Pi*=Pair(dist[i], dist[j], norm(R[i]-R[j]), i, j);
            P[i]=Pi;
            sum+=Pi;
        }
        if (sum>0.0) for (double& p : P) p/=sum;
        return P;
    }
    std::vector<rvec3_t> WeightGradient(const std::vector<rvec3_t>& R, size_t owner, const rvec3_t& r) const override;   // below: Enzyme's

    double CellFunction(const std::vector<BeckeImage>& im, size_t i, BeckePointCost& pc, bool census, double floor=0.0) const override
    {
        double P=1.0;
        unsigned jThis=0;
        auto Take=[&](size_t j, double s)
        {
            if (j==i) return;
            P*=s;
            if (census) { pc.final_++; jThis++; }   // ONE predictable branch; nothing when off
            if (P<1e-300) P=0.0;          // underflow guard, not a screen
        };
        const size_t n=im.size(), nFull=n-n%kBatch;
        for (size_t j0=0; j0<nFull && P>floor; j0+=kBatch)
        {
            const Batch s=RowBatch(im[i], &im[j0]);
            for (size_t q=0; q<kBatch && P>floor; q++) Take(j0+q, s[q]);
        }
        for (size_t j=nFull; j<n && P>floor; j++) if (j!=i) Take(j, Pair(im[i].d, im[j].d, norm(im[i].R-im[j].R), im[i].atom, im[j].atom));
        if (census && P==0.0) { pc.dead++; pc.deadWork+=jThis; }
        return P;
    }
    // THE BOUNDS.  ν = μ' + a(1 − μ'²) is increasing in μ' on [−1, 1] for |a| <= 1/2, and s is non-increasing, so the extreme s over every
    // shift |a| <= MaxA at a μ' bound is at a = ∓MaxA.  The normalisation maps the plain-μ bound to a bound on its own μ'.
    double MaxS(double muLow) const override
    {
        const double m=itsNorm.AtLeast(muLow), A=itsShift.MaxA();
        return itsCell.S(A==0.0 ? m : m-A*(1.0-m*m));
    }
    double MaxS(double muLow, size_t si, size_t sj) const override {return itsCell.S(itsShift.Nu(itsNorm.AtLeast(muLow), si, sj));}
    double PartialCellFunction(const std::vector<BeckeImage>& im, size_t i, const size_t* subset, size_t n) const override
    {
        double P=1.0;
        for (size_t k=0; k<n; k++)
        {
            const size_t j=subset[k];
            if (j!=i) P*=Pair(im[i].d, im[j].d, norm(im[i].R-im[j].R), im[i].atom, im[j].atom);
        }
        return P;
    }
    void PartialCellFunctions(const std::vector<BeckeImage>& im, const std::vector<size_t>& which, const size_t* subset, size_t n,
                              std::vector<double>& P) const override
    {
        P.resize(which.size());
        Lanes a;
        std::array<size_t,kBatch> ia;
        for (size_t w0=0; w0<which.size(); w0+=kBatch)
        {
            const size_t nw=std::min(kBatch, which.size()-w0);
            for (size_t q=0; q<kBatch; q++) { ia[q]=which[w0+std::min(q,nw-1)]; a.Load(q, im[ia[q]]); }   // a short last batch repeats its last image
            Batch p, s;
            p.fill(1.0);
            for (size_t k=0; k<n; k++)
            {
                const BeckeImage& b=im[subset[k]];
                for (size_t q=0; q<kBatch; q++) s[q]=itsNorm.Mu(a.d[q], b.d, a.Distance(q, b.R));
                for (size_t q=0; q<kBatch; q++) s[q]=itsShift.Nu(s[q], a.atom[q], b.atom);
                itsCell.S(s);
                for (size_t q=0; q<kBatch; q++) if (ia[q]==subset[k]) s[q]=1.0;   // its own factor is left out
                for (size_t q=0; q<kBatch; q++) p[q]*=s[q];
            }
            for (size_t q=0; q<nw; q++) P[w0+q]=p[q];
        }
    }
    void OneFactorBounds(const std::vector<BeckeImage>& im, size_t near, std::vector<double>& bound) const override
    {
        const size_t nIm=im.size(), nFull=nIm-nIm%kBatch, aNear=im[near].atom;
        const double dNear=im[near].d;
        // A point ON the nearest nucleus has d = dNear = 0 for that image: (d-dNear)/(d+dNear) was 0/0, a NaN that dropped the image from the
        // P-set and from the series' stop (doc/Records/FPTrap.md site 2).  A bound of 0 is the same decision without the NaN: the meshes and
        // every anchor built on them are unchanged.  (The continuous limit, ratio 0, would KEEP the image and changes the meshes: an
        // on-nucleus orbit point the fold refuses.  Open: OpenWork "Becke gather on a nucleus".)  max(.., DBL_MIN): the optimizer may divide
        // before the select, so the quotient must stay finite in either arm.
        auto Ratio=[dNear](double d) {return (d-dNear)/std::max(d+dNear, std::numeric_limits<double>::min());};
        bound.resize(nIm);
        for (size_t b0=0; b0<nFull; b0+=kBatch)
        {
            Batch d, s;
            for (size_t q=0; q<kBatch; q++) d[q]=im[b0+q].d;
            for (size_t q=0; q<kBatch; q++) s[q]=itsNorm.AtLeast(Ratio(d[q]));
            for (size_t q=0; q<kBatch; q++) s[q]=itsShift.Nu(s[q], im[b0+q].atom, aNear);
            itsCell.S(s);
            for (size_t q=0; q<kBatch; q++) bound[b0+q]= d[q]+dNear>0.0 ? s[q] : 0.0;
        }
        for (size_t b=nFull; b<nIm; b++) bound[b]= im[b].d+dNear>0.0 ? MaxS(Ratio(im[b].d), im[b].atom, aNear) : 0.0;
    }
    double UnseenImageEffect(const std::vector<BeckeImage>& im, const std::vector<double>& loose, double dLow, double eps) const override
    {
        const size_t nIm=im.size(), nFull=nIm-nIm%kBatch;
        double worst=0.0;
        for (size_t b0=0; b0<nFull; b0+=kBatch)
        {
            Batch d, s;
            for (size_t q=0; q<kBatch; q++) d[q]=im[b0+q].d;
            for (size_t q=0; q<kBatch; q++) s[q]=MinNu((d[q]-dLow)/(d[q]+dLow));
            itsCell.S(s);
            for (size_t q=0; q<kBatch; q++)
            {
                const double dev= loose[b0+q]>=eps ? loose[b0+q]*(1.0-s[q]) : 0.0;
                worst= dev>worst ? dev : worst;
            }
        }
        for (size_t b=nFull; b<nIm; b++) if (loose[b]>=eps) worst=std::max(worst, loose[b]*(1.0-MinS((im[b].d-dLow)/(im[b].d+dLow))));
        return worst;
    }
    double MinS(double muHigh) const override {return itsCell.S(MinNu(muHigh));}
    //! The largest ν over every shift at a plain-μ upper bound: \c MinS's argument.
    double MinNu(double muHigh) const
    {
        const double m=itsNorm.AtMost(muHigh), A=itsShift.MaxA();
        return A==0.0 ? m : m+A*(1.0-m*m);
    }
    std::vector<rvec3_t> PeriodicWeightGradient(const std::vector<BeckeImage>& im, size_t target, const rvec3_t& offset) const override;   // below
    std::string Name() const override
    {
        std::string s=itsCell.Name();
        for (const std::string& t : {itsNorm.Name(), itsShift.Name()}) if (!t.empty()) s+=", "+t;
        return s;
    }
private:
    //! \c Pair of image \a a against the kBatch images from \a b on.
    Batch RowBatch(const BeckeImage& a, const BeckeImage* b) const
    {
        Lanes l;
        for (size_t q=0; q<kBatch; q++) l.Load(q, b[q]);
        Batch s;
        for (size_t q=0; q<kBatch; q++) s[q]=itsNorm.Mu(a.d, l.d[q], l.Distance(q, a.R));
        for (size_t q=0; q<kBatch; q++) s[q]=itsShift.Nu(s[q], a.atom, l.atom[q]);
        itsCell.S(s);
        return s;
    }

    Cell          itsCell;
    Normalisation itsNorm;
    Shift         itsShift;
};

} // namespace qchem::qcMesh

export namespace qchem::qcMesh
{
//------------------------------------------------------------------------------------------------------------------------------------------
// THE PERIODIC PARTITION (moved here from qcStructure's MakePeriodicBeckeMesh, lane B 2026-11-19, so its BUILD and its DERIVATIVE are one
// computation).  For a cell atom ia's template point r, the competitors are every periodic image R_b + L of the cell atoms, gathered in
// expanding Chebyshev cell layers around r's own cell until both tails are provably below eps (the magnitude screen, never a radius:
// MakePeriodicBeckeMesh's header has the bounds).  The P-set (cell-function bound >= eps) enters the denominator sum; the products run over
// every gathered image.  w = P_target / Σ_{P-set} P_i, or 0 when the point is a dropped tail.

//! \brief How many of the gathered images nearest the point the gather's bounds multiply over (its subset S).  Not a calibration and not a
//! screen: ANY count keeps the bounds rigorous (each factor is in [0, 1]); more factors bound tighter and cost one pair each per image per
//! retest.  Four: the nearest neighbours of a point near any atom in the cells measured (NaF, Si, MnO) are within the first four images.
inline constexpr size_t kGatherBoundFactors=4;

//! \brief THE COMPETITOR GATHER the periodic partition rides (one home for the weight and the shares below): every image R_b + L of the
//! cell atoms \a R gathered around \a r in expanding Chebyshev cell layers of \a cell until both tails are provably below \a eps, the
//! P-set marked in \a im.  \a ia: the cell atom whose L = 0 image is the point's own centre (its index lands in \a target), or
//! \c size_t(-1) for a point with no owner (a raster point: \a target stays -1).  \a dropAfterLayerOne(im, near, target) is asked once,
//! after layers 0 and 1: true abandons the gather (a radial-tail point whose own cell function is already below eps).  Returns false then.
//!
//! THE BOUNDS (lane B 2026-12-08, controller ruling "(a)": every partition).  Every factor \f$s(\nu)\f$ is in [0, 1], so for any subset
//! \f$S\f$ of the images \f$P_b=\prod_{j\ne b}s(\nu_{bj})\le\prod_{j\in S\setminus b}s(\nu_{bj})\f$, a RIGOROUS upper bound.  The gather
//! takes \f$S\f$ = the \c kGatherBoundFactors gathered images nearest the point (\a near), whose factors are EXACT (both positions known;
//! \c CellPartition::PartialCellFunction).  Two decisions read it:
//!  - THE P-SET: a member's bound \f$\bar P_b\f$ is the most it can add to the denominator, so the members are admitted, largest bound
//!    first, until the bounds left out sum below eps: the dropped total is then \f$<\epsilon\f$ rigorously.  It replaced one
//!    triangle-inequality factor against the nearest image (\f$s\f$ of \f$(d_b-d_{near})/(d_b+d_{near})\le\mu_{b,near}\f$), which admitted
//!    ~70 members per point where ~4 matter.
//!  - THE TAIL DROP: the point's own centre's \f$\bar P\f$ below eps drops the point.
//! THE SERIES' STOP is not a bound on the infinite-image limit and is not changed: it is what the user's 2026-11-29 ruling makes the
//! partition ("eps defines it", \c MeshParams::beckeEps).  An unseen image at \f$d_u\ge D_{low}\f$ has
//! \f$\mu_{u,near}\ge(D_{low}-d_{near})/(D_{low}+d_{near})\f$ (triangle inequality, monotone in \f$d_u\f$), so its \f$P\f$ is at most
//! \c MaxS of that; and each image the one-factor bound admits is tested for how much one unseen image could still move it,
//! \f$\bar P_b\,(1-\f$ \c MinS of \f$(d_b-D_{low})/(d_b+D_{low}))\f$ with that one-factor \f$\bar P_b\f$.  Feeding the tight bound into
//! this stop stopped the series too early (a supercell's weights 4.8e-6 off its primitive cell's at eps 1e-6, the gate 1e-6).
template <class Cell, class Drop> bool GatherBeckeImages(const Cell& cell, const std::vector<rvec3_t>& R, double dPlane, size_t ia, const rvec3_t& r,
                                                         const CellPartition& part, double eps, std::vector<BeckeImage>& im, long& target,
                                                         BeckePointCost& pc, const Drop& dropAfterLayerOne)
{
    im.clear();
    target=-1;
    const size_t natom=R.size();
    // The point's own cell n0 (layers are centred on it, so the s*dPlane floor holds).
    const rvec3_t f=cell.ToFractional(r);
    const int n0x=int(std::floor(f.x)), n0y=int(std::floor(f.y)), n0z=int(std::floor(f.z));
    std::vector<size_t> near;   // the kGatherBoundFactors gathered images nearest the point (the bounds' subset S)
    std::vector<double> pb;     // each gathered image's bound on its cell function (the P-set's admission)
    std::vector<double> loose;  // its one-factor bound against the nearest image (the series' stop)
    std::vector<double> tight;  // its S product, cached while S is unchanged (< 0: not computed)
    std::vector<size_t> want;   // the images whose S product this layer still needs, and
    std::vector<double> wanted; // those products (one batched call)
    auto Nearest=[&]
    {
        std::vector<size_t> idx(im.size());
        for (size_t k=0;k<idx.size();k++) idx[k]=k;
        const size_t K=std::min(kGatherBoundFactors, idx.size());
        std::partial_sort(idx.begin(), idx.begin()+K, idx.end(), [&](size_t a, size_t b){return im[a].d<im[b].d;});
        if (!std::equal(near.begin(), near.end(), idx.begin(), idx.begin()+K) || near.size()!=K) tight.clear();   // S moved: recompute
        near.assign(idx.begin(), idx.begin()+K);
    };
    // The S products of every image \a asks picks, in one batched call; the ones S has already are kept.
    auto Tighten=[&](const auto& asks)
    {
        tight.resize(im.size(), -1.0);
        want.clear();
        for (size_t ib=0; ib<im.size(); ib++) if (tight[ib]<0.0 && asks(ib)) want.push_back(ib);
        part.PartialCellFunctions(im, want, near.data(), near.size(), wanted);
        for (size_t w=0; w<want.size(); w++) tight[want[w]]=wanted[w];
    };
    auto AddCellLayer=[&](int s)
    {
        for (int i=-s; i<=s; i++)
            for (int j=-s; j<=s; j++)
                for (int l=-s; l<=s; l++)
                {
                    if (std::max(std::abs(i),std::max(std::abs(j),std::abs(l)))!=s) continue;   // surface of the cube only
                    const int nx=n0x+i, ny=n0y+j, nz=n0z+l;
                    rvec3_t L=cell.ToCartesian(rvec3_t(nx,ny,nz));
                    for (size_t b=0; b<natom; b++)
                    {
                        rvec3_t Rb=R[b]+L;
                        double  d=norm(r-Rb);
                        if (b==ia && nx==0 && ny==0 && nz==0) target=long(im.size());
                        im.push_back({Rb,d,false,b});
                    }
                }
    };
    AddCellLayer(0);
    AddCellLayer(1);
    Nearest();
    if (dropAfterLayerOne(im, near, target)) return false;

    for (int s=2; ; s++)
    {
        const double Dlow=(s-1)*dPlane;   // distance floor for anything at cell distance >= s
        pc.bound++; pc.layers=unsigned(s);
        const double dNear=im[near.front()].d;
        const double newPB=part.MaxS((Dlow-dNear)/(Dlow+dNear));   // an unseen image's P: one triangle-inequality factor (the series' rule)
        if (newPB<eps)
        {
            // THE P-SET: admitted by the SUM of what it leaves out.  Each excluded member drops at most its bound pb from the denominator,
            // so the members are admitted, largest bound first, until the bounds of the rest sum below eps: the dropped total is then
            // < eps rigorously (a per-member pb >= eps test drops up to (#excluded) x eps -- measured 4.8e-6 in the weights of a
            // supercell against its primitive cell at eps 1e-6, once the bounds were tight).
            // Both bounds are rigorous, so their minimum is: the one-factor bound (one pair, cheap) for every image, the S product only
            // where the one factor does not already put it far below eps.
            pb.resize(im.size());
            part.OneFactorBounds(im, near.front(), loose);
            Tighten([&](size_t ib){return loose[ib]>=eps;});
            double out=0.0;
            for (size_t ib=0; ib<im.size(); ib++)
            {
                pb[ib]= loose[ib]<eps ? loose[ib] : std::min(loose[ib], tight[ib]);
                pc.retest++;
                im[ib].inPSet=(pb[ib]>=eps);
                if (!im[ib].inPSet) out+=pb[ib];
            }
            if (out>=eps)   // the left-out bounds reach eps: tighten them before admitting any (a loose one would over-admit)
            {
                auto Loose=[&](size_t ib){return !im[ib].inPSet && pb[ib]==loose[ib] && loose[ib]>=1e-6*eps;};
                Tighten(Loose);
                out=0.0;
                for (size_t ib=0; ib<im.size(); ib++)
                {
                    if (im[ib].inPSet) continue;
                    if (Loose(ib)) pb[ib]=std::min(loose[ib], tight[ib]);
                    out+=pb[ib];
                }
            }
            if (out>=eps)
            {
                std::vector<size_t> rest;
                for (size_t ib=0; ib<im.size(); ib++) if (!im[ib].inPSet && pb[ib]>0.0) rest.push_back(ib);
                std::sort(rest.begin(), rest.end(), [&](size_t a, size_t b){return pb[a]>pb[b];});
                for (size_t k=0; k<rest.size() && out>=eps; k++) { im[rest[k]].inPSet=true; out-=pb[rest[k]]; }
            }
            // THE SERIES' STOP (unchanged, and it defines the gathered set: user ruling 2026-11-29, "eps defines it"): every image whose
            // ONE-factor bound against the nearest image admits it is tested, with that bound as the prefactor.  The tight P-set above
            // must not feed it: the series stopped too early with it (a supercell's weights read 4.8e-6 off its primitive cell's at eps
            // 1e-6, the gate 1e-6), because one image's bound is a fair stop only beside the loose prefactor it was calibrated with.
            for (size_t ib=0; ib<im.size(); ib++) if (loose[ib]>=eps) pc.retest++;
            const double facB=part.UnseenImageEffect(im, loose, Dlow, eps);
            if (facB<eps) break;          // both tails below eps: the series is converged
        }
        AddCellLayer(s);
        Nearest();
        if (s>=100) throw std::logic_error("GatherBeckeImages: the image series did not converge in 100 cell layers (eps "+std::to_string(eps)+")");
    }
    return true;
}

//! \brief THE RELATIVE SCREEN of the periodic partition's products (a bound, not a calibration; the share build's since 2026-11-28, the weight
//! build's since 2026-11-29).  The P-set's admission bound is the collinear worst case, so it admits every image out to ~13x the nearest
//! distance (s >= eps at mu <= 0.86 for k = 3): ~70 members per point of which ~4 matter (doc/OpenWork.md §4), each costing a product over
//! every gathered image.  Every factor is <= 1, so a partial product only falls; and the sum is >= P_near (the nearest member's, computed in
//! full).  A member whose partial product falls below delta*P_near therefore contributes < delta*sum, and dropping all of them moves a weight
//! or a share by < |P-set|*delta relative: below 1e-12 for a thousand members at delta = 1e-15, roundoff beside the gather's eps.
inline constexpr double kBeckeRelativeScreen=1e-15;

//! \brief The periodic partition weight of cell atom \a ia's template point \a r (unwrapped: \a r = R[ia] + its template offset), over
//! the images of the cell atoms \a R in \a cell (a type with \c ToFractional / \c ToCartesian), \a dPlane the cell's minimum interplanar
//! spacing.  Fills \a im (every gathered competitor, P-set marked) and \a target (this point's own centre, R[ia] at L = 0, or -1), and
//! returns w (0 for a dropped tail).  \a census: count the inner loop's work into \a pc.
template <class Cell> double PeriodicPartitionWeight(const Cell& cell, const std::vector<rvec3_t>& R, double dPlane, size_t ia, const rvec3_t& r,
                                                     const CellPartition& part, double eps, std::vector<BeckeImage>& im, long& target,
                                                     BeckePointCost& pc, bool census)
{
    // Early drop of far radial-tail points: the own centre's exact factors against the nearest gathered images bound its cell function
    // (every factor is in [0, 1]), whatever the later layers add.
    auto tailDrop=[&](const std::vector<BeckeImage>& g, const std::vector<size_t>& near, long t)
    {
        pc.bound++;
        return t>=0 && part.PartialCellFunction(g, size_t(t), near.data(), near.size())<eps;   // the own centre's P, bounded over S
    };
    if (!GatherBeckeImages(cell, R, dPlane, ia, r, part, eps, im, target, pc, tailDrop)) return 0.0;

    // If the point's own centre was never gathered, its cell function is below the unseen-image bound (< eps) -- the partition assigns it
    // ~0 weight.
    if (target<0 || !im[target].inPSet) return 0.0;

    // THE RELATIVE SCREEN (kBeckeRelativeScreen; the share build's, 2026-11-28, here since 2026-11-29): the nearest member and the point's
    // own centre in full, every other member stopped once its partial product falls below delta*P_near.  The point's own P stays exact, so
    // the mesh keeps exactly the points it kept; the gather and the P-set marks are untouched, so the gradient re-forms the same sets.
    size_t iNear=im.size();
    for (size_t i=0; i<im.size(); i++)
        if (im[i].inPSet && (iNear==im.size() || im[i].d<im[iNear].d)) iNear=i;
    assert(iNear<im.size());
    const double Pnear=part.CellFunction(im, iNear, pc, census);
    const double Pfloor=kBeckeRelativeScreen*Pnear;
    double sum=0, Pt=0;
    for (size_t i=0; i<im.size(); i++)
    {
        if (!im[i].inPSet) continue;
        pc.pset++;
        const bool own=long(i)==target;
        const double P= i==iNear ? Pnear : part.CellFunction(im, i, pc, census, own ? 0.0 : Pfloor);
        if (own) Pt=P;
        else if (P<=Pfloor) continue;
        sum+=P;
    }
    assert(sum>0);
    return Pt/sum;
}

//! \brief THE SITE SHARES of a point \a r anywhere in the crystal: \f$s_a(r)=\sum_L w_{a+L}(r)\f$, the periodic partition summed over each
//! cell atom's images, into \a share (one entry per cell atom, \f$\sum_a s_a=1\f$ to roundoff).  The same gather and cell functions as
//! \c PeriodicPartitionWeight, with no owner (every P-set image enters its atom's share).  So \f$\int_{cell}s_a f=\int w_{a,0}f\f$ over all
//! space for a periodic \a f: the integral an atom-centred Becke mesh's site block takes, read off any point set that covers the cell.
//! CLIENT: \c SitePartition (a uniform raster's site integrals: the integrated site moments and charges).
template <class Cell> void PeriodicPartitionShares(const Cell& cell, const std::vector<rvec3_t>& R, double dPlane, const rvec3_t& r,
                                                   const CellPartition& part, double eps, std::vector<BeckeImage>& im, std::vector<double>& share)
{
    long target=-1;
    BeckePointCost pc;
    (void)GatherBeckeImages(cell, R, dPlane, size_t(-1), r, part, eps, im, target, pc, [](const std::vector<BeckeImage>&, const std::vector<size_t>&, long){return false;});
    share.assign(R.size(), 0.0);
    // A POINT ON A NUCLEUS (a raster voxel at an atom: MnO's corner Mn on a 40^3 raster).  There mu_ij = -1 for the image under the point
    // and +1 for every other, so its cell function is 1 and theirs 0: the share is 1 for that atom, exactly.  It is stated, not computed,
    // because the products there are degenerate (the pair under the point has d = 0; a mesh build never meets it: no radial node sits at
    // r = 0).  Coincident images (a degenerate structure) split it evenly, as mu = 0 between them does in the products.
    {
        size_t onNucleus=0;
        for (const BeckeImage& b : im) if (b.d==0.0) onNucleus++;
        if (onNucleus>0)
        {
            for (const BeckeImage& b : im) if (b.d==0.0) share[b.atom]+=1.0/double(onNucleus);
            return;
        }
    }
    // THE RELATIVE SCREEN (kBeckeRelativeScreen, its bound at the declaration): the nearest member in full, every other one stopped once its
    // partial product falls below delta*P_near (the weight build applies the same screen).
    size_t iNear=im.size();
    for (size_t i=0; i<im.size(); i++)
        if (im[i].inPSet && (iNear==im.size() || im[i].d<im[iNear].d)) iNear=i;
    assert(iNear<im.size());
    const double Pnear=part.CellFunction(im, iNear, pc, false);
    const double Pfloor=kBeckeRelativeScreen*Pnear;
    double sum=0.0;
    for (size_t i=0; i<im.size(); i++)
    {
        if (!im[i].inPSet) continue;
        const double P= i==iNear ? Pnear : part.CellFunction(im, i, pc, false, Pfloor);
        if (P<=Pfloor) continue;
        share[im[i].atom]+=P;
        sum+=P;
    }
    assert(sum>0);
    for (double& s : share) s/=sum;
}

//------------------------------------------------------------------------------------------------------------------------------------------
// TODAY'S ENTRY POINTS, the Becke partition of order k (Partition<BeckeCell, PlainNormalisation, NoShift>): its callers keep their
// signatures until the mesh recipe states a partition (the next step).
//
//! \brief The Becke partition weight w_owner(r) at atoms \a R, order \a k.
double BeckePartitionWeight(const std::vector<rvec3_t>& R, size_t owner, const rvec3_t& r, int k);
//! \brief ∂w_owner(r)/∂R_D (\c CellPartition::WeightGradient) of the Becke partition of order \a k.
std::vector<rvec3_t> BeckePartitionGradient(const std::vector<rvec3_t>& R, size_t owner, const rvec3_t& r, int k);
//! \brief Every atom's Becke weight at \a r at once, order \a k.
std::vector<double> BeckePartitionShares(const std::vector<rvec3_t>& R, const rvec3_t& r, int k);
//! \brief The cell function of gathered image \a i (\c CellPartition::CellFunction) of the Becke partition of order \a k.
double BeckeCellFunction(const std::vector<BeckeImage>& im, size_t i, int k, BeckePointCost& pc, bool census, double floor=0.0);
//! \brief \c PeriodicPartitionWeight of the Becke partition of order \a k.
template <class Cell> double PeriodicBeckeWeight(const Cell& cell, const std::vector<rvec3_t>& R, double dPlane, size_t ia, const rvec3_t& r,
                                                 int k, double eps, std::vector<BeckeImage>& im, long& target, BeckePointCost& pc, bool census)
{return PeriodicPartitionWeight(cell, R, dPlane, ia, r, *MakeBeckePartition(k), eps, im, target, pc, census);}
//! \brief \c PeriodicPartitionShares of the Becke partition of order \a k.
template <class Cell> void PeriodicBeckeShares(const Cell& cell, const std::vector<rvec3_t>& R, double dPlane, const rvec3_t& r, int k, double eps,
                                               std::vector<BeckeImage>& im, std::vector<double>& share)
{PeriodicPartitionShares(cell, R, dPlane, r, *MakeBeckePartition(k), eps, im, share);}
//! \brief \c CellPartition::PeriodicWeightGradient of the Becke partition of order \a k.
std::vector<rvec3_t> PeriodicBeckeWeightGradient(const std::vector<BeckeImage>& im, size_t target, const rvec3_t& offset, int k);

} // namespace qchem::qcMesh

namespace qchem::qcMesh
{

// THE LEAVES' DERIVATIVES.  Enzyme's entry takes the weight as a function of the positions alone (flattened, active); the partition, the
// owner and its offset are constant context.  It differentiates the Partition's arithmetic (Pair, its axes' inline members, norm) in this
// unit's IR (doc/Records/EnzymeSpike.md).  Structs and kernels have module linkage, not internal: Enzyme's entry is a template declared
// and never defined, and an internal-linkage argument type makes that ill-formed.
template <class P> struct WeightCtx { const P* part; size_t n, owner; rvec3_t offset; };
template <class P> double WeightOfPositions(const double* Rflat, const WeightCtx<P>* c)
{
    std::vector<rvec3_t> R(c->n);
    for (size_t i=0;i<c->n;i++) R[i]=rvec3_t(Rflat[3*i], Rflat[3*i+1], Rflat[3*i+2]);
    return c->part->WeightOf(R, c->owner, R[c->owner]+c->offset);
}

template <class Cell, class Normalisation, class Shift>
std::vector<rvec3_t> Partition<Cell,Normalisation,Shift>::WeightGradient(const std::vector<rvec3_t>& R, size_t owner, const rvec3_t& r) const
{
    using Self=Partition<Cell,Normalisation,Shift>;
    const size_t n=R.size();
    std::vector<rvec3_t> out(n, rvec3_t(0,0,0));
    // One atom (w = 1), or the point AT its owner's nucleus: there μ_Aj = -1, where every cell function is flat (s' = 0), so the gradient
    // is exactly zero -- and |r - R_A| = 0 would put d√x/dx = ∞ into the reverse pass (0·∞ = NaN).
    const rvec3_t offset=r-R[owner];
    if (n==1 || norm(offset)==0.0) return out;
    std::vector<double> x(3*n), g(3*n, 0.0);
    for (size_t i=0;i<n;i++) { x[3*i]=R[i].x; x[3*i+1]=R[i].y; x[3*i+2]=R[i].z; }
    const WeightCtx<Self> c{this, n, owner, offset};
    AutoDiff::Gradient<WeightOfPositions<Self>>(AutoDiff::Active{x.data(),g.data()}, c);
    for (size_t i=0;i<n;i++) out[i]=rvec3_t(g[3*i], g[3*i+1], g[3*i+2]);
    return out;
}

// THE SCREENED LEAF: the P-set's weight as a function of the image positions alone (flattened, active); the P-set mask, the sites, the target
// and the point's offset are constant context.
template <class P> struct ScreenedCtx { const P* part; size_t n, target; const char* inP; const size_t* site; rvec3_t offset; };
template <class P> double ScreenedWeightOfPositions(const double* Xflat, const ScreenedCtx<P>* c)
{
    const size_t n=c->n;
    std::vector<rvec3_t> X(n);
    for (size_t i=0;i<n;i++) X[i]=rvec3_t(Xflat[3*i], Xflat[3*i+1], Xflat[3*i+2]);
    // The sites by pointer, never copied into a vector: a copy is a memcpy whose type Enzyme cannot deduce under libc++'s hardening
    // (the RelChecked tree, 2026-12-08).
    return c->part->ScreenedWeightOf(X, c->site, c->inP, c->target, X[c->target]+c->offset);
}

template <class Cell, class Normalisation, class Shift>
std::vector<rvec3_t> Partition<Cell,Normalisation,Shift>::PeriodicWeightGradient(const std::vector<BeckeImage>& im, size_t target, const rvec3_t& offset) const
{
    using Self=Partition<Cell,Normalisation,Shift>;
    const size_t n=im.size();
    std::vector<rvec3_t> out(n, rvec3_t(0,0,0));
    // At the owner's nucleus (offset 0) every cell function is flat in μ = -1 and |r - R| = 0 would put ∞ into the reverse pass: exactly zero.
    if (n<=1 || norm(offset)==0.0) return out;
    if (target>=n) throw std::invalid_argument("PeriodicWeightGradient: the target is not among the images");
    // THE ACTIVE SET (cost, not a screen of the value: measured 2026-11-19, the AD over every gathered image was half a GPW Becke force).
    // An image j outside the P-set enters only through the factors s(ν_ij), i in the P-set; where every one of them sits on the cell
    // function's plateau (s = 1 to the last bit) its derivative is zero to that precision, so it is left out of the AD and its factors held
    // at their value, 1.  The P-set and every image that bends some factor stay active.
    const rvec3_t r=im[target].R+offset;
    std::vector<size_t> act;
    act.reserve(n);
    for (size_t j=0;j<n;j++)
    {
        bool keep=im[j].inPSet;
        if (!keep)
        {
            const double dj=norm(r-im[j].R);
            for (size_t i=0;i<n && !keep;i++)
            {
                if (!im[i].inPSet) continue;
                if (Pair(norm(r-im[i].R), dj, norm(im[i].R-im[j].R), im[i].atom, im[j].atom)!=1.0) keep=true;
            }
        }
        if (keep) act.push_back(j);
    }
    size_t t=act.size();
    for (size_t a=0;a<act.size();a++) if (act[a]==target) t=a;
    if (t==act.size()) throw std::logic_error("PeriodicWeightGradient: the target is not in the P-set");
    const size_t m=act.size();
    std::vector<double> x(3*m), g(3*m, 0.0);
    std::vector<char> inP(m);
    std::vector<size_t> site(m);
    for (size_t a=0;a<m;a++)
    {
        const BeckeImage& b=im[act[a]];
        x[3*a]=b.R.x; x[3*a+1]=b.R.y; x[3*a+2]=b.R.z; inP[a]=b.inPSet ? 1 : 0; site[a]=b.atom;
    }
    const ScreenedCtx<Self> c{this, m, t, inP.data(), site.data(), offset};
    AutoDiff::Gradient<ScreenedWeightOfPositions<Self>>(AutoDiff::Active{x.data(),g.data()}, c);
    for (size_t a=0;a<m;a++) out[act[a]]=rvec3_t(g[3*a], g[3*a+1], g[3*a+2]);
    return out;
}

// THE INSTANTIATIONS, here in the Enzyme TU (the file header): every combination of the three axes.  The two size adjustments share one
// implementation class (they differ only in how their a_ij are built), so 2 x 2 x 2 instantiations serve the 12 combinations.
template class Partition<BeckeCell, PlainNormalisation, NoShift>;
template class Partition<BeckeCell, PlainNormalisation, SizeAdjustedShift>;
template class Partition<BeckeCell, LaquaNormalisation, NoShift>;
template class Partition<BeckeCell, LaquaNormalisation, SizeAdjustedShift>;
template class Partition<SSFCell,   PlainNormalisation, NoShift>;
template class Partition<SSFCell,   PlainNormalisation, SizeAdjustedShift>;
template class Partition<SSFCell,   LaquaNormalisation, NoShift>;
template class Partition<SSFCell,   LaquaNormalisation, SizeAdjustedShift>;
using BeckeOrderK = Partition<BeckeCell, PlainNormalisation, NoShift>;

namespace
{
template <class C, class N> std::shared_ptr<const CellPartition> WithShift(C c, N n, PartitionShift shift, const std::vector<int>& Z)
{
    switch (shift)
    {
    case PartitionShift::None:             return std::make_shared<const Partition<C,N,NoShift>>(std::move(c), std::move(n), NoShift());
    case PartitionShift::BraggSlater:      return std::make_shared<const Partition<C,N,SizeAdjustedShift>>(std::move(c), std::move(n), BraggSizeAdjusted(Z));
    case PartitionShift::TreutlerAhlrichs: return std::make_shared<const Partition<C,N,SizeAdjustedShift>>(std::move(c), std::move(n), TreutlerAhlrichsSizeAdjusted(Z));
    }
    throw std::logic_error("MakeCellPartition: an unknown PartitionShift");
}
template <class C> std::shared_ptr<const CellPartition> WithNormalisation(C c, const PartitionRecipe& p, const std::vector<int>& Z)
{
    switch (p.normalisation)
    {
    case PartitionNormalisation::Plain: return WithShift(std::move(c), PlainNormalisation(), p.shift, Z);
    case PartitionNormalisation::Laqua: return WithShift(std::move(c), LaquaNormalisation(p.laquaRCut), p.shift, Z);
    }
    throw std::logic_error("MakeCellPartition: an unknown PartitionNormalisation");
}
} // namespace

std::shared_ptr<const CellPartition> MakeCellPartition(const PartitionRecipe& recipe, int beckeOrder, const std::vector<int>& Z)
{
    switch (recipe.cell)
    {
    case PartitionCell::Becke:
        if (beckeOrder<0) throw std::invalid_argument("MakeCellPartition: a negative Becke order");
        return WithNormalisation(BeckeCell(beckeOrder), recipe, Z);
    case PartitionCell::SSF: return WithNormalisation(SSFCell(), recipe, Z);
    }
    throw std::logic_error("MakeCellPartition: an unknown PartitionCell");
}

std::shared_ptr<const CellPartition> MakeBeckePartition(int k)
{return std::make_shared<const BeckeOrderK>(BeckeCell(k), PlainNormalisation(), NoShift());}

// Today's entry points: the Becke partition of order k, built on the stack (no allocation per call), its arithmetic the Partition's.
double BeckePartitionWeight(const std::vector<rvec3_t>& R, size_t owner, const rvec3_t& r, int k)
{return BeckeOrderK(BeckeCell(k), PlainNormalisation(), NoShift()).WeightOf(R, owner, r);}
std::vector<double> BeckePartitionShares(const std::vector<rvec3_t>& R, const rvec3_t& r, int k)
{return BeckeOrderK(BeckeCell(k), PlainNormalisation(), NoShift()).Shares(R, r);}
double BeckeCellFunction(const std::vector<BeckeImage>& im, size_t i, int k, BeckePointCost& pc, bool census, double floor)
{return BeckeOrderK(BeckeCell(k), PlainNormalisation(), NoShift()).CellFunction(im, i, pc, census, floor);}
std::vector<rvec3_t> BeckePartitionGradient(const std::vector<rvec3_t>& R, size_t owner, const rvec3_t& r, int k)
{return BeckeOrderK(BeckeCell(k), PlainNormalisation(), NoShift()).WeightGradient(R, owner, r);}
std::vector<rvec3_t> PeriodicBeckeWeightGradient(const std::vector<BeckeImage>& im, size_t target, const rvec3_t& offset, int k)
{return BeckeOrderK(BeckeCell(k), PlainNormalisation(), NoShift()).PeriodicWeightGradient(im, target, offset);}

} // namespace qchem::qcMesh
