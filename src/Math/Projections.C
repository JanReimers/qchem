// File: Projections.C  A density's projections <c|rho> onto ONE basis's functions: a one-of-N record.
//! \file Math/Projections.C
//! \brief A density's projections <c|rho> onto ONE basis's functions: a one-of-N record.
//! \ingroup qcMath
//
// ONE operation, "this density's projections onto that basis", has two realizations chosen by the PRODUCER (a
// MatrixForward): an rvec_t (<f_a|rho> on a Gaussian basis; rho(r_g) on a delta basis or a mesh; occupation blocks for
// a Hubbard projector) or a ΔG_Map (rho-tilde(G) on a plane-wave basis) -- or, as a STAGE two projectors finish from, a ladder's
// level collocation (LevelFields, lane G option A step 2).  The house shape for that (CLAUDE.md "One
// result, several realizations", user 2026-11-07) is a record holding every realization with exactly one populated --
// not a class hierarchy, not a std::variant with a visit in every client.
//
// ★ PROJECTIONS, NOT COEFFICIENTS (user rulings 2026-11-08, doc/Records/VOneOfN_D2Design.md (a), (b)).  The record is
// the forward's OUTPUT only.  A fitter's coefficients are its own private type, and the metric solve (S^-1, G^-1,
// Dunlap, identity) is inside the fitter; the record never carries them.
//
// ★ TWO LEVELS OF CLIENT (user ruling 2026-11-08, doc/Records/VOneOfNDesign.md §3a).
//   - Everything that only hands projections on (a density summing its blocks, a mixer) uses the DISPATCHING
//     operations only: +=, -=, *=, MaxAbs.  It never asks which realization it holds.
//   - The fitter that consumes its own projections (it built the projector, so it knows the realization) reads them
//     with the typed accessors Vector() / GMap().  A wrong one THROWS.
//   So `grep '\.Vector()\|\.GMap()'` lists exactly the realization-aware code.
//
// It lives in qcMath, below qchem.Mesh.Integrator, because MatrixForward returns it and PairProjection (qcBasisSet)
// imports that.  ΔG_Map and its field algebra live here with it (qchem.BasisSet.PairProjection re-exports this module).
module;
export module qchem.Projections;
import std.compat;   // std as a module; std.compat because the code uses ::size_t, ::abs
export import qchem.Types;   // ivec3_t, dcmplx
import qchem.Blaze;          // rvec_t + its arithmetic
import qchem.NanMax;         // the NaN-propagating max of the MaxAbs norms

export namespace qchem {

//! Lexicographic comparator so a reciprocal-index triple \f$\Delta m\f$ can key a map.
struct IVec3Less
{
    bool operator()(const ivec3_t& a, const ivec3_t& b) const
    { if (a.x!=b.x) return a.x<b.x; if (a.y!=b.y) return a.y<b.y; return a.z<b.z; }
};

//! G-space components (density \f$\tilde\rho\f$ or potential \f$\tilde V\f$) keyed by the reciprocal-index
//! difference \f$\Delta m\f$ (\f$\Delta G = B\,\Delta m\f$).
using ΔG_Map = std::map<ivec3_t, dcmplx, IVec3Less>;

//---------------------------------------------------------------------------------------------------------
//  THE FIELD ALGEBRA of a ΔG_Map -- a sparse G-space field with the usual linear-space operations.  Found by
//  ADL through IVec3Less (namespace qchem), so a caller need only import this module.  A key absent from one
//  operand reads as 0, so `a - b` spans the UNION of the two index sets (what a residual ‖out−in‖ needs).
//  (V1.18: these were seven Map* helpers private to the density mixers; a mixer's arithmetic should READ as
//  arithmetic, and the type's algebra belongs with the type.)
//---------------------------------------------------------------------------------------------------------
inline ΔG_Map& operator+=(ΔG_Map& a, const ΔG_Map& b) { for (const auto& [k,v] : b) a[k]+=v; return a; }
inline ΔG_Map& operator-=(ΔG_Map& a, const ΔG_Map& b) { for (const auto& [k,v] : b) a[k]-=v; return a; }
inline ΔG_Map& operator*=(ΔG_Map& a, double s)         { for (auto& [k,v] : a) v=s*v; return a; }
inline ΔG_Map  operator+ (ΔG_Map a, const ΔG_Map& b)   { return a+=b; }
inline ΔG_Map  operator- (ΔG_Map a, const ΔG_Map& b)   { return a-=b; }
inline ΔG_Map  operator* (double s, ΔG_Map a)          { return a*=s; }
inline ΔG_Map  operator* (ΔG_Map a, double s)          { return a*=s; }
//! \f$\max_G|f(G)|\f$ -- the ∞-norm (a mixer's convergence gate).
//! A NaN element gives NaN (std::max would drop it and a NaN residual would read as small: D-NAN-SWALLOW-PROD).
inline double  MaxAbs(const ΔG_Map& m) { double x=0.0; for (const auto& [k,v] : m) x=NanMax(x,std::abs(v)); return x; }
//! \f$\sum_i c_i f_i\f$ over any range of fields (a DIIS/Pulay extrapolation).
template <class Range> inline ΔG_Map LinearCombination(const Range& fields, const rvec_t& c)
{
    ΔG_Map r; size_t i=0;
    for (const auto& f : fields) { for (const auto& [k,v] : f) r[k]+=c[i]*v; ++i; }
    return r;
}

struct LevelFields;

//! \brief How a LADDER turns its per-level collocation into the two densities the fits read (lane G option A step 2, controller ruling
//! 2026-12-06, building on the user's ProjectionKey ruling of 2026-12-05).  A multi-grid (GPW) basis collocates a density matrix once,
//! level by level (\c LevelFields); the G-space fit wants \f$\tilde\rho(G)\f$ (\c Ball: each level FFT'd and combined over its own
//! \f$\{G\}\f$) and the XC sampler wants \f$\rho_{DM}\f$ at the finest raster's points (\c Raster: the coarse levels brought up spectrally,
//! the finest kept raw, the completion rung per its feed).  Both are LINEAR in the levels, so a sum of blocks' levels finishes to the sum
//! of their answers.  The producing basis implements it (it owns the ladder); the record carries it so a projector can finish a staged
//! projection without knowing which basis made it.  Data-free face.
class LevelFinish
{
public:
    virtual ~LevelFinish() = default;
    virtual ΔG_Map Ball  (const LevelFields&) const=0;   //!< \f$\tilde\rho(G)\f$ on the ladder's fit grid
    virtual rvec_t Raster(const LevelFields&) const=0;   //!< \f$\rho_{DM}(r)\f$ at the finest level's raster points
};

//! \brief A density's COLLOCATION on a ladder of rasters: the shared intermediate of \f$\tilde\rho\f$ and the raw raster (see
//! \c LevelFinish).  \a rho[l] is the density on level l's raster; \a rung (empty unless the ladder's XC feed collocates the completion
//! rung's pairs a second time, onto the finest raster: GPW's route B) is that extra collocation, kept here so it too is done once.
struct LevelFields
{
    std::vector<rvec_t> rho;
    std::vector<rvec_t> rung;
    std::shared_ptr<const LevelFinish> finish;   //!< the ladder that collocated them (shared: the basis's closures own it)

    ΔG_Map Ball()   const {Require(); return finish->Ball(*this);}
    rvec_t Raster() const {Require(); return finish->Raster(*this);}
    //! Level-by-level sum (a sum over k-blocks of one ladder); THROWS when the two do not have the same levels.
    LevelFields& Add(const LevelFields& b, double sign)
    {
        if (!finish) finish=b.finish;
        AddLevels(rho, b.rho, sign, "levels");
        AddLevels(rung, b.rung, sign, "rung levels");
        return *this;
    }
    LevelFields& Scale(double s) { for (rvec_t& r:rho) r*=s; for (rvec_t& r:rung) r*=s; return *this; }
    double MaxAbs() const
    {
        double x=0.0;
        for (const rvec_t& r:rho)  for (double v:r) x=NanMax(x,std::abs(v));   // a NaN gives NaN
        for (const rvec_t& r:rung) for (double v:r) x=NanMax(x,std::abs(v));
        return x;
    }
private:
    void Require() const { if (!finish) throw std::logic_error("LevelFields: no ladder to finish the collocation on (an empty record)"); }
    static void AddLevels(std::vector<rvec_t>& a, const std::vector<rvec_t>& b, double sign, const char* what)
    {
        if (b.empty()) return;
        if (a.empty()) { a.assign(b.size(), rvec_t()); for (size_t l=0;l<b.size();l++) a[l]=rvec_t(b[l].size(), 0.0); }
        if (a.size()!=b.size()) throw std::logic_error(std::string("LevelFields: cannot add ")+what+" of different ladders");
        for (size_t l=0;l<a.size();l++)
        {
            if (a[l].size()!=b[l].size()) throw std::logic_error(std::string("LevelFields: ")+what+" of different rasters");
            if (sign>0) a[l]+=b[l]; else a[l]-=b[l];
        }
    }
};

//! \brief A density's projections onto ONE basis's functions.  Exactly one realization is populated,
//! chosen by the PRODUCER (a \c MatrixForward, a fitter); see the file header for who may read which.
//!
//! A default-constructed record is EMPTY: the additive identity, holding no realization yet.  `+=` adopts
//! the other operand's realization, so a sum over blocks starts from `{}` without the summing code knowing
//! which realization its blocks produce.
//!
//! NON-template (user ruling 2026-11-07): an empty member is cheap, and one type serves every run scalar.
class Projections
{
public:
    Projections() = default;                                        //!< empty: the additive identity
    explicit Projections(rvec_t a) : itsKind(Kind::Vector), itsA(std::move(a)) {} //!< a Gaussian fit's c_a, a δ fit's values at its points, a mesh's values
    explicit Projections(ΔG_Map g) : itsKind(Kind::GMap),   itsG(std::move(g)) {} //!< a plane-wave basis's projections ρ̃(G)
    explicit Projections(LevelFields l) : itsKind(Kind::Levels), itsL(std::move(l)) {} //!< a ladder's collocation (a STAGE, see \c LevelFields)

    //! \name The PAIRED implementations' typed reads -- each THROWS on a mismatch (see the file header).
    //! The rvalue overloads move the member out, so `const rvec_t& v=f.Forward(D).Vector();` binds to a
    //! value instead of dangling into a dead temporary.
    //@{
    const rvec_t& Vector() const & { RequireKind(Kind::Vector, "Vector()"); return itsA; }
    rvec_t        Vector()      && { RequireKind(Kind::Vector, "Vector()"); return std::move(itsA); }
    const ΔG_Map& GMap()   const & { RequireKind(Kind::GMap,   "GMap()");   return itsG; }
    ΔG_Map        GMap()        && { RequireKind(Kind::GMap,   "GMap()");   return std::move(itsG); }
    const LevelFields& Levels() const & { RequireKind(Kind::Levels, "Levels()"); return itsL; }
    //@}

    //! \name Dispatching operations: every client may use these.  A realization mismatch THROWS.
    //@{
    Projections& operator+=(const Projections& b) { return Accumulate(b, +1.0, "+="); }
    Projections& operator-=(const Projections& b) { return Accumulate(b, -1.0, "-="); }
    Projections& operator*=(double s)
    {
        if (itsKind==Kind::Vector) itsA*=s;
        else if (itsKind==Kind::GMap) itsG*=s;
        else if (itsKind==Kind::Levels) itsL.Scale(s);
        return *this;
    }
    //! True for the additive identity (no realization yet: e.g. the sum over a density's blocks when every block is zero).
    bool IsEmpty() const {return itsKind==Kind::None;}
    //! The bytes this record HOLDS: its populated realization's payload (an rvec_t's values; a ΔG_Map's nodes, each its (G, value)
    //! pair plus the tree node's header; a ladder collocation's level and rung rasters).  NOT counted: the \c LevelFinish a ladder
    //! record points at (the basis's closures own it, shared).  For RAM accounting (CleanCode D-CACHE-BYTES-MATRIXFREE).
    double HeldBytes() const;
    //! The ∞-norm, \f$\max_a|c_a|\f$ (0 for an empty record).
    double MaxAbs() const
    {
        if (itsKind==Kind::GMap) return qchem::MaxAbs(itsG);
        if (itsKind==Kind::Levels) return itsL.MaxAbs();
        double x=0.0;
        for (double v : itsA) x=NanMax(x,std::abs(v));   // a NaN gives NaN
        return x;
    }
    //@}

private:
    //! Which member is populated.  A private tag rather than "which member is non-empty", because an
    //! EMPTY vector (a block with no fit functions) is still the vector realization.
    enum class Kind { None, Vector, GMap, Levels };

    void RequireKind(Kind k, const char* what) const
    {
        if (itsKind==k) return;
        throw std::logic_error(std::string("Projections::")+what+": this record holds "+Name(itsKind)+
            ", not "+Name(k)+".  Only the paired implementation, which knows its realization, reads a member; "
            "everything else uses the dispatching operations.");
    }
    static const char* Name(Kind k)
    {
        return k==Kind::Vector ? "a coefficient vector (rvec_t)" : k==Kind::GMap ? "a G-space map (ΔG_Map)"
             : k==Kind::Levels ? "a ladder's level collocation (LevelFields)" : "nothing (empty)";
    }
    Projections& Accumulate(const Projections& b, double sign, const char* what)
    {
        if (b.itsKind==Kind::None) return *this;
        if (itsKind==Kind::None) { *this=b; if (sign<0) *this*=-1.0; return *this; }
        if (itsKind!=b.itsKind)
            throw std::logic_error(std::string("Projections::operator")+what+": cannot combine "+Name(itsKind)+
                                   " with "+Name(b.itsKind));
        if (itsKind==Kind::Vector)
        {
            if (itsA.size()!=b.itsA.size())
                throw std::logic_error(std::string("Projections::operator")+what+": coefficient vectors of different lengths");
            if (sign>0) itsA+=b.itsA; else itsA-=b.itsA;
        }
        else if (itsKind==Kind::Levels) itsL.Add(b.itsL, sign);
        else
        {
            if (sign>0) itsG+=b.itsG; else itsG-=b.itsG;
        }
        return *this;
    }

    Kind   itsKind=Kind::None;
    rvec_t itsA;   //!< populated iff itsKind==Vector
    ΔG_Map itsG;   //!< populated iff itsKind==GMap
    LevelFields itsL;   //!< populated iff itsKind==Levels
};

} // namespace qchem
