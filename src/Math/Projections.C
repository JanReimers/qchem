// File: Projections.C  A density's projections onto ONE basis's functions: a one-of-N record.
//
// The house shape "one result, several realizations" (CLAUDE.md; user 2026-11-07, 2026-11-08; doc/Records/VOneOfNDesign.md, VOneOfN_D2Design.md):
//   - a record holding every realization with exactly one populated -- not a class hierarchy, not a std::variant with a visit in every client;
//   - PROJECTIONS, NOT COEFFICIENTS: the forward's OUTPUT only; a fitter's coefficients are its own private type, and the metric solve is inside it;
//   - TWO LEVELS OF CLIENT: whoever only hands projections on uses the dispatching operations; the fitter that built the projector reads
//     its own realization with a typed accessor, and a wrong one THROWS.  `grep '\.Vector()\|\.GMap()'` lists the realization-aware code.
// It lives in qcMath, below qchem.Mesh.Integrator, because MatrixForward returns it and PairProjection (qcBasisSet) implements that; whether that is
// the right home is an open row of doc/OOD-SOLID-Cleanup.md (V-PROJECTIONS-HOME).  NON-template (user ruling 2026-11-07): an empty member is cheap.

//! \brief qchem.Projections: the integrals of a density with the functions of a basis, in whichever form that basis uses.
//! \ingroup qcMath
//!
//! To expand a density \f$\rho(\mathbf{r})\f$ in functions \f$f_a(\mathbf{r})\f$ one first needs the numbers
//! \f[ \langle f_a|\rho\rangle=\int\overline{f_a(\mathbf{r})}\,\rho(\mathbf{r})\,d^3r. \f]
//! What they look like depends on the functions:
//!
//! | the functions \f$f_a\f$ | the projections | stored as |
//! |---|---|---|
//! | Gaussians | one number for each function | \c rvec_t |
//! | points of a mesh | the values \f$\rho(\mathbf{r}_g)\f$ | \c rvec_t |
//! | plane waves \f$e^{i\mathbf{G}\cdot\mathbf{r}}\f$ | the Fourier coefficients \f$\tilde\rho(\mathbf{G})\f$ | \c ΔG_Map |
//! | the grids of a Gaussian-plane-wave basis, before the final step | the density on each grid | \c LevelFields |
//!
//! A \c Projections object holds exactly one of these.  Code that only adds, scales or passes on projections uses \c +=, \c -=, \c *= and \c MaxAbs, which work for each form.  Only
//! the fit that asked for the projections reads the numbers, and it knows which form it asked for: \c Vector(), \c GMap() or \c Levels(), each of which throws
//! \c std::logic_error if the object holds another form.
//!
//! \par This is not mathematics
//! It is here because of who uses it: the interface that returns it is in a low-level library.  A better place is still to be found.
//!
//! \anchor Projections_usage
//! \par Usage
//! \include Math/examples/Projections.C
export module qchem.Projections;
import std.compat;
export import qchem.Types;   // ivec3_t, dcmplx
import qchem.Blaze;          // rvec_t + its arithmetic
import qchem.NanMax;         // the NaN-propagating max of the MaxAbs norms

export namespace qchem {

//! An order for integer triples, so that one can be the key of a \c std::map: by x, then y, then z.
struct IVec3Less
{
    bool operator()(const ivec3_t& a, const ivec3_t& b) const
    { if (a.x!=b.x) return a.x<b.x; if (a.y!=b.y) return a.y<b.y; return a.z<b.z; }
};

//! \brief A function given by its Fourier coefficients: \f$f(\mathbf{G}_{\mathbf{m}})\f$ for each integer triple \f$\mathbf{m}\f$, with \f$\mathbf{G}_{\mathbf{m}}=\mathbf{B}\,\mathbf{m}\f$.
//!
//! It has the arithmetic of a vector: \c +, \c -, \c +=, \c -=, and \c * with a number.  A triple that is not in the map counts as zero, so \c a-b holds every triple of either.
using ΔG_Map = std::map<ivec3_t, dcmplx, IVec3Less>;

// The field algebra, found by ADL through IVec3Less (namespace qchem), so a caller need only import this module.  (V1.18: these were seven Map*
// helpers private to the density mixers; a mixer's arithmetic should READ as arithmetic, and the type's algebra belongs with the type.)
inline ΔG_Map& operator+=(ΔG_Map& a, const ΔG_Map& b) { for (const auto& [k,v] : b) a[k]+=v; return a; }
inline ΔG_Map& operator-=(ΔG_Map& a, const ΔG_Map& b) { for (const auto& [k,v] : b) a[k]-=v; return a; }
inline ΔG_Map& operator*=(ΔG_Map& a, double s)         { for (auto& [k,v] : a) v=s*v; return a; }
inline ΔG_Map  operator+ (ΔG_Map a, const ΔG_Map& b)   { return a+=b; }
inline ΔG_Map  operator- (ΔG_Map a, const ΔG_Map& b)   { return a-=b; }
inline ΔG_Map  operator* (double s, ΔG_Map a)          { return a*=s; }
inline ΔG_Map  operator* (ΔG_Map a, double s)          { return a*=s; }
//! \f$\max_{\mathbf{G}}|f(\mathbf{G})|\f$.  If any element is NaN, so is the result.
inline double  MaxAbs(const ΔG_Map& m) { double x=0.0; for (const auto& [k,v] : m) x=NanMax(x,std::abs(v)); return x; }
//! \f$\sum_ic_i\,f_i\f$ over a range of fields.
template <class Range> inline ΔG_Map LinearCombination(const Range& fields, const rvec_t& c)
{
    ΔG_Map r; size_t i=0;
    for (const auto& f : fields) { for (const auto& [k,v] : f) r[k]+=c[i]*v; ++i; }
    return r;
}

struct LevelFields;

// Lane G option A step 2 (controller ruling 2026-12-06, on the user's ProjectionKey ruling of 2026-12-05): a GPW basis collocates a density matrix
// once, level by level; the G-space fit and the XC sampler each finish from that.
//! \brief The last step from a density on several grids to the projections a fit needs.
//!
//! A Gaussian-plane-wave basis puts sharp Gaussians on a fine grid and wide ones on coarser grids.  The density is then a sum of pieces, one for each grid
//! (\c LevelFields), and two users want it in one piece, each in a different way.  The basis knows its grids, so it implements this face.  Both
//! answers are linear in the pieces: the pieces of several blocks can be added first and finished once.
class LevelFinish
{
public:
    virtual ~LevelFinish() = default;
    virtual ΔG_Map Ball  (const LevelFields&) const=0;   //!< the Fourier coefficients \f$\tilde\rho(\mathbf{G})\f$
    virtual rvec_t Raster(const LevelFields&) const=0;   //!< the values \f$\rho(\mathbf{r})\f$ at the points of the finest grid
};

//! \brief A density as a sum of pieces, each on a grid of its own: see \c LevelFinish.
struct LevelFields
{
    std::vector<rvec_t> rho;    //!< the density on each grid
    std::vector<rvec_t> rung;   //!< for some bases: the same functions as the next-to-finest grid holds, put on the finest grid as well; else empty
    std::shared_ptr<const LevelFinish> finish;   //!< how to finish

    ΔG_Map Ball()   const {Require(); return finish->Ball(*this);}     //!< see \c LevelFinish::Ball
    rvec_t Raster() const {Require(); return finish->Raster(*this);}   //!< see \c LevelFinish::Raster
    //! Adds \a b, or subtracts it when \a sign is negative.  Throws \c std::logic_error when the two do not have the same grids.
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

//! \brief The projections of a density on the functions of one basis, in one of several forms: see \ref Projections_usage "qchem.Projections".
//!
//! A new object is empty and has no form yet.  Adding something to it gives it that form, so a sum can start from an empty object.
class Projections
{
public:
    Projections() = default;                                        //!< empty: adding it changes nothing
    explicit Projections(rvec_t a) : itsKind(Kind::Vector), itsA(std::move(a)) {} //!< one number for each function, or for each point of a mesh
    explicit Projections(ΔG_Map g) : itsKind(Kind::GMap),   itsG(std::move(g)) {} //!< Fourier coefficients
    explicit Projections(LevelFields l) : itsKind(Kind::Levels), itsL(std::move(l)) {} //!< the pieces on several grids

    // The rvalue overloads move the member out, so `const rvec_t& v=f.Forward(D).Vector();` binds to a value, not into a dead temporary.
    //! \name Reading one form
    //! Each throws \c std::logic_error when the object holds another form.
    //@{
    const rvec_t& Vector() const & { RequireKind(Kind::Vector, "Vector()"); return itsA; }
    rvec_t        Vector()      && { RequireKind(Kind::Vector, "Vector()"); return std::move(itsA); }
    const ΔG_Map& GMap()   const & { RequireKind(Kind::GMap,   "GMap()");   return itsG; }
    ΔG_Map        GMap()        && { RequireKind(Kind::GMap,   "GMap()");   return std::move(itsG); }
    const LevelFields& Levels() const & { RequireKind(Kind::Levels, "Levels()"); return itsL; }
    //@}

    //! \name For any form
    //! Adding or subtracting two different forms throws \c std::logic_error.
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
    //! True when nothing has been put in yet.
    bool IsEmpty() const {return itsKind==Kind::None;}
    // Not counted: the LevelFinish a ladder record points at (the basis's closures own it, shared).  CleanCode D-CACHE-BYTES-MATRIXFREE.
    //! The memory its numbers take, in bytes.
    double HeldBytes() const;
    //! The largest absolute value; 0 when empty, NaN if any value is NaN.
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
    // Which member is populated.  A private tag rather than "which member is non-empty", because an
    // EMPTY vector (a block with no fit functions) is still the vector realization.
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
    rvec_t itsA;   // populated iff itsKind==Vector
    ΔG_Map itsG;   // populated iff itsKind==GMap
    LevelFields itsL;   // populated iff itsKind==Levels
};

} // namespace qchem
