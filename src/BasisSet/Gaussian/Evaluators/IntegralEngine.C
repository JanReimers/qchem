// File: BasisSet/Gaussian/Evaluators/IntegralEngine.C  What computes the integrals over Gaussian functions, as abstract faces.
//
// The design: doc/Records/IntegralEngineDesign.md, sections 2 and 7.  ENGINE-FREE: this module imports no engine.

//! \brief qchem.BasisSet.Gaussian.IntegralEngine: what computes the integrals over Gaussian functions, as abstract faces.
//! \ingroup qcGaussian_BS
//!
//! \anchor IntegralEngine_usage
//! \par Usage
//! \include BasisSet/Gaussian/Evaluators/examples/IntegralEngine.C
export module qchem.BasisSet.Gaussian.IntegralEngine;
import std.compat;
export import qchem.BasisSet.Gaussian.FunctionList;
export import qchem.BasisSet.PairProjection;     // what the three-centre integrals come as
import qchem.BasisSet.Internal.PrimitiveStore;   // a basis set's table of primitive pairs
import qchem.BasisSet.Internal.ERI4;             // the Coulomb and exchange tables
import qchem.BasisSet.Gaussian.Internal.UniqueQuartets;
import qchem.BasisSet.BareCoulombSource;         // ERI4Block
import qchem.BasisSet.PairWeights;               // a density, as the gradients read it
import qchem.Math.SolidHarmonics;                // CartGaussian
import qchem.Structure;
import qchem.Types;

export namespace qchem::BasisSet::Gaussian
{
//! The groups of integrals an engine may provide: one face below for each.
enum class IntegralGroup
{
    OneElectron, TwoCentre, ThreeCentre, FourCentre, Pseudopotential, PointCoulomb,
    OneElectronGradients, TwoCentreGradients, ThreeCentreGradients, FourCentreGradients, PseudopotentialGradients,
    LatticeOneElectron, LatticePseudopotential, LatticeOneElectronGradients, LatticePseudopotentialGradients
};
//! As a report or a refusal names it: "one-electron", "two-centre Coulomb", ...
std::string GroupName(IntegralGroup group);

//! \brief AN INTEGRAL ENGINE, seen from outside: its name, for a report, and the longest contraction it takes, for the setup's check of a basis.
//!
//! No engine does everything, so each group of integrals is a face of its own, and a client is given a handle to each face it uses (\c IntegralHandles).
//! An engine keeps nothing between calls, so one object serves every basis set and every thread.
class IntegralEngine
{
public:
    virtual ~IntegralEngine() = default;
    virtual std::string Name() const = 0;
    virtual size_t MaxPrimitives() const = 0;   //!< the most primitives one contraction may have; the largest size_t = no limit
};

//! \brief The primitive pairs of the basis set the functions belong to, which an engine may read and add to.  Its blocks share one, so what one block computed
//! the next one finds.  An engine that has its own bookkeeping ignores it.
using PairTable = std::shared_ptr<const PrimitiveStore>;
//! An empty one, for functions that belong to no basis set.
PairTable MakePairTable();

//! \brief The one-electron matrices over one list of functions, norms included.  All are symmetric.
class OneElectronIntegrals : public virtual IntegralEngine
{
public:
    static constexpr IntegralGroup Group=IntegralGroup::OneElectron;
    virtual rsmat_t Overlap(const FunctionList& a, const PairTable& pairs) const = 0;   //!< \f$\langle a|b\rangle\f$
    virtual rsmat_t Kinetic(const FunctionList& a, const PairTable& pairs) const = 0;   //!< \f$\langle a|-\nabla^2|b\rangle\f$: no factor ½, which is the Hamiltonian's
    //! \f$\langle a|\sum_C -Z_C/|\mathbf r-\mathbf R_C|\,|b\rangle\f$ over the nuclei of \a nuclei.
    virtual rsmat_t Nuclear(const FunctionList& a, const PairTable& pairs, const Structure* nuclei) const = 0;
};

//! \brief The Coulomb integrals between the functions of a fit, norms included.  Either list may be Cartesian or spherical, whatever the other is.
class TwoCentreIntegrals : public virtual IntegralEngine
{
public:
    static constexpr IntegralGroup Group=IntegralGroup::TwoCentre;
    virtual rsmat_t Coulomb2C(const FunctionList& f) const = 0;                          //!< \f$(f|1/r_{12}|f')\f$
    virtual rmat_t  Coulomb2C(const FunctionList& f, const FunctionList& g) const = 0;   //!< \f$(f|1/r_{12}|g)\f$
    virtual int     MaxL() const = 0;   //!< the highest l a function may have here
};

//! \brief The integrals of a pair of orbital functions with a fit function, norms included.  Any list may be Cartesian or spherical, whatever the others are.
class ThreeCentreIntegrals : public virtual IntegralEngine
{
public:
    static constexpr IntegralGroup Group=IntegralGroup::ThreeCentre;
    //! \f$\langle ab|f\rangle\f$, one symmetric matrix for each function of \a f.  \a pairs is \a a's.
    virtual PairProjection<double> Overlap3C(const FunctionList& a, const PairTable& pairs, const FunctionList& f) const = 0;
    //! \f$(ab|1/r_{12}|f)\f$, the same.
    virtual PairProjection<double> Coulomb3C(const FunctionList& a, const PairTable& pairs, const FunctionList& f) const = 0;
    virtual int MaxL() const = 0;   //!< the highest l a function may have here
};

//! \brief The four-centre Coulomb integrals \f$(ab|cd)\f$, norms included.
class FourCentreIntegrals : public virtual IntegralEngine
{
public:
    static constexpr IntegralGroup Group=IntegralGroup::FourCentre;
    //! Every integral over \a a, stored once.  Its \c Direct() and \c Exchange() are the tables of \a a against itself.
    virtual std::shared_ptr<const UniqueQuartets> Quartets(const FunctionList& a, const PairTable& pairs) const = 0;
    virtual ERI4 Direct  (const FunctionList& a, const FunctionList& b, const PairTable& pairs) const = 0;   //!< \f$(aa'|bb')\f$.  \a pairs belongs to both
    virtual ERI4 Exchange(const FunctionList& a, const FunctionList& b, const PairTable& pairs) const = 0;   //!< \f$(ab|a'b')\f$, made symmetric in b, b'
    //! \f$(ab|cd)\f$ over the functions \a columns of \a a.
    virtual ERI4Block Coulomb4C(const FunctionList& a, const PairTable& pairs, const std::vector<size_t>& columns) const = 0;
};

//! The charge distribution \f$w\,e^{-\alpha|\mathbf r-\mathbf C|^2}\f$.
struct CentredCharge { rvec3_t center; double alpha, weight; };
//! \brief What a pseudopotential in closed form needs: Gaussians that belong to no basis, taken as they are, without a norm.  The norms of \a a are included.
class PseudopotentialIntegrals : public virtual IntegralEngine
{
public:
    static constexpr IntegralGroup Group=IntegralGroup::Pseudopotential;
    virtual rsmat_t GaussianField  (const FunctionList& a, const std::vector<Math::CartGaussian>& g) const = 0;   //!< \f$\langle a|\sum_kg_k|b\rangle\f$
    virtual rsmat_t GaussianCharges(const FunctionList& a, const std::vector<CentredCharge>&      q) const = 0;   //!< \f$(ab|1/r_{12}|\sum_kq_k)\f$
    virtual rmat_t  OverlapWith    (const FunctionList& a, const std::vector<Math::CartGaussian>& g) const = 0;   //!< \f$\langle a|g_k\rangle\f$, one column for each k
};

//! \brief The Coulomb integrals against unit point charges.
class PointCoulombIntegrals : public virtual IntegralEngine
{
public:
    static constexpr IntegralGroup Group=IntegralGroup::PointCoulomb;
    virtual bool CanPointCoulomb(const FunctionList& a) const = 0;   //!< for these functions?
    //! \f$(ab|\delta_g)\f$ at each of \a points, computed when it is applied.  It keeps what it needs, so \a a and the engine may die first.
    virtual PairProjection<double> PointCoulomb(const FunctionList& a, const PairTable& pairs, const rvec3vec_t& points) const = 0;
};

//! \brief Which integrals of a lattice sum an engine is to compute: one block for each entry, and no others.  An engine knows of no cell, phase or screen.
struct ImageList
{
    struct Entry { unsigned a, b, offset; };   //!< contraction a of the first list with contraction b of the second, moved by offsets[offset]
    std::vector<rvec3_t> offsets;
    std::vector<Entry>   entries;              //!< best with equal pairs (a, b) next to each other, which an engine may compute together
};
//! \brief The one-electron integrals between functions of two lists, the second list's moved to the images of a crystal, norms included.
//!
//! A result holds the entries' blocks one after the other, each functions of a x functions of b, row by row.
class LatticeOneElectronIntegrals : public virtual IntegralEngine
{
public:
    static constexpr IntegralGroup Group=IntegralGroup::LatticeOneElectron;
    virtual std::vector<double> Overlap(const FunctionList& a, const FunctionList& b, const ImageList& which) const = 0;
    virtual std::vector<double> Kinetic(const FunctionList& a, const FunctionList& b, const ImageList& which) const = 0;   //!< \f$-\nabla^2\f$: no factor ½
    //! The attraction of the nuclei of \a nuclei, which are not moved.
    virtual std::vector<double> Nuclear(const FunctionList& a, const FunctionList& b, const ImageList& which, const Structure* nuclei) const = 0;
};

//! \brief Which Gaussians of a field each entry of an image list needs.  Entries that need the same ones share a list.
struct FieldLists
{
    std::vector<unsigned> of;         //!< the list of entry e, for each entry
    std::vector<size_t>   first{0};   //!< where each list begins in \a gaussians; one past the end last
    std::vector<unsigned> gaussians;

    //! Adds a list and returns its number.
    unsigned Add(const std::vector<unsigned>& list) {gaussians.append_range(list); first.push_back(gaussians.size()); return unsigned(first.size()-2);}
    std::span<const unsigned> List(unsigned l) const [[clang::lifetimebound]] {return std::span(gaussians).subspan(first[l], first[l+1]-first[l]);}
};
//! \brief What a pseudopotential in closed form needs in a crystal: \c PseudopotentialIntegrals with functions moved to the images.  The Gaussians are taken
//! as they stand, without a norm: the caller has put their images in place.  Results as in \c LatticeOneElectronIntegrals.
class LatticePseudopotentialIntegrals : public virtual IntegralEngine
{
public:
    static constexpr IntegralGroup Group=IntegralGroup::LatticePseudopotential;
    //! \f$\langle a|\sum_kg_k|b(\cdot-\mathbf R)\rangle\f$, k running over the entry's list in \a fields.
    virtual std::vector<double> GaussianField(const FunctionList& a, const FunctionList& b, const ImageList& which, const std::vector<Math::CartGaussian>& g,
                                              const FieldLists& fields) const = 0;
    //! \f$\langle a|g_k(\cdot-\mathbf R)\rangle\f$: an entry's b is the number k, and its block is one column.
    virtual std::vector<double> OverlapWith(const FunctionList& a, const std::vector<Math::CartGaussian>& g, const ImageList& which) const = 0;
};

//! \name THE DERIVATIVES with respect to the sites of a structure, one face beside each group of integrals.
//! Each method takes the weights of its integrals and returns, for each site, \f$\sum w\,\partial(\text{integral})/\partial\mathbf R\f$, every centre
//! on the site moving.  A weight matrix is summed over both triangles.  THROW when a function sits on no site or a size does not fit.
//!@{
class IntegralGradients : public virtual IntegralEngine
{
public:
    virtual bool CanDifferentiate(const FunctionList& a) const = 0;   //!< integrals over these functions?  Ask for every list of a call
};
class OneElectronGradients : public virtual IntegralGradients
{
public:
    static constexpr IntegralGroup Group=IntegralGroup::OneElectronGradients;
    virtual rvec3vec_t OverlapPullback(const FunctionList& a, const PairWeights& w, const Structure* sites) const = 0;
    virtual rvec3vec_t KineticPullback(const FunctionList& a, const PairWeights& w, const Structure* sites) const = 0;
    virtual rvec3vec_t NuclearPullback(const FunctionList& a, const PairWeights& w, const Structure* sites) const = 0;   //!< the nuclei are the sites
};
class TwoCentreGradients : public virtual IntegralGradients
{
public:
    static constexpr IntegralGroup Group=IntegralGroup::TwoCentreGradients;
    virtual rvec3vec_t Coulomb2CPullback(const FunctionList& f, const rsmat_t& w, const Structure* sites) const = 0;
};
class ThreeCentreGradients : public virtual IntegralGradients
{
public:
    static constexpr IntegralGroup Group=IntegralGroup::ThreeCentreGradients;
    //! The weight of \f$(ab|f)\f$ is \a D(a,b) \a c[f].
    virtual rvec3vec_t Coulomb3CPullback(const FunctionList& a, const FunctionList& f, const rmat_t& D, const rvec_t& c, const Structure* sites) const = 0;
};
class FourCentreGradients : public virtual IntegralGradients
{
public:
    static constexpr IntegralGroup Group=IntegralGroup::FourCentreGradients;
    virtual rvec3vec_t DirectPullback  (const FunctionList& a, const FunctionList& b, const rsmat_t& Da, const rsmat_t& Db, const Structure* sites) const = 0;
    virtual rvec3vec_t ExchangePullback(const FunctionList& a, const FunctionList& b, const rsmat_t& Da, const rsmat_t& Db, const Structure* sites) const = 0;
};
//! Gaussian or charge k sits on site \a on[k] and moves with it.
class PseudopotentialGradients : public virtual IntegralGradients
{
public:
    static constexpr IntegralGroup Group=IntegralGroup::PseudopotentialGradients;
    virtual rvec3vec_t GaussianFieldPullback  (const FunctionList& a, const std::vector<Math::CartGaussian>& g, const std::vector<size_t>& on, const rmat_t& D, const Structure* sites) const = 0;
    virtual rvec3vec_t GaussianChargesPullback(const FunctionList& a, const std::vector<CentredCharge>&      q, const std::vector<size_t>& on, const rmat_t& D, const Structure* sites) const = 0;
    //! \a w(a,k) weighs \f$\langle a|g_k\rangle\f$.
    virtual rvec3vec_t OverlapWithPullback    (const FunctionList& a, const std::vector<Math::CartGaussian>& g, const std::vector<size_t>& on, const rmat_t& w, const Structure* sites) const = 0;
};
//!@}

//! \name THE DERIVATIVES OF THE LATTICE INTEGRALS with respect to the centres, one face beside each group.
//! Each method takes one weight for each integral, in the order in which the face beside it returns them, and differentiates every entry's
//! \f$\sum w\,(\text{integral})\f$.  An engine knows of no site and no strain: the caller makes both from these.  THROW when a size does not fit.
//!@{
class LatticeOneElectronGradients : public virtual IntegralGradients
{
public:
    static constexpr IntegralGroup Group=IntegralGroup::LatticeOneElectronGradients;
    //! For each entry, the derivative with respect to where b's contraction stands.  That of a's is its negative.
    virtual std::vector<rvec3_t> OverlapPullback(const FunctionList& a, const FunctionList& b, const ImageList& which, const std::vector<double>& w) const = 0;
    virtual std::vector<rvec3_t> KineticPullback(const FunctionList& a, const FunctionList& b, const ImageList& which, const std::vector<double>& w) const = 0;
};
//! The derivatives of a field's integrals: with respect to the centre of a's contraction and to where b's stands, for each entry, and with respect to each
//! Gaussian's centre, summed over the entries.
struct FieldGradients { std::vector<rvec3_t> a, b, gaussians; };
class LatticePseudopotentialGradients : public virtual IntegralGradients
{
public:
    static constexpr IntegralGroup Group=IntegralGroup::LatticePseudopotentialGradients;
    virtual FieldGradients GaussianFieldPullback(const FunctionList& a, const FunctionList& b, const ImageList& which, const std::vector<Math::CartGaussian>& g,
                                                 const FieldLists& fields, const std::vector<double>& w) const = 0;
    //! For each entry, the derivative with respect to where the Gaussian stands.  That of a's contraction is its negative.
    virtual std::vector<rvec3_t> OverlapWithPullback(const FunctionList& a, const std::vector<Math::CartGaussian>& g, const ImageList& which,
                                                     const std::vector<double>& w) const = 0;
};
//!@}

//! \brief THE INTEGRALS A FIT BASIS USES, one handle for each group; null = not provided.
struct FitIntegrals
{
    std::shared_ptr<const OneElectronIntegrals> oneElectron;
    std::shared_ptr<const TwoCentreIntegrals>   twoCentre;
    std::shared_ptr<const TwoCentreGradients>   twoCentreGradients;
};

//! \brief THE INTEGRALS THE LATTICE SUMS USE, one handle for each group; null = not provided.
struct LatticeIntegrals
{
    std::shared_ptr<const LatticeOneElectronIntegrals>     oneElectron;
    std::shared_ptr<const LatticePseudopotentialIntegrals> pseudopotential;
    std::shared_ptr<const LatticeOneElectronGradients>     oneElectronGradients;
    std::shared_ptr<const LatticePseudopotentialGradients> pseudopotentialGradients;
};

//! \brief THE INTEGRALS OF A BASIS SET, one typed handle for each group; null = not provided.
//!
//! A factory fills it once.  Handles may point to one engine or to several, and no client can tell.  CLIENTS: the factories and the basis sets, which hand
//! each block and each fit its own handles; the setup, which asks \c Engines() before anything is computed.
struct IntegralHandles
{
    std::shared_ptr<const OneElectronIntegrals>     oneElectron;
    std::shared_ptr<const TwoCentreIntegrals>       twoCentre;
    std::shared_ptr<const ThreeCentreIntegrals>     threeCentre;
    std::shared_ptr<const FourCentreIntegrals>      fourCentre;
    std::shared_ptr<const PseudopotentialIntegrals> pseudopotential;
    std::shared_ptr<const PointCoulombIntegrals>    pointCoulomb;
    std::shared_ptr<const OneElectronGradients>     oneElectronGradients;
    std::shared_ptr<const TwoCentreGradients>       twoCentreGradients;
    std::shared_ptr<const ThreeCentreGradients>     threeCentreGradients;
    std::shared_ptr<const FourCentreGradients>      fourCentreGradients;
    std::shared_ptr<const PseudopotentialGradients> pseudopotentialGradients;
    std::shared_ptr<const LatticeOneElectronIntegrals>     latticeOneElectron;
    std::shared_ptr<const LatticePseudopotentialIntegrals> latticePseudopotential;
    std::shared_ptr<const LatticeOneElectronGradients>     latticeOneElectronGradients;
    std::shared_ptr<const LatticePseudopotentialGradients> latticePseudopotentialGradients;

    FitIntegrals ForFit() const {return {oneElectron, twoCentre, twoCentreGradients};}
    LatticeIntegrals ForLattice() const
    {
        return {latticeOneElectron, latticePseudopotential, latticeOneElectronGradients, latticePseudopotentialGradients};
    }
    //! The highest l of a Coulomb fit function: the lower of the two-centre and the three-centre limit.  THROWS when either group is missing.
    int MaxCoulombFitL() const;
    //! Take the handle of \a group from \a from, null if it has none there.  This is how a mixed record is made.
    void Take(IntegralGroup group, const IntegralHandles& from);
    //! The groups provided, each with the name of its engine.
    std::map<IntegralGroup,std::string> Engines() const;
    //! The groups provided, each with its engine's \c MaxPrimitives.
    std::map<IntegralGroup,size_t> MaxPrimitives() const;
};
//! Every group \a engine provides, decided when this is compiled.
template <std::derived_from<IntegralEngine> E> IntegralHandles HandlesOf(const std::shared_ptr<const E>& engine)
{
    IntegralHandles h;
    auto fill=[&engine]<class Face>(std::shared_ptr<const Face>& handle) {if constexpr (std::derived_from<E,Face>) handle=engine;};
    fill(h.oneElectron);          fill(h.twoCentre);          fill(h.threeCentre);          fill(h.fourCentre);          fill(h.pseudopotential);
    fill(h.oneElectronGradients); fill(h.twoCentreGradients); fill(h.threeCentreGradients); fill(h.fourCentreGradients); fill(h.pseudopotentialGradients);
    fill(h.pointCoulomb);         fill(h.latticeOneElectron);   fill(h.latticePseudopotential);
    fill(h.latticeOneElectronGradients); fill(h.latticePseudopotentialGradients);
    return h;
}

//! Throws a logic_error: \a who asked for \a group, and its basis set was given none.
[[noreturn]] void ThrowNotProvided(IntegralGroup group, std::string_view who);
//! What \a handle points to; THROWS when it is null, naming the group and \a who.
template <class Face> const Face& Provided(const std::shared_ptr<const Face>& handle, std::string_view who)
{
    if (!handle) ThrowNotProvided(Face::Group, who);
    return *handle;
}

//! \brief A BLOCK OF GAUSSIAN FUNCTIONS as the shared code sees it.
//!
//! CLIENTS: the block's own matrix methods; and a block or a fit it is paired with, which needs nothing of it but the functions.
class GaussianBlock
{
public:
    virtual ~GaussianBlock() = default;
    virtual const FunctionList& Functions() const [[clang::lifetimebound]] = 0;
    virtual PairTable           Pairs    () const = 0;   //!< the parent basis set's
};

} // namespace qchem::BasisSet::Gaussian
