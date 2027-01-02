// File: Symmetry/AnalyticSeed.C  Functions on one centre that turn among themselves, as the symmetry sees them.

//! \brief qchem.Symmetry.AnalyticSeed: functions on one centre that turn among themselves, such as the three p functions of an atom.
//! \ingroup qcSymmetry
//!
//! Each is a radial function times an angular one.  A symmetry operation moves the centre and turns the angular parts, so what the radial function is does not matter here: only
//! whether two seeds have the same one, which their \c Kind says.  The functions of a whole basis are a list of seeds.
//!
//! \anchor SymmetryAnalyticSeed_usage
//! \par Usage
//! \include Symmetry/examples/AnalyticSeed.C
export module qchem.Symmetry.AnalyticSeed;
import std.compat;
export import qchem.Symmetry.Molecule.LMultipletRep;   // how the functions turn; rvec3_t, rvec_t

export namespace qchem::Symmetry
{

//! \brief Which seeds an operation may exchange: those of one kind have the same angular functions and the same radial function.
//!
//! A number that the maker of the seeds gives out.  Only whether two are equal means anything.
enum class SeedKind : int {};

//! \brief Functions on one centre that turn among themselves.
class AnalyticSeed
{
public:
    virtual ~AnalyticSeed() = default;
    virtual rvec3_t                        Centre () const=0;   //!< in Cartesian axes
    virtual SeedKind                       Kind   () const=0;
    virtual const Molecule::LMultipletRep& Angular() const=0;   //!< how the functions turn
    //! \brief The factor of each function: the function is \f$N\f$ times the angular one of \c Angular times the radial one.
    virtual const rvec_t&                  Norms  () const=0;

    size_t NumFunctions() const {return Angular().nComponents();}
};

//! \brief A seed that holds its four answers.
class StoredSeed : public AnalyticSeed
{
public:
    //! Throws \c std::invalid_argument unless there is one norm for each function.
    StoredSeed(const rvec3_t& centre, SeedKind kind, Molecule::lrep_t angular, rvec_t norms);
    virtual rvec3_t                        Centre () const override {return itsCentre;}
    virtual SeedKind                       Kind   () const override {return itsKind;}
    virtual const Molecule::LMultipletRep& Angular() const override {return *itsAngular;}
    virtual const rvec_t&                  Norms  () const override {return itsNorms;}
private:
    rvec3_t          itsCentre;
    SeedKind         itsKind;
    Molecule::lrep_t itsAngular;
    rvec_t           itsNorms;
};

//! \brief The seeds of a basis in order, which numbers the functions: those of the first seed, then those of the second, and so on.
//!
//! It refers to the seeds, and the caller keeps them.  A list of any class of seeds converts to it, so a function that takes a \c SeedList takes such a list.
class SeedList
{
public:
    //! Throws \c std::invalid_argument when a seed has not one norm for each function, or two of one kind differ in how many functions they have.
    template <std::derived_from<AnalyticSeed> S> SeedList(const std::vector<S>& seeds [[clang::lifetimebound]]) {for (const S& s : seeds) Append(s);}

    size_t              NumSeeds    ()         const {return itsSeeds.size();}
    size_t              NumFunctions()         const {return itsNumFunctions;}
    const AnalyticSeed& operator[]  (size_t i) const {return *itsSeeds[i];}
    size_t              First       (size_t i) const {return itsFirst[i];}   //!< the number of the first function of seed \a i
private:
    void Append(const AnalyticSeed&);
    std::vector<const AnalyticSeed*> itsSeeds;   // the caller's
    std::vector<size_t>              itsFirst;
    size_t                           itsNumFunctions=0;
};

} //namespace
