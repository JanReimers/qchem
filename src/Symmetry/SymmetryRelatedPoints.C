// File: Symmetry/SymmetryRelatedPoints.C  Which points of a set the operations of a group take into each other, and the means over them.
//
// WHY IT IS HERE (user 2026-12-30: "Yes to both", then "let's keep it concrete for now").  doc/SymmetryClientsPlan.md, step 3.  The mesh code sorted its points in three
// ways and averaged over them with the operations in hand.  A concrete class: there is one way to do this.
module;
//! \brief qchem.Symmetry.SymmetryRelatedPoints: which points of a set, such as an integration mesh, a group takes into each other, and means over them.
//! \ingroup qcSymmetry
//!
//! An integral over a mesh keeps a symmetry only when every operation takes the mesh onto itself.  Then the points fall into sets, and a function with the symmetry has one value on
//! each: it can be computed at one point per set, and the mean over a set gives any function the symmetry.  \c StructureSymmetry::RelatedPoints (qchem.Symmetry.StructureSymmetry)
//! makes it.
//!
//! \anchor SymmetryRelatedPoints_usage
//! \par Usage
//! \include Symmetry/examples/SymmetryRelatedPoints.C
export module qchem.Symmetry.SymmetryRelatedPoints;
import std.compat;
export import qchem.Types;
export import qchem.Symmetry.SymOp;
import qchem.Blaze;

export namespace qchem::Symmetry
{

//! \brief The points of a set, such as an integration mesh, as the operations of a symmetry group move them, and means over the points that go into each other.
//!
//! Points are numbered as \c StructureSymmetry::RelatedPoints received them, and operations as \c StructureSymmetry::Detect did.
//!
//! Points that some operation takes into each other are related.  The one with the lowest number represents them.
//!
//! Every operation takes every point to a point of the set, so replacing each value by the mean over its related points is the exact mean over the group.
class SymmetryRelatedPoints
{
public:
    //! \brief One set of related points, as a search finds it.
    struct Set
    {
        std::vector<std::pair<int,int>> points;    //!< Every point, the representative included, each with the number of an operation that takes the representative there.
        std::vector<int>                inPlace;   //!< The operations that leave the representative in place.
    };
    //! \brief One operation: its Cartesian rotation, and what it does to the spin.
    struct Op {rmat3_t rotation; SpinAction spin;};

    //! \brief For the code that did the search.  Other code asks \c StructureSymmetry::RelatedPoints for one.
    //!
    //! The first point of each set represents it.  Throws \c std::logic_error when the sets do not hold each point once, and when a set is not one that the whole group makes.
    //! \param sets         In ascending order of the points that represent them.
    //! \param ops          The group.
    //! \param fixedByAFlip For each point, does an operation that flips the spin leave it in place?  Empty when none flips it.
    SymmetryRelatedPoints(const std::vector<Set>& sets, std::vector<Op> ops, std::vector<char> fixedByAFlip);

    size_t NumPoints() const {return itsSetOf.size();}
    size_t NumOps   () const {return itsOps.size();}
    size_t NumSets  () const {return itsRepresentatives.size();}           //!< How many sets of related points there are.

    //! \brief The point that represents each set, in ascending order.
    const std::vector<size_t>& Representatives() const [[clang::lifetimebound]] {return itsRepresentatives;}
    //! \brief How many points set \a set has.
    size_t SizeOfSet(size_t set) const {return itsFirst.at(set+1)-itsFirst[set];}
    //! \brief The point that represents the ones related to \a point.
    size_t RepresentativeOf(size_t point) const {return itsRepresentatives[itsSetOf.at(point)];}
    //! \brief The number of an operation that takes the representative to \a point.
    size_t OpFromRepresentative(size_t point) const {return itsOpFromRepresentative.at(point);}

    bool   FlipsSpin() const {return itsFlipsSpin;}                        //!< Does any operation flip the spin?
    //! \brief Does an operation that flips the spin leave \a point in place?  The magnetization is zero there.
    bool   IsFixedByAFlip(size_t point) const {return itsFlipsSpin && itsFixedByAFlip.at(point);}

    //! \name Means over related points
    //! One value per point.  Each throws \c std::invalid_argument for another number of values.
    //!@{
    //! \brief Replaces each value by the mean over the points related to it.
    void Average(rvec_t& perPoint) const;
    //! \brief The same for a density and the magnetization \a m, which changes sign under an operation that flips the spin.
    void AverageSpin(rvec_t& rho, rvec_t& m) const;
    //! \brief The same for the gradients of the spin-up and spin-down densities, which turn with the operation.
    //!
    //! \f$\nabla\bar\rho(r)=\frac1{|G|}\sum_kW_k^{\mathsf T}(\nabla\rho)(kr)\f$, with \f$W_k\f$ the Cartesian rotation; the gradient of the magnetization also changes sign under a flip.
    void AverageGradients(rvec3vec_t& up, rvec3vec_t& down) const;
    //!@}

    //! \brief One value per set: the sum of \a perPoint over its points.
    rvec_t SumOverSets(const rvec_t& perPoint) const;
    //! \brief One value per point: that of its set.
    rvec_t ToAllPoints(const rvec_t& perSet) const;

private:
    std::span<const size_t> PointsOf(size_t set) const [[clang::lifetimebound]] {return std::span(itsPoints).subspan(itsFirst[set], itsFirst[set+1]-itsFirst[set]);}
    double Sign(size_t point) const {return itsOps[itsOpFromRepresentative[point]].spin==SpinAction::Flip ? -1.0 : 1.0;}
    void AverageScalars(rvec_t& f, bool odd) const;                        //!< one field; \a odd: it changes sign under a flip
    void AverageVectors(rvec3vec_t& g, bool odd) const;
    void RequirePerPoint(size_t n, const char* who) const;

    std::vector<size_t>  itsPoints;                 //!< the points, set by set
    std::vector<size_t>  itsFirst;                  //!< per set, its first entry in itsPoints; one more at the end
    std::vector<size_t>  itsRepresentatives;        //!< per set
    std::vector<size_t>  itsSetOf;                  //!< per point
    std::vector<size_t>  itsOpFromRepresentative;   //!< per point
    std::vector<Op>      itsOps;
    bool                 itsFlipsSpin=false;
    std::vector<char>    itsFixedByAFlip;           //!< per point; empty when no operation flips the spin
    //! Per set, the mean of the transposed rotations over the operations that leave its representative in place, without and with the sign of a flip.  An operation is kept for each
    //! point, and these supply the others that lead there.
    std::vector<rmat3_t> itsAboutEven, itsAboutOdd;
};

//! \brief Why a set of points does not have a symmetry.
struct PointsMissed
{
    size_t      op;            //!< The first operation that takes a point to a place where the set has none.
    size_t      count;         //!< How many points it takes to such a place.
    rvec3_t     translation;   //!< The translation of that operation.
    std::string message;       //!< The same in words.
};

} //namespace
