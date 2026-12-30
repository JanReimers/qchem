// File: Symmetry/SymmetryRelatedPoints.C  Which points of a set the operations of a group take into each other, and the means over them.
//! \file Symmetry/SymmetryRelatedPoints.C
//! \brief Which points of a set, such as an integration mesh, a group takes into each other, and means over them.
//! \ingroup qcSymmetry
//
// WHY IT IS HERE (user 2026-12-30: "Yes to both", then "let's keep it concrete for now").  doc/SymmetryClientsPlan.md, step 3.  The mesh code sorted its points in three
// ways and averaged over them with the operations in hand.  A concrete class: there is one way to do this.  A partition of the StructureSymmetry module, because only the
// class behind that face may make one, and a friend must be of the same module.
export module qchem.Symmetry.StructureSymmetry:RelatedPoints;
import std.compat;
import qchem.Types;
import qchem.Blaze;
import qchem.Symmetry.SymOp;
import qchem.Symmetry.Lattice_3D.Fold;

namespace qchem::Symmetry {class StructureSymmetryImp;}   // not exported: the class behind StructureSymmetry

export namespace qchem::Symmetry
{

//! \brief The points of a set, such as an integration mesh, as the operations of a symmetry group move them, and means over the points that go into each other.
//!
//! Points are numbered as \c StructureSymmetry::RelatedPoints received them, and operations as \c StructureSymmetry::Detect did.
//!
//! Points that some operation takes into each other are related.  The one with the lowest number represents them.
//!
//! Every operation takes every point to a point of the set, so replacing each value by the mean over its related points is the exact mean over the group.
//!
//! \anchor SymmetryRelatedPoints_usage
//! \par Usage
//! \include Symmetry/examples/SymmetryRelatedPoints.C
class SymmetryRelatedPoints
{
public:
    size_t NumPoints() const {return itsFold.owner.size();}
    size_t NumOps   () const {return itsOps.size();}
    size_t NumSets  () const {return itsFold.Reps();}                      //!< How many sets of related points there are.

    //! \brief The point that represents each set, in ascending order.
    const std::vector<size_t>& Representatives() const [[clang::lifetimebound]] {return itsRepresentatives;}
    //! \brief How many points set \a set has.
    size_t SizeOfSet(size_t set) const {return itsFold.members.at(set).size();}
    //! \brief The point that represents the ones related to \a point.
    size_t RepresentativeOf(size_t point) const {return itsRepresentatives[size_t(itsFold.owner.at(point))];}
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
    friend class StructureSymmetryImp;   // the only maker
    SymmetryRelatedPoints(Lattice_3D::Fold fold, const std::vector<SymOp>& ops, const std::vector<rmat3_t>& rotations, std::vector<char> fixedByAFlip);
    void AverageVectors(rvec3vec_t& g, bool odd) const;                    //!< one field; \a odd: it changes sign under a flip
    void RequirePerPoint(size_t n, const char* who) const;

    Lattice_3D::Fold     itsFold;
    std::vector<size_t>  itsRepresentatives;        //!< per set
    std::vector<size_t>  itsOpFromRepresentative;   //!< per point
    struct Op {rmat3_t W; SpinAction spin;};        //!< the Cartesian rotation, and what it does to the spin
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
