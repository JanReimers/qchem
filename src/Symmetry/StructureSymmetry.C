// File: Symmetry/StructureSymmetry.C  A structure's symmetry group with the atoms it moves: the one holder of the operations behind the faces its clients ask.
//
// WHY (user 2026-12-29: "Perhaps what we want is one Internal Imp class that holds all the SymOps, that implements a number of faces").  doc/SymmetryClientsPlan.md.
// Detect is static and no constructor: it may fail with a reason, and the class it makes is hidden in Imp/.  The name is the user's (2026-12-29: "Find suggests we searching a
// pre-existing list for something").
module;
//! \brief qchem.Symmetry.StructureSymmetry: the symmetry group of a molecule or a crystal, together with the atoms it moves.
//! \ingroup qcSymmetry
//!
//! \c StructureSymmetry::Detect finds every operation that maps the atoms onto themselves, and gives one object that holds them.  The code that chooses a calculation's symmetry
//! makes it and hands it on.  Other code asks only the face it needs: \ref SymmetryRelatedAtoms_usage "SymmetryRelatedAtoms" for where the atoms go, \ref SymmetrySymmetricMoves_usage "SymmetricMoves" for the
//! moves that keep the symmetry.  The points of a mesh are related too: \c RelatedPoints sorts them into a \ref SymmetryRelatedPoints_usage "SymmetryRelatedPoints".
//!
//! Three of the four kinds of group are infinite.  An operation of a crystal stands for itself and every lattice translation after it.  A linear molecule may turn by any angle
//! about its axis: the half turn stands for all of them, unless \c WithAxisOrder asks for more, and \c MakeGroup gives the whole group.  An atom has every rotation, and is not
//! detected at all: see \ref SymmetryGroup_usage "PointRotationGroup".
//!
//! A calculation seldom uses the whole group everywhere: a sum over k points allows only the operations that keep the mesh, and the density of one spin only those that keep the
//! spin.  Each such subgroup is asked of the group and is again a \c StructureSymmetry.
//!
//! \anchor SymmetryStructureSymmetry_usage
//! \par Usage
//! \include Symmetry/examples/StructureSymmetry.C
export module qchem.Symmetry.StructureSymmetry;
import std.compat;
export import qchem.Symmetry.SymOp;
export import qchem.Symmetry.Group;                     // GroupPtr, GroupTolerance (MakeGroup)
export import qchem.Symmetry.SymmetryRelatedAtoms;
export import qchem.Symmetry.SymmetricMoves;
export import qchem.Symmetry.SymmetryRelatedPoints;     // SymmetryRelatedPoints, PointsMissed
export import qchem.Symmetry.SymmetryRelatedOrbitals;   // SymmetryRelatedOrbitals, OrbitalImageSource
export import qchem.Symmetry.SymmetryRelatedPairs;      // SymmetryRelatedPairs, SeedList
export import qchem.Symmetry.StarGroup;                 // StarGroup (MakeStarGroup)
export import qchem.Symmetry.SpinPairGroup;             // SpinPairGroup (MakeSpinPairGroup)
export import qchem.Symmetry.Representation;            // Representation (WhyChanged)
export import qchem.Symmetry.Lattice_3D.IBZMesh;    // what IrreducibleKPoints returns
export import qchem.Outcome;
import qchem.Types;

export namespace qchem::Symmetry
{

//! Points in space, each with a weight.
struct WeightedPoints
{
    std::vector<rvec3_t> points;
    std::vector<double>  weights;
};

class StructureSymmetry;
using StructureSymmetryPtr=std::shared_ptr<const StructureSymmetry>;

//! \brief A subgroup that was asked for by name, \c StructureSymmetry::Named.
struct NamedSubgroup
{
    std::string          name;
    StructureSymmetryPtr symmetry;   //!< its operations on the structure
    rvec3_t              z, x;       //!< the Cartesian axes it was placed on
    //! The same name and the same operations.
    bool operator==(const NamedSubgroup& other) const;
};
//! \brief Why a structure has no such subgroup.
struct NoSuchSubgroup
{
    enum class Fault
    {
        Axes,      //!< the axes are not perpendicular, or one is the zero vector
        Lattice,   //!< an operation does not map the lattice onto itself
        Atoms      //!< an operation maps the lattice onto itself, and not the atoms or their moments
    };
    Fault       fault;
    std::string reason;   //!< begins with "its", the subgroup's
};

//! \brief A structure's symmetry group with the atoms it moves, for the code that chooses the group.
//!
//! It does not give its operations out: it answers what they do.
//!
//! \par A structure that is nearly symmetric
//! An operation is found when it takes every atom to within a tolerance of one of its species.  Near a symmetric geometry some operations pass this test and others do not, and
//! those that pass need not be a group.  Then the search is repeated with half the tolerance, until they are.  The result is always a group: the higher one when it holds
//! within the tolerance, else a smaller one.
class StructureSymmetry : public virtual SymmetryRelatedAtoms, public virtual SymmetricMoves
{
public:
    using Detected=Outcome<StructureSymmetryPtr,std::string>;   //!< the symmetry, or the reason why the operations are not one of this structure

    //! \brief Detects the symmetry of a crystal.
    //!
    //! A cell that is not primitive has the translations inside it among its operations.  Throws \c std::invalid_argument for a tolerance that is not positive, and when the
    //! lists differ in length.
    //! \param A          The lattice vectors, in columns, in bohr.
    //! \param species    One number per atom.  Only equality counts.
    //! \param fractional The atoms' positions along the lattice vectors.
    //! \param tol        In bohr: how far an operation may leave an atom from one of its species.
    //! \param moments    1 or -1 for an atom whose moment points along or against the common axis, 0 for one without a moment; empty when there are none.  An operation
    //!                   that takes every moment to an equal one is kept as it is.  One that takes every moment to its opposite is kept with \c SpinAction::Flip.  Any other
    //!                   is no symmetry of the magnetic crystal.
    static StructureSymmetryPtr Detect(const rmat3_t& A, const std::vector<int>& species, const std::vector<rvec3_t>& fractional, double tol,
                                       const std::vector<int>& moments={});
    //! \brief Detects the symmetry of a molecule: the rotations and reflections about the centre of its atoms.  The positions are Cartesian, in bohr.
    //!
    //! A linear molecule comes with the half turn about its axis, C2v or D2h, and so does a single atom, D2h.  Throws \c std::invalid_argument for a molecule without atoms, and
    //! as above.
    static StructureSymmetryPtr Detect(const std::vector<int>& species, const std::vector<rvec3_t>& positions, double tol);

    //! \brief Detects how the group \a ops moves the atoms of a crystal.
    //!
    //! The image of an atom is the nearest atom of its species, counting every lattice translation.  It fails, with the reason, when an atom lands farther than \a tol from
    //! that atom, when two atoms land on one, or when \a ops is not a group, its action on the spin included.  Throws \c std::invalid_argument for an empty list,
    //! for a tolerance that is not positive, and when \a species and \a fractional differ in length.
    //!
    //! The atoms are given as above, and \a ops along the lattice vectors.
    static Detected Detect(const rmat3_t& A, const std::vector<int>& species, const std::vector<rvec3_t>& fractional, const std::vector<SymOp>& ops, double tol);
    //! \brief The same for a molecule: the positions (in bohr) and the operations are Cartesian, and there are no lattice translations.
    static Detected Detect(const std::vector<int>& species, const std::vector<rvec3_t>& positions, const std::vector<SymOp>& ops, double tol);

    //! \brief The Schoenflies symbol of the rotations and reflections: "C2v", "Td", "D∞h".  For a crystal, of its crystal class.
    //!
    //! A linear molecule's is that of the whole group, C∞v or D∞h.
    virtual std::string PointGroupName() const=0;
    //! \brief The whole group, with every lattice translation of a crystal and every turn about the axis of a linear molecule.
    //!
    //! \a tol says when two operations count as equal.  Throws when the operations are not a group to that tolerance, which one smaller than the tolerance of \c Detect can bring
    //! about in a crystal.
    virtual GroupPtr MakeGroup(const GroupTolerance& tol) const=0;
    //! \brief A linear molecule's symmetry with the turns by \f$2\pi/n\f$ about its axis, C_nv or D_nh, in place of the half turn.
    //!
    //! A mean over these is the mean over all turns for whatever varies as \f$\cos m\varphi\f$ about the axis with \f$|m|<n\f$.  Throws \c std::logic_error for any other structure,
    //! and for a subgroup.
    virtual StructureSymmetryPtr WithAxisOrder(int n) const=0;

    //! \brief The same operations on other atoms: the structure after a move or a strain.
    //!
    //! For a molecule \a A is not used.  Fails, and throws, as \c Detect does.
    virtual Detected At(const rmat3_t& A, const std::vector<int>& species, const std::vector<rvec3_t>& positions, double tol) const=0;
    //! \brief Does \a other have the same operations, in the same order, with the same action on the spin?  Every number must be equal.
    virtual bool SameOperations(const StructureSymmetry& other) const=0;

    //! \name Subgroups
    //! The operations keep their order.  Each subgroup is checked to be a group where it is made.
    //!@{
    //! \brief The operations that do not flip the spin.
    virtual StructureSymmetryPtr SpinPreserving() const=0;
    //! \brief The operations without a fractional translation, each rotation once.  A translation by a lattice vector counts as none.
    virtual StructureSymmetryPtr WithoutTranslation() const=0;
    //! \brief The operations that map the mesh of k points \f$(i+s)/N\f$ onto itself.  Throws \c std::logic_error for a molecule.
    //!
    //! A sum over the mesh has no more symmetry than this.
    virtual StructureSymmetryPtr KeepingKMesh(const ivec3_t& N, const rvec3_t& shift) const=0;
    //! \brief The subgroup of a crystal with the name \a name, one of \c IsSortingGroup, on the Cartesian axes \a z and \a x.
    //!
    //! It has the operations that do not flip the spin and whose rotation is one of the named group's, with every translation that they have.  Without a \a z the principal
    //! axis is (0,0,1).  Without an \a x the second axis is the first across \a z, of the Cartesian axes and the diagonals between two of them, that suits the lattice.
    //!
    //! Throws \c std::invalid_argument for another name, and \c std::logic_error for a molecule: there \ref SymmetrySortingGroup_usage "SortingGroup" has the answer.
    virtual Outcome<NamedSubgroup,NoSuchSubgroup> Named(std::string_view name, const std::optional<rvec3_t>& z={}, const std::optional<rvec3_t>& x={}) const=0;
    //! \brief The operations that do not flip the spin and whose rotation is one of \a group's, with every translation that they have.
    //!
    //! For a subgroup that was chosen on this structure before its atoms moved.  It fails, with the reason, when a rotation is missing.  The two must use the same lattice
    //! vectors, but for a strain.
    virtual Detected WithRotationsOf(const StructureSymmetry& group) const=0;
    //! \brief The operations with the numbers \a operations, in that order.
    //!
    //! For code that has measured which operations something keeps.  It fails, with the reason, when they are not a group.  Throws \c std::invalid_argument for an empty list, and
    //! for a number that is too large or is listed twice.
    virtual Detected Subgroup(const std::vector<size_t>& operations) const=0;
    //!@}

    //! \brief Is \a op one of the operations?  A lattice vector in the translation makes no difference; the action on the spin does.
    virtual bool Contains(const SymOp& op) const=0;

    //! \brief Sorts \a points into sets that the operations take into each other.
    //!
    //! The points are given as \c Detect received the atoms: along the lattice vectors for a crystal, where points that differ by whole numbers are the same, and in bohr
    //! for a molecule.  An image is the nearest point within \a tol, in the same units.
    //!
    //! It fails when an operation takes a point to a place where the set has none: the mean over the points that are there is not the mean over the group.  Throws
    //! \c std::invalid_argument for a tolerance that is not positive, and \c std::logic_error when points lie so close together that their images are mistaken for each other.
    virtual Outcome<std::shared_ptr<const SymmetryRelatedPoints>,PointsMissed> RelatedPoints(const std::vector<rvec3_t>& points, double tol) const=0;

    //! \brief The points and all their images, the weight of each point shared out equally over its images.
    //!
    //! Images that meet, within \a tol, become one point, and their weights add up.  So the weights keep their sum, and points that already have all their images stay as they
    //! are.  The points are given as for \c RelatedPoints; those of a crystal come back between 0 and 1.
    virtual WeightedPoints WithAllImages(const std::vector<rvec3_t>& points, const std::vector<double>& weights, double tol) const=0;

    //! \brief Which of a crystal's \a blocks of orbitals the operations take into each other, and with which matrices.
    //!
    //! Throws \c std::logic_error for a molecule.
    virtual std::shared_ptr<const SymmetryRelatedOrbitals> RelatedOrbitals(const std::vector<SymmetryRelatedOrbitals::Block>& blocks) const=0;

    //! \brief The pairs of a crystal's \a functions, those of one cell with those of all cells, sorted into sets that the operations take into each other.
    //!
    //! The operations that flip the spin, or take \a k to another point, are not used.  The centres are in bohr, and an image may be \a tol from its function.  Throws
    //! \c std::invalid_argument for a tolerance that is not positive or that is so close to the error of the centres that only some operations of a group pass, and \c std::logic_error
    //! for a molecule.
    virtual std::shared_ptr<const SymmetryRelatedPairs> RelatedPairs(const SeedList& functions, const rvec3_t& k=rvec3_t(0,0,0), double tol=1e-5) const=0;

    //! \brief Empty when every operation leaves the matrix \a M over \a functions as it is, to \a tol in each element.  Else which operation does not, and why.
    //!
    //! For a molecule, \a functions must know the operations without a translation, about the centre of the atoms.
    virtual std::string WhyChanged(const Representation<double>& functions, const rsmat_t& M, double tol) const=0;

    //! \brief The group that averages a density over these operations.
    virtual std::shared_ptr<const StarGroup> MakeStarGroup() const=0;
    //! \brief The group that averages the density matrices of the two spins over these operations.
    virtual std::shared_ptr<const SpinPairGroup> MakeSpinPairGroup() const=0;
    //! \brief The k points \f$(i+s)/N\f$ that these operations, those that flip the spin left out, and time reversal do not take into each other, with their weights.
    //!
    //! An operation that does not map the mesh onto itself is not used.  Throws \c std::logic_error for a molecule.
    virtual Lattice_3D::IBZMesh IrreducibleKPoints(const ivec3_t& N, const rvec3_t& shift) const=0;

protected:
    //! The operations as \c Detect found or received them.  For \c OperationsOf alone, whose one reader scripts/audit-operations-of names.
    virtual const std::vector<SymOp>& Operations() const=0;
    static  const std::vector<SymOp>& OperationsIn(const StructureSymmetry& s) {return s.Operations();}
};

} //namespace
