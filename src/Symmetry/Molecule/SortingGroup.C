// File: Symmetry/Molecule/SortingGroup.C  The group that sorts a molecule's functions into blocks.
//
// One class in place of AbelianGroup, its CharacterTable and BuildSALCs (user 2027-01-01, "Yes, build it": doc/SymmetryClientsPlan.md design 4).  The irreps and their names are
// worked out from the operations for any point group.  Detect offers the eight without degenerate levels; Stated also takes the molecule's whole group (R3, user 2027-01-01,
// "Yes build R3": doc/SymmetryGroupTheory.md part F).

//! \brief qchem.Symmetry.Molecule.SortingGroup: the group that sorts a molecule's functions into blocks, one per irrep.
//! \ingroup qcSymmetry
//!
//! \c Detect takes the largest suitable group of a molecule, and \c Stated one that the caller names.  \c Sort then combines the functions of a basis so that each belongs to one
//! irrep.  The matrix of any operator with the molecule's symmetry falls into one block per irrep: see \ref SymmetryIrrepBlocks_usage "IrrepBlocks".
//!
//! \c Detect takes only groups whose operations are their own inverse: D2h and its subgroups.  None of their irreps has more than one partner.  \c Stated takes those and the
//! molecule's whole group, whatever it is; then an irrep can have up to five partners.  The groups between the two are refused.
//!
//! The group of a linear molecule is infinite.  It is sorted by a part of it that turns by \f$2\pi/n\f$, with \f$n>2l\f$ for the highest \f$l\f$ of the functions: such functions,
//! and the products of two of them, cannot tell that part from the whole.  Its irreps have their usual names: \f$\Sigma_g^+\f$ is "Σg+", \f$\Pi_u\f$ is "Πu".
//!
//! \anchor SymmetrySortingGroup_usage
//! \par Usage
//! \include Symmetry/examples/SortingGroup.C
export module qchem.Symmetry.Molecule.SortingGroup;
import std.compat;
export import qchem.Symmetry.IrrepBlocks;
export import qchem.Symmetry.StructureSymmetry;
export import qchem.Symmetry.Molecule.OperationRep;   // AoLMultiplet
export import qchem.Symmetry.Representation;          // Stabiliser
export import qchem.Outcome;

export namespace qchem::Symmetry::Molecule
{

//! Is \a name one of the groups that can sort functions: C1, Cs, Ci, C2, C2v, C2h, D2 or D2h?
bool IsSortingGroup(std::string_view name);

//! A rotation or reflection with its name: E, C2z, i, sxy for a mirror in the xy plane, sh for the one mirror of Cs and C2h.
struct NamedOperation
{
    std::string name;
    rmat3_t     W;
};
//! \brief The operations of the group \a name with its principal axis along \a z and the second one along the part of \a x perpendicular to it.
//!
//! They are Cartesian, and exactly a group, however far \a x is from perpendicular.  Whether they are symmetries of anything is for the caller to check.  Throws
//! \c std::invalid_argument for a name that \c IsSortingGroup does not know.
std::vector<NamedOperation> OperationsOnAxes(std::string_view name, const rvec3_t& z, const rvec3_t& x);

//! An irrep by its usual name, and how many partners it has: the number of equal levels that it gives.
struct IrrepName
{
    std::string name;
    size_t      partners=1;
    //! \brief The levels come in equal pairs within the one block: a pair of complex-conjugate irreps, E of C3 for example.
    //!
    //! Real functions cannot tell the two apart, so they share a block, and the irrep has one partner.
    bool        equalPairs=false;
};
//! Every irrep of the group \a name, in the order of the usual tables.  Throws \c std::invalid_argument for a name that \c IsSortingGroup does not know.
std::vector<IrrepName> IrrepsOf(std::string_view name);

//! \brief A group asked for by name, and optionally its axes: \a z the principal one, \a x the second.
//!
//! They are Cartesian directions of any length.  An axis that is not given is taken from the atoms.
struct StatedGroup
{
    std::string            name;
    std::optional<rvec3_t> z, x;
    std::optional<int>     highestL={};   //!< of the functions to sort: needed for the whole group of a linear molecule, and only there
};

//! \brief The group that sorts the functions of one molecule.
//!
//! Its operations act about the centre of the atoms.  They are exactly a group, whatever the rounding of the coordinates, and each takes every atom to within the tolerance of
//! one of its species.  The atoms are given by a number each, of which only equality counts, and their Cartesian positions in bohr.
class SortingGroup
{
public:
    using Detected=Outcome<SortingGroup,std::string>;
    //! \brief The largest of the groups that the atoms have within \a tol: C2v before D2 before C2h, and Cs before C2 before Ci.
    //!
    //! Throws \c std::invalid_argument when the two lists differ in length.
    static SortingGroup Detect(const std::vector<int>& species, const std::vector<rvec3_t>& positions, double tol);
    //! \brief The group \a stated on these atoms, or why it is none of theirs: an unknown name, axes that are not perpendicular, or an operation that does not hold.
    //!
    //! The name is one of \c IsSortingGroup, or that of the molecule's whole group.  "Cinfv" and "Dinfh" stand for "C∞v" and "D∞h".
    //!
    //! An axis that is not given is the group's axis of highest order; the second is a two-fold axis across it, or else lies in a mirror plane.  Where there are several, the one
    //! with the most atoms on it is taken: that decides which irrep is B1 and which B2.
    static Detected     Stated(const StatedGroup& stated, const std::vector<int>& species, const std::vector<rvec3_t>& positions, double tol);

    //! The Schoenflies symbol, "C2v"; "D∞h" for a linear molecule's whole group.
    const std::string& Name() const [[clang::lifetimebound]] {return itsName;}
    //! For a linear molecule's whole group, the \f$n\f$ of the turns by \f$2\pi/n\f$ that stand for it; otherwise empty.
    const std::optional<int>& TurnsOfALine() const [[clang::lifetimebound]] {return itsTurns;}
    //! Every irrep of the group, as \c IrrepsOf gives them, whether or not a basis has functions in it.
    const std::vector<IrrepName>& Irreps() const [[clang::lifetimebound]] {return itsIrreps;}
    rvec3_t AxisZ() const {return itsZ;}   //!< the principal axis, a unit vector
    rvec3_t AxisX() const {return itsX;}   //!< the second axis, a unit vector perpendicular to it
    //! What the group does to the atoms.
    const StructureSymmetryPtr& Symmetry() const [[clang::lifetimebound]] {return itsSymmetry;}

    //! \brief The functions \a lMultiplets, sorted: block \f$i\f$ belongs to irrep \f$i\f$ of \c Irreps, and has no columns when no function does.
    //!
    //! Throws when an operation takes a set of functions to a place where there is no equal one, and for an \f$l\f$ above the one that the group of a linear molecule was made for.
    IrrepBlocks<double> Sort(const std::vector<AoLMultiplet>& lMultiplets) const;
    //! The operations that leave the matrices of a block as they are: this group's.
    const Stabiliser& KeepsTheBlocks() const [[clang::lifetimebound]] {return itsStabiliser;}

private:
    SortingGroup(std::string_view name, const rvec3_t& z, const rvec3_t& x, const rvec3_t& centre, double tol, StructureSymmetryPtr symmetry, std::optional<int> turns={});
    //! The whole group of the molecule, which \a whole is.
    static Detected Whole(const StatedGroup& stated, const StructureSymmetryPtr& whole, const std::vector<int>& species, const std::vector<rvec3_t>& positions, double tol);

    std::string                        itsName;
    std::vector<IrrepName>             itsIrreps;
    std::vector<IrrepMatrices<double>> itsMatrices;   //!< one per irrep
    rvec3_t                            itsZ, itsX, itsCentre;
    double                             itsTol;
    std::optional<int>                 itsTurns;
    StructureSymmetryPtr               itsSymmetry;
    Stabiliser                         itsStabiliser;
};

} //namespace
