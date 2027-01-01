// File: Symmetry/Lattice_3D/ListedOperations.C  The operations that a file lists for a crystal, as text.
//
// The file's reader (Structure/CrystalFiles) keeps the format and the atoms; what an operation is and does stays here (doc/SymmetryClientsPlan.md, case 15).

//! \brief qchem.Symmetry.Lattice_3D.ListedOperations: the symmetry operations that a file lists for its crystal.
//! \ingroup qcSymmetry
//!
//! A file from a database gives a few atoms, and operations such as "-x+y, -x, z+1/3" that make the others.  \c ListedOperations reads the operations.  It says where they take
//! an atom, whether they make the cell a multiple of a smaller one, and whether the crystal has the symmetry that the file claims.
//!
//! Operations that are found instead of listed belong to a \ref SymmetryStructureSymmetry_usage "StructureSymmetry".
//!
//! \anchor SymmetryListedOperations_usage
//! \par Usage
//! \include Symmetry/examples/ListedOperations.C
export module qchem.Symmetry.Lattice_3D.ListedOperations;
import std.compat;
export import qchem.Types;                           // rvec3_t, rmat3_t
export import qchem.Outcome;
export import qchem.Symmetry.StructureSymmetry;      // what the listed operations are compared with
import qchem.Symmetry.SymOp;

export namespace qchem::Symmetry::Lattice_3D
{

//! Listed rotations against those of a \c StructureSymmetry.  Operations that differ only in their translation count once.
struct RotationComparison
{
    size_t listed   = 0;       //!< how many the file lists
    size_t detected = 0;       //!< how many the crystal has
    bool   allFound = false;   //!< does the crystal have every one that is listed?
    bool   Agree() const {return allFound && listed==detected;}
};

//! \brief The operations that a file lists, in the axes of the file's cell.
//!
//! They are taken as they stand: nothing checks that they form a group.
class ListedOperations
{
public:
    //! \brief Reads operations in the notation of a CIF file, one string each: "x,y,z", "x,1/2+y,-z+1/2", "-X+Y, -X, Z+0.5".
    //!
    //! It fails, with the reason, for a text that is no such operation, for one that flattens the crystal (its matrix has a determinant other than 1 or -1), and when "x,y,z"
    //! is missing.
    static Outcome<ListedOperations,std::string> Read(const std::vector<std::string>& operations);

    //! \brief The places to which the operations take an atom at \a f, each once, with components in [0, 1).
    //!
    //! Images closer than \a tol, in bohr, are one place: the first of them.  The columns of \a A are the lattice vectors, in bohr.
    std::vector<rvec3_t> Places(const rvec3_t& f, const rmat3_t& A, double tol) const;

    //! \brief The translations by less than a lattice vector, with components in [0, 1).
    //!
    //! With \f$n\f$ of them the cell holds \f$n+1\f$ equal parts: three for a face-centred cell.  Empty when the cell is primitive.
    std::vector<rvec3_t> Centrings() const;

    //! \brief Does the crystal have the rotations that are listed?
    //!
    //! The columns of \a A are the lattice vectors of the file, in bohr.  \a crystal may use another cell of the same crystal, with the lattice vectors \a B, whose axes are
    //! not turned against those of \a A.
    RotationComparison CompareRotations(const rmat3_t& A, const StructureSymmetry& crystal, const rmat3_t& B) const;

private:
    explicit ListedOperations(std::vector<SymOp> ops) : itsOps(std::move(ops)) {}
    std::vector<SymOp> itsOps;
};

} // namespace
