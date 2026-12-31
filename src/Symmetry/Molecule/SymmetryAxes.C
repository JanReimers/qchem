// File: Symmetry/Molecule/SymmetryAxes.C  The three perpendicular axes of a molecule's group, sharpened on its atoms.
//
// WHY IT IS HERE (user 2026-12-29: "Why not ask qcSymmetry to do those operations?").  The mesh factory received a bare list of operations and worked the axes out of it again,
// in 230 lines, to turn its one angular rule into them.  doc/SymmetryClientsPlan.md, case 4.
module;
//! \brief qchem.Symmetry.Molecule.SymmetryAxes: three perpendicular axes on which every operation of a molecule's group only changes signs.
//! \ingroup qcSymmetry
//!
//! The groups that sort a molecule's orbitals (\ref SymmetryCharacterTable_usage "qchem.Symmetry.Molecule.CharacterTable") have three perpendicular axes such that every operation
//! keeps or reverses each of the coordinates along them.  A set of points that has the symmetry of a cube, turned into these axes, therefore has the molecule's symmetry too.
//!
//! \c SymmetryAxes::Detect gets the operations as a search for the group found them, exact only to that search's tolerance.  It takes the axes from the atoms again, so the axes
//! and the operations it gives back are as exact as the coordinates.
//!
//! \anchor SymmetryAxes_usage
//! \par Usage
//! \include Symmetry/examples/SymmetryAxes.C
export module qchem.Symmetry.Molecule.SymmetryAxes;
import std.compat;
export import qchem.Symmetry.Molecule.PointGroup;      // SymPoint, SymOp, Matrix3D
export import qchem.Symmetry.StructureSymmetry;
export import qchem.Outcome;

export namespace qchem::Symmetry::Molecule
{

//! \brief The axes of one molecule's group, and the group's operations as exact as the atoms give them.
//!
//! Operations are numbered in the order in which \c Detect received them.
class SymmetryAxes
{
public:
    using Detected=Outcome<SymmetryAxes,std::string>;
    //! \brief The axes of the group \a ops of the atoms \a pts.
    //!
    //! The operations are Cartesian, have no translation, and act about the centre of the atoms.  Fails, and says why, when some operation does more than change signs on
    //! three perpendicular axes (a turn by 120 or 90 degrees), or is no operation of a molecule.  How far the atoms are from the symmetry is for the caller to judge: \c LargestMiss.
    //!
    //! Throws \c std::invalid_argument for an empty list.
    //!
    //! An axis that no operation fixes is taken from x, y, z.  The axes are numbered and pointed so that each lies close to x, y, z: a molecule that is lined up with those
    //! gets exactly them.
    static Detected Detect(const std::vector<SymPoint>& pts, const std::vector<SymOp>& ops);

    //! \brief The axes of \a group on the atoms \a pts, which may have moved since the group was detected.
    //!
    //! Fails as above, and when an operation acts on the spin.
    static Detected Detect(const std::vector<SymPoint>& pts, const StructureSymmetry& group);

    //! The axes, as the columns of an orthogonal matrix.  They may be left-handed.
    const Matrix3D<double>& Axes() const [[clang::lifetimebound]] {return itsAxes;}
    //! Operation \a op on the coordinates along the axes: a diagonal matrix of 1 and -1.
    const Matrix3D<double>& Signs(size_t op) const [[clang::lifetimebound]] {return itsSigns.at(op);}
    //! The operations on Cartesian points: each has the translation that keeps the centre of the atoms in place.
    const std::vector<SymOp>& Ops() const [[clang::lifetimebound]] {return itsOps;}
    //! The group of these operations, with the atoms.
    const StructureSymmetryPtr& Symmetry() const [[clang::lifetimebound]] {return itsSymmetry;}
    //! The group before its operations were made exact: with the very matrices that \c Detect received.
    const StructureSymmetryPtr& AsGiven() const [[clang::lifetimebound]] {return itsGiven;}
    //! The largest distance, in bohr, between the image of an atom and the atom it should land on.
    double LargestMiss() const {return itsMiss;}

private:
    SymmetryAxes(const Matrix3D<double>& axes, std::vector<Matrix3D<double>> signs, std::vector<SymOp> ops, StructureSymmetryPtr symmetry, StructureSymmetryPtr given,
                 double miss);

    Matrix3D<double>              itsAxes;
    std::vector<Matrix3D<double>> itsSigns;
    std::vector<SymOp>            itsOps;
    StructureSymmetryPtr          itsSymmetry;
    StructureSymmetryPtr          itsGiven;
    double                        itsMiss;
};

} // namespace qchem::Symmetry::Molecule
