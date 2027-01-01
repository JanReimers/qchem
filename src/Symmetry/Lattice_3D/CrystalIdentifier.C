// File: Symmetry/Lattice_3D/CrystalIdentifier.C  THE FACE that identifies and standardizes a crystal (lane G 2026-12-11; the shape the user
// approved: "Make a common abs. interface so that 99% of our code has no idea whether it is using spglib or our own SG code (sort of like
// the MnD vs libCint Gaussian integral engines) ... Like libCint we don't [want] any low level C structs, void* and malloc/free stuff
// leaking into our main code.").
//
// Two implementations sit behind it.  spglib's adapter (Imp/SpglibIdentifier.C, the ONLY file that includes spglib.h; QCHEM_SPGLIB_PIN in
// the root CMakeLists) names the group and its standard setting; ours (Internal.SpaceGroup) gives the operations and refuses the
// standard setting by name until it can name the group (a Hall-symbol table) and reduce a lattice (Krivy-Gruber).  Their OVERLAP, the
// operations, is the test that compares them through this face on every material, as an integral engine is compared with libcint.  A
// client (the HPKOT band path, a policy that compares the two) sees only this face and our own value types.

//! \brief qchem.Symmetry.Lattice_3D.CrystalIdentifier: the face of a program that finds a crystal's operations and names its space group.
//! \ingroup qcSymmetry
//!
//! There are two: the library spglib, and our own search, which finds the operations but cannot name the group.  Each says
//! which it is, and gives its answer in the same types.
//!
//! \anchor SymmetryCrystalIdentifier_usage
//! \par Usage
//! \include Symmetry/examples/CrystalIdentifier.C
export module qchem.Symmetry.Lattice_3D.CrystalIdentifier;
import std.compat;
export import qchem.Types;                           // rvec3_t
export import qchem.Matrix3D;                        // the cells
export import qchem.Outcome;                         // a refusal with its reason
export import qchem.Symmetry.SymOp;

export namespace qchem::Symmetry::Lattice_3D
{

//! An atom of one cell: its kind (the atomic number, say) and its fractional position.
struct AtomSite
{
    int     species;
    rvec3_t f;
};

//! The cell and axes that the International Tables use for the crystal, which published tables refer to.
struct StandardSetting
{
    int                      number = 0;       //!< the space group's number, 1 to 230
    std::string              international;    //!< its symbol, "Fd-3m"
    char                     centring = 'P';   //!< one of P A C I F R
    //! \f$P\f$ with \f$(a_s\,b_s\,c_s)=(a\,b\,c)P^{-1}\f$: it takes fractional coordinates in the given cell to those in the standard one.
    Matrix3D<double>         transformation;
    Matrix3D<double>         conventional;     //!< the standard cell, made exactly symmetric, in its own axes; columns, bohr
};

//! \brief What was found.  The operations are always there; the standard cell only when the program can name the group.
struct CrystalIdentity
{
    std::vector<SymOp>             operations;      //!< in fractional coordinates of the given cell
    std::optional<StandardSetting> standard;
    std::string                    whyNoStandard;   //!< filled exactly when \c standard is empty
    //! The standard cell, or null with the reason in \a why.  Throws when neither is there, or both.
    const StandardSetting* RequireStandard(std::string& why) const;
};

//! Why nothing was found.
struct IdentifyRefusal
{
    enum class Why { NoSymmetryFound, NotALattice, NotImplemented };
    Why         why = Why::NoSymmetryFound;
    std::string details;   //!< one sentence, with what to do about it where something can be done
};

//! \brief A program that finds a crystal's operations.
class CrystalIdentifier
{
public:
    virtual ~CrystalIdentifier() = default;
    virtual std::string Name() const = 0;   //!< the program's name and version, for reports
    //! The columns of \a cell are the lattice vectors in bohr.  The moments of the atoms are ignored.  \a tolerance: how far an atom may miss its image, in bohr.
    virtual Outcome<CrystalIdentity, IdentifyRefusal> Identify(const Matrix3D<double>& cell, const std::vector<AtomSite>& atoms,
                                                               double tolerance) const = 0;
    //! The shortest and most nearly perpendicular vectors of a lattice (the Niggli cell), as columns.  A cell without any symmetry needs them.
    virtual Outcome<Matrix3D<double>, IdentifyRefusal> NiggliReduce(const Matrix3D<double>& lattice, double tolerance) const = 0;
};

//! The library spglib.
std::unique_ptr<CrystalIdentifier> MakeSpglibIdentifier();
//! Our own search.  It gives no standard cell, and refuses \c NiggliReduce.
std::unique_ptr<CrystalIdentifier> MakeOwnIdentifier();

//! \brief Do two answers hold the same operations?  \a tolerance is for the translations, in fractional units.
bool SameOperations(const CrystalIdentity& a, const CrystalIdentity& b, double tolerance);

} // namespace qchem::Symmetry::Lattice_3D
