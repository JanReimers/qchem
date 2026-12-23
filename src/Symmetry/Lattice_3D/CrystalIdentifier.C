// File: Symmetry/Lattice_3D/CrystalIdentifier.C  THE FACE that identifies and standardizes a crystal (lane G 2026-12-11; the shape the user
//! \file Symmetry/Lattice_3D/CrystalIdentifier.C
//! \brief THE FACE that identifies and standardizes a crystal (lane G 2026-12-11; the shape the user approved: "Make a common abs.
//! \ingroup qcSymmetry
// approved: "Make a common abs. interface so that 99% of our code has no idea whether it is using spglib or our own SG code (sort of like
// the MnD vs libCint Gaussian integral engines) ... Like libCint we don't [want] any low level C structs, void* and malloc/free stuff
// leaking into our main code.").
//
// Two implementations sit behind it.  spglib's adapter (Imp/SpglibIdentifier.C, the ONLY file that includes spglib.h; QCHEM_SPGLIB_PIN in
// the root CMakeLists) names the group and its standard setting; ours (SpaceGroup::DetectWithin) gives the operations and refuses the
// standard setting by name until it can name the group (a Hall-symbol table) and reduce a lattice (Krivy-Gruber).  Their OVERLAP, the
// operations, is the test that compares them through this face on every material, as an integral engine is compared with libcint.  A
// client (the HPKOT band path, a policy that compares the two) sees only this face and our own value types.
export module qchem.Symmetry.Lattice_3D.CrystalIdentifier;
import std.compat;
export import qchem.Types;                           // rvec3_t
export import qchem.Matrix3D;                        // the cells
export import qchem.Outcome;                         // a refusal with its reason
export import qchem.Symmetry.Lattice_3D.SpaceGroup;  // AtomSite, SpaceGroupOp

export namespace qchem::Symmetry::Lattice_3D
{

//! The crystal's STANDARD SETTING (International Tables): what a literature table (HPKOT, Setyawan-Curtarolo) is keyed on.
struct StandardSetting
{
    int                      number = 0;       //!< International number, 1..230
    int                      hallNumber = 0;   //!< 1..530
    std::string              international;    //!< short Hermann-Mauguin, "Fd-3m"
    std::string              hall;             //!< Hall symbol, "-F 4vw 2vw 3"
    char                     centring = 'P';   //!< of the standard setting: P A C I F R
    //! P with (a_s b_s c_s) = (a b c) P^{-1} (spglib's statement): P maps the input cell's fractional coordinates to the standard cell's.
    Matrix3D<double>         transformation;
    rvec3_t                  originShift{0,0,0};
    Matrix3D<double>         conventional;     //!< the standard conventional cell (COLUMNS, bohr), idealized, in its own Cartesian frame
    std::vector<std::string> wyckoff;          //!< one letter per input atom
};

//! What an identifier found, in our own value types.  The OPERATIONS always (the overlap every implementation gives); the standard
//! setting when the implementation can name the group.  INVARIANT: \c whyNoStandard is filled EXACTLY when \c standard is empty, so a
//! client reads why a table cannot be keyed (\c RequireStandard throws on a mismatch, a broken invariant no caller can act on).
struct CrystalIdentity
{
    std::vector<SpaceGroupOp>      operations;      //!< {W|tau} in the INPUT cell's fractional basis
    std::optional<StandardSetting> standard;
    std::string                    whyNoStandard;
    //! The standard setting, or nullptr with \a why set to \c whyNoStandard: THROWS on a broken invariant (both or neither filled).
    const StandardSetting* RequireStandard(std::string& why) const;
};

//! Why an identification failed at the tolerance.
struct IdentifyRefusal
{
    enum class Why { NoSymmetryFound, NotALattice, NotImplemented };
    Why         why = Why::NoSymmetryFound;
    std::string details;   //!< one sentence, with "-- To fix this, please ..." where the caller can act
};

//! THE FACE: identify and standardize a crystal.  Abstract, no data; the concrete identifier is chosen by a factory (concrete ctor,
//! factory burden) and handed the run's own symmetry tolerance.
class CrystalIdentifier
{
public:
    virtual ~CrystalIdentifier() = default;
    virtual std::string Name() const = 0;   //!< "spglib 2.8.0", "qchem SpaceGroup::DetectWithin"
    //! \a cell: COLUMNS a_i, bohr; \a atoms: species and fractional positions (spin ignored: the grey crystal); \a tolerance: bohr.
    virtual Outcome<CrystalIdentity, IdentifyRefusal> Identify(const Matrix3D<double>& cell, const std::vector<AtomSite>& atoms,
                                                               double tolerance) const = 0;
    //! The Niggli-reduced basis of the lattice \a lattice (COLUMNS): standardizing a TRICLINIC cell (HPKOT reduces its reciprocal cell).
    virtual Outcome<Matrix3D<double>, IdentifyRefusal> NiggliReduce(const Matrix3D<double>& lattice, double tolerance) const = 0;
};

//! spglib's identifier (the adapter: Imp/SpglibIdentifier.C, the only file that includes spglib.h).
std::unique_ptr<CrystalIdentifier> MakeSpglibIdentifier();
//! Ours: SpaceGroup::DetectWithin's operations; no standard setting ("no Hall-symbol table yet"); NiggliReduce refused (no Krivy-Gruber yet).
std::unique_ptr<CrystalIdentifier> MakeOwnIdentifier();

//! Do two identities hold the SAME operation set (W exactly, tau modulo the lattice within \a tolerance in fractional units)?  The
//! overlap test, for the gate that compares the implementations and the policy that refuses a disagreement.
bool SameOperations(const CrystalIdentity& a, const CrystalIdentity& b, double tolerance);

} // namespace qchem::Symmetry::Lattice_3D
