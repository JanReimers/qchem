// File: Symmetry/Internal/Generator.C  One operation, or one whole family of them, as groups compare them.
//
// Design: lane H's Group-face note (2026-11-19), with the face in Symmetry/Group.C.

//! \brief qchem.Symmetry.Internal.Generator: one operation or a whole family of them, which is what one group asks another about.
//! \ingroup qcSymmetry
//!
//! Code outside this library asks \c Group::Contains about another group instead (\ref SymmetryGroup_usage "qchem.Symmetry.Group").
export module qchem.Symmetry.Internal.Generator;
import std.compat;
export import qchem.Symmetry.SymOp;               // SymOp {W|tau, sigma}, read here in the CARTESIAN frame

export namespace qchem::Symmetry
{

//! \brief The rotations of the spin: all of them (\c SU2, one channel), or those about one axis (\c U1, two channels).
struct SpinRotationGroup
{
    enum class Kind { SU2, U1 };
    Kind    kind;
    rvec3_t axis;    //!< the quantization axis (U1 only)
};

//! \brief Something a group may contain: one operation, or a whole family such as all rotations about a point.
//!
//! A family is exact: it is stored as what it is, never as a sample of its operations.  Exactly one kind is held, and reading another throws.
class Generator
{
public:
    enum class Kind { Op, Translations, FullRotations, AxialRotations, SpinRotations };

    //! A discrete Cartesian op {R|t, σ}: r -> R r + t, R orthogonal.
    static Generator Op            (const SymOp& g);
    //! T(L): every lattice translation; \a A's COLUMNS are the lattice vectors (a.u.), full rank.
    static Generator Translations  (const Matrix3D<double>& A);
    //! O(3)_c: every orthogonal op (proper AND improper) that fixes the point \a c.
    static Generator FullRotations (const rvec3_t& c);
    //! SO(2) about the line through \a c along \a n: every proper rotation about that axis.  \a n need not be normalized.
    static Generator AxialRotations(const rvec3_t& c, const rvec3_t& n);
    //! Rotations of the spin.
    static Generator SpinRotations (const SpinRotationGroup& s);

    Kind GetKind() const {return itsKind;}
    // Typed accessors (the realizations' reads): each THROWS unless its realization is the populated one.
    SymOp                    GetOp          () const;
    Matrix3D<double>         GetLattice     () const;   //!< Translations
    rvec3_t                  GetCentre      () const;   //!< FullRotations, AxialRotations
    rvec3_t                  GetAxis        () const;   //!< AxialRotations (unit)
    const SpinRotationGroup& GetSpinGroup   () const;   //!< SpinRotations

private:
    explicit Generator(Kind k) : itsKind(k) {}
    Kind                             itsKind;
    std::optional<SymOp>             itsOp;
    std::optional<Matrix3D<double>>  itsLattice;
    std::optional<rvec3_t>           itsCentre;
    std::optional<rvec3_t>           itsAxis;
    std::optional<SpinRotationGroup> itsSpin;
};

} //namespace
