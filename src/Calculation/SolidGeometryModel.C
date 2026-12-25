// File: Calculation/SolidGeometryModel.C  THE SOLID'S MODEL: one fixed SolidSetup with the atoms (and, within the setup's strain
//! \file Calculation/SolidGeometryModel.C
//! \brief THE SOLID'S MODEL: one fixed SolidSetup with the atoms (and, within the setup's strain allowance, the cell) as its degrees of
//! freedom.
//! \ingroup qchem
// allowance, the cell) as its degrees of freedom.  V-PES-ISP step 2a (lane B 2026-12-17): the geometry half of SolidSession, moved
// here unchanged (the geometry-client re-bind, the meshSymmetric refusal, the cell-following rule, the imposed-group check, the basis
// at R and its re-vet, the frozen raster sizing).  The session keeps the SCF, the carry, the held point and the forces preflight.
export module qchem.SolidGeometryModel;
import std.compat;
export import qchem.GeometryModel;   // GeometryModel (the face), PESGeometry, PESFailure
export import qchem.SolidSetup;      // SolidSetup (what the model holds)
import qchem.Lattice_3D;             // Lattice_3D, UnitCell (a point's lattice and cell)
import qchem.Structure;              // Structure (a point's atoms)
import qchem.BasisSet;               // Real_BS (a point's molecular basis)
import qchem.SCFState;               // CarryRule (how a carried density reaches a point's basis)

export namespace qchem
{

//! \brief ONE GEOMETRY POINT of a solid, as the model makes it: the lattice at the followed cell, the structure its molecular basis is
//! built over, and that basis.  The point's calculation is built on these (\c SolidCalculation::MakePoint).
struct SolidGeometryPoint
{
    UnitCell                                 cell;        //!< the followed cell: the reference's, or a strained one on the reference's sizing box
    Lattice_3D                               lattice;     //!< the setup's lattice at \c cell
    std::shared_ptr<const Structure>         structure;   //!< \c lattice's structure: the atoms the basis is built over
    std::shared_ptr<const BasisSet::Real_BS> mol;         //!< the basis at these positions (the setup's own at the reference)
    bool                                     moved=false; //!< the atoms or the cell left the reference
};

//! \brief THE SOLID MODEL: the setup's frozen recipe with R (and, within \c cellStrainAllowance, the cell) as its degrees of freedom.
//!
//! WHAT A GEOMETRY REFUSES (a \c PESFailure): a moved cell on a setup with no strain allowance, or one stretched beyond it
//! (\c CellChange); a basis that at these positions would lose functions in the ortho step its trim was decided to avoid
//! (\c BasisConditioning, checked when the setup states an \c orthoTol).  What THROWS (a wiring defect no driver can act on): the wrong
//! number of positions, no cell, positions that break the setup's IMPOSED group (ruling Q4), moved atoms on a setup resolved from a
//! pre-built basis (no recipe to remake it with).
class SolidGeometryModel : public virtual GeometryModel
{
public:
    //! THROWS on a free Gaussian setup resolved with \c quadratureMeshSymmetric (the XC mesh would follow the group detected at each
    //! geometry and switch along a path).  The setup is re-bound for a GEOMETRY client (its points consume matrix elements).
    //! \a carry: how a carried density reaches each new point's basis (\c tDM_CD::MoveOnto; AO coefficients by default).
    explicit SolidGeometryModel(std::shared_ptr<const SolidSetup> setup, CarryRule carry=CarryRule::AO);
    using Point = SolidGeometryPoint;   //!< what \c At answers: the driver's typed point
    PESGeometry Reference()   const override;
    bool        FollowsCell() const override;
    std::string Kind()        const override {return "solid";}
    std::string SizingKey()   const override {return "rasters";}
    //! How a carried density reaches a new point's basis (the point applies it, \c tDM_CD::MoveOnto): one rule per model, as the molecule's.
    CarryRule   DensityCarry() const {return itsCarry;}
    //! THROWS when \a R has not one position per atom, or \a cell is empty (a solid's geometry has a cell).  The driver checks these
    //! before it spends anything on a point (its own preflight, its held point); \c At checks them again.
    void CheckGeometry(const std::optional<rmat3d_t>& cell, const std::vector<rvec3_t>& R) const;
    //! The point at (\a cell, \a R): the cell under the frozen rule (\c FollowCell), the imposed group kept, the basis at R.
    Outcome<SolidGeometryPoint, PESFailure> At(const std::optional<rmat3d_t>& cell, const std::vector<rvec3_t>& R) const;
    //! \brief The setup every point is built on: the geometry-client one, its raster sizing frozen once a point's pilot settled it.
    //! WHY A Get: the point's calculation is built FROM it (\c SolidCalculation::MakePoint reads the setup), and the driver's report
    //! names the run by its label; the model owns it because the frozen sizing is part of the model (design note §4 D4).
    const std::shared_ptr<const SolidSetup>& Setup() const [[clang::lifetimebound]] {return itsSetup;}
    //! Whether every later point samples on rasters a first point's pilot already settled.
    bool SizingFrozen() const {return itsSetup->rastersResolved;}
    //! \brief THE SIZING FREEZE (C2 step 3): adopt \a sized, the first converged point's setup with its rasters settled, so every later
    //! point samples on them (a raster re-sized per point would make the surface jump).  Once: a no-op when the sizing is frozen.
    void AdoptSizing(std::shared_ptr<const SolidSetup> sized);
private:
    std::shared_ptr<const SolidSetup> itsSetup;
    CarryRule                         itsCarry;
};

} //export namespace qchem
