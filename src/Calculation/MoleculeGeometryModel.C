// File: Calculation/MoleculeGeometryModel.C  THE MOLECULE'S MODEL: one fixed MoleculeSetup with the atoms as its degrees of freedom.
// V-PES-ISP step 2a (lane B 2026-12-17): the geometry half of MoleculeSession, moved here unchanged (the point at R through the setup's
// typed point builder, the imposed abelian group's check, the frozen mesh sizing).  The session keeps the SCF, the carry and the forces
// preflight.
export module qchem.MoleculeGeometryModel;
import std.compat;
export import qchem.GeometryModel;   // GeometryModel (the face), PESGeometry
export import qchem.MoleculeSetup;   // MoleculeSetup (what the model holds) and its Point (what At answers)

export namespace qchem
{

//! \brief THE MOLECULE MODEL: the setup with R as its degree of freedom; a molecule has no cell.
//!
//! What THROWS (a wiring defect no driver can act on): a cell, the wrong number of positions, positions that change the abelian point
//! group the SALC blocks are built on when the setup imposes one (ruling Q4).  The molecular basis is neither trimmed nor given an ortho
//! tolerance by this facade, so a geometry has no conditioning window to leave (Q3 is solid-only today).
class MoleculeGeometryModel : public virtual GeometryModel
{
public:
    explicit MoleculeGeometryModel(std::shared_ptr<const MoleculeSetup> setup);
    PESGeometry Reference()   const override;
    bool        FollowsCell() const override {return false;}
    //! THROWS when \a cell is given or \a R has not one position per atom: the driver checks these before it spends anything on a point.
    void CheckGeometry(const std::optional<rmat3d_t>& cell, const std::vector<rvec3_t>& R) const;
    //! The point at \a R (\c MoleculeSetup::MakePoint: the moved structure and the mesh maker over it), its imposed group kept.
    MoleculeSetup::Point At(const std::optional<rmat3d_t>& cell, const std::vector<rvec3_t>& R) const;
    //! \brief The setup every point is built on, its mesh sizing frozen once a point's pilot settled it.  WHY A Get: the point's
    //! calculation is built FROM it, and the driver's report names the run by its label.
    const std::shared_ptr<const MoleculeSetup>& Setup() const [[clang::lifetimebound]] {return itsSetup;}
    //! \brief THE SIZING FREEZE (§2 rule 4): adopt \a sized, the converged point's setup with its mesh frozen, so every later point steps
    //! on it.  The molecule's rule adopts it at EVERY point (a no-op once the mesh is resolved: design note §8 (b)); D3 (ii) makes it once.
    void AdoptSizing(std::shared_ptr<const MoleculeSetup> sized) {itsSetup=std::move(sized);}
private:
    std::shared_ptr<const MoleculeSetup> itsSetup;
};

} //export namespace qchem
