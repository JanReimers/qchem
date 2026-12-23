// File: Calculation/GeometryModel.C  THE MODEL of a potential energy surface: the setup's frozen recipe with the geometry as its degree of
//! \file Calculation/GeometryModel.C
//! \brief THE MODEL of a potential energy surface: the setup's frozen recipe with the geometry as its degree of freedom (V-PES-ISP, user
//! ruling 2026-12-16: "The Model, Hamiltonian, Driver distinctions looks like a well done separation of concerns").
//! \ingroup qchem
// freedom (V-PES-ISP, user ruling 2026-12-16: "The Model, Hamiltonian, Driver distinctions looks like a well done separation of concerns").
//
// The frame: a MODEL maps a geometry R to the point a static Hamiltonian is built on (the structure, the cell, the basis at R); whatever
// does not depend on R (the basis recipe, the pseudopotentials, the frozen sizing) it holds once.  The HAMILTONIAN is static at one R; a
// DRIVER (geometry optimisation, BOMD, Car-Parrinello) owns the sequence of R.  Design: the side-session note lane-b-pes-isp-DESIGN.md.
// Step 2a (lane B 2026-12-17) moved each kind's geometry code out of its session into its model, unchanged; the model builds the
// point only up to its geometry and basis -- the Hamiltonian build stays with the point's calculation (step 2b, with the BO driver).
export module qchem.GeometryModel;
import std.compat;
export import qchem.PotentialEnergySurface;   // PESGeometry (Reference's answer)

export namespace qchem
{

//! \brief THE MODEL'S KIND-NEUTRAL FACE: what a driver asks of a model without knowing its kind.  Data-free and abstract.  Each kind's
//! model adds its TYPED \c At (the solid's point, the molecule's point), which its own solver takes, so no handle is cast down (Q1 (b')).
class GeometryModel
{
public:
    virtual ~GeometryModel() = default;
    //! The reference geometry the setup was resolved at: its cell (a solid's), positions and atomic numbers.
    virtual PESGeometry Reference() const = 0;
    //! Whether a geometry may move the CELL as well as the atoms (design note §6: one geometry face plus this capability, not a second
    //! face): a solid whose setup states a strain allowance.  A molecule's never does.
    virtual bool FollowsCell() const = 0;
    //! The kind's word ("solid", "molecule"): a driver names its points and its refusals with it.
    virtual std::string Kind() const = 0;
    //! The report key the model's frozen sizing is filed under ("rasters", "mesh"): what each point's sizing decided.
    virtual std::string SizingKey() const = 0;
};

} //export namespace qchem
