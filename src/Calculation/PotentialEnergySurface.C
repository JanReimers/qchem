// File: Calculation/PotentialEnergySurface.C
//! \file Calculation/PotentialEnergySurface.C
//! \brief qchem::PotentialEnergySurface -- what a geometry optimizer (or an MD / NEB / phonon driver) consumes: the energy, and later its
//! gradient, at positions IT chooses, many times, over ONE fixed run setup (doc/CalcNetworkReview.md §3.1, ruling Q2).
//! \ingroup qchem
//
// qchem::PotentialEnergySurface -- what a geometry optimizer (or an MD / NEB / phonon driver) consumes: the energy, and later
// its gradient, at positions IT chooses, many times, over ONE fixed run setup (doc/CalcNetworkReview.md §3.1, ruling Q2).
// Implemented for molecules (MoleculeSession, qchem.MoleculeCalculation) and for solids (SolidSession, qchem.SolidCalculation): the
// first client that must drive both through one door.
export module qchem.PotentialEnergySurface;
import std.compat;

export import qchem.Outcome;     // Outcome<T,E>
export import qchem.Types;       // rvec3_t, rmat3d_t
export import qchem.SCFFailure;  // the SCF's own failure, carried by Why::SCF
export import qchem.RunControl;  // RunControl: PotentialEnergySurfaceImp::Control's parameter, so re-exported

export namespace qchem
{

//! \brief A GEOMETRY on the surface: what \c Reference() returns and what \c ConvergeAt is given back, in the same units.
struct PESGeometry
{
    //! The CELL: lattice vectors a1, a2, a3 as the COLUMNS of a 3x3 matrix, in BOHR -- the \c UnitCell's own cell matrix
    //! (\c GetCellMatrix).  EMPTY for a molecule.
    std::optional<rmat3d_t> cell;
    std::vector<rvec3_t>    R;   //!< atom positions, CARTESIAN, in BOHR, one per atom in the reference's order
    std::vector<int>        Z;   //!< the atomic number of each atom, in that order (fixed by the setup: a driver reads, never sets, it)
};

//! What a point is asked for besides the energy.  \c stress is the variable-cell seam: the model surfaces supply it; no DFT session does
//! yet (a request refuses with \c NoGradient, doc/Records/CellHalf_Design.md §4).
struct PESRequest
{
    bool forces = false;
    bool stress = false;
};

//! One converged point: a VALUE, so a driver can keep a history of them.
struct PESPoint
{
    double                              energy = 0.0;   //!< total energy, Ha
    std::optional<std::vector<rvec3_t>> forces;         //!< −dE/dR, Ha/bohr, in the reference's atom order -- present iff requested and supported
    //! THE STRESS, Ha/bohr³: σ = (1/Ω) ∂E/∂ε, the derivative under a homogeneous strain R → (1+ε)R, A → (1+ε)A of the CURRENT cell
    //! (the fractional coordinates held), symmetric.  The SIGN: tensile positive, so the pressure is P = −tr σ / 3 (QE and CP2K
    //! print P, and QE's "total stress" is −σ).  Present iff requested and supported; a solid's only.
    std::optional<rmat3d_t>             stress;
    size_t                              iterations = 0; //!< the point's SCF iterations, so a driver can see the carried seed working
};

//! WHY a point produced no energy -- a legitimate outcome the driver must act on (stop, back-track, or ask the user for a new
//! setup), never a crash.  A request that is a PROGRAMMING error (the wrong number of positions) throws instead -- and so does a
//! geometry that breaks an imposed setup's group (lane H, 2026-11-09; OpenWork §2 geometry row): the drivers that move atoms off
//! the group (finite-difference forces, phonons, NEB, the level-2 symmetry probe) run a setup at the lower group, and the level-1
//! optimizer steps through a map that keeps R on the group by construction (\c WyckoffMap, \c CartesianMap given the ops), so an
//! off-group R reaching an imposed session is a wiring defect no driver can act on, not a point to back-track from.
struct PESFailure
{
    enum class Why
    {
        SCF,                 //!< the point's SCF did not converge (details: the SCF's own failure)
        BasisConditioning,   //!< at these positions the frozen basis leaves the conditioning window it was trimmed in (ruling Q3)
        CellChange,          //!< a solid's cell differs from the setup's: the basis and grids cannot follow a cell yet (variable cell)
        NoGradient           //!< forces or stress were asked of a setup whose terms cannot supply them yet
    };
    Why         why = Why::SCF;
    std::string details;
    //! The point's SCF failure itself, when \c why is \c SCF (its \c why, iterations and last-iterate energy, for a driver that
    //! retries with another recipe); empty for the setup refusals.
    std::optional<SCFFailure> scf;
};

//! \brief The energy surface of one fixed run setup, sampled at positions the caller chooses.
//!
//! Data-free and abstract (CLAUDE.md design rule).  An implementer is a SESSION: it owns the current geometry point and the
//! density it carries to the next one, and nothing it does changes the setup -- the basis recipe (its trim frozen), the grids,
//! the pseudopotential set, the imposed group and the +U manifolds are the same at every point.
class PotentialEnergySurface
{
public:
    virtual ~PotentialEnergySurface() = default;
    //! The REFERENCE geometry the setup was resolved at: its cell (a solid's) and positions, units as \c PESGeometry says.
    virtual PESGeometry Reference() const = 0;
    //! \brief Converge at the geometry (\a cell, \a R), seeded from the LAST converged density carried onto it.  Non-const: it
    //! advances the surface's state.
    //! \param cell  lattice vectors as the COLUMNS of a 3x3 matrix, in BOHR; EMPTY for a molecule.  A molecule given a cell, or a
    //!               solid given none, is a broken invariant (throws); a solid's cell that moved is \c PESFailure::CellChange today.
    //! \param R     atom positions, CARTESIAN, in BOHR, \c Reference()'s atom order.  THROWS unless one per atom, and THROWS when an
//!               imposed setup's group does not survive them (a lower group is a NEW setup, ruling Q4).
    //! \param want  what the caller needs at this point beside the energy (\c PESRequest).
    virtual Outcome<PESPoint, PESFailure> ConvergeAt(const std::optional<rmat3d_t>& cell, const std::vector<rvec3_t>& R,
                                                     const PESRequest& want = {}) = 0;
};

//! \brief THE STATE EVERY SESSION HOLDS FOR ALL ITS POINTS (OOD-SOLID V-CALC-IMP, the sessions' run control; the same pattern as
//! \c CalculationImp under \c Calculation): the face above stays data-free, and \c MoleculeSession / \c SolidSession keep only what is
//! their own.  Its one tenant is the run control: the session holds it from before its first point and hands it to every point it
//! builds, before that point's SCF polls it.
class PotentialEnergySurfaceImp : public virtual PotentialEnergySurface
{
public:
    //! THE RUN CONTROL every point of this session polls (qchem.RunControl; lane G 2026-12-12, OpenWork "Run control" remainder 2),
    //! handed to each point before its SCF.  A stopped point fails its \c ConvergeAt (\c SCFFailure::StoppedByUser), which ends a
    //! relaxation there.  Null (none handed) = the process's write-once default, as for any calculation.
    void Control(std::shared_ptr<RunControl> control) {itsControl=std::move(control);}
protected:
    //! The control a session hands to the point it builds (\c Control's, or an adopted run's).
    const std::shared_ptr<RunControl>& GetControl() const [[clang::lifetimebound]] {return itsControl;}
private:
    std::shared_ptr<RunControl> itsControl;   //!< see \c Control
};

} // namespace qchem
