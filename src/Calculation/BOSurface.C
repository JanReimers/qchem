// File: Calculation/BOSurface.C  THE BORN-OPPENHEIMER DRIVER: one loop over a sequence of geometries, for every kind (V-PES-ISP step 3.5).
//! \file Calculation/BOSurface.C
//! \brief THE BORN-OPPENHEIMER DRIVER: one loop over a sequence of geometries, for every kind (V-PES-ISP step 3.5).
//! \ingroup qchem
//
// The user's frame (2026-12-16): a MODEL maps R to the point a static Hamiltonian is built on; the static HAMILTONIAN answers E, dE/dD and
// the fixed-D forces and stress; a DRIVER owns the sequence of R.  This is the Born-Oppenheimer driver: each ConvergeAt converges the
// electrons at the asked R, seeded from the previous point's density.  Written ONCE (controller 2026-12-17, shape (a)): the template
// supplies only TYPES -- the model's typed point and the kind's calculation (so Current() stays typed, with no cast) -- and the body uses
// only kind-neutral faces: the model's (Reference, CheckGeometry, At, the frozen sizing) and CalculationImp's point faces (MissingdE_dR,
// MissingdE_dε, ConvergeFrom, MakeGeometryCarry, MakeForces, MakeStress).  A per-kind need is a face on the model, never a branch here.
// The body lives in Imp/BOSurface.C, explicitly instantiated for the solid and the molecule (a closed set).
export module qchem.BOSurface;
import std.compat;
export import qchem.PotentialEnergySurface;   // PotentialEnergySurfaceImp (the face the driver implements), PESPoint, PESFailure
export import qchem.Calculation;              // SCFStage, CalculationImp::GeometryCarry

export namespace qchem
{

//! \brief THE BORN-OPPENHEIMER SURFACE over \a Model's geometries, each point a \a Calc converged at R (V-PES-ISP step 3.5).
//!
//! WHAT A POINT DOES, in order: checks the geometry (the model THROWS on a wiring defect); refuses stress on a geometry with no cell;
//! refuses forces (stress) the HELD point's Hamiltonian names a missing gradient for, before anything is built; answers the held point's own
//! geometry from it (no build, no SCF); otherwise asks the model for the point at R (\c PESFailure on a refusal: a cell outside the
//! allowance, a basis out of its conditioning window), takes the held point's carry and releases it, builds the new point UP TO ITS
//! HAMILTONIAN (\c Calc::MakePoint), refuses a missing gradient there (the first point's question: no SCF is spent), converges it
//! (\c ConvergeFrom: cold on the whole schedule, carried on its last stage), freezes the model's sizing at the first converged point, and
//! carries -dE/dR and the stress when asked.  Each point is timed in a window of its own, written one level into the caller's row.
template <class Model, class Calc> class tBOSurface : public virtual PotentialEnergySurfaceImp
{
public:
    using Observer = typename Calc::Observer;
    ~tBOSurface();
    PESGeometry Reference() const override;
    Outcome<PESPoint, PESFailure> ConvergeAt(const std::optional<rmat3d_t>& cell, const std::vector<rvec3_t>& R,
                                             const PESRequest& want = {}) override;
    //! The current point (the last \c ConvergeAt's), for a caller that wants its rich answers; null before the first.  Replaced by the next.
    const Calc* Current() const {return itsHeld ? itsHeld->calc.get() : nullptr;}
    //! How the LAST point's sizing was decided: "piloted" (its own pilot ran) or "frozen" (it sampled on the first point's).  Empty before
    //! any point.  For a driver's history (lane H, relax item 5: what each point paid).
    const std::string& LastPointSizing() const [[clang::lifetimebound]] {return itsLastSizing;}
protected:
    //! \a schedule: the first point runs all of it from the setup's seed, every later point its FINAL stage from the carried density.
    //! THROWS on an empty schedule or no model.
    tBOSurface(std::unique_ptr<Model> model, std::vector<SCFStage> schedule, Observer onIteration);
    //! \brief THE RUN THAT ALREADY CONVERGED is the first point (the deck's relax, lane A 2026-12-02): \a converged, run at the model's
    //! reference geometry, is held as if a first \c ConvergeAt had built it, and its SIZED setup becomes the model's.  THROWS when it has
    //! no converged result (it would seed nothing).
    void AdoptConverged(std::unique_ptr<Calc> converged);
    const Model& GetModel() const [[clang::lifetimebound]] {return *itsModel;}
private:
    struct Held
    {
        std::unique_ptr<Calc>   calc;
        std::optional<rmat3d_t> A;   //!< the geometry this point was converged at (cell columns, bohr; none for a molecule) ...
        std::vector<rvec3_t>    R;   //!< ... and its positions: a ConvergeAt asking for exactly these is answered from it
    };
    std::unique_ptr<Model>    itsModel;
    std::vector<SCFStage>     itsSchedule;
    Observer                  itsObserver;
    std::unique_ptr<Held>     itsHeld;
    size_t                    itsPointsRun=0;   //!< points this surface converged: the timing breakdown's point index
    std::string               itsLastSizing;    //!< \c LastPointSizing
};

} //export namespace qchem
