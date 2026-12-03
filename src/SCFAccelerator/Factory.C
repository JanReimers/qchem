// File: SCFAccelerator/Factory.H  Create SCFAccelerators
module;
#include <nlohmann/json_fwd.hpp>
export module qchem.SCFAccelerator.Factory;
import std;
export import qchem.SCFAccelerator;

export namespace qchem::SCFAccelerators
{
    //! \c Null = no acceleration (plain damped iteration) -- a real policy for a run whose mixer does the
    //! work (NaF's pure damped Kerker), and the honest way to A/B an accelerator against none.
    //! \c Auto = the CALLER's policy picks (the solid facade pairs it with \c SCFParams::Mixing, see
    //! \c RunOptions::accelerator); the factories below never see it and throw if they do.
    enum class Type {DIIS,GDM,Ladder,Null,Auto};

    //! The molecular (\c double) front door.  Stringly-typed by history: the json keys came from test
    //! scaffolding.  The typed \c AcceleratorParams below is the pattern to prefer for new callers.
    SCFAccelerator* Factory(Type,const nlohmann::json& js);

    //=== The TYPED front door (every structure since V-FACADE-PARITY P0b-1, 2026-11-17) ===============
    //! \brief What a run's accelerator chain is made of.  NEUTRAL (OOD-SOLID-Cleanup G4 "Per-kind defaults", item 3; controller ruling
    //! 2026-12-03): no member holds a recipe.  Every knob is UNSTATED until a caller states it, and \c Factory REFUSES (throws, naming
    //! the knob) a chain that needs a knob nobody stated.  The recipes are POLICIES and live in the policy layer:
    //! \c qchem::SolidAcceleratorDefaults (the GPW production recipe) and \c qchem::MolecularAcceleratorDefaults (the molecule's and
    //! the atom's), both in \c qchem.SetupDecisions; a library test states its own.  Until 2026-12-03 the solid's recipe WAS this
    //! struct's member initializers, a policy hidden in a library (CLAUDE.md: "never inside a library").
    //!
    //! COMPOSES the public \c DIISParams / \c GDMParams / \c ScheduleSignal rather than restating their
    //! fields.  An earlier version flattened them into renamed scalars, which was a drift trap: a new knob
    //! on \c DIISParams would silently not reach this door.  If you are tuning DIIS, you are setting
    //! \c DIISParams -- there should be exactly one spelling of that.
    struct AcceleratorParams
    {
        std::optional<DIISParams> diis;          //!< DIIS (standalone, and the Ladder's first rung)
        std::optional<GDMParams>  gdm;           //!< standalone GDM
        std::optional<GDMParams>  ladderGdm;     //!< the Ladder's GDM rung
        std::optional<double>     ladderEThresh; //!< Ladder STALL trigger: energy still moving by more than this...
        std::optional<int>        ladderStall;   //!< ...for this many non-improving steps.
        std::optional<double>     ladderFloor;   //!< low backstop on the stall trigger.
        std::optional<double>     ladderSwitchAt;//!< TAIL trigger: hand off to GDM once the signal is below this.
        std::optional<ScheduleSignal> ladderSignal; //!< what the tail trigger reads: [F,D] (\c Error) or |dE/E| (\c EnergyChange)
        //! Ladder only: START on the GDM rung instead of DIIS -- a caller's FLAG, not a recipe (off unless set).  For a run whose seed is
        //! already at (or next to) the answer -- \c SolidCalculation::Restart sets it for its own stage -- where the DIIS rung's density
        //! mixing steps away before the first energy is read.  MEASURED (NaF, 2026-10-02): exact resume 9
        //! iterations from DIIS (first iterate 1.3e-4 Ha off) vs 2 from GDM (4e-10); coarse→fine grid 12 vs 2.
        //! kT = 0 only: the CALLER decides (a smeared stage seeded from an integer state hands GDM an idempotent D',
        //! so GDM would engage and never apply the smearing -- \c SolidCalculation::Restart sets it only at kT = 0).
        bool ladderStartOnGDM = false;
    };

    //! \brief Build the accelerator a solid run asks for -- the TYPED twin of the json door above.  Since
    //! the managers are scalar-agnostic (doc/RealComplexPlan.md §6) both doors return the same type; this
    //! one differs only in how the knobs arrive (typed options vs json).  It holds NO defaults: a knob the chosen \a Type needs and
    //! \a params leaves unstated is refused (\c std::invalid_argument naming it); \c Null needs none.
    SCFAccelerator* Factory(Type, const AcceleratorParams& params);
}

