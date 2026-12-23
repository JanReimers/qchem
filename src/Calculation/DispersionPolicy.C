// File: Calculation/DispersionPolicy.C  WHICH dispersion correction a run adds, with WHICH parameters: a policy of the policy layer
//! \file Calculation/DispersionPolicy.C
//! \brief WHICH dispersion correction a run adds, with WHICH parameters: a policy of the policy layer (OpenWork §2 D3 row; user ruling
//! 2026-12-02 "start by linking simple-dftd3"; controller addendum: "D3(BJ)" is TWO-BODY, s9 = 0 stated explicitly, "D3(BJ)-ATM" the expert
//! three-body option).
//! \ingroup qchem
// (OpenWork §2 D3 row; user ruling 2026-12-02 "start by linking simple-dftd3"; controller addendum: "D3(BJ)" is TWO-BODY, s9 = 0
// stated explicitly, "D3(BJ)-ATM" the expert three-body option).
//
// THE MODEL is the deck's `dispersion` key; the PARAMETERS are the functional's, published by Grimme and coworkers and tabled here with
// their DOIs (the same numbers as simple-dftd3's own assets/parameters.toml at the pinned commit -- a unit test evaluates both and
// compares, so the table cannot drift from the library silently).  REFUSALS: a functional with no D3(BJ) fit (LDA, Xalpha, PADE, HF:
// D3 corrects a GGA's missing dispersion, and LDA's spurious binding is a different error); simple-dftd3 absent from the build; the
// library refusing the structure (an element without reference data).  The eps the sum converges to: a fraction of the run's own
// accuracy target, so a constant term never eats the run's budget.  One `policy` row per decision.
export module qchem.DispersionPolicy;
import std.compat;
import qchem.Hamiltonian.Model;     // Model, Name(Model), Dispersion, D3Params, DispersionTerm, EvaluateD3
import qchem.Lattice_3D;            // the cell and its sites
import qchem.Structure;
import qchem.Policy;
import qchem.Reporting;

export namespace qchem::policy
{
    //! One row of the D3(BJ) table: Becke-Johnson rational damping, s6 = 1 (every GGA / hybrid row has it), a2 in BOHR.
    struct D3BJRow
    {
        Hamiltonian::Model model;
        const char*        functional;   //!< simple-dftd3's method name (its load_rational_damping key)
        double             s8, a1, a2;
        const char*        doi;
    };
    //! Grimme, Ehrlich & Goerigk, J. Comput. Chem. 32, 1456 (2011) (PBE, BLYP, PBE0); Goerigk & Grimme, PCCP 13, 6670 (2011) (PBEsol).
    inline constexpr D3BJRow kD3BJTable[] = {
        {Hamiltonian::Model::PBE,    "pbe",    0.7875, 0.4289, 4.4407, "10.1002/jcc.21759"},
        {Hamiltonian::Model::PBEsol, "pbesol", 2.9491, 0.4466, 6.1742, "10.1039/c0cp02984j"},
        {Hamiltonian::Model::BLYP,   "blyp",   2.6996, 0.4298, 4.2359, "10.1002/jcc.21759"},
        {Hamiltonian::Model::PBE0,   "pbe0",   1.2177, 0.4145, 4.8593, "10.1002/jcc.21759"},
    };
    //! The ATM three-body term's damping exponent (simple-dftd3's default; "D3(BJ)-ATM" zero-damps the triple at alp = 14).
    inline constexpr double kD3ATMAlpha=14.0;

    //! \brief THE SUM'S eps: \c kD3EpsFraction of the run's accuracy target (Ha per atom), or \c kD3EpsUnstated with no target.  A cheap
    //! constant term must not spend the run's error budget; a tenth leaves it to the grids.  (Not a calibration: an allotment.)
    inline constexpr double kD3EpsFraction=0.1;
    inline constexpr double kD3EpsUnstated=1e-7;   //!< Ha/atom, a run that states no accuracy (0): well under any grid error that run meets

    //! The parameters for \a d with \a model, or nullopt when the table has no fit for the functional.
    std::optional<Hamiltonian::D3Params> D3ParamsFor(Hamiltonian::Dispersion d, Hamiltonian::Model model);

    //! The D3 geometry of the cell \a lat: its sites in atom order and its lattice vectors (columns).
    Hamiltonian::D3Geometry D3GeometryOf(const Lattice_3D& lat);

    //! \brief The dispersion a SOLID run adds: \a d with the parameters of \a model, its eps from \a accuracyEps.  None: an empty term, no row.
    //! Otherwise REFUSES (policy::Refused) what cannot run, and evaluates once at the reference geometry \a lat so a structure the library
    //! refuses is refused HERE, at setup, with the library's reason; files a `Dispersion` row naming the parameters, the radius the sum
    //! reached and E_disp.  The returned term carries no lattice: each Hamiltonian build fills its own point's.
    Hamiltonian::DispersionTerm ResolveSolidDispersion(Hamiltonian::Dispersion d, Hamiltonian::Model model, const Lattice_3D& lat, double accuracyEps);
}
