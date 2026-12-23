// File: Hamiltonian/Dispersion.C  An empirical DISPERSION correction (Grimme's D3) as a library call: the geometry in, the energy, its
//! \file Hamiltonian/Dispersion.C
//! \brief An empirical DISPERSION correction (Grimme's D3) as a library call: the geometry in, the energy, its gradient and its strain
//! derivative out.
//! \ingroup qcHamiltonian
// gradient and its strain derivative out.
//
// OpenWork §2 D3 row (user ruling 2026-12-02: "Yes we should try both.  I suggest we start by linking simple-dftd3 and then decide about
// re-implementing ourselves later.").  The evaluation is simple-dftd3's (dftd3/simple-dftd3, LGPL-3.0-or-later, linked as its shared
// library; lane G's cmake/Dependencies.cmake).  The dependency is OPTIONAL (user ruling, same day): ONE place decides whether D3 exists,
// and it is this module's implementation unit, which CMake picks on QCHEM_DFTD3_FOUND -- Imp/Dispersion_dftd3.C calls the library,
// Imp/Dispersion_absent.C answers every call with a refusal naming the fix (no #ifdef anywhere).
//
// WHAT IS A MODEL CHOICE AND WHAT IS NOT.  The damping parameters (s6, s8, a1, a2, s9) are the MODEL: chosen per functional by the policy
// layer (qchem.DispersionPolicy), stated here as plain numbers so the run report can print what ran.  The real-space radius of the
// pair sum is NOT a model choice (doc/Pins.md pin 1, "THERE IS NO CUT in r space"): EvaluateD3 converges the sum to the caller's eps,
// and reports the radius it reached.  The coordination-number radius IS the model's: D3's counting function tends to a constant
// 1/(1+e^16) ~ 1.1e-7 per pair, not to zero, so Grimme's 40 bohr (the reference implementation's cn_thr) is part of what D3 means.
export module qchem.Hamiltonian.Dispersion;
export import qchem.Outcome;
import std;
import qchem.Types;   // rvec3_t, rmat3d_t, rvec3vec_t

export namespace qchem::Hamiltonian
{
    //! \brief Which dispersion correction a run adds (a MODEL choice, the deck's \c dispersion key, named as the literature names it).
    //!   \c None       no correction (the default).
    //!   \c D3BJ       "D3(BJ)": Grimme's D3 with Becke-Johnson (rational) damping, TWO-BODY only (s9 = 0, stated explicitly: simple-dftd3's
    //!                 own parameter loader turns the three-body term ON by default; controller addendum 2026-12-02).
    //!   \c D3BJ_ATM   "D3(BJ)-ATM": the same plus the Axilrod-Teller-Muto three-body term (s9 = 1, zero-damped, alp = 14) -- an expert option.
    enum class Dispersion { None, D3BJ, D3BJ_ATM };
    std::string Name(Dispersion);                             //!< "none", "D3(BJ)", "D3(BJ)-ATM"
    std::optional<Dispersion> DispersionFromName(const std::string&);

    //! \brief The rational (Becke-Johnson) damping parameters of one D3(BJ) model, in simple-dftd3's units (a2 in BOHR).
    //! \f$E=-\sum_{AB}\sum_{n=6,8} s_n C_n^{AB}/(r^n+(a_1R_0^{AB}+a_2)^n)\f$ (+ \f$s_9\f$ times the zero-damped ATM three-body sum, \f$\alpha=\f$ alp).
    struct D3Params
    {
        double s6=1.0, s8=0.0, a1=0.0, a2=0.0, s9=0.0, alp=14.0;
        std::string functional;   //!< whose fit these are (the parameter table's key), for the report
        std::string doi;          //!< where they were published
        bool operator==(const D3Params&) const = default;
    };

    //! \brief The geometry D3 is evaluated at.  \c lattice: the cell's lattice vectors as COLUMNS (bohr), absent for a finite structure.
    struct D3Geometry
    {
        std::vector<int>         Z;
        rvec3vec_t               R;         //!< bohr, Cartesian
        std::optional<rmat3d_t>  lattice;   //!< columns = lattice vectors (the code's \c UnitCell::GetCellMatrix convention)
    };

    //! \brief What D3 answers: the energy, its Cartesian gradient and its strain derivative.
    struct D3Result
    {
        double     energy=0.0;     //!< Ha
        rvec3vec_t gradient;       //!< \f$\partial E/\partial R_A\f$, Ha/bohr (the FORCE is minus this)
        rmat3d_t   virial{0,0,0,0,0,0,0,0,0};   //!< (Matrix3D's default is the IDENTITY)
                                   //!< \f$\partial E/\partial\varepsilon_{ab}\f$ under \f$R\to(1+\varepsilon)R\f$, A likewise: Ha, NOT /Ω (the
                                   //!< \c tStrainGradient_HT convention, Structure::IonIonVirial's; zero for a finite structure)
        double     radius2=0.0;    //!< the two-body sum's real-space radius the convergence loop reached (bohr)
        double     radius3=0.0;    //!< the three-body sum's (bohr; 0 when s9 = 0)
        double     tailBound=0.0;  //!< the last step's change of the extrapolated answer, per atom (Ha): what the radius was chosen on
        std::string library;       //!< "simple-dftd3 vX.Y.Z"
    };

    //! Is a D3 evaluator built into this binary (simple-dftd3 found at configure)?  The policy layer asks before it accepts a deck.
    bool D3Available();
    //! Why not, with the fix (empty when available).
    std::string D3Unavailable();

    //! \brief D3 at \a g with \a p, converged to \a epsPerAtom Ha per atom: the radius grown by 1.25 per step and the known r^-3 tail
    //! extrapolated away (Richardson, the same combination for E, the gradient and the virial, so they stay exact derivatives of each other);
    //! stops when one more step moves E, every virial and every gradient component by <= eps/2 per atom (Imp/Dispersion.C derives it).  FAILS
    //! (an Outcome) when the library is absent or refuses the input (an element it has no reference data for).
    Outcome<D3Result,std::string> EvaluateD3(const D3Geometry& g, const D3Params& p, double epsPerAtom);
    //! \brief How a fixed radius ends: \c Smooth (the library's quintic switch over the outer fifth: E stays differentiable, what every run
    //! uses) or \c Hard (a step: what Grimme's reference code and its ports, QE's among them, do -- for a like-for-like ORACLE comparison only).
    enum class D3Radius { Smooth, Hard };
    //! \brief D3 at fixed radii (no convergence loop): the convergence loop's step, and what a unit test compares against the library's own
    //! parameter loader or an oracle code.  \a radius2 / \a radius3 in bohr; the coordination numbers' radius is the model's 40 bohr.
    Outcome<D3Result,std::string> EvaluateD3AtRadius(const D3Geometry& g, const D3Params& p, double radius2, double radius3,
                                                     D3Radius end=D3Radius::Smooth);
    //! \brief The same evaluation with the LIBRARY'S OWN parameters for \a functional (its \c load_rational_damping, three-body on when \a atm):
    //! the independent check of the policy layer's table.  At fixed radii.
    Outcome<D3Result,std::string> EvaluateD3LibraryParams(const D3Geometry& g, const std::string& functional, bool atm, double radius2, double radius3,
                                                          D3Radius end=D3Radius::Smooth);
}
