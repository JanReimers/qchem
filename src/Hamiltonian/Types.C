// File: Hamiltonian/Types.C  Define types used throughout the Hamiltonian module.
//! \file Hamiltonian/Types.C
//! \brief Define types used throughout the Hamiltonian module.
//! \ingroup qcHamiltonian
export module qchem.Hamiltonian.Types;
import std.compat;

export import qchem.BasisSet;
export import qchem.BasisSet.Orbital_HF_IBS;
export import qchem.BasisSet.Orbital_DFT_IBS;
export import qchem.BasisSet.Orbital_DHF_IBS;
export import qchem.BasisSet.Orbital_1E_IBS;
import qchem.Types;   // dcmplx (for cobs_t)
export import qchem.XCSourceRoute;   // XCSourceRoute (XCRoute::xcSource)


export namespace qchem::Hamiltonian
{
    template <class T> using tbs_t=BasisSet::tBasisSet<T>;         // whole (composite) basis: Iterate<tobs_t>() yields the per-irrep bases
    using rbs_t    =tbs_t<double>;
    using cbs_t    =tbs_t<dcmplx>;   // whole (composite) plane-wave basis (Ham_PW_DFT's fit-basis factory source)
    template <class T> using tobs_t=BasisSet::Orbital_1E_IBS<T>;  // T-parametric orbital basis
    // r* = <double>, c* = <dcmplx> (mirrors rsmat_t/chmat_t).
    using robs_t  =tobs_t<double>;  using cobs_t=tobs_t<dcmplx>;
    using rohfbs_t =BasisSet::Orbital_HF_IBS<double>;
    using odftbs_t=BasisSet::Orbital_DFT_IBS<double>;
    using orkbbs_t=BasisSet::Orbital_RKB_IBS<double>;

//! \brief WHICH FIT BASIS represents \f$v_{xc}\f$ (doc/SymmetryUpgradePlan.md §6a, the fit/grid
//! SEPARATION, user 2026-08-01): the fit-basis choice and the real-space grid choice
//! (\c qcMesh::MeshParams) are ORTHOGONAL user knobs.
//!  - \c PlaneWave: expand \f$v_{xc}\f$ on the \f$\{Q_j\}\f$ ball (band-limited; the projection
//!    quadrature is the FFT on the uniform raster) -- the PAIR/collocation \c DensitySampler.
//!  - \c Delta: the delta-function "fit" -- coefficients ARE the grid-point values, H by direct
//!    quadrature -- the SINGLES (Φ-table) \c DensitySampler, on ANY real-space grid (Becke or uniform).
//!  - \c Auto: picks Delta whenever the plane-wave fit cannot do the job -- on a Becke grid (no G-space
//!    raster) and on a POLARIZED run (the pair route is not spin-native) -- else PlaneWave.
//! (PlaneWave fit ON a Becke grid = I3: the projection sum is trivial, but the one-functional E/H
//! derivative pairing must be designed first -- asserted out until then.)
//!
//! PUBLIC (moved out of qchem.Hamiltonian.Internal.Hamiltonians 2026-08-08): it is a user-facing policy
//! knob, so a FACADE must be able to name it without importing an internal across a library boundary.
//!
//! 2026-08-22: the ENUM itself moved DOWN to \c qchem.BasisSet.Fit_IBS, beside the fit-basis types it
//! selects between, because the factory that must read it -- \c CreateVxcFitBasisSet -- lives in
//! qcBasisSet and cannot see qcHamiltonian.  This alias keeps the user-facing spelling
//! \c Hamiltonian::VxcFit::Delta exactly as it was; \c Ham_PW_DFT resolves \c Auto (the one decision that
//! needs to know the run is polarized) and passes the answer to the factory.
using VxcFit = BasisSet::VxcFit;

//! \brief WHICH \f$\rho\f$ THE XC FUNCTIONAL SEES (user ruling 2026-11-09, V-XC-ONE-TERM; design note `lane-s-v-xc-one-term-design.md` §1).
//! For a variational code the XC product space has ONE \f$\rho\f$ axis, and this is it; \c VxcFit names the fit BASIS, not a second axis.
//!  - \c Exact: \f$\rho[D]\f$ pointwise (doc/Pins.md pin 28), the default.  With a NON-orthogonal fit basis (\c VxcFit::Auxiliary) this is
//!    the Gaussian x \f$\delta\f$ cell: \f$v(\rho[D])\f$ is fitted for \f$H\f$, so \f$H\f$ is not \f$\partial E/\partial D\f$ (pin 32).  It
//!    RUNS WITH A WARNING (ruling (b): a cheap better-than-SAD start), and whatever needs \f$H=\partial E/\partial D\f$ refuses on it by name.
//!  - \c Fit: \f$P\rho\f$, the projection of \f$\rho[D]\f$ onto the fit space; \f$E=\int e(P\rho)\f$ and \f$H=\langle ij|P\,v(P\rho)\rangle\f$,
//!    variational because \f$P\f$ is self-adjoint in its quadrature.  Where \f$P\f$ is exact (a \f$\delta\f$ basis on the XC points; a
//!    plane-wave ball at >= 4 Ecut) \f$P\rho=\rho[D]\f$ and the two values coincide.
//! The label names what XC SEES, not the route: a plane-wave run is \c Exact even though its \f$\rho\f$ passes through the ball.
enum class XCρ {Exact, Fit};

//! \brief The whole XC choice, one value through the molecular / atom factories (the partner of \c CoulombRoute).  Implicit from a bare
//! \c VxcFit, so a caller that states only the fit basis gets \c XCρ::Exact, as before the axis existed.
struct XCRoute
{
    VxcFit fit = VxcFit::Auto;
    XCρ    rho = XCρ::Exact;
    //! How a δ fit holds its per-k orbital tables: the POLICY layer's door (\c BasisSet::PhiTableInputs: the realization door, the solid setup's \c xcOrbitalTables, and the run's table store),
    //! handed to the fit factory at creation (user ruling 2026-11-19).  Empty = dense.
    BasisSet::PhiTableInputs phiTables = {};
    //! The XC-from-D source route, the setup's resolved policy.xcFromDM (+ its controls): handed to the XC sampler.  Default = off.
    XCSourceRoute xcSource = {};
    //! The \c Auxiliary fit's file, by its stem ("A1_exch"): named by the molecule's setup (policy \c VxcFitSet).  READ BY the Hamiltonian's
    //! molecular term factory, which builds the fit on the XC quadrature it holds; \c CoulombRoute::auxBasis is read by the policy layer only.
    //! Empty on every other fit, on an atom, whose fit is its own, and on a solid, whose facade builds its set.
    std::string auxBasis = {};
    XCRoute() = default;
    XCRoute(VxcFit f, XCρ r=XCρ::Exact) : fit(f), rho(r) {}
};

//! \brief WHICH REPRESENTATION carries \f$\rho\f$ for Hartree, the partner of \c VxcFit (user ruling 2026-11-06).
//!  - \c Auxiliary: the lineage's Gaussian Coulomb fit, analytic \f$(ij|a)\f$, second-order energy.
//!  - \c Delta: the \f$\delta\f$ basis on a mesh, with a \c CoulombSolver finding \f$v\f$ at its points.  First-order energy; the
//!    mesh's charge error is reported, not rescaled away.
//!  - \c Multipole: radial channels per (site, l, m) on the same mesh, by radial Poisson.  The same \f$v\f$ as \c Delta, with a true
//!    \f$\tilde\rho\f$ on the energy's second leg, so the \f$l\f$ truncation cancels to second order; the mesh's own error stays first
//!    order.  Finite structures only (\c AdmitCoulomb).
//!  - \c Auto: the caller did not choose; the molecular policy (\c MoleculeSetup, \c CoulombFit) resolves it before any factory sees it.
//! They live here and not beside \c VxcFit because no basis factory reads them.
enum class CoulombFit {Auto, Auxiliary, Delta, Multipole};

//! \brief HOW a grid fit finds its potential.  \c RadialPoisson reaches the mesh's own limit (TeF₆: J to 5e-4 at 80/29, the same as
//! the exact potential on those points); \c DirectSum is \f$O(N^2)\f$ and about 1e-2 at any rung tried.  \c Auto = \c RadialPoisson.
//! \c Analytic (lane S 2026-11-25, the Q2 measurement arm): no operator on the mesh at all -- the potential at each point is the orbital
//! basis's analytic point-charge integral, \f$\tilde v_g=\sum_{kl}D_{kl}(kl|\delta_g)\f$ (\c BasisSet::PointCoulomb), and the energy is
//! \f$\tfrac12(\rho|\tilde\rho)\f$, so one leg of mesh error is left, in the charges (\c Fitting::DeltaProjectionDensityFitter).  The
//! kernel ORCA's COSX, Q-Chem's sn-K and Jaguar's pseudospectral method use.  \c Delta fit, finite structures only (\c AdmitCoulomb).
enum class CoulombSolver {Auto, RadialPoisson, DirectSum, Analytic};

//! \brief THE TWO AXES OF A GAUSSIAN DENSITY FIT, orthogonal (V-FIT-AXES; user 2026-11-25: "I think {constrained, unconstrained} and
//! {overlap,coulomb/dunlap} should be orthogonal axes in code"; design note lane-s-V-FIT-AXES-design.md).  \c Auto: the policy layer
//! resolves it (\c MoleculeSetup, policy \c CoulombFit): Coulomb x Charge on the \c Auxiliary route, today's Dunlap fit.
//!  - \c CoulombMetric: which metric picks the coefficients.  \c Coulomb (Dunlap) is the one built; \c Overlap is V-FIT-AXES step 2 and
//!    REFUSED until then (\c AdmitCoulomb).  A \f$\delta\f$ or multipole fit has its own diagonal metric, so a stated one is refused there.
//!  - \c ChargeConstraint: \f$\sum c_k\int f_k=N\f$ by one Lagrange step, or none.  A \f$\delta\f$ or multipole fit REFUSES \c Charge (user ruling
//!    2026-11-25, "yes I accept the delta basis has special needs": constraining its charges changes the two-term Fock derivation).
enum class CoulombMetric    {Auto, Coulomb, Overlap};
enum class ChargeConstraint {Auto, Charge, None};

//! \brief WHAT the Hartree term IS (lane S 2026-11-25, the Q2 accuracy oracle; controller ruling the same day: "Exact J is not a fit"):
//!  - \c Fit: \f$\rho\f$ through a representation, \c CoulombFit and the axes below choose which.
//!  - \c Exact: the four-centre \f$J_{ij}=\sum_{kl}(ij|kl)D_{kl}\f$, HF's own Coulomb term in the density model's Hamiltonian.  No fit basis,
//!    mesh, solver, metric or constraint: a stated one is refused by name (\c AdmitCoulomb).  Finite structures only (no lattice sum).  Never a
//!    default: its ERI4 tensor is WARNED on every use with its predicted RAM, and refused on resources past the budget (policy ExactCoulomb).
//!  - \c Auto (lane S 2026-11-27): UNSTATED, the policy layer's to resolve (MoleculeSetup, policy CoulombRoute: the cheapest route that
//!    meets eps).  A library factory handed an unresolved \c Auto THROWS: a policy never lives inside a library (controller 2026-11-27).
enum class HartreeRoute {Auto, Fit, Exact};

//! \brief The whole Hartree choice, one value through the factories.
struct CoulombRoute
{
    HartreeRoute  route  = HartreeRoute::Auto;
    CoulombFit    fit    = CoulombFit::Auto;
    CoulombSolver solver = CoulombSolver::Auto;
    CoulombMetric    metric     = CoulombMetric::Auto;      //!< the Gaussian fit's metric (V-FIT-AXES)
    ChargeConstraint constraint = ChargeConstraint::Auto;   //!< the Gaussian fit's charge constraint (V-FIT-AXES)
    //! The multipole cut, 0 = \c ResolvedLMax's choice.  A stated value above a multipole fit's bound is refused (\c AdmitCoulomb).
    int lMax    = 0;
    //! Radial points of the Hartree mesh; 0 = the run's own.  All-electron densities want about twice what the contraction needs.
    int nRadial = 0;
    //! The \c Auxiliary route's Coulomb fit basis, a file stem in BasisSetData (\c "A1_coul", \c "A2_coul"); empty = the policy picks
    //! (\c MoleculeSetup, policy \c CoulombFit).  Read by the POLICY layer only, which builds the fit and hands it to the factories in
    //! the run's \c CoulombFitSlot: no Hamiltonian factory reads this name.  Refused by name on a route that has no fit basis.
    std::string auxBasis;
    bool operator==(const CoulombRoute&) const = default;   //!< "is a stated option the default?" (RunOptions refusals)
};

//! \brief The largest \f$l\f$ a multipole FIT can use on an angular rule of degree \a angularDegree.  RIGOROUS: \f$Y_{lm}Y_{l'm'}\f$ has degree
//! \f$l+l'\f$, so the channels are orthonormal on the rule only for \f$2l\le L\f$.  Past it they alias: water at 80/29 is 6 mHa out at l = 24.
//! A Poisson solve on \f$\delta\f$ has no such bound, since nothing is expanded in the channels.
inline int MultipoleLMaxBound(int angularDegree) {return angularDegree/2;}

//! \brief The cut a route runs at.  An unstated one is 16 for \f$\delta\f$ (water LDA dzvp at 150/47: 2 μHa from exact J, against 33 at
//! l = 12; TeF₆ PP is flat from 14; an all-electron density wants about 20), and the bound for a multipole fit.
inline int ResolvedLMax(const CoulombRoute& route, bool multipoleFit, int angularDegree)
{
    if (route.lMax>0) return route.lMax;
    return multipoleFit ? MultipoleLMaxBound(angularDegree) : 16;
}
}
