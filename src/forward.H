class ElectronConfigurationTests;

class DiracIntegralTests;
class SlaterRadialIntegralTests;
class Cache4Tests;

class RunDiagnosticsTests;   // src/Calculation/tests/RunDiagnostics.C -- the T2/T3/T4
                             // detector rules, tested on SYNTHETIC trajectories rather than by
                             // coaxing a full SCF into the outcome under test.

class TransitionDensityTests;   // src/Response/tests -- the finite-difference response-kernel ORACLE reads the
                                // AO blocks of a transition density (doc/LinearResponsePlan.md ruling D6);
                                // the TransitionDensity face never hands its matrices out.
class DeckTests;                // src/Calculation/tests/Deck.C -- an inline-structure deck and its named twin must build the
                                // SAME restart fingerprint (SolidCalculation::Fingerprint is private).
class ResponseFacadeTests;      // src/Response/tests -- the same oracle, driven through a converged
                                // qchem::MoleculeCalculation (its Hamiltonian / wave function / basis).
class ForceFacadeTests;         // src/Calculation/tests/ForceFacade.C -- a term's energy at moved atoms with D frozen (the per-term
                                // finite difference of doc/GeometryOptimizationPlan.md §6) needs MoleculeCalculation's Hamiltonian.
class GeometryCacheTests;       // src/Calculation/tests/GeometryCache.C -- a geometry iteration builds a new Calculation and no cache outlives
                                // its geometry: it reads a point's Coulomb fit and basis blocks (doc/IntegralCacheOwnershipPlan.md S2b).
class CentreJetsTests;          // src/BasisSet/Gaussian/tests/M_GeometryDerivatives.C -- fills a CentreJets with analytic functions to check its
                                // jets, ρ's jet and the density pullback against finite differences, before any family's Forward exists
                                // (GeometryOptimizationPlan §13.2: Forward's gradient source awaits the user's ruling).
class CollocationRouteTests;    // src/BasisSet/Gaussian/tests/M_TransitionCollocation.C + M_CollocationPullback.C -- the collocation
                                // KERNEL A/B (separable cube vs box walk, exp recurrence vs direct exp) sets Gaussian::Collocation's private route.
class BlockedDensityTests;    // src/Calculation/tests/RunPolicyLeak.C -- WHICH ρ route built a converged composite's blocks (factored or
                                // direct): the composite's face never names its blocks' realization (D-MUTABLE-STATICS-RUNPOLICY leak).
class FixedDCanaryTests;        // src/Calculation/tests/FixedDCanary.C -- a restored D on a point built only up to its Hamiltonian, no iterator
class BandsTests;               // src/Calculation/tests/Bands.C -- the band pass at the mesh's own k against the run's own basis and
                                // Hamiltonian at the converged density (SolidCalculation keeps both private).
class GDMNoDescentTests;        // src/Calculation/tests/GDMNoDescent.C -- a term whose F carries what its energy does not (H ≠ dE/dD on purpose) is added to
                                // a prepared MoleculeCalculation's Hamiltonian, so GDM's no-descent stop can be gated end to end.
