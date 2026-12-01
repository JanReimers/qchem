# Hub option B: a Hamiltonian is built from DECLARED inputs (record)

Why the fixed-D references stop rebuilding what the run already has, and what each stage measured.  The open work is the
OpenWork §3 row "A fixed-D reference rebuilds a whole Hamiltonian"; this file holds evidence only.

**Ruling** (controller, 2026-11-30; the user delegated the choice: *"I suggest you proceed as you see fit.  Faster tests is always
useful."*): option B in stages -- each Hamiltonian term DECLARES the inputs it is built from and the factory builds only those it is
not handed.  (1) the XC quadrature, (2) the Becke mesh saved with the state, (3) the remaining inputs, the Phi tables first.

## Stage 1 -- the XC quadrature (lane A, `15b51f225` + `0008a40b8`)

- **15b51f225, the move**: `SamplingTarget` (the frozen tau, load count, samp/τ window) leaves the mesh for its consumer, the XC
  sampler.  Before it, every copy of a mesh shared one slot, so two Hamiltonians on one mesh wrote into each other's sampling state.
  A mesh is now an immutable geometry value held as `shared_ptr<const>`.  Gate: anchors bit-identical (anchordiff 0 moved at 1e-10)
  and samp/τ identical on all 144 short tests that print it.
- **0008a40b8, the sharing**: `Hamiltonian::Factory` takes an optional `TermInputs{.xcQuadrature}`, shared and never copied, checked
  EXACTLY against the recipe it would have built (geometry and `MeshParams`; `sampling` excluded, it sizes the consumer).  A mismatch
  throws: an egg-box reference handed the run's mesh is refused.  `SolidCalculation` builds the run's quadrature once and hands it to
  every same-geometry, same-mesh `CompareAtFixedD` reference.
- **The isolation check is insensitive** (mutation, 2026-11-30): with ONE static `SamplingTarget` shared by every sampler, the
  "run's next samp/τ row is identical with and without the audit" test still passes.  The reference inherits the run's frozen tau
  (loads > 0), never re-sizes, and takes its own window at its energy evaluation.  Isolation rests on OWNERSHIP (one slot per sampler;
  `Mesh::FourierTarget() == nullptr`, asserted in PointSamplingUT), not on that row check.

### Timing: the two fixed-D `_Long` gates, Becke mesh builds

| test | before (2026-11-29, `lane-a-pin10/fixedD_final_tmo.log`) | after (2026-12-01, `0008a40b8`) |
|---|---|---|
| `GPW_MnO2.Γ_U_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor_Long` | 3 builds x 39.4 s = 118.3 s | 1 build, 12.2 s |
| `GPW_NiO.k222_Pol_Smear_Saved_FixedDHoldsItsAnchor_Long` | 3 builds x 30.0 s = 90.0 s | 1 build, 10.9 s |

Every reference now prints `[XC quadrature] handed in, built by the run (N points): not rebuilt`.  Whole-run wall is NOT comparable:
the after-run shared the box at load average ~24, and the Phi tables (stage 3) ran ~30% slower per call there (MnO₂ 0.40 -> 0.48 s,
NiO 29.4 -> 39.1 s); MnO₂'s wall still fell 334 -> 233 s.  The Phi tables (NiO 24 x ~30 s) are now the dominant reference cost: stage 3.

The NiO gate's `[F,D]` pin (3.0553e-5) reads 3.1100e-5 in the after-run, and bit-for-bit the same on a build that has main's snap
merge but NOT stage 1 (lane B, 8ffe5643a), so it is not this stage; its E1 pin holds to 2e-13 Ha.
