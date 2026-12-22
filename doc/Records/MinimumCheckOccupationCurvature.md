# MinimumCheck M8: occupation-space curvature on degenerate fractional fills — RECORD (PROPOSED, not started)

**Status: PROPOSED** (lane A 2026-12-22; not scheduled).  Prompted by the user's 2026-12-22 remark on M7's B 2p¹ restatement: *"for a non stretched (no m splitting) 1 electron state the saddle does not exist in that constrained Hilbert space.  I think if you expand to the m splitting Hilbert space and put 1/3 electron in each p_m state then the saddle might be visible again."*
Banked verbatim from the controller's shared notes folder (outside the repo).  The OpenWork row is the queue entry; this is its argument.

---

## M8 (PROPOSAL, not scheduled): an occupation-space curvature check on degenerate fractional fills — lane A, 2026-12-22

The user, 2026-12-22, verbatim: "for a non stretched (no m splitting) 1 electron state the saddle does not exist in that constrained Hilbert
space.  I think if you expand to the m splitting Hilbert space and put 1/3 electron in each p_m state then the saddle might be visible again."

### Why M1-M7 cannot see it (the controller's reading, checked)

At equal fractional occupation of a degenerate level (B 2p: 1/3 in each p_m, one spin), a rotation among the p_m leaves D unchanged, so
the orbital-rotation Hessian is blind there (a zero mode, not a negative one).  The downhill direction is an OCCUPATION shift,
δn = +δ on p_z and −δ on p_x.

- **Frozen-orbital curvature, HF** (checked): E(n) = Σ n_i h_ii + ½ Σ_ij n_i n_j (J_ij − K_ij) over same-spin pairs.  Along δn:
  d²E/dδ² = (J_zz − K_zz) + (J_xx − K_xx) − 2(J_xz − K_xz) = −2(J_xz − K_xz) < 0, because J_ii = K_ii and J_xz > K_xz.
  So the spherical HF ensemble is a saddle against an integer p_z¹ fill.  This matches policy DegenerateLevelFill's HF rule
  (OrbitalByOrbital: B UHF/dzvp integer −24.525932 vs shared −24.40769).
- **Relaxed curvature** = frozen − bᵀ H_orb⁻¹ b, where b couples δn to the orbital rotations.  H_orb is positive definite at an internal
  minimum (M7 measures it), so **relaxation only lowers the curvature: a negative frozen value is a PROOF of the saddle**.  A positive
  frozen value (LDA, whose self-interaction adds positive curvature) needs the relaxed term before a sign is claimed.
- **Janak form, the computable one**: dE/dn_i = ε_i, so the curvature along δn is
  ∂ε_z/∂n_z − ∂ε_z/∂n_x − ∂ε_x/∂n_z + ∂ε_x/∂n_x with RELAXED eigenvalue derivatives.  δD₀ = |z⟩⟨z| − |x⟩⟨x| (frozen part), its relaxation
  is one CPHF/CPKS solve ((1 − R₀K)δD = R₀ K δD₀) on the existing `ResponseKernel` + Krylov `Solver`, and δε is the diagonal of δF.  No
  hub change.  Pin 32a applies: Janak needs H = dE/dD, so the per-term FD gate comes first on each route.

### Where it runs

- **Molecule facade on a lone B atom** (D2h imposed): the p_x, p_y, p_z are in different irreps (B1u, B2u, B3u) today, so δn is a
  cross-block occupation shift with each block's orbitals relaxing within the block.  This needs no cross-irrep δD (the δD₀ pieces are
  each block's own |p⟩⟨p|), so it fits the current kernel.
- **Atom kind**: its Yl blocks fold m into one block, so p_x vs p_z is not representable.  It needs the §2 angular-mesh / m-resolved row
  first.
- **Solids**: the same shape on a SharedDegenerateOccupancy fill at kT = 0; later, after the molecule.

### Gates (proposed)

- **B HF, D2h, Shared fill:** the curvature is NEGATIVE.  Gated (i) against an FD of E over δ (three SCF-free energies at the frozen
  orbitals, plus a relaxed FD by re-converging at fixed fractional n), and (ii) against PySCF fractional-occupation energies (a script in
  scripts/, numbers banked).
- **B LDA, D2h, Shared fill:** the sign as measured (the HF-vs-LDA contrast the controller suggested).  If LDA is positive, that is the
  self-interaction showing up in a test.
- **A closed shell (Ne):** no degenerate fractional level, so no check and no row noise.

### Relation to the policy rows

- `DegenerateLevelFill` (the Auto rule: HF → OrbitalByOrbital, DFT → Shared) is today a MODEL-based heuristic.  M8 would MEASURE its
  premise per run: a negative occupation curvature on a Shared fill says the integer fill lies lower (a WARN naming it, pin 31: report,
  never substitute when the fill is stated).  A positive one confirms Shared.
- `SharedDegenerateOccupancy` (the stated Shared fill's row) gains the reading.
- `DegenerateIntegerFill` (a held integer fill, "a flat direction" warning from the pattern alone) would cite the curvature of the
  opposite move instead of a pattern guess.
- It runs only at kT = 0 on a fill with a fractionally shared degenerate level, after the internal check reads a minimum (as the external
  checks do).

Cost: one Krylov solve per degenerate pair direction (a level of degeneracy g has g − 1 independent directions), a few kernel
applications each: below the M7 check's cost on atoms.
