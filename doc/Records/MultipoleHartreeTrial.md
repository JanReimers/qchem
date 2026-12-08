# The multipole Hartree trial (RECORD, lane B, 2026-12-06/07)

The user's plan for the multipole Hartree (2026-12-06): "1) Do the known fix for #2? For the Hartree, yes 2) get multipole working to high
precision for easy atoms (Ne, Ar, Rn) 2) Now move to easy (octahedral) molecules, 3) do the "Keep-or-retire trial".  This way we are giving
it the best chance to succeed."  Step 1 (X-a-2, H = dE/dD) landed as 44dda599c and step 2 (the atoms) as a9ab75823; their gates are in the
tree (`HamiltonianForces.*MultipoleHartree*`, `A_DFT_precise.NeAndArOnTheMultipoleHartreeReachNIST`).  This record holds step 3 and, when
it lands, step 4.  Open work lives in `doc/OpenWork.md` (rows cited below), never here.

## Step 2 in one paragraph (the atoms)

H vs dE/dD on the atom facade: Ne 5.4e-14, Ar 4.8e-14, Rn 2.0e-13 (worst of 3 random symmetric dD, scaled by ‖H‖‖dD‖).  Against NIST's radial
LDA totals on a Slater even-tempered 24 pool (0.1 .. 4Z, eps 1e-7): Ne −0.13 μHa, Ar +1.19 μHa.  Rn stops at +0.25 .. +0.75 mHa on every
Slater pool tried: that is the BASIS POOL's limit, not the route's.  The B-splines would reach NIST, but they are HF-only by design (user
2026-12-06), so a DFT atom on them is refused by the capability `BasisSet::Radial::ProvidesDFTIntegrals` (policy `AtomBasisDFT`).

## Step 3: easy (octahedral) molecules

24 runs: SF₆ AE, TeF₆ PP (gth-lda-valence, dzvp_molopt_sr_gth), TeF₆ AE; LDA, dzvp; the Hartree routes exact / δ (δ fit, radial Poisson)
/ multipole / multipole + GDM; ε 1e-5 and 1e-6; every mesh sized by the run's own pilot.  They ran serially through the heavy slot at main
d141e4618.  Decks, logs and records: `~/Code/qchem6-runs/{SF6,TeF6}/mpplan-s3_*`.  "exact" is our four-centre J, cross-checked against
PySCF to 1e-10 (`Records/Q2MolecularCoulombRoutes.md`).

### H = dE/dD (a temporary probe, on the multipole decks at ε 1e-5, converged first)

| molecule | Hartree | XC |
|---|---|---|
| SF₆ AE | 9.7e-12 | 4.1e-11 |
| TeF₆ PP | 9.2e-13 | **2.2e-8** |
| TeF₆ AE | 4.7e-12 | 1.0e-11 |

X-a-2 holds on molecules.  The TeF₆ PP XC number is an open row (OpenWork §3B "TeF₆ PP's XC Fock").  The probe loaded the deck
(`deck::LoadDeck`, `postSCF` erased), called `deck::FromJson` / `deck::Prepare`, converged, then measured term by term ("Eee" by one
central difference, since it is quadratic; "Exc" by Richardson).  The FD gate is `ForceFacade.C`'s worst-of-3 pattern.

### Every run

dE_H = the run's Hartree energy minus exact J at the run's OWN converged D (postSCF `coulombAudit`), so the XC mesh is held fixed.
E − exact mixes in an XC-mesh difference of order ε: the exact arm's pilot stops on a coarser mesh.

| mol | eps | arm | conv | iters | E | E-exact | audit dE_H | max|dJ| | mesh | wall s | Hartree s | RSS MB |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SF6_AE | e5 | delta | 1 | 13 | -983.452614097 | +1.487e-05 | -2.961e-05 | 2.935e-05 | 120/41 | 181 |  | 711 |
| SF6_AE | e5 | exact | 1 | 10 | -983.452628971 |  |  |  | 80/29 | 62 |  | 977 |
| SF6_AE | e5 | multipole | 1 | 13 | -983.452629477 | -5.060e-07 | -4.499e-05 | 1.476e-05 | 120/41 | 1127 | 535.82 | 2596 |
| SF6_AE | e5 | multipoleGDM | 1 | 17 | -983.452629477 | -5.060e-07 | -4.499e-05 | 1.476e-05 | 120/41 | 1981 | 1107.23 | 2422 |
| SF6_AE | e6 | delta | 1 | 13 | -983.45258915 | -4.662e-06 | -4.643e-06 | 2.842e-05 | 120/47 | 119 |  | 918 |
| SF6_AE | e6 | exact | 1 | 11 | -983.452584488 |  |  |  | 120/41 | 80 |  | 1285 |
| SF6_AE | e6 | multipole | 1 | 13 | -983.452599448 | -1.496e-05 | -1.459e-05 | 1.168e-05 | 120/53 | 1532 | 774.915 | 2906 |
| SF6_AE | e6 | multipoleGDM | 1 | 18 | -983.452599448 | -1.496e-05 | -1.459e-05 | 1.168e-05 | 120/53 | 5282 | 3113.05 | 2984 |
| TeF6_AE | e5 | delta | 1 | 15 | -7194.67297785 | -1.396e-04 | -1.391e-04 | 1.150e-04 | 120/47 | 802 |  | 4775 |
| TeF6_AE | e5 | exact | 1 | 13 | -7194.67283823 |  |  |  | 120/35 | 268 |  | 4125 |
| TeF6_AE | e5 | multipole | 1 | 15 | -7194.67270906 | +1.292e-04 | 1.305e-04 | 1.705e-05 | 120/53 | 2283 | 1103.05 | 4851 |
| TeF6_AE | e5 | multipoleGDM | 1 | 17 | -7194.67270906 | +1.292e-04 | 1.305e-04 | 1.705e-05 | 120/53 | 3158 | 1710.66 | 4800 |
| TeF6_AE | e6 | delta | 1 | 15 | -7194.67301363 | -1.754e-04 | -1.783e-04 | 7.486e-05 | 140/53 | 714 |  | 6139 |
| TeF6_AE | e6 | exact | 1 | 13 | -7194.67283823 |  |  |  | 120/35 | 156 |  | 4005 |
| TeF6_AE | e6 | multipole | 1 | 15 | -7194.67277607 | +6.216e-05 | 5.923e-05 | 7.474e-06 | 140/65 | 3854 | 1901.2 | 6143 |
| TeF6_AE | e6 | multipoleGDM | 1 | 18 | -7194.67277607 | +6.216e-05 | 5.923e-05 | 7.474e-06 | 140/65 | 8216 | 4593.22 | 6143 |
| TeF6_PP | e5 | delta | 1 | 15 | -153.407207187 | +1.249e-06 | -2.099e-05 | 7.567e-06 | 100/41 | 554 |  | 2636 |
| TeF6_PP | e5 | exact | 1 | 14 | -153.407208436 |  |  |  | 80/35 | 352 |  | 2172 |
| TeF6_PP | e5 | multipole | 1 | 15 | -153.407204727 | +3.709e-06 | -1.853e-05 | 7.938e-06 | 100/41 | 1365 | 440.962 | 2638 |
| TeF6_PP | e5 | multipoleGDM | 1 | 22 | -153.407204727 | +3.709e-06 | -1.853e-05 | 7.938e-06 | 100/41 | 3837 | 966.108 | 2570 |
| TeF6_PP | e6 | delta | 1 | 13 | -153.407184831 | +1.364e-06 | 1.985e-06 | 5.004e-06 | 120/47 | 986 |  | 3842 |
| TeF6_PP | e6 | exact | 1 | 14 | -153.407186195 |  |  |  | 100/41 | 596 |  | 2996 |
| TeF6_PP | e6 | multipole | 1 | 13 | -153.407182445 | +3.750e-06 | 4.372e-06 | 5.010e-06 | 120/47 | 1976 | 790.251 | 3601 |
| TeF6_PP | e6 | multipoleGDM | 1 | 23 | -153.407182445 | +3.750e-06 | 4.372e-06 | 5.010e-06 | 120/47 | 3917 | 1977.55 | 3701 |

### Findings

1. **All 24 converge.**  GDM reaches the DIIS energy (every printed digit) on each multipole case in 17–23 iterations, against 13–15,
   and takes 1.4–3.4× the wall time.
2. **Neither fitted route meets ε on the Hartree, on a SETTLED mesh.**  |dE_H| / ε:

   | molecule | δ e5 | δ e6 | multipole e5 | multipole e6 |
   |---|---|---|---|---|
   | SF₆ AE | 3.0 | 4.6 | 4.5 | 14.6 |
   | TeF₆ PP | 2.1 | 2.0 | 1.9 | 4.4 |
   | TeF₆ AE | 13.9 | 178 | 13.1 | 59 |

3. **Only the route whose l cut moves with the mesh improves with ε on AE TeF₆.**  The multipole's cut is the angular rule's bound,
   degree/2 (`ResolvedLMax`): 20 at L41, 26 at L53, 32 at L65.  As the pilot climbs to 140/65, dE_H goes +1.31e-4 → +5.9e-5.  The δ
   cut is a fixed 16 (its own comment: "an all-electron density wants about 20"), and its dE_H stays at −1.39e-4 → −1.78e-4, Q2's
   numbers.  On SF₆ the multipole's error falls only 3× per decade of ε.  Step 4 separates the two axes.
4. **The pilot budgets the Hartree on the XC mesh's two axes only.**  It climbs the Hartree with the mesh (`climbsHartree`: Eee's
   rung-to-rung difference, radial and angular).  An error off those axes, the l cut or the Hartree's own radial count, is never
   measured.  The run's own "Hartree mesh charge error ... ratio" line reads 4.3–8.1× over target on TeF₆ AE and 1.35× on SF₆ at
   e6, yet it only prints.  Where it reads under target (SF₆ e5, TeF₆ PP e5) the audited dE_H is 1–3× bigger, so it is not a bound
   either.  Open row: OpenWork §3A "A fitted Hartree's ε budget".
5. **Cost: exact J is the fastest route on all three** (62–596 s).  The δ route takes 1.5–4.6× exact's time.  The multipole takes
   3.3–25× (TeF₆ AE e6: 3854 s vs 156 s), and its Hartree (16–30 s per call) is about half of that.  The multipole's peak RAM reaches
   6.1 GB (TeF₆ AE e6), level with δ's.

## Step 4: the keep-or-retire trial (design, then results)

Two amendments from the user (2026-12-07, verbatim): "in principle both the δ fit basis and the multipole route should converge (without
singular metric problems).  If so then it sounds like we have an implmentation problem."  And: "'Exact J is both the fastest' does that
mean the 4 index HF route?  Are we storing the J tables in RAM?  If so that is not scaleable for DFT, we need to compare with the direct
methods timing."

- **The diagnosis.**  At ONE converged D (an exact-J SCF on a STATED mesh, no climb), postSCF `coulombAudit` references at that D, one
  knob at a time:
  - the Poisson l cut, the deck key `coulomb.lMax` (lane B's step-4 deck change);
  - the Hartree's radial axis, `coulomb.nRadial`.  When it differs from the XC mesh's, the Hartree builds its own mesh, points and Poisson
    grid both;
  - the angular order, the XC mesh's own rule (Lebedev 53 / 65, Gauss-Legendre 65 / 77; the Lebedev table stops at 65).  The Hartree
    has no angular key of its own, so this axis takes one deck per rule, each audited at its own D.

  An error that falls with a knob is a POLICY gap (the knob is not read from ε).  One that falls with none is an IMPLEMENTATION defect, to
  be localized by a unit gate on the suspect operator.  The cases are SF₆ AE, TeF₆ AE and water.
- **Exact J's cost.**  "Exact" is the STORED four-centre tensor, `Vee_HF` on the Direct ERI4.  It is stored dense per symmetry block, with
  no Schwarz screening anywhere in the molecular ERI4 code: Σ_{i≤j} n_i(n_i+1)/2 · n_j² doubles (`policy::CountERI4Bytes`), about N⁴/2 on
  one block.  Integral-direct J does not exist yet (OOD V-DIRECT-SCF), so stored-J wall time is not the keep-or-retire bar.  The report
  gives its bytes, build seconds, per-call contraction seconds, and the basis size at which the tensor stops fitting in 14 GB.

### Step 4 results (lane B, 2026-12-07)

All runs: LDA dzvp all-electron, an exact-J SCF at ε 1e-6, imposeSymmetry false, MHL m3 α2 N140 XC mesh, Becke order 2 unless named; each
`coulombAudit` arm is one reference Hamiltonian at that converged D.  dE_H = E_H(exact) − E_H(arm), max|dJ| over the Fock elements.  "Wall"
is the arm's audit wall time (build its tables, one Fock, one energy), not a per-iteration cost.  Logs and decks:
`~/Code/qchem6-runs/{TeF6,SF6,H2O,TeHeFar}/mpplan-s4_*`.

**The meshes that differ from step 3.**  Until 6608d3a72 a molecule deck stating any `xc.mesh` field filled the rest from the SOLID's
default (OpenWork_History5 "xc.mesh fill").  Step 4 states nRadial, mhlM, mhlAlpha, the angular rule and beckeOrder, so only the angular
rotation leaked: the runs logged before the fix ran angRot 0.5 (H2O main, TeF6 main / radial / becke2-4 / map_a0.6, TeHeFar), the later
ones angRot 0.  With imposeSymmetry false there is no fold to lose.  The two TeF6 L65 order-2 decks that differ only there agree to
1.5e-6 in dE_H at 280 radial (δ32: 1.13e-6 angRot 0.5, 2.68e-6 angRot 0): that is the angular term at this rung, the noise floor
of every comparison below.

**TeF₆, the 2-D grid** (Lebedev 65, the deck `grid2d`; the Hartree's own radial mesh at nRadial):

| lMax \ nRadial | δ 200 | δ 280 | δ 400 | multipole 200 | multipole 280 | multipole 400 |
|---|---|---|---|---|---|---|
| 16 | 2.4e-4 | 2.3e-4 | 2.3e-4 | | | |
| 24 | 2.5e-5 | 1.7e-5 | 1.3e-5 | | | |
| 32 | 1.2e-5 | 2.7e-6 | −1.3e-6 | 1.4e-5 | 4.8e-6 | 9.0e-7 |
| 40 | 1.4e-5 | 4.4e-6 | 4.1e-7 | | | |
| wall, lMax 32 | 35 s | 43 s | 72 s | 262 s | 395 s | 538 s |

Exact J's audit took 13 s (its stored tensor is the run's own, cached).  At the run's 140 radial every route sits on one plateau,
−6.5e-5 (δ and multipole, lMax ≥ 20, deck `main`).

**Findings.**
1. **No implementation defect.**  δ and the multipole converge to exact J TOGETHER, jointly in (nRadial, lMax): at matched points they
   agree within the 1-2e-6 angular floor, and both fall from 6.5e-5 (140) to 1e-6 (400).  The user's premise holds: "in principle both
   the δ fit basis and the multipole route should converge".
2. **The l cut floors first.**  lMax 16 (today's δ default) stalls at 2.3e-4 on TeF₆ whatever the radial; 24 at 1-2e-5; 32 is radial-
   limited.  On SF₆ and water 16 floors at 5e-6 / 2e-6, 20 is enough.  So lMax must be read from ε and the system, as the mesh axes are.
3. **Then the radial count.**  The Hartree's own radial count carries the rest: TeF₆ 6.5e-5 (140) → 1.2e-5 (200) → 2.7e-6 (280) →
   ~1e-6 (400); SF₆ 1.7e-5 → 5e-7 (280); water −1.4e-6 → −1e-7 (280).  The one-site probe TeHeFar (Te alone, He 60 bohr away) shows it is
   the heavy atom's own radial solve: 5.7e-5 at 140, 1.4e-5 at 200, 3.6e-6 at 280 (δ16 and multipole20 alike, l is not the limit on one
   site).  Neither knob is ε-sized today, and the pilot climbs neither (OpenWork §3A, "A fitted Hartree's ε budget").
4. **The angular rule does not carry it.**  At 140 radial, L53 / L65 / GL65 / GL77 all give −6.3e-5 to −6.6e-5 on TeF₆ (lMax ≥ 26);
   SF₆ 1.2-2.1e-5, water 1.3-1.5e-6.  At 280, L53 reads 3.8e-6 (δ32), GL65 −1.9e-6 / 1.5e-7 (δ32 / δ40): within the floor.
5. **Becke order 2 is the best partition** (TeF₆ L65 at 280, δ32 / multipole20): order 2 1.1e-6 / −1.3e-6; order 3 7.1e-6 / 7.4e-6;
   order 4 3.0e-5 / 3.1e-5.  A sharper cell boundary costs accuracy at this precision, as the 2026-11-07 XC measurement found
   (`RadialRuleReport.md`).  My earlier reading "the partition is the floor" (from order 3) is RETRACTED: like-for-like, order 2 converges.
6. **Radial maps** (TeF₆ L65, Hartree at the run's own 140 radial, δ32 / multipole20): MHL α 1.0 −4.0e-5 / −3.7e-5, α 1.5 3.9e-5 / 3.4e-5,
   α 0.6 3.3e-4; DE2 (α 1.0) 5.9e-5 / 5.8e-5, DE2 α 1.9 2.5e-5 / 2.3e-5 (δ32 on its own DE2 280 radial: 7.7e-7, the best 280 point of step 4).  At a fixed count no map reaches 1e-6; the
   count, not the map, is the lever.
7. **Cost at the same accuracy.**  δ is 1.3-12× cheaper than the multipole at matched (nRadial, lMax): TeF₆ at 400, 72 s against 538 s;
   SF₆ at 280, δ32 54 s against multipole20 254 s and multipole32 643 s; water at 280, 30 s against 40-92 s.  Step 3's per-call
   figures stand: δ's radial Poisson 5.6 s/call (TeF₆ AE, 140 / L53), the multipole 48.7 s/call (140 / L65).  Exact J: TeF₆ AE one
   block, 1.4e8 integrals, 1.04 GB, build ~80 s, contraction 0.127 s/call; dense, no Schwarz, so 14 GB at about N = 240 functions.
   Integral-direct J does not exist (OOD V-DIRECT-SCF), so stored J is not the bar for DFT scaling.
8. **What did not run.**  TeF₆ GL77's three 280-radial arms (OOM-killed: a 5.9 M-point Hartree mesh, no `-p`); the radial deck's 600 /
   800 arms (the SiteMultipoles shell-match throw, fixed in 49dfd5fa7; the 2-D grid's 400 covers the trend, and 600+ would exceed the
   mesh that went OOM).
9. **The known red on the way** (`M_DFT.WaterLDA_MultipoleVxc_GDM_ReachesTightFD`) was a mis-measurement: built at 44dda599c it is
   green (6e-9 in 14 iterations); restored as a plain `_Long` gate in 49dfd5fa7.

**Verdict inputs (the verdict is the user's).**  Both fitted routes are correct and converge; the gap is POLICY: the l cut and the
Hartree's radial count are not ε-sized and the pilot budgets neither.  At equal accuracy δ costs a fraction of the multipole on every
case, and the multipole adds no accuracy δ lacks.  Against exact J both fitted routes are slower per call at this size; their case is
scaling (no N⁴ tensor), which needs the direct-J comparison that does not yet exist.

**The verdict (user, 2026-12-08): "Multipole. b) expert option".**  The multipole Hartree is KEPT as an expert route: a deck may state
`coulomb.fit Multipole` and it runs unchanged, but it is never a default and the route heuristic never picks it (it is not among
`ChooseCoulombRoute`'s candidates); δ stays the molecular default.  A stated multipole files policy row CoulombFit ("an EXPERT route")
with the cost ratio above (lane B, 56cf68332).  Nothing is retired and no deck key changes.  The open ε work (the l cut and the
Hartree's radial count from ε, OpenWork §3A) covers both routes.


## Appendix: the step-3 H probe (temporary, never committed; applies to `src/Calculation/tests/ForceFacade.C` at main 164fb2d60)

```diff
diff --git a/src/Calculation/tests/ForceFacade.C b/src/Calculation/tests/ForceFacade.C
index ee782acbf..93359bae9 100644
--- a/src/Calculation/tests/ForceFacade.C
+++ b/src/Calculation/tests/ForceFacade.C
@@ -41,6 +41,8 @@ import qchem.BasisSet.Gaussian.Evaluators.PG_LibCint;
 import qchem.BasisSet.AoShellSource;   // the AD kernel's shells
 import qchem.Mesh.Product;             // the AD kernel's one-centre mesh template
 import qchem.AD.XCKernel;              // the Enzyme AD spike's kernel
+import qchem.Deck;   // S3 PROBE (temporary)
+import qchem.Json;   // S3 PROBE (temporary)
 
 using namespace qchem;
 using StructureData::GetMolecule;
@@ -2183,4 +2185,59 @@ TEST(HamiltonianForces, TheFoldedXCForceIsTheUnfoldedOne_O2Triplet_Long)
     ExpectTheFoldedForceIsTheUnfoldedOne(o2, {.multiplicity=3, .model=Model::LDA}, "O2 triplet D2h LSDA");
 }
 
+// S3 PROBE (lane B, multipole plan step 3, temporary, not committed): H vs dE/dD per term on the octahedral decks, at each run's converged D.
+TEST(HamiltonianForces, S3Probe_OctahedralMultipoleHartreeH)
+{
+    auto frob=[](const auto& M){ double s=0.0; for (const auto& b : M) for (size_t i=0;i<b.rows();i++) for (size_t j=0;j<b.rows();j++) s+=b(i,j)*b(i,j); return std::sqrt(s); };
+    auto trace=[](const auto& H, const auto& X){ double t=0.0; for (size_t b=0;b<H.size();b++) for (size_t i=0;i<H[b].rows();i++) for (size_t j=0;j<H[b].rows();j++) t+=H[b](i,j)*X[b](i,j); return t; };
+    std::mt19937 rng(20261206);
+    std::uniform_real_distribution<double> u(-1.0,1.0);
+    const int nDir=3; const double h=1e-3;
+    auto worst=[&](const MoleculeCalculation& c, const std::vector<hmat_t<double>>& H, const std::string& entries, bool quadratic)
+    {
+        const auto D=ForceFacadeTests::Carry(c);
+        std::vector<std::remove_cvref_t<decltype(D)>> at;
+        std::vector<std::vector<hmat_t<double>>> dirs;
+        const std::vector<double> steps= quadratic ? std::vector<double>{h,-h} : std::vector<double>{h,-h,h/2,-h/2};
+        for (int n=0;n<nDir;n++)
+        {
+            auto dir=D.D;
+            for (auto& b : dir) for (size_t i=0;i<b.rows();i++) for (size_t j=i;j<b.rows();j++) b(i,j)=u(rng);
+            for (double st : steps)
+            {
+                auto x=D;
+                for (size_t b=0;b<x.D.size();b++) for (size_t i=0;i<x.D[b].rows();i++) for (size_t j=i;j<x.D[b].rows();j++) x.D[b](i,j)+=st*dir[b](i,j);
+                at.push_back(x);
+            }
+            dirs.push_back(dir);
+        }
+        const std::vector<double> E=ForceFacadeTests::TermEnergyAtEach(c, at, entries);
+        double w=0.0;
+        for (int n=0;n<nDir;n++)
+        {
+            const double* e=&E[n*steps.size()];
+            const double fd= quadratic ? (e[0]-e[1])/(2*h) : (4*(e[2]-e[3])/h-(e[0]-e[1])/(2*h))/3;
+            w=std::max(w, std::fabs(trace(H,dirs[n])-fd)/(frob(H)*frob(dirs[n])));
+        }
+        return w;
+    };
+    for (const std::string path : {"/home/janr/Code/qchem6-runs/SF6/mpplan-s3_SF6_AE_e5_multipole.json",
+                                   "/home/janr/Code/qchem6-runs/TeF6/mpplan-s3_TeF6_PP_e5_multipole.json",
+                                   "/home/janr/Code/qchem6-runs/TeF6/mpplan-s3_TeF6_AE_e5_multipole.json"})
+    {
+        nlohmann::json j=deck::LoadDeck(path, "");
+        j.erase("postSCF");
+        deck::RunSpec spec; deck::FromJson(j, spec);
+        auto calc=deck::Prepare(spec);
+        auto* c=dynamic_cast<MoleculeCalculation*>(calc.get());
+        ASSERT_TRUE(c) << path;
+        (void)c->Converge();
+        const auto D=ForceFacadeTests::Carry(*c);
+        const double eH=worst(*c, ForceFacadeTests::TermMatrices(*c, D, "Eee"), "Eee", true);
+        const double eX=worst(*c, ForceFacadeTests::TermMatrices(*c, D, "Exc"), "Exc", false);
+        std::printf("  [S3 H vs dE/dD] %s  converged %d  Hartree %.3e  XC %.3e  (worst of %d, scaled by |H| |dD|)\n",
+                    std::filesystem::path(path).stem().c_str(), int(c->IsConverged()), eH, eX, nDir);
+        std::fflush(stdout);
+    }
+}
 
```
