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

## Step 4: the keep-or-retire trial (design; results to follow here)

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
