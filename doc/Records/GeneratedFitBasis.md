# RECORD: Coulomb fit bases generated from the orbital basis, AutoAux against atomic Cholesky (lane H, 2026-12-26)

Step (2) of the OpenWork §3 row "The Gaussian RI-J fit misses ε".  A measurement and one recommendation, then the user's ruling (§1).  The first code it needed, integrals for
fit functions to l = 6, is §5.
Instrument: `scripts/generated_fitbasis.py` (PySCF 2.14 integrals; logs, JSON and densities in `~/Code/qchem6-runs/Q2/fitbasis/`).
Papers (`~/Code/reprints/AutoAux/`, cited, never copied here): Stoychev 2017 (AutoAux), Aquilante 2009 (aCD, acCD), Lehtola 2021 (pCD).

## 1. Recommendation

**Build the fit basis as the atomic Cholesky (aCD) of a polarized PARENT, with fit functions up to l = 4, and let the threshold τ be the ladder.
Do not use AutoAux.**

- **The parent** (user ruling 2026-12-26: *"What exponents to use? For 2 maybe just keep it simple for now ... copy the highest l exponents we know.
  Yes let's proceed."*) is the deck's own orbital basis plus **a copy of every shell of the element's highest l, one l higher**, with the same
  exponents and the same contraction.  No table, so it covers every element we have a basis for.
  - "Highest l" is per element, in the deck's own basis: O and F in `dzvp` copy d to f.  H in `dzvp` has s only, so its two s shells are copied to p;
    H in the molopt basis has a p, copied to d.
  - One l is added, not two.  All primitives of those shells are copied, not only the most diffuse one (§3b has the variants).
- **Why a parent**: products of the deck's own functions on one atom cannot describe the density between two atoms, whatever τ is (§3).
  The added shells supply the missing l; the Cholesky then picks what is needed.

dE in Ha (Cartesian function count), parent aCD at l ≤ 4:

| τ | H₂O AE | H₂O PP | CH₄ PP | SF₆ AE | TeF₆ PP | TeF₆ AE |
|---|---|---|---|---|---|---|
| 1e-5 | −2.7e-6 (173) | −6.4e-7 (224) | −1.8e-7 (329) | −4.5e-6 (845) | −1.1e-6 (841) | −3.8e-4 (1017) |
| 1e-6 | −2.6e-6 (192) | −6.4e-7 (224) | −1.7e-7 (335) | −3.6e-6 (981) | −6.9e-7 (895) | −1.5e-6 (1177) |
| 1e-7 | −2.1e-6 (202) | −6.4e-7 (227) | −1.7e-7 (338) | −3.4e-6 (997) | −6.3e-7 (904) | −3.8e-7 (1259) |

- **ε = 1e-5** is met by all six at τ = 1e-6 (five at 1e-5: TeF₆ AE needs the tighter τ).  **ε = 1e-6** is met by four at τ = 1e-7; H₂O AE stops
  at 2.1e-6 and SF₆ at 3.4e-6.
- **Against the def2-TZVPP parent** (the earlier recommendation, §3a): the same verdict at ε = 1e-5 with 0.7 to 1.01 times its functions.  At ε = 1e-6 def2
  is better on H₂O AE (9e-8); SF₆ misses with both.
- **The upgrade path to ε = 1e-6** (measured 2026-12-29, §8): one more l is not needed, a higher l cap is.  The same parent with fit functions to l = 6 at τ 1e-6 brings
  all six to 7.3e-7 or better, with 1.33 times the functions of l ≤ 4 (summed over the six).
- **Nested in τ**, so the error falls monotonically, and the bound of §4 still holds: the parent contains every product
  of the deck's functions (at l ≤ 4: for decks with at most d functions).
- **The cost of the choice**: at ε = 1e-5 the ladder of §1a needs fewer functions where it works (H₂O PP 151, CH₄ 224, TeF₆ PP 527).

- **aCD is the only Cholesky variant to pursue** (user 2026-12-26, relayed by the controller, after comparing the variants to the RKB ones: *"I suspect
  aCD is similar ... everything except aCD (full CD etc) is probably waste of time."*).  The controller's reading: no further work on acCD, pCD or
  full CD; their rows in §3 stay as evidence.  The data agree for acCD (same errors as aCD) and pCD (2-7× the functions); full CD was not measured.

**What qchem needs first** (no hub change as far as I can see):

1. **Fit functions up to l = 4: DONE**, to l = 6 (§5).
2. **A metric solve that tolerates condition numbers to about 1e13** (l ≤ 4; the largest is TeF₆ AE at τ 1e-7, 3e10 at τ 1e-6).  Nothing had to be
   dropped there, so an ordinary Cholesky solve may do; not tested in our code.
3. **A sharper error measure for the pilot**: measured 2026-12-29, one exact E_H at the converged D (§6).

**UF₆ is not covered yet.**  Uranium's 5f shell is occupied and f·f products reach degree 6, so l ≤ 4 cannot hold even its one-centre density.
The integrals now reach l = 6, and the copying rule needs no U exponents beyond the deck's.  What is missing is an orbital basis for U, which we do not ship.

### 1a. The alternative: our own polarization shells on the deck's aCD

One ladder of five nested rungs, the same for all six molecules (function counts are Cartesian):

| rung | τ, added l | H₂O AE | H₂O PP | CH₄ PP | SF₆ AE | TeF₆ PP | TeF₆ AE |
|---|---|---|---|---|---|---|---|
| r1 | 1e-3 | −4.3e-4 (70) | −7.9e-5 (93) | −2.1e-5 (120) | −1.1e-3 (452) | −3.2e-4 (457) | −2.2e-3 (565) |
| r2 | 1e-4 | −7.9e-5 (71) | −1.3e-5 (100) | −1.4e-5 (127) | −3.1e-4 (487) | −1.1e-5 (487) | −3.3e-4 (603) |
| r3 | 1e-5, l ≤ 2 | −2.4e-6 (162) | −7.4e-6 (151) | −7.7e-6 (224) | −1.4e-5 (575) | −8.2e-6 (527) | −1.1e-4 (699) |
| r4 | 1e-6, l ≤ 4 | −4.1e-7 (392) | −4.6e-7 (421) | −1.3e-7 (717) | −1.2e-5 (777) | −6.2e-7 (1035) | −1.4e-5 (888) |
| r5 | 1e-7, l ≤ 6 | −6.2e-8 (626) | −9.4e-8 (728) | −5.0e-8 (1200) | −6.9e-7 (1142) | −6.7e-8 (1660) | −1.6e-6 (1312) |

- **ε = 1e-5** is met at r3 by four molecules and at r5 by SF₆ and TeF₆ AE.  **ε = 1e-6** is met at r4 by four, at r5 by SF₆, and is just
  missed by TeF₆ AE (1.6e-6).
- The ladder is OURS, not from a paper: the rung positions, and the polarization step's two constants (exponents up to 40× the smallest,
  normalized residual above 0.1), were chosen on the four smaller molecules.  Treat them as calibrations to re-measure.
- **Why a parent is preferred** (written for the def2 one; the copied one has the same sizes): at l ≤ 4 this ladder stops at 1.2e-5 on SF₆ and never meets ε = 1e-5 there; from r4 it needs up to twice the functions
  on the light molecules; its metric is far worse conditioned (1e15 to 1e19 on CH₄ and H₂O PP, against 1e9); and its two constants are ours.

## 2. What was measured

- **Error**: E_RI − E_H(exact), Coulomb metric, unconstrained, at one fixed density.  It equals −½(Δρ|Δρ), so it is ≤ 0, and it can only
  shrink when functions are added to a set.  Hence nested rungs are monotone by theorem, others only by luck.
- **Molecules**: the Q2 decks' structures and bases (`dzvp` AE, `dzvp_molopt_sr_gth` PP).  H₂O AE uses OUR converged D; the others a PySCF LDA D.
- **References**: A2_coul (A1_coul for TeF₆, as A2 has no Te) and def2-universal-jkfit.  The latter's Te set belongs to a 28-electron ECP
  and has no core functions, so its TeF₆ AE number is not a fair reference and is left out.
- **Checks**: A2 on H₂O AE gives −9.40e-5 (step 1's number); our AutoAux equals PySCF's at the paper's settings; E_H matches our Q2 exact
  runs to 2e-5 on H₂O and CH₄ PP, and TeF₆ PP's total energy to 3.3 mHa (its SCF is spherical, ours Cartesian).

## 3. The sets compared

dE in Ha, then (Cartesian function count, l_max, condition number of the normalized metric).

| set | H₂O AE | H₂O PP | CH₄ PP | SF₆ AE | TeF₆ PP | TeF₆ AE |
|---|---|---|---|---|---|---|
| A2 / A1 | −9.4e-5 (70, 2, 4e5) | −1.2e-4 (70, 2, 4e5) | −3.6e-4 (96, 2, 5e5) | −1.8e-3 (309, 2, 6e6) | −1.1e-3 (259, 2, 2e5) | −9.8e-3 (259, 2, 2e5) |
| jkfit | −2.7e-5 (133, 4, 2e11) | −1.6e-5 (133, 4, 2e11) | −1.9e-5 (169, 4, 3e13) | −1.0e-4 (713, 4, 2e15) | −3.5e-6 (867, 5, 1e19) | not fair |
| **AutoAux**, paper | −2.5e-4 (145, 3, 6e12) | −2.8e-5 (262, 3, 8e12) | −3.0e-5 (382, 3, 1e13) | −2.6e-4 (949, 3, 4e13) | −2.9e-5 (705, 4, 3e14) | −1.1e-5 (1264, 4, 1e19) |
| ln β × 0.75 | −2.4e-4 (195) | −5.1e-5 (322) | −5.3e-5 (468) | −2.4e-4 (1264) | −1.0e-5 (901) | −1.1e-5 (1683) |
| ln β × 0.5 | −2.3e-4 (268) | −3.1e-5 (449) | −2.9e-5 (651) | −2.2e-4 (1748) | −9.1e-6 (1220) | −5.9e-6 (2363) |
| ln β × 0.35 | −2.3e-4 (374) | −2.1e-5 (610) | −2.4e-5 (877) | −1.9e-4 (2460) | −6.5e-6 (1707) | −5.2e-6 (3325) |
| ln β × 0.5, primitives, l+2 | −3.2e-7 (820, 5) | −1.5e-9 (2135, 5) | −1.7e-9 (3309, 5) | −4.2e-6 (3536, 5) | −2.2e-9 (4862, 6) | −3.0e-8 (5025, 6) |
| **aCD** 1e-2 | −6.7e-4 (59, 4, 1e4) | −1.6e-4 (90, 4, 4e5) | −1.7e-4 (113, 4, 5e5) | −2.5e-3 (378, 4, 3e5) | −1.8e-2 (371, 4, 4e6) | −1.2e-1 (448, 4, 3e6) |
| aCD 1e-3 | −4.3e-4 (70, 4, 7e4) | −7.9e-5 (93, 4, 5e5) | −2.1e-5 (120, 4, 5e5) | −1.1e-3 (452, 4, 8e5) | −3.2e-4 (457, 4, 4e7) | −2.2e-3 (565, 4, 3e8) |
| aCD 1e-4 | −7.9e-5 (71, 4, 1e5) | −1.3e-5 (100, 4, 9e5) | −1.4e-5 (127, 4, 3e7) | −3.1e-4 (487, 4, 3e8) | −1.1e-5 (487, 4, 2e8) | −3.3e-4 (603, 4, 2e10) |
| aCD 1e-5 | −5.9e-5 (84, 4, 6e8) | −1.1e-5 (103, 4, 2e6) | −1.0e-5 (137, 4, 6e7) | −1.4e-5 (575, 4, 6e9) | −8.2e-6 (527, 4, 2e8) | −1.1e-4 (699, 4, 3e10) |
| aCD 1e-6 | −5.8e-5 (94, 4, 1e9) | −1.1e-5 (103, 4, 2e6) | −1.0e-5 (140, 4, 6e7) | −1.3e-5 (647, 4, 1e10) | −7.9e-6 (545, 4, 2e8) | −1.5e-5 (768, 4, 4e10) |
| aCD 1e-8 | −5.7e-5 (100, 4, 1e9) | −1.1e-5 (109, 4, 1e8) | −1.0e-5 (140, 4, 6e7) | −1.2e-5 (691, 4, 2e10) | −6.7e-6 (560, 4, 6e10) | −3.0e-6 (911, 4, 1e15) |
| acCD 1e-5 | −5.9e-5 (84) | −1.1e-5 (103) | −1.0e-5 (137) | −1.4e-5 (575) | −8.1e-6 (527) | −9.2e-5 (699) |
| pCD 1e-5 | −4.6e-5 (230) | −3.5e-7 (713) | −1.9e-7 (966) | −9.4e-6 (1551) | −1.6e-7 (2439) | −5.1e-7 (2010) |
| aCD on primitives, 1e-6 | −4.6e-5 (181) | −4.3e-7 (576) | −1.9e-7 (775) | −1.1e-5 (1196) | −2.2e-6 (1787) | not run |
| ladder r4 (cond.) | 3e10 | 8e12 | 2e15 | 1e10 | 2e11 | 4e10 |
| ladder r5 (cond.) | 2e12 | 1e19 | 2e19 | 5e10 | 2e13 | 7e11 |

(A condition number near 1e19 only means "singular in double precision"; directions below 1e-13 relative were dropped in the solve.)

- **AutoAux has no ε knob, and is not a ladder.**  Its one natural knob, the density of the even-tempered progression, is not nested: on
  both small PP molecules a denser set is WORSE (−2.8e-5 → −5.1e-5; −3.0e-5 → −5.3e-5).  It barely moves H₂O AE and SF₆, because their
  floor is AutoAux's l cut.  Only primitives plus two more l get past the floor (below 1e-6, SF₆ 4.2e-6), at 5-20× aCD's function count.
- **aCD is a ladder**: monotone on every molecule over six decades.  It matches or beats jkfit's error with fewer functions on H₂O PP,
  CH₄ and SF₆; it does not on H₂O AE and TeF₆ PP.
- **acCD changes nothing but the contraction.**  Same sets, same errors to within 30%.  On these segmented bases it does not even save
  primitives (TeF₆ AE at 1e-5: 430 distinct contraction entries for aCD, 1079 for acCD), so it is not worth its extra code here.
- **What sets the floor?**
  - **The l cut, mainly, on the all-electron bases.**  Uncontracting leaves H₂O AE at −4.6e-5 and SF₆ at −1.1e-5; adding l removes it.
    H in `dzvp` has only s functions, so its one-centre products hold no p or d at all.  S needs l = 6 for 1e-6.
  - **Contraction and exponent variety, on the PP bases.**  There aCD on primitives, still at l ≤ 4, goes from −1.1e-5 to −4.3e-7 (H₂O)
    and −1.0e-5 to −1.9e-7 (CH₄), at about 5× the functions.  The ladder gets there with fewer.

**The generator checked against OpenMolcas** (built 2026-12-26; its runs in `~/Code/openmolcas-runs/H2O`; scripts in
`~/Code/qchem6-runs/Q2/fitbasis/openmolcas_check/`).  Water, cc-pVDZ.  OpenMolcas's own aCD sets were read from its `RICDLib` files and
evaluated by our instrument: **J only, one fixed D** (the RHF density).  Function count, then dE in Ha:

| threshold | 1e-3 | 1e-5 | 1e-6 | 1e-8 |
|---|---|---|---|---|
| OpenMolcas aCD | 92, −1.8e-5 | 103, −8.93e-6 | 109, −8.75e-6 | 124, −7.84e-6 |
| our aCD | 86, −5.8e-4 | 102, −8.88e-6 | 111, −8.71e-6 | 124, −7.87e-6 |

- **They agree** at 1e-5 and tighter, to 0.5% in the error.  At 1e-3 OpenMolcas keeps a few more functions (its Cholesky is weighted, which I
  did not trace) and is 30× better, so a loose `CDTH` is not our τ.
- **The floor is real, and it is J**: −7.8e-6, all of it two-centre (the one-centre error is 3e-12 for theirs, 4e-10 for ours).  OpenMolcas's RHF
  floor of about 15 μHa is J and K together.  So on this basis aCD meets ε = 1e-5 and never 1e-6.
- **AutoAux floors there too**: −1.7e-5 (169 Cartesian functions).
- **A script defect this check caught, fixed**: the shell reader kept only the first column of a general contraction.  cc-pVDZ has one;
  no basis in this record does, so §1 and §3 are unaffected (H₂O AE re-run, same table).

**What climbs past the floor** (same D; cc-pVDZ starts from −8.7e-6 with 111 functions at τ = 1e-6):

| route | functions | dE |
|---|---|---|
| uncontracted parent, τ 1e-6 (l ≤ 4) | 206 | −2.7e-6 |
| added l ≤ 4 / 5 / 6 on aCD(1e-8) | 190 / 253 / 337 | −2.7e-6 / −9.6e-7 / −4.2e-7 |
| polarized parent: aCD of cc-pVTZ, τ 1e-6 (l ≤ 6) | 410 | −2.7e-7 |
| polarized parent: aCD of cc-pVQZ, τ 1e-6 (l ≤ 8) | 939 | −5.2e-8 |
| `dzvp` H₂O AE: parent = `dzvp` + cc-pVTZ's higher-l shells, τ 1e-6 | 301 | −3.5e-7 |

The polarized parent was then run on all six molecules (§3a) and became the recommendation.

## 3a. The parent against the ladder

`scripts/generated_fitbasis.py --parent`; logs `<case>.parent.log`.  dE (function count, l_max, condition number).  The l ≤ 4 cut never offers higher products
to the Cholesky.  Cutting them afterwards was tried on water and CH₄: it keeps fewer functions, but loses the bound, and with QZVPP it was up to 2000× worse.

| set | H₂O AE | H₂O PP | CH₄ PP | SF₆ AE | TeF₆ PP | TeF₆ AE |
|---|---|---|---|---|---|---|
| ladder r3, uncut | −2.4e-6 (162, 4, 2e9) | −7.4e-6 (151, 4, 8e6) | −7.7e-6 (224, 4, 3e8) | −1.4e-5 (575, 4, 6e9) | −8.2e-6 (527, 4, 2e8) | −1.1e-4 (699, 4, 2e10) |
| ladder r4, uncut | −4.1e-7 (392, 4, 3e10) | −4.6e-7 (421, 4, 8e12) | −1.3e-7 (717, 4, 2e15) | −1.2e-5 (777, 4, 1e10) | −6.2e-7 (1035, 4, 2e11) | −1.4e-5 (888, 4, 4e10) |
| ladder r5, uncut | −6.2e-8 (626, 6, 2e12) | −9.4e-8 (728, 6, 1e19) | −5.0e-8 (1200, 6, 2e19) | −6.9e-7 (1142, 6, 5e10) | −6.7e-8 (1660, 6, 2e13) | −1.6e-6 (1312, 6, 7e11) |
| ladder r3, l ≤ 4 | −2.4e-6 (162, 4, 2e9) | −7.4e-6 (151, 4, 8e6) | −7.7e-6 (224, 4, 3e8) | −1.4e-5 (575, 4, 6e9) | −8.2e-6 (527, 4, 2e8) | −1.1e-4 (699, 4, 2e10) |
| ladder r4, l ≤ 4 | −4.1e-7 (392, 4, 3e10) | −4.6e-7 (421, 4, 8e12) | −1.3e-7 (717, 4, 2e15) | −1.2e-5 (777, 4, 1e10) | −6.2e-7 (1035, 4, 2e11) | −1.4e-5 (888, 4, 4e10) |
| ladder r5, l ≤ 4 | −4.0e-7 (395, 4, 3e10) | −4.5e-7 (427, 4, 8e12) | −1.3e-7 (717, 4, 2e15) | −1.2e-5 (799, 4, 1e10) | −5.4e-7 (1044, 4, 3e12) | −3.3e-6 (955, 4, 6e10) |
| TZVPP parent, uncut, τ 1e-5 | −9.8e-7 (278, 6, 4e9) | −4.9e-7 (271, 6, 6e8) | −1.2e-6 (373, 6, 2e8) | −4.1e-6 (1116, 6, 1e10) | −4.7e-6 (1203, 6, 3e8) | −4.7e-6 (1395, 6, 1e12) |
| TZVPP parent, uncut, τ 1e-6 | −3.5e-7 (301, 6, 4e9) | −2.3e-7 (273, 6, 7e8) | −1.6e-7 (383, 6, 3e9) | −1.8e-6 (1250, 6, 2e10) | −1.5e-7 (1285, 6, 9e9) | −3.7e-6 (1534, 6, 3e12) |
| TZVPP parent, uncut, τ 1e-7 | −5.1e-8 (332, 6, 5e9) | −2.3e-7 (273, 6, 7e8) | −1.6e-7 (387, 6, 4e9) | −2.0e-7 (1324, 6, 2e11) | −8.2e-8 (1331, 6, 3e11) | −1.4e-7 (1608, 6, 1e14) |
| TZVPP parent, l ≤ 4, τ 1e-5 | −1.4e-6 (239, 4, 1e9) | −1.2e-6 (222, 4, 4e7) | −2.2e-6 (318, 4, 3e7) | −3.7e-6 (851, 4, 6e9) | −7.0e-7 (875, 4, 8e8) | −1.2e-4 (974, 4, 6e9) |
| TZVPP parent, l ≤ 4, τ 1e-6 | −1.4e-7 (269, 4, 3e9) | −6.8e-7 (224, 4, 4e7) | −1.9e-7 (334, 4, 3e8) | −2.5e-6 (1030, 4, 4e10) | −6.3e-7 (917, 4, 2e10) | −1.6e-6 (1168, 4, 4e11) |
| TZVPP parent, l ≤ 4, τ 1e-7 | −9.3e-8 (308, 4, 1e11) | −5.7e-7 (227, 4, 8e7) | −1.9e-7 (338, 4, 6e8) | −2.5e-6 (1034, 4, 4e10) | −6.3e-7 (918, 4, 2e10) | −3.3e-7 (1215, 4, 1e12) |
| QZVPP parent, uncut, τ 1e-5 | −3.1e-7 (696, 8, 4e9) | −8.1e-7 (703, 8, 4e10) | −8.0e-8 (1013, 8, 1e9) | −2.2e-6 (2456, 8, 9e9) | −7.0e-6 (2553, 8, 4e9) | −3.1e-4 (2706, 8, 9e10) |
| QZVPP parent, uncut, τ 1e-6 | −2.6e-8 (787, 8, 3e10) | −3.6e-7 (802, 8, 2e11) | −1.8e-8 (1181, 8, 2e10) | −3.4e-7 (2658, 8, 3e10) | −2.4e-6 (2964, 8, 9e10) | −3.8e-6 (2957, 8, 1e11) |
| QZVPP parent, uncut, τ 1e-7 | −8.2e-9 (877, 8, 1e11) | −3.0e-9 (810, 8, 2e11) | −5.3e-10 (1231, 8, 1e11) | −4.2e-8 (2958, 8, 2e11) | −8.4e-9 (3059, 8, 2e12) | −2.1e-7 (3298, 8, 5e13) |
| QZVPP parent, l ≤ 4, τ 1e-5 | −1.4e-7 (459, 4, 2e9) | −3.0e-8 (431, 4, 2e10) | −4.1e-8 (703, 4, 3e9) | −4.0e-6 (1127, 4, 2e10) | −2.2e-7 (1216, 4, 1e10) | −3.1e-5 (1246, 4, 5e10) |
| QZVPP parent, l ≤ 4, τ 1e-6 | −6.8e-8 (533, 4, 3e10) | −2.8e-8 (437, 4, 6e10) | −2.5e-8 (704, 4, 6e9) | −1.7e-6 (1248, 4, 3e11) | −2.0e-7 (1341, 4, 2e11) | −4.1e-6 (1402, 4, 1e11) |
| QZVPP parent, l ≤ 4, τ 1e-7 | −2.3e-8 (556, 4, 2e11) | −2.6e-8 (439, 4, 6e10) | −1.2e-8 (708, 4, 6e9) | −1.3e-6 (1356, 4, 4e11) | −1.6e-7 (1395, 4, 6e12) | −5.1e-7 (1514, 4, 6e11) |

- **A bigger parent does not pay.**  def2-QZVPP costs more functions at every τ, and at l ≤ 4 still leaves SF₆ at 1.3e-6.  Uncut it has l = 8.
- **A larger parent at a loose τ can be worse than a smaller one** (TeF₆ AE, τ = 1e-5, uncut: −4.7e-6 with TZVPP, −3.0e-4 with QZVPP).  Rungs are nested in τ, not across parents, so fix the parent first.
- **For H, C, O, F, S** the def2-TZVPP and cc-pVTZ shells of higher l are the same exponents, so §3's water test is this same rule.

## 3b. Which exponents to copy, and how many l

`scripts/generated_fitbasis.py --copy`; logs `<case>.copy.log`, l ≤ 4 throughout.  dE (function count, condition number).  **last** = only the most diffuse
exponent of the highest-l shells, as one primitive.  **shells** = every highest-l shell as it stands.  **all** = every distinct exponent of those
shells, uncontracted.  **+n** = copied to l+1 ... l+n.

| parent, τ | H₂O AE | H₂O PP | CH₄ PP | SF₆ AE | TeF₆ PP | TeF₆ AE |
|---|---|---|---|---|---|---|
| last+1, τ 1e-5 | −2.0e-5 (145, 1e7) | −7.4e-6 (187, 5e6) | −7.5e-6 (285, 3e8) | −4.5e-6 (845, 6e9) | −9.2e-7 (807, 2e10) | −1.0e-4 (950, 3e10) |
| last+1, τ 1e-6 | −1.9e-5 (164, 6e7) | −6.8e-6 (202, 4e7) | −5.3e-6 (325, 8e9) | −3.6e-6 (981, 1e10) | −9.2e-7 (807, 2e10) | −1.1e-5 (1088, 8e11) |
| last+1, τ 1e-7 | −1.8e-5 (166, 2e8) | −3.7e-6 (233, 4e9) | −3.4e-6 (338, 8e9) | −3.4e-6 (997, 1e10) | −6.9e-7 (904, 3e12) | −7.7e-7 (1136, 8e11) |
| last+2, τ 1e-5 | −2.4e-6 (234, 5e18) | −6.4e-6 (237, 2e7) | −3.1e-6 (400, 2e9) | −2.1e-6 (950, 2e11) | −9.2e-7 (807, 2e10) | −1.0e-4 (1040, 3e10) |
| last+2, τ 1e-6 | −2.4e-6 (247, 5e18) | −6.4e-6 (240, 4e7) | −2.4e-6 (416, 2e10) | −1.6e-6 (1065, 4e11) | −9.2e-7 (807, 2e10) | −1.1e-5 (1148, 6e11) |
| last+2, τ 1e-7 | −2.3e-6 (270, 6e18) | −2.8e-6 (318, 8e9) | −1.4e-6 (493, 3e10) | −1.3e-6 (1202, 8e12) | −6.9e-7 (904, 3e12) | −4.8e-7 (1325, 2e12) |
| shells+1, τ 1e-5 | −2.7e-6 (173, 2e7) | −6.4e-7 (224, 5e8) | −1.8e-7 (329, 1e9) | −4.5e-6 (845, 6e9) | −1.1e-6 (841, 8e9) | −3.8e-4 (1017, 2e9) |
| shells+1, τ 1e-6 | −2.6e-6 (192, 7e7) | −6.4e-7 (224, 5e8) | −1.7e-7 (335, 5e9) | −3.6e-6 (981, 1e10) | −6.9e-7 (895, 9e9) | −1.5e-6 (1177, 3e10) |
| shells+1, τ 1e-7 | −2.1e-6 (202, 3e8) | −6.4e-7 (227, 9e8) | −1.7e-7 (338, 5e9) | −3.4e-6 (997, 1e10) | −6.3e-7 (904, 4e12) | −3.8e-7 (1259, 3e13) |
| shells+2, τ 1e-5 | −5.2e-7 (342, 7e18) | −2.2e-7 (324, 3e9) | −3.0e-8 (478, 2e9) | −2.1e-6 (950, 2e11) | −5.8e-7 (961, 6e11) | −1.2e-5 (1152, 3e9) |
| shells+2, τ 1e-6 | −3.8e-7 (373, 8e18) | −2.2e-7 (324, 3e9) | −2.7e-8 (505, 2e10) | −1.6e-6 (1065, 4e11) | −2.9e-7 (1105, 7e11) | −7.6e-7 (1311, 1e12) |
| shells+2, τ 1e-7 | −1.3e-7 (430, 9e18) | −1.8e-7 (327, 4e9) | −2.7e-8 (508, 2e10) | −1.3e-6 (1202, 8e12) | −2.9e-7 (1114, 1e15) | −1.9e-7 (1521, 7e13) |
| all+1, τ 1e-5 | −7.4e-7 (267, 5e7) | −1.0e-7 (782, 1e12) | −8.4e-9 (1300, 6e10) | −4.5e-6 (845, 6e9) | −1.3e-6 (1510, 1e11) | −1.4e-5 (1158, 6e10) |
| all+1, τ 1e-6 | −5.4e-7 (300, 1e8) | −1.9e-8 (851, 2e12) | −3.4e-9 (1422, 8e12) | −3.6e-6 (981, 1e10) | −2.6e-7 (1797, 2e12) | −4.3e-6 (1328, 2e11) |
| all+1, τ 1e-7 | −5.1e-7 (326, 4e8) | −1.1e-8 (918, 2e12) | −3.4e-9 (1521, 2e13) | −3.4e-6 (997, 1e10) | −2.6e-7 (1807, 2e12) | −9.9e-7 (1361, 5e11) |
| all+2, τ 1e-5 | −4.9e-7 (652, 9e18) | −3.2e-8 (971, 9e13) | −9.2e-9 (1603, 9e13) | −2.1e-6 (950, 2e11) | −1.2e-7 (2005, 6e17) | −1.2e-6 (1398, 1e15) |
| all+2, τ 1e-6 | −1.1e-7 (723, 1e19) | −8.7e-9 (1080, 1e18) | −2.1e-9 (1790, 4e16) | −1.6e-6 (1065, 4e11) | −1.2e-7 (2186, 2e19) | −7.2e-7 (1502, 1e15) |
| all+2, τ 1e-7 | −1.8e-8 (822, 1e19) | −8.5e-9 (1212, 2e19) | −1.8e-9 (1974, 7e16) | −1.3e-6 (1202, 8e12) | −1.1e-7 (2392, 2e19) | −1.9e-7 (1709, 2e19) |

- **last+1 is too thin**: H₂O AE stops at 1.8e-5 and TeF₆ AE is at 1.1e-5 at τ = 1e-6.
- **shells+1 is the simplest rule that meets 1e-5 on all six.**
- **These are fixed rules; no exponent is fitted, scaled or tuned** (user 2026-12-26, relayed by the controller: *"So far we have steered clear of
  optimizing exponents in the project! I think with good reason."*).  Between rules that meet ε the simpler one is taken, not the one with the smaller error.
- **all** costs up to 4.5 times the functions (CH₄) for accuracy below any ε we ask.
- **+2** pays off only for ε near 1e-6.
- **The condition numbers of 5e18 and above on H₂O AE were a defect of the script, fixed 2026-12-29**: it kept one function twice.  When single primitives are copied to several l,
  s·d and p·p are the same function (r² with the exponent a+b), and the selection by component could keep both.  With duplicates merged, "shells+2" on H₂O AE has condition 9e8 (τ 1e-6)
  and the same error.  The H set of `dzvp` had one duplicate at +2; no set at +1 with l ≤ 4 has any, so the recommended sets and the tables' errors stand.  The "all" and
  "last" rows above were not re-run; their large condition numbers have the same likely cause.
- On SF₆ the three choices coincide, because the d shells of S and F are single primitives.

## 4. ε → τ: the bound, and separately the calibration

**The bound (rigorous, one-centre part only).**  Let P be the Coulomb-metric projector on the fit space, and Δ_μν = ((1−P)μν|(1−P)μν).
Pivoted Cholesky stops when the largest residual diagonal is ≤ τ, so Δ_μν ≤ τ for every product of two normalized AOs on one atom.
Fit functions on the other atoms can only lower Δ_μν.  With ρ₁ = Σ D_μν μν over one-centre pairs, the triangle inequality in the Coulomb norm gives

    ‖(1−P)ρ₁‖ ≤ Σ |D_μν| √Δ_μν                                      (1)
    δE₁ = ½‖(1−P)ρ₁‖² ≤ ½ S₁² τ,   S₁ = Σ_one-centre |D_μν|          (2)     hence  τ(ε) = 2ε / S₁²
    δE₁ ≤ ½ (Σ |D_μν| √Δ_μν)²      with the Cholesky's own Δ_μν      (3)     sharper: needs D, not only S₁

For the whole density, √δE ≤ √δE₁ + √δE₂.  **δE₂ has no such bound**: the atomic Cholesky never sees a two-centre product (Aquilante 2009
says the same).

**The calibration (empirical), η = delivered δE₁ / bound**, over τ = 1e-2 … 1e-7 (33 points; errors under 1e-10 left out as roundoff):

| | H₂O AE | H₂O PP | CH₄ PP | SF₆ AE | TeF₆ PP | TeF₆ AE |
|---|---|---|---|---|---|---|
| S₁ | 13.8 | 9.1 | 6.4 | 98.5 | 57.4 | 222.1 |
| η(2), τ = 1e-3 | 2.5e-3 | 3.3e-3 | 2.2e-5 | 2.2e-4 | 1.9e-4 | 8.1e-5 |
| η(2), τ = 1e-5 | 3.0e-4 | 1.6e-5 | < 1e-9 | 2.1e-5 | 9.5e-5 | 4.2e-4 |
| η(2), τ = 1e-7 | 4.0e-4 | 1.4e-3 | < 1e-8 | 6.4e-5 | 4.8e-3 | 7.7e-5 |

- **η(2)**: largest 4.8e-3, geometric mean 1.7e-4, spread a factor 6 either way (0.79 in log10).
- **η(3)**: largest 1.0 (H₂O PP, where one pair carries the whole residual), geometric mean 1.8e-2, spread a factor 8.  **So (3) cannot be calibrated down.**
- **The map**: τ(ε) = 2ε / (η S₁²) with η = 5e-3, the largest seen.  At ε = 1e-5 that is 2e-5 (H₂O AE), 4e-7 (SF₆), 1e-6 (TeF₆ PP), 8e-8 (TeF₆ AE).
  Uncalibrated it is 200× smaller.  With this spread the map is good for choosing the pilot's STARTING rung, not for certifying the answer.

## 5. What l do our integrals support?

**Fit functions up to l = 6, since 2026-12-26 (lane H, 83b77cdc5).**  Before that: l = 3.

- The one tight limit was `Hermite1`'s fixed table, which both Coulomb integrals use for the fit function.  It now holds l ≤ 6 (392 bytes
  a primitive instead of 128).  l = 6 needs 2 + 2 + 6 = 10 of the Boys table's 16 with d orbitals, 12 with f.
- Two other tables on the path were guarded by an `assert` only, which is dead in Release: the Hermite index lists (`Ω::GetNMLs`, held to 10, now 12)
  and the double factorials of the normalization and the charge (l ≤ 6).  Both now throw.  Everything else is sized per call, the derivative
  code included.
- **Gates** (`M_LibCint.C`): ⟨ab|k⟩ with s to f orbitals and (k|l), fit l = 0 to 6, equal libcint's to 1e-13 of the largest entry.  Their geometry
  pullbacks at l = 4, 5, 6 equal libcint's to 1e-12.  They run in the asserts-live tier too.
- **Spherical decks** use the same Cartesian integrals through the solid-harmonic transform, which is generated for l ≥ 4.  Not gated at l = 6 here.
- An orbital basis with d needs degree-4 products (d·d); one with f needs 6.

**Why the Coulomb fit refused the libcint engine** (until 2026-12-31, `IntegralEngineDesign.md` step 4).  `CoulombFitFromFile` throws because `PG_LibCint` was built for Hartree-Fock only: its orbital block does
not derive the DFT face, and there is no libcint fit block.  The integrals are not the obstacle.  Lifting it takes:

1. `PG_LibCint::Orbital_IBS` derives `Gaussian::Orbital_DFT_IBS<evaluator>`.  That mixin already has the branch for an evaluator that
   delivers whole matrices, and libcint's `RepulsionThreeC_Matrix` / `OverlapThreeC_Matrix` exist.
2. A libcint `EFit_IBS`: (k|l) exists (`RepulsionTwoC_Matrix`); the charges and the cross metric (k|l') between two fits are missing.
3. Spherical mode: the 2- and 3-centre builders are Cartesian only, and the 3-centre one guards that with an assert.
4. Forces, if wanted: the gradients exist (Cartesian) but are not wired to the pullback faces.

It implements existing faces, so I expect no hub change.  It belongs to the open libcint-engine sprint (OpenWork §3), not to this fit basis: as an
independent check libcint already serves at the evaluator level.

Our own ladder cut to l ≤ 3 and l ≤ 4, at r5:

| | H₂O AE | H₂O PP | CH₄ PP | SF₆ AE | TeF₆ PP | TeF₆ AE |
|---|---|---|---|---|---|---|
| l ≤ 3 | −2.0e-6 | −4.3e-6 | −3.8e-6 | −2.6e-4 | −2.9e-5 | −6.1e-5 |
| l ≤ 4 | −4.0e-7 | −4.5e-7 | −1.3e-7 | −1.2e-5 | −5.4e-7 | −3.3e-6 |

## 5a. The generator in the library

`qchem.BasisSet.Gaussian.AtomicCholeskyFit` (`src/BasisSet/Gaussian/AtomicCholeskyFit.C`), 2026-12-26; since 2026-12-31 it computes with the run's engine and makes the same sets with either.  Input: one element's
orbital LMultiplets, τ and the l cap.  Output: fit LMultiplets, in the convention of a basis file.  It knows no molecule, density, SCF or deck; a run reaches it through the fit factory (section 12).

- **The integrals.**  The product of two contracted functions on one centre is itself a Cartesian contracted function, so the four-centre
  (μν|λσ) of one atom IS our two-centre fit metric over the candidate products.  No four-centre code is involved.
- **The memory.**  Our element-wise (k|l) keeps every primitive pair in a store.  Products carry many primitives (up to 28 each in molopt), so the
  generator uses a block of the same formula that keeps nothing (since 2026-12-31 the engine's `Coulomb2C`, on `GaussianRF::Repulsion2CGroupBlock`).
- **How many l the parent adds is a field of the recipe**, `AtomicCholeskyRecipe::addedL`, beside τ and the l cap (2026-12-29; user: *"I think this should be and advanced user knob, as
  opposed to hard coded"*).  1 by default, today's rule; 0 fits the products of the deck's own functions only; 2 is §3b's "shells+2".
  - It is to be an EXPERT deck key.  The key comes with the wiring; there is none yet.
  - It works together with the l cap: a copy above the cap makes no product that is offered, so a larger value then changes nothing.
  - A value that copies an LMultiplet beyond l = 6, where the integrals stop, is refused by name, with the most it can add.
- **One function is one candidate**: products of two pairs that are the same function (§3b) are merged before the Cholesky, here and in the script.
- **Nested rungs**: the set is returned in the order the Cholesky selects it, so a looser τ gives a prefix of a tighter one's.
- **The cache** (`AtomicCholeskyFits`) is an object its owner will hold, keyed on the numbers: exponents, coefficients, τ, l cap.  No process-wide static.
- **Refusals** (an `Outcome` with the reason): a product beyond l = 6 (naming the two LMultiplets), malformed input, and a τ below the Cholesky's own roundoff.
- **Gates** (`M_AtomicCholeskyFit.C`, against `tools/oracle/generated_fitbasis.json`, written by `scripts/generated_fitbasis.py --gate`):
  the sets of H, O, F, S, Te (all-electron) and H, C, O, F, Te (PP) at τ 1e-5 and 1e-6 are the script's, LMultiplet by LMultiplet; so are those with
  0 and 2 added l at τ 1e-6 (l ≤ 4 for all, l ≤ 6 for the light all-electron ones and PP hydrogen); E_RI − E_H at the script's
  densities agrees to 1e-9 Ha on H₂O AE (173 and 192 functions) and H₂O PP (224).
- **Cost per element**, serial: under 0.1 s for the light all-electron ones, 0.2 to 1.4 s for the PP ones, 5.4 s for Te all-electron.

## 5b. The metric solve: no explicit inverse

Until 2026-12-26 our Coulomb fit solved G c = p as c = G⁻¹p with an explicit inverse (`Fit_IBS::MakeInvRepulsion`, `blazem::inv`), and the table took E = ½cᵀGc.  **That is not the energy we report** (corrected below).  That solve and three others were
run on the same G and p and judged against an 80-bit Cholesky of the same matrix.  Errors in Ha, the worse of two runs (PySCF's G and ours, which differ by roundoff only):

| set | functions | cond (our normalization) | inverse: robust energy (what we report) | inverse: ½cᵀGc | Cholesky: ½cᵀGc |
|---|---|---|---|---|---|
| tabulated A2, H₂O AE | 70 | 3.8e6 | < 1e-14 | 9e-10 | < 1e-13 |
| tabulated A2, SF₆ AE | 309 | 1.5e7 | < 1e-14 | 2e-8 | 1e-13 |
| tabulated A1, TeF₆ AE | 259 | 1.3e8 | < 1e-14 | 2e-8 | 6e-13 |
| generated τ 1e-6, H₂O AE | 192 | 1.9e8 | < 1e-14 | 4e-8 | 1e-14 |
| generated τ 1e-6, SF₆ AE | 981 | 1.2e10 | 7e-13 | 1.7e-5 | 5e-14 |
| generated τ 1e-6, TeF₆ PP | 895 | 1.5e10 | 1e-13 | 9e-6 | 5e-14 |
| generated τ 1e-6, TeF₆ AE | 1177 | 4.7e11 | 2e-10 | 1.4e-3 | 2e-12 |
| generated τ 1e-7, TeF₆ PP | 904 | 2.9e12 | 4e-8 | 6e-3 | 2e-12 |
| generated τ 1e-7, TeF₆ AE | 1259 | 2.2e14 | **3e-5** | 0.50 | 6e-13 |

- **CORRECTION (lane H 2026-12-26, after the change).**  This section first said the inverse "spends the whole ε" at τ 1e-6, with errors of 1e-5 to 0.5 Ha.  Those are errors of ½cᵀGc.
  `Vee_FitDunlap::GetEnergy` reports Dunlap's robust pᵀc − ½cᵀGc, which is second order in the error of c.  At fixed D and with no charge constraint, the inverse cost it at most
  2e-10 Ha at τ 1e-6, and passed ε = 1e-5 on one set only, TeF₆ AE at τ 1e-7.  SF₆ all-electron on A2 gives the same SCF energy to 1e-10 Ha before and after the change.
- **What the solve does buy**: c itself.  The inverse's c is off by up to 2e-5 at τ 1e-6 and 8e-3 at τ 1e-7 in the Coulomb norm, and the Fock matrix is first order in it; Cholesky's is
  off by 5e-9 at worst.  No SCF on a generated set was run with the inverse, so the effect on convergence is not measured.
- **The matrix is fine; the inverse is the defect.**  A Cholesky solve of the same G gives ½cᵀGc to 2e-12 at every condition number met, and needs no dropped directions.  An inverse
  made from the Cholesky factor (`dpotri`) is as bad, so it is the act of inverting, not which routine does it.
- **Our G is as good as PySCF's**: solved properly, the two energies agree to 1.4e-11 Ha.  Normalizing the functions in the Coulomb metric instead lowers cond by up to 17×, and changes nothing for the Cholesky solve.
- **PySCF is not the better solver by default**: this study's own eigenvalue solve, cut at 1e-13, drops one direction on TeF₆ AE at τ 1e-7 and is then 2e-9 off (harmless here).
- **DONE (lane H 2026-12-26; user ruling on the hub face the same day: "Yes, replace it")**: `FIT_CD_NonOrtho::InvRepulsion()` is now `SolveRepulsion(p)`, and no inverse of
  the Coulomb metric is formed anywhere.  `Fit_IBS` caches a `CoulombMetricSolver` (`qchem.BasisSet.CoulombMetricSolver`): the Cholesky factor, or the kept modes X = V w^(-1/2)
  of a truncated metric, answering X(Xᵀp).  Atoms keep their truncation (floor 1e-12, the same report lines); an atom that drops no mode takes Cholesky like every other family.
- **A metric with no solve is a refusal**: a pivot not above n·ε·G_kk is linear dependence, and the facades answer with policy `CoulombFitMetric`, naming the fit set.
  The smallest pivot of the sets above is 1.1e-9 of its G_kk, against a floor of 2.8e-13, so no measured set is near it.
- **A trap for anyone re-measuring this**: Blaze turns the expression `inv(G)*p` into a solve.  The inverse's error shows only when the inverse is a named matrix, as it was in the code.
- `InvOverlap` (the Vxc fit) is still an explicit inverse and was not measured.
- **Cost**, one thread, random matrices of the size (ms): at 309 functions the inverse took 2.8 to form and 0.016 to apply, Cholesky 0.5 and 0.067 to solve; at 895, 43 and 0.13 against 9 and 0.55.
  So the factor is about 5× cheaper once per geometry and each fit 4× dearer, under 1 ms either way.  Whole run, SF₆ AE dzvp LDA (7 iterations): SCF 2.1-2.2 s before, 1.9 s after,
  with other jobs on the box, and "before" is main, without §5c's metric build too: no measurable cost.
- **Short tier against land169** (2812/2812 pass): ten tests moved.  Energies: SL_U +5.0e-10 (on −25658 Ha) and SL_Xe −1.0e-10, two tests each, whose gap to the independent radial
  Poisson J is unchanged (−4.50 and −2.70 μHa).  Iteration counts only: SG_U 28→27 (two tests, gap −5.18 μHa unchanged), DZVP O₂ triplet LDA (13→14 in two tests, 26→23 in the panel case)
  and SavedDensity's O₂ (40→35), energies the same to 1e-10 Ha.  The atoms' truncation lines are identical, count and floor.

Data and scripts: `~/Code/qchem6-runs/Q2/fitbasis/metric/` (`dump.py`, `judge.py`, `judge.log`, `robust.py`, `robust.log`, the scratch probe `ZZ_MetricProbe.C`).

## 5c. The metric's build: no primitive-pair store

2026-12-26.  `PG_Cart::MakeRepulsion2C` now builds the metric by LMultiplet blocks (`GaussianRF::Repulsion2CBlock`), keeping no primitive-pair table, threaded by rows
(the same bits at any thread count).  TeF₆ PP at τ 1e-6, 895 functions:

| route | wall, serial | wall, 4 threads | memory kept |
|---|---|---|---|
| element by element through the store (before) | 65 to 68 s | not threaded | 0.50 GB |
| blocks | 9.5 s | 4.3 s | 7 MB (the matrix) |

- The two matrices agree to 7e-15 relative to √(G_ii G_jj).  The box was shared, so the times are good to perhaps 20 %.
- **An earlier estimate here, about 3 GB, was wrong.**  It counted 1875 primitives, but the store shares equal ones and holds 525.
- The block does the ket's Hermite sum once for all bra components and skips the coefficients that parity makes zero; before that it took 47 s.
- `MakeRepulsion(b)` with the basis itself, which the self-energy asks for, repeated the whole build in a second store.  It now copies the cached metric.
- **Tabulated sets have SP blocks**: one radial of L = 1 also carries an s component, so a block's components may mix l.  The first version took the ket's sign from the
  radial's L and flipped those elements; the libcint gate caught it, and the block gate now mixes l too.
- **Short tier against land168**: no energy moved by 1e-10 Ha; five iteration counts moved (40→39, 20→19, 22→21, 13→15, 26→25), all molecules with a Coulomb fit, four of them O₂.
  Judged roundoff: random nudges of 1e-15 (relative) on the new metric's elements, four seeds, move the same five counts by as much or more, at the same energies to 1e-10 Ha.
- **Still on the store**: the overlap metric of the same block (`MakeOverlap2C`), which a Coulomb fit builds when a field is projected (`InvOverlap` in `ConstrainedFF::ProjectField`):
  0.44 GB and 22 s on this set.  A spherical FILE set still builds its metric element by element, once; a generated one uses the Cartesian block's (section 12).

## 6. How to certify a rung

**Recommendation (lane H 2026-12-29): compute E_H exactly, once, at the converged D, and subtract each rung's fitted energy.**  The exact E_H is in the library
(`Fitting::ExactHartree`) and drives the iteration log's `fit/ε` column (below); certifying the rungs of a generated basis with it waits for that basis's wiring.

- **One number serves the whole ladder.**  δE = E_H − E_RI at a fixed D, and E_H does not depend on the fit basis.  So one exact E_H per density certifies
  every rung tried at it.  It is one scalar: no J matrix.
- **It bounds the run's total energy error, from above.**  With D′ the converged density of the run on the fit, and E_exact, E_RI the two total-energy functionals:
  E_exact(min) ≤ E_exact(D′) = E_RI(min) + δE(D′), and E_RI ≤ E_exact at every D, so 0 ≤ E_exact(min) − E_RI(min) ≤ δE(D′).  This needs D′ converged, an unconstrained fit, and both runs in the same state.
  Q2's pairs of runs agree, total-energy error against δE: H₂O AE 9.44e-5 / 9.48e-5, CH₄ 3.60e-4 / 3.63e-4, SF₆ 2.82e-3 / 2.92e-3, TeF₆ AE 9.94e-3 / 9.97e-3.
- **It needs no four-index integrals.**  Write ρ in Hermite Gaussians on its primitive-pair centres, merge pairs with equal exponent and centre, and sum
  ½ Σ_pq over those (McMurchie-Davidson; the "J engine"), screened by Schwarz, with the dropped bound added up and reported.  Prototype:
  `~/Code/qchem6-runs/Q2/fitbasis/hermite/` (`j.cpp`, 1 thread, cut 1e-12, shared box):

| | H₂O AE | H₂O PP | CH₄ PP | SF₆ AE | TeF₆ PP | TeF₆ AE | C₂₀ alkane AE (384 AOs) |
|---|---|---|---|---|---|---|---|
| time, s | 0.02 | 0.04 | 0.15 | 1.3 | 0.33 | 2.2 | 49 |
| off PySCF's E_H, Ha | ≤ 5e-10 | ≤ 5e-10 | ≤ 5e-10 | ≤ 5e-10 | ≤ 5e-10 | ≤ 5e-10 | 3e-9 |

  For comparison, `coulombAudit` (our four-centre J) took 12.7 s on SF₆ and 85 to 88 s on TeF₆ in the Q2 logs.
- **Its cost grows about as the square of the molecule** (C₅ 2.6 s, C₁₀ 12.4 s, C₂₀ 49 s).  Cutting at 1e-10 on 4 threads brings C₂₀ to 8 s, at an error of 1e-6.
  Where it is too slow, use the mesh on Δρ below.

### In the library: the `fit/ε` column

`Vee_FitDunlap` asks for E_H once per density it is refreshed for and files E_H less the fitted energy as `ErrorSource::CoulombFit`; the log prints it over
ε × atoms (`ErrorColumns.md`).  It gates nothing.  The exact sum may leave out at most 1e-7 Ha (a counted bound).  The kernel takes 8 partners at a time, which with
that tolerance made SF₆ 0.62 → 0.26 to 0.30 s.  Orbitals above l = 4 are not in its tables: such a run shows `----`.

At the converged D it equals our four-centre J's error (`coulombAudit`) to every digit that prints: H₂O AE 9.485e-5, CH₄ 3.628e-4, SF₆ 1.925e-3, TeF₆ PP 1.215e-3 Ha.
(The δE used elsewhere in this section are at PySCF's densities, 0.4 to 6 % lower.)

Cost, seconds, tabulated A1/A2 fit, ε 1e-5, 1 thread | 4 threads.  "Iteration" is one SCF iteration without the measure; "run" is the whole run with it, its three
to ten measures in the mesh pilot included:

| | iteration | one measure | all measures | run | share of the run |
|---|---|---|---|---|---|
| H₂O AE | 0.038 \| 0.031 | 0.003 \| 0.001 | 0.04 \| 0.01 | 2.1 \| 1.3 | 2 % \| 1 % |
| H₂O PP | 0.042 \| 0.034 | 0.007 \| 0.003 | 0.10 \| 0.04 | 3.3 \| 2.5 | 3 % \| 2 % |
| CH₄ PP | 0.096 \| 0.063 | 0.035 \| 0.011 | 0.45 \| 0.14 | 9.1 \| 6.0 | 5 % \| 2 % |
| SF₆ AE | 0.049 \| 0.039 | **0.30 \| 0.084** | 4.2 \| 1.2 | 10.4 \| 5.7 | **40 % \| 21 %** |
| TeF₆ PP | 0.45 \| 0.18 | 0.076 \| 0.027 | 1.1 \| 0.40 | 45 \| 30 | 3 % \| 1 % |
| TeF₆ AE | 0.63 \| 0.28 | 0.56 \| 0.14 | 13.4 \| 3.5 | 80 \| 31 | 17 % \| 11 % |
| C₅H₁₂ AE | 0.9 \| 0.4 | 0.55 \| 0.14 | 9.8 \| 2.5 | 103 \| 41 | 10 % \| 6 % |
| C₁₀H₂₂ AE | 4.0 \| 1.6 | 3.0 \| 0.75 | 53 \| 13 | 473 \| 199 | 11 % \| 7 % |

These are DIIS runs.  Under GDM the line search's trial densities are measured too, about one more per iteration (9 trials in 11 iterations on H₂O AE, 10 in 12 on CH₄,
8 in 9 on SF₆), which makes it 3 %, 10 % and 55 % of those runs on 1 thread.  Nothing tells the term a trial from a row, and a signal through the Hamiltonian would be a hub change.

So it is a few per cent with a pseudopotential, and costs up to about one more iteration per iteration all-electron; SF₆, whose iterations are unusually short, is the bad case
(six iterations' worth each).  Not built: an incremental E_H from the change of D, which would shrink as the SCF converges.

### The candidates, against the exact δE

`scripts/fit_error_measures.py`; logs and JSON `~/Code/qchem6-runs/Q2/fitbasis/<case>.measures.*`.  Six molecules × (one tabulated set + 18 generated sets of §8) = 114 points, δE from 2.4e-9 to 9.8e-3 Ha.
Candidate / exact; below 1 it reads LOW, the dangerous side:

| candidate | what it is | min | median | max | reads low |
|---|---|---|---|---|---|
| exact E_H − E_RI | the recommendation | 1 | 1 | 1 | never |
| mesh Poisson of **Δρ**, (80, 434) | ½∫Δρ V[Δρ] | 0.94 | 0.998 | 1.001 | 72 %, by 6 % at most |
| the same, (50, 194) | | 0.67 | 0.97 | 1.12 | 92 %, by 12 % at most for δE > 1e-8 |
| `pairs` | ½(Σ_AB ‖Δρ_AB‖)², atom pairs: an upper bound (triangle inequality) | 1.6 | 8.8 | 211 | never |
| `diag` | ½Σ_AB ‖Δρ_AB‖², no cross terms: an estimate | 0.52 | 1.2 | 8.8 | 20 % |
| `AO` | §4's eq. (3) over all orbital pairs: an upper bound | 5 | 157 | 1e4 | never |
| the next rung's gain | E_RI(tighter τ) − E_RI: a lower bound | 0 | 0.19 | 1.0 | always |
| the largest set's gain | E_RI(+2, l ≤ 6, τ 1e-7) − E_RI: a lower bound | 0 | 0.94 | 1.0 | always |

- **Why the old `CoulombFitResidual` failed** (replaced 2026-12-29, section 12): it solved the mesh Poisson for the WHOLE ρ and subtracted the fit, so it carried the mesh's error on the whole ρ.  On the generated sets that
  error is all it shows: −1e-3 (H₂O AE) to −0.46 Ha (TeF₆ AE) on (50, 194), −1.8e-4 to −7.1e-2 on (80, 434), whatever the set, and mostly of the wrong sign.
  These are this script's meshes; our own δ mesh does better (the Q2 table below) but fails the same way.
- **The repair is to feed the same solver Δρ instead of ρ.**  Then the mesh error is a few per cent of δE, not a fixed amount of E_H.  It costs one more sampling of the fitted density.
  It is slightly low, so it would need a stated margin; that is a calibration, and none is proposed here.
- **`pairs` is rigorous but too loose** for the heavier molecules: 18 to 107 times high on SF₆, 23 to 211 on TeF₆ PP.  It would refuse sets that are fine.
- **A step between rungs must not certify anything.**  It has read zero while the error was untouched (TeF₆ PP, τ 1e-6 → 1e-7, at the +2 parents).

### The two-centre part

It has no bound from the Cholesky (§4), and it is what limits a tight set.  At the ruled setting (+1, l ≤ 4), δE of the two-centre density alone against the one-centre part:

| τ 1e-6 | H₂O AE | H₂O PP | CH₄ PP | SF₆ AE | TeF₆ PP | TeF₆ AE |
|---|---|---|---|---|---|---|
| one-centre | 4.2e-8 | 4.2e-8 | 2.0e-14 | 2.0e-7 | 4.4e-8 | 1.0e-6 |
| two-centre | 2.6e-6 | 6.6e-7 | 1.7e-7 | 3.7e-6 | 6.3e-7 | 5.6e-7 |
| whole δE | 2.6e-6 | 6.4e-7 | 1.7e-7 | 3.6e-6 | 6.9e-7 | 1.5e-6 |

- Tightening τ removes the one-centre part and hardly touches the other.  Only TeF₆ AE at τ 1e-6 is still limited by its one-centre part.
- The `AO` bound is the only a-priori number for the two-centre part, and it is about 100 times too high.  So it can be measured, not predicted.
- The two parts do not add up to δE, because they interact.

### What was known before: the Q2 table (2026-12-26)

Lane S's design has the pilot climb the ladder on the `CoulombFitResidual` measure (J on the δ mesh minus J of the fit).  Against the exact
fixed-D error in the Q2 logs, that measure is off by more than the target:

| fixed-D error of the A2 / A1 fit, Ha | H₂O AE | H₂O PP | CH₄ PP | SF₆ AE | TeF₆ PP | TeF₆ AE |
|---|---|---|---|---|---|---|
| exact audit | 9.5e-5 | 1.20e-4 | 3.63e-4 | 2.92e-3 | 1.22e-3 | 9.97e-3 |
| `CoulombFitResidual`, ε 1e-5 runs | 1.26e-4 | 1.37e-4 | 3.66e-4 | 4.25e-3 | 1.77e-3 | 1.01e-2 |
| same, ε 1e-6 runs | 1.26e-4 | 1.37e-4 | 3.66e-4 | 2.89e-3 | 1.40e-3 | 1.01e-2 |

It mostly over-read (by 3e-6 to 1.3e-3), so the pilot would have kept climbing past the target; on SF₆ at 1e-6 it read slightly LOW.  The step between two rungs is not a safe substitute: on SF₆ r3 → r4 moves 1.8e-6 while 1.2e-5 is still missing,
because S needs l > 4.

## 7. Limits of this record, and flags

- Fixed densities of six closed-shell molecules, two orbital bases, energies only.  No forces, no SCF, no timings, no open shells.
- **Hub change**: none met.  The ladder face is not a tier-1 hub and the l limit was internal.
- **Overlap with `doc/DFT_BasisSetDesign.md`**: its open questions decide where `CreateCDFitBasisSet` lives, and this ladder would be built
  behind that factory.  Its generator needs only the orbital shells per element, so it fits either answer.
- **The Q2 all-electron F rows are on an old basis.**  They ran 2026-11-26, before `c07ef6cc3` corrected fluorine's P exponent in `dzvp.bsd`
  (0.286 → 2.864).  PySCF with the old exponent reproduces the Q2 SF₆ (E_H 1016.4062); with today's it is 1033.1107.  The A2 / A1 errors on
  today's basis are −1.8e-3 (SF₆; Q2 said −2.9e-3) and −9.8e-3 (TeF₆ AE; Q2 said −1.0e-2).  Q2's conclusions stand; its F numbers do not.
- **PySCF trap**: for a GTH channel with two or more projectors PySCF has no Cartesian integrals.  It only warns, and TeF₆ PP then converges
  5 Ha off.  The script runs such an SCF over spherical functions.  `scripts/q2_hartree_pyscf.py` also builds
  a Cartesian molecule, so its `TeF6 --pp` energies are suspect (not re-run; no record quotes one).

## 8. ε → τ, the added l and the l cap: which one limits?

2026-12-29.  **τ = ε/10 is NOT established.**  It holds at ε = 1e-5 with the ruled parent (+1, l ≤ 4): six of six.  At ε = 1e-6 it fails on H₂O AE and SF₆, and there τ is not what limits.
The bound's own form is τ = 2ε / (η S₁²) (§4), which depends on the molecule through S₁, and it covers the one-centre part only.

δE in Ha (functions, condition number); **bold** meets 1e-6.  Every point, with its predictors, is in `doc/Records/GeneratedFitBasis-points.csv` (these six molecules: 108 rows; §11 adds nine cases).

| parent, l cap, τ | H₂O AE | H₂O PP | CH₄ PP | SF₆ AE | TeF₆ PP | TeF₆ AE |
|---|---|---|---|---|---|---|
| +1, l ≤ 4, τ 1e-5 | 2.7e-6 (173, 2e7) | **6.4e-7** (224, 5e8) | **1.8e-7** (329, 1e9) | 4.5e-6 (845, 6e9) | 1.1e-6 (841, 8e9) | 3.8e-4 (1017, 2e9) |
| +1, l ≤ 4, τ 1e-6 | 2.6e-6 (192, 7e7) | **6.4e-7** (224, 5e8) | **1.7e-7** (335, 5e9) | 3.6e-6 (981, 1e10) | **6.9e-7** (895, 9e9) | 1.5e-6 (1177, 3e10) |
| +1, l ≤ 4, τ 1e-7 | 2.1e-6 (202, 3e8) | **6.4e-7** (227, 9e8) | **1.7e-7** (338, 5e9) | 3.4e-6 (997, 1e10) | **6.3e-7** (904, 4e12) | **3.8e-7** (1259, 3e13) |
| +1, l ≤ 5, τ 1e-5 | 1.5e-6 (194, 4e8) | **2.5e-7** (248, 1e9) | **1.7e-7** (350, 1e9) | 1.4e-6 (992, 6e9) | **6.9e-7** (988, 8e9) | 3.7e-4 (1218, 8e10) |
| +1, l ≤ 5, τ 1e-6 | 1.4e-6 (213, 7e8) | **2.5e-7** (248, 1e9) | **1.6e-7** (356, 5e9) | **9.0e-7** (1125, 1e10) | **3.2e-7** (1024, 9e9) | 1.4e-6 (1419, 3e11) |
| +1, l ≤ 5, τ 1e-7 | 1.2e-6 (223, 9e8) | **2.5e-7** (248, 1e9) | **1.6e-7** (359, 5e9) | **8.3e-7** (1154, 5e10) | **2.6e-7** (1051, 5e12) | **3.4e-7** (1509, 3e13) |
| +1, l ≤ 6, τ 1e-5 | 1.1e-6 (222, 5e8) | **1.6e-7** (276, 1e9) | **1.0e-7** (384, 2e10) | 2.3e-6 (1168, 4e10) | **2.7e-8** (1178, 9e9) | 3.3e-6 (1523, 4e11) |
| +1, l ≤ 6, τ 1e-6 | **7.3e-7** (236, 9e8) | **1.6e-7** (276, 1e9) | **1.0e-7** (384, 2e10) | **1.4e-7** (1286, 8e10) | **2.2e-8** (1190, 5e14) | **1.1e-7** (1673, 6e12) |
| +1, l ≤ 6, τ 1e-7 | **6.3e-7** (251, 1e9) | **1.6e-7** (282, 3e9) | **1.0e-7** (387, 2e10) | **1.3e-7** (1351, 2e11) | **1.9e-8** (1211, 5e14) | **9.7e-8** (1783, 5e13) |
| +2, l ≤ 4, τ 1e-5 | **5.2e-7** (330, 7e8) | **2.2e-7** (324, 3e9) | **3.0e-8** (478, 2e9) | 2.1e-6 (950, 2e11) | **5.8e-7** (961, 5e11) | 1.2e-5 (1152, 3e9) |
| +2, l ≤ 4, τ 1e-6 | **3.8e-7** (361, 9e8) | **2.2e-7** (324, 3e9) | **2.7e-8** (505, 2e10) | 1.6e-6 (1065, 4e11) | **2.9e-7** (1105, 7e11) | **7.6e-7** (1311, 1e12) |
| +2, l ≤ 4, τ 1e-7 | **1.3e-7** (418, 7e10) | **1.8e-7** (327, 4e9) | **2.7e-8** (508, 2e10) | 1.3e-6 (1202, 8e12) | **2.9e-7** (1114, 1e15) | **1.9e-7** (1521, 7e13) |
| +2, l ≤ 5, τ 1e-5 | **3.4e-7** (383, 1e9) | **5.0e-8** (422, 5e9) | **2.6e-8** (615, 2e9) | **8.1e-7** (1342, 2e11) | **1.4e-7** (1389, 7e11) | 1.2e-5 (1586, 3e9) |
| +2, l ≤ 5, τ 1e-6 | **3.1e-7** (401, 2e9) | **4.5e-8** (432, 1e11) | **1.9e-8** (642, 3e10) | **4.5e-7** (1363, 5e11) | **4.2e-8** (1518, 8e11) | **7.1e-7** (1712, 1e12) |
| +2, l ≤ 5, τ 1e-7 | **7.3e-8** (471, 8e10) | **4.5e-8** (432, 1e11) | **1.8e-8** (652, 3e10) | **1.1e-7** (1654, 9e12) | **4.2e-8** (1534, 1e15) | **1.4e-7** (2089, 7e13) |
| +2, l ≤ 6, τ 1e-5 | **4.7e-7** (396, 1e9) | **9.5e-8** (511, 3e10) | **4.9e-8** (770, 8e10) | 2.2e-6 (1428, 8e10) | **9.4e-9** (1739, 3e13) | 4.9e-6 (1834, 7e11) |
| +2, l ≤ 6, τ 1e-6 | **2.0e-7** (415, 2e9) | **2.0e-8** (538, 4e11) | **8.6e-9** (810, 9e11) | **1.5e-7** (1440, 1e11) | **2.4e-9** (1880, 1e15) | **2.3e-7** (1958, 1e14) |
| +2, l ≤ 6, τ 1e-7 | **6.9e-8** (484, 1e11) | **1.5e-8** (544, 6e11) | **8.1e-9** (820, 9e11) | **2.7e-8** (1856, 2e13) | **2.4e-9** (1890, 1e15) | **4.2e-8** (2444, 4e15) |

**What limits at ε = 1e-6, starting from the ruled setting (+1, l ≤ 4, τ 1e-6)?**

| molecule | δE there | tighter τ (1e-7) | l cap 5 | l cap 6 | one more added l | the limit |
|---|---|---|---|---|---|---|
| H₂O AE | 2.6e-6 | 2.1e-6 | 1.4e-6 | 7.3e-7 | 3.8e-7 | the l cap or the added l; not τ |
| SF₆ AE | 3.6e-6 | 3.4e-6 | 9.0e-7 | 1.4e-7 | 1.6e-6 | the l cap |
| TeF₆ AE | 1.5e-6 | 3.8e-7 | 1.4e-6 | 1.1e-7 | 7.6e-7 | τ (cheapest), or any but cap 5 |
| H₂O PP, CH₄ PP, TeF₆ PP | ≤ 6.9e-7 | | | | | none, already met |

- **One setting meets 1e-6 on all six with the fewest functions: +1, l ≤ 6, τ 1e-6** (worst 7.3e-7).  That is τ = ε, not ε/10.  +2, l ≤ 5, τ 1e-6 also does, with 20 % more functions.
- **At ε = 1e-5** the fewest functions are +1, l ≤ 4, τ 1e-6, as ruled.  **At 1e-7** only the largest set measured does it on all six (+2, l ≤ 6, τ 1e-7), and our solver refuses it on TeF₆ AE (below).
- **Raising the l cap can make a set worse at a loose τ**: SF₆ at +1, τ 1e-5 goes 1.4e-6 → 2.3e-6 from l ≤ 5 to l ≤ 6.  Rungs are nested in τ only, not in the l cap or the added l.

**Does our factor solve cope?**  Yes, on 107 of the 108 sets.  Our solver takes a plain Cholesky factor and refuses a pivot not above n·ε_machine of its diagonal (`CoulombMetricSolver`); the script applies the same test.

- The condition of 7e18 on H₂O AE at +2 was one function kept twice (§3b).  Merged, it is 9e8 at τ 1e-6 and 7e10 at 1e-7.
- **The one refusal is TeF₆ AE, +2, l ≤ 6, τ 1e-7**: smallest pivot 4.2e-13 against a floor of 5.4e-13.  It would be refused by name, not answered wrongly.
- Its neighbours have less room than the +1 sets: TeF₆ AE at +2, l ≤ 6, τ 1e-6 is a factor 11 above the floor; the +1 sets are 1000 or more above it.
- The table's errors are for the Cholesky solve, which keeps every direction.  The script's own eigenvalue solve cuts at 1e-13 and reads up to 2.7e-8 higher on the TeF₆ AE sets.
- This is the script's test on PySCF's metric, not a run of our code on these sets.

## 9. How the angular modes of ρ fall off

User 2026-12-29: *"is it possible to do some sort of multi-pole analysis on rho  (like they did for the cosmic background) showing how l modes drop off."*  `scripts/density_multipoles.py`, l to 40.

![Multipole spectra](../diagrams/DensityMultipoles.svg)

About each atom, ρ is split into its l parts.  Top row: the power P_l = Σ_m ∫|ρ_lm|² r² dr.  Bottom row: the Coulomb self-repulsion of the l part, which is what a Coulomb fit's error is measured in.
Each line is the sum over the molecule's atoms.

- **Raw ρ about an atom (left) hardly falls.**  The neighbours' cores are sharp lumps away from the centre and need every l: all-electron SF₆ and TeF₆ are nearly flat to l = 30.  PP cores are gone, so
  H₂O PP and CH₄ PP fall by about 1e7 there.
- **ρ cut into atomic cells (middle) falls steadily**, by a factor 2 to 3 for each l, and AE and PP are nearly the same beyond l = 1.  This is the piece an atom-centred grid integrates.

| | H₂O AE | H₂O PP | CH₄ PP | SF₆ AE | TeF₆ PP | TeF₆ AE |
|---|---|---|---|---|---|---|
| l beyond which the cell parts hold < 1e-5 Ha | 8 | 8 | 8 | 11 | 11 | 13 |
| < 1e-6 Ha | 11 | 10 | 10 | 13 | 14 | 17 |
| < 1e-7 Ha | 13 | 12 | 13 | 15 | 18 | 20 |

- **So a big angular grid is expected.**  To integrate products of such parts exactly, a rule needs a degree of roughly twice those l, 20 to 35 at 1e-6.  That is an estimate from ρ alone; Vxc was not analysed.
- **A fit does not need those l**, because its functions sit on every atom: the neighbours carry what one centre would need high l for.  The fit reaches 1e-6 with l ≤ 6.
- **Does the spectrum predict the l cap of §8?**  Not from ρ, raw or cut: TeF₆ PP has one of the longest tails and is fine at l ≤ 4, H₂O AE has a short one and is not.
  **The residual ρ − fit (right) ranks the six molecules in the right order**: the larger its share beyond l = 4, the more of the error the cap 4 → 6 removes.
  The amount is not predicted: shares of 0.23 to 0.27 go with 0.72 to 0.93 removed.

| at +1, l ≤ 4, τ 1e-6 | CH₄ PP | H₂O AE | H₂O PP | TeF₆ AE | SF₆ AE | TeF₆ PP |
|---|---|---|---|---|---|---|
| residual's share beyond l = 4 | 0.11 | 0.23 | 0.25 | 0.27 | 0.61 | 0.64 |
| part of δE removed by l ≤ 6 | 0.41 | 0.72 | 0.75 | 0.93 | 0.96 | 0.97 |

  It needs a fit first, so at best it says WHICH knob to turn next, not where to start.  Six points only, three of them nearly tied.
- **Checks on the cut spectra** (middle and right), up to l = 20: 64 against 48 angular rings changes them by less than 3e-5, relative (four molecules), 200 against 120 radial points by less than 2e-3.
  The exception is Te's all-electron residual, whose core needs the radial points: 8 %, and a coarser 80-point grid had its share beyond l = 4 wrong by a factor 4.
- **The raw spectra (left) are less sure**, because a grid about one atom must resolve its neighbours' cores.  Their l parts must add up to E_H, and for the raw residual to δE.  They do for the three PP molecules
  (E_H to 2e-4 relative, δE to 6 %) and H₂O AE (1e-3, 1 %); for SF₆ E_H is 2 to 5 % off, and for TeF₆ AE 16 % low about F, where the residual's sum is twice δE.  No conclusion here uses the raw residual.

## 10. Toward a regression ε → (τ, added l, l cap)

User 2026-12-29: *"At some point we should build up a regression, as we have done for other empirical relations.  The idea is that user chooses epsilon and is then relieved making too many other decisions."*
Not fitted yet (with §11 there are fifteen cases; ε now decides only τ and the l cap).  It would choose the STARTING setting; §6's exact E_H still certifies the result.

- **The table**: `doc/Records/GeneratedFitBasis-points.csv`, rebuilt by `scripts/fit_error_measures.py --table`.  One row per (molecule, τ, added l, l cap): δE and its one- and two-centre parts, function count,
  condition number, smallest pivot, and the candidate predictors.
- **Predictors to try**, all known before a fit is built except the last: S₁ (bounds the one-centre part, §4); all-electron or PP; whether some element has fewer l than the others (H with s only is what limits
  H₂O AE); the highest orbital l; the heaviest element; and the residual's share beyond the cap (§9), once a first fit exists.  The tail of ρ itself is in the table but did not predict here.
- **Fit the one- and two-centre parts separately.**  τ drives the first; the added l and the l cap drive the second.  One formula for the sum would mix a bound with a calibration.
- **Molecules to add**, each for a reason the six do not cover (§11 did TiCl₄, OH⁻, C₁₀H₂₂ and H₂O in cc-pVTZ):
  - open shells: O₂ (triplet), NO;
  - a 3d metal: TiCl₄ (closed shell), then an open-shell one such as FeCl₂ or MnO;
  - an anion with diffuse functions: OH⁻, F⁻;
  - stretched or weak bonds: water dimer, N₂ at 1.5 times its bond length;
  - a larger molecule, to see how the two-centre part grows with size: C₁₀H₂₂;
  - a second orbital basis on H₂O and SF₆ (cc-pVTZ), so that the basis is not confounded with the molecule.

## 11. A wider set of molecules, uranium included

User 2026-12-29: *"OK.  We can added l as an advance user knob for now.  Let's see how we do with τ and maximum l for a variety of molecules (including UF6 which I think will become
enabled by this feature)."*  So ε decides τ and the l cap; the added l stays 1.  Fixed density (PySCF, LDA), δE against the exact four-centre E_H:
`scripts/fit_error_measures.py --survey`, logs `~/Code/qchem6-runs/Q2/fitbasis/survey.log`, every point in `GeneratedFitBasis-points.csv`.

**What each one tests, written before the runs:**

| molecule | basis | tests | expected |
|---|---|---|---|
| OH⁻ | aug-cc-pVDZ, all-electron | an anion, diffuse functions | near-dependent metric; H has a p here, so better than H₂O in `dzvp` |
| H₂O | cc-pVTZ, all-electron | the basis, separated from the molecule: f on O, d on H | the l cap limits more (f·g products reach l = 7) |
| P₄ | `dzvp`, all-electron | second-row covalent, strained, no H | like SF₆: the l cap limits |
| TiCl₄ | `dzvp`, all-electron | a 3d metal, five heavy atoms' cores | τ matters more than in SF₆ (3d core, as TeF₆) |
| I₂ | jorge-DZP, all-electron | heavy p element, f functions | the same-atom part leads, so τ limits |
| WF₆ | molopt-SR, GTH q14 | a 5d metal with a pseudopotential, f functions | like TeF₆ PP |
| UF₆ | molopt-SR, GTH q14 | occupied 5f and a g function on U | l ≤ 4 fails: f·f needs l = 6; g·g (l = 8) is past our integrals |
| C₅H₁₂, C₁₀H₂₂ | `dzvp`, all-electron | error per atom along a chain | the same per atom in both |

The rule under test is §8's: τ 1e-6 with l ≤ 4 for ε = 1e-5, and with l ≤ 6 for ε = 1e-6.  The run's target is ε × atoms.

### Results

Each cell: δE (Ha), δE per atom, functions (Cartesian), meets ε × atoms.

| molecule | atoms | orbital functions | ε = 1e-5: τ 1e-6, l ≤ 4 | ε = 1e-6: τ 1e-6, l ≤ 6 | ε = 1e-6, climbed: τ 1e-7, l ≤ 6 |
|---|---|---|---|---|---|
| OH⁻ | 2 | 34 | 1.1e-7, 5.4e-8, 346, yes | 8.9e-8, 4.4e-8, 418, yes | 2.3e-8, 1.1e-8, 460, yes |
| H₂O cc-pVTZ | 3 | 65 | 2.2e-8, 7.5e-9, 468, yes | 8.9e-9, 3.0e-9, 664, yes | 3.5e-9, 1.2e-9, 692, yes |
| P₄ | 4 | 76 | 2.0e-5, 5.1e-6, 672, yes | 7.0e-6, 1.8e-6, 860, **no** | 7.0e-6, 1.7e-6, 912, **no** |
| TiCl₄ | 5 | 102 | 1.7e-6, 3.5e-7, 948, yes | 2.5e-7, 5.1e-8, 1286, yes | 1.4e-7, 2.8e-8, 1358, yes |
| I₂ | 2 | 108 | 1.8e-5, 9.2e-6, 688, yes | 1.6e-5, 7.9e-6, 1032, **no** | 1.6e-5, 7.8e-6, 1080, **no** |
| WF₆ PP | 7 | 115 | 2.1e-7, 3.1e-8, 984, yes | 3.7e-8, 5.3e-9, 1342, yes | 3.7e-8, 5.3e-9, 1366, yes |
| UF₆ PP | 7 | 143 | 3.6e-5, 5.2e-6, 1057, yes | 3.2e-7, 4.6e-8, 1560, yes | 3.1e-7, 4.4e-8, 1624, yes |
| C₅H₁₂ | 17 | 99 | 6.4e-6, 3.7e-7, 943, yes | 3.5e-6, 2.0e-7, 1188, yes | 1.7e-6, 9.8e-8, 1351, yes |
| C₁₀H₂₂ | 32 | 194 | 1.2e-5, 3.7e-7, 1828, yes | 6.3e-6, 2.0e-7, 2318, yes | 3.0e-6, 9.5e-8, 2636, yes |

- **ε = 1e-5: the starting table holds on all nine**, and so on all fifteen cases measured.  I₂ is the closest, at 0.92 of its target.  Four of the nine (P₄, I₂, UF₆, C₁₀H₂₂) are above 1e-5 as a total.
- **ε = 1e-6: it holds on seven of nine.  P₄ and I₂ miss, and tightening τ to 1e-7 does not reach it.**  A run there would warn.
- **UF₆ fits our limits.**  l ≤ 6 is needed for ε = 1e-6 (l ≤ 4 and 5 stop at 3.5e-5 or above, 2.9e-5 of it in the same-atom part) and is enough: 3.2e-7.  With libcint's l ≤ 8 it falls to 1.0e-8 (1752 functions), so what our l = 6 leaves out matters only below ε = 1e-7.
  The metric solves: smallest pivot 3.6e-9 against a floor of 3.4e-13.  Our ⟨ab|k⟩ integrals equal libcint's for g × g × i (`coulomb_fit_integrals_match_through_l6`, extended), and our
  generator gives the script's uranium set.  Not checked: a UF₆ SCF in our code, and gradients with g orbitals.
- **The cost for uranium**: our generator takes 17 s for its set at l ≤ 6 (one thread; 3 s at l ≤ 4), once per element per run.  The fit has 1560 functions against 143 orbital ones.
- **The error per atom does not grow along the chain**: C₅H₁₂ and C₁₀H₂₂ agree within 4 % at every setting.
- The expectations above were wrong twice: P₄ and I₂ are limited neither by the l cap nor by τ.

### What limits P₄ and I₂

The charge missed is between atoms, and nearly all of it is p × p (P₄ 6.9e-6 of 7.0e-6, I₂ 1.4e-5 of 1.6e-5, at τ 1e-6, l ≤ 6).

| change, at τ 1e-6 | P₄ | I₂ |
|---|---|---|
| ruled rule, l ≤ 6 | 7.0e-6 (860) | 1.6e-5 (1032) |
| l cap 10 instead of 6 (libcint) | 7.0e-6 (860) | 1.5e-5 (1132) |
| primitives instead of contractions | 5.3e-6 (1268) | 1.6e-5 (1766) |
| added l = 2 | 2.0e-6 (1060) | 7.3e-6 (1130) |
| **also copy the outermost p exponent to d** | **5.0e-7** (1028) | 6.2e-6 (1088) |
| **... to d and f** | **1.3e-7** (1448) | **4.0e-7** (1234) |

- **The highest-l function is not the diffuse one here.**  P's d has exponent 0.55 and its outermost p 0.083; I's f has 2.2 and its outermost p 0.083.  The rule copies the d or the f, so nothing diffuse gets a higher l.
- **The added l helps P₄** (it then meets 1e-6) **but not I₂** (3.7e-6 per atom; with τ 1e-7 our solver would refuse the set).  So a warning that suggests the added l is not always right.
- **Copying the outermost p exponent as well** is still "copy the exponents we know", with no table.  Tried on six (`scripts/fit_parent_probe.py`, l ≤ 6, to d): H₂O 7.3e-7 → 5.2e-7 (+40 % functions),
  SF₆ 1.4e-7 → 4.7e-8 (+15 %), C₅H₁₂ 3.5e-6 → 9.9e-7 (+50 %), TeF₆ AE 1.1e-7 → 8.6e-8 (+11 %).  To d and f, TeF₆ AE gets worse (4.4e-7) and C₅H₁₂'s metric fails the Cholesky.
  **Not adopted: it changes the ruled rule, so it is the user's call**, and it matters only at ε = 1e-6.

## 12. In a run (step 4c, landing 1; lane H 2026-12-29)

- **How to ask for it**: `coulomb.auxBasis "generated"`, or the block `coulomb.generated {tau, lMax, addedL}` (`doc/InputDeck.md`).  It is not the default of anything: an unnamed Auxiliary fit is
  still the A2 file (a later question for the user).
- **Who decides what**: the policy `GeneratedCoulombFit` (`src/Calculation/GeneratedFitPolicy.C`) turns the accuracy into τ and the l cap by section 8's two lines, and a stated value wins; the added l
  is 1 unless stated.  The numbers reach the basis as `FitRecipe_CD::generated`, and the Cartesian Gaussian set makes the fit from its own functions, after any trim.  A second policy,
  `GeneratedCoulombFitMemory`, compares the size of the three-index integrals with the machine's memory.
- **Refused by name**: libcint, atoms, solids.
- **Spherical orbitals** (landing 3, lane H 2026-12-29) take the SAME set, whole Cartesian products: a pure harmonic would drop the r²d and r⁴s parts of a d×d product.  The spherical family holds each
  function as one monomial instead of a harmonic (`PG_Spherical::CartesianEFit_IBS`), so its three-centre integrals take the set unchanged, and the metric is the Cartesian block's own table.  H₂O DZVP
  all-electron LDA at ε 1e-5: error 2.63e-6 Ha (Cartesian orbitals 2.64e-6); GTH-MOLOPT at τ 1e-6 on the exact-J density 6.4e-7 Ha (Cartesian 6.4e-7).  The imposed-symmetry run gives the free run's energy
  to 1e-10 Ha in both forms.  No Hartree force yet, as for every spherical fit.
- **Checked** (H₂O, DZVP all-electron, LDA, ε 1e-5): at the exact-J run's own D the fit is below the exact E_H by under 4e-6 Ha (with GTH-MOLOPT 6.4e-7), and a tighter τ only lowers the error; its own SCF
  agrees with the exact-J one within the 3e-5 target, for LDA and for HF.  The Hartree force at fixed D is the finite difference of the fitted energy at l ≤ 6.
- **The run checks its fit exactly** (landing 2, lane H 2026-12-29): `CoulombFitResidual` now reads the fitted Hartree term's own error (section 6) at the seed and the converged density, in place of the
  delta-route J.  That check called this H₂O run 3.4e-5 Ha "over the target", its own mesh error; the exact one reads 2.6e-6, as `coulombAudit` against the four-centre J does.
  It costs 0.02 to 0.05 s there instead of 0.5 s, builds no reference Hamiltonian, and covers RI-J HF, which had no check.  Orbitals above l = 4 (no shipped basis has any) are reported as unmeasured.
- **Known cost**: a geometry run makes the set again at every point, though it depends on the elements only.

## 13. Whole SCF runs: generated against A2 and exact J

Lane H 2026-12-29/30.  LDA, no imposed symmetry, 4 threads, one run at a time; binary fd816a28c.  Decks, logs, records and scripts: `~/Code/qchem6-runs/Q2/scfsurvey/` (`table.py` prints the numbers).
E − E(exact) compares two converged SCF energies.  "Misses" is judged by the run's own fit error at its converged density.  The generated set is the one ε picks (section 8's two lines, added l = 1).

### ε = 1e-5

| molecule | orbital functions | fit functions, A2 / generated | target ε × atoms | E − E(exact), A2 | E − E(exact), generated | wall s, exact / A2 / generated | peak MB, exact / A2 / generated |
|---|---|---|---|---|---|---|---|
| H₂O AE | 19 | 70 / 192 | 3.0e-5 | −9.4e-5 | −2.6e-6 | 0.94 / 0.99 / 1.2 | 114 / 116 / 150 |
| H₂O AE, cc-pVTZ | 65 | 70 / 468 | 3.0e-5 | −1.6e-4 | −2.2e-8 | 2.41 / 2.04 / 2.61 | 309 / 211 / 267 |
| H₂O PP | 24 | 70 / 224 | 3.0e-5 | −1.2e-4 | −6.4e-7 | 2.72 / 1.74 / 10.1 | 130 / 129 / 468 |
| CH₄ AE | 23 | 96 / 235 | 5.0e-5 | −3.0e-4 | −1.9e-6 | 1.6 / 1.65 / 2.09 | 177 / 177 / 241 |
| CH₄ PP | 34 | 96 / 335 | 5.0e-5 | −3.6e-4 | −1.7e-7 | 7.46 / 3.7 / 21.8 | 224 / 221 / 1094 |
| P₄ AE | 76 | 180 / 672 | 4.0e-5 | −8.0e-3 | −2.0e-5 | 15.2 / 13.4 / 17.9 | 906 / 753 / 1174 |
| SF₆ AE | 109 | 309 / 981 | 7.0e-5 | −1.9e-3 | −3.6e-6 | 17.9 / 10.1 / 15.6 | 1753 / 1053 / 1770 |
| TiCl₄ AE | 102 | 235 / 948 | 5.0e-5 | −3.9e-3 | −1.7e-6 | 31.4 / 17.6 / 30 | 1523 / 992 / 2196 |
| TeF₆ AE | 129 | 259 / 1177 | 7.0e-5 | −9.8e-3 | −1.5e-6 | 51.7 / 24.8 / 41.9 | 2449 / 1085 / 2919 |
| TeF₆ PP | 98 | 259 / 895 | 7.0e-5 | −1.2e-3 | −7.2e-7 | 75.4 / 17.4 / 61.1 | 1061 / 585 / 1161 |
| C₅H₁₂ AE | 99 | 376 / 943 | 1.7e-4 | −3.6e-3 | −6.4e-6 | 37.3 / 31.1 / 38 | 2450 / 2001 / 2914 |
| C₁₀H₂₂ AE | 194 | 726 / 1828 | 3.2e-4 | −8.0e-3 | −1.2e-5 | 315 / 187 / 256 | 9224 / 6541 / 9221 |
| I₂ AE, jorge-DZP | 108 | – / 688 | 2.0e-5 | – | −8.4e-6 | – / – / 25.6 | – / – / 1938 |
| WF₆ PP | 115 | – / 984 | 7.0e-5 | – | −1.5e-7 | – / – / 102 | – / – / 1343 |
| UF₆ PP | 143 | – / 1057 | 7.0e-5 | – | −3.8e-5 | – / – / 217 | – / – / 2144 |

### ε = 1e-6

| molecule | orbital functions | fit functions, A2 / generated | target ε × atoms | E − E(exact), A2 | E − E(exact), generated | wall s, exact / A2 / generated | peak MB, exact / A2 / generated |
|---|---|---|---|---|---|---|---|
| H₂O AE | 19 | 70 / 236 | 3.0e-6 | −9.4e-5 | −7.3e-7 | 1.2 / 1.2 / 1.45 | 169 / 173 / 206 |
| H₂O AE, cc-pVTZ | 65 | 70 / 664 | 3.0e-6 | −1.6e-4 | −8.9e-9 | 2.4 / 2.03 / 2.82 | 308 / 211 / 289 |
| H₂O PP | 24 | 70 / 276 | 3.0e-6 | −1.2e-4 | −1.6e-7 | 2.54 / 1.61 / 12.9 | 131 / 130 / 714 |
| CH₄ AE | 23 | 96 / 284 | 5.0e-6 | −3.0e-4 | −1.2e-6 | 1.57 / 1.6 / 2.13 | 177 / 179 / 238 |
| CH₄ PP | 34 | 96 / 384 | 5.0e-6 | −3.6e-4 | −1.1e-7 | 8.49 / 4.72 / 28.6 | 357 / 352 / 1594 |
| P₄ AE | 76 | 180 / 860 | 4.0e-6 | −8.0e-3 | −7.0e-6 **misses** | 30.4 / 28.8 / 36.4 | 1424 / 1265 / 1726 |
| SF₆ AE | 109 | 309 / 1286 | 7.0e-6 | −1.9e-3 | −1.4e-7 | 29.2 / 20 / 27.1 | 2118 / 1426 / 2234 |
| TiCl₄ AE | 102 | 235 / 1286 | 5.0e-6 | −3.9e-3 | −2.5e-7 | 60.3 / 42.9 / 55 | 2498 / 1959 / 3450 |
| TeF₆ AE | 129 | 259 / 1673 | 7.0e-6 | −9.8e-3 | −1.1e-7 | 99.7 / 76.5 / 111 | 4548 / 3194 / 5870 |
| TeF₆ PP | 98 | 259 / 1190 | 7.0e-6 | −1.2e-3 | −2.5e-8 | 106 / 48.6 / 130 | 1892 / 1432 / 3370 |
| C₅H₁₂ AE | 99 | 376 / 1188 | 1.7e-5 | −3.6e-3 | −3.5e-6 | 161 / 158 / 197 | 5144 / 4799 / 5676 |
| C₁₀H₂₂ AE | 194 | 726 / 2318 | 3.2e-5 | −8.0e-3 | −6.3e-6 | n/a / n/a / n/a | n/a / n/a / n/a |
| I₂ AE, jorge-DZP | 108 | – / 1032 | 2.0e-6 | – | −1.6e-5 **misses** | – / – / 29.6 | – / – / 2370 |
| WF₆ PP | 115 | – / 1342 | 7.0e-6 | – | −2.7e-8 | – / – / 250 | – / – / 4008 |
| UF₆ PP | 143 | – / 1560 | 7.0e-6 | – | −3.4e-7 | – / – / 505 | – / – / 4103 |

**Accuracy**
- **The generated set meets the target in all 15 cases at ε = 1e-5, and in 13 of 15 at 1e-6.**  P₄ (7.0e-6 against 4e-6) and I₂ (1.6e-5 against 2e-6) miss, as section 11 predicted at fixed density.
- **A2 misses in every one of the 24 runs it covers**: by 3 to 220 times at ε = 1e-5, and by the same energy at 1e-6.  It has no W, U or I.
- The SCF energy difference is the fixed-density fit error, as it should be for a variational fit; the function counts are section 11's.  I₂ at 1e-5 differs by 8e-6 where its fit error is 1.8e-5: its two SCFs are only that close
  on a total of −13818 Ha.

**Cost at ε = 1e-5**
- **All-electron: 1.2 to 1.7 times A2's wall time**, and between 0.8 and 1.3 times exact J's (faster on SF₆, TiCl₄, TeF₆ and C₁₀H₂₂; slower or equal on the others).
- **Pseudopotential (MOLOPT): 3.5 to 6 times A2's.**  Slower than exact J on H₂O and CH₄ (10.1 against 2.7 s, 21.8 against 7.5 s); faster on TeF₆ (61 against 75 s).
- An SCF iteration costs about the same as with A2.  Nearly all the extra time is setup: TeF₆ PP 47.8 s against 4.5 s.
- **Where that setup goes, TeF₆ PP**: the three-index integrals, 19.8 s on 4 cores; and the first density refresh, 21.6 s on ONE core.
- **Most of that refresh builds the fit's OVERLAP matrix, which only the seed uses** (gone since, section 14).  The SAD seed is a density on a grid, and `ConstrainedFF::ProjectField` turns it into Coulomb projections through an overlap fit, S⁻¹⟨f|ρ⟩.
  In a CPU profile of CH₄ PP that matrix is 27 % of the run and the Coulomb metric 9 %.  It still uses the pair store that step (4b) removed from the metric.  A2 pays it too, on far fewer functions.
- **Peak memory** is at most 1.4 times exact J's on the all-electron cases, and up to 4.9 times on the PP ones (CH₄ PP, 1.1 GB against 0.2).

**What the timings do and do not show**
- Other programs used under 0.7 cores, except beside H₂O AE exact and A2 at 1e-5 (0.9; those runs take 1 s).
- C₁₀H₂₂ at 1e-5 ran with 9 GB, because exact J's integral table alone takes 5.3 GB; exact and generated reached that cap.  At 1e-6 all three were short of memory on this 14 GB box, so no times are given.
- I₂, WF₆ and UF₆ have no exact-J time here (section 14 has them): exact J was started from the generated run's saved state, because the seed needs A1, which has none of these elements (OpenWork §3B).
- **UF₆ does not converge on the default recipe** (100 iterations, energy swinging by hundreds of Ha).  With the density step held to 0.2 at first and at most 0.3 it converges in 15 iterations, and those are the runs shown.

**Tests**: `GeneratedRIJ_LDA_eqExactJ` runs both routes to convergence and asks for agreement within ε × atoms: `DZVP_CH4` in the short tier (5 s), and `DZVP_SF6`, `DZVP_TeF6`, `MOLOPT_CH4`, `MOLOPT_TeF6` as `_Long`,
so nightly (82, 229, 56 and 375 s on one thread).

## 14. The starting density without the overlap matrix (lane H 2026-12-30, 778edfd03)

**The overlap matrix was not needed.**  A Coulomb fit wants p = ⟨f|1/r₁₂|ρ⟩.  The seed is a sum of spherical atoms given as radial tables, and the electrostatic potential V of such a table is known in closed form.
So p = ∫ f V, one integral on the seed's own mesh, in place of an overlap fit (S⁻¹⟨f|ρ⟩) pushed through the metric.

**The seed's own fit.**  An exact-J or HF run makes its first density through an LDA run without a density matrix.  That run was meant to use the delta fit on the mesh, but left the fit unstated, so it read A1 and refused I, W and U.
It now states the delta fit.

**Timings**, ε = 1e-5, 4 threads, old and new program one after the other, one run each, on a quiet box (other programs used 0.1 to 0.6 of a core).  They replace the busy-box rows first recorded here.

| case | fit | wall s, old → new | peak MB, old → new | first refresh s, old → new | iterations |
|---|---|---|---|---|---|
| H₂O PP | generated | 9.6 → 4.7 | 464 → 173 | 5.5 → 0.6 | 7 → 7 |
| | A2 | 1.7 → 1.7 | 126 → 127 | | 7 → 7 |
| | exact J | 2.6 → 2.7 | 128 → 131 | | 7 → 7 |
| CH₄ PP | generated | 23.4 → 10.8 | 1090 → 296 | 14.0 → 1.6 | 7 → 7 |
| | A2 | 3.9 → 3.8 | 219 → 217 | | 7 → 7 |
| | exact J | 7.6 → 7.5 | 221 → 232 | | 7 → 7 |
| TeF₆ PP | generated | 62.6 → 43.5 | 1158 → 680 | 21.9 → 3.1 | 9 → 9 |
| | A2 | 17.5 → 17.5 | 582 → 579 | | 9 → 9 |
| | exact J | 75.5 → 74.8 | 1060 → 1040 | | 9 → 9 |

- In all nine pairs the energy is the same to every printed digit.
- **The gain is the generated fit's.**  A2 and exact J keep their times.  The generated fit now costs 2.5 to 2.8 times A2 (3.6 to 6.0 with the old program).  It is still slower than exact J on H₂O and CH₄, and faster on TeF₆.
- **What is left on TeF₆** (43.5 s): the three-index integrals, 20.2 s on 4 cores; then three steps on one core, the mesh pilot's samples (6.4 s), the first refresh (3.1 s) and the first Fock build (3.2 s).
- WF₆ PP: 76.8 s and 804 MB against section 13's 102 s and 1343 MB, 11 iterations as before.

**Exact J from the cold start**, refused before (same quiet box; UF₆ with section 13's damped recipe):

| case | iterations | E (Ha) | restored run of section 13 | generated − exact | wall s, generated \| exact |
|---|---|---|---|---|---|
| I₂ AE | 11 | −13817.8655153 | −13817.8655253 | −1.8e-5 (target 2e-5) | 21.6 \| 28.5 |
| WF₆ PP | 11 | −213.757341196 | the same | −1.5e-7 | 76.8 \| 176 |
| UF₆ PP | 15 | −196.959777163 | the same | −3.8e-5 (target 7e-5) | 178 \| 720 |

I₂'s two exact-J runs differ by 1.0e-5, inside its target; the cold one gives the fixed-density fit error (−1.8e-5) more closely.

**Other runs.**  In the short tier (3194 tests) 19 moved.  No converged energy moved by more than 1.3e-9 Ha; one run that its test stops at iteration 3 moved by 1.8e-7.
The landing sweep found one more: `CalculationFacade.AFitBasisFilesItsElementsInsideItsOwnRow`, +6.5e-6 Ha, because the same change gave that test its own v_xc fit.
Iteration counts moved by at most 2 per test, both ways, except the two `DZVP_H2O.RIJ_Xalpha_Imp…eqFree` tests: 9 → 12 in each of their two runs.
Those state a very coarse mesh (30 radial, degree 5), where the first density's fit error went from 1.7 to 11.4 mHa.  In the other 196 seed lines the logs share it is unchanged within 0.5 %.
**So the potential needs a somewhat finer mesh than the density did; it shows on that mesh only.**

**Tests**: `AtomicDensity.PotentialIsTheElectrostaticOneOfTheTable`, `SADSeed.ItsCoulombFitHasItsOwnHartreeEnergy` (A1 and generated within 1 mHa of the seed's own 45 Ha), `MoleculeSetup.AnExactJRunSeedsAnElementNoFitFileCovers`.
Data: `~/Code/qchem6-runs/Q2/seedproj/`.

## 15. Cheaper sets for a looser ε (lane H 2026-12-30)

User 2026-12-30: *"What are really achieving is tun-ability.  We can get the short A2 run times back by simply raising epsilon."*  The table of §12 starts at ε = 1e-5, so a looser ε bought nothing.
Fixed density, the fifteen molecules of §8 and §11: `scripts/fit_error_measures.py --loose`.

**Expected, written before the runs** (six molecules' added-l-0 rows at l ≤ 4 were already in §3; everything else is a guess):

- **ε = 1e-4, added l 0**: τ 1e-4 with l ≤ 4 holds on all six of §3 (worst 4.7e-5 per atom).  Expected to hold on the nine others, with UF₆ the doubtful one: its f·f products need l = 6.
- **ε = 1e-3, added l 0**: τ 1e-3 with l ≤ 4 (worst of the six 3.1e-4).  τ 1e-2 is enough on the light molecules and misses both TeF₆.
- **The l cap**: l ≤ 2 misses 1e-4 wherever an occupied d or a d-polarized bond matters, because d·d products are left out; l ≤ 3 may do for 1e-3.
- **ε = 1e-4, added l 1**: the same τ, and l ≤ 3 instead of 4 saves about a third of the functions.  It stays well above A2's count, because the copied shell's products with s and p come in at any τ this side of 1e-2.
- **A2 is not an ε = 1e-4 set everywhere**: on §3's numbers it misses on SF₆ and both TeF₆ (1.6e-4 to 1.4e-3 per atom).

### Fixed density, fifteen molecules

The settings now in the table of §12, at the ruled added l of 1: **τ 1e-5 with l ≤ 3 for ε = 1e-4, and τ 1e-3 with l ≤ 3 for ε = 1e-3.**  The second holds on all fifteen; the first on fourteen, and UF₆ misses it by a tenth.
Each cell: error per atom in Ha (functions).  The added-l-0 columns use the same τ and l cap.

| molecule | A2 (A1 for TeF₆) | ε 1e-4, added l 1 | ε 1e-4, added l 0 | ε 1e-3, added l 1 | ε 1e-3, added l 0 |
|---|---|---|---|---|---|
| H₂O AE | 3.1e-5 (70) | 3.4e-6 (141) | 9.5e-5 (69) | 1.1e-5 (131) | 1.1e-4 (61) |
| H₂O PP | 3.9e-5 (70) | 1.4e-6 (155) | 7.3e-6 (94) | 2.9e-6 (148) | 3.1e-5 (84) |
| CH₄ PP | 7.1e-5 (96) | 4.1e-7 (230) | 4.1e-6 (122) | 8.3e-7 (220) | 6.6e-6 (112) |
| SF₆ AE | 2.6e-4 (309) | 3.7e-5 (604) | 4.1e-5 (474) | 1.1e-4 (524) | 1.2e-4 (394) |
| TeF₆ PP | 1.6e-4 (259) | 4.6e-6 (568) | 5.4e-6 (428) | 7.8e-5 (518) | 9.2e-5 (388) |
| TeF₆ AE | 1.4e-3 (259) | 5.9e-6 (750) | 6.0e-6 (563) | 6.8e-5 (656) | 7.1e-5 (486) |
| OH⁻ aug-cc-pVDZ | 1.5e-4 (57) | 7.0e-7 (219) | 2.8e-6 (138) | 3.8e-6 (168) | 1.4e-5 (106) |
| H₂O cc-pVTZ | 5.1e-5 (70) | 7.2e-7 (264) | 7.6e-7 (230) | 5.3e-6 (206) | 5.5e-6 (186) |
| P₄ | 1.8e-3 (180) | 5.0e-5 (444) | 6.6e-5 (392) | 1.4e-4 (324) | 2.7e-4 (284) |
| TiCl₄ | 7.5e-4 (235) | 4.5e-5 (547) | 4.8e-5 (477) | 2.8e-4 (426) | 3.1e-4 (356) |
| I₂ | none | 9.0e-5 (424) | 9.0e-5 (424) | 5.2e-4 (316) | 5.2e-4 (316) |
| UF₆ PP | none | **1.1e-4** (639) misses | **1.3e-4** (519) misses | 2.1e-4 (593) | 2.2e-4 (473) |
| WF₆ PP | none | 1.2e-6 (596) | 1.3e-6 (476) | 7.5e-5 (536) | 8.8e-5 (416) |
| C₅H₁₂ | 2.1e-4 (376) | 2.8e-6 (713) | 8.5e-5 (351) | 3.2e-6 (661) | 8.8e-5 (311) |
| C₁₀H₂₂ | 2.4e-4 (726) | 3.0e-6 (1368) | 8.0e-5 (696) | 3.5e-6 (1266) | 8.3e-5 (616) |

- **The cheapest setting per molecule is often much smaller** (H₂O PP: l ≤ 2, τ 1e-2, 91 functions at ε = 1e-4), but no l ≤ 2 setting holds everywhere: P₄ stays at 1.1e-3 per atom at any τ.
- **Tabulated A2 meets 1e-4 on four of the twelve** molecules it (or A1) covers, and 1e-3 on ten; P₄ and TeF₆ AE miss both.
- **UF₆ at ε = 1e-4**: 7.7e-4 Ha against 7.0e-4, nearly all of it in the one-centre part, since the occupied 5f × 5f products are left out.  l ≤ 4 gives 5.4e-6 per atom.  That cap for everyone would undo most of the saving
  (H₂O PP 224 functions and TeF₆ PP 841, against 224 and 895 before), so the row stays at 3 and a uranium run reads its own fit error and warns, as the I₂ and P₄ runs do at 1e-6.
- **At ε = 1e-4 I₂ is the tightest of the rest**, at 0.90 of its target; P₄ is at half of its own, and there the l cap is the limit, not τ (l ≤ 4 gives 6.1e-6).
- **Against the expectations**: the l cap of 3 is enough at both targets, except for UF₆ at 1e-4, which was named as the doubtful one.  τ has to stay at 1e-5 for ε = 1e-4, not 1e-4: I₂ misses there (1.3e-4).
  The guess that A2 is not an ε = 1e-4 set everywhere was right.

### Whole runs against A2

H₂O, CH₄ and TeF₆ PP, 4 threads, quiet box, binary of land189 with the settings stated in the deck.  Wall s (the best of two runs for H₂O and CH₄, one run for TeF₆; repeats agree to 0.3 s), then functions.  "§12" is what every ε above 1e-5 gave before (τ 1e-6, l ≤ 4).

| case | ε | A2 | §12 | added l 1, l ≤ 3 | added l 0, l ≤ 3 | exact J |
|---|---|---|---|---|---|---|
| H₂O | 1e-4 | 1.6 (70) | 4.5 (224) | 3.2 (155) | 2.5 (94) | 2.6 |
| | 1e-3 | 1.6 | 4.5 | 3.1 (148) | 2.4 (84) | 2.6 |
| CH₄ | 1e-4 | 3.7 (96) | 10.8 (335) | 7.9 (230) | 5.8 (122) | 7.4 |
| | 1e-3 | 3.7 | 10.8 | 7.4 (220) | 5.8 (112) | 7.4 |
| TeF₆ | 1e-4 | 17.8 (259) | 43.7 (895) | 29.9 (568) | 26.3 (428) | 74.2 |
| | 1e-3 | 17.4 | 42.6 | 28.9 (518) | 25.7 (388) | 74.8 |

Peak memory in MB, at ε = 1e-4: H₂O 127 / 174 / 153 / 143 / 131 (same columns), CH₄ 214 / 298 / 258 / 239 / 232, TeF₆ 578 / 680 / 629 / 608 / 1039.

- **The new rows take 0.68 to 0.73 of the old wall time**, and 1.7 to 2.1 times A2's.  Added l 0 takes 1.5 to 1.6 times A2's.  Neither reaches A2's time.
- **Function count is not what is left: contraction is.**  At nearly A2's size (H₂O, 84 to 94 functions) the run is still 1.5 times slower.  A2's functions are single Gaussians; a generated one is a product of
  two contracted orbitals, 28 Gaussians on average in H₂O and CH₄ (2632 in 94 functions) and 15 in TeF₆.  So faster three-index integrals for contracted functions (or for primitives shared between them)
  are the next lever at a loose ε, as they are at 1e-5.
- **A2's own time does not fall at a looser ε**, against what the task assumed.  A run at 1e-3 and one at 1e-5 take the same 7 (TeF₆ 9) iterations on the same mesh and end on the same energy to every printed digit: the
  mesh pilot only climbs, from (80, 29), whose measured error is 3e-6 Ha on H₂O against a target of 3e-3; and the SCF stops on [F,D] < 2e-6 at every ε.  So **above 1e-5 the Coulomb fit is the only part of a
  molecular run that ε makes cheaper**.
- Every generated run meets its target on the converged density.  A2 misses at ε = 1e-4 on TeF₆ (1.2e-3 Ha against 7e-4).

### After grouping each atom's functions by l

`MakeGeneratedCoulombFit` places each atom's functions in order of l (c927ef2f1, landed as land191), so the three-centre kernel does the primitives of one l once for all its functions.
Measured in a window with nothing else running, 4 threads, wall s: best of two runs for H₂O and CH₄, one run for TeF₆.  Every energy equals the ungrouped run's to all printed digits, in the same number of iterations.

| case | ε | A2 | added l 1, l ≤ 3: before → grouped | added l 0, l ≤ 4 | added l 0, l ≤ 3 |
|---|---|---|---|---|---|
| H₂O | 1e-4 | 1.6 | 3.2 → **2.7** | 2.7 → 2.5 | 2.5 → 2.3 |
| | 1e-3 | 1.6 | 3.1 → **2.7** | | 2.4 → 2.2 |
| CH₄ | 1e-4 | 3.6 | 7.9 → **6.8** | 6.2 → 5.6 | 5.8 → 5.5 |
| | 1e-3 | 3.6 | 7.4 → **6.7** | | 5.8 → 5.1 |
| TeF₆ | 1e-4 | 17.8 | 29.9 → **23.8** | 31.1 → 27.5 | 26.3 → 22.8 |
| | 1e-3 | 17.3 | 28.9 → **22.6** | | 25.7 → 21.8 |

- **The table's rows now take 1.3 to 1.9 times A2's wall time** (1.7 to 2.1 before).  A2 on the new binary and the ungrouped set on the old one both repeat their earlier times to 5 %, so the gain is the grouping's.
- **⟨ab|c⟩ itself** (ε = 1e-4, added l 1): H₂O 0.77 → 0.35 s, CH₄ 2.0 → 1.1 s, TeF₆ 9.3 → 3.1 s.
- **What is left over A2** at that setting, in s:

| part | H₂O | CH₄ | TeF₆ |
|---|---|---|---|
| ⟨ab\|c⟩ | 0.3 | 1.1 | 2.8 |
| the density refreshes, nearly all of it the first | 0.4 | 1.5 | 2.1 |
| building the molecule's basis and Hamiltonian, outside the named timers | 0.35 | 0.6 | 0.9 |
| the whole run | 1.1 | 3.2 | 6.0 |

- **The first refresh is the seed's projection on the fit** (profile of CH₄): the seed's field is integrated on a mesh against every fit function, on ONE thread, and each function evaluates the exponentials of all its
  primitives itself although an atom's functions share them.  OpenWork carries it.

### The seed's projection: shared exponentials and threads

**Expected, written before the code** (added l 1, ε = 1e-4, 4 threads): one exponential per primitive of an ATOM instead of one per primitive of every function, and the points in blocks over the threads.
CH₄'s first refresh 1.6 s → under 0.3 s; the refreshes of TeF₆ 2.4 s → under 0.8 s, of H₂O 0.5 s → under 0.2 s.  Whole runs: H₂O 2.7 → 2.4 s, CH₄ 6.8 → 5.5 s, TeF₆ 23.8 → 22.2 s.
A2's sets gain only the threads (their functions share few exponents).  The block sums reorder the present sum, so energies of runs with a Gaussian Coulomb fit may move by roundoff; nothing else moves.

**Correction (land193): "nothing else moves" was wrong.**  A Cartesian orbital block evaluates many points through the same new function, so every molecular run that samples Cartesian orbitals on an XC
mesh can move in its last bits, with or without a fit.
- O₂ in valence_lowq_vb, 47442 mesh points, 34 functions: 11 % of the values differ from the one-point values, by at most 1.1e-15 (the largest value is 6.2).  No function is screened differently.
- `LOWQVB_O2.LDA_M3_TheSpinResolvedSeedReachesTheCoreGuessState` (exact J) went from 14 and 16 iterations to 11 and 13, at the same energies to 1e-12 Ha.  The old and new runs agree through iteration 9
  (default seed) and 11 (core guess); there [F,D] is at 1e-8 or below and all that remains is noise.
- What decides the stop there is the recipe's gate |Δ[F,D]| < 1e-9, a difference of two noise values.  With that gate off, both builds stop at 9 and 12.
- The OLD build does the same when one atom is moved by 1e-13 to 1e-11 bohr: 11, 12 or 14 iterations from the default seed, 13 or 16 from the core guess.  So it is roundoff, not a defect.

**Measured (lane H 2026-12-31, main at land194: the shared exponentials and lane S's parity skip in ⟨ab|c⟩).**  45 runs, 4 threads, no other program running, wall s: best of two for H₂O and CH₄, one run for TeF₆.
The old binary, run again in the same window, repeats its times to 5 %.  Every energy and iteration count is unchanged.

| case | ε | A2 | added l 1, l ≤ 3: grouped → now | added l 0, l ≤ 4 | added l 0, l ≤ 3 |
|---|---|---|---|---|---|
| H₂O | 1e-4 | 1.6 | 2.7 → **2.2** | 2.5 → 2.0 | 2.3 → 1.9 |
| | 1e-3 | 1.6 | 2.7 → **2.2** | | 2.2 → 1.9 |
| CH₄ | 1e-4 | 3.5 | 6.8 → **4.9** | 5.6 → 4.5 | 5.5 → 4.2 |
| | 1e-3 | 3.5 | 6.7 → **4.9** | | 5.1 → 4.2 |
| TeF₆ | 1e-4 | 17.2 | 23.8 → **20.5** | 27.5 → 21.6 | 22.8 → 19.3 |
| | 1e-3 | 16.9 | 22.6 → **19.8** | | 21.8 → 19.3 |

- **The table's rows now take 1.2 (TeF₆) to 1.4 (H₂O, CH₄) times A2's wall time**; it was 1.7 to 2.1 when they were chosen.
- **Better than expected** on all three: 2.4, 5.5 and 22.2 s were written down for ε = 1e-4 before the seed's change alone.  The two changes were not timed apart.
- **The first density refresh**, where the seed is projected on the fit: H₂O 0.46 → 0.05 s, CH₄ 1.35 → 0.07 s, TeF₆ 2.24 → 0.19 s.

### For the user: should ε choose the added l above 1e-5?

Not built: the added l is the user's knob, 1 unless stated (ruled 2026-12-29).  With the times of 2026-12-31:

| ε | the row now | with added l 0 | molecules met | worst per atom | wall s, H₂O / CH₄ / TeF₆ PP | change |
|---|---|---|---|---|---|---|
| 1e-4 | τ 1e-5, l ≤ 3 | τ 1e-5, l ≤ 4 | 14 → 15 | 1.1e-4 → 2.0e-5 | 2.2 / 4.9 / 20.5 → 2.0 / 4.5 / 21.6 | −7 / −9 / +5 % |
| 1e-3 | τ 1e-3, l ≤ 3 | τ 1e-3, l ≤ 3 | 15 → 15 | 5.2e-4 → 5.2e-4 | 2.2 / 4.9 / 19.8 → 1.9 / 4.2 / 19.3 | −12 / −14 / −3 % |

- **At 1e-4 there is almost nothing to gain in time** (0.2 to 0.5 s on the small ones, a loss on TeF₆).  What it buys is UF₆.
- **At 1e-3 it saves 0.3 to 0.7 s** at the same worst error.
- **Recommended: leave the added l at 1.**  The gain is under a second per run on these three, and a user who wants it can state added l 0.

Data: `~/Code/qchem6-runs/Q2/fitbasis/*.loose.json`, `loose.log`, `loose.1.log`, `loose.2.log`; `~/Code/qchem6-runs/Q2/loosefit/` (decks, `rows.jsonl`, logs; the grouped runs: `retime.py`, `rows_byl.jsonl`; the set of 2026-12-31: `final.py`, `rows_final.jsonl`).
