# The input deck — how a run is described, run, recorded and reproduced

**Read this first if you are about to run, vary or reproduce a periodic (solid) calculation.**  Since 2026-10-04 (D-ENV, record `Records/EnvKnobInventory.md`) a run is ONE JSON file.  The environment no longer sets any value that
can move a number: no `GPW_*`/`QCHEM_*`/`MNO_*`/`NIO_*` recipe variables, no `gpwprobe` knob soup, no test-harness `EnvOverrides`.

## 1. Quick start

```bash
cd build/Release && ninja rundeck                                  # the one CLI
../../scripts/vet-decks                                            # every deck under decks/ parses, resolves and builds its lattice + basis (no SCF; seconds)
./CLIapps/rundeck ../../decks/MnO_AFM2_free.json --check           # vet one deck
./CLIapps/rundeck ../../decks/MnO_AFM2_free.json \
    --set solid.hubbard.0.U_eV=4 --set scf.NMaxIter=300 \
    --out $(../../scripts/rundir qchem6 MnO)                       # run it, with two intentional changes; the record goes where runs live (D-RUNDATA)
```

## 2. The rules (user rulings, 2026-10-03/04)

1. **The deck is the only way to set a calculation choice or numerical-method value.**  There is no override-by-environment, no precedence rule.  A retired variable that is still set is reported once on stderr, **ignored**, and recorded in the run's
   `provenance.ignoredEnvironment`.  What stays in the environment cannot change a number: threads (`QCHEM_OPENMP_THREADS`, `QCHEM_BLAS_THREADS`), `QCHEM_DIAGNOSTICS=...` (`GPW_COLLOC_MEMO` retired 2026-12-06 with the GPW memos).  `scripts/audit-getenv` (ctest `GetenvAudit`) enforces it.
2. **The structure is just a NAME** — a key of `src/Structure/Data/materials.json` (`molecules.json` is not driven by decks yet).  Lattice, atoms, spin decoration and the pseudopotential vocabulary come from it and are never restated.  A supercell is a
   materials entry (`Si_diamond_2x2x2`), not a deck key.  Nothing FM/AFM-specific lives in the framework: an "arm" is built by the integration test that wants it.
   **The one exception, an INLINE structure** (2026-10-31, the GUI's door: a cell a user built has no registry name): `structure` is an OBJECT,
   the entry itself -- `lattice` (the Bravais `type`/`a`..`gamma`/`T`, or `vectors_bohr` [[a],[b],[c]]), `atoms` (`el`, `frac`, optional `spin`), optional
   `name` (a file stem: it names the revisions; default `inline`), `pp` (default the run's `pp`) and `comment` -- built by the data file's own parser, so an
   inline copy of a named entry IS that material (`Deck.AnInlineDeckAndItsNamedTwinBuildTheSameFingerprint`; template `decks/Si_diamond_inline.json`).
   The magnetic decoration and charge order stay in `solid` (`siteSpins`, `siteCharges`).
3. **The file you wrote is never the record of what ran.**  Every run writes `<outDir>/<structure>.rNNN.json` BEFORE the SCF (so a crash still leaves it): the deck + every `--set` + every default filled in + a header + `provenance`
   (command line, input deck path + checksum, the `--set` strings, code version, the resolved CP2K-deviation table, ignored env vars, `restartedFrom`), and after the run `results` (converged, energy, the `postSCF` results, the `run` summary, and `report`: the run's whole run report, copied as it ends, at the live report's paths -- the built meshes, `gridPilot`, the `timing` ledger, every `policy` row; 2026-12-09; and `subRuns`: the runs nested in it, the pilots' and audits' reference runs among them, each under its run-report key and naming its parent in `filed.parent`; 2026-12-10).
   A run whose approximations have an error estimate also writes `<structure>.rNNN.errors.txt` as it goes: each estimate over its target, one line per SCF iteration (`doc/Records/ErrorColumns.md`).
   A host that must HOLD the calculation before its SCF (the GUI's worker thread) calls `qchem::deck::Build(spec, observer)` -- resolved and built, NO SCF, no
   revision -- then `calc->Converge(deck::ScheduleToRun(spec))`.  `Run` is exactly that plus the record and the console: one path.  `Build` takes
   `state.restartFrom` and `state.save` as PATHS (a revision stem and `"auto"` name files under `Run`'s outDir).  `rNNN` is the next free number,
   claimed atomically (parallel jobs cannot collide; a number is never reused).  **To reproduce:** `rundeck X.r003.json` (no `--set`).  **To reproduce with one intentional change:** `rundeck X.r003.json --set key=value` → writes `X.r004.json`.
4. **Units:** energies a person quotes are **eV in the file** (`U_eV`, `Uirrep_eV`, `alpha_eV`); **atomic units in RAM**.  The writer picks the eV value that converts back to the same double, so a record re-runs bit-identically.
5. **A reader is strict**: an unknown key throws, naming the path and the legal keys (a typo must not silently run the default); a missing key keeps the default (so an old deck survives a new field).  A key beginning with `_` is a comment (`_doc`), ignored and not kept.
6. **Important gates are hard-coded integration tests, never a probe command line.**  A gate is a PASS/FAIL check on a result; the framework knows nothing about gates.  Tests call `qchem::deck::Run(spec, prov, dir)` (see `IntegrationTests/GPW/MnO.C`, `Si.C`).

## 3. The schema (see `src/Calculation/Deck.C` for the C++ types and `Imp/Deck.C` for the readers)

**Schema 2** (V-FACADE-PARITY P0, 2026-11-17): the STRUCTURE-NEUTRAL options (spin, charge, pseudopotential, model, seed,
orthogonalisation, symmetry, spins, accelerator, label, accuracy, XC) sit at the TOP; only the periodic-only ones stay in `solid`.
A record is written in schema 2 (`"schema": 2`; absent reads as 2).  **Schema 1 is RETIRED** (2026-11-18, once the GUI's writer wrote
schema 2, qchem-GUI c38d196): a deck stamped `"schema": 1`, or a key at its schema-1 place, is REFUSED by name, naming its home and this
section -- never read with a guessed meaning.  The moves, to respell an old deck by hand: `solid.Nelec`, `charge`, `multiplicity`, `pp`,
`species`, `model`, `seed`, `ortho`, `orthoTol`, `imposeSymmetry`, `accelerator`, `label`, `saveStateTo` go to the TOP under the same name;
`solid.siteSpins` goes to `spins`; `solid.xcMesh` to `mesh` (it went to `xc.mesh` until the quadratureMesh rename of 2026-12-08); and a schema-1 `solid.multiplicity >= 1` meant a POLARIZED solid (before R6
the solid had no spin knob), so it is respelled `"multiplicity": N, "spin": "Polarized"`.  A banked `.rNNN.json` record written in schema 1
no longer resolves (user ruling 2026-11-17: "removing keys is fine as long as we update all our decks accordingly").

**Spin (R6, user 2026-11-17): two orthogonal knobs on every structure.**  `spin` says whether the channels may differ (`"Polarized"`:
two channels, so an AFM or broken-symmetry singlet can hold local moments); `multiplicity` (2S+1) says only S.  A multiplicity > 1
forces Polarized.  An AFM crystal states `"spin": "Polarized", "multiplicity": 1`.

```jsonc
{
  "schema": 2,
  "structure": "NiO_AFM2",                // a name in materials.json -- OR the cell itself, an object:
  // "structure": {"name":"NiO_mine", "lattice":{"vectors_bohr":[[a1],[a2],[a3]]}, "atoms":[{"el":"Ni","frac":[0,0,0]}, ...]},
  "kmesh": [2,2,2],
  "basis": { "data": "VALENCE_LOWQ_VA",   // a BasisSetData name: SIPP_SR, VALENCE_LOWQ_{SR,SR2,SPH,VA,VB}, DZVP, ...
             "file": "x.bsd",               // OVERRIDE: a .bsd used instead of the file "data" names (no registry entry, no rebuild); `--set basis.file=...`.  A bare name is a shipped BasisSetData file; a relative path resolves beside the deck, then from the repo root; an ABSOLUTE path into the repo (or any checkout's BasisSetData/) is REFUSED with its portable spelling (2026-11-28: a deck must run on any machine)
             "angular": "spherical",      // "cartesian" (default) | "spherical": the spherical lattice view (contaminant-free d/f); refused with VALENCE_LOWQ_SR on a transition-metal cell; the old bool "spherical": true still reads (2026-11-12)
             "trim": [{"el":"Li","l":"s","contraction":2}],   // a STATED trim (exclusive with autoTrim): drop the SECOND s contraction the basis file lists for Li, on every Li.  One entry per contraction; a number the file does not have is REFUSED with the ones it has.  {"Z":28,"l":0,"alpha":0.06} still names an uncontracted function by its exponent
                                              // AN ENERGY DIFFERENCE (a voltage, a reaction energy) needs the SAME trim in every phase: each cut costs energy (Li bcc: 0.03 to 200 mHa for one s contraction), and only the same cut can cancel
             "engine": "LibCint",         // MOLECULE only: who computes the Gaussian integrals, "LibCint" (the libcint library, the default) | "MnD" (our own code), or a stated mix: {"default":"LibCint", "fourCentre":"MnD"}; without "default" the other groups have the default engine.
                                          //   Groups: oneElectron, twoCentre, threeCentre, fourCentre, pseudopotential, pointCoulomb, and {oneElectron,twoCentre,threeCentre,fourCentre,pseudopotential}Gradients.  Nothing is mixed
                                          //   unless stated; a group the run needs and its engine has not is REFUSED by name (policy IntegralEngines).  libcint has all but pointCoulomb, so a deck that states coulomb.solver "Analytic" must also state MnD, for every group or for pointCoulomb; libcint's gradients also take spherical functions, ours Cartesian ones only.  libcint takes at most 64 primitives in one contraction: a basis with a longer one is REFUSED, and MnD takes it
             "autoTrim": true },           // the pin-22 vet-stage trim at orthoTol (needs it > 0; orthoTol alone never trims).  Either trim is REFUSED (policy BasisTrim) when it takes an atom's last function of an l its (pseudo-)atom occupies.  autoTrim cuts by exponents, so it is also REFUSED when a cut would take several contractions that share them (every MOLOPT basis): the message lists them, what cutting each alone does to min eig S, and the "trim" line to state
  "Nelec": 0, "charge": 0,                // Nelec 0 = derived (Σ species valence - charge); a stated Nelec must equal that or the run is REFUSED
  "species": [["Na",9]],                  // per-element valence overrides of the pp set (empty = the material's)
  "pp": "gth-lda-valence",                // the pseudopotential set (absent = the material's)
  "model": "LDA",                         // the model: a solid LDA (Dirac + VWN5, default) | PADE (libxc LDA_XC_TETER93 = CP2K's PADE, the GTH-PADE PPs' own); a PP fitted with another functional = a warn-and-run policy row;
                                          // a molecule (Deck NonPeriodicJson) PBE0 (default) | HF | LDA | PBE | ..., an atom HF (default)
  "dispersion": "D3(BJ)",                 // a MODEL choice (absent = "none"): Grimme's D3 with Becke-Johnson damping, TWO-BODY ("D3(BJ)"), or with
                                          //   the ATM three-body term ("D3(BJ)-ATM", the expert option).  Its parameters are the model's
                                          //   published fit (PBE, PBEsol, BLYP, PBE0; policy row Dispersion, qchem.DispersionPolicy), and a model
                                          //   with none (LDA, PADE) is REFUSED.  Energy ("Edisp"), forces and stress; the real-space sum is
                                          //   converged to a tenth of `accuracy` per atom (pin 1).  Needs simple-dftd3 (scripts/deps-install).
                                          //   A SOLID's for now: a molecule or an atom refuses it.  OpenWork §2 D3 row, lane A 2026-12-02.
  "spin": "Polarized", "multiplicity": 1, // R6: the spin group and S (above)
  "seed": "IonicSAD", "ortho": "CholeskyPivoted", "orthoTol": 1e-4,
  "accelerator": "Null",                  // EVERY kind, its one home (P2): Auto (default: a solid's per-stage policy; DIIS on a molecule
                                          // or an atom) | DIIS | GDM | Ladder | Null (a solid only: a molecule or an atom REFUSES it)
  "imposeSymmetry": false, "spins": [1,-1,0,0],   // spins: the stated magnetic ordering, +1/-1/0 per site (was solid.siteSpins)
  "subgroup": "D2h",                      // a STATED abelian subgroup of the detected group, IMPOSED instead of the whole group (every kind but the
                                          //   atom; user ruling 2026-12-17): C1, Ci, Cs, C2, C2h, C2v, D2, D2h, or {"group":"D2h","z":[0,0,1],"x":[1,0,0]}
                                          //   with its principal (z) and secondary (x) axes; unstated, a molecule takes its own frame, a solid the
                                          //   Cartesian axes.  Refused (policy ImposedGroup) when it is not a subgroup.  A polarized solid states spins.
                                          //   A MOLECULE also takes its WHOLE group by name, "Td", "C3v", or "Dinfh" / "Cinfv" when it is linear (user
                                          //   ruling 2027-01-01): Hartree-Fock only so far, no save, restart, geometry step or minimum check (policy
                                          //   WholeGroup), and a run that ends with a level partly filled FAILS (policy PartlyFilledLevel)
  "occupations": [{"irrep":"B3u","up":1,"down":0}, ...],   // the fill STATED per irrep and spin, HELD (never re-ranked across irreps;
                                          //   policy StatedOccupations): a molecule's Mulliken labels of its imposed group (Σg+, Πu, ... on a line; whole levels only); an atom's blocks
                                          //   "s", "p", "p{1,0}" (an m set; the m left out form an empty block); counts add up to the run's
                                          //   electrons.  NOT on a solid yet (its k-blocks have no irrep blocks).  A kT = 0 integer fill that
                                          //   splits a degenerate level WARNS and advises these two keys (policy DegenerateIntegerFill).
  "accuracy": 1e-5,                       // THE ONE accuracy target eps (pin 31)
  "xc": { "fit": "Auto", "rho": "exact",  // the Vxc fit basis, the density XC sees
          "ldaCorrelation": "VWN5",       // model LDA's correlation, by its literature name: "VWN5" (Vosko-Wilk-Nusair 1980, default) | "PZ81"
                                          //   (Perdew-Zunger 1981, libxc LDA_C_PZ: pw.x's 'sla+pz', CP2K's PZ81).  Unstated under policy.qeCompat:
                                          //   PZ81.  Another model refuses it (policy LDACorrelation); a solid's only so far (molecule/atom refuse it).
          "exactExchange": 0.25 },        // a MOLECULE's hybrid fraction a in (0,1]: a*K_HF + (1-a)*E_x^LDA + E_c (absent = 0, pure DFT).  LDA
                                          //   models only for now (a GGA / PBE / PADE hybrid is REFUSED, policy row Hybrid); a solid or an atom
                                          //   refuses the key.  Needs the four-index tensor (the ERI4 RAM check fires).  V-HAM-COMPOSE step 3, lane S 2026-11-27
  "mesh": { "cellKind": "Auto|Uniform|Becke", "nRadial": 40, "angularDegree": 29, "beckeEps": 1e-6, ... },
          // THE RUN'S QUADRATURE MESH (user 2026-12-07, "yes rename it, quadratureMesh is fine"): one recipe for every mesh the run builds --
          //   XC, a mesh-based Hartree (delta / multipole), the molecular pseudopotential, the SAD seed, the Δρ measure and the site moments.
          //   Its OLD place `xc.mesh` (earlier `solid.xcMesh`) still reads as an alias; stating both is refused; a record writes `mesh`.
          // mesh.angular and mesh.angularDegree: "Lebedev" builds the cheapest tabulated rule of AT LEAST the stated degree, and says so when it
          //   rounds up.  The rules from degree 29 up: 29 (302 directions), 31 (350), 35 (434), 41 (590), 47 (770), 53 (974), 65 (1454); past
          //   65 is refused.  Since 2026-12-31 a stated 36-41 builds the degree-41 rule and 42-47 the degree-47 rule (all of them built 53
          //   before, a denser mesh: state 53 to keep it); 48-52 still build 53.  "GaussLegendre" builds any degree as stated.
          // mesh.partition, THE SITE PARTITION (user rulings 2026-11-21 / 2026-12-08): the fuzzy cells an atom-centred mesh's weights, its
          //   weight response and every site share are made of.  Three orthogonal axes, every combination buildable:
          //     {"cell": "Becke" | "SSF", "normalisation": "Plain" | "Laqua", "shift": "None" | "BraggSlater" | "TreutlerAhlrichs",
          //      "laquaRCut": 5.0}   (default {Becke, Plain, None}: today's partition)
          //   or a published paper's name: "Becke" (1988), "BeckeSizeAdjusted" (Becke 1988 with its appendix's Bragg-Slater size adjustment),
          //   "TreutlerAhlrichs" (1995), "SSF" (Stratmann-Scuseria-Frisch 1996), "ModifiedBecke" (Laqua-Kussmann-Ochsenfeld 2018).
          //   REFUSED: mesh.beckeOrder beside SSF (no order); a size adjustment on an element without a Bragg-Slater radius (the noble gases,
          //   At, Fr, Z > 95; policy PartitionRadii); forces or stress (relax, gradient, a forces request) on the Laqua normalisation, whose
          //   min(R_cut, R_ij) kinks at R_cut (policy PartitionForces, user ruling 2026-12-08).
          // A SOLID's mesh, three forms (2026-11-26):
          //   unstated (or cellKind Auto): the policy picks the route.  An energy run its raster pilot measures tries UNIFORM first and switches
          //     to the Becke mesh when the uniform XC term stalls over eps (policy rows SolidXCRoute, SolidXCRouteSwitched); a GGA takes Becke;
          //     a geometry run takes Becke; with no pilot (accuracy 0) the point-count selector picks.
          //   {"cellKind": "Becke"} and NOTHING else: the Becke route STATED, its mesh SIZED BY EPS -- entered at the calibrated (40, L29) and
          //     climbed by the pilot like an unstated one (row SolidXCRoute: "Becke stated; mesh sized by eps").
          //   any recipe field beside the kind (nRadial, angularDegree, angular, ...): that mesh STATED -- audited against eps, a WARN row on a
          //     miss, never raised.  (Before 2026-11-26 the kind alone meant this, with the (40, L29) recipe.)
  "coulomb": { "route": "Auto",            // Auto (UNSTATED: a molecular density model takes the ROUTE HEURISTIC's pick, policy row CoulombRoute -- the
                                          //   predicted cheapest route that meets eps, today Exact or Delta, its counts x the named calibration in
                                          //   src/Calculation/CoulombRoutePolicy.C; any fit key, a Hartree grid included, means Fit; an atom and a solid
                                          //   resolve it to Fit, as before; user ruling 2026-11-27, lane S) |
                                          //   Fit (the fit / solver keys below) | Exact (the four-centre J through the ERI4 tensor, the fit keys refused;
                                          //   "exact-J DFT", policy row ExactCoulomb: Direct-only RAM, warned on every use).  HF: an unstated route is
                                          //   Exact (plain HF); a stated Gaussian fit (fit Auxiliary, auxBasis, metric or constraint) is "RI-J HF" (fitted J,
                                          //   exact K; policy row CoulombFit); Delta / Multipole on HF are refused (CoulombRouteForHF).  V-HAM-COMPOSE, lane S 2026-11-25
               "fit": "Auto",             // a MOLECULE's fitted Hartree: Auto (route Fit stated, no fit: Delta, user ruling 2026-11-22) | Auxiliary (a Dunlap fit) | Delta (rho on the XC mesh,
                                          //   radial Poisson) | Multipole; a solid refuses the block (its Hartree is its density ball)
               "solver": "Auto",          // how the Delta route finds v at its points: Auto (= RadialPoisson) | RadialPoisson | DirectSum |
                                          //   Analytic (v_g = sum D_kl (kl|delta_g), the COSX / sn-K kernel; Delta fit, finite structures only;
                                          //   lane S 2026-11-25).  HF refuses a stated solver; Auxiliary / Multipole refuse DirectSum and Analytic
               "metric": "Auto", "constraint": "Auto",   // the Auxiliary fit's two axes (V-FIT-AXES): metric Coulomb (Dunlap) | Overlap
                                          //   (not built yet, refused); constraint Charge | None.  Auto = Coulomb x Charge.  Delta / Multipole
                                          //   refuse a stated metric and the Charge constraint
               "lMax": 0, "nRadial": 0,   // the Delta / Multipole Hartree's grid knobs: lMax = the radial Poisson's l cut (0 = the route's own: 16 for
                                          //   Delta, the angular rule's bound degree/2 for Multipole, which refuses more); nRadial = the Hartree's own
                                          //   radial count (0 = the XC mesh's).  Exact refuses both by name.  Also keys of a coulombAudit reference
               "generated": { "tau": 1e-6, "lMax": 4, "addedL": 1 },   // the Auxiliary fit set MADE FROM THE ORBITAL BASIS (auxBasis "generated"; stating
                                          //   this block, even empty, implies it).  Each key is optional: tau (the Cholesky threshold, Ha) and lMax (the
                                          //   highest fit l, 0-6) are chosen from the accuracy when left out, addedL (EXPERT: how many l are added above
                                          //   each element's highest) is 1.  Policy row GeneratedCoulombFit says which were stated; the run report's
                                          //   `generatedCoulombFit` lists the functions per element.  Either engine, Cartesian or spherical;
                                          //   an atom and a solid refuse it.  A coulombAudit reference states all three
               "auxBasis": "A2_coul" },   // the Auxiliary route's fit file stem (A1_coul, A2_coul); empty = A2 (A1 where A2 misses an element).  An atom
                                          //   refuses it; so do the Delta / Multipole routes (on HF it selects RI-J HF).  Every Auxiliary run reports the fit's energy error,
                                          //   measured against the exact Hartree energy at the seed and at the converged density (policy CoulombFitResidual), WARNING over eps x N
  "solid": {                              // the PERIODIC-ONLY options
    "kShift": [0,0,0], "densityEcut": -1, "cutoffFactor": 2,
    "firstIterateMargin": 1.0,            // EXPERT, Ha per atom: iterate 1 below (sum of the free pseudo-atoms' energies) - margin x N_atoms is REFUSED as a collapse (kFirstIterateMargin, its record at the declaration); >= 0
    "quotientAllowance": 1e-7,            // EXPERT: the quotient range audit's allowance factor eta (kQuotientAllowance, its record at the declaration): a static term whose Rayleigh quotient along the basis's weakest directions leaves its rigorous range by more than eta x |A|_F/lambda is REFUSED before iteration 1; >= 0
    "meshSymmetric": true,                // (old name xcMeshSymmetric, an alias) FREE run: XC mesh invariant under the group detected at THIS geometry; false = the plain atom-centred mesh (a displacement path needs false)
    "xcRungFeed": "auto",                 // EXPERT, uniform XC only: how the XC raster (rho[D] at L0's points) sees the ladder's completion rung -- two
                                          //   exact routes that differ in COST (user ruling 2026-11-26, qchem.XCRungPolicy):
                                          //   "pairsOnL0" (B) the rung's pairs collocated a second time onto L0's raster;
                                          //   "rungMultiple" (C) the rung's raster rounded up to an integer multiple m of L0's, XC reading L0's points off
                                          //   Hartree's own collocation (Hartree's rung raster rises with it: <= 6e-10 Ha measured);
                                          //   "auto" (default) the cheaper on the rule prod(m) - prod(x) < 1, x = the rung's own raster / L0's per axis
                                          //   (C whenever the rung is no finer than L0); B when it cannot be formed.  A stated value wins; the
                                          //   [policy] XC rung feed line prints x, m, both predicted extras and the choice.  No rung: nothing to choose.
    "cellStrainAllowance": 0,             // the strain (linear fraction) a geometry session may follow: every size is decided on the reference cell grown by it
                                          //   (CellHalf_Design §3), so a larger value costs grid points.  A cell relax stating none takes 0.05 (policy RelaxCellStrainAllowance).
    "xcPointsRetention": "auto",          // EXPERT: whether a fixed-D REFERENCE's XC points (quadrature + its Phi / grad-Phi tables) stay in the
                                          //   run's registry for the next pilot round (hub option B stage 3; qchem.PhiTablesPolicy).  The run's own
                                          //   points are always kept.  "auto" (default) keeps a reference's entry while everything held plus it fits
                                          //   half the run's memory budget (kPhiPeakHeadroom), else frees it after use; "keep" / "rebuild" force it.
                                          //   The [policy] XCPointsRetention row prints each entry's bytes, what is held and the choice.
    "tolerances": { "screenEps": 1e-10, "densityEps": 1e-10, "vlocEps": 1e-5, "fieldSharp": 0.667, "relCutoff": 0, "mgridEcuts": [], ... },
    "policy": { "cp2kCompat": false, "streamFold": true, ... },     // the declared CP2K deviations; ONLY stated routes are recorded
    // policy.qeCompat (user ruling 2026-12-22; doc/Records/QECompatInventory.md): the pw.x umbrella -- every unstated route with a QE
    //   setting takes QE's value (beckeXC off: the uniform XC grid; hubbardEigen on), a stated route wins, the [policy] QECompat row lists
    //   each resolution.  What we cannot match yet is REFUSED by name (QECompat).  Both umbrellas true is refused.
    "hubbard": [ { "site":0, "l":2, "U_eV":4.0, "orthoAtomic":true, "Uirrep_eV":[...], "alpha_eV":0 } ],
    // "projector": "pseudoAtomic" (DEFAULT since 2026-10-25: the GTH pseudo-atom's l orbital in its OWN 16-exponent pool,
    //              independent of the orbital basis -- QE/hp.x's projector; "orthoAtomic" = QE's ortho-atomic over the set)
    //            | "siteLMultiplets" (read alias "siteShells"; CP2K's LOWDIN: every l LMultiplet of the orbital basis on the site; the CP2K-parity route, say it
    //              where it is meant).  One kind per run.  "radial" / "atomicRadial" are RETIRED (a deck asking for a
    //              contraction is refused; an old record's inert defaults still load).  Record: Records/HubbardUHistory.md (HubbardProjectorPlan, retired)
  },
  "scf": { "NMaxIter":200, "minDeltaRhoPerElectron":1e-6, "deltaRhoMeasure":"L1PerElectron|MaxDeltaD",
           "mixer":"Auto|Linear|Kerker|Pulay",   // Auto (default): a hand-set kerkerG0/pulayDepth recipe is kept; else linear today (see SCFParams::Mixing)
           "minFD":1e-5, "minDeltaE":"off", "minDeltaFD":"off", "minVirial":"off",   // a GATE is a threshold or "off" (2026-11-02; the 1e30 sentinel still reads as off, with a notice)
           "minRelaxRo":0.0,                     // the FLOOR of linear D-mixing's adaptive step (a retraction shrinks α by 0.8, never below it); 0 = none
           "pulayDepth":8, "pulayStart":5, "kerkerG0":1.0, "useMOM":false, "smearingkT":5e-3, ... },     // SCFParams, one stage ...
  "schedule": [ {"accelerator":"DIIS","scf":{...}}, {"accelerator":"GDM","scf":{...}} ],   // ... OR an annealed recipe (never both)
  "acceleratorOptions": {                 // HOW each stage's accelerator is tuned (the stage says WHICH); omitted = the GPW production recipe
    "diis":   {"nProj":8, "engageBelowFD":0.1, "svTol":1e-9, "svTolRel":1e-4},
    "gdm":    {"engageBelowFD":1.0, "trust":0.1, "trustBackoff":0.25, "trustMin":1e-4, "pcFloor":0.1, "aufbauTol":0.0, "aufbauMaxRepicks":8},
    "ladder": {"gdm":{...same keys, trust 0.5...}, "eThresh":1e-8, "stall":5, "floor":1e-8, "switchAt":1e-6, "signal":"EnergyChange|Error"} },
  "state":   { "save": "auto", "restartFrom": "NiO_AFM2.r003" },       // CK-1: auto = <outDir>/states/<stem>.h5; a bare NAME (no '/', no .h5) = <outDir>/states/<name>.h5 for save and restartFrom alike (restartFrom's revision stem keeps its lineage); anything else is a path; runs the FINAL stage only.  A shipped deck names its states, never an absolute path: run it with `--out $(scripts/rundir qchem6 <Material>)`
  "postSCF": [                            // post-convergence actions on the converged calculation, IN ORDER; each reports itself; results go in the revision
    {"estimateHubbardU": {}},                                            // ACBN0 (U,J) from the last iterate; "occupancy": "matrix" | "perOrbital" (eq 10a)
    {"hubbardLoop": {"maxOuter":8, "tolU_eV":1e-3}},                     // ACBN0 outer loop
    {"independentResponse": {"nq":2}},                                   // chi0 on an nq^3 q-mesh (nq must divide every kmesh division)
    {"hubbardLinearResponse": {"nq":2, "perturb":[0,1], "tol":1e-8, "maxIter":200, "restart":40}},   // the self-consistent chi on an nq^3 q-mesh (default 1 = q=0 of this cell; complex is never stated -- `solid.forceComplex` is RETIRED, refused by name (2026-11-19): the deck runs the ground state on real TRIM blocks and the response as a second, complex run that adopts the state -- the `ResponseSplit` / `AdoptState` policy rows); U over the q-mesh's supercell
    {"hubbardLinearResponse": {"perturb":[0], "resolve":"eigen"}},       // ORBITAL-RESOLVED: "manifold" (default, hp.x) | "slot" (one channel per +U slot = site irrep) |
                                                                         //   "eigen" (occupation eigen-orbitals inside each slot; QE orbital_resolved / Macke 2024).  perturb still names
                                                                         //   MANIFOLDS (all their channels are perturbed); prints a [response] channel table with each channel's composition
                                                                         //   on the projector functions, and the U lines full / 1x1
    {"hubbardFiniteDifference": {"perturb":[0], "alpha_eV":0.027}},      // the FD cross-check of the above
    {"coulombAudit": {"route":"Exact"}},                                 // a MOLECULE's Hartree against a STATED reference route at the converged D, on the
                                                                         //   run's mesh: dE_H, max|dJ_ij|, wall (an Auto route is refused).  A Fit reference
                                                                         //   takes fit / auxBasis / lMax / nRadial as the coulomb block does: one D, one mesh,
                                                                         //   every l cut (multipole plan step 4)
    {"gridAudit": {"referenceMargin":8}},                                // GRID AUDIT (doc/GridEpsilonPlan.md §3): every term rebuilt on rasters referenceMargin FINER (alias
                                                                         //   exponent x_ref - x_run) at the converged D; per term max|dH_ij| and dE + the run's own grid-audit
                                                                         //   verdicts (console, report section `gridAudit`, `results`).  Needs no +U
    {"meshAudit": {"nRadial":80,"angularDegree":48}},                    // the converged D re-evaluated on a finer REFERENCE Becke mesh (defaults 80 / 48), term by
                                                                         //   term (old name xcMeshAudit, an alias; a solid's, a plane-wave run refused)
    {"eggBox": {"shift":[0.03,0.02,0.01]}},                              // the rigid translation (bohr) of every atom at the converged D, term by term (free, U = 0, GPW)
    {"displace": {"points":[{"atoms":[0],"delta":[0.1,0,0]},            // GEOMETRY POINTS through ONE SolidSession (OpenWork F): the reference at the deck's positions, then each
                            {"atoms":[],"delta":[0.1,0,0]}]}},           //   point -- `atoms` (structure order; [] = every atom, the egg-box twin) moved by `delta` bohr.  The session
                                                                         //   sizes its rasters on max|dH_ij| (pin 31) and freezes them and the basis across the points; the main
                                                                         //   run (sized on |dE|/atom) is NOT reused.  Results: reference energy, per point E and dE.  A free GPW
                                                                         //   run needs solid.meshSymmetric false (the plain mesh).  Use it, not two Energy decks, for a curvature
    {"gradient": {"cell":true}}                                          // THE CONVERGED RUN'S GRADIENT (lane A 2026-12-01), no SCF re-run: E, forces, (cell) the stress and
                                                                         //   pressure, and g over the free coordinates of the group DETECTED at the deck's geometry (Wyckoff
                                                                         //   parameters, then free strains), max|g|, and the OFF-GROUP residual (what a free run breaks).  The
                                                                         //   record carries the run's gates.  REFUSED unless the final stage gates [F,D] or Δρ (a Hellmann-
                                                                         //   Feynman gradient needs a stationary density), and on an orthoAtomic / siteLMultiplets +U projector
    {"relax": {"cell":true, "positions":true, "eps":1e-5, "algorithm":"auto",   // A GEOMETRY RELAXATION (lane A 2026-12-02), the LAST action: the converged run IS point 0 (no second
               "maxSteps":50, "pressure_GPa":0, "group":"detected",   //   SCF), every later point carries D and samples on its rasters (history: rasters held/frozen/piloted).
               "writeDeck":true}}                                        //   q = the free Wyckoff parameters (+ free strains with cell) of the group DETECTED at the deck's
                                                                         //   geometry (imposed: its kept ops; group "none" = P1).  eps (absent = the deck's accuracy) sets the
                                                                         //   thresholds (OptimizerOptions::FromEps); algorithm auto | bfgsRfo | lbfgs.  Writes <revision>.relaxed.json
                                                                         //   at every new lowest point: that structure INLINE, the same relax -- a killed relax RESUMES by running
                                                                         //   it, EXACTLY: the point's SCF state is saved beside it (states/<revision>.relaxed.h5, the deck's
                                                                         //   state.restartFrom), restarted as a geometry client on the grids it ran on (its rasters, ball and Becke
                                                                         //   rung), and the relax carries "hessian" (BFGS's curvature, n x n in the map's coordinates) and
                                                                         //   "trustRadius", so BFGS continues where it stopped; after a collapse of the radius they are the
                                                                         //   last accepted point's curvature and the initial radius (written values, not knobs: a size that is not the
                                                                         //   map's is reported, policy RelaxCurvature, and the model Hessian used).  Record: map, thresholds, resume
                                                                         //   (exact, warm keys, SCF iterations), curvature (carried | model), history (E, max|g|, rms, |s|, accepted,
                                                                         //   SCF iterations, rasters, seconds, cell + R per point), final E.  REFUSED at --check: not last;
                                                                         //   positions false; pressure_GPa != 0; a free GPW run with meshSymmetric true; group none on an
                                                                         //   imposed run; no stationarity gate (as gradient); a +U projector with no derivative.
                                                                         //   A cell relax needs solid.cellStrainAllowance > 0: unstated, the policy RelaxCellStrainAllowance takes 0.05.
  ]
}
```
Pre-flight (`Resolve`, before any revision is claimed) refuses a deck that cannot work: no Hubbard manifold for a `postSCF`, an `nq` that does not divide the k-mesh, a `perturb` index past the manifolds, `vet`+`trim`, ... .
It deliberately does NOT refuse "imposeSymmetry + a response": whether an imposed group reduces a k-mesh depends on the group (NiO AFM-II 2×2×2: 8 → 8); the response throws at run time if the mesh was reduced (`--check` prints a note).

## 4. Where things are

| what | where |
|---|---|
| the deck types, readers/writers, `Run`, `Vet`, `--set`, revisions | `src/Calculation/Deck.C`, `Imp/Deck.C` (module `qchem.Deck`); tests `src/Calculation/tests/Deck.C` |
| the CLI | `CLIapps/rundeck.C` |
| shipped decks | `decks/` (recipes), `decks/bench/` (CP2K-parity benchmark rows; `scripts/retake5a` runs them), `decks/ladder/`, `decks/probes/`, `decks/campaigns/{NiO,MnO,MnO2,LiMn2O4}/` (see §5) |
| the retired-variable table (name → deck key) | `src/Calculation/Imp/Environment.C` `RetiredEnvironmentSet`; the settings reference page `src/Common/Settings.dox` (Doxygen) |
| what each old knob became | `Records/EnvKnobInventory.md` §6–§11 (esp. §10.2 mapping table, §11 the campaigns) |
| supercell structures | `materials.json` (`Si_diamond_2x1x1|2x2x1|2x2x2`) |
| the `scripts/` | `vet-decks`, `audit-getenv`, `audit-settings-doc`, `retake5a`, `rundir` (run-data home) |

## 5. The campaign decks (`decks/campaigns/`)

Thirty decks, one per log in `~/Code/qchem6-runs`.  **Two are exact** translations of saved `.cmd` files (`mno_afm2_free_U0_{radEvery,ortho}_chi_20260930.json`).  **The other 28 are DRAFTS** rebuilt by `scripts/log2deck.py` (retired 2026-12-02, CleanupHistory3 §LOG2DECK) from what each log printed
about itself; the deck's `_doc` lists what the banner did not carry and was ASSUMED (the convergence threshold, 1e-6).  All vet.  A draft must be judged by the person who ran the original before its numbers are compared with a banked one.

## 6. What is NOT in the deck system (yet)

Molecular (non-periodic) runs (`Calculation`/`AtomCalculation` facades, `molecules.json`) — a later increment.  `gpwprobe becke-ladder` (an instrument that scores quadrature rules on a frozen density).  The `CP2K`/`QE` oracle runs (their own inputs).
The structure-equivariance discriminators (swap sublattice, shift) are to become gtests.

## 7. Adding a setting (the rule that keeps this true)

A value that can move a number goes in `SolidCalcOptions` / `SCFParams` / `RunPolicySpec` (or the matching struct) **and** in `Imp/Deck.C`'s `ToJson`/`FromJson` (the reader's `Done()` will refuse the key until you do), with a default equal to today's behaviour so no anchor moves.
Never read it from the environment: `scripts/audit-getenv` fails the ctest run.  Add a deck test (`src/Calculation/tests/Deck.C`).
