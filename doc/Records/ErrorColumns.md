# Error/ε columns in the SCF iteration log: inventory and measurements

RECORD (lane S, 2026-12-29). The OpenWork §3 row "Error/ε columns in the iteration log". User, 2026-12-29: *"I think while we are
developing this epsilon program we should have as many samp/τ columns as we can think of. It gives us instant visibility."*

Each is an approximation's estimated energy error over the target ε × atoms (Ha). It is a probe: it gates nothing and changes nothing in
an SCF. On a row that shows the first-order energy E_T, the estimate is the input density's. On a geometry run, whose target is a matrix
element, the estimates still read the energy.

**Where they show** (user 2026-12-29, agreeing to a split of the console row, and asking that it go through the run report rather than
around it):

- the console row: one column, `err/ε`, the largest ratio and whose it is (`4.8e-01 J∫ρ`; `!` above 1; `----` when no term made an estimate);
- the console once, when the SCF ends: `errorOverEps`, every estimate, its ratio and whether it is over;
- the run report: the same block, and `errorOverEpsTrace`, one row per iteration with every ratio;
- `rundeck`: that array in `<revision>.errors.txt` beside the record, one line per iteration as it is made, so `tail -f` follows it. The
  file is a copy (`report::TableFile`, opened by `deck::Run`); a run with no such approximation leaves none;
- the observer and the GUI: every ratio as a cell of the `IterationRow`, plus `err/ε`.

## 1. Columns

| column | runs | what it reads | errs | cost per iteration |
|---|---|---|---|---|
| `samp/τ` (before this work) | a field mixer's LDA solid | the ρ̃ sampler | see `SamplingCol` | free |
| `XC∫ρ/ε` | every DFT run, LDA and GGA | 4/3 \|E_xc\| \|∫ρ − N\| / N on the XC points | either way, within 3.3 in 14 of 15 molecular cases, 12 low in one; about 10 high on NaF's Becke mesh | arithmetic on numbers in hand |
| `J∫ρ/ε` | a solid's raster; an atom's or molecule's δ or multipole fit | 2 E_H \|∫ρ̃ − N\| / N on the Hartree points | either way, within 2 in 7 of 9 cases, 8 high and 11 low at the ends | arithmetic on numbers in hand |
| `ball/ε` | GPW solids | the Hartree energy past the last G, from the two outer layers of the G sum | either way, within 3.5 where the tail is above 1e-9 Ha | 0.08 ms for 1917 G (all three walks of the map, the old one included) |
| `lMax/ε` | a molecule's δ or multipole fit with the radial Poisson solver | 1/3 of what the last four l gave ½ q·v | high, by 4 in the median, 3 low at worst | not resolved: 0.373 and 0.371 s/call with it, 0.401 and 0.366 without |
| `fit/ε` | a molecule's Gaussian Coulomb fit | the exact Hartree energy less the fitted one, from Hermite Gaussians (lane H) | the error itself; low by at most 1e-7 Ha | 0.1 to 1 iteration, 6 on SF₆ AE: `GeneratedFitBasis.md` §6 |

`fit/ε` shows `----` on orbitals above l = 4, and an atom's radial fit has no such column: neither can expand its density.
A plane-wave run has no `ball/ε`: its ball holds every orbital pair. An atom has no `lMax/ε`: its density is spherical. `J∫ρ/ε` cannot see
a raster's alias past G = 0. The multipole fit's second leg cancels part of the l tail, so `lMax/ε` should read higher there; not measured.

**Adding one** (it then shows in all five places): one `ErrorSource` enumerator (`src/Hamiltonian/Energy.C`), one title in `ErrorTitle`
(`src/SCFIterator/Imp/SCFIterator.C`), the kind's `ErrorTrace` listing it, and `AddErrorEstimate(source, Ha)` where the term files its energy.

## 2. No cheap measure, and what covers it

| approximation | kinds | covered by |
|---|---|---|
| the XC energy's quadrature error past the electron count | all | the mesh pilot, `meshAudit`, `gridAudit`. The angular rules are not nested, so there is no free coarser sub-rule |
| the raster's alias past G = 0 (Hartree, and a uniform XC raster) | solid | the raster pilot, `gridAudit` |
| the δ Coulomb operator's radial interpolation error | molecule | the mesh pilot, `coulombAudit`. It is what is left at 140 / 59: 1.6e-6 Ha, where `J∫ρ` reads 1.4e-7 |
| the gradient's sampling in a GGA | solid | the raster pilot |
| Fock integral screening (ERI4 floor 5e-16) | molecule, atom | nothing: it is a fixed constant, not sized from ε |

## 3. Static: do not depend on D, so no column

A solid prints them once before the SCF, on the `[<label> run] accuracy: eps=...` line, each with its bound and calibration: `vlocEps`,
`pairRoutingEps`, `screenEps` and `densityEps` (with the rigorous overlap dropped against its limit), `imageTailEps`, the raster exponents.
Nothing was added to that line. The dispersion cutoff, the Ewald sum, the nonlocal PP mesh and `beckeEps` are static and are not on it.
Not measured here: how far each delivers against ε.

## 4. Measurements

LDA, dzvp for the molecules, ε 1e-6. Estimate and truth in Ha.

**`XC∫ρ`**, exact J, truth = E_tot less the 150 / 59 mesh's (radial points / angular degree):

| mesh | H₂O est | truth | N₂ est | truth | CH₄ est | truth |
|---|---|---|---|---|---|---|
| 40/29 | 1.7e-4 | 5.3e-5 | 1.3e-4 | 1.1e-4 | 5.5e-4 | 3.4e-4 |
| 60/29 | 1.9e-5 | 1.8e-5 | 2.4e-6 | 6.0e-6 | 1.1e-5 | 2.0e-5 |
| 80/29 | 2.8e-6 | 1.4e-6 | 6.2e-6 | 3.3e-6 | 2.4e-6 | 1.7e-6 |
| 80/47 | 3.3e-6 | 1.3e-6 | 5.6e-6 | 3.4e-6 | 1.2e-6 | 1.8e-6 |
| 100/47 | 6.3e-8 | 7.3e-7 | 7.2e-7 | 9.4e-7 | 1.1e-7 | 2.5e-7 |

**`J∫ρ`**, δ fit, truth = \|E_H − exact J's\| at the same D:

| case (mesh, lMax) | estimate | truth |
|---|---|---|
| CH₄ 40/29, 14 | 4.4e-3 | 4.2e-3 |
| N₂ 40/29, 14 | 1.2e-3 | 1.0e-3 |
| H₂O 40/29, 16 | 1.4e-3 | 1.8e-4 |
| NaF molecule 80/47, 23 | 2.2e-4 | 2.5e-4 |
| N₂ 80/47, 23 | 4.8e-5 | 6.8e-5 |
| H₂O 80/47, 23 | 2.6e-5 | 4.5e-5 |
| LiF 80/47, 23 | 1.4e-5 | 1.8e-5 |
| CH₄ 80/47, 23 | 9.5e-6 | 1.8e-5 |
| H₂O 140/59, 24 | 1.4e-7 | 1.6e-6 |

**`ball`**, truth = the grid audit's Hartree ΔE against the ball doubled, at fixed D (stated `densityEcut`, Ha):

| case | estimate | truth |
|---|---|---|
| Si Γ, 6 | 2.0e-6 | 6.9e-6 |
| Si Γ, 10 | 7.0e-7 | 3.4e-7 |
| Si Γ, 14 | 8.2e-9 | 2.4e-8 |
| Si Γ, 20 | 4.0e-10 | 7.8e-11 |
| NaF Γ, 30 | 1.1e-3 | 7.0e-4 |
| NaF Γ, 45 | 2.2e-4 | 1.6e-4 |
| NaF Γ, 60 | 4.4e-5 | 3.9e-5 |

**`lMax`**: H₂O, N₂, CH₄, LiF and the NaF molecule at 80/47, lMax 8 to 20 in steps of 2, truth against lMax 23. In the 22 of 35 cases whose
truth is at least 3e-6 (below that the lMax 23 reference is not converged enough), truth over the last four l's energies is 0.09 in the
median, at most 0.5 in 20, then 0.65 and 1.0. The calibration `kLTailShare` = 1/3 sits on the high side of the median, so a default run at
lMax 16 is not flagged on a tail that measured under ε.

## 5. Tried and dropped

- **Own-site multipole energy of the last l.** 90 times low on H₂O at lMax 8, 1500 times at 12: the error is one site's channels read at
  another nucleus, which own-site energies do not see. The channels' own share of ½ q·v, read off the synthesis's running sum, does.
- **A geometric continuation in l.** The pairs of l change sign; 27 times low on H₂O at lMax 12, 4000 times high on N₂ at lMax 8.
- **The ball's last G kept from the first fit.** The seed's ball is smaller than the run's, so every later G fell in the last layer (3e3 high).
