// File: Calculation/Imp/RunPolicy.C  Resolving the deviation set once (see the interface for WHY).
//
// THE SITES THAT CONSULT THIS POLICY (each handed its value from the run's SolidSetup::policy since D-MUTABLE-STATICS-RUNPOLICY; there is
// no process-wide policy to read) -- the decisions as first placed, kept so the list is checkable against a grep:
//   DMLowRank   -> ChargeDensity/Imp/Factory.C          (which rho route the density factory builds)
//   StreamFold  -> BasisSet/Lattice/Imp/BasisSet.C   (whether the collocation streams are orbit-folded)
//   MixRhoM     -> ChargeDensity/Imp/DensityMixer.C     (which channel basis the G-space factories compose in)
//   XCFromDM    -> Hamiltonian/Internal/Imp/PWTerms.C   (which rho the XC term is fed)
//   SymmetryImposition -> Calculation/Imp/SolidCalculation.C (ANDed with RunOptions::imposeSymmetry)
//   BeckeXC     -> Calculation/Imp/SolidCalculation.C          (passed to policy::ResolveQuadratureMesh as allowBecke)
//   DAwareScreen-> BasisSet/Lattice/Evaluators/GPW/Imp/Evaluator.C (WHICH LatticeScreener the evaluator builds)
//   PrefactorTaskList -> Calculation/Imp/SolidSetup.C SolidOptions (GPWTolerances::cp2kTaskList, which the MnD evaluator's task list reads)
// Two further CP2K deviations are TYPED OPTIONS rather than env flags and are therefore NOT here:
// the raster demands (0 = the ball's own raster, which IS CP2K's bet, vindicated by doc/OpenWork.md N2) and
// RunOptions::cutoffFactor (C=2).  They are chosen by the caller and reported by the run banner
// beside these, so the printed table is still complete even though the mechanism differs.
// (quadratureMesh WAS a third such typed option; 2026-08-28 promoted it to the table above -- it is 43% of the
// MnO row, which is far too large a difference to leave resting on caller discipline.)
module qchem.RunPolicy;
import std.compat;

namespace qchem
{

RunPolicy::RunPolicy(const RunPolicySpec& spec)
    : itsSpec(spec), itsCP2KCompat(spec.cp2kCompat), itsQECompat(spec.qeCompat)
{
    // The deck refuses the pair by name (DeckJson); a caller that builds the spec in code and asks for both reaches this: an invariant.
    if (spec.cp2kCompat && spec.qeCompat)
        throw std::invalid_argument("RunPolicy: cp2kCompat and qeCompat together -- the two reference codes disagree (the XC quadrature, "
                                    "symmetry), so no run can match both");
    // THE QE COLUMN (doc/Records/QECompatInventory.md): beckeXC false -- pw.x integrates <i|V_xc|j> on its dense uniform FFT grid;
    // hubbardEigen true -- QE's simplified Dudarev U/2 Tr[n(1-n)] is rotationally invariant, the eigenvalue form; imposeSymmetry true
    // -- pw.x uses the crystal's symmetry by default, so the caller's choice stands.  std::nullopt: no pw.x setting (the CP2K-only
    // exact-math accelerations), so qeCompat keeps the qchem default.
    itsDMLowRank  = Resolve("policy.dmLowRank", "factored/low-rank rho route",
                            /*cp2k*/false, /*qe*/std::nullopt, /*qchem default*/true, spec.dmLowRank, /*movesState*/true);
    itsStreamFold = Resolve("policy.streamFold",  "orbit fold on the GPW collocation pair streams",
                            /*cp2k*/false, /*qe*/std::nullopt, /*qchem default*/true, spec.streamFold, /*movesState*/true);
    // N3 PROMOTED 2026-09-20 (OpenWork section 4): measured on MnO AFM-II with the deck's loop shape, (rho,m)
    // takes 18 / 21 iterations where (up,dn) takes 22 / 24 (U=0 / U=4 eV), energies identical to 1e-10 Ha --
    // Kerker's 4pi/G^2 has no business damping the magnetisation channel.  Still off under CP2K_COMPAT.
    itsMixRhoM    = Resolve("policy.mixRhoM",  "(rho,m) mixing channels instead of (up,dn)",
                            /*cp2k*/false, /*qe*/std::nullopt, /*qchem default*/true, spec.mixRhoM, /*movesState*/false);
    itsXCFromDM   = Resolve("policy.xcFromDM", "Vxc fed rho[D] wholesale instead of rho_mix",
                            /*cp2k*/false, /*qe*/std::nullopt, /*qchem default*/false, spec.xcFromDM, /*movesState*/true);
    // NB the qchem default here is TRUE meaning "obey the caller", not "impose": the option itself
    // defaults off in RunOptions.  What CP2K parity forbids is the CAPABILITY, so that is what is
    // tabled -- and the facade ANDs this with the caller's own flag.
    itsImpose     = Resolve("policy.imposeSymmetry", "space-group imposition available to the caller",
                            /*cp2k*/false, /*qe*/true, /*qchem default*/true, spec.imposeSymmetry, /*movesState*/false);
    itsBeckeXC    = Resolve("policy.beckeXC", "atom-centred (Becke) XC quadrature instead of the uniform grid",
                            /*cp2k*/false, /*qe*/false, /*qchem default*/true, spec.beckeXC, /*movesState*/true);
    // (It selects a screener OBJECT, not a branch.)  OPT-IN since 2026-12-18 (user: "1. yes, build A", lane A): the D-aware box makes
    // rho[D] non-linear in D (boxes resize and terms drop as |c_ij| crosses its threshold) while the gather keeps the floor boxes (pin 19),
    // so the fitted Hartree's H was not dE/dD: E_H jittered 1e-9..1e-8 Ha along a dD on LiCoO2 DZVP k222 (central - Tr(HX) 1.2e-6 at a
    // 1e-2 step, non-constant curvature); geometry-only gives an exact quadratic (2e-11).  Kept off after the measured cost (SCF wall +16% MnO,
// +12% LiCoO2), user 2026-12-18: "yes, keep the screen off by default.  The arguments against are compelling."  OpenWork_History5 "Vee_Fit kink".
    itsDAware     = Resolve("policy.dAwareScreen", "D-aware collocation box tolerance eps/|c_ij| instead of flat eps",
                            /*cp2k*/false, /*qe*/std::nullopt, /*qchem default*/false, spec.dAwareScreen, /*movesState*/true);
    itsUEigen     = Resolve("policy.hubbardEigen", "DFT+U on the Lowdin block's eigenvalues (Dudarev) instead of its diagonal populations",
                            /*cp2k*/false, /*qe*/true, /*qchem default*/true, spec.hubbardEigen, /*movesState*/true);
    itsPrefactorTL= Resolve("policy.prefactorTaskList", "collocation task list screened on the product prefactor (qchem) instead of CP2K's per-primitive radii",
                            /*cp2k*/false, /*qe*/std::nullopt, /*qchem default*/true, spec.prefactorTaskList, /*movesState*/true);
}

// EXPLICIT BEATS THE UMBRELLA (see the interface): if the knob was named at all, that is the answer,
// and `stated` records it so the banner can say the umbrella did not get its way.
Deviation RunPolicy::Resolve(const char* knob, const char* what, bool cp2kValue, std::optional<bool> qeValue, bool qchemDefault,
                             const std::optional<bool>& statedValue, bool movesState)
{
    const bool stated=statedValue.has_value();
    const bool value = stated                  ? *statedValue
                     : itsCP2KCompat           ? cp2kValue
                     : itsQECompat && qeValue  ? *qeValue
                     :                           qchemDefault;
    return Deviation{knob, what, cp2kValue, qeValue, value, stated, movesState};
}

bool RunPolicy::AtParity() const
{
    for (const Deviation& d : Deviations()) if (d.Deviates()) return false;
    return true;
}

std::string RunPolicy::Banner() const
{
    std::ostringstream os;
    os<<"policy.cp2kCompat="<<(itsCP2KCompat?"1":"0")<<" -> "<<(AtParity()?"AT PARITY":"DEVIATING")<<";";
    if (itsQECompat) os<<"  policy.qeCompat=1;";
    for (const Deviation& d : Deviations())
        os<<"  "<<d.knob<<"="<<(d.value?"on":"off")<<(d.Deviates()?"*":"")<<(d.stated?"(stated)":"");
    os<<"   [* = differs from CP2K]";
    return os.str();
}

} //namespace
