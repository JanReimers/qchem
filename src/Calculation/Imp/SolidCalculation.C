// File: Calculation/Imp/SolidCalculation.C  The periodic SCF front door.
//
// Imports ZERO .Internal. modules -- the same discipline Imp/Calculation.C and Imp/AtomCalculation.C
// already keep, and the reason Step 4 had to open two public doors before this file could exist.
module;
#include <cassert>
module qchem.SolidCalculation;
import qchem.GDMEnergyFloorPolicy;   // policy GDMEnergyFloor: the row a stage files when its line search reached E's floor
import qchem.ConditioningVerdictPolicy;   // policy ConditioningVerdict: the raster and ball against the near-null directions
import std.compat;

import qchem.BasisSet.Gaussian.Point.Factory;     // FactoryFromFile: the A1_exch set on the cell's sites (the periodic A1 Vxc fit)
import qchem.BasisSet.Gaussian.Lattice.GPW_IBS;   // tGPW_IBS<double>: the real Gamma block over it
import qchem.BasisSet.Fit_Types;                  // BasisSet::Forces: what the A1 family forces in the cell's frame
import qchem.BasisSet.AoLMultipletSource;           // FunctionName: the audit's largest element, by atom, LMultiplet and l
import qchem.BasisSet.Conditioning;            // ReportConditioning, MinOverlapEigenvalue
import qchem.BasisSet.G_FieldEvaluator;           // G_RasterTransform: the XC sampler audit evaluates rho[D] at L0's own voxels
import qchem.RasterPilotXC;                    // UniformXCDemand: the uniform XC term's two-arm demand (L0 / rho)
import qchem.RasterPilotBall;                  // BallClimb (the ball's calibrations) and BallClimbClient: the density ball's climb on qchem.Climb (B1 + B2)
import qchem.BasisSet.Orbital_1E_IBS;          // Real_OIBS / Complex_OIBS (the per-irrep bases to iterate)
import qchem.Pseudopotential.Set;             // PseudopotentialSet -- the run's chosen pseudopotential, resolved once by SolidSetup::Resolve
import qchem.Pseudopotential.GTH_Potentials;  // MakeMultiSpeciesLocal -- the local the ladder is sized for (the Hamiltonian's own builder)
import qchem.PeriodicTable;                    // thePeriodicTable().GetZ (element symbol -> Z)
import qchem.ElectronConfiguration.Crystal;    // Crystal_EC
import qchem.Symmetry.Irrep;                   // Irrep, Spin
import qchem.Symmetry.Lattice_3D.BlochQN;       // Getk: a band block's crystal momentum
import qchem.Symmetry.Lattice_3D.BandPathHPKOT; // MakeHPKOTPath: the standard band path (HPKOT), keyed on a CrystalIdentity
import qchem.Symmetry.Lattice_3D.CrystalIdentifier;   // the identify-and-standardize face: spglib's and ours
import qchem.Symmetry.Group;                   // TranslationGroup: what the periodic A1 set forces (Group face step 3a)
import qchem.Symmetry.Lattice_3D.Fold;         // MapsMeshOntoItself: a +U k-sum completion needs a fold that respects the mesh
import qchem.ChargeDensity.DensitySampler;     // LatticeSummedSet: the periodic A1 set + its translations
import qchem.Blaze;                            // blazem::conjs (the u_bands weights)
import qchem.PseudoAtomOrbital;                // the pseudo-atom l orbital: the +U projector (HubbardProjectorPlan D5)
import qchem.Orbitals;                         // TOrbitals/TOrbital -- the ACBN0 feed (EstimateHubbardU)
import qchem.Diagnostics;                      // u_bands: the per-band +U slot weights (QCHEM_DIAGNOSTICS=u_bands[=N])
import qchem.BasisSet.Orbital_DFT_IBS;         // the block an orbital set lives on (EstimateHubbardU)
import qchem.Environment;                   // WarnRetiredEnvironment (D-ENV step 6a)
import qchem.SetupDecisions;                 // ResolveSpinGroup: the banner states the spin group the setup resolved (R6)
import qchem.Mesh.XCPolicy;                     // BeckeXCParams / BeckeEntryRung and the rungs above (a geometry run's XC route and its nested ladder)
import qchem.XCRoutePolicy;                     // JudgeUniformXC: selector A's switch uniform -> Becke
import qchem.BeckeMeshClimb;                    // ClimbBeckeMesh: the pilot's one-round Becke climb at a fixed D (qchem.Climb's Becke client)
import qchem.PPBasisCorePolicy;                 // SteepestExponents: which species sets the raster floor (policy RunRastersAndTablesMemory)
import qchem.BasisSet.Gaussian.Lattice.RasterLadder;   // ExponentAtCutoff, kResolutionEps: alpha_max as the ladder reads it
import qchem.Policy;                            // policy::Report: a stated grid that misses eps reports itself (StatedDensityEcutMissesEps)
import qchem.PhiTablesPolicy;                    // MakeXCOrbitalTablesChooser: the δ fit's orbital tables (dense | images | auto)
import qchem.XCRhoPolicy;                        // RefuseGradientConsumers: the fitted-potential cell refuses GDM / the Ladder
import qchem.PartitionPolicy;                    // PartitionForcesRefusal: Laqua's kink refuses forces and stress
import qchem.Parallel;                         // WorkerThreads() -- half of the thread state a row must state
import qchem.LASolver.Blocked;                 // Blocked_LASolver, OrthoChoice: the run's frames on its basis, from one choice
import qchem.SCFCap;                           // SetupSCF / AuditSCF -- the seed's atomic solves and the pilot's re-convergence are not the run's iterations
import qchem.Reporting;                       // report::Timed -- the facade's own setup buckets (1.1, 2026-09-06)
import qchem.SCFRecipeReport;                        // ReportSCFRecipe: the `scf` header every facade files (V-FACADE-PARITY)
import qchem.SCFRecipe;                              // ReportRecipe: the recipe policy's row
import qchem.DegenerateFillReport;                   // the `choose` row for a kT = 0 fill that shared a degenerate level
import qchem.Hamiltonian.Factory;
import qchem.RunPolicy;
import qchem.Structure.MeshFactory;   // MakeMeshMaker (the GPW block demands its cell's mesh maker, V-MESH-FACTORY §4.4)
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem
{
// THE TRACE'S COLUMNS, from what a cell run IS (V1.27): every cell collocates its density on a raster (GPW and plane waves alike), so
// it shows the raster columns (ρ_lost/N, XC ρ, samp/τ); and it is periodic, so the frontier gap is a permanent column (near-gapless
// flapping is a periodic pathology).  Display only.
static qchem::SCFIterator::TraceColumns SolidTraceColumns() {return {.rasterColumns=true, .gapAlways=true};}

namespace {
// The dispersion term of ONE geometry point: the setup's model and parameters (policy Dispersion), at this point's own cell -- so a
// SolidSession point that moved the atoms or the cell sums D3 over the geometry it is at, not the reference's.
Hamiltonian::DispersionTerm PointDispersion(const SolidSetup& S, const Lattice_3D& lat)
{
    Hamiltonian::DispersionTerm t=S.dispersion;
    if (t.model!=Hamiltonian::Dispersion::None) t.lattice=lat.GetUnitCell().GetCellMatrix();
    return t;
}
//! The REAL-BLOCK face of a complex-run Hamiltonian, where the real-TRIM twins of MakeMatrix / MakeTermMatrices live: an UPCAST
//! (Ham_RealBlock is a base of tHamiltonian<dcmplx>), checked at compile time, never a cast across the hierarchy.
const Hamiltonian::Ham_RealBlock& RealBlockOf(const Hamiltonian::tHamiltonian<dcmplx>& h) {return h;}
//! THE SOLID RUN'S ORTHO CHOICE, stated once: the deck's ortho and its truncation.  Every frame on the run's basis reads it here, never
//! re-derived at the site: the run's solvers (\c CalculationImp::Frames, lent to every wave function), the bands at the converged D, the adopted and
//! audited saved blocks.  \a numBands is the SCF solve's partial eigensolve (QE's nbnd), the wave function's alone: a frame that needs
//! every eigenpair leaves it 0.
OrthoChoice RunOrtho(const RunOptions& opts, size_t numBands=0) {return {.ortho=*opts.ortho, .tol=opts.SolverTruncation(), .numBands=numBands};}
} //anon
namespace {
//! The occupation rule a stage's \a params state, as the iterator converts it: what the response's reference reads (lastOccupation).
qchem::OccupationConfig OccupationOf(const SCFParams& params)
{
    return {.useMOM=params.UseMOM, .momStartIter=(int)params.MOMStartIter, .smearing=params.SmearingFunction(), .momPenalty=params.MOMSmearPenalty,
            .degenerate=params.DegenerateLevels==SCFParams::DegenerateLevelFill::Shared
                        ? qchem::OccupationConfig::DegenerateLevels::Shared : qchem::OccupationConfig::DegenerateLevels::OrbitalByOrbital,
            .levelTol=params.MergeTol};
}

//! \brief One block's WEAKEST directions for the quotient range audit: S's lowest eigenpairs above \a floor, at least \c min(4, n), plus
//! every one below \f$10^{-4}\lambda_{\max}\f$, up to 8.  \a floor is the run's own eigenvalue drop floor (an Eigen / SVD ortho at
//! orthoTol), else 0: a PIVOTED Cholesky keeps directions far below its pivot tolerance (Li bcc q3, tol 1e-7: the defect sat at
//! \f$\lambda\sim10^{-9}\f$), so its floor is no eigenvalue floor.  Every \f$\lambda_j\f$ handed on is \f$v_j^\dagger Sv_j\f$ itself (the
//! quotient's own denominator), and a direction below \f$10^{-14}\lambda_{\max}\f$ is roundoff, not a direction.  It reads the block's
//! spectrum, the one diagonalisation the conditioning report and the LASolver frames share (user ruling Q6 2026-12-13, stage 3b).
template <class U> Hamiltonian::WeakDirections<dcmplx> WeakDirectionsOf(const OverlapSpectrum<U>& spectrum, double floor)
{
    Hamiltonian::WeakDirections<dcmplx> w;
    const hmat_t<U>& S=spectrum.S();
    const size_t n=S.rows();
    if (n==0) return w;
    const rvec_t& lam=spectrum.Eigenvalues();    // ascending
    const mat_t<U>& V=spectrum.Eigenvectors();   // the COLUMNS, unit norm
    const double lmax=lam[n-1];
    std::vector<size_t> keep;
    for (size_t j=0;j<n && keep.size()<8;j++)
    {
        if (!(lam[j]>floor) || !(lam[j]>1e-14*lmax)) continue;
        if (keep.size()<std::min<size_t>(4,n) || lam[j]<1e-4*lmax) keep.push_back(j);
        else break;
    }
    w.v.resize(n, keep.size()); w.lambda.resize(keep.size());
    for (size_t c=0;c<keep.size();c++)
    {
        for (size_t i=0;i<n;i++) w.v(i,c)=dcmplx(V(i,keep[c]));
        dcmplx vSv=0.0;   // the quotient's own denominator, not the solver's eigenvalue
        for (size_t i=0;i<n;i++) for (size_t k=0;k<n;k++) vSv+=std::conj(w.v(i,c))*dcmplx(S(i,k))*w.v(k,c);
        w.lambda[c]=std::real(vSv);
    }
    return w;
}

//! \brief THE QUOTIENT RANGE AUDIT, the POLICY half (user rulings 2026-11-25: the Hamiltonian answers it by asking each term; the
//! policy decides).  Every static term's Rayleigh quotient along each block's weakest directions against its operator's RIGOROUS range
//! (\c Hamiltonian::TermRangeAudit), with the allowance \f$\eta\cdot\|A\|_F/\lambda\f$ (\f$\eta\f$ = \a eta, the named calibration
//! \c kQuotientAllowance) combined HERE, in one place:
//! \f[ \text{refuse}\iff R<a_{\min}-\eta\,\frac{\|A\|_F}{\lambda}\ \text{ or }\ R>a_{\max}+\eta\,\frac{\|A\|_F}{\lambda}. \f]
//! A term outside its rigorous range is a DEFECT in its matrix (the Hermite3 overrun put V_short at R = -1105 Ha on Li bcc q3 k12, its range
//! [-14.0, 0.27] Ha), not a model choice.  The table (one row per term, pass or refuse) is ALWAYS reported: the health line.  The WORST
//! term outside is returned (empty: every term inside); the caller decides, \c BuildRun's setup ladder (v2, user ruling 2026-11-27 "Yes,
//! at setup"): a term on a raster the run chose is rebuilt finer, anything else is REFUSED before iteration 1 (\c RefuseOutOfRange).
std::optional<Hamiltonian::TermRangeAudit> AuditTermRanges(const BasisSet::Complex_BS& bs, const Hamiltonian::cHamiltonian& ham, double floor, double eta,
                                                           const char* section="quotientRange")
{
    namespace rpt = qchem::report;
    std::vector<Hamiltonian::WeakDirections<dcmplx>> weak;
    const SpatialBlockedSpectrum& sp=bs.GetOverlapSpectrum();   // the basis's ONE cached S and its spectrum (rulings Q1, Q6)
    bs.ForEachBlock([&]<class U>(size_t, const BasisSet::Orbital_1E_IBS<U>* b)
        {weak.push_back(WeakDirectionsOf<U>(sp.Of<U>(SpatialIrrep(b->GetSymt())), floor));});
    const std::vector<Hamiltonian::TermRangeAudit> audit=ham.MakeTermRangeAudit(&bs, weak);
    const Hamiltonian::TermRangeAudit* worst=nullptr;
    {
        rpt::Section sec(section);
        rpt::Set("allowanceFactor", eta);
        rpt::Set("floor", floor);
        report::FormatGuard keep(std::cout);
        for (const auto& a : audit)
        {
            rpt::Row row("terms");
            rpt::Set("label", a.label);
            rpt::Set("hasRange", a.hasRange);
            std::cout<<"[quotient range] "<<a.label<<": ";
            if (!a.hasRange) { rpt::Set("why", a.why); std::cout<<a.why<<std::endl; continue; }
            const double allowance=eta*a.scale, excess=a.Excess();
            const bool outside=excess>eta;
            rpt::Set("lower", a.lower); rpt::Set("upper", a.upper); rpt::Set("quotient", a.quotient); rpt::Set("lambda", a.lambda);
            rpt::Set("scale", a.scale); rpt::Set("allowance", allowance); rpt::Set("excess", excess); rpt::Set("block", a.blockLabel);
            rpt::Set("outside", outside);
            std::cout<<std::setprecision(4)<<"R "<<a.quotient<<" Ha in ["<<a.lower<<", "<<a.upper<<"] at lambda "<<a.lambda<<" ("
                     <<a.blockLabel<<"), allowance "<<allowance<<" Ha (eta "<<eta<<" x |A|_F/lambda "<<a.scale<<"), excess "<<excess
                     <<(outside ? "  ** OUTSIDE **" : "")<<std::endl;
            if (outside && (!worst || excess>worst->Excess())) worst=&a;
        }
    }
    if (!worst) return std::nullopt;
    return *worst;
}

//! \brief REFUSE a term outside its rigorous range, before iteration 1: the \c QuotientRange policy row and the throw, with \a fix the
//! "-- To fix this" the caller chose (a stated raster to raise, or the basis / the term).
[[noreturn]] void RefuseOutOfRange(const Hamiltonian::TermRangeAudit& w, double eta, const std::string& fix)
{
    const Hamiltonian::TermRangeAudit* worst=&w;
    {
        std::ostringstream os;
        os<<std::setprecision(6)<<worst->label<<": its matrix gives a Rayleigh quotient of "<<worst->quotient<<" Ha along the basis's "
          "weakest direction (lambda "<<worst->lambda<<", block "<<worst->blockLabel<<"), outside its operator's rigorous range ["
          <<worst->lower<<", "<<worst->upper<<"] Ha by more than the allowance "<<eta*worst->scale<<" Ha (eta "<<eta<<" x |A|_F/lambda): "
          "the matrix is WRONG along that direction, and the orthonormal frame carries the error into the SCF amplified by 1/lambda";
        qchem::report::json detail={{"term",worst->label},{"quotient",worst->quotient},{"lower",worst->lower},{"upper",worst->upper},
                                    {"lambda",worst->lambda},{"allowance",eta*worst->scale},{"block",worst->blockLabel}};
        policy::Report("QuotientRange", "refused before iteration 1", policy::Verdict::Refuse, os.str(), std::nullopt, detail);
        throw policy::Refused("QuotientRange", os.str()+" -- To fix this, please "+fix);
    }
}

//! \brief THE SETUP LADDER's step (v2, user ruling 2026-11-27): one RUNG = 2 in the raster exponent x (the alias e^{-x} drops by e^{-2}
//! = 0.14 per rebuild).  A POLICY step, not a calibration: it trades rebuilds against overshoot, and the ladder stops at the rigorous
//! x = ln(1/lambda_min) whatever the step.  (beta-MnO2 dense-d, 2026-11-27: x 4 aliased V_long, x 8 was already clean: two rungs.)
constexpr double kQuotientRasterRung=2.0;
//! \brief EMPIRICAL: the ladder's STALL test, a named calibration -- a rung must cut the excess by at least this factor to earn the next.
//! MEASUREMENT RECORD (lane H, 2026-11-27, beta-MnO2 dense-d at the default accuracy, stated vlocEps 1e-3): the first rung (x 4.0 -> 6.0)
//! cut V_long's excess 48x (2.9e-5 -> 6.1e-7), the next three 1.03x, 1.00x, 1.00x (5.9e-7: the routing tolerance's floor, not the
//! raster's).  So a rung that is still helping gains tens; one that has stopped gains ~1.  1/2 sits between with a wide margin either way.
constexpr double kQuotientLadderStall=0.5;

//! THE ROLE -> DECK KEY MAP (user ruling 2026-11-27 "Role enum": the library names a raster's role, only this policy layer names keys).
const char* RasterKeyOf(Hamiltonian::RasterRole r)
{
    switch (r)
    {
        case Hamiltonian::RasterRole::Density:  return "solid.tolerances.rasterX";
        case Hamiltonian::RasterRole::VlocLong: return "solid.tolerances.vlocRasterX";
        case Hamiltonian::RasterRole::XC:       return "solid.tolerances.xcRasterX";
        case Hamiltonian::RasterRole::None:     break;
    }
    throw std::logic_error("RasterKeyOf: a term on no raster has no key to raise");
}
//! ... and to the setup's demand for it, the field a rung raises.
double& RasterDemandOf(BasisSet::Gaussian::GPWTolerances& t, Hamiltonian::RasterRole r)
{
    switch (r)
    {
        case Hamiltonian::RasterRole::Density:  return t.rasterX;
        case Hamiltonian::RasterRole::VlocLong: return t.vlocRasterX;
        case Hamiltonian::RasterRole::XC:       return t.xcRasterX;
        case Hamiltonian::RasterRole::None:     break;
    }
    throw std::logic_error("RasterDemandOf: a term on no raster has no demand to raise");
}
//! ... and to what the ladder delivered for it.
double DeliveredXOf(const BasisSet::Gaussian::RasterExponents& e, Hamiltonian::RasterRole r)
{
    switch (r)
    {
        case Hamiltonian::RasterRole::Density:  return e.density;
        case Hamiltonian::RasterRole::VlocLong: return e.vlocLong;
        case Hamiltonian::RasterRole::XC:       return e.xcL0;
        case Hamiltonian::RasterRole::None:     break;
    }
    throw std::logic_error("DeliveredXOf: a term on no raster delivers no exponent");
}
} // namespace


//---------------------------------------------------------------------------------------------------
struct SolidCalculation::Imp
{
    //! THE RUN SETUP (doc/CalcNetworkReview.md §2, step 6): the options and every decision resolved from them ONCE -- the
    //! pseudopotential set, the imposition, the decoration, the XC quadrature, the spin counts.  Shared and immutable: everything
    //! below it is this GEOMETRY POINT (structure, Bloch basis, EC, Hamiltonian) or its SCF STATE.
    std::shared_ptr<const SolidSetup>           setup;
    //! The accelerator options a STAGE starts from: \c setup->accParams, except where a caller's stage overrides the Ladder's starting
    //! rung for its own duration (the FD chi's restart-like stages).  Per-run state, not a decision of the setup.
    SCFAccelerators::AcceleratorParams    accOpts;
    std::shared_ptr<const Structure>            st;
    //! The run's ONE Coulomb fit on \c bs (doc/IntegralCacheOwnershipPlan.md S2b, the molecular facade's twin): the Hartree term of the
    //! first Hamiltonian on this basis fills it, any later BuildRun on the same basis reads it (today a schedule keeps ONE Hamiltonian,
    //! so that is rare).  Reset with the basis (BuildPoint).
    qchem::Hamiltonian::CoulombFitSlot<dcmplx>  coulombFit;
    std::unique_ptr<Crystal_EC>                 ec;
    // THE HAMILTONIAN is the base's (tCalculation::Ham / AdoptHamiltonian, V-CALC-IMP step C).  ONE serves the whole schedule (R2.22): it
    // is a pure function of (structure, basis, species, functional, quadratureMesh, vxcFit), and a stage changes none of those.
    //! The handle on \c ham's +U term, returned BESIDE it by the factory (user ruling 2026-12-12); empty with no +U.  It co-owns the term,
    //! so it is set and reset WITH \c ham, never apart: a rebuild must leave no handle onto the old term.
    std::optional<qchem::Hamiltonian::HubbardHandle>      hubbardHandle;
    //! The +U faces this run reads, or null when it has no +U term.
    const qchem::Hamiltonian::HubbardChannels* HubbardChannelsOrNull() const {return hubbardHandle ? hubbardHandle->channels.get() : nullptr;}
    qchem::Hamiltonian::HubbardUTarget*        HubbardTargetOrNull()   const {return hubbardHandle ? hubbardHandle->target.get()   : nullptr;}
    //! POLICY ACBN0Occupancy: the renormalisation the caller stated, else the facade's default; the row says which and why.
    std::unique_ptr<qchem::Hamiltonian::ACBN0Estimator> MakeACBN0OrNull(std::optional<qchem::Hamiltonian::ACBN0Occupancy> stated) const
    {
        if (!hubbardHandle) return nullptr;
        using O=qchem::Hamiltonian::ACBN0Occupancy;
        const O occ=stated.value_or(SolidCalculation::kACBN0Occupancy);
        const char* name = occ==O::Matrix ? "Matrix" : "PerOrbital";
        qchem::policy::Report("ACBN0Occupancy", std::string("ACBN0 renormalises with ")+name+(stated ? " (stated)" : " (the default)"),
                              qchem::policy::Verdict::Choose,
                              occ==O::Matrix ? "N_ij in full, weighted (f_i+f_j)/2: a function of the density (user ruling 2026-12-17, OpenWork 3E)"
                                             : "the published eq 10a (Agapito 2015): each orbital by its own N-bar_i, which depends on the eigenvector pick");
        return hubbardHandle->makeACBN0(occ);
    }
    //! The GPW recipe \c bs was built from, RESOLVED (\c ResolveGpwPoint: imposition, ladder, screener, rung feed); empty on the plane-wave
    //! route.  \c MakeBands builds its path basis from it with only the k-list changed, so the path's blocks are the run's at other k.
    std::optional<BasisSet::Lattice::GPWParams> gpwParams;
    //! The XC mesh recipe \c ham was built on (BuildRun's, its sampling settings included): \c MakeBands builds its Hamiltonian on it.
    qcMesh::MeshParams                          xcMesh;
    //! The XC quadrature \c ham was built on (null on a route that builds none): built ONCE with it, and HANDED IN to every fixed-D reference
    //! at the run's geometry and XC mesh (\c CompareAtFixedD), which would otherwise rebuild the Becke mesh, its partition and its fold
    //! (hub option B stage 1).  KEPT across a pilot round's rebuild when the factory's rule says it is the one the round would build
    //! (stage 3 (1): \c BuildRun asks \c XCQuadratureDiffers); replaced otherwise.
    std::shared_ptr<const qchem::Hamiltonian::XCQuadrature> xcQuadrature;
    //! THE BUILT Φ / ∇Φ / image tables on \c xcQuadrature's points, shared by every δ fit the run builds on it -- its own across pilot rounds
    //! and the fixed-D references on the same quadrature and molecular basis (hub option B stage 3 (2); user ruling 2026-12-01 (C)).  Its
    //! lifetime IS the quadrature's: replaced exactly when \c xcQuadrature is, so a climbed mesh's tables are FREED.
    std::shared_ptr<qchem::BasisSet::PhiTableStore> phiStore;
    //! \brief THE XC POINT SETS THIS RUN HAS BUILT AT ITS GEOMETRY, each with its table store (stage 3 (2), refined 2026-12-01): the run's
    //! own mesh AND the Becke rung-up meshes its pilot references audit on (x + 8 on the angular rung, the ball on the radial one), which
    //! are the SAME recipes every round while the mesh holds -- LiCoO₂ PBE+U k222 built them 3 x (run + 2 rungs).  Matched by the factory's
    //! own rule (\c XCQuadratureDiffers: a VALUE comparison of geometry, recipe, ops and averaging -- no key, no pointer), built on a miss.
    //! RAM: an entry no build used in a round is RETIRED at the round's rebuild, and every entry but the run's when the pilot ends.
    struct XCPoints
    {
        std::shared_ptr<const qchem::Hamiltonian::XCQuadrature> quadrature;
        std::shared_ptr<qchem::BasisSet::PhiTableStore>         store;
        bool                                                    used=true;
    };
    std::vector<XCPoints> xcPoints;
    //! The entry for (\a xc, \a route) over (\a maker, \a symmetry), built (and registered) on a miss by \a builtBy; null quadrature when the route
    //! builds none.  Marks it used this round.
    XCPoints XCPointsFor(const qcMesh::MeshParams& xc, const qchem::Hamiltonian::XCRoute& route, const qchem::Hamiltonian::XCFunctional& xcKind,
                         const qcMesh::MeshMaker& maker, const qcMesh::SymmetrySource& symmetry, const std::string& builtBy, bool* built=nullptr);
    //! Retire every entry not used since the last call (all but \a keep when given), then mark the survivors unused for the next round.
    void RetireXCPoints(const qchem::Hamiltonian::XCQuadrature* keep=nullptr);
    //! A REFERENCE is done with \a q: keep its entry across rounds or free it NOW, as the policy says (\c policy::XCPointsRetentionPolicy,
    //! on the bytes held and the run's memory budget; a stated \a stated wins).  The run's own entry is never asked (always kept).
    void DecideReferenceRetention(const qchem::Hamiltonian::XCQuadrature* q, const std::string& name, qchem::policy::XCPointsRetention stated);
    void Retire(XCPoints& e);   //!< count \a e's builds into the run's totals and remember it (weakly) as retired
    //! Retire every point set the registry holds but the run's own (the retained references): their bytes, freed once nothing else holds them.
    double ReleaseRetainedXCPoints();
    double RetainedXCPointsBytes() const;
    //! \brief THE RASTERS A BALL'S OWN LADDER DELIVERS (lane B 2026-12-11, item 2): the run's ladder rebuilt at \a ballScale x its density
    //! ball on the run's own resolved tolerances (the ladder alone: no basis block, no Hamiltonian), and the alias exponents it delivers.
    //! What a ball comparison's ONE raster must reach (\c BallPairRasters).
    BasisSet::Gaussian::RasterExponents DeliveredAtBall(double ballScale) const;
    //! The stores this run RETIRED (weak: they must die).  \c PilotCost counts the ones still alive -- a pile-up of dead meshes' tables.
    std::vector<std::weak_ptr<const qchem::BasisSet::PhiTableStore>> retiredPhiStores;
    size_t retiredPhiBuilds=0, retiredGradBuilds=0, retiredImageBuilds=0;   //!< the retired stores' builds, for the run's totals
    // THE ACCELERATOR and THE ITERATOR are the base's (tCalculation::AdoptIterator, V-CALC-IMP step C), both deliberately REPLACED per
    // stage: a stage invalidates the Pulay/DIIS history and may change the accelerator TYPE outright (anneal on Ladder, finish on GDM).
    // Cheap to build, so that is correct -- unlike the Hamiltonian, which was only ever rebuilt because of the old `delete`.
    // rho(r) and m(r) of the stage are the base's (tCalculation::KeepStageDensity in IterateStage; StageDensity, ReleaseStageDensity).
    SCFAccelerators::Type                       stageAccel = SCFAccelerators::Type::DIIS;  //!< the CURRENT stage's, RESOLVED (banner, [F,D]); as ASKED: the base's AskedAccelerator
    //! The D \c PrepareRestart restored (after the judge's carry), kept for a fixed-D audit BEFORE the first iteration (\c ToleranceAudit):
    //! no wave function exists yet to snapshot.  Read by \c FixedD, and by \c EnterStage's rebuild of a restored stage 0 (\c graphStartRestore);
    //! empty for a fresh run.
    std::optional<SavedState>                   restoredD;
    //! THE STANDING GRAPH'S START (\c RebuildFromGraphStart returns to it while nothing has iterated): the SEED; the RESTORED state
    //! \c restoredD (\c PrepareRestart, or a stage 0 rebuilt from it), exact or warm (\c graphStartExact); or a CARRIED density, consumed
    //! by its iterator, so there is no start to return to.  (A restored stage 0 used to re-seed: OpenWork §3H, closed by this.)
    enum class GraphStart { Seed, Restored, Carried };
    GraphStart                                  graphStart = GraphStart::Seed;
    bool                                        graphStartExact = false;
    SCFRecipe                                   stageRecipe = SCFRecipe::Auto;  //!< the CURRENT stage's recipe, as asked (qchem.SCFRecipe)
    SCFStageKind                                stageKind = SCFStageKind::Cold; //!< what the CURRENT stage starts from
    std::string                                 stageAskedBy;                   //!< who stated a non-Auto accelerator when it was not the caller ("" = the caller)
    //! POLICY RestoredOffDirectMinManifold's boundary stop: the iteration at whose end a restored kT = 0 Ladder stage was ended because its
    //! Ladder retreated off GDM (set by the stage's boundary hook, consumed by RunStage), and the iterations such stopped stages ran in this
    //! RunStage (the run's cost counts them: the pilot's re-convergence total; the panel budgets count every Iterate already).
    std::optional<size_t>                       retreatStopAt;
    size_t                                      stoppedStageIterations=0;
    std::vector<std::string>                    stageDeviations;                //!< the stated knobs beside a named recipe (its report)
    bool                                        stageRestored = false;  //!< the CURRENT stage starts from a RESTORED state (Restart: same Hamiltonian)
    //! An EXACT RESUME's saved energy, until the first Converge reports the resumed one beside it (then cleared): the line
    //! belongs to the restored stage's convergence, whoever runs it (\c Restart, or a \c PrepareRestart caller).
    std::optional<double>                       resumedFrom;
    bool   converged = false;
    //! What the LAST converge stage filled with and how well it converged its eigenvalues -- the linear
    //! response's reference is built over the SAME occupancy rule, gated against the SAME measured noise
    //! (doc/LinearResponsePlan.md E1).  The commutator is the final iteration's [F,D].
    qchem::OccupationConfig lastOccupation;
    double lastCommutator = std::numeric_limits<double>::quiet_NaN();
    //! The eigenpair residual \c Adopt measured on the orbitals it installed (Hartree): the response's reference gate, already met, so
    //! a response on those orbitals (the iterator has run no iteration since) does not build the same Fock again.  Empty otherwise.
    std::optional<double> adoptedResidual;
    double lastDensityChange = std::numeric_limits<double>::quiet_NaN();   //!< the last iteration's Δρ (the saved state's residual)
    double charge    = 0.0;
    //! The OUTCOME DETECTORS' record (N1/T3-T4).  Accumulates across every attempt this object makes --
    //! an annealed schedule and a re-Converge are CONTINUATIONS of one SCF, and an order that died in
    //! stage 1 must not become invisible because stage 2 started from the corpse.
    RunDiagnostics diag;
    //! The +U manifolds AS THE HAMILTONIAN CARRIES THEM: resolved by BuildRun, and kept in step with every
    //! ACBN0 outer step's Apply -- so a saved state records the U its density was converged at, not the
    //! options' starting U.
    std::vector<qchem::Hamiltonian::HubbardManifold> hubbard;
    //! The last Converge's recipe (the banner facts, for the saved state's summary; its kT is the base's StateSmearing).
    std::string lastRecipe;
    //! THE LATTICE, HELD (2026-10-27, user: "SolidCalculation lacks the lattice -- this seems very strange").  It used to be
    //! taken by const& at construction and kept only in FRAGMENTS (the cell matrix for the fingerprint, then a group op list
    //! and site positions for the q-star fold), each later need re-deriving a piece of what the lattice answers.  A copy:
    //! Lattice_3D is an immutable value (copies share its space-group cache).  optional only because the Imp is built first.
    std::optional<Lattice_3D> lat;
    //! The MOLECULAR orbital basis the Bloch basis was built over: held for the grid audit, which rebuilds the Bloch basis on another raster.
    std::shared_ptr<const BasisSet::Real_BS> mol;
    //! THIS GEOMETRY POINT's imposition and raster ladder (V-BS-RASTER), resolved here and handed to the GPW factory: the facade holds
    //! them, so the grid report and the raster pilot ASK them (never a basis block).  Null on a plane-wave run.
    std::shared_ptr<const CrystalImposition>                  imposition;
    std::shared_ptr<const BasisSet::Gaussian::GpwRasterLadder> ladder;
    //! THIS point's mesh maker, over the point's own cell (strained or not: built per point, so a mesh can never be built over another
    //! cell), and the symmetry source its XC quadrature respects (V-MESH-FACTORY §4.1 as built): the GPW point's \c imposition, the one the
    //! basis was built under; on a plane-wave run none (the plane-wave family folds no quadrature, \c PW_BasisSet).
    std::shared_ptr<const qcMesh::MeshMaker>                  meshMaker;
    std::shared_ptr<const qcMesh::SymmetrySource>             symmetry;
    //! What the run's client consumes (\c SolidCalculation::Consumes): an energy, unless a SolidSession built this point.
    BasisSet::Gaussian::ClientConsumes consumes = BasisSet::Gaussian::ClientConsumes::Energy;
    //! Built by a RESTART or VIEW door from a saved state: a RunRastersAndTablesMemory refusal then names restoring on a larger machine first
    //! (the state was saved where it fit; controller 2026-12-11, the RunRefused follow-up).  Set before BuildPoint, read by AdmitRunRasters.
    bool restoringASavedState = false;
    //! The pilot audit has SETTLED this run's rasters (\c CalibrateRasters): \c setup->opts.solid.tolerances are the final demands.
    bool rastersSettled = false;
    SolidCalculation::RasterPilotCost pilotCost;   //!< what the pilot cost (\c PilotCost)
    //! \brief The D's GENERATION: bumped by every SCF stage and every restored density, so an audit result can say which D it measured.
    size_t dGeneration = 0;
    //! \brief The pilot's last round's raster audit (x + kReferenceMargin, no XC rung) and the D generation it measured: a postSCF
    //! \c GridAudit at the same margin on the same D is that audit, so it is REUSED, not re-measured (lane H beta (d): 2,460 s on Li q3).
    std::optional<SolidCalculation::GridAuditResult> pilotLastAudit;
    size_t pilotLastAuditGeneration = 0;
    //! The pilot's start rasters were already raised once for the overlap's conditioning (\c Converge): never a second time.
    bool startRaisedForConditioning = false;
    //! A STATED raster's refused first iterate, judged by policy ConditioningVerdict ("(A) on failure"): the failure's sentence (the stage's
    //! UnphysicalEnergy failure carries it instead of the bare first-energy refusal).  Empty = not judged.
    std::string statedConditioningFailure;
    //! The setup ladder's last excess (v2 quotient range audit, BuildRun): a rung that does not at least HALVE it has stopped helping --
    //! the term's error is no longer the raster's (beta-MnO2 at vlocEps 1e-3: 2.9e-5 -> 6.1e-7 -> 5.9e-7, the routing floor) -- so the
    //! ladder stops and refuses with the routing tolerance named.  Empty outside a ladder.
    std::optional<double> quotientLadderExcess;
    //! \brief THE AUDIT RSS POLICY's refusal (\c AdmitReference), once one fired: before the first SCF (nothing ran) or mid-pilot (the
    //! converged run and the pilot's record are kept).  \c MakeFailure then answers it, whatever the SCF did.
    std::optional<ResourceRefusal> resourceRefusal;
    bool degenerateRuleReported = false;   //!< the facade's degenerate-level `choose` row is filed (once per calculation)
    bool pilotPreflightDone = false;   //!< \c PilotPreflight ran (once per calculation, before its first SCF)
    //! The (reference, sizes, verdict) rows already filed: a reference judged the same twice (the preflight, then round 0) files once.
    mutable std::set<std::string> footprintRowsFiled;
    //! \brief THE rho-tilde SAMPLER'S ONE TIGHTENING (step 2, user rulings 2026-11-04).  The sampler's tau is fixed from the seed and never
    //! changes inside an SCF; what it delivers is the samp/τ column.  When an SCF of this run ends with a row over target (> 1), the NEXT
    //! SCF BOUNDARY that rebuilds the Hamiltonian (\c BuildRun: the pilot's next round, a re-seat) scales tau by 1/(1.5 x worst) --
    //! ONCE PER RUN and TIGHTEN-ONLY (the scale never rises back), so it can neither oscillate nor creep.  An annealed stage that keeps
    //! its Hamiltonian, or the last SCF of the run, cannot be re-sized: its over-target is REPORTED (console + run report
    //! `xcSamplingOverTarget`: the SCF's first over iteration, the worst delivered/tau, tau), never silent.
    double samplingTauScale   = 1.0;    //!< applied to tau at every Hamiltonian build (the recipe's \c SamplingAccuracy::tauScale)
    bool   samplingTightened  = false;  //!< the one tightening has happened
    double samplingScfWorst   = 0.0;    //!< this SCF's worst samp/τ
    size_t samplingScfFirstOver = 0;    //!< this SCF's first iteration over target (0 = none)
    double samplingPending    = 0.0;    //!< a finished SCF's over-target worst awaiting the next boundary (0 = none)
};

SolidCalculation::Imp::XCPoints SolidCalculation::Imp::XCPointsFor(const qcMesh::MeshParams& xc, const qchem::Hamiltonian::XCRoute& route,
                                                                   const qchem::Hamiltonian::XCFunctional& xcKind, const qcMesh::MeshMaker& maker,
                                                                   const qcMesh::SymmetrySource& symmetry, const std::string& builtBy, bool* built)
{
    if (built) *built=false;
    for (auto& e : xcPoints)
        if (qchem::Hamiltonian::XCQuadratureDiffers(*e.quadrature, xc, route, xcKind, maker, symmetry).empty()) { e.used=true; return e; }
    XCPoints e;
    e.quadrature=qchem::Hamiltonian::MakeXCQuadrature(xc, route, xcKind, maker, symmetry, builtBy);
    if (!e.quadrature) return e;   // a route with no XC quadrature (the plane-wave fit on its raster): nothing to share
    e.store=std::make_shared<qchem::BasisSet::PhiTableStore>(e.quadrature->quadrature.GetMesh());
    xcPoints.push_back(e);
    if (built) *built=true;
    return e;
}

void SolidCalculation::Imp::Retire(XCPoints& e)
{
    retiredPhiBuilds  +=e.store->PhiBuilds();
    retiredGradBuilds +=e.store->GradBuilds();
    retiredImageBuilds+=e.store->ImageBuilds();
    retiredPhiStores.push_back(e.store);
}

double SolidCalculation::Imp::RetainedXCPointsBytes() const
{
    double b=0.0;
    for (const auto& e : xcPoints) if (e.quadrature!=xcQuadrature) b+=e.store->HeldBytes();
    return b;
}

double SolidCalculation::Imp::ReleaseRetainedXCPoints()
{
    double freed=0.0;
    std::vector<XCPoints> kept;
    for (auto& e : xcPoints)
    {
        if (e.quadrature==xcQuadrature) { kept.push_back(std::move(e)); continue; }   // the run's own: never released
        freed+=e.store->HeldBytes();
        Retire(e);
    }
    xcPoints=std::move(kept);
    return freed;
}

void SolidCalculation::Imp::RetireXCPoints(const qchem::Hamiltonian::XCQuadrature* keep)
{
    std::vector<XCPoints> kept;
    for (auto& e : xcPoints)
    {
        const bool stays = keep ? e.quadrature.get()==keep : e.used;   // identity of a held object, not a map key
        if (stays) { e.used=false; kept.push_back(std::move(e)); continue; }
        Retire(e);
    }
    xcPoints=std::move(kept);
}

void SolidCalculation::Imp::DecideReferenceRetention(const qchem::Hamiltonian::XCQuadrature* q, const std::string& name,
                                                     qchem::policy::XCPointsRetention stated)
{
    if (!q || q==xcQuadrature.get()) return;   // no points, or the run's own: always kept
    auto it=std::find_if(xcPoints.begin(), xcPoints.end(), [q](const XCPoints& e){return e.quadrature.get()==q;});
    if (it==xcPoints.end()) return;            // already retired
    double held=0.0;
    for (const auto& e : xcPoints) if (e.quadrature.get()!=q) held+=e.store->HeldBytes();
    if (qchem::policy::XCPointsRetentionPolicy(stated, name+" on "+std::to_string(q->quadrature.size())+" points", held, it->store->HeldBytes(),
                                               QueryResourceRoom(setup->opts.solid.memorySources)))   // the one ledger AdmitReference reads
        return;
    Retire(*it);              // freed as soon as the reference's Hamiltonian lets go of it (as before the registry)
    xcPoints.erase(it);
}

//---------------------------------------------------------------------------------------------------
//  The INTEGRATED order parameter: max_A |mu_A| over the XC quadrature's atom-centred partition.  Empty
//  basins (a uniform XC mesh, or an unpolarized run) give an empty vector, which the caller reads as "not
//  measurable" -- never as "zero", because those are different facts and only one of them is a failure.
//  Every SCF iterate's moments arrive on the EnergyBreakdown the observer already receives
//  (ChargeBreakdown::siteMoments, R1.0h); only the RAW SEED -- which has no energy pass -- is ASKED for
//  through the Hamiltonian's face, once, before Init consumes it.
static double MaxSiteMoment(const rvec_t& m, bool& hasBasins)
{
    hasBasins = hasBasins || m.size()>0;
    double mx=0.0;
    for (size_t a=0;a<m.size();a++) mx=std::max(mx, std::fabs(m[a]));
    return mx;
}

//====================================================================================================
//  THE SELF-DESCRIBING RUN BANNER (doc/OpenWork.md N5/T5, and index item 2's "benchmark protocol").
//
//  WHY IT IS UNCONDITIONAL, and why it is HERE.  doc/Benchmark.md's rows are only comparable if each one
//  declares its thread state and its qchem-only accelerations -- and until now "declare them" was a
//  matter of DISCIPLINE, which is why the low-rank rho route has been ON BY DEFAULT since 07d13bf6 with
//  no row since saying so.  A row that describes itself needs no discipline.  Two measured defects this
//  closes directly: nothing stated the thread counts, and with KerkerG0=0 the fall back to linear
//  D-mixing was ENTIRELY SILENT (the mixer identity appeared only in the Verbose per-iteration column).
//
//  It is printed by the FACADE because the facade is what RESOLVES these choices -- the Auto XC mesh, the
//  accelerator, the spin bookkeeping.  A banner assembled anywhere else would be re-deriving them and
//  hoping the two agree, which is the failure mode it exists to remove.
//====================================================================================================
static const char* MeshName(qcMesh::UnitCellKind k)
{
    switch (k)
    {
        case qcMesh::UnitCellKind::Becke:   return "Becke";
        case qcMesh::UnitCellKind::Uniform: return "Uniform";
        default:                            return "Auto(unresolved)";
    }
}
static const char* SeedName(qchem::ChargeDensity::SeedStrategy s)
{
    using S=qchem::ChargeDensity::SeedStrategy;
    switch (s)
    {
        case S::CoreGuess: return "CoreGuess";
        case S::Uniform:   return "Uniform";
        case S::SAD:       return "SAD";
        case S::IonicSAD:  return "IonicSAD";
        default:           return "Default";
    }
}

static const char* AccelName(SCFAccelerators::Type t) {return qchem::NameOf(t);}   // qchem.SCFRecipe
// WHAT THE RUN IS MADE OF: system, grids, symmetry, threads, deviations.  Emitted once, from the ctor.
static void EmitRunBanner(const RunOptions& o, int Ne, const RunPolicy& policy, const qcMesh::MeshParams& xc, bool xcMeshBuilt, size_t nAtoms,
                          bool imposed, const std::vector<qchem::Hamiltonian::HubbardManifold>& hubbard)
{
    const char* omp=std::getenv("OMP_NUM_THREADS");
    std::cout<<"["<<o.label<<" run] system: "<<nAtoms<<" atoms, "<<Ne<<" valence e, multiplicity "
             <<o.multiplicity<<(ResolveSpinGroup(o.spin, o.multiplicity)==SpinGroup::Polarized ? " (POLARIZED)" : " (unpolarized)")
             <<", seed="<<SeedName(o.seed)<<std::endl;
    std::cout<<"["<<o.label<<" run] grids: densityEcut="
             <<(o.solid.densityEcut<0 ? std::string("auto") : std::to_string(o.solid.densityEcut))
             <<" C="<<o.solid.cutoffFactor.value()<<" raster x(density, V_long, XC L0)=("<<o.solid.tolerances.rasterX<<", "<<o.solid.tolerances.vlocRasterX
             <<", "<<o.solid.tolerances.xcRasterX<<")"
             <<" mesh="<<MeshName(xc.cellKind);
    // The radial/angular pair describes an ATOM-CENTRED mesh; printing it beside "Uniform" would be
    // stating a number that had no effect on the run, which is the opposite of self-description.
    if (xc.cellKind==qcMesh::UnitCellKind::Becke) std::cout<<" (nR="<<xc.nRadial<<" L="<<xc.angularDegree<<")";
    else if (!xcMeshBuilt)                        std::cout<<" (on the density's L0 raster: no XC mesh built)";   // the sized eCut names nothing built
    else                                          std::cout<<" (eCut="<<xc.eCut<<" Ha)";
    std::cout<<std::endl;
    // The ONE accuracy target and what it implies (doc/GridEpsilonPlan.md §1): the rigorous demand beside the knobs the sizing uses.
    if (o.solid.planeWaveEcut<=0.0) std::cout<<"["<<o.label<<" run] accuracy: "<<o.solid.grid.Describe(o.solid.tolerances)<<std::endl;
    std::cout<<"["<<o.label<<" run] symmetry: "
             <<(imposed ? (o.solid.greyImposition ? "IMPOSED (grey -- the erasure control)"
                                            : "IMPOSED (Shubnikov from the decoration)")
                        : "FREE")
             // A VETOED imposition must never be silent -- a caller who asked for one and did not get it
             // would otherwise read the row as though it had, which is the mirror of the hazard that made
             // imposeSymmetry opt-in in the first place.
             <<(o.imposeSymmetry && !imposed ? "  [asked for, VETOED by policy (cp2kCompat / imposeSymmetry=false)]" : "")
             <<";  threads: OMP_NUM_THREADS="<<(omp?omp:"unset")
             <<" ["<<qchem::ThreadSummary()<<"]"
             // THE WAIT POLICY BELONGS ON THIS LINE, not in a footnote: with libomp's 200 ms default
             // spin, 65% of a 12-thread run's billed CPU was the barrier, so a threaded row is
             // uninterpretable unless it says which policy produced it (see StopOmpThreadsBusyWaiting).
             <<";  OMP wait="<<[]{const char* b=std::getenv("KMP_BLOCKTIME"); return b?b:"?";}()
             <<" ms spin"<<std::endl;
    std::cout<<"["<<o.label<<" run] "<<policy.Banner()<<std::endl;
    // +U's manifolds are a RUN OPTION, so they are stated here beside the knob banner (the FORM --
    // eigenvalues vs CP2K's diagonal populations -- is the knob QCHEM_U_EIGEN on that banner).  What is
    // declared here beyond the manifolds is the one deviation that is neither: occupations from D_out, the
    // DM-backed source of the mixed density, where CP2K mixes P (same fixed point, different trajectory).
    if (!o.solid.hubbard.empty())
    {
        // ORBITAL RESOLUTION (increment 2): a manifold with Uirrep carries one U per (site irrep, grey
        // parent) slot; the slot table itself -- which irrep is which, its dimension -- is the TERM's to say
        // (it prints the "[+U] site s l=..: U slots" line when it builds the table, pin 17), so the banner
        // states what the RUN asked for: the U vector and the two groups it is resolved under.
        bool resolved=false; for (const auto& M : hubbard) resolved|=!M.Uirrep.empty();
        std::cout<<"["<<o.label<<" run] +U: LOWDIN (CP2K's every-l-LMultiplet manifold), "
                 <<(resolved ? "ORBITAL-RESOLVED* (one U per site-irrep slot, see the [+U] slot table)" : "manifold-averaged")<<", "
                 <<(policy.HubbardEigen() ? "eigenvalue form (Dudarev)" : "DIAGONAL populations (CP2K's form)")
                 <<", occupations from D_out*;  manifolds:";
        for (const auto& M : hubbard)             // the list AS HANDED to the Hamiltonian (site groups filled)
        {
            std::cout<<" (site "<<M.site<<", l="<<M.l;
            if (M.Uirrep.empty()) std::cout<<", U="<<M.U*27.211386245988<<" eV";
            else { std::cout<<", Uirrep="; for (size_t k=0;k<M.Uirrep.size();k++) std::cout<<(k?",":"")<<M.Uirrep[k]*27.211386245988; std::cout<<" eV"; }
            if (M.alpha!=0.0 || M.alphaUp!=0.0 || M.alphaDown!=0.0)   // the static alpha*P perturbation: say it, per spin
                std::cout<<", alpha*P="<<M.alpha*27.211386245988<<" eV (up +"<<M.alphaUp*27.211386245988<<", down +"<<M.alphaDown*27.211386245988<<")";
            if (!M.alphaSlot.empty())   // the slot-resolved part, in the [+U] slot-table order
            { std::cout<<", alphaSlot=+"; for (size_t k=0;k<M.alphaSlot.size();k++) std::cout<<(k?",":"")<<M.alphaSlot[k]*27.211386245988; std::cout<<" eV"; }
            if (M.projector==qchem::Hamiltonian::HubbardProjectorKind::PseudoAtomic)
                std::cout<<", projector: PSEUDO-ATOMIC* ("<<(M.orthoAtomic ? "ORTHO-atomic" : "atomic")<<", independent of the orbital basis)";
            else
                std::cout<<", projector: site LMultiplets (CP2K's LOWDIN, every LMultiplet)";
            std::cout
                     <<", site group "<<(M.siteOps.empty() ? 1 : M.siteOps.size())<<" ops / grey "
                     <<(M.greyOps.empty() ? (M.siteOps.empty() ? 1 : M.siteOps.size()) : M.greyOps.size())<<")";
        }
        std::cout<<"   [* = differs from CP2K]"<<std::endl;
    }
}
// WHAT THE SCF IS DOING: the mixer, the accelerator, the occupation machinery.  Emitted per Converge,
// because that is where these take effect -- and an anneal changes them stage by stage.
//! \a p is RESOLVED (\c SolidStageMixer); \a autoMixer = the caller left \c Mixer at \c Auto.
static void EmitSCFBanner(const std::string& label, const SCFParams& p, bool xcFromDM, SCFAccelerators::Type acc, bool autoMixer, bool autoAccel)
{
    using M = SCFParams::Mixing;
    // ⚠ THE PRECONDITIONER AND THE HISTORY ARE INDEPENDENT, AND THE BANNER USED TO HIDE IT (2026-08-28).
    // It printed "Pulay(depth 8, start 5)" whenever PulayDepth>0 and never mentioned Kerker, so a reader
    // of a benchmark row would conclude the G-space preconditioner had been swapped OUT.  It has not:
    // PulayParams carries G0 into the Pulay mixer's filters, so the two COMPOSE -- which matters
    // because that composition is exactly CP2K's own recipe (its &MIXING BETA is the Kerker damping
    // denominator, applied alongside BROYDEN_MIXING).  This line is the one doc/Benchmark.md tells people
    // to copy beside a row, so it has to say both.
    // A D-MIXER (linear, or Pulay at KerkerG0 = 0 -- PulayDMixer) hands the Fock the mixed density MATRIX: XC sees rho[D].
    const bool dMixer = p.Mixer==M::Linear || (p.Mixer==M::Pulay && p.KerkerG0<=0.0);
    // Precision STATED, not inherited from whatever an earlier print left on cout: a leaked setprecision(1) printed the Auto
    // Pulay-D step 0.45 as "alpha=0.5" (lane A, 2026-11-09, the MnO dimer and Si triplet box banners).
    const std::ios_base::fmtflags flags=std::cout.flags();
    const std::streamsize         prec =std::cout.precision();
    std::cout<<std::defaultfloat<<std::setprecision(6)
             <<"["<<label<<" scf] mixer: "
             <<(p.Mixer==M::Linear ? std::string("LINEAR D-mixing (no G-space preconditioner)")
              : dMixer             ? std::string("D-mixing (no G-space preconditioner)")
              :                      "Kerker(G0="+std::to_string(p.KerkerG0)+")")
             <<(p.Mixer==M::Pulay ? " + Pulay history(depth "+std::to_string(p.PulayDepth)+", start "
                                    +std::to_string(p.PulayStart)+")"
                                  : std::string())
             <<(autoMixer ? " [mixer: Auto]" : "")
             <<" alpha="<<p.StartingRelaxRo
             <<";  XC rho source: "<<(dMixer                   ? "rho[D] (D-mixing)"
                                     : xcFromDM                 ? "rho[D] WHOLESALE"
                                     : p.XCCuspDeficit         ? "rho_mix + cusp deficit"
                                     :                           "rho_mix")
             <<";  accel: "<<AccelName(acc)<<(autoAccel ? " [accel: Auto]" : "")
             <<";  kT="<<p.SmearingkT<<" MOM="<<(p.UseMOM?"on":"off")
             <<" NMaxIter="<<p.NMaxIter<<std::endl;
    std::cout.flags(flags); std::cout.precision(prec);
}

//! The per-stage summary the campaign reads its numbers from.  AT A STATED PRECISION: these are the
//! figures doc/Benchmark.md's rows are transcribed from, and 6 s.f. cannot express a sub-mHa delta on a
//! -61 Ha crystal ("A=E-TS=-61.4" was once the whole energy this line reported).
void EmitStageSummary(const std::string& label, size_t s, size_t n, double kT,
                      bool converged, size_t iters, const qchem::EnergyBreakdown& E)
{
    const std::streamsize prec0=std::cout.precision();
    report::FormatGuard keepFormat(std::cout);   // exact restore on every exit (prec0 alone missed the flags and the early returns)
    std::cout << "["<<label<<" stage "<<s+1<<"/"<<n<<"] kT="<<kT<<" conv="<<converged<<" iters="<<iters
              << std::setprecision(10)
              << " A=E-TS="<<E.GetTotalEnergy()<<" -TS="<<E["MinusTS"]
              << " E(internal)="<<(E.GetTotalEnergy()-E["MinusTS"])
              << " Esigma0="<<E.GetSigmaToZeroEnergy().value_or(E.GetTotalEnergy())
              << std::setprecision(prec0) << std::endl;
}


//---------------------------------------------------------------------------------------------------
static std::vector<Math::Gaussian> PseudoAtomicFunction(const Structure& st, size_t site, int l,
                                                        const Pseudopotential::PseudopotentialSet& pp);

SolidCalculation::SolidCalculation(BuildOnly) : itsImp(std::make_unique<Imp>()) {}

namespace {
//! The built ladder's sizes, as \c PredictSizes states them (the full admission reads the ladder the run holds; a plane-wave run has none: empty).
BasisSet::Gaussian::RasterLadderSizes SizesOf(const std::shared_ptr<const BasisSet::Gaussian::GpwRasterLadder>& ladder)
{
    BasisSet::Gaussian::RasterLadderSizes z;
    if (!ladder || !ladder->DensityGrid()) return z;
    z.N=ladder->Levels().N; z.ecut=ladder->Levels().ecut; z.rung=ladder->DensityRungShape();
    return z;
}
} //anon

void SolidCalculation::BuildFirstStage(std::shared_ptr<const SolidSetup> setup, const SCFParams& params, SCFAccelerators::Type accel, SCFRecipe recipe)
{
    const Lattice_3D& reference=setup->lattice;   // held by the setup, which the point keeps alive
    auto mol=setup->mol;
    BuildPoint(std::move(setup), reference, std::move(mol));
    // POLICY RunRastersAndTablesMemory: the run's own rasters, before the Hamiltonian is built (Prepare answers the throw with a BuildRefusal).
    if (auto r=AdmitRunRasters(SizesOf(itsImp->ladder), /*beforeTheLadder*/false))
        throw policy::Refused("RunRastersAndTablesMemory", "REFUSED ON RESOURCES: "+r->Summary());
    // POLICY AuditReferenceMemory, THE PILOT'S PREFLIGHT, before the Hamiltonian (controller ruling 2026-12-02, option A): the pilot's two
    // references are sized from the ladder and the blocks BuildPoint made, so a pilot that cannot fit is a Prepare BuildRefusal, like the
    // run's own rasters, not an SCF that fails at iteration 0.  RunStage keeps the check for the doors that build without Prepare.
    itsImp->pilotPreflightDone=true;
    if (auto r=PilotPreflight(/*runTablesHeld*/false))
        throw policy::Refused("AuditReferenceMemory", "REFUSED ON RESOURCES: "+r->Summary());
    BuildRun(nullptr, params, accel, recipe, /*restored*/false, /*exactResume*/false);
}

static std::shared_ptr<const SolidSetup> GeometryClientSetup(std::shared_ptr<const SolidSetup> setup);   // with AtGeometry, below

//! POLICY BasisConditioning (REFUSE): an overlap block that is NUMERICALLY SINGULAR (its smallest eigenvalue at or under the roundoff floor
//! \f$n\epsilon\lambda_{\max}\f$, \c BasisSet::RoundoffEigenvalueFloor) cannot be factored by an ortho that never drops a direction: a plain
//! Cholesky meets a non-positive pivot (or a sliver of one), Eigen / SVD at orthoTol 0 divide by it.  The answer would be a raw LAPACK
//! failure or a meaningless frame, so the run is refused before the seed, naming lambda_min and the two cures (OpenWork §3J, 2026-12-12:
//! LiF rocksalt on VALENCE_LOWQ_VA at the default ortho, lambda_min -6.6e-11 at Gamma, ended in "Decomposition of non-positive-definite
//! matrix failed").  Auto finds its own gap and a truncating ortho at orthoTol > 0 drops the direction, so neither is refused.
static void RefuseASingularOverlapOnANonTruncatingOrtho(const BasisSet::tBasisSet<dcmplx>& bs, const RunOptions& opts)
{
    const bool orthoKeepsEveryDirection = opts.SolverTruncation()<=0.0 && opts.ortho!=qchem::Auto && opts.ortho!=qchem::Orthonormal;
    if (!orthoKeepsEveryDirection) return;
    const std::optional<BasisSet::SingularOverlap> s=BasisSet::NumericallySingularOverlap(bs);
    if (!s) return;
    std::ostringstream os;
    os<<std::scientific<<std::setprecision(3)<<"the overlap S at "<<s->at<<" ("<<s->n<<" functions) is numerically singular: lambda_min "
      <<s->lambdaMin<<" is under its roundoff floor n eps lambda_max = "<<s->floor<<" (lambda_max "<<s->lambdaMax
      <<"), and the run's ortho keeps every direction";
    policy::Refuse("BasisConditioning", "this basis on this cell",
                   os.str()+" -- To fix this, please state basis.autoTrim true with an orthoTol > 0 (e.g. 1e-6: the vet trim drops the "
                   "near-dependent Contractions), or ortho CholeskyPivoted with an orthoTol > 0 (the solver drops the directions)");
}

Outcome<std::unique_ptr<SolidCalculation>, BuildRefusal> SolidCalculation::PrepareGeometryPoint(std::shared_ptr<const SolidSetup> setup, Observer onIteration)
{
    using O=Outcome<std::unique_ptr<SolidCalculation>, BuildRefusal>;
    std::unique_ptr<SolidCalculation> c(new SolidCalculation(BuildOnly{}));
    c->CalculationImp::OnIteration(std::move(onIteration));
    c->itsImp->consumes=BasisSet::Gaussian::ClientConsumes::MatrixElements;   // before the build: the pilot's target reads it
    setup=GeometryClientSetup(std::move(setup));
    qchem::report::Timed residue("setup: facade ctor (residue -- decisions between the named buckets)");
    const SCFParams params=setup->opts.scf;
    const SCFAccelerators::Type accel=setup->opts.accelerator;
    const SCFRecipe recipe=setup->opts.recipe;
    try { c->BuildFirstStage(std::move(setup), params, accel, recipe); }
    catch (const policy::Refused& r) { return O::Fail(BuildRefusal{r.Name(), r.what()}); }
    return O::Ok(std::move(c));
}

Outcome<std::unique_ptr<SolidCalculation>, BuildRefusal> SolidCalculation::Prepare(std::shared_ptr<const SolidSetup> setup, Observer onIteration)
{
    using O=Outcome<std::unique_ptr<SolidCalculation>, BuildRefusal>;
    std::unique_ptr<SolidCalculation> c(new SolidCalculation(BuildOnly{}));
    c->CalculationImp::OnIteration(std::move(onIteration));   // before BuildRun: it attaches the observer ahead of iteration 1
    qchem::report::Timed residue("setup: facade ctor (residue -- decisions between the named buckets)");
    const SCFParams params=setup->opts.scf;
    const SCFAccelerators::Type accel=setup->opts.accelerator;
    const SCFRecipe recipe=setup->opts.recipe;
    try { c->BuildFirstStage(std::move(setup), params, accel, recipe); }
    catch (const policy::Refused& r) { return O::Fail(BuildRefusal{r.Name(), r.what()}); }   // its policy row is already filed
    return O::Ok(std::move(c));
}

namespace {
//! A GPW point's imposition and raster ladder, resolved from the params' own statements of them and the run's PP, and written into
//! \a p so the factory uses (and checks) them.  The ladder is sized for the local PP the Hamiltonian will build: the SAME builder
//! (MakeMultiSpeciesLocal over the PP set's species), so V_loc long's audit row is a pure function of what the facade holds.
void ResolveGpwPoint(const Lattice_3D& lat, std::shared_ptr<const BasisSet::Real_BS> mol, const Pseudopotential::PseudopotentialSet& pp,
                     BasisSet::Lattice::GPWParams& p, policy::XCRungRoute xcRung, bool xcFitOnRaster,
                     const std::function<void(const BasisSet::Gaussian::RasterLadderSizes&)>& admit = nullptr)
{
    namespace L3 = BasisSet::Lattice;
    const std::shared_ptr<const Structure> held=lat.GetStructure();   // held: GetStructure may hand back a fresh object
    const Structure& st=*held;
    {
        // The imposition reports one level into a `symmetry` scope (the R1.0r intersection with the k mesh).  NOT under `policy`: that
        // key is the array of policy ROWS, and a Scope over it erased every row the setup had filed (OpenWork G5, 2026-11-22).
        qchem::report::Scope sym("symmetry");
        p.imposition=std::make_shared<const CrystalImposition>(ResolveImposition(lat, ImpositionOptions{
            .imposeSymmetry=p.imposeSymmetry, .siteSpins=p.siteSpins, .freeMeshInvariant=p.freeMeshInvariant, .kShift=p.kShift,
            .subgroupW=p.subgroupW, .subgroupName=p.subgroupName}));
    }
    const double ppSharpness=BasisSet::Gaussian::LocalPPSharpness(st, *Pseudopotential::MakeMultiSpeciesLocal(pp.Species(st), pp.Functional()));
    // THE LADDER'S SIZES FIRST, building no level (PredictRasterLadderSizes): the XC rung feed is decided on them and the run's rasters
    // admitted on them, so a ladder whose own G spheres cannot fit is never built (lane B 2026-12-01: 8.7 GB on Si DZVP under a PP), and
    // the ladder is built ONCE, for the feed decided (it used to be built, read, and rebuilt when the decision was C).
    BasisSet::Gaussian::RasterLadderSizes sizes=L3::PredictRasterLadderSizes(lat, mol, p);
    // THE XC RUNG FEED (qchem.XCRungPolicy): decided on THIS ladder's rung shape (the same for either route), filed as a policy row; C's rung
    // raster is the multiple, so the ladder and the XC feed are built for it.  Only a run whose XC is the plane-wave fit on the raster has
    // the feed; any other run keeps the plain ladder (B is no work there).
    if (!sizes.N.empty())
    {
        const auto before=p.tol;
        p.tol.xcRungFeed = xcFitOnRaster ? policy::XCRungPolicy(xcRung, sizes.rung)
                                         : policy::XCRungNotOnRaster(xcRung);
        if (!(before==p.tol)) sizes=L3::PredictRasterLadderSizes(lat, mol, p);
    }
    if (admit) admit(sizes);
    p.ladder=L3::MakeRasterLadder(lat, std::move(mol), p, ppSharpness);
    // POLICY LevelGSet (lane S 2026-12-10): the finest density level's G set against its tightest pair.  An eps run's raster pilot judges
    // the sphere (Eee at fixed D against twice the ball); a run with stated levels and no target has only this row.  Under cp2kCompat
    // the levels are cubes (CP2K's "spherical cutoff: NO"), so the row says what the cube keeps that the sphere would have dropped.
    if (p.ladder && p.ladder->DensityGrid())
    {
        const auto t=p.ladder->DensitySphereTail();
        auto num=[](double v){ std::ostringstream os; os<<std::setprecision(3)<<v; return os.str(); };
        const std::string facts="the tightest pair (p "+num(t.pPair)+", harmonic "+num(t.pHarmonic)+" against the routing field) needs |G| <= "
                               +num(t.gNeed)+" to hold its density to "+num(t.tol)+"; the finest level (Ecut "+num(t.ecut)+" Ha"
                               +(t.rung ? ", a completion rung" : "")+") has a sphere of radius "+num(t.gSphere)+" (tail beyond it "
                               +num(t.sphereTail)+") inside a raster cube of inscribed radius "+num(t.gCube)+" (tail "+num(t.cubeTail)+")";
        if (t.cube)
            policy::Report("LevelGSet", "every multigrid level keeps its FFT raster's whole cube", policy::Verdict::Choose,
                           "cp2kCompat: CP2K's grids carry no spherical cutoff, so neither do these; "+facts);
        else if (!p.tol.mgridEcuts.empty() && t.sphereTail>t.tol)
            policy::Report("LevelGSet", "the stated levels run on their cutoff spheres", policy::Verdict::Warn,
                           "the sphere drops density the run never judges (stated mgridEcuts: no completion rung, and no raster pilot without "
                           "an accuracy target); "+facts+".  Raise densityEcut until the sphere's tail is under the tolerance, or state "
                           "policy.cp2kCompat to keep the cube as CP2K does");
    }
}
} //anon

// THE FIRST HALF OF THE BUILD: the GEOMETRY POINT over a resolved setup -- everything the saved-state fingerprint is judged
// against (the Bloch blocks), and nothing that depends on the seed.  Restart stops here to compare before paying for the
// Hamiltonian.  Every DECISION is the setup's (SolidSetup::Resolve); this builds.
void SolidCalculation::BuildPoint(std::shared_ptr<const SolidSetup> setup, const Lattice_3D& lat,
                                  std::shared_ptr<const BasisSet::Real_BS> mol)
{
    itsImp->setup       = std::move(setup);
    itsImp->accOpts     = itsImp->setup->accParams;
    itsImp->st          = lat.GetStructure();
    itsImp->lat.emplace(lat);
    itsImp->mol         = mol;
    const SolidSetup&       S    = *itsImp->setup;
    const RunOptions& opts = S.opts;

    namespace L3 = BasisSet::Lattice;
    // THE WORKING-TYPE DECISION (doc/RealComplexPlan.md §3, Step 3c-3): a block is real ⇔ its irrep is
    // (TRIM) ∧ every term preserves realness.  This composition root builds the LDA GPW stack --
    // kinetic, the PP trio, Hartree, XC -- every member of which PreservesReal(), so the term half is
    // TRUE here; it is asserted against the constructed Hamiltonian below, so a future term that
    // breaks realness must also flip this forecast.  The ansatz half -- a planned response (k AND q) -- is the
    // setup's ONE decision, S.realTRIMBlocks (user ruling 2026-11-18); every GPWParams below reads it.
    // ★ THE FACADE'S SETUP IS BUCKETED (doc/ParallelAndOraclePlan.md 1.1, 2026-09-06).  Every MnO row drives
    // SolidCalculation directly, and until now only the phases INSIDE these calls were timed -- so the basis
    // build, the Hamiltonian ctor's non-mesh half, the seed and the ortho landed in no bucket at all.  That
    // was ~48 s of a 119 s threaded MnO run, i.e. the largest non-scaling block in it, and unnamed.  Labels
    // match the GPW_SCF harness's so the two paths' ledgers read the same.
    if (S.planeWave)
    {
        qchem::report::Timed timed("setup: PW basis build");
        AdoptBasis(std::unique_ptr<BasisSet::Complex_BS>(L3::Factory(L3::Type::PW, lat, opts.solid.planeWaveEcut, S.spins)));   // {} unless a magnetic imposition
        itsImp->meshMaker=MakeMeshMaker(lat.GetUnitCell());
        itsImp->symmetry =std::make_shared<const qcMesh::NoSymmetry>();
        std::cout<<"["<<Tag()<<" run] plane-wave orbital basis: Ecut "<<opts.solid.planeWaveEcut<<" Ha, "
                 <<BasisView()->GetNumFunctions()<<" PWs at Γ"<<std::endl;
    }
    else
    {
        qchem::report::Timed timed("setup: GPW basis build");
        // THE TOLERANCES are the typed value and nothing else (D-ENV step 6a: the environment is no longer an override layer; the retired
        // GPW_* variables are reported once and ignored).  A non-default value is named on the banner.
        qchem::WarnRetiredEnvironment();
        const auto& tol=opts.solid.tolerances;
        if (!tol.Describe().empty())
            std::cout<<"["<<Tag()<<" run] GPW tolerances (non-default):"<<tol.Describe()<<std::endl;
        L3::GPWParams p{
            .densityEcut = opts.solid.densityEcut, .cutoffFactor = opts.solid.cutoffFactor.value(),
            .images = opts.solid.images, .kShift = opts.solid.kShift, .ladderFactor = opts.solid.ladderFactor,
            .imposeSymmetry = S.imposed, .rasterFields = S.rasterFields, .siteSpins = S.spins, .subgroupW = S.subgroupW, .subgroupName = S.subgroupName, .freeMeshInvariant = opts.solid.quadratureMeshSymmetric.value(), .tol = tol,
            .hamPreservesReal = S.realTRIMBlocks, .screener = BasisSet::Gaussian::MakeLatticeScreener(S.policy.DAwareScreen(), tol.densityEps), .streamFold = S.policy.StreamFold()};
        // POLICY RunRastersAndTablesMemory before the ladder (a lower bound: no blocks yet), so its G spheres are never built for a run that cannot fit.
        ResolveGpwPoint(lat, mol, *S.pp, p, opts.solid.xcRungFeed, S.xcFitOnRaster, [&](const BasisSet::Gaussian::RasterLadderSizes& z)
        {
            if (auto r=AdmitRunRasters(z, /*beforeTheLadder*/true)) throw policy::Refused("RunRastersAndTablesMemory", "REFUSED ON RESOURCES: "+r->Summary());
        });
        itsImp->imposition=p.imposition;
        itsImp->ladder    =p.ladder;
        // THE LADDER'S DECISIONS on the cutoffFactor -> ladder path, one policy row each (lane B 2026-12-11; user: logged, "we could probably
        // see the problem before SCF even started"): the ball, the completion level (the stated ball beside the finest cutoff the density
        // reaches), the pair caps, the rasters, the coarse levels.  The run's own ladder only: a pilot reference's ladder files none.
        if (itsImp->ladder && itsImp->ladder->DensityGrid())
            for (const BasisSet::Gaussian::GpwRasterLadder::Decision& d : itsImp->ladder->Decisions())
            {
                qchem::report::json facts=qchem::report::json::object();
                for (const auto& [k, v] : d.facts) facts[k]=v;
                policy::Report(d.rule, d.decided, policy::Verdict::Choose, d.reason, std::nullopt, facts);
            }
        itsImp->meshMaker =MakeMeshMaker(lat.GetUnitCell());
        itsImp->symmetry  =p.imposition;
        // THE POINT'S SHARED KB MATRICES (OpenWork row 288): one store per geometry point, filled by the run's blocks and read by every pilot
        // reference that keeps the run's molecular basis here (CompareAtFixedD), so a reference builds no separable PP of its own.
        p.kbStore=std::make_shared<BasisSet::Gaussian::SeparablePPStore>();
        AdoptBasis(std::unique_ptr<BasisSet::Complex_BS>(L3::GPWFactory(lat, mol, itsImp->meshMaker, p)));
        itsImp->gpwParams=p;   // the RESOLVED recipe (imposition, ladder, screener, rung feed): a band path's basis is this one over other k
    }
    itsImp->coulombFit={};   // a new basis: its Coulomb fit is built afresh by the first Hamiltonian on it
    // THE RUN REPORTS ITS OWN BASIS AND GRIDS (TE phase 2, 2026-09-15; the reporting rule: each class emits
    // contemporaneously with its own activity).  These two sections used to be emitted by the integration
    // test driver around this same construction; the facade is the orchestrator now.  Order matters and is
    // the one the driver established: the conditioning pre-flight on the ANALYTIC overlap first (no grids
    // needed), then the grid ladder's report (the point's ladder, ASKED: V-BS-RASTER; only with a run report open).
    // A dependent basis is the caller's to handle through a truncating ortho or the vet trim; one the run's ortho cannot factor at all is
    // REFUSED here, before the seed, with the keys that cure it (OpenWork §3J, 2026-12-12: LiF on VALENCE_LOWQ_VA died in the seed's Cholesky).
    // (Plane waves are orthonormal and grid-free: neither section has anything to say about them.)
    if (!S.planeWave)
    {
        qchem::report::Timed timed("setup: vet basis (analytic S) + grids report");
        size_t nRedundant=0;
        {
            qchem::report::Log("vetting basis conditioning");
            qchem::report::Section basis("basis");
            qchem::report::Set("nFunctions", (long)BasisView()->GetNumFunctions());
            if (opts.orthoTol>0.0)   // the floor's readers: the trim always, the ortho solver only when it truncates
                qchem::report::Set("orthoTol", {{"value", opts.orthoTol}, {"solverTruncates", opts.SolverTruncation()>0.0}});
            nRedundant=BasisSet::ReportConditioning(*BasisView());
        }
        if (nRedundant>0)
            qchem::report::Log("basis is rank-deficient ("+std::to_string(nRedundant)+" redundant functions, see basis.redundant)");
        RefuseASingularOverlapOnANonTruncatingOrtho(*BasisView(), opts);
        if (qchem::report::Depth()>0)
        {
            qchem::report::Log("the grid ladder");
            qchem::report::Section grids("grids");   // the point's grids: the ladder and the lattice sums report one level in
            L3::EmitGpwGrids(*itsImp->ladder, *itsImp->mol, *itsImp->imposition, lat.GetUnitCell());
            qchem::report::Set("rasterSource", RasterSourceName(S.rasterSource));   // the ladder runs the demands; the setup knows who set them
        }
    }

    // The electron configuration over THIS basis's k-blocks, from the setup's spin counts (decision 2).
    auto irreps = BasisView()->GetIrreps(Spin::None);   // one Bloch irrep per BZ k-block (weights carry Sum_k)
    itsImp->ec = std::make_unique<Crystal_EC>(irreps, S.nUp, S.nDown, !opts.solid.perKFermiLevels, opts.solid.spinsShareFermi);
    itsImp->hubbard = opts.solid.hubbard;   // the U the run will carry (BuildRun fills the groups and radials)
    // A run that will SAVE its state must be able to, and must say so NOW -- not after the SCF it was asked to protect (OpenWork
    // §3 "PW states cannot be saved", 2026-10-26: a 52-minute converged run banked nothing).  The fingerprint is exactly what a
    // save writes first, and everything it reads is built by this point.
    if (!opts.saveStateTo.empty())
        try { (void)Fingerprint(Smearing{}); }
        catch (const std::logic_error& e)
        {
            throw std::invalid_argument("RunOptions.saveStateTo: this run cannot save its state ("+std::string(e.what())+")");
        }
}


// THE PERIODIC A1 VXC FIT's real Gamma set (V-XC-ONE-TERM step 6): the molecular A1 Vxc set (A1_exch, Z = 1-54) on the cell's sites as a
// GPW block at Gamma -- its analytic lattice-summed overlap and image-summed point values are the fit space's (ChargeDensity's
// GaussianFitSpace).  Built HERE, the run's concrete wiring: the Hamiltonian library does not link the Gaussian factories, and the complex
// lineage's fit-basis factory cannot return a real fit without changing a tier-1 hub (controller 2026-11-15).  Empty unless xc.fit Auxiliary.
static ChargeDensity::LatticeSummedSet PeriodicA1Set(const RunOptions& o, const Structure& st)
{
    if (o.vxcFit!=Hamiltonian::VxcFit::Auxiliary) return {};
    const auto& cell=RequireFace<UnitCell>(st, "SolidCalculation PeriodicA1Set", "the solid's structure");   // the facade's concrete wiring: a solid's structure IS its cell
    std::shared_ptr<const BasisSet::Real_BS> a1mol;
    try { a1mol.reset(BasisSet::Gaussian::FactoryFromFile("A1_exch.bsd", &cell)); }
    catch (const std::exception& e)
    {
        policy::Refuse("PeriodicA1Species", "xc.fit Auxiliary (the periodic A1 Gaussian fit) on this cell",
                       std::string("the A1_exch set covers Z = 1-54, and building it on this cell's species failed (")+e.what()+") -- state "
                       "xc.fit Delta or PlaneWave");
    }
    // The block is summed over THIS cell's lattice, so a fit space over it forces what the A1 family forces in the cell's frame (T(cell),
    // BasisSet::Forces) -- issued here, where the cell is concrete.
    return {std::make_shared<const BasisSet::Gaussian::tGPW_IBS<double>>(std::make_shared<BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1),
                                                                          ivec3_t(0,0,0), a1mol, 0.0),
            BasisSet::Forces(Hamiltonian::VxcFit::Auxiliary, Symmetry::Frame{.lattice=cell.GetCellMatrix(), .centre={}}).Value()};
}

// THE PERIODIC A1 FIT'S COST (controller 2026-11-15: warn with an estimate, bytes as a range, beside the memory available -- the shape of the
// ERI4 / audit policies).  The fit space STREAMS its values at the XC points in chunks (GaussianFitSpace), so it holds one chunk of values
// per thread plus the per-chunk partial sums of a projection -- the range below; a stored table of them (XC points x functions) is printed
// for comparison, and if THAT would not fit the run is told the price of streaming: the values are re-evaluated (image-summed) twice per
// fit, a fit per density and one per block per iteration.
static void ReportPeriodicA1Cost(const BasisSet::Orbital_1E_IBS<double>& a1, const AuditReferenceSize& z, const std::string& label)
{
    const double nA1=double(a1.GetNumFunctions()), nX=z.meshPoints, threads=double(std::max(1, qchem::InnerThreads()));
    const double chunk=2048.0;                                        // GaussianFitSpace's kA1Chunk
    const double low  = threads*chunk*nA1*8.0;                        // one chunk of values per thread
    const double high = low + std::ceil(nX/chunk)*nA1*8.0;            // + the per-chunk partial sums of a projection
    const double tabled=nX*nA1*8.0;
    const AvailableMemory a=QueryAvailableMemory();
    const bool tableFits = tabled<=a.bytes;
    std::ostringstream os;
    os<<"streamed "<<low/1048576.0<<"-"<<high/1048576.0<<" MiB ("<<nA1<<" functions; "<<nX<<" XC points); a stored table would be "
      <<tabled/1048576.0<<" MiB; available "<<a.bytes/1048576.0<<" MiB ("<<a.source<<")";
    std::cout<<"["<<label<<" periodic A1 fit] "<<os.str()<<std::endl;
    policy::Report("PeriodicA1FitCost", "the periodic A1 Vxc fit streams its point values", tableFits ? policy::Verdict::Choose : policy::Verdict::Warn,
                   tableFits ? "the streamed range fits; "+os.str()
                             : "a stored table of the A1 values would not fit, so they are re-evaluated (image-summed) twice per fit -- "
                               "N_A1 x N_XC evaluations each: "+os.str(),
                   policy::Cost{.memoryBytes=high});
}

// POLICY HubbardKSumCompletion (lane H 2026-12-11): an imposed run on a k mesh builds only the irreducible blocks, and +U's n is a k-SUM
// of per-block projections, which the density's star-average never reaches -- so Sum_IBZ w_k n_k is not the full-mesh n (each n_k carries
// its own k's orientation).  The full sum is the IBZ sum averaged over the fold group G: Sum_star n_k' = (|star|/|G|) Sum_g D(g) n_k D(g)^T,
// with an op that carries site s onto site s' feeding s's n into s'.  This fills, per manifold, one image (source manifold, Cartesian R) per
// fold op.  REFUSED when the +U list is not closed under the fold (an equivalent site without its manifold: the model breaks the group the
// run imposes), or when a fold op does not map the k mesh onto itself (then the fold's stars are not G-orbits and the average is not exact).
static void FillHubbardKSumImages(std::vector<qchem::Hamiltonian::HubbardManifold>& hubbard, const Lattice_3D& lat,
                                  const CrystalImposition* imposition, const rvec3_t& kShift)
{
    namespace SL = qchem::Symmetry::Lattice_3D;
    const ivec3_t N=lat.GetLimits();
    if (hubbard.empty() || !imposition || imposition->foldDirect.empty() || N==ivec3_t(1,1,1)) return;   // nothing folded: n is the plain sum
    for (const auto& M : hubbard)
        if (!M.kSumImages.empty()) return;                                                            // a caller who filled them keeps them
    const auto& st=lat.GetUnitCell();   // the UnitCell (cell matrix + fractional coordinates)
    const Matrix3D<double> A=st.GetCellMatrix();
    const Matrix3D<double>  Ainv=Invert(A);
    std::vector<rvec3_t> frac; std::vector<int> Z;
    for (const Site& a : st.Sites()) { frac.push_back(st.ToFractional(a.R)); Z.push_back(a.Z); }
    const double tol=1e-6;   // fractional: the imposition snapped the cell onto its group (machine-exact positions)
    auto sameSite=[&](const rvec3_t& f, size_t j)
    {
        const rvec3_t d=f-frac[j];
        return std::fabs(d.x-std::round(d.x))<tol && std::fabs(d.y-std::round(d.y))<tol && std::fabs(d.z-std::round(d.z))<tol;
    };
    for (const Matrix3D<double>& W : imposition->foldDirect)
        if (!SL::MapsMeshOntoItself(Transpose(W), N, kShift))
            policy::Refuse("HubbardKSumCompletion", "+U on this folded k mesh refused",
                           "a fold op does not map the "+std::to_string(N.x)+"x"+std::to_string(N.y)+"x"+std::to_string(N.z)+" mesh onto itself, so the "
                           "irreducible blocks' stars are not orbits of the fold group and the +U occupations cannot be completed exactly -- "
                           "To fix this, please state a Gamma-centred mesh (no kShift), or run free (imposeSymmetry false)");
    std::vector<std::vector<qchem::Hamiltonian::HubbardKSumImage>> images(hubbard.size());
    for (const Matrix3D<double>& W : imposition->foldDirect)
    {
        const rmat3d_t R=A*W*Ainv;
        for (size_t src=0;src<hubbard.size();src++)
        {
            const rvec3_t f=W*frac[hubbard[src].site];
            size_t target=hubbard.size();
            for (size_t t=0;t<hubbard.size();t++)
                if (hubbard[t].l==hubbard[src].l && Z[hubbard[t].site]==Z[hubbard[src].site] && sameSite(f, hubbard[t].site)) { target=t; break; }
            if (target==hubbard.size())
                policy::Refuse("HubbardKSumCompletion", "+U on this imposed, folded run refused",
                               "the imposed group carries manifold (site "+std::to_string(hubbard[src].site)+", l="+std::to_string(hubbard[src].l)
                               +") onto a site that carries no such manifold: the +U list breaks the symmetry the run imposes -- To fix this, "
                               "please give every symmetry-equivalent site the same manifold, or run free (imposeSymmetry false)");
            images[target].push_back({src, R});
        }
    }
    for (size_t t=0;t<hubbard.size();t++)
        if (images[t].size()!=imposition->foldDirect.size())
            policy::Refuse("HubbardKSumCompletion", "+U on this imposed, folded run refused",
                           "manifold (site "+std::to_string(hubbard[t].site)+", l="+std::to_string(hubbard[t].l)+") is reached by "
                           +std::to_string(images[t].size())+" of the "+std::to_string(imposition->foldDirect.size())+" fold ops: two equivalent "
                           "manifolds on one site? -- To fix this, please state each (site, l) once");
    for (size_t t=0;t<hubbard.size();t++) hubbard[t].kSumImages=std::move(images[t]);
    policy::Report("HubbardKSumCompletion",
                   "+U occupations completed over the "+std::to_string(imposition->foldDirect.size())+"-op fold group",
                   policy::Verdict::Choose,
                   "the run builds only the irreducible k blocks, and n is a k-sum of per-block projections the density's star-average does not "
                   "reach; the full-mesh n is the irreducible sum averaged over the fold group, Sum_g D(g) n D(g)^T / |G|, each op carrying its "
                   "source site's n onto its image's");
}

// THE SECOND HALF: the Hamiltonian, the seed (the caller's when given -- a restored state), the iterator.
void SolidCalculation::BuildRun(std::unique_ptr<qchem::ChargeDensity::ρ> seed, const SCFParams& params,
                                SCFAccelerators::Type accel, SCFRecipe recipe, bool restored, bool exactResume, bool adopt)
{
    ++itsImp->dGeneration;   // a new seed or a restored D
    itsImp->graphStart = seed ? Imp::GraphStart::Carried : Imp::GraphStart::Seed;   // PrepareRestartAs marks a restore's build after it
    itsImp->graphStartExact = false;
    const SolidSetup&       S    = *itsImp->setup;
    const RunOptions& opts = S.opts;
    const Lattice_3D&       lat  = *itsImp->lat;
    const std::vector<int>& siteSpins = S.spins;
    const bool polarized        = S.Polarized();
    const bool imposed          = S.imposed;

    // THE HUBBARD MANIFOLDS' SITE GROUPS (step 5 increment 2): each manifold is labelled by the stabiliser of
    // its site in the STATED DECORATION's Shubnikov group (sigma=None ops), grey parentage beside it -- the
    // same decoration the imposition uses, whether or not the run imposes: the site symmetry of the ordered
    // state is the physical question either way.  No longer derived from the seed (OpenWork §3, 2026-10-26):
    // a polarized +U run was refused at SolidSetup::Resolve without siteSpins.  A caller who filled siteOps by hand keeps them.
    std::vector<qchem::Hamiltonian::HubbardManifold> hubbard=opts.solid.hubbard;
    if (!hubbard.empty())
    {
        std::vector<int> decoration=siteSpins;
        if (decoration.empty() && polarized && !opts.solid.greyImposition) decoration=opts.spins;
        assert(!polarized || opts.solid.greyImposition || !decoration.empty());
        for (auto& M : hubbard)
        {
            if (M.projector==qchem::Hamiltonian::HubbardProjectorKind::PseudoAtomic && M.atomicFunction.empty())
                M.atomicFunction=PseudoAtomicFunction(*itsImp->st, M.site, M.l, *itsImp->setup->pp);
            if (M.siteOps.empty()) M.siteOps=lat.SiteRotations(M.site, decoration);
            // PARENTAGE is chemistry: the point group of the site's coordination polyhedron, not the
            // cell's grey stabiliser (which on the rhombohedral AFM-II supercell is D_3d too, and would
            // name nothing -- measured 2026-09-21).  Every site op is among these, so the slots are a
            // clean refinement.
            if (M.greyOps.empty()) M.greyOps=lat.SiteEnvironmentRotations(M.site);
            M.eigenForm=itsImp->setup->policy.HubbardEigen();   // the FORM is the run's policy, never a manifold's own statement
        }
        FillHubbardKSumImages(hubbard, lat, itsImp->imposition.get(), opts.solid.kShift);
    }
    {
        qchem::report::Timed timed("setup: hamiltonian ctor (fit bases + becke mesh)");
        qchem::report::Scope hamiltonian("hamiltonian");   // its meshes and terms report one level in (user rulings 2026-11-02, 2026-11-04)
        // THE PP / FUNCTIONAL MATCH (user ruling 2026-11-12): warn, guide and run, never switch
        CheckPPFunctional(*itsImp->st);   // a periodic run always has a set (its xalpha is the default: SolidSetup refuses another)
        // THE ACCURACY a Fourier series sampled on the XC quadrature must meet (the rho-tilde sampler, step 2; pin 31): the run's
        // target for what its client consumes, the density gate its sampled residual is judged on, and the two GPW calibrations.
        // The XC term derives the one tolerance tau from it on the seed.  No target (eps 0) leaves it unset: the step-1 fixed width.
        qcMesh::MeshParams xc=itsImp->setup->quadratureMesh;
        if (opts.accuracy.eps>0.0)
        {
            // THE ONE TIGHTENING, at this SCF boundary, when a finished SCF of the run measured the sampling over target (see the Impl).
            if (itsImp->samplingPending>1.0 && !itsImp->samplingTightened)
            {
                const double old=itsImp->samplingTauScale;
                itsImp->samplingTauScale=std::min(old, 1.0/(1.5*itsImp->samplingPending));
                itsImp->samplingTightened=true;
                std::cout<<"["<<Tag()<<" XC sampling] TIGHTENED once: the last SCF delivered "<<itsImp->samplingPending
                         <<" x tau, so tau is scaled by "<<itsImp->samplingTauScale<<" (was "<<old<<") from this SCF on"<<std::endl;
                qchem::report::Scope here("xcSamplingTightened");
                qchem::report::Set("worstDeliveredOverTau", itsImp->samplingPending);
                qchem::report::Set("tauScaleOld", old);
                qchem::report::Set("tauScaleNew", itsImp->samplingTauScale);
            }
            itsImp->samplingPending=0.0;
            xc.sampling.tauScale=itsImp->samplingTauScale;
            const bool onH=itsImp->consumes==BasisSet::Gaussian::ClientConsumes::MatrixElements;
            xc.sampling.target        =opts.solid.grid.Target(itsImp->consumes, itsImp->st->GetNumAtoms());
            xc.sampling.perElement    =onH;
            xc.sampling.residualGate  =(params.Δρmeasure==SCFParams::Measure::L1PerElectron && params.MinΔρPerElectron)
                                       ? *params.MinΔρPerElectron : 0.0;   // a MaxΔD gate is not an L1 of the sampled pair
            xc.sampling.residualMargin=opts.solid.grid.samplerResidualMargin;
            xc.sampling.eta           =opts.solid.grid.samplerEta;
        }
        const auto a1=PeriodicA1Set(opts, *itsImp->st);
        if (a1) ReportPeriodicA1Cost(*a1.set, SizeReference("periodic A1 Vxc fit", opts.solid.tolerances, 1.0, &xc), Tag());
        // The XC route carries the δ fit's orbital-table door: the user's stated xcOrbitalTables, judged at the fit factory on both
        // realizations' footprints (qchem.PhiTablesPolicy; user ruling 2026-11-19, option (a)).
        qchem::Hamiltonian::XCRoute route(opts.vxcFit, opts.xcRho);
        route.xcSource=itsImp->setup->policy.XCSource();   // policy.xcFromDM and its controls, as the setup resolved them
        const bool gga=qchem::Hamiltonian::IsDFT(*opts.model) && qchem::Hamiltonian::ConsumesDensityGradient(qchem::Hamiltonian::ModelToXC(*opts.model));
        route.phiTables.choose= gga ? qchem::policy::MakeGGAOrbitalTablesChooser(opts.solid.xcOrbitalTables)   // Phi + its gradient: 4x the footprint
                                    : qchem::policy::MakeXCOrbitalTablesChooser(opts.solid.xcOrbitalTables);
        // THE XC QUADRATURE AND ITS TABLES, from the run's registry of the point sets it has built at this geometry (hub option B stage 3):
        // KEPT across a pilot round whose recipe, geometry, ops and averaging are unchanged (a round raises rasters and the Hartree ball, not
        // the XC mesh: LiCoO₂ PBE+U k222 rebuilt the same points 3 times), and shared with every fit on the same points (the fixed-D
        // references, CompareAtFixedD).  The match is the factory's own rule (XCQuadratureDiffers), and the factory checks the hand-in again.
        const auto xcKind=qchem::Hamiltonian::ModelToXC(*opts.model);
        bool built=false;
        const Imp::XCPoints pts=itsImp->XCPointsFor(xc, route, xcKind, *itsImp->meshMaker, *itsImp->symmetry,
                                                    itsImp->pilotCost.xcQuadratureBuilds>0 ? "the run (a later pilot round)" : "the run", &built);
        if (built) itsImp->pilotCost.xcQuadratureBuilds++;
        else if (pts.quadrature) std::cout<<"["<<Tag()<<" XC quadrature] kept ("<<pts.quadrature->builtBy<<"): not rebuilt"<<std::endl;
        {
            qchem::report::Scope here("xcQuadratureReuse");
            qchem::report::Set("kept", pts.quadrature && !built);
        }
        itsImp->xcQuadrature=pts.quadrature;
        itsImp->phiStore=pts.store;
        itsImp->xcMesh=xc;   // the XC recipe AS BUILT (its sampling target and tau scale included): a band path's Hamiltonian is built on it
        route.phiTables.store=itsImp->phiStore;   // the tables on these points: built once, shared by every fit on them (stage 3 (2))
        auto builtHam=qchem::Hamiltonian::Factory(
            polarized ? qchem::SpinGroup::Polarized : qchem::SpinGroup::UnPolarized,
            itsImp->st, BasisView(), itsImp->coulombFit, double(itsImp->setup->Ne), *itsImp->setup->pp, xc, *itsImp->meshMaker, *itsImp->symmetry, route, hubbard,
            xcKind, a1, {.xcQuadrature=itsImp->xcQuadrature}, PointDispersion(S, *itsImp->lat));
        AdoptHamiltonian(std::move(builtHam.hamiltonian));   // the iterator over the previous one dies first
        itsImp->hubbardHandle=std::move(builtHam.hubbard);   // WITH ham: the handle co-owns ham's +U term
        {
            qchem::report::Scope here("xcTables");   // what this run's δ fit has paid so far, its store's builds (hub option B stage 3 (2))
            qchem::report::Set("phiBuilds",   itsImp->phiStore ? itsImp->phiStore->PhiBuilds()   : 0);
            qchem::report::Set("gradBuilds",  itsImp->phiStore ? itsImp->phiStore->GradBuilds()  : 0);
            qchem::report::Set("imageBuilds", itsImp->phiStore ? itsImp->phiStore->ImageBuilds() : 0);
        }
    }
    // The forecast crosscheck: the basis was built on the promise that every term preserves realness
    // (the AND's term half, above); the constructed Hamiltonian must agree, or real blocks were built
    // that its terms cannot serve.
    assert((!S.realTRIMBlocks || Ham()->PreservesReal()) &&
           "SolidCalculation: the term stack no longer preserves realness -- update the forecast above");

    // THE QUOTIENT RANGE AUDIT (user rulings 2026-11-25): the CAUSE trap in front of the first-iterate floor.  Static blocks only, so it
    // runs before the seed; a Gaussian basis only (plane waves are orthonormal: every lambda is 1).
    if (!S.planeWave)
    {
        std::optional<qchem::Hamiltonian::TermRangeAudit> outside;
        {
            qchem::report::Timed timed("setup: quotient range audit (S eigenpairs + static term quotients)");
            const bool eigenFloor = opts.ortho==qchem::Eigen || opts.ortho==qchem::SVD;   // a pivoted Cholesky's tolerance is no eigenvalue floor
            outside=AuditTermRanges(*BasisView(), *Ham(), eigenFloor ? opts.orthoTol : 0.0, opts.solid.quotientAllowance);
        }
        if (outside)
        {
            // THE SETUP LADDER (v2, user ruling 2026-11-27 "Yes, at setup"; the v2 design note §4).  A term assembled on a raster the RUN
            // chose (the pilot's start, or an earlier rung of this ladder) is rebuilt one rung finer and audited again, up to the conditioning
            // verdict's raster cap (policy::kConditioningXCap; it was x = ln(1/lambda_min) until 2026-12-17, the wrong scale: the near-null
            // shift measured on dense-d is 2e-3 Ha at x 14, not e^-14); a STATED raster is the user's and is refused with the key to raise; a
            // term no raster assembles is refused as v1 did.  The iteration-1 UnphysicalStop rebuild stays behind it as the backstop.  Every
            // step writes a policy row.
            const double lmin=BasisSet::MinOverlapEigenvalue(*BasisView());
            const double xRig=policy::kConditioningXCap;
            // what the term had: the delivered top level, or the request (strictly rising per rung, so the ladder terminates at xRig even
            // if a request does not move the delivered level)
            const bool onARaster = outside->raster!=qchem::Hamiltonian::RasterRole::None && itsImp->ladder;
            BasisSet::Gaussian::GPWTolerances stated=S.opts.solid.tolerances;
            const double had = onARaster ? std::max(DeliveredXOf(itsImp->ladder->DeliveredRasterExponents(), outside->raster),
                                                    RasterDemandOf(stated, outside->raster)) : 0.0;
            const std::string key = onARaster ? RasterKeyOf(outside->raster) : "";
            const bool runChoseRasters = S.rasterSource==SolidSetup::RasterSource::Pilot || S.rasterSource==SolidSetup::RasterSource::Conditioning;
            const bool stalled = itsImp->quotientLadderExcess && outside->Excess() > kQuotientLadderStall*(*itsImp->quotientLadderExcess);
            if (onARaster && runChoseRasters && had<xRig && !stalled)
            {
                itsImp->quotientLadderExcess=outside->Excess();
                const double x=std::min(xRig, had+kQuotientRasterRung);
                std::ostringstream why;
                why<<outside->label<<" is outside its rigorous range at x "<<had<<" (excess "<<outside->Excess()<<" > eta "
                   <<opts.solid.quotientAllowance<<"): rebuilt one rung finer, "<<key<<" x "<<x<<" (the ladder's cap is the conditioning cap x "
                   <<xRig<<"; lambda_min "<<lmin<<")";
                policy::Report("QuotientRangeRaster", "rebuild the term one rung finer at setup", policy::Verdict::Choose, why.str(), std::nullopt,
                               qchem::report::json{{"term",outside->label},{"key",key},{"xHad",had},{"xNew",x},{"xCap",xRig},
                                                   {"lambdaMin",lmin},{"excess",outside->Excess()}});
                { report::FormatGuard keep(std::cout); std::cout<<"["<<Tag()<<" quotient range] "<<why.str()<<std::endl; }
                BasisSet::Gaussian::GPWTolerances raised=S.opts.solid.tolerances;
                double& demand=RasterDemandOf(raised, outside->raster);
                demand=std::max(demand, x);
                auto sized=S.Regridded({.tolerances=raised, .source=SolidSetup::RasterSource::Conditioning, .why=why.str()});
                const Lattice_3D latCopy=*itsImp->lat;
                const auto mol=itsImp->mol;
                TearDownGraph(); itsImp->hubbardHandle.reset(); itsImp->ec.reset();
                AdoptBasis(nullptr);
                BuildPoint(std::move(sized), latCopy, mol);
                return BuildRun(std::move(seed), params, accel, recipe, restored, exactResume, adopt);
            }
            std::ostringstream fix;
            if (onARaster && !runChoseRasters)
                fix<<"raise "<<key<<" (stated x "<<had<<"; the ladder's cap is x "<<xRig<<"), or state an accuracy "
                     "target and let the run choose the rasters";
            else if (onARaster)
                fix<<(stalled ? "(the last rung did not halve the excess: the raster is no longer the term's error) " : "")<<"tighten the term's routing tolerances (for V_long solid.tolerances.vlocEps, here "<<opts.solid.tolerances.vlocEps
                   <<", and the quadrature floor's solid.tolerances.pairRoutingEps, here "<<BasisSet::Gaussian::PairRoutingEps(opts.solid.tolerances)
                   <<"), or trim the basis (basis.autoTrim true with an orthoTol > 0): the term is still outside at the ladder's cap x "
                   <<xRig<<" (lambda_min "<<lmin<<"), so a finer raster does not cure it";
            else
                fix<<"trim the basis (basis.autoTrim true with an orthoTol > 0), or report the term: its matrix is wrong along the basis's "
                     "weakest direction";
            RefuseOutOfRange(*outside, opts.solid.quotientAllowance, fix.str());
        }
        itsImp->quotientLadderExcess.reset();   // every term inside: no ladder in progress
    }

    // DECISION 3 -- the accelerator, by policy (Auto pairs it with the mixer), through the public typed door.
    auto newAccel=MakeAccelerator(accel, recipe, params, restored ? SCFStageKind::Restored : seed ? SCFStageKind::Carried : SCFStageKind::Cold);

    // THE SEED IS BUILT HERE, not inside the iterator -- the same factory call the SeedStrategy ctor
    // would have made (ChargeDensity::MakeSeedDensity with the Hamiltonian's own polarization), handed
    // to the explicit-seed ctor instead.  WHY THE FACADE TAKES IT OVER (N1/T2, 2026-08-26): the
    // postcondition needs the order the run STARTED with, and the iterator consumes the seed inside
    // Init -- which builds a Fock from it, diagonalizes and FILLS, so the earliest density a caller can
    // reach is already one aufbau fill downstream.  For a run whose order dies in that very first fill
    // the difference is the whole measurement: a Na2 seed staggered at +/-1 e reads +/-0.07 e by the
    // time Init hands its density back, which is below any honest floor and made the postcondition
    // silently skip.  Measured before it is consumed, the baseline is the seed's own.
    const bool polarizedHam = Ham()->GetSpinGroup()==SpinGroup::Polarized;
    const auto seedRole = StartIterator(!seed       ? qchem::SCFIterator::SeedRole::Guess
                                      : adopt       ? qchem::SCFIterator::SeedRole::Adopted
                                      : exactResume ? qchem::SCFIterator::SeedRole::ExactResume
                                      :               qchem::SCFIterator::SeedRole::WorkingDensity,   // restored = carried
                                        restored);
    if (!seed)   // a RESTORED state arrives pre-built (Restart); otherwise the strategy the options name
    {
        qchem::report::Scope here("seed");   // the seed files what it builds one level in (FileSeed opened it for the role)
        qchem::report::Timed timed("setup: seed density (SAD/IonicSAD atomic solves)");
        qchem::SetupSCF setup;   // the atomic solves are setup, not the run's convergence (a panel budget does not count them)
        seed.reset(qchem::ChargeDensity::MakeSeedDensity(opts.seed, BasisView(), itsImp->lat->GetUnitCell(),
                                                         itsImp->ec.get(), itsImp->setup->densityMaker, polarizedHam,
                                                         itsImp->setup->seedKey));
    }
    // MEASURED ONLY WHERE IT CAN MEAN SOMETHING.  SiteMoments rasters BOTH spin channels, and unlike the per-iteration probe -- which
    // rides a raster the Fock build has already made for this density serial -- nothing has been built yet at seed time, so this one is
    // paid in full.  An unpolarized run has m == 0 identically, and the facade knows that here without asking.  Every XC route answers
    // the moments since 2026-11-28 (a uniform raster through the structure's site partition, controller ruling), so the route is not asked.
    // ONCE per run: a later build (the raster pilot's re-convergence, a conditioning restart) carries a CONVERGED D as its seed, which is not
    // the raw seed the order diagnostics compare against (GPW_Na2Box ...OrderLostThrows: a pilot raise re-read the seed as 1e-5 e, not 0.47).
    if (seed && polarizedHam && !itsImp->diag.itsSeedOrderTaken)
    {
        // "paid in full" (see above) -- so it gets its own bucket rather than hiding inside the seed's.
        qchem::report::Timed timed("setup: seed order probe (site moments)");
        itsImp->diag.itsSeedOrder = MaxSiteMoment(Ham()->SiteMoments(seed.get()), itsImp->diag.itsHasBasins);
        itsImp->diag.itsSeedOrderTaken = true;
    }

    {
        // The iterator's Init builds a Fock from the seed, diagonalizes and fills -- so the FIRST Fock's
        // lazy heavy builds (collocation task list, local-PP sweep, KB, analytic 1E) are children here.
        qchem::report::Timed timed("setup: seed + ortho (iterator ctor)");
        AdoptIterator(std::move(newAccel), [&](ham_t* h, accel_t* a) -> std::unique_ptr<scf_t>
        {
            auto it=std::make_unique<qchem::SCFIterator::SolidSCFIterator>(
                BasisView(), itsImp->ec.get(), h, a,
                std::unique_ptr<qchem::WaveFunction::tSCFWaveFunction<dcmplx>>(qchem::WaveFunction::Factory(h, BasisView(), itsImp->ec.get(), a, itsImp->setup->densityMaker, Frames())),   // the WF on the setup's density maker (group E)
                itsImp->lat->GetUnitCell(), itsImp->setup->policy.MixRhoM(), itsImp->setup->firstIterateFloor, seed.release(), seedRole);   // the iterator consumes the seed in Init
            it->SetTraceColumns(SolidTraceColumns());
            return it;
        });
    }
    ReportBasisFunctions(Iterator()->MakeBasisLabels());   // basis.functions, once, where the basis is built (D-USAGE-LABELS)

    // THE QUOTIENT RANGE AUDIT AT THE SEED (v2 §3, user ruling 2026-11-27: "The earlier we detect and warn about problems the better. And
    // checking individual H terms is much better that looking surprises in E_total").  The iterator's Init built the first Fock from the seed,
    // so every density term's blocks are built for it: the audit READS them (sizing nothing, rebuilding nothing) and the density terms that
    // answer a range (XC, LDA/LSDA) are held to it, still before iteration 1.  The static terms answer again (cached: the table is whole).
    if (!S.planeWave)
    {
        std::optional<qchem::Hamiltonian::TermRangeAudit> outside;
        {
            qchem::report::Timed timed("setup: quotient range audit at the seed (density terms' blocks)");
            const bool eigenFloor = opts.ortho==qchem::Eigen || opts.ortho==qchem::SVD;
            outside=AuditTermRanges(*BasisView(), *Ham(), eigenFloor ? opts.orthoTol : 0.0, opts.solid.quotientAllowance, "quotientRangeAtSeed");
        }
        if (outside)
            RefuseOutOfRange(*outside, opts.solid.quotientAllowance, outside->raster==qchem::Hamiltonian::RasterRole::None
                ? std::string("raise the XC mesh (mesh nRadial / L), or trim the basis (basis.autoTrim true with an orthoTol > 0): the term's "
                              "quadrature is wrong along the basis's weakest direction at the seed density")
                : std::string("raise ")+RasterKeyOf(outside->raster)+" (the term's raster), or trim the basis");
    }

    // Observe from iteration ONE: the ctor converges, so an observer attached afterwards has already
    // missed stage 0 (hence the constructors' onIteration argument).
    AttachProbes();

    // MOM CONTINUATION FROM THE SEED (S0e): pin the reference to the seed's OWN freshly-filled occupied
    // subspace before iteration 1, so the CONFIGURATION the seed chose survives, not merely its density.
    // No-op unless SCFParams::UseMOM is also set.
    if (opts.solid.momFromSeed && !adopt) Iterator()->AdoptMOMReference(*Iterator()->GetWaveFunction());   // an adopted WF has no orbitals yet

    // (T2's gate -- itsImp->setup->imposed -- was resolved by SolidSetup::Resolve: an imposition is an ASSERTION about the answer,
    // and only then is losing the order a contradiction rather than physics.)

    EmitRunBanner(opts, itsImp->setup->Ne, itsImp->setup->policy, itsImp->setup->quadratureMesh, itsImp->setup->xcMeshBuilt, itsImp->st->GetNumAtoms(), imposed, hubbard);
    itsImp->hubbard = hubbard;        // RESOLVED (groups, radials): what the Hamiltonian carries and a save records
}

// THE ANNEALED CTOR.  Delegates to the single-stage one with the FIRST stage's parameters/accelerator --
// so the graph is built exactly once and stage 0 runs as the plain ctor's convergence -- then continues
// through the rest of the schedule.  (Delegating rather than duplicating the build is what keeps the two
// ctors from drifting; every DECISION in the build is made in one place.)
// Stage 0 has already run (Start converged it) -- report it, then continue through the rest, each stage seeded from the one
// before it.
void SolidCalculation::RunRestOf(const std::vector<SCFStage>& schedule)
{
    EmitStageSummary(Tag(), 0, schedule.size(), schedule.front().params.SmearingkT,
                     itsImp->converged, Iterator()->GetIterationCount(), Iterator()->GetEnergy());
    for (size_t s=1; s<schedule.size(); ++s)
    {
        qchem::report::Row stageRow("stages");   // its rebuild and its SCF's records, one level in (stage 0 filed its own row)
        qchem::report::Set("stage", (long)s);
        BuildStage("annealed schedule stage "+std::to_string(s), schedule[s].accelerator, schedule[s].recipe, ReleaseStageDensity(), schedule[s].params);
        (void)ConvergeStage(schedule[s].params);
        EmitStageSummary(Tag(), s, schedule.size(), schedule[s].params.SmearingkT,
                         itsImp->converged, Iterator()->GetIterationCount(), Iterator()->GetEnergy());
    }
}

SolidCalculation::~SolidCalculation()
{
    TearDownGraph();   // FIRST: the iterator points at the Imp's electron configuration, which dies before the base (the basis is the base's: V-CALC-IMP)
}

//! The frames' hook (\c CalculationImp): the deck's ortho with the SCF's partial eigensolve (the spectrum is the run's basis's own).
OrthoChoice SolidCalculation::FramesOrtho() const {return RunOrtho(itsImp->setup->opts, itsImp->setup->opts.solid.numBands);}

//---------------------------------------------------------------------------------------------------
// THE ANSWERS LIVE ON THE PROOF (doc/OpenWork.md N1/T1).  Each of these used to sit on SolidCalculation
// itself with no precondition, so a run that never converged served a plausible number to anyone who did
// not think to ask Converged() first.  Reaching them now REQUIRES having been handed a Converged, and the
// only source of one is a successful attempt.
// The energy terms, the charge and the density are the base's (CalculationImp, tCalculation: V-CALC-IMP step F); the iteration count
// is the solid's own (its iterator's: OOD-SOLID V-CALC-IMP step E's open item 1).
size_t          SolidCalculation::ProofIterations()  const {return GraphIterations();}   // the run's: the stage's own + the raster pilot's

//====================================================================================================
//  THE OUTCOME DETECTORS (doc/OpenWork.md N1/T3-T4).  Every rule below judges the run against ITS OWN
//  trajectory, never against a constant: the quantities are extensive, so an absolute threshold would
//  be one cell's number wearing a library's clothes.
//====================================================================================================
double RunDiagnostics::OrderPeak() const
{
    double mx=itsSeedOrder;                       // the RAW seed counts: see the header on why both ends mislead
    for (size_t i=0;i<itsOrder.size();i++) mx=std::max(mx, itsOrder[i]);
    return mx;
}
double RunDiagnostics::OrderFinal() const {return itsOrder.empty() ? 0.0 : itsOrder.back();}
bool   RunDiagnostics::HasOrder()   const {return itsHasBasins && OrderPeak() > kOrderFloor;}

// DEAD == below 1% of the high-water mark AND STAYING there.  The "staying" half is what separates a
// collapse from a zero crossing: an order parameter that dips through zero on its way to the other sign
// is not dead, and a single small iterate proves nothing.
size_t RunDiagnostics::OrderDiedAt() const
{
    if (!HasOrder() || itsOrder.empty()) return 0;
    const double dead=kCollapseFraction*OrderPeak();
    size_t died=itsOrder.size();                  // first index from which |order| stays below dead
    while (died>0 && std::fabs(itsOrder[died-1])<=dead) --died;
    return died<itsOrder.size() ? died+1 : 0;     // 1-based STEP number (see the header); 0 == never died
}
bool RunDiagnostics::OrderCollapsed() const {return OrderDiedAt()>0;}

bool   RunDiagnostics::HasHartree()   const {return itsEee.size()>1;}
double RunDiagnostics::HartreeFloor() const
{
    double mn=0.0;
    for (size_t i=0;i<itsEee.size();i++) mn = (i==0) ? itsEee[i] : std::min(mn, itsEee[i]);
    return mn;
}
double RunDiagnostics::HartreePeak() const
{
    double mx=0.0;
    for (size_t i=0;i<itsEee.size();i++) mx=std::max(mx, itsEee[i]);
    return mx;
}
// THE RATIO IS TAKEN AT THE END, NOT AT THE PEAK, and that is the whole design of this detector.  Every
// SCF passes through a transient on its way out of the seed -- MEASURED on the healthy MnO baseline,
// 2026-08-26: Eee runs 14.17, 15.23, 12.51 and then settles at 13.18, so a peak-based ratio would read
// 1.22 on a run that did nothing wrong, and on a slower system it would read far more.  A run that
// overshoots and COMES BACK is a healthy run doing its job.  What the measured collapses have in common
// is not a spike but a LEVEL: they finish high and stay there (13.48 healthy against 29.0 and 35.1),
// because the low-G charge mode is no longer damped and the density has genuinely piled up.  So: where
// the run ENDED, against the lowest it ever managed.
double RunDiagnostics::SloshRatio() const
{
    const double floor=HartreeFloor();
    return (!HasHartree() || floor<=0.0) ? 1.0 : itsEee.back()/floor;
}
// !itsConverged is part of the PREDICATE, not of the caller's discipline (see the header): a converged
// density is stationary, so "it sloshed" is not a thing that can be true of it.
bool RunDiagnostics::ChargeSloshed() const
{return !itsConverged && HasHartree() && SloshRatio() > kSloshFactor;}

std::string RunDiagnostics::Summary() const
{
    std::ostringstream os;
    os<<std::setprecision(4);
    if (HasOrder())
    {
        os<<"order(integrated site moment): seed "<<itsSeedOrder<<" e, peak "<<OrderPeak()
          <<" e, final "<<OrderFinal()<<" e";
        if (const size_t d=OrderDiedAt(); d>0) os<<" -- DIED at step "<<d;
        else                                   os<<" -- SURVIVED";
    }
    else if (itsHasBasins) os<<"order: none to lose (peak "<<OrderPeak()<<" e, below the "
                             <<RunDiagnostics::kOrderFloor<<" e floor)";
    else                   os<<"order: not measurable (the XC quadrature answered no site moments)";
    if (HasHartree())
        os<<"; Eee "<<HartreeFloor()<<" -> "<<itsEee.back()<<" Ha (peak "<<HartreePeak()
          <<", end/floor "<<SloshRatio()<<")";
    return os.str();
}

//---------------------------------------------------------------------------------------------------
//! Mint the outcome from the state the last attempt left behind -- one place, so Converge() and Result()
//! cannot drift apart in what they call a success.
//!
//! THE ORDER OF THE CHECKS IS THE DESIGN.  A collapsed run usually trips more than one of them, and the
//! caller reads exactly one \c why, so the list runs most-mechanistic first: "the Hartree term ran away"
//! tells you WHAT to fix, "it lost the order it imposed" tells you the answer is to a different question,
//! and "it hit the iteration cap" -- the only one of the three that names no mechanism -- is last of the
//! three failures a collapse can trip.  Whichever fires, \c details carries the whole post-mortem, so
//! nothing that was measured is lost to the ranking.
std::optional<SCFFailure> SolidCalculation::MakeFailure() const
{
    if (itsImp->resourceRefusal)
    {   // REFUSED ON RESOURCES: before the first SCF (nothing ran), or mid-pilot (the run converged on the rasters it had; its state and
        // the pilot's record are kept, but the eps the pilot was to deliver is not).
        SCFFailure f;
        f.why       =SCFFailure::Why::ResourceRefused;
        f.iterations=GraphIterations();   // 0 before any SCF
        if (itsImp->converged) f.lastEnergy=Iterator()->GetEnergy().GetTotalEnergy();
        f.details   =itsImp->resourceRefusal->Summary();
        if (itsImp->converged) f.details+="  [the SCF converged on the rasters it had; that state and the pilot's record are kept, NOT SETTLED]";
        f.resource  =itsImp->resourceRefusal;
        return f;
    }
    const RunDiagnostics& d = itsImp->diag;
    auto fail=[&](SCFFailure::Why why, std::string what)
    {
        SCFFailure f;
        f.why        = why;
        f.iterations = GraphIterations();
        f.lastEnergy = Iterator()->GetEnergy().GetTotalEnergy();
        f.details    = std::move(what);
        if (const std::string s=d.Summary(); !s.empty()) f.details += "  [" + s + "]";
        return f;
    };

    // ★ T3 -- THE CHARGE-SLOSH DETECTOR, as a REFINEMENT OF NON-CONVERGENCE.  "Ran out of iterations" is
    // true of every collapse and explains none of them; Eee is the term the low-G charge failure MOVES,
    // so it is what turns the useless half of the story into a mechanism.  Measured 2026-08-25 it ordered
    // four MnO collapses correctly without having been designed for any of them -- INCLUDING the one it
    // must stay silent on (the linear-D-mix arm, whose moment died with Eee unmoved at 13.6: same
    // symptom, different mechanism, and conflating the two is the trap this detector must not fall into).
    // ⚠ ChargeSloshed() is false on a converged run BY CONSTRUCTION: see RunDiagnostics::ChargeSloshed.  A converged
    // density is stationary, so there is nothing sloshing -- while a healthy run that RESTRUCTURES on its
    // way to the answer can raise Eee a long way (Na2: 1.71x, converged and correct).  Confining the
    // detector to runs that already failed means a mistake here costs a LABEL, never a good answer.
    if (!itsImp->converged && !Iterator()->UnphysicalStop().empty())
        return fail(SCFFailure::Why::UnphysicalEnergy, itsImp->statedConditioningFailure.empty() ? Iterator()->UnphysicalStop()
                                                                                                : itsImp->statedConditioningFailure);
    if (!itsImp->converged)
        return d.ChargeSloshed()
             ? fail(SCFFailure::Why::ChargeSlosh,
                    "the Hartree term ran away and the SCF never converged: Eee ended at "
                    +std::to_string(d.SloshRatio())+"x the lowest value this run reached, which is the "
                    "signature of an UNDAMPED low-G charge mode -- the density has piled up, so the last "
                    "iterate's energy is not comparable with a healthy run's")
             : fail(SCFFailure::Why::NotConverged,
                    "the SCF reached its iteration limit with the residual still above tolerance"
                    +LastIterateGates());

    // ★ T2/T4 -- THE POSTCONDITION ON AN IMPOSITION.  Imposing a MAGNETIC (Shubnikov) group asserts that
    // the solution carries that order.  A run that imposes it and then loses the order has not found a
    // worse answer -- it has answered a DIFFERENT QUESTION than it was asked, and its energy is not
    // comparable with the one that was wanted.  So it is a FAILURE, not a diagnostic.
    // Gated three ways so it cannot false-positive: the run must have IMPOSED, the order must have been
    // MEASURABLE (site moments: a Becke mesh's site blocks, or the site partition at a uniform raster's points), and the run must
    // have CARRIED order at some point.  A FREE run that finds m=0 is PHYSICS and is never touched.
    // T4 is the same detector doing the second half of its job: the trajectory rule ("rose, then stayed
    // below 1% of its peak") is what the MnO test used to compute for itself, so a moment that dies
    // MID-RUN is caught even when the final iterate is not the evidence.
    if (itsImp->setup->imposed && d.OrderCollapsed())
        return fail(SCFFailure::Why::OrderLost,
                    "the run IMPOSED a magnetic symmetry and did not keep it: the integrated site moment "
                    "peaked at "+std::to_string(d.OrderPeak())+" e and was dead ( < "
                    +std::to_string(RunDiagnostics::kCollapseFraction)+" of that) from step "
                    +std::to_string(d.OrderDiedAt())+" onward, so this energy answers a different "
                    "question than the one asked");

    return std::nullopt;
}


// THE STAGE'S MIXER (policy StageMixer, qchem.SCFRecipe ResolveStageMixer): a cell's density mixes in G space, beside the accelerator
// type this stage CHOSE (MakeAccelerator's t, kept as stageAccel; never the asked type, which may be Auto).  Refuses what cannot run.
static SCFParams SolidStageMixer(const SCFParams& p, SCFAccelerators::Type chosen)
{
    return ResolveStageMixer(p, /*gSpace: a cell's density*/true, chosen, AutoMixingRecipe(), "a periodic run");
}

// THE ACCELERATOR: the caller's, or the Auto policy's (RunOptions::accelerator).  The stage's mixer is resolved against the type chosen
// here (kept as stageAccel) where the stage ITERATES (RunStage, IterateStage), so the two halves cannot disagree.  NOT here: a stage built
// only to ADOPT a saved state never iterates, and its params' mixer is never run (GPW_Si.Γ_U_LMult_LinearResponseAdoptsTheRealGroundState
// adopts a ground state saved under Auto + pulayDepth onto the restored stage's Ladder).  The deck refuses a cold or carried stage's mixer
// at resolve (deck::Resolve).
std::unique_ptr<SCFAccelerators::SCFAccelerator> SolidCalculation::MakeAccelerator(SCFAccelerators::Type asked, SCFRecipe recipe, const SCFParams& params, SCFStageKind kind)
{
    using T=SCFAccelerators::Type;
    // THE Auto POLICY lives in qchem.SCFRecipe (ChooseAccelerator; doc/SCFRobustnessPlan.md §3, R4.1 as ruled for B5): a cold or
    // carried stage -> Null (an Auto mixer then resolves to Pulay on D), a restored kT = 0 stage -> the Ladder on its GDM rung, a
    // restored smeared or partial-eigensolve stage -> DIIS, the last two beside a linear step whose start is capped at 0.3 (Converge);
    // a NAMED MagneticInsulator / Metal stage -> Null in every column, its restore on K+P from iteration 1 (Q-R ruling (b), 2026-11-13).
    AdmitRecipe(recipe, params.SmearingkT, /*molecule*/false);
    SCFAccelerators::AcceleratorParams ao=itsImp->accOpts;
    const RecipeAccelerator chosen=ChooseAccelerator(recipe, kind, asked, params.SmearingkT, int(itsImp->setup->opts.solid.numBands));
    T t=chosen.type;
    // THE FITTED-POTENTIAL CELL (the periodic A1 fit at xc.rho exact, V-XC-ONE-TERM step 6): H is not dE/dD (pin 32), so what descends E
    // along H refuses.  A STATED GDM / Ladder is refused by name; the Auto policy's choice of one becomes DIIS, and says so.
    {
        const auto& o=itsImp->setup->opts;
        if (o.vxcFit==Hamiltonian::VxcFit::Auxiliary && o.xcRho==Hamiltonian::XCρ::Exact && (t==T::GDM || t==T::Ladder))
        {
            if (asked==T::Auto)
            {
                policy::Report("XCRhoFittedPotentialAccelerator", "the Auto accelerator on the periodic A1 fit at xc.rho exact: DIIS",
                               policy::Verdict::Choose, "the policy chose "+std::string(t==T::GDM ? "GDM" : "the Ladder")+", which descends E "
                               "along H, and on this cell H is the fitted v(rho[D]), not dE/dD (doc/Pins.md pin 32)");
                t=T::DIIS;
            }
            else RefuseGradientConsumers(o.vxcFit, o.xcRho, t==T::GDM ? "GDM" : "Ladder");
        }
    }
    if (chosen.forceGDMRung) ao.ladderStartOnGDM=true;
    // A direct minimiser rotates the occupied block into the WHOLE virtual space, which a partial eigensolve never built.
    if (itsImp->setup->opts.solid.numBands>0 && (t==T::GDM || t==T::Ladder))
        throw std::invalid_argument("solid.numBands > 0 (a partial eigensolve) beside the GDM / Ladder accelerator: a direct minimiser needs "
                                    "every virtual -- To fix this, please state accelerator Null or DIIS, or solid.numBands 0");
    itsImp->stageRecipe     = recipe;
    StandGraph(asked, recipe, params.SmearingkT);   // the stage this graph stands for (CalculationImp::GraphStandsFor): a solid's build reads kT
    itsImp->stageKind       = kind;
    itsImp->stageAskedBy.clear();
    const bool restored     = kind==SCFStageKind::Restored;
    AskAccelerator(asked);
    itsImp->stageAccel      = t;
    itsImp->stageRestored   = restored;
    // The facade sets the context, the accelerator files what it was built with (THE RUN REPORT): one `accelerators` row per
    // accelerator built in this run (a solid rebuilds one per stage), its Ladder rungs one level further in.
    qchem::report::Row built("accelerators");
    return std::unique_ptr<SCFAccelerators::SCFAccelerator>(SCFAccelerators::Factory(t, ao));   // adopted WITH its iterator (AdoptIterator)
}

// ONE STAGE: a FRESH accelerator (a kT change must not carry stale DIIS history across the re-seed) and iterator over the run's one
// Hamiltonian, seeded from \a carried when there is one, with MOM continuation from the iterator it replaces.  Ownership (V-CALC-IMP
// step C): AdoptIterator keeps the previous iterator AND the accelerator it points at alive until the hand-off has read the previous
// iterator's orbitals, then frees the iterator before its accelerator.  (Until step C the new accelerator was adopted first, so the
// previous iterator outlived the accelerator its wave function pointed at.)
void SolidCalculation::BuildStage(const std::string& why, SCFAccelerators::Type accType, SCFRecipe recipe,
                                  std::unique_ptr<qchem::ChargeDensity::cDM_CD> carried, const SCFParams& params, std::optional<bool> restoredExact)
{
    // ★ R2.22: A STAGE NO LONGER REBUILDS THE HAMILTONIAN.  It used to, and NOT for a physics reason --
    // the iterator deleted the one it had been handed, so the facade had no choice but to build another.
    // The Hamiltonian is a pure function of (structure, basis, species, functional, quadratureMesh, vxcFit) and a
    // stage changes none of them; at 15.5 s/call that rebuild was 19% of a threaded MnO run
    // (doc/ParallelAndOraclePlan.md 1.1(b), doc/CleanupCandidates.md R2.22).  The Hamiltonian (Ham()) now simply
    // persists, and the ledger's `setup: hamiltonian ctor` reads [x1] for any schedule length.
    //
    // What a stage DOES rebuild, and why each one is right: the ACCELERATOR (its Pulay/DIIS history is
    // invalid across a re-seed, and the TYPE itself changes -- anneal on Ladder, finish on GDM) and the
    // ITERATOR (whose ctor Inits, so the stage's first Fock is a child of this bucket).  Both are cheap;
    // the residue bucket below measures exactly that and has stayed ~0.36 s of a 121 s run.
    qchem::report::Timed residue("setup: anneal stage rebuild (residue -- accel + iterator + MOM adopt)");
    // R1.3: a stage boundary is a hand-off -- every history (accelerator, mixer) is dropped and rebuilt over the carried D.
    PrintHandOff(0, {"stage "+std::string(AccelName(itsImp->stageAccel)), "fresh stage", why},
                 " [accelerator, mixer and iterator rebuilt over the carried density]");
    // a carried stage may have a new Hamiltonian / kT: not a restore.  A stage FROM THE SEED (no carried D) is a cold one.
    // \a restoredExact: \a carried IS the restored state (EnterStage's restored stage 0), a restore and not a carry, exact or warm as judged.
    assert(!restoredExact || carried);
    auto newAccel=MakeAccelerator(accType, recipe, params, restoredExact ? SCFStageKind::Restored : carried ? SCFStageKind::Carried : SCFStageKind::Cold);
    const bool exactResume=restoredExact && *restoredExact;
    const Imp::GraphStart start = restoredExact ? Imp::GraphStart::Restored : carried ? Imp::GraphStart::Carried : Imp::GraphStart::Seed;

    // MOM continuation across TEMPERATURE: stage 0 self-adopts the seed's own freshly-filled occupied
    // subspace, every later stage adopts the stage before it -- so the CHARACTER the hot stage settled on
    // survives the fresh wavefunction, exactly as the density does.
    const bool mom=itsImp->setup->opts.solid.momFromSeed;
    bool handedOff=false;
    AdoptIterator(std::move(newAccel), [&](ham_t* h, accel_t* a) -> std::unique_ptr<scf_t>
    {
        auto wf=[&]{ return std::unique_ptr<qchem::WaveFunction::tSCFWaveFunction<dcmplx>>(qchem::WaveFunction::Factory(h, BasisView(), itsImp->ec.get(), a, itsImp->setup->densityMaker, Frames())); };
        auto it = carried
            ? std::make_unique<qchem::SCFIterator::SolidSCFIterator>(
                  BasisView(), itsImp->ec.get(), h, a, wf(),
                  itsImp->lat->GetUnitCell(), itsImp->setup->policy.MixRhoM(), itsImp->setup->firstIterateFloor, carried.release(),
                  exactResume ? qchem::SCFIterator::SeedRole::ExactResume : qchem::SCFIterator::SeedRole::WorkingDensity)
            : std::make_unique<qchem::SCFIterator::SolidSCFIterator>(
                  BasisView(), itsImp->ec.get(), h, a, wf(), itsImp->setup->densityMaker,
                  itsImp->lat->GetUnitCell(), itsImp->setup->policy.MixRhoM(), itsImp->setup->firstIterateFloor, itsImp->setup->opts.seed);
        it->SetTraceColumns(SolidTraceColumns());
        return it;
    },
    [&](scf_t& next, const scf_t& prev)   // while the previous iterator (and the accelerator it points at) is still alive
    {
        if (mom) next.AdoptMOMReference(*prev.GetWaveFunction());
        handedOff=true;
    });
    SeededIterator(exactResume);   // a fresh stage is never an exact resume; a restored stage 0 rebuilt from an exact restore is
    itsImp->graphStart = start;   // carried is the iterator's now: its kind was read above
    itsImp->graphStartExact = exactResume;
    if (mom && !handedOff) Iterator()->AdoptMOMReference(*Iterator()->GetWaveFunction());   // stage 0: no iterator before it
    // EVERY stage is observed, not just the first: this iterator is brand new, so the telemetry has to be
    // re-attached or an annealed run goes quiet after stage 0 -- silently, which is the worst kind.  The
    // DETECTORS ride the same hooks, so this is also what keeps the trajectory continuous across a stage
    // boundary (an order that died in stage 1 must not vanish because stage 2 got a fresh iterator).
    AttachProbes();
}

//---------------------------------------------------------------------------------------------------
//! ONE HOOK PAIR, serving the caller's telemetry AND the outcome detectors.
//!
//! The observer FILES what the iteration MEASURED: the integrated site moment rides the EnergyBreakdown
//! (R1.0h), so the detectors read it off the progress record -- no probe, no second sampling -- and the
//! caller's observer is composed behind the facade's own, so attaching telemetry late cannot disarm them.
void SolidCalculation::AttachProbes()
{
    auto userObs = IterationObserver();
    WireIterator([this,userObs](const qchem::SCFIterator::IterationRow& row)
    {
        // The detectors read the observable off the breakdown the iteration produced (R1.0h) -- the same
        // number the trace reported, not a second pull.
        itsImp->diag.itsOrder.push_back(MaxSiteMoment(row.eb.charge.siteMoments, itsImp->diag.itsHasBasins));
        itsImp->diag.itsEee  .push_back(row.eb["Eee"]);
        // A Null accelerator computes NO [F,D]: its cell carries 0 (the trace hides it by tag), which
        // must not read as a MEASURED zero eigenvalue noise (found 2026-09-27, the NiO R0 gate) -- NaN instead.
        itsImp->lastCommutator = itsImp->stageAccel==SCFAccelerators::Type::Null
                               ? std::numeric_limits<double>::quiet_NaN() : row.ValueOf("[F,D]");
        itsImp->lastDensityChange = row.ValueOf("Δρ");
        KeepLastRow(row);   // the base keeps the last iterate (V-FACADE-HOIST): a run that misses its gates says by how much
        if (const auto& r=row.eb.charge.samplingOverTau; r)   // the rho-tilde sampler's audit (the samp/τ column)
        {
            itsImp->samplingScfWorst=std::max(itsImp->samplingScfWorst, *r);
            if (*r>1.0 && itsImp->samplingScfFirstOver==0) itsImp->samplingScfFirstOver=row.iteration;
        }
        if (userObs) userObs(row);
    });   // the base wires run control too (qchem.RunControl): stop / save / threads at each iteration's end
}

void SolidCalculation::EnterStage(const SCFStage& stage, size_t index)
{
    // THE STANDING-GRAPH RULE (CalculationImp::StandOrRebuild, every kind): the graph Prepare (or the last rebuild) stood up runs stage 0
    // only when it was built for exactly this stage -- its accelerator, recipe and kT; otherwise it is rebuilt from its start
    // (RebuildFromGraphStart).  A later stage, or a stage 0 after the graph iterated, starts from the density reached.
    if (index==0 && StandOrRebuild(stage)) return;
    BuildStage("schedule stage "+std::to_string(index), stage.accelerator, stage.recipe, ReleaseStageDensity(), stage.params);
}

// A STAGE 0 THE STANDING GRAPH WAS NOT BUILT FOR (CalculationImp::StandOrRebuild): nothing has iterated, so it starts over from the graph's
// START on the stage's own settings.  A RESTORED start (here: PrepareRestart on a DIIS setup, then a first stage on the Ladder) restores the
// same state again, exact as it was judged, with the restore's start rule (a Ladder on its GDM rung at kT 0, PrepareRestartAs); it used to
// start from the seed (OpenWork §3H "A solid's restored first stage on another accelerator re-seeds", closed by this).  A SEED start builds
// from the seed again.  A CARRIED start has nothing to return to (its density is its iterator's): no door asks that today, so it throws.
void SolidCalculation::RebuildFromGraphStart(const SCFStage& stage)
{
    switch (itsImp->graphStart)
    {
        case Imp::GraphStart::Seed:
            BuildStage("schedule stage 0: from the seed, on the stage's own settings", stage.accelerator, stage.recipe, nullptr, stage.params);
            return;
        case Imp::GraphStart::Restored:
        {
            const bool exact=itsImp->graphStartExact;
            auto cd=RestoreDensity(*itsImp->restoredD, *BasisView(), itsImp->setup->Polarized() ? SpinGroup::Polarized : SpinGroup::UnPolarized,
                                   itsImp->setup->densityMaker);
            if (!cd) throw std::logic_error("SolidCalculation::RebuildFromGraphStart: the restored state no longer restores onto this run's basis: "+cd.Error().details);
            itsImp->accOpts.ladderStartOnGDM = stage.params.SmearingkT==0.0;
            BuildStage("schedule stage 0: the restored state again, on the stage's own settings", stage.accelerator, stage.recipe,
                       cd.TakeValue(), stage.params, exact);
            itsImp->accOpts.ladderStartOnGDM = itsImp->setup->accParams.ladderStartOnGDM;
            return;
        }
        case Imp::GraphStart::Carried:
            throw std::logic_error("SolidCalculation::RebuildFromGraphStart: a graph built over a CARRIED density was asked to run a stage it was not "
                                   "built for before it iterated: there is no start to return to (its density is its iterator's)");
    }
}

void SolidCalculation::LeaveStage(size_t index, size_t count, const SCFParams& params)
{
    EmitStageSummary(Tag(), index, count, params.SmearingkT, itsImp->converged, Iterator()->GetIterationCount(),
                     Iterator()->GetEnergy());
}

void SolidCalculation::FinishSchedule(const SCFParams& last)
{
    if (!itsImp->setup->rastersResolved && !itsImp->rastersSettled) CalibrateRasters(last);   // C2 step 3: the pilot, after the FINAL stage
}

namespace {
//! \brief THE PER-BAND +U SLOT WEIGHTS (QCHEM_DIAGNOSTICS=u_bands[=N], 2026-10-24): for the N bands either side of each spin
//! channel's frontier, each band's weight \f$w=\ell^\dagger P_{\rm slot}\ell\f$ on every U slot of every Hubbard manifold,
//! \f$\ell=\langle w_\mu|\psi\rangle\f$ through the +U term's OWN projectors (HubbardChannels) -- the comparison with QE's
//! projwfc.x on ortho-atomic projectors (doc/Records/HubbardUHistory.md, β-MnO₂ 2026-10-24: does our U'd band carry the
//! projector weight QE's does?).  Summed over the sites of one (element, l, slot): one column per such triple, so a band reads
//! "how much O-p-normal / Mn-d is it".  A manifold the term has no symmetry for is one column (its total).  Energies in eV
//! from the channel's LUMO (the lowest level less than half full).  Print only: no state, no return value.
void ReportBandSlotWeights(const std::string& label, const qchem::WaveFunction::cWaveFunction& wf,
                           const qchem::Hamiltonian::HubbardChannels& hub, const Structure& st, int nEach)
{
    const double eV=27.211386245988;
    std::vector<std::string> el; st.ForEachSite([&](int Z, const rvec3_t&, bool){ el.push_back(thePeriodicTable().GetSymbol(Z)); });
    const auto chans=hub.Channels();
    const char* lname="spdfgh";
    // Column per (element, l, slot label); remember which manifold slot feeds which column.
    std::vector<std::string> cols;
    std::vector<std::vector<std::pair<size_t,const rmat_t*>>> feeds(chans.size());   // per manifold: (column, slot projector | null = total)
    std::vector<qchem::Hamiltonian::HubbardSlots> slots(chans.size());
    auto col=[&](const std::string& k){ auto it=std::find(cols.begin(),cols.end(),k); if (it!=cols.end()) return size_t(it-cols.begin()); cols.push_back(k); return cols.size()-1; };
    for (size_t M=0;M<chans.size();M++)
    {
        slots[M]=hub.SlotProjectors(M);
        const std::string base=el.at(chans[M].site)+" "+std::string(1,lname[chans[M].l]);
        if (slots[M].slots.empty()) feeds[M].push_back({col(base),nullptr});
        else for (const auto& sl : slots[M].slots) feeds[M].push_back({col(base+" "+sl.label),&sl.P});
    }
    struct Band { double e, occ; std::vector<double> w; };
    std::map<int,std::vector<Band>> bySpin;            // Spin as int: None folds into one channel list
    std::map<int,double> cap;
    auto walk=[&]<class U>(const qchem::Orbitals::TOrbitals<U>& os, const qchem::Irrep& ir)
    {
        const auto* blk=dynamic_cast<const qchem::BasisSet::Orbital_DFT_IBS<U,dcmplx>*>(os.GetBasisSet());
        if (!blk) throw std::logic_error("ReportBandSlotWeights: an orbital block that is not an Orbital_DFT_IBS");
        std::vector<const qchem::Orbitals::TOrbital<U>*> all;
        for (const auto* o : os.template Iterate<qchem::Orbitals::TOrbital<U>>()) all.push_back(o);
        if (all.empty()) return;
        mat_t<U> C(blk->GetNumFunctions(), all.size());
        for (size_t i=0;i<all.size();i++) { const vec_t<U>& c=all[i]->GetCoeff(); for (size_t a=0;a<c.size();a++) C(a,i)=c[a]; }
        const auto amp=hub.ProjectorAmplitudes(*blk, C);
        const int s=int(ir.ms);
        cap[s] = ir.ms==qchem::Spin::None ? 2.0 : 1.0;
        for (size_t i=0;i<all.size();i++)
        {
            Band b{all[i]->GetEigenEnergy(), all[i]->GetOccupation(), std::vector<double>(cols.size(),0.0)};
            for (size_t M=0;M<amp.size();M++)
                for (const auto& [c,P] : feeds[M])
                {
                    double w=0.0;
                    const size_t m=amp[M].rows();
                    if (!P) for (size_t a=0;a<m;a++) w+=std::norm(amp[M](a,i));
                    else    for (size_t a=0;a<m;a++) for (size_t b2=0;b2<m;b2++) w+=std::real(blazem::conjs(amp[M](a,i))*(*P)(a,b2)*amp[M](b2,i));
                    b.w[c]+=w;
                }
            bySpin[s].push_back(std::move(b));
        }
    };
    for (const auto& [ir, blockOrbitals] : wf.OrbitalBlocks())
    {
        const qchem::Orbitals::Orbitals* os=&blockOrbitals;
        if (const auto* c=dynamic_cast<const qchem::Orbitals::TOrbitals<dcmplx>*>(os)) walk(*c, ir);
        else if (const auto* r=dynamic_cast<const qchem::Orbitals::TOrbitals<double>*>(os)) walk(*r, ir);
        else throw std::logic_error("ReportBandSlotWeights: an orbital set of unknown scalar");
    }
    const std::streamsize prec0=std::cout.precision();
    report::FormatGuard keepFormat(std::cout);   // exact restore on every exit (prec0 alone missed the flags and the early returns)
    for (auto& [s,bands] : bySpin)
    {
        std::sort(bands.begin(), bands.end(), [](const Band& a, const Band& b){ return a.e<b.e; });
        size_t lumo=0; while (lumo<bands.size() && bands[lumo].occ>0.5*cap[s]) lumo++;
        if (lumo==bands.size()) continue;
        const double ref=bands[lumo].e;
        const char* sn = s==int(qchem::Spin::Up) ? "up" : s==int(qchem::Spin::Down) ? "down" : "both";
        std::cout<<"["<<label<<" u_bands] spin "<<sn<<": eV from the LUMO, occupation, weight on each +U slot (summed over sites)\n   e(eV)    occ";
        for (const auto& c : cols) std::cout<<" | "<<c;
        std::cout<<"\n";
        const size_t from = lumo>size_t(nEach) ? lumo-nEach : 0, to=std::min(bands.size(), lumo+size_t(nEach));
        for (size_t i=from;i<to;i++)
        {
            std::cout<<std::fixed<<std::setprecision(3)<<std::setw(8)<<(bands[i].e-ref)*eV<<std::setw(7)<<bands[i].occ;
            for (size_t c=0;c<cols.size();c++) std::cout<<" | "<<std::setw(std::max<int>(5,int(cols[c].size())))<<bands[i].w[c];
            std::cout<<(i+1==lumo ? "   <- HOMO" : i==lumo ? "   <- LUMO" : "")<<"\n";
        }
        std::cout<<std::defaultfloat<<std::setprecision(prec0)<<std::flush;
    }
}
} // namespace

const Setup& SolidCalculation::GetSetup() const {return *itsImp->setup;}

namespace { std::string RasterName(const BasisSet::Gaussian::GPWTolerances& t); }   // below, beside the grid audit
bool SolidCalculation::RunStage(const SCFParams& params)
{
    assert(Iterator());
    // THE AUDIT RSS POLICY, BEFORE THE FIRST SCF (OpenWork (e), ruled 2026-11-07): a run that will pilot builds two references at its
    // converged D.  Their sizes are known now, so a pilot that cannot fit is refused before any iteration is spent on it.  Prepare ran it
    // already (BuildFirstStage: a BuildRefusal); this is the check for the doors that build without Prepare (a restart, a geometry point).
    if (!itsImp->pilotPreflightDone)
    {
        itsImp->pilotPreflightDone=true;
        if (auto r=PilotPreflight(/*runTablesHeld*/true)) itsImp->resourceRefusal=std::move(r);
    }
    if (itsImp->resourceRefusal) return false;
    // THE RESTORED STAGE'S STEP (the Auto policy, MakeAccelerator): an Auto accelerator on a restored density pairs with a LINEAR
    // mixer, and a converged density wants a restart's step, not the ground state's (relax 1.0 diverged a restart, Si Γ 2026-09-29).
    // THE RECIPE'S KNOBS (qchem.SCFRecipe): a named regime fills its mixer on a cold or carried stage, a stated knob wins (a deviation).
    RecipeKnobs knobs=FillRecipeKnobs(itsImp->stageRecipe, itsImp->stageKind, params);
    itsImp->stageDeviations=std::move(knobs.deviations);
    const SCFParams own=CapRestoredStep(itsImp->stageKind, AskedAccelerator(), knobs.params,
                                        SolidStageMixer(knobs.params, itsImp->stageAccel).Mixer==SCFParams::Mixing::Linear);
    itsImp->stoppedStageIterations=0;
    (void)IterateStage(own);
    // POLICY RestoredOffDirectMinManifold (OpenWork 3A [G2][G7]; user ruling 2026-12-16, "(A) go with the cold recipe.  Follow the data.";
    // controller: correct only at the next SCF boundary).  A restored kT = 0 density whose fill left GDM's integer-occupation manifold (a shared
    // partly filled degenerate level) cannot use GDM's warm start: the Ladder retreats to DIIS, which beside a linear step limit-cycled or
    // crawled.  No reading at stage entry sees it -- LiCoO2's saved D and its first fill on the raised rasters are both integer; the shared
    // level appears in iteration 2's Fock -- so the stage's watch (IterateStage) ENDS the stage at that boundary, and a NEW stage starts here
    // on the COLD recipe (accelerator Null, the Auto mixer's Pulay on D) from the stopped stage's density.  MEASURED (lane S 2026-12-16):
    // LiCoO2 PBE k222's eps 1e-3 pilot round-1 restore, the Ladder not converged at 80, the cold recipe 47; the raster pilot's restored rounds
    // on GPW_SiBox Γ and GPW_Al Γ (Unfolded 56 -> 44, Finite 41 -> 35, Al 92 -> 59 iterations in all; the energies unmoved).
    if (itsImp->retreatStopAt)
    {
        const size_t n=*itsImp->retreatStopAt;
        itsImp->retreatStopAt.reset();
        itsImp->stoppedStageIterations+=Iterator()->GetIterationCount();
        const std::string health="the restored kT = 0 stage STOPPED at the end of iteration "+std::to_string(n)+": its Ladder retreated off "
                                 "GDM (the fill shares a partly filled degenerate level, outside GDM's integer-occupation manifold)";
        std::cout<<"["<<Tag()<<"] "<<health<<std::endl;
        {
            qchem::report::Scope stopped("restoredStageStopped");   // the stopped stage's HEALTH, beside its scf record
            qchem::report::Set("iteration", (long)n);
            qchem::report::Set("why", health);
        }
        policy::Report("RestoredOffDirectMinManifold",
                       "a NEW stage on the COLD recipe (accelerator Null, Pulay on D) from the stopped stage's density, not the Ladder",
                       policy::Verdict::Choose,
                       "the restored density left GDM's integer-occupation manifold at iteration "+std::to_string(n)+", so GDM's warm start "
                       "cannot use it: the Ladder retreated to DIIS, which limit-cycled or crawled beside a linear step (LiCoO2 PBE k222: not "
                       "converged at 80; the cold recipe 47)");
        RecipeKnobs cold=FillRecipeKnobs(itsImp->stageRecipe, SCFStageKind::Carried, params);   // the cold recipe: Null + the Auto mixer
        cold.params.NMaxIter = params.NMaxIter>n ? params.NMaxIter-n : 1;   // the run's NMaxIter holds over both stages
        BuildStage("policy RestoredOffDirectMinManifold: the restored stage left GDM's manifold at iteration "+std::to_string(n),
                   SCFAccelerators::Type::Null, itsImp->stageRecipe, ReleaseStageDensity(), cold.params);
        itsImp->stageAskedBy="policy RestoredOffDirectMinManifold (the restored stage left GDM's integer-occupation manifold)";
        itsImp->stageDeviations=std::move(cold.deviations);
        (void)IterateStage(cold.params);
    }
    // THE PILOT'S START, CONDITIONING-AWARE (2026-11-01, beta-MnO2 on a dense-d basis, lambda_min(S) 6.75e-7).  An unresolved run starts on
    // the ball's own rasters (cheap; the pilot raises what the converged D shows it needs) -- but the orthonormal frame amplifies a
    // matrix-element error by up to 1/lambda_min, and there a cheap start's alias (x 8: e^-8 = 3e-4) wrecked the first diagonalization
    // (+4.19e4 Ha) before the pilot ever ran.  Measured: x 11 (alias 1.5e-5) and above gave the healthy first iterate.  So a pilot run
    // whose first iterate was REFUSED (UnphysicalStop) is rebuilt ONCE on rasters whose alias e^-x does not exceed lambda_min
    // (x = ln(1/lambda_min), never below what it had) and run again; the pilot then audits as always.  Only a refused run pays: every
    // healthy start is untouched.  A STATED raster (accuracy 0) is the user's and keeps its refusal.
    // A STATED RASTER, JUDGED ON FAILURE (policy ConditioningVerdict; user ruling 2026-12-17, "(A) on failure"): rasters the user stated
    // (accuracy 0) keep their refusal, which becomes the conditioning verdict's -- the alias pair at the refused iterate's D against x + 5 and
    // x + 10 (V_loc long + Hartree), naming lambda_min, the shifts, the predicted x and the keys.  A stated run that converges is never judged.
    if (!itsImp->converged && !Iterator()->UnphysicalStop().empty() && !itsImp->setup->planeWave && itsImp->setup->rastersResolved)
    {
        const BasisSet::Gaussian::RasterExponents had=itsImp->ladder->DeliveredRasterExponents();
        const double x=std::max(had.density, had.vlocLong);
        auto at=[&](double dx)
        {
            BasisSet::Gaussian::GPWTolerances t=itsImp->setup->opts.solid.tolerances;
            t.rasterX=std::max(t.rasterX, x+dx); t.vlocRasterX=std::max(t.vlocRasterX, x+dx);
            const GridAuditResult A=CompareAtFixedD("conditioningVerdict", MakeFixedDPoint(), t, rvec3_t(0,0,0), RasterName(t));
            policy::NearNullReading r;
            for (const auto& row : A.nearNull)
            {
                double v=0.0;
                for (size_t k=0;k<row.byTerm.size() && k<A.terms.size();k++)
                    if (A.terms[k].entries=="Eee" || A.terms[k].label.find("LONG-range")!=std::string::npos) v+=row.byTerm[k];
                if (std::fabs(v)>r.maxShift) { r.maxShift=std::fabs(v); r.lambda=row.lambda; r.weyl=row.weyl; r.where="spin "+row.spin+", block "+std::to_string(row.block); }
            }
            return r;
        };
        const policy::NearNullReading r5=at(5.0), r10=at(10.0);
        const SCFIterator::IterationRow* last=LastRow();
        const double gap=last ? last->ValueOf("gap") : 0.0;
        const double g = gap>0.0 && gap<1e10 ? gap : 0.0;
        const bool smeared=own.SmearingkT>0.0 && g<own.SmearingkT;   // the width stands in only where the gap closes (a metal)
        itsImp->statedConditioningFailure=policy::JudgeStatedRasterOnFailure(r5, r10, x, smeared ? own.SmearingkT : g, smeared,
                                                                            BasisSet::MinOverlapEigenvalue(*BasisView()), Iterator()->UnphysicalStop());
    }
    if (!itsImp->converged && !Iterator()->UnphysicalStop().empty() && !itsImp->setup->planeWave
        && !itsImp->setup->rastersResolved && !itsImp->rastersSettled && !itsImp->startRaisedForConditioning)
    {
        namespace L3 = BasisSet::Lattice;
        const double lmin=BasisSet::MinOverlapEigenvalue(*BasisView());
        const BasisSet::Gaussian::RasterExponents had=itsImp->ladder->DeliveredRasterExponents();
        const double x=std::max({lmin>0.0 ? std::log(1.0/lmin) : 0.0, had.density, had.vlocLong, had.xcL0});
        BasisSet::Gaussian::GPWTolerances t=itsImp->setup->opts.solid.tolerances;
        t.rasterX=std::max(t.rasterX,x); t.vlocRasterX=std::max(t.vlocRasterX,x); t.xcRasterX=std::max(t.xcRasterX,x);
        { report::FormatGuard keep(std::cout);
        std::cout<<"["<<Tag()<<" raster pilot] the first iterate was REFUSED on the ball's own rasters (x density "
                 <<had.density<<"), and the overlap's smallest eigenvalue is "<<std::scientific<<std::setprecision(3)<<lmin<<std::defaultfloat
                 <<": restarting from the seed on rasters whose alias e^-x does not exceed it, x = "<<std::setprecision(4)<<x<<std::endl; }
        itsImp->startRaisedForConditioning=true;
        auto sized=itsImp->setup->Regridded({.tolerances=t, .source=SolidSetup::RasterSource::Conditioning,
                                             .why="the first iterate was refused on the ball's own rasters: rasters whose alias does not exceed lambda_min"});
        const Lattice_3D lat=*itsImp->lat;
        const auto mol=itsImp->mol;
        const SCFAccelerators::Type asked=AskedAccelerator();
        TearDownGraph(); itsImp->hubbardHandle.reset(); itsImp->ec.reset();
        AdoptBasis(nullptr);
        itsImp->RetireXCPoints();   // the point sets no build used this round (a climbed-away mesh, its old rungs) are freed now
        BuildPoint(std::move(sized), lat, mol);
        BuildRun(nullptr, own, asked, itsImp->stageRecipe, /*restored*/false, /*exactResume*/false);
        (void)IterateStage(own);
    }
    if (itsImp->resumedFrom)   // an EXACT RESUME's first convergence: judged against the energy the state was saved at
    {
        const double E=Iterator()->GetEnergy().GetTotalEnergy();
        report::FormatGuard keep(std::cout);
        std::cout << "["<<Tag()<<" restart] resumed E="<<std::setprecision(10)<<E<<" vs saved "<<*itsImp->resumedFrom
                  << "  dE="<<std::setprecision(3)<<E-*itsImp->resumedFrom<<" after "<<Iterator()->GetIterationCount()<<" iterations"<<std::endl;
        itsImp->resumedFrom.reset();
    }
    return true;
}

Outcome<SolidCalculation::Converged, SCFFailure> SolidCalculation::IterateStage(const SCFParams& asked)
{
    // THE DEGENERATE-LEVEL RULE (D-DEGEN-FILL, user 2026-11-08): a stated rule passes; Auto is THIS facade's policy -- Shared, the
    // kT -> 0 limit of the Fermi fill every periodic DFT run here approximates -- reported once per calculation.
    const SCFParams params=ResolveDegenerateLevelFill(asked, SCFParams::DegenerateLevelFill::Shared,
        "a periodic DFT run: a partly filled degenerate level (a band touching at a high-symmetry k) takes the kT -> 0 Fermi limit, so "
        "its density does not depend on the eigensolver's rotation inside the level", !itsImp->degenerateRuleReported,
        // A GDM stage (user 2026-11-08: guide the user; GDM works only on integer occupations): the fallback is the stage's own mixer.
        DegenerateFillContext{.directMin = itsImp->stageAccel==SCFAccelerators::Type::GDM,
                              .fallback  = DescribeDeclinedFallback(SolidStageMixer(asked, itsImp->stageAccel))});
    itsImp->degenerateRuleReported=true;
    // ★ THE CONVERGE RESIDUE (doc/ParallelAndOraclePlan.md 1.1(a)).  The work AFTER Iterate returns is not
    // bookkeeping: MakeChargeDensity() builds a fresh composite density and GetSpinDensity() rasters BOTH
    // spin channels, once per stage -- and an annealed run has a stage per schedule entry.
    qchem::report::Timed residue("scf: converge (residue -- final density + m(r) extraction)");
    ++itsImp->dGeneration;   // this stage moves D: no earlier audit measured the D it ends on
    // The banner, the recipe and the iterate share ONE resolve: the stage's mixer (policy StageMixer), never Auto past here.
    const SCFParams resolved=SolidStageMixer(params, itsImp->stageAccel);
    EmitSCFBanner(Tag(), resolved, itsImp->setup->policy.XCFromDM(), itsImp->stageAccel, params.Mixer==SCFParams::Mixing::Auto,
                  AskedAccelerator()==SCFAccelerators::Type::Auto);
    {   // ONE HEADER, EVERY FACADE (D-REPORT-TREE-REVIEW B5): model, pol, nElectrons, as the atom and the molecule file them.
        qchem::report::Section scf("scf");
        ReportSCFRecipe(resolved, AccelName(itsImp->stageAccel),
                        qchem::report::json{{"model", qchem::Hamiltonian::Name(*itsImp->setup->opts.model)},
                                            {"pol", itsImp->setup->Polarized() ? "P" : "U"}, {"nElectrons", itsImp->setup->Ne}});
    }
    ReportRecipe(Tag(), itsImp->stageRecipe, itsImp->stageKind, AskedAccelerator(), itsImp->stageAccel,
                 resolved, itsImp->stageDeviations, itsImp->stageAskedBy);   // the policy that chose them, and why (its `policy` row)   // the run report's "what recipe am I running" header, as every facade files it
    itsImp->lastOccupation = OccupationOf(params);
    RecordSmearing(params.SmearingFunction());
    itsImp->lastRecipe = std::string("accel=")+AccelName(itsImp->stageAccel)+" kT="+std::to_string(params.SmearingkT)
                       + " MOM="+(params.UseMOM?"on":"off")+" KerkerG0="+std::to_string(resolved.KerkerG0)
                       + " PulayDepth="+std::to_string(resolved.PulayDepth)+" NMaxIter="+std::to_string(params.NMaxIter);
    itsImp->samplingScfWorst=0.0; itsImp->samplingScfFirstOver=0;
    // POLICY RestoredOffDirectMinManifold's WATCH (OpenWork 3A [G2][G7]): a restored kT = 0 stage on the Ladder ends at the boundary of the
    // iteration whose Ladder retreated off GDM for the manifold reason (the accelerator's read-only fact), and RunStage starts a NEW stage
    // on the cold recipe.  Nothing is swapped inside Iterate: the stop is the run-control hook's (composed, so run control keeps working).
    itsImp->retreatStopAt.reset();
    if (itsImp->stageRestored && params.SmearingkT==0.0 && itsImp->stageAccel==SCFAccelerators::Type::Ladder)
    {
        const SCFAccelerators::SCFAccelerator* acc=Accelerator();
        Iterator()->SetBoundaryHook([this, acc, runControl=RunControlHook()](size_t iteration) -> bool
        {
            if (runControl(iteration)) return true;
            if (!acc->RetreatedOffDirectMin()) return false;
            itsImp->retreatStopAt=iteration;
            return true;
        });
    }
    Iterator()->Iterate(ExactResumeMixing(params, resolved));   // the exact-resume Pulay policy (here: only the kind holds these params)
    CountStageIterations(Iterator()->GetIterationCount());   // the stage's own (IterateGraph's twin); CalibrateRasters adds the pilot's
    qchem::report::Phase finalPhase("final");   // the residue AFTER the loop (opened here, not above: the loop's own phases are not "final")
    policy::ReportGDMEnergyFloor(Iterator()->EnergyFloor());   // the line search's energy-floor switch, if this stage reached it
    ReportStageSymmetryHealth();   // a degenerate level split by integers (warn + advise), and a flat-direction stop
    DropStandingGraph();   // it iterated: a schedule's stage 0 no longer finds this graph standing
    if (itsImp->samplingScfWorst>1.0)   // never silent: reported here, acted on (once) at the next SCF boundary
    {
        std::cout<<"["<<Tag()<<" XC sampling] OVER TARGET in this SCF: worst delivered "<<itsImp->samplingScfWorst
                 <<" x tau, first at iteration "<<itsImp->samplingScfFirstOver
                 <<(itsImp->samplingTightened ? " (tau was already tightened once: not again)" : " (the next Hamiltonian build tightens tau once)")
                 <<std::endl;
        qchem::report::Scope here("xcSamplingOverTarget");
        qchem::report::Set("worstDeliveredOverTau", itsImp->samplingScfWorst);
        qchem::report::Set("firstIteration", itsImp->samplingScfFirstOver);
        qchem::report::Set("alreadyTightened", itsImp->samplingTightened);
        if (!itsImp->samplingTightened) itsImp->samplingPending=itsImp->samplingScfWorst;
    }
    itsImp->converged = Iterator()->Converged();
    itsImp->diag.itsConverged = itsImp->converged;
    // Take the density OUT of the wave function: it stays valid after the iterator's state moves on
    // because its basis block is `bs`, which this object owns and outlives it.
    // m(r) beside it: the wave function's under the POLARIZED subgroup, the zero field under imposed SU(2) (V1.37: the subgroup is a
    // property of the run, asked of the wave function).  Both kept per STAGE, so an earlier stage's never survives.
    const auto* wf = Iterator()->GetWaveFunction();
    KeepStageDensity(*wf, "SolidCalculation");
    itsImp->charge = StageDensity()->GetTotalCharge();
    const bool polarizedRun = wf->GetSpinGroup()==SpinGroup::Polarized;
    ReportResult(Tag(), itsImp->converged, Iterator()->GetIterationCount(), itsImp->charge, Iterator()->GetEnergy(), LastRow());
    ReportBasisUsage();   // scf.basisUsage: usage + its history (CleanCode D-EMITAT-LOOP)
    {
        const qchem::EnergyBreakdown& E=Iterator()->GetEnergy();
        const std::streamsize prec0=std::cout.precision();
        report::FormatGuard keepFormat(std::cout);   // exact restore on every exit (prec0 alone missed the flags and the early returns)
        // THE INTEGRATED SITE MOMENTS, a standard part of a polarized result (D-ENV step 3, user 2026-10-03: promoted from
        // the QCHEM_SITE_MOMENTS diagnostic).  An INTEGRATED observable -- the Becke-partitioned integral of w(rho_up -
        // rho_dn) per site -- never a point sample (doc/ feedback_integrated_observables).  A polarized run on an
        // atom-centred mesh that has NO site blocks is a DEFECT and is said so; on a uniform mesh the partition does not
        // exist, which is a configuration, said once.
        // A REFUSED first iterate (UnphysicalStop) has a broken Hamiltonian, so its moments are not a measurement: say so instead
        // of printing them (NiO on an untrimmed basis read exactly 0.0000 per site there, a number that reads like a lost order).
        if (polarizedRun && !Iterator()->UnphysicalStop().empty())
            std::cout<<"["<<Tag()<<"] site moments: not measured -- the first iterate was REFUSED (its "
                       "Hamiltonian is broken), so its density is no observable"<<std::endl;
        else if (polarizedRun)
        {
            const rvec_t& mu=E.charge.siteMoments;
            double absSum=0.0, net=0.0; for (size_t a=0;a<mu.size();a++) { absSum+=std::fabs(mu[a]); net+=mu[a]; }
            if (mu.size()>0 && absSum>=1e-8)
            {
                std::cout<<"["<<Tag()<<"] site moments (Becke-partitioned Integral w (rho_up-rho_dn) d3r) [e]:";
                for (size_t a=0;a<mu.size();a++) std::cout<<"  "<<a<<":"<<std::showpos<<std::fixed<<std::setprecision(4)<<mu[a]<<std::noshowpos;
                std::cout<<"   net="<<std::showpos<<net<<std::noshowpos<<std::defaultfloat<<std::setprecision(prec0)<<std::endl;
            }
            else if (mu.size()==0)
                std::cout<<"["<<Tag()<<"] site moments: UNAVAILABLE -- the XC quadrature answered no site partition (every route has one since "
                           "2026-11-28: the atom-centred mesh's site blocks, or the structure's partition at the raster's points): a DEFECT, not a "
                           "configuration"<<std::endl;
        }
    }
    if (auto v=qchem::Diagnostics::Value("u_bands"))
        if (const auto* hub=itsImp->HubbardChannelsOrNull())
        {
            const int n=std::atoi(v->c_str());
            ReportBandSlotWeights(Tag(), *Iterator()->GetWaveFunction(), *hub, *itsImp->st, n>1 ? n : 8);
        }
    // (THE CHECKPOINT is the base's step, after RunStage: tCalculation::ConvergeStage.)
    return Result();
}

//====================================================================================================
//  SAVED STATES (CK-1; the layout, the fingerprint classes and the reasons are in qchem.SolidState)
//====================================================================================================
StateFingerprint SolidCalculation::Fingerprint(const Smearing& smearing) const
{
    StateRecord r;
    RecordState(r, smearing);
    return r.fp;
}

void SolidCalculation::RecordState(StateRecord& r, std::optional<Smearing> smearing) const
{
    Calculation::RecordState(r, smearing);   // the shared keys and the blocks (StateBlocks)
    const auto& o=itsImp->setup->opts;
    std::ostringstream xc;
    xc<<MeshName(itsImp->setup->quadratureMesh.cellKind);
    if (itsImp->setup->quadratureMesh.cellKind==qcMesh::UnitCellKind::Becke) xc<<" nR="<<itsImp->setup->quadratureMesh.nRadial<<" L="<<itsImp->setup->quadratureMesh.angularDegree;
    else                                                      xc<<" eCut="<<itsImp->setup->quadratureMesh.eCut;
    // A free run on the PLAIN mesh (quadratureMeshSymmetric=false, what a SolidSession needs) quadratures on different points: name it, so a
    // restart across the choice says the quadrature changed.  Only then -- every state written before the option keeps its string.
    if (!itsImp->setup->imposed && !itsImp->setup->planeWave && !o.solid.quadratureMeshSymmetric.value()) xc<<" plain";
    RunIdentity id{.species=itsImp->setup->pp->Species(*itsImp->st), .ppSet=itsImp->setup->pp->Name(),
                         .hubbard=itsImp->hubbard, .densityEcut=o.solid.densityEcut, .cutoffFactor=o.solid.cutoffFactor.value(),
                         .quadratureMesh=xc.str(), .ortho=int(*o.ortho), .orthoTol=o.orthoTol,
                         .orbitalBasis=itsImp->setup->planeWave ? "planeWave" : "gaussian", .planeWaveEcut=o.solid.planeWaveEcut};
    // The numerics that move the ground state (OpenWork §3 "A restart's fingerprint is incomplete" gap 2).  The fit is the one the
    // Hamiltonian RESOLVES (Ham_PW_DFT: Auto -> Delta on a Becke mesh, else the plane-wave fit).
    const bool becke=itsImp->setup->quadratureMesh.cellKind==qcMesh::UnitCellKind::Becke;
    id.vxcFit= o.vxcFit==Hamiltonian::VxcFit::Delta || (o.vxcFit==Hamiltonian::VxcFit::Auto && becke) ? "Delta" : "PlaneWave";
    if (becke) id.beckeEps=itsImp->setup->quadratureMesh.beckeEps;
    if (!itsImp->setup->planeWave)
    {
        const auto& t=o.solid.tolerances;
        {   // the raster demands (C2 step 3): what the run sampled on; every demand 0 is the ball's own rasters
            std::ostringstream r; r<<std::setprecision(6)<<"x="<<t.rasterX<<","<<t.vlocRasterX<<","<<t.xcRasterX;
            id.raster = t.rasterX==0.0 && t.vlocRasterX==0.0 && t.xcRasterX==0.0 ? std::string(BallRastersLabel) : r.str();
        }
        id.ladderFactor=o.solid.ladderFactor;
        id.gpwTolerances={{"vlocEps",{t.vlocEps}}, {"localPPRelCutoff",{t.localPPRelCutoff}}, {"relFieldSharp",{t.relFieldSharp}},
                          {"screenEps",{t.screenEps}}, {"fieldSharp",{t.fieldSharp}}, {"relCutoff",{t.relCutoff}},
                          {"densityEps",{t.densityEps}}, {"mgridEcuts",t.mgridEcuts}, {"rungGateC",{t.rungGateC}}, {"relCutoffSafety",{t.relCutoffSafety}}, {"pairRoutingEps",{BasisSet::Gaussian::PairRoutingEps(t)}},   // the value the pairs are ROUTED at (0 reads the calibration)
                          {"rasterX",{t.rasterX}}, {"vlocRasterX",{t.vlocRasterX}}, {"xcRasterX",{t.xcRasterX}}};
        if (t.imageTailEps>0.0) id.gpwTolerances["imageTailEps"]={t.imageTailEps};   // only when set: a pointwise-floor state stays EXACT
    }
    // The run's OWN policy table, resolved from its stated spec (not the process's installed one, which a later run may have replaced).
    for (const Deviation& d : RunPolicy(o.solid.policy).Deviations())
        if (d.movesState) id.policy[d.knob]=d.value;
    AddSolidKeys(r.fp, itsImp->lat->GetUnitCell().GetCellMatrix(), *BasisView(), StateSpin(), id);
    r.fp.recordNum["accuracy.eps"]={o.accuracy.eps};   // RECORDED: the grids.* / gpw.* entries judge its effect; SizedBySavedState reads it
}

const Structure& SolidCalculation::StateStructure() const {return *itsImp->st;}

std::string SolidCalculation::StateFunctional() const {return qchem::Hamiltonian::Name(*itsImp->setup->opts.model);}   // the model's name, LDA or PADE (it was the PP set's functional)
std::vector<StateBlock> SolidCalculation::StateBlocks(bool withOrbitals) const
{
    const auto* wf=withOrbitals && Iterator() ? Iterator()->GetWaveFunction() : nullptr;
    if (withOrbitals && !wf) throw std::logic_error("SolidCalculation: no wave function yet (a saved state needs a Converge)");
    return SolidStateBlocks(*BasisView(), StateSpin(), wf);
}
StateSummary SolidCalculation::MakeStateSummary() const
{
    if (!Iterator() || !Iterator()->GetWaveFunction()) throw std::logic_error("SolidCalculation: no wave function yet");
    return {.label=Tag(), .converged=itsImp->converged, .iterations=GraphIterations(),
            .energy=Iterator()->GetEnergy().GetTotalEnergy(), .charge=itsImp->charge, .commutator=itsImp->lastCommutator,
            .recipe=itsImp->lastRecipe, .densityChange=itsImp->lastDensityChange};
}

namespace
{
//! \brief A STATE SIZED FOR THIS TARGET (C2 step 3): on an unresolved setup whose accuracy eps the saved state was made at, its rasters are
//! the ones a pilot settled for that eps -- adopt them, so an exact resume stays exact (the pilot would otherwise restart on the ball's
//! own rasters and re-size), and a VIEW of the run's own state is exact too.  The AUTO density ball is pilot-sized too (the ball ladder
//! doubles cutoffFactor): adopting the rasters skips the pilot, so the ball it settled must come with them -- else the resume runs the
//! rasters on the starting ball and walks to that ball's fixed point (MnO +U vendored twin, 2026-11-03: saved at cutoffFactor 4,
//! resumed at 2, 3-4 iterations and 150 uHa off the cold gate).  Any other state (another eps, a stated raster, an older file) leaves
//! the setup to its own pilot: null.  \a why says what was adopted and why.
std::shared_ptr<const SolidSetup> SizedBySavedState(const std::shared_ptr<const SolidSetup>& setup, const SavedState& saved, std::string& why,
                                                    bool geometry=false)
{
    if (setup->rastersResolved) return nullptr;
    const auto& w=saved.fingerprint.warmNum;
    auto one=[&](const char* k)->std::optional<double>
    { auto it=w.find(k); return it!=w.end() && it->second.size()==1 ? std::optional<double>(it->second[0]) : std::nullopt; };
    const auto eps=[&]()->std::optional<double>
    { const auto& m=saved.fingerprint.recordNum; auto it=m.find("accuracy.eps"); return it!=m.end() && it->second.size()==1 ? std::optional<double>(it->second[0]) : std::nullopt; }();
    const auto rx=one("gpw.rasterX"), vx=one("gpw.vlocRasterX"), xx=one("gpw.xcRasterX");
    const auto cf=one("grids.cutoffFactor");
    if (!(eps && rx && vx && xx && *eps==setup->opts.accuracy.eps)) return nullptr;
    BasisSet::Gaussian::GPWTolerances t=setup->opts.solid.tolerances;
    t.rasterX=*rx; t.vlocRasterX=*vx; t.xcRasterX=*xx;
    const bool adoptBall = cf && !(setup->opts.solid.densityEcut>0.0);  // a STATED densityEcut is the user's, never the pilot's
    // A GEOMETRY point's XC mesh is a Becke RUNG its pilot settled (GeometryClientSetup enters at the calibrated rung, the audits may climb):
    // the state names it ("Becke nR=<n> L=<L>"), and adopting the rasters skips the pilot, so the rung must come with them -- else a resumed
    // relax would sample on the ENTRY rung, coarser than the point it resumes (and its fingerprint would differ: a warm start, not exact).
    // A stated recipe is the user's and stays.  (An energy run's Becke restart keeps its old behaviour: this flag is the relax resume's.)
    std::optional<qcMesh::MeshParams> rungMesh;
    std::string rung;
    if (geometry && setup->quadratureMesh.cellKind==qcMesh::UnitCellKind::Becke
        && (setup->opts.quadratureMesh->cellKind==qcMesh::UnitCellKind::Auto || setup->opts.quadratureMeshKindOnly))
        if (auto it=saved.fingerprint.warmStr.find("grids.mesh"); it!=saved.fingerprint.warmStr.end())
        {
            int nR=0, L=0;
            if (std::sscanf(it->second.c_str(), "Becke nR=%d L=%d", &nR, &L)==2 && nR>0 && L>0)
            {
                rungMesh=qcMesh::BeckeRungAt(setup->quadratureMesh, nR, L, setup->opts.solid.beckeLadder);
                rung=" and its Becke rung (nR "+std::to_string(nR)+", L "+std::to_string(L)+")";
            }
        }
    std::ostringstream os;
    os<<"the saved state's rasters x(density, V_long, XC L0)=("<<*rx<<", "<<*vx<<", "<<*xx<<")";
    if (adoptBall) os<<" and its density ball (cutoffFactor "<<*cf<<")";
    os<<rung;
    os<<": it was sized for this accuracy (eps "<<*eps<<")";
    why=os.str();
    SolidSetup::GridEdit edit{.tolerances=t, .rastersResolved=true, .source=SolidSetup::RasterSource::SavedState, .why=why};
    if (adoptBall) edit.cutoffFactor=*cf;
    if (rungMesh) edit.quadratureMesh=*rungMesh;   // the XC-mesh half of the same edit
    return setup->Regridded(edit);
}
} //anonymous namespace

namespace {
//! THE RESPONSE'S REFERENCE GATE (OpenWork §3, 2026-10-27): the largest |C^H F C - diag eps| a reference may carry, Hartree.  chi0's
//! relative error is ~ residual / response gap: 1e-4 keeps it <~1e-3 on a 0.1 Ha gap and still refuses a mislabel (O(0.1-1) Ha) by
//! >1000x.  Measured: Si k211 1e-10 (diagonalizing) / 8e-9 (GDM-finished); NiO k222 GDM restart 1.03e-5 (its [F,D] noise 2.4e-6) --
//! a 1e-5 bound refused that healthy state.  Shared by the response and by Adopt's verify, which IS that gate met in advance.
constexpr double kReferenceEigenpairGate=1e-4;
} // namespace

Outcome<std::unique_ptr<SolidCalculation>, RestartRefusal>
SolidCalculation::Restart(const std::string& path, std::shared_ptr<const SolidSetup> setup, const SCFParams& params,
                          Observer onIteration)
{
    auto R=PrepareRestart(path, std::move(setup), params, std::move(onIteration));
    if (R)
    {
        (void)R.Value()->ConvergeStage(params);   // the restored stage, as PrepareRestart stood it up
        R.Value()->CalibrateRasters(params);  // C2 step 3: a restart on an unresolved setup is a pilot too
    }
    return R;
}

Outcome<std::unique_ptr<SolidCalculation>, RestartRefusal>
SolidCalculation::PrepareRestart(const std::string& path, std::shared_ptr<const SolidSetup> setup, const SCFParams& params,
                                 Observer onIteration)
{
    return PrepareRestartAs(path, std::move(setup), params, std::move(onIteration), /*adopt*/false);
}

Outcome<std::unique_ptr<SolidCalculation>, RestartRefusal>
SolidCalculation::PrepareGeometryRestart(const std::string& path, std::shared_ptr<const SolidSetup> setup, const SCFParams& params,
                                         Observer onIteration)
{
    return PrepareRestartAs(path, std::move(setup), params, std::move(onIteration), /*adopt*/false, /*geometry*/true);
}

Outcome<std::unique_ptr<SolidCalculation>, RestartRefusal>
SolidCalculation::PrepareRestartAs(const std::string& path, std::shared_ptr<const SolidSetup> setup, const SCFParams& params,
                                   Observer onIteration, bool adopt, bool geometry)
try
{
    // A GEOMETRY CLIENT's restart (a resumed relax, pin 31): the setup as PrepareGeometryPoint makes it (the rigorous pilot start, the Becke
    // mesh that follows the atoms), then the saved state's grids adopted onto it -- its rung too -- so the point resumes exactly as it ran.
    if (geometry) setup=GeometryClientSetup(std::move(setup));
    using O=Outcome<std::unique_ptr<SolidCalculation>, RestartRefusal>;
    const SCFAccelerators::Type accel=setup->opts.accelerator;
    const SCFRecipe recipe=setup->opts.recipe;
    const std::string tag="["+setup->opts.label+" restart] ";
    auto refuse=[&](RestartRefusal r)
    {
        std::cout << tag << "REFUSED ("<<path<<"): "<<r.details<<std::endl;
        return O::Fail(std::move(r));
    };
    auto saved=ReadSolidState(path);
    if (!saved) return refuse(saved.Error());

    // A STATE SIZED FOR THIS TARGET (C2 step 3): an unresolved setup adopts the saved state's rasters and ball (SizedBySavedState).
    {
        std::string why;
        if (auto adopted=SizedBySavedState(setup, *saved, why, geometry)) { std::cout<<tag<<"adopting "<<why<<std::endl; setup=std::move(adopted); }
    }
    std::unique_ptr<SolidCalculation> c(new SolidCalculation(BuildOnly{}));
    c->CalculationImp::OnIteration(std::move(onIteration));
    c->itsImp->restoringASavedState=true;
    if (geometry) c->itsImp->consumes=BasisSet::Gaussian::ClientConsumes::MatrixElements;   // as PrepareGeometryPoint: its later pilot's target
    // A restored density is at (or next to) the answer: a Ladder starts on its GDM rung (user 2026-10-21, OpenWork
    // §3 "Ladder restart starts on the DIIS+Kerker rung").  For THIS stage only -- reset after Converge below.
    // kT = 0 ONLY: a smeared stage restored from an integer state hands GDM an idempotent D', so GDM would ENGAGE and
    // minimise with integer occupations, never applying the smearing (measured 2026-10-21, Si k222 kT 0.02: 6 mHa off the
    // cold smeared run).  A smeared restart starts on DIIS, as it did before.
    const Lattice_3D& reference=setup->lattice;
    auto mol=setup->mol;
    c->BuildPoint(std::move(setup), reference, std::move(mol));
    c->itsImp->accOpts.ladderStartOnGDM = params.SmearingkT==0.0;
    // Judged against the BUILT blocks (k, weight, size), not against a re-derivation of what they would be: the base's judgement
    // (Calculation::JudgeRestart -- the comparison, the Löwdin carry at moved atoms, the EXACT RESUME / WARM START lines).
    SavedState state=saved.TakeValue();
    auto judged=c->JudgeRestart(state, params.SmearingFunction(), tag);
    if (!judged) return O::Fail(judged.Error());
    auto cd=RestoreDensity(state, *c->BasisView(), c->itsImp->setup->Polarized() ? SpinGroup::Polarized : SpinGroup::UnPolarized, c->itsImp->setup->densityMaker);
    if (!cd) return refuse(cd.Error());
    const bool exact=judged->exact;
    c->RecordRestart(*judged);
    c->itsImp->restoredD=state;
    c->BuildRun(cd.TakeValue(), params, accel, recipe, /*restored*/true, exact, adopt);
    c->itsImp->graphStart=Imp::GraphStart::Restored;   // the standing graph's start: a stage 0 it does not stand for rebuilds from this restore
    c->itsImp->graphStartExact=exact;
    // The restored stage's accelerator is BUILT (BuildRun consumed the GDM-rung start); later stages on this calculation start as asked.
    c->itsImp->accOpts.ladderStartOnGDM=c->itsImp->setup->accParams.ladderStartOnGDM;
    if (exact && !adopt) c->itsImp->resumedFrom=state.summary.energy;   // the first Converge reports the resumed energy beside it
    return O::Ok(std::move(c));
}
catch (const policy::Refused& r)   // a policy refused to BUILD this run from a usable state (RestartRefusal::Why::RunRefused)
{
    std::cout<<"[solid restart] REFUSED ("<<path<<"): "<<r.what()<<std::endl;
    return Outcome<std::unique_ptr<SolidCalculation>, RestartRefusal>::Fail(RestartRefusal{RestartRefusal::Why::RunRefused, r.what(), r.Name()});
}

Outcome<std::unique_ptr<SolidCalculation>, RestartRefusal>
SolidCalculation::Adopt(const std::string& path, std::shared_ptr<const SolidSetup> setup, const SCFParams& params, Observer onIteration)
{
    std::optional<double> resid;
    if (params.UseMOM) resid=std::numeric_limits<double>::quiet_NaN();   // a MOM fill needs a reference the state does not carry
    else
    {
        auto R=PrepareRestartAs(path, setup, params, onIteration, /*adopt*/true);
        if (!R) return R;
        SolidCalculation& c=*R.Value();
        auto saved=ReadSolidState(path);   // read once more for its orbitals (PrepareRestart consumed its copy judging the fingerprint)
        if (!saved) throw std::logic_error("SolidCalculation::Adopt: the state PrepareRestart read is no longer readable at "+path);
        resid=c.AdoptSavedOrbitals(*saved, params);
        const std::string tag="["+c.itsImp->setup->opts.label+" adopt] ";
        std::ostringstream os; os<<std::scientific<<std::setprecision(2)<<*resid;
        if (*resid<=kReferenceEigenpairGate)
        {
            const double E=c.Iterator()->GetEnergy().GetTotalEnergy();
            const std::string decided="the saved state ADOPTED: its orbitals installed as this run's, no SCF iteration";
            const std::string reason="promote-and-verify (the two-run split, user ruling 2026-11-18): the eigenpair residual max|C^H F C - diag eps| "
                                     +os.str()+" Ha meets the response's reference gate 1e-4, on one Fock build";
            policy::Report("AdoptState", decided, policy::Verdict::Choose, reason);
            std::cout<<tag<<decided<<" -- "<<reason<<std::endl;
            {
                std::ostringstream e; e<<std::setprecision(12)<<E<<" Ha (saved "<<saved->summary.energy<<")";
                std::cout<<tag<<"adopted state's energy "<<e.str()<<std::endl;
            }
            qchem::report::Set("eigenpairResidual", *resid);
            qchem::report::Set("energy", E);
            qchem::report::Set("savedEnergy", saved->summary.energy);
            qchem::report::Set("iterations", c.Iterator()->GetIterationCount());   // one spelling everywhere (was scfIterations)
            c.itsImp->adoptedResidual=*resid;
            return R;
        }
    }   // the adopting calculation is DESTROYED before the restart builds its own
    std::ostringstream os; os<<std::scientific<<std::setprecision(2)<<*resid;
    const std::string decided="the saved state CONVERGED as a restart, not adopted";
    const std::string reason=params.UseMOM ? "a MOM run's fill depends on a reference the saved state does not carry"
                           : std::isnan(*resid) ? "the state saved no orbitals to adopt"
                           : std::isinf(*resid) ? "this run's occupation rule does not reproduce the saved occupations at the saved energies"
                           : "its orbitals miss the response's reference gate 1e-4 on their own Fock (residual "+os.str()+" Ha)";
    policy::Report("AdoptState", decided, policy::Verdict::Warn, reason);
    return Restart(path, std::move(setup), params, std::move(onIteration));
}

double SolidCalculation::AdoptSavedOrbitals(const SavedState& state, const SCFParams& params)
{
    const RunOptions& opts=itsImp->setup->opts;
    const std::vector<StateBlock> blocks=StateBlocks(false);   // the fingerprint judged them block for block against state.blocks
    if (blocks.size()!=state.blocks.size())
        throw std::logic_error("SolidCalculation::Adopt: "+std::to_string(state.blocks.size())+" saved blocks for "+std::to_string(blocks.size()));
    using Block=qchem::SCFIterator::SolidSCFIterator::AdoptedBlock;
    std::vector<Block> adopted;
    for (size_t b=0;b<blocks.size();b++)
    {
        const SavedBlock& sb=state.blocks[b];
        if (sb.C.columns()==0) return std::numeric_limits<double>::quiet_NaN();   // no orbitals saved: nothing to adopt
        const size_t n=blocks[b].n(), m=sb.C.columns();
        if (sb.C.rows()!=n || sb.S.rows()!=n)
            throw std::logic_error("SolidCalculation::Adopt: saved block "+std::to_string(b)+" does not match this run's block");
        // C' = V^H S C on the block's own LASolver (V^H S V = 1): the orthonormal-frame coefficients a diagonalisation would have
        // handed the orbitals with C.  V is read off the solver as its back-transform of the identity.
        hmat_t<dcmplx> S(n);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) S(i,j)=sb.S(i,j);
        const std::unique_ptr<LASolver<dcmplx>> frame=RunOrtho(opts).MakeSolver<dcmplx>();   // a saved block's S: no basis caches it
        frame->SetBasisOverlap(S);
        if (frame->GetOrthoDim()!=m)
            throw std::logic_error("SolidCalculation::Adopt: saved block "+std::to_string(b)+" holds "+std::to_string(m)+" orbitals on an orthonormal "
                                   "frame of "+std::to_string(frame->GetOrthoDim()));
        const mat_t<dcmplx> V=frame->BackTransform(mat_t<dcmplx>(blazem::IdentityMatrix<dcmplx>(m)));
        const mat_t<dcmplx> SC=mat_t<dcmplx>(S)*sb.C;
        rvec_t e(m), f(m);
        for (size_t i=0;i<m;i++) {e[i]=sb.eps.at(i); f[i]=sb.f.at(i);}
        Block blk; blk.irrep=blocks[b].irrep; blk.C=sb.C; blk.Cprime=mat_t<dcmplx>(blazem::ctrans(V)*SC); blk.e=e; blk.f=f;
        adopted.push_back(std::move(blk));
    }
    const double dfMax=Iterator()->AdoptConvergedOrbitals(adopted, params);
    // The fill is the SCF's last one again, at the saved energies: it reproduces the saved occupations to round-off, or the state is
    // not this run's (another kT, another rule) and is not adopted.
    if (!(dfMax<=1e-8)) return std::numeric_limits<double>::infinity();
    itsImp->lastOccupation = OccupationOf(params);
    itsImp->lastCommutator = std::numeric_limits<double>::quiet_NaN();   // no iteration measured one: UNMEASURED, never 0
    const auto* wf=Iterator()->GetWaveFunction();
    return qchem::Response::EigenpairResidual(*wf, *Ham(), BasisView());
}

namespace
{
//! The probe a signed orbital's phase is found on: a 6^3 grid of the cell, off its symmetry planes.
rvec3vec_t PhaseProbe(const UnitCell& cell)
{
    rvec3vec_t pts(6*6*6);
    size_t np=0;
    for (int a=0;a<6;a++) for (int b=0;b<6;b++) for (int d=0;d<6;d++) pts[np++]=cell.ToCartesian(rvec3_t((a+0.37)/6, (b+0.21)/6, (d+0.13)/6));
    return pts;
}
} // anonymous namespace

Outcome<std::unique_ptr<StateView>, RestartRefusal>
SolidCalculation::ViewState(const std::string& path, std::shared_ptr<const SolidSetup> setup)
try
{
    using O=Outcome<std::unique_ptr<StateView>, RestartRefusal>;
    auto saved=ReadSolidState(path);
    if (!saved) return O::Fail(saved.Error());
    {
        std::string why;
        if (auto adopted=SizedBySavedState(setup, *saved, why)) { qchem::report::Set("adopted", why); setup=std::move(adopted); }   // warm: an exact view
    }
    std::unique_ptr<SolidCalculation> c(new SolidCalculation(BuildOnly{}));
    c->itsImp->restoringASavedState=true;
    const Lattice_3D& reference=setup->lattice;
    auto mol=setup->mol;
    c->BuildPoint(std::move(setup), reference, std::move(mol));   // the basis the run used; BuildRun (the Hamiltonian) is never called
    auto judged=c->JudgeView(*saved);
    if (!judged) return O::Fail(judged.Error());
    auto cd=RestoreDensity(*saved, *c->BasisView(), c->StateSpin(), c->itsImp->setup->densityMaker);
    if (!cd) return O::Fail(cd.Error());
    // THE CRYSTAL PARTS (the view's level and band fields, qchem.BandFields): a density of any weighted D on this basis is rebuilt as rho
    // is, through the owner's density maker.  The owner lives as long as the view (it holds it), so the restorer may point at it.
    using Restored=StateView::CrystalParts::Restored;
    auto channels=[](std::unique_ptr<const qchem::ChargeDensity::cDM_CD> rho)
    {
        Restored r;
        r.up  =qchem::ChargeDensity::ChannelOf(rho.get(), Spin::Up);
        r.down=qchem::ChargeDensity::ChannelOf(rho.get(), Spin::Down);
        if (!r.up || !r.down) r.up=r.down=nullptr;   // an unpolarized state resolves no channel: m is the zero field
        r.rho=std::move(rho);
        return r;
    };
    const SolidCalculation* owner=c.get();
    StateView::CrystalParts crystal{
        .restore=[owner, channels](const SavedState& st)
        {
            auto b=RestoreDensity(st, *owner->BasisView(), owner->StateSpin(), owner->itsImp->setup->densityMaker);
            if (!b) throw std::logic_error("SolidCalculation::ViewState: a band D does not fit the view's own basis: "+b.Error().details);
            return channels(b.TakeValue());
        },
        .probe=PhaseProbe(c->itsImp->lat->GetUnitCell()),
        .mergeTol=c->itsImp->setup->opts.scf.MergeTol};
    Restored rho=channels(cd.TakeValue());
    std::vector<StateBlock> blocks=c->StateBlocks(false);
    return O::Ok(std::make_unique<StateView>(std::move(c), saved.TakeValue(), judged.TakeValue(), std::move(blocks), std::move(rho.rho), rho.up, rho.down,
                                             std::move(crystal)));
}
catch (const policy::Refused& r)   // a policy refused to BUILD this run from a usable state (RestartRefusal::Why::RunRefused)
{
    std::cout<<"[solid view] REFUSED ("<<path<<"): "<<r.what()<<std::endl;
    return Outcome<std::unique_ptr<StateView>, RestartRefusal>::Fail(RestartRefusal{RestartRefusal::Why::RunRefused, r.what(), r.Name()});
}


qchem::EnergyBreakdown SolidCalculation::LastIterateTerms()  const {return Iterator()->GetEnergy();}
double                 SolidCalculation::LastIterateCharge() const {return itsImp->charge;}
// WHY A COMPLETE POOL (found 2026-09-21, when the projector was still contracted onto the site's LMultiplets -- the route
// HubbardProjectorPlan increment 5 retired).  A solid's valence basis is trimmed for the SOLID: the MnO VA span dropped
// the diffuse 0.18 d LMultiplet, and the free 4s2 3d5 atom run in those LMultiplets has eps(3d) 77 mHa too shallow and a too-compact
// "3d".  In a 16+16 even-tempered pool the same pseudo-atom reproduces CP2K's ATOM code to 3 / 0.3 / 0.1 mHa (E, eps 4s,
// eps 3d; UTCalculation ValenceBasisGen.MnQ7PseudoAtomInALargePool) -- so the projector is the pool's orbital, as is.
// THE PSEUDO-ATOMIC +U PROJECTOR (HubbardProjectorPlan D5/D6): the site species' pseudo-atom l orbital in its OWN
// pool, handed over as is -- no projection onto the site's LMultiplets, no knowledge of the orbital basis.
static std::vector<Math::Gaussian> PseudoAtomicFunction(const Structure& st, size_t site, int l,
                                                        const Pseudopotential::PseudopotentialSet& pp)
{
    int Z=0; { size_t i=0; st.ForEachSite([&](int z, const rvec3_t&, bool){ if (i==site) Z=z; i++; }); }
    const std::string element=thePeriodicTable().GetSymbol(Z);
    const int Zion=pp.Valence(element);
    const PseudoAtomOrbital& pa=[&]() -> const PseudoAtomOrbital&
    {
        qchem::SetupSCF setup;   // the pseudo-atom solve is setup, not the run's convergence (+122 on every beta-MnO2 panel case)
        return PseudoAtomOrbitalOf(element, Zion, l);
    }();
    std::ostringstream os;
    os<<"[+U projector] site "<<site<<" ("<<element<<", q"<<Zion<<") l="<<l<<": pseudo-atom "<<(l==0?"s":l==1?"p":l==2?"d":"f")
      <<" orbital eps="<<std::setprecision(4)<<pa.eps<<" Ha (16-exponent pool, E="<<std::setprecision(6)<<pa.Eatom
      <<"), in its own exponents";
    std::cout<<os.str()<<std::endl;
    return pa.Radial();
}

namespace {
//! \brief +U FROZEN for a scope (doc/LinearResponsePlan.md §3d Q6), and the previous state restored on EVERY exit
//! path -- the response kernel is applied lazily during the solve, so freezing only while it is BUILT would not do.
class FrozenHubbard
{
public:
    explicit FrozenHubbard(qchem::Hamiltonian::HubbardUTarget* t) : itsT(t), itsWas(t && t->OccupationsFrozen())
    {if (itsT) itsT->FreezeOccupations(true);}
    ~FrozenHubbard() {if (itsT) itsT->FreezeOccupations(itsWas);}
    FrozenHubbard(const FrozenHubbard&)=delete;
    FrozenHubbard& operator=(const FrozenHubbard&)=delete;
private:
    qchem::Hamiltonian::HubbardUTarget* itsT;
    bool                                itsWas;
};

//! The default perturbed set: the manifolds that CARRY a +U (hp.x's Hubbard sites), else all of them (§3d Q10).
std::vector<size_t> DefaultPerturbed(const qchem::Hamiltonian::HubbardChannels& hub)
{
    const auto ch=hub.Channels();
    std::vector<size_t> J;
    for (size_t i=0;i<ch.size();i++) if (ch[i].carriesU) J.push_back(i);
    if (J.empty()) for (size_t i=0;i<ch.size();i++) J.push_back(i);
    return J;
}
} // namespace

//---------------------------------------------------------------------------------------------------
//  THE GRID AUDIT (doc/GridEpsilonPlan.md §3)
//---------------------------------------------------------------------------------------------------
namespace
{
//! The raster demands of \a t, as the audit names a side.
std::string RasterName(const BasisSet::Gaussian::GPWTolerances& t)
{
    if (t.rasterX==0.0 && t.vlocRasterX==0.0 && t.xcRasterX==0.0) return "ball rasters";
    std::ostringstream os; os<<std::setprecision(4)<<"x(density, V_long, XC L0)=("<<t.rasterX<<", "<<t.vlocRasterX<<", "<<t.xcRasterX<<")";
    return os.str();
}
//! The grids the pilot settled, spelled as the deck keys that restate them (with \c accuracy 0, so no pilot runs again).  A deck that
//! copies only the rasters is not the same run: \c vlocEps falls back to the no-target routing without a target, 5.8 uHa on MnO VA
//! (lane A, 2026-11-06).  So every grid the pilot's choice depends on is here, at full precision.
//! A restated run converges COLD where the pilot re-converged from its own D, so the two energies agree only to the SCF's stopping
//! gate: ~6e-8 Ha on Si Gamma at the default gate, 1e-10 at MaxDeltaD 1e-10 (lane A, 2026-11-07).  A difference at the gate's size is
//! the SCF, not a grid: compare the grids report, which is identical.
qchem::report::json RestateKeys(const BasisSet::Gaussian::GPWTolerances& t, double cutoffFactor, const qcMesh::MeshParams& m)
{
    qchem::report::json j={{"accuracy",0},{"solid",{{"cutoffFactor",cutoffFactor},
                 {"tolerances",{{"rasterX",t.rasterX},{"vlocRasterX",t.vlocRasterX},{"xcRasterX",t.xcRasterX},{"vlocEps",t.vlocEps}}}}}};
    if (m.cellKind==qcMesh::UnitCellKind::Becke)
        j["mesh"]={{"cellKind","Becke"},{"nRadial",m.nRadial},{"angularDegree",m.angularDegree},
                              {"angular",m.angular==qcMesh::AngularKind::Lebedev ? "Lebedev" : "GaussLegendre"},{"angRot",m.angRot},
                              {"beckeOrder",m.beckeOrder},{"mhlM",m.mhl_m}};
    else   // the uniform route, sized: under accuracy 0 an unstated mesh is the point-count selector's (no pilot), which may pick Becke (selector A)
        j["mesh"]={{"cellKind","Uniform"},{"eCut",m.eCut}};
    return j;
}
//! One function of a block as a human reads it: its atom, its LMultiplet and l.  The LMultiplets' order is the block's function order (\c AoLMultipletSource).
std::string FunctionName(const std::vector<Symmetry::Molecule::AoLMultiplet>& lMultiplets, const Structure& st, size_t f)
{
    for (size_t s=0;s<lMultiplets.size();s++)
    {
        const auto& sh=lMultiplets[s];
        if (f<sh.offset || f>=sh.offset+sh.nComponents()) continue;
        size_t atom=0, a=0; int z=0; double best=std::numeric_limits<double>::max();
        for (const Site& site : st.Sites()) { const double d=norm(site.R-sh.center); if (d<best) {best=d; atom=a; z=site.Z;} a++; }
        std::ostringstream os; os<<"atom "<<atom<<" Z="<<z<<" LMultiplet "<<s<<" l="<<sh.rep->L()<<" component "<<f-sh.offset;
        if (sh.exponents.size()>0)
        {
            double lo=sh.exponents[0], hi=lo;
            for (size_t p=1;p<sh.exponents.size();p++) { lo=std::min(lo,sh.exponents[p]); hi=std::max(hi,sh.exponents[p]); }
            os<<" alpha "<<lo<<".."<<hi;
        }
        return os.str();
    }
    throw std::logic_error("GridAudit: function "+std::to_string(f)+" is in no LMultiplet");
}
//! The SCF's [F,D] measure (\c OrbitalGradient's Frobenius norm) of \a Xp against \a Dp, both already in the orthonormal frame.
double FrameCommutator(const hmat_t<dcmplx>& Xp, const hmat_t<dcmplx>& Dp)
{
    const mat_t<dcmplx> G(Xp*Dp-Dp*Xp);
    double f2=0.0;
    for (size_t i=0;i<G.rows();i++) for (size_t j=0;j<G.columns();j++) f2+=std::norm(G(i,j));
    return std::sqrt(f2);
}
//! Two term lists of one (spin, block) channel, folded into \a terms (by position: one term order on both Hamiltonians): the largest
//! |a_ij - b_ij| and where it sits, and beside it the D-weighted Re Tr(D ΔH) and the S-metric norm.  \a frame = the run's own orthonormal
//! frame V for this block: an explicit S⁻¹ loses digits at small λ_min, and would count directions the run dropped.
//! \a Dp = the channel's D in the run's orthonormal frame (V⁻¹ D V⁻†): the stationarity reading's right-hand side (\c GridAuditTerm::fdΔ).
//! \a fdTotal: raised to this channel's reading of ΣΔH over the terms.
template <class M> void FoldΔH(const std::vector<M>& a, const std::vector<M>& b, const SavedBlock& sb, const LASolver<dcmplx>& frame,
                               const hmat_t<dcmplx>& Dp, const std::string& spin, size_t block, std::vector<SolidCalculation::GridAuditTerm>& terms,
                               double& fdTotal)
{
    if (a.size()!=terms.size() || b.size()!=terms.size()) throw std::logic_error("GridAudit: a block's term list differs from the energies'");
    std::optional<hmat_t<dcmplx>> sum;   // ΣΔH' over the terms, in the frame
    for (size_t t=0;t<a.size();t++)
    {
        if (a[t].rows()!=b[t].rows() || a[t].columns()!=b[t].columns())
            throw std::logic_error("GridAudit: term "+std::to_string(t)+"'s block is "+std::to_string(a[t].rows())+" on the run, "
                                   +std::to_string(b[t].rows())+" on the reference -- the bases do not match function for function");
        const size_t n=a[t].rows();
        if (sb.D.rows()!=n) throw std::logic_error("GridAudit: block "+std::to_string(block)+"'s D does not match its term matrices");
        mat_t<dcmplx> ΔH(n,n);
        for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) ΔH(i,j)=dcmplx(a[t](i,j))-dcmplx(b[t](i,j));
        auto& T=terms[t];
        double tr=0.0, largest=0.0;
        for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) tr+=std::real(sb.D(i,j)*ΔH(j,i));
        T.trDdH.push_back(sb.weight*tr);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
        {
            const double d=std::abs(ΔH(i,j));
            largest=std::max(largest,d);
            if (d>T.maxAbsΔH) { T.maxAbsΔH=d; T.maxElement.spin=spin; T.maxElement.block=block; T.maxElement.i=i; T.maxElement.j=j; T.maxElement.absD=std::abs(sb.D(i,j)); }
        }
        if (largest==0.0) continue;   // an analytic term: identical on both sides
        hmat_t<dcmplx> H(n);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) H(i,j)=ΔH(i,j);
        const hmat_t<dcmplx> X=frame.Transform(H);
        double f2=0.0;
        for (size_t i=0;i<X.rows();i++) for (size_t j=0;j<X.columns();j++) f2+=std::norm(X(i,j));
        T.sNormDH=std::max(T.sNormDH, std::sqrt(f2));
        T.fdΔ=std::max(T.fdΔ, FrameCommutator(X, Dp));
        if (sum) *sum+=X; else sum=X;
    }
    if (sum) fdTotal=std::max(fdTotal, FrameCommutator(*sum, Dp));
}
//! The channel's D in the run's orthonormal frame: V⁻¹ D V⁻† = V†(S D S)V (V†SV = 1), the D' the SCF's [F,D] reads.
hmat_t<dcmplx> FrameDensity(const SavedBlock& sb, const hmat_t<dcmplx>& S, const LASolver<dcmplx>& frame)
{
    const mat_t<dcmplx> SDS(S*sb.D*S);
    hmat_t<dcmplx> h(SDS.rows());
    for (size_t i=0;i<h.rows();i++) for (size_t j=i;j<h.rows();j++) h(i,j)=SDS(i,j);
    return frame.Transform(h);
}
//! THE NEAR-NULL READING of one channel (\c SolidCalculation::NearNullRow): the k smallest eigenpairs of its S, and every term's ΔH = a - b
//! read on each, with the whole ΔH's spectral norm for the rigorous bound.
template <class M> void NearNullOf(const std::vector<M>& a, const std::vector<M>& b, const SavedBlock& sb, const hmat_t<dcmplx>& S,
                                   const std::string& spin, size_t block, std::vector<SolidCalculation::NearNullRow>& out)
{
    const size_t n=S.rows();
    if (n==0) return;
    hmat_t<dcmplx> Sc=S; rvec_t w; mat_t<dcmplx> U;
    blazem::eigen(Sc, w, U);   // ascending; the columns of U
    hmat_t<dcmplx> dH(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) dH(i,j)=0.0;
    std::vector<mat_t<dcmplx>> dT;
    for (size_t t=0;t<a.size();t++)
    {
        mat_t<dcmplx> d(n,n);
        for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) d(i,j)=dcmplx(a[t](i,j))-dcmplx(b[t](i,j));
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) dH(i,j)+=d(i,j);
        dT.push_back(std::move(d));
    }
    double norm2=0.0;
    { hmat_t<dcmplx> h=dH; rvec_t e; mat_t<dcmplx> V; blazem::eigen(h, e, V); for (size_t i=0;i<e.size();i++) norm2=std::max(norm2, std::fabs(e[i])); }
    auto quad=[&](const auto& X, size_t k)
    {
        dcmplx s(0.0);
        for (size_t i=0;i<n;i++) { dcmplx r(0.0); for (size_t j=0;j<n;j++) r+=dcmplx(X(i,j))*U(j,k); s+=std::conj(U(i,k))*r; }
        return std::real(s);
    };
    for (size_t k=0;k<std::min(SolidCalculation::kNearNullDirections, n);k++)
    {
        if (!(w[k]>0.0)) continue;   // a direction the frame already dropped (a truncating ortho): no level lives there
        SolidCalculation::NearNullRow r;
        r.spin=spin; r.block=block; r.k=k; r.lambda=w[k];
        r.occ=sb.weight*w[k]*quad(sb.D, k);
        double tot=0.0;
        for (const auto& d : dT) { const double q=quad(d, k)/w[k]; r.byTerm.push_back(q); tot+=q; }
        r.shift=tot; r.weyl=norm2/w[k];
        for (const auto& h : a) r.level+=quad(h, k)/w[k];
        out.push_back(std::move(r));
    }
}
} //anon

//! \c BeckeName for THIS run's mesh: site-adapted when the setup builds the invariant mesh (\c SolidSetup::InvariantQuadratureMesh).
std::string SolidCalculation::BeckeName(const qcMesh::MeshParams& m) const {return qcMesh::BeckeRungName(m, itsImp->setup->InvariantQuadratureMesh());}

BasisSet::Gaussian::RasterExponents SolidCalculation::Imp::DeliveredAtBall(double ballScale) const
{
    namespace G = BasisSet::Gaussian;
    if (!ladder) throw std::logic_error("SolidCalculation: the basis has no GPW raster ladder to rebuild at another ball");
    const RunOptions& opts=setup->opts;
    G::RasterLadderInputs in=ladder->Inputs();   // the run's own, resolved (its XC rung feed included)
    const bool autoBall = opts.solid.densityEcut<0.0;   // the ball on the knob that sets it, as CompareAtFixedD scales it
    if (autoBall) in.cutoffFactor*=ballScale; else in.densityEcut*=ballScale;
    const std::shared_ptr<const Structure> held=lat->GetStructure();
    const double ppSharpness=G::LocalPPSharpness(*held, *Pseudopotential::MakeMultiSpeciesLocal(setup->pp->Species(*held), setup->pp->Functional()));
    return G::MakeRasterLadder(lat->GetUnitCell(), *mol, in, ppSharpness)->DeliveredRasterExponents();
}

namespace {
//! \brief THE ONE RASTER OF A BALL COMPARISON (\c SolidCalculation::BallPairRasters; controller ruling 2026-12-11, lane B item 2): every density-ball reference the pilot compares
//! with another -- the round's ball x 2 against the run's ball, each rung of the ball's climb against the ball above it -- is built on ONE set
//! of rasters, so the two differ ONLY in the ball.  It is \a reference (the round's x + margin rasters) with each raster demand raised to what
//! \a delivered (the LARGER ball's own ladder, \c Imp::DeliveredAtBall) reaches.  MEASURED (beta-MnO2 dense-d, a fixed D, the Hartree H of
//! each ball reference against the cutoffFactor-16 one): on each ball's OWN raster (x 0, as the climb built them before) 1.2e-1 at cf 4,
//! 1.2e-2 at 5.5, 2.5e-7 at 8, 1.9e-4 at 10 -- the RASTER's change, non-monotone; on one raster, <= 1.6e-6 at every ball.  On LiCoO2 (r007)
//! the own-raster climb read 4 vs 8 as 1.6e-4 and 5.5 vs 8 as 4.1e-4, and settled at 8.5 (~/Code/qchem6-runs/laneB-ballladder/).
//! The round's reference-ball name: "density ball x 2" as always, the multiple stated when twice the EFFECTIVE ball needs another (x 4).
std::string BallRefName(double scale)
{
    std::ostringstream os; os<<"density ball x "<<scale;
    if (scale!=2.0) os<<" (twice the effective ball)";
    return os.str();
}

BasisSet::Gaussian::GPWTolerances RaisedTo(BasisSet::Gaussian::GPWTolerances t, const BasisSet::Gaussian::RasterExponents& delivered)
{
    t.rasterX    =std::max(t.rasterX,     delivered.density);
    t.vlocRasterX=std::max(t.vlocRasterX, delivered.vlocLong>0.0 ? delivered.vlocLong : delivered.density);
    t.xcRasterX  =std::max(t.xcRasterX,   delivered.xcL0);
    return t;
}
} //anon

double SolidCalculation::EffectiveBall(double ballScale) const
{
    namespace G = BasisSet::Gaussian;
    if (!itsImp->ladder) throw std::logic_error("SolidCalculation::EffectiveBall: the basis has no GPW raster ladder");
    G::RasterLadderInputs in=itsImp->ladder->Inputs();
    if (itsImp->setup->opts.solid.densityEcut<0.0) in.cutoffFactor*=ballScale; else in.densityEcut*=ballScale;
    const G::RasterLadderSizes z=G::PredictRasterLadderSizes(itsImp->lat->GetUnitCell(), *itsImp->mol, in);
    if (z.ecut.empty()) throw std::logic_error("SolidCalculation::EffectiveBall: the ladder has no density grid");
    return ballScale*itsImp->setup->opts.solid.cutoffFactor.value()*(*std::max_element(z.ecut.begin(), z.ecut.end()))/z.ecut[0];
}

double SolidCalculation::BallForEffective(double effective) const
{
    const double c0=itsImp->setup->opts.solid.cutoffFactor.value();
    const double safety=itsImp->ladder->Inputs().tol.relCutoffSafety;
    auto quarter=[](double c){return std::ceil(4.0*c-1e-9)/4.0;};
    for (const double c : {quarter(effective/safety), quarter(effective)})
        if (EffectiveBall(c/c0)>=effective*(1.0-qchem::BallClimb::kCoincident)) return c;
    throw std::logic_error("SolidCalculation::BallForEffective: no ball reaches the effective ball "+std::to_string(effective)
                           +" (the ball itself, or the ball / relCutoffSafety under the rung gate) -- the ladder's level rule changed");
}

double SolidCalculation::RoundBallScale() const
{
    return BallForEffective(2.0*EffectiveBall(1.0))/itsImp->setup->opts.solid.cutoffFactor.value();
}

BasisSet::Gaussian::GPWTolerances SolidCalculation::BallPairRasters(double lowScale, double highScale) const
{
    // The run's own ball (scale 1) delivers what its held ladder does, which ReferenceRasters already exceeds: no ladder rebuilt for it.
    BasisSet::Gaussian::GPWTolerances t=ReferenceRasters(kReferenceMargin);
    for (double scale : {lowScale, highScale}) if (scale!=1.0) t=RaisedTo(t, itsImp->DeliveredAtBall(scale));
    return t;
}

BasisSet::Gaussian::GPWTolerances SolidCalculation::ReferenceRasters(double margin) const
{
    namespace L3 = BasisSet::Lattice;
    if (!itsImp->ladder) throw std::logic_error("SolidCalculation: the basis has no GPW raster to refine");
    const std::optional<BasisSet::Gaussian::RasterExponents> x=itsImp->ladder->DeliveredRasterExponents();
    BasisSet::Gaussian::GPWTolerances t=itsImp->setup->opts.solid.tolerances;
    t.rasterX    =x->density+margin;
    t.vlocRasterX=(x->vlocLong>0.0 ? x->vlocLong : x->density)+margin;   // no own V_long ladder (the kappa-sweep path): it rides the density's
    // The XC raster's error falls as a POWER of x, not e^{-x} (Si, C2 step 3), so x + margin would leave the reference's own error a
    // sizeable fraction of the run's at large x: at least twice the run's x there ((1/2)^k of it, k ~ 4 measured).
    t.xcRasterX  =std::max(x->xcL0+margin, 2.0*x->xcL0);
    return t;
}

namespace {
//! The escape a pilot refusal names: the pilot sizes the grids, so a run that states them runs unpiloted (reported against eps).
const char* const kPilotEscape="state the grids and the run proceeds unpiloted, reported against eps: accuracy 0 (the ball's own rasters), "
                               "or the keys a smaller run's pilot prints as 'a deck restates these grids as'";
//! The escape a postSCF audit refusal names: the audit is optional, and its cost is per k block.
const char* const kAuditEscape="the run's result stands without this audit; run the audit on a smaller k mesh (its cost is per k block) "
                               "or with more memory";
} //anon

AuditReferenceSize SolidCalculation::SizeReference(const std::string& name, const BasisSet::Gaussian::GPWTolerances& raster, double ballScale,
                                                    const qcMesh::MeshParams* quadratureMesh) const
{
    namespace L3 = BasisSet::Lattice;
    const SolidSetup&       S    = *itsImp->setup;
    const RunOptions& opts = S.opts;
    // THE LADDER ALONE, as CompareAtFixedD's reference states it (the same GPWParams, the same PP sharpness): its levels are the raster
    // points.  No imposition is resolved and no basis block is built -- sizing must not cost what it is guarding.
    const bool autoBall = opts.solid.densityEcut<0.0;
    const L3::GPWParams p{
        .densityEcut = autoBall ? opts.solid.densityEcut : ballScale*opts.solid.densityEcut, .cutoffFactor = autoBall ? ballScale*opts.solid.cutoffFactor.value() : opts.solid.cutoffFactor.value(),
        .images = opts.solid.images, .kShift = opts.solid.kShift, .ladderFactor = opts.solid.ladderFactor,
        .imposeSymmetry = S.imposed, .rasterFields = S.rasterFields, .siteSpins = S.spins, .subgroupW = S.subgroupW, .subgroupName = S.subgroupName, .freeMeshInvariant = opts.solid.quadratureMeshSymmetric.value(), .tol = raster,
        .hamPreservesReal = S.realTRIMBlocks, .screener = BasisSet::Gaussian::MakeLatticeScreener(S.policy.DAwareScreen(), raster.densityEps), .streamFold = S.policy.StreamFold()};
    const std::shared_ptr<const Structure> held=itsImp->lat->GetStructure();
    const double ppSharpness=BasisSet::Gaussian::LocalPPSharpness(*held, *Pseudopotential::MakeMultiSpeciesLocal(S.pp->Species(*held), S.pp->Functional()));
    (void)ppSharpness;   // the PP sharpness sizes V_long's private levels only; the density levels below do not read it
    return SizeOnRasters(name, L3::PredictRasterLadderSizes(*itsImp->lat, itsImp->mol, p).Points(), quadratureMesh);
}

AuditReferenceSize SolidCalculation::SizeOnRasters(const std::string& name, double rasterPoints, const qcMesh::MeshParams* quadratureMesh) const
{
    const SolidSetup&       S    = *itsImp->setup;
    AuditReferenceSize z;
    z.name=name;
    z.rasterPoints=rasterPoints;
    // THE XC MESH, before it exists: the XC selector's own count for a Becke mesh (qcMesh::BeckeMeshCost: atoms x radial x directions,
    // x 2 for the site-adapted invariant mesh, before the tail screen drops ~5%), n^3 for a uniform one.
    const qcMesh::MeshParams& m = quadratureMesh ? *quadratureMesh : S.quadratureMesh;
    const UnitCell& cell=itsImp->lat->GetUnitCell();
    if (m.cellKind==qcMesh::UnitCellKind::Becke)
    {
        qcMesh::QuadratureMeshSharpness sh;
        sh.cellEdge=cell.GetMaximumCellEdge();
        sh.nAtoms  =int(cell.GetNumAtoms());
        sh.invariantMesh=S.InvariantQuadratureMesh();
        z.meshPoints=double(qcMesh::BeckeMeshCost(m, sh));
    }
    else if (!quadratureMesh && !S.xcMeshBuilt)
        z.meshPoints=0.0;   // the RUN's own plane-wave fit on a uniform route samples L0's raster (counted in rasterPoints): no mesh is built.
                            // A STATED reference mesh (a meshAudit, a Becke climb) is one the caller builds, so it is counted below.
    else
    {
        const double n = m.eCut>0.0 ? double(qcMesh::UniformDivisions(cell.GetMaximumCellEdge(), m.eCut)) : double(m.nUniform);
        z.meshPoints=n*n*n;
    }
    if (BasisView())   // before the basis is built (the run's own rasters before its ladder): no blocks, a lower bound
    {
        const BasisSet::Complex_BS& bs=*BasisView();
        bs.ForEachBlock([&]<class U>(size_t, const BasisSet::Orbital_1E_IBS<U>* b)
            {z.blocks.push_back({b->GetNumFunctions(), std::is_same_v<U,double>});});
    }
    z.spinChannels = S.Polarized() ? 2 : 1;
    // A GGA collocates Phi and its three gradient tables on the mesh (the run's door, MakeGGAOrbitalTablesChooser, counts them alike)
    const RunOptions& opts=S.opts;
    const bool gga=qchem::Hamiltonian::IsDFT(*opts.model) && qchem::Hamiltonian::ConsumesDensityGradient(qchem::Hamiltonian::ModelToXC(*opts.model));
    z.tablesPerFunction = gga ? 4 : 1;
    return z;
}

std::optional<ResourceRefusal> SolidCalculation::AdmitReference(const AuditReferenceSize& size, const std::string& when,
                                                                const std::string& escape, const std::string& policyName,
                                                                const std::string& noun, const report::json& detail, bool warn, double reserveBytes) const
{
    const AuditFootprint  f=EstimateAuditFootprint(size, itsImp->setup->opts.solid.auditFootprint);
    ResourceRoom          a=QueryResourceRoom(itsImp->setup->opts.solid.memorySources);   // refuse on the FIXED room, warn on the live figure (user ruling 2026-11-27, option B)
    // POLICY XCPointsReleasedForReference (OpenWork row 287; was the Becke climb's alone, controller 2026-12-12): the point sets retention kept
    // across rounds are a CACHE held in this run's own bytes.  A reference that would RUN ON THE SWAP beside them takes their room first, at
    // EVERY admission door, so retention and admission read one ledger and a cache never pushes a measurement onto the swap.
    if (const double retained=itsImp->RetainedXCPointsBytes(); qchem::policy::ReleaseRetainedForReference(f.estimate+reserveBytes, a, retained))
    {
        const double swapBefore=ExpectSwap(f.estimate+reserveBytes, a).bytes;
        const double freed=itsImp->ReleaseRetainedXCPoints();
        a.ownBytes=std::max(0.0, a.ownBytes-freed);   // judged on the room they leave (an RSS re-read lags: the allocator keeps freed pages a while)
        a.ownSource+=std::format(" - {:.2f} GB of retained point sets released", freed/1.0e9);
        const double swapAfter=ExpectSwap(f.estimate+reserveBytes, a).bytes;
        constexpr double GB=1.0e9;   // decimal GB, as DescribeRoom
        const std::string why=std::format("the {} would swap {:.2f} GB beside {:.2f} GB of retained point sets; released, it swaps {:.2f} GB (the retained "
                                          "sets are a cache: rebuilt next round if room allows)", size.name, swapBefore/GB, freed/GB, swapAfter/GB);
        std::cout<<"["<<Tag()<<" audit memory] "<<why<<std::endl;
        policy::Report("XCPointsReleasedForReference", "the retained XC point sets are released before the "+size.name+" ("+when+")",
                       policy::Verdict::Choose, why, policy::Cost{.memoryBytes=freed},
                       report::json{{"freedBytes",freed},{"swapBeforeBytes",swapBefore},{"swapAfterBytes",swapAfter},{"estimateBytes",f.estimate}});
    }
    if (reserveBytes>0.0)
    {   // what the run WILL hold beside the reference and does not hold yet (its own XC tables, before BuildRun): counted as its own
        a.ownBytes+=reserveBytes;
        a.ownSource+=std::format(" + {:.2f} GB reserved for the run's own XC orbital tables, not built yet", reserveBytes/1073741824.0);
    }
    const FootprintVerdict v=Judge(f, a);
    if (v==FootprintVerdict::Fits || (v==FootprintVerdict::Warn && !warn)) return std::nullopt;   // a use of the swap is always said
    const ResourceRefusal r{f, a, when, escape, noun.empty() ? "the "+size.name : std::string()};
    const bool refuse = v==FootprintVerdict::Refuse;
    const SwapExpectation swap=ExpectSwap(f.estimate, a);
    std::ostringstream key; key<<size.name<<'|'<<size.rasterPoints<<'|'<<size.meshPoints<<'|'<<int(v);
    if (itsImp->footprintRowsFiled.insert(key.str()).second)
    {
        std::cout<<"["<<Tag()<<" audit memory] "<<(refuse ? "REFUSED ON RESOURCES: " : swap.Swaps() ? "WARNING (expected to swap): " : "WARNING (it may not fit): ")
                 <<r.Summary()<<(swap.Swaps() && !refuse ? "; "+swap.line : std::string())<<std::endl;
        const std::string reason = refuse
            ? "even the low end of the calibrated band (x "+std::to_string(f.cal.bandLow)+") exceeds the ceiling (the memory limit less this run's "
              "own, plus the swap), so it cannot finish on this machine; "+DescribeRoom(a)+"; "+escape
            : swap.Swaps()
            ? "its estimate exceeds the RAM room (the memory limit less this run's own) and the swap takes the rest: it is built and RUNS ON THE "
              "SWAP (user ruling 2026-12-12: refuse only beyond RAM + swap); "+swap.line+"; "+DescribeRoom(a)
            : "the high end of the calibrated band (x "+std::to_string(f.cal.bandHigh)+") exceeds the memory the scope has now or the fixed room, the "
              "low end does not: it is built, and may swap or be throttled; "+DescribeRoom(a);
        report::json numbers=Describe(f, a);
        if (detail.is_object()) numbers.update(detail);
        policy::Report(policyName, "the "+size.name+(noun.empty() ? "" : " "+noun)+" "+(refuse ? "is NOT built" : "is built")+" ("+when+")",
                       refuse ? policy::Verdict::Resource : policy::Verdict::Warn, reason, policy::Cost{.memoryBytes=f.estimate}, numbers);
    }
    return refuse ? std::optional<ResourceRefusal>(r) : std::nullopt;
}

std::optional<ResourceRefusal> SolidCalculation::PilotPreflight(bool runTablesHeld) const
{
    const SolidSetup& S=*itsImp->setup;
    if (S.planeWave || S.rastersResolved || itsImp->rastersSettled || !itsImp->ladder) return std::nullopt;
    // ROUND 0's two references, exactly as CalibrateRasters names and builds them (a geometry run on Becke carries the rungs).
    const qcMesh::MeshParams& xcCur=S.quadratureMesh;
    // EVERY run on a Becke mesh judges it (BeckePilotRoleOf: unstated climbs, stated is audited), energy or geometry, LDA or GGA, as the
    // molecule does (D-BECKE-ENERGY-AUDIT, controller 2026-11-24).  Until then an LDA energy run kept (40, 29) whatever eps said (OpenWork G2 (1)).
    const bool xcOnBecke = xcCur.cellKind==qcMesh::UnitCellKind::Becke;
    std::optional<qcMesh::MeshParams> xcAngular, xcRadial;
    if (xcOnBecke)
    {
        xcAngular=qcMesh::BeckeAngularRungAbove(xcCur, S.opts.solid.beckeLadder);
        xcRadial =qcMesh::BeckeRadialRungAbove(xcCur);
    }
    auto withRung=[this](std::string name, const std::optional<qcMesh::MeshParams>& rung) {return rung ? name+" + "+BeckeName(*rung) : name;};   // the round's names
    const std::string when="before the first SCF";
    // THE RUN'S OWN TABLES, reserved (lane S 2026-12-12): before BuildRun the run holds none of its XC orbital tables, so the live "own"
    // figure is ~0 and a reference that fits beside the bare run would not fit beside the run at round 0.  LiCoO2 PBE k222: the preflight
    // read 10.71 GB of room and admitted the 9.45 GB x + 8 reference, the run then built its 3.8 GB of tables, and round 0 refused the same
    // reference against 6.83 GB after the first SCF.  The reserve is the LOW end of the same calibrated model a reference is judged by
    // (the refusal reads every footprint at its low end): the raw count over-reads a plain mesh whose tail screen drops points (LiCoO2 L53:
    // BeckeMeshCost 389,600 points, 254,774 built, so the count 5.39 GB against ~3.6 GB held).
    const double reserve = runTablesHeld ? 0.0
                         : EstimateAuditFootprint(SizeOnRasters("run's own XC orbital tables", 0.0, nullptr), itsImp->setup->opts.solid.auditFootprint).Low();
    if (auto r=AdmitReference(SizeReference(withRung("pilot reference (x + "+std::to_string(int(kReferenceMargin))+")", xcAngular),
                                            ReferenceRasters(kReferenceMargin), 1.0, xcAngular ? &*xcAngular : nullptr), when, kPilotEscape,
                              "AuditReferenceMemory", "reference", report::json(), true, reserve)) return r;
    // The ball pair's ONE raster (BallPairRasters): the reference ball (twice the EFFECTIVE ball, RoundBallScale) on it, and the run's ball
    // too when R's rasters are not already it.
    const double up=RoundBallScale();
    const BasisSet::Gaussian::GPWTolerances ballRasters=BallPairRasters(1.0, up);
    if (!(ballRasters==ReferenceRasters(kReferenceMargin)))
        if (auto r=AdmitReference(SizeReference("density ball pair: the run's ball on the reference ball's rasters", ballRasters, 1.0, nullptr), when, kPilotEscape,
                                  "AuditReferenceMemory", "reference", report::json(), true, reserve)) return r;
    return AdmitReference(SizeReference(withRung(BallRefName(up), xcRadial), ballRasters, up, xcRadial ? &*xcRadial : nullptr), when, kPilotEscape,
                          "AuditReferenceMemory", "reference", report::json(), true, reserve);
}

std::optional<ResourceRefusal> SolidCalculation::AdmitRunRasters(const BasisSet::Gaussian::RasterLadderSizes& sizes, bool beforeTheLadder) const
{
    const SolidSetup& S=*itsImp->setup;
    if (S.planeWave || sizes.N.empty()) return std::nullopt;
    // WHY THE RASTER IS THIS SIZE, for the row: each level's divisions and cutoff, and the basis's steepest exponent -- the auto ball's
    // floor is cutoffFactor x alpha_max, read as the ladder reads it (its density's Resolution).
    report::json levels=report::json::array();
    for (size_t i=0;i<sizes.N.size();++i) levels.push_back({{"N",{sizes.N[i].x,sizes.N[i].y,sizes.N[i].z}},{"ecut",sizes.ecut.at(i)}});
    const double eps=BasisSet::Gaussian::GpwRasterLadder::kResolutionEps;
    report::json why{{"levels",levels},{"densityEcutStated",S.opts.solid.densityEcut},{"cutoffFactor",S.opts.solid.cutoffFactor.value()},
                     {"alphaMax",BasisSet::Gaussian::ExponentAtCutoff(itsImp->mol->MakeResolution(eps).cutoff, eps)},
                     {"blocksKnown",!beforeTheLadder}};
    std::string escape=std::string(itsImp->restoringASavedState ? "restore on a machine with more memory, or " : "")
                      +"state a smaller densityEcut, or use a basis matched to the pseudopotential (see policy PPBasisCoreMismatch)";
    if (S.recipe && S.opts.solid.densityEcut<0.0)   // an AUTO ball's floor: the basis file names which species carries the steepest exponent
    {
        const std::string file=S.recipe->file.empty() ? BasisSet::Gaussian::BasisName(S.recipe->data)+".bsd" : S.recipe->file;
        const auto steep=policy::SteepestExponents(file, S.pp->Species(*itsImp->lat->GetStructure()));
        report::json bySpecies=report::json::object();
        std::pair<std::string,double> top{"",0.0};
        for (const auto& [el, a] : steep) { bySpecies[el]=a; if (a>top.second) top={el, a}; }
        why["alphaMaxBySpecies"]=bySpecies;
        if (!top.first.empty())
            escape=std::format("the auto densityEcut floor (cutoffFactor x alpha_max) is set by {}'s steepest exponent {:.6g} bohr^-2 in {}; ",
                               top.first, top.second, file)+escape;
    }
    return AdmitReference(SizeOnRasters("run's own rasters and XC tables", sizes.Points(), nullptr),
                          beforeTheLadder ? "before its raster ladder is built" : "before the Hamiltonian is built",
                          escape, "RunRastersAndTablesMemory", "", why, /*warn*/!beforeTheLadder);
}

Outcome<SolidCalculation::GridAuditResult, ResourceRefusal> SolidCalculation::GridAudit(double referenceMargin) const
{
    using O=Outcome<GridAuditResult, ResourceRefusal>;
    const SolidSetup& S=*itsImp->setup;
    if (S.planeWave) throw std::invalid_argument("SolidCalculation::GridAudit: a plane-wave run has no raster to audit");
    if (!(referenceMargin>0.0)) throw std::invalid_argument("SolidCalculation::GridAudit: the reference must be FINER than the run (margin > 0)");
    qchem::report::Timed timed("postSCF: grid audit (reference basis + Hamiltonian + term matrices)");
    if (itsImp->pilotLastAudit && referenceMargin==kReferenceMargin && itsImp->pilotLastAuditGeneration==itsImp->dGeneration)
    {   // THE PILOT'S LAST ROUND measured exactly this: the same rasters against x + the same margin, at this D.  Say so, never re-measure.
        GridAuditResult R=*itsImp->pilotLastAudit;
        R.reference+=" (the pilot's last round, not re-measured)";
        std::cout<<"[grid audit] "<<R.reference<<": max|dH_ij| "<<R.maxAbsΔH<<", dE "<<R.ΔE<<" Ha"<<std::endl;
        qchem::report::Log("[grid audit] reused "+R.reference);
        return O::Ok(std::move(R));
    }
    const BasisSet::Gaussian::GPWTolerances ref=ReferenceRasters(referenceMargin);
    if (auto r=AdmitReference(SizeReference(RasterName(ref), ref, 1.0, nullptr), "postSCF gridAudit", kAuditEscape)) return O::Fail(std::move(*r));
    return O::Ok(CompareAtFixedD("gridAudit", MakeFixedDPoint(), ref, rvec3_t(0,0,0), RasterName(ref)));
}

ClientConsumes SolidCalculation::Consumes() const {return itsImp->consumes;}
SolidCalculation::RasterPilotCost  SolidCalculation::PilotCost() const
{
    RasterPilotCost c=itsImp->pilotCost;
    c.phiBuilds=itsImp->retiredPhiBuilds; c.gradBuilds=itsImp->retiredGradBuilds; c.imageBuilds=itsImp->retiredImageBuilds;
    for (const auto& e : itsImp->xcPoints)
    { c.phiBuilds+=e.store->PhiBuilds(); c.gradBuilds+=e.store->GradBuilds(); c.imageBuilds+=e.store->ImageBuilds(); }
    for (const auto& w : itsImp->retiredPhiStores) if (!w.expired()) c.retiredPhiStoresAlive++;
    return c;
}

std::shared_ptr<const SolidSetup> SolidCalculation::SizedSetup() const
{
    if (itsImp->setup->rastersResolved) return itsImp->setup;
    if (!itsImp->rastersSettled) throw std::logic_error("SolidCalculation::SizedSetup: the pilot audit has not settled the rasters (the run did not converge?)");
    return itsImp->setup->Regridded({.rastersResolved=true, .why="the raster pilot settled the rasters: every later point runs on them"});
}

// THE RUN'S COUNT ACROSS THE PILOT (user ruling 2026-12-17 on V-CALC-IMP step E item (1): "(a) count them, same as atom and molecule.  We
// want to move towards less \"odd man out\" situations."): each re-convergence runs a stage of its own (ConvergeStage -> IterateStage), which
// records ITS count; the run's count is the stage the pilot started from plus every re-convergence (a stopped one's too), as the atom's and
// the molecule's.  The audits and the climbs are fixed-D: no iterations.
void SolidCalculation::CalibrateRasters(const SCFParams& params)
{
    const size_t stageIterations=GraphIterations();
    const size_t pilotBefore=itsImp->pilotCost.reconvergeIterations;
    RunRasterPilot(params);
    const size_t pilotIterations=itsImp->pilotCost.reconvergeIterations-pilotBefore;
    CountStageIterations(stageIterations);
    CountPilotIterations(pilotIterations);
    if (pilotIterations>0)   // what IterationCount() answers, spelled out where the pilot made it differ from the stage's own
        std::cout<<"["<<Tag()<<" raster pilot] the run's SCF iterations: "<<stageIterations<<" (its stage) + "<<pilotIterations
                 <<" (the pilot's re-convergences) = "<<GraphIterations()<<std::endl;
}

void SolidCalculation::RunRasterPilot(const SCFParams& params)
{
    const qchem::report::Phase censusPhase("pilot");   // the cost census: the pilot's re-convergences and audits read "pilot/..." under their stage
    namespace G   = BasisSet::Gaussian;
    namespace L3  = BasisSet::Lattice;
    namespace rpt = qchem::report;
    if (itsImp->setup->rastersResolved || itsImp->rastersSettled) return;
    const std::string tag="["+Tag()+" raster pilot] ";
    if (itsImp->resourceRefusal)
    {
        std::cout<<tag<<"SKIPPED: refused on resources ("<<itsImp->resourceRefusal->when<<")"<<std::endl;
        return;
    }
    if (!itsImp->converged)
    {
        std::cout<<tag<<"SKIPPED: the SCF did not converge, so there is no D to audit -- the rasters stay the ball's own"<<std::endl;
        return;
    }
    // THE TARGET, by what the client consumes (user ruling 2026-10-31): an energy run holds each raster term's |dE| to eps x the atom
    // count; a geometry run holds its max|dH_ij| to eps (the energy error cancels inside Tr D dH, M2c verdict 3).
    const G::ClientConsumes c=itsImp->consumes;
    const bool   onH   =c==G::ClientConsumes::MatrixElements;
    const size_t nAtoms=itsImp->lat->GetUnitCell().GetNumAtoms();
    const double target=itsImp->setup->opts.solid.grid.Target(c, nAtoms);
    // THE BECKE CLIMB'S MEASURE FOLLOWS THE CLIENT (user ruling 2026-11-21, option A): a geometry run's climb settles on max|dH_xc| <= eps, an
    // ENERGY run's (LDA or GGA since D-BECKE-ENERGY-AUDIT) on |dE_xc| between rungs <= eps x atoms -- every other term of an energy run is judged on its energy.  max|dH_xc| is still
    // MEASURED and REPORTED on an energy run, beside dE_xc (ruling part 1), but does not steer it.  WHY not max|dH| there: NaF Gamma PBE at eps 1e-5
    // climbed (100, L53) -> (140, GL89) on it in 93 min and ended NOT SETTLED (L53/L65 8.7e-5, L65/GL77 2.3e-5, GL77/GL89 1.1e-4) while its
    // energy sat within 1 uHa of CP2K from L65 on (GPW_NaF.Γ_Becke_PBE_CP2K_Long).  The max|dH_xc| floor (~3.5e-5 per element from GL53 to GL89,
    // probed at one fixed D, side-session note lane-s-GGA-design.md §11a): GGA-ONLY (LDA on the same meshes converges to 7e-9), in the w half,
    // on diffuse x diffuse pairs only (the empty Na p, F's most diffuse p), symmetry-forbidden elements included; not the partition (Becke
    // orders 2/3/5, SSF, modified Becke), not the image cut, not radial (that converges, 1.8e-5 -> 1.7e-6 from nR 100 to 200).  OpenWork row.
    const double xcTarget=target;
    const qcMesh::MeshParams xcEntry=itsImp->setup->quadratureMesh;   // where the XC mesh entered: the policy row below names it beside where it ends
    qchem::report::Timed timed("postSCF: raster pilot (reference basis + audit; re-converge when a raster rises)");
    const std::streamsize prec0=std::cout.precision();
    report::FormatGuard keepFormat(std::cout);   // exact restore on every exit (prec0 alone missed the flags and the early returns)
    std::cout<<tag<<"sizing the rasters to "<<std::defaultfloat<<std::setprecision(3)<<target<<std::setprecision(prec0)<<" Ha "   // a fixed left on cout printed 1e-5 as 0.000
             <<(onH ? std::string("per matrix element (max|ΔH_ij|): a geometry run")
                    : "per raster term's energy (eps x "+std::to_string(nAtoms)+" atoms): an energy run")<<std::endl;
    rpt::json rounds=rpt::json::array();
    // THE PILOT'S SCOPE (D-REPORT-TREE-REVIEW A1, lane G's review via the controller, 2026-12-03): everything the pilot does from here -- its
    // audits, its policy rows, and each round's REBUILD and RE-CONVERGENCE -- files under `gridPilot` (B4; it was `rasterPilot`), so the nesting shows that the pilot
    // caused them.  Before, the rebuild wrote basis/grids/hamiltonian/scf/result at the run ROOT beside the first build, and the re-converged
    // `result` overwrote the first SCF's (one key, two writers).  Now the run's own SCF files `scf.result` and each re-convergence
    // `gridPilot.reconvergences[i].scf.result` (no run-root result at all: user ruling 2026-12-03); the run's ANSWER is asked of the run.
    // ONE NAME FOR ONE ROLE (D-REPORT-TREE-REVIEW B4, lane B 2026-12-03): the grid pilot is `gridPilot` in every facade (it was atomPilot /
    // xcMeshPilot / rasterPilot), with `sizes` saying which grid it sizes, so a reader finds it under one key.
    rpt::Scope pilotScope("gridPilot");
    rpt::Set("sizes", "rasters");
    UniformXCDemand xcDemand;   // the uniform XC term's L0 demand (qchem.RasterPilotXC says why)
    bool xcOver=false;                                  // the XC term was over its target in the last round audited
    bool xcStalled=false;                               // ... and raising L0 is refuted (UniformXCDemand::Stalled; it blocks SETTLED, honestly)
    bool xcStatedOver=false;                            // a STATED Becke mesh was over its target in the last round (honoured, reported)
    double xcStatedMiss=0.0;                            // ... its worst tail estimate there
    std::optional<std::pair<std::string,double>> ballBefore;    // (ball, its difference) one round back
    bool ballStatedOver=false;                          // a STATED densityEcut was over its target in the last round (honoured, reported)
    double ballStatedMiss=0.0;                          // ... its tail estimate there
    bool metEveryTarget=false;                          // the SETTLED line, not the round cap, ended the ladder
    // THE BALL BEFORE THE HARTREE RASTER (lane B 2026-12-01, controller-approved design; lane H's LiCoO2 PBE+U k222).  The ball is the Hartree
    // term's G-space quadrature and the density raster its real-space one, so the raster row read through a ball that MISSES eps measures the
    // ball's truncation too: a Hartree reading is trusted iff its ball meets eps.  LiCoO2 round 0: ball off 0.407 Ha at cutoffFactor 2, the
    // Hartree row (0.373 Ha at x 3.958, C 0.315 Ha) demanded x 17.57 and a raster only ratchets up, so the run kept it; its settled-ball
    // reading (round 2, cutoffFactor 8, C 2.05e-2 Ha) demands x ~14.2.  The reading is not biased one way: on GPW_O2Box C read 0.617 / 0.087
    // / 0.548 Ha at cutoffFactor 2 / 4 / 8 (the last settled).  So a round whose ball doubles DEFERS the Hartree raster demand (policy row
    // PilotHartreeAtWrongBall; a round whose ball CLIMBS at its D, qchem.RasterPilotBall, moves the ball too and defers the same way) and the
    // first round whose ball meets eps applies its own clean demand (PilotHartreeAtSettledBall).  Every other
    // term is judged as before (V_long's C moved 2.5x across LiCoO2's ball change, not 15-270x; the Becke XC reads rho from D).
    // NO LOWERING: a raise the pilot applies was read at a ball that met eps, so it is clean even if the ball later doubles for its own miss
    // (GPW_Na.k222s: re-deriving such a raise at the bigger ball cost a round and changed no grid -- the bigger ball's own raster was finer).
    struct DeferredHartree { int round; double demand; std::string ball; double ballMiss; };
    std::optional<DeferredHartree> hartreeDeferred;     // the last deferred demand, until a clean round replaces it (its row says by what)
    // SELECTOR A (policy SolidXCRouteSwitched, qchem.XCRoutePolicy): a run whose setup tried the uniform XC route first leaves it for the Becke
    // mesh when its XC term is over eps with no uniform knob left.  The switch starts a NEW ladder: the Becke climb's round-0 rule (a full climb at this D) and the round
    // budget count from it, so a route is never starved by the rounds the other spent (2 x kPilotRounds in all, at most).
    int  routeRound0=0;                                 // the round at which the current XC route entered
    std::optional<BeckeMeshClimb> xcClimbBefore;      // the previous round's Becke climb, at its D: a confirming round carries its ratios
    bool switchedToBecke=false;                         // the pilot left the uniform route (the policy rows below say so)
    std::string rastersBefore;                          // the rasters of that round (the switch row names both)
    // THE CONDITIONING VERDICT'S MEMORY (policy ConditioningVerdict, qchem.ConditioningVerdictPolicy; user ruling 2026-12-17): the previous
    // round's (raster x, alias max|δε_u|), so a second round fits the near-null shift's decay instead of assuming the floor.
    std::optional<std::pair<double,double>> conditioningBefore;
    for (int round=0;; ++round)
    {
        xcStatedOver=false; xcStatedMiss=0.0; ballStatedOver=false; ballStatedMiss=0.0;   // a stated grid is judged at the round that ends the pilot
        const G::RasterExponents x=itsImp->ladder->DeliveredRasterExponents();
        const double xV = x.vlocLong>0.0 ? x.vlocLong : x.density;   // no own V_long ladder (the kappa-sweep path): the density's
        // TWO REFERENCES A ROUND, FOUR AUDITS.  On a Becke mesh the XC term depends on the mesh alone: only the delta fit is admitted there (AdmitVxc), and it
        // samples rho straight from D, so neither a raster nor the ball reaches it (the audits' Exc rows read exactly 0 at the run's own mesh).  Every other term
        // depends on the rasters and the ball alone.  So the raster reference also carries the angular rung, the ball reference the radial one, and each term is
        // read from the reference that moved it.  Four separate references built the run's own 259200-point mesh twice a round to compare it with itself
        // (MnO geometry, 2026-11-05: 6 of the stage's 15 mesh builds).  An admitted PlaneWave fit on Becke would break this: it would put a raster under XC.
        const qcMesh::MeshParams& xcCur=itsImp->setup->quadratureMesh;
        const bool xcOnBecke=xcCur.cellKind==qcMesh::UnitCellKind::Becke;   // every run on Becke judges it, as PilotPreflight (D-BECKE-ENERGY-AUDIT)
        std::optional<qcMesh::MeshParams> xcAngular, xcRadial;
        if (xcOnBecke)
        {
            xcAngular=qcMesh::BeckeAngularRungAbove(xcCur, itsImp->setup->opts.solid.beckeLadder);
            xcRadial =qcMesh::BeckeRadialRungAbove(xcCur);
        }
        auto withRung=[this](std::string name, const std::optional<qcMesh::MeshParams>& rung) {return rung ? name+" + "+BeckeName(*rung) : name;};
        // The two rungs' XC H_run - H_rung (the Becke climb's first cache entries) and the ball reference's Hartree H_run - H_2C (the ball
        // climb's first, qchem.RasterPilotBall): keyed by the term's energy entries, as CompareAtFixedD fills them.
        TermΔH ΔHangular, ΔHradial;
        if (xcAngular) ΔHangular["Exc"];
        if (xcRadial)  ΔHradial["Exc"];
        ΔHradial["Eee"];
        // THE BALL PAIR'S ONE RASTER (BallPairRasters, controller ruling 2026-12-11): the x 2 ball is built on it, and so is the run's ball
        // it is read against -- R itself when R's rasters already reach it (the usual case: a small ball's own raster is under x + 8), else one
        // more reference.  The ball's reading is then the two references' difference, through the run (H(a) - H(b) = ΔH_b - ΔH_a).
        const double ballUp=RoundBallScale();   // twice the EFFECTIVE ball (controller ruling 2026-12-11, A): never a pair reaching one G set
        const G::GPWTolerances ballRasters=BallPairRasters(1.0, ballUp);
        const bool ballPairOnR=ballRasters==ReferenceRasters(kReferenceMargin);
        TermΔH ΔHballLow{{"Eee",{}}};
        if (ballPairOnR) ΔHangular["Eee"];
        // THE AUDIT RSS POLICY, EVERY ROUND (OpenWork (e)): round 0 repeats the preflight's sizes at the run's real usage; a raised round's
        // references are knowable only now.  A refusal keeps the converged run and this record, and ends the pilot NOT SETTLED.
        {
            const std::string when="pilot round "+std::to_string(round);
            std::optional<ResourceRefusal> r=AdmitReference(SizeReference(withRung("pilot reference (x + "+std::to_string(int(kReferenceMargin))+")", xcAngular),
                                                                          ReferenceRasters(kReferenceMargin), 1.0, xcAngular ? &*xcAngular : nullptr), when, kPilotEscape);
            if (!r && !ballPairOnR)
                r=AdmitReference(SizeReference("density ball pair: the run's ball on the reference ball's rasters", ballRasters, 1.0, nullptr), when, kPilotEscape);
            if (!r) r=AdmitReference(SizeReference(withRung(BallRefName(ballUp), xcRadial), ballRasters, ballUp, xcRadial ? &*xcRadial : nullptr),
                                     when, kPilotEscape);
            if (r)
            {
                std::cout<<tag<<"round "<<round<<"  REFUSED ON RESOURCES: the pilot stops here, NOT SETTLED -- "<<r->Summary()<<std::endl;
                rounds.push_back({{"round",round},{"rasters",RasterName(itsImp->setup->opts.solid.tolerances)},{"refused",Describe(r->footprint, r->room)}});
                itsImp->resourceRefusal=std::move(r);
                break;
            }
        }
        // The raster reference carries the angular rung, when the mesh can be built there: an invariant mesh needs every site's rule at that
        // degree (MeshMaker::AngularRuleOn).  A site without one leaves the rasters still to judge, so the reference goes without the rung and
        // the climb below ends the angular axis, unaudited (never settled).
        if (xcAngular)
            if (auto rule=itsImp->meshMaker->AngularRuleOn(xcAngular->angularDegree, *itsImp->symmetry); !rule)
            {
                std::cout<<tag<<"round "<<round<<"  the angular rung "<<BeckeName(*xcAngular)<<" cannot be built on this run's invariant mesh (site "
                         <<rule.Error().site<<" has no rule of degree "<<rule.Error().degree<<"): the rasters are judged without it"<<std::endl;
                xcAngular.reset();
            }
        // THE ROUND'S FIXED D, restored on the run's basis ONCE: both references and every climb rung below compare against this one density
        // (FixedDPoint), released before the round's re-convergence rebuilds the basis.
        FixedDPoint fixedD=MakeFixedDPoint();
        const GridAuditResult R =CompareAtFixedD("gridPilot", fixedD, ReferenceRasters(kReferenceMargin), rvec3_t(0,0,0), withRung("pilot reference (x + "+std::to_string(int(kReferenceMargin))+")", xcAngular),
                                                 xcAngular ? &*xcAngular : nullptr, 1.0, &ΔHangular);
        const GridAuditResult Bl=CompareAtFixedD("gridPilot", fixedD, ballRasters, rvec3_t(0,0,0), withRung(BallRefName(ballUp), xcRadial), xcRadial ? &*xcRadial : nullptr, ballUp,
                                                 &ΔHradial);
        // The ball pair's lower member: R (same rasters, the run's ball), or its own reference on the pair's rasters.
        std::optional<GridAuditResult> ballLowOwn;
        if (ballPairOnR) ΔHballLow["Eee"]=std::move(ΔHangular["Eee"]);
        else ballLowOwn=CompareAtFixedD("gridPilot", fixedD, ballRasters, rvec3_t(0,0,0), "density ball pair: the run's ball on the reference ball's rasters", nullptr, 1.0, &ΔHballLow);
        const GridAuditResult& ballLow = ballLowOwn ? *ballLowOwn : R;
        // THE CONDITIONING VERDICT (policy ConditioningVerdict; user ruling 2026-12-17 "1. yes"): the basis's near-null overlap directions read
        // on BOTH rung kinds at this D -- the ALIAS pair (R: the run against x + 8) and the BALL pair (Bl against ballLow, one raster: per
        // direction the difference of their readings) -- against the frontier (the converged gap, or the smearing width) and the target.  It
        // demands the raster x the measured decay predicts, or a ball doubling, or refuses at the cap (it then throws policy::Refused).  The
        // stationarity jump of JudgeRasterTerm takes its x (it used ln(1/lambda_min), the wrong scale: dense-d measures 2e-3 at x 14, not 8e-7).
        const policy::ConditioningDecision conditioning=[&]
        {
            policy::ConditioningInputs in;
            // Each rung kind reads ONLY the terms it varies: a reference that also carries an XC mesh rung (R the angular, Bl the radial)
            // must not count the Becke mesh's change as the raster's or the ball's.  The alias: V_loc long, Hartree, and the XC when it sits
            // on the uniform raster; the ball: the Hartree term, its own quadrature (as the ball's energy reading).
            auto mask=[&](bool ball)
            {
                std::vector<bool> m;
                for (const auto& T : R.terms)
                    m.push_back(ball ? T.entries=="Eee"
                                     : (T.entries=="Eee" || T.label.find("LONG-range")!=std::string::npos || (T.entries=="Exc" && !xcOnBecke)));
                return m;
            };
            auto reading=[](const std::vector<NearNullRow>& rows, const std::vector<NearNullRow>* minus, const std::vector<bool>& use)
            {
                policy::NearNullReading r;
                if (minus && minus->size()!=rows.size()) throw std::logic_error("CalibrateRasters: the ball pair's near-null readings list different directions");
                auto part=[&](const NearNullRow& row){ double v=0.0; for (size_t t=0;t<row.byTerm.size() && t<use.size();t++) if (use[t]) v+=row.byTerm[t]; return v; };
                for (size_t i=0;i<rows.size();i++)
                {
                    const double sh=part(rows[i])-(minus ? part((*minus)[i]) : 0.0);
                    r.occShift+=std::fabs(rows[i].occ*sh);
                    if (std::fabs(sh)>r.maxShift)
                    {
                        r.maxShift=std::fabs(sh); r.lambda=rows[i].lambda; r.weyl=rows[i].weyl;
                        r.where="spin "+rows[i].spin+", block "+std::to_string(rows[i].block);
                    }
                }
                return r;
            };
            in.alias=reading(R.nearNull, nullptr, mask(false));
            in.ball=reading(Bl.nearNull, &ballLow.nearNull, mask(true));
            in.xRun=x.density;
            in.before=conditioningBefore;
            in.smeared=params.SmearingkT>0.0;
            const SCFIterator::IterationRow* last=LastRow();
            const double gap=last ? last->ValueOf("gap") : 0.0;
            // THE FRONTIER: the gap; the smearing width only when the gap closes below it (a metal) -- a smeared run with a real gap
            // (beta-MnO2 dense-d: kT 1e-3 beside a 64 mHa gap) is held to its gap, as the ruling's "the gap (kT for a metal)".
            const double g = gap>0.0 && gap<1e10 ? gap : 0.0;
            in.smeared = in.smeared && g<params.SmearingkT;
            in.frontier = in.smeared ? params.SmearingkT : g;
            in.target=target;
            in.ballStated=itsImp->setup->opts.solid.densityEcut>0.0;
            in.lambdaMin=BasisSet::MinOverlapEigenvalue(*BasisView());
            const policy::ConditioningDecision d=policy::JudgeConditioning(in);
            conditioningBefore=std::pair{in.xRun, in.alias.maxShift};
            return d;
        }();
        // R is GridAudit(kReferenceMargin) at this D exactly when its reference carries no XC rung (a postSCF gridAudit keeps the run's mesh).
        if (xcAngular) itsImp->pilotLastAudit.reset();
        else
        {   // the round's own name, then the rasters it measured (a reader of the reused audit sees both)
            itsImp->pilotLastAudit=R;
            itsImp->pilotLastAudit->reference=R.reference+" = "+RasterName(ReferenceRasters(kReferenceMargin));
            itsImp->pilotLastAuditGeneration=itsImp->dGeneration;
        }
        G::GPWTolerances t=itsImp->setup->opts.solid.tolerances;
        double dDens=0.0, dV=0.0, dXC=0.0;
        double dHartree=0.0;                  // the Hartree row's raster demand: applied only at a ball that meets eps (see "THE BALL BEFORE")
        double hartreeD=0.0, hartreeX=0.0;    // its reading this round (delivered, at x), for a re-derivation
        double xcUniformRaster=0.0;   // the uniform XC term's raster-reference reading this round (selector A reads it; 0 on Becke)
        rpt::json terms=rpt::json::array();
        std::cout<<std::scientific<<std::setprecision(3);
        for (const auto& T : R.terms)
        {
            double* demand=nullptr; double xRun=0.0; const char* which=nullptr;
            if      (T.label.find("LONG-range")!=std::string::npos) { demand = x.vlocLong>0.0 ? &dV : &dDens; xRun=xV; which="Ven_PP_Long"; }
            else if (T.entries=="Eee")                              { demand=&dHartree; xRun=x.density; which="Vee_Fit"; }
            else if (T.entries=="Exc" && T.maxAbsΔH>0.0 && !xcOnBecke)   // on Becke this row is the angular rung's, read below
            {
                // THE ONE XC KNOB (user ruling 2026-11-26): the uniform XC term's QUADRATURE error is L0's, so the pilot raises L0 alone
                // (qchem.RasterPilotXC).  The density's interpolation onto L0's points is the SAMPLER's to certify (AuditXCSampler), never
                // a pilot knob: at a fixed L0 the density raster moved E by 34 nHa on MnO, 5 nHa on Si, 1.2 uHa on Na k222s (2026-11-26).
                const double d=onH ? T.maxAbsΔH : std::fabs(T.ΔE);
                const UniformXCDemand::Verdict v=xcDemand.Round(x.xcL0, d, target);
                if (v.refuted)
                    std::cout<<tag<<"round "<<round<<"  XC: L0 rose and the error did not fall (now "<<d<<"): raising L0 does not answer it"<<std::endl;
                xcOver=v.over;
                xcStalled=xcDemand.Stalled();
                xcUniformRaster=std::max(xcUniformRaster, d);   // selector A's raster-reference reading of the uniform XC term
                dXC=std::max(dXC, v.needL0);
                const double C=d/(std::pow(x.xcL0,3.0)*std::exp(-x.xcL0));   // the measured scale under the rigorous shape (a report column)
                const char* which=xcDemand.L0Refuted() ? "Vxc_DFT on L0 (refuted)" : "Vxc_DFT on L0 (MEASURED)";   // the console's label
                std::cout<<tag<<"round "<<round<<"  "<<std::setw(24)<<std::left<<which<<std::right<<" delivered "<<d<<" at x "<<std::defaultfloat
                         <<std::setprecision(4)<<x.xcL0<<std::scientific<<std::setprecision(3)<<"  (C = "<<C<<" Ha)  ";
                if (v.needL0>0.0) std::cout<<"OVER: demands x "<<std::defaultfloat<<std::setprecision(4)<<v.needL0<<std::scientific<<std::setprecision(3)<<std::endl;
                else if (xcOver)  std::cout<<"OVER, and raising L0 is refuted (no demand)"<<std::endl;
                else              std::cout<<"meets "<<target<<std::endl;
                terms.push_back({{"term","Vxc_DFT"},{"operator","Vxc"},{"l0",xcDemand.L0Refuted() ? "refuted" : "measured"},
                                 {"delivered",d},{"x",x.xcL0},{"C",C},{"demand",v.needL0}});
                continue;
            }
            if (!demand) continue;   // an analytic term: nothing on a raster
            const double d   =onH ? T.maxAbsΔH : std::fabs(T.ΔE);
            if (T.entries=="Exc") xcUniformRaster=std::max(xcUniformRaster, d);
            if (demand==&dHartree && d>=hartreeD) { hartreeD=d; hartreeX=xRun; }
            const double C   =d/(std::pow(xRun,3.0)*std::exp(-xRun));             // the measured scale under the rigorous shape
            const RasterTermVerdict v=JudgeRasterTerm(T, xRun, target, onH, params.MinFD, conditioning.xRaster);
            const double need=v.need;
            const bool unstationary=v.unstationary;
            *demand=std::max(*demand, need);
            std::cout<<tag<<"round "<<round<<"  "<<std::setw(24)<<std::left<<which<<std::right<<" delivered "<<d<<" at x "<<std::defaultfloat
                     <<std::setprecision(4)<<xRun<<std::scientific<<std::setprecision(3)<<"  (C = "<<C<<" Ha)  [ΔH,D] "<<T.fdΔ<<"  ";
            if (need>0.0) std::cout<<"OVER"<<(unstationary ? " (stationarity: [ΔH,D] above the stage's [F,D] gate)" : "")<<": demands x "
                                   <<std::defaultfloat<<std::setprecision(4)<<need<<std::scientific<<std::setprecision(3)<<std::endl;
            else          std::cout<<"meets "<<target<<std::endl;
            terms.push_back({{"term",which},{"operator",std::string(which).substr(0,std::string(which).find('_'))},{"delivered",d},{"x",xRun},{"C",C},{"fdDelta",T.fdΔ},{"stationary",!unstationary},{"demand",need}});
        }
        // THE BECKE XC MESH on a run whose client consumes H (no raster: its own nested ladder).  BeckeXCParams() is calibrated on the
        // ENERGY; a displacement reads H (lane B, NaF/LiF 2026-11-01: (20, 2, 24) 4-10x wrong on a 0.1 bohr curvature), so the mesh is held
        // to max|dH_xc| <= target against the next rung at this D.  An atom-centred mesh moves with the atoms: the egg-box cannot see it.
        std::optional<qcMesh::MeshParams> quadratureMeshNext;
        std::string xcLadderEnd;   // an axis with no finer rung: nothing checks it, so it blocks SETTLED, honestly
        if (xcOnBecke)
        {
            // THE ONE-ROUND CLIMB (lane B, 2026-11-07; qchem.Mesh.BeckeClimb, the rule this loop used to walk one rung per round).  An unstated
            // mesh climbs the nested ladder to SETTLED at THIS D, with no re-convergence between rungs: MnO from the smallest rung was 7 raises,
            // so 7 re-convergences, and the seed test's addendum replays this rule at one fixed D (6 of 6 climbs meet eps;
            // doc/Records/SeedTestReport.md).  Round 0 climbs; every later round, at the re-converged D, is the CONFIRMING audit (one raise at
            // most).  A STATED mesh is audited on both axes and never raised.  ONE RUNG PER AXIS, the axis further over moves (the angular and
            // the radial error have different shapes and different largest elements, 2026-11-05).
            // Every rung pair is compared THROUGH the run: H(a) - H(b) = (H_run - H(b)) - (H_run - H(a)), each mesh sampled once at this D and
            // cached (the round's two references seed the cache, so a mesh that meets the target at once costs no extra build).  The XC term on
            // Becke depends on the mesh alone (above), so a reference on the run's own rasters isolates it.  A confirming round CARRIES the round
            // before's ratio for the same rung pair (its other difference, at that D, re-formed with this round's d1; lane S 2026-12-04): MnO's
            // 12-op site has no invariant rung past L53, so without it every imposed MnO run's confirming audit ended unaudited on the L47 round 0
            // had confirmed with r 0.07, and NaF rebuilt its L77 look-ahead reference.
            const bool stated=itsImp->setup->opts.quadratureMesh->cellKind!=qcMesh::UnitCellKind::Auto && !itsImp->setup->opts.quadratureMeshKindOnly;   // the kind alone: sized
            auto key=[this](const qcMesh::MeshParams& m)
            {
                std::ostringstream os; os<<BeckeName(m)<<" rot "<<std::setprecision(17)<<m.angRot<<" kind "<<int(m.angular);
                return os.str();
            };
            std::map<std::string, std::vector<hmat_t<dcmplx>>> ΔHof;   // keyed by the rung's spelling (never a pointer); empty = the run itself
            ΔHof[key(xcCur)]={};
            if (xcAngular) ΔHof[key(*xcAngular)]=std::move(ΔHangular["Exc"]);
            if (xcRadial)  ΔHof[key(*xcRadial)] =std::move(ΔHradial["Exc"]);
            // ... and each mesh's E_xc - E_xc(run) at this D (the audit's Exc rows: E_run - E_reference, so the reference's own is minus it)
            auto excOf=[](const GridAuditResult& a){double e=0.0; for (const auto& T : a.terms) if (T.entries=="Exc") e-=T.ΔE; return e;};
            std::map<std::string, double> ΔEof;
            ΔEof[key(xcCur)]=0.0;
            if (xcAngular) ΔEof[key(*xcAngular)]=excOf(R);
            if (xcRadial)  ΔEof[key(*xcRadial)] =excOf(Bl);
            int built=0;   // references the climb built beyond the round's two
            // A climb rung the audit RSS policy refuses: the distance answers the refusal as a VALUE (qchem.Climb ends the climb Refused, NOT
            // SETTLED, at the last rung measured) and the pilot keeps its full account here for the report.
            std::optional<ResourceRefusal> climbRefusal;
            auto ΔHat=[&](const qcMesh::MeshParams& m) -> const std::vector<hmat_t<dcmplx>>*
            {
                if (auto it=ΔHof.find(key(m)); it!=ΔHof.end()) return &it->second;
                if (auto r=AdmitReference(SizeReference("Becke climb: "+BeckeName(m), itsImp->setup->opts.solid.tolerances, 1.0, &m),
                                          "Becke climb, pilot round "+std::to_string(round), kPilotEscape))
                {
                    climbRefusal=std::move(r);
                    return nullptr;
                }
                TermΔH d{{"Exc",{}}};
                ΔEof[key(m)]=excOf(CompareAtFixedD("gridPilot", fixedD, itsImp->setup->opts.solid.tolerances, rvec3_t(0,0,0), "Becke climb: "+BeckeName(m), &m, 1.0, &d));
                ++built;
                return &ΔHof.emplace(key(m), std::move(d["Exc"])).first->second;   // std::map: references stay valid across later inserts
            };
            using Distance=Outcome<ClimbDifference, ClimbRefusal>;
            auto refused=[&]{return Distance::Fail({climbRefusal->Summary()});};
            const BeckeMeshDistance distanceH=[&](const qcMesh::MeshParams& a, const qcMesh::MeshParams& b) -> Distance
            {
                const auto* pa=ΔHat(a); if (!pa) return refused();
                const auto* pb=ΔHat(b); if (!pb) return refused();
                const auto& da=*pa;
                const auto& db=*pb;
                if (!da.empty() && !db.empty() && da.size()!=db.size())
                    throw std::logic_error("CalibrateRasters: two Becke references hand back different XC block lists");
                double worst=0.0;
                for (size_t k=0;k<std::max(da.size(), db.size());k++)
                {
                    const size_t n = da.empty() ? db[k].rows() : da[k].rows();
                    for (size_t r=0;r<n;r++) for (size_t c=r;c<n;c++)
                    {
                        const dcmplx x = (db.empty() ? dcmplx(0.0) : db[k](r,c)) - (da.empty() ? dcmplx(0.0) : da[k](r,c));
                        worst=std::max(worst, std::abs(x));
                    }
                }
                return Distance::Ok(worst);
            };
            const BeckeMeshDistance distanceE=[&](const qcMesh::MeshParams& a, const qcMesh::MeshParams& b) -> Distance
            {
                if (!ΔHat(a) || !ΔHat(b)) return refused();   // builds (and caches) both, as the H distance would
                return Distance::Ok(std::fabs(ΔEof.at(key(b))-ΔEof.at(key(a))));
            };
            const BeckeMeshDistance& distance = onH ? distanceH : distanceE;
            const char* measure = onH ? "max|dH_xc|" : "|dE_xc|";
            const int cap = BeckePilotMaxRaises(BeckePilotRoleOf(stated), round-routeRound0);   // THE rule (qchem.Mesh.BeckeClimb), as the molecule; a switched route's first round climbs
            const BeckeAngularRuleQuery ruleOn=[this](int degree){return itsImp->meshMaker->AngularRuleOn(degree, *itsImp->symmetry);};
            // POLICY ClimbCertificateUnaffordable (controller ruling 2026-12-12, LiCoO2 cloud day 23): a climb reference only buys a
            // CERTIFICATE, so it is judged on the footprint ESTIMATE, never the band's low end, against RAM + swap (the user's swap ruling the
            // same day superseded "against RAM": one that fits only in swap is built, and AdmitReference's row says what it will swap).  One that does not fit is a MISSING rung: the audit rung ends its axis unaudited, a look past ends the
            // chain OPEN (rule (A)), and the run goes on where it is (WARN AND RUN).  On the 30 GB box LiCoO2's L89 look past needed 26.2 GB
            // against 16.6 GB of room and refused the RUN 30 minutes in; the run itself fits at L53.  The run's own refusal (the raise below)
            // keeps the low end.  A reference already built costs nothing more.
            const BeckeRungAffordable affordable=[&](const qcMesh::MeshParams& m) -> std::optional<std::string>
            {
                if (ΔHof.contains(key(m))) return std::nullopt;
                const AuditReferenceSize size=SizeReference("Becke climb: "+BeckeName(m), itsImp->setup->opts.solid.tolerances, 1.0, &m);
                const AuditFootprint f=EstimateAuditFootprint(size, itsImp->setup->opts.solid.auditFootprint);
                const ResourceRoom room=QueryResourceRoom(itsImp->setup->opts.solid.memorySources);
                if (f.estimate<=room.Ceiling()) return std::nullopt;   // RAM + swap (user ruling 2026-12-12): a look past that fits only in swap is built, with its WARN
                constexpr double GB=1073741824.0;
                const std::string why=std::format("skipped: estimate {:.1f} GB > RAM + swap {:.1f} GB (RAM room {:.1f} GB, swap {:.1f} GB); band {:.1f}-{:.1f} GB",
                                                  f.estimate/GB, room.Ceiling()/GB, room.Fixed()/GB, room.swap.bytes/GB, f.Low()/GB, f.High()/GB);
                report::json numbers=Describe(f, room);
                numbers["mesh"]=BeckeName(m);
                policy::Report("ClimbCertificateUnaffordable", "the "+size.name+" reference is NOT built (pilot round "+std::to_string(round)+")",
                               policy::Verdict::Warn, why+": a climb reference only buys a certificate, so it is judged on the estimate, not the "
                               "band's low end; the rung counts as missing (its axis ends unaudited, or its chain OPEN), and the run goes on; "
                               +DescribeRoom(room), policy::Cost{.memoryBytes=f.estimate}, numbers);
                std::cout<<tag<<"round "<<round<<"  Becke climb: "<<BeckeName(m)<<"'s reference is not built, "<<why<<std::endl;
                return why;
            };
            BeckeMeshClimb climbed=ClimbBeckeMesh(xcCur, xcTarget, itsImp->setup->opts.solid.beckeLadder, distance, cap, ruleOn,
                                                  xcClimbBefore ? &*xcClimbBefore : nullptr, affordable, round);
            if (climbed.result.end==ClimbResult::End::Refused)
            {
                std::cout<<tag<<"round "<<round<<"  REFUSED ON RESOURCES in the Becke climb: the pilot stops here, NOT SETTLED -- "<<climbRefusal->Summary()<<std::endl;
                rounds.push_back({{"round",round},{"rasters",RasterName(t)},{"terms",terms},{"refused",Describe(climbRefusal->footprint, climbRefusal->room)}});
                itsImp->resourceRefusal=std::move(*climbRefusal);
                break;
            }
            xcClimbBefore=climbed;
            const ClimbResult& climb=climbed.result;
            auto M=[&](const ClimbPoint& p) -> const qcMesh::MeshParams& {return climbed.Mesh(p);};
            for (const ClimbStep& step : climb.steps)
            {
                std::cout<<tag<<"round "<<round<<"  "<<std::setw(24)<<std::left<<(std::string("XC mesh, ")+step.axisName)<<std::right<<" delivered "<<std::scientific
                         <<std::setprecision(3)<<measure<<" "<<step.delivered<<" (tail estimate "<<step.tailEstimate<<")";
                const double hStep=onH ? step.delivered : distanceH(M(step.rung), M(step.reference)).Value().delivered;   // ruling part 1: always measured (both cached)
                if (!onH) std::cout<<" [max|dH_xc| "<<hStep<<", reported]";
                std::cout<<" on "<<BeckeName(M(step.rung))<<" against "<<BeckeName(M(step.reference));
                if (step.carried)
                {
                    std::cout<<" [carried from the previous round's D: ";
                    if (step.beyond)
                {
                    std::cout<<"d2 "<<step.beyondDelivered<<" against "<<BeckeName(M(*step.beyond));
                    for (const auto& f : step.further) std::cout<<", further "<<f.delivered<<" against "<<BeckeName(M(f.rung));
                }
                    else             std::cout<<"the difference below "<<step.below;
                    if (step.beyondAtRoundoff) std::cout<<", at its roundoff: estimate d1 + d2]";
                    else                       std::cout<<", r = d2/d1 re-formed with this d1 "<<step.ratio<<"]";
                }
                else if (step.beyond)
                {
                    std::cout<<" [one rung past: d2 "<<step.beyondDelivered<<" against "<<BeckeName(M(*step.beyond))<<", r = d2/d1 "<<step.ratio;
                    for (const auto& f : step.further) std::cout<<"; r >= 1 under the target, so further: "<<f.delivered<<" against "<<BeckeName(M(f.rung))<<(f.atRoundoff ? " (at its roundoff)" : "");
                    std::cout<<"]";
                }
                if (step.earlyBound>0.0) std::cout<<" [early bound: the measured sum + "<<step.rungsLeft<<" rung(s) left x the largest measured difference = "
                                                   <<step.earlyBound<<", assumed no unmeasured rung jumps by more (user ruling 2026-12-13)]";
                std::cout<<"  ";
                if (step.openAtEnd) std::cout<<"OPEN at the ladder's end: measured sum "<<step.measuredSum<<" (a lower bound) under "<<xcTarget<<", UNAUDITED, not raised"<<std::endl;
                else if (!step.over) std::cout<<"meets "<<xcTarget<<std::endl;
                else if (stated)
                {
                    std::cout<<"OVER, and the mesh is STATED: honoured (state mesh Auto to let the pilot size it)"<<std::endl;
                    xcStatedOver=true; xcStatedMiss=std::max(xcStatedMiss, step.tailEstimate);
                }
                else             std::cout<<"OVER"<<std::endl;
                std::cout<<std::defaultfloat<<std::setprecision(prec0);
                terms.push_back({{"term","XC Becke mesh"},{"axis",step.axisName},{"measure",measure},{"delivered",step.delivered},{"maxAbsΔH",hStep},{"tailEstimate",step.tailEstimate},{"mesh",BeckeName(M(step.rung))},
                                 {"reference",BeckeName(M(step.reference))},{"over",step.over}});
                if (step.beyond) {terms.back()["beyond"]=BeckeName(M(*step.beyond)); terms.back()["d1"]=step.delivered; terms.back()["d2"]=step.beyondDelivered; terms.back()["r"]=step.ratio;
                                  for (const auto& f : step.further) terms.back()["further"].push_back({{"mesh",BeckeName(M(f.rung))},{"delivered",f.delivered},{"atRoundoff",f.atRoundoff}});}
                if (step.carried) {terms.back()["carried"]=true; terms.back()["r"]=step.ratio; if (!step.beyond) terms.back()["below"]=step.below;}
                if (step.openAtEnd) {terms.back()["openAtEnd"]=true; terms.back()["measuredSum"]=step.measuredSum;}
                terms.back()["climb"]=ClimbStepRecord(step, [&](const ClimbPoint& p){return BeckeName(M(p));});   // the one step schema (V-PILOT-CLIMB step 5)
            }
            for (const ClimbStep& step : climb.steps)   // POLICY QuadratureMeshSettledByBound (user ruling 2026-12-13): the bound is the audit, its assumption named
                if (step.earlyBound>0.0 && !step.over)
                    policy::Report("QuadratureMeshSettledByBound", "the "+step.axisName+" axis settles "+BeckeName(M(step.rung))+" by the early bound",
                                   policy::Verdict::Choose, std::format("assumed: later differences <= the largest measured one; bound {:.3e} (the measured sum + {} "
                                   "rung(s) left x the largest measured difference) under the target {:.3e}, so no look-past reference is built (user ruling "
                                   "2026-12-13)", step.earlyBound, step.rungsLeft, xcTarget), std::nullopt,
                                   report::json{{"bound",step.earlyBound},{"rungsLeft",step.rungsLeft},{"target",xcTarget},{"mesh",BeckeName(M(step.rung))}});
            const char* end = climb.end==ClimbResult::End::Settled ? "settled"
                            : climb.end==ClimbResult::End::AxisEnd ? "axisEnd" : "raiseCap";
            if (stated)
            {
                if (climb.end==ClimbResult::End::AxisEnd)   // a stated mesh is honoured wherever it sits, and the run says what that left unchecked
                    std::cout<<tag<<climb.why<<": the mesh is STATED, honoured"<<std::endl;
            }
            else
            {
                // THE RAISE ADMITS THE RUN IT PICKS (controller ruling 2026-12-11: "a raise admits the run-side table footprint of the rung
                // it picks, as REFUSE ON RESOURCES, at the point of raising, before building").  The re-convergence rebuilds the run's
                // Hamiltonian on the raised mesh BESIDE the one it holds, as a reference is built, so the same door judges it: LiCoO2 PBE k222
                // re-converged on L77 for an hour, then its GGA tables (9.8 GB) were refused against 2.2 GB.
                if (climb.raises>0)
                {
                    if (auto r=AdmitReference(SizeReference("run on the raised XC mesh "+BeckeName(climbed.Stop()), itsImp->setup->opts.solid.tolerances, 1.0, &climbed.Stop()),
                                              "Becke climb raise, pilot round "+std::to_string(round), kPilotEscape))
                    {
                        std::cout<<tag<<"round "<<round<<"  REFUSED ON RESOURCES at the Becke climb's raise to "<<BeckeName(climbed.Stop())
                                 <<": the pilot stops here, NOT SETTLED -- "<<r->Summary()<<std::endl;
                        rounds.push_back({{"round",round},{"rasters",RasterName(t)},{"terms",terms},{"refused",Describe(r->footprint, r->room)}});
                        itsImp->resourceRefusal=std::move(*r);
                        break;
                    }
                    quadratureMeshNext=climbed.Stop();
                }
                if (climb.end==ClimbResult::End::AxisEnd) xcLadderEnd=climb.why;
                // POLICY QuadratureMeshAngularUnaudited (lane S 2026-12-03): a climb whose angular axis ran out -- a site without the invariant rule at
                // the next degree (MnO's 12-op site past 53), or the ladder's end -- keeps the mesh it has and says, by name, that the angular
                // error there is unmeasured.  The run is right to the measured part only: WARN AND RUN.
                if (climb.end==ClimbResult::End::AxisEnd)
                {
                    report::json detail={{"mesh",BeckeName(climbed.Stop())}};
                    if (climbed.missingRule) {detail["site"]=climbed.missingRule->site; detail["missingDegree"]=climbed.missingRule->degree; detail["builder"]=climbed.missingRule->why;}
                    if (climbed.unaffordable) {detail["unaffordable"]=*climbed.unaffordable; detail["target"]=xcTarget;}
                    for (const ClimbStep& s : climb.steps) if (s.openAtEnd) detail["measuredSum"]=s.measuredSum;
                    policy::Report("QuadratureMeshAngularUnaudited", "the XC mesh stays at "+BeckeName(climbed.Stop())+", its angular error UNAUDITED there",
                                   policy::Verdict::Warn, climb.why+(climbed.missingRule ? " (an invariant mesh: state solid.meshSymmetric false on a free run for "
                                   "the plain mesh's full ladder, or state mesh to take the mesh as it is)" : ""), std::nullopt, detail);
                }
                std::cout<<tag<<"round "<<round<<"  XC mesh "<<(round==routeRound0 ? "climb" : "confirming audit")<<" at this D: "<<BeckeName(xcCur);
                if (climb.raises>0) std::cout<<" -> "<<BeckeName(climbed.Stop())<<" in "<<climb.raises<<" raise(s)";
                std::cout<<", "<<built<<" reference(s) built beyond the round's two; "
                         <<(climb.end==ClimbResult::End::Settled  ? std::string("both axes meet the target")
                          : climb.end==ClimbResult::End::AxisEnd  ? climb.why
                          :                                                      std::string("one raise, audited at the next round's D"))<<std::endl;
            }
            terms.push_back({{"term","XC Becke climb"},{"from",BeckeName(xcCur)},{"to",BeckeName(climbed.Stop())},{"raises",climb.raises},
                             {"referencesBuilt",built},{"end",end},{"stated",stated},{"confirming",round>routeRound0},
                             {"climbEnd",NameOf(climb.end)},{"climbRaises",climb.raises}});
        }
        // THE DENSITY BALL (2026-11-02, OpenWork F "density ball unjudged"): the G-ball the density is collocated into is NOT a raster --
        // the x + 8 reference above keeps the run's ball, so its truncation sat on BOTH sides and cancelled (lane B: H2O MOLOPT O, auto
        // densityEcut 24 Ha, 330 uHa from CP2K; 100 Ha closes it to 2.5 uHa).  A nested ladder like the Becke mesh's: the run against a
        // reference with TWICE the ball at the same rasters, at this D, judged on Hartree (below); an auto ball over the target doubles
        // (cutoffFactor) -- or, missing by more than one doubling cures, CLIMBS at this D (qchem.RasterPilotBall, lane B 2026-12-04) --
        // and a STATED densityEcut is honoured and reported.  The target is the run's eps (pin 31), so the ladder's START
        // (cutoffFactor x alpha_max) is only where it begins: a better start -- a basis Resolution(eps) query -- changes no answer.
        std::optional<double> ballNext;
        std::string ballOtherOver;   // a term the ball audit finds OVER that a bigger ball does not cure (it blocks SETTLED, honestly)
        std::string ballNow;         // this round's ball, named (the Hartree raster's raise remembers it)
        double      ballMiss=0.0;    // its tail estimate against twice it
        double xcUniformBeside=0.0;  // the uniform XC term against twice the ball (selector A's d_k; 0 on Becke)
        {
            const RunOptions& o=itsImp->setup->opts;
            // THE BALL'S OWN TERM is Hartree (the ball is its quadrature): it alone decides whether the ball doubles.  EVERY OTHER TERM is judged
            // too (controller ruling 2026-11-02, the honest gate): a bigger ball also re-routes the local-PP LONG sweep over the multigrid levels,
            // and that row does NOT fall as the ball doubles -- it alternates (MnO geometry: +5.7e-5, -6.3e-5, +6.1e-5 at cutoffFactor 2, 4, 8,
            // against MnO's 4e-5; Si Gamma ~1e-5) -- so it is reported OVER and blocks SETTLED instead of driving a doubling it cannot answer.
            // THE BALL PAIR ON ONE RASTER (BallPairRasters): the ball x 2 (Bl) against the run's ball on the same rasters (ballLow), each
            // term's reading their difference through the run -- in energy E_low - E_Bl, and for the Hartree term on matrix elements
            // max|H_low - H_Bl| from the two cached ΔH.  A geometry run's OTHER terms are still read as Bl against the run (no ΔH is
            // cached for them): that reading carries the pair raster's change too, the raster audit's subject, so it can only be larger.
            auto maxDiff=[](const std::vector<hmat_t<dcmplx>>& A, const std::vector<hmat_t<dcmplx>>& B)
            {
                if (A.size()!=B.size()) throw std::logic_error("CalibrateRasters: two density-ball references hand back different Hartree block lists");
                double worst=0.0;
                for (size_t k=0;k<A.size();k++)
                {
                    if (A[k].rows()!=B[k].rows()) throw std::logic_error("CalibrateRasters: two density-ball references hand back blocks of different sizes");
                    for (size_t r=0;r<A[k].rows();r++) for (size_t c=r;c<A[k].rows();c++) worst=std::max(worst, std::abs(B[k](r,c)-A[k](r,c)));
                }
                return worst;
            };
            if (ballLow.terms.size()!=Bl.terms.size())
                throw std::logic_error("CalibrateRasters: the ball pair's two references hand back different term lists");
            double d=0.0, dOther=0.0;
            std::string otherTerm;
            for (size_t i=0;i<Bl.terms.size();i++)
            {
                const GridAuditTerm& T=Bl.terms[i];
                if (ballLow.terms[i].entries!=T.entries)
                    throw std::logic_error("CalibrateRasters: the ball pair's two references list their terms in different orders");
                const double vRun = onH ? T.maxAbsΔH : std::fabs(T.ΔE);   // Bl against the run
                const double v    = T.entries=="Eee" ? (onH ? maxDiff(ΔHballLow["Eee"], ΔHradial["Eee"]) : std::fabs(T.ΔE-ballLow.terms[i].ΔE))
                                  : onH ? vRun : std::fabs(T.ΔE-ballLow.terms[i].ΔE);
                // the uniform XC term's reading beside the ball stays Bl against the run (selector A's d_k: the XC raster moves with L0)
                if (!xcOnBecke && T.entries=="Exc") xcUniformBeside=std::max(xcUniformBeside, vRun);   // read as well as judged below
                if (T.entries=="Eee") d=std::max(d, v);
                else if (xcOnBecke && T.entries=="Exc") continue;   // the radial rung's row, read above
                else if (v>dOther)
                {
                    dOther=v;
                    std::string name=T.label.substr(0, T.label.find('('));   // the label less its parenthesised detail ...
                    name.erase(name.find_last_not_of(' ')+1);                  // ... and the space before it (D-REPORT-TREE-REVIEW D4b)
                    otherTerm=T.entries+": "+name;
                }
            }
            const std::string worst="Eee";
            const bool   stated=o.solid.densityEcut>0.0;
            const std::string ball = stated ? "densityEcut "+std::to_string(o.solid.densityEcut)+" Ha" : "cutoffFactor "+std::to_string(o.solid.cutoffFactor.value());
            double est=d;   // the geometric tail over the doubling rungs, as for the Becke mesh (and, as there, only between two DIFFERENT balls)
            if (ballBefore && ballBefore->first!=ball && d<ballBefore->second) est=d/(1.0-d/ballBefore->second);
            ballBefore=std::pair{ball, d};
            ballNow=ball; ballMiss=est;
            std::cout<<tag<<"round "<<round<<"  "<<std::setw(24)<<std::left<<"density ball"<<std::right<<" delivered "<<std::scientific
                     <<std::setprecision(3)<<d<<" ["<<worst<<"] (tail estimate "<<est<<") on "<<ball<<" against "
                     <<(ballUp==2.0 ? std::string("twice it") : "x "+std::format("{:g}", ballUp))<<" (effective balls "<<std::defaultfloat
                     <<EffectiveBall(1.0)<<" vs "<<EffectiveBall(ballUp)<<std::scientific<<")  ";
            if (est<=target) std::cout<<"meets "<<target<<std::endl;
            else if (stated) { std::cout<<"OVER, and densityEcut is STATED: honoured (leave it auto to let the pilot size the ball)"<<std::endl; ballStatedOver=true; ballStatedMiss=est; }
            else if (!BallClimb::Climbs(est, target))
            { std::cout<<"OVER: the ball doubles (cutoffFactor "<<2.0*o.solid.cutoffFactor.value()<<")"<<std::endl; ballNext=2.0*o.solid.cutoffFactor.value(); }
            else
            {
                // THE BALL'S CLIMB AT THIS D (B1 + B2, qchem.RasterPilotBall says why; controller ruling 2026-12-04).  A miss one doubling
                // cannot cure climbs here, through more ball references compared THROUGH the run (H(a) - H(b) = (H_run - H(b)) -
                // (H_run - H(a)), the Becke climb's rule), with no SCF between them; the run then re-converges ONCE, and the next round's x2
                // reference confirms the ball at its D.  Each probe after the first is the ball the rate MEASURED here predicts.
                std::cout<<"OVER by more than one doubling cures: the ball CLIMBS at this D"<<std::endl;
                const double c0=o.solid.cutoffFactor.value();
                double eeeScale=0.0;   // the Hartree term's magnitude: the roundoff scale of a reading
                for (const auto& T : Bl.terms) if (T.entries=="Eee") eeeScale=std::max(eeeScale, std::fabs(T.E));
                auto eeeOf=[](const GridAuditResult& a){double e=0.0; for (const auto& T : a.terms) if (T.entries=="Eee") e+=T.ΔE; return e;};
                // Each reference is a ball ON a set of rasters: a pair is read on ONE set (BallPairRasters, the finest either ball's own ladder
                // delivers), so a reference is reused only by a pair whose rasters EQUAL its own (a value comparison, never a pointer or a key).
                // Below the rung gate the upper ball's rasters are the pair's, and the upper ball is built once for every ball read against it.
                struct BallRef { double ball=0.0, effective=0.0; G::GPWTolerances rasters; std::vector<hmat_t<dcmplx>> ΔH; double ΔE=0.0; };   // H_run - H_ref, E_run - E_ref (Hartree)
                std::deque<BallRef> refs;   // a deque: a reference handed out stays valid while later ones are built
                // THE CLIMB WORKS ON EFFECTIVE BALLS (controller ruling 2026-12-11, A; qchem.RasterPilotBall's BallReading): each reference is a
                // cutoffFactor, each reading names the effective balls it compared, BallClimb proposes an effective ball and BallForEffective
                // makes it a cutoffFactor.  A pair reaching one G set (cutoffFactor 8 vs 16) is never read: BallClimb::RequireDistinct throws.
                const G::GPWTolerances roundPair=ballRasters;
                refs.push_back({c0,        EffectiveBall(1.0),    roundPair, std::move(ΔHballLow["Eee"]), eeeOf(ballLow)});
                refs.push_back({ballUp*c0, EffectiveBall(ballUp), roundPair, std::move(ΔHradial["Eee"]),  eeeOf(Bl)});
                auto find=[&](double c, const G::GPWTolerances& on) -> const BallRef*
                {
                    for (const BallRef& r : refs) if (r.ball==c && r.rasters==on) return &r;
                    return nullptr;
                };
                int built=0;
                std::optional<ResourceRefusal> climbRefusal;   // a reference the climb could not build: the fallback reports it, the run goes on
                auto build=[&](double c, double partner) -> const BallRef*   // ball c on the pair (c, partner)'s rasters; null: the audit RSS
                {                                                            // policy refused it (climbRefusal says why)
                    const G::GPWTolerances rasters=BallPairRasters(std::min(c, partner)/c0, std::max(c, partner)/c0);
                    if (const BallRef* r=find(c, rasters)) return r;
                    std::ostringstream name; name<<"density ball climb: cutoffFactor "<<c<<" (pair with "<<partner<<")";
                    if (auto r=AdmitReference(SizeReference(name.str(), rasters, c/c0, nullptr),
                                              "density ball climb, pilot round "+std::to_string(round), kPilotEscape))
                    {
                        climbRefusal=std::move(r);
                        return nullptr;
                    }
                    TermΔH dh{{"Eee",{}}};
                    const GridAuditResult A=CompareAtFixedD("gridPilot", fixedD, rasters, rvec3_t(0,0,0), name.str(), nullptr, c/c0, &dh);
                    refs.push_back({c, EffectiveBall(c/c0), rasters, std::move(dh["Eee"]), eeeOf(A)});
                    ++built;
                    return &refs.back();
                };
                auto distance=[&](const BallRef& A, const BallRef& B)   // two balls on ONE set of rasters
                {
                    if (!(A.rasters==B.rasters)) throw std::logic_error("CalibrateRasters: a density-ball pair read across two sets of rasters");
                    return onH ? maxDiff(A.ΔH, B.ΔH) : std::fabs(B.ΔE-A.ΔE);
                };
                // Effective ball e: the smallest ball reaching it, against the built ball reaching the nearest LARGER effective ball (else the
                // one reaching twice it), both on the pair's rasters.
                // THE CLIMB IS qchem.Climb's (V-PILOT-CLIMB step 4): one MeasuredRate axis, the effective ball, under BallClimb's named
                // calibrations (BallClimb::Rules).  The pilot's three doors on its references: a proposal REALIZED as the effective ball its
                // smallest cutoffFactor reaches; a probe's REFERENCE, the built ball reaching the nearest LARGER effective ball (else the one
                // reaching twice it); the READ, both built on the pair's rasters.
                std::map<double, double> ballOfReference;   // the cutoffFactor behind each reference the climb chose, keyed by its effective ball (a value)
                const BallClimbClient::Realize_ realize=[&](double e){return EffectiveBall(BallForEffective(e)/c0);};
                const BallClimbClient::Reference_ reference=[&](double ec)
                {
                    double above=0.0, eAbove=0.0;
                    for (const BallRef& r : refs)
                        if (r.effective>ec*(1.0+BallClimb::kCoincident) && (eAbove==0.0 || r.effective<eAbove)) {above=r.ball; eAbove=r.effective;}
                    if (eAbove==0.0) {above=BallForEffective(2.0*ec); eAbove=EffectiveBall(above/c0);}
                    ballOfReference[eAbove]=above;
                    return eAbove;
                };
                const BallClimbClient::Read_ read=[&](double ec, double eAbove) -> std::optional<double>
                {
                    const double c=BallForEffective(ec), above=ballOfReference.at(eAbove);
                    const BallRef* B=build(above, c);
                    const BallRef* A=B ? build(c, above) : nullptr;
                    if (!A) return std::nullopt;
                    return distance(*A, *B);
                };
                BallClimbClient client(realize, reference, read, eeeScale);
                const BallReading first{refs[0].effective, refs[1].effective, distance(refs[0], refs[1])};
                rpt::json probes=rpt::json::array();
                const ClimbResult R=Climb(client, ClimbPoint{first.c1}, BallClimb::Rules(target), {}, client.Seed(first, est), [&](const ClimbStep& p)
                {
                    if (p.seeded) return;   // the round's own pair, read above
                    const double c1=p.rung[0], c2=p.reference[0];
                    std::cout<<tag<<"round "<<round<<"  "<<std::setw(24)<<std::left<<"  ball climb"<<std::right<<" delivered "<<std::scientific<<std::setprecision(3)
                             <<p.delivered<<" [Eee] (tail estimate "<<p.tailEstimate<<(p.atRoundoff ? ", at roundoff" : "")<<") on effective ball "<<std::defaultfloat<<c1
                             <<" (cutoffFactor "<<BallForEffective(c1)<<") against "<<c2<<" (cutoffFactor "<<BallForEffective(c2)<<")  "<<(p.over ? "OVER" : "meets")<<"  -- "<<p.why<<std::endl;
                    probes.push_back({{"ball",BallForEffective(c1)},{"effectiveBall",c1},{"against",BallForEffective(c2)},{"effectiveAgainst",c2},{"delivered",p.delivered},{"tailEstimate",p.tailEstimate},{"roundoff",p.atRoundoff},{"why",p.why},
                                      {"rate",p.rate}});
                    probes.back()["climb"]=ClimbStepRecord(p, [](const ClimbPoint& q){return std::to_string(q[0]);});
                });
                const struct
                {
                    double next, lastOver, lastOverMiss, predictedTail;
                    bool   settled, refused;
                    std::optional<RateTail> model;
                    std::string why;
                } C{R.point[0], R.lastOver, R.lastOverMiss, R.predictedTail, R.end==ClimbResult::End::Settled, R.end==ClimbResult::End::Refused, R.model, R.why};
                // Settled: re-converge at the ball that met.  Out of probes: at the next proposal, and go on next round.  REFUSED on resources
                // (controller ruling 2026-12-05): at the proposal, UNCERTIFIED -- never left at the ball read over (qchem.Climb's rule 5).
                const double cNext=BallForEffective(C.next), cLastOver=BallForEffective(C.lastOver);   // the climb's effective balls, as cutoffFactors
                ballNext=cNext;
                std::ostringstream decided, why;
                decided<<"the density ball rises from cutoffFactor "<<c0<<" to "<<cNext<<" (effective ball "<<refs[0].effective<<" -> "<<C.next<<") at this D ("
                       <<(C.settled ? "it meets eps there"
                          : C.refused ? (C.model ? "UNCERTIFIED: chosen by the decay rate measured on this run; its reference was refused on resources"
                                                 : "UNCERTIFIED: no rate measured yet, so it doubles; the climb's reference was refused on resources")
                          : "the climb's probe budget ran out")<<")";
                why<<std::scientific<<std::setprecision(3)<<"the ball read "<<est<<" Ha against twice it, over "<<BallClimb::kClimbOver
                   <<"x the target "<<target<<": one doubling cannot cure it, so the ball climbs at this D ("<<built
                   <<" reference(s) beyond the round's two) instead of re-converging once per doubling; "<<C.why;
                if (C.refused)
                {
                    why<<"; REFUSED ON RESOURCES ("<<climbRefusal->Summary()<<"), so instead of staying at cutoffFactor "<<std::defaultfloat<<cLastOver
                       <<std::scientific<<", which misses by "<<C.lastOverMiss<<" Ha, the run re-converges at the proposal";
                    if (C.model) why<<", whose PREDICTED tail is "<<C.predictedTail<<" Ha (an estimate from the measured rate, not a reading)";
                    why<<"; a later round's confirming reference certifies the ball when it fits";
                }
                std::cout<<tag<<"round "<<round<<"  "<<std::setw(24)<<std::left<<"  ball climb"<<std::right<<" "<<decided.str()<<std::endl;
                if (C.refused)
                {
                    std::cout<<tag<<"round "<<round<<"  "<<std::setw(24)<<std::left<<"  ball climb"<<std::right<<" REFUSED ON RESOURCES: "<<climbRefusal->Summary()
                             <<std::scientific<<std::setprecision(3)<<" -- the ball is UNCERTIFIED: ";
                    if (C.model) std::cout<<"predicted tail "<<C.predictedTail<<" Ha"; else std::cout<<"no rate measured";
                    std::cout<<", replacing the miss "<<C.lastOverMiss<<" Ha at cutoffFactor "<<std::defaultfloat<<cLastOver<<std::endl;
                }
                policy::Report("PilotBallClimb", decided.str(), C.refused ? policy::Verdict::Warn : policy::Verdict::Choose, why.str(), std::nullopt,
                               {{"round",round},{"from",c0},{"to",cNext},{"effectiveFrom",refs[0].effective},{"effectiveTo",C.next},{"settled",C.settled},{"certified",!C.refused},{"referencesBuilt",built},{"target",target},
                                {"first",{{"delivered",distance(refs[0], refs[1])},{"tailEstimate",est}}},{"probes",probes},
                                {"refusedOnResources", climbRefusal ? rpt::json(climbRefusal->Summary()) : rpt::json(nullptr)},
                                {"rate", C.model ? rpt::json(C.model->b) : rpt::json(nullptr)},
                                {"predictedTail", C.refused && C.model ? rpt::json(C.predictedTail) : rpt::json(nullptr)},
                                {"replacedMiss",{{"ball",cLastOver},{"effectiveBall",C.lastOver},{"tailEstimate",C.lastOverMiss}}},
                                {"climbEnd",NameOf(R.end)},{"climbRaises",R.raises}});
            }
            if (dOther>target)
            {
                ballOtherOver=otherTerm;
                std::cout<<tag<<"round "<<round<<"  "<<std::setw(24)<<std::left<<"  beside the ball"<<std::right<<" delivered "<<dOther<<" ["
                         <<otherTerm<<"] against twice the ball  OVER: not the ball's own term, a bigger ball does not cure it (OpenWork §3)"<<std::endl;
            }
            std::cout<<std::defaultfloat<<std::setprecision(prec0);
            terms.push_back({{"term","density ball"},{"delivered",d},{"worstTerm",worst},{"tailEstimate",est},{"ball",ball},{"over",est>target},
                             {"besideTheBall",dOther},{"besideTerm",otherTerm},{"besideOver",dOther>target}});
        }
        std::cout<<std::defaultfloat<<std::setprecision(prec0);
        // The conditioning verdict's demands (above): the density and V_long rasters to its x, the ball doubled when its pair breached.
        if (conditioning.xRaster>0.0) { dDens=std::max(dDens, conditioning.xRaster); dV=std::max(dV, conditioning.xRaster); }
        if (conditioning.ballUp && !ballNext && !(itsImp->setup->opts.solid.densityEcut>0.0)) ballNext=2.0*itsImp->setup->opts.solid.cutoffFactor.value();
        rounds.push_back({{"round",round},{"rasters",RasterName(t)},{"terms",terms},
                          {"conditioning",{{"xRaster",conditioning.xRaster},{"ballUp",conditioning.ballUp}}}});
        itsImp->pilotCost.rounds=round+1;
        const G::GPWTolerances was=t;
        t.rasterX    =std::max(t.rasterX,     dDens);
        t.vlocRasterX=std::max(t.vlocRasterX, dV);
        t.xcRasterX  =std::max(t.xcRasterX,   dXC);
        // THE HARTREE RASTER, AFTER THE BALL (the rule and its measurement: "THE BALL BEFORE THE HARTREE RASTER" above).
        if (ballNext)
        {
            if (dHartree>0.0)
            {
                std::ostringstream why;
                why<<std::scientific<<std::setprecision(3)<<"the density ball ("<<ballNow<<") misses by "<<ballMiss<<" Ha and rises this round; the ball is "
                   <<"the Hartree term's own quadrature, so the raster row read at it ("<<hartreeD<<" Ha at x "<<std::defaultfloat<<std::setprecision(4)
                   <<hartreeX<<") measures the ball's truncation too.  The raster is judged at the first round whose ball meets eps";
                policy::Report("PilotHartreeAtWrongBall", std::format("the Hartree raster demand x {:.4g} is deferred until the ball settles", dHartree),
                               policy::Verdict::Choose, why.str(), std::nullopt,
                               {{"round",round},{"term","Vee_Fit"},{"operator","Vee"},{"ball",ballNow},{"ballMiss",ballMiss},{"delivered",hartreeD},{"x",hartreeX},
                                {"deferredDemand",dHartree}});
                hartreeDeferred=DeferredHartree{round, dHartree, ballNow, ballMiss};
            }
        }
        else
        {
            const double before=t.rasterX;
            t.rasterX=std::max(t.rasterX, dHartree);   // the clean demand (0: the reading meets on this raster)
            if (hartreeDeferred)
            {
                std::ostringstream why;
                why<<std::scientific<<std::setprecision(3)<<"the ball ("<<ballNow<<") meets eps, so the Hartree row's reading here is clean: "<<hartreeD
                   <<" Ha at x "<<std::defaultfloat<<std::setprecision(4)<<hartreeX<<"; it replaces the demand x "<<hartreeDeferred->demand
                   <<" deferred at round "<<hartreeDeferred->round<<" ("<<hartreeDeferred->ball<<")";
                const std::string decided=std::string("the Hartree raster ")+(t.rasterX>before ? "rises to" : "stays at")+std::format(" x {:.4g}", t.rasterX);
                policy::Report("PilotHartreeAtSettledBall", decided, policy::Verdict::Choose, why.str(), std::nullopt,
                               {{"round",round},{"term","Vee_Fit"},{"operator","Vee"},{"ball",ballNow},{"delivered",hartreeD},{"x",hartreeX},{"cleanDemand",dHartree},
                                {"rasterBefore",before},{"rasterAfter",t.rasterX},
                                {"replacesDeferred",{{"round",hartreeDeferred->round},{"demand",hartreeDeferred->demand},{"ball",hartreeDeferred->ball}}}});
                hartreeDeferred.reset();
            }
        }
        // SELECTOR A, THE SWITCH (the rule and its measurement: qchem.XCRoutePolicy's JudgeUniformXC).  Only a route the setup chose uniform
        // FIRST may leave it; a stated uniform mesh is the deck's, and the point-count selector's no-pilot uniform has no fallback to take.
        bool switchNow=false;
        if (itsImp->setup->xcUniformFirst && !xcOnBecke)
        {
            const bool nothingLeftToRaise = t==was && !ballNext;
            const bool routeRoundCap      = round-routeRound0+1>=kPilotRounds;
            const double xcUniform        = std::max(xcUniformRaster, xcUniformBeside);   // every reading the pilot takes of the uniform XC term
            const bool uniformXCOver      = xcUniform>target;
            // THE ONE PREDICATE ON THE UNIFORM XC DEMAND (controller 2026-11-26): lane A's UniformXCDemand::Stalled() -- over the target AND the
            // L0 arm refuted (L0 rose and the error did not fall below 0.9x the previous round's).  A round that raised only the ball or the
            // density raster is never a stall, which retires the raw d_k >= d_{k-1} rule's false fires (Si k222, the ball doubling the reference).
            const policy::UniformXCJudgement j=policy::JudgeUniformXC(uniformXCOver, xcDemand.Stalled(), nothingLeftToRaise || routeRoundCap, xcUniform, target);
            if (j.Switch())
            {
                switchNow=true; switchedToBecke=true;
                quadratureMeshNext=qcMesh::BeckeXCParams(itsImp->setup->quadratureMesh.partition);   // the energy-calibrated entry; the next round climbs it at the re-converged D
                t.xcRasterX=was.xcRasterX;            // the uniform XC raster's demand is moot: on Becke the delta fit samples V_xc at the mesh points
                const std::string decided="the XC route switches uniform -> "+BeckeName(*quadratureMeshNext)+", which the pilot climbs from the next round";
                const std::string reason =j.why+(rastersBefore.empty() ? "" : "; rasters "+rastersBefore+" at round "+std::to_string(round-1)+", ")
                                          +RasterName(was)+" at round "+std::to_string(round)+": no knob of the uniform route answers it";
                std::cout<<tag<<"round "<<round<<"  policy SolidXCRouteSwitched: "<<decided<<" -- "<<reason<<std::endl;
                policy::Report("SolidXCRouteSwitched", decided, policy::Verdict::Choose, reason);
                rounds.back()["xcRouteSwitched"]={{"to",BeckeName(*quadratureMeshNext)},{"delivered",xcUniform},{"rasterReading",xcUniformRaster},
                                                  {"besideTheBall",xcUniformBeside},{"why",j.why}};
                routeRound0=round+1;
                xcDemand=UniformXCDemand{}; xcOver=false; xcStalled=false;   // the uniform XC term's L0 history ends with its route
            }
            rastersBefore=RasterName(was);
        }
        if (t==was && !quadratureMeshNext && !ballNext && !xcLadderEnd.empty())
        {   // nothing left to climb, and one axis of the XC mesh unchecked
            std::cout<<tag<<"NOT SETTLED after "<<round<<" re-convergence(s): "<<xcLadderEnd<<" -- the run keeps these grids and says so"<<std::endl;
            break;
        }
        if (t==was && !quadratureMeshNext && !ballNext && xcStalled)
        {   // the uniform XC term is over and raising L0 is refuted: no raster the pilot sizes answers it
            std::cout<<tag<<"NOT SETTLED after "<<round<<" re-convergence(s): the uniform XC term is over "<<target<<" Ha on "<<RasterName(t)
                     <<" and raising L0 did not move it -- the run keeps these grids and says so"<<std::endl;
            break;
        }
        if (t==was && !quadratureMeshNext && !ballNext && !ballOtherOver.empty())
        {   // nothing the pilot sizes would change: another round would re-measure the same grids.  Stop and say so.
            std::cout<<tag<<"NOT SETTLED after "<<round<<" re-convergence(s): every grid the pilot sizes meets "<<target<<" Ha on "<<RasterName(t)
                     <<", but "<<ballOtherOver<<" is over it beside the ball (no knob of the pilot's answers it) -- the run keeps these grids and says so"
                     <<std::endl;
            break;
        }
        if (t==was && !quadratureMeshNext && !ballNext)
        {
            // A STATED grid over its target is a miss the pilot may not fix (pin 31 rule 3: honoured and REPORTED, never silently), so the
            // run is NOT settled: Si Γ at a stated densityEcut 4 Ha read settled while its ball missed by 2.9 mHa, 140x eps (lane G, 2026-11-07).
            const bool statedOver=xcStatedOver || ballStatedOver;
            std::cout<<tag<<(statedOver ? "NOT SETTLED (a STATED grid misses the target)" : "SETTLED")<<" after "<<round<<" re-convergence(s): every raster term meets "
                     <<target<<" Ha on "<<RasterName(t);
            if (xcOnBecke) std::cout<<", the XC on "<<BeckeName(xcCur)<<(xcStatedOver ? " (STATED, OVER)" : "");
            std::cout<<", the density ball "<<(ballStatedOver ? "(STATED, OVER)" : "meets it");
            std::cout<<std::endl;
            metEveryTarget=!statedOver;
            break;
        }
        if (!switchNow && round-routeRound0+1>=kPilotRounds)   // per route: a switch starts the Becke ladder's own budget
        {
            std::cout<<tag<<"NOT SETTLED after "<<kPilotRounds<<" rounds: a term still over its target on "<<RasterName(was)
                     <<(quadratureMeshNext ? ", the XC on "+BeckeName(xcCur) : std::string())<<" (the XC raster has no bound: its measured tail can fall slower than the shape the pilot fits) -- the run keeps "
                     <<"these rasters and says so"<<std::endl;
            if (xcOver && onH)
                std::cout<<tag<<"ADVICE: the uniform XC raster is the term over -- v_xc[rho] sampled on a fixed raster does not follow the atoms, "
                         <<"so a geometry run on it carries this as an egg-box; the atom-centred Becke mesh (mesh.cellKind Becke) follows "
                         <<"them"<<std::endl;
            break;
        }
        // REBUILD THIS POINT on the raised rasters and re-converge from the D just audited: a restored stage on the same Hamiltonian
        // terms (the Ladder enters on its GDM rung at kT = 0, as a restart does).  Torn down iterator-first: each borrows the next.
        std::cout<<tag<<"raising the rasters to "<<RasterName(t);
        if (quadratureMeshNext) std::cout<<" and the XC mesh to "<<BeckeName(*quadratureMeshNext);
        if (ballNext)   std::cout<<" and the density ball to cutoffFactor "<<*ballNext;
        std::cout<<" and re-converging from this D"<<std::endl;
        rpt::Row reconvergence("reconvergences");   // this round's rebuild and re-convergence (A1): its basis, grids, hamiltonian, scf, result
        rpt::Set("round", (long)round);
        const SavedState st=Carry();
        SolidSetup::GridEdit edit{.tolerances=t, .why="the raster pilot's round "+std::to_string(round)+" found a grid over eps"};
        if (!(t==itsImp->setup->opts.solid.tolerances)) edit.source=SolidSetup::RasterSource::Pilot;   // only quadratureMesh / the ball rising leaves the rasters' source
        if (ballNext) edit.cutoffFactor=*ballNext;
        if (quadratureMeshNext) edit.quadratureMesh=*quadratureMeshNext;   // the XC-mesh rung (or the Becke entry a switch climbs from)
        if (switchNow)
        {   // the route changed after the setup: the raster now serves V_H alone, as a setup that chose Becke routes it
            edit.xcUniformFirst=false;
            edit.reRoute=true;   // RasterRouting + InvariantAngularRule re-run on the edited mesh
        }
        auto sized=itsImp->setup->Regridded(edit);
        const Lattice_3D lat=*itsImp->lat;
        const auto mol=itsImp->mol;
        // A restart's accelerator (CLAUDE.md: restarts run GDM or the DIIS->GDM Ladder at kT = 0): an Auto stage would resolve a restored
        // density to LINEAR mixing at relax 0.3 -- Si's energy pilot spent 39 iterations there.  A stated accelerator is obeyed.
        SCFAccelerators::Type asked=AskedAccelerator();
        if (asked==SCFAccelerators::Type::Auto && params.SmearingkT==0.0) asked=SCFAccelerators::Type::Ladder;
        fixedD.run.reset();   // a density on the basis about to be dropped
        TearDownGraph(); itsImp->hubbardHandle.reset(); itsImp->ec.reset();
        AdoptBasis(nullptr);
        BuildPoint(std::move(sized), lat, mol);
        const SpinGroup g=itsImp->setup->Polarized() ? SpinGroup::Polarized : SpinGroup::UnPolarized;
        auto cd=RestoreDensity(st, *BasisView(), g, itsImp->setup->densityMaker);
        if (!cd) throw std::logic_error("SolidCalculation::CalibrateRasters: the audited D does not restore onto the raised rasters: "+cd.Error().details);
        itsImp->accOpts.ladderStartOnGDM = params.SmearingkT==0.0;
        const bool pilotStated = asked!=AskedAccelerator();   // the Ladder above is the pilot's, not the caller's (the recipe's report says so)
        BuildRun(cd.TakeValue(), params, asked, itsImp->stageRecipe, /*restored*/true, /*exactResume*/false);
        if (pilotStated) itsImp->stageAskedBy="the raster pilot, a restored kT = 0 stage with no step cap";
        itsImp->accOpts.ladderStartOnGDM = itsImp->setup->accParams.ladderStartOnGDM;
        {
            qchem::AuditSCF audit;   // the pilot's re-convergence: a panel budget prints it apart and does not gate on it (qchem.SCFCap)
            (void)ConvergeStage(params);
        }
        itsImp->pilotCost.reconvergeIterations+=Iterator()->GetIterationCount()+itsImp->stoppedStageIterations;   // a stopped stage's too
        if (!itsImp->converged)
        {
            std::cout<<tag<<"the re-convergence on the raised rasters FAILED: the run's result is that failure"<<std::endl;
            break;
        }
    }
    itsImp->rastersSettled=itsImp->converged && !itsImp->resourceRefusal;   // a refused pilot sized nothing: its rasters are not the run's answer
    itsImp->RetireXCPoints(itsImp->xcQuadrature.get());   // the pilot is done: only the run's own points stay (the references' rungs are freed)
    itsImp->pilotCost.settled=itsImp->rastersSettled && metEveryTarget;   // NOT SETTLED at the round cap is not settled (it read true)
    itsImp->pilotCost.statedOver=xcStatedOver || ballStatedOver;
    // EVERY STATED MISS REPORTS ITSELF (pin 31 rule 3; CLAUDE.md, every policy reports itself): the run keeps the user's grid and runs, and
    // the policy row carries what it delivered against the target.
    auto miss=[&](double d) {std::ostringstream os; os<<std::scientific<<std::setprecision(3)<<d<<" Ha against the target "<<target<<" Ha ("
                                                      <<std::defaultfloat<<std::setprecision(3)<<d/target<<"x)"; return os.str();};
    rpt::json statedOver=rpt::json::array();
    if (ballStatedOver)
    {
        const std::string ecut=std::to_string(itsImp->setup->opts.solid.densityEcut);
        std::cout<<tag<<"WARNING: the STATED densityEcut "<<ecut<<" Ha misses eps: the density ball delivers "<<miss(ballStatedMiss)<<std::endl;
        policy::Report("StatedDensityEcutMissesEps", "densityEcut "+ecut+" Ha kept as stated", policy::Verdict::Warn,
                       "the density-ball audit (the run against twice the ball, at the converged D) delivers "+miss(ballStatedMiss)
                       +": a stated grid is honoured and reported, never raised (pin 31 rule 3); leave densityEcut auto to let the pilot size it");
        statedOver.push_back({{"grid","densityEcut"},{"value",itsImp->setup->opts.solid.densityEcut},{"delivered",ballStatedMiss},{"target",target}});
    }
    if (xcStatedOver)
    {
        const std::string mesh=BeckeName(itsImp->setup->quadratureMesh);
        std::cout<<tag<<"WARNING: the STATED XC mesh "<<mesh<<" misses eps: its rung audit delivers "<<miss(xcStatedMiss)<<std::endl;
        policy::Report("StatedQuadratureMeshMissesEps", mesh+" kept as stated", policy::Verdict::Warn,
                       "the XC-mesh audit (each axis against its next rung, at the converged D) delivers "+miss(xcStatedMiss)
                       +": a stated grid is honoured and reported, never raised (pin 31 rule 3); state mesh Auto to let the pilot size it");
        statedOver.push_back({{"grid","mesh"},{"value",mesh},{"delivered",xcStatedMiss},{"target",target}});
    }
    // AN UNSTATED BECKE MESH REPORTS WHERE EPS PUT IT (the molecule's MolecularQuadratureMeshSettled / NotSettled, the same rule): the row a user reads
    // to see that eps moved the mesh, and why.
    const bool quadratureMeshStated=itsImp->setup->opts.quadratureMesh->cellKind!=qcMesh::UnitCellKind::Auto && !itsImp->setup->opts.quadratureMeshKindOnly;
    const bool pilotSizedABeckeMesh=(xcEntry.cellKind==qcMesh::UnitCellKind::Becke || switchedToBecke) && BeckePilotRoleOf(quadratureMeshStated)==BeckePilotRole::Climb;
    if (pilotSizedABeckeMesh)
    {
        std::ostringstream tg; tg<<std::defaultfloat<<std::setprecision(3)<<target;
        const std::string measure = onH ? "max|ΔH_xc|" : "|ΔE_xc|";
        const std::string mesh=BeckeName(itsImp->setup->quadratureMesh),
                          entered=switchedToBecke ? BeckeName(qcMesh::BeckeXCParams())+" after the uniform route" : BeckeName(xcEntry);
        const bool settled=itsImp->pilotCost.settled;
        const std::string name   = settled ? "SolidQuadratureMeshSettled" : "SolidQuadratureMeshNotSettled";
        const std::string decided= settled ? "the Becke XC mesh "+mesh+" (entered at "+entered+")" : "the Becke XC mesh stops at "+mesh+" (entered at "+entered+")";
        const std::string reason = settled
            ? "the mesh is unstated, so the pilot sizes it from eps: climbed at the converged density until both axes meet the target "+tg.str()+" Ha on "+measure+" (each axis against its next rung)"
            : "the pilot ended NOT SETTLED (its round lines say which term); the XC mesh's delivered error may be over the target "+tg.str()+" Ha on "+measure;
        std::cout<<tag<<"policy "<<name<<": "<<decided<<" -- "<<reason<<std::endl;   // the console's copy of the row (rundeck's record does not carry the report)
        policy::Report(name, decided, settled ? policy::Verdict::Choose : policy::Verdict::Warn, reason);
    }
    const rpt::json restate=RestateKeys(itsImp->setup->opts.solid.tolerances, itsImp->setup->opts.solid.cutoffFactor.value(), itsImp->setup->quadratureMesh);
    // NOT SETTLED keeps the grids it reached, so the keys still restate THIS run -- but not a run that met the target: the line says so.
    std::cout<<tag<<"a deck restates these grids"<<(itsImp->pilotCost.settled ? "" : " (NOT SETTLED: these miss the target)")<<" as: "
             <<restate.dump()<<std::endl;   // json writes each double round-trip exact
    std::cout<<tag<<"cost: "<<itsImp->pilotCost.rounds<<" audit round(s), "<<itsImp->pilotCost.reconvergeIterations
             <<" re-convergence iteration(s) beyond the run's own"<<std::endl;
    const rpt::json summary{{"consumes", onH ? "matrixElements" : "energy"},{"target",target},{"rounds",rounds},
                                             {"rasters",RasterName(itsImp->setup->opts.solid.tolerances)},
                                             {"mesh", itsImp->setup->quadratureMesh.cellKind==qcMesh::UnitCellKind::Becke ? BeckeName(itsImp->setup->quadratureMesh) : std::string("uniform")},{"settled",itsImp->pilotCost.settled},{"statedOver",statedOver},{"restate",restate},
                                             {"auditRounds",itsImp->pilotCost.rounds},{"reconvergeIterations",(long)itsImp->pilotCost.reconvergeIterations},
                                             {"refusedOnResources",itsImp->resourceRefusal ? rpt::json(itsImp->resourceRefusal->Summary()) : rpt::json(nullptr)}};
    for (auto it=summary.begin(); it!=summary.end(); ++it) rpt::Set(it.key(), it.value());   // at the pilot's own cursor (A1)
}

SolidCalculation::RasterTermVerdict SolidCalculation::JudgeRasterTerm(const GridAuditTerm& T, double xRun, double target, bool onH,
                                                                       const std::optional<double>& minFD, double xConditioning)
{
    namespace G = BasisSet::Gaussian;
    RasterTermVerdict v;
    v.need=G::GridAccuracy::MeasuredDemand(onH ? T.maxAbsΔH : std::fabs(T.ΔE), xRun, target);   // 0 = meets the target here
    v.energyOver=v.need>0.0;
    // THE STATIONARITY CONDITION, beside the energy (lane B 2026-11-30, controller design; doc/OpenWork.md §3 "the Becke route's density-raster
    // miss").  |dE| at the run's own D cannot see a matrix error on functions that D barely populates, and the SCF is free to exploit one:
    // beta-MnO2 dense-d on the ball's rasters read |dE| 1.5e-7 at its own D and landed 84 uHa off, because at the RIGHT D the ball's Hartree
    // and V_long were 1.3 / 0.55 Ha wrong on the tightest Mn d (|D| 1e-7) -- [dH, D] 1.8e-1 in the frame (the SCF's first step there: [F,D] 1e-3).  So the term's stationarity reading
    // (GridAuditTerm::fdΔ: the reference's [F,D] at this D, the SCF's own measure) must also meet the stage's own [F,D] gate: a D the
    // reference would not call converged is not this run's answer.  No calibration: the reading and the gate are one measure in one frame.
    // THE STEP: the reading has no rigorous shape in x to predict from, so the demand is the CONDITIONING VERDICT's raster (policy
    // ConditioningVerdict: the near-null shift's measured decay against the gap), or one rung a round when the verdict demands none.  It was the
    // bound x = ln(1/lambda_min) until 2026-12-17 -- the wrong scale (dense-d measures a near-null shift of 2e-3 Ha at x 14, not e^-14).  Measured on that run at the right D (lane B, 2026-11-30, the pilot's x + 8 reference): [dH,D] 1.8e-1 at the ball's x 4.0,
    // 8.1e-5 at x 8.5, 2.0e-5 at x 12, 2.8e-6 at x 14.2 = ln(1/6.75e-7) -- the first that meets 1e-5; one rung a round from x 4 would have
    // ended at the pilot's round cap short of it.
    v.unstationary = minFD && T.fdΔ>*minFD;
    if (v.unstationary) v.need=std::max(v.need, std::max(xRun+kQuotientRasterRung, xConditioning));
    return v;
}

Outcome<SolidCalculation::GridAuditResult, ResourceRefusal> SolidCalculation::MeshAudit(const qcMesh::MeshParams& reference) const
{
    using O=Outcome<GridAuditResult, ResourceRefusal>;
    if (itsImp->setup->planeWave) throw std::invalid_argument("SolidCalculation::MeshAudit: a plane-wave run has no GPW basis to rebuild");
    qchem::report::Timed timed("postSCF: XC-mesh audit (reference Hamiltonian + term matrices)");
    const std::string name = reference.cellKind==qcMesh::UnitCellKind::Becke ? BeckeName(reference) : std::string("uniform XC");
    if (auto r=AdmitReference(SizeReference(name, itsImp->setup->opts.solid.tolerances, 1.0, &reference), "postSCF meshAudit", kAuditEscape))
        return O::Fail(std::move(*r));
    return O::Ok(CompareAtFixedD("meshAudit", MakeFixedDPoint(), itsImp->setup->opts.solid.tolerances, rvec3_t(0,0,0), name, &reference));
}

Outcome<SolidCalculation::GridAuditResult, ResourceRefusal>
SolidCalculation::ToleranceAudit(const BasisSet::Gaussian::GPWTolerances& reference, const std::string& name) const
{
    using O=Outcome<GridAuditResult, ResourceRefusal>;
    if (itsImp->setup->planeWave) throw std::invalid_argument("SolidCalculation::ToleranceAudit: a plane-wave run has no GPW evaluator to re-tolerance");
    qchem::report::Timed timed("postSCF: tolerance audit (reference Hamiltonian + term matrices)");
    if (auto r=AdmitReference(SizeReference(name, reference, 1.0, nullptr), "tolerance audit", kAuditEscape))
        return O::Fail(std::move(*r));
    return O::Ok(CompareAtFixedD("toleranceAudit", MakeFixedDPoint(), reference, rvec3_t(0,0,0), name));
}

SavedState SolidCalculation::FixedD() const
{
    const SpinGroup g = itsImp->setup->Polarized() ? SpinGroup::Polarized : SpinGroup::UnPolarized;
    const bool iterated = Iterator() && Iterator()->GetIterationCount()>0;   // a built stage's wave function holds no orbitals before its first step
    if (const auto* wf=iterated ? Iterator()->GetWaveFunction() : nullptr) return SnapshotState(*BasisView(), *wf);
    if (itsImp->restoredD) return WithOverlaps(*itsImp->restoredD, SolidStateBlocks(*BasisView(), g));
    throw std::logic_error("SolidCalculation: no D yet (a fixed-D audit runs on the last iterate, or on a state PrepareRestart restored)");
}

Outcome<SolidCalculation::GridAuditResult, ResourceRefusal> SolidCalculation::EggBox(const rvec3_t& shift) const
{
    using O=Outcome<GridAuditResult, ResourceRefusal>;
    const SolidSetup& S=*itsImp->setup;
    if (S.planeWave) throw std::invalid_argument("SolidCalculation::EggBox: a plane-wave basis is translation-invariant by construction -- nothing to gate");
    if (S.imposed)   throw std::invalid_argument("SolidCalculation::EggBox: an IMPOSED group's SALC phases follow the origin, so the shifted blocks "
                                                 "would not match function for function -- gate the free twin");
    if (!S.recipe)   throw std::invalid_argument("SolidCalculation::EggBox: the setup was resolved from a PRE-BUILT basis that cannot follow the "
                                                 "shifted atoms -- resolve it from a GaussianBasisRecipe");
    if (norm(shift)==0.0) throw std::invalid_argument("SolidCalculation::EggBox: a zero shift measures nothing");
    if (!itsImp->hubbard.empty()) throw std::invalid_argument("SolidCalculation::EggBox: the +U projectors are built at the run's positions and would "
                                                              "not follow the shift -- gate the U = 0 twin");
    qchem::report::Timed timed("postSCF: egg-box (shifted basis + Hamiltonian + term matrices)");
    std::ostringstream os; os<<"shift ("<<shift.x<<", "<<shift.y<<", "<<shift.z<<") bohr";
    if (auto r=AdmitReference(SizeReference("egg-box "+os.str(), S.opts.solid.tolerances, 1.0, nullptr), "postSCF eggBox", kAuditEscape))
        return O::Fail(std::move(*r));
    return O::Ok(CompareAtFixedD("eggBox", MakeFixedDPoint(), S.opts.solid.tolerances, shift, os.str()));
}

// THE XC SAMPLER'S INTERPOLATION AUDIT: the formulas, the bound and the combining rule are at the declaration.
Outcome<SolidCalculation::XCSamplerAudit, std::string> SolidCalculation::AuditXCSampler() const
{
    using O=Outcome<XCSamplerAudit, std::string>;
    namespace rpt=qchem::report;
    const SolidSetup& S=*itsImp->setup;
    if (ResolvedQuadratureMesh().cellKind!=qcMesh::UnitCellKind::Uniform)
        return O::Fail("the run's XC quadrature is not the uniform raster (an atom-centred mesh samples rho[D] pointwise: nothing interpolates)");
    const qchem::Hamiltonian::XCFunctional xc=qchem::Hamiltonian::ModelToXC(*S.opts.model);
    if (qchem::Hamiltonian::ConsumesDensityGradient(xc))
        return O::Fail("a GGA has no uniform-raster XC route (it samples on the delta fit)");
    // Two references are not rho[D] yet, so the audit REFUSES them rather than report a false error (measured 2026-11-26, lane A):
    //  - an IMPOSED k mesh: the density's pointwise op(r) sums the folded blocks without the star average the raster applies (Al k222
    //    imposed read |drho| 27% of max rho, the same run free 0.3%);
    //  - home-cell-only images: op(r) includes the lattice images the collocation leaves out (Si box: charge 3.997 against 4).
    const ivec3_t K=S.lattice.GetLimits();
    if (S.imposed && K.x*K.y*K.z>1)
        return O::Fail("an imposed group over a k mesh: the pointwise reference is not star-averaged over the folded blocks yet");
    if (S.opts.solid.images==BasisSet::Gaussian::CellImages::HomeCellOnly)
        return O::Fail("home-cell-only images: the pointwise reference includes the lattice images the collocation leaves out");
    const auto* wf=Iterator() ? Iterator()->GetWaveFunction() : nullptr;
    if (!wf) throw std::logic_error("SolidCalculation::AuditXCSampler: no wave function yet (the audit runs on a converged D)");
    const bool pol=S.Polarized();
    const SpinGroup g = pol ? SpinGroup::Polarized : SpinGroup::UnPolarized;
    const SavedState st=SnapshotState(*BasisView(), *wf);
    auto cdo=RestoreDensity(st, *BasisView(), g, S.densityMaker);
    if (!cdo) throw std::logic_error("SolidCalculation::AuditXCSampler: the converged D does not restore onto its own basis");
    const qchem::ChargeDensity::cDM_CD* d=cdo->get();
    // The run's own raster and the sampler the XC term builds on it (the plane-wave fit on L0, the raster pair route).
    std::shared_ptr<const BasisSet::cFIT_SF_ABS> fb(BasisView()->CreateVxcFitBasisSet(itsImp->st.get(), qchem::Hamiltonian::VxcFit::PlaneWave, nullptr, 1.0));
    const auto* raster=dynamic_cast<const BasisSet::G_RasterTransform*>(fb.get());   // abstract -> abstract
    if (!raster) throw std::logic_error("SolidCalculation::AuditXCSampler: the plane-wave XC fit has no raster face");
    const auto sampler=qchem::ChargeDensity::MakeDensitySampler(fb, {});
    const size_t n=raster->RasterSize();
    const double w=raster->Integral(rvec_t(n,1.0))/double(n);   // the uniform rule's one weight, Omega/N
    rvec_t upI(n), dnI(n), upD(n), dnD(n);
    if (pol)
    {
        upI=sampler->RhoPol(d, Spin::Up);  dnI=sampler->RhoPol(d, Spin::Down);
        upD=raster->Sample(*qchem::ChargeDensity::ChannelOf(d, Spin::Up));
        dnD=raster->Sample(*qchem::ChargeDensity::ChannelOf(d, Spin::Down));
    }
    else
    {
        const rvec_t tI=sampler->Rho(d), tD=raster->Sample(*d);
        for (size_t k=0;k<n;k++) {upI[k]=dnI[k]=0.5*tI[k]; upD[k]=dnD[k]=0.5*tD[k];}
    }
    if (upI.size()!=n || upD.size()!=n) throw std::logic_error("SolidCalculation::AuditXCSampler: the sampler's points are not the raster's");
    rvec_t upC(n), dnC(n);   // the interpolated values in the functional's domain (rho >= 0)
    for (size_t k=0;k<n;k++) {upC[k]=std::max(upI[k],0.0); dnC[k]=std::max(dnI[k],0.0);}
    const auto rD=qchem::Hamiltonian::MakeLDAResponse(xc, upD, dnD);
    const auto rI=qchem::Hamiltonian::MakeLDAResponse(xc, upC, dnC);
    XCSamplerAudit A; A.points=n;
    rvec_t δvUp(n), δvDn(n);
    for (size_t k=0;k<n;k++)
    {
        const double du=upI[k]-upD[k], dd=dnI[k]-dnD[k];
        A.rhoMax  =std::max(A.rhoMax, upD[k]+dnD[k]);
        A.maxAbsδρ=std::max(A.maxAbsδρ, std::fabs(du+dd));
        A.l1     +=w*(std::fabs(du)+std::fabs(dd));
        A.vMax    =std::max(A.vMax, std::max(std::fabs(rD.vUp[k]), std::fabs(rD.vDn[k])));
        A.δE1    +=w*(rD.vUp[k]*du+rD.vDn[k]*dd);
        A.δE2    +=0.5*w*(rD.fUU[k]*du*du+2.0*rD.fUD[k]*du*dd+rD.fDD[k]*dd*dd);
        A.δE     +=w*(rI.e[k]-rD.e[k]);
        A.chargeInt+=w*(upI[k]+dnI[k]); A.chargeRef+=w*(upD[k]+dnD[k]);
        δvUp[k]=rD.fUU[k]*du+rD.fUD[k]*dd;
        δvDn[k]=rD.fUD[k]*du+rD.fDD[k]*dd;
    }
    A.bound=A.vMax*A.l1;
    // δH per block: the pair sampler's adjoint of the first-order δv (unpolarized: the doublet's channel, δv_up = δv_dn).
    const std::vector<std::pair<Spin,const rvec_t*>> chans = pol ? std::vector<std::pair<Spin,const rvec_t*>>{{Spin::Up,&δvUp},{Spin::Down,&δvDn}}
                                                                 : std::vector<std::pair<Spin,const rvec_t*>>{{Spin::None,&δvUp}};
    auto maxAbs=[&](const auto& H) {for (size_t r=0;r<H.rows();r++) for (size_t c=r;c<H.columns();c++) A.maxAbsδH=std::max(A.maxAbsδH, double(std::abs(H(r,c))));};
    for (const auto& [s,δv] : chans)
        BasisView()->ForEachBlock([&](size_t, const auto* b) {maxAbs(sampler->Matrix(b, *δv));});
    // THE WHOLE MATRIX: H_ref = sum_g w phi_i^* phi_j v(rho[D]) from each block's own values at L0's points, chunk by chunk (the points are
    // the raster's own voxels: its Sample of the coordinate functions), against the production gather of the production v.
    struct Coordinate : public DifferentiableFunction<double>
    {
        int c=0;
        double         operator()(const rvec3_t& r) const override {return c==0 ? r.x : c==1 ? r.y : r.z;}
        vec3_t<double> Gradient  (const rvec3_t&)   const override {return vec3_t<double>(c==0?1.0:0.0, c==1?1.0:0.0, c==2?1.0:0.0);}
    };
    rvec3vec_t R(n);
    for (int c=0;c<3;c++)
    {
        Coordinate f; f.c=c;
        const rvec_t x=raster->Sample(f);
        for (size_t k=0;k<n;k++) (c==0 ? R[k].x : c==1 ? R[k].y : R[k].z)=x[k];
    }
    const std::vector<std::pair<const rvec_t*,const rvec_t*>> vs = pol ? std::vector<std::pair<const rvec_t*,const rvec_t*>>{{&rI.vUp,&rD.vUp},{&rI.vDn,&rD.vDn}}
                                                                       : std::vector<std::pair<const rvec_t*,const rvec_t*>>{{&rI.vUp,&rD.vUp}};
    constexpr size_t kChunk=4096;   // points per batch evaluation: the table is kChunk x n, never N x n
    auto reference=[&](const auto& block, const rvec_t& vD)
    {
        using T=std::decay_t<decltype(block(rvec3_t(0,0,0))[0])>;
        const size_t m=block.GetVectorSize();
        mat_t<T> H(m,m); H=T(0.0);
        for (size_t k0=0;k0<n;k0+=kChunk)
        {
            const size_t k1=std::min(n,k0+kChunk);
            rvec3vec_t pts(k1-k0);
            for (size_t q=k0;q<k1;q++) pts[q-k0]=R[q];
            const mat_t<T> P=block(pts);   // (points x m)
            for (size_t q=0;q<pts.size();q++)
            {
                const double wv=w*vD[k0+q];
                for (size_t i=0;i<m;i++)
                {
                    T pi=P(q,i);
                    if constexpr (!std::is_same_v<T,double>) pi=std::conj(pi);
                    const T a=wv*pi;
                    for (size_t j=0;j<m;j++) H(i,j)+=a*P(q,j);
                }
            }
        }
        return H;
    };
    for (size_t sIdx=0; sIdx<chans.size(); sIdx++)
        BasisView()->ForEachBlock([&]<class U>(size_t, const BasisSet::Orbital_1E_IBS<U>* b)
        {
            const rvec_t& vI=*vs[sIdx].first; const rvec_t& vD=*vs[sIdx].second;
            auto compare=[&](const auto& Hp, const auto& Hr)
            {
                for (size_t r=0;r<Hr.rows();r++) for (size_t c=0;c<Hr.columns();c++)
                {
                    A.maxAbsHref=std::max(A.maxAbsHref, double(std::abs(Hr(r,c))));
                    A.maxAbsΔH =std::max(A.maxAbsΔH,  double(std::abs(Hp(r,c)-Hr(r,c))));
                }
            };
            const auto* ev=dynamic_cast<const BasisSet::Evaluatable_IBS<U>*>(b);   // abstract -> abstract
            if (!ev) throw std::logic_error(std::string("SolidCalculation::AuditXCSampler: a ")+(std::is_same_v<U,double> ? "real" : "Bloch")
                                            +" orbital block that cannot be evaluated at a point");
            compare(sampler->Matrix(b, vI), reference(*ev, vD));
        });
    rpt::Set("xcSamplerAudit", { {"points",(long)A.points}, {"rhoMax",A.rhoMax}, {"maxAbsDeltaRho",A.maxAbsδρ}, {"l1",A.l1}, {"vMax",A.vMax},
                                 {"bound",A.bound}, {"dE1",A.δE1}, {"dE2",A.δE2}, {"dE",A.δE}, {"maxAbsDeltaH",A.maxAbsδH},
                                 {"maxAbsDeltaHWhole",A.maxAbsΔH}, {"maxAbsHref",A.maxAbsHref},
                                 {"chargeInt",A.chargeInt}, {"chargeRef",A.chargeRef} });
    return O::Ok(A);
}

SolidCalculation::FixedDPoint SolidCalculation::MakeFixedDPoint() const
{
    const SpinGroup g = itsImp->setup->Polarized() ? SpinGroup::Polarized : SpinGroup::UnPolarized;
    FixedDPoint p{FixedD(), nullptr};
    auto cd=RestoreDensity(p.state, *BasisView(), g, itsImp->setup->densityMaker);
    if (!cd) throw std::logic_error("SolidCalculation: the fixed D does not restore onto the run's own basis: "+cd.Error().details);
    p.run=cd.TakeValue();
    return p;
}

SolidCalculation::GridAuditResult SolidCalculation::CompareAtFixedD(const char* by, const FixedDPoint& at, const BasisSet::Gaussian::GPWTolerances& raster,
                                                                    const rvec3_t& shift, const std::string& referenceName,
                                                                    const qcMesh::MeshParams* quadratureMesh, double ballScale, TermΔH* termΔH) const
{
    namespace rpt=qchem::report;
    const SolidSetup&       S    = *itsImp->setup;
    const RunOptions& opts = S.opts;
    const bool eggBox = norm(shift)>0.0;
    const SpinGroup g = S.Polarized() ? SpinGroup::Polarized : SpinGroup::UnPolarized;
    // The grid-audit verdicts of each side's rasters, ASKED of the basis that owns them (V-REPORT-WRITEONLY: never read back out of the
    // run report): the run's own here, the reference's once its V_long has run below (both are printed, so the predicted alias of
    // whichever side is the coarse one can be read -- the run need not be the side on the ball's own rasters).
    auto verdictsOf=[](const BasisSet::Gaussian::GpwRasterLadder& ladder)
    {
        rpt::json v=rpt::json::object();
        for (const auto& r : ladder.DeliveredRasterVerdicts()) v[r.audit]={{"status",r.status},{"alias",r.alias}};
        return v;
    };
    const rpt::json verdicts=verdictsOf(*itsImp->ladder);
    rpt::json refVerdicts=rpt::json::object();

    const SavedState& st=at.state;
    std::unique_ptr<BasisSet::Complex_BS> bsRef;
    qchem::Hamiltonian::CoulombFitSlot<dcmplx> coulombFitRef;   // the reference basis's own Coulomb fit (S2b): not the run's, a different basis
    std::shared_ptr<const BasisSet::Gaussian::GpwRasterLadder> ladderRef;
    std::unique_ptr<qchem::Hamiltonian::cHamiltonian> hamRef;
    // The reference's XC points: kept across pilot rounds or freed when this comparison ends, as the retention policy says.  At function
    // scope, so it decides AFTER the comparison has built the reference's tables (their bytes are what it weighs).
    struct RetainAtEnd
    {
        Imp& imp; const qchem::Hamiltonian::XCQuadrature* q; std::string name; qchem::policy::XCPointsRetention stated;
        ~RetainAtEnd() { try { imp.DecideReferenceRetention(q, name, stated); } catch (...) {} }   // a report failure must not mask the comparison's own exception
    };
    std::optional<RetainAtEnd> retain;
    // FENCED from here to the fold: the reference basis and Hamiltonian report their grids (and grid audits) as they BUILD AND FIRST
    // EVALUATE (the raster levels and the V_long sweep are lazy); a nested run keeps that out of this run's `grids` section, which must keep
    // describing the rasters the run USED.  (The run's own evaluator emitted its audits once, at its own first use, so nothing of the
    // run's lands in the fence.)  RAII: an exception mid-audit must not leave the report nested.  A REFERENCE RUN (report::SubRun): it says
    // who started it, one level in (D-REPORT-TREE-REVIEW item 1).
    std::optional<rpt::SubRun> fence(std::in_place, std::string(by)+" reference ("+referenceName+")", by, rpt::json{{"reference", referenceName}});
    // The reference's GEOMETRY: the run's, or every atom translated rigidly by `shift` (the egg-box), its molecular basis remade from
    // the frozen recipe there (as SolidSession builds a moved point).  Held to the end: the reference basis and Hamiltonian borrow them.
    std::optional<Lattice_3D> latShifted;
    // The molecular basis is BUILT with its pair-loop tolerances (GaussianBasisRecipe::Make binds them; the GPW evaluator only checks),
    // so a reference that moves one of them (the fixed-D probe's every-pair routing, its tighter collocation floor) needs its own basis
    // remade from the frozen recipe at the reference's tolerances -- the same remake the egg-box does at moved atoms.
    const BasisSet::Gaussian::GPWTolerances& runTol=opts.solid.tolerances;
    const bool referencePairLoopDiffers = raster.screenEps!=runTol.screenEps || raster.fieldSharp!=runTol.fieldSharp
                                       || raster.relCutoff!=runTol.relCutoff || raster.densityEps!=runTol.densityEps
                                       || raster.relCutoffSafety!=runTol.relCutoffSafety || raster.pairRoutingEps!=runTol.pairRoutingEps
                                       || raster.imageTailEps!=runTol.imageTailEps;   // the image-tail screen is bound at the build too (lane S 2026-12-14)
    if ((eggBox || referencePairLoopDiffers) && !S.recipe)
        throw std::invalid_argument("SolidCalculation: the reference '"+referenceName+"' needs its molecular basis remade (moved atoms or other "
                                    "pair-loop tolerances), and this run's basis was pre-built, not made from a GaussianBasisRecipe");
    std::shared_ptr<const BasisSet::Real_BS> molRef=itsImp->mol;
    if (eggBox)
    {
        UnitCell cellR(S.lattice.GetUnitCell());
        std::vector<rvec3_t> Rs; for (const Site& s : cellR.Sites()) Rs.push_back(s.R+shift);
        cellR.MoveSites(Rs);
        latShifted.emplace(S.lattice.WithCell(cellR));
    }
    const Lattice_3D& latRef = eggBox ? *latShifted : *itsImp->lat;
    const auto        stRef  = eggBox ? latShifted->GetStructure() : itsImp->st;
    if (eggBox || referencePairLoopDiffers)
    {
        GaussianBasisRecipe recipeRef=*S.recipe;
        recipeRef.tolerances=raster;
        molRef=recipeRef.Make(*stRef, latRef.GetUnitCell(), *S.pp);
    }
    {
        namespace L3 = BasisSet::Lattice;
        // The density ball: the run's, or ballScale x it -- on the knob that sets it (an auto ball is cutoffFactor x alpha_max).
        const bool autoBall = opts.solid.densityEcut<0.0;
        L3::GPWParams p{
            .densityEcut = autoBall ? opts.solid.densityEcut : ballScale*opts.solid.densityEcut, .cutoffFactor = autoBall ? ballScale*opts.solid.cutoffFactor.value() : opts.solid.cutoffFactor.value(),
            .images = opts.solid.images, .kShift = opts.solid.kShift, .ladderFactor = opts.solid.ladderFactor,
            .imposeSymmetry = S.imposed, .rasterFields = S.rasterFields, .siteSpins = S.spins, .subgroupW = S.subgroupW, .subgroupName = S.subgroupName, .freeMeshInvariant = opts.solid.quadratureMeshSymmetric.value(), .tol = raster,
            .hamPreservesReal = S.realTRIMBlocks, .screener = BasisSet::Gaussian::MakeLatticeScreener(S.policy.DAwareScreen(), raster.densityEps), .streamFold = S.policy.StreamFold()};
        ResolveGpwPoint(latRef, molRef, *S.pp, p, S.opts.solid.xcRungFeed, S.xcFitOnRaster);   // the reference's own ladder (its rasters / ball differ), sized for the same PP
        ladderRef=p.ladder;
        const auto makerRef=MakeMeshMaker(latRef.GetUnitCell());
        // The run's KB matrices (OpenWork row 288) when this reference keeps the run's molecular basis at the run's geometry: they do not read
        // the rasters, the ball or the XC mesh.  Not at moved atoms (the egg-box), nor over a remade molecular basis.
        if (!eggBox && molRef==itsImp->mol && itsImp->gpwParams) p.kbStore=itsImp->gpwParams->kbStore;
        bsRef.reset(L3::GPWFactory(latRef, molRef, makerRef, p));
        if (rpt::Depth()>0)   // the reference's grids + verdicts, as setup files the run's
        {
            rpt::Section grids("grids");
            L3::EmitGpwGrids(*ladderRef, *molRef, *p.imposition, latRef.GetUnitCell());
        }
        rpt::Scope here("hamiltonian");   // the REFERENCE Hamiltonian files as a build's does (D-REPORT-TREE-REVIEW B1): was `gridAudit` / `eggBox`
        // The XC quadrature is HANDED IN from the run's registry at the run's geometry (every reference but the egg-box's moved atoms): its
        // points are a function of (geometry, recipe, ops) alone, and the factory checks all three exactly, so a wrong hand-in throws.  The
        // TABLES too, when the reference keeps the run's molecular basis: one that remade it (referencePairLoopDiffers) keys every table
        // by its own basis, so it could only add dead entries to the store.
        const bool sharesTables = molRef==itsImp->mol;
        // THE REFERENCE'S POINTS from the run's registry: the run's own (x + 8, the ball, a fixed-D probe) or a Becke rung up (the pilot's
        // audits): the same recipes every round while the mesh holds, so built once and kept (stage 3 (2)).  Not at moved atoms (egg-box).
        qchem::Hamiltonian::XCRoute routeRef(opts.vxcFit, opts.xcRho); routeRef.xcSource=S.policy.XCSource();
        Imp::XCPoints ptsRef;
        if (!eggBox)
            ptsRef=itsImp->XCPointsFor(quadratureMesh ? *quadratureMesh : S.quadratureMesh, routeRef, qchem::Hamiltonian::ModelToXC(*opts.model), *makerRef, *p.imposition,
                                       "the reference '"+referenceName+"'");
        if (sharesTables) routeRef.phiTables.store=ptsRef.store;
        retain.emplace(RetainAtEnd{*itsImp, ptsRef.quadrature.get(), "the reference '"+referenceName+"'", opts.solid.xcPointsRetention});
        hamRef=qchem::Hamiltonian::Factory(g, stRef, bsRef.get(), coulombFitRef, double(S.Ne), *S.pp, quadratureMesh ? *quadratureMesh : S.quadratureMesh, *makerRef, *p.imposition,
                                                 routeRef,
                                                 itsImp->hubbard,
                                                 qchem::Hamiltonian::ModelToXC(*opts.model), PeriodicA1Set(opts, *stRef),
                                                 {.xcQuadrature = ptsRef.quadrature}, PointDispersion(S, latRef)).hamiltonian;   // a fixed-D reference reads no +U handle
    }
    auto cdRef=RestoreDensity(st, *bsRef, g, itsImp->setup->densityMaker);
    if (!cdRef) throw std::logic_error("GridAudit: the converged D does not restore onto the reference basis: "+cdRef.Error().details);
    if (!at.run) throw std::logic_error("GridAudit: the fixed-D point carries no density on the run's basis");
    const qchem::ChargeDensity::cDM_CD* dRun=at.run.get();   // the caller's, shared by its comparisons (FixedDPoint)
    const qchem::ChargeDensity::cDM_CD* dRef=cdRef->get();
    Ham()->RefreshForDensity(BasisView(), dRun);
    hamRef     ->RefreshForDensity(bsRef.get(),       dRef);

    GridAuditResult R; R.reference=referenceName;
    auto toVerdicts=[](const rpt::json& v)
    {
        std::vector<GridAuditVerdict> out;
        for (auto it=v.begin(); it!=v.end(); ++it) out.push_back({it.key(), it.value().value("status",std::string()), it.value().value("alias",0.0)});
        return out;
    };
    const std::vector<qchem::Hamiltonian::TermEnergy> eRun=Ham()->MakeTermEnergies(dRun), eRef=hamRef->MakeTermEnergies(dRef);
    if (eRun.size()!=eRef.size()) throw std::logic_error("GridAudit: the reference Hamiltonian has a different term list");
    for (size_t t=0;t<eRun.size();t++)
    {
        // Matched by the ENERGY ENTRIES, not the label: a raster term's description states its own point count, which is what differs.
        if (eRun[t].entries!=eRef[t].entries)
            throw std::logic_error("GridAudit: term "+std::to_string(t)+" reports '"+eRun[t].entries+"' here, '"+eRef[t].entries+"' on the reference");
        R.terms.push_back({eRun[t].label, eRun[t].entries, 0.0, eRun[t].E-eRef[t].E, eRun[t].E});
        R.ΔE+=eRun[t].E-eRef[t].E;
    }
    const std::vector<Spin> spins = g==SpinGroup::Polarized ? std::vector<Spin>{Spin::Up,Spin::Down} : std::vector<Spin>{Spin::None};
    size_t channel=0;   // the snapshot's canonical block order: spin irreps outer, basis blocks inner
    // The reference basis's blocks at their own scalars, by index: block i of the run is paired with block i of the reference.
    std::vector<std::variant<const BasisSet::Orbital_1E_IBS<double>*,const BasisSet::Orbital_1E_IBS<dcmplx>*>> refBlocks;
    bsRef->ForEachBlock([&](size_t, const auto* b) {refBlocks.emplace_back(b);});
    if (refBlocks.size()!=BasisView()->GetNumIBS()) throw std::logic_error("GridAudit: the reference basis has another block count");
    for (Spin s : spins)
        BasisView()->ForEachBlock([&]<class U>(size_t i, const BasisSet::Orbital_1E_IBS<U>* run)
        {
            const auto* const* refp=std::get_if<const BasisSet::Orbital_1E_IBS<U>*>(&refBlocks[i]);
            if (!refp) throw std::logic_error("GridAudit: block "+std::to_string(i)+" is real on one basis and complex on the other");
            const BasisSet::Orbital_1E_IBS<U>* ref=*refp;
            if (channel>=st.blocks.size() || st.blocks[channel].ms!=int(s)) throw std::logic_error("GridAudit: the snapshot's block order is not the audit's");
            const SavedBlock& sb=st.blocks[channel];
            hmat_t<dcmplx> S(sb.S.rows());
            for (size_t a=0;a<S.rows();a++) for (size_t b=a;b<S.rows();b++) S(a,b)=sb.S(a,b);
            const std::unique_ptr<LASolver<dcmplx>> frame=RunOrtho(opts).MakeSolver<dcmplx>();   // a saved block's S: no basis caches it
            frame->SetBasisOverlap(S);
            const std::string spin = s==Spin::Up ? "up" : s==Spin::Down ? "down" : "none";
            const hmat_t<dcmplx> Dp=FrameDensity(sb, S, *frame);
            auto fold=[&](const auto& a, const auto& b)
            {
                FoldΔH(a, b, sb, *frame, Dp, spin, i, R.terms, R.fdΔ);
                NearNullOf(a, b, sb, S, spin, i, R.nearNull);   // the conditioning verdict's reading (every audit; the pilot judges it)
                if (termΔH) for (size_t t=0;t<a.size();t++)   // the climbs' caches: H_run - H_reference, as FoldΔH reads it
                    if (auto it=termΔH->find(R.terms[t].entries); it!=termΔH->end())
                    {
                        const size_t n=a[t].rows();
                        hmat_t<dcmplx> d(n);
                        for (size_t r=0;r<n;r++) for (size_t c=r;c<n;c++) d(r,c)=dcmplx(a[t](r,c))-dcmplx(b[t](r,c));
                        it->second.push_back(std::move(d));
                    }
            };
            if constexpr (std::is_same_v<U,double>) fold(RealBlockOf(*Ham()).MakeTermMatrices(run,s,dRun), RealBlockOf(*hamRef).MakeTermMatrices(ref,s,dRef));
            else                                    fold(Ham()->MakeTermMatrices(run,s,dRun), hamRef->MakeTermMatrices(ref,s,dRef));
            ++channel;
        });
    {   // the largest element of each term, named: block 0's LMultiplets speak for every block (AoLMultipletSource's contract)
        const BasisSet::AoLMultipletSource* src=nullptr;
        BasisView()->ForEachBlock([&](size_t i, const auto* b) {if (i==0) src=dynamic_cast<const BasisSet::AoLMultipletSource*>(b);});
        if (src)
        {
            const auto lMultiplets=src->GetAoLMultiplets();
            for (auto& t : R.terms) if (t.maxAbsΔH>0.0)
            {
                t.maxElement.functionI=FunctionName(lMultiplets, *itsImp->st, t.maxElement.i);
                t.maxElement.functionJ=FunctionName(lMultiplets, *itsImp->st, t.maxElement.j);
            }
        }
    }
    for (const auto& t : R.terms) R.maxAbsΔH=std::max(R.maxAbsΔH, t.maxAbsΔH);
    refVerdicts=verdictsOf(*ladderRef);
    fence.reset();
    R.runVerdicts=toVerdicts(verdicts); R.referenceVerdicts=toVerdicts(refVerdicts);
    // The rigorous bound per raster term, at the COARSE side's predicted alias (whichever side that is), and the measured eta
    // (doc/GridEpsilonPlan.md §1: the bound and the calibration isolated; §5 M2c verdict 3: forces' eta on max|dH|, never on E).
    auto coarseX=[&](const char* key)
    {
        double a=0.0;
        for (const rpt::json* v : {static_cast<const rpt::json*>(&verdicts), static_cast<const rpt::json*>(&refVerdicts)}) if (v->contains(key)) a=std::max(a, (*v)[key].value("alias",0.0));
        return a>0.0 ? -std::log(a) : 0.0;
    };
    namespace G = BasisSet::Gaussian;
    for (auto& t : R.terms)
    {
        if (t.label.find("LONG-range")!=std::string::npos)
        {
            t.x=coarseX("auditVlocLong"); if (t.x<=0.0) t.x=coarseX("auditDensity");   // the kappa-sweep path has no V_long audit
            t.bound=G::kVlocLongTail.Bound(t.x); t.eta=t.bound>0.0 ? t.maxAbsΔH/t.bound : 0.0; t.etaOn="H";
        }
        else if (t.entries=="Eee")
        {
            t.x=coarseX("auditDensity"); t.bound=G::kDensityTail.Bound(t.x);
            t.eta=(t.bound>0.0 && t.E!=0.0) ? std::fabs(t.ΔE/t.E)/t.bound : 0.0; t.etaOn="E";
        }
        else if (t.entries=="Exc" && t.maxAbsΔH>0.0) t.etaOn="measured";
    }

    // REPORT, contemporaneously (pin 17): console table + the run report's `gridAudit` section.
    const std::streamsize prec0=std::cout.precision();
    report::FormatGuard keepFormat(std::cout);   // exact restore on every exit (prec0 alone missed the flags and the early returns)
    if (eggBox) std::cout<<"[egg box] rigid translation at the converged D (fixed D: the SCF egg-box differs at second order), "<<RasterName(opts.solid.tolerances)
                         <<", "<<R.reference<<": analytic terms must read 0"<<std::endl;
    else        std::cout<<"[grid audit] delivered error at the converged D: "<<RasterName(opts.solid.tolerances)<<" (this run) vs "<<R.reference<<" (reference)"<<std::endl;
    std::cout<<std::scientific<<std::setprecision(3);
    rpt::json rows=rpt::json::array();
    for (const auto& t : R.terms)
    {
        std::cout<<"[grid audit]   max|ΔH_ij| "<<std::setw(10)<<t.maxAbsΔH<<"  ΔE "<<std::setw(11)<<t.ΔE<<" Ha  ";
        if      (t.etaOn=="H" || t.etaOn=="E") std::cout<<"[x="<<std::defaultfloat<<std::setprecision(4)<<t.x<<std::scientific<<std::setprecision(3)
                                                       <<" bound "<<t.bound<<" eta_"<<t.etaOn<<" "<<t.eta<<"]  ";
        else if (t.etaOn=="measured")          std::cout<<"[MEASURED: no rigorous bound for the XC raster]  ";
        std::cout<<t.label<<" ["<<t.entries<<"]"<<std::endl;
        rows.push_back({{"term",t.label},{"entries",t.entries},{"maxAbsDH",t.maxAbsΔH},{"dE",t.ΔE},{"E",t.E},
                        {"x",t.x},{"bound",t.bound},{"eta",t.eta},{"etaOn",t.etaOn},{"trDdH",t.trDdH},{"sNormDH",t.sNormDH},{"fdDelta",t.fdΔ}});
        if (t.maxAbsΔH>0.0)
        {
            const auto& m=t.maxElement;
            double sum=0.0; for (double c : t.trDdH) sum+=c;
            std::cout<<"[grid audit]     Tr(D ΔH) "<<sum<<" = channels";
            for (double c : t.trDdH) std::cout<<" "<<c;
            std::cout<<"  S-norm "<<t.sNormDH<<"  [ΔH,D] "<<t.fdΔ<<"  max element: spin "<<m.spin<<" block "<<m.block<<" ("<<m.i<<","<<m.j<<") |D_ij| "<<m.absD
                     <<": ["<<m.functionI<<"] x ["<<m.functionJ<<"]"<<std::endl;
            rows.back()["maxElement"]={{"spin",m.spin},{"block",m.block},{"i",m.i},{"j",m.j},{"absD",m.absD},{"functionI",m.functionI},{"functionJ",m.functionJ}};
        }
    }
    std::cout<<"[grid audit]   max|ΔH_ij| "<<std::setw(10)<<R.maxAbsΔH<<"  ΔE "<<std::setw(11)<<R.ΔE<<" Ha  [ΔH,D] "<<R.fdΔ<<"  TOTAL"<<std::endl;
    for (const auto& [who,vs] : {std::pair<const char*,const rpt::json*>{"the run's own",&verdicts},{"the reference's",&refVerdicts}})
        for (auto it=vs->begin(); it!=vs->end(); ++it)
            std::cout<<"[grid audit]   "<<who<<" "<<it.key()<<": "<<it.value().value("status",std::string())
                     <<" (predicted alias "<<it.value().value("alias",0.0)<<")"<<std::endl;
    std::cout<<std::defaultfloat<<std::setprecision(prec0);
    {   // The comparison's record, one level into the audit's scope at the CALLER's cursor (a postSCF action or a pilot round: the run's
        // root today), as the reference Hamiltonian's meshes are filed above -- no longer a root-anchored EmitAt (CleanCode D-EMITAT-BOOL).
        // A ROW per comparison, its identity in fields (run, reference), never in a display-string key (D-REPORT-TREE-REVIEW C2).
        rpt::Scope audit(eggBox ? "eggBox" : "gridAudit");
        rpt::Row   cmp("comparisons");
        rpt::Set("run",RasterName(opts.solid.tolerances)); rpt::Set("reference",R.reference); rpt::Set("terms",rows);
        rpt::Set("maxAbsDH",R.maxAbsΔH); rpt::Set("dE",R.ΔE); rpt::Set("verdicts",verdicts); rpt::Set("referenceVerdicts",refVerdicts);
        rpt::json nn=rpt::json::array();   // per block: the near-null directions' λ_u, n_u, δε_u (whole and by term), the rigorous bound
        for (const auto& r : R.nearNull)
        {
            rpt::json by=rpt::json::object();
            for (size_t t=0;t<r.byTerm.size() && t<R.terms.size();t++) if (r.byTerm[t]!=0.0) by[R.terms[t].entries]=r.byTerm[t];
            nn.push_back({{"spin",r.spin},{"block",r.block},{"k",r.k},{"lambda",r.lambda},{"occ",r.occ},{"level",r.level},{"shift",r.shift},{"byTerm",by},{"weyl",r.weyl}});
        }
        rpt::Set("nearNull",nn);
    }
    return R;
}

std::vector<qchem::Hamiltonian::ACBN0Estimate> SolidCalculation::EstimateHubbardU(std::optional<qchem::Hamiltonian::ACBN0Occupancy> occupancy) const
{
    std::unique_ptr<qchem::Hamiltonian::ACBN0Estimator> est=itsImp->MakeACBN0OrNull(occupancy);
    if (!est) throw std::logic_error("SolidCalculation::EstimateHubbardU: this run carries no Hubbard manifold (RunOptions::hubbard)");
    // An imposed, folded run feeds only its irreducible blocks; the estimator completes the k-sum through the term (HubbardChannels::CompleteKSum).
    const auto* wf=Iterator()->GetWaveFunction();
    if (!wf) throw std::logic_error("SolidCalculation::EstimateHubbardU: no wave function yet");
    qchem::Response::FeedOccupiedOrbitals(*est, *wf);       // the orbital walk lives beside MakeReference (D4)
    est->Write(std::cout);                                   // the estimator reports at its own activity (pin 17)
    return est->Details();
}

std::vector<rvec_t> SolidCalculation::HubbardOccupationSpectra() const
{
    const qchem::Hamiltonian::HubbardChannels* ch=itsImp->HubbardChannelsOrNull();
    return ch ? ch->OccupationSpectra() : std::vector<rvec_t>{};
}

//---------------------------------------------------------------------------------------------------
//  THE MANIFOLD WALK (hoisted from ConvergeHubbardU's [U table] snapshot, 2026-10-30, for panel #10): the frontier (homo, lumo)
//  and each +U manifold's spin-resolved occupation sum_i f_i |<w_mu|psi_i>|^2 (k-weighted), through the +U term's OWN projectors
//  -- so it works on any XC mesh (the Becke-basin site moment needs basins).  Integrated observables, never a point sample.
namespace {
struct ManifoldWalk
{
    double homo=-std::numeric_limits<double>::infinity(), lumo=std::numeric_limits<double>::infinity();
    std::vector<double> up, dn;   //!< per manifold
};
ManifoldWalk WalkManifolds(const qchem::WaveFunction::cWaveFunction& wf, const qchem::Hamiltonian::HubbardChannels& hub)
{
    const size_t nM=hub.Channels().size();
    ManifoldWalk W; W.up.assign(nM,0.0); W.dn.assign(nM,0.0);
    // Per channel, per manifold, the occupation MATRIX sum f w ell ell^dagger (its real part: the full k-sum is real): an imposed, folded
    // run walks only its irreducible blocks, so the sum is completed by the term's ONE completion before its trace is taken.
    std::vector<rmat_t> nUp(nM), nDn(nM);
    auto walk=[&]<class U>(const qchem::Orbitals::TOrbitals<U>& os, const qchem::Irrep& ir)
    {
        const auto* blk=dynamic_cast<const qchem::BasisSet::Orbital_DFT_IBS<U,dcmplx>*>(os.GetBasisSet());
        if (!blk) throw std::logic_error("SolidCalculation::WalkManifolds: an orbital block that is not an Orbital_DFT_IBS");
        const double cap = ir.ms==qchem::Spin::None ? 2.0 : 1.0;   // a level is OCCUPIED when more than half full
        std::vector<const qchem::Orbitals::TOrbital<U>*> occ;
        for (const auto* o : os.template Iterate<qchem::Orbitals::TOrbital<U>>())
        {
            if (o->GetOccupation()>0.5*cap) W.homo=std::max(W.homo, o->GetEigenEnergy());
            else                            W.lumo=std::min(W.lumo, o->GetEigenEnergy());
            if (o->GetOccupation()!=0.0) occ.push_back(o);   // every level D holds: Methfessel-Paxton's small NEGATIVE occupations too
        }
        if (occ.empty()) return;
        mat_t<U> C(blk->GetNumFunctions(), occ.size());
        for (size_t i=0;i<occ.size();i++) { const vec_t<U>& c=occ[i]->GetCoeff(); for (size_t a=0;a<c.size();a++) C(a,i)=c[a]; }
        const auto amp=hub.ProjectorAmplitudes(*blk, C);
        const double w=ir.sym->GetWeight();
        for (size_t M=0;M<nM;M++)
        {
            const size_t m=amp[M].rows();
            rmat_t n(m,m,0.0);
            for (size_t i=0;i<occ.size();i++)
                for (size_t a=0;a<m;a++) for (size_t b=0;b<m;b++)
                    n(a,b)+=occ[i]->GetOccupation()*std::real(amp[M](a,i)*blazem::conjs(amp[M](b,i)));
            n*=w;
            auto add=[&](rmat_t& to, double share){ if (to.rows()==0) to=rmat_t(m,m,0.0); to+=share*n; };
            if      (ir.ms==qchem::Spin::Up)   add(nUp[M],1.0);
            else if (ir.ms==qchem::Spin::Down) add(nDn[M],1.0);
            else { add(nUp[M],0.5); add(nDn[M],0.5); }        // the folded doublet: half in each channel
        }
    };
    for (const auto& [ir, blockOrbitals] : wf.OrbitalBlocks())
    {
        const qchem::Orbitals::Orbitals* os=&blockOrbitals;
        if (const auto* c=dynamic_cast<const qchem::Orbitals::TOrbitals<dcmplx>*>(os)) walk(*c, ir);
        else if (const auto* r=dynamic_cast<const qchem::Orbitals::TOrbitals<double>*>(os)) walk(*r, ir);
        else throw std::logic_error("SolidCalculation::WalkManifolds: an orbital set of unknown scalar");
    }
    const bool fed=std::all_of(nUp.begin(), nUp.end(), [](const rmat_t& x){return x.rows()>0;})
                && std::all_of(nDn.begin(), nDn.end(), [](const rmat_t& x){return x.rows()>0;});
    if (fed) { hub.CompleteKSum(nUp); hub.CompleteKSum(nDn); }   // an unfed channel (no occupied level anywhere) is all zero: no completion needed
    auto tr=[](const rmat_t& x){ double t=0.0; for (size_t a=0;a<x.rows();a++) t+=x(a,a); return t; };
    for (size_t M=0;M<nM;M++) { W.up[M]=nUp[M].rows() ? tr(nUp[M]) : 0.0; W.dn[M]=nDn[M].rows() ? tr(nDn[M]) : 0.0; }
    return W;
}
} // namespace

std::vector<double> SolidCalculation::MakeHubbardMoments() const
{
    const auto* hub=itsImp->HubbardChannelsOrNull();
    if (!hub) throw std::logic_error("SolidCalculation::MakeHubbardMoments: this run carries no Hubbard manifold (RunOptions::hubbard)");
    const auto* wf=Iterator() ? Iterator()->GetWaveFunction() : nullptr;
    if (!wf) throw std::logic_error("SolidCalculation::MakeHubbardMoments: no wave function yet");
    const ManifoldWalk W=WalkManifolds(*wf, *hub);
    std::vector<double> m(W.up.size());
    for (size_t M=0;M<m.size();M++) m[M]=W.up[M]-W.dn[M];
    return m;
}

SolidCalculation::HubbardLoopResult SolidCalculation::ConvergeHubbardU(const SCFParams& params, const HubbardLoop& loop)
{
    using Est=HubbardLoop::Estimator;
    const double eV=27.211386245988;
    const bool LR = loop.estimator==Est::LinearResponse;
    const char* who = LR ? "LR" : "ACBN0";
    HubbardLoopResult R;
    const auto* hub=itsImp->HubbardChannelsOrNull();
    auto* target=itsImp->HubbardTargetOrNull();
    if (!hub || !target) throw std::logic_error("SolidCalculation::ConvergeHubbardU: this run carries no Hubbard manifold");
    const size_t nM=hub->Channels().size();
    // Which manifolds the loop SETS: ACBN0 estimates every manifold; linear response the perturbed set (hp.x's Hubbard sites),
    // fixed ONCE here -- after step 1 the sites carry a U, and a default re-derived later would mean a different set.
    if (LR)
    {
        R.estimated = loop.perturbed.empty() ? DefaultPerturbed(*hub) : loop.perturbed;
        for (size_t J : R.estimated) if (J>=nM) throw std::out_of_range("SolidCalculation::ConvergeHubbardU: a perturbed manifold index past the manifolds");
    }
    else for (size_t M=0;M<nM;M++) R.estimated.push_back(M);
    std::vector<double> Ucur;                                 // the U each manifold currently runs with (eV)
    for (size_t M=0;M<nM;M++) Ucur.push_back(M<itsImp->hubbard.size() ? itsImp->hubbard[M].U*eV : 0.0);
    R.Uin_eV=Ucur;
    R.scfConverged=itsImp->converged;

    // THE STATE an estimate is made FROM, for the [U table]: the band gap and each manifold's integrated moment.  Both read the
    // converged orbitals (pin: integrated observables, never a point sample of m(r)); the moment goes through the +U term's OWN
    // projectors, so it works on any XC mesh (the Becke-basin site moment needs basins).
    auto snapshot=[&]()
    {
        const auto* wf=Iterator()->GetWaveFunction();
        if (!wf) throw std::logic_error("SolidCalculation::ConvergeHubbardU: no wave function");
        const ManifoldWalk W=WalkManifolds(*wf, *hub);
        R.gap_eV.push_back(std::isfinite(W.lumo) && std::isfinite(W.homo) ? (W.lumo-W.homo)*eV : std::numeric_limits<double>::quiet_NaN());
        std::vector<double> m(nM); for (size_t M=0;M<nM;M++) m[M]=W.up[M]-W.dn[M];
        R.moment.push_back(m);
    };

    for (size_t n=0; n<loop.maxOuter; n++)
    {
        snapshot();
        R.outer=n+1;
        // ESTIMATE from the current (converged) state, through the ONE strategy face (H5): each strategy's input is its own
        // construction business -- ACBN0 is fed the orbitals, linear response is a solved response (+U frozen for the solve).
        std::unique_ptr<qchem::Hamiltonian::HubbardUEstimator> est;
        if (LR)
        {
            auto r=HubbardLinearResponse(loop.nq, loop.krylov, R.estimated);   // prints its own tables
            if (!r) { R.failure=r.Error().detail; std::cout<<"[LR loop "<<n<<"] the response FAILED -- the loop stops: "<<R.failure<<std::endl; break; }
            est=std::make_unique<qchem::Response::LR_HubbardU>(std::move(*r), hub->Channels());
        }
        else
        {
            auto a=itsImp->MakeACBN0OrNull(loop.acbn0Occupancy);
            qchem::Response::FeedOccupiedOrbitals(*a, *Iterator()->GetWaveFunction());
            est=std::move(a);
        }
        est->Write(std::cout);
        R.last=est->Evaluate();
        std::vector<double> Unext=Ucur;
        for (const auto& e : R.last) Unext[e.manifold]=e.U*eV;
        double dmax=0.0;
        for (size_t M : R.estimated) dmax=std::max(dmax, std::abs(Unext[M]-Ucur[M]));
        R.U_eV.push_back(Unext);
        {
            std::ostringstream os;
            os<<"["<<who<<" loop "<<n<<"] U"<<(LR?"":"_eff")<<"(eV):"; for (size_t M : R.estimated) os<<" "<<std::fixed<<std::setprecision(4)<<Unext[M];
            os<<"  max|dU|="<<std::setprecision(5)<<dmax<<(itsImp->converged ? "" : "  (SCF NOT converged)");
            std::cout<<os.str()<<std::endl;
        }
        if (dmax<loop.tolU_eV) { R.converged=true; break; }
        if (n+1==loop.maxOuter) break;
        // APPLY on the same Hamiltonian (the write is the loop's, never the estimator's: H5), then re-converge from the current density.
        for (size_t M : R.estimated) target->SetU(M, Unext[M]/eV);
        for (size_t M : R.estimated)                          // the record a save reads (SetU = one U)
            if (M<itsImp->hubbard.size()) { itsImp->hubbard[M].U=Unext[M]/eV; itsImp->hubbard[M].Uirrep.clear(); }
        Ucur=Unext;
        // A NEW STAGE, not a continued Iterate: the converged mixer history (eight near-zero Pulay residuals)
        // would extrapolate the first post-U step straight back onto the old density and report "converged"
        // in one iteration (measured 2026-09-21: E moved by exactly E_U, the orbitals not at all).  Re-seeding
        // through BuildStage gives a fresh iterator, mixer and accelerator over the current density -- exactly
        // what an annealed schedule does between its stages.
        BuildStage("+U self-consistency: U changed, a fresh history over the current density", AskedAccelerator(), itsImp->stageRecipe, ReleaseStageDensity(), params);
        auto out=ConvergeStage(params);
        R.scfConverged=bool(out);
    }
    // THE [U table]: one greppable line per estimated manifold (NOTES, 2026-10-04: "make plucking trivial").  U_0 is the FIRST estimate
    // (the response of the starting state, at U_in), U_SC the last; the gap and moment are those of the states they were estimated from.
    if (!R.U_eV.empty())
    {
        const auto ch=hub->Channels();
        for (size_t M : R.estimated)
        {
            std::ostringstream os;
            os<<std::fixed<<std::setprecision(4)<<"[U table] "<<who<<" "<<Tag()<<(Tag().empty()?"":" ")
              <<"site"<<ch[M].site<<" l="<<ch[M].l<<"  U_in="<<R.Uin_eV[M]<<"  U_0="<<R.U_eV.front()[M]<<"  U_SC="<<R.U_eV.back()[M]
              <<" eV  outer="<<R.outer<<(R.converged?" CONVERGED":" NOT-converged")
              <<"  gap "<<R.gap_eV.front()<<" -> "<<R.gap_eV.back()<<" eV  m "<<R.moment.front()[M]<<" -> "<<R.moment.back()[M];
            std::cout<<os.str()<<std::endl;
        }
    }
    return R;
}

const qchem::ChargeDensity::cDM_CD* SolidCalculation::LastIterateDensity() const {return StageDensity();}

namespace
{
//! m(r) of an unpolarized run: a field, not an absence (the molecular facade's ZeroField twin).
}

Outcome<qchem::Response::ChannelResponse,qchem::Response::ResponseFailure>
SolidCalculation::IndependentResponse(ivec3_t Nq) const
{
    const auto* hub=itsImp->HubbardChannelsOrNull();
    if (!hub) throw std::logic_error("SolidCalculation::IndependentResponse: this run carries no Hubbard manifold -- the "
                                     "response channels ARE the +U manifolds (list them at U=0 to probe without +U)");
    const auto* wf=Iterator()->GetWaveFunction();
    if (!wf) throw std::logic_error("SolidCalculation::IndependentResponse: no wave function yet");
    // NaN (a recipe with no [F,D], e.g. the Null accelerator) is passed on as UNMEASURED, never as 0.
    const double noise=std::isfinite(itsImp->lastCommutator) ? std::fabs(itsImp->lastCommutator)
                                                             : std::numeric_limits<double>::quiet_NaN();
    qchem::Response::Reference ref=qchem::Response::MakeReference(*wf, itsImp->lastOccupation,
        {.acrossK=!itsImp->setup->opts.solid.perKFermiLevels, .acrossSpin=itsImp->setup->opts.solid.spinsShareFermi}, noise);
    qchem::Response::AmplitudeProbe probe=qchem::Response::MakeHubbardProbe(ref, *wf, *hub);
    auto r=qchem::Response::IndependentResponse(ref, probe, Nq);
    if (r) r->Write(std::cout, 27.211386245988, "1/eV");     // reported at its own activity (pin 17)
    else   std::cout << "[chi0] FAILED: " << r.Error().detail << std::endl;
    return r;
}


// THE SELF-CONSISTENT RESPONSE OVER A q-MESH (R2 at q = 0, R3 at q != 0): the same Reference and probe as
// IndependentResponse, plus the AO <-> MO frame and the Hamiltonian's analytic kernel, linearised about the converged
// ORBITALS' density (the state the Reference describes -- not the mixed iterate, which on a Kerker/Pulay recipe has
// no D).  +U is FROZEN for the whole solve (Timrov eq 20) and U is read from the PERTURBED set's own inverse (§3d Q6,
// Q10), over the q-mesh's supercell.
Outcome<qchem::Response::QMeshResponse,qchem::Response::ResponseFailure>
SolidCalculation::HubbardLinearResponse(ivec3_t Nq, const KrylovParams& krylov, std::vector<size_t> perturbed,
                                        qchem::Response::HubbardResolution res, bool qStars, bool littleGroupK) const
{
    const auto* hub=itsImp->HubbardChannelsOrNull();
    if (!hub) throw std::logic_error("SolidCalculation::HubbardLinearResponse: this run carries no Hubbard manifold -- the "
                                     "response channels ARE the +U manifolds (list them at U=0 to probe without +U)");
    const auto* wf=Iterator()->GetWaveFunction();
    if (!wf) throw std::logic_error("SolidCalculation::HubbardLinearResponse: no wave function yet");
    // (An imposed run is fine: the perturbation BREAKS the imposed group, and since R3 step 3 no density path of the
    //  response symmetrizes -- the transition density is (k+q, k) pairs contracted through the B2 faces, which have
    //  no fold or star-average in them.  The step-1 refusal of an imposed raster / Γ-only run is retired with the
    //  R2 composite route it guarded; gate GPW_Si_ImposedGamma_Raster_eqFreeChi.  §3d finding 5.)
    // THE ANSATZ WAS DECIDED AT SETUP, from k and q (SolidSetup::realTRIMBlocks, user ruling 2026-11-18): a run that did not plan this
    // response built its TRIM blocks real, and the response face is complex-only.  Refused by name, never re-typed here.
    bool anyReal=false;
    BasisView()->ForEachBlock([&]<class U>(size_t, const BasisSet::Orbital_1E_IBS<U>*) {anyReal = anyReal || std::is_same_v<U,double>;});
    if (anyReal)
            return Outcome<qchem::Response::QMeshResponse,qchem::Response::ResponseFailure>::Fail({qchem::Response::ResponseFailure::Why::Configuration,
                "the setup built REAL TRIM blocks (no response was planned), and the linear response is complex-only: state the "
                "response at setup (RunOptions::Solid::responseQMeshes; a deck does it from its postSCF)"});
    // AN IMPOSED, FOLDED GROUND STATE holds only its irreducible k-blocks, and the one-site probe breaks the group the fold used: the
    // response needs the full k mesh (Response::Reference throws on a k-star > 1 block, an invariant no caller can act on).  A deck can ask
    // for it, so it is refused HERE, as an Outcome, by name (lane H 2026-12-16, OpenWork "+U occupations are WRONG on an imposed, folded k
    // mesh", remainder; gate ResponsePolarizability.GPW_Si_k222_Imposed_RefusesByName).  Unfolding the IBZ state for the response is its own row.
    if (itsImp->imposition && !itsImp->imposition->foldDirect.empty() && itsImp->lat->GetLimits()!=ivec3_t(1,1,1))
        return Outcome<qchem::Response::QMeshResponse,qchem::Response::ResponseFailure>::Fail({qchem::Response::ResponseFailure::Why::Configuration,
            "the ground state is imposed on a folded k mesh (only the irreducible k-blocks are stored), and the linear response needs the "
            "full mesh: the one-site probe breaks the group the fold used.  Converge the ground state free (imposeSymmetry false) for the "
            "response, or at Gamma"});
    if (perturbed.empty()) perturbed=DefaultPerturbed(*hub);
    const FrozenHubbard frozen(itsImp->HubbardTargetOrNull());
    const double noise=std::isfinite(itsImp->lastCommutator) ? std::fabs(itsImp->lastCommutator)
                                                             : std::numeric_limits<double>::quiet_NaN();
    // THE REFERENCE MUST BE EIGENPAIRS OF ITS OWN FOCK (OpenWork §3, 2026-10-27): R0 is a sum over states.  GDM once handed out
    // virtuals labelled with other virtuals' energies (2.7 Ha off) and chi0 came out 400x too small with nothing complaining.
    // THE BOUND: chi0's relative error is ~ residual / response gap.  1e-4 Ha keeps it <~1e-3 on a 0.1 Ha gap and still refuses
    // a mislabel (O(0.1-1) Ha) by >1000x.  Measured: Si k211 1e-10 (diagonalizing) / 8e-9 (GDM-finished); NiO k222 GDM restart
    // 1.03e-5 (its [F,D] noise 2.4e-6) -- a 1e-5 bound refused that healthy state.
    {
        // An ADOPTED state met this gate on its own Fock when it was installed, and no iteration has moved it since: not built again.
        const bool adopted=itsImp->adoptedResidual && Iterator()->GetIterationCount()==0;
        const double resid=adopted ? *itsImp->adoptedResidual : qchem::Response::EigenpairResidual(*wf, *Ham(), BasisView());
        std::cout << "[response] reference eigenpair residual max|C^H F C - diag eps| = " << resid << " Ha"
                  << (adopted ? " (measured when the state was adopted)" : "") << std::endl;
        if (!(resid<=kReferenceEigenpairGate))
        {
            std::ostringstream os;
            os << "the wave function's orbitals are not eigenpairs of their own Fock (max|C^H F C - diag eps| = " << resid
               << " Ha > 1e-4): the sum-over-states response would be wrong.  Converge the stage to a diagonalized state first.";
            std::cout << "[response] REFUSED: " << os.str() << std::endl;
            return Outcome<qchem::Response::QMeshResponse,qchem::Response::ResponseFailure>::Fail(
                {qchem::Response::ResponseFailure::Why::NotConverged, os.str()});
        }
    }
    const qchem::Response::Reference ref=qchem::Response::MakeReference(*wf, itsImp->lastOccupation,
        {.acrossK=!itsImp->setup->opts.solid.perKFermiLevels, .acrossSpin=itsImp->setup->opts.solid.spinsShareFermi}, noise);
    const auto frame=qchem::Response::MakeOrbitalFrame(ref, *wf, BasisView()->GetOverlap());
    const auto hp=qchem::Response::MakeHubbardProbe(ref, *wf, *hub, res);
    const bool resolved = res!=qchem::Response::HubbardResolution::Manifold;
    std::vector<size_t> channels;                                 // every channel of a perturbed manifold
    for (size_t c=0;c<hp.manifold.size();c++)
        if (std::find(perturbed.begin(), perturbed.end(), hp.manifold[c])!=perturbed.end()) channels.push_back(c);
    if (resolved)                                                 // say what each channel IS before the long solve
        for (size_t c=0;c<hp.manifold.size();c++)
            std::cout << "[response] channel " << c << ": " << hp.probe.Label(c) << "  [" << hp.composition[c] << "]"
                      << (std::find(channels.begin(), channels.end(), c)!=channels.end() ? "  perturbed" : "") << std::endl;
    const auto D0=wf->MakeChargeDensity();
    const auto kernel=Ham()->MakeResponseKernel(BasisView(), D0.get());
    // Each q's table is printed as that q finishes; the supercell summary (real-space blocks, U) once all are in.
    // U is printed, never consumed here (R4 owns consumption).
    using O=Outcome<qchem::Response::QMeshResponse,qchem::Response::ResponseFailure>;
    // ONE q PER STAR (KAxisPlan P3, Q9), on request: it ASSERTS the ground state has the captured group, so the response
    // audits one member.  Manifold resolution only (a channel per manifold: a site permutation and a phase, no D^l).
    std::optional<qchem::Response::QStars> stars;
    if (qStars)
    {
        if (resolved) throw std::invalid_argument("SolidCalculation::HubbardLinearResponse: qStars needs HubbardResolution::Manifold "
                                                  "(a resolved channel rotates within its manifold -- D^l, KAxisPlan P4)");
        std::vector<qchem::Response::ChannelSite> cs;
        for (const auto& m : hub->Channels()) cs.push_back({m.site, m.l});
        // The ground state's group: the Shubnikov ops of the decoration the run was BUILT with (all-zero = the space group),
        // and the sites' fractional positions -- both asked of the held lattice.
        const rmat3d_t Ainv=Invert(itsImp->lat->GetUnitCell().GetCellMatrix());
        std::vector<rvec3_t> siteFrac;
        itsImp->st->ForEachSite([&](int, const rvec3_t& r, bool)
        { siteFrac.push_back(rvec3_t(Ainv(1,1)*r.x+Ainv(1,2)*r.y+Ainv(1,3)*r.z, Ainv(2,1)*r.x+Ainv(2,2)*r.y+Ainv(2,3)*r.z,
                                     Ainv(3,1)*r.x+Ainv(3,2)*r.y+Ainv(3,3)*r.z)); });
        const auto qmesh=ref.QMesh(Nq);
        if (qmesh) stars=qchem::Response::FoldQMesh(*qmesh, itsImp->lat->ShubnikovOps(itsImp->setup->decoration), siteFrac, cs, perturbed);
    }
    // THE LITTLE GROUP of each (q, J) (KAxisPlan P5): the ground state's group MEASURED on the orbitals (ruling 1), offered the
    // Shubnikov ops of the decoration the run was built with.  ⚠ COLLINEAR: a σ op relabels the up/down blocks (MakeOrbitalImages).
    std::optional<qchem::Response::OrbitalImages> images;
    if (littleGroupK)
    {
        // POLICY LittleGroupOnAPlainMesh (lane S 2026-12-03, with QuadratureMeshInvariance): the reduction measures each op on the orbitals to 1e-6
        // and REJECTS the ops the XC numerics break, so on a plain free Becke mesh (F off by ~5e-4 under every op, measured) it reduces
        // nothing: the answer is the full mesh's (fails closed on the NUMBER, gate ResponseLittleGroup.*_ReducedEqualsFull_Long), only the
        // speed-up is lost.  Right answer at the full cost = WARN AND RUN, naming what would have bought the reduction.
        const SolidSetup& S=*itsImp->setup;
        const bool reductionLostToAPlainBeckeMesh = !S.InvariantQuadratureMesh() && S.quadratureMesh.cellKind==qcMesh::UnitCellKind::Becke;
        if (reductionLostToAPlainBeckeMesh)
            policy::Report("LittleGroupOnAPlainMesh", "little-group reduction requested on a plain XC mesh: expect no reduction (the full mesh's cost)",
                           policy::Verdict::Warn,
                           "the free run's Becke mesh is plain (policy QuadratureMeshInvariance: no consumer was stated at setup), so the orbital "
                           "measurement rejects the ops its numerics break and every (q, J) solves on the full k mesh; the answer is unchanged.  "
                           "State solid.meshSymmetric true (or, through a deck, hubbardLinearResponse.littleGroupK) when the ground state is built",
                           std::nullopt, report::json{{"kBlocks", BasisView()->GetNumIBS()}});
        images=qchem::Response::MakeOrbitalImages(ref, *wf, BasisView()->GetOverlap(), itsImp->lat->ShubnikovOps(itsImp->setup->decoration));
        images->Write(std::cout);
    }
    auto solved=qchem::Response::LinearResponse(ref, frame, *kernel, hp.probe, Nq, krylov, resolved ? channels : perturbed,
                                                stars ? &*stars : nullptr, 1e-6, images ? &*images : nullptr);
    if (!solved) { std::cout << "[response] FAILED: " << solved.Error().detail << std::endl; return solved; }
    qchem::Response::QMeshResponse r=solved.TakeValue();
    if (resolved) r.group=hp.manifold;
    r.Write(std::cout);
    const auto& lab=r.atQ[0].labels;
    report::FormatGuard keep(std::cout);
    for (const auto& v : InterSiteHubbardV(r))
        std::cout << "[V] " << lab[v.from] << " -> " << lab[v.to]
                  << " R=(" << v.R.x << "," << v.R.y << "," << v.R.z << ")  d=" << std::fixed << std::setprecision(4) << v.distance
                  << " bohr  V=" << v.V*27.211386245988 << " eV" << std::defaultfloat << std::endl;
    return O::Ok(std::move(r));
}

std::vector<SolidCalculation::InterSiteV> SolidCalculation::InterSiteHubbardV(const qchem::Response::QMeshResponse& r) const
{
    std::vector<InterSiteV> out;
    if (r.atQ.empty()) return out;
    const auto& J=r.atQ[0].perturbed;
    const size_t nJ=J.size();
    const ivec3_t Nq=r.Nq;
    const rmat_t W=r.Interaction();
    const auto ch=itsImp->HubbardChannelsOrNull()->Channels();
    auto manifold=[&](size_t c){ return r.group.empty() ? c : r.group[c]; };   // a resolved response's channel -> its manifold
    std::vector<rvec3_t> tau;                                     // the cell's site positions (Cartesian, a.u.)
    itsImp->st->ForEachSite([&](int, const rvec3_t& x, bool){ tau.push_back(x); });
    const auto A=itsImp->lat->GetUnitCell().GetCellMatrix();      // columns = a_1..a_3 (Matrix3D is 1-based)
    auto cart=[&](double f1, double f2, double f3)
    { return rvec3_t(A(1,1)*f1+A(1,2)*f2+A(1,3)*f3, A(2,1)*f1+A(2,2)*f2+A(2,3)*f3, A(3,1)*f1+A(3,2)*f2+A(3,3)*f3); };
    std::vector<ivec3_t> Rs;                                      // ToRealSpace's image order
    for (int x=0;x<Nq.x;x++) for (int y=0;y<Nq.y;y++) for (int z=0;z<Nq.z;z++) Rs.push_back(ivec3_t(x,y,z));
    for (size_t a=0;a<nJ;a++)                                     // a home-cell site
        for (size_t rr=0;rr<Rs.size();rr++)
            for (size_t b=0;b<nJ;b++)
            {
                if (rr==0 && b==a) continue;                      // the diagonal is U
                // The minimum image of (b, R) seen from (a, 0) in the supercell spanned by Nq.a_i.
                double best=std::numeric_limits<double>::infinity(); ivec3_t bestR;
                for (int n1=-1;n1<=1;n1++) for (int n2=-1;n2<=1;n2++) for (int n3=-1;n3<=1;n3++)
                {
                    const ivec3_t R(Rs[rr].x+n1*Nq.x, Rs[rr].y+n2*Nq.y, Rs[rr].z+n3*Nq.z);
                    const rvec3_t d=tau[ch[manifold(J[b])].site]+cart(R.x,R.y,R.z)-tau[ch[manifold(J[a])].site];
                    const double dist=std::sqrt(d.x*d.x+d.y*d.y+d.z*d.z);
                    if (dist<best-1e-9) {best=dist; bestR=R;}
                }
                out.push_back({.from=J[a], .to=J[b], .R=bestR, .distance=best, .V=W(a, rr*nJ+b)});
            }
    std::stable_sort(out.begin(), out.end(), [](const InterSiteV& x, const InterSiteV& y){return x.distance<y.distance;});
    return out;
}

Outcome<qchem::Response::SelfConsistentResponse,qchem::Response::ResponseFailure>
SolidCalculation::HubbardLinearResponse(const KrylovParams& krylov, std::vector<size_t> perturbed) const
{
    using O=Outcome<qchem::Response::SelfConsistentResponse,qchem::Response::ResponseFailure>;
    auto r=HubbardLinearResponse(ivec3_t(1,1,1), krylov, std::move(perturbed));
    if (!r) return O::Fail(r.Error());
    return O::Ok(std::move(r->atQ[0]));
}

// THE FINITE-DIFFERENCE CROSS-CHECK (LR-cDFT): +-alpha on manifold J, +U frozen, three fresh stages.
Outcome<SolidCalculation::FiniteDifferenceChi,SCFFailure>
SolidCalculation::HubbardFiniteDifferenceChi(size_t J, double alpha, const SCFParams& params, bool reseed)
{
    using O=Outcome<FiniteDifferenceChi,SCFFailure>;
    const auto* hub=itsImp->HubbardChannelsOrNull();
    auto* target=itsImp->HubbardTargetOrNull();
    if (!hub || !target) throw std::logic_error("SolidCalculation::HubbardFiniteDifferenceChi: this run carries no Hubbard manifold");
    const auto channels=hub->Channels();
    if (J>=channels.size()) throw std::out_of_range("SolidCalculation::HubbardFiniteDifferenceChi: no such manifold");
    // THE ANSATZ WAS DECIDED AT SETUP (SolidSetup::realTRIMBlocks): the occupations are measured through the complex-only Hubbard probe,
    // so a setup that planned no response (real TRIM blocks) is the caller's error -- refused before any SCF is spent.
    if (itsImp->setup->realTRIMBlocks)
        throw std::invalid_argument("SolidCalculation::HubbardFiniteDifferenceChi: the setup built REAL TRIM blocks (no response planned), "
                                    "and the Hubbard probe is complex-only: state RunOptions::Solid::responseQMeshes = {{1,1,1}} at setup "
                                    "(a deck's hubbardFiniteDifference does it)");
    // ⛔ An IMPOSED run's SCF star-averages the XC density every iteration (the Becke (ρ, m) projector, the raster
    // average) -- so a +-alpha run on one site would respond with a SYMMETRIZED XC potential and an unsymmetrized
    // Hartree one: neither the physical response nor the linear response's.  Found 2026-09-29 on NiO AFM-II.
    if (itsImp->setup->imposed)
        throw std::invalid_argument("SolidCalculation::HubbardFiniteDifferenceChi: an IMPOSED run symmetrizes the XC density "
                                    "every SCF iteration, and the alpha*P perturbation breaks the group -- run the cross-check FREE");
    const double alpha0 = J<itsImp->hubbard.size() ? itsImp->hubbard[J].alpha : 0.0;   // restored at the end
    // The channel occupations of the CURRENT orbitals, through the same projector amplitudes the probe uses.
    auto occupations=[&]()
    {
        const auto* wf=Iterator()->GetWaveFunction();
        if (!wf) throw std::logic_error("SolidCalculation::HubbardFiniteDifferenceChi: no wave function");
        const qchem::Response::Reference ref=qchem::Response::MakeReference(*wf, itsImp->lastOccupation,
            {.acrossK=!itsImp->setup->opts.solid.perKFermiLevels, .acrossSpin=itsImp->setup->opts.solid.spinsShareFermi}, std::numeric_limits<double>::quiet_NaN());
        const auto probe=qchem::Response::MakeHubbardProbe(ref, *wf, *hub);
        qchem::Response::BlockPairs D;                      // the state in its own MO basis: diag(occupation)
        for (const auto& [ir, blockOrbitals] : wf->OrbitalBlocks())
        {
            const auto* os=dynamic_cast<const Orbitals::TOrbitals<dcmplx>*>(&blockOrbitals);
            if (!os) throw std::logic_error("SolidCalculation::HubbardFiniteDifferenceChi: a real TRIM block slipped past the entry check");
            qchem::Response::cmat_t X(os->GetNumOrbitals(), os->GetNumOrbitals(), dcmplx(0.0));
            size_t i=0;
            for (const auto* o : os->Iterate<Orbitals::TOrbital<dcmplx>>()) {X(i,i)=o->GetOccupation(); i++;}
            D.m.push_back(X);
        }
        const cvec_t n=probe.Measure(Symmetry::Invariant(), D);
        rvec_t out(n.size());
        for (size_t I=0;I<n.size();I++) out[I]=n[I].real();
        return out;
    };
    FiniteDifferenceChi R;
    for (const auto& c : channels) R.labels.push_back("site"+std::to_string(c.site)+" l="+std::to_string(c.l));
    R.perturbed=J; R.alpha=alpha;
    std::optional<SCFFailure> failed;
    // RESEED keeps the converged ground-state density ASIDE (the +-alpha runs start from the seed, so they never
    // read it) and restores from it: the restore then starts AT the fixed point, rather than re-converging it from
    // the seed.
    std::unique_ptr<qchem::ChargeDensity::cDM_CD> ground;
    if (reseed) ground=ReleaseStageDensity();
    // THE RESTART RECIPE (OpenWork §3 "A carried density is re-filled at kT = 0", 2026-10-21): every stage below starts from a
    // converged density (the restore always; the +-alpha runs unless reseeded), where the ground state's mixing step is wrong --
    // a relax of 1.0 diverged on a restart (Si Γ 2026-09-29) and a Pulay relax 1.0 amplified FeS2's first-iterate kick.  So:
    // the LINEAR step capped at 0.3 (CLAUDE.md: a restart's linear fallback runs at 0.2-0.3), and at kT = 0 a Ladder enters at its
    // GDM rung (a smeared stage starts on DIIS: see Restart).  The caller's params and accelerator options are restored after.
    // LINEAR D-mixing only: a Kerker/Pulay step is a different alpha (the k211 FD gate converges its +-alpha runs at 0.45 and
    // NOT at 0.3 -- measured 2026-10-21).
    assert(Iterator());
    SCFParams restart=params;   // the caller's Mixer is kept (an Auto one is resolved per stage, against that stage's accelerator)
    if (SolidStageMixer(params, itsImp->stageAccel).Mixer==SCFParams::Mixing::Linear)
    {   // the START and the CEILING: capping only the start let the adaptive step grow back to 1.0 (SCFParams::MaxRelaxRo)
        restart.StartingRelaxRo=std::min(restart.StartingRelaxRo, 0.3);
        restart.MaxRelaxRo     =std::min(restart.MaxRelaxRo,      0.3);
    }
    const bool startedOnGDM=itsImp->accOpts.ladderStartOnGDM;
    itsImp->accOpts.ladderStartOnGDM = params.SmearingkT==0.0;   // kT = 0 only (see Restart)
    const SCFParams& stageParams = reseed ? params : restart;
    {
        const FrozenHubbard frozen(target);
        for (double a : {+alpha, -alpha})
        {
            target->SetPerturbation(J, alpha0+a);
            std::cout << "[LRT] manifold " << R.labels[J] << ": alpha = " << alpha0+a << " Ha, +U frozen -- re-converging" << std::endl;
            // A FRESH stage (see ConvergeHubbardU): from the SEED, or from the current state.  The +U term stays
            // frozen at the GROUND STATE's n either way -- the freeze lives in the term, not in the density.
            if (reseed) BuildStage("finite-difference LRT: alpha "+std::to_string(alpha0+a)+" Ha, from the seed", AskedAccelerator(), itsImp->stageRecipe, nullptr, stageParams);
            else        BuildStage("finite-difference LRT: alpha "+std::to_string(alpha0+a)+" Ha", AskedAccelerator(), itsImp->stageRecipe, ReleaseStageDensity(), stageParams);
            auto out=ConvergeStage(stageParams);
            if (!out) {failed=out.Error(); break;}
            (a>0 ? R.nPlus : R.nMinus)=occupations();
        }
        target->SetPerturbation(J, alpha0);
    }
    // RESTORE the unperturbed, unfrozen state -- the run is left as it was found, whatever happened above.
    BuildStage("finite-difference LRT: restore the unperturbed state", AskedAccelerator(), itsImp->stageRecipe, reseed ? std::move(ground) : ReleaseStageDensity(), restart);
    R.restored=bool(ConvergeStage(restart));
    itsImp->accOpts.ladderStartOnGDM=startedOnGDM;
    std::cout << "[LRT] unperturbed state restored: " << (R.restored ? "converged" : "NOT converged") << std::endl;
    if (failed) return O::Fail(*failed);
    R.chi=rvec_t(R.nPlus.size());
    report::FormatGuard keep(std::cout);
    std::cout << "[LRT] chi_IJ = dn_I/dalpha_J, J = " << R.labels[J] << ", alpha = " << alpha << " Ha (1/Ha):";
    for (size_t I=0;I<R.chi.size();I++)
    {
        R.chi[I]=(R.nPlus[I]-R.nMinus[I])/(2*alpha);
        std::cout << "  " << R.labels[I] << " " << std::setprecision(8) << R.chi[I];
    }
    std::cout << std::endl;
    return O::Ok(std::move(R));
}

// THE FD ORACLE'S DOOR (friend only, forward.H).
qchem::Hamiltonian::cHamiltonian& SolidCalculation::ResponseHamiltonian() const {return *Ham();}
const qchem::Hamiltonian::HubbardHandle* SolidCalculation::ResponseHubbard() const {return itsImp->hubbardHandle ? &*itsImp->hubbardHandle : nullptr;}
std::vector<std::string> SolidCalculation::ForceMissingGradients() const
{
    if (!Ham()) throw std::logic_error("SolidCalculation::ForceMissingGradients: no Hamiltonian yet");
    return Ham()->MissingGradients(BasisView(), itsImp->st.get());
}
std::vector<Hamiltonian::TermForce> SolidCalculation::ForceTermForces() const
{
    if (!Ham() || !StageDensity()) throw std::logic_error("SolidCalculation::ForceTermForces: no converged run");
    Ham()->RefreshForDensity(BasisView(), StageDensity());   // the terms' density state (a post-SCF audit may have moved it)
    return Ham()->MakeTermForces(BasisView(), StageDensity(), itsImp->st.get());
}
std::vector<Hamiltonian::TermVirial> SolidCalculation::ForceTermVirials() const
{
    if (!Ham() || !StageDensity()) throw std::logic_error("SolidCalculation::ForceTermVirials: no converged run");
    Ham()->RefreshForDensity(BasisView(), StageDensity());   // the terms' density state, as ForceTermForces
    return Ham()->MakeTermVirials(BasisView(), StageDensity(), itsImp->st.get());
}
std::vector<std::string> SolidCalculation::ForceMissingVirials() const
{
    if (!Ham()) throw std::logic_error("SolidCalculation::ForceMissingVirials: no Hamiltonian yet");
    return Ham()->MissingVirials(BasisView(), itsImp->st.get());
}
// The whole virial at the converged density and its energy-weighted W (the overlap's virial, the Pulay term, is W's).
rmat3d_t SolidCalculation::ForceVirial() const
{
    if (!Ham() || !StageDensity()) throw std::logic_error("SolidCalculation::ForceVirial: no converged run");
    const BlockedMatrix W=MakeEnergyWeightedDensity();
    Ham()->RefreshForDensity(BasisView(), StageDensity());
    return Ham()->MakeVirial(BasisView(), StageDensity(), W, itsImp->st.get());
}
SolidCalculation::TermsAtD SolidCalculation::ForceTermsAt(const SavedState& state) const
{
    const SpinGroup g = itsImp->setup->Polarized() ? SpinGroup::Polarized : SpinGroup::UnPolarized;
    auto cd=RestoreDensity(state, *BasisView(), g, itsImp->setup->densityMaker);
    if (!cd) throw std::logic_error("SolidCalculation::ForceTermsAt: the stated D does not restore onto the run's basis: "+cd.Error().details);
    const qchem::ChargeDensity::cDM_CD* d=cd->get();
    Ham()->RefreshForDensity(BasisView(), d);
    TermsAtD R{Ham()->MakeTermEnergies(d), {}};
    const std::vector<Spin> spins = g==SpinGroup::Polarized ? std::vector<Spin>{Spin::Up,Spin::Down} : std::vector<Spin>{Spin::None};
    for (Spin s : spins)
        BasisView()->ForEachBlock([&]<class U>(size_t, const BasisSet::Orbital_1E_IBS<U>* run)
        {
            std::vector<hmat_t<dcmplx>> hs;
            auto take=[&](const auto& ms)
            {
                for (const auto& m : ms)
                {
                    const size_t n=m.rows();
                    hmat_t<dcmplx> h(n);
                    for (size_t r=0;r<n;r++) for (size_t c=r;c<n;c++) h(r,c)=dcmplx(m(r,c));
                    hs.push_back(std::move(h));
                }
            };
            if constexpr (std::is_same_v<U,double>) take(RealBlockOf(*Ham()).MakeTermMatrices(run,s,d));
            else                                    take(Ham()->MakeTermMatrices(run,s,d));
            R.H.push_back(std::move(hs));
        });
    return R;
}

std::vector<Hamiltonian::TermEnergy> SolidCalculation::FrozenTermEnergiesAt(const UnitCell& cell) const
{
    const SavedState D=Carry();
    const SolidSetup& S=*itsImp->setup;
    const Lattice_3D lat=S.lattice.WithCell(cell);
    // The molecular basis AT the strained centres (a Gaussian's centre moves, its shape is kept): the setup's frozen recipe, as a session
    // step makes it.  A plane-wave basis does not read it.
    std::shared_ptr<const BasisSet::Real_BS> mol=itsImp->mol;
    if (!S.planeWave)
    {
        if (!S.recipe) throw std::logic_error("SolidCalculation::FrozenTermEnergiesAt: a Gaussian setup resolved from a pre-built basis cannot follow a strain");
        mol=S.recipe->Make(*lat.GetStructure(), lat.GetUnitCell(), *S.pp);
    }
    std::unique_ptr<SolidCalculation> c(new SolidCalculation(BuildOnly{}));
    c->BuildPoint(itsImp->setup, lat, mol);
    const SpinGroup g=c->itsImp->setup->Polarized() ? SpinGroup::Polarized : SpinGroup::UnPolarized;
    auto seed=RestoreDensity(D, *c->BasisView(), g, c->itsImp->setup->densityMaker);
    if (!seed) throw std::logic_error("SolidCalculation::FrozenTermEnergiesAt: the density does not fit the point: "+seed.Error().details);
    c->BuildRun(seed.TakeValue(), SCFParams{}, SCFAccelerators::Type::Auto, SCFRecipe::Auto, /*restored*/false, /*exactResume*/false);   // the Hamiltonian
    auto cd=RestoreDensity(D, *c->BasisView(), g, c->itsImp->setup->densityMaker);
    if (!cd) throw std::logic_error("SolidCalculation::FrozenTermEnergiesAt: the density does not fit the point: "+cd.Error().details);
    c->Ham()->RefreshForDensity(c->BasisView(), cd->get());
    return c->Ham()->MakeTermEnergies(cd->get());
}
const WaveFunction::cWaveFunction& SolidCalculation::ResponseWaveFunction() const
{
    const auto* wf=Iterator()->GetWaveFunction();
    if (!wf) throw std::logic_error("SolidCalculation: no wave function yet");
    return *wf;
}

// The caller's observer is SWAPPED IN behind the facade's own (AttachProbes composes the two), so
// attaching telemetry late cannot silently disarm the outcome detectors.
void   SolidCalculation::OnIteration(Observer obs)      { CalculationImp::OnIteration(std::move(obs)); AttachProbes(); }
bool   SolidCalculation::DidConverge()    const         { return itsImp->converged; }
size_t SolidCalculation::IterationCount() const         { return GraphIterations(); }   // the run's, a pilot's re-convergences included
size_t SolidCalculation::StoppedStageIterations() const { return itsImp->stoppedStageIterations; }

const RunDiagnostics& SolidCalculation::Diagnostics() const { return itsImp->diag; }

qcMesh::MeshParams  SolidCalculation::ResolvedQuadratureMesh() const { return itsImp->setup->quadratureMesh; }
const BasisSet::Complex_BS& SolidCalculation::Basis() const { return *BasisView(); }


//====================================================================================================
//  THE GEOMETRY POINT and THE SOLID SESSION (doc/CalcNetworkReview.md §7, step 8)
//====================================================================================================
//! \brief A GEOMETRY CLIENT's setup (pin 31): what a session's first point and \c PrepareGeometryPoint change in the resolved setup -- the
//! pilot's rigorous start and the XC mesh that follows the atoms.  Shared so the two build the SAME point.
static std::shared_ptr<const SolidSetup> GeometryClientSetup(std::shared_ptr<const SolidSetup> setup)
{
    // ITS IMAGE-TAIL SCREEN AND PAIR ROUTING ARE THE MATRIX-ELEMENT CLIENT'S (policies ImageTailScreen, user 2026-12-14, and PairRoutingEps,
    // user 2026-12-12): eps / η_tail,H and eps / η_H(alpha_max), tighter than the energy run's the setup resolved, since this client holds
    // max|ΔH_ij| <= eps per element.  It re-binds the frozen recipe and remakes the reference basis, so it comes before anything reads
    // setup->mol.  A no-op on stated or target-free tolerances, and on a setup already re-bound.
    if (auto h=setup->ForClient(BasisSet::Gaussian::ClientConsumes::MatrixElements)) setup=std::move(h);
    // ITS PILOT STARTS AT THE BOUND (the controller's condition 2): a geometry run settles near the rigorous L(eps) (eta = 1) anyway --
    // NaF's path settled at x 17.1 / 16.7 against 19.4 / 21.6 -- so starting there replaces a ball-raster SCF plus a re-convergence by one
    // SCF the audit usually just confirms (it can still raise; it never lowers).  An energy run keeps the ball start: it settles at x 0-7,
    // and the bound would cost it up to ~10x the raster on every run.
    if (!setup->rastersResolved && !setup->planeWave)
    {
        BasisSet::Gaussian::GridAccuracy rig=setup->opts.solid.grid; rig.eta=BasisSet::Gaussian::AccuracyCalibration{};
        setup=setup->Regridded({.tolerances=rig.Stated(setup->opts.solid.tolerances),
                                .why="a geometry run's pilot starts at the rigorous bound (eta = 1), not on the ball's own rasters"});
    }
    // ITS XC ROUTE FOLLOWS THE CONSUMER (user ruling 2026-11-01, pin 31): v_xc[rho] on a fixed uniform raster does not follow the atoms and
    // cannot meet max|dH| <= eps at any affordable x (Si Gamma: 3e-5 per element at x 150, a power law), so a geometry run whose XC was the
    // facade's choice (Auto) takes the atom-centred Becke mesh, which pin 30 makes admissible on a solid (H_R = {e}); the pilot then sizes
    // it on the nested ladder.  A STATED mesh is obeyed, and so is the CP2K-parity veto (policy.beckeXC) -- a declared deviation.
    // AND ITS FIRST POINT ENTERS AT THE RUNG THE TARGET NEEDS (2026-11-05), as its rasters start at the bound above: an unresolved setup has a pilot
    // to come, and that audit stays the gate.  A later point keeps the mesh the first one settled.  What stays at (40, 29) is an ENERGY point, not a
    // geometry one: a deck's own run before its `displace` builds that mesh seven times on MnO, once for its SCF and the rest for its raster pilot's
    // rebuilds of the same mesh, and no ladder is involved there.
    const bool xcRecipeUnstated = setup->opts.quadratureMesh->cellKind==qcMesh::UnitCellKind::Auto || setup->opts.quadratureMeshKindOnly;   // the kind alone: sized too
    if (!setup->planeWave && xcRecipeUnstated && setup->policy.BeckeXC())
    {
        const bool toBecke=setup->quadratureMesh.cellKind!=qcMesh::UnitCellKind::Becke;
        if (toBecke || !setup->rastersResolved)
        {
            // Through the setup's one grid door (SolidSetup::Regridded, policy SetupRegrid): the route to Becke first -- no uniform-first
            // fallback (selector A is an energy run's), and the raster then serves V_H alone, as a setup that chose Becke routes it (lane A's
            // RasterRouting; until 2026-11-26 a mesh switched here kept the uniform route's HartreeXC field floor) -- then the entry rung.
            SolidSetup::GridEdit route{.xcUniformFirst=false, .why="a geometry run's XC mesh must follow the atoms: the Becke route"};
            if (toBecke) { route.quadratureMesh=qcMesh::BeckeXCParams(setup->quadratureMesh.partition); route.reRoute=true; }
            std::shared_ptr<SolidSetup> becke=setup->Regridded(route);
            const double target=setup->opts.accuracy.eps;   // per matrix element on this consumer (GridAccuracy::Target)
            if (!setup->rastersResolved)
                becke=becke->Regridded({.quadratureMesh=qcMesh::BeckeEntryRung(becke->quadratureMesh, target, setup->opts.solid.beckeLadder),
                                        .why="a geometry run's first point enters the Becke ladder at the rung the target needs"});
            const auto& b=setup->opts.solid.beckeLadder;
            std::cout<<"[XC grid choice] the client consumes H (a geometry run): the XC mesh must follow the atoms -> "<<qcMesh::BeckeRungName(becke->quadratureMesh, becke->InvariantQuadratureMesh())
                     <<"  (no rigorous bound; calibrated entry: angular "<<b.angularError53*std::pow(b.angularFactor, (becke->quadratureMesh.angularDegree-53)/6.0)
                     <<", radial "<<b.radialError100*std::pow(b.radialFactor, (becke->quadratureMesh.nRadial-100)/20.0)<<", target "<<target<<")"<<std::endl;
            {
                qchem::report::Scope here("beckeEntry");
                qchem::report::Set("mesh", qcMesh::BeckeRungName(becke->quadratureMesh, becke->InvariantQuadratureMesh()));
                qchem::report::Set("target", target);
            }
            setup=std::move(becke);
        }
    }
    return setup;
}

std::unique_ptr<SolidCalculation> SolidCalculation::AtGeometry(std::shared_ptr<const SolidSetup> setup, const Lattice_3D& lat,
                                                               std::shared_ptr<const BasisSet::Real_BS> mol, const SavedState* carry,
                                                               const std::vector<SCFStage>& schedule, bool lowdin, Observer onIteration,
                                                               std::shared_ptr<RunControl> control, bool needForces, bool needStress)
{
    // A gradient request the point's Hamiltonian cannot meet stops the point after its Hamiltonian and BEFORE its SCF.
    auto refused=[&](const SolidCalculation& p){ return (needForces && !p.MissingGradients().empty()) || (needStress && !p.MissingVirials().empty()); };
    if (schedule.empty())
        throw std::runtime_error("SolidCalculation: an EMPTY schedule has no meaning -- pass at least one stage.");
    std::unique_ptr<SolidCalculation> c(new SolidCalculation(BuildOnly{}));
    c->CalculationImp::OnIteration(std::move(onIteration));
    c->Control(std::move(control));   // the session's run control, before any SCF of this point polls it
    // A SURFACE POINT: its client consumes matrix elements (a geometry -- forces, a path), so a pilot sizes on max|dH_ij|.
    c->itsImp->consumes=BasisSet::Gaussian::ClientConsumes::MatrixElements;
    setup=GeometryClientSetup(std::move(setup));   // the rigorous pilot start and the XC mesh that follows the atoms (PrepareGeometryPoint too)
    {
        qchem::report::Timed residue("setup: facade ctor (residue -- decisions between the named buckets)");
        c->BuildPoint(std::move(setup), lat, std::move(mol));
        // POLICY RunRastersAndTablesMemory, at every point (a strain resizes the rasters): thrown, as this door throws every refusal.
        if (auto r=c->AdmitRunRasters(SizesOf(c->itsImp->ladder), /*beforeTheLadder*/false))
            throw policy::Refused("RunRastersAndTablesMemory", "REFUSED ON RESOURCES: "+r->Summary());
        if (!carry)
        {
            c->BuildRun(nullptr, schedule.front().params, schedule.front().accelerator, schedule.front().recipe, /*restored*/false, /*exactResume*/false);
            if (refused(*c)) return c;   // refused before any SCF (the caller discards it)
            std::optional<qchem::report::Row> stageRow;   // a 2+ stage schedule files each stage in its own row (as the base schedule does)
            if (schedule.size()>1) { stageRow.emplace("stages"); qchem::report::Set("stage", 0L); }
            (void)c->ConvergeStage(schedule.front().params);
        }
        else
        {
            // THE CARRY: the previous point's D, block for block, onto this point's basis -- the same recipe at moved atoms, so the
            // block layout (k, size, realness) is the one RestoreDensity asserts.  A WorkingDensity, NOT a restored one: the
            // Hamiltonian moved with the atoms, so the Auto policy's carried-stage branch (Null + Pulay on D) applies.
            const SpinGroup g=c->itsImp->setup->Polarized() ? SpinGroup::Polarized : SpinGroup::UnPolarized;
            std::optional<SavedState> moved;
            if (lowdin) { moved=*carry; LowdinCarry(*moved, *c->BasisView(), g); carry=&*moved; }
            auto cd=RestoreDensity(*carry, *c->BasisView(), g, c->itsImp->setup->densityMaker);
            if (!cd) throw std::logic_error("SolidCalculation::AtGeometry: the carried density does not fit the new point: "+cd.Error().details);
            const SCFStage& last=schedule.back();
            c->BuildRun(cd.TakeValue(), last.params, last.accelerator, last.recipe, /*restored*/false, /*exactResume*/false);
            if (refused(*c)) return c;   // refused before any SCF (the caller discards it)
            (void)c->ConvergeStage(last.params);
        }
    }
    if (!carry && schedule.size()>1) c->RunRestOf(schedule);
    c->CalibrateRasters(schedule.back().params);   // C2 step 3: on an unresolved setup (a session's first point) the pilot sizes the rasters
    return c;
}

std::vector<std::string> SolidCalculation::MissingGradients() const
{
    if (!Ham()) throw std::logic_error("SolidCalculation::MissingGradients: no Hamiltonian yet");
    std::vector<std::string> missing=Ham()->MissingGradients(BasisView(), itsImp->st.get());
    if (auto why=policy::PartitionForcesRefusal(itsImp->setup->quadratureMesh)) missing.push_back(*why);   // the mesh's, not a term's
    return missing;
}

BlockedMatrix SolidCalculation::MakeEnergyWeightedDensity() const
{
    const auto* wf=Iterator() ? Iterator()->GetWaveFunction() : nullptr;
    if (!wf || !StageDensity()) throw std::logic_error("SolidCalculation::MakeEnergyWeightedDensity: no converged run");
    BlockedMatrix W=wf->MakeEnergyWeightedDensity();
    ProjectSpinPairs(W, *BasisView(), wf->GetSpinGroup());   // composed as the run's D is (a magnetic group's pairs)
    return W;
}

rvec3vec_t SolidCalculation::MakeForces() const
{
    if (!Ham() || !StageDensity()) throw std::logic_error("SolidCalculation::MakeForces: no converged run");
    const BlockedMatrix W=MakeEnergyWeightedDensity();
    Ham()->RefreshForDensity(BasisView(), StageDensity());   // the terms' density state (a post-SCF audit may have moved it)
    return Ham()->RefreshFor(BasisView(), StageDensity()).Forces(W, itsImp->st.get());
}

rmat3d_t SolidCalculation::MakeStress(const UnitCell& cell) const
{
    if (!Ham() || !StageDensity()) throw std::logic_error("SolidCalculation::MakeStress: no converged run");
    const BlockedMatrix W=MakeEnergyWeightedDensity();
    Ham()->RefreshForDensity(BasisView(), StageDensity());
    return Ham()->RefreshFor(BasisView(), StageDensity()).Stress(W, cell);
}

SolidCalculation::PointGradient SolidCalculation::Gradient(bool stress) const
{
    if (!Ham() || !StageDensity()) throw std::logic_error("SolidCalculation::Gradient: no converged run");
    PointGradient g;
    if (const auto* row=LastRow()) g.gates=row->Gates();
    g.point.energy=Result() ? Result()->Energy() : 0.0;
    g.point.iterations=Result() ? Result()->IterationCount() : 0;
    g.missing=MissingGradients();
    if (stress) for (auto& m : MissingVirials()) g.missing.push_back(std::move(m));
    if (!g.missing.empty()) return g;
    const rvec3vec_t F=MakeForces();
    std::vector<rvec3_t> f(F.size());
    for (size_t a=0;a<F.size();a++) f[a]=F[a];
    g.point.forces=std::move(f);
    if (stress) g.point.stress=MakeStress(itsImp->setup->lattice.GetUnitCell());
    return g;
}

std::vector<std::string> SolidCalculation::MissingVirials() const
{
    if (!Ham()) throw std::logic_error("SolidCalculation::MissingVirials: no Hamiltonian yet");
    std::vector<std::string> missing=Ham()->MissingVirials(BasisView(), itsImp->st.get());
    if (auto why=policy::PartitionForcesRefusal(itsImp->setup->quadratureMesh)) missing.push_back(*why);   // the mesh's, not a term's
    return missing;
}

SavedState SolidCalculation::Carry() const
{
    const auto* wf=Iterator() ? Iterator()->GetWaveFunction() : nullptr;
    if (!wf) throw std::logic_error("SolidCalculation::Carry: no wave function yet");
    return SnapshotState(*BasisView(), *wf);
}

//! One geometry point: the structure its molecular basis is built over, that basis, and the calculation -- declared in that
//! order so the calculation (which holds the Bloch basis over \c mol) dies first and the atoms last.
struct SolidSession::Point
{
    std::shared_ptr<const Structure>         cell;
    std::shared_ptr<const BasisSet::Real_BS> mol;
    std::unique_ptr<SolidCalculation>        calc;
    rmat3d_t                                 A;   //!< the geometry this point was converged at (cell columns, bohr) ...
    std::vector<rvec3_t>                     R;   //!< ... and its positions: a ConvergeAt asking for exactly these is answered from it
    std::optional<UnitCell>                  unitCell;   //!< that cell, for the point's stress
};

SolidSession::SolidSession(std::shared_ptr<const SolidSetup> setup, std::vector<SCFStage> schedule, SolidCalculation::Observer onIteration,
                           Carry carry)
    : itsSetup(std::move(setup)), itsSchedule(std::move(schedule)), itsObserver(std::move(onIteration)), itsCarry(carry)
{
    if (itsSchedule.empty()) throw std::invalid_argument("SolidSession: an EMPTY schedule has no meaning -- pass at least one stage.");
    // A SESSION'S POINTS ARE GEOMETRY CLIENTS (they consume H): their image-tail screen and pair routing are the matrix-element calibrations (policies ImageTailScreen, PairRoutingEps), bound HERE
    // so every point's basis, made from this setup's frozen recipe (or the reference basis itself), carries it.  AtGeometry's
    // GeometryClientSetup then finds it already re-bound.
    if (auto h=itsSetup->ForClient(BasisSet::Gaussian::ClientConsumes::MatrixElements)) itsSetup=std::move(h);
    if (!itsSetup->imposed && !itsSetup->planeWave && itsSetup->opts.solid.quadratureMeshSymmetric.value())
        throw std::invalid_argument("SolidSession: a FREE setup with meshSymmetric=true builds its XC mesh invariant under the group "
                                    "detected at EACH geometry, so the mesh switches as the atoms move and the surface jumps -- resolve "
                                    "the setup with RunOptions::Solid::quadratureMeshSymmetric=false (deck solid.meshSymmetric false) (the plain atom-centred mesh)");
}
SolidSession::SolidSession(std::unique_ptr<SolidCalculation> converged, std::vector<SCFStage> schedule, SolidCalculation::Observer onIteration,
                           Carry carry)
    : SolidSession(converged ? converged->SizedSetup() : throw std::invalid_argument("SolidSession: no converged run to adopt"),
                   std::move(schedule), std::move(onIteration), carry)
{
    if (!converged->Result())
        throw std::invalid_argument("SolidSession: the run to adopt has not converged -- it would seed the next point with a density that is not one");
    Control(converged->GetControl());   // the adopted run's control reaches every later point (the deck's relax: rundeck's runctl)
    auto point=std::make_unique<Point>();
    point->cell=itsSetup->lattice.GetStructure();
    point->mol=converged->SizedSetup()->mol;   // the ADOPTED run's own basis (an energy run binds eps / η_tail,E; the session's later points, eps / η_tail,H)
    point->A=itsSetup->lattice.GetUnitCell().GetCellMatrix();
    point->unitCell=itsSetup->lattice.GetUnitCell();
    itsSetup->structure->ForEachSite([&](int, const rvec3_t& r, bool){ point->R.push_back(r); });
    point->calc=std::move(converged);
    itsPoint=std::move(point);
    itsLastRasters="piloted";   // the adopted run's own pilot
    itsPointsRun=1;
}
SolidSession::~SolidSession() = default;

SolidGeometryRun MakeSolidGeometryRun(std::shared_ptr<const SolidSetup> setup, std::vector<SCFStage> schedule,
                                      SolidCalculation::Observer onIteration, SolidSession::Carry carry, bool relaxCell)
{
    if (!setup) throw std::invalid_argument("MakeSolidGeometryRun: no setup");
    if (relaxCell && !(setup->opts.solid.cellStrainAllowance>0.0))
        throw std::invalid_argument("MakeSolidGeometryRun: a cell relaxation needs RunOptions::cellStrainAllowance > 0 -- every size is "
                                    "frozen on the reference cell grown by it, so the session can follow the cell (CellHalf_Design §3)");
    const std::vector<Symmetry::SymOp> ops=setup->KeptOps(setup->lattice);
    SolidGeometryRun run;
    run.surface=std::make_unique<SolidSession>(setup, std::move(schedule), std::move(onIteration), carry);
    // The map's symmetry check at the DETECTION tolerance (GetSpaceGroup's 1e-4, fractional), in bohr along the longest lattice vector:
    // a reference the session accepts as having these ops must not be refused by the map that keeps them.
    const PESGeometry ref=run.surface->Reference();
    double aMax=0.0;
    for (size_t j=1;j<=3;j++) aMax=std::max(aMax, std::sqrt((*ref.cell)(1,j)*(*ref.cell)(1,j)+(*ref.cell)(2,j)*(*ref.cell)(2,j)+(*ref.cell)(3,j)*(*ref.cell)(3,j)));
    if (relaxCell) run.map=std::make_unique<const CellWyckoffMap>(ref, ops, ElasticModel{}, 1e-4*aMax);
    else           run.map=std::make_unique<const WyckoffMap>(ref, ops, 1e-4*aMax);
    return run;
}

PESGeometry SolidSession::Reference() const
{
    PESGeometry g;
    g.cell=itsSetup->lattice.GetUnitCell().GetCellMatrix();
    itsSetup->structure->ForEachSite([&](int Z, const rvec3_t& r, bool){ g.R.push_back(r); g.Z.push_back(Z); });
    return g;
}
const SolidCalculation* SolidSession::Current() const {return itsPoint ? itsPoint->calc.get() : nullptr;}

//------------------------------------------------------------------------------------------------------------------------------------
// THE CELL-FOLLOWING RULE (the cell half, doc/Records/CellHalf_Design.md §3 and §4 step 2; ruled 2026-11-10).  A free function of the
// setup and the asked geometry, so it moves as it is when the PES leaves the session (V-PES-ISP: the composer will call it).
//
// THE FROZEN RULE: a strained point decides no size of its own.  The setup's reference cell carries its SIZING BOX ((1+s) A_ref, set
// by SolidSetup's strain-allowance policy), the point's cell is built at the asked A with that same sizing box, and every library that
// sizes a discrete set (BuildGs, a raster's Nyquist count, a uniform mesh) decides it on the sizing box -- so every point keeps the
// reference's index sets and grid counts, and E(A) is smooth.  The allowance is what makes that sound: within it no G set is short of
// its cutoff at the actual cell (|B' m| <= σ_max |B m|, σ_max the largest principal stretch of F = A A_ref⁻¹) and no raster short
// of its demand (|a'_i| <= σ_max |a_i|).  Beyond it the point is REFUSED (CellChange): re-resolving at the new cell is the NEXT run's
// business (pin 31 catch 2), and silently re-sizing would make the surface jump.
namespace
{
struct FollowedCell
{
    UnitCell cell;
    bool     cellMoved=false;
};

//! The largest principal stretch of F: √ of the largest eigenvalue of FᵀF.
double LargestStretch(const rmat3d_t& F)
{
    const rmat3d_t C=Transpose(F)*F;
    rhmat_t M(3);
    for (size_t i=0;i<3;++i) for (size_t j=i;j<3;++j) M(i,j)=C(i+1,j+1);
    rvec_t w; rmat_t U;
    blazem::eigen(M, w, U);
    double l=0.0; for (size_t i=0;i<3;++i) l=std::max(l, w[i]);
    return std::sqrt(l);
}

Outcome<FollowedCell, PESFailure> FollowCell(const SolidSetup& S, const rmat3d_t& A, const std::vector<rvec3_t>& R)
{
    using O=Outcome<FollowedCell, PESFailure>;
    using Why=PESFailure::Why;
    const UnitCell& ref=S.lattice.GetUnitCell();
    const rmat3d_t& Aref=ref.GetCellMatrix();
    double dA=0.0, scale=0.0;
    for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) { dA=std::max(dA, std::fabs(A(i,j)-Aref(i,j))); scale=std::max(scale, std::fabs(Aref(i,j))); }
    if (!(dA>1e-12*scale))
    {
        FollowedCell f{ref, false};
        f.cell.MoveSites(R);
        return O::Ok(std::move(f));
    }
    const double s=S.opts.solid.cellStrainAllowance;
    if (s==0.0)
        return O::Fail({Why::CellChange, "the cell moved (max |dA| = "+std::to_string(dA)+" bohr) and the setup states no strain allowance: its "
                        "sizes were decided for ONE cell -- resolve it with RunOptions::cellStrainAllowance > 0 to let a geometry "
                        "run follow the cell (the frozen rule), or resolve a new setup at that cell"});
    const double stretch=LargestStretch(A*Invert(Aref));
    if (stretch>1.0+s)
        return O::Fail({Why::CellChange, "the cell's largest principal stretch from the reference is "+std::to_string(stretch)+", beyond the "
                        "setup's strain allowance 1+"+std::to_string(s)+": its frozen G sets and rasters would fall short of their cutoffs "
                        "-- resolve a new setup at a cell nearer this one (or with a larger allowance)"});
    FollowedCell f{UnitCell(A), true};
    f.cell.SetSizingCell(ref.SizingGeometry().GetCellMatrix());   // the frozen rule: the REFERENCE's sizing box, never this cell's
    size_t a=0;
    for (Site site : ref.Sites()) { site.R=R[a++]; f.cell.Insert(site); }   // every site's decoration rides (spinFlip, netCharge)
    return O::Ok(std::move(f));
}
}

Outcome<PESPoint, PESFailure> SolidSession::ConvergeAt(const std::optional<rmat3d_t>& cell, const std::vector<rvec3_t>& R,
                                                      const PESRequest& want)
{
    using O=Outcome<PESPoint, PESFailure>;
    using Why=PESFailure::Why;
    const SolidSetup& S=*itsSetup;
    // THE POINT'S TIMING BREAKDOWN (user 2026-11-22): build + SCF + forces + stress of THIS point, written one level into the row the
    // caller opened for it and printed, however the point ends.  A driver window: the point's calculation does not print its own.
    size_t pointIterations=0;
    struct PointTiming
    {
        report::TimingWindow w; const size_t& it;
        ~PointTiming() { w.Report(it); }
    } timing{report::TimingWindow((S.opts.label.empty() ? std::string("solid") : S.opts.label)+" point "+std::to_string(++itsPointsRun)), pointIterations};
    const UnitCell&   ref=S.lattice.GetUnitCell();
    const size_t      nAtoms=ref.GetNumAtoms();
    if (R.size()!=nAtoms)
        throw std::invalid_argument("SolidSession::ConvergeAt: "+std::to_string(R.size())+" positions for "+std::to_string(nAtoms)+" atoms");
    if (!cell)
        throw std::invalid_argument("SolidSession::ConvergeAt: a solid's geometry has a cell -- pass Reference().cell for a fixed-cell step");
    // FORCES: the point's own Hamiltonian names what it lacks (GeometryOptimizationPlan §13), and NO SCF is spent finding out: the term
    // set is the SETUP's, the same at every point, so a session that already holds a point asks THAT one here; the first point is built
    // up to its Hamiltonian, asked, and discarded unconverged (AtGeometry's needForces) -- MissingGradients needs the built terms and
    // blocks, never the converged density.
    auto missingForces=[](const std::vector<std::string>& missing)
    {
        std::string why="forces: these cannot give their geometry gradient yet (Hamiltonian::MissingGradients):";
        for (const auto& m : missing) why+="\n    "+m;
        return O::Fail({Why::NoGradient, why});
    };
    // STRESS, the same way: the terms' virials (and the overlap's) name what lacks a cell gradient, from the held point before any SCF.
    auto missingStress=[](const std::vector<std::string>& missing)
    {
        std::string why="stress: these cannot give their cell gradient yet (Hamiltonian::MissingVirials):";
        for (const auto& m : missing) why+="\n    "+m;
        return O::Fail({Why::NoGradient, why});
    };
    if (want.forces && itsPoint)
        if (auto missing=itsPoint->calc->MissingGradients(); !missing.empty()) return missingForces(missing);
    if (want.stress && itsPoint)
        if (auto missing=itsPoint->calc->MissingVirials(); !missing.empty()) return missingStress(missing);
    // THE HELD POINT'S OWN GEOMETRY is answered from it, no SCF re-run: same setup, same schedule, same geometry, so the same point (the
    // adopted run's reference, or a driver re-asking the incumbent).  Exact equality: a geometry that moved by roundoff is a new point.
    if (itsPoint && itsPoint->A==*cell && itsPoint->R==R)
        if (auto held=itsPoint->calc->Result())
        {
            report::Set("heldPoint", true);   // the row says it re-answered (no build, no SCF)
            PESPoint p{.energy=held->Energy(), .forces={}, .iterations=0};
            if (want.forces)
            {
                const rvec3vec_t F=itsPoint->calc->MakeForces();
                std::vector<rvec3_t> f(F.size());
                for (size_t a=0;a<F.size();a++) f[a]=F[a];
                p.forces=std::move(f);
            }
            if (want.stress) p.stress=itsPoint->calc->MakeStress(*itsPoint->unitCell);
            return O::Ok(std::move(p));
        }
    // THE POINT'S CELL, under the setup's frozen rule (FollowCell): the reference's, or a strained one within the allowance.
    auto followed=FollowCell(S, *cell, R);
    if (!followed) return O::Fail(followed.Error());
    const bool cellMoved=followed->cellMoved;
    const UnitCell& cellR=followed->cell;
    double moved=0.0;
    for (size_t a=0;a<nAtoms;a++) moved=std::max(moved, norm(R[a]-ref.Sites()[a].R));
    const Lattice_3D latR=S.lattice.WithCell(cellR);

    // THE IMPOSED GROUP must survive (Q4): a geometry that lowers it is a NEW setup, the user's choice -- never a silent re-fold.  A
    // THROW, not an Outcome: every driver that moves atoms off the group runs a lower-group setup, so this is a wiring defect.
    if (S.imposed && (moved>0.0 || cellMoved))
    {
        if (const size_t now=S.KeptOps(latR).size(), was=S.KeptOps(S.lattice).size(); now<was)
            throw std::invalid_argument("SolidSession::ConvergeAt: these positions keep "+std::to_string(now)+" of the imposed group's "+std::to_string(was)
                                        +" operations -- step through a map that keeps the group (WyckoffMap, CellWyckoffMap), or resolve a new setup with the lower group");
    }

    auto point=std::make_unique<Point>();
    point->cell=latR.GetStructure();
    point->A=*cell;
    point->R=R;
    point->unitCell=cellR;
    if (moved==0.0 && !cellMoved) point->mol=S.mol;   // the reference itself: the setup's own basis, bit for bit
    else if (S.planeWave)    point->mol=S.mol;   // a plane-wave basis does not follow the atoms or the cell (the Gaussian one is unread)
    else if (!S.recipe)
        throw std::invalid_argument("SolidSession: the atoms moved, but the setup was resolved from a PRE-BUILT basis that cannot follow "
                                    "them -- resolve it from a GaussianBasisRecipe");
    else
    {
        // THE FROZEN RECIPE at R -- and the conditioning window it was trimmed in (Q3).  The vet loop, asked about this geometry
        // with the frozen trim as its base, must find NOTHING more to drop at the run's orthoTol; if it does, the point is refused
        // rather than silently run on a different basis (re-trimming per step would make the surface discontinuous).
        const GaussianBasisRecipe& recipe=*S.recipe;
        if (S.opts.orthoTol>0.0)
        {
            auto make=[&](const BasisSet::Gaussian::LMultipletTrim& t)
            {
                GaussianBasisRecipe r=recipe;
                r.trim.removed.insert(r.trim.removed.end(), t.removed.begin(), t.removed.end());
                return r.Make(*point->cell, latR.GetUnitCell(), *S.pp);
            };
            BasisSet::Lattice::VetTrimResult vet;
            {
                qchem::report::Scope here("basisTrim");   // the re-vet files its verdict one level in (as SolidSetup's first vet)
                vet=BasisSet::Lattice::VetStageTrim(latR, MakeMeshMaker(latR.GetUnitCell()), make, {.images=S.opts.solid.images, .kShift=S.opts.solid.kShift, .tol=recipe.tolerances}, S.opts.orthoTol);   // the tolerances make() binds
            }
            if (!vet.trim.empty())
            {
                std::ostringstream os; vet.trim.Write(os);
                return O::Fail({Why::BasisConditioning, "at these positions the frozen basis is near-dependent at orthoTol "
                                +std::to_string(S.opts.orthoTol)+": the ortho step would drop "+os.str()+" -- the basis left the window "
                                "its trim was decided in (resolve a new setup at a geometry nearer this one)"});
            }
            point->mol=std::move(vet.mol);
        }
        else point->mol=recipe.Make(*point->cell, latR.GetUnitCell(), *S.pp);
    }

    // THE CARRY, then release the previous point before building the next (one point's memory at a time).
    std::optional<SavedState> carry;
    if (itsPoint) carry=itsPoint->calc->Carry();
    itsPoint.reset();
    point->calc=SolidCalculation::AtGeometry(itsSetup, latR, point->mol, carry ? &*carry : nullptr, itsSchedule, itsCarry==Carry::Lowdin,
                                         itsObserver, GetControl(), want.forces, want.stress);
    // unconverged when it names a gap: never held, so it never seeds the next point
    if (want.forces)
        if (auto missing=point->calc->MissingGradients(); !missing.empty()) return missingForces(missing);
    if (want.stress)
        if (auto missing=point->calc->MissingVirials(); !missing.empty()) return missingStress(missing);
    itsPoint=std::move(point);

    auto out=itsPoint->calc->Result();
    if (!out) return O::Fail({Why::SCF, out.Error().details, out.Error()});
    // THE RASTERS ARE FROZEN at the first converged point (C2 step 3): every later point samples on the rasters this one's pilot settled,
    // as it runs on the basis the setup froze -- a raster re-sized per point would make the surface jump.
    itsLastRasters = itsSetup->rastersResolved ? "frozen" : "piloted";
    report::Set("rasters", itsLastRasters);   // what this point paid (lane H, relax item 5)
    if (!itsSetup->rastersResolved) itsSetup=itsPoint->calc->SizedSetup();
    PESPoint p{.energy=out->Energy(), .forces={}, .iterations=out->IterationCount()};
    pointIterations=p.iterations;
    // THE DERIVATIVES at the converged D and its energy-weighted W (SolidCalculation::MakeEnergyWeightedDensity, any solid basis).
    if (want.forces)
    {
        const rvec3vec_t F=itsPoint->calc->MakeForces();
        std::vector<rvec3_t> f(F.size());
        for (size_t a=0;a<F.size();a++) f[a]=F[a];
        p.forces=std::move(f);
    }
    if (want.stress) p.stress=itsPoint->calc->MakeStress(cellR);
    return O::Ok(std::move(p));
}


//====================================================================================================
//  CRYSTAL ORBITALS IN THE 3D VIEW (OpenWork §2 "Crystal orbitals in the GUI's 3D view"; the choices are qchem.BandFields', shared with
//  a saved state's view; this is the live facade's half: its levels, its orbitals, its density maker)
//====================================================================================================

Outcome<std::unique_ptr<SolidCalculation::sf_t>, SolidCalculation::FieldRefusal> SolidCalculation::MakeLevelField(size_t level, LevelField what) const
{
    using O=Outcome<std::unique_ptr<sf_t>, FieldRefusal>;
    if (!Iterator() || !Iterator()->GetWaveFunction() || !itsImp->converged)
        return O::Fail({FieldRefusal::Why::NoState, "the SCF has not converged, so there are no crystal orbitals to draw yet"});
    const std::vector<LevelOrbital> L=WalkLevels();
    if (level>=L.size())
        return O::Fail({FieldRefusal::Why::OutOfRange, "level "+std::to_string(level)+" asked of a run with "+std::to_string(L.size())+" levels"});
    const LevelOrbital& me=L[level];
    // abstract -> abstract: a level's orbital is a field of its block's scalar
    auto real=[](const Orbitals::Orbital* o){ return dynamic_cast<const Orbitals::TOrbital<double>*>(o); };
    auto cplx=[](const Orbitals::Orbital* o){ return dynamic_cast<const Orbitals::TOrbital<dcmplx>*>(o); };
    if (what==LevelField::Signed)
    {
        if (!BandFields::IsTimeReversalInvariant(me.level.k)) return O::Fail(BandFields::SignedNotTimeReversalInvariant(me.level.label, me.level.k));
        if (const auto* r=real(me.orbital)) return O::Ok(BandFields::MakeSigned(*r));
        const auto* c=cplx(me.orbital);
        if (!c) throw std::logic_error("SolidCalculation::MakeLevelField: an orbital that is neither real nor complex valued");
        return BandFields::MakeSigned(*c, PhaseProbe(itsImp->lat->GetUnitCell()), me.level.label, me.level.k);
    }
    std::vector<BandFields::LevelRef> refs;
    for (const LevelOrbital& l : L) refs.push_back({.e=l.level.e, .f=l.level.occupation, .g=0.0, .k=l.level.k, .s=l.level.spin});
    std::vector<const ScalarFunction<double>*> rs;
    std::vector<const ScalarFunction<dcmplx>*> cs;
    for (size_t j : BandFields::DegenerateSet(refs, level, itsImp->setup->opts.scf.MergeTol, me.level.label))
    {
        if      (const auto* r=real(L[j].orbital)) rs.push_back(r);
        else if (const auto* c=cplx(L[j].orbital)) cs.push_back(c);
        else throw std::logic_error("SolidCalculation::MakeLevelField: an orbital that is neither real nor complex valued");
    }
    return O::Ok(BandFields::MakeModulus2(std::move(rs), std::move(cs)));
}

Outcome<std::unique_ptr<SolidCalculation::sf_t>, SolidCalculation::FieldRefusal> SolidCalculation::MakeBandDensity(const BandWindow& window, SpinChannel channel) const
{
    using O=Outcome<std::unique_ptr<sf_t>, FieldRefusal>;
    const auto* wf=Iterator() ? Iterator()->GetWaveFunction() : nullptr;
    if (!wf || !itsImp->converged) return O::Fail({FieldRefusal::Why::NoState, "the SCF has not converged, so there is no band density to draw yet"});
    const std::vector<StateBlock> blocks=StateBlocks(true);
    std::vector<std::vector<BandFields::LevelRef>> levels(blocks.size());
    for (size_t b=0;b<blocks.size();b++)
    {
        rvec3_t k(0,0,0);
        if (auto it=blocks[b].extras.find("k"); it!=blocks[b].extras.end() && it->second.size()==3) k=rvec3_t(it->second[0], it->second[1], it->second[2]);
        for (const Orbitals::Orbital* o : blocks[b].orbitals->Iterate())
            levels[b].push_back({.e=o->GetEigenEnergy(), .f=o->GetOccupation(), .g=double(o->GetDegeneracy()), .k=k, .s=blocks[b].irrep.ms});
    }
    auto weights=BandFields::WindowWeights(levels, window, channel, StateSpin()==SpinGroup::Polarized, itsImp->setup->opts.scf.MergeTol);
    if (!weights) return O::Fail(weights.Error());
    // THE DENSITY: every block's weighted D through the run's own density maker -- the same k weights, symmetry average and spin-pair
    // projection as rho, so the band density of every occupied band of an insulator IS rho.
    auto cd=RestoreDensity(SnapshotState(blocks, "solid", *weights), *BasisView(), StateSpin(), itsImp->setup->densityMaker);
    if (!cd) throw std::logic_error("SolidCalculation::MakeBandDensity: the band D does not fit this run's basis: "+cd.Error().details);
    std::unique_ptr<const ChargeDensity::cDM_CD> owned=cd.TakeValue();
    const ScalarFunction<double>* up  =ChargeDensity::ChannelOf(owned.get(), Spin::Up);
    const ScalarFunction<double>* down=ChargeDensity::ChannelOf(owned.get(), Spin::Down);
    if (!up || !down) up=down=nullptr;
    return O::Ok(BandFields::MakeChannelField(std::move(owned), up, down, channel));
}

//====================================================================================================
//  BAND DISPERSION (OpenWork item 3; lane G 2026-12-11, laneG-band-dispersion-signature.md): e_n(k) along a path at the converged density
//====================================================================================================

namespace
{
//! \a x as n/d with the smallest d <= \a maxDen (|x d - n| < 1e-9), or nothing.
std::optional<std::pair<long,long>> Rationalise(double x, int maxDen)
{
    for (long d=1; d<=maxDen; d++)
    {
        const double n=std::round(x*double(d));
        if (std::abs(x*double(d)-n)<1e-9) return std::make_pair(long(n), d);
    }
    return std::nullopt;
}

//! One channel's reference energies from the converged levels \a L (energy, occupation, capacity): see \c SolidCalculation::BandEdges.
SolidCalculation::BandEdges EdgesOf(const std::vector<std::array<double,3>>& L)
{
    SolidCalculation::BandEdges E;
    if (L.empty()) return E;
    const double tol=1e-8;
    bool partial=false;
    double nearestHalf=std::numeric_limits<double>::infinity();
    for (const auto& [e,f,g] : L)
    {
        const bool occupied=f>tol*std::max(g,1.0), full=f>=g-tol*std::max(g,1.0);
        if (occupied && (!E.vbm || e>*E.vbm)) E.vbm=e;
        if (!full    && (!E.cbm || e<*E.cbm)) E.cbm=e;
        if (occupied && !full)
        {
            partial=true;
            const double away=std::abs(f/g-0.5);
            if (away<nearestHalf) {nearestHalf=away; E.eFermi=e;}
        }
    }
    E.gapped = !partial && E.vbm && E.cbm && *E.vbm<*E.cbm;
    if (!partial) E.eFermi = E.vbm ? *E.vbm : (E.cbm ? *E.cbm : 0.0);
    return E;
}
} // namespace

std::vector<SolidCalculation::BandBlock> SolidCalculation::DiagonaliseAtConvergedD(const BasisSet::Complex_BS& bs, const qchem::Hamiltonian::cHamiltonian& ham,
                                                                                  size_t numBands) const
{
    const RunOptions& opts=itsImp->setup->opts;
    const auto at=ham.RefreshFor(&bs, StageDensity());   // every term's density state from the CONVERGED density (the +U n included)
    const std::vector<Spin> spins = itsImp->setup->Polarized() ? std::vector<Spin>{Spin::Up,Spin::Down} : std::vector<Spin>{Spin::None};
    // ONE blocked solve: every (spin, block) H on its spatial block's solver (the basis's ONE cached S and spectrum, Q1 and Q6, under the
    // run's ortho), the blocks threaded and bit-identical for any thread count.  Every eigenpair is solved; the caller's numBands cuts the list.
    // Its OWN frames, not the run's Imp::Frames(): those carry the SCF's partial eigensolve (numBands), valid here only when numBands == 0.
    const Blocked_LASolver frames(bs.GetOverlapSpectrum(), RunOrtho(opts));
    BlockedMatrix H;
    struct Slot {Irrep irr; rvec3_t k; bool real;};
    std::vector<Slot> order;   // the blocks in the band list's order: spins outer, basis blocks inner
    for (Spin s : spins)
        bs.ForEachBlock([&]<class U>(size_t, const BasisSet::Orbital_1E_IBS<U>* b)
        {
            const Irrep irr=b->GetIrrep(s);
            H.Of<U>()[irr]=at.MakeMatrix(b, s);
            order.push_back({irr, Symmetry::Lattice_3D::Getk(b->GetSymmetry()), std::is_same_v<U,double>});
        });
    const BlockedEigen E=frames.Solve(H);
    std::vector<BandBlock> out;
    for (const auto& [irr, k, real] : order)
    {
        const rvec_t& e=real ? E.Of<double>(irr).e : E.Of<dcmplx>(irr).e;
        BandBlock B{.k=k, .s=irr.ms, .e={}};
        const size_t n=std::min(numBands, e.size());
        B.e.resize(n);
        for (size_t j=0;j<n;j++) B.e[j]=e[j];
        out.push_back(std::move(B));
    }
    return out;
}

std::vector<SolidCalculation::BandBlock> SolidCalculation::RunBasisBandsAtConvergedD(size_t numBands) const
{
    if (!itsImp->converged || !StageDensity()) throw std::logic_error("SolidCalculation::RunBasisBandsAtConvergedD: no converged density");
    return DiagonaliseAtConvergedD(*BasisView(), *Ham(), numBands);
}

Outcome<SolidCalculation::BandPath, SolidCalculation::BandRefusal> SolidCalculation::MakeStandardBandPath(size_t pointsPerSegment) const
{
    using O=Outcome<BandPath, BandRefusal>;
    namespace SL=Symmetry::Lattice_3D;
    const UnitCell& cell=itsImp->lat->GetUnitCell();
    std::vector<SL::AtomSite> basis;
    cell.ForEachSite([&](int Z, const rvec3_t& r, bool){ basis.push_back({Z, cell.ToFractional(r)}); });
    const double tol=itsImp->setup->opts.symmetryTol;   // the run's own symmetry tolerance (bohr), as its imposition reads the cell
    // THE IDENTIFIERS, chosen HERE (the factory's burden; the face is all the rest of the code sees): spglib's names the group and its
    // standard setting, ours detects the operations the run imposes.  POLICY IdentifiersAgree: their operation SETS must agree, or the
    // standard path is refused by name -- never one silently preferred.
    const auto spg=SL::MakeSpglibIdentifier(), own=SL::MakeOwnIdentifier();
    auto a=own->Identify(cell.GetCellMatrix(), basis, tol);
    auto b=spg->Identify(cell.GetCellMatrix(), basis, tol);
    auto refuse=[](const std::string& why){ return O::Fail({BandRefusal::Why::BadPath, "no standard band path: "+why
                                                            +" -- To fix this, please state the path's corners"}); };
    if (!a) return refuse(own->Name()+": "+a.Error().details);
    if (!b) return refuse(spg->Name()+": "+b.Error().details);
    const bool agree=SL::SameOperations(*a, *b, 1e-6);
    policy::Report("IdentifiersAgree",
                   agree ? "identifiers agree: "+spg->Name()+" vs "+own->Name()+", "+std::to_string(b->operations.size())+" ops"
                         : "identifiers DISAGREE: "+spg->Name()+" finds "+std::to_string(b->operations.size())+" ops, "+own->Name()+" "
                           +std::to_string(a->operations.size()),
                   agree ? policy::Verdict::Choose : policy::Verdict::Refuse,
                   "the standard path is keyed on the identifier that names the group; the operations it found must be the ones the run's own "
                   "detection finds at its symmetryTol ("+std::to_string(tol)+" bohr)",
                   std::nullopt, qchem::report::json{{"identifier", spg->Name()}, {"own", own->Name()}, {"ops", (long)b->operations.size()},
                                                    {"ownOps", (long)a->operations.size()}, {"agree", agree}});
    if (!agree) return refuse(spg->Name()+" and "+own->Name()+" disagree on the crystal's operations at symmetryTol "+std::to_string(tol)+" bohr");
    auto h=SL::MakeHPKOTPath(*b, *spg, tol);
    if (!h) return refuse(h.Error());
    // HPKOT's segments as corners: a segment that does not start where the last one ended is a JUMP (a break before its start).
    BandPath path;
    path.pointsPerSegment=pointsPerSegment;
    path.source="HPKOT "+h->extendedBravais+", "+h->international+" ("+std::to_string(h->spaceGroup)+")";
    for (const auto& [from, to] : h->segments)
    {
        if (path.labels.empty() || path.labels.back()!=from)
        {
            if (!path.labels.empty()) path.breaks.push_back(path.labels.size()-1);
            path.labels.push_back(from);
            path.corners.push_back(h->Point(from));
        }
        path.labels.push_back(to);
        path.corners.push_back(h->Point(to));
    }
    std::string notes;
    for (const std::string& n : h->notes) notes+=(notes.empty() ? "" : "; ")+n;
    policy::Report("BandPathConvention", "the standard band path: "+path.source+", "+std::to_string(path.corners.size())+" corners",
                   policy::Verdict::Choose,
                   "Hinuma et al.'s HPKOT convention (Comp. Mat. Sci. 128, 140 (2017)) on spglib's standardized cell: a literature path for "
                   "every crystal (user ruling 2026-12-11)"+(notes.empty() ? std::string() : " -- edge case: "+notes),
                   std::nullopt, qchem::report::json{{"case", h->extendedBravais}, {"spaceGroup", h->spaceGroup},
                                                    {"international", h->international}, {"edgeCases", h->notes}});
    return O::Ok(std::move(path));
}

Outcome<SolidCalculation::Bands, SolidCalculation::BandRefusal> SolidCalculation::MakeBands(const BandPath& path, size_t numBands) const
{
    using O=Outcome<Bands, BandRefusal>;
    using Why=BandRefusal::Why;
    namespace rpt=qchem::report;
    const SolidSetup& S=*itsImp->setup;
    const RunOptions& opts=S.opts;
    const bool exactExchange = !qchem::Hamiltonian::IsDFT(*opts.model) || qchem::Hamiltonian::ModelToXC(*opts.model).exactExchange!=0.0;
    // A GUARD for the day a periodic exact exchange lands: today SolidSetup refuses a hybrid (and xc.exactExchange) first, so no solid
    // reaches this line (controller 2026-12-11: keep it, say so here).
    if (exactExchange)
        return O::Fail({Why::ExactExchange, "model "+qchem::Hamiltonian::Name(*opts.model)+" carries exact exchange: K(k) needs the density matrix "
                        "at k+q for every path k, which the converged state does not hold"});
    if (S.planeWave || !itsImp->gpwParams)
        return O::Fail({Why::PlaneWaveBasis, "the plane-wave basis builds the Γ block only, so it has no path to build -- To fix this, please run "
                        "the crystal on a Gaussian (GPW) basis"});
    if (!itsImp->converged || !StageDensity())   // after the setup's refusals: those hold whatever the SCF does
        return O::Fail({Why::NotConverged, "the SCF has not converged, so there is no density to draw bands at -- To fix this, please converge the run first"});
    // THE PATH on ONE integer grid of N divisions per axis, so every path point is a Bloch label ik/N.  EXACT when every corner is a fraction
    // with a denominator up to kMaxCornerDenominator (N = their common denominator x points per segment, the interior points land on it); else
    // FINE (N >= kFineGrid): a corner off the grid -- an HPKOT point at an irrational eta -- is SNAPPED to it, and the largest snap is reported.
    auto bad=[](const std::string& why){ return O::Fail({Why::BadPath, why}); };
    if (path.corners.size()<2) return bad("a band path needs at least 2 corners -- To fix this, please state the path's corners");
    if (!path.labels.empty() && path.labels.size()!=path.corners.size())
        return bad("the path has "+std::to_string(path.corners.size())+" corners and "+std::to_string(path.labels.size())
                   +" labels -- To fix this, please state one label per corner, or none");
    if (path.pointsPerSegment<1) return bad("pointsPerSegment must be >= 1 -- To fix this, please state a positive count");
    if (numBands<1) return bad("numBands must be >= 1 -- To fix this, please ask for at least one band");
    for (size_t b : path.breaks)
        if (b+1>=path.corners.size())
            return bad("a break after corner "+std::to_string(b)+" of a "+std::to_string(path.corners.size())+"-corner path -- To fix this, please "
                       "break only between two corners");
    const std::set<size_t> breaks(path.breaks.begin(), path.breaks.end());
    long den=1;
    bool exact=true;
    for (const rvec3_t& K : path.corners)
        for (double x : {K.x, K.y, K.z})
        {
            const auto r=Rationalise(x, kMaxCornerDenominator);
            if (r) den=std::lcm(den, r->second); else exact=false;
        }
    const long P=long(path.pointsPerSegment);
    long N=den*P;
    if (!exact) N*=(kFineGrid+N-1)/N;   // the fine grid: still a multiple of the exact corners' denominators and of P
    if (N>(1L<<20)) return bad("the path's common grid is "+std::to_string(N)+" divisions per axis -- To fix this, please state fewer points per segment");
    double maxSnap=0.0;   // the largest |k - ik/N| of a snapped corner (fractional)
    auto label=[&](size_t c)
    {
        const rvec3_t& K=path.corners[c];
        std::array<long,3> l{};
        const double comps[3]={K.x, K.y, K.z};
        for (int a=0;a<3;a++)
        {
            l[a]=std::lround(comps[a]*double(N));
            maxSnap=std::max(maxSnap, std::abs(comps[a]-double(l[a])/double(N)));
        }
        return l;
    };
    auto name=[&](size_t c){ return path.labels.empty() ? std::string() : path.labels[c]; };
    std::vector<std::array<long,3>> pathIk;
    std::vector<bool> jumpBefore;   // a point that starts a new run after a break: no arc length from its predecessor
    Bands B;
    pathIk.push_back(label(0)); jumpBefore.push_back(false);
    B.ticks.push_back({0, name(0)});
    for (size_t c=1;c<path.corners.size();c++)
    {
        const auto b=label(c);
        if (breaks.count(c-1))   // a JUMP: the next run starts at corner c, at the same abscissa; the tick reads "A|B"
        {
            pathIk.push_back(b); jumpBefore.push_back(true);
            B.ticks.back().second += "|"+name(c);
            continue;
        }
        const auto a=pathIk.back();
        for (long i=1;i<=P;i++)
        {
            std::array<long,3> ik;
            for (int x=0;x<3;x++) ik[x]= i==P ? b[x] : a[x]+std::lround(double(b[x]-a[x])*double(i)/double(P));   // exact on the exact grid
            pathIk.push_back(ik); jumpBefore.push_back(false);
        }
        B.ticks.push_back({pathIk.size()-1, name(c)});
    }
    // The DISTINCT points modulo G become the path basis's blocks (a Bloch block at k + G IS the block at k): one Bloch irrep per k.
    auto modN=[&](long v){ return int(((v%N)+N)%N); };
    std::vector<ivec3_t> kList;
    std::vector<size_t> blockOf(pathIk.size());
    for (size_t p=0;p<pathIk.size();p++)
    {
        const ivec3_t ik{modN(pathIk[p][0]), modN(pathIk[p][1]), modN(pathIk[p][2])};
        size_t j=0;
        while (j<kList.size() && !(kList[j]==ik)) j++;
        if (j==kList.size()) kList.push_back(ik);
        blockOf[p]=j;
    }
    const auto recip=itsImp->lat->Reciprocal().GetCell();
    B.distance=rvec_t(pathIk.size());
    for (size_t p=0;p<pathIk.size();p++)
    {
        B.k.push_back(rvec3_t(double(pathIk[p][0])/double(N), double(pathIk[p][1])/double(N), double(pathIk[p][2])/double(N)));
        B.distance[p] = p==0 ? 0.0 : B.distance[p-1]+(jumpBefore[p] ? 0.0 : norm(recip.ToCartesian(B.k[p]-B.k[p-1])));
    }

    // POLICY BandPath: what the pass will cost, from what the run already knows (its block size, its spin count), filed where it fires.
    const size_t nSpin = S.Polarized() ? 2 : 1;
    const double nFun  = double(itsImp->mol->GetNumFunctions());
    const double bytes = double(kList.size())*nSpin*2.0*nFun*nFun*sizeof(dcmplx);   // H and S per block and spin, complex
    const double flops = double(kList.size())*nSpin*10.0*nFun*nFun*nFun;           // one generalized Hermitian solve per block and spin
    {
        std::ostringstream d;
        d<<pathIk.size()<<" path points on "<<kList.size()<<" k-blocks ("<<nSpin<<" spin channel"<<(nSpin>1?"s":"")<<", "<<size_t(nFun)
         <<" functions each): about "<<bytes/1e6<<" MB of H and S and "<<flops/1e9<<" GFLOP of diagonalisation, plus one Hamiltonian build on the path basis";
        if (!exact) d<<"; corners off a small-fraction grid snapped to 1/"<<N<<" (largest snap "<<maxSnap<<" of a reciprocal vector)";
        const bool warn=pathIk.size()>kBandPathPointsWarn;
        policy::Report("BandPath", d.str(), warn ? policy::Verdict::Warn : policy::Verdict::Choose,
                       warn ? "a path longer than kBandPathPointsWarn ("+std::to_string(kBandPathPointsWarn)+" points) costs a k-block per point; it runs as asked"
                            : "the bands are the converged density's: a second Bloch basis over the path, one diagonalisation per k and spin, no SCF",
                       policy::Cost{.wallSeconds=std::nullopt, .memoryBytes=bytes},
                       rpt::json{{"points", (long)pathIk.size()}, {"kBlocks", (long)kList.size()}, {"functions", (long)nFun},
                                 {"spins", (long)nSpin}, {"predictedBytes", bytes}, {"predictedFlops", flops}, {"commonGrid", N},
                                 {"exactGrid", exact}, {"maxSnap", maxSnap}});
    }

    // THE PATH BASIS: the run's resolved recipe over the path's k, and a Hamiltonian over it with the run's own settings and XC quadrature.
    namespace L3=BasisSet::Lattice;
    L3::GPWParams p=*itsImp->gpwParams;
    p.kList=kList;
    p.kListMesh=ivec3_t(int(N), int(N), int(N));
    std::unique_ptr<BasisSet::Complex_BS> bsPath;
    std::unique_ptr<qchem::Hamiltonian::cHamiltonian> hamPath;
    qchem::Hamiltonian::CoulombFitSlot<dcmplx> coulombFitPath;   // the path basis's own Coulomb fit (a different basis from the run's)
    {
        rpt::SubRun fence("band path", "MakeBands", rpt::json{{"points", (long)pathIk.size()}});
        bsPath.reset(L3::GPWFactory(*itsImp->lat, itsImp->mol, itsImp->meshMaker, p));
        rpt::Scope here("hamiltonian");
        qchem::Hamiltonian::XCRoute route(opts.vxcFit, opts.xcRho);
        route.xcSource=S.policy.XCSource();
        const bool gga=qchem::Hamiltonian::IsDFT(*opts.model) && qchem::Hamiltonian::ConsumesDensityGradient(qchem::Hamiltonian::ModelToXC(*opts.model));
        route.phiTables.choose= gga ? qchem::policy::MakeGGAOrbitalTablesChooser(opts.solid.xcOrbitalTables)
                                    : qchem::policy::MakeXCOrbitalTablesChooser(opts.solid.xcOrbitalTables);
        route.phiTables.store=itsImp->phiStore;   // the run's tables: the same molecular basis on the same points
        hamPath=qchem::Hamiltonian::Factory(
            S.Polarized() ? qchem::SpinGroup::Polarized : qchem::SpinGroup::UnPolarized,
            itsImp->st, bsPath.get(), coulombFitPath, double(S.Ne), *S.pp, itsImp->xcMesh, *itsImp->meshMaker, *itsImp->symmetry, route,
            itsImp->hubbard, qchem::Hamiltonian::ModelToXC(*opts.model), PeriodicA1Set(opts, *itsImp->st),
            {.xcQuadrature=itsImp->xcQuadrature}, PointDispersion(S, *itsImp->lat)).hamiltonian;   // a band path reads no +U handle
    }
    const std::vector<BandBlock> blocks=DiagonaliseAtConvergedD(*bsPath, *hamPath, numBands);
    const size_t nb=kList.size();
    if (blocks.size()!=nb*nSpin) throw std::logic_error("SolidCalculation::MakeBands: the path basis has "+std::to_string(blocks.size()/nSpin)
                                                        +" blocks per spin, the path "+std::to_string(nb));
    size_t nBands=numBands;
    for (const auto& b : blocks) nBands=std::min(nBands, b.e.size());
    auto fill=[&](rmat_t& m, size_t spinOffset)
    {
        m=rmat_t(pathIk.size(), nBands);
        for (size_t pt=0;pt<pathIk.size();pt++)
        {
            const BandBlock& b=blocks[spinOffset*nb+blockOf[pt]];
            for (size_t j=0;j<nBands;j++) m(pt,j)=b.e[j];
        }
    };
    fill(B.up, 0);
    if (nSpin==2) fill(B.down, 1);

    // THE EDGES, from the converged run's own levels (not the path's): per channel, or jointly when the spins share one Fermi level.
    std::vector<std::array<double,3>> up, down, all;
    for (const StateBlock& b : StateBlocks(true))
        for (const Orbitals::Orbital* o : b.orbitals->Iterate())
        {
            const std::array<double,3> l{o->GetEigenEnergy(), o->GetOccupation(), double(o->GetDegeneracy())};
            all.push_back(l);
            (b.irrep.ms==Spin::Down ? down : up).push_back(l);
        }
    if (nSpin==1 || opts.solid.spinsShareFermi) B.edgesUp=B.edgesDown=EdgesOf(all);
    else {B.edgesUp=EdgesOf(up); B.edgesDown=EdgesOf(down);}
    return O::Ok(std::move(B));
}

} //namespace qchem
