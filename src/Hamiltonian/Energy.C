// File: Hamiltonian/Energy.C  The energy (and charge) accounting of one density: keyed contributions with ROLES.
//! \file Hamiltonian/Energy.C
//! \brief The energy (and charge) accounting of one density: keyed contributions with ROLES.
//! \ingroup qcHamiltonian
//
// V1.12 (user review 2026-09-13).  This used to be a struct of 13 public doubles, of which eight summed to the
// total, five were diagnostics that must NOT be summed (EenNL is a subset of Een; the Dunlap fit pieces are
// already combined into Eee) and one was not an energy at all.  Every new term family edited the struct, the
// totals, op+= and Display.  Now a term INSERTS its contribution under a unique name with a ROLE, and the
// totals are role sums -- a relativistic Hamiltonian adds "RestMass", a DFT one "Exc" (or "Eex"+"Ecorr"),
// +U adds "E_U", and nothing here changes.
export module qchem.Energy;
import std.compat;
import qchem.Types;   // rvec_t -- the per-site moments

export namespace qchem
{

//! \brief WHAT KIND of energy a contribution is -- the axis the totals are summed on.  A ROLE, not a name
//! prefix: a naming convention is one nobody compiles.
enum class EnergyRole
{
    Kinetic,    //!< \f$\langle T\rangle\f$ (NR \f$\tfrac12\langle p^2\rangle\f$, or the Dirac kinetic energy)
    Potential,  //!< an electronic potential energy: electron-ion, Hartree, exchange, correlation, +U, ...
    Constant,   //!< a density-INDEPENDENT constant of the structure: the ion-ion Madelung/Coulomb \f$E_{nn}\f$,
                //!< the periodic \f$G=0\f$ alignment \f$E_{\alpha Z}\f$ (QE/CP2K's "alpha Z" -- the finite remainder
                //!< of the divergent electron/ion \f$G=0\f$ terms once the neutralising background is imposed)
    RestMass,   //!< \f$\langle mc^2\rangle\f$ of a Dirac run
    Entropy     //!< the Mermin \f$-TS\le0\f$ of Fermi smearing: the ONLY footprint of smearing on the energy (the
                //!< entropy never touches \f$H\f$; \f$f\f$ enters only \f$D\f$).  Stamped by the iterator at fill time.
};

//! \brief One contribution.  \c TrDV is the term's EXPECTATION in the Fock operator, \f$\mathrm{Tr}(D\,V_{\rm term})\f$
//! -- the second number the BAND-ENERGY form of the total needs (\c GetBandEnergy).  Optional: a term supplies it
//! where it is free (a linear term: \f$=E\f$; a Coulomb/exchange quadratic: \f$2E\f$; a constant: 0) and leaves it
//! absent where it is not (the fitted Hartree and the XC terms under density MIXING, where \f$\mathrm{Tr}(D_{out}
//! V[\rho_{in}])\f$ is the Harris–Foulkes subtlety and is not to be guessed).  Absent is honest; the band form
//! then throws naming the term, rather than silently evaluating a different functional.
struct EnergyTerm
{
    double                E    = 0.0;
    std::optional<double> TrDV;
    EnergyRole            role = EnergyRole::Potential;
};

//! \brief A NUMERICAL APPROXIMATION whose delivered error the energy pass can ESTIMATE from what it already holds: the key of
//! \c EnergyBreakdown::AddErrorEstimate, and of the SCF trace's error/epsilon columns (OpenWork "Error/ε columns in the iteration log",
//! user 2026-12-29).  Each is an ESTIMATE in Ha, never a bound; a probe, so nothing in an SCF reads it.  How each measured against the truth:
//! doc/Records/ErrorColumns.md.
enum class ErrorSource
{
    //! The XC quadrature, by its electron count: \f$\tfrac43|E_{xc}|\,|\int\rho-N|/N\f$, the first-order XC energy of a density scaled by the
    //! count's error (\f$E_x\propto\lambda^{4/3}\f$).  ERRS EITHER WAY (the count can cancel between regions).  Covered by the mesh pilot, the audits.
    XCMesh,
    //! The Hartree density's own points (a raster, a \f$\delta\f$ fit's mesh), by their electron count: \f$2E_H|\int\tilde\rho-N|/N\f$, the
    //! \c HartreeChargeEnergy diagnostic.  ERRS EITHER WAY, as \c XCMesh; it cannot see a raster's alias past G = 0.
    HartreeMesh,
    //! The density ball's cut: the Hartree energy beyond the last \f$G\f$, extrapolated from the outermost layers' decay (\c
    //! Fitting::FirstOrderDensityFit::BallTail).  ERRS EITHER WAY, by a few.
    DensityBall,
    //! The \f$\delta\f$ Hartree's cut in \f$l\f$: a calibrated share of what the last four \f$l\f$ made (\c
    //! qcMesh::CoulombOperator::PotentialAndLTail).  ERRS HIGH, by 4 in the median.
    HartreeLMax,
    //! The Gaussian Coulomb fit: the exact Hartree energy at this D less the fitted one (\c Fitting::ExactHartree).  Not an estimate: the error itself,
    //! never low by more than the 1e-7 Ha the exact energy may leave out.
    CoulombFit,
};

//! \brief The CHARGE accounting of the same density -- the structure the user asked for
//! (\f$\{N,\rho_\uparrow,\rho_\downarrow,\text{lost},\text{atoms}\{\rho_{i\uparrow},\rho_{i\downarrow},m_i\}\}\f$), grown as far
//! as the terms can fill it.  \c lost is the signed charge the collocation grid could not represent,
//! \f$\int\tilde\rho\,d^3r-\mathrm{Tr}(DS)\f$ (== CP2K's "Electronic density on regular grids" error; 0 on a
//! gridless path).  "Grid" is the MECHANISM, so it is not in the name.
//!
//! \c siteMoments is THE OBSERVABLE OWNER for the integrated per-site spin moments (R1.0h, 2026-09-14):
//! \f$\mu_A=\int w_A(\rho_\uparrow-\rho_\downarrow)\,d^3r\f$ in electrons, one entry per site block of the
//! XC quadrature's atom-centred partition, EMPTY when the run has none (a uniform raster, or an unpolarized
//! run -- both "not measurable", never "zero").  Filled by the spin-native XC term in its ENERGY pass, where
//! both channel rasters are already in hand -- so the number rides the same \c EnergyBreakdown the SCF
//! trace and the observer already receive, contemporaneously with the iteration that produced it.  (It
//! used to be PULLED through three faces -- Hamiltonian -> term -> sampler -- and reported from inside the
//! sampler's cache-advance branch; a value channel replaced the pull, the trace replaced the reach-in.)
//! Named partition (Becke), because until Bader's zero-flux basins land the number is partition-dependent.
struct ChargeBreakdown
{
    double lost = 0.0;
    rvec_t siteMoments;
    //! THE PIN-28 CERTIFICATE (doc/Pins.md pin 28: XC sees \f$\rho[D]\f$), FAIL CLOSED (user 2026-11-15: "we really need those run time
    //! checks to fire, because fitted rho's are constantly creeping back into Vxc").  Written ONLY by \c EnergyBreakdown::AddXC, the one door
    //! for an XC energy: \c xcBuilt says an XC energy was added, \c xcRhoCertified that EVERY XC term which added one POSITIVELY certified
    //! that the \f$\rho\f$ its \f$V_{xc}\f$ build saw is \f$\rho[D]\f$.  Both default false, so a term (or a sampler) that never certifies
    //! is treated as fitted, and the SCF throws past the seed.  \c xcRho is the trace's label ("DM", "cusp", "DMsrc", "shadow", "fit=",
    //! "fitted", "Pρ": \c ChargeDensity::XCRhoSource; empty for a term with no sampled density, HF exchange).  A label and a bit, not the
    //! enum, because this module stays below qcChargeDensity.
    std::string xcRho;
    bool        xcBuilt        = false;
    bool        xcRhoCertified = false;
    //! R2.1 (doc/SCFRobustnessPlan.md P2): how far the density the XC term's most recent \f$V_{xc}\f$ build was HANDED sat from
    //! the imposed group, \f$\max|f-Pf|/\max|\rho|\f$ over \f$(\rho,m)\f$, measured at XC's own projector just before it projects.  XC
    //! reads \f$Pf\f$, so this is not what XC saw: it is what every consumer that does NOT project (Hartree under the \f$\sigma\f$=None
    //! subgroup, the mixer) was handed -- the 4e-9 that seeded the β-MnO₂ flip leak (2026-10-28) was this number.  0 on a free run;
    //! nullopt when the XC route does not project (the raster pair route) and so cannot say.
    std::optional<double> xcGroupResidual;
    //! The imposed GGA's HEALTH (lane S 2026-12-02): \f$\max|Q\mathbf w-\mathbf w|/\max|\mathbf w|\f$ for the adjoint \f$\mathbf w\f$ the last Fock build
    //! gathered, \f$Q\f$ the vector star average.  The gather assumes \f$Q\mathbf w=\mathbf w\f$ (roundoff on an invariant mesh with orbit-uniform
    //! weights); this measures it.  0 on a free run; nullopt without a GGA.
    std::optional<double> xcAdjointResidual;
    //! THE rho-tilde SAMPLER'S AUDIT (step 2, the samp/τ column): the worst delivered max|delta rho| / tau of this iteration's sized
    //! Fourier samplings, against the direct series on a point subsample.  > 1 is over target -- reported here, acted on (one tightening
    //! of tau) only at the next SCF boundary.  nullopt when no sized sampling ran (no accuracy target, a raster, a molecule).
    std::optional<double> samplingOverTau;
};

//! \brief The energy breakdown of one density: keyed, role-tagged, insertion-ORDERED contributions (Display
//! reads in term order), plus a second map of DIAGNOSTICS that are reported but never summed.
class EnergyBreakdown
{
public:
    //! A term's contribution.  Merges by name (\f$+=\f$): the two spin channels of a polarized term, or the
    //! per-irrep pieces of one, land in ONE entry.  The role must agree with an existing entry's.
    void Add(const std::string& name, double E, EnergyRole role, std::optional<double> TrDV = std::nullopt);
    //! A diagnostic beside the contributions: reported, NEVER summed (a sub-split such as the nonlocal part of
    //! \f$E_{en}\f$, or the Dunlap fit pieces whose combination is already in the Hartree entry).  Merges (+=).
    void AddDiagnostic(const std::string& name, double v);
    //! \brief THE ONE DOOR FOR AN XC ENERGY ("Exc"; \c Add refuses that name): the energy travels WITH its pin-28 certificate, so no XC term
    //! can add one without saying what \f$\rho\f$ it saw.  \a rhoIsRhoD = the term's \f$V_{xc}\f$ build saw \f$\rho[D]\f$ (a sampler's
    //! positive certificate, \c ChargeDensity::CertifiesRhoD; HF exchange, a functional of D itself, passes true).  \a rhoLabel = the trace label.
    void AddXC(double E, std::optional<double> TrDV, const std::string& rhoLabel, bool rhoIsRhoD);

    //! \brief THE DOOR FOR A SMEARED FILL'S ENTROPY: the Mermin \f$-TS\f$ ("MinusTS", role Entropy) TOGETHER WITH the occupation rule's
    //! \f$\sigma\to0\f$ weight \a w and its \a formula, so \c GetSigmaToZeroEnergy can say what the smeared run's answer is at zero width.
    //! The weight is the RULE's (it follows from the shape of \f$f(\varepsilon)\f$: \c OccupancyRule::SigmaToZero), never chosen here.
    //! Merges like \c Add; a second stamp with a DIFFERENT weight throws (one run has one occupation rule).
    void AddEntropy(double minusTS, double w, const std::string& formula);
    //! \brief The zero-width energy of a smeared run, \f$E(\sigma\to0)\approx A-w\,(-TS)\f$ with \f$A\f$ = \c GetTotalEnergy and \f$w\f$ the
    //! occupation rule's weight (\c AddEntropy).  THIS is the number a reaction energy (a voltage) wants from a smeared metal: \f$A\f$
    //! itself carries the width's bias (Fermi-Dirac at kT 0.01 Ha: \f$A\f$ of bcc Li is 57 meV/atom below \f$E(\sigma\to0)\f$, QE,
    //! OpenWork §3E).  nullopt when no smeared fill stamped a weight (an integer fill: then \f$A=E\f$ and there is nothing to extrapolate).
    std::optional<double> GetSigmaToZeroEnergy() const;
    //! The formula the weight came with ("(E+A)/2 ..."), for the report beside the number; empty when \c GetSigmaToZeroEnergy is nullopt.
    const std::string& SigmaToZeroFormula() const [[clang::lifetimebound]] { return itsSigmaToZeroFormula; }

    //! \brief The estimated error (Ha) approximation \a s puts into the energy at this density; two terms' estimates of one source keep the
    //! WORST (never their sum: the signs are unknown).  Reported, never summed into an energy.
    void AddErrorEstimate(ErrorSource s, double Ha);
    //! ... and its value; nullopt when no term of this run makes that approximation.
    std::optional<double> ErrorEstimate(ErrorSource s) const;
    const std::map<ErrorSource,double>& ErrorEstimates() const [[clang::lifetimebound]] {return itsErrorEstimates;}

    double operator[](std::string_view name) const;   //!< a contribution's E; 0 if absent
    double Diagnostic(std::string_view name) const;   //!< a diagnostic;       0 if absent
    bool   Has(std::string_view name) const;

    //! Total energy = the sum of EVERY contribution.  With Fermi smearing this is the Mermin FREE ENERGY
    //! \f$A=E-TS\f$ -- the quantity the finite-T SCF makes stationary -- because the Entropy entry is in the sum;
    //! with no smearing that entry is absent and this is the plain internal energy.  Kept honest at ONE seam: the
    //! iterator's E-flat gate, the facade GetEnergy() and the display all read this (doc/GPWPlan1.md 4b).
    double GetTotalEnergy     () const;
    //! \f$\sum\f$ {Potential, Constant} -- the virial's denominator (the constants count: the theorem is for the
    //! whole system).
    double GetPotentialEnergy () const;
    //! \f$\sum\f$ {Kinetic, Potential} -- the band-structure electronic energy, EXCLUDING the structure constants
    //! (\f$E_{nn}\f$, \f$E_{\alpha Z}\f$), rest mass and entropy: for a plane-wave crystal exactly the prototype's
    //! "electronic" energy, a clean SCF stationary-point cross-check.
    double GetElectronicEnergy() const;
    //! \f$\sum\f$ {Constant} -- the density-INDEPENDENT structure constants (\f$E_{nn}\f$, \f$E_{\alpha Z}\f$).  Client: the SCF's
    //! first-iterate refusal, whose bound is on \f$E-\sum\{\rm Constant\}\f$, the energy measured from the electrons dispersed to
    //! infinity -- \c GetElectronicEnergy leaves a Dirac run's rest mass out, so it is not that energy.
    double GetConstantEnergy  () const;
    //! \f$\sum\f$ {Kinetic}.
    double GetKineticEnergy   () const;
    double GetVirial          () const { return GetPotentialEnergy()/GetKineticEnergy(); }
    //! \brief THE BAND FORM: \f$E=\sum_i f_i\epsilon_i+\sum_{\rm terms}(E_{\rm term}-\mathrm{Tr}(DV_{\rm term}))\f$.
    //! The kinetic term's correction is identically 0, so this never evaluates \f$\langle T\rangle\f$ -- the
    //! point of the form.  \a sumFEps = \f$\sum_i f_i\epsilon_i\f$ from the wave function.  THROWS, naming the
    //! term, if any contribution has no \c TrDV.
    double GetBandEnergy(double sumFEps) const;

    EnergyBreakdown& operator+=(const EnergyBreakdown&);
    void Display() const;

    const std::vector<std::pair<std::string,EnergyTerm>>& Terms      () const [[clang::lifetimebound]] { return itsTerms; }
    const std::vector<std::pair<std::string,double>>&     Diagnostics() const [[clang::lifetimebound]] { return itsDiagnostics; }

    ChargeBreakdown charge;   //!< the charge accounting of the same density (see ChargeBreakdown)

private:
    void AddTerm(const std::string& name, double E, EnergyRole role, std::optional<double> TrDV);   //!< \c Add without the XC-name guard
    double RoleSum(EnergyRole a) const;
    double RoleSum(EnergyRole a, EnergyRole b) const;
    std::vector<std::pair<std::string,EnergyTerm>> itsTerms;         //!< insertion-ordered; names unique
    std::vector<std::pair<std::string,double>>     itsDiagnostics;   //!< insertion-ordered; names unique
    std::map<ErrorSource,double> itsErrorEstimates;   //!< Ha, >= 0 (\c AddErrorEstimate)
    std::optional<double> itsSigmaToZeroWeight;    //!< the occupation rule's w (\c AddEntropy); nullopt = no smeared fill stamped one
    std::string           itsSigmaToZeroFormula;   //!< ...and the formula it came with
};

} //namespace
