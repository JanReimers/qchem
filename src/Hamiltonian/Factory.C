// File: Hamiltonian/Factory.C Construct and return various Hamiltonian types.
export module qchem.Hamiltonian.Factory;
import std.compat;
export import qchem.Hamiltonian;
import qchem.BasisSet.Orbital_1E_IBS;   // the periodic A1 Vxc fit's real Gamma set (the solid door's vxcAux)
import qchem.ChargeDensity.DensitySampler;   // LatticeSummedSet: the periodic A1 set + the translations it forces (Group face step 3a)
import qchem.Hamiltonian.Types;
export import qchem.Symmetry.Spin;   // SpinGroup -- the imposed spin subgroup every Factory takes
import qchem.Mesh.Maker;   // MeshParams + MeshMaker (the PP doors build their quadrature over the run's point)
import qchem.Structure;
import qchem.Types;                  // rmat3d_t (the site rotations)
export import qchem.SlotMap;         // OnceSlot: CoulombFitSlot
export import qchem.Pseudopotential.Set;   // PseudopotentialSet -- the PP factories take the run's chosen set
export import qchem.Math.Gaussian;   // Math::Gaussian (a pseudo-atomic +U projector's radial)
export import qchem.Outcome;         // AdmitVxc's answer
export import qchem.Hamiltonian.Dispersion;   // the dispersion model and its D3 parameters (DispersionTerm)


export namespace qchem::Hamiltonian
{
    typedef std::shared_ptr<const Structure> st_t;

    //=== Method / model token ========================================================================
    //! The one Hamiltonian method/model enum (unified -- HF, DFT, and the relativistic/1-e cases that the
    //! GUI never uses but the unit tests rely on).  E1 = 1 electron, DE1 = Dirac 1 electron.  The DFT
    //! members name a FUNCTIONAL: Xalpha (Slater exchange, tuned alpha) and LDA (parameter-free Dirac
    //! exchange + VWN5 correlation -- the molecular default).  The GGAs (PBE, PBEsol, BLYP; GGA stage 1, user ruling 2026-11-20)
    //! are named here and built as functionals, but every XC route REFUSES them by policy until it samples \f$\nabla\rho\f$
    //! (GGA design note §5, stages 2-4).
    //!
    //! This is the FRIENDLY front token.  Its DFT members are a shorthand that resolves to an XCFunctional
    //! (below); for finer control -- a specific libxc id, a non-default alpha -- pass an XCFunctional directly.
    //! PADE (2026-11-12, user ruling on the OpenWork PADE row, option a): the Goedecker-Teter-Hutter Padé LDA (libxc
    //! LDA_XC_TETER93, id 20; CP2K's XC_FUNCTIONAL PADE), the functional every GTH-PADE pseudopotential was fitted with.  A run
    //! STATES it; LDA (Dirac + VWN5) stays the default, and a PP fitted with another functional than the run's is a WARN AND RUN.
    enum class Model {E1,HF,DE1,DHF, Xalpha,LDA,PADE, PBE,PBEsol,BLYP, PBE0};   //!< PBE0: the GGA hybrid 0.25 K_HF + 0.75 E_x^PBE + E_c^PBE
    // (The Hamiltonian's polarization is qchem::SpinGroup -- the imposed spin subgroup, one currency for the
    //  Hamiltonian, the wave function and the density, V1.37.  The old Pol enum is gone.)

    //! True for the DFT members (need a mesh + fit basis + SAD seed); false for HF/1-e/Dirac.
    bool IsDFT(Model);

    //=== Exchange-correlation functional selector ====================================================
    //! Which exchange-correlation functional a DFT Hamiltonian uses.  A value-type selector so callers
    //! pick a functional WITHOUT touching the Internal ExFunctional hierarchy (the public front door to
    //! the functional zoo).  Extend here as new functionals land (PBE/GGA is the next milestone).
    enum class XC
    {
        SlaterXalpha,   //!< Slater-Dirac exchange only, scaled by alpha (classic Xα; alpha=2/3 is pure Dirac)
        DiracVWN,       //!< Dirac exchange (alpha=2/3) + spin-native VWN5 correlation -- parameter-free LSDA (== Model::LDA)
        LibXC,          //!< an LDA functional from libxc, selected by integer id (libxc.gitlab.io/functionals)
        LibXCGGA,       //!< a GGA from libxc: exchange \c libxcId plus correlation \c libxcCorrId (0: none) -- PBE {101,130} (GGA stage 1)
    };

    //! A chosen functional plus its parameters.  Designated-initializer friendly:
    //!     XCFunctional{.kind=XC::SlaterXalpha, .alpha=0.7}
    //!     XCFunctional{.kind=XC::LibXC,        .libxcId=7}
    //!     XCFunctional{.kind=XC::LibXCGGA,     .libxcId=101, .libxcCorrId=130}   (PBE)
    struct XCFunctional
    {
        XC     kind    = XC::DiracVWN;
        double alpha   = 2.0/3.0;   //!< exchange scaling, XC::SlaterXalpha only
        int    libxcId = 1;         //!< libxc functional id, XC::LibXC / XC::LibXCGGA (1 = LDA_X / Slater; a GGA's exchange part)
        int    libxcCorrId = 0;     //!< XC::LibXCGGA only: the correlation part's libxc id (0: none, e.g. an exchange-correlation id)
        //! THE HYBRID (V-HAM-COMPOSE step 3, lane S 2026-11-26): the fraction \f$a\f$ of exact (HF) exchange, \f$aK_{HF}+(1-a)E_x^{DFT}+E_c^{DFT}\f$
        //! through the mixer term.  0 = pure DFT (no mixer is built).  Needs a SEPARABLE exchange part to scale (Slater / Xalpha / a libxc
        //! exchange id, LDA or GGA: PBE0 = PBE at a = 1/4); the setup refuses a combined XC id and a non-molecule (policy Hybrid).
        double exactExchange = 0.0;
        bool operator==(const XCFunctional&) const = default;
    };

    //! The DFT \a m as its functional (LDA -> DiracVWN, PADE -> libxc 20, Xalpha -> SlaterXalpha at \a xalpha, PBE -> libxc GGA {101,130},
    //! PBEsol -> {116,133}, BLYP -> {106,131}, PBE0 -> PBE's ids at exactExchange 1/4).  THROWS for a non-DFT model.
    XCFunctional ModelToXC(Model m, double xalpha=2.0/3.0);
    //! Does the CHOICE \a xc name a GGA (a \c GGAFunctional, whose input TYPE carries \f$\sigma\f$)?  A question about the deck's
    //! choice, not about a functional object.  What the CLIENT does with it: the setup -- the factory side, the ONE run-time check --
    //! refuses (policy GGARoute, an Outcome) every route with no density-gradient sampler, which in GGA stage 1 is all of them; from
    //! stage 2 it picks the GGA term, whose constructor demands the GGA functional and a gradient sampler.
    bool ConsumesDensityGradient(const XCFunctional& xc);
    //! \brief An LDA's energy density and its first and second derivatives at a batch of points, spin-native: what an AUDIT of a
    //! density's sampling translates into energy (\c SolidCalculation::AuditXCSampler).  Per point \f$g\f$: \f$e_g\f$ (per unit volume,
    //! \f$E_{xc}=\sum_g w_g e_g\f$), \f$v^\sigma_g=\partial e/\partial\rho_\sigma\f$ and \f$f^{\sigma\sigma'}_g=\partial^2 e/\partial\rho_\sigma
    //! \partial\rho_{\sigma'}\f$ (each functional's analytic kernel).  The functional is built here, so its Internal type never leaks.
    struct LDAResponse
    {
        rvec_t e, vUp, vDn, fUU, fUD, fDD;
    };
    //! The response of \a xc at \f$(\rho_\uparrow,\rho_\downarrow)\f$ = (\a up, \a dn) (equal lengths; an unpolarized density passes
    //! \f$\rho/2\f$ in each).  THROWS std::invalid_argument for a GGA: its response needs \f$\nabla\rho\f$, and no audit asks for one yet.
    LDAResponse MakeLDAResponse(const XCFunctional& xc, const rvec_t& up, const rvec_t& dn);
    //! The model's NAME, as decks, the facades' reports, saved states and a GUI spell it ("LDA", "PADE", "Xalpha", "HF", ...).
    std::string Name(Model);
    //! The inverse of \c Name (exact spelling); empty for a name no model has -- the caller refuses it, naming the choices.
    std::optional<Model> ModelFromName(const std::string&);
    //! The functional in words, for a report or a warning ("Dirac + VWN5", "PADE (libxc LDA_XC_TETER93)", ...).
    std::string Describe(const XCFunctional&);
    //! The name a GTH table entry uses for the functional it was fitted with (\c GTH_PP::fitted, CP2K's vocabulary: "PADE"), or empty
    //! when no GTH entry names \a xc.  What the PP/functional mismatch policy compares, so the comparison has ONE definition.
    std::string GTHFittedName(const XCFunctional&);
    //! THE CANONICAL IDENTITY OF A FUNCTIONAL: its libxc ids, sorted (user 2026-11-12: never compare names across naming schemes).  The
    //! run's: Dirac + VWN5 = {LDA_X 1, LDA_C_VWN 7}; PADE = {LDA_XC_TETER93 20}; Xα = {1} at alpha 2/3 (pure Dirac), else {1, LDA_C_XALPHA 6};
    //! a libxc correlation id c = {1, c} (Dirac exchange added, as \c MakeXCParts builds it), an exchange-correlation id = {id}.
    std::vector<int> LibxcIDs(const XCFunctional&);
    //! The libxc ids of a functional a pseudopotential was FITTED with, from its CP2K name (\c GTH_PP::fitted): PADE {20}, PBE {101,130},
    //! BLYP {106,131}, BP {106,132} (B88 + P86), OLYP {110,131} (OPTX + LYP), PBESOL {116,133}, HCTH120 {162}, HCTH407 {164}.  THROWS for a
    //! name not in the map, naming it: an unmapped fit is a gap in this table, never a silent match.
    std::vector<int> LibxcIDsOfFitted(const std::string& fitted);
    //! The model a run STATES to match a PP fitted with \a fitted (the model whose \c LibxcIDs equal the fit's): "PADE" -> PADE.  Empty when
    //! no model this code offers matches it (a GTH-BP PP: B88 + P86): the guidance is then "use PPs fitted for the run's functional".
    std::optional<Model> ModelForGTHFitted(const std::string& fitted);
    //! One element's PP against the run's functional (user 2026-11-12: most users do not know a PP is tuned to a functional, so the code
    //! tracks it, warns and guides; the GUI shows this record).  The CP2K name is the display LABEL; the comparison is on the libxc ids.
    struct PPFunctionalCheck
    {
        std::string      element;
        std::string      fittedLabel;     //!< the PP's fit as CP2K names it ("PADE")
        std::vector<int> fittedIDs;       //!< its libxc ids, sorted
        std::string      runLabel;        //!< the run's functional in words ("Dirac + VWN5")
        std::vector<int> runIDs;          //!< the run's libxc ids, sorted
        bool             match=false;     //!< fittedIDs == runIDs
        std::string      matchingModel;   //!< the model NAME to state to match the fit; empty when none is offered
    };
    //! THE PRE-RUN QUERY: every element's check, in the given order (matches included, \c match says which).  PURE (no report, no console):
    //! what a setup answers before a run, so a GUI reads it and never computes it.  THROWS on an unmapped fitted name (\c LibxcIDsOfFitted).
    std::vector<PPFunctionalCheck> PPFunctionalChecks(const std::vector<std::pair<std::string,std::string>>& elementFitted, const XCFunctional& run);
    //! The same query for a MODEL: a DFT model as its \c XCFunctional (\a xalpha for Xalpha); Hartree-Fock has no functional, so every
    //! element is a MISMATCH (no libxc ids, the run labelled as exact exchange with no correlation) and the setups warn and run (pin 31:
    //! the pseudopotential is a model choice; GTH_POTENTIALS holds no HF-fitted entries).  Any other non-DFT model THROWS.
    std::vector<PPFunctionalCheck> PPFunctionalChecks(const Pseudopotential::PseudopotentialSet& pp, const Structure& st, Model run, double xalpha);
    //! The same for every species of \a st under the PP set \a pp.
    std::vector<PPFunctionalCheck> PPFunctionalChecks(const Pseudopotential::PseudopotentialSet& pp, const Structure& st, const XCFunctional& run);

    //=== Hubbard +U manifolds (programme step 5; doc/Pins.md pin 23) ===============================
    //! \brief ONE Hubbard manifold: the \f$2l+1\f$ functions of shell \a l on atom \a site of the cell, and
    //! the on-site \f$U\f$ (Hartree) applied to them.  A run carries a LIST of these -- the manifold is an
    //! INPUT, never an assumption: Mn-d is one entry, O-p can be another (pin 23: the decisive correction in
    //! β-MnO₂ was O-p_z).  Increment 1 carries the SHELL-AVERAGED \f$U\f$ (Dudarev); the per-site-irrep
    //! vector (Macke et al. 2024, the orbital-resolved form) grows out of the same field.
    //! The FORM of the functional (Dudarev on the block's eigenvalues, or CP2K's diagonal populations) is not
    //! here: it is a process-wide CP2K-parity deviation, \c RunPolicy::HubbardEigen (knob \c QCHEM_U_EIGEN).
    //!
    //! ORBITAL RESOLUTION (increment 2, 2026-09-20/21): \c siteOps are the Cartesian rotations of the site's
    //! own point group (the decoration's Shubnikov stabiliser, σ=None -- \c Lattice_3D::SiteRotations; the
    //! facade fills it, a caller building manifolds by hand may leave it empty = no symmetry, one irrep of
    //! dimension 1).  \c greyOps is the PARENT group the site group is a subgroup of -- the point group of the
    //! site's chemical coordination (\c Lattice_3D::SiteEnvironmentRotations: \f$O_h\f$ for a rock-salt Mn,
    //! whatever the magnetic cell's own symmetry), so a site-group level is NAMED by descent: a1g < t2g,
    //! e_g < e_g, e_g < t2g on an AFM-II Mn.  The term never symmetrises n: it eigen-decomposes the density's
    //! own occupation block and LABELS each eigenvector by the (site irrep, grey parent) SLOT whose isotypic
    //! projectors carry most of it; the slot table is fixed by group theory (\f$\dim=\mathrm{Tr}\,P_{site}P_{grey}\f$)
    //! and printed once ("[+U] site s l=..: U slots").  \c Uirrep is one \f$U\f$ per slot in that printed
    //! order -- EMPTY = every slot takes \c U (shell-averaged, increment 1); a wrong count throws.  Three
    //! levels are three levels: a1g + eg + eg on a D_3d Mn are LISTED separately even when their U's come
    //! out equal (user, 2026-09-20).
    //! \brief WHAT A +U MANIFOLD PROJECTS ONTO (doc/HubbardProjectorPlan.md D7).  \c PseudoAtomic (THE DEFAULT since
    //! increment 5, 2026-10-25): the GTH pseudo-atom's own \f$l\f$ orbital in its own exponents (\c atomicFunction),
    //! NOT projected onto the basis -- the projector QE/hp.x use, independent of the orbital basis (an
    //! \c BasisSet::AtomCentredSet; the block supplies only overlaps with it).  \c SiteLMultiplets: CP2K's LOWDIN manifold,
    //! every \f$l\f$-shell of the orbital basis on the site, \f$T=S^{1/2}[:,M]\f$ -- the CP2K-parity route, named
    //! explicitly where it is meant (a MECHANISM manifold: 7 d shells ⇒ 35 functions, whose ACBN0 U is near-bare
    //! because the KS d states live entirely inside it).  The site-shell CONTRACTION (\c radial / \c atomicRadial,
    //! 2026-09-21 .. 10-25) is retired: the pseudo-atomic set is the same pseudo-atom orbital without the basis truncation.
    enum class HubbardProjectorKind { SiteLMultiplets, PseudoAtomic };

    //! \brief ONE TERM OF A FOLDED k-SUM'S COMPLETION (lane H 2026-12-11): the fold op \a R (Cartesian) carries manifold \a source's site
    //! onto this manifold's, so this manifold's n gains \f$D(R)\,n_{source}D(R)^\top\f$.  WHY: n is a k-sum of per-block projections and
    //! an imposed run builds only the irreducible blocks; \f$\sum_{\rm star}n_{k'}=\tfrac{|{\rm star}|}{|G|}\sum_gD(g)n_kD(g)^\top\f$, so the
    //! full-mesh n is the IBZ sum averaged over the fold group G -- the density's own star-average never reaches n.  The facade fills
    //! one image per fold op, so a manifold's list has \f$|G|\f$ entries; EMPTY = the run is not folded (n is the plain k-sum).
    struct HubbardKSumImage
    {
        size_t   source = 0;   //!< the manifold whose n this op carries here
        rmat3d_t R;            //!< the fold op's Cartesian rotation, \f$AWA^{-1}\f$
        bool operator==(const HubbardKSumImage&) const = default;
    };

    struct HubbardManifold
    {
        size_t              site = 0;     //!< atom index in the cell (the order Structure::ForEachSite walks)
        int                 l    = 2;     //!< the shell's angular momentum -- said, never inferred
        double              U    = 0.0;   //!< \f$U_{eff}=U-J\f$ in HARTREE (the facade converts from eV)
        std::vector<double> Uirrep;       //!< per U SLOT (Hartree), in the term's printed slot order; empty = \c U everywhere
        //! \brief A STATIC potential shift \f$\alpha\hat P\f$ on this manifold's projector (HARTREE), in every spin
        //! channel: QE's \c Hubbard_alpha -- the PERTURBATION of linear-response cDFT (Cococcioni & de Gironcoli
        //! 2005; Timrov et al. §III).  \f$V\mathrel{+}=\alpha\,TT^\dagger\f$, \f$E\mathrel{+}=\alpha\,{\rm Tr}\,n\f$.  Its
        //! use is the finite-difference oracle of the linear response: \f$\chi_{IJ}=dn_I/d\alpha_J\f$ from SCFs at
        //! \f$\pm\alpha\f$ (doc/LinearResponsePlan.md R2 gate b).  0 = no shift (the default).
        double              alpha = 0.0;
        //! \brief SPIN-RESOLVED parts of the static shift (HARTREE), ADDED to \c alpha in their own spin channel only:
        //! \f$W_\uparrow\mathrel{+}=\alpha_\uparrow\mathbb 1\f$, \f$E\mathrel{+}=\alpha_\uparrow{\rm Tr}\,n_\uparrow\f$ (and \f$\downarrow\f$).
        //! The probe of the SPIN channel the spin-independent \c alpha does not excite (the +U potential
        //! \f$U(\tfrac12-n_{m\sigma})\f$ is spin-resolved; β-MnO₂ 2026-10-26).  Polarized runs only (the term throws
        //! on an unpolarized run that sets them).  0 = none (the default).
        double              alphaUp   = 0.0;
        double              alphaDown = 0.0;
        //! \brief SLOT-RESOLVED parts of the static shift (HARTREE), one per U SLOT in the term's printed slot order (the
        //! \c Uirrep order), ADDED to \c alpha in every spin channel: \f$W\mathrel{+}=\sum_k\alpha_k P_k\f$,
        //! \f$E\mathrel{+}=\sum_k\alpha_k{\rm Tr}\,P_k n\f$ with \f$P_k\f$ the slot's FIXED isotypic projector (site irrep x
        //! grey parent) -- a static external potential, never the density's own eigenvectors, so Hellmann-Feynman holds.
        //! The probe of the ORBITAL channel neither \c alpha nor \c alphaUp excites (the +U potential
        //! \f$U(\tfrac12-n_{m\sigma})\f$ is orbital-resolved; β-MnO₂ 2026-10-27).  EMPTY = none (the default); a wrong
        //! count throws, as does a manifold with no site symmetry (no slots to address).
        std::vector<double> alphaSlot;
        //! ORTHO-ATOMIC (QE's `ortho-atomic`, hp.x's preferred projector; pseudo-atomic manifolds only -- a site-shell
        //! manifold is Löwdin over the whole block already): this manifold's functions are Löwdin-orthogonalised in
        //! their TRUE overlap AMONG every ortho-atomic manifold in the run before projecting -- the
        //! two Mn 3d sets against each other, and against any SPECTATOR listed at U=0 (O 2p, O 2s, Mn 4s:
        //! QE's set is every atom's pseudo-wavefunction).  A spectator is just a manifold with U=0 -- and gets
        //! its own ACBN0 estimate for free.  The bare integrals stay those of the on-site \f$\chi\f$ (the
        //! orthogonalisation tails are not carried into them).
        bool                orthoAtomic  = false;
        HubbardProjectorKind projector = HubbardProjectorKind::PseudoAtomic;   //!< see the enum; one kind per run
        //! \c PseudoAtomic: the radial \f$R(r)=\sum_tc_tr^{l+2n_t}e^{-\alpha_tr^2}\f$ (any scale; the term normalises).
        //! The facade fills it from the pseudo-atom (\c PseudoAtomOrbitals) when empty.
        std::vector<Math::Gaussian> atomicFunction;
        std::vector<rmat3d_t> siteOps;    //!< the site group's Cartesian rotations; empty = C_1
        std::vector<rmat3d_t> greyOps;    //!< the PARENT group (the coordination's point group), for PARENTAGE
                                          //!< labels only (which parent irrep a site level descends from); empty = siteOps
        std::vector<HubbardKSumImage> kSumImages;   //!< the folded k-sum's completion onto this manifold (see the struct); empty = not folded
        //! \brief THE FORM of \f$E_U\f$: the Löwdin block's EIGENVALUES (Dudarev, rotationally invariant) when true, CP2K's DIAGONAL
        //! populations when false.  One form per run, like \c projector: the term refuses a mixed list.  NOT a deck key: the solid facade
        //! fills it from its setup's policy (policy.hubbardEigen, a declared CP2K deviation; D-MUTABLE-STATICS-RUNPOLICY group D, it was
        //! a \c theRunPolicy() read in the term).  Default = the qchem default.
        bool eigenForm = true;
        bool operator==(const HubbardManifold&) const = default;   //!< "is a stated option the default?" (RunOptions block refusals)
    };

    //=== The Vxc product space's symmetry rule (doc/Pins.md pin 30) ===================================
    //! The cell \c AdmitVxc admitted: the fit and the XC point set as stated.
    struct AdmittedVxc { VxcFit fit; qcMesh::UnitCellKind points; };
    //! \brief Is (structure x Vxc fit x XC point set) an ADMISSIBLE cell, asked BEFORE anything is built (doc/Pins.md pin 30)?  Admission
    //! proper is on the built objects (Group face step 3b; USER RULING 2026-11-21, (A)): the Vxc builder asks the structure's group G to
    //! contain the realization's and the point set's \c Forces, \f$H_{fit}\subseteq G\f$ and \f$H_{points}\subseteq G\f$.  This is the same
    //! question asked of G alone, so a setup and deck::Vet refuse a bad deck without building a basis or a mesh; UTHamiltonian
    //! VxcProductSpace checks it against the built objects.  Besides it, ONE correctness limit (user ruling 2026-11-06): a multipole fit
    //! on a periodic structure, whose lattice sum is conditionally convergent.  A refusal is an expected answer to a user-reachable
    //! choice, so it is an Outcome naming the imposed group H_R and the structure's G.  Every DFT factory below consults it and throws
    //! \c std::invalid_argument with the same reason when handed a refused cell.
    Outcome<AdmittedVxc,std::string> AdmitVxc(const Structure&, VxcFit, const qcMesh::MeshParams&);
    //! The Hartree partner of \c AdmitVxc.  Refuses a multipole fit on a periodic structure, on the direct sum, and past its \f$l\f$ bound.
    Outcome<CoulombRoute,std::string> AdmitCoulomb(const Structure&, const CoulombRoute&, const qcMesh::MeshParams&, VxcFit=VxcFit::Auto);

    //=== The Coulomb fit basis: ONE per run, shared by every Hamiltonian built on the run's basis ======================================
    //! \brief The run's slot for its Hartree (Coulomb) fit basis.  That fit owns no mesh, so every Hamiltonian a run builds on one orbital
    //! basis (a molecule's pilot-ladder rungs and final build, a solid's stages) can share it, and with it its metric, its inverse, and
    //! the orbital basis's ⟨ij|f⟩ keyed by it (doc/IntegralCacheOwnershipPlan.md S2b).  The CALCULATION owns the slot (it owns the run's
    //! basis); the Hartree term FILLS it on the first build, inside its own report scope, and reads it on every later one.  REQUIRED on
    //! every builder, never null (CLAUDE.md, constructors pass concrete objects): one way to get the fit, so a caller cannot forget it
    //! and silently build a second one.  A caller that builds one Hamiltonian (a test, a probe) holds a slot beside its basis.  Structure neutral: \a T is the fit's scalar (double for a
    //! molecule or an atom, dcmplx for a solid).
    template <class T> using CoulombFitSlot=OnceSlot<std::shared_ptr<const BasisSet::FIT_CD_ABS<T>>>;
    //! Does \a coulomb's Hartree route use a Coulomb fit basis?  (Not the δ-fit routes: a δ or multipole fit carries its own operator.)
    bool UsesCoulombFitBasis(const CoulombRoute& coulomb);

    struct MolecularXCShare;   //!< the molecular XC quadrature + δ fit hand-in (below); null = the factory builds its own

    //=== The resolvers ===============================================================================
    //! \a share (the molecular DFT and PP doors): the run point's built XC quadrature and δ fit, filled by the first Hamiltonian handed it
    //! and reused by every later one at the same geometry, mesh, ops and basis (THROWS on another); null = this Hamiltonian builds its own.
    //! Non-DFT Hamiltonians (HF / 1-electron / Dirac).  DFT Models route through the DFT resolver below.
    rHamiltonian* Factory(Model,SpinGroup,const st_t& st);

    //! THE functional resolver -- the SINGLE place that builds a DFT Hamiltonian from a functional choice.
    //! Owns its functional(s); the Internal ExFunctional construction never leaks out.  Polarized is
    //! supported for every kind: SlaterXalpha, DiracVWN (spin-native VWN5) and LibXC (XC_POLARIZED, 2026-10-21).
    //! \a fit: the Vxc fit basis (\c Delta = the δ basis on \a mesh's points, which \c Auto resolves to -- the default;
    //! \c Auxiliary = the lineage's own fitted auxiliary basis, A1 on a molecule).
    //! \a coulomb: the Hartree fit (\c CoulombRoute), on the molecular / atom path.
    //! \a meshMaker + \a symmetry (every DFT door): build the XC quadrature at a recipe when a route asks for one -- the run point's maker,
    //! with \c qcMesh::NoSymmetry on a molecule or an atom and the point's \c CrystalImposition on a solid (V-MESH-FACTORY §4.1 as built).
    rHamiltonian* Factory(SpinGroup, const st_t& st, const XCFunctional&, const qcMesh::MeshParams&, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const rbs_t*,
                          const CoulombFitSlot<double>& coulombFit, XCRoute fit={}, const CoulombRoute& coulomb={},
                          std::shared_ptr<MolecularXCShare> share={});

    //! Unified one-call resolver: turn a Model token into the concrete polymorphic Hamiltonian.  HF/1-e/
    //! Dirac ignore mesh/basis/xalpha; the DFT members map to an XCFunctional and delegate to the resolver
    //! above.  The compact "default Hamiltonian" entry the unit tests want -- no manual functional assembly.
    rHamiltonian* Factory(Model,SpinGroup,const st_t& st, const qcMesh::MeshParams&, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const rbs_t*,
                          const CoulombFitSlot<double>& coulombFit, double xalpha, XCRoute fit={}, const CoulombRoute& coulomb={},
                          std::shared_ptr<MolecularXCShare> share={});

    //! Convenience for the most common DFT functional: Slater-Dirac exchange scaled by \a alpha (alpha=2/3
    //! is pure Dirac).  Equivalent to the XCFunctional resolver with XC::SlaterXalpha.
    rHamiltonian* Factory(SpinGroup,const st_t& st,double alpha, const qcMesh::MeshParams&, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const rbs_t*, const CoulombFitSlot<double>& coulombFit);

    //=== Pseudopotential ============================================================================
    //! Build a pseudopotential Hamiltonian for `element` (e.g. "Si") with `valence` (zion) valence
    //! electrons: the all-electron nuclear attraction is replaced by the GTH local + KB-separable nonlocal
    //! pseudopotential, with LSDA exchange-correlation.  \a pol selects spin-native (open-shell) vs the
    //! unpolarized collapse.  The public front door to Ham_PP.  \a meshMaker builds the PP quadrature over \a st's geometry point
    //! (the run point's \c StructureMeshMaker, V-MESH-FACTORY §4.3), only when a basis block cannot assemble the PP in closed form.
    rHamiltonian* Factory(SpinGroup, const st_t& st, const std::string& element, int valence,
                         const qcMesh::MeshParams&, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const rbs_t*, const CoulombFitSlot<double>& coulombFit, XCRoute fit={},
                         const CoulombRoute& coulomb={}, const XCFunctional& xc={}, std::shared_ptr<MolecularXCShare> share={});

    //! Pseudopotential Hamiltonian from the run's CHOSEN \a pp set (doc/CalcNetworkReview.md §4): a per-Z router PP is built over the
    //! distinct elements of \a st, each with the set's valence variant for the set's functional.  The set is handed in, never
    //! re-derived here -- every other consumer of the run's pseudopotential choice holds the same value.
    //! \a xc: the run's STATED functional (default LDA = Dirac + VWN5); the set's PP is fitted with its own (\c FittedFunctional), and a
    //! mismatch is the facade's warn-and-run policy, never a substitution here.
    rHamiltonian* Factory(SpinGroup, const st_t& st, const Pseudopotential::PseudopotentialSet& pp,
                         const qcMesh::MeshParams&, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const rbs_t*, const CoulombFitSlot<double>& coulombFit, XCRoute fit={},
                         const CoulombRoute& coulomb={}, const XCFunctional& xc={}, std::shared_ptr<MolecularXCShare> share={});

    //! The pseudopotential front door for a MODEL, the twin of the all-electron \c Factory(Model, ...): HF builds the pseudized one-electron
    //! part with Hartree-Fock's own J (exact, or a stated Gaussian fit: RI-J HF) and exact exchange (OpenWork "HF with a pseudopotential on
    //! molecules", lane G 2026-12-11; before it the molecular PP route built an LSDA Hamiltonian for any model); a DFT model maps to its
    //! \c XCFunctional (\a xalpha for Xalpha) and takes the door above.  Any other model THROWS std::invalid_argument (the setups refuse it
    //! first, policy PseudopotentialModel).  The PP set's fitted functional is the setups' warn-and-run policy, never a substitution here.
    rHamiltonian* Factory(Model, SpinGroup, const st_t& st, const Pseudopotential::PseudopotentialSet& pp,
                         const qcMesh::MeshParams&, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const rbs_t*,
                         const CoulombFitSlot<double>& coulombFit, double xalpha, XCRoute fit={}, const CoulombRoute& coulomb={},
                         std::shared_ptr<MolecularXCShare> share={});

    //! The SINGLE-ELEMENT pseudopotential door for a MODEL (the radial pseudo-atom's; lane G 2026-12-12): HF on the GTH `element` at
    //! `valence` (its LDA entry, as the XC door above), with HF's own J and exact exchange; a DFT model through the single-element XC
    //! door.  Any other model THROWS std::invalid_argument (the atom setup refuses it first, policy AtomPseudopotentialModel).
    rHamiltonian* Factory(Model, SpinGroup, const st_t& st, const std::string& element, int valence,
                         const qcMesh::MeshParams&, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const rbs_t*,
                         const CoulombFitSlot<double>& coulombFit, double xalpha, XCRoute fit={}, const CoulombRoute& coulomb={},
                         std::shared_ptr<MolecularXCShare> share={});

    //=== The XC quadrature, built ONCE and handed in (hub option B stage 1; OpenWork "A fixed-D reference rebuilds a whole Hamiltonian") =====
    //! \brief A built XC quadrature together with EVERYTHING it was built from, so a factory handed it can check it is the one it would build.
    //! A pure value of (geometry, recipe, ops): it does not depend on the basis, the density, the rasters or the pair tolerances, so a fixed-D
    //! reference at the run's geometry and XC mesh reuses the run's instead of rebuilding the Becke mesh, its partition and its fold (β-MnO₂:
    //! 37.6 s each).  Made only by \c MakeXCQuadrature, so a caller cannot pair a mesh with the wrong recipe by hand; held through a
    //! \c shared_ptr<const>, never copied (RAM is the limit).
    struct XCQuadrature
    {
        qcMesh::FoldedMesh           quadrature;   //!< the mesh, its orbit fold and Shubnikov tags (= \c BasisSet::FitQuadrature)
        qcMesh::MeshParams           params;       //!< the recipe as the factory resolves it (the functional's relCutoff set)
        std::vector<Symmetry::SymOp> ops;          //!< the symmetry source's mesh ops
        bool                         averaged=false;   //!< did the source fold the mesh (density averaged over the ops' orbits)?
        qcMesh::MeshGeometry         geometry;     //!< the mesh maker's geometry: Z, positions, cell
        std::string                  builtBy;      //!< who built it, for the report line of every factory handed it
    };
    //! \brief The inputs a Hamiltonian is BUILT FROM that a caller may hand in already built; the factory builds each one it is not handed.
    //! Stage 1 holds the XC quadrature.  (Stage 3: the per-term declaration of these inputs on the term face, and the Phi tables.)
    struct TermInputs
    {
        std::shared_ptr<const XCQuadrature> xcQuadrature;   //!< null = the factory builds its own
    };
    //! \brief THE MOLECULAR TWIN OF THE HAND-IN (OpenWork §4 "A molecule's Coulomb-fit check rebuilds the run's XC mesh and its Φ tables", lane S
    //! 2026-12-11): the XC quadrature AND the δ fit bases on it, built by the FIRST molecular Hamiltonian handed this share and read by every
    //! later one at the same geometry, mesh, ops and orbital basis.  A molecule's \f$\Phi_{gi}=\chi_i(r_g)\f$ tables live INSIDE its δ fit (one
    //! per orbital block, filled on first use), so sharing the fit object shares the tables -- the solid's \c PhiTableStore keys on lattice
    //! image sources a molecular block does not have.  CACHE RULE: every member is a pure function of fixed inputs (geometry, recipe, ops,
    //! basis), filled in a Hamiltonian's BUILD phase, never density state; so two Hamiltonians on one share cannot write into each other
    //! (each term owns its density state, as the two terms of ONE Hamiltonian always did on the context's shared δ fit).
    //! LIFETIME = the run point's mesh: \c MoleculeCalculation makes a fresh share whenever it builds its run Hamiltonian (a pilot's raised
    //! rung, a session step), so a reference on another mesh, basis or geometry is never handed a stale one (and a factory THROWS if it is).
    struct MolecularXCShare
    {
        std::shared_ptr<const XCQuadrature>                 quadrature;        //!< the mesh + what it was built from (the factory's check)
        const rbs_t*                                        basis=nullptr;     //!< the orbital basis the δ fits tabulate (identity only, never a key)
        std::shared_ptr<const BasisSet::FIT_SF_ABS<double>> delta;             //!< the δ fit on \c quadrature (its Φ tables)
        qcMesh::FoldedMesh                                  representatives;   //!< a folded run's one point per orbit (empty otherwise)
        std::shared_ptr<const BasisSet::FIT_SF_ABS<double>> repDelta;          //!< the δ fit on \c representatives
        std::string                                         owner;             //!< who made the share, for the report line of every later reader
    };
    //! \brief The XC quadrature the solid factory would build for (\a quadratureMesh, \a route, \a xc) over \a meshMaker's geometry under \a symmetry, or
    //! null when that route builds none (the plane-wave fit on its raster).  The same code path as the factory's own build, reporting under
    //! the caller's current scope ("nonlinearMesh").  \a builtBy names the builder in the report of every factory later handed it.
    std::shared_ptr<const XCQuadrature> MakeXCQuadrature(const qcMesh::MeshParams& quadratureMesh, const XCRoute& route, const XCFunctional& xc,
                                                         const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry,
                                                         std::string builtBy);
    //! \brief Why \a q is NOT the quadrature \c MakeXCQuadrature would build for these inputs (EMPTY = it is): the geometry, the points
    //! recipe (sampling excluded: it sizes the consumer), the ops or the averaging differ, or the route builds none.  The one rule a handed-in
    //! quadrature is checked by.  CLIENT: a run deciding whether to KEEP its quadrature across a pilot round (hub option B stage 3 (1)).
    std::string XCQuadratureDiffers(const XCQuadrature& q, const qcMesh::MeshParams& quadratureMesh, const XCRoute& route, const XCFunctional& xc,
                                    const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry);

    //! \brief A dispersion correction to ADD to a Hamiltonian (OpenWork §2 D3 row): the model, its damping parameters (the policy layer's
    //! choice, qchem.DispersionPolicy), the cell the geometry sits in (columns = lattice vectors; the caller's point geometry, absent for a
    //! finite structure) and the eps its real-space sum converges to (Ha per atom).  \c model None (the default) adds nothing.
    struct DispersionTerm
    {
        Dispersion              model=Dispersion::None;
        D3Params                params;
        std::optional<rmat3d_t> lattice;
        double                  epsPerAtom=0.0;
    };

    //=== The SOLID (periodic, dcmplx) front door ======================================================
    //! \brief The periodic Kohn-Sham Hamiltonian for a lattice run: kinetic + the range-split local PP
    //! (\c Ven_PP_Short / \c Ven_PP_Long) + optional KB projectors + Hartree + XC + Ewald ion-ion, over a
    //! COMPLEX (Bloch) basis.  Multi-species: a per-Z router PP is built over the distinct elements of \a st from the chosen \a pp set
    //! (valence variant and functional both come from it -- the set is the run's one pseudopotential choice).
    //!
    //! WHY THIS EXISTS (Step 4, 2026-08-08).  It is the \c cHamiltonian twin of the \c rHamiltonian
    //! pseudopotential factory above, and until now it did not exist: the only way to build a solid
    //! Hamiltonian was \c qchem.Hamiltonian.Internal.Hamiltonians, which none but a unit test may import.
    //! That is the real reason the GPW driver lived in an integration-test file -- the test was the only
    //! place the cheat was legal.  A facade in \c src/Calculation/ needs this door to exist.
    //!
    //! \a quadratureMesh chooses the real-space XC quadrature and \a fit chooses which basis represents
    //! \f$v_{xc}\f$; the two are ORTHOGONAL (see \c VxcFit).  Resolve \c UnitCellKind::Auto BEFORE
    //! calling -- \c qchem::policy::ResolveQuadratureMesh is the policy, and an unresolved \c Auto reads as \c Uniform here.
    //! \a hubbard: the DFT+U manifold list (empty = no Hubbard term).  \a fit carries the rho axis too (\c XCRoute; I3 and the periodic A1).
    //! \a vxcAux: the periodic A1 Vxc fit's real Gamma set -- the A1_exch set on the cell's sites as a GPW block at Gamma -- which a caller
    //! stating xc.fit Auxiliary builds (V-XC-ONE-TERM step 6: this library does not link the Gaussian factories), with T of the cell it is
    //! summed over (\c LatticeSummedSet::forces, Group face step 3a); ignored otherwise.
    //! \a numElectrons: the run's resolved electron count (SolidSetup's Nelec), the local PP's G = 0 alignment's FIXED N (Ven_PP_Short).
    //! \a given: inputs built elsewhere (\c TermInputs).  A handed-in XC quadrature is CHECKED against this call's geometry, recipe and ops,
    //! and a mismatch THROWS std::logic_error (a wiring defect, never a silent rebuild); a route that builds no quadrature ignores it.
    //! \a dispersion: a D3 term (\c Edisp_D3) added beside the ion-ion term, at the point's own geometry (\c DispersionTerm).
    cHamiltonian* Factory(SpinGroup, const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons,
                          const Pseudopotential::PseudopotentialSet& pp, const qcMesh::MeshParams& quadratureMesh, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry,
                          XCRoute fit = {}, std::vector<HubbardManifold> hubbard = {}, const XCFunctional& xc = {},
                          ChargeDensity::LatticeSummedSet vxcAux = {}, const TermInputs& given = {}, const DispersionTerm& dispersion = {});

} // namespace
