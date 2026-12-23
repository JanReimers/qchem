// File: Hamiltonian/Model.C  The Hamiltonian MODEL vocabulary and its admission rules: which model, which functional, which +U
//! \file Hamiltonian/Model.C
//! \brief The Hamiltonian MODEL vocabulary and its admission rules: which model, which functional, which +U manifolds, which dispersion
//! term, and whether a (structure x fit x point set) cell is admissible.
//! \ingroup qcHamiltonian
// manifolds, which dispersion term, and whether a (structure x fit x point set) cell is admissible.
//
// Split out of qchem.Hamiltonian.Factory (CleanCode D-BUILD-BLAST, lane B 2026-12-12; name: controller).  The policy layer (Policy,
// RunOptions, SetupDecisions, the setups and facades) reads this vocabulary in its interfaces, and used to import the whole factory for
// it, with the factory's heavy imports (DensitySampler, Mesh.Maker, the pseudopotential set): a factory edit rebuilt 154 TUs.  The
// builders stay in Factory, which re-exports this module.  KEEP THIS MODULE'S IMPORTS LIGHT: no builder input belongs here.
export module qchem.Hamiltonian.Model;
import std.compat;
export import qchem.Hamiltonian.Types;      // VxcFit, CoulombRoute, XCRoute (the routes the admission rules answer on)
export import qchem.Mesh.Recipe;            // qcMesh::MeshParams, UnitCellKind (AdmitVxc's point-set recipe)
export import qchem.Math.Gaussian;          // Math::Gaussian (a pseudo-atomic +U projector's radial)
export import qchem.Outcome;                // the admission answers
export import qchem.SlotMap;                // OnceSlot: CoulombFitSlot (the setups and facades hold the run's slot)
export import qchem.Hamiltonian.Dispersion; // the dispersion model and its D3 parameters (DispersionTerm)
import qchem.Structure;                     // Structure (the admission rules' structure)
import qchem.Types;                         // rmat3d_t (the site rotations, the dispersion cell)

export namespace qchem::Hamiltonian
{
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
    //! \brief The LDA's CORRELATION, an option under its literature name (user's standing "options experts recognize" preference; added
    //! for policy.qeCompat 2026-12-22, doc/Records/QECompatInventory.md).  \c VWN5 (Vosko-Wilk-Nusair 1980, our default: Dirac + VWN5, in
    //! house); \c PZ81 (Perdew-Zunger 1981, libxc LDA_C_PZ id 9 on libxc's Dirac exchange): pw.x's "LDA" ('sla+pz'), CP2K's PZ81.
    enum class LDACorrelation { VWN5, PZ81 };
    std::string Name(LDACorrelation);                                     //!< "VWN5" | "PZ81", as a deck spells it
    std::optional<LDACorrelation> LDACorrelationFromName(const std::string&);   //!< the inverse; empty for a name no option has
    //! \a m's functional with the LDA correlation \a c: \a c changes \c Model::LDA only (VWN5 = \c ModelToXC(m)); any other model with a
    //! \a c other than VWN5 THROWS (the setups refuse that first: the correlation names LDA's, another model carries its own).
    XCFunctional ModelToXC(Model m, double xalpha, LDACorrelation c);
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
    //! The same checks against a run described by its LABEL and libxc ids: the builder side's Hartree-Fock run (no ids, so it matches no fit)
    //! takes it (lane G 2026-12-11's helper, public since the split, D-BUILD-BLAST).
    std::vector<PPFunctionalCheck> PPFunctionalChecks(const std::vector<std::pair<std::string,std::string>>& elementFitted, const std::string& runLabel,
                                                      const std::vector<int>& runIDs);

    //=== Hubbard +U manifolds (programme step 5; doc/Pins.md pin 23) ===============================
    //! \brief ONE Hubbard manifold: the \f$2l+1\f$ functions of the \a l NLManifold on atom \a site of the cell, and
    //! the on-site \f$U\f$ (Hartree) applied to them.  A run carries a LIST of these -- the manifold is an
    //! INPUT, never an assumption: Mn-d is one entry, O-p can be another (pin 23: the decisive correction in
    //! β-MnO₂ was O-p_z).  Increment 1 carries the MANIFOLD-AVERAGED \f$U\f$ (Dudarev); the per-site-irrep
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
    //! order -- EMPTY = every slot takes \c U (manifold-averaged, increment 1); a wrong count throws.  Three
    //! levels are three levels: a1g + eg + eg on a D_3d Mn are LISTED separately even when their U's come
    //! out equal (user, 2026-09-20).
    //! \brief WHAT A +U MANIFOLD PROJECTS ONTO (doc/HubbardProjectorPlan.md D7).  \c PseudoAtomic (THE DEFAULT since
    //! increment 5, 2026-10-25): the GTH pseudo-atom's own \f$l\f$ orbital in its own exponents (\c atomicFunction),
    //! NOT projected onto the basis -- the projector QE/hp.x use, independent of the orbital basis (an
    //! \c BasisSet::AtomCentredSet; the block supplies only overlaps with it).  \c SiteLMultiplets: CP2K's LOWDIN manifold,
    //! every \f$l\f$ LMultiplet of the orbital basis on the site, \f$T=S^{1/2}[:,M]\f$ -- the CP2K-parity route, named
    //! explicitly where it is meant (a MECHANISM manifold: 7 d LMultiplets ⇒ 35 functions, whose ACBN0 U is near-bare
    //! because the KS d states live entirely inside it).  The site-LMultiplet CONTRACTION (\c radial / \c atomicRadial,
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
        int                 l    = 2;     //!< the NLManifold's angular momentum -- said, never inferred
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
        //! ORTHO-ATOMIC (QE's `ortho-atomic`, hp.x's preferred projector; pseudo-atomic manifolds only -- a site-LMultiplet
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

} // namespace
