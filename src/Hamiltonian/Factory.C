// File: Hamiltonian/Factory.C Construct and return various Hamiltonian types.
//! \file Hamiltonian/Factory.C
//! \brief Construct and return various Hamiltonian types.
//! \ingroup qcHamiltonian
export module qchem.Hamiltonian.Factory;
import std.compat;
export import qchem.Hamiltonian.Model;   // the model vocabulary and its admission rules (split out, D-BUILD-BLAST): every builder below takes it
export import qchem.Hamiltonian.XCQuadrature;   // XCQuadrature + MolecularXCShare: the built XC quadrature a caller hands in (split out, D-BUILD-BLAST)
export import qchem.Hamiltonian;
export import qchem.Hamiltonian.HubbardHandle;   // the +U handle the solid door returns beside its Hamiltonian (user ruling 2026-12-12)
import qchem.BasisSet.Orbital_1E_IBS;   // the periodic A1 Vxc fit's real Gamma set (the solid door's vxcAux)
import qchem.BasisSet.AtomCentredSet;   // GaussianAtomCentredSet: the +U projector set a caller hands in (TermInputs)
import qchem.ChargeDensity.DensitySampler;   // LatticeSummedSet: the periodic A1 set + the translations it forces (Group face step 3a)
import qchem.Hamiltonian.Types;
export import qchem.Symmetry.Spin;   // SpinGroup -- the imposed spin subgroup every Factory takes
import qchem.Mesh.Maker;   // MeshParams + MeshMaker (the PP doors build their quadrature over the run's point)
import qchem.Structure;
import qchem.Types;                  // rmat3d_t (the site rotations)
export import qchem.SlotMap;         // OnceSlot (CoulombFitSlot itself is Model's)
export import qchem.Pseudopotential.Set;   // PseudopotentialSet -- the PP factories take the run's chosen set


export namespace qchem::Hamiltonian
{
    typedef std::shared_ptr<const Structure> st_t;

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
    //! The same query for a MODEL: a DFT model as its \c XCFunctional (\a xalpha for Xalpha); Hartree-Fock has no functional, so every
    //! element is a MISMATCH (no libxc ids, the run labelled as exact exchange with no correlation) and the setups warn and run (pin 31:
    //! the pseudopotential is a model choice; GTH_POTENTIALS holds no HF-fitted entries).  Any other non-DFT model THROWS.
    std::vector<PPFunctionalCheck> PPFunctionalChecks(const Pseudopotential::PseudopotentialSet& pp, const Structure& st, Model run, double xalpha);
    //! The same for every species of \a st under the PP set \a pp.
    std::vector<PPFunctionalCheck> PPFunctionalChecks(const Pseudopotential::PseudopotentialSet& pp, const Structure& st, const XCFunctional& run);


    //=== The resolvers ===============================================================================
    //! \a share (the molecular DFT and PP doors): the run point's built XC quadrature and δ fit, filled by the first Hamiltonian handed it
    //! and reused by every later one at the same geometry, mesh, ops and basis (THROWS on another); null = this Hamiltonian builds its own.
    //! \a nuclear (the all-electron molecular doors): the run point's one nuclear matrix (\c NuclearShare), filled by the first Hamiltonian
    //! refreshed on it and read by every later one on the same basis and structure (THROWS on another); null = this Hamiltonian's own.
    //! The pseudopotential doors take none: a pseudized Hamiltonian has no Ven term.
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
                          std::shared_ptr<MolecularXCShare> share={}, std::shared_ptr<NuclearShare> nuclear={});

    //! Unified one-call resolver: turn a Model token into the concrete polymorphic Hamiltonian.  HF/1-e/
    //! Dirac ignore mesh/basis/xalpha; the DFT members map to an XCFunctional and delegate to the resolver
    //! above.  The compact "default Hamiltonian" entry the unit tests want -- no manual functional assembly.
    rHamiltonian* Factory(Model,SpinGroup,const st_t& st, const qcMesh::MeshParams&, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const rbs_t*,
                          const CoulombFitSlot<double>& coulombFit, double xalpha, XCRoute fit={}, const CoulombRoute& coulomb={},
                          std::shared_ptr<MolecularXCShare> share={}, std::shared_ptr<NuclearShare> nuclear={});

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
    //! \brief The inputs a Hamiltonian is BUILT FROM that a caller may hand in already built; the factory builds each one it is not handed.
    //! Stage 1 holds the XC quadrature.  (Stage 3: the per-term declaration of these inputs on the term face, and the Phi tables.)
    struct TermInputs
    {
        std::shared_ptr<const XCQuadrature> xcQuadrature;   //!< null = the factory builds its own
        //! The +U term's pseudo-atomic projector set (\c MakeHubbardSet), built ONCE per geometry point by the run's policy layer so every
        //! Hamiltonian there (the run's rounds, the pilot's references) carries the same f; checked against the manifolds and refused if it is
        //! not theirs.  Null = the +U term builds its own (when its manifolds are pseudo-atomic).
        std::shared_ptr<const BasisSet::GaussianAtomCentredSet> hubbardSet;
    };
    //! \brief The +U pseudo-atomic projector set the manifolds name on \a st's sites (null on the site-LMultiplet route), for a caller to build once
    //! and hand in (\c TermInputs::hubbardSet).  The same code path as the +U term's own build.
    std::shared_ptr<const BasisSet::GaussianAtomCentredSet> MakeHubbardSet(const Structure& st, const std::vector<HubbardManifold>& manifolds);
    //! \brief Why \a set is NOT the set \c MakeHubbardSet builds for (\a st, \a manifolds): EMPTY = it is.  CLIENT: a run deciding whether to KEEP
    //! its set for a Hamiltonian (the U values may move; the set reads only sites, l and the radials).
    std::string HubbardSetDiffers(const BasisSet::GaussianAtomCentredSet* set, const Structure& st, const std::vector<HubbardManifold>& manifolds);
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
    //! \brief WHAT A FACTORY THAT CAN BUILD A +U TERM RETURNS (user ruling 2026-12-12): the Hamiltonian and, beside it, the handle on its
    //! +U term (empty when the manifold list was empty).  The handle co-owns the term, so neither needs the other kept alive.  The solid
    //! door returns it today; the molecular doors adopt it with molecular DFT+U.
    template <class T> struct BuiltHamiltonian
    {
        std::unique_ptr<tHamiltonian<T>> hamiltonian;
        std::optional<HubbardHandle>     hubbard;
    };
    BuiltHamiltonian<dcmplx> Factory(SpinGroup, const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons,
                          const Pseudopotential::PseudopotentialSet& pp, const qcMesh::MeshParams& quadratureMesh, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry,
                          XCRoute fit = {}, std::vector<HubbardManifold> hubbard = {}, const XCFunctional& xc = {},
                          ChargeDensity::LatticeSummedSet vxcAux = {}, const TermInputs& given = {}, const DispersionTerm& dispersion = {});

} // namespace
