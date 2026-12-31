// File:: Hamiltonian/Internal/Hamiltonians.C  Create fully implemented Hamiltonians
//! \file Hamiltonian/Internal/Hamiltonians.C
//! \brief Hamiltonian/Internal/Hamiltonians.C Create fully implemented Hamiltonians
//! \ingroup qcHamiltonian
export module qchem.Hamiltonian.Internal.Hamiltonians;
import std.compat;
import qchem.Hamiltonian.Internal.ExFunctional;   // ExFunctional (the DFT ctor's functional list)
import qchem.Hamiltonian.Internal.GGAFunctional;  // GGAFunctional (the GGA ctor's functional, GGA stage 2)
import qchem.Hamiltonian.Internal.Hamiltonian;
import qchem.Hamiltonian.Internal.TermFactories;   // MolecularTermContext + XCChoice: what the molecular ctors take (V-HAM-COMPOSE step 2)
import qchem.Hamiltonian.Types;
import qchem.Hamiltonian.Factory;                  // HubbardManifold (the +U input vocabulary)
import qchem.BasisSet.Orbital_1E_IBS;              // the periodic A1 Vxc fit's real Gamma set (Ham_PW_DFT)
import qchem.ChargeDensity.DensitySampler;   // LatticeSummedSet: the periodic A1 set + the translations it forces (Group face step 3a)
import qchem.MeshFactory.Maker;   // MeshParams + MeshMaker (Ham_PP's PP quadrature, built over the run's point)
import qchem.Pseudopotential.LocalPotential;      // the PW pseudopotential model the term owns (Ham_PW_DFT ctor)
import qchem.Pseudopotential.SeparablePotential;
import qchem.Pseudopotential.GTH_Potentials;      // GTH_PP / GetGTH (the convenience ctor looks up + OWNS the model)

export namespace qchem::Hamiltonian
{
//=== The solid door's XC quadrature: the decisions MakeXCQuadrature and Ham_PW_DFT::BuildTerms share, so they are made once ===
//! Does the solid route (\a quadratureMesh, \a fit) build an XC quadrature?  The delta and periodic-A1 fits do, on any mesh; on a Becke mesh every
//! fit does (the plane-wave fit samples its ball at the Becke points).  The plane-wave fit on its own raster does not.
bool BuildsXCQuadrature(const qcMesh::MeshParams& quadratureMesh, VxcFit fit);
//! The recipe the solid route builds its XC quadrature from: \a quadratureMesh with the fit-grid density the functional's parts ask for
//! (\a parts empty = Dirac + VWN5, the default LDA).
qcMesh::MeshParams XCQuadratureParams(const qcMesh::MeshParams& quadratureMesh, std::vector<std::shared_ptr<ExFunctional>> parts);
//! THROWS std::logic_error, naming each difference, unless \a q was built over \a meshMaker's geometry (exactly), from the points recipe
//! \a mp (every field but \c sampling, which is the consumer's accuracy written onto the mesh after its points are built) and under
//! \a symmetry's ops and averaging (exactly).
//! What makes \a q NOT the quadrature a call on (\a mp, \a meshMaker, \a symmetry) would build, as "; the X differs" clauses; EMPTY = it is.
//! The one rule \c RequireBuiltFrom (a handed-in quadrature) and \c XCQuadratureDiffers (a run deciding whether to keep one) read.
std::string QuadratureDifferences(const XCQuadrature& q, const qcMesh::MeshParams& mp, const qcMesh::MeshMaker& meshMaker, const qcMesh::MeshSymmetry& symmetry);
void RequireBuiltFrom(const XCQuadrature& q, const qcMesh::MeshParams& mp, const qcMesh::MeshMaker& meshMaker, const qcMesh::MeshSymmetry& symmetry);

// EVERY Hamiltonian is built FOR an imposed spin subgroup (V1.37 step 3): the group is a ctor argument
// stored by rHamiltonianImp, and the XC terms receive it -- one term class per operator, never a
// polarized TYPE beside an unpolarized one.  (The eleven Ham_*_U / Ham_*_P classes this replaced differed
// only in which of two term types they Added.)  The Dirac Hamiltonians are the exception that proves the
// rule: their (κ,m_j) blocks carry spin INSIDE the double group, the tree has no folded form for them, so
// they answer Polarized regardless of what was asked (doc/BasisSetTaxonomyPlan.md §1.4, last row).

//
//  1 Electron
//
class Ham_1E : public virtual rHamiltonian, private rHamiltonianImp
{
public:
    Ham_1E(const st_t& st, SpinGroup g);
};

//
//  Hartree-Fock: Coulomb + same-spin exchange (RHF on a folded doublet, UHF on Up/Down blocks).  The Coulomb term is the factory's
//  choice (MakeCoulombTerm): the exact four-centre J (coulomb.route Exact, HF's default), or a fitted J (RI-J HF: the exchange stays exact).
//
class Ham_HF : public virtual rHamiltonian, private rHamiltonianImp
{
public:
    Ham_HF(MolecularTermContext& ctx, const CoulombRoute& coulomb, const CoulombFitSlot<double>& coulombFit, SpinGroup g);
};

//
//  DFT with a fitted Hartree potential and ONE fitted XC term over a SUM of functionals (a full LDA is
//  Dirac exchange + VWN5 correlation, summed so the fit runs once -- the molecular twin of the periodic
//  one-gather rule).  The correlation energy is the functional's own eps_c, not the exchange virial.
//
class Ham_DFT : public virtual rHamiltonian, private rHamiltonianImp
{
public:
    //! \a ctx: the structure, orbital basis and XC mesh every term factory reads (built by \c Factory); \a xc: the functional (LDA parts
    //! summed into one term, X\f$\alpha\f$ included, or a GGA); \a fit: the Vxc fit route; \a coulomb: the Hartree route (a fit, or the
    //! exact four-centre J: "exact-J DFT").
    Ham_DFT(MolecularTermContext& ctx, const XCChoice& xc, XCRoute fit, const CoulombRoute& coulomb, const CoulombFitSlot<double>& coulombFit,
            SpinGroup g);
};

//! Spin-native PSEUDO-atom/molecule: kinetic + V_loc(r) (the pseudized replacement for the bare nuclear attraction,
//! closed form on a Gaussian block, else mesh-quadratured) + the KB-separable non-local projectors + Hartree + the
//! electrons' exchange(-correlation): a DFT functional, or Hartree-Fock's exact exchange (the second constructor;
//! OpenWork "HF with a pseudopotential on molecules", lane G 2026-12-11) + ion-ion (Zion cores; a direct pair sum
//! for a molecule, ZERO for a lone atom).  NO
//! Ven.  The valence electron count comes from the structure (build the Atom(s) with charge = Z - valence)
//! and the angular channels from the electron configuration.  The non-local model may be null (local-only,
//! the over-bound stepping stone).  The SAME term list serves a single pseudo-atom and a pseudo-molecule --
//! the PP terms loop over all atoms and the ion-ion pair sum vanishes when there is only one.
//! \a g is the imposed spin subgroup; everything but the XC term is spin-agnostic.
class Ham_PP : public virtual rHamiltonian, private rHamiltonianImp
{
public:
    //! \a vloc / \a sep: the PP model (the factory looks it up: one element, or a per-species router); \a sep null = local-only.
    //! The rest as \c Ham_DFT's.
    Ham_PP(MolecularTermContext& ctx, std::shared_ptr<const Pseudopotential::LocalPotential> vloc,
           std::shared_ptr<const BasisSet::SpeciesProjectorSet_R> sep, const XCChoice& xc, XCRoute fit, const CoulombRoute& coulomb,
           const CoulombFitSlot<double>& coulombFit, SpinGroup g);
    //! HARTREE-FOCK on the same pseudized one-electron part: \a coulomb is HF's (the exact four-centre J, or a stated Gaussian fit: RI-J
    //! HF), and the exchange is exact (\c Vxc_HF) where the DFT constructor adds its functional.  No XC mesh: only the PP terms ask the
    //! context for one, when a basis block cannot assemble them in closed form.
    Ham_PP(MolecularTermContext& ctx, std::shared_ptr<const Pseudopotential::LocalPotential> vloc,
           std::shared_ptr<const BasisSet::SpeciesProjectorSet_R> sep, const CoulombRoute& coulomb, const CoulombFitSlot<double>& coulombFit,
           SpinGroup g);
private:
    //! The pseudized one-electron part both constructors share, in the order every PP Hamiltonian has always listed it: kinetic,
    //! the Zion ion-ion, V_loc, the KB projectors.
    void AddPseudizedOneElectron(MolecularTermContext& ctx, const std::shared_ptr<const Pseudopotential::LocalPotential>& vloc,
                                 const std::shared_ptr<const BasisSet::SpeciesProjectorSet_R>& sep);
};

//
// Plane-wave LDA Kohn-Sham (dcmplx): kinetic + external(pseudo) + Hartree + Dirac exchange + VWN5
// correlation, assembled from the qcHamiltonian plane-wave terms (PWTerms).  Unlike the molecular DFT
// Hamiltonians it needs NO fit basis / mesh -- the plane-wave basis assembles every matrix in G-space.
// The pseudopotential MODEL (local form factor + optional KB nonlocal) is handed to the external term,
// which asks the basis to assemble the matrix from it (the pseudo-wall).  Pair with a plane-wave
// BasisSet + cSCFIterator.  Two ways to supply the model:
//   - explicit ctor: the caller owns the local + optional KB nonlocal models (non-owning here; they must
//     outlive the SCF run);
//   - convenience ctors: name the element(s)/functional/valence and the database (GetGTH) is looked up
//     and OWNED here -- the one-call plane-wave LDA Hamiltonian, single- or multi-species.
//
// (VxcFit moved to the PUBLIC qchem.Hamiltonian.Types 2026-08-08 -- a facade must be able to name this
//  policy knob without importing an internal.  Imported above; documented there.)

class Ham_PW_DFT : public virtual cHamiltonian, private cHamiltonianImp
{
public:
    //! The +U handle the solid factory returns beside this Hamiltonian (user ruling 2026-12-12): public HERE because only the factory,
    //! which builds this concrete class, asks; the hub has no +U accessor.
    using cHamiltonianImp::MakeHubbardHandle;
    //! \a bs (the composite plane-wave basis) is the density-fit-basis source: BuildTerms builds the Hartree
    //! fit basis from it ONCE, mirroring the molecular Ham DFT ctors that take \c bs for FittedVee.
    //! Every ctor takes an optional \a quadratureMesh: the XC real-space GRID choice (qcMesh::MeshParams).  The
    //! default (\c UnitCellKind::Uniform) is the fit-basis FFT raster -- bit-identical to before the
    //! parameter existed; \c UnitCellKind::Becke builds the geometry's periodic Becke mesh ONCE.  The
    //! runtime-vector ctor additionally takes the ORTHOGONAL \a fit knob (\c VxcFit) choosing which fit
    //! basis represents \f$v_{xc}\f$ on that grid; the others default to \c Auto (the historical pairing).
    //! \a numElectrons (every ctor): the run's FIXED electron count, what the local PP's G = 0 alignment multiplies (\c Ven_PP_Short's
    //! itsNumElectrons): the facade's resolved Nelec, never re-derived here (a stated charge lives in RunOptions, not on the sites).
    //! \a meshMaker + \a symmetry (every ctor): build the XC quadrature at \a quadratureMesh when the route asks for one (δ, the Becke ball, the
    //! periodic A1); the raster route asks nothing.  The solid facade hands the point's cell maker and the groups of its \c CrystalImposition (V-MESH-FACTORY §4.1).
    //! Explicit-models ctor: the caller owns the local + optional KB nonlocal models (non-owning here).
    Ham_PW_DFT(const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons, const qcMesh::MeshMaker& meshMaker, const qcMesh::MeshSymmetry& symmetry, const Pseudopotential::LocalPotential* loc,
               const Pseudopotential::SeparablePotential* nl=nullptr, const qcMesh::MeshParams& quadratureMesh={});
    //! Single-species convenience ctor: look up + own the GTH PP for \a element.
    Ham_PW_DFT(const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons, const qcMesh::MeshMaker& meshMaker, const qcMesh::MeshSymmetry& symmetry, const std::string& element,
               const std::string& functional="LDA", int valence=0, const qcMesh::MeshParams& quadratureMesh={});
    //! Multi-species convenience ctor: name each (element, valence); the database is looked up per species
    //! and a per-Z router model (MultiSpecies_*) is built + OWNED -- e.g. Ham_PW_DFT(st, bs, {{"Na",1},{"F",7}}).
    Ham_PW_DFT(const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons, const qcMesh::MeshMaker& meshMaker, const qcMesh::MeshSymmetry& symmetry, std::initializer_list<std::pair<std::string,int>> species,
               const std::string& functional="LDA", const qcMesh::MeshParams& quadratureMesh={});
    //! Multi-species, RUNTIME species list (the vector form the initializer_list can't provide) -- e.g. a
    //! LiCoO2 / f-oxide run assembled from the cell's distinct elements at run time.
    //! \a polarized selects the SPIN-NATIVE (open-shell) exchange-correlation term (cVxc_DFT on an
    //! imposed spin subgroup, V1.37; SymmetryUpgradePlan §4 tier 4b) vs the ζ=0 unpolarized collapse -- exactly Ham_PP's
    //! flag.  Everything else (kinetic/PP/Hartree/ion-ion) is spin-agnostic.  Polarized currently requires
    //! the Delta (singles quadrature) XC route; a polarized PLANE-WAVE fit (a per-channel pair route) is asserted out
    //! until designed.
    //! \param st the structure.
    //! \param bs the composite plane-wave (or GPW) basis.
    //! \param coulombFit the point's shared Coulomb fit basis slot.
    //! \param numElectrons the run's fixed electron count.
    //! \param meshMaker builds the XC quadrature when the route asks for one.
    //! \param symmetry what that quadrature is made invariant under.
    //! \param species each (element, valence).
    //! \param functional the pseudopotential set's functional.
    //! \param quadratureMesh the XC real-space grid.
    //! \param fit which fit basis represents \f$v_{xc}\f$ on it.
    //! \param g the spin group: polarized or not.
    //! \param hubbard the DFT+U manifolds (empty = no +U term; programme step 5, pin 23).
    //! \param xc the functional's parts (empty = the default LDA).
    //! \param vxcAux the periodic A1 Vxc fit's real Gamma set (xc.fit Auxiliary).
    //! \param gga a GGA (GGA stage 3): \a xc is then empty, the δ fit's gradient route is taken.
    //! \param given inputs built elsewhere (\c TermInputs: the XC quadrature, the +U projector set); null members = build them.
    Ham_PW_DFT(const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons, const qcMesh::MeshMaker& meshMaker, const qcMesh::MeshSymmetry& symmetry, const std::vector<std::pair<std::string,int>>& species,
               const std::string& functional="LDA", const qcMesh::MeshParams& quadratureMesh={},
               XCRoute fit={}, SpinGroup g=SpinGroup::UnPolarized,
               std::vector<HubbardManifold> hubbard={}, std::vector<std::shared_ptr<ExFunctional>> xc={},
               ChargeDensity::LatticeSummedSet vxcAux={},
               std::shared_ptr<const GGAFunctional> gga={},
               TermInputs given={});
private:
    //! \a xc: the functional's parts; EMPTY = Dirac + VWN5, the default LDA (every ctor but the facade's leaves it so).
    void BuildTerms(const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons, const qcMesh::MeshMaker& meshMaker, const qcMesh::MeshSymmetry& symmetry, const Pseudopotential::LocalPotential* loc,
                    const Pseudopotential::SeparablePotential* nl, const qcMesh::MeshParams& quadratureMesh,
                    XCRoute fit={}, std::vector<HubbardManifold> hubbard={},
                    std::vector<std::shared_ptr<ExFunctional>> xc={},
                    ChargeDensity::LatticeSummedSet vxcAux={},
                    std::shared_ptr<const GGAFunctional> gga={},
                    TermInputs given={});
    //! Look up each (element, valence) from the GTH database, build + OWN the (per-Z router) local +
    //! separable models, and assemble the terms against them.  The single-species ctor is the 1-species case.
    void BuildFromGTH(const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons, const qcMesh::MeshMaker& meshMaker, const qcMesh::MeshSymmetry& symmetry, const std::vector<std::pair<std::string,int>>& species,
                      const std::string& functional, const qcMesh::MeshParams& quadratureMesh,
                      XCRoute fit={}, std::vector<HubbardManifold> hubbard={},
                      std::vector<std::shared_ptr<ExFunctional>> xc={},
                      ChargeDensity::LatticeSummedSet vxcAux={},
                      std::shared_ptr<const GGAFunctional> gga={},
                      TermInputs given={});
    std::shared_ptr<const Pseudopotential::LocalPotential>     itsOwnedLocal;  //!< owned model (convenience ctors); null for explicit
    std::shared_ptr<const Pseudopotential::SeparablePotential> itsOwnedSep;
};

//
//  Dirac-Hartree-Fock -- always Polarized (see the note at the top of this namespace).
//
class Ham_DHF_1E : public virtual rHamiltonian, private rHamiltonianImp
{
public:
    Ham_DHF_1E(const st_t& st);
};

class Ham_DHF : public virtual rHamiltonian, private rHamiltonianImp
{
public:
    Ham_DHF(const st_t& st);
};

} //namespace
