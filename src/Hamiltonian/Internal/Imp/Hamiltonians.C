// File:: Hamiltonian/Internal/Imp/Hamiltonians.C  Create fully implemented Hamiltonians
module qchem.Hamiltonian.Internal.Hamiltonians;
import std.compat;
import qchem.Hamiltonian.Internal.TermFactories;   // the molecular term factories (V-HAM-COMPOSE): the Hartree switch, the XC mesh pairing
import qchem.Hamiltonian.Internal.PWTermFactories; // the plane-wave term factories (V-HAM-COMPOSE, the PW remainder)
import qchem.Hamiltonian.Internal.Terms;
import qchem.Hamiltonian.Internal.IonIon;         // IonIon<T>: ion-ion energy (double molecular / dcmplx PW)
import qchem.Hamiltonian.Internal.Kinetic;        // Kinetic<T>: kinetic energy (double molecular / dcmplx PW)
import qchem.Hamiltonian.Internal.Hubbard;        // Hubbard_U: DFT+U (programme step 5)
import qchem.Types;                               // dcmplx (for IonIon<dcmplx>)
import qchem.Hamiltonian.Internal.ExFunctional;
import qchem.Hamiltonian.Types;
import qchem.Structure;
import qchem.Pseudopotential.GTH_Potentials;       // GetGTH + GTH_PP + HGH_*/MultiSpecies_* (re-exported)
import qchem.PeriodicTable;                       // PeriodicTable::GetZ(symbol) -> atomic number (the composite key)
import qchem.Timing;      // report::Timed / TimingWindow (the timing ledger)

namespace qchem::Hamiltonian
{

Ham_1E::Ham_1E(const st_t& st, SpinGroup g)
    : rHamiltonianImp(g)
{
    Add(new Kinetic<double>);
    Add(new IonIon<double>(st));   // bare nuclei: the ion charge IS Z
    Add(new Ven(st));
}

Ham_HF::Ham_HF(MolecularTermContext& ctx, const CoulombRoute& coulomb, const CoulombFitSlot<double>& coulombFit, SpinGroup g)
    : rHamiltonianImp(g)
{
    Add(new Kinetic<double>);
    Add(new IonIon<double>(ctx.St()));   // bare nuclei: the ion charge IS Z
    Add(new Ven(ctx.St(), ctx.Nuclear()));   // the point's one nuclear matrix, when the factory was handed it
    Add(MakeCoulombTerm(ctx, coulomb, coulombFit));   // the exact four-centre J, or a fitted one (RI-J HF)
    Add(new Vxc_HF);                  // same-spin exchange: -1/2 K on a folded doublet, -K per channel
}

Ham_DFT::Ham_DFT(MolecularTermContext& ctx, const XCChoice& xc, XCRoute fit, const CoulombRoute& coulomb, const CoulombFitSlot<double>& coulombFit,
                 SpinGroup g)
    : rHamiltonianImp(g)
{
    Add(new Kinetic<double>);
    Add(new IonIon<double>(ctx.St()));   // bare nuclei: the ion charge IS Z
    Add(new Ven(ctx.St(), ctx.Nuclear()));   // the point's one nuclear matrix, when the factory was handed it
    Add(MakeCoulombTerm(ctx, coulomb, coulombFit));   // a fit (δ on the XC mesh, shared with the XC term: P2), or the exact J
    Add(MakeXCTerms(ctx, xc, fit, coulomb, g));       // the XC term with the nonlinear mesh it brings (+ a*K for a hybrid)
}

Ham_PP::Ham_PP(MolecularTermContext& ctx, std::shared_ptr<const Pseudopotential::LocalPotential> vloc,
               std::shared_ptr<const BasisSet::SpeciesProjectorSet_R> sep, const XCChoice& xc, XCRoute fit, const CoulombRoute& coulomb,
               const CoulombFitSlot<double>& coulombFit, SpinGroup g)
    : rHamiltonianImp(g)
{
    AddPseudizedOneElectron(ctx, vloc, sep);
    Add(MakeCoulombTerm(ctx, coulomb, coulombFit));
    Add(MakeXCTerms(ctx, xc, fit, coulomb, g));
}

Ham_PP::Ham_PP(MolecularTermContext& ctx, std::shared_ptr<const Pseudopotential::LocalPotential> vloc,
               std::shared_ptr<const BasisSet::SpeciesProjectorSet_R> sep, const CoulombRoute& coulomb, const CoulombFitSlot<double>& coulombFit,
               SpinGroup g)
    : rHamiltonianImp(g)
{
    AddPseudizedOneElectron(ctx, vloc, sep);
    Add(MakeCoulombTerm(ctx, coulomb, coulombFit));   // the exact four-centre J, or a fitted one (RI-J HF), as Ham_HF's
    Add(new Vxc_HF);                                  // same-spin exchange: -1/2 K on a folded doublet, -K per channel
}

void Ham_PP::AddPseudizedOneElectron(MolecularTermContext& ctx, const std::shared_ptr<const Pseudopotential::LocalPotential>& vloc,
                                     const std::shared_ptr<const BasisSet::SpeciesProjectorSet_R>& sep)
{
    Add(new Kinetic<double>);
    Add(new IonIon<double>(ctx.St(), vloc->ZionFn()));   // ion-ion of the Zion cores (0 for one atom)
    Add(MakePPLocalTerm(ctx, vloc, sep.get()));          // the pseudized replacement for Ven
    if (sep) Add(MakePPNonLocalTerm(ctx, *vloc, sep));   // KB separable projectors (a local-only PP has none)
}


bool BuildsXCQuadrature(const qcMesh::MeshParams& quadratureMesh, VxcFit fit)
{
    // BuildTerms' resolution, folded: Auto reads the grid (Delta on Becke, PlaneWave on the raster), a stated Delta or Auxiliary builds its
    // points on any mesh, and any plane-wave fit on a Becke mesh samples its ball at the Becke points.  BuildTerms checks the two agree.
    const bool becke = quadratureMesh.cellKind==qcMesh::UnitCellKind::Becke;
    return becke || fit==VxcFit::Delta || fit==VxcFit::Auxiliary;
}

qcMesh::MeshParams XCQuadratureParams(const qcMesh::MeshParams& quadratureMesh, std::vector<std::shared_ptr<ExFunctional>> functional)
{
    // The functionals' GridCutoffFactor() sets how dense the fit grid must be (the CP2K REL_CUTOFF seam); the parts share ONE Vxc fit
    // basis, so it takes the DENSEST of them.
    const std::vector<std::shared_ptr<ExFunctional>> parts=OrDefaultLDA(std::move(functional));
    qcMesh::MeshParams mp=quadratureMesh;
    mp.relCutoff=parts.front()->GridCutoffFactor();
    for (const auto& f : parts) mp.relCutoff=std::max(mp.relCutoff, f->GridCutoffFactor());
    return mp;
}

namespace {
bool SameOps(const std::vector<Symmetry::SymOp>& a, const std::vector<Symmetry::SymOp>& b)
{
    if (a.size()!=b.size()) return false;
    for (size_t k=0;k<a.size();k++)
    {
        if (a[k].sigma!=b[k].sigma || a[k].tau.x!=b[k].tau.x || a[k].tau.y!=b[k].tau.y || a[k].tau.z!=b[k].tau.z) return false;
        for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) if (a[k].W(i,j)!=b[k].W(i,j)) return false;
    }
    return true;
}
} //anon

std::string QuadratureDifferences(const XCQuadrature& q, const qcMesh::MeshParams& mp, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry)
{
    // The POINTS recipe: every field but sampling, which sizes the CONSUMER (the XC sampler's own SamplingTarget), never the points.
    qcMesh::MeshParams a=q.params, b=mp;
    a.sampling=b.sampling={};
    std::string why;
    if (!(q.geometry==meshMaker.Geometry())) why+=" the geometry (atoms or cell) differs;";
    if (!(a==b))                             why+=" the mesh recipe differs;";
    if (!SameOps(q.ops, symmetry.MeshOps())) why+=" the symmetry ops differ;";
    if (q.averaged!=symmetry.AveragesDensityOverOrbits()) why+=" the density averaging differs;";
    return why;
}

void RequireBuiltFrom(const XCQuadrature& q, const qcMesh::MeshParams& mp, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry)
{
    const std::string why=QuadratureDifferences(q, mp, meshMaker, symmetry);
    if (!why.empty())
        throw std::logic_error("Hamiltonian::Factory: the handed-in XC quadrature (built by "+q.builtBy+") is not the one this call would build:"
                               +why+" a caller hands in a quadrature only for the geometry, XC mesh and ops it was built on");
}


void Ham_PW_DFT::BuildTerms(const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const Pseudopotential::LocalPotential* loc,
                            const Pseudopotential::SeparablePotential* nl, const qcMesh::MeshParams& quadratureMesh,
                            XCRoute route, std::vector<HubbardManifold> hubbard, std::vector<std::shared_ptr<ExFunctional>> functional,
                            ChargeDensity::LatticeSummedSet vxcAux, std::shared_ptr<const GGAFunctional> gga, TermInputs given)
{
    // THE MODEL, one Add per axis (V-HAM-COMPOSE, the PW remainder): the route decisions live in the PW term factories.  \a loc is required
    // (the PP terms and the Ewald sum read it); \a nl null = a local-only PP.
    if (!loc) throw std::invalid_argument("Ham_PW_DFT: a plane-wave Hamiltonian needs its local pseudopotential model");
    const PWTermContext ctx(st, bs, numElectrons, meshMaker, symmetry, quadratureMesh);
    qchem::report::Timed terms("setup: hamiltonian term ctors (kinetic, PP, Hartree, Ewald)");
    Add(new Kinetic<dcmplx>);
    // The Hartree term is BUILT first (it fills the run's density-fit slot inside its own report scope) and ADDED after the PP terms, as before:
    // the long-range local PP samples on that fit's raster (GridOwnershipDesign S4c step 2), so it needs the fit at construction.
    cTerm hartree=MakePWCoulombTerm(ctx, coulombFit);                   // the Hartree term on the run's ONE density fit
    Add(MakePWPPTerms(ctx, *loc, nl, *coulombFit.Read()));              // short + long local, the KB projectors
    Add(std::move(hartree));
    Add(MakePWXCTerm(ctx, {std::move(functional), std::move(gga)}, route, std::move(vxcAux), std::move(given.xcQuadrature), GetSpinGroup()));
    if (!hubbard.empty()) Add(new Hubbard_U(st, std::move(hubbard), GetSpinGroup(), std::move(given.hubbardSet)));   // DFT+U (programme step 5): the whole manifold list
    Add(MakePWIonIonTerm(ctx, *loc));                                   // the Ewald sum of the Zion cores
}

// Explicit-models ctor: the caller owns the models (itsOwnedLocal/Sep stay null).
Ham_PW_DFT::Ham_PW_DFT(const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const Pseudopotential::LocalPotential* loc,
                       const Pseudopotential::SeparablePotential* nl, const qcMesh::MeshParams& quadratureMesh)
    : cHamiltonianImp(SpinGroup::UnPolarized)
{
    BuildTerms(st, bs, coulombFit, numElectrons, meshMaker, symmetry, loc, nl, quadratureMesh);
}

// Single-species convenience ctor: the 1-species case of the multi-species build.
Ham_PW_DFT::Ham_PW_DFT(const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const std::string& element,
                       const std::string& functional, int valence, const qcMesh::MeshParams& quadratureMesh)
    : cHamiltonianImp(SpinGroup::UnPolarized)
{
    BuildFromGTH(st, bs, coulombFit, numElectrons, meshMaker, symmetry, {{element, valence}}, functional, quadratureMesh);
}

// Multi-species convenience ctor.
Ham_PW_DFT::Ham_PW_DFT(const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, std::initializer_list<std::pair<std::string,int>> species,
                       const std::string& functional, const qcMesh::MeshParams& quadratureMesh)
    : cHamiltonianImp(SpinGroup::UnPolarized)
{
    BuildFromGTH(st, bs, coulombFit, numElectrons, meshMaker, symmetry, std::vector<std::pair<std::string,int>>(species), functional, quadratureMesh);
}

// Multi-species, runtime vector form (LiCoO2 / f-oxides: distinct elements collected at run time).
Ham_PW_DFT::Ham_PW_DFT(const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const std::vector<std::pair<std::string,int>>& species,
                       const std::string& functional, const qcMesh::MeshParams& quadratureMesh, XCRoute fit, SpinGroup g,
                       std::vector<HubbardManifold> hubbard, std::vector<std::shared_ptr<ExFunctional>> xc,
                       ChargeDensity::LatticeSummedSet vxcAux, std::shared_ptr<const GGAFunctional> gga, TermInputs given)
    : cHamiltonianImp(g)
{
    BuildFromGTH(st, bs, coulombFit, numElectrons, meshMaker, symmetry, species, functional, quadratureMesh, fit, std::move(hubbard), std::move(xc), std::move(vxcAux),
                 std::move(gga), std::move(given));
}

// Look up each (element, valence) from the GTH database and build + OWN a per-Z router model (one
// MultiSpecies_Local + one MultiSpecies_Separable, keyed by atomic number so the assembly's per-atom
// FormFactor(a->itsZ,...) dispatches to the right species).  The owned models outlive the terms (members,
// destroyed after the cHamiltonian base that holds them), so each term's &loc/&nl stays valid for the run.
void Ham_PW_DFT::BuildFromGTH(const st_t& st, const cbs_t* bs, const CoulombFitSlot<dcmplx>& coulombFit, double numElectrons, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry, const std::vector<std::pair<std::string,int>>& species,
                              const std::string& functional, const qcMesh::MeshParams& quadratureMesh, XCRoute fit,
                              std::vector<HubbardManifold> hubbard, std::vector<std::shared_ptr<ExFunctional>> xc,
                              ChargeDensity::LatticeSummedSet vxcAux, std::shared_ptr<const GGAFunctional> gga, TermInputs given)
{
    std::shared_ptr<const Pseudopotential::LocalPotential> loc;   // the ONE builder the GPW facade sizes its ladder from (V-BS-RASTER)
    auto sep=std::make_shared<Pseudopotential::MultiSpecies_SeparablePotential>();
    {
        // A table lookup per species, and expected to be free -- bucketed anyway, because THIS ctor is the
        // largest non-threading block in a GPW run (doc/ParallelAndOraclePlan.md 1.1(b)) and the point of
        // opening it up is to leave nothing inside it unpriced.
        qchem::report::Timed timed("setup: PP models (GTH lookup + per-Z routers)");
        loc=Pseudopotential::MakeMultiSpeciesLocal(species, functional);
        for (const auto& [element, valence] : species)
        {
            int Z=thePeriodicTable().GetZ(element);          // atomic number = the atoms' itsZ key
            Pseudopotential::GTH_PP pp=Pseudopotential::GetGTH(element, functional, valence);
            sep->Add(Z, std::make_shared<Pseudopotential::HGH_SeparablePotential>(pp.nonlocal));
        }
    }
    itsOwnedLocal=loc;
    itsOwnedSep  =sep;
    BuildTerms(st, bs, coulombFit, numElectrons, meshMaker, symmetry, loc.get(), sep.get(), quadratureMesh, fit, std::move(hubbard), std::move(xc), std::move(vxcAux),
               std::move(gga), std::move(given));
}

Ham_DHF_1E::Ham_DHF_1E(const st_t& st)
    : rHamiltonianImp(SpinGroup::Polarized)   // Dirac: spin inside the double group; no folded form exists
{
    Add(new DiracKinetic());
    Add(new RestMass());
    Add(new Ven(st));
}

Ham_DHF::Ham_DHF(const st_t& st)
    : rHamiltonianImp(SpinGroup::Polarized)   // Dirac: spin inside the double group; no folded form exists
{
    Add(new DiracKinetic());
    Add(new RestMass());
    Add(new Ven(st));
    Add(new Vee_HF);
    Add(new Vxc_HF);
}

} //namespace
