// File: Hamiltonian/Internal/PWTermFactories.C  THE PLANE-WAVE (SOLID) TERM FACTORIES (V-HAM-COMPOSE, the PW remainder; lane G 2026-12-12)
//! \file Hamiltonian/Internal/PWTermFactories.C
//! \brief THE PLANE-WAVE (SOLID) TERM FACTORIES (V-HAM-COMPOSE, the PW remainder; lane G 2026-12-12)
//! \ingroup qcHamiltonian
//
// The twin of the molecular \c qchem.Hamiltonian.Internal.TermFactories (lane S 2026-11-25).  User 2026-11-25: "What we want to avoid is
// lots of if statements inside those Hamiltonian constructors.  Ideally they are a succinct set of easily readable Add(new XXX) calls."
// \c Ham_PW_DFT::BuildTerms resolved its XC route inline (about 200 lines: the fit resolution, the quadrature build or hand-in, the A1 /
// plane-wave rho-axis refusals, the LDA / GGA sampler).  That wiring moved here UNCHANGED (a pure move: no number moves), so the
// constructor is an Add list, one line per axis:
//   - MakePWPPTerms(ctx, loc, nl, raster): the local PP's range split (short + long) and the KB projectors -- where PAW's D_ij terms join;
//   - MakePWCoulombTerm(ctx, slot): the Hartree term on the run's ONE plane-wave density fit;
//   - MakePWXCTerm(ctx, XCChoice, route, ...): the XC term (LDA parts summed, or a GGA) with the nonlinear mesh it brings;
//   - MakePWIonIonTerm(ctx, loc): the Ewald ion-ion of the Zion cores.
// Factories are allowed to look ugly (CLAUDE.md): the constructors may not.
export module qchem.Hamiltonian.Internal.PWTermFactories;
import std.compat;
export import qchem.Hamiltonian.Types;                  // XCRoute, VxcFit, SpinGroup
export import qchem.Hamiltonian.Factory;                // st_t, cbs_t, CoulombFitSlot, XCQuadrature
export import qchem.Hamiltonian.Internal.Hamiltonian;   // cTerm: what every factory returns
export import qchem.Hamiltonian.Internal.TermFactories; // XCChoice: the XC axis's one-of-two choice (shared with the molecular factories)
import qchem.Hamiltonian.Internal.ExFunctional;          // OrDefaultLDA: the LDA parts
import qchem.ChargeDensity.DensitySampler;              // LatticeSummedSet: the periodic A1 Vxc fit's real Gamma set
import qchem.Mesh.Maker;                                // MeshParams, MeshMaker, SymmetrySource
import qchem.Pseudopotential.LocalPotential;
import qchem.Pseudopotential.SeparablePotential;

export namespace qchem::Hamiltonian
{
//! \brief WHAT EVERY PLANE-WAVE TERM FACTORY READS: the structure, the composite plane-wave (or GPW) basis, the run's fixed electron count,
//! and the point's mesh maker + symmetry source with the stated XC mesh recipe.  It holds REFERENCES: it lives for one constructor call,
//! inside which the caller's objects are alive.  Unlike \c MolecularTermContext it builds nothing: the solid has one mesh client (the XC
//! term), so the quadrature is that factory's own business.
class PWTermContext
{
public:
    //! \a numElectrons: the run's FIXED valence count (the facade's resolved Nelec), what the local PP's G = 0 alignment and the Hartree
    //! charge diagnostic read; \a quadratureMesh: the stated XC GRID (\c UnitCellKind::Uniform = the fit basis's raster).
    PWTermContext(const st_t& st, const cbs_t* bs, double numElectrons, const qcMesh::MeshMaker& meshMaker, const qcMesh::SymmetrySource& symmetry,
                  const qcMesh::MeshParams& quadratureMesh)
        : itsSt(st), itsBs(bs), itsNumElectrons(numElectrons), itsMeshMaker(meshMaker), itsSymmetry(symmetry), itsQuadratureMesh(quadratureMesh) {}
    const st_t&                   St            () const [[clang::lifetimebound]] {return itsSt;}
    const cbs_t*                  Basis         () const {return itsBs;}
    double                        NumElectrons  () const {return itsNumElectrons;}
    const qcMesh::MeshMaker&      MeshMaker     () const [[clang::lifetimebound]] {return itsMeshMaker;}
    const qcMesh::SymmetrySource& Symmetry      () const [[clang::lifetimebound]] {return itsSymmetry;}
    const qcMesh::MeshParams&     QuadratureMesh() const [[clang::lifetimebound]] {return itsQuadratureMesh;}
private:
    const st_t&                   itsSt;
    const cbs_t*                  itsBs;
    double                        itsNumElectrons;
    const qcMesh::MeshMaker&      itsMeshMaker;
    const qcMesh::SymmetrySource& itsSymmetry;
    const qcMesh::MeshParams&     itsQuadratureMesh;
};

//! \brief THE PSEUDIZED ELECTRON-ION TERMS: the local PP's RANGE SPLIT as two terms (\c Ven_PP_Short, \c Ven_PP_Long: the term list states
//! the physics, no term re-asks the model at run time) and, when \a nl is given, the KB projectors (\c Ven_PP_NonLocal).  \a loc is
//! required (the ion-ion reads its Zion too); \a nl null = a local-only PP.  The models must outlive the Hamiltonian.
//! \a raster: the run's density fit, which the long-range local PP samples on (GridOwnershipDesign S4c step 2; a plane-wave basis ignores it).
std::vector<cTerm> MakePWPPTerms(const PWTermContext& ctx, const Pseudopotential::LocalPotential& loc, const Pseudopotential::SeparablePotential* nl,
                                 std::shared_ptr<const BasisSet::cFIT_CD_ABS> raster);
//! \brief THE HARTREE TERM: the first-order fitted \c Vee_Fit on the plane-wave density fitter (V-ONE-OF-N 3b).  Its fit basis is the
//! run's ONE Coulomb fit (S2b), built from the basis's own factory on the first ask and read from \a coulombFit on every later one.
cTerm MakePWCoulombTerm(const PWTermContext& ctx, const CoulombFitSlot<dcmplx>& coulombFit);
//! \brief THE XC TERM and the nonlinear mesh it is a client of (V-NONLINEAR-MESH): the record carries both, and \c Add holds the mesh
//! before the term.  The ONE selection site of the solid XC route (it announces itself on the console): \a route's fit on the context's
//! XC grid, the δ / Becke-ball / periodic-A1 quadrature built here or \a given (checked against this call's inputs), the rho axis's
//! refusals, then the LDA sampler or a GGA's gradient sampler.  \a xc: LDA parts (empty = Dirac + VWN5) or a GGA; a hybrid THROWS (there
//! is no periodic exact exchange).  \a vxcAux: the periodic A1 set (\c VxcFit::Auxiliary only).
cTerm MakePWXCTerm(const PWTermContext& ctx, const XCChoice& xc, const XCRoute& route, ChargeDensity::LatticeSummedSet vxcAux,
                   std::shared_ptr<const XCQuadrature> given, SpinGroup g);
//! THE ION-ION EWALD SUM of the Zion cores (Zion from the PP, not the atoms' Z), priced in its own bucket: a real lattice computation.
cTerm MakePWIonIonTerm(const PWTermContext& ctx, const Pseudopotential::LocalPotential& loc);
//! The solid door's default LDA when it is handed no parts: Dirac exchange (alpha 2/3) + VWN5 correlation; \a xc itself otherwise.
std::vector<std::shared_ptr<ExFunctional>> OrDefaultLDA(std::vector<std::shared_ptr<ExFunctional>> xc);
}
