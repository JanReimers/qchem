// File: BasisSet/Gaussian/Lattice/Imp/GPW_IBS.C  GPW_IBS implementation (ctors + identity).
module;
#include <cassert>

module qchem.BasisSet.Gaussian.Lattice.GPW_IBS;
import std.compat;
import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;   // GeometryPullback (the PP pullbacks' gradient + virial)
import qchem.BasisSet.Lattice_IBS;          // Lattice::ToScalar (the Step-3 exact TRIM narrow; identity for dcmplx)
import qchem.Symmetry.Factory;              // BlochFactory (the convenience ctor + the k=0 fit-basis irrep)
import qchem.Symmetry.Lattice_3D.BlochQN;   // Symmetry::Lattice_3D::Getk (pry k out of the abstract Bloch irrep)
import qchem.Symmetry.Lattice_3D.BlochOperationRep; // BuildBlochOperationRep (OrbitalImage, KAxisPlan P4)
import qchem.Symmetry.Lattice_3D.SpaceGroup; // DirectOp {W|τ} (the ctor's IBZ raster ops param type)
                                            // (qcMolecule_BS is BasisSet-family, so it may peek at qcBasisSet Internal)
import qchem.BasisSet.PlaneWave.Evaluators;  // PlaneWave::PW_Grid_Evaluator (the fit basis IS-A one; cross-cast target)
import qchem.BasisSet.PlaneWave.PlaneWaveFit_IBS;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem::BasisSet::Gaussian
{

template <class T> tGPW_IBS<T>::tGPW_IBS(const std::shared_ptr<BasisCache>& cache, const UnitCell& cell, std::shared_ptr<const qcMesh::MeshMaker> meshMaker, const sym_t& irrep,
                 std::shared_ptr<const Real_BS> mol, std::shared_ptr<const GpwRasterLadder> ladder,
                 std::shared_ptr<const LatticeScreener> screener, std::shared_ptr<const StreamFold> streamFold, CellImages images,
                 std::shared_ptr<const Symmetry::StarGroup> group, const GPWTolerances& tol, std::shared_ptr<const GPW_OrbitalCore> core,
                 std::shared_ptr<LocalPPLongStore> longStore)
    : ::qchem::BasisSet::IrrepBasisSetImp<T>(irrep, cache)
    // irrep IS k; IsReal() = the exact TRIM fact (doc/RealComplexPlan.md Step 1); group = what the evaluator's T1 {G} fold asks
    , GPW_Evaluator(std::move(mol), cell, std::move(meshMaker), std::move(ladder), Symmetry::Lattice_3D::Getk(irrep), irrep->IsReal(),
                    images==CellImages::HomeCellOnly, std::move(group), tol, std::move(screener), std::move(streamFold), std::move(core))
    , itsLongStore(std::move(longStore))
{}

// A bare block: its own ladder from the same builder the factory uses, the default screener, then the primary constructor.
template <class T> tGPW_IBS<T>::tGPW_IBS(const std::shared_ptr<BasisCache>& cache, const UnitCell& cell, std::shared_ptr<const qcMesh::MeshMaker> meshMaker, const sym_t& irrep,
                 std::shared_ptr<const Real_BS> mol, std::shared_ptr<qcMesh::RasterGridRegistry> grids, double densityEcut, CellImages images,
                 double cutoffFactor, double ladderFactor, RasterFields rasterFields, const GPWTolerances& tol)
    : tGPW_IBS(cache, cell, std::move(meshMaker), irrep, mol,
              MakeRasterLadder(cell, *mol, {.densityEcut=densityEcut, .cutoffFactor=cutoffFactor, .ladderFactor=ladderFactor,
                                            .rasterFields=rasterFields, .tol=tol}, std::move(grids)),
              MakeLatticeScreener(true, tol.densityEps), nullptr, images, {}, tol)
{}

// Convenience: build the Bloch irrep from BZ-grid indices and delegate to the bare-block constructor.
template <class T> tGPW_IBS<T>::tGPW_IBS(const std::shared_ptr<BasisCache>& cache, const UnitCell& cell, std::shared_ptr<const qcMesh::MeshMaker> meshMaker, const ivec3_t& N, const ivec3_t& kIndex,
                 std::shared_ptr<const Real_BS> mol, std::shared_ptr<qcMesh::RasterGridRegistry> grids, double densityEcut, CellImages images,
                 double cutoffFactor, double ladderFactor, RasterFields rasterFields, const GPWTolerances& tol)
    : tGPW_IBS(cache, cell, std::move(meshMaker), Symmetry::BlochFactory(N,kIndex), std::move(mol), std::move(grids), densityEcut, images, cutoffFactor, ladderFactor, rasterFields, tol)
{}

template <class T> mat_t<T> tGPW_IBS<T>::MakeRepMatrix(const Symmetry::SymOp& g) const
{
    const rvec3_t k =Symmetry::Lattice_3D::Getk(this->GetSymmetry());
    const rvec3_t d =Symmetry::Lattice_3D::ImageOfK(g, k)-k;
    if (std::fabs(d.x-std::round(d.x))+std::fabs(d.y-std::round(d.y))+std::fabs(d.z-std::round(d.z))>1e-10)
        throw std::logic_error("tGPW_IBS::MakeRepMatrix: the op maps k onto another k -- it is not in this block's little group");
    // M in the block's OWN functions: its LMultiplets and its Bloch phases in the form they were built with (exact ±1 at a TRIM k,
    // the irrep's exact fact) -- so a real TRIM block's M is real, and the project's ONE exact narrow takes it to T.
    try
    {
        return Lattice::ToScalar<T>(Symmetry::Lattice_3D::BuildBlochOperationRep(GetAoLMultiplets(), GPW_Evaluator::Cell().GetCellMatrix(),
                                                                                  g, k, 1e-6, this->IsReal()));
    }
    catch (const std::runtime_error& e) {throw std::logic_error(std::string("tGPW_IBS::MakeRepMatrix: ")+e.what());}
}

template <class T> mat_t<dcmplx> tGPW_IBS<T>::OrbitalImage(const Symmetry::SymOp& g) const
{
    return Symmetry::Lattice_3D::BuildBlochOperationRep(GetAoLMultiplets(), GPW_Evaluator::Cell().GetCellMatrix(), g,
                                                        Symmetry::Lattice_3D::Getk(this->GetSymmetry()));
}

// THE DFT FIT BASES -- the {G} sets the density (CD) and the XC potential (Vxc) are represented / quadratured on.
// There is exactly ONE density FFT grid in GPW: GPW_Evaluator::DensityGrid() (== itsFFT_R_G_Grids), the {r}<->{G}
// FFT pair whose cutoff is densityEcut = cutoffFactor*alpha_max (the ctor's DENSITY-scale policy: cutoffFactor is
// sized to resolve the orbital PRODUCT exp(-2*alpha_max r^2), NOT a single orbital -- GPW orbitals are analytic
// Gaussians with no grid at all).  Both fit bases are built over that one grid:
//
//   CD  fit basis {G}_rho  (density representation): the density rho = Sum D_ij chi_i chi_j is expanded here, so
//        {G}_rho must resolve the product 2*alpha_max -- which IS what cutoffFactor calibrates.  {G}_rho =
//        DensityGrid().  (Under-resolving it aliases rho into large spurious negative lobes -> the XC collapse,
//        doc/GPWPlan §0e step 2: F needed ~8*alpha_max for negCharge -9 e -> -0.03 e.)
//   Vxc fit basis {G}_vxc  (XC quadrature): v_xc(rho) is sampled here.  {G}_vxc = relCutoff * {G}_rho, since the
//        nonlinearity rho^{4/3} carries more bandwidth than rho.  LDA: relCutoff == 1 (mild) -> {G}_vxc =
//        {G}_rho = DensityGrid().  A GGA (grad rho) sets relCutoff > 1 -> a denser Vxc grid; GUARDED (assert)
//        until that path is wired.
//
// So a reader sees BOTH bases here, and for LDA both are the one density grid.  (History: a temporary
// GPW_CDFIT_SCALE knob that forked a SECOND, denser grid is RETIRED -- resolving the product is cutoffFactor's
// job, one grid.  doc/GPWPlan §0e step 2.)
// A STATED FFT raster (S4a, FitRecipe_*::raster.statedFFT) is refused: a GPW fit's raster is its LADDER's answer, sized from the accuracy
// target or the stated densityEcut, so a stated division count has nothing to state.  A refusal, never ignored.
static void RefuseStatedRaster(const qcMesh::RasterRecipe& raster, const char* who)
{
    if (raster.statedFFT)
        throw std::invalid_argument(std::string("tGPW_IBS::")+who+": a stated FFT raster ("+std::to_string(raster.statedFFT->x)+"x"
                                    +std::to_string(raster.statedFFT->y)+"x"+std::to_string(raster.statedFFT->z)+") is plane-wave only: a GPW "
                                    "fit's raster is its ladder's.  To fix: leave basis.fftGrid unstated on a Gaussian basis, and state "
                                    "solid.densityEcut to size the GPW density raster");
}

template <class T> cFIT_CD_ABS* tGPW_IBS<T>::CreateCDFitBasisSet(const Structure*, const FitRecipe_CD& recipe) const
{
    RefuseStatedRaster(recipe.raster, "CreateCDFitBasisSet");
    // {G}_rho = DensityGrid() (cutoffFactor*alpha_max, resolving the density product); no relCutoff on the CD grid.
    return new PlaneWave::PlaneWaveFit_IBS(std::make_shared<BasisCache>(),   // a fit basis gets its OWN cache from its factory (S3a)
                                GPW_Evaluator::DensityGrid(), Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0)), "densityFit");
}
template <class T> cFIT_SF_ABS* tGPW_IBS<T>::CreateVxcFitBasisSet(const Structure*, const FitRecipe_Vxc& recipe) const
{
    // A BLOCK builds only its OWN fitted representation -- here the plane-wave {G} one.  Choosing BETWEEN
    // representations (delta vs fitted) is the WHOLE-SET factory's job, one level up in tBasisSet, since
    // the delta basis is a property of the run's quadrature and not of any one Bloch block.
    // {G}_vxc = relCutoff * {G}_rho.  LDA relCutoff==1 => == DensityGrid(); a GGA's denser grid is not wired yet.
    // INTERNAL invariant, not a user choice (checked 2026-11-22): no functional returns GridCutoffFactor() > 1 (the base answers 1, a
    // composite the max of its parts; the GGAs answer 1 too, and the raster GGA (lane S 2026-12-09) runs on this same density raster, as CP2K
    // does without xc_smooth), so no deck or facade reaches this G-grid factory with a factor above 1.  A functional that raises it must
    // wire the denser grid here first.  A REFUSAL, not an assert (GridOwnershipDesign S1, 2026-12-21): the factor arrives in the caller's
    // recipe, and an assert is dead in Release, where a factor above 1 would be silently ignored.
    RefuseStatedRaster(recipe.raster, "CreateVxcFitBasisSet");
    if (recipe.raster.cover>1.0)
        throw std::invalid_argument("tGPW_IBS::CreateVxcFitBasisSet: a GPW Vxc fit is the density ball, and a raster cover of "
                                    +std::to_string(recipe.raster.cover)+" (a denser Vxc grid, relCutoff > 1) is not wired; state 1");
    // The SAME basis as CreateCDFitBasisSet's (same {G} ball, same BasisSetID): since 2026-11-09 it stores no crystal ops -- the
    // run's group star-averages the raster through G_RasterStarField -- so the two instances are identical.
    // ROLE = "vxcFitGrid", NOT "xcQuadrature" (2026-08-20).  This object is the PLANE-WAVE Vxc fit grid;
    // whether it is the run's XC QUADRATURE is the Hamiltonian's route decision, which a basis factory
    // cannot see.  It used to announce itself as "xcQuadrature" unconditionally, so a Becke run printed
    // `grids.xcQuadrature kind Becke` from the route and then `grids.xcQuadrature kind Uniform` from here
    // -- the same report key answering the reader's question two different ways on one run.  The route now
    // owns that key exclusively (Hamiltonians.C, both branches).
    return new PlaneWave::PlaneWaveFit_IBS(std::make_shared<BasisCache>(),
                                GPW_Evaluator::DensityGrid(), Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0)), "vxcFitGrid");
}

// The species-field integral service: UNCACHED builds (doc/IntegralCacheOwnershipPlan.md S4).  Both matrices are STATIC across
// an SCF, and the PP terms that call them (Ven_PP_Short / _Long / _NonLocal, PP_Local / PP_NonLocal) hold the one copy in their
// static per-block cache; the structure they depend on is the term's, not the basis's.  (These were Makes that CACHED, in the
// process-wide string-keyed cache: CLAUDE.md, Get caches and Make computes.)
//
// The RANGE picks the route (doc/GPWPlan.md 0e-PP): the LONG (softened-Coulomb) matrix rides the smooth density-grid integrate-back
// (MakeLocalPPLong -- no sharp-field sweep); the SHORT matrix is the ANALYTIC 3-centre Gaussian lattice sum (LatticeSum1E::
// MakeLocalGaussian, no grid; step (b), 2026-07-22 -- safe to wire ONLY because step (a) first made the grid LONG standalone-exact,
// the absolute kappa rule with e^{-kappa/2} pair tails: the old grid short's ~0.5 Ha band-limit error used to CANCEL the grid long's,
// so exact-short + sloppy-long missed the gate.  Cross-validated by GPW.LocalPPKappaSelfConverged; the grid sweep remains the
// fallback inside MakeLocalPPShort for a field without the closed-Gaussian face).  Full is the plain sweep over the whole field.
// A basis rebuilt on new rasters rebuilds its SHORT block too; the R-resolved lattice series under it is memoised on the molecular
// basis's evaluator, which the rebuilt GPW basis shares, so a rebuild costs the per-k phase sum.
template <class T> hmat_t<T> tGPW_IBS<T>::MakeSpeciesFieldMatrix(const Structure* cl, const SpeciesRadialField& f, FieldRange rng) const
{
    switch (rng)
    {
    case FieldRange::Long:  return Lattice::ToScalar<T>(GPW_Evaluator::MakeLocalPPLong (cl, f, itsLongStore.get(), itsLongStore ? StoreLabel() : std::string()));
    case FieldRange::Short: return Lattice::ToScalar<T>(GPW_Evaluator::MakeLocalPPShort(cl, f));
    default:                return Lattice::ToScalar<T>(GPW_Evaluator::MakeLocalPP     (cl, f));
    }
}

template <class T> std::shared_ptr<const GPW_OrbitalCore::Channels> tGPW_IBS<T>::KBChannels(const Structure* cl, const SpeciesProjectorSet_R& sep) const
{
    if (const auto* gsep=dynamic_cast<const SpeciesProjectorSet_Gaussian*>(&sep)) return GPW_Evaluator::Core().KBChannels(cl, sep, *gsep);   // shared, no copy
    return std::make_shared<const GPW_OrbitalCore::Channels>(GPW_Evaluator::MakeSeparablePPByL(cl, sep));          // the mesh fallback
}

template <class T> std::string tGPW_IBS<T>::StoreLabel() const
{
    std::ostringstream label;
    label<<this->GetSymmetry().SequenceIndex()<<"|"<<this->GetSymmetry();
    return label.str();
}

template <class T> hmat_t<T> tGPW_IBS<T>::MakeProjectorMatrix(const Structure* cl, const SpeciesProjectorSet& nl) const
{
    auto* sepR=dynamic_cast<const SpeciesProjectorSet_R*>(&nl);
    if (!sepR) throw std::invalid_argument("GPW MakeProjectorMatrix: the projector set must provide the real-space radial face (SpeciesProjectorSet_R)");
    // The lumped matrix == the exact sum of the per-channel decomposition (GPW_Evaluator::MakeSeparablePP's one assembly, two faces).
    chmat_t H=blazem::zeroH<dcmplx>(this->GetNumFunctions());
    for (const auto& [l,m] : *KBChannels(cl, *sepR)) H+=m;
    return Lattice::ToScalar<T>(H);
}

namespace
{
//! A block's Hermitian D as the evaluator's complex adjoint (a real TRIM block's widened: its Bloch sums are real).
template <class T> chmat_t WidenD(const hmat_t<T>& D)
{
    if constexpr (std::is_same_v<T,dcmplx>) return D;
    else { chmat_t c(D.rows()); for (size_t i=0;i<D.rows();i++) for (size_t j=i;j<D.rows();j++) c(i,j)=dcmplx(D(i,j),0.0); return c; }
}
//! A block's weight G as the evaluator's complex one (a real TRIM block's widened, as \c WidenD).
template <class T> mat_t<dcmplx> WidenG(const mat_t<T>& G)
{
    if constexpr (std::is_same_v<T,dcmplx>) return G;
    else { mat_t<dcmplx> c(G.rows(), G.columns()); for (size_t i=0;i<G.rows();i++) for (size_t j=0;j<G.columns();j++) c(i,j)=dcmplx(G(i,j),0.0); return c; }
}
template <class V> Outcome<V,AD::NoGradient> Part(const Outcome<Gaussian::LatticeSum1E::GeometryPullback,AD::NoGradient>& r, V Gaussian::LatticeSum1E::GeometryPullback::* m)
{
    if (!r) return Outcome<V,AD::NoGradient>::Fail(r.Error());
    return Outcome<V,AD::NoGradient>::Ok((*r).*m);
}
} //anon

template <class T> Outcome<rvec3vec_t,AD::NoGradient> tGPW_IBS<T>::MakeSpeciesFieldPullback(const Structure* cl, const SpeciesRadialField& f, FieldRange r,
                                                                                         const PairWeights& w) const
{return Part(GPW_Evaluator::LocalPPPullback(cl, f, r, w), &Gaussian::LatticeSum1E::GeometryPullback::gradient);}
template <class T> Outcome<rvec3vec_t,AD::NoGradient> tGPW_IBS<T>::MakeProjectorPullback(const Structure* cl, const SpeciesProjectorSet& ps, const hmat_t<T>& D) const
{return Part(GPW_Evaluator::SeparablePPPullback(cl, ps, WidenD<T>(D)), &Gaussian::LatticeSum1E::GeometryPullback::gradient);}
template <class T> Outcome<rmat3d_t,AD::NoGradient> tGPW_IBS<T>::MakeSpeciesFieldVirial(const Structure* cl, const SpeciesRadialField& f, FieldRange r,
                                                                                     const PairWeights& w) const
{return Part(GPW_Evaluator::LocalPPPullback(cl, f, r, w, /*virial*/true), &Gaussian::LatticeSum1E::GeometryPullback::virial);}
template <class T> Outcome<rmat3d_t,AD::NoGradient> tGPW_IBS<T>::MakeProjectorVirial(const Structure* cl, const SpeciesProjectorSet& ps, const hmat_t<T>& D) const
{return Part(GPW_Evaluator::SeparablePPPullback(cl, ps, WidenD<T>(D)), &Gaussian::LatticeSum1E::GeometryPullback::virial);}

template <class T> Outcome<typename CentreAdjoint<T>::Result,AD::NoGradient>
tGPW_IBS<T>::Adjoint(const rvec3vec_t& pts, const rvec_t& c, const hmat_t<T>& D, const Structure* st) const
{
    using R=Outcome<typename CentreAdjoint<T>::Result,AD::NoGradient>;
    if (!GPW_Evaluator::CanOneElectronPullback()) return R::Fail({"a home-only (molecule in a box) GPW block gives no point-set pullback"});
    const auto p=GPW_Evaluator::PointSetPullback(pts, c, WidenD<T>(D), st);
    return R::Ok({p.gradient, p.moment, p.perPoint});
}
template <class T> Outcome<typename CentreAdjoint<T>::Result,AD::NoGradient>
tGPW_IBS<T>::AdjointGGA(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b, const hmat_t<T>& D, const Structure* st) const
{
    using R=Outcome<typename CentreAdjoint<T>::Result,AD::NoGradient>;
    if (!GPW_Evaluator::CanOneElectronPullback()) return R::Fail({"a home-only (molecule in a box) GPW block gives no point-set pullback"});
    const auto p=GPW_Evaluator::PointSetPullbackGGA(pts, c, b, WidenD<T>(D), st);
    return R::Ok({p.gradient, p.moment, p.perPoint});
}
// The irrep fold's members as the lattice engine's own fold list: each member's Bloch phases off its fold transform (one-of-N, Bloch here).
static std::vector<KFoldTerm> BlochTerms(const std::vector<IrrepFoldTerm>& terms)
{
    std::vector<KFoldTerm> k; k.reserve(terms.size());
    for (const IrrepFoldTerm& t : terms)
    {
        if (!t.member) throw std::logic_error("tGPW_IBS::AdjointFolded: a fold term without its member");
        k.push_back({&t.member->FoldTransform().Bloch(), t.D});
    }
    return k;
}
template <class T> Outcome<typename CentreAdjoint<T>::Result,AD::NoGradient>
tGPW_IBS<T>::AdjointFolded(const rvec3vec_t& pts, const rvec_t& c, const std::vector<IrrepFoldTerm>& terms, const Structure* st) const
{
    using R=Outcome<typename CentreAdjoint<T>::Result,AD::NoGradient>;
    if (!GPW_Evaluator::CanOneElectronPullback()) return R::Fail({"a home-only (molecule in a box) GPW block gives no point-set pullback"});
    const auto p=GPW_Evaluator::PointSetPullbackFolded(pts, c, BlochTerms(terms), st);
    return R::Ok({p.gradient, p.moment, p.perPoint});
}
template <class T> Outcome<typename CentreAdjoint<T>::Result,AD::NoGradient>
tGPW_IBS<T>::AdjointGGAFolded(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b, const std::vector<IrrepFoldTerm>& terms,
                                           const Structure* st) const
{
    using R=Outcome<typename CentreAdjoint<T>::Result,AD::NoGradient>;
    if (!GPW_Evaluator::CanOneElectronPullback()) return R::Fail({"a home-only (molecule in a box) GPW block gives no point-set pullback"});
    const auto p=GPW_Evaluator::PointSetPullbackGGAFolded(pts, c, b, BlochTerms(terms), st);
    return R::Ok({p.gradient, p.moment, p.perPoint});
}

template <class T> std::map<int,hmat_t<T>> tGPW_IBS<T>::MakeProjectorMatrixByL(const Structure* cl, const SpeciesProjectorSet& nl) const
{
    // Diagnostic face (doc/SphericalLatticePlan.md I0): built on demand, uncached like its siblings -- its consumer
    // (the Ven_PP_NonLocal per-l energy print) caches the result term-side for the run's lifetime.
    auto* sepR=&RequireFace<SpeciesProjectorSet_R>(nl, "GPW MakeProjectorMatrixByL", "the projector set",
                                                    "state a pseudopotential with a real-space projector form (HGH/GTH)");
    std::map<int,hmat_t<T>> out;
    for (const auto& [l,m] : *KBChannels(cl, *sepR)) out.emplace(l, Lattice::ToScalar<T>(m));
    return out;
}

template <class T> Outcome<rvec3vec_t,AD::NoGradient> tGPW_IBS<T>::MakeAtomCentredOverlapPullback(const Structure* cl, const AtomCentredSet& set,
                                                                                                const std::vector<size_t>& centreAtom, const mat_t<T>& G) const
{return Part(GPW_Evaluator::AtomCentredOverlapPullback(cl, set, centreAtom, WidenG<T>(G)), &Gaussian::LatticeSum1E::GeometryPullback::gradient);}
template <class T> Outcome<rmat3d_t,AD::NoGradient> tGPW_IBS<T>::MakeAtomCentredOverlapVirial(const Structure* cl, const AtomCentredSet& set,
                                                                                              const std::vector<size_t>& centreAtom, const mat_t<T>& G) const
{return Part(GPW_Evaluator::AtomCentredOverlapPullback(cl, set, centreAtom, WidenG<T>(G)), &Gaussian::LatticeSum1E::GeometryPullback::virial);}

template <class T> mat_t<T> tGPW_IBS<T>::MakeAtomCentredOverlap(const AtomCentredSet& set) const
{
    const auto* g=dynamic_cast<const AtomCentredSet_Gaussian*>(&set);
    if (!g) throw std::invalid_argument("GPW MakeAtomCentredOverlap: the set must carry the closed-Gaussian face (AtomCentredSet_Gaussian)");
    return Lattice::ToScalar<T>(GPW_Evaluator::MakeAtomCentredOverlap(*g));
}
template <class T> hmat_t<T> tGPW_IBS<T>::MakeSetOverlap(const AtomCentredSet& set) const
{
    const auto* g=dynamic_cast<const AtomCentredSet_Gaussian*>(&set);
    if (!g) throw std::invalid_argument("GPW MakeSetOverlap: the set must carry the closed-Gaussian face (AtomCentredSet_Gaussian)");
    return Lattice::ToScalar<T>(GPW_Evaluator::MakeSetOverlap(*g));
}

// The DFT 3-centre tables over the REQUESTED fit basis's grid (doc/GPWPlan §0e).  The fit basis \a c that the
// Hartree/XC term hands us is the one CreateCD/VxcFitBasisSet produced -- a PlaneWave::PlaneWaveFit_IBS, which IS-A
// PlaneWave::PW_Grid_Evaluator carrying the density-fit {G}/grid policy.  Cross-cast to that grid and build the tensor on
// it, so we RETURN THE REQUESTED TABLE rather than overriding the caller's fit-grid choice with the block's own
// (the shared Lattice::Orbital_DFT_IBS mixin dropped \a c).  Bit-identical while the factory wraps DensityGrid();
// the seam is what lets the fit grid diverge (the deferred GGA Vxc densification) without touching these.
template <class T> PairProjection<dcmplx> tGPW_IBS<T>::MakeRepulsion3C(const cFIT_CD_ABS& c) const
{
    const auto& grid = RequireFace<PlaneWave::PW_Grid_Evaluator>(c, "GPW_IBS (an integral against a fit basis)", "the fit basis (a plane-wave grid)");   // throws bad_cast on a non-grid fit basis (loud)
    PairProjection<dcmplx> g=GPW_Evaluator::Repulsion3CTensor(std::make_shared<const PlaneWave::PW_Grid_Evaluator>(grid));
    g.fold=this;   // my own fold record beside the folded closures (V-ONE-FOLD (i)): the k-fold groups and phases through it
    return g;
}
template <class T> PairProjection<dcmplx> tGPW_IBS<T>::MakeOverlap3C(const cFIT_SF_ABS& c) const
{
    const auto& grid = RequireFace<PlaneWave::PW_Grid_Evaluator>(c, "GPW_IBS (an integral against a fit basis)", "the fit basis (a plane-wave grid)");
    PairProjection<dcmplx> g=GPW_Evaluator::Overlap3CTensor(std::make_shared<const PlaneWave::PW_Grid_Evaluator>(grid));
    g.fold=this;   // as MakeRepulsion3C
    return g;
}

// THE TRANSITION PAIR (B2): the fit basis IS-A grid evaluator (the MakeRepulsion3C cast), and its content ID keys
// the evaluator's cached ladder.  Every method checks the bra first -- a pair over two AO sets would collocate
// silently wrong (finding 6).
template <class T> void tGPW_IBS<T>::CheckTransitionPair(const Transition_DFT_IBS& bra, size_t rows, size_t cols) const
{
    if (bra.TransitionBasisID()!=TransitionBasisID())
        throw std::invalid_argument("GPW_IBS: a transition pair over two DIFFERENT AO sets (bra "+bra.TransitionBasisID()
                                    +", ket "+TransitionBasisID()+") -- both must be Bloch sums of ONE molecular block "
                                    "(doc/LinearResponsePlan.md §3d finding 6; a per-k ortho drop does this, pin 22)");
    const size_t n=this->GetNumFunctions();
    if (rows!=n || cols!=n) throw std::invalid_argument("GPW_IBS: the transition δD is not bra x ket");
}
template <class T> ΔGq_Map tGPW_IBS<T>::TransitionRepulsion(const cFIT_CD_ABS& c, const Transition_DFT_IBS& bra,
                                                            const mat_t<dcmplx>& dD, const rvec3_t& q) const
{
    CheckTransitionPair(bra, dD.rows(), dD.columns());
    const auto& grid=RequireFace<PlaneWave::PW_Grid_Evaluator>(c, "GPW_IBS (an integral against a fit basis)", "the fit basis (a plane-wave grid)");   // as MakeRepulsion3C (throws: loud)
    return GPW_Evaluator::TransitionRepulsionField("R|"+c.BasisSetID(), grid, dD, q);
}
template <class T> mat_t<dcmplx> tGPW_IBS<T>::TransitionPotential(const cFIT_CD_ABS& c, const Transition_DFT_IBS& bra,
                                                                  const ΔGq_Map& V) const
{
    CheckTransitionPair(bra, this->GetNumFunctions(), this->GetNumFunctions());
    const auto& grid=RequireFace<PlaneWave::PW_Grid_Evaluator>(c, "GPW_IBS (an integral against a fit basis)", "the fit basis (a plane-wave grid)");
    return GPW_Evaluator::TransitionPotentialField("R|"+c.BasisSetID(), grid, V);
}
template <class T> cvec_t tGPW_IBS<T>::TransitionOnGrid(const cFIT_SF_ABS& c, const Transition_DFT_IBS& bra,
                                                        const mat_t<dcmplx>& dD, const rvec3_t& q) const
{
    CheckTransitionPair(bra, dD.rows(), dD.columns());
    const auto& grid=RequireFace<PlaneWave::PW_Grid_Evaluator>(c, "GPW_IBS (an integral against a fit basis)", "the fit basis (a plane-wave grid)");
    return GPW_Evaluator::TransitionRawField("O|"+c.BasisSetID(), grid, dD, q);
}
template <class T> mat_t<dcmplx> tGPW_IBS<T>::TransitionGridAdjoint(const cFIT_SF_ABS& c, const Transition_DFT_IBS& bra,
                                                                    const cvec_t& v, const rvec3_t& q) const
{
    CheckTransitionPair(bra, this->GetNumFunctions(), this->GetNumFunctions());
    const auto& grid=RequireFace<PlaneWave::PW_Grid_Evaluator>(c, "GPW_IBS (an integral against a fit basis)", "the fit basis (a plane-wave grid)");
    return GPW_Evaluator::TransitionRawAdjoint("O|"+c.BasisSetID(), grid, v, q);
}

template <class T> std::string tGPW_IBS<T>::BasisSetID() const
{
    return Name()+GPW_Evaluator::IDFragment();   // Name + "|mol=..|k=..|cell=..|dEcut=.."
}

template <class T> std::ostream& tGPW_IBS<T>::Write(std::ostream& os) const
{
    return os << Name() << " IBS: " << this->GetNumFunctions() << " periodic Gaussians, " << this->GetSymmetry();
}

template <class T> std::array<FoldParentRows,3> tGPW_IBS<T>::ParentRows(const rvec3vec_t& pts, bool gradient) const
{
    if (!GPW_Evaluator::CanMakePointImages())
        throw std::logic_error("tGPW_IBS::ParentRows: a block with no lattice images (molecule-in-a-box) has no k-independent parent to fold from");
    std::array<FoldParentRows,3> r;
    if (!gradient) {r[0]=FoldParentRows::Images(GPW_Evaluator::MakePointImages(pts)); return r;}
    std::array<PointImages,3> g=GPW_Evaluator::MakePointGradientImages(pts);
    for (size_t a=0; a<3; a++) r[a]=FoldParentRows::Images(std::move(g[a]));
    return r;
}
template <class T> mat_t<T> tGPW_IBS<T>::FromParent(const FoldParentRows& parent) const
{
    const PointImages& im=parent.ImageRows();
    if (im.NumFunctions()!=this->GetNumFunctions())
        throw std::logic_error("tGPW_IBS::FromParent: an image record of "+std::to_string(im.NumFunctions())+" functions for a block of "
                               +std::to_string(this->GetNumFunctions()));
    mat_t<dcmplx> B=im.Bloch(GPW_Evaluator::ImagePhases(im), 0, im.NumPoints());
    if constexpr (std::is_same_v<T,dcmplx>) return B;
    else
    {
        mat_t<double> R(B.rows(), B.columns());
        for (size_t g=0; g<B.rows(); g++) for (size_t i=0; i<B.columns(); i++) R(g,i)=std::real(B(g,i));
        return R;
    }
}

template class tGPW_IBS<double>;   // the REAL TRIM block (Step 3; narrowed 1E/PP, complex fit side)
template class tGPW_IBS<dcmplx>;   // the general-k block (== the GPW_IBS alias, unchanged behaviour)

} //namespace
