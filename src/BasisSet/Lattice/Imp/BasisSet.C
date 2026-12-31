// File: BasisSet/Lattice/Imp/BasisSet.C  Plane-wave basis-set container + factory implementation.
module;
#include <cassert>
module qchem.BasisSet.Lattice.BasisSet;
import std.compat;
import qchem.BasisSet.Internal.BasisSetImp;   // BasisSetImp<dcmplx> (the generic list-of-IBS container)
import qchem.BasisSet.Internal.BasisSet_DFTImp; // the DFT face's common part (V-DFT-BASISSET)
import qchem.BasisSet.PlaneWave.PlaneWave_IBS; // PlaneWave::PlaneWave_IBS: PW_BasisSet's per-k block (an implementation detail, NOT re-exported: V-RUNOPTIONS-BLAST (b))
import qchem.BasisSet.Gaussian.Lattice.GPW_IBS;     // Gaussian::GPW_IBS (the periodic-Gaussian block GPW_BasisSet owns)
import qchem.BasisSet.Gaussian.Lattice.GPW_Evaluator;   // GPW_Evaluator::Core (the point's blocks' KB census, S4c step 4)
import qchem.BasisSet.Gaussian.Lattice.GpwRasterFit; // MakeGpwDensityFit / MakeGpwVxcFit: the run's fits carry the point's ladder (S4c)
import qchem.BasisSet.Orbital_1E_IBS;         // Real_OIBS (the molecular orbital block -- the stream-fold cross-cast)
import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;  // StreamFoldable::MakeStreamFold (the T3 route (b) stream fold, §6b)
import qchem.Reporting;                        // route the grid diagnostic into the run report when one is open
import qchem.Symmetry.Factory;                // BlochFactory (the Bloch irrep per k)
import qchem.Symmetry.Lattice_3D.BlochQN;       // Symmetry::Lattice_3D::Getk (the k of a Bloch irrep: part of the point's block key, S4c step 4)
import qchem.Vector3D;                          // KeyString (the block key: exact, never a printed double)
import qchem.Symmetry;                         // Spin, Irrep (the Bloch block identity for the pre-flight)
import qchem.Symmetry.StructureSymmetry;       // the imposed fold group's irreducible k points
import qchem.Symmetry.SymOp;                   // the stream fold's list
import qchem.UnitCell;                          // UnitCell::GetCellMatrix / ToFractional (the space-group input)
import qchem.Structure;                         // Atom (itsZ / itsR -- the fractional basis for SpaceGroup)
import qchem.LASolver;                         // PivotedCholeskyDrops (the conditioning detector)
import qchem.BasisSet.AoLMultipletSource;           // the LMultiplets a Bloch block is built from (VetStageTrim)
import qchem.Blaze;                            // blazem::eigen (grid-free overlap conditioning)
import qchem.Matrix3D;                          // Matrix3D (space-group cell matrix)
import qchem.Types;
import qchem.StateSink;                        // a Bloch block's self-description (SaveBlock)

namespace qchem::BasisSet::Lattice
{
// THE CONCRETE BASES (V-RUNOPTIONS-BLAST, lane A 2026-12-16): declared HERE, behind Factory / GPWFactory, not in the interface.  In the
// interface they pulled qchem.BasisSet.Internal.BasisSetImp (and through it BasisCache) into every importer of the factory, so a
// BasisCache extension rebuilt SolidSetup / SolidCalculation / Deck and their tests.  Every client already holds the abstract Complex_BS.
//! A set of BLOCH blocks: each describes itself with its k as well (\c BasisSet::SaveBlock).  Every one serves density fits.
class BlochBasisSet : public BasisSetImp<dcmplx>, public BasisSet_DFTImp<dcmplx>
{
public:
    //! The base's description, and the dataset "k": the block's k, fractional (reciprocal-cell coordinates).
    void SaveBlock(const Irrep& irrep, StateSink& block) const override
    {
        BasisSetImp<dcmplx>::SaveBlock(irrep, block);
        const rvec3_t k=Symmetry::Lattice_3D::Getk(*irrep.sym);
        block.Write("k", rvec_t{k.x, k.y, k.z});
    }
};

//! A tBasisSet<dcmplx> holding the plane-wave Bloch block(s); owns the IBS list (deleted with the basis).
class PW_BasisSet : public BlochBasisSet
{
public:
    //! Build one PlaneWave::PlaneWave_IBS per Brillouin-zone k-point of \a lat at cutoff \a Ecut (a single Gamma block
    //! for an N=(1,1,1) mesh).  The basis ctor is the sole place that enumerates k -- the framework's
    //! per-irrep loop then IS the BZ sum \f$\sum_k w_k\f$.
    //! \a siteSpins: a magnetic decoration to impose as a Shubnikov group (Γ only; {} = free) -- see \c Factory.
    //! \a rasterGrids: the point's r-grid registry (GridOwnershipDesign S3b), DEMANDED: every fit this set builds takes its raster from it.
    PW_BasisSet(const ::qchem::Lattice_3D& lat, double Ecut, std::shared_ptr<qcMesh::RasterGridRegistry> rasterGrids,
                const std::vector<int>& siteSpins={});
    //! The whole-set fit factories with the point's registry stated in the recipe (a recipe stating ANOTHER registry is refused).
    FIT_CD_ABS<dcmplx>* CreateCDFitBasisSet (const Structure* cl, const FitRecipe_CD& recipe) const override;
private:
    FIT_SF_ABS<dcmplx>* MakeLineageVxcFit(const Structure* cl, const FitRecipe_Vxc& recipe) const override;
    const PlaneWave::PlaneWave_IBS* itsFirstBlock=nullptr;   //!< makes the fits (a ball of its cutoff, whatever its k); owned by the base
    qcMesh::RasterRecipe WithRasterGrids(const qcMesh::RasterRecipe& raster) const;
    std::shared_ptr<qcMesh::RasterGridRegistry> itsRasterGrids;   //!< the point's (the facade's), shared with the run's other bases
    // The pair projection is \c Symmetry::ProjectSpinPair over the Γ block's \c MonomialRepresentation (V-BS-SYMMETRY S3); this set
    // only records the imposition it built the block under (\c GetImposition).
};

//! A tBasisSet<dcmplx> holding ONE \f$\Gamma\f$ GPW block (periodic Gaussians), built from a molecular
//! Gaussian basis over the cell's atoms + a density-collocation cutoff.  The GPW sibling of PW_BasisSet.
class GPW_BasisSet : public BlochBasisSet, public virtual RasterXCFeed
{
public:
    GPW_BasisSet(const ::qchem::Lattice_3D& lat, std::shared_ptr<const Real_BS> mol,
                 std::shared_ptr<const qcMesh::MeshMaker> meshMaker, const GPWParams& p);
    //! THE RUN'S GPW FITS (GridOwnershipDesign S4c step 1): made here over the point's ladder, carrying it (\c GpwRasterFit), so a block
    //! reads its collocation recipe from the fit it is handed.
    FIT_CD_ABS<dcmplx>* CreateCDFitBasisSet (const Structure* cl, const FitRecipe_CD& recipe) const override;
    //! The recipe's raw XC feed (its ladder's \c XCRungFeed, S4c step 4): the set's fact, since the blocks are shared by every recipe.
    bool XCReadsRawRaster() const override {return itsLadder->Inputs().tol.xcRungFeed!=Gaussian::XCRungFeed::None;}
private:
    FIT_SF_ABS<dcmplx>* MakeLineageVxcFit(const Structure* cl, const FitRecipe_Vxc& recipe) const override;
    const tBasisSet<dcmplx>* DensityBasis() const override {return itsDensityBasis;}
    const Complex_BS* itsDensityBasis=nullptr;                    //!< a band path's: the run's set, whose density my fits project (GPWParams)
    std::shared_ptr<const Gaussian::GpwRasterLadder> itsLadder;   //!< the point's raster ladder: every fit this set makes carries it
    // The density star ops and the Shubnikov pair group are the imposition's (\c GetImposition, V-BS-SYMMETRY S3); the pair
    // projection is \c Symmetry::ProjectSpinPair over each block's \c DenseRepresentation.
};



// ONE plane-wave block per Brillouin-zone k-point: the basis ctor is the single place that enumerates k, so
// the framework's per-irrep loop (each k IS a Bloch irrep) becomes the BZ sum Sum_k w_k.  The KMesh carries
// the points + weights (uniform 1/Nk for an unreduced grid; symmetry-reduced points/weights will plug in
// here later).  N=(1,1,1) -> a single Gamma block.
PW_BasisSet::PW_BasisSet(const ::qchem::Lattice_3D& lat, double Ecut, std::shared_ptr<qcMesh::RasterGridRegistry> rasterGrids,
                         const std::vector<int>& siteSpins)
    : itsRasterGrids(std::move(rasterGrids))
{
    if (!itsRasterGrids) throw std::invalid_argument("PW_BasisSet: no r-grid registry was handed in (the point's; its fits' rasters come from it)");
    ReciprocalLattice recip=lat.Reciprocal();
    const ivec3_t N=lat.GetLimits();
    for (const auto& kp : lat.MakeKMesh())
    {
        ivec3_t ik(std::lround(kp.k.x*N.x), std::lround(kp.k.y*N.y), std::lround(kp.k.z*N.z));
        auto* pw=new PlaneWave::PlaneWave_IBS(BlockCache(), recip, Symmetry::BlochFactory(N, ik, kp.weight), Ecut);
        if (!itsFirstBlock) itsFirstBlock=pw;
        Insert(pw);                                 // BasisSetImp takes ownership (no PP: the Vpseudo
                                                    // Hamiltonian term owns the pseudopotential model)
    }
    const bool magnetic=std::any_of(siteSpins.begin(), siteSpins.end(), [](int s){return s!=0;});
    if (!magnetic) return;
    if (GetNumIBS()!=1 || N!=ivec3_t(1,1,1))
        throw std::invalid_argument("PW_BasisSet: a magnetic imposition is Γ-only (one block, no Bloch phase per op)");
    // The group is resolved by the ONE imposition builder (closure-gated there), not here (V-BS-SYMMETRY S1).  The plane-wave
    // family imposes ONLY the spin pair so far: its density faces are cleared, so the composite density is not star-averaged
    // (exactly the behaviour before S3; the pair projection already makes each channel symmetric under the σ=None subgroup).
    // Its XC quadrature is the cell's plain mesh too (no Shubnikov fold: the δ route's (ρ,m) star-average is GPW's), so the
    // mesh's groups are cleared with them and the imposition builds the plain mesh (V-BS-SYMMETRY S2).
    auto imp=std::make_shared<CrystalImposition>(ResolveImposition(lat, {.imposeSymmetry=true, .siteSpins=siteSpins}));
    imp->densityGroup=nullptr;
    imp->directDensity.clear();
    imp->meshGroup=imp->averagedGroup=nullptr;
    SetImposition(std::move(imp));
    std::cout << "[symmetry] the plane-wave block imposes it by the (D_up, D_dn) pair projection" << std::endl;
}

// NOT A FALLBACK (controller question 2026-12-22, on the user's "too clever by half"): nothing here BUILDS a registry.  This basis was
// constructed with the point's registry, the facade's (SolidCalculation, one per geometry point; the ctor throws on a null one), and this
// writes THAT pointer into a recipe that states none, so the Hamiltonian's, the seed's and the mixer's fits share the point's grids
// without each caller restating it.  A recipe stating a DIFFERENT registry is refused below; a bare plane-wave BLOCK's fit factories
// (PlaneWave_IBS, RequireRasterGrids) refuse a null one.  So a caller that forgets the registry either gets the point's or an error,
// never a private one.
qcMesh::RasterRecipe PW_BasisSet::WithRasterGrids(const qcMesh::RasterRecipe& raster) const
{
    if (raster.grids && raster.grids!=itsRasterGrids.get())
        throw std::invalid_argument("PW_BasisSet: the fit recipe states another r-grid registry than the point's this basis was built with");
    qcMesh::RasterRecipe r=raster;
    r.grids=itsRasterGrids.get();
    return r;
}
FIT_CD_ABS<dcmplx>* GPW_BasisSet::CreateCDFitBasisSet(const Structure*, const FitRecipe_CD& recipe) const
{
    RefuseGaussianFit(recipe, "GPW_BasisSet::CreateCDFitBasisSet");
    return Gaussian::MakeGpwDensityFit(itsLadder, recipe, "GPW_BasisSet::CreateCDFitBasisSet");
}
FIT_SF_ABS<dcmplx>* GPW_BasisSet::MakeLineageVxcFit(const Structure*, const FitRecipe_Vxc& recipe) const
{
    RefuseGaussianFit(recipe, "GPW_BasisSet::CreateVxcFitBasisSet");
    return Gaussian::MakeGpwVxcFit(itsLadder, recipe, "GPW_BasisSet::CreateVxcFitBasisSet");
}
FIT_CD_ABS<dcmplx>* PW_BasisSet::CreateCDFitBasisSet(const Structure* cl, const FitRecipe_CD& recipe) const
{
    RefuseGaussianFit(recipe, "PW_BasisSet::CreateCDFitBasisSet");
    FitRecipe_CD r=recipe;
    r.raster=WithRasterGrids(recipe.raster);
    return itsFirstBlock->CreateCDFitBasisSet(cl, r);
}
FIT_SF_ABS<dcmplx>* PW_BasisSet::MakeLineageVxcFit(const Structure* cl, const FitRecipe_Vxc& recipe) const
{
    RefuseGaussianFit(recipe, "PW_BasisSet::CreateVxcFitBasisSet");
    FitRecipe_Vxc r=recipe;
    r.raster=WithRasterGrids(recipe.raster);
    return itsFirstBlock->CreateVxcFitBasisSet(cl, r);
}

Complex_BS* Factory(Type type, const ::qchem::Lattice_3D& lat, double Ecut, std::shared_ptr<qcMesh::RasterGridRegistry> rasterGrids,
                    const std::vector<int>& siteSpins)
{
    assert(type==Type::PW);
    return new PW_BasisSet(lat, Ecut, std::move(rasterGrids), siteSpins);
}

// GPW: one Bloch block of periodic Gaussians per Brillouin-zone k-point, built from the molecular basis over
// the cell's atoms -- the exact mirror of PW_BasisSet above (the ctor is the sole place that enumerates k, so
// the framework's per-irrep loop becomes the BZ sum Sum_k w_k).  N=(1,1,1) -> a single Gamma block.  The
// molecular basis is shared (shared_ptr) across the k-blocks.  Lattice images are eps-converged series
// summed inside the molecular seam (no radius exists); homeCellOnly is the finite "molecule in a box" MODE
// (image-free by definition -- every k-block identical), used by the finite==lattice gates.
// The k-mesh as (integer grid index, BZ weight) pairs -- either the FULL Monkhorst-Pack grid or, when
// p.imposeSymmetry, its irreducible wedge folded under the crystal point group (τ=0 symmorphic ops only -- the safe
// W-only guard; doc/GPWPlan1.md item 3).  IBZ needs the density symmetrized over each star to be exact; the
// caller is responsible for that (this only reduces which blocks are BUILT + carries the star weights).
struct KBlock { ivec3_t ik; double weight; };
// The run's imposed crystal ops (fold + density + Shubnikov + mesh invariance) are a qchem::CrystalImposition, resolved from the
// lattice and the options by ResolveImposition (qchem.Lattice_3D.Imposition; V-BS-SYMMETRY S1) -- not decided here.
//! The ladder settings a GPWParams states (what a handed-in ladder must have been built from).
static Gaussian::RasterLadderInputs LadderInputs(const GPWParams& p)
{
    return {.densityEcut=p.densityEcut, .cutoffFactor=p.cutoffFactor, .ladderFactor=p.ladderFactor, .rasterFields=p.rasterFields, .tol=p.tol};
}

static std::vector<KBlock> BuildKBlocks(const ::qchem::Lattice_3D& lat, const GPWParams& p,
                                        const CrystalImposition& cops)
{
    const rvec3_t kShift=p.kShift;
    const ivec3_t N=lat.GetLimits();
    std::vector<KBlock> blocks;
    if (!p.kList.empty())   // an explicit list (a band path): as stated, star 1, never folded
    {
        const ivec3_t M=p.kListMesh;
        if (M.x<1 || M.y<1 || M.z<1) throw std::invalid_argument("GPWParams::kListMesh: every division must be >= 1");
        const double w=1.0/(double(M.x)*double(M.y)*double(M.z));
        for (const ivec3_t& ik : p.kList)
        {
            if (std::abs(ik.x)>M.x || std::abs(ik.y)>M.y || std::abs(ik.z)>M.z)
                throw std::invalid_argument("GPWParams::kList: a label outside [-N, N] of kListMesh");
            blocks.push_back({ik, w});
        }
        return blocks;
    }
    if (!cops.Imposes())
    {
        for (const auto& kp : lat.MakeKMesh(kShift))
            blocks.push_back({ivec3_t(std::lround(kp.k.x*N.x-kShift.x), std::lround(kp.k.y*N.y-kShift.y),
                                      std::lround(kp.k.z*N.z-kShift.z)), kp.weight});
        return blocks;
    }
    // IBZ: fold the MP grid under the imposition's fold group and time reversal.  Every k-resolved BAND quantity obeys
    // f(Uk)=f(k) so the star weight is exact for the eigenvalue/occupation sum; the DENSITY needs the star
    // symmetrization (the composite ctor-injects the SAME ops, so a folded run is symmetrized automatically).
    const Symmetry::Lattice_3D::IBZMesh ibz = cops.kFold->IrreducibleKPoints(N, kShift);
    std::cout << "[IBZ] " << ibz.FullSize() << " k-points -> " << ibz.points.size()
              << " irreducible (point group |ops|=" << ibz.numOps << "); Σw=" << ibz.WeightSum() << std::endl;
    for (const auto& q : ibz.points) blocks.push_back({q.index, q.weight});
    return blocks;
}

namespace
{
//! The stream fold's CONTENT for the block key: its source ops (each W and tau, in order, exact) and the k it was built for.  Its ORDER alone
//! would let two different op sets of equal size share a block (the controller's 2026-12-24 review).  Empty: no fold.
std::string FoldKey(const Gaussian::StreamFold* f)
{
    if (!f) return {};
    std::string k=KeyString(f->kF);
    for (const auto& op : f->srcOps) k+="{"+KeyString(op.W.GetRow(0))+KeyString(op.W.GetRow(1))+KeyString(op.W.GetRow(2))+"|"+KeyString(op.tau)+"}";
    return k;
}
} //anon

GPW_BasisSet::GPW_BasisSet(const ::qchem::Lattice_3D& lat, std::shared_ptr<const Real_BS> mol,
                           std::shared_ptr<const qcMesh::MeshMaker> meshMaker, const GPWParams& p)
    : itsDensityBasis(p.densityBasis)
{
    const rvec3_t kShift=p.kShift;
    const ivec3_t N=lat.GetLimits();
    // The run's imposition: HANDED IN (the facade resolves one per geometry point) or resolved here from the same options.  A
    // handed-in one must have been resolved from THESE options -- two disagreeing statements of the policy are refused, never
    // silently reconciled.
    const ImpositionOptions want{.imposeSymmetry=p.imposeSymmetry, .siteSpins=p.siteSpins,
                                 .freeMeshInvariant=p.freeMeshInvariant, .kShift=p.kShift, .subgroupW=p.subgroupW, .subgroupName=p.subgroupName};
    if (p.imposition && !(p.imposition->options==want))
        throw std::invalid_argument("GPW_BasisSet: GPWParams::imposition was resolved from other options than this GPWParams states "
                                    "(imposeSymmetry / siteSpins / freeMeshInvariant / kShift)");
    const std::shared_ptr<const CrystalImposition> imp = p.imposition ? p.imposition
                                                       : std::make_shared<const CrystalImposition>(ResolveImposition(lat, want));
    const CrystalImposition& ops = *imp;
    SetImposition(imp);                             // the density star ops + the spin-pair group, for the density / WF (S3)
    const std::vector<KBlock> blocks = BuildKBlocks(lat, p, ops);
    // The point's raster ladder (V-BS-RASTER): HANDED IN (the facade builds one per geometry point) or built here by the same builder.
    // Every block shares it -- the ladder's inputs are k-independent.  A handed-in one built from other settings is refused.
    if (p.ladder && !(p.ladder->Inputs()==LadderInputs(p)))
        throw std::invalid_argument("GPW_BasisSet: GPWParams::ladder was built from other settings than this GPWParams states "
                                    "(densityEcut / cutoffFactor / ladderFactor / rasterFields / tol)");
    const std::shared_ptr<const Gaussian::GpwRasterLadder> ladder = p.ladder ? p.ladder
                                                                 : Gaussian::MakeRasterLadder(lat.GetUnitCell(), *mol, LadderInputs(p), p.rasterGrids);
    itsLadder=ladder;
    // T3 route (b) STREAM FOLD (doc/SymmetryUpgradePlan.md §6b/T3.2): on an IMPOSED Γ-ONLY run, fold the
    // shared molecular evaluator's (pair, R) collocation streams under the crystal ops -- reduced build +
    // replay (demand and per-iteration scatter/gather ÷ ~orbit factor); the existing per-iteration
    // SymmetrizeGMap/SymmetrizeRaster sites complete the group-average, so no raster commensurability is
    // needed.  Γ-only because a general-k block needs the little-group restriction + edge phases (T3.4);
    // multi-k IBZ runs keep full streams.
    // ARMED BY DEFAULT since 2026-08-19 (T3.5; OpenWork Step 2).  It was opt-in from 2026-08-03 because the
    // fold then imposed STRICTLY MORE than imposeSymmetry itself: the ρ star-average tolerates a
    // symmetry-BROKEN iterate D (it projects it pointwise), while the reduced replay read only
    // orbit-REPRESENTATIVE D elements -- i.e. it SAMPLED the orbit and thereby asserted D symmetric, which a
    // DEGENERATE OPEN SHELL at integer fill breaks permanently (measured: the imposed Si pseudo-atom-in-a-box
    // p² run flipped from the benign rotating-ρ mode into charge-transfer sloshing, ~0.26 Ha off).  The
    // replay now reads the ORBIT-PROJECTED D instead (NR_Evaluator::FoldProjectedD), and since collocation is
    // linear and equivariant that makes P ρ_red[D] == ρ[P D] == P ρ_full[D] for ANY iterate: the folded and
    // the unfolded imposed run compute the SAME density, so arming is a pure COST decision and needs no
    // auto-arm criterion.  policy.streamFold=false is the opt-OUT, resolved by the run's setup with the other
    // CP2K deviations (N5) and handed in as GPWParams::streamFold -- an A/B states it on each arm's options.
    std::shared_ptr<const Gaussian::StreamFold> streamFold;      // the Γ block's fold (null = free), handed to it: the basis is never armed
    if (ops.Imposes() && p.kList.empty() && blocks.size()==1
        && blocks[0].ik.x==0 && blocks[0].ik.y==0 && blocks[0].ik.z==0
        && kShift.x==0.0 && kShift.y==0.0 && kShift.z==0.0)
    {
        if (p.streamFold)
        {
            // S3 guard: the stream fold asserts D ITSELF symmetric under its ops PER CHANNEL, and a
            // flip op relates D_up to D_dn -- so a magnetic imposition may fold streams only under the
            // σ=None (sublattice-preserving) subgroup, the density's.  Folding is merely reduced, never wrong.
            const std::vector<Symmetry::SymOp>& streamOps = ops.directDensity;
            const Real_OIBS* orb=nullptr;
            for (auto ibs : mol->Iterate<Real_OIBS>()) { orb=ibs; break; }
            // THE NARROW FACE (ISP split 2026-09-08): building the fold is all this does, so it names the
            // StreamFoldable capability rather than the whole periodic aggregate.  The build is PURE (V-SYMOPS-ON-BASIS): the shared
            // molecular basis is not touched; the fold goes to the Γ block, which holds it and passes it to every collocation call.
            if (const auto* sf=dynamic_cast<const Gaussian::StreamFoldable*>(orb))
            {
                streamFold=sf->MakeStreamFold(streamOps, lat.GetUnitCell());
                const size_t used=streamFold ? streamFold->Order() : 0;
                std::cout << "[stream fold] imposed Γ run: " << used << "/" << streamOps.size()
                          << " ops folded into the collocation streams" << std::endl;
            }
        }
    }
    // THE COLLOCATION SCREENER, one per point and shared by every k-block: the setup's (its RunPolicy's choice), or the qchem default.
    const std::shared_ptr<const Gaussian::LatticeScreener> screener = p.screener ? p.screener : Gaussian::MakeLatticeScreener(true, Gaussian::DensityEps(p.tol));
    // A VIEW over the point's blocks (S4c step 4) builds them with the point's cache, so this set's whole-basis tables report under it.
    if (p.blocks) AdoptBlockCache(p.blocks->Cache());
    const Gaussian::GpwFallbackRaster fallback{.grids=p.rasterGrids};   // the one raster a block owns (D2 (a)): no run-level factor
    const Real_OIBS* molOrb=nullptr;
    for (auto ibs : mol->Iterate<Real_OIBS>()) { molOrb=ibs; break; }
    if (!molOrb) throw std::invalid_argument("GPW_BasisSet: the molecular basis has no orbital block");
    for (const auto& kb : blocks)                                // the irreducible k points
    {
        // Build the Bloch irrep WITH its BZ weight (star weight under IBZ) and the primary sym_t ctor -- the
        // weight carries the Sum_k w_k so the BZ-summed charge/energy are per-cell, not xNk.
        const sym_t irrep = p.kList.empty() ? Symmetry::BlochFactory(N, kb.ik, kb.weight, kShift)
                                            : Symmetry::BlochFactory(p.kListMesh, kb.ik, kb.weight);   // the list states k itself
        // THE FACTORY DECISION (doc/RealComplexPlan.md §1, Step 3c-3): a block is real ⇔ its irrep is
        // (TRIM, exact integer arithmetic) ∧ every Hamiltonian term preserves realness (the composition
        // root's fact, threaded in as GPWParams::hamPreservesReal).  One scalar-generic build serves
        // both alternatives; the typed Insert (Step 3b) files each under its own child slot.
        const bool real = p.hamPreservesReal && irrep->IsReal();
        const std::shared_ptr<BasisCache>& cache = p.blocks ? p.blocks->Cache() : BlockCache();
        auto build=[&]<class U>() -> GPW_PointBlocks::Built
        {
            auto b=std::make_shared<Gaussian::tGPW_IBS<U>>(cache, lat.GetUnitCell(), meshMaker, irrep,
                                    mol,                  // mol shared across k-blocks; NO ladder on a block (S4c step 3): the fits carry it
                                    fallback,             // the one raster a block owns (D2 (a))
                                    screener,             // the run's collocation screener, shared across k-blocks too
                                    streamFold,           // the T3 stream fold (only the single Γ block of an imposed run has one)
                                    p.images,
                                    ops.densityGroup,     // the imposed density group (null = {E}): the T1 {G}-star fold asks it
                                    p.tol,                // the typed GPW tolerances (D-ENV step 5); the block keeps their pair-loop part
                                    p.longStore);         // the point's shared V_loc long matrices (null = each block's own)
            const Gaussian::GPW_Evaluator* ev=b.get();
            return {GPW_PointBlocks::Block(std::shared_ptr<Orbital_1E_IBS<U>>(b)), [ev]{return ev->Core().KBBuilds();}};
        };
        auto make=[&]{return real ? build.template operator()<double>() : build.template operator()<dcmplx>();};
        if (!p.blocks) { Insert(make().block); continue; }
        // THE POINT'S BLOCK (S4c step 4): keyed by the content of every input that makes it (GPW_PointBlocks: the point's policy objects --
        // mesh maker, r-grid registry, V_loc long store, density group -- are the point's by the caller's contract and not in the key).
        const Gaussian::LatticeScreener& screenerKind=*screener;   // its dynamic type: D-aware or CP2K's geometry-only (the floor is in tol)
        const std::string key=std::string(real ? "d" : "z")
            +"|mol="+std::to_string(molOrb->Instance().Serial())+"|cell="+lat.GetUnitCell().KeyFragment()
            +"|k="+KeyString(Symmetry::Lattice_3D::Getk(irrep))+"|w="+KeyString(kb.weight)+(irrep->IsReal() ? "|trim" : "")
            +"|images="+std::to_string(static_cast<int>(p.images))+"|sfold="+FoldKey(streamFold.get())
            +"|group="+(ops.densityGroup ? ops.densityGroup->KeyFragment() : std::string())
            +"|screen="+typeid(screenerKind).name()+"|tol="+p.tol.PairLoopPart().KeyFragment();   // no run-level factor: the fallback is sized by rigorous bounds
        Insert(p.blocks->Get(key, make));
    }
    // GRID DIAGNOSTIC (doc/GPWPlan §0e): every stored grid, once per basis.  When a run report is open the orchestrator emits grids
    // EXPLICITLY (EmitGpwGrids) AFTER its conditioning pre-flight; only the legacy unbracketed console path stays here.
    if (!blocks.empty() && report::Depth() == 0) ladder->PrintGrids(std::cout, mol->GetNumFunctions(), ops.densityGroup.get());
    // The Shubnikov PAIR projection: only where every op maps the one block onto itself with no Bloch phase -- a magnetic
    // imposition of a single Γ block.  That rule is the imposition's now (CrystalImposition::SpinPairOps), and the projection is
    // Symmetry::ProjectSpinPair over the block's own DenseRepresentation (V-BS-SYMMETRY S3).
}

GPW_PointBlocks::Block GPW_PointBlocks::Get(const std::string& key, const std::function<Built()>& make)
{
    ++itsAsks;
    std::lock_guard<std::mutex> lock(itsMutex);
    auto it=itsBlocks.find(key);
    if (it==itsBlocks.end()) { it=itsBlocks.emplace(key, make()).first; ++itsBuilds; }
    return it->second.block;
}

size_t GPW_PointBlocks::KBBuilds() const
{
    std::lock_guard<std::mutex> lock(itsMutex);
    size_t n=0;
    for (const auto& [key, b] : itsBlocks) n+=b.kbBuilds();
    return n;
}

std::shared_ptr<const Gaussian::GpwRasterLadder> MakeRasterLadder(const ::qchem::Lattice_3D& lat, std::shared_ptr<const Real_BS> mol,
                                                                  const GPWParams& p, double ppSharpness)
{
    if (!mol) throw std::invalid_argument("MakeRasterLadder: no molecular basis");
    return Gaussian::MakeRasterLadder(lat.GetUnitCell(), *mol, LadderInputs(p), p.rasterGrids, ppSharpness);
}

Gaussian::RasterLadderSizes PredictRasterLadderSizes(const ::qchem::Lattice_3D& lat, std::shared_ptr<const Real_BS> mol, const GPWParams& p)
{
    if (!mol) throw std::invalid_argument("PredictRasterLadderSizes: no molecular basis");
    return Gaussian::PredictRasterLadderSizes(lat.GetUnitCell(), *mol, LadderInputs(p));
}

void EmitGpwGrids(const Gaussian::GpwRasterLadder& ladder, const Real_BS& mol, const CrystalImposition& imp, const UnitCell& cell)
{
    if (report::Depth()==0) return;
    ladder.ReportGrids(imp.densityGroup.get());
    // The lattice-sum economy readout (grids.latticeSums + the [lattice sums] console line): the numbers that JUMP when diffuse
    // functions are added -- the owner of the screens (the molecular basis's orbital block) reports them.
    for (auto ibs : mol.Iterate<Real_OIBS>())
        if (const auto* lat=dynamic_cast<const Gaussian::LatticeSum1E*>(ibs)) { lat->EmitLatticeSumReport(cell); break; }   // abstract -> abstract
}

// ------------------------------------------------------------------ the VET-STAGE TRIM (pin 22)

VetTrimResult VetStageTrim(const ::qchem::Lattice_3D& lat, std::shared_ptr<const qcMesh::MeshMaker> meshMaker,
                           const std::function<std::shared_ptr<const Real_BS>(const Gaussian::LMultipletTrim&)>& make,
                           const GPWParams& p, double orthoTol)
{
    // The cell's sites, to name an LMultiplet's element from its centre.
    std::vector<std::pair<int,rvec3_t>> sites;
    lat.GetUnitCell().ForEachSite([&](int Z, const rvec3_t& R, bool){ sites.push_back({Z,R}); });
    auto elementAt=[&](const rvec3_t& c)
    {
        for (const auto& [Z,R] : sites)
        {
            const rvec3_t d=c-R;
            if (d.x*d.x+d.y*d.y+d.z*d.z < 1e-12) return Z;
        }
        throw std::logic_error("VetStageTrim: a basis LMultiplet whose centre is no site of the cell");
    };
    GPWParams full=p;
    full.imposeSymmetry=false;                 // the rank decision is the BASIS's: every k of the mesh, no fold
    full.siteSpins.clear();
    full.densityEcut=0.0;                      // the vet needs ANALYTIC overlaps only: no DFT tier, no grid ladder
    VetTrimResult r;
    // The smallest overlap eigenvalue over the k-mesh, and where -- the conditioning number a reader judges a
    // basis by (user 2026-09-28: the trim must show it BEFORE and AFTER).  One per pass; [0] = the untrimmed basis.
    struct LambdaMin { double value=1e300; std::string k; };
    std::vector<LambdaMin> lambdas;
    auto fmtLambda=[](const LambdaMin& l){ std::ostringstream os; os << l.value << " at k=" << l.k; return os.str(); };
    for (int pass=0; pass<64; ++pass)
    {
        r.mol=make(r.trim);
        GPW_BasisSet bs(lat, r.mol, meshMaker, full);
        const Complex_BS& cbs=bs;                  // the public face (GetNumIBS is protected on the Imp)
        // Per pass: every implicated (element, l), and the most diffuse LMultiplet of each (its exponents).
        struct Candidate { int Z; int l; rvec_t exponents; double alphaMin; };
        std::vector<Candidate> hits;
        size_t nDrops=0;
        LambdaMin lmin;
        for (size_t i=0;i<cbs.GetNumIBS();++i)
            std::visit([&](const auto& b)
            {
                using U=typename decltype(b->MakeOverlap())::ElementType;   // the block scalar (unevaluated)
                const auto Sh=cbs.GetOverlap().template Of<U>()[SpatialIrrep(b->GetSymt())];   // ANALYTIC, grid-free: the basis's one cached S
                const auto& S=Sh.Ref();
                {
                    rvec_t w; mat_t<U> Uw; blazem::eigen(S, w, Uw);          // ascending
                    if (w[0]<lmin.value) {lmin.value=w[0]; lmin.k=b->GetSymmetry().GetLabel();}
                }
                const std::vector<size_t> drops=qchem::PivotedCholeskyDrops<U>(S, orthoTol);
                if (drops.empty()) return;
                nDrops+=drops.size();
                const auto* src=dynamic_cast<const AoLMultipletSource*>(b.get());   // abstract -> abstract
                if (!src) throw std::logic_error("VetStageTrim: a Bloch block that cannot name its LMultiplets (no AoLMultipletSource)");
                const auto lMultiplets=src->GetAoLMultiplets();
                for (size_t idx : drops)
                    for (const auto& sh : lMultiplets)
                    {
                        if (idx<sh.offset || idx>=sh.offset+sh.nComponents()) continue;
                        const int l=sh.rep->L();
                        if (l>=2 && sh.nComponents()!=size_t(2*l+1))
                            throw std::runtime_error("VetStageTrim: a CARTESIAN l>=2 LMultiplet is implicated -- its l-2 "
                                "contaminants make 'the most diffuse LMultiplet of that l' the wrong cut (doc/Pins.md pin 22 (a)); "
                                "run the spherical view (GPW_SPHERICAL) for a vet-stage trim");
                        const int Z=elementAt(sh.center);
                        // The most diffuse LMultiplet of this (element, l) among ALL the block's LMultiplets.
                        Candidate best{Z,l,{},1e300};
                        for (const auto& t : lMultiplets)
                        {
                            if (t.rep->L()!=l || elementAt(t.center)!=Z || t.exponents.size()==0) continue;
                            double amin=t.exponents[0]; for (double a : t.exponents) amin=std::min(amin,a);
                            if (amin<best.alphaMin) best={Z,l,t.exponents,amin};
                        }
                        if (best.exponents.size()) hits.push_back(best);
                        break;
                    }
            }, bs.GetChild(i));
        lambdas.push_back(lmin);
        if (nDrops==0)
        {
            // THE RECORD (the caller opened the scope): the verdict a reader judges the basis by -- what went, and lambda_min of
            // S over the k-mesh before and after (user 2026-11-11, GUI item 27: "what was removed? ... am I good to go?").
            qchem::report::Set("orthoTol", orthoTol);
            qchem::report::Set("lambdaMinBefore", lambdas.front().value);
            qchem::report::Set("lambdaMinBeforeAt", lambdas.front().k);
            qchem::report::Set("lambdaMinAfter", lambdas.back().value);
            qchem::report::Set("lambdaMinAfterAt", lambdas.back().k);
            qchem::report::Set("nLMultipletsRemoved", (long)r.trim.removed.size());
            std::cout << "[basis trim] vet stage: ";
            if (r.trim.empty()) std::cout << "nothing to trim";
            else { std::cout << "trimmed "; r.trim.Write(std::cout); }
            std::cout << " -- no k-block of the full mesh drops an AO at orthoTol=" << orthoTol
                      << ";  min eig S over the k-mesh: ";
            if (lambdas.size()==1) std::cout << fmtLambda(lambdas[0]);
            else std::cout << "BEFORE " << fmtLambda(lambdas.front()) << "  ->  AFTER " << fmtLambda(lambdas.back());
            std::cout << std::endl;
            return r;
        }
        if (hits.empty()) throw std::logic_error("VetStageTrim: drops that map to no nameable LMultiplet");
        // THE cut of this pass: the globally most diffuse implicated LMultiplet.
        const Candidate* cut=&hits[0];
        for (const auto& h : hits) if (h.alphaMin<cut->alphaMin) cut=&h;
        if (r.trim.Removes(cut->Z, cut->l, cut->exponents, 0))   // the loop's own cuts are named by exponents
            throw std::logic_error("VetStageTrim: the trimmed LMultiplet is still in the basis (the reader ignored the trim)");
        r.trim.removed.push_back({cut->Z, cut->l, cut->exponents});
        {
            qchem::report::Row row("passes");                      // one per pass: why it cut, and the LMultiplet it cut
            std::ostringstream text; Gaussian::LMultipletTrim one; one.removed.push_back(r.trim.removed.back()); one.Write(text);
            qchem::report::Set("lambdaMin", lmin.value, {"",3});   // the display precision travels with the value (Reporting R4)
            qchem::report::Set("at", lmin.k);
            qchem::report::Set("aoDrops", (long)nDrops);
            qchem::report::Set("removes", text.str());
            qchem::report::Set("Z", (long)cut->Z);
            qchem::report::Set("l", (long)cut->l);
            qchem::report::Set("alphaMin", cut->alphaMin);
        }
        std::cout << "[basis trim] vet stage pass " << pass << ": min eig S " << fmtLambda(lmin) << "; " << nDrops
                  << " AO drop(s) over the k-mesh at orthoTol=" << orthoTol << " -> removing ";
        Gaussian::LMultipletTrim one; one.removed.push_back(r.trim.removed.back()); one.Write(std::cout);
        std::cout << " from EVERY site of that element, every k" << std::endl;
    }
    throw std::runtime_error("VetStageTrim: 64 passes without a clean basis -- something other than diffuse LMultiplets is near-dependent");
}

//--------------------------------------------------------------------------------------------- THE CONTRACTION WHAT-IF
ContractionConditioning::ContractionConditioning(const ::qchem::Lattice_3D& lat, std::shared_ptr<const qcMesh::MeshMaker> meshMaker,
                                     std::shared_ptr<const Real_BS> untrimmed, const GPWParams& p)
{
    std::vector<std::pair<int,rvec3_t>> sites;
    lat.GetUnitCell().ForEachSite([&](int Z, const rvec3_t& R, bool){ sites.push_back({Z,R}); });
    auto elementAt=[&](const rvec3_t& c)
    {
        for (const auto& [Z,R] : sites)
        {
            const rvec3_t d=c-R;
            if (d.x*d.x+d.y*d.y+d.z*d.z < 1e-12) return Z;
        }
        throw std::logic_error("ContractionConditioning: a basis Contraction whose centre is no site of the cell");
    };
    auto contractionIndex=[&](int Z, int l, const rvec_t& e, size_t number)   // one entry per (element, l, number in the file): a basis fact, pin 22
    {
        for (size_t i=0;i<itsContractions.size();++i)
        {
            const Contraction& s=itsContractions[i];
            if (s.Z==Z && s.l==l && s.number==number) return i;
        }
        itsContractions.push_back({Z,l,e,0,number});
        return itsContractions.size()-1;
    };
    GPWParams full=p;
    full.imposeSymmetry=false;                 // every k of the mesh, no fold: the rank question is the BASIS's (as VetStageTrim)
    full.siteSpins.clear();
    full.densityEcut=0.0;                      // analytic overlaps only
    GPW_BasisSet bs(lat, untrimmed, meshMaker, full);
    const Complex_BS& cbs=bs;
    for (size_t i=0;i<cbs.GetNumIBS();++i)
        std::visit([&](const auto& b)
        {
            itsK.push_back(b->GetSymmetry().GetLabel());
            using U=typename decltype(b->MakeOverlap())::ElementType;   // the block scalar (unevaluated)
            itsS.push_back(cbs.GetOverlap().template Of<U>()[SpatialIrrep(b->GetSymt())].Ref());   // the block's own scalar, as the vet stage factorizes it
            const auto* src=dynamic_cast<const AoLMultipletSource*>(b.get());   // abstract -> abstract
            if (!src) throw std::logic_error("ContractionConditioning: a Bloch block that cannot name its Contractions (no AoLMultipletSource)");
            std::vector<std::vector<size_t>> aos(itsContractions.size());
            std::map<std::tuple<double,double,double,int>,size_t> read;      // (centre, l) -> Contractions met: the basis keeps the file's order
            for (const auto& sh : src->GetAoLMultiplets())
            {
                const int l=sh.rep->L();
                const size_t number=++read[{sh.center.x,sh.center.y,sh.center.z,l}];
                const size_t k=contractionIndex(elementAt(sh.center), l, sh.exponents, number);
                if (aos.size()<itsContractions.size()) aos.resize(itsContractions.size());
                for (size_t c=0;c<sh.nComponents();++c) aos[k].push_back(sh.offset+c);
            }
            itsAOs.push_back(std::move(aos));
        }, bs.GetChild(i));
    for (auto& aos : itsAOs) aos.resize(itsContractions.size());     // a Contraction first met in a later block: empty in the earlier ones
    if (!itsAOs.empty()) for (size_t k=0;k<itsContractions.size();++k) itsContractions[k].nAO=itsAOs[0][k].size();
}

std::vector<bool> ContractionConditioning::KeptBy(const Gaussian::LMultipletTrim& trim) const
{
    std::vector<bool> kept(itsContractions.size(), true);
    for (size_t k=0;k<itsContractions.size();++k) kept[k]=!trim.Removes(itsContractions[k].Z, itsContractions[k].l, itsContractions[k].exponents, itsContractions[k].number);
    return kept;
}

ContractionConditioning::Conditioning ContractionConditioning::Worst(const std::vector<bool>& kept, double floor) const
{
    if (kept.size()!=itsContractions.size())
        throw std::invalid_argument("ContractionConditioning::Worst: "+std::to_string(kept.size())+" flags for "+std::to_string(itsContractions.size())+" Contractions");
    Conditioning worst{std::numeric_limits<double>::infinity(), "", 0};
    for (size_t b=0;b<itsS.size();++b)
    {
        const Spectrum sp=Measure(b, kept, floor);
        if (sp.lambdaMin<worst.lambdaMin) { worst.lambdaMin=sp.lambdaMin; worst.worstK=itsK[b]; }
        worst.aoDrops+=sp.aoDrops;
    }
    return worst;
}

namespace
{
//! The AOs of the \a kept Contractions of one block, ascending (the trimmed basis keeps the untrimmed order).
std::vector<size_t> KeptAOs(const std::vector<std::vector<size_t>>& aos, const std::vector<bool>& kept)
{
    std::vector<size_t> idx;
    for (size_t k=0;k<aos.size();++k) if (kept[k]) idx.insert(idx.end(), aos[k].begin(), aos[k].end());
    std::sort(idx.begin(), idx.end());
    return idx;
}
//! S restricted to \a idx: exactly the overlap of the basis without the other Contractions.
template <class M> M Restricted(const M& S, const std::vector<size_t>& idx)   // M: hmat_t<T> (an alias T cannot be deduced through)
{
    M R(idx.size());
    for (size_t r=0;r<idx.size();++r) for (size_t c=r;c<idx.size();++c) R(r,c)=S(idx[r],idx[c]);
    return R;
}
}

ContractionConditioning::Spectrum ContractionConditioning::Measure(size_t block, const std::vector<bool>& kept, double floor) const
{
    const std::vector<size_t> idx=KeptAOs(itsAOs[block], kept);
    Spectrum out{std::numeric_limits<double>::infinity(), 0.0, 0, idx.size()};   // no function at this k: nothing near-dependent
    if (idx.empty()) return out;
    std::visit([&](const auto& S)
    {
        using T=typename std::decay_t<decltype(S)>::ElementType;
        const auto R=Restricted(S, idx);
        rvec_t w; blazem::eigen(R, w);                                       // ascending
        out.lambdaMin=w[0];
        out.cond=w[w.size()-1]/w[0];
        out.aoDrops=qchem::PivotedCholeskyDrops<T>(R, floor).size();         // the vet stage's own test
    }, itsS[block]);
    return out;
}

ContractionConditioning::Answer ContractionConditioning::Analyze(const std::vector<bool>& kept, double floor) const
{
    if (kept.size()!=itsContractions.size())
        throw std::invalid_argument("ContractionConditioning::Analyze: "+std::to_string(kept.size())+" flags for "+std::to_string(itsContractions.size())+" Contractions");
    if (!(floor>0.0)) throw std::invalid_argument("ContractionConditioning::Analyze: the floor must be > 0 (an orthoTol)");
    Answer a;
    size_t worst=0;
    a.lambdaMin=std::numeric_limits<double>::infinity();
    for (size_t b=0;b<itsS.size();++b)
    {
        const Spectrum sp=Measure(b, kept, floor);
        const Block blk{itsK[b], sp.nFunctions, sp.lambdaMin, sp.cond, sp.aoDrops};
        if (blk.lambdaMin<a.lambdaMin) { a.lambdaMin=blk.lambdaMin; a.worstK=blk.k; worst=b; }
        a.cond=std::max(a.cond, blk.cond);
        a.aoDrops+=blk.aoDrops;
        a.nFunctions=blk.nFunctions;
        a.blocks.push_back(blk);
    }
    // the near-null space at the worst k, and each Contraction's share of it
    a.participation.assign(itsContractions.size(), 0.0);
    if (!itsS.empty())
    {
        const std::vector<size_t> idx=KeptAOs(itsAOs[worst], kept);
        if (!idx.empty())
            std::visit([&](const auto& S)
            {
                using T=typename std::decay_t<decltype(S)>::ElementType;
                rvec_t w; mat_t<T> V; blazem::eigen(Restricted(S, idx), w, V);   // ascending, columns = eigenvectors
                size_t nv=0; while (nv<w.size() && w[nv]<floor) ++nv;
                const size_t use=std::max<size_t>(nv,1);
                std::vector<size_t> pos(S.rows(), size_t(-1));
                for (size_t r=0;r<idx.size();++r) pos[idx[r]]=r;
                for (size_t k=0;k<itsContractions.size();++k)
                    if (kept[k])
                        for (size_t ao : itsAOs[worst][k])
                            for (size_t v=0;v<use;++v) a.participation[k]+=std::norm(V(pos[ao],v))/double(use);
            }, itsS[worst]);
    }
    // what toggling each Contraction ALONE does, worst over k
    a.lambdaMinToggled.assign(itsContractions.size(), std::numeric_limits<double>::infinity());
    a.condToggled.assign(itsContractions.size(), 0.0);
    a.aoDropsToggled.assign(itsContractions.size(), 0);
    for (size_t k=0;k<itsContractions.size();++k)
    {
        std::vector<bool> t=kept; t[k]=!t[k];
        for (size_t b=0;b<itsS.size();++b)
        {
            const Spectrum sp=Measure(b, t, floor);
            a.lambdaMinToggled[k]=std::min(a.lambdaMinToggled[k], sp.lambdaMin);
            a.condToggled[k]=std::max(a.condToggled[k], sp.cond);
            a.aoDropsToggled[k]+=sp.aoDrops;
        }
    }
    // THE RECORD, one level in (the caller opened the scope): the verdict, then a row per k and a row per Contraction.
    qchem::report::Set("floor", floor);
    qchem::report::Set("healthy", a.Healthy());
    qchem::report::Set("lambdaMin", a.lambdaMin, {"",3});
    qchem::report::Set("worstK", a.worstK);
    qchem::report::Set("cond", a.cond, {"",3});
    qchem::report::Set("aoDrops", (long)a.aoDrops);
    qchem::report::Set("nFunctions", (long)a.nFunctions);
    for (const Block& blk : a.blocks)
    {
        qchem::report::Row row("blocks");
        qchem::report::Set("k", blk.k);
        qchem::report::Set("nFunctions", (long)blk.nFunctions);
        qchem::report::Set("lambdaMin", blk.lambdaMin, {"",3});
        qchem::report::Set("cond", blk.cond, {"",3});
        qchem::report::Set("aoDrops", (long)blk.aoDrops);
    }
    for (size_t k=0;k<itsContractions.size();++k)
    {
        const Contraction& sh=itsContractions[k];
        qchem::report::Row row("contractions");
        qchem::report::Set("Z", (long)sh.Z);
        qchem::report::Set("l", (long)sh.l);
        qchem::report::Set("contraction", (long)sh.number);
        std::vector<double> e; for (size_t i=0;i<sh.exponents.size();++i) e.push_back(sh.exponents[i]);
        qchem::report::Set("exponents", e);
        qchem::report::Set("nAO", (long)sh.nAO);
        qchem::report::Set("kept", bool(kept[k]));
        qchem::report::Set("lambdaMinToggled", a.lambdaMinToggled[k]);
        qchem::report::Set("condToggled", a.condToggled[k]);
        qchem::report::Set("aoDropsToggled", (long)a.aoDropsToggled[k]);
        qchem::report::Set("participation", a.participation[k]);
    }
    return a;
}

Complex_BS* GPWFactory(const ::qchem::Lattice_3D& lat, std::shared_ptr<const Real_BS> mol,
                       std::shared_ptr<const qcMesh::MeshMaker> meshMaker, const GPWParams& p)
{
    return new GPW_BasisSet(lat, std::move(mol), std::move(meshMaker), p);
}
Complex_BS* GPWFactory(const ::qchem::Lattice_3D& lat, std::shared_ptr<const Real_BS> mol,
                       std::shared_ptr<const qcMesh::MeshMaker> meshMaker, double densityEcut, rvec3_t kShift,
                       Gaussian::CellImages images, double cutoffFactor)
{
    return new GPW_BasisSet(lat, std::move(mol), std::move(meshMaker),
                            GPWParams{densityEcut, cutoffFactor, images, kShift});
}

} //namespace
