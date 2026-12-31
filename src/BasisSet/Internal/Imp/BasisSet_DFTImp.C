// File: BasisSet/Internal/Imp/BasisSet_DFTImp.C  The Vxc fit's representation, and the delta fit over a set's blocks.
module qchem.BasisSet.Internal.BasisSet_DFTImp;
import std.compat;
import qchem.BasisSet.DeltaFit_IBS;      // DeltaFit_IBS -- the delta representation this layer builds itself
import qchem.BasisSet.Internal.ThreeCentreSource;   // one block's table into the set's
import qchem.Symmetry.Factory;           // BlochFactory (the delta basis's Gamma irrep), UnitFactory (the molecular one's)
import qchem.Timing;                     // report::Timed (the timing ledger)

namespace qchem::BasisSet
{

// THE REAL (molecular / atom) DELTA FIT (2026-10-31, user: "replace the Vxc fit basis with delta functions ... if our OOD design (LSP) is
// working correctly, this should just work"), with the molecular fit lineage's trivial irrep: v_xc is totally symmetric.
// recipe.phiTables is not read: real blocks have no lattice images, so their δ tables are dense.
template <> FIT_SF_ABS<double>* BasisSet_DFTImp<double>::MakeDeltaVxcFit(const FitRecipe_Vxc& recipe) const
{
    const FitQuadrature* quad=recipe.quad;
    if (!quad) throw std::invalid_argument("BasisSet_DFT::CreateVxcFitBasisSet: VxcFit::Delta is built over a quadrature, and none was "
                                           "handed in.  To fix: state FitRecipe_Vxc::quad, the run's quadrature from the point's mesh maker");
    auto* d=new DeltaFit_IBS<double>(std::make_shared<BasisCache>(), *quad, Symmetry::UnitFactory());   // a fit basis gets its OWN cache (S3a)
    // THE FORWARD FOLD (D-IRREPFOLD-FORWARD): the SALC blocks of one raw basis fill their Φ tables in one raw pass.  The concrete wiring is
    // HERE: the closure is the factory's abstract-to-abstract cross-cast (as the periodic path's imageSourceOf), and the δ fit never casts.
    std::vector<const Orbital_1E_IBS<double>*> blocks;
    this->ForEachBlock([&](size_t, const Orbital_1E_IBS<double>* b){blocks.push_back(b);});
    d->UseFolds({}, {}, blocks, [](const Orbital_1E_IBS<double>& b){return dynamic_cast<const IrrepFoldForward<double>*>(&b);});
    return d;
}

// THE PERIODIC DELTA FIT, on the Gamma Bloch irrep: the mesh is cell-periodic and carries no crystal momentum of its own.  The caller built
// the quadrature (the run point's mesh maker: the grid, its invariance under the imposed ops, the fold and the Shubnikov tags).
template <> FIT_SF_ABS<dcmplx>* BasisSet_DFTImp<dcmplx>::MakeDeltaVxcFit(const FitRecipe_Vxc& recipe) const
{
    const FitQuadrature* quad=recipe.quad;
    const PhiTableInputs& phiTables=recipe.phiTables;
    // ONE quadrature, built ONCE by the caller (the run point's mesh maker), INJECTED into both collaborators that need it (user,
    // 2026-08-23): the delta basis (for which it is constitutive) and the XC term, which needs the ATOMIC PARTITION the mesh
    // carries and the ORBIT FOLD and the Shubnikov tags for the rho star-average.  Both hold the same immutable Mesh through
    // the same shared_ptr, so their orderings agree by construction rather than by convention.
    if (!quad) throw std::invalid_argument("BasisSet_DFT<dcmplx>::CreateVxcFitBasisSet: VxcFit::Delta is built over a quadrature, and "
                                           "none was handed in.  To fix: state FitRecipe_Vxc::quad, the run's quadrature from the point's mesh maker");
    FitQuadrature q;
    {
        // A full COPY of the quadrature -- mesh handle (cheap), but also the orbit fold, the σ tags and the flip-fixed flags
        // over every mesh point.  Priced because "hand the same bundle to both collaborators" is an ownership decision, and
        // nobody had ever asked what it costs.
        qchem::report::Timed timed("setup: XC quadrature copy (to the term stack)");
        q=*quad;
    }
    qchem::report::Timed timed("setup: DeltaFit_IBS ctor");
    // THE SHARED Φ (lane S 2026-11-19): every block of mine that is a phased sum of lattice images can hand them over (BlochImageSource),
    // so the δ fit can hold one image record per lattice basis instead of a dense table per k-block.  The concrete wiring is HERE: the
    // closure is the factory's abstract-to-abstract cross-cast, and the δ fit never casts.
    auto imageSourceOf=[](const IrrepBasisSet_IDs& b){return dynamic_cast<const BlochImageSource*>(&b);};
    auto* d=new DeltaFit_IBS<dcmplx>(std::make_shared<BasisCache>(), std::move(q),
                                     Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0)), {}, imageSourceOf);
    // Which realization (dense tables or the shared images) is the POLICY layer's decision, made here at setup on both footprints.
    std::vector<const Orbital_1E_IBS<dcmplx>*> cblocks;
    std::vector<const Orbital_1E_IBS<double>*> rblocks;
    this->ForEachBlock([&]<class U>(size_t, const Orbital_1E_IBS<U>* b)
    {
        if constexpr (std::is_same_v<U,double>) rblocks.push_back(b);
        else                                    cblocks.push_back(b);
    });
    d->UseStore(phiTables.store);   // the run's built tables for THIS quadrature (THROWS on another quadrature's store); first, so the images land in it
    d->ChoosePhiRealization(cblocks, rblocks, phiTables.choose);
    // THE FORWARD FOLD (V-ONE-FOLD (ii)): the k-blocks of one lattice basis fill their dense Φ tables from one image enumeration per point
    // chunk.  The concrete wiring is HERE (as imageSourceOf): a block folds forward when it offers the face AND has lattice images (a
    // molecule-in-a-box block has none, and fills alone).
    auto foldOf=[]<class U>(const Orbital_1E_IBS<U>& b) -> const IrrepFoldForward<U>*
    {
        const auto* src=dynamic_cast<const BlochImageSource*>(&b);
        return src && src->CanMakePointImages() ? dynamic_cast<const IrrepFoldForward<U>*>(&b) : nullptr;
    };
    d->UseFolds(cblocks, [foldOf](const Orbital_1E_IBS<dcmplx>& b){return foldOf(b);}, rblocks, [foldOf](const Orbital_1E_IBS<double>& b){return foldOf(b);});
    return d;
}

template <class T> FIT_SF_ABS<T>* BasisSet_DFTImp<T>::CreateVxcFitBasisSet(const Structure* cl, VxcFit fit, const FitRecipe_Vxc& recipe) const
{
    if (fit==VxcFit::Delta)
    {
        RefuseGaussianFit(recipe, "BasisSet_DFT::CreateVxcFitBasisSet(Delta)");
        return MakeDeltaVxcFit(recipe);
    }
    if constexpr (std::is_same_v<T,dcmplx>)
    {
        if (fit==VxcFit::Auxiliary)
            throw std::logic_error("BasisSet_DFT<dcmplx>: VxcFit::Auxiliary (a molecular / atom auxiliary fit) has no realization on a periodic basis -- an "
                                   "open gap of the Vxc product space (pin 30); use Delta or PlaneWave");
    }
    else if (fit==VxcFit::PlaneWave)
        throw std::logic_error("BasisSet_DFT: VxcFit::PlaneWave has no realization on a non-periodic (molecular / atom) basis -- an open "
                               "gap of the Vxc product space (pin 30); use Delta or Auxiliary");
    return MakeLineageVxcFit(cl, recipe);
}

// Is block one of those the tables were built from?  A label held for ANOTHER block THROWS: Realizes finds each block it is asked about by instance.
template <class T, class U> static bool HeldBy(const BlockedPairProjection<T>& tables, const Orbital_1E_IBS<U>& block)
{
    if (!tables.Has(SpatialIrrep(block.GetSymt()))) return false;
    FoldBlockRef ref;
    if constexpr (std::is_same_v<U,double>) ref.real=&block; else ref.bloch=&block;
    (void)tables.Realizes(ProjectionRoute::Ball, {ref});
    return true;
}

template <class T> template <class Fit, class F>
BlockedPairProjection<T> BasisSet_DFTImp<T>::Tables(const std::shared_ptr<const Fit>& fit, F insert) const
{
    BlockedPairProjection<T> tables(fit);
    this->ForEachBlock([&](size_t, const auto* b){insert(tables, *b);});
    if (const tBasisSet<T>* d=DensityBasis()) d->ForEachBlock([&](size_t, const auto* b){if (!HeldBy(tables, *b)) insert(tables, *b);});
    return tables;
}
template <class T> BlockedPairProjection<T> BasisSet_DFTImp<T>::Overlap3C(const std::shared_ptr<const FIT_SF_ABS<T>>& fit) const
{
    return Tables(fit, [&](auto& tables, const auto& b){InsertOverlap3C(tables, *fit, b);});
}
template <class T> BlockedPairProjection<T> BasisSet_DFTImp<T>::Repulsion3C(const std::shared_ptr<const FIT_CD_ABS<T>>& fit) const
{
    return Tables(fit, [&](auto& tables, const auto& b){InsertRepulsion3C(tables, *fit, b);});
}
template <class T> BlockedPairProjection<T> BasisSet_DFTImp<T>::GradOverlap3C(const std::shared_ptr<const FIT_SF_ABS<T>>& fit) const
{
    return Tables(fit, [&](auto& tables, const auto& b){InsertGradOverlap3C(tables, *fit, b);});
}

void RefuseGaussianFit(const FitRecipe_CD& recipe, std::string_view who)
{
    if (recipe.generated)
        throw std::invalid_argument(std::string(who)+": a generated Coulomb fit set (FitRecipe_CD::generated) is made from Gaussian orbital "
                                    "functions, and this family has none.  To fix: leave the field empty, or use a Gaussian basis");
    if (!recipe.fitFile.empty())
        throw std::invalid_argument(std::string(who)+": this fit reads no file, and FitRecipe_CD::fitFile names "+recipe.fitFile+".  To fix: leave the field empty, or use a Gaussian basis");
}
void RefuseGaussianFit(const FitRecipe_Vxc& recipe, std::string_view who)
{
    if (!recipe.fitFile.empty())
        throw std::invalid_argument(std::string(who)+": this fit reads no file, and FitRecipe_Vxc::fitFile names "+recipe.fitFile+".  To fix: leave the field empty, or use a Gaussian basis and VxcFit::Auxiliary");
}

template class BasisSet_DFTImp<double>;
template class BasisSet_DFTImp<dcmplx>;

} //namespace
