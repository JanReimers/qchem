// File: BasisSet/Imp/DeltaFit_IBS.C  The delta basis's collocation tables.
//
// THE 3-CENTRE OVERLAP <chi_i|delta_g|chi_j> = w_g conj(chi_i(r_g)) chi_j(r_g) -- job (2) of a fit basis
// (user, 2026-08-23): provide the integrals over ITS OWN functions that a Hamiltonian term needs to form
// H_ij and E.  Both contraction directions live here, beside each other:
//
//   ADJOINT  <i|Sum_g c_g delta_g|j>   -- the term/fitter's side; c comes from the FITTER, which is the
//                                         object that holds a fit
//   FORWARD  <delta_g|rho[D]>/w_g      -- the density's side; D comes from the DENSITY, in whichever of
//                                         its two forms (full, or a thin factor)
//
// Phi_gi = chi_i(r_g) is HOW this class evaluates that integral -- in principle op(r) from the orbital
// basis, in practice a cached table (user) -- and is entirely private: a table of values is not an
// integral and has no business in an interface.  Cached per BLOCK and geometry-fixed: built once per run
// per block, serving every SCF iteration.
//
// Cached per BLOCK and geometry-fixed: built once per run per block, serving every SCF iteration.  Keyed
// by the block's spatial Irrep (never a pointer), with the real and complex tables in separate maps --
// their key sets are disjoint, because a real TRIM block is its own irrep (doc/RealComplexPlan.md 3c-3).
module;
#include <cassert>
module qchem.BasisSet.DeltaFit_IBS;
import std.compat;
import qchem.Diagnostics;                     // the ONE diagnostics registry (D-ENV)
import qchem.Blaze;
import qchem.BlasProducts;   // blasm::AddAdjointProduct / AddSlabProduct: the mesh reductions go to BLAS explicitly
import qchem.Reporting;   // report::Timed -- the setup timing bucket
import qchem.Parallel;    // WorkerThreads (QCHEM_OPENMP_THREADS): the table build is per-point-block parallel

namespace qchem::BasisSet
{

// GPW_PHI_SPARSITY=1: how sparse is Phi REALLY?  The Phi-SPARSITY item (doc/OpenWork.md Step 3) asserts
// that Phi is stored dense (npts x n) while the true object is sparse, so batching the mesh with a
// per-batch SIGNIFICANT-FUNCTION list makes every Phi-shaped cost -- the rho GEMM and the H_xc GEMM --
// O(npts n_sig^2).  That is a claim about a number nobody has measured, and the win is quadratic in it,
// so measure before building the machinery (the standing lesson of this campaign).
//
// Two granularities, because the mesh already carries BOTH batchings and neither had to be built:
//   SITE   -- the per-atom blocks the Becke build records (Mesh::NSites/SiteBegin/SiteEnd);
//   BATCH  -- contiguous runs of points, which INSIDE a site are RadialSphere groups, because a site's
//             points are laid out radial-outer x angular-inner by ProductMesh.
// The reported ratio is the CEILING on the GEMM win: sum_b npts_b n_sig_b^2 against npts n^2.
template <class U> static void ReportPhiSparsity(const mat_t<U>& P, const qcMesh::Mesh& mesh)
{
    static const bool on=qchem::Diagnostics::Enabled("phi_sparsity");
    if (!on) return;
    const size_t npts=P.rows(), n=P.columns();
    if (npts==0 || n==0) return;
    const double eps=1e-10;                       // the house pointwise magnitude floor (PGData::Reaches)

    auto sigIn=[&](size_t lo, size_t hi)          // functions with ANY significant value on [lo,hi)
    {
        size_t c=0;
        for (size_t i=0;i<n;i++)
            for (size_t q=lo;q<hi;q++)
                if (std::abs(P(q,i))>eps) { c++; break; }
        return c;
    };
    size_t nnz=0;
    for (size_t q=0;q<npts;q++) for (size_t i=0;i<n;i++) if (std::abs(P(q,i))>eps) nnz++;

    const double dense=double(npts)*double(n)*double(n);
    double wSite=0.0; size_t sigMax=0; double sigMean=0.0;
    const size_t nsite=mesh.NSites();
    for (size_t a=0;a<nsite;a++)
    {
        const size_t lo=mesh.SiteBegin(a), hi=mesh.SiteEnd(a), sg=sigIn(lo,hi);
        wSite+=double(hi-lo)*double(sg)*double(sg);
        sigMax=std::max(sigMax,sg); sigMean+=double(sg)/double(std::max<size_t>(nsite,1));
    }
    std::cout<<"[Phi sparsity] npts="<<npts<<" n="<<n
             <<"  nonzero="<<100.0*double(nnz)/(double(npts)*double(n))<<"%"<<std::endl;
    if (nsite>0)
        std::cout<<"[Phi sparsity] SITE batching ("<<nsite<<" blocks): n_sig mean="<<sigMean
                 <<" max="<<sigMax<<" of "<<n<<"  GEMM ceiling="<<dense/std::max(wSite,1.0)<<"x"<<std::endl;
    else
        std::cout<<"[Phi sparsity] SITE batching UNAVAILABLE: this mesh carries no site blocks"<<std::endl;
    // Batch-size sweep: the ceiling rises as batches shrink (more locality) but the per-batch bookkeeping
    // and the GEMM's own efficiency fall, so the useful answer is the TREND, not one number.
    for (size_t bs : {64ul, 256ul, 1024ul, 4096ul})
    {
        double w=0.0; size_t sgMax=0;
        for (size_t lo=0; lo<npts; lo+=bs)
        {
            const size_t hi=std::min(npts,lo+bs), sg=sigIn(lo,hi);
            w+=double(hi-lo)*double(sg)*double(sg); sgMax=std::max(sgMax,sg);
        }
        std::cout<<"[Phi sparsity] BATCH "<<bs<<" pts: n_sig max="<<sgMax<<" of "<<n
                 <<"  GEMM ceiling="<<dense/std::max(w,1.0)<<"x"<<std::endl;
    }
}


template <class U> static mat_t<U> MakePhiAt(const Orbital_1E_IBS<U>* bs, const rvec3vec_t& R, const char* bucket)
{
    qchem::report::Timed timed(bucket);
    // THE dominant SETUP bucket on an atom-centred XC mesh (MnO Γ, 48k points x 122 Bloch functions:
    // 56 s serial, and it DOUBLES on an imposed run's invariant mesh).  Each point is an independent
    // Bloch image sum writing its OWN row, so the loop parallelises with no reduction and no ordering
    // question -- the table is bit-identical at any thread count.  Opt-in (QCHEM_OPENMP_THREADS) like every
    // other parallel region here; see qchem.Parallel for why serial is the default.
    //
    // FILL LOCALITY: A CLOSED QUESTION -- DO NOT "FIX" THIS (measured 2026-08-20).  `mat_t` is blaze
    // COLUMN-major and the sweep produces a point's whole ROW, so P(g,0..n-1) strides by npts per element,
    // which LOOKS like the classic cache disaster.  It is not, and the reason is worth keeping: element
    // (g,i) sits at i*npts+g, so CONSECUTIVE POINTS write ADJACENT elements of the SAME cache line.  This
    // is 122 interleaved SEQUENTIAL streams, not a scatter -- one miss per 8 points per function, which
    // the prefetchers handle.  Timed in isolation at this exact shape (99370 x 122): 13 ms column-major
    // vs 8 ms row-major, i.e. ~1.1 ns/element, already the memory-BANDWIDTH floor for writing a 97 MB
    // table at all -- and the row-major route then owes a 21 ms transpose, so it is a NET LOSS as well as
    // a transient second copy of the table.  The whole fill is 0.04% of this bucket; the cost that WAS
    // here lived in the per-image spherical transform (see PG_Spherical's LatticeView) and in the missing
    // pointwise magnitude screen (PGData::Reaches), both now fixed.
    // BATCHED, IN CHUNKS.  The basis is asked for a whole BLOCK of points (VectorFunction's point-set
    // op), not one point at a time, because a periodic basis can then do work once per point that the
    // pointwise call forces it to do once per lattice IMAGE -- see LatticeSum1E::BlochPointValues.  The
    // default op just loops pointwise, so a basis that does not override is unaffected.
    // Chunked rather than one call for the whole mesh so THIS loop keeps the threading: qcMath is a leaf
    // and cannot host OpenMP, and molecular bases reach here too (the mesh maker serves every
    // structure), so handing the whole set to a serial default would deserialise them.  Each chunk writes its
    // own disjoint rows, so the table stays bit-identical at any thread count.
    const size_t n=bs->GetVectorSize(), npts=R.size();
    mat_t<U> P(npts, n);
    const size_t nchunk=std::max<size_t>(1, npts/256);          // ~256 chunks: amortises, still balances
    const size_t nblk  =(npts+nchunk-1)/nchunk;
    auto fill=[&](size_t b)
    {
        const size_t lo=b*nchunk, hi=std::min(npts, lo+nchunk);
        if (lo>=hi) return;
        rvec3vec_t sub(hi-lo);
        for (size_t g=lo; g<hi; g++) sub[g-lo]=R[g];
        const mat_t<U> B=(*bs)(sub);
        for (size_t g=lo; g<hi; g++) for (size_t i=0; i<n; i++) P(g,i)=B(g-lo,i);
    };
#ifdef QCHEM_OPENMP
    if (const int nthreads=qchem::InnerThreads(); nthreads>1)
    {
        std::exception_ptr firstEx;                 // throw containment (an escape = std::terminate)
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t b=0; b<nblk; b++)
        {
            try { fill(b); }
            catch (...)
            {
                #pragma omp critical (xc_phi_throw)
                if (!firstEx) firstEx=std::current_exception();
            }
        }
        if (firstEx) std::rethrow_exception(firstEx);
        return P;
    }
#endif
    for (size_t b=0; b<nblk; b++) fill(b);
    return P;
}

// THE SHARED-Φ BATCHING (lane S 2026-11-19).  On the images realization a contraction forms Φ^k a point batch at a time from the shared
// record and GEMMs it; these two sizes shape that.  Neither is physics and neither moves a number beyond roundoff:
//  * kRowBatch: rows per batch.  Big enough that each batch's GEMM runs at BLAS speed on plain matrices (the whole-matrix-vs-view note at
//    AdjointDenseT: a plain destination keeps the zgemm), small enough that a batch's rows stay in cache (1024 x 152 x 16 B = 2.5 MB).
//  * kAdjointGroups: the adjoint's FIXED reduction partition.  Each group sums its batches in order into its own n x n partial, and the
//    partials are added in group order, so H is bit-identical at ANY thread count (the threads share out the groups, not the sum).
constexpr size_t kRowBatch=1024;
constexpr size_t kAdjointGroups=16;

// Run fn(0..n-1), threaded when allowed.  Each index writes its own slots (or its own group's partial, summed afterwards in index order),
// so the result is identical at any thread count; the first exception is rethrown after the loop (an escape would std::terminate).
template <class F> static void ForEachIndex(size_t n, F&& fn)
{
#ifdef QCHEM_OPENMP
    if (const int nthreads=qchem::InnerThreads(); nthreads>1 && n>1)
    {
        std::exception_ptr firstEx;
        #pragma omp parallel for schedule(dynamic,1) num_threads(nthreads)
        for (size_t b=0; b<n; b++)
        {
            try { fn(b); }
            catch (...)
            {
                #pragma omp critical (xc_grad_images_throw)
                if (!firstEx) firstEx=std::current_exception();
            }
        }
        if (firstEx) std::rethrow_exception(firstEx);
        return;
    }
#endif
    for (size_t b=0; b<n; b++) fn(b);
}

// THE ADJOINT PRODUCT OVER A DENSE TABLE: M = P^dag X over all npts rows, X's rows written by \a fill(lo, hi) just before they are used.
// The rows are cut into a FIXED partition -- min(kAdjointGroups, the kRowBatch batch count) contiguous groups, chosen from npts alone --
// and each group's slab is ONE explicit BLAS product into its own n x n partial (blasm::AddAdjointProduct: Blaze keeps an n x n result
// below 70 x 70 on its own kernel however long the reduction, 6-9x slower on this shape); the partials are added in group order.  So M is
// bit-identical at ANY thread count; the threads share out the groups (ForEachIndex), never a sum.  Against the former single whole-table
// product it moves by summation-order roundoff once (lane A 2026-12-17, OpenWork §4 "Becke-route GGA ... ~2/3 serial").
template <class U, class Fill> static mat_t<U> GroupedAdjoint(const mat_t<U>& P, mat_t<U>& X, Fill&& fill)
{
    const size_t npts=P.rows(), n=P.columns(), m=X.columns();
    if (X.rows()!=npts) throw std::logic_error("DeltaFit_IBS::GroupedAdjoint: X is not over P's rows");
    const size_t nbat=(npts+kRowBatch-1)/kRowBatch;
    const size_t ngrp=std::max<size_t>(1, std::min(kAdjointGroups, nbat));
    std::vector<mat_t<U>> part(ngrp, mat_t<U>(n, m, U(0.0)));
    ForEachIndex(ngrp, [&](size_t gi)
    {
        const size_t lo=gi*npts/ngrp, hi=(gi+1)*npts/ngrp;
        fill(lo, hi);
        blasm::AddAdjointProduct(part[gi], P, X, lo, hi);
    });
    mat_t<U> M=std::move(part[0]);
    for (size_t gi=1; gi<ngrp; gi++) M+=part[gi];
    return M;
}

// The shared image record of one lattice basis on my points: chunked and threaded exactly as the dense build (MakePhiAt), each chunk asked
// of the source in point order and appended in chunk order, so the record is identical at any thread count.  \a stride > 1 builds it on
// every stride-th point only: the policy's sample (ChoosePhiRealization).
static PointImages BuildImages(const BlochImageSource& src, const rvec3vec_t& R, size_t stride)
{
    std::vector<size_t> idx;
    for (size_t g=0; g<R.size(); g+=stride) idx.push_back(g);
    const size_t npts=idx.size();
    const size_t nchunk=std::max<size_t>(1, npts/256);
    const size_t nblk  =(npts+nchunk-1)/nchunk;      // every chunk non-empty
    std::vector<PointImages> parts(nblk);
    auto fill=[&](size_t b)
    {
        const size_t lo=b*nchunk, hi=std::min(npts, lo+nchunk);
        rvec3vec_t sub(hi-lo);
        for (size_t g=lo; g<hi; g++) sub[g-lo]=R[idx[g]];
        parts[b]=src.MakePointImages(sub);
    };
#ifdef QCHEM_OPENMP
    if (const int nthreads=qchem::InnerThreads(); nthreads>1)
    {
        std::exception_ptr firstEx;
        #pragma omp parallel for schedule(dynamic,1) num_threads(nthreads)
        for (size_t b=0; b<nblk; b++)
        {
            try { fill(b); }
            catch (...)
            {
                #pragma omp critical (xc_images_throw)
                if (!firstEx) firstEx=std::current_exception();
            }
        }
        if (firstEx) std::rethrow_exception(firstEx);
    }
    else
#endif
        for (size_t b=0; b<nblk; b++) fill(b);
    if (nblk==0) throw std::logic_error("DeltaFit_IBS: an image record over an empty point set");
    PointImages all=std::move(parts[0]);
    for (size_t b=1; b<nblk; b++) {all.Append(parts[b]); parts[b]=PointImages();}
    return all;
}

template <class T> std::shared_ptr<const PointImages> DeltaFit_IBS<T>::Images(const BlochImageSource& src) const
{
    auto build=[this,&src]
    {
        qchem::report::Timed timed("setup: XC-mesh Phi images (one record, shared across k)");
        auto im=std::make_shared<const PointImages>(BuildImages(src, itsQuad.GetMesh()->Points(), 1));
        report::Accumulate("cache", "deltaPhiImageBytes", im->Bytes());   // the record reports itself as it fills, as the tables do
        return im;
    };
    if (itsStore) return itsStore->Images(src.ImageSource().Serial(), build);   // the run's store: one record per molecular basis, all fits
    return itsImages.GetOrFill(src.ImageSource(), build);
}

template <class T> void DeltaFit_IBS<T>::UseStore(std::shared_ptr<PhiTableStore> store)
{
    if (!store) return;
    store->RequireBoundTo(itsQuad.GetMesh(), "DeltaFit_IBS::UseStore");
    itsStore=std::move(store);
}

template <class T> template <class U> std::optional<PhiTableStore::Key> DeltaFit_IBS<T>::StoreKey(const Orbital_1E_IBS<U>& orb) const
{
    if (!itsStore || !itsImageSourceOf) return std::nullopt;
    const BlochImageSource* src=itsImageSourceOf(orb);
    if (!src) return std::nullopt;
    std::ostringstream label;
    label<<orb.GetSymmetry().SequenceIndex()<<"|"<<orb.GetSymmetry();
    return PhiTableStore::Key{src->ImageSource().Serial(), label.str(), std::is_same_v<U,double>};
}

// The two Collocation::Values overloads: same body, own cache per scalar.  ONE OF TWO REALIZATIONS per block: the images (on the images
// route, for a block whose factory gave it an image source), else the dense table, filled exactly as before.
template <class T> template <class U> auto DeltaFit_IBS<T>::Table(const InstanceSlotMap<PhiRows<U>>& cache, const Orbital_1E_IBS<U>& orb) const
    -> const PhiRows<U>&
{
    // Thread-safe (2026-11-02, the threaded multi-k hang): every fitter and the density's forward reach these maps per block from the
    // parallel Fock pass; the slot map's once-fill builds each block's table once.
    return cache.GetOrFill(orb.Instance(), [this,&orb]
    {
        PhiRows<U> R;
        if (itsRealization==PhiRealization::Images && itsImageSourceOf)
            if (const BlochImageSource* src=itsImageSourceOf(orb); src && src->CanMakePointImages())
            {
                R.images=Images(*src);
                R.phases=src->ImagePhases(*R.images);
                if (R.images->NumFunctions()!=orb.GetNumFunctions() || R.images->NumPoints()!=itsQuad.GetMesh()->size())
                    throw std::logic_error("DeltaFit_IBS: a block's image record is not (my points x its functions)");
                report::Accumulate("cache", "deltaPhiImageBlocks", 1.0);
                return R;
            }
        if constexpr (std::is_same_v<U,double>)   // a SALC block listed by the factory's fold step: its whole domain fills in one raw pass
            if (auto folded=FoldedPhi(orb)) {R.dense=std::move(folded); return R;}
        mat_t<U> P;
        if constexpr (std::is_same_v<U,double>)   // the factory's own evaluation of its blocks (the atom's radial face), when it gave one
            if (itsRealValues)
            {
                qchem::report::Timed timed("setup: XC-mesh Phi tables");
                P=itsRealValues(orb, itsQuad.GetMesh()->Points());
                if (P.rows()!=itsQuad.GetMesh()->size() || P.columns()!=orb.GetNumFunctions())
                    throw std::logic_error("DeltaFit_IBS: the factory's point values for a block are not (points x functions)");
            }
        auto build=[&]
        {
            mat_t<U> B=MakePhiAt<U>(&orb, itsQuad.GetMesh()->Points(), "setup: XC-mesh Phi tables");
            ReportPhiSparsity(B, *itsQuad.GetMesh());           // mesh-aware (it reports SITE batching), hence outside the builder
            report::Accumulate("cache", "deltaPhiBytes",   double(B.rows())*double(B.columns())*sizeof(U));   // S6: the table reports itself as it fills
            report::Accumulate("cache", "deltaPhiEntries", 1.0);
            return B;
        };
        if (P.rows()!=0) R.dense=std::make_shared<const mat_t<U>>(std::move(P));                 // the factory's own values: never shared
        else if (const auto key=StoreKey(orb))                                                     // the run's store
        {
            FillAcrossK(*key, false);   // every k-block over this source at once, when it is on a roster (else the build below, per k)
            R.dense=itsStore->template Dense<U>(*key, orb.GetNumFunctions(), build);
        }
        else R.dense=std::make_shared<const mat_t<U>>(build());
        return R;
    });
}

template <class T> template <class U> mat_t<U> DeltaFit_IBS<T>::Rows(const PhiRows<U>& P, size_t lo, size_t hi) const
{
    if (P.IsDense()) return mat_t<U>(blazem::submatrix(P.Dense(), lo, size_t(0), hi-lo, P.Dense().columns()));
    mat_t<dcmplx> C=P.images->Bloch(P.phases, lo, hi);
    if constexpr (std::is_same_v<U,dcmplx>) return C;
    else
    {
        mat_t<double> r(C.rows(), C.columns());     // a TRIM block: the phases are exactly ±1, so the imaginary parts are exactly 0 (Step 0)
        for (size_t i=0;i<C.rows();i++) for (size_t j=0;j<C.columns();j++) r(i,j)=std::real(C(i,j));
        return r;
    }
}

// THE FACTORY'S SETUP STEP (see the declaration).  The dense bytes are a count; the image bytes an exact count on a subsample of ~4096
// points (the image build costs one χ pass, about one dense block's build, so a full count would charge a Γ run a setup it has no use for),
// scaled to the whole mesh -- an ESTIMATE, labelled as one in the footprint.
template <class T> PhiRealization DeltaFit_IBS<T>::ChoosePhiRealization(const std::vector<const Orbital_1E_IBS<dcmplx>*>& cblocks,
                                                                        const std::vector<const Orbital_1E_IBS<double>*>&  rblocks,
                                                                        const PhiRealizationChooser& choose)
{
    const rvec3vec_t& pts=itsQuad.GetMesh()->Points();
    PhiFootprint f;
    f.points=pts.size();
    f.complexBlocks=cblocks.size();
    f.realBlocks=rblocks.size();
    bool all=bool(itsImageSourceOf);
    std::vector<const BlochImageSource*> sources;
    std::vector<uint64_t>                serials;    // a source's identity is its token's serial, never its address
    auto visit=[&](const IrrepBasisSet_IDs& b, size_t n, size_t scalarBytes)
    {
        f.denseBytes+=double(f.points)*double(n)*double(scalarBytes);
        f.maxFunctions=std::max(f.maxFunctions, n);
        const BlochImageSource* src=itsImageSourceOf ? itsImageSourceOf(b) : nullptr;
        if (!src || !src->CanMakePointImages()) {all=false; return;}
        const uint64_t id=src->ImageSource().Serial();
        if (std::find(serials.begin(), serials.end(), id)==serials.end()) {serials.push_back(id); sources.push_back(src);}
    };
    for (const auto* b : cblocks) visit(*b, b->GetNumFunctions(), sizeof(dcmplx));
    for (const auto* b : rblocks) visit(*b, b->GetNumFunctions(), sizeof(double));
    if (itsStore)
    {   // what the run's store already holds of these blocks: reused, not built (PhiFootprint::denseHeldBytes says why)
        std::vector<PhiTableStore::Key> keys;
        for (const auto* b : cblocks) if (auto k=StoreKey(*b)) keys.push_back(*k);
        for (const auto* b : rblocks) if (auto k=StoreKey(*b)) keys.push_back(*k);
        f.denseHeldBytes =itsStore->HeldDenseBytes(keys);
        f.imagesHeldBytes=itsStore->HeldImageBytes(serials);
    }
    f.imagesAvailable=all && !sources.empty();
    f.imageSources=sources.size();
    if (f.imagesAvailable)
    {
        qchem::report::Timed timed("setup: XC-mesh Phi image count (subsample)");
        f.sampleStride=std::max<size_t>(1, f.points/4096);
        for (const auto* src : sources)
        {
            const PointImages smp=BuildImages(*src, pts, f.sampleStride);
            f.imagesBytes+=smp.Bytes()*double(f.points)/double(smp.NumPoints());
        }
        f.imagesBuildBytes=f.imagesBytes;     // the chunks, merged into one record, are freed as they are appended: at most one copy more
        const double n=double(f.maxFunctions), threads=double(std::max(1, qchem::InnerThreads()));
        const double nbat=std::ceil(double(f.points)/double(kRowBatch));
        f.imagesWorkBytes=threads*2.0*double(kRowBatch)*n*sizeof(dcmplx) + std::min(double(kAdjointGroups), nbat)*n*n*sizeof(dcmplx);
    }
    const PhiRealization r = choose ? choose(f) : PhiRealization::Dense;
    if (r==PhiRealization::Images && !f.imagesAvailable)
        throw std::logic_error("DeltaFit_IBS::ChoosePhiRealization: the chooser picked the images realization for blocks that have none");
    itsRealization=r;
    if (r==PhiRealization::Images)
        for (const auto* src : sources) Images(*src);     // built now, at setup (the run's console reads in run order)
    // THE CHUNK-PHASED FILL's roster (dense route, with the run's store): every block over one image source, with its phases.  The phases
    // read only the source's enumerated cell offsets, which do not depend on the points, so a one-point record supplies them.
    itsRosters.clear();
    if (r==PhiRealization::Dense && itsStore && itsImageSourceOf && pts.size()>0)
    {
        auto list=[&](const auto& b)
        {
            const BlochImageSource* src=itsImageSourceOf(b);
            if (!src || !src->CanMakePointImages()) return;
            const auto key=StoreKey(b);
            if (!key) return;
            KRoster& ro=itsRosters[key->source];
            if (!ro.src)
            {
                ro.src=src;
                ro.offsets=src->MakePointImages(rvec3vec_t{pts[0]}).Offsets();
            }
            PointImages probe(b.GetNumFunctions(), ro.offsets);
            ro.blocks.push_back(KSibling{*key, b.GetNumFunctions(), src->ImagePhases(probe)});
        };
        for (const auto* b : cblocks) list(*b);
        for (const auto* b : rblocks) list(*b);
    }
    return r;
}

// THE 3-CENTRE OVERLAP <chi_i|delta_g|chi_j> = w_g conj(chi_i(r_g)) chi_j(r_g), as the house CONTRACTIBLE
// object: rank-3 and never materialised, so what the caller gets is the two contractions of it (three, once
// the density's factored form is counted -- one integral, two representations of D).  Phi and w stay in
// here; the caller supplies only what it owns, its coefficients or its density matrix.
template <class T> template <class U> const PairProjection<U>& DeltaFit_IBS<T>::Tensor(const InstanceSlotMap<PairProjection<U>>& cache,
                                                             const InstanceSlotMap<PhiRows<U>>& phis,
                                                             const Orbital_1E_IBS<U>& orb) const
{
    return cache.GetOrFill(orb.Instance(), [this,&phis,&orb]
    {
        // Bind the table ONCE here: a filled slot is address-stable, and the table and this record share the block's key, so they are
        // evicted together; the closures may capture it by reference and no contraction re-does the lookup.
        const PhiRows<U>& P=Table(phis, orb);
        PairProjection<U> g;
        g.applyRawAdjoint  =[this,&P](const rvec_t& c)   {return AdjointT<U>(P, c);};
        g.applyRaw         =[this,&P](const hmat_t<U>& D){return ForwardT<U>(P, D);};
        g.applyRawFactored =[this,&P](const mat_t<U>& L) {return ForwardFactoredT<U>(P, L);};
        return g;
    });
}

template <class T> const PairProjection<T>& DeltaFit_IBS<T>::Overlap3C(const Orbital_DFT_IBS<T,T>& orb) const
{
    if constexpr (std::is_same_v<T,double>) return Tensor(itsO3R, itsPhiR, orb);   // a block's table is typed by the BLOCK's scalar
    else                                    return Tensor(itsO3 , itsPhi , orb);
}

// THE TRANSITION PAIR (doc/LinearResponsePlan.md §3d B2, finding 4): the ground-state forward and adjoint with the
// bra's table on one side and the ket's on the other.  δρ_a = Σ_j [Φ^bra δD]_aj conj(Φ^ket_aj), and its adjoint
// Φ^bra† diag(w v) Φ^ket -- so Σ_ij conj(δD_ij) h_ij = Σ_a w_a conj(δρ_a) v_a exactly.  Complex point values (a
// Bloch-q function), not Hermitian, never folded.  Serial and unscreened: a response applies this a few hundred
// times per material, and the tables are the ground state's (efficiency is the deferred ledger's, §3d).
template <class T> cvec_t DeltaFit_IBS<T>::TransitionForwardImp(const Orbital_DFT_IBS<dcmplx,dcmplx>& bra, const Orbital_DFT_IBS<dcmplx,dcmplx>& ket,
                                       const mat_t<dcmplx>& dD) const
{
    qchem::report::Timed timed("response: XC-mesh transition forward");
    const PhiRows<dcmplx>& Pb=Table(itsPhi, bra);
    const PhiRows<dcmplx>& Pk=Table(itsPhi, ket);
    if (dD.rows()!=Pb.NumCols() || dD.columns()!=Pk.NumCols())
        throw std::invalid_argument("DeltaFit_IBS::TransitionForward: δD is not bra x ket");
    const size_t npts=Pk.NumRows();
    cvec_t ro(npts);
    // Whole tables when both are dense (one GEMM, as before); a point batch at a time otherwise (the images realization).
    const size_t B = (Pb.IsDense() && Pk.IsDense()) ? std::max<size_t>(npts,1) : kRowBatch;
    for (size_t lo=0; lo<npts; lo+=B)
    {
        const size_t hi=std::min(npts, lo+B);
        const mat_t<dcmplx> PD = Pb.IsDense() && Pk.IsDense() ? mat_t<dcmplx>(Pb.Dense()*dD) : mat_t<dcmplx>(Rows(Pb,lo,hi)*dD);
        const mat_t<dcmplx> Kb = Pk.IsDense() ? mat_t<dcmplx>() : Rows(Pk,lo,hi);
        for (size_t g=lo; g<hi; g++)
        {
            dcmplx acc=0.0;
            for (size_t j=0; j<PD.columns(); j++) acc+=PD(g-lo,j)*std::conj(Pk.IsDense() ? Pk.Dense()(g,j) : Kb(g-lo,j));
            ro[g]=acc;
        }
    }
    return ro;
}
template <class T> mat_t<dcmplx> DeltaFit_IBS<T>::TransitionAdjointImp(const Orbital_DFT_IBS<dcmplx,dcmplx>& bra, const Orbital_DFT_IBS<dcmplx,dcmplx>& ket,
                                              const cvec_t& v) const
{
    qchem::report::Timed timed("response: XC-mesh transition adjoint");
    const PhiRows<dcmplx>& Pb=Table(itsPhi, bra);
    const PhiRows<dcmplx>& Pk=Table(itsPhi, ket);
    const rvec_t& w=itsQuad.GetMesh()->Weights();
    const size_t npts=Pk.NumRows();
    if (v.size()!=npts) throw std::invalid_argument("DeltaFit_IBS::TransitionAdjoint: the field is not on my points");
    if (Pb.IsDense() && Pk.IsDense())      // the former single GEMM, unchanged
    {
        const mat_t<dcmplx>& K=Pk.Dense();
        mat_t<dcmplx> WP(K.rows(), K.columns());
        for (size_t g=0; g<K.rows(); g++)
        {
            const dcmplx wv=w[g]*v[g];
            for (size_t j=0; j<K.columns(); j++) WP(g,j)=wv*K(g,j);
        }
        return mat_t<dcmplx>(blazem::trans(blazem::conj(Pb.Dense()))*WP);
    }
    mat_t<dcmplx> M(Pb.NumCols(), Pk.NumCols(), dcmplx(0.0));
    for (size_t lo=0; lo<npts; lo+=kRowBatch)       // a point batch at a time (the images realization), summed in batch order
    {
        const size_t hi=std::min(npts, lo+kRowBatch);
        const mat_t<dcmplx> Kb=Rows(Pk,lo,hi), Bb=Rows(Pb,lo,hi);
        mat_t<dcmplx> WP(hi-lo, Kb.columns());
        for (size_t g=lo; g<hi; g++)
        {
            const dcmplx wv=w[g]*v[g];
            for (size_t j=0; j<Kb.columns(); j++) WP(g-lo,j)=wv*Kb(g-lo,j);
        }
        M+=mat_t<dcmplx>(blazem::trans(blazem::conj(Bb))*WP);
    }
    return M;
}

// THE ADJOINT: <i|Sum_g c_g delta_g|j> = Phi^dag diag(w c) Phi -- scale the rows, one zgemm, hermitize.
// (The GEMM result is Hermitian up to roundoff; the explicit i<=j fill keeps chmat_t's invariant exactly.)
template <class T> template <class U> hmat_t<U> DeltaFit_IBS<T>::AdjointT(const PhiRows<U>& P, const rvec_t& v) const
{
    return P.IsDense() ? AdjointDenseT<U>(P.Dense(), v) : AdjointBatchedT<U>(P, v);
}

// The ADJOINT on the images realization: H = Σ_batches Φ_b† diag(w v)_b Φ_b, each batch's rows formed from the shared record, each batch's
// product a plain-matrix GEMM.  Threaded over the FIXED group partition (kAdjointGroups): bit-identical at any thread count.
template <class T> template <class U> hmat_t<U> DeltaFit_IBS<T>::AdjointBatchedT(const PhiRows<U>& P, const rvec_t& v) const
{
    const rvec_t& w=itsQuad.GetMesh()->Weights();
    const size_t npts=P.NumRows(), n=P.NumCols();
    if (v.size()!=npts) throw std::invalid_argument("DeltaFit_IBS::Adjoint: the field is not on my points");
    qchem::report::Timed timed("scf: XC-mesh quadrature H_xc (all iterations)");
    const size_t nbat=(npts+kRowBatch-1)/kRowBatch;
    const size_t ngrp=std::max<size_t>(1, std::min(kAdjointGroups, nbat));
    std::vector<mat_t<U>> part(ngrp, mat_t<U>(n, n, U(0.0)));
    auto group=[&](size_t gi)
    {
        const size_t b0=gi*nbat/ngrp, b1=(gi+1)*nbat/ngrp;
        for (size_t b=b0; b<b1; b++)
        {
            const size_t lo=b*kRowBatch, hi=std::min(npts, lo+kRowBatch);
            const mat_t<U> Pb=Rows(P, lo, hi);
            mat_t<U> WP(hi-lo, n);
            for (size_t q=0; q<hi-lo; q++)
            {
                const double wv=w[lo+q]*v[lo+q];
                for (size_t i=0; i<n; i++) WP(q,i)=wv*Pb(q,i);
            }
            blasm::AddAdjointProduct(part[gi], Pb, WP, 0, hi-lo);   // explicit BLAS: Blaze keeps an n x n < 70 x 70 result on its own kernel
        }
    };
#ifdef QCHEM_OPENMP
    if (const int nthreads=qchem::InnerThreads(); nthreads>1 && ngrp>1)
    {
        std::exception_ptr firstEx;
        #pragma omp parallel for schedule(dynamic,1) num_threads(nthreads)
        for (size_t gi=0; gi<ngrp; gi++)
        {
            try { group(gi); }
            catch (...)
            {
                #pragma omp critical (xc_adj_throw)
                if (!firstEx) firstEx=std::current_exception();
            }
        }
        if (firstEx) std::rethrow_exception(firstEx);
    }
    else
#endif
        for (size_t gi=0; gi<ngrp; gi++) group(gi);
    mat_t<U> M=std::move(part[0]);
    for (size_t gi=1; gi<ngrp; gi++) M+=part[gi];
    hmat_t<U> H(n);
    for (size_t i=0; i<n; i++)
        for (size_t j=i; j<n; j++)
            H(i,j)=M(i,j);
    return H;
}

template <class T> template <class U> hmat_t<U> DeltaFit_IBS<T>::AdjointDenseT(const mat_t<U>& P, const rvec_t& v) const
{
    const rvec_t&        w=itsQuad.GetMesh()->Weights();  // my weights -- they never leave
    assert(v.size()==P.rows());
    qchem::report::Timed timed("scf: XC-mesh quadrature H_xc (all iterations)");
    const size_t n=P.columns();
    // The per-iteration quadrature GEMM (once per XC term per spin): O(npts n^2), the SCF loop's largest bucket on a Becke mesh.
    // GroupedAdjoint scales each group's rows of WP and hands its slab to BLAS explicitly, over a fixed row partition, threaded.
    // ⚠ CORRECTED 2026-12-17 (lane A): the note that stood here ("ONE whole-matrix product ... one dispatched zgemm, 34.1 GFlop/s"; MnO,
    // 48033 x 122) held only because n = 122 clears Blaze's BLAS threshold (an n x n result of >= 70 x 70).  Below it -- LiCoO2 DZVP's 58
    // functions -- Blaze ran its own kernel, serial, and this product alone was ~1.5 s of a 7 s iteration at 8 threads.  The partition is
    // fixed by npts, so H does not depend on the OpenMP thread count.
    mat_t<U> WP(P.rows(), n);
    const mat_t<U> M=GroupedAdjoint(P, WP, [&](size_t lo, size_t hi)
    {
        for (size_t g=lo; g<hi; g++)
        {
            const double wv=w[g]*v[g];
            for (size_t i=0; i<n; i++) WP(g,i)=wv*P(g,i);
        }
    });
    hmat_t<U> H(n);
    for (size_t i=0; i<n; i++)
        for (size_t j=i; j<n; j++)
            H(i,j)=M(i,j);
    return H;
}

// THE FORWARD: <delta_g|rho[D]>/w_g = [Phi D Phi^dag]_gg -- rho's expansion coefficients over my
// functions.  Moved here VERBATIM from IrrepCD_Core::ProjectOnto (2026-08-23): it is a contraction of
// MY integral, so it belongs beside its adjoint, and having the two GEMMs in one file is also where the
// shared BLAS-dispatch reasoning above belongs.  Threaded by OUTPUT BLOCK -- row g depends on row g alone,
// so the result is bit-identical at any thread count.  Opt-in via QCHEM_OPENMP_THREADS (qchem.Parallel).
// The two forwards on either realization: the dense table keeps its own body (ForwardDenseT / the factored one below, unchanged); the
// images realization forms each point batch's rows and runs the same per-row reduction on them.  Row g depends on row g alone, so the
// batches thread with no reduction and the result is bit-identical at any thread count.
template <class T, class U, class F> static void ForEachRowBatch(size_t npts, F&& batch)
{
    const size_t nbat=(npts+kRowBatch-1)/kRowBatch;
#ifdef QCHEM_OPENMP
    if (const int nthreads=qchem::InnerThreads(); nthreads>1 && nbat>1)
    {
        std::exception_ptr firstEx;
        #pragma omp parallel for schedule(dynamic,1) num_threads(nthreads)
        for (size_t b=0; b<nbat; b++)
        {
            try { batch(b*kRowBatch, std::min(npts, (b+1)*kRowBatch)); }
            catch (...)
            {
                #pragma omp critical (xc_fwd_throw)
                if (!firstEx) firstEx=std::current_exception();
            }
        }
        if (firstEx) std::rethrow_exception(firstEx);
        return;
    }
#endif
    for (size_t b=0; b<nbat; b++) batch(b*kRowBatch, std::min(npts, (b+1)*kRowBatch));
}

template <class T> template <class U> rvec_t DeltaFit_IBS<T>::ForwardT(const PhiRows<U>& P, const hmat_t<U>& D) const
{
    if (P.IsDense()) return ForwardDenseT<U>(P.Dense(), D);
    if (P.NumCols()!=D.rows()) throw std::invalid_argument("DeltaFit_IBS::Forward: D is not over the block's functions");
    const size_t npts=P.NumRows();
    rvec_t ro(npts, 0.0);
    const mat_t<U> Dp(D);
    ForEachRowBatch<T,U>(npts, [&](size_t lo, size_t hi)
    {
        const mat_t<U> Pb=Rows(P, lo, hi);
        const mat_t<U> PD=Pb*Dp;
        for (size_t q=0; q<hi-lo; q++)
        {
            U acc{};
            for (size_t j=0; j<PD.columns(); j++)
                if constexpr (std::is_same_v<U,dcmplx>) acc+=PD(q,j)*std::conj(Pb(q,j));
                else                                    acc+=PD(q,j)*Pb(q,j);
            ro[lo+q]=std::real(acc);
        }
    });
    return ro;
}

template <class T> template <class U> rvec_t DeltaFit_IBS<T>::ForwardDenseT(const mat_t<U>& P, const hmat_t<U>& D) const
{
    const size_t npts=P.rows();
    assert(P.columns()==D.rows());
    rvec_t ro(npts, 0.0);
    // D as a PLAIN matrix: an adaptor operand (HermitianMatrix) is not BLAS-dispatchable, so under
    // BLAZE_BLAS_MODE the product would silently fall back to blaze's own kernel -- 16x slower than zgemm
    // on this shape (measured).  One n x n copy per call is nothing beside the npts x n x n GEMM.
    const mat_t<U> Dp(D);
    auto block=[&](size_t g0, size_t g1)
    {
        auto Pb = blazem::submatrix(P, g0, size_t(0), g1-g0, P.columns());
        mat_t<U> PD = Pb*Dp;
        for (size_t g=g0; g<g1; g++)
        {
            U acc{};
            for (size_t j=0; j<PD.columns(); j++)
                if constexpr (std::is_same_v<U,dcmplx>) acc+=PD(g-g0,j)*std::conj(P(g,j));
                else                                    acc+=PD(g-g0,j)*P(g,j);
            ro[g]=std::real(acc);
        }
    };
#ifdef QCHEM_OPENMP
    if (const int nthreads=qchem::InnerThreads(); nthreads>1 && npts>size_t(nthreads))
    {
        const size_t blk=(npts+size_t(nthreads)-1)/size_t(nthreads);
        std::exception_ptr firstEx;                   // throw containment (an escape = std::terminate)
        #pragma omp parallel for schedule(static,1) num_threads(nthreads)
        for (size_t b=0; b<(npts+blk-1)/blk; b++)
        {
            try { block(b*blk, std::min(npts, (b+1)*blk)); }
            catch (...)
            {
                #pragma omp critical (cd_rho_throw)
                if (!firstEx) firstEx=std::current_exception();
            }
        }
        if (firstEx) std::rethrow_exception(firstEx);
        return ro;
    }
#endif
    // Serial: multiply the WHOLE table, not a full-height view -- a submatrix operand costs blaze its
    // aligned/padded kernel choice, and this is the default (unthreaded) path every suite run takes.
    mat_t<U> PD = P*Dp;
    for (size_t g=0; g<npts; g++)
    {
        U acc{};
        for (size_t j=0; j<PD.columns(); j++)
            if constexpr (std::is_same_v<U,dcmplx>) acc+=PD(g,j)*std::conj(P(g,j));
            else                                    acc+=PD(g,j)*P(g,j);
        ro[g]=std::real(acc);
    }
    return ro;
}

// THE SAME FORWARD for a caller holding D in FACTORED form, D = L L^dag: rho_g = ||[Phi L]_g||^2, a thin
// (npts x r) GEMM plus a row norm instead of the square one.  Non-negative BY CONSTRUCTION.  WHICH form
// the caller has -- and whether the rank pays -- is its business (ChargeDensity::FactoredRho owns the
// factor, its memo and the pays-for-itself test); this only knows how to contract against my table.
template <class T> template <class U> rvec_t DeltaFit_IBS<T>::ForwardFactoredT(const PhiRows<U>& PR, const mat_t<U>& L) const
{
    if (!PR.IsDense())
    {
        if (PR.NumCols()!=L.rows()) throw std::invalid_argument("DeltaFit_IBS::ForwardFactored: L is not over the block's functions");
        const size_t npts=PR.NumRows();
        rvec_t ro(npts, 0.0);
        ForEachRowBatch<T,U>(npts, [&](size_t lo, size_t hi)
        {
            const mat_t<U> Psi=Rows(PR, lo, hi)*L;
            for (size_t q=0; q<hi-lo; q++)
            {
                double acc=0.0;
                for (size_t m=0; m<Psi.columns(); m++) acc+=std::norm(std::complex<double>(Psi(q,m)));
                ro[lo+q]=acc;
            }
        });
        return ro;
    }
    const mat_t<U>& P=PR.Dense();
    const size_t npts=P.rows();
    assert(P.columns()==L.rows());
    rvec_t ro(npts, 0.0);
    auto block=[&](size_t g0, size_t g1)
    {
        auto Pb = blazem::submatrix(P, g0, size_t(0), g1-g0, P.columns());
        mat_t<U> Psi = Pb*L;                          // (npts_b x rank) -- the thin GEMM
        for (size_t g=g0; g<g1; g++)
        {
            double acc=0.0;
            for (size_t m=0; m<Psi.columns(); m++) acc+=std::norm(std::complex<double>(Psi(g-g0,m)));
            ro[g]=acc;
        }
    };
#ifdef QCHEM_OPENMP
    if (const int nthreads=qchem::InnerThreads(); nthreads>1 && npts>size_t(nthreads))
    {
        const size_t blk=(npts+size_t(nthreads)-1)/size_t(nthreads);
        std::exception_ptr firstEx;
        #pragma omp parallel for schedule(static,1) num_threads(nthreads)
        for (size_t b=0; b<(npts+blk-1)/blk; b++)
        {
            try { block(b*blk, std::min(npts, (b+1)*blk)); }
            catch (...)
            {
                #pragma omp critical (cd_rho_throw)
                if (!firstEx) firstEx=std::current_exception();
            }
        }
        if (firstEx) std::rethrow_exception(firstEx);
        return ro;
    }
#endif
    block(0, npts);
    return ro;
}

// The two fit axes (2026-10-31): the periodic (Bloch) one and the molecular one.
// ---- THE GRADIENT TENSOR (GGA stage 2, the molecular point route; GGA design note §3b) ------------------------------------------
// ∂_aΦ_gi = ∂_aχ_i(r_g) from the block's own analytic gradient, built once per block at the first GGA refresh (geometry-fixed, so the
// lazy-caching rule allows it) and threaded over point chunks exactly as the Φ table is: each chunk writes its own rows, bit-identical at
// any thread count.
template <class U> static std::array<mat_t<U>,3> MakeGradPhiAt(const Orbital_1E_IBS<U>& bs, const rvec3vec_t& R)
{
    qchem::report::Timed timed("setup: XC-mesh grad-Phi tables");
    const size_t n=bs.GetVectorSize(), npts=R.size();
    std::array<mat_t<U>,3> G{mat_t<U>(npts,n), mat_t<U>(npts,n), mat_t<U>(npts,n)};
    const size_t nchunk=std::max<size_t>(1, npts/256), nblk=(npts+nchunk-1)/nchunk;
    // BATCHED, IN CHUNKS, as MakePhiAt (lane S 2026-12-01): the basis's point-SET gradient, so a periodic basis enumerates its images
    // once per chunk with the Φ table's own screens, and a spherical view transforms once per point -- pointwise it was ~19x the Φ build.
    auto fill=[&](size_t b)
    {
        const size_t lo=b*nchunk, hi=std::min(npts, lo+nchunk);
        if (lo>=hi) return;
        rvec3vec_t sub(hi-lo);
        for (size_t g=lo; g<hi; g++) sub[g-lo]=R[g];
        const std::array<mat_t<U>,3> B=bs.Gradients(sub);
        for (size_t a=0; a<3; a++)
        {
            if (B[a].rows()!=hi-lo || B[a].columns()!=n)
                throw std::logic_error("DeltaFit_IBS: a block's point-set gradient is not (points x functions)");
            for (size_t g=lo; g<hi; g++) for (size_t i=0; i<n; i++) G[a](g,i)=B[a](g-lo,i);
        }
    };
#ifdef QCHEM_OPENMP
    if (const int nthreads=qchem::InnerThreads(); nthreads>1)
    {
        std::exception_ptr firstEx;
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t b=0; b<nblk; b++)
        {
            try { fill(b); }
            catch (...)
            {
                #pragma omp critical (xc_gradphi_throw)
                if (!firstEx) firstEx=std::current_exception();
            }
        }
        if (firstEx) std::rethrow_exception(firstEx);
        return G;
    }
#endif
    for (size_t b=0; b<nblk; b++) fill(b);
    return G;
}

// The shared GRADIENT image records of one lattice basis on my points: chunked as BuildImages, each chunk's three records appended in
// chunk order, so they are identical at any thread count.
static std::array<PointImages,3> BuildGradImages(const BlochImageSource& src, const rvec3vec_t& R)
{
    const size_t npts=R.size();
    if (npts==0) throw std::logic_error("DeltaFit_IBS: a gradient image record over an empty point set");
    const size_t nchunk=std::max<size_t>(1, npts/256);
    const size_t nblk  =(npts+nchunk-1)/nchunk;
    std::vector<std::array<PointImages,3>> parts(nblk);
    ForEachIndex(nblk, [&](size_t b)
    {
        const size_t lo=b*nchunk, hi=std::min(npts, lo+nchunk);
        rvec3vec_t sub(hi-lo);
        for (size_t g=lo; g<hi; g++) sub[g-lo]=R[g];
        parts[b]=src.MakePointGradientImages(sub);
    });
    std::array<PointImages,3> all=std::move(parts[0]);
    for (size_t b=1; b<nblk; b++) for (size_t a=0; a<3; a++) {all[a].Append(parts[b][a]); parts[b][a]=PointImages();}
    return all;
}

template <class T> auto DeltaFit_IBS<T>::GradImages(const BlochImageSource& src) const -> std::shared_ptr<const GradImageRecords>
{
    auto build=[this,&src]
    {
        qchem::report::Timed timed("setup: XC-mesh grad-Phi images (one record per direction, shared across k)");
        auto im=std::make_shared<const GradImageRecords>(BuildGradImages(src, itsQuad.GetMesh()->Points()));
        report::Accumulate("cache", "deltaGradPhiImageBytes", (*im)[0].Bytes()+(*im)[1].Bytes()+(*im)[2].Bytes());
        return im;
    };
    if (itsStore) return itsStore->GradImages(src.ImageSource().Serial(), build);   // the run's store, as Images
    return itsGradImages.GetOrFill(src.ImageSource(), build);
}

// THE CHUNK-PHASED DENSE FILL (lane S 2026-12-02; OpenWork "the dense Φ / ∇Φ build re-enumerates every lattice image once per k").  The
// per-k build (MakePhiAt / MakeGradPhiAt -> BlochPointValues / BlochPointGradients) enumerates a chunk's k-INDEPENDENT lattice images and
// phases them at ONE k, so a run with nk blocks enumerated every image nk times (Li bcc k444: 64; the gdb stacks sat in MakePointImages).
// Here each point chunk's images are enumerated ONCE and phased into every listed block's rows.  BIT-IDENTICAL to the per-k build: that
// build IS PointImages::Bloch of the same chunk at that block's phases (Orbital_IBS::BlochPointValues), and a row depends only on its own
// point, so neither the chunking nor the thread count can move a bit.  A real TRIM block takes the real part, exactly as Rows does (its
// phases are ±1).  Transient: one chunk's images per thread, never the whole record (Li k666's would be ~20 GB).
template <class T> void DeltaFit_IBS<T>::FillAcrossK(const PhiTableStore::Key& key, bool gradient) const
{
    const auto it=itsRosters.find(key.source);
    if (it==itsRosters.end() || !itsStore) return;
    const KRoster& ro=it->second;
    if (std::none_of(ro.blocks.begin(), ro.blocks.end(), [&](const KSibling& b){return b.key==key;})) return;
    itsStore->FillAcrossK(key.source, gradient, [&]{ChunkPhasedFill(ro, gradient);});
}

template <class T> void DeltaFit_IBS<T>::ChunkPhasedFill(const KRoster& ro, bool gradient) const
{
    qchem::report::Timed timed(gradient ? "setup: XC-mesh grad-Phi tables" : "setup: XC-mesh Phi tables");
    const rvec3vec_t& R=itsQuad.GetMesh()->Points();
    const size_t npts=R.size(), nd= gradient ? 3 : 1, nb=ro.blocks.size();
    std::vector<std::array<mat_t<dcmplx>,3>> C(nb);
    std::vector<std::array<mat_t<double>,3>> Rr(nb);
    for (size_t s=0; s<nb; s++)
        for (size_t a=0; a<nd; a++)
            if (ro.blocks[s].key.real) Rr[s][a]=mat_t<double>(npts, ro.blocks[s].cols);
            else                       C [s][a]=mat_t<dcmplx>(npts, ro.blocks[s].cols);
    const size_t nchunk=std::max<size_t>(1, npts/256), nblk=(npts+nchunk-1)/nchunk;   // MakePhiAt's chunks
    ForEachIndex(nblk, [&](size_t b)
    {
        const size_t lo=b*nchunk, hi=std::min(npts, lo+nchunk);
        if (lo>=hi) return;
        rvec3vec_t sub(hi-lo);
        for (size_t g=lo; g<hi; g++) sub[g-lo]=R[g];
        std::array<PointImages,3> im;
        if (gradient) im=ro.src->MakePointGradientImages(sub);
        else          im[0]=ro.src->MakePointImages(sub);
        for (size_t a=0; a<nd; a++)
            if (im[a].Offsets()!=ro.offsets)
                throw std::logic_error("DeltaFit_IBS: a chunk's image record enumerates other cell offsets than the roster's phases were made for");
        for (size_t s=0; s<nb; s++)
        {
            const KSibling& k=ro.blocks[s];
            for (size_t a=0; a<nd; a++)
            {
                if (im[a].NumFunctions()!=k.cols)
                    throw std::logic_error("DeltaFit_IBS: block '"+k.key.block+"' has "+std::to_string(k.cols)+" functions, its image source "
                                           +std::to_string(im[a].NumFunctions()));
                const mat_t<dcmplx> B=im[a].Bloch(k.phases, 0, hi-lo);
                if (k.key.real) for (size_t g=lo; g<hi; g++) for (size_t i=0; i<k.cols; i++) Rr[s][a](g,i)=std::real(B(g-lo,i));
                else            for (size_t g=lo; g<hi; g++) for (size_t i=0; i<k.cols; i++) C [s][a](g,i)=B(g-lo,i);
            }
        }
    });
    for (size_t s=0; s<nb; s++)
    {
        const KSibling& k=ro.blocks[s];
        const double bytes=double(nd)*double(npts)*double(k.cols)*(k.key.real ? sizeof(double) : sizeof(dcmplx));
        if (gradient)
        {
            report::Accumulate("cache", "deltaGradPhiBytes", bytes);
            if (k.key.real) itsStore->DepositGrad<double>(k.key, std::move(Rr[s]));
            else            itsStore->DepositGrad<dcmplx>(k.key, std::move(C[s]));
        }
        else
        {
            report::Accumulate("cache", "deltaPhiBytes", bytes);
            report::Accumulate("cache", "deltaPhiEntries", 1.0);
            if (k.key.real) {ReportPhiSparsity(Rr[s][0], *itsQuad.GetMesh()); itsStore->Deposit<double>(k.key, std::move(Rr[s][0]));}
            else            {ReportPhiSparsity(C [s][0], *itsQuad.GetMesh()); itsStore->Deposit<dcmplx>(k.key, std::move(C [s][0]));}
        }
    }
}


// THE FOLD ROSTER (D-IRREPFOLD-FORWARD, lane B 2026-12-05): the SALC twin of the k roster above.  A SALC block's functions are its raw basis's
// times its columns O_Γ, so the raw basis is evaluated ONCE per point chunk and every member's rows are taken from that (FromParent), instead
// of each member evaluating the whole raw basis at every point.  Each chunk writes its own rows of every member, so the tables are identical
// at any thread count; against the per-block build (Oᵀχ(r) per point) they differ by the re-ordered sum only.
template <class T> void DeltaFit_IBS<T>::UseFolds(const std::vector<const Orbital_1E_IBS<double>*>& blocks, const FoldOf& foldOf)
{
    itsFoldRosters.clear();
    itsFoldDomainOf.clear();
    if (!foldOf) return;
    std::map<std::array<uint64_t,2>, std::vector<FoldMember>> rosters;
    for (const Orbital_1E_IBS<double>* b : blocks)
    {
        if (!b) throw std::logic_error("DeltaFit_IBS::UseFolds: a null block");
        const IrrepFoldForward<double>* f=foldOf(*b);
        if (!f) continue;
        const std::array<uint64_t,2> dom=f->FoldDomain();
        if (dom[0]==0) continue;
        rosters[dom].push_back(FoldMember{b->Instance().Serial(), f, b->GetNumFunctions()});
    }
    for (auto& [dom, members] : rosters)
    {
        if (members.size()<2) continue;   // a domain of one gains nothing: that block fills alone
        for (const FoldMember& m : members) itsFoldDomainOf[m.serial]=dom;
        report::Accumulate("cache", "deltaPhiFoldedBlocks", double(members.size()));
        itsFoldRosters[dom]=std::move(members);
    }
}

namespace {
//! Every member's (npts x cols) tables of one fold domain, \a nd per member (1: Φ; 3: ∂_aΦ), the parent evaluated once per point chunk.
template <class Member, class Parent>
std::vector<std::array<mat_t<double>,3>> FoldFill(const std::vector<Member>& members, const rvec3vec_t& R, size_t nd, Parent parent)
{
    const size_t npts=R.size(), nb=members.size();
    std::vector<std::array<mat_t<double>,3>> out(nb);
    for (size_t s=0; s<nb; s++) for (size_t a=0; a<nd; a++) out[s][a]=mat_t<double>(npts, members[s].cols);
    const size_t nchunk=std::max<size_t>(1, npts/256), nblk=(npts+nchunk-1)/nchunk;   // MakePhiAt's chunks
    ForEachIndex(nblk, [&](size_t b)
    {
        const size_t lo=b*nchunk, hi=std::min(npts, lo+nchunk);
        if (lo>=hi) return;
        rvec3vec_t sub(hi-lo);
        for (size_t g=lo; g<hi; g++) sub[g-lo]=R[g];
        const std::array<mat_t<double>,3> P=parent(*members[0].fold, sub);   // the raw basis, ONCE for every member
        for (size_t s=0; s<nb; s++)
            for (size_t a=0; a<nd; a++)
            {
                const mat_t<double> B=members[s].fold->FromParent(P[a]);
                if (B.rows()!=hi-lo || B.columns()!=members[s].cols)
                    throw std::logic_error("DeltaFit_IBS: a folded block's rows are not (points x its functions)");
                for (size_t g=lo; g<hi; g++) for (size_t i=0; i<members[s].cols; i++) out[s][a](g,i)=B(g-lo,i);
            }
    });
    return out;
}
} // namespace

template <class T> std::shared_ptr<const mat_t<double>> DeltaFit_IBS<T>::FoldedPhi(const Orbital_1E_IBS<double>& orb) const
{
    const auto d=itsFoldDomainOf.find(orb.Instance().Serial());
    if (d==itsFoldDomainOf.end()) return nullptr;
    std::lock_guard<std::mutex> lock(itsFoldLock.m);
    if (!itsFoldPhi.contains(orb.Instance().Serial()))
    {
        const std::vector<FoldMember>& members=itsFoldRosters.at(d->second);
        std::vector<std::array<mat_t<double>,3>> tables;
        {
            qchem::report::Timed timed("setup: XC-mesh Phi tables");
            tables=FoldFill(members, itsQuad.GetMesh()->Points(), 1,
                            [](const IrrepFoldForward<double>& f, const rvec3vec_t& sub){return std::array<mat_t<double>,3>{f.ParentPointValues(sub)};});
        }
        for (size_t s=0; s<members.size(); s++)
        {
            ReportPhiSparsity(tables[s][0], *itsQuad.GetMesh());
            report::Accumulate("cache", "deltaPhiBytes",   double(tables[s][0].rows())*double(tables[s][0].columns())*sizeof(double));
            report::Accumulate("cache", "deltaPhiEntries", 1.0);
            itsFoldPhi[members[s].serial]=std::make_shared<const mat_t<double>>(std::move(tables[s][0]));
        }
    }
    return itsFoldPhi.at(orb.Instance().Serial());
}

template <class T> auto DeltaFit_IBS<T>::FoldedGrad(const Orbital_1E_IBS<double>& orb) const -> std::shared_ptr<const GradRows<double>>
{
    const auto d=itsFoldDomainOf.find(orb.Instance().Serial());
    if (d==itsFoldDomainOf.end()) return nullptr;
    std::lock_guard<std::mutex> lock(itsFoldLock.m);
    if (!itsFoldGrad.contains(orb.Instance().Serial()))
    {
        const std::vector<FoldMember>& members=itsFoldRosters.at(d->second);
        std::vector<std::array<mat_t<double>,3>> tables;
        {
            qchem::report::Timed timed("setup: XC-mesh grad-Phi tables");
            tables=FoldFill(members, itsQuad.GetMesh()->Points(), 3,
                            [](const IrrepFoldForward<double>& f, const rvec3vec_t& sub){return f.ParentPointGradients(sub);});
        }
        for (size_t s=0; s<members.size(); s++)
        {
            report::Accumulate("cache", "deltaGradPhiBytes", 3.0*double(tables[s][0].rows())*double(tables[s][0].columns())*sizeof(double));
            itsFoldGrad[members[s].serial]=std::make_shared<const GradRows<double>>(std::move(tables[s]));
        }
    }
    return itsFoldGrad.at(orb.Instance().Serial());
}

// ONE OF TWO REALIZATIONS, the one the block's Φ takes (Table's own test): the shared records on the images route, else the dense tables.
template <class T> template <class U> auto DeltaFit_IBS<T>::GradTable(const Orbital_1E_IBS<U>& orb) const -> const GradPhiRows<U>&
{
    return GradCache<U>().GetOrFill(orb.Instance(), [this,&orb]
    {
        if (std::is_same_v<U,double> && itsRealValues)
            throw std::logic_error("DeltaFit_IBS: this basis's factory evaluates its blocks itself (the atom's radial route), and that route "
                                   "has no density gradient yet -- a GGA on it should have been refused (policy GGARoute)");
        GradPhiRows<U> G;
        if (itsRealization==PhiRealization::Images && itsImageSourceOf)
            if (const BlochImageSource* src=itsImageSourceOf(orb); src && src->CanMakePointImages())
            {
                G.images=GradImages(*src);
                G.phases=src->ImagePhases((*G.images)[0]);
                for (const auto& r : *G.images)
                    if (r.NumFunctions()!=orb.GetNumFunctions() || r.NumPoints()!=itsQuad.GetMesh()->size())
                        throw std::logic_error("DeltaFit_IBS: a block's gradient image record is not (my points x its functions)");
                return G;
            }
        if constexpr (std::is_same_v<U,double>)   // a SALC block listed by the factory's fold step (as Table)
            if (auto folded=FoldedGrad(orb)) {G.dense=std::move(folded); return G;}
        auto build=[&]
        {
            GradRows<U> D=MakeGradPhiAt<U>(orb, itsQuad.GetMesh()->Points());
            report::Accumulate("cache", "deltaGradPhiBytes", 3.0*double(D[0].rows())*double(D[0].columns())*sizeof(U));
            return D;
        };
        if (const auto key=StoreKey(orb))                                                         // the run's store
        {
            FillAcrossK(*key, true);    // as Table: every k-block over this source at once, when it is on a roster
            G.dense=itsStore->template Grad<U>(*key, orb.GetNumFunctions(), build);
        }
        else                              G.dense=std::make_shared<const GradRows<U>>(build());
        return G;
    });
}

template <class T> template <class U> auto DeltaFit_IBS<T>::GradBatch(const GradPhiRows<U>& G, size_t lo, size_t hi) const -> GradRows<U>
{
    GradRows<U> B;
    for (size_t a=0; a<3; a++)
    {
        if (G.IsDense()) {B[a]=mat_t<U>(blazem::submatrix(G.Dense()[a], lo, size_t(0), hi-lo, G.Dense()[a].columns())); continue;}
        mat_t<dcmplx> C=(*G.images)[a].Bloch(G.phases, lo, hi);
        if constexpr (std::is_same_v<U,dcmplx>) B[a]=std::move(C);
        else
        {
            B[a]=mat_t<double>(C.rows(), C.columns());   // a TRIM block: the phases are exactly ±1, the imaginary parts exactly 0 (as Rows)
            for (size_t i=0;i<C.rows();i++) for (size_t j=0;j<C.columns();j++) B[a](i,j)=std::real(C(i,j));
        }
    }
    return B;
}

template <class T> template <class U> const PairProjection<U>& DeltaFit_IBS<T>::GradTensor(const Orbital_DFT_IBS<U,T>& orb) const
{
    return GradTensorCache<U>().GetOrFill(orb.Instance(), [this,&orb]
    {
        const PhiRows<U>* P=nullptr;
        if constexpr (std::is_same_v<U,double>) P=&Table(itsPhiR, orb);
        else                                    P=&Table(itsPhi , orb);
        const GradPhiRows<U>& G=GradTable<U>(orb);   // address-stable: the slots and this record share the block's key
        PairProjection<U> g;
        g.applyRaw       =[this,P,&G](const hmat_t<U>& D){return GradForward<U>(*P, G, D);};
        g.applyRawAdjoint=[this,P,&G](const rvec_t& c)   {return GradAdjoint<U>(*P, G, c);};
        return g;
    });
}

// [∇ρ]_{aN+g} = 2 Re Σ_i ∂_aΦ_gi conj([Φ D]_gi).  Dense: the same row batches, threaded, Φ D by explicit BLAS per batch.  Images: per row batch, threaded over
// batches (each writes its own rows).
template <class T> template <class U> rvec_t DeltaFit_IBS<T>::GradForward(const PhiRows<U>& P, const GradPhiRows<U>& G, const hmat_t<U>& D) const
{
    const size_t npts=P.NumRows(), n=P.NumCols();
    if (D.rows()!=n) throw std::invalid_argument("DeltaFit_IBS::GradForward: D is not over the block's functions");
    qchem::report::Timed timed("scf: XC-mesh grad-rho sampling (all iterations)");
    rvec_t out(3*npts, 0.0);
    const mat_t<U> Dm(D);   // a plain D keeps the GEMM BLAS-dispatchable (see ForwardDenseT)
    auto rows=[&](const mat_t<U>& Pb, const GradRows<U>& Gb, size_t lo)
    {
        const mat_t<U> PD=Pb*Dm;   // (Phi D)_gi
        for (int a=0; a<3; a++)
            for (size_t g=0; g<PD.rows(); g++)
            {
                U acc{};
                for (size_t i=0; i<n; i++)
                    if constexpr (std::is_same_v<U,dcmplx>) acc+=Gb[a](g,i)*std::conj(PD(g,i));
                    else                                    acc+=Gb[a](g,i)*PD(g,i);
                out[a*npts+lo+g]=2.0*std::real(acc);   // grad(chi_i conj chi_j): two conjugate halves for a Hermitian D
            }
    };
    if (P.IsDense() && G.IsDense())
    {
        // The dense tables: the same fixed row batches as the images branch, threaded, each batch's Phi D one explicit BLAS slab product
        // into its own rows of PD (no copy of the table).  Row g of the output depends on row g alone: bit-identical at any thread count
        // (lane A 2026-12-17: this loop was serial, ~0.9 s of a 7 s LiCoO2 DZVP iteration at 8 threads).
        const mat_t<U>& Pd=P.Dense();
        const GradRows<U>& Gd=G.Dense();
        mat_t<U> PD(npts, n, U(0.0));
        const size_t nbat=(npts+kRowBatch-1)/kRowBatch;
        ForEachIndex(nbat, [&](size_t b)
        {
            const size_t lo=b*kRowBatch, hi=std::min(npts, lo+kRowBatch);
            blasm::AddSlabProduct(PD, Pd, Dm, lo, hi);
            for (int a=0; a<3; a++)
                for (size_t g=lo; g<hi; g++)
                {
                    U acc{};
                    for (size_t i=0; i<n; i++)
                        if constexpr (std::is_same_v<U,dcmplx>) acc+=Gd[a](g,i)*std::conj(PD(g,i));
                        else                                    acc+=Gd[a](g,i)*PD(g,i);
                    out[a*npts+g]=2.0*std::real(acc);
                }
        });
        return out;
    }
    const size_t nbat=(npts+kRowBatch-1)/kRowBatch;
    ForEachIndex(nbat, [&](size_t b)
    {
        const size_t lo=b*kRowBatch, hi=std::min(npts, lo+kRowBatch);
        rows(Rows(P, lo, hi), GradBatch(G, lo, hi), lo);
    });
    return out;
}

// H = M + M†, M = Φ† C, C_gi = w_g Σ_a c_{aN+g} ∂_aΦ_gi.  Dense: the fixed row partition (GroupedAdjoint).  Images: Σ over row batches, each group of batches
// summed in order into its own partial and the partials added in group order (kAdjointGroups): identical at any thread count.
template <class T> template <class U> hmat_t<U> DeltaFit_IBS<T>::GradAdjoint(const PhiRows<U>& P, const GradPhiRows<U>& G, const rvec_t& c) const
{
    const size_t npts=P.NumRows(), n=P.NumCols();
    if (c.size()!=3*npts) throw std::invalid_argument("DeltaFit_IBS::GradAdjoint: the field is not three components on my points");
    const rvec_t& w=itsQuad.GetMesh()->Weights();
    qchem::report::Timed timed("scf: XC-mesh quadrature H_xc gradient part (all iterations)");
    // C_qi for the rows [lo, hi) of a (batch of the) table, into rows [at, at + hi - lo) of C.
    auto fillC=[&](mat_t<U>& C, const GradRows<U>& Gb, size_t lo, size_t hi, size_t at)
    {
        for (size_t g=lo; g<hi; g++)
        {
            const size_t q=g-lo+at;
            const double cx=w[g]*c[g], cy=w[g]*c[npts+g], cz=w[g]*c[2*npts+g];
            for (size_t i=0; i<n; i++) C(q,i)=cx*Gb[0](q,i)+cy*Gb[1](q,i)+cz*Gb[2](q,i);
        }
    };
    mat_t<U> M;
    if (P.IsDense() && G.IsDense())   // the fixed row partition, threaded, each group's slab one explicit BLAS product (GroupedAdjoint)
    {
        const GradRows<U>& Gd=G.Dense();
        mat_t<U> C(npts, n);
        M=GroupedAdjoint(P.Dense(), C, [&](size_t lo, size_t hi){fillC(C, Gd, lo, hi, lo);});
    }
    else
    {
        const size_t nbat=(npts+kRowBatch-1)/kRowBatch;
        const size_t ngrp=std::max<size_t>(1, std::min(kAdjointGroups, nbat));
        std::vector<mat_t<U>> parts(ngrp, mat_t<U>(n, n, U(0.0)));
        ForEachIndex(ngrp, [&](size_t gi)
        {
            const size_t b0=gi*nbat/ngrp, b1=(gi+1)*nbat/ngrp;
            for (size_t b=b0; b<b1; b++)
            {
                const size_t lo=b*kRowBatch, hi=std::min(npts, lo+kRowBatch);
                const mat_t<U> Pb=Rows(P, lo, hi);
                const GradRows<U> Gb=GradBatch(G, lo, hi);
                mat_t<U> C(hi-lo, n);
                fillC(C, Gb, lo, hi, 0);
                blasm::AddAdjointProduct(parts[gi], Pb, C, 0, hi-lo);   // M_ij += sum_g conj(Phi_gi) C_gj, explicit BLAS
            }
        });
        M=std::move(parts[0]);
        for (size_t gi=1; gi<ngrp; gi++) M+=parts[gi];
    }
    hmat_t<U> H(n);
    for (size_t i=0; i<n; i++)
        for (size_t j=i; j<n; j++)
            if constexpr (std::is_same_v<U,dcmplx>) H(i,j)=M(i,j)+std::conj(M(j,i));
            else                                    H(i,j)=M(i,j)+M(j,i);
    return H;
}

// THE TRANSITION PAIR'S GRADIENT (GGA stage 6): the product rule on the two tables, bra's ∂Φ beside ket's Φ and the reverse.  Dense: the
// former whole-table products, unchanged.  Images: the same per row batch (forward over disjoint rows; adjoint over the fixed group
// partition), identical at any thread count.
template <class T> cvec_t DeltaFit_IBS<T>::TransitionGradForwardImp(const Orbital_DFT_IBS<dcmplx,dcmplx>& bra, const Orbital_DFT_IBS<dcmplx,dcmplx>& ket,
                                                              const mat_t<dcmplx>& dD) const
{
    if constexpr (!std::is_same_v<T,dcmplx>) throw std::logic_error("DeltaFit_IBS::TransitionGradForward: a transition pair is periodic");
    else
    {
        qchem::report::Timed timed("response: XC-mesh transition grad forward");
        const PhiRows<dcmplx>& Pb=Table(itsPhi, bra);
        const PhiRows<dcmplx>& Pk=Table(itsPhi, ket);
        if (dD.rows()!=Pb.NumCols() || dD.columns()!=Pk.NumCols())
            throw std::invalid_argument("DeltaFit_IBS::TransitionGradForward: δD is not bra x ket");
        const GradPhiRows<dcmplx>& Gb=GradTable<dcmplx>(bra);
        const GradPhiRows<dcmplx>& Gk=GradTable<dcmplx>(ket);
        const size_t npts=Pk.NumRows(), nk=Pk.NumCols();
        cvec_t out(3*npts);
        auto rows=[&](const mat_t<dcmplx>& Pbb, const mat_t<dcmplx>& Pkb, const GradRows<dcmplx>& Gbb, const GradRows<dcmplx>& Gkb, size_t lo)
        {
            const mat_t<dcmplx> PD=Pbb*dD;
            for (int a=0; a<3; a++)
            {
                const mat_t<dcmplx> GD=Gbb[a]*dD;
                for (size_t g=0; g<PD.rows(); g++)
                {
                    dcmplx acc=0.0;
                    for (size_t j=0; j<nk; j++) acc+=GD(g,j)*std::conj(Pkb(g,j))+PD(g,j)*std::conj(Gkb[a](g,j));
                    out[a*npts+lo+g]=acc;
                }
            }
        };
        if (Pb.IsDense() && Pk.IsDense() && Gb.IsDense() && Gk.IsDense()) {rows(Pb.Dense(), Pk.Dense(), Gb.Dense(), Gk.Dense(), 0); return out;}
        const size_t nbat=(npts+kRowBatch-1)/kRowBatch;
        ForEachIndex(nbat, [&](size_t b)
        {
            const size_t lo=b*kRowBatch, hi=std::min(npts, lo+kRowBatch);
            rows(Rows(Pb, lo, hi), Rows(Pk, lo, hi), GradBatch(Gb, lo, hi), GradBatch(Gk, lo, hi), lo);
        });
        return out;
    }
}
template <class T> mat_t<dcmplx> DeltaFit_IBS<T>::TransitionGradAdjointImp(const Orbital_DFT_IBS<dcmplx,dcmplx>& bra, const Orbital_DFT_IBS<dcmplx,dcmplx>& ket,
                                                                     const cvec_t& W) const
{
    if constexpr (!std::is_same_v<T,dcmplx>) throw std::logic_error("DeltaFit_IBS::TransitionGradAdjoint: a transition pair is periodic");
    else
    {
        qchem::report::Timed timed("response: XC-mesh transition grad adjoint");
        const PhiRows<dcmplx>& Pb=Table(itsPhi, bra);
        const PhiRows<dcmplx>& Pk=Table(itsPhi, ket);
        const GradPhiRows<dcmplx>& Gb=GradTable<dcmplx>(bra);
        const GradPhiRows<dcmplx>& Gk=GradTable<dcmplx>(ket);
        const rvec_t& w=itsQuad.GetMesh()->Weights();
        const size_t npts=Pk.NumRows(), nb=Pb.NumCols(), nk=Pk.NumCols();
        if (W.size()!=3*npts) throw std::invalid_argument("DeltaFit_IBS::TransitionGradAdjoint: the field is not three components on my points");
        // h = B^dagger Phi^ket + Phi^bra^dagger C,  B_gi = sum_a conj(w_g W_ag) d_a Phi^bra_gi,  C_gj = sum_a w_g W_ag d_a Phi^ket_gj.
        auto part=[&](const mat_t<dcmplx>& Pbb, const mat_t<dcmplx>& Pkb, const GradRows<dcmplx>& Gbb, const GradRows<dcmplx>& Gkb, size_t lo)
        {
            const size_t m=Pkb.rows();
            mat_t<dcmplx> B(m, nb), C(m, nk);
            for (size_t q=0; q<m; q++)
            {
                const size_t g=lo+q;
                const dcmplx wx=w[g]*W[g], wy=w[g]*W[npts+g], wz=w[g]*W[2*npts+g];
                for (size_t i=0; i<nb; i++) B(q,i)=std::conj(wx)*Gbb[0](q,i)+std::conj(wy)*Gbb[1](q,i)+std::conj(wz)*Gbb[2](q,i);
                for (size_t j=0; j<nk; j++) C(q,j)=wx*Gkb[0](q,j)+wy*Gkb[1](q,j)+wz*Gkb[2](q,j);
            }
            return mat_t<dcmplx>(blazem::trans(blazem::conj(B))*Pkb + blazem::trans(blazem::conj(Pbb))*C);
        };
        if (Pb.IsDense() && Pk.IsDense() && Gb.IsDense() && Gk.IsDense()) return part(Pb.Dense(), Pk.Dense(), Gb.Dense(), Gk.Dense(), 0);
        const size_t nbat=(npts+kRowBatch-1)/kRowBatch;
        const size_t ngrp=std::max<size_t>(1, std::min(kAdjointGroups, nbat));
        std::vector<mat_t<dcmplx>> parts(ngrp, mat_t<dcmplx>(nb, nk, dcmplx(0.0)));
        ForEachIndex(ngrp, [&](size_t gi)
        {
            const size_t b0=gi*nbat/ngrp, b1=(gi+1)*nbat/ngrp;
            for (size_t b=b0; b<b1; b++)
            {
                const size_t lo=b*kRowBatch, hi=std::min(npts, lo+kRowBatch);
                parts[gi]+=part(Rows(Pb, lo, hi), Rows(Pk, lo, hi), GradBatch(Gb, lo, hi), GradBatch(Gk, lo, hi), lo);
            }
        });
        mat_t<dcmplx> h=std::move(parts[0]);
        for (size_t gi=1; gi<ngrp; gi++) h+=parts[gi];
        return h;
    }
}

template class DeltaFit_IBS<dcmplx>;
template class DeltaFit_IBS<double>;
// The gradient tensor's member templates, one per (fit axis, block scalar) the faces serve (a class instantiation does not reach them).
template const PairProjection<double>& DeltaFit_IBS<double>::GradTensor<double>(const Orbital_DFT_IBS<double,double>&) const;
template const PairProjection<dcmplx>& DeltaFit_IBS<dcmplx>::GradTensor<dcmplx>(const Orbital_DFT_IBS<dcmplx,dcmplx>&) const;
template const PairProjection<double>& DeltaFit_IBS<dcmplx>::GradTensor<double>(const Orbital_DFT_IBS<double,dcmplx>&) const;
// The real-TRIM record of the Bloch fit (RealTensor, inline in the interface, reaches it from other TUs): named here so it is emitted.
template const PairProjection<double>& DeltaFit_IBS<dcmplx>::Tensor<double>(const InstanceSlotMap<PairProjection<double>>&,
                                                                           const InstanceSlotMap<PhiRows<double>>&, const Orbital_1E_IBS<double>&) const;

} //namespace
