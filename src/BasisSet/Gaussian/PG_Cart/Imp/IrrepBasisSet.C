// File: BasisSet.C  Polarized Gaussian basis set, for MO calculations.
module qchem.BasisSet.Gaussian.PG_Cart;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;
import qchem.BasisSet.Gaussian.Point.BasisFiles;   // the auto fit-basis files (path owned by BasisFiles)
import qchem.BasisSet;
import qchem.Structure;
import qchem.UnitCell;   // UnitCell (CollocateDensity grid<->cell map)
import qchem.Symmetry.Unit;
import qchem.BasisSet.Gaussian.PG_Cart.Symmetry;   // ExtractAoLMultiplets(const PGData&) -- for GetAoLMultiplets()
import qchem.Blaze;
import qchem.Constants;   // π: the Contraction's primitive norms
import qchem.Factorials;   // DoubleFactorial: the same norms
import qchem.LatticePoints;   // LatticePointsInSphere (V-STRUCTURE-ISP F2: images off the cell)
import qchem.Timing;      // report::Timed / TimingWindow (the timing ledger)
import qchem.Parallel;        // InnerThreads (QCHEM_OPENMP_THREADS): the molecular point-set pullback is per-point-chunk parallel
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Internal.HermiteDensity;   // the exact Hartree energy of a D

namespace qchem::BasisSet::Gaussian::PG_Cart
{
using namespace ::qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD;  // Cartesian glue moved out to PG_Cart_MnD

template <class T> T Max(const std::vector<T>& v)
{
    return *std::max_element(v.begin(), v.end());
}

std::vector<Polarization> MakePolarizations(const std::vector<int>& Ls)
{
    std::vector<Polarization> ret;
    for (std::vector<int>::const_iterator bl(Ls.begin()); bl!=Ls.end(); bl++)
        for(int m=0; m<=*bl; m++)
            for(int l=0; l<=*bl-m; l++)
                ret.push_back(Polarization(*bl-m-l,l,m));

    return ret;
}
std::vector<Polarization> MakePolarizations(int L)
{
    std::vector<Polarization> ret;
        for(int m=0; m<=L; m++)
            for(int l=0; l<=L-m; l++)
                ret.push_back(Polarization(L-m-l,l,m));

    return ret;
}

//----------------------------------------------------------------
//
//  Common implementation for orbital and fit basis sets.
//
IrrepBasisSet::IrrepBasisSet(const std::shared_ptr<BasisCache>& cache, Reader* bsr, const Structure* cl)
    : IrrepBasisSetImp<double>(sym_t(new UnitQN), cache)
{
    //
    //  Read in all the radial functions (contracted or single Gaussians) and their l-sets (ReadContractions: a shared-exponent
    //  LMultiplet of another l is its own block, for orbital and fit bases alike).
    //
    std::vector<ReadContraction> contractions=ReadContractions(*bsr, *cl, false);
    std::vector<std::unique_ptr<GaussianRF>> radials;
    std::vector<std::vector<int> >    Ls;
    for (auto& sh : contractions) { radials.push_back(std::move(sh.rf)); Ls.push_back(sh.Ls); }

//
//  Automatically build the basis set from a list of atoms and a basis function reader.
//
    int i=0;
    for (auto& r:radials)
    {
        Block* bfb=new Block(r.release());   // hand ownership of the radial to the Block (Block deletes it)
        for (auto& p:MakePolarizations(Ls[i]))
        {
            bfb->Add(p);
        }
        itsBlocks.push_back(std::unique_ptr<Block>(bfb));
        i++;
    }
    
    std::vector<const Block*> bls;
    for (auto& bl:itsBlocks) bls.push_back(bl.get());
    PGData::Init(bls, this->Cache().Primitives());   // the parent's primitive store (S5)
};

IrrepBasisSet::IrrepBasisSet(const std::shared_ptr<BasisCache>& cache, const rvec_t& es, size_t LMax, const Structure* cl)
    : IrrepBasisSetImp<double>(sym_t(new UnitQN), cache)
{
    for (const Site& atom : cl->Sites())
    {
        for (size_t L=0;L<=LMax;L++)
        {
            std::vector<Polarization> Ps=MakePolarizations(L);
            for (auto e:es)
            {
                GaussianRF* r=new GaussianRF(e,atom.R,L);
                Block* bfb=new Block(r);
                for (auto& p:Ps)
                {
                    bfb->Add(p);
                }
                itsBlocks.push_back(std::unique_ptr<Block>(bfb));
            }
            
        }
    }
    std::vector<const Block*> bls;
    for (auto& bl:itsBlocks) bls.push_back(bl.get());
    PGData::Init(bls, this->Cache().Primitives());   // the parent's primitive store (S5)
}
// Contracted LMultiplets from code (D-CONTRACTED-SHELL).  GaussianRF's contracted constructor takes a basis file's coefficients, on
// primitives normalised as x^l e^{-alpha r^2}, and folds that norm back in; so a RAW coefficient c_i enters as c_i / N_i with
//   N_i^{-2} = \int x^{2l} e^{-2 alpha r^2} d^3r = (pi/(2 alpha))^{3/2} (2l-1)!! / (4 alpha)^l.
IrrepBasisSet::IrrepBasisSet(const std::shared_ptr<BasisCache>& cache, const std::vector<ContractedLMultiplet>& lMultiplets)
    : IrrepBasisSetImp<double>(sym_t(new UnitQN), cache)
{
    for (const ContractedLMultiplet& sh : lMultiplets)
    {
        if (sh.l<0 || sh.exponents.size()==0 || sh.coefficients.size()!=sh.exponents.size())
            throw std::invalid_argument("PG_Cart::IrrepBasisSet: a Contraction needs l >= 0 and one coefficient per exponent (l="
                                        +std::to_string(sh.l)+", "+std::to_string(sh.exponents.size())+" exponents, "
                                        +std::to_string(sh.coefficients.size())+" coefficients)");
        const double dfact=DoubleFactorial(2*sh.l-1);
        rvec_t c(sh.exponents.size());
        for (size_t i=0;i<c.size();i++)
        {
            const double a=sh.exponents[i];
            if (!(a>0.0)) throw std::invalid_argument("PG_Cart::IrrepBasisSet: a Contraction's exponent "+std::to_string(a)+" is not positive");
            const double inv2=std::pow(π/(2.0*a),1.5)*dfact/std::pow(4.0*a,sh.l);   // N_i^{-2}
            c[i]=sh.coefficients[i]*std::sqrt(inv2);
        }
        Block* bfb=new Block(new GaussianRF(c, sh.exponents, sh.centre, sh.l));
        for (auto& p:MakePolarizations(sh.l)) bfb->Add(p);
        itsBlocks.push_back(std::unique_ptr<Block>(bfb));
    }
    std::vector<const Block*> bls;
    for (auto& bl:itsBlocks) bls.push_back(bl.get());
    PGData::Init(bls, this->Cache().Primitives());   // the parent's primitive store (S5)
}
// Single atom version
IrrepBasisSet::IrrepBasisSet(const std::shared_ptr<BasisCache>& cache, const rvec_t& es, size_t L)
    : IrrepBasisSetImp<double>(sym_t(new UnitQN), cache)
{
    std::vector<Polarization> Ps=MakePolarizations(L);
    for (auto e:es)
    {
        GaussianRF* r=new GaussianRF(e,rvec3_t(0,0,0),L);
        Block* bfb=new Block(r);
        for (auto& p:Ps)
        {
            bfb->Add(p);
        }
        itsBlocks.push_back(std::unique_ptr<Block>(bfb));
    }
    std::vector<const Block*> bls;
    for (auto& bl:itsBlocks) bls.push_back(bl.get());
    PGData::Init(bls, this->Cache().Primitives());   // the parent's primitive store (S5)
}
//----------------------------------------------------------------
//
//  SUBSET / prune constructor: copy \a bs's symmetry state, but take a SUBSET of its LMultiplets (\a theBlocks).
//  Deep-copies (Clone) the passed blocks so the new basis owns them, then re-flattens via PGData::Init -- so
//  the new basis has fewer functions (a vetted basis; doc/GPWPlan1.md §4a).  The blocks are Cloned, not moved,
//  so \a theBlocks may alias \a bs's own itsBlocks.
//
IrrepBasisSet::IrrepBasisSet(const IrrepBasisSet* bs, const bv_t& theBlocks)
    : IrrepBasisSetImp<double>(*bs)
{
    for (const auto& bl : theBlocks) itsBlocks.push_back(std::unique_ptr<Block>(bl->Clone()));
    std::vector<const Block*> bls;
    for (auto& bl : itsBlocks) bls.push_back(bl.get());
    PGData::Init(bls, this->Cache().Primitives());   // the parent's primitive store (S5)
}

IrrepBasisSet::~IrrepBasisSet() {};


rvec_t IrrepBasisSet::operator() (const rvec3_t& r) const
{
    rvec_t ret(size(), 0.0);   // ZERO-FILLED: a screened-out function is left at its exact value, 0
    // LMULTIPLET HOIST: the flattened (radial x polarization) layout stores an LMultiplet's components
    // CONSECUTIVELY over the SAME GaussianRF (PGData::Init), so the contracted radial -- the exp
    // calls, the whole cost of this loop -- is evaluated ONCE per LMultiplet instead of once per
    // component (6x on a d LMultiplet, 10x on an f).  Pure hoist: identical value, identical order.
    // This is THE pointwise basis sweep behind the atom-centred XC mesh's Phi tables (and every
    // molecular Becke-grid evaluation), so it is on the hot path of every mesh-quadrature run.
    //
    // MAGNITUDE SCREEN (2026-08-20): skip a function whose bound |chi_i| < 1e-10 at this distance
    // (PGData::Reaches -- one-time, geometry-fixed).  It matters because the PERIODIC caller
    // (GPW_Evaluator::Eval) runs this sweep ONCE PER LATTICE IMAGE per mesh point: the image list
    // reaches as far as the MOST diffuse function, so an alpha=36 Mn d LMultiplet was paying a contracted
    // exp() at 20+ bohr, where its value is ~e^-14000.  The test is a squared distance against a
    // cached radius; the skipped work is exp() and intpow().  This is the project's own discipline --
    // the magnitude screen is the only truncation, and 1e-10 sits far below the ~1e-4 quadrature error
    // of any mesh this feeds.
    // size() is VIRTUAL and lives across a .so boundary, so it is neither inlined nor hoisted by the
    // compiler -- as a loop CONDITION it cost 2.7% of run cycles (PGData::size + IrrepBasisSet::size +
    // the PLT thunk, measured 2026-08-20), comparable to the whole cart->spherical transform layer.
    // Hoisting is bit-identical: the basis cannot change size mid-sweep.
    const size_t      n    =size();
    const rvec_t&     reach=Reaches();
    const GaussianRF* last=nullptr;
    double            rad =0.0;
    for (size_t i=0;i<n;i++)
    {
        const GaussianRF& rf=*radials[i];
        rvec3_t dr=r-rf.GetCenter();
        if (dr.x*dr.x+dr.y*dr.y+dr.z*dr.z > reach[i]*reach[i]) continue;
        if (&rf!=last) { rad=rf(r); last=&rf; }
        ret[i]= ns[i]*pols[i](dr) * rad;
    }
    return ret;
}
rvec3vec_t IrrepBasisSet::Gradient   (const rvec3_t& r) const
{
    const size_t n=size();          // virtual + cross-.so: hoisted, same reason as operator() above
    rvec3vec_t ret(n);
    for (size_t i=0;i<n;i++)
    {
        const GaussianRF& rf=*radials[i];
        ret[i]= ns[i]*rf.Gradient(pols[i], r);   // Enzyme's (GaussianRF_AD.C)
    }
    return ret;
}

rvec3vec_t IrrepBasisSet::HessianTimes(const rvec3_t& r, const rvec3_t& v) const
{
    const size_t n=size();
    rvec3vec_t ret(n);
    for (size_t i=0;i<n;i++) ret[i]=ns[i]*radials[i]->HessianTimes(pols[i], r, v);   // Enzyme's (GaussianRF_AD.C)
    return ret;
}

// THE JETS of this block's functions on a slab of points riding with atom `owner` (GeometryOptimizationPlan §13.2): φ from operator(), ∇φ
// from Gradient(r) (the user's ruling, 2026-11-08; Enzyme's since 2026-11-09, GaussianRF_AD.C), and each function's centre matched to an atom of `st`.  The jet itself
// (φ, (centre, -∇φ), (owner, +∇φ)) is PointJets' to assemble.
Outcome<size_t,AutoDiff::NoGradient> IrrepBasisSet::Forward(const rvec3vec_t& pts, size_t owner, const Structure* st, qchem::BasisSet::CentreJets<double>& out) const
{
    if (!st) throw std::invalid_argument("PG_Cart::IrrepBasisSet::Forward: the jets need the structure (the atoms the functions sit on)");
    std::vector<rvec3_t> R; st->ForEachSite([&](int, const rvec3_t& r, bool){ R.push_back(r); });
    if (owner>=R.size()) throw std::out_of_range("PG_Cart::IrrepBasisSet::Forward: owner "+std::to_string(owner)+" of "+std::to_string(R.size())+" atoms");
    const size_t n=size();
    std::vector<size_t> centre(n);
    for (size_t i=0;i<n;i++)
    {
        const rvec3_t c=radials[i]->GetCenter();
        size_t best=R.size(); double d2=0.0;
        for (size_t A=0;A<R.size();A++) { const rvec3_t d=R[A]-c; const double e=d*d; if (best==R.size() || e<d2) {best=A; d2=e;} }
        if (best==R.size() || d2>1e-24) throw std::logic_error("PG_Cart::IrrepBasisSet::Forward: function "+std::to_string(i)+" sits on no atom of the structure");
        centre[i]=best;
    }
    auto t=CentreForward<double>::FillJets(out, owner, pts.size(), centre);
    for (size_t q=0;q<pts.size();q++)
    {
        const rvec_t     v=(*this)(pts[q]);
        const rvec3vec_t g=Gradient(pts[q]);
        for (size_t i=0;i<n;i++) { t.phi(q,i)=v[i]; t.grad[0](q,i)=g[i].x; t.grad[1](q,i)=g[i].y; t.grad[2](q,i)=g[i].z; }
    }
    return Outcome<size_t,AutoDiff::NoGradient>::Ok(pts.size());
}

std::string IrrepBasisSet::Name() const 
{
    return "Pol. Gaussian ";
}

//----------------------------------------------------------------
//
// Orbital PG basis set.
//
Orbital_IBS::Orbital_IBS(const std::shared_ptr<BasisCache>& cache, Reader* bsr, const Structure* cl)
    : IrrepBasisSet(cache,bsr,cl)
{};
Orbital_IBS::Orbital_IBS(const std::shared_ptr<BasisCache>& cache, const rvec_t& exponents, size_t L, const Structure* cl)
    : IrrepBasisSet(cache,exponents,L,cl)
{};
Orbital_IBS::Orbital_IBS(const std::shared_ptr<BasisCache>& cache, const rvec_t& exponents, size_t L)
    : IrrepBasisSet(cache,exponents,L)
{};
Orbital_IBS::Orbital_IBS(const std::shared_ptr<BasisCache>& cache, const std::vector<ContractedLMultiplet>& lMultiplets)
    : IrrepBasisSet(cache,lMultiplets)
{};
    
rFIT_CD_ABS* Orbital_IBS::CreateCDFitBasisSet(const Structure* cl, const FitRecipe_CD&) const
{
    // PLACEHOLDER until G2 step 1 (OpenWork "The Coulomb-fit default is a hidden policy" and G2 "An eps-sized Coulomb fit basis
    // SYNTHESIZED from the orbital basis"; user 2026-11-22).  The orbital basis is the factory for its own fit, and G2 replaces this
    // read with a fit DERIVED from the block's own exponents (products, thinned by pivoted Cholesky).  Until then this A1 read is
    // reached by TESTS only: a molecular run's Hartree is delta by default, and a stated Auxiliary is named in MoleculeSetup (policy
    // CoulombFit) and pre-filled into the run's CoulombFitSlot, so no production path asks here.
    // The A1 files support Z=1-54 (H-Te)  A2 version only go up to Zn
    Gaussian94Reader reader(BasisFile("A1_coul.bsd"));
    return new EFit_IBS(std::make_shared<BasisCache>(),&reader,cl,"A1_coul");   // a fit basis gets its OWN cache from its factory (S3a)
}
rFIT_SF_ABS* Orbital_IBS::CreateVxcFitBasisSet(const Structure* cl, const FitRecipe_Vxc& recipe) const
{
    const FitQuadrature* quad=recipe.quad;
    // PLACEHOLDER until G2 (the same OpenWork rows as CreateCDFitBasisSet above): reached by tests and by a deck stating xc.fit
    // Auxiliary (the default Vxc route is delta).  G2 derives it from the block's own exponents instead.
    // The A1 files support Z=1-54 (H-Te)  A2 version only go up to Zn
    if (!quad) throw std::invalid_argument("PG_Cart::Orbital_IBS::CreateVxcFitBasisSet: an Auxiliary Vxc fit projects on the run's quadrature, and none was handed in.  To fix: state FitRecipe_Vxc::quad, the run's quadrature from the point's mesh maker");
    Gaussian94Reader reader(BasisFile("A1_exch.bsd"));
    return new EFit_IBS(std::make_shared<BasisCache>(),&reader,cl,quad->GetMesh(),"A1_exch");
}
// Orbital_1E_IBS::GetAoLMultiplets: this orbital IBS IS-A PGData, so it hands its own Cartesian data to the extractor.
std::vector<Symmetry::Molecule::AoLMultiplet> Orbital_IBS::GetAoLMultiplets() const {return ExtractAoLMultiplets(*this);}

// Gaussian::LatticeSum1E: the orbital IBS IS-A NR_Evaluator, which owns the radials/pols/ns and the shifted
// two-centre kernels; forward the lattice sums straight to it (the GPW periodic-1E seam; the offsets are
// enumerated internally per LMultiplet pair -- there is no cut in R).
// The Bloch orbitals on a point set: Phi(q,i) = chi^k_i(pts[q]) = Sum_R phase(R) chi_i(pts[q]-R).
// The image sum lives HERE, not in the periodic caller, for the two reasons LatticeSum1E documents --
// a TRANSFORMED view can then transform once per POINT instead of once per IMAGE, and the reach data
// that bounds the enumeration is owned on this side.
//
// The enumeration REPRODUCES the caller's former rule exactly (same eps-derived reach, same
// LatticePointsInSphere radius, same per-point bounding-sphere screen, same POINT-outer/offset-inner order), so
// the Cartesian result is BIT-IDENTICAL to the old GPW_Evaluator::Eval path.  That is deliberate: this
// increment moves WHERE the sum happens, and nothing else, so any number that moves afterwards belongs
// to the transform reordering in the spherical view and not to a changed image set.
void Orbital_IBS::BlochPointValues(const rvec3vec_t& pts, const cellphase_t& phase, const UnitCell& A,
                                   mat_t<dcmplx>& Phi) const
{
    // ONE enumeration (2026-11-19): the dense table IS the image record phased at this k, so the shared-Φ route (the δ fit holding the
    // record once for every k-block) and this one cannot drift apart.  Bit-identical to the former in-line sum: same images, same
    // point-outer/offset-inner order, and the record skips only exact zeros, which cannot move an accumulator that starts at +0.
    const ::qchem::BasisSet::PointImages im=MakePointImages(pts, A);
    cvec_t ph(im.Offsets().size());
    for (size_t k=0;k<ph.size();k++) ph[k]=phase(im.Offsets()[k]);
    Phi=im.Bloch(ph, 0, im.NumPoints());
}

// THE EXPONENTSET POINT TABLES (lane S 2026-12-09, L1 of the 3C census: on LiCoO₂ Γ the δ fit's Φ / ∇Φ image tables were 74 % of the run,
// one Enzyme gradient per (point, image, FUNCTION)).  The basis's sets (PGData::SetTable: the contractions on one centre and one exponent
// list, any l) each become one GaussianRF::SetPointInput over the flat tables, plus the function index of every output and the set's
// widest reach.  Built per call from geometry-fixed data (cheap: one pass over the contractions).
namespace
{
struct ExponentSetPoints
{
    rvec_t                            a;          // the exponents (copied: GaussianRF::GetExponents returns by value)
    std::vector<const double*>        c, ns;
    std::vector<const Polarization*>  p;
    std::vector<size_t>               n, fn;      // per member: component count; per output: its function index
    double                            reach2=0.0; // the widest member reach, squared: a point beyond it skips the set
    SetPointInput                     in;
};
std::vector<ExponentSetPoints> MakePointSets(const std::vector<const GaussianRF*>& radials, const std::vector<Polarization>& pols, const rvec_t& ns,
                                    const rvec_t& reach, const ExponentSetTable& table)
{
    std::vector<std::pair<size_t,size_t>> runs;   // the contractions: runs of consecutive functions on one radial (PGData::Init's rule)
    for (size_t i=0;i<radials.size();i++)
        if (runs.empty() || radials[i]!=radials[runs.back().first]) runs.push_back({i,i+1}); else runs.back().second=i+1;
    if (runs.size()!=table.NumContractions())
        throw std::logic_error("PG_Cart point sets: the ExponentSet table indexes "+std::to_string(table.NumContractions())
                               +" contractions, the radials run "+std::to_string(runs.size()));
    std::vector<ExponentSetPoints> sets(table.NumSets());
    for (size_t x=0;x<sets.size();x++)
    {
        ExponentSetPoints& S=sets[x];
        const std::vector<size_t>& mem=table.Members()[x];
        const GaussianRF& r0=*radials[runs[mem.front()].first];
        S.a=r0.GetExponents();
        for (size_t m : mem)
        {
            const auto [b,e]=runs[m];
            const GaussianRF& rf=*radials[b];
            if (rf.GetCoeffs().size()!=S.a.size()) throw std::logic_error("PG_Cart point sets: a member's contraction length is not its set's");
            S.c.push_back(&rf.GetCoeffs()[0]); S.p.push_back(&pols[b]); S.ns.push_back(&ns[b]); S.n.push_back(e-b);
            for (size_t i=b;i<e;i++) { S.fn.push_back(i); S.reach2=std::max(S.reach2, reach[i]*reach[i]); }
        }
        S.in.a=&S.a[0]; S.in.np=S.a.size(); S.in.C=r0.GetCenter(); S.in.M=mem.size();
        S.in.c=S.c.data(); S.in.p=S.p.data(); S.in.ns=S.ns.data(); S.in.n=S.n.data(); S.in.N=S.fn.size();
    }
    return sets;
}
size_t MaxOutputs(const std::vector<ExponentSetPoints>& sets) {size_t m=0; for (const ExponentSetPoints& S : sets) m=std::max(m,S.in.N); return m;}
size_t MaxPrims  (const std::vector<ExponentSetPoints>& sets) {size_t m=0; for (const ExponentSetPoints& S : sets) m=std::max(m,S.in.np); return m;}
}

// The image terms with no phase.  A single orbital reaches sqrt(-ln eps/alpha_min) and its centre sits within a cell span of any
// evaluation point, so reach + span covers every image the magnitude screen keeps (the per-function screen inside operator() then prunes
// it sparse per point).  Point-outer/offset-inner order, so PointImages::Bloch at any k's phases is that table bit for bit.  Serial: the caller chunks the
// points and threads over the chunks (qcBasisSet hosts no parallel region, as for the dense build).
::qchem::BasisSet::PointImages Orbital_IBS::MakePointImages(const rvec3vec_t& pts, const UnitCell& A) const
{
    const size_t n=GetNumFunctions(), npts=pts.size();
    const double maxReach=EnumerationReach();
    const rvec3_t ctr=A.ToCartesian(rvec3_t(0.5,0.5,0.5));
    double cellRad=0.0;
    for (int cx=0;cx<=1;cx++) for (int cy=0;cy<=1;cy++) for (int cz=0;cz<=1;cz++)
        cellRad=std::max(cellRad, norm(A.ToCartesian(rvec3_t(double(cx),double(cy),double(cz)))-ctr));
    const double Rcut=std::max(2.0*maxReach+2.0*A.GetMaximumCellEdge(), maxReach+2.0*cellRad);
    const double rr  =cellRad+maxReach;

    std::vector<ivec3_t> offs=LatticePointsInSphere(A, Rcut);
    std::vector<rvec3_t> Rc(offs.size());
    for (size_t k=0;k<offs.size();k++) Rc[k]=A.ToCartesian(rvec3_t(double(offs[k].x),double(offs[k].y),double(offs[k].z)));

    ::qchem::BasisSet::PointImages im(n, std::move(offs));
    // Per (point, image) the EXPONENTSET kernel (the exponentials once per set, not once per contraction), the per-function reach screen
    // of operator() after it: the same products in the same order, so each value is operator()'s bit for bit.
    const rvec_t& reach=Reaches();
    const std::vector<ExponentSetPoints> sets=MakePointSets(radials, pols, ns, reach, SetTable());
    std::vector<double> out(MaxOutputs(sets)), e(MaxPrims(sets));
    std::vector<std::pair<uint32_t,double>> row; row.reserve(n);   // the image's in-reach functions, sparse (L1c: no dense row to scan)
    for (size_t q=0;q<npts;q++)
    {
        for (size_t k=0;k<Rc.size();k++)
        {
            const rvec3_t d=pts[q]-Rc[k]-ctr;
            if (d.x*d.x+d.y*d.y+d.z*d.z > rr*rr) continue;   // image cannot reach this point
            const rvec3_t r=pts[q]-Rc[k];
            row.clear();
            for (const ExponentSetPoints& S : sets)
            {
                const rvec3_t ds=r-S.in.C;
                const double  d2=ds.x*ds.x+ds.y*ds.y+ds.z*ds.z;
                if (d2 > S.reach2) continue;                           // every member beyond its reach
                GaussianRF::SetPointValues(S.in, r, out.data(), e.data());
                for (size_t o=0;o<S.in.N;o++)
                {
                    const size_t i=S.fn[o];
                    if (d2 <= reach[i]*reach[i]) row.push_back({uint32_t(i), out[o]});   // operator()'s per-function screen
                }
            }
            std::sort(row.begin(), row.end(), [](const auto& x, const auto& y){return x.first<y.first;});   // the record's ascending order
            im.AddImageSparse(k, row.data(), row.size());
        }
        im.EndPoint();
    }
    return im;
}

// THE GRADIENT TABLES beside BlochPointValues (LatticeCollocation::BlochPointGradients; lane S 2026-12-01).  MakePointImages' images and
// bounding-sphere screen, operator()'s per-function reach screen, point-outer / offset-inner: so a function the value table drops at a point
// carries no gradient there, and ∇Φ is the derivative of the Φ the run uses.  The pointwise route (GPW_Evaluator::EvalGradient) asked every
// function of every image for its Enzyme gradient and, through a spherical view, transformed per IMAGE: ~19x the Φ build on LiCoO₂.
void Orbital_IBS::BlochPointGradients(const rvec3vec_t& pts, const cellphase_t& phase, const UnitCell& A,
                                      std::array<mat_t<dcmplx>,3>& G) const
{
    // ONE enumeration, as BlochPointValues: the dense tables ARE the gradient image records phased at this k, so the shared route (the
    // δ fit holding the records once for every k-block) and this one cannot drift apart.
    const std::array<::qchem::BasisSet::PointImages,3> im=MakePointGradientImages(pts, A);
    cvec_t ph(im[0].Offsets().size());
    for (size_t k=0;k<ph.size();k++) ph[k]=phase(im[0].Offsets()[k]);
    for (size_t a=0;a<3;a++) G[a]=im[a].Bloch(ph, 0, im[a].NumPoints());
}

// The gradient image terms with no phase: MakePointImages' images and bounding-sphere screen, operator()'s per-function reach screen (0
// beyond it, as the value), one record per Cartesian direction.  Point-outer / offset-inner, so PointImages::Bloch at any k's phases is
// BlochPointGradients' table bit for bit.  Serial: the caller chunks the points and threads over the chunks.
std::array<::qchem::BasisSet::PointImages,3> Orbital_IBS::MakePointGradientImages(const rvec3vec_t& pts, const UnitCell& A) const
{
    const size_t n=GetNumFunctions(), npts=pts.size();
    const double maxReach=EnumerationReach();          // MakePointImages' enumeration, verbatim
    const rvec3_t ctr=A.ToCartesian(rvec3_t(0.5,0.5,0.5));
    double cellRad=0.0;
    for (int cx=0;cx<=1;cx++) for (int cy=0;cy<=1;cy++) for (int cz=0;cz<=1;cz++)
        cellRad=std::max(cellRad, norm(A.ToCartesian(rvec3_t(double(cx),double(cy),double(cz)))-ctr));
    const double Rcut=std::max(2.0*maxReach+2.0*A.GetMaximumCellEdge(), maxReach+2.0*cellRad);
    const double rr  =cellRad+maxReach;
    const std::vector<ivec3_t> offs=LatticePointsInSphere(A, Rcut);
    std::vector<rvec3_t> Rc(offs.size());
    for (size_t k=0;k<offs.size();k++) Rc[k]=A.ToCartesian(rvec3_t(double(offs[k].x),double(offs[k].y),double(offs[k].z)));
    std::array<::qchem::BasisSet::PointImages,3> im{::qchem::BasisSet::PointImages(n, offs), ::qchem::BasisSet::PointImages(n, offs),
                                                    ::qchem::BasisSet::PointImages(n, offs)};
    const rvec_t& reach=Reaches();
    // Per (point, image) the EXPONENTSET kernel's gradient (Enzyme forward mode over the set's value kernel, GaussianRF::SetPointGradients:
    // the exponentials once per set and direction, where the per-function route ran one reverse pass per FUNCTION), then operator()'s
    // per-function reach screen.  Against the per-function Enzyme gradient it is the same derivative summed in another order (roundoff).
    const std::vector<ExponentSetPoints> sets=MakePointSets(radials, pols, ns, reach, SetTable());
    const size_t No=MaxOutputs(sets), Np=MaxPrims(sets);
    std::vector<double> val(No), ox(No), oy(No), oz(No), dout(3*No), e(Np), de(3*Np);   // the width-3 tangents
    std::array<std::vector<std::pair<uint32_t,double>>,3> row;   // the image's in-reach functions per direction, sparse (L1c)
    for (auto& x : row) x.reserve(n);
    for (size_t q=0;q<npts;q++)
    {
        for (size_t k=0;k<Rc.size();k++)
        {
            const rvec3_t d=pts[q]-Rc[k]-ctr;
            if (d.x*d.x+d.y*d.y+d.z*d.z > rr*rr) continue;          // image cannot reach this point
            const rvec3_t r=pts[q]-Rc[k];
            for (auto& x : row) x.clear();
            for (const ExponentSetPoints& S : sets)
            {
                const rvec3_t ds=r-S.in.C;
                const double  d2=ds.x*ds.x+ds.y*ds.y+ds.z*ds.z;
                if (d2 > S.reach2) continue;                           // every member beyond its reach
                GaussianRF::SetPointGradients(S.in, r, val.data(), ox.data(), oy.data(), oz.data(), e.data(), de.data(), dout.data());
                for (size_t o=0;o<S.in.N;o++)
                {
                    const size_t i=S.fn[o];
                    if (d2 > reach[i]*reach[i]) continue;              // operator()'s screen: 0 beyond it, as the value
                    row[0].push_back({uint32_t(i), ox[o]}); row[1].push_back({uint32_t(i), oy[o]}); row[2].push_back({uint32_t(i), oz[o]});
                }
            }
            for (size_t a=0;a<3;a++)
            {
                std::sort(row[a].begin(), row[a].end(), [](const auto& x, const auto& y){return x.first<y.first;});
                im[a].AddImageSparse(k, row[a].data(), row[a].size());
            }
        }
        for (auto& r : im) r.EndPoint();
    }
    return im;
}

// THE DERIVATIVE of a point-set quadrature over BlochPointValues (LatticeCollocation::BlochPointPullback; lane B 2026-11-19).  Per point q,
// E_q = c_q Re Σ_ij D_ji conj(Φ_qi) Φ_qj, so dE_q = 2 c_q Re Σ_i z_qi dΦ_qi with z_qi = Σ_j D_ij conj(Φ_qj).  Φ_qi = Σ_k phase_k χ_i(r_q - R_k)
// (BlochPointValues: the same images, bounding-sphere screen and per-function reach), and dΦ_qi/d(centre) = -phase_k ∇χ_i(d), d = r_q - C:
//   gradient[atom(i)] -= w ∇χ_i(d),   perPoint[q] += w ∇χ_i(d),   moment += w ∇χ_i(d) ⊗ d,   w = 2 c_q Re(z_qi phase_k).
Gaussian::LatticeCollocation::PointPullback Orbital_IBS::BlochPointPullback(const rvec3vec_t& pts, const rvec_t& c, const chmat_t& D, const cellphase_t& phase,
                                              const UnitCell& A, const Structure* st) const
{
    return BlochPointPullbackFolded(pts, c, {{&D,&phase}}, A, st);
}

// THE k-FOLD of the above (user ruling 2026-11-22 "yes"): E = Σ_b E_b over blocks b of this ONE lattice basis at several k, each its own
// (D_b, phase_b).  The functions' values and gradients at a (point, image) are k-INDEPENDENT, so they are evaluated once for all the blocks;
// only Φ^b, z^b and the weight w = Σ_b 2 c_q Re(z^b_qi phase_b,k) are per block.  One term is the single-block pullback, bit for bit.
Gaussian::LatticeCollocation::PointPullback Orbital_IBS::BlochPointPullbackFolded(const rvec3vec_t& pts, const rvec_t& c,
                                              const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                              const UnitCell& A, const Structure* st) const
{
    return BlochPointPullbackOn(pts, c, nullptr, terms, A, st);
}

// THE GGA SIBLING (stage 5c, lane S 2026-11-28; the derivation at LatticeCollocation::BlochPointPullbackGGA): E_q also carries b_q·∇ρ(r_q),
// ∇ρ = 2 Re Σ_i z_i ∇Φ_i, so with y_qi = Σ_j D_ij conj(b_q·∇Φ_qj) (∇Φ_qj = Σ_k phase_k ∇χ_j(r_q - R_k)) each (image, function) carries
//   g = a ∇χ_i + h (∇∇χ_i) b_q,   a = Σ_t 2 Re((c_q z_qi + y_qi) phase_k),   h = Σ_t 2 Re(z_qi phase_k),
// used exactly as w ∇χ_i (gradient -= g, perPoint += g, moment += g ⊗ dr).  ∇∇χ_i b_q is HessianTimes (Enzyme's), per image.  The reach
// screen still holds: beyond it χ, ∇χ and ∇∇χ are all below the value screen.
Gaussian::LatticeCollocation::PointPullback Orbital_IBS::BlochPointPullbackGGA(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b,
                                              const chmat_t& D, const cellphase_t& phase, const UnitCell& A, const Structure* st) const
{
    return BlochPointPullbackGGAFolded(pts, c, b, {{&D,&phase}}, A, st);
}
// ... and its k-fold (lane S 2026-11-29): the body already sums its terms per (point, image), so the fold is the body's own loop.
Gaussian::LatticeCollocation::PointPullback Orbital_IBS::BlochPointPullbackGGAFolded(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b,
                                              const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                              const UnitCell& A, const Structure* st) const
{
    if (b.size()!=pts.size()) throw std::invalid_argument("BlochPointPullbackGGA: the gradient adjoints are "+std::to_string(b.size())+" for "+std::to_string(pts.size())+" points");
    return BlochPointPullbackOn(pts, c, &b, terms, A, st);
}

Gaussian::LatticeCollocation::PointPullback Orbital_IBS::BlochPointPullbackOn(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t* bq,
                                              const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                              const UnitCell& A, const Structure* st) const
{
    const size_t n=GetNumFunctions(), npts=pts.size(), nT=terms.size();
    if (nT==0) throw std::invalid_argument("BlochPointPullback: no density to pull back");
    if (c.size()!=npts) throw std::invalid_argument("BlochPointPullback: the weights are "+std::to_string(c.size())+" for "+std::to_string(npts)+" points");
    for (const auto& t : terms)
        if (t.first->rows()!=n) throw std::invalid_argument("BlochPointPullback: D is "+std::to_string(t.first->rows())+" square for "+std::to_string(n)+" functions");
    if (!st) throw std::invalid_argument("BlochPointPullback: the pullback needs the structure (the sites the functions sit on)");
    const std::vector<size_t> atom=NR_Evaluator::ComponentSites(st, "BlochPointPullback");
    PointPullback out{rvec3vec_t(st->GetNumAtoms(), rvec3_t(0,0,0)), rmat3_t(0,0,0, 0,0,0, 0,0,0), rvec3vec_t(npts, rvec3_t(0,0,0))};
    if (npts==0) return out;
    qchem::report::Timed timer("force: point-set quadrature pullback (Bloch jets)");
    // The images and screens of BlochPointValues, verbatim.
    const double maxReach=EnumerationReach();
    const rvec3_t ctr=A.ToCartesian(rvec3_t(0.5,0.5,0.5));
    double cellRad=0.0;
    for (int cx=0;cx<=1;cx++) for (int cy=0;cy<=1;cy++) for (int cz=0;cz<=1;cz++)
        cellRad=std::max(cellRad, norm(A.ToCartesian(rvec3_t(double(cx),double(cy),double(cz)))-ctr));
    const double Rcut=std::max(2.0*maxReach+2.0*A.GetMaximumCellEdge(), maxReach+2.0*cellRad);
    const double rr  =cellRad+maxReach;
    std::vector<ivec3_t> offs=LatticePointsInSphere(A, Rcut);
    const size_t nK=offs.size();
    std::vector<rvec3_t> Rc(nK);
    std::vector<dcmplx>  ph(nT*nK);                                   // [t*nK+k]
    for (size_t k=0;k<nK;k++)
    {
        Rc[k]=A.ToCartesian(rvec3_t(double(offs[k].x),double(offs[k].y),double(offs[k].z)));
        for (size_t t=0;t<nT;t++) ph[t*nK+k]=(*terms[t].second)(offs[k]);
    }
    const rvec_t& reach=Reaches();
    std::vector<mat_t<dcmplx>> Dm; Dm.reserve(nT);
    for (const auto& t : terms) Dm.emplace_back(*t.first);
    double M[3][3]={{0,0,0},{0,0,0},{0,0,0}};
    std::vector<cvec_t> Phi(nT, cvec_t(n)), z(nT, cvec_t(n));
    std::vector<size_t> live; std::vector<rvec_t> chiK;                 // this point's reaching images and their values (k-independent)
    if (bq)
    {   // THE GGA BODY (the comment above BlochPointPullbackGGA); the LDA body below stays as it was.
        std::vector<cvec_t> y(nT, cvec_t(n)), bG(nT, cvec_t(n));
        std::vector<rvec3vec_t> gK, hK;                                 // per live image: ∇χ and (∇∇χ) b for every function
        for (size_t q=0;q<npts;q++)
        {
            const rvec3_t& bv=(*bq)[q];
            if (c[q]==0.0 && bv.x==0.0 && bv.y==0.0 && bv.z==0.0) continue;
            live.clear(); chiK.clear(); gK.clear(); hK.clear();
            for (size_t k=0;k<nK;k++)
            {
                const rvec3_t d=pts[q]-Rc[k]-ctr;
                if (d.x*d.x+d.y*d.y+d.z*d.z > rr*rr) continue;
                live.push_back(k);
                const rvec3_t r=pts[q]-Rc[k];
                chiK.push_back((*this)(r));
                rvec3vec_t g(n, rvec3_t(0,0,0)), h(n, rvec3_t(0,0,0));   // operator()'s reach screen: 0 beyond it, as the value
                for (size_t i=0;i<n;i++)
                {
                    const GaussianRF& rf=*radials[i];
                    const rvec3_t dr=r-rf.GetCenter();
                    if (dr.x*dr.x+dr.y*dr.y+dr.z*dr.z > reach[i]*reach[i]) continue;
                    g[i]=ns[i]*rf.Gradient(pols[i], r);           // Enzyme's, as IrrepBasisSet::Gradient
                    h[i]=ns[i]*rf.HessianTimes(pols[i], r, bv);   // Enzyme's, as IrrepBasisSet::HessianTimes
                }
                gK.push_back(std::move(g)); hK.push_back(std::move(h));
            }
            for (size_t t=0;t<nT;t++)
            {
                cvec_t& P=Phi[t]; cvec_t& B=bG[t];
                for (size_t i=0;i<n;i++) { P[i]=dcmplx(0.0); B[i]=dcmplx(0.0); }
                for (size_t m=0;m<live.size();m++)
                {
                    const dcmplx p=ph[t*nK+live[m]];
                    for (size_t i=0;i<n;i++) { P[i]+=p*chiK[m][i]; B[i]+=p*(bv*gK[m][i]); }
                }
                for (size_t i=0;i<n;i++)
                {
                    dcmplx s(0.0), u(0.0);
                    for (size_t j=0;j<n;j++) { s+=Dm[t](i,j)*std::conj(P[j]); u+=Dm[t](i,j)*std::conj(B[j]); }
                    z[t][i]=s; y[t][i]=u;
                }
            }
            for (size_t m=0;m<live.size();m++)
            {
                const size_t k=live[m];
                const rvec3_t r=pts[q]-Rc[k];
                for (size_t i=0;i<n;i++)
                {
                    const rvec3_t dr=r-radials[i]->GetCenter();
                    if (dr.x*dr.x+dr.y*dr.y+dr.z*dr.z > reach[i]*reach[i]) continue;   // operator()'s screen
                    double a=0.0, h=0.0;
                    for (size_t t=0;t<nT;t++)
                    {
                        const dcmplx p=ph[t*nK+k];
                        a+=2.0*std::real((c[q]*z[t][i]+y[t][i])*p);
                        h+=2.0*std::real(z[t][i]*p);
                    }
                    const rvec3_t wg=a*gK[m][i]+h*hK[m][i];
                    out.gradient[atom[i]]-=wg;
                    out.perPoint[q]+=wg;
                    const double gg[3]={wg.x,wg.y,wg.z}, dd[3]={dr.x,dr.y,dr.z};
                    for (int aa=0;aa<3;aa++) for (int bb=0;bb<3;bb++) M[aa][bb]+=gg[aa]*dd[bb];
                }
            }
        }
        out.moment=rmat3_t(M[0][0],M[0][1],M[0][2], M[1][0],M[1][1],M[1][2], M[2][0],M[2][1],M[2][2]);
        return out;
    }
    for (size_t q=0;q<npts;q++)
    {
        if (c[q]==0.0) continue;
        live.clear(); chiK.clear();
        for (size_t k=0;k<nK;k++)
        {
            const rvec3_t d=pts[q]-Rc[k]-ctr;
            if (d.x*d.x+d.y*d.y+d.z*d.z > rr*rr) continue;
            live.push_back(k);
            chiK.push_back((*this)(pts[q]-Rc[k]));
        }
        for (size_t t=0;t<nT;t++)
        {
            cvec_t& P=Phi[t];
            for (size_t i=0;i<n;i++) P[i]=dcmplx(0.0);
            for (size_t m=0;m<live.size();m++)
            {
                const dcmplx p=ph[t*nK+live[m]]; const rvec_t& chi=chiK[m];
                for (size_t i=0;i<n;i++) P[i]+=p*chi[i];
            }
            for (size_t i=0;i<n;i++)
            {
                dcmplx s(0.0);
                for (size_t j=0;j<n;j++) s+=Dm[t](i,j)*std::conj(P[j]);
                z[t][i]=s;
            }
        }
        for (size_t m=0;m<live.size();m++)
        {
            const size_t k=live[m];
            const rvec3_t r=pts[q]-Rc[k];   // the point relative to this image's frame: χ_i(r) is the function at X_i + R_k
            for (size_t i=0;i<n;i++)
            {
                const GaussianRF& rf=*radials[i];
                const rvec3_t dr=r-rf.GetCenter();   // = r_q - (X_i + R_k)
                if (dr.x*dr.x+dr.y*dr.y+dr.z*dr.z > reach[i]*reach[i]) continue;   // operator()'s screen: the value is 0 there
                double w=0.0;
                for (size_t t=0;t<nT;t++) w+=2.0*c[q]*std::real(z[t][i]*ph[t*nK+k]);
                if (w==0.0) continue;
                const rvec3_t gchi=ns[i]*rf.Gradient(pols[i], r);   // ∇_r χ_i at the point (Enzyme's, as IrrepBasisSet::Gradient)
                const rvec3_t wg=w*gchi;
                out.gradient[atom[i]]-=wg;
                out.perPoint[q]+=wg;
                const double gg[3]={wg.x,wg.y,wg.z}, dd[3]={dr.x,dr.y,dr.z};
                for (int a=0;a<3;a++) for (int b=0;b<3;b++) M[a][b]+=gg[a]*dd[b];
            }
        }
    }
    out.moment=rmat3_t(M[0][0],M[0][1],M[0][2], M[1][0],M[1][1],M[1][2], M[2][0],M[2][1],M[2][2]);
    return out;
}

// THE MOLECULAR point-set quadrature derivative (the block face's CentreAdjoint::Adjoint; lane B 2026-11-22): BlochPointPullback at the one image with
// phase 1.  Per point q, E_q = c_q Σ_ij D_ij φ_i φ_j, so dE_q = 2 c_q Σ_i z_qi dφ_qi with z_qi = Σ_j D_ij φ_qj, and dφ_qi/d(centre) = -∇χ_i(r_q):
//   gradient[atom(i)] -= w ∇χ_i,   perPoint[q] += w ∇χ_i,   moment += w ∇χ_i ⊗ (r_q - X_i),   w = 2 c_q z_qi.
// The per-function reach screen is operator()'s (the value is 0 there, so is its gradient).  Points are chunked over threads, each chunk
// writing its own perPoint rows and a private gradient/moment, reduced in chunk order: bit-identical at any thread count.
//
// THE GGA SIBLING (stage 5b, lane S 2026-11-27; the derivation at CentreAdjoint::AdjointGGA): E_q also carries b_q·∇ρ(r_q),
// ∇ρ = 2 Σ_i z_i ∇χ_i, so with y_qi = Σ_j D_ij (b_q·∇χ_j(r_q)) the per-function vector is
//   g = 2[(c_q z_qi + y_qi) ∇χ_i + z_qi (∇∇χ_i) b_q],
// used exactly as w ∇χ_i above (gradient -= g, perPoint += g, moment += g ⊗ (r_q - X_i)).  ∇∇χ_i b_q is HessianTimes (Enzyme's).  The
// reach screen still holds: beyond it χ, ∇χ and ∇∇χ are all below the value screen.
Outcome<::qchem::BasisSet::CentreAdjoint<double>::Result,AutoDiff::NoGradient>
Orbital_IBS::Adjoint(const rvec3vec_t& pts, const rvec_t& c, const hmat_t<double>& D, const Structure* st) const
{return PointSetPullbackOn(pts, c, nullptr, D, st);}
Outcome<::qchem::BasisSet::CentreAdjoint<double>::Result,AutoDiff::NoGradient>
Orbital_IBS::AdjointGGA(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b, const hmat_t<double>& D, const Structure* st) const
{
    if (b.size()!=pts.size()) throw std::invalid_argument("AdjointGGA: the gradient adjoints are "+std::to_string(b.size())+" for "+std::to_string(pts.size())+" points");
    return PointSetPullbackOn(pts, c, &b, D, st);
}
Outcome<::qchem::BasisSet::CentreAdjoint<double>::Result,AutoDiff::NoGradient>
Orbital_IBS::PointSetPullbackOn(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t* bq, const hmat_t<double>& D, const Structure* st) const
{
    using Res=::qchem::BasisSet::CentreAdjoint<double>::Result;
    using R=Outcome<Res,AutoDiff::NoGradient>;
    const size_t n=GetNumFunctions(), npts=pts.size();
    if (c.size()!=npts) throw std::invalid_argument("Adjoint: the weights are "+std::to_string(c.size())+" for "+std::to_string(npts)+" points");
    if (D.rows()!=n) throw std::invalid_argument("Adjoint: D is "+std::to_string(D.rows())+" square for "+std::to_string(n)+" functions");
    if (!st) throw std::invalid_argument("Adjoint: the pullback needs the structure (the sites the functions sit on)");
    const std::vector<size_t> atom=NR_Evaluator::ComponentSites(st, "Adjoint");
    const size_t natom=st->GetNumAtoms();
    Res out{rvec3vec_t(natom, rvec3_t(0,0,0)), rmat3_t(0,0,0, 0,0,0, 0,0,0), rvec3vec_t(npts, rvec3_t(0,0,0))};
    if (npts==0) return R::Ok(std::move(out));
    qchem::report::Timed timer("force: point-set quadrature pullback (molecular jets)");
    const rvec_t& reach=Reaches();
    const mat_t<double> Dm(D);
    const size_t chunk=256, nchunk=(npts+chunk-1)/chunk;
    struct Part { rvec3vec_t g; double M[3][3]; };
    std::vector<Part> parts(nchunk, Part{rvec3vec_t(natom, rvec3_t(0,0,0)), {{0,0,0},{0,0,0},{0,0,0}}});
    auto run=[&](size_t b)
    {
        Part& P=parts[b];
        rvec_t z(n), y(n), bg(n);
        for (size_t q=b*chunk; q<std::min(npts,(b+1)*chunk); q++)
        {
            if (bq)
            {   // THE GGA BODY (the comment above Adjoint)
                const rvec3_t& bv=(*bq)[q];
                if (c[q]==0.0 && bv.x==0.0 && bv.y==0.0 && bv.z==0.0) continue;
                const rvec_t     phi=(*this)(pts[q]);
                const rvec3vec_t G  =Gradient(pts[q]);
                const rvec3vec_t Hb =HessianTimes(pts[q], bv);
                for (size_t i=0;i<n;i++) bg[i]=bv*G[i];
                for (size_t i=0;i<n;i++)
                {
                    double s=0.0, t=0.0;
                    for (size_t j=0;j<n;j++) { s+=Dm(i,j)*phi[j]; t+=Dm(i,j)*bg[j]; }
                    z[i]=s; y[i]=t;
                }
                for (size_t i=0;i<n;i++)
                {
                    const rvec3_t dr=pts[q]-radials[i]->GetCenter();
                    if (dr.x*dr.x+dr.y*dr.y+dr.z*dr.z > reach[i]*reach[i]) continue;   // operator()'s screen
                    const rvec3_t wg=(2.0*(c[q]*z[i]+y[i]))*G[i] + (2.0*z[i])*Hb[i];
                    P.g[atom[i]]-=wg;
                    out.perPoint[q]+=wg;
                    const double gg[3]={wg.x,wg.y,wg.z}, dd[3]={dr.x,dr.y,dr.z};
                    for (int a=0;a<3;a++) for (int bb=0;bb<3;bb++) P.M[a][bb]+=gg[a]*dd[bb];
                }
                continue;
            }
            if (c[q]==0.0) continue;
            const rvec_t phi=(*this)(pts[q]);
            for (size_t i=0;i<n;i++) { double s=0.0; for (size_t j=0;j<n;j++) s+=Dm(i,j)*phi[j]; z[i]=s; }
            for (size_t i=0;i<n;i++)
            {
                const double w=2.0*c[q]*z[i];
                if (w==0.0) continue;
                const GaussianRF& rf=*radials[i];
                const rvec3_t dr=pts[q]-rf.GetCenter();
                if (dr.x*dr.x+dr.y*dr.y+dr.z*dr.z > reach[i]*reach[i]) continue;   // operator()'s screen
                const rvec3_t wg=w*(ns[i]*rf.Gradient(pols[i], pts[q]));            // ∇_r χ_i (Enzyme's, as Gradient(r))
                P.g[atom[i]]-=wg;
                out.perPoint[q]+=wg;
                const double gg[3]={wg.x,wg.y,wg.z}, dd[3]={dr.x,dr.y,dr.z};
                for (int a=0;a<3;a++) for (int bb=0;bb<3;bb++) P.M[a][bb]+=gg[a]*dd[bb];
            }
        }
    };
#ifdef QCHEM_OPENMP
    if (const int nthreads=qchem::InnerThreads(); nthreads>1)
    {
        std::exception_ptr firstEx;
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        for (size_t b=0; b<nchunk; b++)
        {
            try { run(b); }
            catch (...)
            {
                #pragma omp critical (pg_pointset_throw)
                if (!firstEx) firstEx=std::current_exception();
            }
        }
        if (firstEx) std::rethrow_exception(firstEx);
    }
    else
#endif
    for (size_t b=0; b<nchunk; b++) run(b);
    double M[3][3]={{0,0,0},{0,0,0},{0,0,0}};
    for (const Part& P : parts)
    {
        for (size_t a=0;a<natom;a++) out.gradient[a]+=P.g[a];
        for (int a=0;a<3;a++) for (int bb=0;bb<3;bb++) M[a][bb]+=P.M[a][bb];
    }
    out.moment=rmat3_t(M[0][0],M[0][1],M[0][2], M[1][0],M[1][1],M[1][2], M[2][0],M[2][1],M[2][2]);
    return R::Ok(std::move(out));
}

bool Orbital_IBS::CanExpandHartree() const
{
    return std::ranges::all_of(LMultiplets(), [&](const auto& m) {return pols[m.begin].GetTotalL()<=HermiteDensity::MaxL;});
}
std::shared_ptr<const ::qchem::BasisSet::HartreeExpansion<double>> Orbital_IBS::MakeHartreeExpansion() const
{
    std::vector<HermiteDensity::Functions> f;
    for (const auto& m : LMultiplets())   // a Cartesian component is its own monomial, times its norm
    {
        const size_t n=m.end-m.begin;
        HermiteDensity::Functions x{m.begin, m.end, radials[m.begin], {pols.begin()+m.begin, pols.begin()+m.end}, std::vector<double>(n*n,0.0)};
        for (size_t i=0;i<n;i++) x.S[i*n+i]=ns[m.begin+i];
        f.push_back(std::move(x));
    }
    return std::make_shared<const HermiteDensity>(f);
}

// THE POINT-CHARGE COULOMB INTEGRALS (BasisSet::PointCoulomb, lane S 2026-11-25): (ij|δ_g) by the M&D kernel, matrix-free.  The Ω table is
// built HERE, serially (the store is single-thread); the closures run the pass over fixed point chunks (independent of the thread count),
// so the forward writes each point once and the adjoint's per-chunk partials are reduced in chunk order: bit-identical at any thread count.
PairProjection<double> Orbital_IBS::MakePointCoulomb(const rvec3vec_t& pts) const
{
    struct Plan
    {
        const Orbital_IBS* self;
        NR_Evaluator::GroupPairΩ table;
        rvec3vec_t pts;
        size_t n;
        //! Run \a f(chunk, p0, p1) over the fixed chunks, threaded when \c InnerThreads allows.
        void Chunks(const std::function<void(size_t,size_t,size_t)>& f) const
        {
            const size_t npts=pts.size(), nchunk=std::min<size_t>(64, npts), per=nchunk ? (npts+nchunk-1)/nchunk : 0;
            auto run=[&](size_t b){ const size_t p0=b*per, p1=std::min(npts,(b+1)*per); if (p0<p1) f(b,p0,p1); };
#ifdef QCHEM_OPENMP
            if (const int nthreads=qchem::InnerThreads(); nthreads>1)
            {
                std::exception_ptr firstEx;
                #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
                for (size_t b=0; b<nchunk; b++)
                {
                    try { run(b); }
                    catch (...)
                    {
                        #pragma omp critical (pg_pointcoulomb_throw)
                        if (!firstEx) firstEx=std::current_exception();
                    }
                }
                if (firstEx) std::rethrow_exception(firstEx);
                return;
            }
#endif
            for (size_t b=0; b<nchunk; b++) run(b);
        }
        size_t NChunks() const {return std::min<size_t>(64, pts.size());}
    };
    auto plan=std::make_shared<const Plan>(Plan{this, MakeGroupPairΩ(), pts, GetNumFunctions()});
    PairProjection<double> out;
    // forward: ṽ_g = Σ_ij D_ij (ij|δ_g); the pass visits fa <= fb once, so an off-diagonal pair counts twice (D symmetric)
    out.applyRaw=[plan](const hmat_t<double>& D) -> rvec_t
    {
        const Plan& P=*plan;
        if (D.rows()!=P.n) throw std::invalid_argument("MakePointCoulomb forward: D is "+std::to_string(D.rows())+" square for "+std::to_string(P.n)+" functions");
        const mat_t<double> Dm(D);
        rvec_t v(P.pts.size(), 0.0);
        P.Chunks([&](size_t, size_t p0, size_t p1)
        {
            P.self->PointCoulombPass(P.table, P.pts, p0, p1, [&](size_t g, size_t a, size_t b, double val)
                                     { v[g] += (a==b ? 1.0 : 2.0)*Dm(a,b)*val; });
        });
        return v;
    };
    // adjoint: Σ_g q_g (ij|δ_g); a chunk accumulates its upper triangle privately
    out.applyRawAdjoint=[plan](const rvec_t& q) -> hmat_t<double>
    {
        const Plan& P=*plan;
        if (q.size()!=P.pts.size()) throw std::invalid_argument("MakePointCoulomb adjoint: "+std::to_string(q.size())+" charges for "+std::to_string(P.pts.size())+" points");
        std::vector<mat_t<double>> part(P.NChunks());
        P.Chunks([&](size_t c, size_t p0, size_t p1)
        {
            mat_t<double>& M=part[c];
            M=mat_t<double>(P.n, P.n, 0.0);
            P.self->PointCoulombPass(P.table, P.pts, p0, p1, [&](size_t g, size_t a, size_t b, double val)
                                     { if (q[g]!=0.0) M(a,b) += q[g]*val; });
        });
        hmat_t<double> V(P.n);
        for (size_t i=0;i<P.n;i++) for (size_t j=i;j<P.n;j++)
        {
            double s=0.0;
            for (const auto& M : part) if (M.rows()==P.n) s+=M(i,j);
            V(i,j)=s;
        }
        return V;
    };
    return out;
}

chmat_t Orbital_IBS::MakeOverlap(const cellphase_t& phase, const UnitCell& A) const {return NR_Evaluator::MakeOverlap(phase,A);}
cvec_t  Orbital_IBS::MakeOverlap(const cellphase_t& phase, const UnitCell& A,
                                 const Gaussian::LatticeSum1E::GaussianFunction& g) const {return NR_Evaluator::MakeOverlap(phase,A,g);}
cvec_t  Orbital_IBS::MakeOverlap(const Gaussian::LatticeSum1E::GaussianFunction& g) const {return NR_Evaluator::MakeOverlap(g);}
dcmplx  Orbital_IBS::MakeOverlap(const cellphase_t& phase, const UnitCell& A, const Gaussian::LatticeSum1E::GaussianFunction& g,
                                 const Gaussian::LatticeSum1E::GaussianFunction& h) const {return NR_Evaluator::MakeOverlap(phase,A,g,h);}
double  Orbital_IBS::MakeOverlap(const Gaussian::LatticeSum1E::GaussianFunction& g,
                                 const Gaussian::LatticeSum1E::GaussianFunction& h) const {return NR_Evaluator::MakeOverlap(g,h);}
chmat_t Orbital_IBS::MakeKinetic(const cellphase_t& phase, const UnitCell& A) const {return NR_Evaluator::MakeKinetic(phase,A);}
chmat_t Orbital_IBS::MakeNuclear(const cellphase_t& phase, const UnitCell& A, const Structure* cl) const {return NR_Evaluator::MakeNuclear(phase,A,cl);}

// THE LATTICE PULLBACKS (GeometryOptimizationPlan §13.2; doc/Records/CellHalf_Design.md §5): Enzyme over the MnD kernel, in the MnD block
// (NR_Evaluator::LatticeOneElectronPullback), so the force differentiates the formula the energy sums (lane B 2026-11-13; the libcint
// seam of 2026-11-10 is gone, the user's ruling: "libCint and our own MnD code should not be entangled").
Gaussian::LatticeSum1E::GeometryPullback Orbital_IBS::MakeLatticeOverlapPullback(const PairWeights& w, const UnitCell& A,
                                                                                 const Structure* st) const
{   return NR_Evaluator::LatticeOneElectronPullback(SeriesKernel::Overlap, w, A, st); }
Gaussian::LatticeSum1E::GeometryPullback Orbital_IBS::MakeLatticeKineticPullback(const PairWeights& w, const UnitCell& A,
                                                                                 const Structure* st) const
{   return NR_Evaluator::LatticeOneElectronPullback(SeriesKernel::Kinetic, w, A, st); }
double Orbital_IBS::MakeLatticeOverlapTrace(const PairWeights& w, const UnitCell& A) const
{   return NR_Evaluator::LatticeOverlapTrace(w, A); }
Gaussian::LatticeSum1E::GeometryPullback Orbital_IBS::MakeLatticeOverlapPullback(const cellphase_t& phase, const UnitCell& A,
                                                                                 const Gaussian::LatticeSum1E::GaussianFunction& g, size_t gSite,
                                                                                 const cvec_t& ubar, const Structure* st) const
{   return NR_Evaluator::LatticeOverlapWithPullback(phase, A, g, gSite, ubar, st); }
Gaussian::LatticeSum1E::GeometryPullback Orbital_IBS::MakeLatticeLocalGaussianPullback(const PairWeights& w,
                                                                                       const UnitCell& A, const Structure* cl,
                                                                                       const std::function<Gaussian::LatticeSum1E::GaussianFunction(int)>& opForZ) const
{   return NR_Evaluator::LatticeLocalGaussianPullback(w, A, cl, opForZ); }
chmat_t Orbital_IBS::MakeLocalGaussian(const cellphase_t& phase, const UnitCell& A, const Structure* cl,
                                       const std::function<Gaussian::LatticeSum1E::GaussianFunction(int)>& opForZ) const
{   return NR_Evaluator::MakeLocalGaussian(phase,A,cl,opForZ); }
chmat_t Orbital_IBS::MakeLocalGaussian(const Structure* cl,
                                       const std::function<Gaussian::LatticeSum1E::GaussianFunction(int)>& opForZ) const
{   return NR_Evaluator::MakeLocalGaussian(cl,opForZ); }
double  Orbital_IBS::MaxExponent() const {return NR_Evaluator::MaxExponent();}
double  Orbital_IBS::MinExponent() const {return NR_Evaluator::MinExponent();}
const GPWTolerances& Orbital_IBS::Tolerances() const {return NR_Evaluator::Tolerances();}
void    Orbital_IBS::BindTolerances(const GPWTolerances& t) {NR_Evaluator::BindTolerances(t);}
double Orbital_IBS::ImageScreenReach() const {return PGData::ScreenTau()>0.0 ? PGData::MaxReach() : 0.0;}
double Orbital_IBS::EnumerationReach() const
{
    const double floorReach=sqrt(-log(1e-10)/MinExponent());   // the pointwise floor's enumeration, as it always was
    return PGData::ScreenTau()>0.0 ? std::max(floorReach, PGData::MaxReach()) : floorReach;
}
// THE LATTICE SCREEN (ToleranceBinding::BindImageScreen; the bound at PG_Cart_MnD::ImageTailBound).  delta is the circumradius of the
// CENTRED cell, the radius every point's r - C reduces into (the enumerations below measure the same cellRad); the lattice runs out to
// the envelope table's end plus delta, so every image the bound can count is listed.
void Orbital_IBS::BindImageScreen(const CellGeometry& A, double tau)
{
    if (!(tau>0.0)) {PGData::BindLatticeScreen({}, 0.0, 0.0); return;}
    const rvec3_t ctr=A.ToCartesian(rvec3_t(0.5,0.5,0.5));
    double delta=0.0;
    for (int cx=0;cx<=1;cx++) for (int cy=0;cy<=1;cy++) for (int cz=0;cz<=1;cz++)
        delta=std::max(delta, norm(A.ToCartesian(rvec3_t(double(cx),double(cy),double(cz)))-ctr));
    const double R=PGData::TailTableRadius()+delta;
    std::vector<double> norms;
    for (const ivec3_t& o : LatticePointsInSphere(A, R)) norms.push_back(norm(A.ToCartesian(rvec3_t(double(o.x),double(o.y),double(o.z)))));
    std::sort(norms.begin(), norms.end());
    if (norms.empty() || norms.back()<R-1e-9) norms.push_back(R);   // LatticePointsInSphere stops inside R: a sentinel past the table reads 0
    PGData::BindLatticeScreen(norms, delta, tau);
}
std::vector<rvec_t> Orbital_IBS::CollocateDensity(const chmat_t& D, const cellphase_t& phase, const UnitCell& A,
                                                  const std::vector<ivec3_t>& N_L,
                                                  const std::vector<double>& ecut_L,
                                                  const LatticeScreener& screener, double relFieldSharp, const StreamFold* fold) const
{   return NR_Evaluator::CollocateDensity(D,phase,A,N_L,ecut_L,screener,relFieldSharp,fold); }
std::vector<rvec_t> Orbital_IBS::CollocateDensityFolded(const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms, const UnitCell& A,
                                                        const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                                        const LatticeScreener& screener, double relFieldSharp, const StreamFold* fold) const
{   return NR_Evaluator::CollocateDensityFolded(terms,A,N_L,ecut_L,screener,relFieldSharp,fold); }
chmat_t Orbital_IBS::IntegratePotential(const std::vector<rvec_t>& V_L, const cellphase_t& phase, const UnitCell& A,
                                        const std::vector<ivec3_t>& N_L,
                                        const std::vector<double>& ecut_L,
                                        const LatticeScreener& screener, double relCutoffScale,
                                        const chmat_t* screenD, double fieldSharpness, double relFieldSharp,
                                        const StaticFieldRoute* staticField, const StreamFold* fold) const
{   return NR_Evaluator::IntegratePotential(V_L,phase,A,N_L,ecut_L,screener,relCutoffScale,screenD,fieldSharpness,relFieldSharp,staticField,fold); }
rvec3vec_t Orbital_IBS::IntegratePotentialPullback(const std::vector<rvec_t>& V_L, const chmat_t& D, const cellphase_t& phase,
                                                   const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                   const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                                   double relFieldSharp, const Structure* st, const StaticFieldRoute* staticField) const
{   return NR_Evaluator::IntegratePotentialPullback(V_L,D,phase,A,N_L,ecut_L,screener,relFieldSharp,st,staticField); }
rmat3_t Orbital_IBS::IntegratePotentialVirial(const std::vector<rvec_t>& V_L, const chmat_t& D, const cellphase_t& phase,
                                               const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                               const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                               double relFieldSharp, const StaticFieldRoute* staticField) const
{   return NR_Evaluator::IntegratePotentialVirial(V_L,D,phase,A,N_L,ecut_L,screener,relFieldSharp,staticField); }
rvec3vec_t Orbital_IBS::IntegratePotentialPullbackFolded(const std::vector<rvec_t>& V_L, const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                                         const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                         const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                                         double relFieldSharp, const Structure* st, const StaticFieldRoute* staticField) const
{   return NR_Evaluator::IntegratePotentialPullbackFolded(V_L,terms,A,N_L,ecut_L,screener,relFieldSharp,st,staticField); }
rmat3_t Orbital_IBS::IntegratePotentialVirialFolded(const std::vector<rvec_t>& V_L, const std::vector<std::pair<const chmat_t*, const cellphase_t*>>& terms,
                                                     const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                     const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                                     double relFieldSharp, const StaticFieldRoute* staticField) const
{   return NR_Evaluator::IntegratePotentialVirialFolded(V_L,terms,A,N_L,ecut_L,screener,relFieldSharp,staticField); }
rvec3vec_t Orbital_IBS::IntegratePotentialPullback(const std::vector<rvec_t>& V_L, const PairWeights& w,
                                                   const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                   const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                                   double relFieldSharp, const Structure* st, const StaticFieldRoute* staticField) const
{   return NR_Evaluator::IntegratePotentialPullback(V_L,w,A,N_L,ecut_L,screener,relFieldSharp,st,staticField); }
rmat3_t Orbital_IBS::IntegratePotentialVirial(const std::vector<rvec_t>& V_L, const PairWeights& w,
                                               const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                               const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                               double relFieldSharp, const StaticFieldRoute* staticField) const
{   return NR_Evaluator::IntegratePotentialVirial(V_L,w,A,N_L,ecut_L,screener,relFieldSharp,staticField); }
double Orbital_IBS::IntegratePotentialTrace(const std::vector<rvec_t>& V_L, const PairWeights& w,
                                            const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                            const std::vector<double>& ecut_L, const LatticeScreener& screener,
                                            double relFieldSharp, const StaticFieldRoute* staticField) const
{   return NR_Evaluator::IntegratePotentialTrace(V_L,w,A,N_L,ecut_L,screener,relFieldSharp,staticField); }
std::vector<cvec_t> Orbital_IBS::CollocateTransition(const mat_t<dcmplx>& dD, const cellphase_t& ketPhase, const rvec3_t& q,
                                                     const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                                     const std::vector<double>& ecut_L, double relFieldSharp) const
{   return NR_Evaluator::CollocateTransition(dD,ketPhase,q,A,N_L,ecut_L,relFieldSharp); }
mat_t<dcmplx> Orbital_IBS::IntegrateTransition(const std::vector<cvec_t>& v_L, const cellphase_t& ketPhase, const rvec3_t& q,
                                               const UnitCell& A, const std::vector<ivec3_t>& N_L,
                                               const std::vector<double>& ecut_L, double relFieldSharp) const
{   return NR_Evaluator::IntegrateTransition(v_L,ketPhase,q,A,N_L,ecut_L,relFieldSharp); }
std::vector<size_t> Orbital_IBS::DensityPairLevels(const std::vector<double>& ecut_L, double relFieldSharp) const
{   return NR_Evaluator::DensityPairLevels(ecut_L,relFieldSharp); }
DroppedSeries Orbital_IBS::DroppedSeriesBound(SeriesKernel K, const UnitCell& A, double eps) const
{   return NR_Evaluator::DroppedSeriesBound(K,A,eps); }
void Orbital_IBS::EmitLatticeSumReport(const UnitCell& A) const
{   NR_Evaluator::EmitLatticeSumReport(A); }
std::shared_ptr<const StreamFold> Orbital_IBS::MakeStreamFold(const std::vector<Symmetry::Lattice_3D::DirectOp>& ops,
                                                              const UnitCell& A, const rvec3_t& kFrac) const
{   return NR_Evaluator::MakeStreamFold(ops,A,kFrac); }

//----------------------------------------------------------------
//
//  Fit PG basis set.
//
EFit_IBS::EFit_IBS(const std::shared_ptr<BasisCache>& cache, Reader* bsr, const Structure* cl, const std::string& name)
: Fit_IBS(), IrrepBasisSet(cache,bsr,cl), itsName(name)
{};
EFit_IBS::EFit_IBS(const std::shared_ptr<BasisCache>& cache, Reader* bsr, const Structure* cl, std::shared_ptr<const qcMesh::Mesh> projectionMesh, const std::string& name)
: Fit_IBS(std::move(projectionMesh)), IrrepBasisSet(cache,bsr,cl), itsName(name)
{};

 
} //namespace qchem::BasisSet::Gaussian::PG_Cart
