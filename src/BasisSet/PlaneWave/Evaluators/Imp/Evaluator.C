// File: BasisSet/PlaneWave/Evaluators/Imp/Evaluator.C  PW_Evaluator implementation.
module;
#include <cassert>

module qchem.BasisSet.PlaneWave.Evaluators;
import std.compat;
import qchem.Diagnostics;                     // the ONE diagnostics registry (D-ENV)
import qchem.BasisSet.PlaneWave.Internal.GVectors;   // BuildGs
import qchem.FFT;                // NextPow2 (the XC grid geometry)
import qchem.Vector3D;           // dot product (operator*) + vector arithmetic
import qchem.Blaze;
import qchem.Structure;          // the zero pullbacks' atom count
import qchem.LatticePoints;      // LatticePointBounds: the predictor searches BuildGs' own box

namespace qchem::BasisSet::PlaneWave
{

PW_Evaluator::PW_Evaluator(const ReciprocalLattice& recip, const rvec3_t& k, double Ecut,
                           RasterPolicy raster)
    : itsRecip(recip)
    , itsk(k)
    , itsEcut(Ecut)
    // |det B| = (2 pi)^3 / |det A|, so the direct cell volume V = (2 pi)^3 / V_recip.
    , itsVolume(Cube(2*Pi)/recip.GetCell().GetCellVolume())
    , itsRaster(raster)
{
    itsG = Internal::BuildGs(itsRecip, itsk, Ecut);   // { G : 1/2|k+G|^2 < Ecut }
}

PW_Evaluator::PW_Evaluator(const ReciprocalLattice& recip, const rvec3_t& k, double Ecut, NyquistRaster raster)
    : PW_Evaluator(recip, k, Ecut, RasterPolicy::BallOnly)
{
    if (!(raster.G>=0.0)) throw std::invalid_argument("PW_Evaluator: a stated raster's Nyquist radius must be >= 0");
    itsNyquistG=raster.G;
}

PW_Evaluator::PW_Evaluator(const ReciprocalLattice& recip, const rvec3_t& k, double Ecut, StatedRaster raster)
    : PW_Evaluator(recip, k, Ecut, RasterPolicy::BallOnly)
{
    if (raster.N.x<1 || raster.N.y<1 || raster.N.z<1) throw std::invalid_argument("PW_Evaluator: a stated raster needs N >= 1 on every axis");
    itsStatedN=raster.N;
}

PW_Evaluator::PW_Evaluator(const ReciprocalLattice& recip, const rvec3_t& k, double Ecut, CubeRaster raster)
    : PW_Evaluator(recip, k, Ecut, StatedRaster{raster.N})
{
    if (k.x!=0.0 || k.y!=0.0 || k.z!=0.0) throw std::invalid_argument("PW_Evaluator: a cube raster's {G} is a density grid's, at k = 0 only");
    // The cube REPLACES the sphere BuildGs kept: every |m_i| <= (N_i-1)/2 (closed under m -> -m; an even N drops its unpaired Nyquist
    // plane).  It holds the sphere: the stated raster held the ball's own 2m+1 (checked by FFTGrid() below, as for StatedRaster).
    const ivec3_t h((raster.N.x-1)/2, (raster.N.y-1)/2, (raster.N.z-1)/2);
    itsG.clear();
    itsG.reserve(size_t(2*h.x+1)*size_t(2*h.y+1)*size_t(2*h.z+1));
    for (int a=-h.x; a<=h.x; ++a)
        for (int b=-h.y; b<=h.y; ++b)
            for (int c=-h.z; c<=h.z; ++c)
                itsG.push_back(ivec3_t(a,b,c));
    (void)FFTGrid();   // throws here, not at first use, when N does not hold the sphere's own raster or is not 5-smooth
}

rvec3_t PW_Evaluator::GetGCartesian(const ivec3_t& m) const
{
    return itsRecip.GetCell().ToCartesian(rvec3_t(m)); // B m
}

namespace {
// THE ONE RULE from the sphere's extreme index m to the divisions, shared by the evaluator (m from its {G}) and the predictor (m
// without a list), so the two cannot drift.  AliasFree: 4m+1 resolves the difference set {G-G'} exactly; BallOnly: 2m+1 resolves
// the ball alone, product fold-back accepted as Ecut-controlled discretization error (doc/GPWPlan 0.5(a)).
ivec3_t AutoGridOfExtent(const ivec3_t& extent, RasterPolicy policy, double nyquistG, const ivec3_t& statedN, const ReciprocalLattice& recip)
{
    const int m=std::max({extent.x, extent.y, extent.z});
    int nn = policy==RasterPolicy::AliasFree ? 4*m+1 : 2*m+1;
    if (statedN.x>0)    // a STATED raster: exactly N, which must hold the ball's own raster PER AXIS (2 m_i + 1; GridOwnershipDesign S4a)
    {
        // Per axis, not the isotropic 2 max(m) + 1: a non-cubic cell's axes carry different extents, and pw.x's dense grid (nr_i = 2 nb_i + 1,
        // lane H's qeCompat) is sized per axis.  A stated raster is a BallOnly one (the StatedRaster / CubeRaster constructors), so 2m+1.
        const ivec3_t need(2*extent.x+1, 2*extent.y+1, 2*extent.z+1);
        const char axis = statedN.x<need.x ? 'x' : statedN.y<need.y ? 'y' : statedN.z<need.z ? 'z' : 0;
        if (axis)
            throw std::invalid_argument("PW_Evaluator: the stated raster "+std::to_string(statedN.x)+"x"+std::to_string(statedN.y)+"x"
                                        +std::to_string(statedN.z)+" cannot hold the ball's own raster "+std::to_string(need.x)+"x"
                                        +std::to_string(need.y)+"x"+std::to_string(need.z)+" on axis "+axis);
        return statedN;
    }
    if (nyquistG>0.0)   // a STATED raster: raise N until pi N/|a_i| >= G_N on every axis (the direct cell: the reciprocal's reciprocal)
    {
        // ISOTROPIC, as the policy rasters are: an imposed run star-averages the raster under the crystal ops, which needs a grid every
        // op maps onto itself -- per-axis N broke it on Si's 2x1x1 supercell (XC off by 2.3 Ha, C2 step 3, 2026-10-31).
        const CellGeometry A=recip.GetCell().MakeReciprocal().SizingGeometry();   // the frozen rule: N decided on the sizing box
        auto need=[&](const rvec3_t& e){ return int(std::ceil(nyquistG*norm(A.ToCartesian(e))/Pi*(1.0-1e-12))); };
        nn=std::max({nn, need(rvec3_t(1,0,0)), need(rvec3_t(0,1,0)), need(rvec3_t(0,0,1))});
    }
    return ivec3_t(nn,nn,nn);
}

// AutoGrid divisions rounded up to 5-SMOOTH numbers (2^a 3^b 5^c) -- the mixed-radix FFT menu
// (qchem.FFT dispatches non-pow2 N to PocketFFT; doc/GPWPlan.md mixed-radix increment 2026-07-22).
// A larger grid still resolves the difference set without aliasing, so padding is at worst slightly
// more accurate; the FINER menu is the raster-volume lever (pow2 padding cost NaF 128^3 where the
// 5-smooth menu admits 75^3-class rasters -- every N^3-scaled cost shrinks: boxes, streams, sweeps).
// Flipping this policy moved every grid-derived anchor (the one-time re-pin, same increment).
ivec3_t FFTGridOfAuto(const ivec3_t& a, const ivec3_t& statedN)
{
    const ivec3_t n(int(qchem::FFT::Next5Smooth(a.x)), int(qchem::FFT::Next5Smooth(a.y)), int(qchem::FFT::Next5Smooth(a.z)));
    if (statedN.x>0)
    {
        const char axis = n.x!=statedN.x ? 'x' : n.y!=statedN.y ? 'y' : n.z!=statedN.z ? 'z' : 0;
        const int  bad  = axis=='x' ? statedN.x : axis=='y' ? statedN.y : statedN.z;
        if (axis)
            throw std::invalid_argument("PW_Evaluator: a stated raster must be 5-smooth (the FFT menu); "+std::to_string(bad)+" on axis "+axis
                                        +" is not");
    }
    return n;
}

// THE SPHERE'S EXTREME INDEX PER AXIS at k = 0, max over kept G of |m_i| for each i, by BuildGs' own predicate and arithmetic (see
// PredictFFTGrid; lane H's per-axis draft, GridOwnershipDesign S4a).
// Kept: m in LatticePointBounds' box, GetDistance(m) <= Gmax (LatticePointsInSphere) and 0.5 |m|^2 < Ecut (BuildGs).  The sphere is
// symmetric under m -> -m (GetDistance squares), so max |m_i| = max m_i.
ivec3_t SphereExtent(const ReciprocalLattice& recip, double Ecut)
{
    const CellGeometry B=recip.GetCell().SizingGeometry();
    const rvec3_t k0(0,0,0);
    const double Gmax=std::sqrt(2*Ecut)+B.GetDistance(k0);
    const ivec3_t nc=LatticePointBounds(B, Gmax);
    auto kept=[&](const ivec3_t& m)
    {
        if (!(B.GetDistance(m)<=Gmax)) return false;   // LatticePointsInSphere's test (the int vector, as it passes it)
        const double kG=B.GetDistance(k0+m);             // BuildGs' test
        return 0.5*kG*kG < Ecut;
    };
    auto comp=[](ivec3_t& v, int a) -> int& { return a==0 ? v.x : a==1 ? v.y : v.z; };
    const int bound[3]={nc.x, nc.y, nc.z};
    int extent[3]={0,0,0};
    for (int i=0;i<3;++i)
    {
        const int j=(i+1)%3, l=(i+2)%3;
        for (int t=bound[i]; t>extent[i]; --t)   // from the box edge down: the first index any kept G reaches is this axis's extent
        {
            bool any=false;
            for (int nj=-bound[j]; nj<=bound[j] && !any; ++nj)
            {
                // |B m|^2 is a convex quadratic in m_l: its real minimiser from three samples, then the integers around it.
                ivec3_t m(0,0,0); comp(m,i)=t; comp(m,j)=nj;
                auto q=[&](int x){ ivec3_t v=m; comp(v,l)=x; const double d=B.GetDistance(v); return d*d; };
                const double q0=q(0), qp=q(1), qm=q(-1);
                const double a=0.5*(qp+qm)-q0, b=0.5*(qp-qm);
                const double xs = a>0.0 ? -b/(2.0*a) : 0.0;
                const int x0=int(std::floor(xs));
                for (int x=std::max(x0-1, -bound[l]); x<=std::min(x0+2, bound[l]) && !any; ++x)
                {
                    ivec3_t v=m; comp(v,l)=x;
                    any=kept(v);
                }
            }
            if (any) { extent[i]=t; break; }
        }
    }
    return ivec3_t(extent[0], extent[1], extent[2]);
}
} // namespace

// Grid divisions resolving the difference set without aliasing: N > 2*(2*maxComp).  Cached (depends on itsG).
ivec3_t PW_Evaluator::AutoGrid() const
{
    if (itsAutoGrid.x==0)   // not yet computed
    {
        ivec3_t m(0,0,0);   // the extent PER AXIS (a stated raster is checked per axis; the policy rasters take the max)
        for (const ivec3_t& g : itsG) m=ivec3_t(std::max(m.x, std::abs(g.x)), std::max(m.y, std::abs(g.y)), std::max(m.z, std::abs(g.z)));
        itsAutoGrid=AutoGridOfExtent(m, itsRaster, itsNyquistG, itsStatedN, itsRecip);
    }
    return itsAutoGrid;
}

// AutoGrid padded to the 5-smooth FFT menu (FFTGridOfAuto).  Cached.
ivec3_t PW_Evaluator::FFTGrid() const
{
    if (itsFFTGrid.x==0) itsFFTGrid=FFTGridOfAuto(AutoGrid(), itsStatedN);   // not yet computed
    return itsFFTGrid;
}

ivec3_t PredictFFTGrid(const ReciprocalLattice& recip, double Ecut, NyquistRaster raster)
{
    if (!(raster.G>=0.0)) throw std::invalid_argument("PredictFFTGrid: a stated raster's Nyquist radius must be >= 0");
    assert(Ecut>0.0);
    return FFTGridOfAuto(AutoGridOfExtent(SphereExtent(recip, Ecut), RasterPolicy::BallOnly, raster.G, ivec3_t(0,0,0), recip), ivec3_t(0,0,0));
}

ivec3_t PredictFFTGrid(const ReciprocalLattice& recip, double Ecut, StatedRaster raster)
{
    if (raster.N.x<1 || raster.N.y<1 || raster.N.z<1) throw std::invalid_argument("PredictFFTGrid: a stated raster needs N >= 1 on every axis");
    assert(Ecut>0.0);
    return FFTGridOfAuto(AutoGridOfExtent(SphereExtent(recip, Ecut), RasterPolicy::BallOnly, -1.0, raster.N, recip), raster.N);
}

// The fitted field's coefficients over this basis's own {G} (a GridCoeff gather) -- for op(r) evaluation.
// A DENSITY/FIT operation (iterates {G} + the FFT grid), so it lives on PW_Grid_Evaluator, reaching {G} via
// the base accessor Gs() and the per-G lookup via the held grid engine.
// GPW_FIELD_SPECTRUM=1: HOW BIG DOES THIS {G} BALL ACTUALLY NEED TO BE?
//
// The Vxc fit basis is built at {G}_vxc = relCutoff * {G}_rho and relCutoff is 1.0 for every functional
// today (GridCutoffFactor defaults to 1), so v_xc is expanded over the FULL density ball -- 24k vectors on
// MnO.  That matters beyond memory: a plane-wave fit on a NON-RASTER mesh is no longer discretely
// orthonormal, so it needs the overlap metric S = <c_a|c_b>, and |{G}|^2 at 24k is not a matrix anyone
// inverts.  At 1/3 the RADIUS it is 1/27 the volume -- ~900 vectors, S ~ 900^2, one Cholesky per geometry.
//
// So the question is where the coefficients have actually decayed, and it is answerable for free from the
// fit that just ran.  Reported as the CUMULATIVE FRACTION OF sum|c|^2 inside a given radius fraction: read
// off the radius that captures 1-eps and that is the ball the fit needs.  Physically v_xc ~ rho^(1/3) for
// Dirac exchange, and the cube root flattens rho's cusps, so its spectrum should decay much faster than the
// density's -- this measures whether it does rather than assuming it.
void ReportFieldSpectrum(const ΔG_Map& m, const ReciprocalLattice& recip)
{
    static const bool on=qchem::Diagnostics::Enabled("field_spectrum");
    if (!on || m.empty()) return;
    double gmax=0.0, total=0.0;
    for (const auto& [dm,c] : m) { gmax=std::max(gmax, recip.GetGLength(dm)); total+=std::norm(dcmplx(c)); }
    if (gmax<=0.0 || total<=0.0) return;
    constexpr size_t kNBin=10;
    double binPow[kNBin]={0,0,0,0,0,0,0,0,0,0}; size_t binN[kNBin]={0,0,0,0,0,0,0,0,0,0};
    for (const auto& [dm,c] : m)
    {
        size_t b=size_t((recip.GetGLength(dm)/gmax)*double(kNBin)); if (b>=kNBin) b=kNBin-1;
        binPow[b]+=std::norm(dcmplx(c)); binN[b]++;
    }
    std::cout<<"[field spectrum] |{G}|="<<m.size()<<" Gmax="<<gmax
             <<"  cumulative fraction of sum|c|^2 inside radius x*Gmax:";
    double cum=0.0; size_t cumN=0;
    for (size_t b=0;b<kNBin;b++)
    {
        cum+=binPow[b]/total; cumN+=binN[b];
        std::cout<<"  "<<(b+1)*10<<"%:"<<cum<<"("<<cumN<<"G)";
    }
    std::cout<<std::endl;
}

std::shared_ptr<const qcMesh::RasterGrid> PW_Grid_Evaluator::RasterOf(const PW_Evaluator& ball, qcMesh::RasterGridRegistry& grids)
{
    const CellGeometry B=ball.Recip().GetCell();
    return grids.Get(B.MakeReciprocal().GetCellMatrix(), B.GetCellMatrix(), ball.Volume(), ball.FFTGrid());
}

// The cell recovers the direct box from the reciprocal one (A = 2 pi B^-T) and formats the line: UnitCell is the one owner of
// uniform-grid reporting.  This fit passes the role its factory constructed it with.
void PW_Grid_Evaluator::AnnounceGrid(const std::string& role) const
{
    Recip().GetCell().MakeReciprocal().EmitUniformGridReport(role, FFTGrid());
}

PW_Grid_Evaluator::PW_Grid_Evaluator(const PW_Evaluator& ball, std::shared_ptr<const qcMesh::RasterGrid> grid)
    : PW_Evaluator(ball), itsGrid(std::move(grid))
{
    if (!itsGrid)
        throw std::invalid_argument("PW_Grid_Evaluator: no r-grid object was handed in (a fit is built FROM the policy layer's grid, "
                                    "qcMesh::RasterGridRegistry; it never builds one)");
    const ivec3_t n=FFTGrid(), g=itsGrid->FFTGrid();
    bool sameCell = itsGrid->Volume()==Volume();
    for (int i=0;i<3 && sameCell;i++)
    {
        const ivec3_t m(i==0, i==1, i==2);
        sameCell = itsGrid->GetGCartesian(m)==GetGCartesian(m);
    }
    if (n!=g || !sameCell)
        throw std::invalid_argument("PW_Grid_Evaluator: the r-grid object handed in ("+std::to_string(g.x)+"x"+std::to_string(g.y)+"x"
                                    +std::to_string(g.z)+") is not the raster this ball requires ("+std::to_string(n.x)+"x"+std::to_string(n.y)
                                    +"x"+std::to_string(n.z)+") on its cell"+(sameCell ? "" : " (the cell differs)"));
}

ΔG_Map PW_Grid_Evaluator::FieldCoeffs(const cvec_t& Vt) const
{
    ΔG_Map m;
    for (const ivec3_t& G : Gs()) m[G]=itsGrid->GridCoeff(Vt, G);
    ReportFieldSpectrum(m, Recip());
    return m;
}

// The ADJOINT of EvalField (see the face): c(G) = (1/Omega) Sum_g w_g v(r_g) e^{-iG.r_g}, over THIS basis's
// own {G} -- one weight-vector contraction per G, so it takes any point set and any weights.  O(|{G}| x npts)
// by construction: the FFT that does all of these at once needs the points to BE a raster, which is exactly
// the assumption this entry point exists to drop.  TRUNCATING, not aliasing (see the \warning on the face).
ΔG_Map PW_Grid_Evaluator::ProjectField(const rvec3vec_t& pts, const rvec_t& w, const rvec_t& vals) const
{
    assert(pts.size()==vals.size() && pts.size()==w.size() &&
           "PW_Grid_Evaluator::ProjectField: points, weights and values must agree in length");
    const CellGeometry& B=Recip().GetCell();
    const double invOmega=1.0/Volume();
    ΔG_Map m;
    for (const ivec3_t& dm : Gs())
    {
        const rvec3_t G=B.ToCartesian(rvec3_t(double(dm.x),double(dm.y),double(dm.z)));
        double re=0.0, im=0.0;
        for (size_t g=0; g<pts.size(); ++g)
        {
            const double ph=G*pts[g], wv=w[g]*vals[g];
            re+=wv*cos(ph); im-=wv*sin(ph);          // e^{-iG.r}
        }
        m[dm]=invOmega*dcmplx(re,im);
    }
    return m;
}

// Analytic structure-factor density over this engine's own {G}: rho-tilde(G) = (1/Omega) Sum_atoms
// formFactor(Z,|B.G|^2) e^{-i(B.G).R}.  formFactor is the atomic density's 1-D radial Fourier transform, so
// this is ANALYTIC per G -- no 3-D grid, no aliasing of the peaked density (unlike sample+FFT).  A DENSITY:
// G=0 is KEPT (= total charge / Omega).  The SAD seed calls this on its OWN fit basis (never the orbital one).
// Grid-free ({G}+B+Omega from the base) but a density-side operation, so it lives on PW_Grid_Evaluator.
ΔG_Map PW_Grid_Evaluator::MakeFourierDensity(const Structure* atoms,
                          const std::function<double(int,double)>& formFactor) const
{
    const CellGeometry& B=Recip().GetCell();
    ΔG_Map rho;
    for (const ivec3_t& dm : Gs())                     // this basis's own {G} (the density's Fourier support)
    {
        rvec3_t dG=B.ToCartesian(rvec3_t(dm));
        double  g2=dG*dG;
        dcmplx  acc(0.0);                               // (form factor) x (structure factor)
        for (const Site& a : atoms->Sites()) acc += formFactor(a.Z,g2)*std::exp(dcmplx(0.0,-(dG*a.R)));
        rho[dm]=acc/Volume();
    }
    return rho;
}

// Reusable local-potential assembly: <G|V|G'> = (1/Omega) Sum_a f(Z_a,|dG|^2) e^{-i dG.tau_a}, dG=0 dropped
// (the neutralising background).  Hermitian: V(-dG)=conj(V(dG)) since the structure factor conjugates and the
// (real) form factor is even.  MakeNuclear is this with the bare-Coulomb f; a pseudopotential local term reuses
// it with its own form factor -- so the structure-factor loop lives ONCE, here on the grid engine.
chmat_t PW_Evaluator::LocalPotentialMatrix(const Structure* cl,
                          const std::function<double(int,double)>& formFactor) const
{
    const CellGeometry& B=itsRecip.GetCell();
    return OverlapMatrix([&](const ivec3_t& dm)->dcmplx
    {
        if (dm.x==0 && dm.y==0 && dm.z==0) return dcmplx(0.0);   // drop dG=0
        rvec3_t dG=B.ToCartesian(rvec3_t(dm));                    // dG = B.dm (Cartesian)
        double  g2=dG*dG;
        dcmplx  acc(0.0);                                         // (form factor) x (structure factor)
        for (const Site& a : cl->Sites()) acc += formFactor(a.Z,g2)*std::exp(dcmplx(0.0,-(dG*a.R)));
        return acc/Volume();
    });
}

// Bare-Coulomb electron-nucleus attraction: the local potential with f(Z,g2) = -4 pi Z / g2, i.e.
// <G|V|G'> = -(4 pi/Omega) Sum_a Z_a e^{-i dG.tau_a}/|dG|^2, dG=0 dropped.  The 1E nuclear block.
chmat_t PW_Evaluator::NuclearMatrix(const Structure* cl) const
{
    return LocalPotentialMatrix(cl, [](int Z, double g2){ return -FourPi*Z/g2; });
}

namespace
{
// The delta support: one column per difference dm=G_i-G_j, listing the (i,j) pairs that hit it, row-major
// (i outer, j inner) so a per-column left-fold reproduces the density contraction exactly.
void BuildPairProjectionColumns(const std::vector<ivec3_t>& G, std::vector<PairProjection<dcmplx>::Column>& cols)
{
    size_t n=G.size();
    cols.clear();
    std::map<ivec3_t,int,IVec3Less> colOf;          // dm -> column index (build-time lookup only)
    for (size_t i=0;i<n;i++)
        for (size_t j=0;j<n;j++)
        {
            ivec3_t dm=G[i]-G[j];
            auto it=colOf.find(dm);
            int c;
            if (it==colOf.end()) { c=int(cols.size()); colOf[dm]=c; cols.push_back({dm,{}}); }
            else                   c=it->second;
            cols[c].pairs.push_back({int(i),int(j)});
        }
}
} //anon

// Coulomb 3-centre tensor over this engine's {G}: delta support + diagonal Poisson kernel 4pi/|G_c|^2
// (dm=0 -> 0, the dropped G=0 background).  A density contracts D against it (Contract) for V_H.
PairProjection<dcmplx> PW_Evaluator::Repulsion3CTensor() const
{
    PairProjection<dcmplx> g;
    g.volume=Volume();
    // THE COULOMB 3-CENTRE INTEGRAL, ADJOINT ONLY (doc/Records/VOneOfN_D2Design.md §1a (A), user 2026-11-08; the forward went
    // in 3c): <i|1/r|G> = k(G)<i|G|j>, the "second round of 3-centre repulsion integrals" a fitted Hartree term contracts its
    // fit with -- the physics, applied when the term asks for repulsion and never in a projection.  No columns: a density
    // projects through Overlap3C, so nothing contracts D into this tensor.
    g.applyAdjoint=[lookup=AdjointLookup(), recip=itsRecip](const std::function<dcmplx(const ivec3_t&)>& f) -> chmat_t
        {return lookup([&](const ivec3_t& dm){return recip.CoulombKernel(dm)*f(dm);});};
    g.applyAdjointPullback=ZeroPullback();
    g.applyAdjointVirial=ZeroVirial();
    return g;
}

// Overlap 3-centre tensor: delta support, EMPTY kernel (overlap metric).
PairProjection<dcmplx> PW_Evaluator::Overlap3CTensor() const
{
    PairProjection<dcmplx> g;
    BuildPairProjectionColumns(itsG, g.columns);
    g.volume=Volume();
    g.applyAdjoint=AdjointLookup();
    g.applyAdjointPullback=ZeroPullback();
    g.applyAdjointVirial=ZeroVirial();
    return g;
}

// The orbital side of the lookup's strain derivative (CellHalf_Design §5; lane H 2026-11-10): IDENTICALLY ZERO.  A plane wave's pair counts
// N_G = Σ_{G_i−G_j=G} D_ij are fixed by the G indices, which the frozen rule holds under a strain (CellGeometry's sizing box), and every
// cell dependence of <i|f|j> beyond them is the fit side's (Ω, the kernel): the fitter's own.
std::function<rmat3d_t(const std::function<dcmplx(const ivec3_t&)>&, const chmat_t&, const Structure*)> PW_Evaluator::ZeroVirial()
{
    return [](const std::function<dcmplx(const ivec3_t&)>&, const chmat_t&, const Structure*) -> rmat3d_t {return rmat3d_t(0,0,0, 0,0,0, 0,0,0);};
}

// The pullback of the Fourier lookup (GeometryOptimizationPlan §13.2, lane B 2026-11-09): IDENTICALLY ZERO.  A plane wave has no centre,
// so <i|f|j> at fixed f does not move with any atom: a plane-wave Hartree or XC term has no fixed-D force (its structure-factor
// force is the PP terms').  A realization, not a refusal: the zero is the exact answer.
std::function<rvec3vec_t(const std::function<dcmplx(const ivec3_t&)>&, const chmat_t&, const Structure*)> PW_Evaluator::ZeroPullback()
{
    return [](const std::function<dcmplx(const ivec3_t&)>&, const chmat_t&, const Structure* st) -> rvec3vec_t
    {
        if (!st) throw std::invalid_argument("PW_Evaluator: a pullback needs the structure (its atom count)");
        return rvec3vec_t(st->GetNumAtoms(), rvec3_t(0,0,0));
    };
}

// The PairProjection<dcmplx> BACKWARD realization for plane waves: <i|f|j> = f(m_i-m_j) (== OverlapMatrix), the Fourier lookup.
// Self-contained (captures the orbital {G} by value), so the closure outlives the evaluator in the tensor cache.
std::function<chmat_t(const std::function<dcmplx(const ivec3_t&)>&)> PW_Evaluator::AdjointLookup() const
{
    return [G=itsG](const std::function<dcmplx(const ivec3_t&)>& f) -> chmat_t
    {
        const size_t n=G.size();
        chmat_t V=blazem::zeroH<dcmplx>(n);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) V(i,j)=f(G[i]-G[j]);
        return V;
    };
}

// Plane waves are orthonormal over the cell: <G|G'> = delta_{GG'}.
chmat_t PW_Evaluator::OverlapMatrix() const
{
    size_t n=size();
    chmat_t S=blazem::zeroH<dcmplx>(n);   // hmat_t(n) does NOT zero the off-diagonals
    for (size_t i=0; i<n; i++) S(i,i)=1.0;
    return S;
}

// <p^2> = <-nabla^2> building block (NO 1/2 -- the Hamiltonian applies it).  For a plane wave
// -nabla^2 e^{i(k+G).r} = |k+G|^2 e^{i(k+G).r}, so the matrix is diagonal in |k+G|^2.
chmat_t PW_Evaluator::KineticMatrix() const
{
    const CellGeometry& B=itsRecip.GetCell();
    size_t n=size();
    chmat_t S=blazem::zeroH<dcmplx>(n);   // off-diagonals are exactly zero
    for (size_t i=0; i<n; i++)
    {
        double kG=B.GetDistance(itsk+itsG[i]); // |k+G|
        S(i,i)=kG*kG;
    }
    return S;
}

// <G|V|G'> = Vtilde(m(G) - m(G')).  Fill the upper triangle; HermitianMatrix mirrors the conjugate.
chmat_t PW_Evaluator::OverlapMatrix(const std::function<dcmplx(const ivec3_t&)>& Vtilde) const
{
    size_t n=size();
    chmat_t V=blazem::zeroH<dcmplx>(n);
    for (size_t i=0; i<n; i++)
        for (size_t j=i; j<n; j++)
            V(i,j)=Vtilde(itsG[i]-itsG[j]);
    return V;
}

cvec_t PW_Evaluator::Eval(const rvec3_t& r) const
{
    size_t n=size();
    double invSqrtV=1.0/sqrt(itsVolume);
    cvec_t v(n);
    for (size_t i=0; i<n; i++)
    {
        double phase=GetGCartesian(itsG[i])*r + itsRecip.GetCell().ToCartesian(itsk)*r; // (k+G).r
        v[i]=dcmplx(cos(phase),sin(phase))*invSqrtV;
    }
    return v;
}

cvec3vec_t PW_Evaluator::EvalGradient(const rvec3_t& r) const
{
    // grad e^{i(k+G).r}/sqrt(V) = i(k+G) e^{i(k+G).r}/sqrt(V).
    const dcmplx im(0.0,1.0);
    size_t n=size();
    double invSqrtV=1.0/sqrt(itsVolume);
    rvec3_t kCart=itsRecip.GetCell().ToCartesian(itsk);
    cvec3vec_t g(n);
    for (size_t i=0; i<n; i++)
    {
        rvec3_t kG=kCart+GetGCartesian(itsG[i]); // k+G (Cartesian)
        double phase=kG*r;
        dcmplx val=dcmplx(cos(phase),sin(phase))*invSqrtV;
        g[i]=vec3_t<dcmplx>(im*kG.x*val, im*kG.y*val, im*kG.z*val);
    }
    return g;
}

std::string PW_Evaluator::IDFragment() const
{
    // The cache key must satisfy the DBCacheClient contract: equal physics <=> equal string.  k/Ecut/nG
    // alone are NOT enough -- every G-space matrix (kinetic 1/2|k+G|^2, the Coulomb kernel 4pi/|G|^2, the
    // 1/Omega normalisation) depends on the reciprocal CELL METRIC B, and two differently-shaped cells can
    // share an nG.  So append B's three Cartesian columns (B.e_i = ToCartesian of the unit fractional axes),
    // which pin |G|^2 and Omega exactly.  (Without this the process-wide cache could hand a same-nG neighbour
    // the wrong kernel -- the per-instance member cache this replaces could never collide.)
    // B (and its sizing box) at full precision: a finite-difference strain must never share a neighbour's kernel.
    return std::string("|k=")+KeyString(itsk)   // EXACT (2026-11-12): never a printed double
                 +"|Ecut="+KeyString(itsEcut)
                 +"|nG="+std::to_string(itsG.size())
                 +"|B="+itsRecip.GetCell().KeyFragment();
}

} //namespace
