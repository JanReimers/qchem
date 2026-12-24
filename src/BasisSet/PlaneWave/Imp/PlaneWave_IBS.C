// File: BasisSet/PlaneWave/Imp/PlaneWave_IBS.C  Plane-wave irrep basis set implementation.
//
// Grid-geometry methods (op(r), overlap/kinetic, the {G} set, MakeOverlap, the FFT grid) live in the
// shared PW_Evaluator (this basis IS-A one, reached through the Lattice::*_IBS mixins).  What remains here is the
// orbital-only, atom/model-driven assembly: the density-driven G-space Hartree/XC route and the external
// pseudopotential.  Those read the shared grid data through the evaluator accessors (Gs(), Volume(),
// Recip(), kFrac(), GetGCartesian, MakeOverlap, the FFT-grid helpers).
module qchem.BasisSet.PlaneWave.PlaneWave_IBS;
import std.compat;
import qchem.BasisSet.PlaneWave.PlaneWaveFit_IBS;   // the auxiliary density-fit basis CreateCDFitBasisSet builds
import qchem.Symmetry.Factory;   // BlochFactory (the convenience ctor builds the Bloch irrep)
import qchem.Symmetry.Lattice_3D.BlochQN;   // Symmetry::Lattice_3D::Getk (prys k out of the abstract Bloch irrep)
import qchem.Symmetry.Lattice_3D.SpaceGroup;   // ImageOfGIndex (the one plane-wave transform rule, MakeMonomial)
import qchem.Structure;          // Atom (itsZ, itsR) + atom iteration for MakeNuclear
import qchem.SpecialFunctions;   // LegendreP (the (2l+1)P_l angular factor)
import qchem.BasisSet.PlaneWave.Internal.KPlusG;     // KPlusG (Cartesian k+G, |k+G|, cos gamma)
import qchem.BasisSet.Internal.PairWeightTable;   // ComplexWeightTable: the one-electron sums' dense table
import qchem.BasisSet.PlaneWave.Internal.GVectors;   // BuildGs (the enlarged sphere of MakeSetOverlap)
import qchem.Math.Angular;       // SphericalLMultiplet (the set's raw solid harmonics)
import qchem.Timing;      // report::Timed / TimingWindow (the timing ledger)
import qchem.Blaze;
import qchem.Vector3D;           // dot product (operator*) + vector arithmetic

namespace qchem::BasisSet::PlaneWave
{

// The G re-indexing moved here from the PW_BasisSet ctor (V-BS-SYMMETRY S3): the block owns its G list, so it builds its rep.
PlaneWave_IBS::Monomial PlaneWave_IBS::MakeMonomial(const Symmetry::SymOp& g) const
{
    const rvec3_t k=Symmetry::Lattice_3D::Getk(GetSymmetry());
    if (k.x!=0.0 || k.y!=0.0 || k.z!=0.0)
        throw std::logic_error("PlaneWave_IBS::MakeMonomial: the plane-wave op rep is built at Γ only");
    const std::vector<ivec3_t>& G=Gs();
    std::map<std::tuple<int,int,int>,size_t> index;
    for (size_t i=0;i<G.size();i++) index[{G[i].x,G[i].y,G[i].z}]=i;
    // THE one plane-wave rule (Symmetry::Lattice_3D::ImageOfGIndex, shared with the ρ̃ star-average): wave j goes to W^T G_j
    // with e^{+2πi G_j·τ}.  The operator rep reads the same pairing as a GATHER -- column i takes wave perm[i]=j, where
    // G_i = W^T G_j (i.e. G_j = W^{-T} G_i) -- with the conjugate phase.
    Monomial rep{std::vector<size_t>(G.size()), cvec_t(G.size())};
    for (size_t j=0;j<G.size();j++)
    {
        const Symmetry::Lattice_3D::GIndexImage img=Symmetry::Lattice_3D::ImageOfGIndex(g, G[j]);
        if (img.offLattice>=1e-8) throw std::logic_error("PlaneWave_IBS::MakeMonomial: W is not a lattice operation");
        auto it=index.find({img.m.x,img.m.y,img.m.z});
        if (it==index.end()) throw std::logic_error("PlaneWave_IBS::MakeMonomial: the op maps a plane wave out of the cutoff ball -- it is not a symmetry of the lattice");
        rep.perm[it->second]=j;
        rep.phase[it->second]=std::conj(img.phase);
    }
    return rep;
}


PlaneWave_IBS::PlaneWave_IBS(const std::shared_ptr<BasisCache>& cache, const ReciprocalLattice& recip, const sym_t& irrep, double Ecut)
    : ::qchem::BasisSet::IrrepBasisSetImp<dcmplx>(irrep, cache)
    , PW_Evaluator(recip, Symmetry::Lattice_3D::Getk(irrep), Ecut) // the Bloch irrep IS the k-label; pry it out
{}

// Convenience: build the Bloch irrep from BZ-grid indices and delegate to the primary constructor.
PlaneWave_IBS::PlaneWave_IBS(const std::shared_ptr<BasisCache>& cache, const ReciprocalLattice& recip, const ivec3_t& N,
                             const ivec3_t& kIndex, double Ecut)
    : PlaneWave_IBS(cache, recip, Symmetry::BlochFactory(N,kIndex), Ecut)
{}

// The real-space DFT-integration oracles -- Overlap(f)/Repulsion(rho)/Integral(f) over a ScalarFunction --
// were test-only cross-checks; they moved to UnitTests/PlaneWaveDFTUT.C as free functions over the public
// evaluator grid accessors (UniformGrid/AutoGrid/Gs/MakeOverlap/Volume/Recip).  MakeRepulsion3C/MakeOverlap3C
// (the D-free {G} 3-centre builds) and MakeFourierDensity moved to the shared grid engine (PW_Evaluator).

// MakeNuclear (bare-Coulomb 1E block) moved to the evaluator (PW_Evaluator::NuclearMatrix), inherited via
// Lattice::Orbital_1E_IBS.

// A species LOCAL FIELD: forward to the shared structure-factor assembly on the grid engine
// (PW_Evaluator::LocalPotentialMatrix) with the field's form factor for the requested range.  The service
// face (Orbital_PP_IBS) stays here; the assembly loop lives ONCE on the evaluator (also drives MakeNuclear).
// A plane-wave basis assembles every range analytically in G-space (no grid), so the range is a trivial
// callback swap -- the CP2K split's efficiency payoff is GPW-side (it dodges the sharp-field local grid
// sweep for the long, deep-well part), but the uniform face lets PW_Hartree/PW_Pseudo drive either basis
// without a basis-type branch.
chmat_t PlaneWave_IBS::MakeSpeciesFieldMatrix(const Structure* cl, const SpeciesRadialField& f, FieldRange rng, const IrrepBasisSet_IDs* /*raster: the G-space sum is exact on my ball*/) const
{
    return LocalPotentialMatrix(cl, [&f,rng](int Z, double g2){ return f.ValueQ(Z,g2,rng); });
}

// V_NL(G,G') = (1/Omega) Sum_a e^{-i(G-G').tau_a} Sum_p (2l_p+1) P_{l_p}(cos gamma) betã_p(|k+G|) D_p
//              betã_p(|k+G'|),  gamma = angle(k+G, k+G').
// Per atom & projector & m this is rank-1: |beta> D <beta|.  Hermitian; real for atoms at the origin.
chmat_t PlaneWave_IBS::MakeProjectorMatrix(const Structure* cl, const SpeciesProjectorSet& v) const
{
    const CellGeometry& B=Recip().GetCell();
    size_t n=GetNumFunctions();
    const std::vector<ivec3_t>& G=Gs();
    Internal::KPlusG kg(B, kFrac(), G);             // Cartesian k+G, |k+G|, and cos(gamma)

    int maxL=0;                                     // highest projector channel present
    for (const Site& a : cl->Sites())
        for (size_t p=0; p<v.Count(a.Z); p++)
            maxL=std::max(maxL, v.L(a.Z,p));

    chmat_t V=blazem::zeroH<dcmplx>(n);
    for (size_t i=0; i<n; i++)
        for (size_t j=i; j<n; j++)
        {
            rvec3_t dG=B.ToCartesian(rvec3_t(G[i]-G[j]));
            rvec_t P=SpecialFunctions::LegendreP(maxL, kg.CosGamma(i,j));
            dcmplx acc(0.0);
            for (const Site& a : cl->Sites())
            {
                double s=0.0;                       // Sum_p (2l+1)P_l(cos gamma) betã_p(q_i) D_p betã_p(q_j)
                for (size_t p=0; p<v.Count(a.Z); p++)
                {
                    int l=v.L(a.Z,p);
                    s += (2*l+1)*P[l] * v.RadialQ(a.Z,p,kg.Norm(i))*v.Weight(a.Z,p)
                                       *v.RadialQ(a.Z,p,kg.Norm(j));
                }
                acc += s*std::exp(dcmplx(0.0,-(dG*a.R)));
            }
            V(i,j)=acc/Volume();
        }
    return V;
}

//------------------------------------------------------------------------------ the structure-factor pullbacks (GeometryOptimizationPlan §13.2)
// E = Tr(D V) = Σ_ij conj(D_ij) V_ij for Hermitian D and V, and V = Σ_a V^a with V^a_ij ∝ e^{-iΔG_ij·τ_a}: the plane waves stay put, so the
// atom's own block is all that moves, ∂V_ij/∂τ_a = −iΔG_ij V^a_ij.  The ΔG = 0 element drops out by its factor.
template <class PerAtom> rvec3vec_t PlaneWave_IBS::StructureFactorPullback(const Structure* cl, const chmat_t& D, PerAtom&& perAtom) const
{
    if (!cl) throw std::invalid_argument("PlaneWave_IBS: a geometry pullback needs the structure");
    const size_t n=GetNumFunctions();
    if (D.rows()!=n) throw std::invalid_argument("PlaneWave_IBS: D is "+std::to_string(D.rows())+" square for "+std::to_string(n)+" plane waves");
    const CellGeometry& B=Recip().GetCell();
    const std::vector<ivec3_t>& G=Gs();
    const size_t N=cl->GetNumAtoms();
    rvec3vec_t F(N, rvec3_t(0,0,0));
    for (size_t i=0; i<n; i++)
        for (size_t j=0; j<n; j++)
        {
            if (G[i]==G[j]) continue;
            const rvec3_t dG=B.ToCartesian(rvec3_t(G[i]-G[j]));
            const dcmplx cD=std::conj(D(i,j));
            for (size_t a=0; a<N; a++)
                F[a]+=std::real(cD*dcmplx(0.0,-1.0)*perAtom(i,j,a,dG))*dG;
        }
    return F;
}

namespace
{
//! The density's PAIR WEIGHTS as the Hermitian table a plane-wave pullback contracts (user rulings 2026-12-19, V-BLOCK-DENSITY-SEAL): a
//! plane wave's weight carries no image, so it is the complex D itself (\c PairWeights' complex Fill), stored by its upper triangle.
chmat_t DensityTable(const PairWeights& w, size_t n, const char* who)
{
    if (w.NumFunctions()!=n)
        throw std::invalid_argument(std::string(who)+": D is "+std::to_string(w.NumFunctions())+" square for "+std::to_string(n)+" plane waves");
    const mat_t<dcmplx> W=ComplexWeightTable(w, who);
    chmat_t D(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=W(i,j);
    return D;
}
} //anon

Outcome<rvec3vec_t,AD::NoGradient> PlaneWave_IBS::MakeSpeciesFieldPullback(const Structure* cl, const SpeciesRadialField& f, FieldRange rng, const IrrepBasisSet_IDs*,
                                                                          const PairWeights& w) const
{
    const chmat_t D=DensityTable(w, GetNumFunctions(), "PlaneWave_IBS::MakeSpeciesFieldPullback");
    const double Om=Volume();
    return Outcome<rvec3vec_t,AD::NoGradient>::Ok(StructureFactorPullback(cl, D, [&](size_t, size_t, size_t a, const rvec3_t& dG)
    {
        const Site& s=cl->Sites()[a];
        return f.ValueQ(s.Z, dG*dG, rng)*std::exp(dcmplx(0.0,-(dG*s.R)))/Om;
    }));
}

Outcome<rvec3vec_t,AD::NoGradient> PlaneWave_IBS::MakeNuclearPullback(const PairWeights& w, const Structure* cl) const
{
    const chmat_t D=DensityTable(w, GetNumFunctions(), "PlaneWave_IBS::MakeNuclearPullback");
    const double Om=Volume();
    return Outcome<rvec3vec_t,AD::NoGradient>::Ok(StructureFactorPullback(cl, D, [&](size_t, size_t, size_t a, const rvec3_t& dG)
    {
        const Site& s=cl->Sites()[a];
        return (-FourPi*s.Z/(dG*dG))*std::exp(dcmplx(0.0,-(dG*s.R)))/Om;
    }));
}

Outcome<rvec3vec_t,AD::NoGradient> PlaneWave_IBS::MakeProjectorPullback(const Structure* cl, const SpeciesProjectorSet& v, const chmat_t& D) const
{
    const CellGeometry& B=Recip().GetCell();
    Internal::KPlusG kg(B, kFrac(), Gs());
    int maxL=0;
    for (const Site& a : cl->Sites()) for (size_t p=0; p<v.Count(a.Z); p++) maxL=std::max(maxL, v.L(a.Z,p));
    const double Om=Volume();
    return Outcome<rvec3vec_t,AD::NoGradient>::Ok(StructureFactorPullback(cl, D, [&](size_t i, size_t j, size_t a, const rvec3_t& dG)
    {
        const Site& s=cl->Sites()[a];
        const rvec_t P=SpecialFunctions::LegendreP(maxL, kg.CosGamma(i,j));
        double t=0.0;   // as MakeProjectorMatrix: Σ_p (2l+1) P_l(cos γ) β̃_p(q_i) D_p β̃_p(q_j)
        for (size_t p=0; p<v.Count(s.Z); p++)
        {
            const int l=v.L(s.Z,p);
            t+=(2*l+1)*P[l]*v.RadialQ(s.Z,p,kg.Norm(i))*v.Weight(s.Z,p)*v.RadialQ(s.Z,p,kg.Norm(j));
        }
        return t*std::exp(dcmplx(0.0,-(dG*s.R)))/Om;
    }));
}

//------------------------------------------------------------------------------ the strain derivatives (doc/Records/CellHalf_Design.md §5)
// V_ab = Σ_ij Re(conj(D_ij) ∂M_ij/∂ε_ab) under A → (1+ε)A with the G indices and the fractional positions held.  Cartesian k+G moves as
// q → (1+ε)^{-T}q, so ∂q_c/∂ε_ab = −δ_cb q_a; Ω → Ω(1 + tr ε).  Matrix3D is 1-based.
namespace
{
double Cmp(const rvec3_t& v, size_t k) {return k==1 ? v.x : k==2 ? v.y : v.z;}
void AddOuter(rmat3d_t& V, double s, const rvec3_t& a, const rvec3_t& b)
{for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) V(i,j)+=s*Cmp(a,i)*Cmp(b,j);}
rmat3d_t Zero3() {return rmat3d_t(0,0,0, 0,0,0, 0,0,0);}
//! P_l and its derivative in cos γ for the KB channels (l ≤ 3, the tabulated GTH/HGH range).
double LegendreSlope(int l, double c)
{
    switch (l)
    {
    case 0: return 0.0;
    case 1: return 1.0;
    case 2: return 3.0*c;
    case 3: return 0.5*(15.0*c*c-3.0);
    default: throw std::logic_error("PlaneWave_IBS::MakeProjectorVirial: a KB channel l = "+std::to_string(l)+" > 3 has no tabulated P_l slope");
    }
}
} // namespace

Outcome<rmat3d_t,AD::NoGradient> PlaneWave_IBS::MakeKineticVirial(const PairWeights& w, const Structure*) const
{
    const size_t n=GetNumFunctions();
    const chmat_t D=DensityTable(w, n, "PlaneWave_IBS::MakeKineticVirial");
    Internal::KPlusG kg(Recip().GetCell(), kFrac(), Gs());
    rmat3d_t V=Zero3();
    for (size_t i=0;i<n;i++) AddOuter(V, -2.0*std::real(D(i,i)), kg.K(i), kg.K(i));   // ∂|q_i|²/∂ε_ab = −2 q_a q_b
    return Outcome<rmat3d_t,AD::NoGradient>::Ok(V);
}

Outcome<rmat3d_t,AD::NoGradient> PlaneWave_IBS::MakeSpeciesFieldVirial(const Structure* cl, const SpeciesRadialField& f, FieldRange rng, const IrrepBasisSet_IDs*,
                                                                      const PairWeights& w) const
{
    if (!cl) throw std::invalid_argument("PlaneWave_IBS: a strain derivative needs the structure");
    if (!f.CanSlopeQ()) return Outcome<rmat3d_t,AD::NoGradient>::Fail({"the species field gives no q-slope"});
    const size_t n=GetNumFunctions();
    const chmat_t D=DensityTable(w, n, "PlaneWave_IBS::MakeSpeciesFieldVirial");
    const CellGeometry& B=Recip().GetCell();
    const std::vector<ivec3_t>& G=Gs();
    const double Om=Volume();
    rmat3d_t V=Zero3();
    double trDM=0.0;   // Re Tr(D† M): the −δ_ab M part
    for (size_t i=0; i<n; i++)
        for (size_t j=0; j<n; j++)
        {
            if (G[i]==G[j]) continue;   // ΔG = 0 is dropped from the matrix (its alignment is the term's)
            const rvec3_t dG=B.ToCartesian(rvec3_t(G[i]-G[j]));
            const double g2=dG*dG;
            dcmplx m(0.0), dm(0.0);
            for (const Site& a : cl->Sites())
            {
                const dcmplx ph=std::exp(dcmplx(0.0,-(dG*a.R)));
                m +=f.ValueQ(a.Z, g2, rng)*ph;
                dm+=f.SlopeQ(a.Z, g2, rng)*ph;
            }
            const dcmplx cD=std::conj(D(i,j));
            trDM+=std::real(cD*m)/Om;
            AddOuter(V, -2.0*std::real(cD*dm)/Om, dG, dG);   // ∂|ΔG|²/∂ε_ab = −2 ΔG_a ΔG_b
        }
    for (size_t a=1;a<=3;a++) V(a,a)-=trDM;
    return Outcome<rmat3d_t,AD::NoGradient>::Ok(V);
}

// THE KB VIRIAL.  M_ij = (1/Ω) Σ_atoms e^{−iΔG·τ} F_ij with F_ij = Σ_p w_p (2l+1) P_l(c_ij) β_p(|q_i|) β_p(|q_j|), c_ij = q̂_i·q̂_j.  Then
//   ∂F/∂q_i = Σ_p w_p (2l+1) [P_l β'_p(|q_i|) β_p(|q_j|) q̂_i + P'_l β_p(|q_i|) β_p(|q_j|) (q̂_j − c q̂_i)/|q_i|],
// and ∂F/∂ε_ab = −q_{i,a} ∂F/∂q_{i,b} − q_{j,a} ∂F/∂q_{j,b}.  A q = 0 wave contributes nothing through its own derivative (its q_a = 0).
Outcome<rmat3d_t,AD::NoGradient> PlaneWave_IBS::MakeProjectorVirial(const Structure* cl, const SpeciesProjectorSet& v, const chmat_t& D) const
{
    if (!cl) throw std::invalid_argument("PlaneWave_IBS: a strain derivative needs the structure");
    if (!v.CanSlopeQ()) return Outcome<rmat3d_t,AD::NoGradient>::Fail({"the projector set gives no q-slope"});
    const size_t n=GetNumFunctions();
    if (D.rows()!=n) throw std::invalid_argument("PlaneWave_IBS::MakeProjectorVirial: D is "+std::to_string(D.rows())+" square for "+std::to_string(n)+" plane waves");
    const CellGeometry& B=Recip().GetCell();
    const std::vector<ivec3_t>& G=Gs();
    Internal::KPlusG kg(B, kFrac(), G);
    int maxL=0;
    for (const Site& a : cl->Sites()) for (size_t p=0; p<v.Count(a.Z); p++) maxL=std::max(maxL, v.L(a.Z,p));
    const double Om=Volume(), tiny=1e-12;
    rmat3d_t V=Zero3();
    double trDM=0.0;
    for (size_t i=0; i<n; i++)
        for (size_t j=0; j<n; j++)
        {
            const dcmplx cD=std::conj(D(i,j));
            const rvec3_t dG=B.ToCartesian(rvec3_t(G[i]-G[j]));
            const double qi=kg.Norm(i), qj=kg.Norm(j), c=kg.CosGamma(i,j);
            const rvec_t P=SpecialFunctions::LegendreP(maxL, c);
            const rvec3_t ui = qi>tiny ? (1.0/qi)*kg.K(i) : rvec3_t(0,0,0), uj = qj>tiny ? (1.0/qj)*kg.K(j) : rvec3_t(0,0,0);
            for (const Site& a : cl->Sites())
            {
                const dcmplx ph=std::exp(dcmplx(0.0,-(dG*a.R)))/Om;
                double F=0.0; rvec3_t dFi(0,0,0), dFj(0,0,0);
                for (size_t p=0; p<v.Count(a.Z); p++)
                {
                    const int l=v.L(a.Z,p);
                    const double w=(2*l+1)*v.Weight(a.Z,p);
                    const double bi=v.RadialQ(a.Z,p,qi), bj=v.RadialQ(a.Z,p,qj);
                    F+=w*P[l]*bi*bj;
                    const double dP=LegendreSlope(l, c);
                    if (qi>tiny) dFi+=(w*P[l]*v.RadialQSlope(a.Z,p,qi)*bj)*ui + (w*dP*bi*bj/qi)*(uj-c*ui);
                    if (qj>tiny) dFj+=(w*P[l]*bi*v.RadialQSlope(a.Z,p,qj))*uj + (w*dP*bi*bj/qj)*(ui-c*uj);
                }
                const double re=std::real(cD*ph);
                trDM+=re*F;
                AddOuter(V, -re, kg.K(i), dFi);
                AddOuter(V, -re, kg.K(j), dFj);
            }
        }
    for (size_t a=1;a<=3;a++) V(a,a)-=trDM;
    return Outcome<rmat3d_t,AD::NoGradient>::Ok(V);
}

//------------------------------------------------------------------------------ the +U projector set (OpenWork PW-3)
namespace
{
// int over the unit sphere of x^a y^b z^c: 0 unless all even, else 2 G((a+1)/2) G((b+1)/2) G((c+1)/2) / G((a+b+c+3)/2).
double SphereMoment(int a, int b, int c)
{
    if (a%2 || b%2 || c%2) return 0.0;
    return 2.0*std::tgamma(0.5*(a+1))*std::tgamma(0.5*(b+1))*std::tgamma(0.5*(c+1))/std::tgamma(0.5*(a+b+c+3));
}
// Generalised Laguerre L_n^{(a)}(x) by the three-term recurrence.
double Laguerre(int n, double a, double x)
{
    double L0=1.0, L1=1.0+a-x;
    if (n==0) return L0;
    for (int k=1;k<n;k++) { const double L2=((2*k+1+a-x)*L1-(k+a)*L0)/(k+1); L0=L1; L1=L2; }
    return L1;
}
// One set MANIFOLD in the form its transform needs: the 2l+1 raw solid harmonics of the set's convention
// (SphericalLMultiplet(l)[l+m], each scaled POSITIVELY to unit norm on the sphere -- BasisSet.AtomCentredSet) sharing ONE
// radial and ONE phase, so a G vector costs one radial + one phase per manifold, not per function.
struct SetManifold
{
    rvec3_t centre; int l;
    std::vector<std::vector<qchem::Math::CartTerm>> harm;   // [m], scale folded in: harm[m](q) = q^l Y_m(q-hat)
    std::vector<Math::Gaussian> radial;
    // chi-tilde_{M,m}(q) for Cartesian q (no 1/sqrt(Omega)), m = -l..l into out[0..2l].
    void FT(const rvec3_t& q, dcmplx* out) const
    {
        const double q2=q*q;
        double rad=0.0;
        for (const auto& g : radial)
        {
            const double x=q2/(4.0*g.alpha);
            rad += g.c*std::sqrt(Pi)*std::tgamma(g.n+1.0)*Laguerre(g.n, l+0.5, x)*std::exp(-x)
                   /(std::pow(2.0,l+2)*std::pow(g.alpha, l+g.n+1.5));
        }
        static const dcmplx mi(0.0,-1.0);
        dcmplx il(1.0); for (int k=0;k<l;k++) il*=mi;   // (-i)^l
        const dcmplx common=FourPi*il*rad*std::exp(dcmplx(0.0,-(q*centre)));
        for (size_t m=0;m<harm.size();m++)
        {
            double poly=0.0;
            for (const auto& t : harm[m]) poly += t.c*std::pow(q.x,t.p.n)*std::pow(q.y,t.p.l)*std::pow(q.z,t.p.m);
            out[m]=common*poly;
        }
    }
};
std::vector<SetManifold> Manifolds(const AtomCentredSet& set)
{
    const auto* g=dynamic_cast<const AtomCentredSet_Gaussian*>(&set);
    if (!g) throw std::invalid_argument("PlaneWave_IBS: the +U set must carry the closed-Gaussian face (AtomCentredSet_Gaussian)");
    std::vector<SetManifold> f;
    for (size_t M=0;M<set.Count();M++)
    {
        const int l=set.L(M);
        const auto lMultiplet=qchem::Math::SphericalLMultiplet(l);
        SetManifold sm{set.Centre(M), l, {}, g->AsGaussians(M)};
        for (int m=-l;m<=l;m++)
        {
            auto harm=lMultiplet[size_t(l+m)];
            double n2=0.0;
            for (const auto& a : harm) for (const auto& b : harm) n2+=a.c*b.c*SphereMoment(a.p.n+b.p.n, a.p.l+b.p.l, a.p.m+b.p.m);
            for (auto& t : harm) t.c/=std::sqrt(n2);
            sm.harm.push_back(std::move(harm));
        }
        f.push_back(std::move(sm));
    }
    return f;
}
// All N set functions at one q, manifold by manifold, m ascending (the set's column order).
void TransformAll(const std::vector<SetManifold>& f, const rvec3_t& q, dcmplx* out)
{
    for (const auto& M : f) { M.FT(q, out); out+=M.harm.size(); }
}
size_t NumFunctions(const std::vector<SetManifold>& f) { size_t n=0; for (const auto& M : f) n+=M.harm.size(); return n; }
// F(G,a) = chi-tilde_a(k+G) over a G list.
mat_t<dcmplx> Transforms(const std::vector<SetManifold>& f, const CellGeometry& B, const rvec3_t& k, const std::vector<ivec3_t>& G)
{
    const size_t N=NumFunctions(f);
    mat_t<dcmplx> F(G.size(), N);
    std::vector<dcmplx> v(N);
    for (size_t i=0;i<G.size();i++)
    {
        TransformAll(f, B.ToCartesian(k+rvec3_t(G[i])), v.data());
        for (size_t a=0;a<N;a++) F(i,a)=v[a];
    }
    return F;
}
} //anon

mat_t<dcmplx> PlaneWave_IBS::MakeAtomCentredOverlap(const AtomCentredSet& set) const
{
    mat_t<dcmplx> B=Transforms(Manifolds(set), Recip().GetCell(), kFrac(), Gs());
    B*=1.0/std::sqrt(Volume());
    return B;
}

chmat_t PlaneWave_IBS::MakeSetOverlap(const AtomCentredSet& set) const
{
    // ACCUMULATED, never stored: the pseudo-atomic radials carry sharp pool exponents, so 1e-12 needs ~1e7 G vectors,
    // and an N_G x N transform matrix (+ its adjoint for F^dag F) was 7.4 GB at 12 Ha (2026-10-25, scripts/bigalloc).
    // The sphere grows in LAYERS (cutoff doubled); each pass adds only the G new to it, and stops when a whole layer
    // moves O by < 1e-12.
    qchem::report::Timed timed("setup: +U set overlap (Parseval, accumulated by G layer)");
    const auto f=Manifolds(set);
    const size_t N=NumFunctions(f);
    const CellGeometry& B=Recip().GetCell();
    mat_t<dcmplx> O(N,N,dcmplx(0.0));
    std::vector<dcmplx> v(N);
    auto addEnergyBand=[&](double Elo, double Ehi)   // the G with Elo <= 1/2|k+G|^2 < Ehi; returns max |dO|
    {
        const std::vector<ivec3_t> G=Internal::BuildGs(Recip(), kFrac(), Ehi);
        if (G.size()>40000000)
            throw std::runtime_error("PlaneWave_IBS::MakeSetOverlap: the +U set's overlap needs > 4e7 G vectors (Ecut "
                                     +std::to_string(Ehi)+" Ha) and has not converged -- a radial too sharp for a Parseval sum");
        mat_t<dcmplx> dO(N,N,dcmplx(0.0));
        for (const ivec3_t& g : G)
        {
            const rvec3_t q=B.ToCartesian(kFrac()+rvec3_t(g));
            if (0.5*(q*q)<Elo) continue;
            TransformAll(f, q, v.data());
            for (size_t a=0;a<N;a++) { const dcmplx ca=std::conj(v[a]); for (size_t b=a;b<N;b++) dO(a,b)+=ca*v[b]; }
        }
        double d=0.0;
        for (size_t a=0;a<N;a++) for (size_t b=a;b<N;b++) { O(a,b)+=dO(a,b)/Volume(); d=std::max(d, std::abs(dO(a,b))/Volume()); }
        return d;
    };
    double E=std::max(Ecut(), 10.0);
    addEnergyBand(-1.0, E);
    while (addEnergyBand(E, 2.0*E)>=1e-12) E*=2.0;
    chmat_t H=blazem::zeroH<dcmplx>(N);
    for (size_t a=0;a<N;a++) for (size_t b=a;b<N;b++) H(a,b)= a==b ? dcmplx(std::real(O(a,b)),0.0) : O(a,b);
    return H;
}

// The Orbital_DFT_IBS<dcmplx> factory seam: hand back a distinct auxiliary DENSITY-fit basis.  The density is
// cell-periodic, so ITS symmetry is Gamma (k=0), NOT this orbital block's k -- build a k=0 grid engine and
// label it with a k=0 Bloch irrep.  The electron density rho = psi*psi is EXACTLY band-limited to the
// difference set {G_i-G_j}: |G_i-G_j| <= 2 max|G|, i.e. 1/2|dG|^2 < 4 Ecut.  So the CD fit basis must cover
// 4x the orbital cutoff to represent rho -- honestly denser than the orbital {G} (never orbital==fit).  4x is the
// exact difference-set cover, so a denser CD ball holds nothing rho[D] has: the CD fit is a property of the basis,
// and it takes no mesh knob (user 2026-11-11, "the rho fit should be 100% analytic, no grid").  It read
// max(4, mp.relCutoff) until then, and relCutoff is 1 for every functional, so the ball is unchanged.  A GGA's
// denser grid is the Vxc fit's (CreateVxcFitBasisSet below), where v_xc[rho] is NOT band-limited.
// THE r-GRID OBJECT IS HANDED IN (GridOwnershipDesign S3b): the ball answers the raster it requires and the point's registry
// (recipe.raster.grids) supplies the object on it, so the CD and Vxc fits on one ball share it.  No registry: refused.
// A STATED raster (recipe.raster.statedFFT, S4a): the ball is sampled on exactly those divisions, each of which must hold the ball's own
// raster on its axis (2 m_i + 1) and be 5-smooth -- PW_Evaluator's StatedRaster constructor and its FFTGrid() check it, and refuse naming
// the axis.  Unstated: today's alias-free raster (4m+1) on the fit ball.
static PW_Grid_Evaluator FitGrid(const ReciprocalLattice& recip, double fitEcut, const qcMesh::RasterRecipe& raster, const char* who)
{
    if (!raster.grids)
        throw std::invalid_argument(std::string("PlaneWave_IBS::")+who+": a plane-wave fit is built on the r-grid object the point's registry "
                                    "hands it, and the recipe's raster.grids is null.  To fix: the whole-set factory states the point's; a "
                                    "bare block's caller states one");
    const rvec3_t k0(0.0,0.0,0.0);
    if (!raster.statedFFT) return PW_Grid_Evaluator(PW_Evaluator(recip, k0, fitEcut), *raster.grids);
    try
    {
        PW_Evaluator ball(recip, k0, fitEcut, StatedRaster{*raster.statedFFT});
        (void)ball.FFTGrid();   // the per-axis check, here and not at first use
        return PW_Grid_Evaluator(ball, *raster.grids);
    }
    catch (const std::invalid_argument& e)
    {
        throw std::invalid_argument(std::string("PlaneWave_IBS::")+who+": the stated FFT raster is refused: "+e.what()
                                    +".  To fix: state divisions that hold the fit ball per axis and are 5-smooth, or leave the raster unstated");
    }
}

BasisSet::cFIT_CD_ABS* PlaneWave_IBS::CreateCDFitBasisSet(const Structure*, const FitRecipe_CD& recipe) const
{
    PW_Grid_Evaluator gamma=FitGrid(Recip(), Ecut()*4.0, recipe.raster, "CreateCDFitBasisSet");
    return new PlaneWaveFit_IBS(std::make_shared<BasisCache>(), gamma, Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0)), "densityFit", /*holdsOrbitalPairs*/true);
}

// The overlap-metric (Vxc) sibling: a DISTINCT fit-basis instance (same k=0 Gamma grid as the CD one when
// relCutoff matches; a GGA's denser Vxc grid diverges them via a larger GridCutoffFactor()).
// PlaneWaveFit_IBS IS-A cFIT_SF_ABS.
BasisSet::cFIT_SF_ABS* PlaneWave_IBS::CreateVxcFitBasisSet(const Structure*, const FitRecipe_Vxc& recipe) const
{
    // A BLOCK builds only its OWN fitted representation (see the GPW sibling): delta-vs-fitted is the
    // whole-set tBasisSet factory's decision.
    // THE 4x FLOOR (pin 28, 2026-10-26): XC must see rho[D], and rho[D] of a plane-wave basis reaches |G_i - G_j| <= 2 G_max, i.e.
    // Ecut_fit = 4 Ecut -- the density ball, as the CD fit above and QE's density grid.  At relCutoff 1 (every LDA) this ball was
    // the WAVEFUNCTION ball: XC saw rho[D] with its G_max..2 G_max layer cut off (the PW harness anchors; RequirePin28 caught it).
    // NOT a silent substitution (checked 2026-12-21, GridOwnershipDesign S1): recipe.raster.cover is the functional's GridCutoffFactor (the
    // Hamiltonian sets it; no deck key reaches it), a densification ABOVE the wavefunction ball, and the floor is pin 28's invariant.
    PW_Grid_Evaluator gamma=FitGrid(Recip(), Ecut()*std::max(4.0, recipe.raster.cover), recipe.raster, "CreateVxcFitBasisSet");
    return new PlaneWaveFit_IBS(std::make_shared<BasisCache>(), gamma, Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0)), "vxcFitGrid", /*holdsOrbitalPairs*/true);
}

std::string PlaneWave_IBS::BasisSetID() const
{
    return Name()+PW_Evaluator::IDFragment();   // Name + "|k=..|Ecut=..|nG=.."
}

std::ostream& PlaneWave_IBS::Write(std::ostream& os) const
{
    return os << Name() << " IBS: " << GetNumFunctions() << " plane waves, "
              << GetSymmetry();
}

} //namespace
