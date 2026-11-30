// File: Structure/Lattice_3D/Imp/SymmetrySnap.C  Move a cell onto the exact geometry of its space group (rationale on the declaration).
module;
#include <cmath>
#include <cstddef>
#include <vector>
#include <string>
#include <stdexcept>
#include <algorithm>
module qchem.Lattice_3D.SymmetrySnap;
import qchem.Blaze;
import qchem.Structure;
import qchem.Matrix3D;
import qchem.Vector3D;
import qchem.Symmetry.Lattice_3D.SpaceGroup;

namespace qchem {
namespace {
namespace SL=Symmetry::Lattice_3D;
using M3=Matrix3D<double>;

M3 Zero3() {double z=0.0; return M3(z);}

//! \f$M^p\f$ for a symmetric positive-definite 3x3 \a M, through its eigen decomposition.
M3 SymmetricPower(const M3& M, double p)
{
    rsmat_t S(3);
    for (size_t i=0;i<3;i++) for (size_t j=i;j<3;j++) S(i,j)=0.5*(M(i+1,j+1)+M(j+1,i+1));
    rvec_t w; rmat_t V;
    blazem::eigen(S, w, V);   // eigenvector k is column k of V (the convention LowdinProjector reads)
    M3 R=Zero3();
    for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++)
    {
        double s=0.0;
        for (size_t k=0;k<3;k++) s+=V(i,k)*std::pow(w[k],p)*V(j,k);
        R(i+1,j+1)=s;
    }
    return R;
}

M3 Rounded(const M3& W)
{
    M3 R=W;
    for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) R(i,j)=std::round(W(i,j));
    return R;
}

double MaxAbsDiff(const M3& a, const M3& b)
{
    double d=0.0;
    for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) d=std::max(d, std::abs(a(i,j)-b(i,j)));
    return d;
}

rvec3_t RoundVec(const rvec3_t& v) {return rvec3_t(std::round(v.x), std::round(v.y), std::round(v.z));}

//! One 3-row block of the constraint matrix B: the atoms it touches and their 3x3 coefficient blocks.
struct ConstraintBlock
{
    size_t atom[4];
    M3     K[4];
    rvec3_t rhs;
};

} // namespace

SymmetrySnap SnapToSpaceGroup(const UnitCell& cell, double tolLength)
{
    const Structure& st=cell;
    const SL::SpaceGroup sg=cell.DetectSpaceGroup(tolLength);
    const std::vector<SL::SpaceGroupOp>& ops=sg.Ops();
    const M3& A=cell.GetCellMatrix();

    std::vector<Site>    sites;
    std::vector<rvec3_t> f;
    for (const Site& s : st.Sites()) {sites.push_back(s); f.push_back(cell.ToFractional(s.R));}
    const size_t N=sites.size();

    // THE METRIC: averaged over the DISTINCT linear parts (a coset's W repeats; the average over the point group is the projector).
    std::vector<M3> P;
    for (const SL::SpaceGroupOp& op : ops)
    {
        const M3 W=Rounded(op.W);
        if (std::none_of(P.begin(), P.end(), [&](const M3& Q){return MaxAbsDiff(Q, W)<0.5;})) P.push_back(W);
    }
    const M3 M=Transpose(A)*A;
    M3 Mp=Zero3();
    for (const M3& W : P) Mp+=Transpose(W)*M*W;
    Mp=Mp*(1.0/P.size());
    const M3 Ap=A*SymmetricPower(M,-0.5)*SymmetricPower(Mp,0.5);
    const M3 ApInv=Invert(Ap);

    // THE ATOMS.  Each op's site permutation and lattice shifts, read off the STATED fractional coordinates: W f_i + τ = f_π(i) + n_i.
    std::vector<rvec3_t> r(N);
    for (size_t i=0;i<N;i++) r[i]=Ap*f[i];
    std::vector<ConstraintBlock> blocks;
    const M3 I3;   // the identity
    for (const SL::SpaceGroupOp& op : ops)
    {
        const M3 W=Rounded(op.W);
        std::vector<size_t>  pi(N);
        std::vector<rvec3_t> n(N);
        for (size_t i=0;i<N;i++)
        {
            const rvec3_t t=W*f[i]+op.tau;
            double best=1e300; size_t jb=N;
            for (size_t j=0;j<N;j++)
            {
                if (sites[j].Z!=sites[i].Z) continue;
                const rvec3_t d=t-f[j];
                const double dist=norm(Ap*(d-RoundVec(d)));
                if (dist<best) {best=dist; jb=j;}
            }
            // The detection matched every site within tolLength (on A); A' differs from A by at most about that again.
            if (jb==N || best>4.0*tolLength)
                throw std::logic_error("SnapToSpaceGroup: a detected op maps an atom to no atom within the tolerance (nearest "
                                       +std::to_string(best)+" bohr): the detection and the snap disagree");
            pi[i]=jb;
            n[i]=RoundVec(t-f[jb]);
        }
        // Eliminate τ: (W f_i - f_π(i) - n_i) - (W f_0 - f_π(0) - n_0) = 0, times A' to Cartesian (C = A'WA'⁻¹ acts on r = A'f).
        const M3 C=Ap*W*ApInv;
        for (size_t i=1;i<N;i++)
        {
            ConstraintBlock b;
            b.atom[0]=i;     b.K[0]=C;
            b.atom[1]=pi[i]; b.K[1]=I3*(-1.0);
            b.atom[2]=0;     b.K[2]=C*(-1.0);
            b.atom[3]=pi[0]; b.K[3]=I3;
            b.rhs=Ap*(n[i]-n[0]);
            blocks.push_back(b);
        }
    }

    // The nearest point of {r : B r = c}: r' = r - (BᵀB)⁺ Bᵀ (B r - c), BᵀB and Bᵀ(Br-c) accumulated block by block (B itself is never stored).
    const size_t n3=3*N;
    rmat_t H(n3,n3,0.0);
    rvec_t g(n3,0.0);
    for (const ConstraintBlock& b : blocks)
    {
        rvec3_t e=b.rhs*(-1.0);
        for (size_t a=0;a<4;a++) e+=b.K[a]*r[b.atom[a]];
        for (size_t a=0;a<4;a++)
        {
            const rvec3_t Kte=Transpose(b.K[a])*e;
            g[3*b.atom[a]+0]+=Kte.x; g[3*b.atom[a]+1]+=Kte.y; g[3*b.atom[a]+2]+=Kte.z;
            for (size_t c=0;c<4;c++)
            {
                const M3 KtK=Transpose(b.K[a])*b.K[c];
                for (size_t p=0;p<3;p++) for (size_t q=0;q<3;q++) H(3*b.atom[a]+p, 3*b.atom[c]+q)+=KtK(p+1,q+1);
            }
        }
    }
    std::vector<rvec3_t> rp=r;
    if (n3>0)
    {
        rsmat_t Hs(n3);
        for (size_t p=0;p<n3;p++) for (size_t q=p;q<n3;q++) Hs(p,q)=0.5*(H(p,q)+H(q,p));
        rvec_t w; rmat_t V;
        blazem::eigen(Hs, w, V);
        double wmax=0.0; for (size_t k=0;k<n3;k++) wmax=std::max(wmax, std::abs(w[k]));
        // B's entries are O(1) (identities and orthogonal blocks), so its nonzero singular values are O(1) and the null space is
        // exact up to roundoff: the cut sits far from both.
        const double cut=1e-10*std::max(wmax, 1.0);
        rvec_t delta(n3,0.0);
        for (size_t k=0;k<n3;k++)
        {
            if (w[k]<=cut) continue;
            double vg=0.0; for (size_t p=0;p<n3;p++) vg+=V(p,k)*g[p];
            for (size_t p=0;p<n3;p++) delta[p]+=V(p,k)*vg/w[k];
        }
        for (size_t i=0;i<N;i++) rp[i]-=rvec3_t(delta[3*i], delta[3*i+1], delta[3*i+2]);
    }

    UnitCell out(Ap);
    if (cell.HasSizingCell()) out.SetSizingCell(cell.SizingGeometry().GetCellMatrix());
    double maxAtom=0.0;
    for (size_t i=0;i<N;i++)
    {
        const rvec3_t fp=ApInv*rp[i];
        out.Insert(Site{sites[i].Z, Ap*fp, sites[i].netCharge, sites[i].spinFlip});
        maxAtom=std::max(maxAtom, norm(Ap*fp-A*f[i]));
    }
    double maxCell=0.0;
    for (size_t j=1;j<=3;j++) maxCell=std::max(maxCell, norm(Ap.GetCol(j)-A.GetCol(j)));

    // CHECKED: the snapped cell carries the same group at roundoff tolerance.
    const double exactTol=1e-9*std::max(1.0, out.GetMaximumCellEdge());
    const size_t exactOrder=out.DetectSpaceGroup(exactTol).Order();
    if (exactOrder!=sg.Order())
        throw std::logic_error("SnapToSpaceGroup: the snapped cell carries a group of order "+std::to_string(exactOrder)
                               +" at roundoff tolerance, but the cell was snapped onto one of order "+std::to_string(sg.Order()));
    return SymmetrySnap{out, sg.Order(), maxAtom, maxCell};
}

} // namespace qchem
