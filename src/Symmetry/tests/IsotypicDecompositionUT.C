// File: IsotypicDecompositionUT.C  A rep's irreps by clustering, their isotypic projectors, branching against a
// parent group, and the labelling of a symmetric matrix's eigenvectors (OOD-SOLID-Cleanup V1.40: moved here
// from UTHamiltonian ManifoldSymmetry.*, where it was the DFT+U term's site symmetry).
//
// A d LMultiplet under O_h splits {2, 3} = e_g + t2g with the textbook characters; under the D_3d site group of an
// AFM-II MnO Mn inside O_h it branches {1, 2, 2} = a1g < t2g, e_g < e_g, e_g < t2g (seven LMultiplets: {7, 14, 14},
// the +U slot table's finish line); and a zero matrix (one big degenerate cluster) is still named with purity
// 1 -- the eigensolver's basis is rotated inside the cluster, never trusted.
#include "gtest/gtest.h"
#include <cmath>
#include <memory>
#include <stdexcept>
#include <vector>
import qchem.Symmetry.IsotypicDecomposition;
import qchem.Symmetry.Molecule.SphericalRep;  // SphericalLMultipletRep (a d LMultiplet's operation rep)
import qchem.Symmetry.Molecule.OperationRep;  // AoLMultiplet, BuildOnSiteRep
import qchem.Math.SolidHarmonics;                    // Math::SphericalLMultiplet(2)
import qchem.Vector3D;                        // norm(rvec3_t)
import qchem.Types;
import qchem.Blaze;
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;
using namespace qchem::Symmetry;
using namespace qchem::Symmetry::Molecule;

namespace
{
using Symmetry::Molecule::AoLMultiplet;
using Symmetry::Molecule::SphericalLMultipletRep;

//! ONE d LMultiplet as a basis reports it: the raw real harmonics' rep, and per-component norms N = 1/|chi_m|
//! (angular norms^2 of xy, yz, z^2-(x^2+y^2)/2, xz, x^2-y^2 are 4pi/15, 4pi/15, 4pi/5, 4pi/15, 16pi/15 --
//! the ratio 1 : 3 : 4 that makes the RAW rep non-orthogonal and the normalised one orthogonal).
AoLMultiplet DMultiplet(size_t offset=0)
{
    AoLMultiplet sh;
    sh.lMultipletType=2; sh.center=rvec3_t(0,0,0); sh.offset=offset;
    sh.rep=std::make_shared<SphericalLMultipletRep>(Math::SphericalLMultiplet(2));
    sh.norm=rvec_t{1.0, 1.0, 1.0/std::sqrt(3.0), 1.0, 0.5};
    return sh;
}

//! O_h as the 48 signed permutation matrices.
std::vector<rmat3d_t> Oh()
{
    std::vector<rmat3d_t> ops;
    int perm[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    for (auto& pm : perm)
        for (int sgn=0; sgn<8; sgn++)
        {
            rmat3d_t R(0,0,0, 0,0,0, 0,0,0);
            for (int r=0;r<3;r++) R(r+1, pm[r]+1) = ((sgn>>r)&1) ? -1.0 : 1.0;   // Matrix3D is 1-based
            ops.push_back(R);
        }
    return ops;
}
//! D_3d as the subgroup of O_h fixing the [111] axis (up to sign): 12 ops.
std::vector<rmat3d_t> D3d()
{
    std::vector<rmat3d_t> ops;
    for (const rmat3d_t& R : Oh())
    {
        const rvec3_t a(1,1,1), Ra=R*a;
        if (norm(Ra-a)<1e-12 || norm(Ra+a)<1e-12) ops.push_back(R);
    }
    return ops;
}
//! A symmetric n = Sum_k c_k P_k over the site projectors (exactly site-symmetric, degenerate per irrep).
rsmat_t FromProjectors(const IsotypicDecomposition& sym, const std::vector<double>& c)
{
    const size_t m=sym.Size();
    rmat_t n(m,m,0.0);
    for (size_t k=0;k<c.size();k++) n+=c[k]*sym.Projector(k);
    rsmat_t out(m);
    for (size_t a=0;a<m;a++) for (size_t b=a;b<m;b++) out(a,b)=n(a,b);
    return out;
}
double Trace(const rmat_t& A) { double t=0; for (size_t i=0;i<A.rows();i++) t+=A(i,i); return t; }
double MaxAbs(const rmat_t& A) { double m=0; for (size_t i=0;i<A.rows();i++) for (size_t j=0;j<A.columns();j++) m=qchem::NanMax(m, std::abs(A(i,j))); return m; }
rmat_t Identity(size_t m) { rmat_t I(m,m,0.0); for (size_t i=0;i<m;i++) I(i,i)=1.0; return I; }
}

TEST(IsotypicDecomposition, ADMultipletUnderOhSplitsEgPlusT2gWithTheTextbookCharacters)
{
    const std::vector<rmat3d_t> ops=Oh();
    ASSERT_EQ(ops.size(), 48u);
    const std::vector<rmat_t> D=BuildOnSiteRep({DMultiplet()}, ops);
    for (const rmat_t& d : D) EXPECT_NEAR(MaxAbs(blazem::trans(d)*d-Identity(5)), 0.0, 1e-12);   // orthogonal in the normalised basis
    const IsotypicDecomposition sym(D, D);
    ASSERT_EQ(sym.Size(), 5u);
    ASSERT_EQ(sym.Irreps().size(), 2u);                     // e_g, t2g -- sorted by dimension
    EXPECT_EQ(sym.Irreps()[0].dim, 2u);
    EXPECT_EQ(sym.Irreps()[1].dim, 3u);
    // Characters on three named classes: C_4 about z (t2g -1, e_g 0), C_3 about [111] (t2g 0, e_g -1),
    // inversion (both g: +3, +2), C_2 about z (t2g -1, e_g +2).
    auto same=[](const rmat3d_t& A, const rmat3d_t& B){ for (int i=1;i<=3;i++) for (int j=1;j<=3;j++) if (std::abs(A(i,j)-B(i,j))>1e-12) return false; return true; };
    auto find=[&](const rmat3d_t& R){ for (size_t g=0;g<ops.size();g++) if (same(ops[g],R)) return g; throw std::logic_error("op"); };
    const size_t c4=find(rmat3d_t(0,-1,0, 1,0,0, 0,0,1)), c3=find(rmat3d_t(0,0,1, 1,0,0, 0,1,0)),
                 inv=find(rmat3d_t(-1,0,0, 0,-1,0, 0,0,-1)), c2=find(rmat3d_t(-1,0,0, 0,-1,0, 0,0,1));
    const rvec_t& eg=sym.Irreps()[0].chi; const rvec_t& t2g=sym.Irreps()[1].chi;
    EXPECT_NEAR(eg[c4],  0.0, 1e-9);  EXPECT_NEAR(t2g[c4], -1.0, 1e-9);
    EXPECT_NEAR(eg[c3], -1.0, 1e-9);  EXPECT_NEAR(t2g[c3],  0.0, 1e-9);
    EXPECT_NEAR(eg[inv], 2.0, 1e-9);  EXPECT_NEAR(t2g[inv], 3.0, 1e-9);
    EXPECT_NEAR(eg[c2],  2.0, 1e-9);  EXPECT_NEAR(t2g[c2], -1.0, 1e-9);
    // Same group twice: the slots are the irreps themselves, {2, 3}, ungraded.
    EXPECT_FALSE(sym.Graded());
    ASSERT_EQ(sym.Branches().size(), 2u);
    EXPECT_EQ(sym.Branches()[0].dim, 2u); EXPECT_EQ(sym.Branches()[0].irrep, 0u);
    EXPECT_EQ(sym.Branches()[1].dim, 3u); EXPECT_EQ(sym.Branches()[1].irrep, 1u);
    // The projectors are projectors, orthogonal, and sum to the identity.
    for (size_t k=0;k<2;k++)
    {
        const rmat_t& P=sym.Projector(k);
        EXPECT_NEAR(MaxAbs(P*P-P), 0.0, 1e-10);
        EXPECT_NEAR(Trace(P), double(sym.Irreps()[k].dim), 1e-10);
    }
    EXPECT_NEAR(MaxAbs(sym.Projector(0)*sym.Projector(1)), 0.0, 1e-10);
    EXPECT_NEAR(MaxAbs(sym.Projector(0)+sym.Projector(1)-Identity(5)), 0.0, 1e-10);
}

TEST(IsotypicDecomposition, AnOhSymmetricMatrixIsLabelledOneBranchPerIrrep)
{
    const IsotypicDecomposition sym(BuildOnSiteRep({DMultiplet()}, Oh()), BuildOnSiteRep({DMultiplet()}, Oh()));
    const double b=0.35, a=0.90;                             // e_g and t2g eigenvalues (branch order: e_g first)
    const rsmat_t n=FromProjectors(sym, {b, a});
    rvec_t lam; rmat_t v;
    const auto L=sym.Label(n, lam, v);
    ASSERT_EQ(L.branch.size(), 5u);
    EXPECT_NEAR(L.purity, 1.0, 1e-10);
    rvec_t bybranch(2, 0.0); std::vector<int> count(2,0);
    for (size_t i=0;i<5;i++) { bybranch[L.branch[i]]+=lam[i]; count[L.branch[i]]++; }
    EXPECT_EQ(count[0], 2); EXPECT_EQ(count[1], 3);
    EXPECT_NEAR(bybranch[0], 2*b, 1e-12); EXPECT_NEAR(bybranch[1], 3*a, 1e-12);
    // n = Sum_i lam_i v_i v_i^T survives the cluster rotation.
    rmat_t back(5,5,0.0);
    for (size_t i=0;i<5;i++) for (size_t p=0;p<5;p++) for (size_t q=0;q<5;q++) back(p,q)+=lam[i]*v(p,i)*v(q,i);
    EXPECT_NEAR(MaxAbs(back-rmat_t(n)), 0.0, 1e-12);
}

TEST(IsotypicDecomposition, ADMultipletOnAD3dSiteInsideOhHasThreeBranches_1_2_2_WithTheirParents)
{
    const std::vector<rmat3d_t> site=D3d();
    ASSERT_EQ(site.size(), 12u);
    const AoLMultiplet d=DMultiplet();
    const IsotypicDecomposition sym(BuildOnSiteRep({d}, site), BuildOnSiteRep({d}, Oh()));
    EXPECT_TRUE(sym.Graded());
    ASSERT_EQ(sym.Irreps().size(), 2u);                     // a1g (1), e_g (2, twice)
    EXPECT_EQ(sym.Irreps()[0].dim, 1u);
    EXPECT_EQ(sym.Irreps()[1].dim, 2u);
    ASSERT_EQ(sym.ParentIrreps().size(), 2u);                       // e_g (2), t2g (3)
    ASSERT_EQ(sym.Branches().size(), 3u);
    // sorted by (dim, parent, irrep): [0] a1g < t2g, [1] e_g < e_g, [2] e_g < t2g
    EXPECT_EQ(sym.Branches()[0].dim, 1u); EXPECT_EQ(sym.Branches()[0].irrep, 0u); EXPECT_EQ(sym.Branches()[0].parent, 1u);
    EXPECT_EQ(sym.Branches()[1].dim, 2u); EXPECT_EQ(sym.Branches()[1].irrep, 1u); EXPECT_EQ(sym.Branches()[1].parent, 0u);
    EXPECT_EQ(sym.Branches()[2].dim, 2u); EXPECT_EQ(sym.Branches()[2].irrep, 1u); EXPECT_EQ(sym.Branches()[2].parent, 1u);
    // The a1g function is d_{z^2} along [111]: its projector is rank 1 and lies inside t2g.
    const rmat_t& Pa=sym.Projector(0);
    EXPECT_NEAR(Trace(Pa), 1.0, 1e-10);
    EXPECT_NEAR(MaxAbs(sym.ParentProjector(1)*Pa-Pa), 0.0, 1e-10);
    // Eight d LMultiplets: the branch dimensions scale, the table does not change shape.
    std::vector<AoLMultiplet> eight; for (size_t k=0;k<8;k++) eight.push_back(DMultiplet(5*k));
    const IsotypicDecomposition sym8(BuildOnSiteRep(eight, site), BuildOnSiteRep(eight, Oh()));
    ASSERT_EQ(sym8.Branches().size(), 3u);
    EXPECT_EQ(sym8.Branches()[0].dim, 8u); EXPECT_EQ(sym8.Branches()[1].dim, 16u); EXPECT_EQ(sym8.Branches()[2].dim, 16u);
}

TEST(IsotypicDecomposition, AZeroMatrixIsOneDegenerateClusterAndIsStillNamedWithPurityOne)
{
    // n = 0: LAPACK hands back the raw harmonics, which are NOT D_3d-adapted (d_xy mixes a1g and e_g along
    // [111]).  The labelling must rotate inside the cluster and come out pure, with the {1,2,2} counts.
    const AoLMultiplet d=DMultiplet();
    const IsotypicDecomposition sym(BuildOnSiteRep({d}, D3d()), BuildOnSiteRep({d}, Oh()));
    rsmat_t n(5); for (size_t a=0;a<5;a++) for (size_t b=a;b<5;b++) n(a,b)=0.0;
    rvec_t lam; rmat_t v;
    const auto L=sym.Label(n, lam, v);
    EXPECT_NEAR(L.purity, 1.0, 1e-10);
    std::vector<int> count(3,0); for (size_t s : L.branch) count[s]++;
    EXPECT_EQ(count[0], 1); EXPECT_EQ(count[1], 2); EXPECT_EQ(count[2], 2);
    for (double w : L.parentage) EXPECT_NEAR(w, 1.0, 1e-10);
    // The eigenvectors still diagonalise n (trivially) and stay orthonormal after the rotation.
    EXPECT_NEAR(MaxAbs(blazem::trans(v)*v-Identity(5)), 0.0, 1e-12);
    // A trigonal n that MIXES the two e_g copies (the physical case): purity stays 1 (it is D_3d-symmetric)
    // but the parentage of the e_g slots drops below 100 % -- the diagnostic the MnO trace is read by.
    const rmat_t X=sym.Projector(1)*(sym.ParentProjector(0)-sym.ParentProjector(1))*sym.Projector(1);   // e_g x e_g, mixes parents
    rmat_t nm=0.5*sym.Projector(0)+0.6*sym.Projector(1)+0.1*(X*X);   // X*X is symmetric and site-invariant
    // add an off-parent coupling: (P_eg P_t2g-parent P_eg) itself is not the identity on e_g, so nm's
    // e_g eigenvectors are parent-mixed
    nm+=0.05*(sym.Projector(1)*sym.ParentProjector(1)*sym.Projector(1));
    rsmat_t nS(5); for (size_t a=0;a<5;a++) for (size_t b=a;b<5;b++) nS(a,b)=0.5*(nm(a,b)+nm(b,a));
    const auto L2=sym.Label(nS, lam, v);
    EXPECT_NEAR(L2.purity, 1.0, 1e-10);
    std::vector<int> count2(3,0); for (size_t s : L2.branch) count2[s]++;
    EXPECT_EQ(count2[0], 1); EXPECT_EQ(count2[1]+count2[2], 4);
}

//! THE MnO FINISH LINE (OOD-SOLID-Cleanup V1.40): seven d LMultiplets on an AFM-II Mn site, D_3d inside grey O_h,
//! branch {7, 14, 14} = a1g < t2g, e_g < e_g, e_g < t2g, and the grey O_h characters are the textbook e_g / t2g
//! ones times seven -- the slot table the +U term printed before the group theory moved here.
TEST(IsotypicDecomposition, SevenDMultipletsOnAnAFM2MnSiteBranch_7_14_14_WithTheOhCharacters)
{
    std::vector<AoLMultiplet> seven; for (size_t k=0;k<7;k++) seven.push_back(DMultiplet(5*k));
    const std::vector<rmat3d_t> oh=Oh();
    const IsotypicDecomposition sym(BuildOnSiteRep(seven, D3d()), BuildOnSiteRep(seven, oh));
    ASSERT_EQ(sym.Size(), 35u);
    EXPECT_EQ(sym.NumOps(), 12u); EXPECT_EQ(sym.NumParentOps(), 48u);
    ASSERT_EQ(sym.Branches().size(), 3u);
    EXPECT_EQ(sym.Branches()[0].dim,  7u); EXPECT_EQ(sym.Branches()[0].irrep, 0u); EXPECT_EQ(sym.Branches()[0].parent, 1u);
    EXPECT_EQ(sym.Branches()[1].dim, 14u); EXPECT_EQ(sym.Branches()[1].irrep, 1u); EXPECT_EQ(sym.Branches()[1].parent, 0u);
    EXPECT_EQ(sym.Branches()[2].dim, 14u); EXPECT_EQ(sym.Branches()[2].irrep, 1u); EXPECT_EQ(sym.Branches()[2].parent, 1u);
    // The parent irreps are e_g and t2g (each clustered once per copy, so dim is the irrep's own): characters
    // of the 35-dim rep restricted to each isotypic component are 7 x the textbook ones.
    ASSERT_EQ(sym.ParentIrreps().size(), 2u);
    EXPECT_EQ(sym.ParentIrreps()[0].dim, 2u); EXPECT_EQ(sym.ParentIrreps()[1].dim, 3u);
    auto same=[](const rmat3d_t& A, const rmat3d_t& B){ for (int i=1;i<=3;i++) for (int j=1;j<=3;j++) if (std::abs(A(i,j)-B(i,j))>1e-12) return false; return true; };
    auto find=[&](const rmat3d_t& R){ for (size_t g=0;g<oh.size();g++) if (same(oh[g],R)) return g; throw std::logic_error("op"); };
    const size_t c4=find(rmat3d_t(0,-1,0, 1,0,0, 0,0,1)), c3=find(rmat3d_t(0,0,1, 1,0,0, 0,1,0)),
                 inv=find(rmat3d_t(-1,0,0, 0,-1,0, 0,0,-1)), c2=find(rmat3d_t(-1,0,0, 0,-1,0, 0,0,1));
    const rvec_t& eg=sym.ParentIrreps()[0].chi; const rvec_t& t2g=sym.ParentIrreps()[1].chi;
    EXPECT_NEAR(eg[c4],  0.0, 1e-9);  EXPECT_NEAR(t2g[c4], -1.0, 1e-9);
    EXPECT_NEAR(eg[c3], -1.0, 1e-9);  EXPECT_NEAR(t2g[c3],  0.0, 1e-9);
    EXPECT_NEAR(eg[inv], 2.0, 1e-9);  EXPECT_NEAR(t2g[inv], 3.0, 1e-9);
    EXPECT_NEAR(eg[c2],  2.0, 1e-9);  EXPECT_NEAR(t2g[c2], -1.0, 1e-9);
    const std::vector<rmat_t> D=BuildOnSiteRep(seven, oh);
    for (size_t p=0;p<2;p++)
        for (size_t g : {c4, c3, inv, c2})
            EXPECT_NEAR(Trace(sym.ParentProjector(p)*D[g]), 7.0*sym.ParentIrreps()[p].chi[g], 1e-9);
    // The branch projectors P_k P'_p are projectors of the branch's dimension.
    for (const auto& br : sym.Branches())
    {
        const rmat_t P=sym.Projector(br.irrep)*sym.ParentProjector(br.parent);
        EXPECT_NEAR(MaxAbs(P*P-P), 0.0, 1e-10);
        EXPECT_NEAR(Trace(P), double(br.dim), 1e-10);
    }
}

TEST(IsotypicDecomposition, RefusesAGroupThatIsNotASubgroupOfItsParent)
{
    // D_3d about [111] is not a subgroup of D_3d about [1,1,-1]: their isotypic projectors do not commute, a
    // Tr(P_k P'_p) is not an integer, and the branching would be meaningless -- the constructor throws.
    std::vector<rmat3d_t> other;
    for (const rmat3d_t& R : Oh()) { const rvec3_t a(1,1,-1), Ra=R*a; if (norm(Ra-a)<1e-12 || norm(Ra+a)<1e-12) other.push_back(R); }
    EXPECT_THROW(IsotypicDecomposition(BuildOnSiteRep({DMultiplet()}, D3d()), BuildOnSiteRep({DMultiplet()}, other)), std::logic_error);
}
