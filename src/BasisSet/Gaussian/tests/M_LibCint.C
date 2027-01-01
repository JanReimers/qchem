// File: BasisSet/Gaussian/tests/M_LibCint.C
// The functions' values on a mesh against libcint's integrals of them (the integrals against our own engine's: M_IntegralEngine.C).
#include "gtest/gtest.h"
#include <cmath>
#include <memory>

import qchem.BasisSet.Gaussian.LibCint_Engine;
import qchem.BasisSet.Gaussian.Point.PG_Spherical;
import qchem.BasisSet.Orbital_1E_IBS;
import qchem.Structure;
import qchem.Types;
import qchem.Blaze;
import qchem.MeshFactory;   // MakeMesh
import qchem.NanMax;
using namespace qchem;

// The functions a run samples on a mesh are the functions libcint integrates: a spherical block's values and gradients, integrated on a mesh, against
// libcint's overlap and kinetic (<grad i|grad j> = <-nabla^2>) matrices.  That pins the order, the harmonics and the norms together, without our own
// integrals.  ONE off-origin atom, so every product is a polynomial of degree <= 6 on one centre and Lebedev 35 is exact: the residual is radial
// quadrature only.  l goes to 3: f is the first whose harmonics are not a relabelling of a few monomials.
TEST(M_LibCint, a_spherical_blocks_values_integrate_to_libcints_matrices)
{
    Molecule o;
    o.Insert(Site{8, rvec3_t(0.3, -0.2, 0.5)});     // off the origin: exercises the r - R_A shift
    const BasisSet::Gaussian::PG_Spherical::Orbital_IBS block(std::make_shared<::qchem::BasisSet::BasisCache>(), BasisSet::Gaussian::MakeLibCint_Engine(), rvec_t{1.0, 0.3}, 3, &o);
    const size_t n=block.GetNumFunctions();
    ASSERT_EQ(n, (1+3+5+7)*2);

    const qcMesh::Mesh m=MakeMesh(o, qcMesh::MeshParams{.radial=qcMesh::RadialKind::MHL, .nRadial=120, .mhl_m=2,
                                     .mhl_alpha=2.0, .angular=qcMesh::AngularKind::Lebedev, .angularDegree=35, .beckeOrder=3});
    rmat_t S(n,n,0.0), K(n,n,0.0);
    for (size_t g=0; g<m.size(); ++g)
    {
        const rvec_t     f =block(m.Points()[g]);
        const rvec3vec_t df=block.Gradient(m.Points()[g]);
        const double w=m.Weights()[g];
        for (size_t i=0;i<n;++i)
            for (size_t j=i;j<n;++j)
            {
                S(i,j)+=w*f[i]*f[j];
                K(i,j)+=w*(df[i]*df[j]);
            }
    }
    const BasisSet::Orbital_1E_IBS<double>& oneElectron=block;
    const rsmat_t So=oneElectron.MakeOverlap(), Ko=oneElectron.MakeKinetic();
    for (size_t i=0;i<n;++i)
    {
        EXPECT_NEAR(So(i,i), 1.0, 1e-12) << "norm " << i;
        for (size_t j=i;j<n;++j)
        {
            EXPECT_NEAR(S(i,j), So(i,j), 1e-9) << "overlap ("<<i<<","<<j<<")";
            EXPECT_NEAR(K(i,j), Ko(i,j), 1e-9) << "kinetic ("<<i<<","<<j<<")";
        }
    }
}
