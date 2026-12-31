// File: BasisSet/Gaussian/tests/M_MEvaluator.C
//
// Guard for the matrix-delivery evaluator category (isM_1E / isM_DFT / isM_HF) and the IBS mixins'
// dispatch.  A Matrix_Adapter wraps a scalar is1E_DFT_HF_Evaluator and pre-assembles its 1E matrices,
// 3-centre PairProjections and 4-centre ERI4s -- a stand-in for a block-oriented integral library / disk source
// (the eventual libcint wrapper).  We check it satisfies the isM_ concepts (and NOT the scalar ones), that
// every matrix/ERI it delivers equals what the scalar IBS builds via the public accessors, and that all
// three mixins' matrix branches compile (explicit instantiations).
#include "gtest/gtest.h"
#include <ostream>
#include <string>
#include <vector>

import qchem.StructureData;
import qchem.BasisSet.Gaussian.MnD_Engine;
import qchem.BasisSet.Gaussian.Evaluators;                    // Evaluator + the is*_/isM_* concepts
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD;        // NR_Evaluator (a scalar 1E+DFT+HF evaluator)
import qchem.BasisSet.Gaussian.Point.Factory;   // the whole set a fit comes from
import qchem.BasisSet;   // RequireDFT
import qchem.BasisSet.Gaussian.PG_Cart;                       // Orbital_IBS
import qchem.BasisSet.Gaussian.Point.IBS;                           // Orbital_{1E,DFT,HF}_IBS<E> mixins (dispatch)
import qchem.BasisSet.Orbital_1E_IBS;                         // public Overlap()/Kinetic(), MakeNuclear()
import qchem.BasisSet.Orbital_DFT_IBS;                        // public Overlap3C()/Repulsion3C() + Fit_IBS
import qchem.BasisSet.Internal.Orbital_ERI4_IBS;               // public Direct()/Exchange()
import qchem.BasisSet.PairProjection;                    // PairProjection<double>, fnorm
import qchem.BasisSet.Internal.ERI4;                          // ERI4, fnorm
import qchem.Structure;
import qchem.Types;
import qchem.MeshFactory;   // MakeMeshMaker: the quadrature an A1 Vxc fit projects on (V-MESH-FACTORY step 4)
import qchem.BasisSet.Internal.ThreeCentreSource;   // the per-block tables' faces (tests may cheat)
import qchem.BasisSet.Fit_Types;   // FitQuadrature: the Vxc fit factory's quadrature argument (V-MESH-FACTORY §5)
using qchem::BasisSet::Gaussian::MakeMnD_Engine;

namespace
{
//! One orbital block's own table against an analytic fit (the face \c BasisSet_DFT gathers them through).
std::shared_ptr<const qchem::PairProjection<double>> Overlap3COf  (const qchem::BasisSet::Orbital_1E_IBS<double>& b, const qchem::BasisSet::rFIT_SF_ABS& f)
{return dynamic_cast<const qchem::BasisSet::BlockTables<double>&>(b).ShareOverlap3C(f);}
std::shared_ptr<const qchem::PairProjection<double>> Repulsion3COf(const qchem::BasisSet::Orbital_1E_IBS<double>& b, const qchem::BasisSet::rFIT_CD_ABS& f)
{return dynamic_cast<const qchem::BasisSet::BlockTables<double>&>(b).ShareRepulsion3C(f);}
} // namespace
using namespace qchem;

using namespace qchem::BasisSet::Gaussian::Evaluators;
using BasisSet::Gaussian::PG_Cart::Orbital_IBS;
using NRE = PG_Cart_MnD::NR_Evaluator;

// A full matrix-delivery evaluator: wraps a scalar is1E_DFT_HF_Evaluator and assembles its matrices / ERIs
// on demand.  (A real isM_ source -- libcint, a disk cache -- would produce these directly; here we build on
// the scalar evaluator so the test has a known-correct reference, the scalar IBS, to compare against.)
template <is1E_DFT_HF_Evaluator E>
class Matrix_Adapter : public virtual Evaluator
{
    const E& its;
    template <class K> rsmat_t Build1(K k) const
    {
        rsmat_t S(its.size());
        for (auto i:its.indices()) for (auto j:its.indices(i)) S(i,j)=k(i,j);
        return S;
    }
    template <class K> PairProjection<double> Build3(const Matrix_Adapter& fit, K k) const
    {
        size_t Na=its.size(), Nc=fit.its.size();
        PairProjection<double> s3;
        for (size_t ic=0; ic<Nc; ic++)
        {
            rsmat_t s(Na);
            for (size_t ia=0; ia<Na; ia++) for (size_t ib=ia; ib<Na; ib++) s(ia,ib)=k(its, ia, ib, fit.its, ic);
            s3.dense.push_back(s);
        }
        return s3;
    }
public:
    Matrix_Adapter(const E& e) : its(e) {}
    virtual size_t        size() const {return its.size();}
    virtual rvec_t        Norm() const {return its.Norm();}
    virtual std::string   Name() const {return "Matrix_Adapter";}

    // --- isM_1E ---
    rsmat_t OverlapMatrix()                  const {return Build1([&](size_t i,size_t j){return its.Overlap(i,j);});}
    rsmat_t KineticMatrix()                  const {return Build1([&](size_t i,size_t j){return its.Grad2  (i,j);});}
    rsmat_t NuclearMatrix(const Structure* cl) const {return Build1([&](size_t i,size_t j){return its.Nuclear(i,j,cl);});}

    // --- isM_DFT (3-centre) ---
    PairProjection<double> OverlapThreeC_Matrix(const Matrix_Adapter& fit) const
    { return Build3(fit, [](const E& a,size_t ia,size_t ib,const E& c,size_t ic){return a.OverlapThreeC  (ia,a,ib,c,ic);}); }
    PairProjection<double> RepulsionThreeC_Matrix(const Matrix_Adapter& fit) const
    { return Build3(fit, [](const E& a,size_t ia,size_t ib,const E& c,size_t ic){return a.RepulsionThreeC(ia,a,ib,c,ic);}); }

    // --- isM_HF (4-centre).  The Direct loop is trivial, but ExchangeMatrix has to reproduce
    // Orbital_ERI4_IBS::MakeExchange's symmetry packing VERBATIM -- that an opaque matrix wrapper must
    // duplicate this is exactly the friction the (later) block-granularity category removes. ---
    ERI4 DirectMatrix(const Matrix_Adapter& p) const
    {
        const E& a=its; const E& c=p.its; size_t Na=a.size(), Nc=c.size();
        ERI4 J(Na,Nc);
        for (size_t ia:iv_t(0,Na)) for (size_t ib:iv_t(ia,Na))
        {
            rsmat_t& Jab=J(ia,ib);
            for (size_t ic:iv_t(0,Nc)) for (size_t id:iv_t(ic,Nc)) Jab(ic,id)=a.FourC(ia,a,ib,c,ic,c,id);
        }
        return J;
    }
    ERI4 ExchangeMatrix(const Matrix_Adapter& pb) const
    {
        const E& a=its; const E& b=pb.its; size_t Na=a.size(), Nb=b.size();
        ERI4 K(Na,Nb);
        for (size_t ia:iv_t(0,Na)) for (size_t ib:iv_t(0,Nb)) for (size_t ic:iv_t(ia,Na))
        {
            rsmat_t& Kac=K(ia,ic);
            for (size_t id:iv_t(0,Nb))
            {
                double v=a.FourC(ia,b,ib,a,ic,b,id);
                if (ib==id) Kac(ib,id)=v; else if (ib<id) Kac(ib,id)+=0.5*v; else Kac(id,ib)+=0.5*v;
            }
        }
        return K;
    }
};

static_assert( isM_1E_DFT_HF_Evaluator<Matrix_Adapter<NRE>>, "Matrix_Adapter is a full matrix evaluator");
static_assert(!is1E_Evaluator        <Matrix_Adapter<NRE>>, "a matrix evaluator does NOT provide scalar kernels");

// Compile-check the matrix branch of all three mixins (PG_Cart already covers the scalar branches).
template class BasisSet::Gaussian::EOrbital_1E_IBS<Matrix_Adapter<NRE>>;
template class BasisSet::Gaussian::Orbital_DFT_IBS<Matrix_Adapter<NRE>>;
template class BasisSet::Gaussian::Orbital_ERI4_IBS <Matrix_Adapter<NRE>>;

// The shared water geometry (bohr) from the structure data -- D-STRUCTDATA; was a private Angstrom-valued copy.
static Molecule* MakeWater() { return new Molecule(qchem::StructureData::GetMolecule("H2O")); }

namespace
{
//! The whole DZVP set of \a st: the DFT face the A1 fits come from (they are atom-centred, no block's).
std::unique_ptr<const BasisSet::Real_BS> FitSource(const Structure* st)
{return std::unique_ptr<const BasisSet::Real_BS>(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, st, BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));}
}

TEST(M_MEvaluator, matrix_1E_matches_scalar)
{
    Molecule* h2o = MakeWater();
    rvec_t exps{1.0, 0.25};
    Orbital_IBS ibs(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), exps, 1, h2o);                           // scalar PG evaluator (s + p, 2 exponents)
    Matrix_Adapter<NRE> mev(static_cast<const NRE&>(ibs));   // its matrix-delivery view
    ASSERT_EQ(mev.size(), ibs.GetNumFunctions());

    const BasisSet::Orbital_1E_IBS<double>& bs1e = ibs;
    rsmat_t So=mev.OverlapMatrix(), Ko=mev.KineticMatrix(), Vo=mev.NuclearMatrix(h2o);
    const rsmat_t S1e=bs1e.MakeOverlap(), K1e=bs1e.MakeKinetic();   // built once (the block's Make is uncached, Q1)
    for (size_t i=0;i<mev.size();++i)
        for (size_t j=i;j<mev.size();++j)
        {
            EXPECT_NEAR(So(i,j), S1e(i,j),    1e-12) << "overlap ("<<i<<","<<j<<")";
            EXPECT_NEAR(Ko(i,j), K1e(i,j),    1e-12) << "kinetic ("<<i<<","<<j<<")";
            EXPECT_NEAR(Vo(i,j), bs1e.MakeNuclear(h2o)(i,j), 1e-12) << "nuclear ("<<i<<","<<j<<")";
        }
}

TEST(M_MEvaluator, matrix_3C_4C_match_scalar)
{
    Molecule* h2o = MakeWater();
    rvec_t exps{1.0, 0.25};
    Orbital_IBS ibs(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), exps, 1, h2o);
    Matrix_Adapter<NRE> mev(static_cast<const NRE&>(ibs));

    // 4-centre (HF): partner = self.  Reference = the public, energy-validated scalar Direct/Exchange.
    const BasisSet::Orbital_ERI4_IBS<double>& hf = ibs;
    EXPECT_LT(fnorm(mev.DirectMatrix(mev),   hf.Direct(ibs)),   1e-10);
    EXPECT_LT(fnorm(mev.ExchangeMatrix(mev), hf.Exchange(ibs)), 1e-10);

    // 3-centre (DFT): a real Coulomb-fit basis from the orbital IBS; reference = public Overlap3C/Repulsion3C.
    auto   cdfit = BasisSet::RequireDFT(&*FitSource(h2o), "test").CreateCDFitBasisSet(h2o, {});
    const BasisSet::FitQuadrature vxcq=MakeMeshMaker(*h2o)->Make(qcMesh::MeshParams{.radial=qcMesh::RadialKind::MHL, .nRadial=30, .mhl_m=2, .mhl_alpha=2.0, .angular=qcMesh::AngularKind::Lebedev, .angularDegree=3, .beckeOrder=3}, qcMesh::NoSymmetry());
    auto  vxcfit = BasisSet::RequireDFT(&*FitSource(h2o), "test").CreateVxcFitBasisSet(h2o, BasisSet::VxcFit::Auxiliary, {.quad=&vxcq});
    Matrix_Adapter<NRE> mcdfit(dynamic_cast<const NRE&>(*cdfit));
    Matrix_Adapter<NRE> mvxcfit(dynamic_cast<const NRE&>(*vxcfit));
    const BasisSet::Orbital_DFT_IBS<double>& dft = ibs;
    EXPECT_LT(fnorm(mev.OverlapThreeC_Matrix(mvxcfit),   *Overlap3COf(dft, *vxcfit)),   1e-10);
    EXPECT_LT(fnorm(mev.RepulsionThreeC_Matrix(mcdfit), *Repulsion3COf(dft, *cdfit)), 1e-10);
    delete vxcfit;
    delete  cdfit;
}
