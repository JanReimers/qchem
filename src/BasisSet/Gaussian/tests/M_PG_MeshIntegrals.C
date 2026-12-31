// File MeshIntegrals.C  Run through varios mesh types and parameters

#include "gtest/gtest.h"
#include <iomanip>
#include <filesystem>
#ifndef BASISSET_DATA_PATH
#error "BASISSET_DATA_PATH must be defined by CMake"
#endif

import qchem.BasisSet.Gaussian.MnD_Engine;
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;
import qchem.BasisSet.Gaussian.PG_Cart;
import qchem.BasisSet;
import qchem.Structure;
import qchem.Mesh.Quadrature;           // qcMesh::Overlap + BasisField
import qchem.VectorFunction;
import qchem.Symmetry;
import qchem.Blaze;
import qchem.MeshFactory;   // MakeMesh: the geometry's mesh, by overload on its concrete type (V-MESH-FACTORY step 4)
using qchem::BasisSet::Gaussian::MakeMnD_Engine;

//! The fixture holds an atom or a molecule behind the abstract face; a test may name the concrete geometry (MakeMesh picks by type).
static qchem::qcMesh::Mesh MeshOf(const qchem::Structure& st, const qchem::qcMesh::MeshParams& mp)
{
    if (const auto* a=dynamic_cast<const qchem::Atom*>(&st)) return qchem::MakeMesh(*a, mp);
    return qchem::MakeMesh(dynamic_cast<const qchem::Molecule&>(st), mp);
}
using namespace qchem;

using namespace qchem::BasisSet::Gaussian;
using BasisSet::Real_OIBS;


using std::cout;
using std::endl;
using std::setw;
static const std::filesystem::path basisset_data_dir = BASISSET_DATA_PATH;

// double norm1(const SMatrix<double>& m)
// {
//     return sqrt(Sum(DirectMultiply(m,m)));
// }
//----------------------------------------------------------------------------------------------
//
//  Testing class
//
class MeshIntegralsTests : public ::testing::Test
{
public:
    MeshIntegralsTests()
    : Z(5)
    , reader(basisset_data_dir / "dzvp.bsd")
    , bs(0)
    , cl(new Atom(Z,0.0,Vector3D(0,0,0)))
    {
        
        
    }
    
    void InitAtom()
    {
        bs=new PG_Cart::BasisSet(MakeMnD_Engine(), &reader,cl);
    }
    
    void InitMolecule()
    {
        Molecule* m=new Molecule();
        m->Insert(Site{Z, Vector3D( 1.,0.,0.)});
        m->Insert(Site{Z, Vector3D(-1.,0.,0.)});
        cl=m;
        bs=new PG_Cart::BasisSet(MakeMnD_Engine(), &reader,cl);        
    }
    
    int Z;
    ::qchem::BasisSet::Gaussian::Gaussian94Reader reader;
    PG_Cart::BasisSet* bs;
    Structure* cl;
};

TEST_F(MeshIntegralsTests, PolGaussianOverlap)
{
    
    InitAtom();
    
    //cout.precision(2);
    size_t Nradial=100;
    double af=0.1;
    cout << "alpha1     alpha2       m      norm     max(abs)"  << endl;
    for (size_t mMHL=1;mMHL<=5;mMHL++)
    {
        int a1=0,a2=0;
        double min1=100.0,min2=100.0;
        for (int aMHL=1;aMHL<=50;aMHL++)
        {
            double alpha=af*aMHL;
            qcMesh::Mesh mesh = MeshOf(*cl, 
                {.radial=qcMesh::RadialKind::MHL, .nRadial=int(Nradial), .mhl_m=int(mMHL),
                 .mhl_alpha=alpha, .angular=qcMesh::AngularKind::Lebedev, .angularDegree=5});
            for (auto ibs:bs->Iterate<Real_OIBS>())
            {
                // cout << *ibs << endl;
                rsmat_t delta= ibs->MakeOverlap()-qcMesh::Overlap(mesh,*ibs);
                double err=blazem::norm(delta);
                double merr=blazem::max(blazem::abs(delta));
                if (err<min1)
                {
                    min1=err;
                    a1=aMHL;
                }
                if (merr<min2)
                {
                    min2=merr;
                    a2=aMHL;
                }
    //            EXPECT_NEAR(err,0.0,1e-7/Nradial);
            }
            
        }
        cout << std::fixed << setw(3) << af*a1 << " " << af*a2 << " " << setw(2) << mMHL << " " << setw(6) << log10(min1) << " "<< setw(6) << log10(min2);
        cout << endl;
    }
}

