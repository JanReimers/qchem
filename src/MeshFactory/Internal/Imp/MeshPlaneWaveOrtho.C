// File: MeshFactory/Internal/Imp/MeshPlaneWaveOrtho.C  The body.
module qchem.MeshFactory.Internal.MeshPlaneWaveOrtho;
import std.compat;
import qchem.Diagnostics;                     // the ONE diagnostics registry (D-ENV)

namespace qchem
{

void ReportMeshPlaneWaveOrtho(const UnitCell& cell, const qcMesh::Mesh& mesh)
{
    const auto e=qchem::Diagnostics::Value("mesh_ortho");
    if (!e) return;
    const int M=std::max(1, std::atoi(e->c_str()));            // half-width of the integer Delta-G box (default 1 -> set 4)
    const rvec3vec_t& R=mesh.Points();
    const rvec_t&     W=mesh.Weights();
    if (R.size()==0) return;
    double Omega=0.0; for (size_t g=0; g<W.size(); ++g) Omega+=W[g];
    const CellGeometry B=cell.MakeReciprocal();

    // Bin in |Delta G| (a.u.^-1).  Geometric-ish edges: the interesting behaviour is an ONSET, not a slope.
    constexpr size_t kNBin=8;
    const double edge[kNBin]={0.5,1.0,1.5,2.0,3.0,4.0,6.0,1e300};
    double binMax[kNBin]={0,0,0,0,0,0,0,0}, binSum[kNBin]={0,0,0,0,0,0,0,0};
    size_t binN[kNBin]={0,0,0,0,0,0,0,0};
    double t0=0.0;
    for (int mx=-M; mx<=M; ++mx) for (int my=-M; my<=M; ++my) for (int mz=-M; mz<=M; ++mz)
    {
        const rvec3_t G=B.ToCartesian(rvec3_t(double(mx),double(my),double(mz)));
        const double  g2=G*G;
        double re=0.0, im=0.0;
        for (size_t q=0; q<R.size(); ++q)
        {
            const double ph=G*R[q];
            re+=W[q]*cos(ph); im+=W[q]*sin(ph);
        }
        const double t=sqrt(re*re+im*im)/Omega;
        if (g2<1e-20) { t0=t; continue; }             // Delta G = 0: the T(0)/Omega == 1 self-check
        const double gg=sqrt(g2);
        size_t b=0; while (b+1<kNBin && gg>=edge[b]) b++;
        binMax[b]=std::max(binMax[b],t); binSum[b]+=t; binN[b]++;
    }
    std::cout<<"[mesh ortho] npts="<<R.size()<<"  T(0)/Omega="<<t0
             <<" (must be 1)  |Delta G| box M="<<M<<std::endl;
    const char* lbl[kNBin]={"<0.5","0.5-1","1-1.5","1.5-2","2-3","3-4","4-6",">6"};
    std::cout<<"[mesh ortho] |T(dG)|/Omega  (0 = orthogonal):";
    for (size_t b=0;b<kNBin;b++)
        if (binN[b]) std::cout<<"  "<<lbl[b]<<": max="<<binMax[b]<<" mean="<<binSum[b]/double(binN[b])
                              <<" (n="<<binN[b]<<")";
    std::cout<<std::endl;
}

} //namespace qchem
