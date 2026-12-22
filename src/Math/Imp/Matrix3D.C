// File: Math/Imp/Matrix3D.C  SymEigen3, the one non-template body of qchem.Matrix3D (moved out of the interface, qcMath review M6).
module qchem.Matrix3D;
import std.compat;

namespace qchem
{

namespace
{
//! Cyclic Jacobi on 3x3 converges quadratically: a handful of sweeps.  Reaching this bound means the input is not a finite symmetric
//! matrix, so SymEigen3 throws rather than return a half-rotated answer.
constexpr int kMaxSweeps=50;
//! THE STOP: the off-diagonal sum at or below this share of the diagonal's size (sum |a_ii|).  Relative, so a tensor of any magnitude
//! stops at the same precision (the old absolute 1e-15 ran all its sweeps on a large tensor and stopped early on a tiny one).  And it
//! is at roundoff on purpose: an off-diagonal element that is roundoff of an already-diagonal tensor (a molecule in its own principal
//! frame) is NOT rotated away, so its axes come back as the exact unit vectors the point-group code then matches operations against.
//! Rotating by a 1e-17 angle there broke exactly that (the first M10 stopped only at exact zeros: nine SALC / fold tests failed).
constexpr double kRelativeStop=1e-15;
//! After this many sweeps an off-diagonal element too small to change the diagonal elements it couples is set to zero (the classic
//! Jacobi test, Numerical Recipes 11.1): a backstop that ends the loop whatever roundoff the rotations leave.
constexpr int kNegligibleAfterSweep=3;
}

Eigen3 SymEigen3(const Matrix3D<double>& M)
{
    double a[3][3], v[3][3]={{1,0,0},{0,1,0},{0,0,1}};
    for (int i=0;i<3;i++) for (int j=0;j<3;j++)
    {
        a[i][j]=M(i+1,j+1); // Matrix3D is 1-indexed
        if (!std::isfinite(a[i][j]))
            throw std::invalid_argument("SymEigen3: element ("+std::to_string(i+1)+","+std::to_string(j+1)+") is not finite");
    }
    auto Diagonal=[&a]
    {
        const double off=fabs(a[0][1])+fabs(a[0][2])+fabs(a[1][2]);
        return off<=kRelativeStop*(fabs(a[0][0])+fabs(a[1][1])+fabs(a[2][2]));
    };
    for (int sweep=0; sweep<kMaxSweeps && !Diagonal(); ++sweep)
    {
        for (int p=0;p<3;p++) for (int q=p+1;q<3;q++)
        {
            const double g=100.0*fabs(a[p][q]);
            if (sweep>kNegligibleAfterSweep && fabs(a[p][p])+g==fabs(a[p][p]) && fabs(a[q][q])+g==fabs(a[q][q]))
            {
                a[p][q]=a[q][p]=0.0;
                continue;
            }
            if (a[p][q]==0.0) continue;
            double theta = (a[q][q]-a[p][p])/(2.0*a[p][q]);
            double t = ((theta>=0)?1.0:-1.0)/(fabs(theta)+sqrt(theta*theta+1.0));
            double c = 1.0/sqrt(t*t+1.0), s = t*c;
            double app=a[p][p], aqq=a[q][q], apq=a[p][q];
            a[p][p]=c*c*app - 2*s*c*apq + s*s*aqq;
            a[q][q]=s*s*app + 2*s*c*apq + c*c*aqq;
            a[p][q]=a[q][p]=0.0;
            for (int k=0;k<3;k++) if (k!=p && k!=q)
            {
                double akp=a[k][p], akq=a[k][q];
                a[k][p]=a[p][k]=c*akp - s*akq;
                a[k][q]=a[q][k]=s*akp + c*akq;
            }
            for (int k=0;k<3;k++)
            {
                double vkp=v[k][p], vkq=v[k][q];
                v[k][p]=c*vkp - s*vkq;
                v[k][q]=s*vkp + c*vkq;
            }
        }
    }
    if (!Diagonal()) throw std::runtime_error("SymEigen3: cyclic Jacobi did not converge in "+std::to_string(kMaxSweeps)+" sweeps");

    int idx[3]={0,1,2};   // ascending; a strict < keeps equal eigenvalues in the order ClassifyTop's own sort gave them
    for (int i=0;i<3;i++) for (int j=i+1;j<3;j++)
        if (a[idx[j]][idx[j]]<a[idx[i]][idx[i]]) std::swap(idx[i],idx[j]);
    Eigen3 e;
    for (int i=0;i<3;i++)
    {
        const int k=idx[i];
        e.eval[i]=a[k][k];
        e.evec[i]=Vector3D<double>(v[0][k],v[1][k],v[2][k]);
    }
    return e;
}

} //namespace qchem
