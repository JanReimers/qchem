// File: Symmetry/Imp/SymOp.C  The product of two operations, and when two are the same.
module qchem.Symmetry.SymOp;
import std.compat;

namespace qchem::Symmetry
{

SymOp Compose(const SymOp& a, const SymOp& b)
{
    return {a.W*b.W, a.W*b.tau+a.tau, a.sigma==b.sigma ? SpinAction::None : SpinAction::Flip};
}

bool SameLinearPart(const Matrix3D<double>& a, const Matrix3D<double>& b, double tol)
{
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) if (!(std::fabs(a(i,j)-b(i,j))<=tol)) return false;   // !(<=): a NaN differs
    return true;
}

bool SameModLattice(const SymOp& a, const SymOp& b, double tolW, double tolTau)
{
    const rvec3_t d=a.tau-b.tau;
    for (double c : {d.x, d.y, d.z}) if (!(std::fabs(c-std::round(c))<=tolTau)) return false;
    return a.sigma==b.sigma && SameLinearPart(a.W, b.W, tolW);
}

} //namespace
