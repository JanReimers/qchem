// File: BasisSet/Imp/CoulombMetricSolver.C  The solve G c = p of a Coulomb fit.
module qchem.BasisSet.CoulombMetricSolver;
import std.compat;
import qchem.Blaze;

namespace qchem::BasisSet
{

Outcome<CoulombMetricSolver,std::string> CoulombMetricSolver::Cholesky(const rsmat_t& G)
{
    using R=Outcome<CoulombMetricSolver,std::string>;
    const size_t n=G.rows();
    CoulombMetricSolver s;
    s.itsL=rmat_t(G);
    try { blazem::potrf(s.itsL, 'L'); }
    catch (const std::runtime_error&) { return R::Fail("its Cholesky factorization met a pivot that is not positive"); }
    const double eps=std::numeric_limits<double>::epsilon();
    for (size_t k=0;k<n;k++)
    {
        const double pivot=s.itsL(k,k)*s.itsL(k,k), floor=double(n)*eps*G(k,k);
        if (!(pivot>floor))   // a NaN fails too
        {
            std::ostringstream os;
            os<<"function "<<k<<" is linearly dependent on those before it (pivot "<<pivot<<", the roundoff floor is "<<floor<<")";
            return R::Fail(os.str());
        }
    }
    return R::Ok(std::move(s));
}

CoulombMetricSolver CoulombMetricSolver::KeptModes(rmat_t X)
{
    CoulombMetricSolver s;
    s.itsX=std::move(X);
    return s;
}

rvec_t CoulombMetricSolver::Solve(const rvec_t& p) const
{
    const bool byModes=itsX.rows()>0;
    const size_t n=byModes ? itsX.rows() : itsL.rows();
    if (p.size()!=n)
        throw std::invalid_argument("CoulombMetricSolver::Solve: "+std::to_string(p.size())+" projections for a metric of "+std::to_string(n)+" functions");
    if (byModes)
    {
        const rvec_t y=blazem::trans(itsX)*p;
        return itsX*y;
    }
    rvec_t c(p);
    for (size_t j=0;j<n;j++)          // L y = p, down the columns of L (rmat_t is column major)
    {
        c[j]/=itsL(j,j);
        for (size_t i=j+1;i<n;i++) c[i]-=itsL(i,j)*c[j];
    }
    for (size_t j=n;j-->0;)           // L^T c = y, the same columns as rows of L^T
    {
        double s=c[j];
        for (size_t i=j+1;i<n;i++) s-=itsL(i,j)*c[i];
        c[j]=s/itsL(j,j);
    }
    return c;
}

} //namespace
