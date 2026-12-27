// File: BasisSet/Radial/Imp/IrrepBasisSet.C  The radial fit's near-singular Coulomb metric.
module qchem.BasisSet.Radial.IBS;
import std.compat;
import qchem.Blaze;
import qchem.NanMax;
import qchem.Reporting;   // a truncated Coulomb metric reports itself

namespace qchem::BasisSet::Radial
{

std::optional<::qchem::BasisSet::CoulombMetricSolver> TruncatedMetricSolver(const rsmat_t& G, double relTol)
{
    const size_t n=G.rows();
    rvec_t w; rmat_t V;
    blazem::eigen(G, w, V);
    double wmax=0.0;
    for (size_t k=0;k<n;k++) wmax=qchem::NanMax(wmax, w[k]);
    if (std::isnan(wmax))   // a NaN would drop no mode (D-NAN-SWALLOW-PROD)
        throw std::runtime_error("Radial IBS: the fit metric G has a NaN eigenvalue");
    const double floor=relTol*wmax;
    std::vector<size_t> kept;
    for (size_t k=0;k<n;k++) if (w[k]>=floor) kept.push_back(k);
    if (kept.size()==n) return std::nullopt;
    const size_t dropped=n-kept.size();
    // A truncation is a choice the run must show (a silent one is a substitution): the count and the floor, one level in, under
    // whatever scope the caller opened (the Hartree fit's), and on the console.
    qchem::report::Set("coulombMetricModesDropped", (long)dropped);
    qchem::report::Set("coulombMetricFloor", floor);
    std::cout<<"[coulomb fit] the metric of "<<n<<" functions is near-singular: "<<dropped<<" mode(s) below the floor "
             <<floor<<" (= "<<relTol<<" x the largest eigenvalue) are dropped"<<std::endl;
    rmat_t X(n,kept.size());
    for (size_t m=0;m<kept.size();m++)
    {
        const double s=1.0/std::sqrt(w[kept[m]]);
        for (size_t i=0;i<n;i++) X(i,m)=V(i,kept[m])*s;
    }
    return ::qchem::BasisSet::CoulombMetricSolver::KeptModes(std::move(X));
}

} //namespace
