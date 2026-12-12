// File: BasisSet/Radial/Evaluators/Internal/Imp/RKBL_Angular.C
module qchem.BasisSet.Radial.Evaluators.Internal.RKBL_Angular;
import std.compat;
import qchem.BasisSet.Radial.Evaluators.Internal.RelAngularIntegrals;
import qchem.Symmetry.Atom.Spherical; // SphericalSpinor::j(κ)
import qchem.Blaze;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem::BasisSet::Radial::Evaluators
{

rvec11_t RKB_Angular::DirectAk(const Evaluator& other) const
{
    const RKB_Angular& o = RequireFace<RKB_Angular>(other, "RKBL_Angular", "the partner angular part");
    double ja = Symmetry::Atom::SphericalSpinor::j(κ);
    double jc = Symmetry::Atom::SphericalSpinor::j(o.κ);
    size_t ga = (size_t)(2*ja+1);
    size_t gc = (size_t)(2*jc+1);
    size_t nac = mjs.size() * o.mjs.size();
    rvec11_t Ak(0.0);
    if (nac==0 || nac==ga*gc)
    {
        // Full mj sum; divide by degeneracy to match the per-pair NR convention.
        Ak += RelAngularIntegrals::Direct (κ, o.κ);
        Ak /= (double)(ga*gc);
    }
    else
    {
        for (double mja : mjs)
        for (double mjc : o.mjs)
            Ak += RelAngularIntegrals::Direct (κ, o.κ, mja, mjc);
        Ak /= (double)nac;
    }
    return Ak;
}

rvec11_t RKB_Angular::ExchangeAk(const Evaluator& other) const
{
    const RKB_Angular& o = RequireFace<RKB_Angular>(other, "RKBL_Angular", "the partner angular part");
    size_t nab = mjs.size() * o.mjs.size();
    rvec11_t Ak(0.0);
    if (nab==0)
    {
        // Closed subshell: use the jj-coupled coefficient directly (already final).
        Ak += RelAngularIntegrals::Exchange(κ, o.κ);
    }
    else
    {
        // Open subshell (explicit mj set): still the per-mj decomposition.
        // TODO: replace with the jj-coupled mj-resolved form to match the closed case.
        size_t ncontrib = 0;
        for (double mja : mjs)
        for (double mjb : o.mjs)
        {
            rvec11_t k = RelAngularIntegrals::Exchange(κ, o.κ, mja, mjb);
            if (blazem::max(blazem::abs(k))>0.0) { Ak += k; ++ncontrib; }
        }
        if (ncontrib>0) Ak /= (double)ncontrib;
    }
    return Ak;
}

std::string RKB_Angular::AngularID() const
{
    std::ostringstream os;
    os << "κ=" << κ << " {";
    for (auto mj:mjs) os << mj << " ";
    os << "}";
    return os.str();
}

} //namespace
