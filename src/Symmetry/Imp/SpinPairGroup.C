// File: Symmetry/Imp/SpinPairGroup.C  The mean of the two spins' density matrices over a group.
module qchem.Symmetry.SpinPairGroup;
import std.compat;
import qchem.Blaze;

namespace qchem::Symmetry
{

namespace
{
template <class T> void AverageOver(const std::vector<SymOp>& ops, const Representation<T>& functions, hmat_t<T>& Dup, hmat_t<T>& Ddn)
{
    const size_t n=Dup.rows();
    if (Ddn.rows()!=n)
        throw std::invalid_argument("SpinPairGroup::Average: the density matrix of spin up has "+std::to_string(n)+" rows, that of spin down "+std::to_string(Ddn.rows()));
    mat_t<T> up(n,n,T(0)), dn(n,n,T(0));
    for (const SymOp& g : ops)
    {
        const bool flip=g.sigma==SpinAction::Flip;
        functions.AddAdjointImage(g, flip ? Ddn : Dup, up);
        functions.AddAdjointImage(g, flip ? Dup : Ddn, dn);
    }
    const double w=1.0/double(ops.size());
    // Hermitian to roundoff by construction; store the Hermitian part (an hmat_t refuses a 1e-16 asymmetry).
    Dup=blazem::declherm(0.5*w*(up+blazem::ctrans(up)));
    Ddn=blazem::declherm(0.5*w*(dn+blazem::ctrans(dn)));
}
}

SpinPairGroup::SpinPairGroup(std::vector<SymOp> ops) : itsOps(std::move(ops))
{
    if (itsOps.empty()) throw std::invalid_argument("SpinPairGroup: no operations (a run that averages nothing has no such group)");
}

void SpinPairGroup::Average(const Representation<double>& f, hmat_t<double>& Dup, hmat_t<double>& Ddn) const {AverageOver(itsOps, f, Dup, Ddn);}
void SpinPairGroup::Average(const Representation<dcmplx>& f, hmat_t<dcmplx>& Dup, hmat_t<dcmplx>& Ddn) const {AverageOver(itsOps, f, Dup, Ddn);}

} // namespace
