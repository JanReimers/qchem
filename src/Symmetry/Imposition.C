// File: Symmetry/Imposition.C  What a run IMPOSES, as its consumers ask it, and the spin-pair projector (V-BS-SYMMETRY S3).
//
// The interface is structure-neutral on purpose (user ruling B, 2026-11-03): a crystal's imposition realizes it today
// (qchem::CrystalImposition, resolved from the lattice and the options), and a molecule's imposed point group can realize it
// later (V-FACADE-PARITY) -- a run without one hands nullptr, which is a stage, not a design.
module;
#include <cassert>
//! \brief qchem.Symmetry.Imposition: the symmetry a run is held to, and the function that holds a density matrix to it.
//! \ingroup qcSymmetry
//!
//! Rounding, or a start without the symmetry, lets a calculation drift away from the symmetry it should have.  \c SymmetryImposition says which operations a run
//! imposes, and \c ProjectSpinPair replaces the density matrices of the two spins by their mean over those operations.  An operation may flip the spin: that is the
//! symmetry of an antiferromagnet.
//!
//! \anchor SymmetryImposition_usage
//! \par Usage
//! \include Symmetry/examples/Imposition.C
export module qchem.Symmetry.Imposition;
import std.compat;
export import qchem.Symmetry.Representation;
export import qchem.Symmetry.StarGroup;   // StarGroup (the density star average)
import qchem.Blaze;

export namespace qchem::Symmetry
{

//! \brief What a run imposes, for each of the two that ask.
class SymmetryImposition
{
public:
    virtual ~SymmetryImposition() = default;
    //! \brief The operations over which the density matrices of the two spins are averaged; empty for none.
    //!
    //! Each must take every block of orbitals to itself.
    virtual const std::vector<SymOp>& SpinPairOps() const=0;
    //! The group over which the density in space is averaged, or null for none.
    virtual std::shared_ptr<const StarGroup> DensityGroup() const=0;
};

//! \brief Replaces the density matrices of one block by their mean over the operations of \a imp, in place:
//! \f$D_s \leftarrow |G|^{-1}\sum_g M_g D_{g(s)} M_g^\dagger\f$, where an operation that flips the spin reads the other matrix.
//!
//! Everything computed from the two matrices then has the symmetry too.  Does nothing when \a imp has no such operations.
template <class T> void ProjectSpinPair(const SymmetryImposition& imp, const Representation<T>& rep, hmat_t<T>& Dup, hmat_t<T>& Ddn)
{
    const std::vector<SymOp>& ops=imp.SpinPairOps();
    if (ops.empty()) return;
    assert(Ddn.rows()==Dup.rows());
    const size_t n=Dup.rows();
    mat_t<T> up(n,n,T(0)), dn(n,n,T(0));
    for (const SymOp& g : ops)
    {
        const bool flip=g.sigma==SpinAction::Flip;
        rep.AddAdjointImage(g, flip ? Ddn : Dup, up);
        rep.AddAdjointImage(g, flip ? Dup : Ddn, dn);
    }
    const double w=1.0/double(ops.size());
    // Hermitian to roundoff by construction; store the Hermitian part (an hmat_t refuses a 1e-16 asymmetry).
    Dup=blazem::declherm(0.5*w*(up+blazem::ctrans(up)));
    Ddn=blazem::declherm(0.5*w*(dn+blazem::ctrans(dn)));
}

} // namespace qchem::Symmetry
