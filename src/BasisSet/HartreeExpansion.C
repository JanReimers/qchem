// File: BasisSet/HartreeExpansion.C  A block's density in functions whose exact Coulomb repulsion is cheap: the exact Hartree energy of a D.
//
// Lane H 2026-12-29; doc/Records/GeneratedFitBasis.md §6.

//! \brief qchem.BasisSet.HartreeExpansion: a block's density in functions whose exact Coulomb repulsion is cheap, so the exact Hartree energy of a
//! density matrix with no fit and no four-centre integral.
//! \ingroup qcBasisSet
//!
//! \anchor HartreeExpansion_usage
//! \par Usage
//! \include BasisSet/examples/HartreeExpansion.C
export module qchem.BasisSet.HartreeExpansion;
import std.compat;
import qchem.Types;

export namespace qchem::BasisSet
{

//! \brief The density \f$\rho=\sum_{ij}D_{ij}\chi_i\chi_j=\sum_k h_k\Lambda_k\f$ in a set \f$\{\Lambda_k\}\f$ that holds every pair product
//! EXACTLY, so \f$h\f$ is linear in D and the blocks (and spins) of one density simply add.  Immutable and geometry-fixed.
template <class T> class HartreeExpansion
{
public:
    struct SelfEnergy
    {
        double E=0.0;         //!< \f$\tfrac12(\rho|\rho)\f$ over the pairs of distributions summed
        double dropped=0.0;   //!< a BOUND on |what the pairs left out would add| (Schwarz); never above the tolerance asked for
    };
    virtual ~HartreeExpansion() = default;
    virtual size_t size() const=0;                                 //!< the length of \f$h\f$
    virtual rvec_t Expand(const hmat_t<T>& D) const=0;             //!< \f$h(D)\f$ of this block
    //! \f$\tfrac12(\rho|\rho)\f$ of the density \a h (summed over the blocks), leaving out at most \a tolerance (Ha, > 0).
    virtual SelfEnergy SelfRepulsion(const rvec_t& h, double tolerance) const=0;
};

//! \brief THE FACE of a block that can expand its density so: Gaussian products are Gaussians.  A capability, reached by a cross-cast from the block,
//! as \c PointCoulomb.  CLIENT: \c Fitting::ExactHartree, the measure of a Coulomb fit's own error.
template <class T> class HartreeExpansionSource
{
public:
    virtual ~HartreeExpansionSource() = default;
    //! Can \c MakeHartreeExpansion answer?  A block that implements it says yes; a DECORATOR asks what it wraps (the SALC block).
    virtual bool CanExpandHartree() const {return true;}
    //! The blocks of one basis set answer with expansions over the SAME functions in the same order, so their \c Expand's add.
    virtual std::shared_ptr<const HartreeExpansion<T>> MakeHartreeExpansion() const=0;
};

} //namespace
