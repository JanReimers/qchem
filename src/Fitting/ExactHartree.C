// File: Fitting/ExactHartree.C  The exact Hartree energy of a density matrix, beside a Coulomb fit's: the fit's own error.
//
// Lane H 2026-12-29; doc/Records/GeneratedFitBasis.md §6.

//! \brief qchem.Fitting.ExactHartree: the exact Hartree energy of a density matrix, which less a Coulomb fit's energy is the fit's own error.
//! \ingroup qcFitting
//!
//! \anchor ExactHartree_usage
//! \par Usage
//! \include Fitting/examples/ExactHartree.C
export module qchem.Fitting.ExactHartree;
import std.compat;
export import qchem.BasisSet.PairProjector;
import qchem.BasisSet.HartreeExpansion;
import qchem.BasisSet;
import qchem.Mesh.Integrator;
import qchem.Parallel;                             // LazyLock -- the per-block cache's guard
import qchem.SlotMap;
import qchem.Types;

export namespace qchem::Fitting
{

//! \brief \f$E_H=\tfrac12(\rho|\rho)\f$ of a density matrix with NO fit: the density projects itself onto Hermite Gaussians that hold every orbital
//! product exactly (\c BasisSet::HartreeExpansion), and they repel each other.  A probe: no term's energy or Fock reads it.
//!
//! WHY IT MEASURES A COULOMB FIT: Dunlap's robust energy is \f$E_H-\tfrac12(\rho-\tilde\rho|\rho-\tilde\rho)\f$, so the exact energy less the
//! fitted one is the fit's whole energy error at this D, never negative.
class ExactHartree : public virtual BasisSet::PairProjector<double>
{
public:
    //! \a tolerance: Ha the sum may leave out (counted, a bound).  THROWS when a block of \a bs cannot expand its density (ask \c CanMeasure).
    ExactHartree(const BasisSet::tBasisSet<double>& bs, double tolerance);
    ~ExactHartree();   //!< out of line: \c Block is complete only in the Imp unit
    //! Do \a bs's orbital blocks all expand their density (\c BasisSet::HartreeExpansionSource)?  Gaussian blocks do, a radial atom's do not.
    static bool CanMeasure(const BasisSet::tBasisSet<double>& bs);
    //! The energy of the density whose projections (\c ρ::Project(*this)) are \a h.
    double Energy(const Projections& h) const;

    const qcMesh::MatrixForward<double>& Forward(const BasisSet::Orbital_DFT_IBS<double,double>& orb) const override;
    size_t NumCoefficients() const override {return itsExpansion->size();}
    //! REFUSES: a field has no D, and the expansion is D's.
    Projections ProjectField(const DifferentiableFunction<double>&) const override;
    bool CanProjectField() const override {return false;}
private:
    struct Block;
    std::shared_ptr<const BasisSet::HartreeExpansion<double>>   itsExpansion;   //!< the first block's: every block's functions are the same
    mutable InstanceSlotMap<std::unique_ptr<Block>>             itsBlocks;      //!< per block, by the block's instance
    qchem::LazyLock                                             itsCacheLock;
    double                                                      itsTolerance;
};

} //namespace
