// File: Hamiltonian/HubbardEstimator.C  The U-ESTIMATOR faces of DFT+U: the STRATEGY face the outer U loop consumes
//! \file Hamiltonian/HubbardEstimator.C
//! \brief The U-ESTIMATOR faces of DFT+U: the STRATEGY face the outer U loop consumes (doc/LinearResponsePlan.md H5, ruling D4: ACBN0 or
//! linear response, the facade picks), and ACBN0's own INPUT face -- (U-bar, J-bar) per Hubbard manifold FROM THE CONVERGED ORBITALS,
//! Agapito/Curtarolo/Buongiorno Nardelli 2015 (doc/OpenWork.md step 5 increment 3, doc/Pins.md pin 23).
//! \ingroup qcHamiltonian
// (doc/LinearResponsePlan.md H5, ruling D4: ACBN0 or linear response, the facade picks), and ACBN0's own INPUT face --
// (U-bar, J-bar) per Hubbard manifold FROM THE CONVERGED ORBITALS, Agapito/Curtarolo/Buongiorno Nardelli 2015
// (doc/OpenWork.md step 5 increment 3, doc/Pins.md pin 23).
//
// H5 (2026-10-05): ESTIMATING a U and APPLYING it are two responsibilities.  An estimator answers "what U?"; the outer loop
// writes the answer through \c HubbardUTarget::SetU, whichever strategy produced it.  Each strategy's INPUT is its own
// construction business: ACBN0 is fed orbitals (\c ACBN0Estimator::Accumulate, by qcResponse's FeedOccupiedOrbitals); the
// linear-response estimator (qcResponse's LR_HubbardU) is built from a solved response.
//
// WHY A FACE HERE.  The estimator needs the +U term's Löwdin projectors and the basis's bare on-site
// two-electron integrals, both of which live behind .Internal. modules a facade may not import; and it needs
// the ORBITALS (coefficients + occupations, per k and spin), which live ABOVE qcHamiltonian.  So the
// Hamiltonian hands out ACBN0's estimator (HubbardHandle::makeACBN0; no handle when it carries no +U
// term), the driver FEEDS it the orbitals block by block, and asks for the estimate -- the same shape as the
// forward/adjoint pair: the data crosses the library boundary, the mechanism does not.
export module qchem.Hamiltonian.HubbardEstimator;
import std.compat;
import qchem.BasisSet.Orbital_DFT_IBS;   // the block an orbital set lives on
import qchem.Symmetry.Irrep;             // Spin
import qchem.Types;

export namespace qchem::Hamiltonian
{

//! \brief One manifold's estimated U -- what ANY estimator hands the outer loop.  Hartree (the facade converts to eV at the edge).
struct HubbardEstimate
{
    size_t manifold=0;      //!< index into the +U term's manifolds (what \c HubbardUTarget::SetU takes)
    size_t site=0;          //!< the manifold's site (cell atom order) -- for the report
    int    l=2;             //!< its NLManifold's l
    double U=0;             //!< the U the +U term should take (Dudarev's U_eff)
};

//! \brief THE STRATEGY FACE: what the outer U loop (\c SolidCalculation::ConvergeHubbardU) consumes.  One estimate per manifold
//! the strategy sets -- ACBN0 every manifold, linear response its perturbed (Hubbard-site) set.
class HubbardUEstimator
{
public:
    virtual ~HubbardUEstimator() = default;
    virtual std::vector<HubbardEstimate> Evaluate() const = 0;
    //! One line per manifold (eV): the strategy reports what it estimated, at its own activity (pin 17).
    virtual std::ostream& Write(std::ostream&) const = 0;
};

//! \brief ACBN0's DETAIL for one manifold (eqs 12-13) -- its own result, not the strategy face's (H5).
struct ACBN0Estimate
{
    size_t site=0;          //!< the manifold's site (cell atom order)
    int    l=2;             //!< its NLManifold's l
    double Ubar=0;          //!< \f$\bar U\f$, eq 12: the renormalised on-site Coulomb average
    double Jbar=0;          //!< \f$\bar J\f$, eq 13: the renormalised on-site exchange average
    double Ueff() const {return Ubar-Jbar;}   //!< Dudarev's \f$U_{\rm eff}=\bar U-\bar J\f$, what the +U term takes
    rvec_t Nup, Ndn;        //!< \f$N^\sigma_m=\bar P^\sigma_{mm}\f$, the renormalised populations per function
    double chargeUp=0, chargeDn=0;   //!< their traces (the renormalised manifold charge per channel)
    double chargeUpBare=0, chargeDnBare=0;   //!< the unrenormalised manifold charge per channel (the pair-count populations)
    double UbarBare=0, JbarBare=0;   //!< the same averages with EVERY orbital weight 1 (the unrenormalised
                                     //!< manifold averages of the manifold's actual occupation matrix) -- the
                                     //!< screening the renormalisation supplied is the ratio
};

//! \brief HOW ACBN0 RENORMALISES THE MANIFOLD'S DENSITY MATRIX (user ruling 2026-12-17, OpenWork 3E: "OK let's try a ... ACBN0 as written
//! is clearly defective for this situation").  The paper (Agapito, Curtarolo, Buongiorno Nardelli 2015, eq 10a) weights each occupied
//! orbital by its own charge on the manifold's equivalence set, N-bar_i = <psi_i|Pi|psi_i>: \c PerOrbital, the published form (AFLOW,
//! PAOFLOW).  That weight depends on the EIGENVECTORS, not only on D: a symmetry break at 1e-6 mixes occupied orbitals with each other
//! (delta over their gap), which D never sees and N-bar_i does, so two equivalent sites of one free run differ by 2e-5 Ha in U (Si k222,
//! `side-session-notes/.../lane-h-acbn0-multiplet-FINDING.md`).  \c Matrix keeps the whole matrix N_ij = <psi_i|Pi|psi_j> and weights
//! with W_ij = (f_i+f_j)/2 N_ij: its diagonal is the paper's f_i N-bar_i, and it is invariant to any rotation among equal-f orbitals
//! (for one site at integer filling the renormalised occupation matrix is n.n), so U depends on the density alone.
enum class ACBN0Occupancy
{
    Matrix,       //!< N_ij in full, weighted (f_i+f_j)/2: a function of D (rotation-invariant among equal f)
    PerOrbital,   //!< the paper's eq 10a: each orbital by its own N-bar_i (depends on the eigenvector pick)
};

//! \brief ACBN0's INPUT face: FEED me the occupied orbitals of every irrep block, then ask.  Occupations \a f are the block's
//! PHYSICAL ones (2 per spatial orbital under Spin::None, the folded doublet -- the estimator halves them into both channels);
//! \a w is the block's BZ weight; \a C holds one coefficient column per entry of \a f, in the block's own AO basis
//! (\c TOrbital::GetCoeff).  \c Evaluate answers \f$U_{\rm eff}\f$ for every manifold; \c Details the whole ACBN0 picture.
class ACBN0Estimator : public virtual HubbardUEstimator
{
public:
    virtual void Accumulate(const BasisSet::Orbital_DFT_IBS<double,dcmplx>& block, const Spin& s, double w,
                            const mat_t<double>& C, const rvec_t& f) = 0;
    virtual void Accumulate(const BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>& block, const Spin& s, double w,
                            const mat_t<dcmplx>& C, const rvec_t& f) = 0;
    //! One per manifold, in the term's manifold order.  Throws before any orbital was fed.
    virtual std::vector<ACBN0Estimate> Details() const = 0;
};

} // namespace
