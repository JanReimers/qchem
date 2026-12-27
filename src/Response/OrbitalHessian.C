// File: Response/OrbitalHessian.C  The ORBITAL HESSIAN of a converged state, matrix-free, from the response kernel (doc/MinimumCheckPlan.md M2).
//! \file Response/OrbitalHessian.C
//! \brief The ORBITAL HESSIAN of a converged state, matrix-free, from the response kernel (doc/MinimumCheckPlan.md M2).
//! \ingroup qcResponse
//
// WHAT IT IS.  The energy's second variation under the orbital rotations a converged state's model allows (same blocks, same spin
// group, same scalar type: INTERNAL stability).  With U = exp(X), X_ai = κ_ai, X_ia = -κ̄_ai, D(κ) = U D U^†, and F = dE/dD diagonal
// in the canonical orbitals, the second-order energy is (doc/Records/MinimumCheckDesign.md §1; derivation in Imp/OrbitalHessian.C):
//     E2 = Σ_ai w_ai [ (ε_a - ε_i)|κ_ai|^2 + Re( conj(δF_ai) κ_ai ) ],   δD_ai = (n_i - n_a) κ_ai,   δF = K δD,
// with w_ai = w_b g (f_i - f_a) (\c OrbitalRotation::weight).  In the scaled variables y_ai = sqrt(w_ai) κ_ai it is E2 = y^T H y with
//     (H y)_ai = (ε_a - ε_i) y_ai + sqrt(w_ai) [K δD]_ai,   δD_ai (per block, before the frame's w_b) = sqrt(w_ai) y_ai / w_b,
// so the scaled diagonal is the bare gap (positive at an aufbau point: the preconditioner GDM also uses) and only the kernel can make
// λ_min negative.  CHECKED: for closed-shell RHF this H is exactly the singlet stability matrix A + B, and PySCF's
// \c stability.rhf_internal reports 4 x its eigenvalues (H₂O/dzvp HF: 0.3693164687 here, 1.47726624 there; UTResponse
// \c OrbitalHessian.* gates both and the PBE0 analogue).
//
// A REAL ENERGY OF REAL PARAMETERS.  E is real and κ enters through κ and κ̄, so the Hessian is a real symmetric operator on the
// real parameters: one per pair on a real block (T = double), and (Re κ, Im κ) on a complex one (T = dcmplx, M6: parameter 2k is Re y_k,
// 2k+1 is Im y_k).  This is why the operator is a LinearOperator<double> whatever the block scalar.  On a REAL block the IMAGINARY
// rotations are the real -> complex EXTERNAL instability (M5): not here.  On a COMPLEX-typed block holding real orbitals (a solid's TRIM
// block made complex for the check) they ARE here: the model already allows complex orbitals there.
//
// PIN 32a.  K is ∂F/∂D; H is the energy Hessian only where every term's F is dE/dD.  The operator applies whatever K the Hamiltonian
// hands it; whether that is a Hessian is checked by the per-term FD gates and, per solve, by Davidson's asymmetry reading.
export module qchem.Response.OrbitalHessian;
import std.compat;
export import qchem.Response.Solver;     // InducedFockMO, OrbitalFrame, Reference, ResponseKernel
export import qchem.LASolver.Krylov;     // LinearOperator

export namespace qchem::Response
{

//! The rotation that carries most of a vector's weight, for a report ("the soft direction is i -> a in block ...").
struct RotationShare
{
    Irrep  irrep;          //!< its block
    size_t a=0, i=0;       //!< the pair (orbital indices within the block, stored order)
    double share=0.0;      //!< |y_ai|^2 / |y|^2
    double fa=0.0, fi=0.0; //!< the pair's fractional occupations
};

//! \brief WHICH ROTATIONS the operator acts on (doc/MinimumCheckPlan.md M5).
//!  * \c Internal: each block's rotations onto itself, as the model stands (M2, M3).
//!  * \c SpinPolarising: on an UNPOLARIZED reference, the rotations that move the two spins OPPOSITE ways, κ↑ = -κ↓: the RHF -> UHF
//!    (RKS -> UKS) EXTERNAL instability, the model widened to Polarized.  Derivation: write a spin-summed orbital's occupation f as f/2
//!    per spin; a Polarized run's scaled variables are y_σ = sqrt(w_σ) κ_σ with w_σ = w_ai / 2 (\c OrbitalRotation::weight halved), and
//!    its Hessian on the unit triplet vector y↑ = y/√2, y↓ = -y/√2 is
//!        (H_T y)_ai = (ε_a - ε_i) y_ai + (sqrt(w_ai)/2) [δF↑ - δF↓]_ai,   δD↑ = -δD↓ = sqrt(w_ai) y_ai / (2 w_b)  (MO, before w_b),
//!    applied through the frame's spin-resolved door (\c OrbitalFrame::ToAO(up, dn, rule)): Coulomb and Hartree see a zero total, exact
//!    exchange acts per spin, an XC term needs its f↑↑ - f↑↓.  CHECKED: H₂O/dzvp HF = PySCF's triplet stability roots (M2 reached them
//!    through a Polarized run's internal check; here the UnPolarized run reaches them itself).
enum class RotationKind { Internal, SpinPolarising };

template <class T> class OrbitalHessian : public LinearOperator<double>
{
public:
    //! \a ref, \a frame and \a kernel must outlive the operator (it holds references).  THROWS when the reference has no rotation
    //! (nothing to check), a block's partner is not itself (the frame's q = 0 precondition), or \a kind is SpinPolarising on a
    //! reference whose blocks already resolve spin (a Polarized run's internal check holds those rotations).
    OrbitalHessian(const Reference& ref, const OrbitalFrame<T>& frame, const Hamiltonian::ResponseKernel<T>& kernel,
                   RotationKind kind=RotationKind::Internal);
    virtual size_t     Dimension() const override {return itsRot.size()*kPerRotation;}
    //! \f$Hy\f$: one kernel application (\c InducedFockMO: ToAO, InducedFock, ToMO).  \a tol is unused (the kernel is exact).
    virtual vec_t<double> Apply(const vec_t<double>& y, double tol) const override;
    //! The gaps \f$\varepsilon_a-\varepsilon_i\f$: H's diagonal without the kernel, Davidson's preconditioner.
    const rvec_t& GetDiagonal() const [[clang::lifetimebound]] {return itsGap;}
    //! The rotation carrying most of \a y (a complex pair's Re and Im parameters counted together).
    RotationShare Dominant(const vec_t<double>& y) const;
    //! Real parameters per rotation: 1 on a real block, 2 (Re, Im) on a complex one.
    static constexpr size_t kPerRotation = std::is_same_v<T,dcmplx> ? 2 : 1;
    size_t Applications() const {return itsApplications;}
private:
    vec_t<double> ApplySpinPolarising(const vec_t<double>& y) const;
    const Reference&                         itsRef;
    const OrbitalFrame<T>&                   itsFrame;
    const Hamiltonian::ResponseKernel<T>&    itsK;
    std::shared_ptr<const Symmetry::SelectionRule> itsRule;
    std::vector<OrbitalRotation>             itsRot;
    rvec_t                                   itsGap;   //!< per PARAMETER (a complex pair's gap twice)
    RotationKind                             itsKind;
    mutable size_t                           itsApplications=0;   //!< a count for the report, never read by the numerics
};

} // namespace
