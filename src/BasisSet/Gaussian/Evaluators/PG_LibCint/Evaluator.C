// File: BasisSet/Gaussian/Evaluators/PG_LibCint/Evaluator.C
//! \file BasisSet/Gaussian/Evaluators/PG_LibCint/Evaluator.C
//! \brief libcint's geometry gradients of the integrals over a Cartesian Gaussian block: the independent check of our own derivatives.
//! \ingroup qcGaussian_BS
//
// No run uses this: the integrals of a run on libcint come from qchem.BasisSet.Gaussian.LibCint_Engine, which has no gradients yet, and every force is
// our own engine's.  The unit tests compare that engine's derivatives with these (M_LibCint.C, M_GeometryDerivatives.C, ForceFacade.C).
//
// Everything is delivered in the block's own component order and norms.  libcint's component order (lx desc, ly desc) differs from the block's for
// l>=2, so each LMultiplet is permuted; and libcint does not normalize Cartesians (xx and xy differ by (2l-1)!!), so each component is divided by the root
// of its self-overlap (PGData::ns).
export module qchem.BasisSet.Gaussian.Evaluators.PG_LibCint;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators;                       // Evaluator
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.PGData;    // PGData (component layout + ordering)
import qchem.Structure;
import qchem.Types;
import qchem.Math.SolidHarmonics;                                  // Math::CartGaussian (a species field's Gaussian, the PP gradients)

export namespace qchem::BasisSet::Gaussian::Evaluators::PG_LibCint
{

class NR_Evaluator : public virtual Evaluator, public PG_Cart_MnD::PGData
{
public:
    //! The functions of \a data over the atoms of \a cl (its nuclei too).  THROWS when a function sits on no atom.
    NR_Evaluator(const PG_Cart_MnD::PGData& data, const Structure* cl);
    ~NR_Evaluator();

    // --- cold-path Evaluator interface (size / per-component Norm come from the built libcint tables) ---
    virtual size_t        size() const;
    virtual rvec_t        Norm() const;
    virtual std::string   Name() const {return "PolarizedGaussian(libcint)";}

    // --- GEOMETRY GRADIENTS of the 1E matrices (doc/GeometryOptimizationPlan.md §4-§5, lane B 2026-11-07): dM/dR_A for every atom A of the
    // structure the tables were built on, three matrices (x, y, z) per atom, in the matrices' own order and normalization (the
    // per-component scale is a self-overlap on one centre, so it does not move).
    using GradientMatrices = std::vector<std::array<rmat_t,3>>;
    GradientMatrices OverlapGradient() const;
    GradientMatrices KineticGradient() const;   //!< of <-nabla^2> (no 1/2)
    GradientMatrices NuclearGradient() const;   //!< the basis centres AND the nuclei moving (int1e_ipnuc + int1e_iprinv per nucleus)

    // --- the Coulomb-fit (Dunlap) pieces of the force, CONTRACTED (no per-atom tensor is ever stored; lane B 2026-11-07).  For the orbital
    // density D (this evaluator's order, symmetric) and fit coefficients c (\a fit's order), per atom A:
    //   RepulsionThreeC_Gradient(fit, D, c)[A] = Σ_ijk D_ij c_k ∂(ij|k)/∂R_A   (orbital and fit centres moving: int3c2e_ip1, int3c2e_ip2)
    //   RepulsionTwoC_Gradient(c)[A]          = Σ_kl  c_k c_l ∂(k|l)/∂R_A      (on a FIT evaluator: int2c2e_ip1)
    //   RepulsionTwoC_Gradient(A)[B]          = Σ_kl  A_kl ∂(k|l)/∂R_B         (the same, for a symmetric adjoint A: the fit face's pullback)
    // CLIENT: Vee_DFT_Dunlap's gradient, E = c·b − ½ cᵀGc, so first − ½ second (its charge constraint has no geometry derivative: ∫f_k does
    // not move).  tests/M_LibCint.C checks each against a central difference of our engine's (MnD) contraction at moved atoms.
    std::vector<rvec3_t> RepulsionThreeC_Gradient(const NR_Evaluator& fit, const rmat_t& D, const rvec_t& c) const;
    std::vector<rvec3_t> RepulsionTwoC_Gradient  (const rvec_t& c) const;
    std::vector<rvec3_t> RepulsionTwoC_Gradient  (const rsmat_t& A) const;

    // --- the closed-form PP pieces of the force, CONTRACTED (lane B 2026-11-08; GeometryOptimizationPlan §13.2).  A species field's
    // Gaussian g = Σ_t c_t x^a y^b z^c e^{-α|r-C|²} is homogeneous of one degree L about C, i.e. ONE libcint Cartesian LMultiplet (one
    // primitive) whose components carry the c_t; C must be the position of atom \a gAtom.  Per atom A, the orbital centres AND g moving:
    //   OverlapWithGradient(g, gAtom, w)[A]       = Σ_i  w_i  ∂<i|g>/∂R_A                 (int1e_ipovlp; a KB projector's b_i)
    //   OperatorThreeCGradient(g, gAtom, D)[A]    = Σ_ij D_ij ∂<i|g|j>/∂R_A               (int3c1e_ip1; the local PP's short part)
    //   GaussianRepulsionGradient(gAtom, α, D)[A] = Σ_ij D_ij ∂(ij|e^{-α|r-R_gAtom|²})/∂R_A (int3c2e_ip1/ip2; its erf long part)
    // D symmetric.  CLIENT: Gaussian::EOrbital_PP_IBS's pullbacks; tests/M_PP_ClosedForm.C gates them against a central difference
    // of our engine's (MnD) closed-form matrices at moved atoms.
    std::vector<rvec3_t> OverlapWithGradient      (const Math::CartGaussian& g, size_t gAtom, const rvec_t& w) const;
    std::vector<rvec3_t> OperatorThreeCGradient   (const Math::CartGaussian& g, size_t gAtom, const rmat_t& D) const;
    std::vector<rvec3_t> GaussianRepulsionGradient(size_t gAtom, double alpha, const rmat_t& D) const;

    // --- the HF pieces of the force, CONTRACTED (lane B 2026-11-08).  For a symmetric density Da on THIS evaluator's functions (i, j) and
    // Db on \a other's (k, l), per atom A, all four centres moving (int2e_ip1, with the permutational symmetry for the other three):
    //   ERI4Gradient(other, Da, Db, false)[A] = Σ Da_ij Db_kl ∂(ij|kl)/∂R_A   (Coulomb)
    //   ERI4Gradient(other, Da, Db, true )[A] = Σ Da_ij Db_kl ∂(ik|jl)/∂R_A   (exchange)
    // CLIENT: Gaussian Orbital_ERI4_IBS's HF pullbacks; tests gate them against a central difference of our engine's (MnD) J and K.
    std::vector<rvec3_t> ERI4Gradient(const NR_Evaluator& other, const rmat_t& Da, const rmat_t& Db, bool exchange) const;

    // --- the LATTICE pieces (lane B 2026-11-10; GeometryOptimizationPlan §13.2, doc/Records/CellHalf_Design.md §5).  The LMultiplet table, and
    // one ORDERED LMultiplet pair with the KET LMultiplet translated by the lattice vector R, p over LMultiplet si's components and q over sj's, both in
    // LMultipletComponents order, in the delivered (unit self-overlap) normalization.  An ORACLE face: the GPW lattice
    // pullbacks are Enzyme over MnD (2026-11-13; the libcint ShellPairImageGradient they used until then is gone, the user's 2026-11-10
    // ruling that libcint and MnD are not entangled outside oracle tests).
    size_t                     NumLMultiplets() const;
    const std::vector<size_t>& LMultipletComponents(size_t s) const [[clang::lifetimebound]];   //!< the LMultiplet's global (PG-order) component indices, in libcint order
    size_t                     LMultipletAtom(size_t s) const;         //!< the site of the structure the LMultiplet sits on
    //! The VALUE beside it, <p|O|q(· − R)>: what the gradient differentiates.  CLIENT: the gate that libcint's lattice image integral is the
    //! energy engine's (MnD) one, image by image (tests/M_LatticePullback.C), so a force/energy mismatch is attributed to the right code.
    rmat_t                     LMultipletPairImageValue(int which, size_t si, size_t sj, const rvec3_t& R) const;

private:
    struct Imp;
    std::unique_ptr<Imp> itsImp;   // libcint LMultiplet descriptors + atom table (atm/bas/env built per call)

    GradientMatrices    BuildGradient(int which) const;                   // 0=ovlp 1=kin 2=nuc
};

} //namespace
