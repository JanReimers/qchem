// File: Calculation/WyckoffMap.C
//! \file Calculation/WyckoffMap.C
//! \brief qchem::WyckoffMap -- the level-1 SOLID coordinate map (doc/GeometryOptimizationPlan.md §1; OpenWork §2 "Geometry optimization:
//! imposed relaxation"): q are the FREE Wyckoff parameters of the atoms under the imposed space group, the cell held fixed.
//! \ingroup qchem
//
// qchem::WyckoffMap -- the level-1 SOLID coordinate map (doc/GeometryOptimizationPlan.md §1; OpenWork §2 "Geometry optimization:
// imposed relaxation"): q are the FREE Wyckoff parameters of the atoms under the imposed space group, the cell held fixed.
// qchem::CellWyckoffMap -- the same, plus the CELL's free strains (the cell half, doc/Records/CellHalf_Design.md §2): see its class.
//
// THE MAP.  Each orbit of the group (a Wyckoff set) has a representative atom a.  Its SITE GROUP S_a (the ops that fix it modulo the
// lattice) leaves a subspace of displacements fixed: the range of P_a = (1/|S_a|) Σ_{s∈S_a} C_s,
// with C = A W A⁻¹ the op's Cartesian linear part (orthogonal, so P_a is an orthogonal projector).  Its orthonormal basis u_1..u_k
// are the representative's free directions -- the Wyckoff letter's x, y, z, up to a rotation within the subspace.  A member b = g·a
// of the orbit then moves by C_g δR_a (the translation τ_g and the lattice vector that brought b home are fixed by the reference),
// so mode i of the orbit is the 3N vector
//     J[:, i]_b = C_{g_b} u_i / √m        (m = the orbit's multiplicity)
// and R(q) = R₀ + J (q − q₀).  The columns of J are ORTHONORMAL (C_g is orthogonal; orbits are disjoint), so q is an isometric
// coordinate of the symmetric subspace: steps, trust radii and gradient norms are Cartesian bohr and Ha/bohr, q = Jᵀ R, and the
// Hessian in q is Jᵀ H_R J.  dE/dq = −Jᵀ F is the forces' totally symmetric part: asymmetric force noise drops out, and R(q) is on
// the group for EVERY q to roundoff, by construction.
//
// Symmetry::SymmetricDisplacements makes J, and Symmetry::SymmetricStrains the free strains; this module adds the optimizer's part.
//
// THE FLOATING ORIGIN.  In a polar group a rigid translation along the polar axis is a free Wyckoff parameter of every orbit, and a
// zero mode of any periodic energy.  \c Dimension() counts it (it IS a free parameter); \c Project holds it fixed, so the optimizer
// steps in Dimension() minus the polar-axis count.
export module qchem.WyckoffMap;
import std.compat;
export import qchem.GeometryOptimizer;                     // CoordinateMap, PESGeometry
export import qchem.Symmetry.Lattice_3D.SpaceGroup;        // SpaceGroup, SymOp (the imposed group's {W|τ})
import qchem.Symmetry.SymmetryRelatedAtoms;                // the reference's atoms under the group
import qchem.Blaze;                                        // rmat_t

export namespace qchem
{

//! \brief THE SOLID MAP, level 1: q = the free Wyckoff parameters of the atoms under the imposed group; the cell is the reference's.
//!
//! The group is handed in as its DIRECT-frame operations \f$\{W|\tau\}\f$ (fractional, \f$f \to W f + \tau\f$): a plain space
//! group's \c Ops(), or a magnetic run's \c ShubnikovOps (the spin action \f$\sigma\f$ acts on field channels, never on positions,
//! so it is ignored here).  It must be the group the SESSION imposes: the factory that builds the session hands both the same ops.
class WyckoffMap : public virtual CoordinateMap
{
public:
    //! THROWS (broken invariants, no caller can act on them): the reference has no cell or no atoms; \a ops is empty or not a closed
    //! group; or the reference is not symmetric under \a ops to \a symTol (bohr) -- an op maps an atom onto no atom of its species.
    WyckoffMap(const PESGeometry& reference, const std::vector<Symmetry::SymOp>& ops, double symTol=1e-6);
    //! The same, from a detected \c SpaceGroup (its \c Ops()).
    WyckoffMap(const PESGeometry& reference, const Symmetry::Lattice_3D::SpaceGroup& group, double symTol=1e-6);

    size_t      Dimension() const override {return itsJ.columns();}   //!< the number of free Wyckoff parameters (floating origin included)
    rvec_t      Start() const override {return itsQ0;}                 //!< q₀ = Jᵀ R₀
    PESGeometry At(const rvec_t& q) const override;
    PESRequest  PointRequest() const override {return PESRequest{.forces=true};}
    rvec_t      Gradient(const rvec_t& q, const PESPoint& point) const override;
    //! Removes the floating-origin modes (rigid translations along a polar axis), which are free parameters but zero modes.
    rvec_t      Project(const rvec_t& q, const rvec_t& v) const override;
    rvec_t      ApplyModelHessian(const rvec_t&, const rvec_t& v, double atomCurvature) const override {return atomCurvature*v;}
    //! −Jᵀ F from the forces alone: the gradient \c Gradient returns, for a caller holding forces but no point (\c CellWyckoffMap).
    rvec_t      ForceGradient(const std::vector<rvec3_t>& forces) const;
    //! The forces' TOTALLY SYMMETRIC part, J Jᵀ F (an orthogonal projection: J's columns are orthonormal): what the map's gradient
    //! sees.  |F − SymmetricPart(F)| is the off-group part a gradient in q drops -- a FREE run's symmetry breaking (mesh noise or a
    //! real instability), reported beside the gradient so nothing is projected away silently (the deck's `gradient` action).
    std::vector<rvec3_t> SymmetricPart(const std::vector<rvec3_t>& forces) const;

    //! The largest |W f_a + τ − f_{g(a)}| (Cartesian, minimum image, bohr) over the ops and atoms at \a q: 0 on the group to roundoff.
    double Asymmetry(const rvec_t& q) const;
    //! The strains of the reference cell that keep the group (\c Symmetry::SymmetricStrains): \c CellWyckoffMap's cell coordinates.
    std::vector<rmat3_t> FreeStrains() const;
    size_t Orbits() const {return itsOrbitCount;}   //!< the number of Wyckoff sets (orbits of the group on the atoms)
    size_t HeldModes() const {return itsHeld.size();} //!< the floating-origin modes \c Project removes (0 unless the group is polar)

private:
    PESGeometry                     itsRef;
    Symmetry::SymmetryRelatedAtoms  itsAtoms;   //!< the reference's atoms under the group
    rmat_t                          itsJ;       //!< ∂R/∂q, 3N x D, orthonormal columns
    rvec_t                          itsQ0;
    std::vector<rvec_t>             itsHeld;    //!< orthonormal q-space floating-origin modes
    size_t                          itsOrbitCount=0;
};

//! The isotropic elastic model of a cell's curvature, for \c CellWyckoffMap's model Hessian.  A GUESS, stated: it only seeds the
//! quasi-Newton history (BFGS learns the real one), so its job is the right ORDER of magnitude, cell block against atom block.
struct ElasticModel
{
    static constexpr double kHartreePerBohr3InGPa = 29421.02648438959;   //!< 1 Ha/bohr³ in GPa (CODATA 2018)
    double bulkModulus = 100.0/kHartreePerBohr3InGPa;   //!< B, Ha/bohr³: 100 GPa, a typical oxide's (rutile TiO₂ ~210, Si ~98, NaF ~46)
    double poisson     = 0.25;                         //!< ν: λ = 3Bν/(1+ν), μ = 3B(1−2ν)/(2(1+ν)); 0.25 gives λ = μ = 0.6 B
};

//! \brief THE SOLID MAP WITH A CELL (level 1, the cell half; doc/Records/CellHalf_Design.md §2, ruled 2026-11-10): q = (the free
//! Wyckoff parameters, the cell's free strains).
//!
//! THE PARAMETERISATION.  F = 1 + ε is the deformation from the REFERENCE cell, A = F A_ref, and the atoms ride it:
//!     R(q) = F (R_ref + J (q_int − q_int₀)),
//! J the \c WyckoffMap's orthonormal Wyckoff modes at the reference metric.  The fractional coordinates depend on q_int alone, so at
//! fixed q_int a cell coordinate's gradient is the stress alone.  ε is SYMMETRIC (a rotation is not a coordinate) and
//! GROUP-INVARIANT, ε = (1/|G|) Σ_g C_g ε C_gᵀ with C_g the ops' Cartesian linear parts: then F commutes with every C_g, so the
//! strained crystal keeps every op (in fractional coordinates the ops do not change).  No Bravais table: the invariant subspace IS the
//! lattice type -- cubic 1, tetragonal and hexagonal 2, orthorhombic 3, monoclinic 4, triclinic 6.  E_k is its Frobenius-orthonormal
//! basis and ε = Σ_k e_k E_k.
//!
//! UNITS (ruling 3): every coordinate is in bohr.  q_cell,k = L e_k with L = Ω_ref^{1/3}, so a cell step reads like an atom step.  The
//! gradients, from ∂E/∂F = Ω σ F^{−T} (fractional coordinates held; σ the point's stress, \c PESPoint::stress):
//!     g_int     = −Jᵀ Fᵀ F_atoms,
//!     g_cell,k  = (Ω/L) tr(F^{−1} σ E_k),
//! both Ha/bohr.  (The design note's tr(σ F^{−T} E_k) differs off the commuting cases; this is the contraction of ∂E/∂F with
//! ∂F/∂q_k = E_k / L, and its FD gate is the triclinic case.)
//!
//! THE MODEL HESSIAN (ruling 3): the atom block is the client's curvature; the cell block is the isotropic elastic energy
//! ½ Ω_ref [λ (tr ε)² + 2 μ ε:ε], in q: (Ω_ref / L²) [λ t tᵀ + 2 μ 1], t_k = tr E_k; no atom-cell coupling.
//!
//! The floating origin is held as \c WyckoffMap holds it (a polar axis is invariant under every C_g, so F keeps it one).
class CellWyckoffMap : public virtual CoordinateMap
{
public:
    //! THROWS as \c WyckoffMap does.
    CellWyckoffMap(const PESGeometry& reference, const std::vector<Symmetry::SymOp>& ops, const ElasticModel& model={}, double symTol=1e-6);
    CellWyckoffMap(const PESGeometry& reference, const Symmetry::Lattice_3D::SpaceGroup& group, const ElasticModel& model={}, double symTol=1e-6);

    size_t      Dimension() const override {return InternalDimension()+CellDimension();}
    rvec_t      Start() const override;
    PESGeometry At(const rvec_t& q) const override;
    PESRequest  PointRequest() const override {return PESRequest{.forces=true, .stress=true};}
    rvec_t      Gradient(const rvec_t& q, const PESPoint& point) const override;
    rvec_t      Project(const rvec_t& q, const rvec_t& v) const override;
    rvec_t      ApplyModelHessian(const rvec_t& q, const rvec_t& v, double atomCurvature) const override;

    size_t   InternalDimension() const {return itsInternal.Dimension();}   //!< the free Wyckoff parameters (q's first block)
    size_t   CellDimension() const {return itsE.size();}                   //!< the free strains (q's last block): 1..6
    size_t   HeldModes() const {return itsInternal.HeldModes();}
    //! The strain ε (dimensionless, symmetric) that \a q stands for.
    rmat3_t Strain(const rvec_t& q) const;
    //! The free strain directions E_k (Frobenius-orthonormal, symmetric, group-invariant).
    const std::vector<rmat3_t>& StrainBasis() const [[clang::lifetimebound]] {return itsE;}
    //! The stress's GROUP-INVARIANT part, Σ_k ⟨σ, E_k⟩ E_k (the E_k are a Frobenius-orthonormal basis of the invariant symmetric
    //! matrices): what the cell gradient sees, as \c WyckoffMap::SymmetricPart is for the forces.
    rmat3_t SymmetricStressPart(const rmat3_t& sigma) const;
    const WyckoffMap& Internal() const [[clang::lifetimebound]] {return itsInternal;}   //!< the atoms' map (its \c SymmetricPart)

private:
    WyckoffMap            itsInternal;
    rmat3_t              itsAref;
    std::vector<rmat3_t> itsE;
    double                itsL;
    double                itsOmegaRef;
    ElasticModel          itsModel;
};

} // namespace qchem
