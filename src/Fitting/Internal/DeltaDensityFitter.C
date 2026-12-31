// File: Fitting/Internal/DeltaDensityFitter.C  A density fit on a δ fit basis: the projection is the fit, the operator finds v.
//! \file Fitting/Internal/DeltaDensityFitter.C
//! \brief A density fit on a δ fit basis: the projection is the fit, the operator finds v.
//! \ingroup qcFitting
//
// The density-side sibling of DeltaScalarFitter, on the same δ fit basis and the same forward/adjoint pair:
//     forward    rho(r_g)                          -- the density contracts its own D, per block, as it does for a Gaussian fit
//     potential  v(r_g) = op(w_g rho(r_g))         -- the BASIS's Coulomb integrals (PointCoulombIntegrals, V-ONE-OF-N 3b-ii)
//     adjoint    V_ij = sum_g c_g (ij|δ_g)         -- c_g = w_g v(r_g); the δ basis's exact projection integrals, contracted
//
// NAMING (user ruling 2026-11-24): this is the Hartree FIT with a δ fit basis ("δ-fit Hartree"), never "grid Hartree".  A fit basis is
// named as a fit basis whatever its functions are; "mesh" and "grid" are kept for quadrature.  The XC mesh only SUPPLIES the δ points
// (and their weights, carried inside c_g); (ij|δ_g) are analytic projection integrals that get summed, not a quadrature.
//
// ENERGY IS FIRST ORDER (user ruling 2026-11-06).  Tr(DV) = sum_g w_g rho_g v_g = <rho~|rho~> here, so the energy is the plain
// 1/2 <rho~|rho~>; Dunlap's 2 EeeFit - EeeFitFit is second-order only where the cross term is exact, which needs a real rho~ with a
// solved potential.  The operator answers (HartreeEnergy), so the multipole operator keeps its two legs and Vee_DFT never asks which it got.
//
// THE FIXED-D FORCE (lane S 2026-11-23; design note lane-s-DeltaHartree-force-design.md).  E_H = ½ qᵀ K q with q_g = w_g ρ_D(r_g):
//     dE_H/dR = Σ_g v̄_g dq_g + ½ qᵀ dK q,   v̄ = ½(K + Kᵀ) q,   dq_g = ρ_g dw_g + w_g dρ_D(r_g)   (the points ride their owners)
// in three legs: (1) the weights, Σ_g v_g ρ_g dw_g, the mesh's weight response (lane B's piece A); (2) ρ at the points, Σ_g w_g v_g dρ_g,
// per block, the block's point-set pullback (lane B's piece B) -- MakeRepulsionPullback; (3) the operator, ½ qᵀ dK q, its cross-site
// reads moving (CoulombOperator::MakeSelfRepulsionPullback).  (1) + (3) are the fit side, MakeHartreePullback, taken once.
// Legs 1-2 read v̄, and so does the Fock: the δ operator answers the symmetrized ½(K + Kᵀ) itself (user ruling 2026-11-23; why, and the
// measurement that forced it, at RadialPoissonCoulomb), so v = Kq IS v̄ here and H = ∂E_H/∂D exactly.  Not on the multipole operator,
// whose two-leg energy has no force yet and whose H is not ∂E_H/∂D (measured at qcMesh::MultipoleCoulomb).
//
// NO CHARGE CONSTRAINT (user ruling 2026-11-06).  Dunlap's shift is a Coulomb-metric object, and a uniform rescale was declined
// for now: the mesh's charge error is reported instead (Vee_DFT, as a diagnostic).  So Integral() is the mesh's charge, not N.
//
// The bodies are in Internal/Imp/DeltaDensityFitter.C.
export module qchem.Fitting.Internal.DeltaDensityFitter;
import std.compat;
export import qchem.Fitting.CoulombOperator;
import qchem.BasisSet.PointCoulombIntegrals;   // the basis answers its Coulomb integrals (the face alone: not the concrete family, which drags BasisCache)
import qchem.Fitting.Types;           // robs_t
import qchem.Fitting.FitOperations;   // OrthogonalFit: a matrix-free seed samples itself
import qchem.BasisSet.Orbital_DFT_IBS;
import qchem.Mesh;                        // the δ basis's point set: owners, weights, the weight response
import qchem.BasisSet.Fit_Types;          // FitQuadrature: that point set, and on the representatives its folded parent
import qchem.Structure;                   // the force's atoms
import qchem.Blaze;
import qchem.Parallel;                // LazyLock -- the per-block cache's guard
import qchem.SlotMap;                 // InstanceSlotMap
import qchem.BasisSet.IrrepFold;      // FoldPlan: the SALC blocks of one raw basis walk it once (D-IRREPFOLD-SALC)

export namespace qchem::Fitting
{

class DeltaDensityFitter
    : public virtual FirstOrderDensityFit<double>
{
public:
    typedef std::shared_ptr<const BasisSet::rFIT_SF_Ortho> fbs_t;   //!< a diagonal metric, by type (R1.0)
    //! The constructor DEMANDS the basis's Coulomb-integral face \a coulomb (the same object as \a fbs, gathered by the factory): the
    //! physics belongs to the basis (ruling (f)), and this fitter only asks it.
    //! And it demands the δ basis's own quadrature \a quad (gathered by the factory too): the force reads its owners and its weight
    //! response, which the basis keeps private.
    //!
    //! ON THE REPRESENTATIVES OF A FOLDED MESH (lane H 2026-11-24, OpenWork §3).  The basis is then one δ per orbit at the orbit's weight
    //! \f$W_o=|o|w_o\f$, and its operator scatters over the orbits (\c qcMesh::MakeCoulombOnRepresentatives), so the energy, the fit and the Fock are
    //! the full mesh's exactly and nothing here changes.  Only the force does: legs 1 and 2 are the representatives' contributions taken
    //! at \f$W_o\f$, \f$\tilde g=\sum_o|o|c(r_o)\f$, and the full mesh's gradient is their A1 projection \f$P\tilde g\f$ through the parent's
    //! related atoms (as the XC route's, \c DensitySampler_Singles.C); leg 1 contracts the PARENT's weight response.
    //! \a folds: which orbital blocks fold together (the SALC blocks of one raw basis, D-IRREPFOLD-SALC), from the factory that knows them.
    //! \a tables: the orbital basis set's \f$\langle ij|\delta_g\rangle\f$ against \a fbs (\c BasisSet_DFT::Overlap3C), which my views borrow.
    DeltaDensityFitter(fbs_t fbs, BasisSet::BlockedPairProjection<double> tables, const BasisSet::PointCoulombIntegrals& coulomb, const BasisSet::FitQuadrature& quad, BasisSet::FoldPlan folds={});

    double HartreeEnergy() const override;
    //! \copydoc FirstOrderDensityFit<double>::DoFit -- on a δ basis the projections ARE the fit (values at the points).
    void DoFit(const Projections& rho) override;
    //! \copydoc FirstOrderDensityFit<double>::Repulsion
    hmat_t<double> Repulsion(const BasisSet::Orbital_1E_IBS<double>& orb) const override;
    //! \copydoc FirstOrderDensityFit<double>::FitResponse
    //! Linear in D, so δρ's projections go through the same steps as \c DoFit's and \c Repulsion's (lane A 2026-12-19).
    bool CanFitResponse() const override {return true;}
    std::unique_ptr<const DensityResponseFit> FitResponse(const Projections& dp) const override;
    //! Leg 2 of the force for one block: \f$\sum_g w_gv_g\,\partial\rho_D(r_g)\f$, the block's functions moving and the points riding their
    //! owners, the weights held (the block's own \c Adjoint with \f$c_g=w_gv_g\f$).
    bool CanPullbackRepulsion(const BasisSet::Orbital_1E_IBS<double>& orb) const override;
    Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeRepulsionPullback(const BasisSet::Orbital_1E_IBS<double>& orb, const hmat_t<double>& D,
                                                             const Structure* st) const override;
    //! \brief Leg 2 for the WHOLE density (D-IRREPFOLD-SALC): the blocks MY fold plan names with one fold domain (the SALC blocks of one raw
    //! basis, both spins: the Hartree field is spin-free) go through their lead's \c IrrepFoldAdjoint::AdjointFolded, ONE raw walk for the
    //! group; the rest go alone.  Linear in D, so it is the per-block sum.
    Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeRepulsionPullbackBlocks(const std::vector<const BasisSet::Orbital_1E_IBS<double>*>& blocks,
                                                                   const std::vector<const hmat_t<double>*>& Ds, const Structure* st) const override;
    //! Legs 1 and 3, the fit side: \f$\sum_gv_g\rho_g\,\partial w_g+\tfrac12q^T\partial Kq\f$.
    bool CanPullbackHartree() const override {return ForceGap().empty();}
    Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeHartreePullback(const Structure* st) const override;
    double Integral() const override;
    //! \copydoc FirstOrderDensityFit<double>::LTail
    std::optional<double> LTail() const override {return itsLTail;}
    // PairProjector<double>
    const qcMesh::MatrixForward<double>& Forward(const BasisSet::Orbital_1E_IBS<double>& orb) const override {return Integrator(orb);}
    size_t NumCoefficients() const override {return itsW->size();}
    //! A field's projection on the δ basis: its values at the points (\c OrthogonalFit), the axis \c Forward uses.
    Projections ProjectField(const DifferentiableFunction<double>& f) const override {return Projections(OrthogonalFit(*itsFitBasis,f));}

private:
    class Response;   //!< \c FitResponse's answer, read through my per-block integrators
    //! Why this fit gives no fixed-D force, or "" when it does.
    std::string ForceGap() const;
    //! \c ForceGap, plus a fit to differentiate and the structure's atoms being the mesh's sites.
    std::string AtomsGap(const Structure* st) const;
    //! The A1 projection of a gradient taken on the representatives (\f$P\tilde g\f$); the identity on an unfolded mesh.
    void ProjectOntoA1(rvec3vec_t& g) const {if (itsQuad.IsRepresentatives()) itsQuad.Parent()->SymmetrizeSiteVectors(g);}
    //! Leg 2's field at the points, \f$c_g=w_gv_g\f$ (one for every block: the Hartree potential).
    rvec_t LegTwoField() const;
    //! Leg 2 from a point-set pullback at \c LegTwoField: each point rides its owner, then the A1 projection.
    rvec3vec_t FinishLegTwo(const BasisSet::CentreAdjoint<double>::Result& p) const;
    rvec_t Projection() const {return (*itsW)*itsC;}   // <f_a|rho>.  Blaze: element-wise for two column vectors
    //! The forward+adjoint pair for one orbital block, off the orbital set's table.  Locked for the same reason
    //! DeltaScalarFitter::Integrator is: a parallel Fock pass's blocks share this fitter.
    const ScreenedMatrixIntegrator<double>& Integrator(const BasisSet::Orbital_1E_IBS<double>& orb) const;

    mutable InstanceSlotMap<ScreenedMatrixIntegrator<double>> itsInt;   //!< per block, by the block's instance
    qchem::LazyLock itsCacheLock;
    fbs_t  itsFitBasis;                             //!< co-owned: its metric and its Coulomb integrals
    BasisSet::BlockedPairProjection<double> itsTables;   //!< the orbital set's 3-centre overlaps with it, which the integrators borrow
    const BasisSet::PointCoulombIntegrals* itsCoulomb;   //!< the basis's own Coulomb integrals (a face of itsFitBasis, co-owned there)
    BasisSet::FitQuadrature itsQuad;   //!< the δ basis's points (the force's owners and weight response), or the representatives of a fold
    std::shared_ptr<const qcMesh::Mesh> itsMesh;   //!< \c itsQuad's mesh
    BasisSet::FoldPlan itsFoldPlan;   //!< which orbital blocks fold together (from the factory); empty = every block alone
    std::shared_ptr<const rvec_t> itsW;   //!< \f$\langle f_a|f_a\rangle\f$: the mesh weights on a \f$\delta\f$ basis (shared with the views)
    rvec_t itsC;   //!< the fit: on a \f$\delta\f$ basis, the density's values at the points
    std::optional<double> itsLTail;   //!< the operator's, at the last DoFit
    rvec_t itsV;   //!< the potential's coefficients; empty until the first DoFit
};

} //namespace
