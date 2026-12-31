// File: Mesh/FoldedMesh.C  A quadrature mesh TOGETHER WITH the orbit partition it is invariant under.
//! \file Mesh/FoldedMesh.C
//! \brief A quadrature mesh TOGETHER WITH the orbit partition it is invariant under.
//! \ingroup qcMesh
//
// ★ WHY THIS IS ONE TYPE AND NOT TWO THINGS PASSED SIDE BY SIDE (user, 2026-09-08).
//
// The pointwise star-average -- replace every value by its orbit mean -- is an EXACT PROJECTOR **only
// because the mesh is invariant under the ops the fold was built from** (doc/SymmetryUpgradePlan.md §6a
// W1).  That is a joint property of a mesh AND a fold, and until now nothing expressed it: the two
// travelled side by side in `BasisSet::FitQuadrature` -- declared in a FITTING header, which is neither
// mesh nor symmetry business -- and the consumer wired one to the other by hand, asserting sizes at the
// point of use.  A caller could hand over a fold built for a different mesh and find out at the first
// out-of-range index, or not at all.
//
// Here the pairing is a CLASS INVARIANT, checked once at construction, and the star-average is a member
// rather than something every consumer re-writes.  It is the same move as keeping an integrator's forward
// and adjoint in one object: when two things are only correct together, make them one thing.
//
// THE FOLD ITSELF IS qcSymmetry's (user 2026-12-30: "Yes to both"): Symmetry::SymmetryRelatedPoints sorts the points and averages over them, and this class pairs one with the
// mesh its points came from.  That is why qcMesh links qcSymmetry; qcSymmetry imports nothing from qcMesh.
export module qchem.Mesh.Folded;
import std.compat;
export import qchem.Mesh;                       // qcMesh::Mesh
export import qchem.Symmetry.StructureSymmetry;   // SymmetryRelatedPoints (the fold), SymmetryRelatedAtoms (the atoms of the site blocks)

export namespace qchem::qcMesh
{

//! \brief A quadrature mesh plus the orbit partition it is invariant under -- and, on a MAGNETICALLY
//! imposed run, the Shubnikov spin tags that go with it.
//!
//! DEFAULT-CONSTRUCTED = A FREE RUN: no mesh, no fold, and every symmetrisation below is an exact no-op.
//! That is the common case and it must stay silent -- no consumer should have to ask "was symmetry
//! imposed?" before calling.
class FoldedMesh
{
public:
    FoldedMesh() = default;

    //! \brief The checked constructor -- THE reason this type exists.
    //!
    //! \a points must have been made from \a mesh's points, in their order; null = a free run.  THROWS when their numbers differ: a fold built for a different mesh gives
    //! silently wrong averages, and an assert is compiled out under NDEBUG, which is exactly where production runs live.
    //!
    //! \a atoms, when supplied, are THE ATOMS the mesh's site blocks belong to, one block per atom in the same order, under the operations that \a points were made with.  A
    //! per-orbit consumer's GEOMETRY GRADIENT needs them (\c SymmetrizeSiteVectors).
    FoldedMesh(std::shared_ptr<const Mesh> mesh, std::shared_ptr<const Symmetry::SymmetryRelatedPoints> points,
               std::shared_ptr<const Symmetry::SymmetryRelatedAtoms> atoms={});

    //! The mesh.  Null on a default-constructed (free-run) bundle -- ask before dereferencing.
    const std::shared_ptr<const Mesh>& GetMesh() const [[clang::lifetimebound]] {return itsMesh;}
    //! \brief WHAT THIS QUADRATURE IS FOR, as a report names it ("XC mesh" unless its builder says otherwise; lane G 2026-12-03: the radial
    //! atom's Hartree route filed its own 200-point mesh's fold as "XC mesh" beside the real XC mesh's).  The BUILDER names it -- it is the
    //! one that knows which mesh it built -- and a fit over it announces its fold under this name.  A copy carries it.
    const std::string& Role() const [[clang::lifetimebound]] {return itsRole;}
    //! A copy of this quadrature under the role \a role (the builder's naming; value semantics, nothing shared changes).
    FoldedMesh WithRole(std::string role) const {FoldedMesh m(*this); m.itsRole=std::move(role); return m;}
    bool   HasFold  () const {return bool(itsPoints);}   //!< is a partition present at all?
    bool   IsMagnetic() const {return itsPoints && itsPoints->FlipsSpin();}   //!< does an operation flip the spin?
    size_t size     () const {return itsMesh ? itsMesh->size() : 0;}     //!< mesh points
    //! Orbits under the fold -- \c size() when there is no fold, since then every point is its own star.
    //! Reported as the FOLD FACTOR's denominator, so the no-fold answer has to be the honest one.
    size_t NumOrbits() const {return itsPoints ? itsPoints->NumSets() : size();}
    //! How many operations a magnetic fold has (0 = not magnetically imposed).  Reporting only.
    size_t NumSpinOps() const {return IsMagnetic() ? itsPoints->NumOps() : 0;}

    //! \brief STAR-AVERAGE a per-point field in place: the exact orbit projector on an invariant mesh.
    //! No fold => exact no-op, so no caller asks whether symmetry was imposed.  REAL-space, so it
    //! PRESERVES \f$\rho\ge0\f$.
    void Symmetrize(rvec_t& f) const;

    //! \brief The MAGNETIC sibling: project the \f$(\rho,m)\f$ PAIR, which is what diagonalises \f$\sigma\f$
    //! -- \f$\rho\f$ EVEN under the orbit mean, \f$m\f$ ODD under the \f$\chi\f$-signed one, with the
    //! flip-fixed entries of \f$m\f$ zeroed first (Shubnikov S3, doc/SymmetryUpgradePlan.md §7).
    //! No operation flips the spin => grey/free semantics => each channel averaged independently.
    void SymmetrizeSpin(rvec_t& rho, rvec_t& m) const;

    //! \name THE VECTOR STAR AVERAGE: the density GRADIENT under an imposed fold (the periodic GGA)
    //! \c SymmetryRelatedPoints::AverageGradients has the formula.
    //!@{
    //! Can this fold average vectors?  Always: a fold knows its operations' rotations, and a free run has nothing to average.
    bool CanSymmetrizeVectors() const {return true;}
    //! \brief Project the channel gradients \f$(\nabla\rho_\uparrow,\nabla\rho_\downarrow)\f$ in place, with the decision \c SymmetrizeSpin makes for
    //! the scalars: MAGNETIC (\f$\nabla\rho\f$ even, \f$\nabla m\f$ odd), GREY (each channel averaged), FREE (a no-op).
    void SymmetrizeGradSpin(rvec3vec_t& gUp, rvec3vec_t& gDn) const;
    //! \brief HEALTH, not a projection: how far a pair of per-point vector fields that the theory says is ALREADY covariant (the GGA
    //! adjoint \f$\mathbf w_\sigma\f$ built from an invariant \f$(\rho,\nabla\rho)\f$) sits from its own projection,
    //! \f$\max|Q\mathbf w-\mathbf w|/\max|\mathbf w|\f$.  The Fock build never applies \f$Q\f$ to \f$\mathbf w\f$ (\f$Q\f$ is self-adjoint on an
    //! invariant mesh with orbit-uniform weights, so \f$Q^\top\mathbf w=\mathbf w\f$); this audits that precondition.  0 on a free run.
    double VectorGroupResidual(const rvec3vec_t& wUp, const rvec3vec_t& wDn) const;
    //!@}

    //! Is mesh point \a g fixed by some operation that flips the spin?  \f$m\f$ must vanish there exactly.
    bool   IsFlipFixed(size_t g) const {return itsPoints && itsPoints->IsFixedByAFlip(g);}

    //! \name THE PER-ORBIT CONSUMER'S VIEW (OpenWork §3, the cost lever V-FOLD-NEUTRAL did not buy; lane H 2026-11-24)
    //! On an invariant mesh, for an integrand \f$f\f$ that is itself INVARIANT under the fold's group,
    //! \f$\sum_g w_g f(r_g)=\sum_o W_o\,f(r_o)\f$ exactly, with \f$W_o=\sum_{g\in o}w_g\f$ the orbit's summed weight and \f$r_o\f$ its
    //! representative.  So such a consumer can sample on one point per orbit.  ⚠ ONLY for an invariant integrand: a single
    //! non-invariant function (one Gaussian fit function on a non-axis site, a site multipole) integrates WRONG on this view, with no
    //! error -- the consumer, not this type, must know its integrand is invariant (an orbital-pair product of one 1-D real irrep is).
    //!@{
    //! \brief The representatives as a mesh: one point per orbit, in increasing raw index (so site-contiguous, with the site blocks
    //! of the full mesh restricted to their representatives -- a site may own none), weight \f$W_o\f$, owner offsets and the
    //! builder's Forces stamp carried.  NO weight response: a representative's weight derivative is not the orbit sum's (step 3).
    //! THROWS when there is no fold (a free run has no orbits to represent).
    Mesh MakeRepresentativeMesh() const;
    //! \brief Copy one value per representative (in \c MakeRepresentativeMesh order) out to every member of its orbit: the full-mesh
    //! samples of an INVARIANT field, exactly.  With no fold, the identity.
    rvec_t CopyOut(const rvec_t& repValues) const;
    //! The full-mesh index of each representative, in \c MakeRepresentativeMesh order.  Empty with no fold.
    const std::vector<size_t>& RepresentativeIndices() const [[clang::lifetimebound]];
    //! For every mesh point, the full-mesh index of its representative.  With no fold every point represents itself.
    std::vector<size_t> RepresentativeOfEach() const;
    //! \brief The REPRESENTATIVES AS A QUADRATURE: \c MakeRepresentativeMesh with no fold (nothing is left to star-average), holding
    //! THIS folded mesh as its \c Parent -- what a geometry derivative on it needs (the full mesh's weight response, the related atoms).
    FoldedMesh MakeRepresentatives() const;
    //! Is this the representatives of a folded mesh (\c MakeRepresentatives)?
    bool IsRepresentatives() const {return bool(itsParent);}
    //! The folded mesh these are the representatives of; null unless \c IsRepresentatives().
    const FoldedMesh* Parent() const {return itsParent.get();}
    //! \brief One value per representative scattered onto the FULL mesh at the orbit's multiplicity: \f$|o|\,f_o\f$ at the
    //! representative's index, 0 at the other members.  A weight response contracted with it is \f$\tilde g=\sum_o|o|\,f_o\,\partial w_{r_o}\f$,
    //! which \c SymmetrizeSiteVectors turns into the full mesh's gradient (see there).  THROWS without a fold or on a size mismatch.
    rvec_t ScatterToRepresentatives(const rvec_t& repValues) const;
    //!@}

    //! \brief The atoms of the site blocks under the fold's ops, or null when the builder supplied none.
    const Symmetry::SymmetryRelatedAtoms* RelatedAtoms() const [[clang::lifetimebound]] {return itsAtoms.get();}
    //! \brief The GROUP AVERAGE of one 3-vector per site: \f$g_A\leftarrow\tfrac1{|H|}\sum_k W_k^\top g_{\sigma_k(A)}\f$ -- the totally
    //! symmetric projection \f$P\f$, under which the gradient of an invariant energy at a symmetric geometry is fixed.  It is also how a
    //! per-orbit consumer gets that gradient: a member's contribution is the representative's carried by the edge op,
    //! \f$\sum_{g\in o}c(r_g)=\tfrac{|o|}{|H|}\sum_k T_k\,c(r_o)\f$, so \f$g=P\,\tilde g\f$ with \f$\tilde g=\sum_o|o|\,c(r_o)\f$ -- the
    //! representatives' contributions taken at the orbit weight \f$W_o\f$.  THROWS without \c RelatedAtoms(), or on a size mismatch.
    void SymmetrizeSiteVectors(rvec3vec_t& g) const;
    //! \brief The same for a 3x3 tensor (the virial): \f$V\leftarrow\tfrac1{|H|}\sum_k W_k V W_k^\top\f$.  A member's contribution is the
    //! representative's rotated, \f$t(Rr)=W\,t(r)\,W^\top\f$, so the full sum is this projection of \f$\sum_o|o|\,t(r_o)\f$.
    void SymmetrizeTensor(rmat3_t& V) const;

private:
    std::shared_ptr<const Mesh> itsMesh;
    std::string                 itsRole="XC mesh";   //!< what it is for, as a report names it (\c Role)
    std::shared_ptr<const Symmetry::SymmetryRelatedPoints> itsPoints;   //!< its points, sorted (null = no star-averaging)
    std::shared_ptr<const Symmetry::SymmetryRelatedAtoms>  itsAtoms;    //!< null = none supplied
    std::shared_ptr<const FoldedMesh> itsParent;   //!< the folded mesh these are the representatives of (null otherwise)
};

} // namespace
