// File: Symmetry/SelectionRule.C  Which symmetry block a perturbation couples to which
// (doc/LinearResponsePlan.md §3 row S1, §3c).
//
// A first-order perturbation of symmetry Γ_pert couples a ket block of symmetry Γ_ket only to the bra blocks
// in Γ_pert ⊗ Γ_ket.  That ONE rule covers every pairing linear response needs, so no perturbation invents
// its own:
//   * a lattice wave vector q couples k to k+q (q is the perturbation's irrep of the translation group) --
//     the concrete is Lattice_3D::MeshShift;
//   * a totally symmetric perturbation, or q = 0, couples every block to ITSELF -- Invariant, below;
//   * a molecular dipole in C2v couples A1 to B1 (a point-group product table: a later concrete);
//   * a spin flip is ΔM_s = ±1 (the SOC increment).
// Spin is NOT decided here (yet): the response Reference pairs same-spin blocks.
module;
//! \brief qchem.Symmetry.SelectionRule: which blocks a perturbation couples.
//! \ingroup qcSymmetry
//!
//! A perturbation of symmetry \f$\Gamma\f$ couples the block \f$\Gamma'\f$ only to the blocks in \f$\Gamma\otimes\Gamma'\f$.  A wave vector \f$q\f$ takes \f$k\f$ to \f$k+q\f$
//! (\c Lattice_3D::MeshShift); a perturbation with the full symmetry couples each block to itself (\c Invariant).  Spin is not decided here.
//!
//! \anchor SymmetrySelectionRule_usage
//! \par Usage
//! \include Symmetry/examples/SelectionRule.C
export module qchem.Symmetry.SelectionRule;
export import qchem.Symmetry;

export namespace qchem::Symmetry
{

//! \brief A perturbation's symmetry, as the one question its users ask.
class SelectionRule
{
public:
    virtual ~SelectionRule() = default;
    virtual bool Couples(const Symmetry& bra, const Symmetry& ket) const = 0;   //!< Does the perturbation lead from the block \a ket to the block \a bra?
};

//! \brief A perturbation with the full symmetry, or a uniform one in a crystal: each block couples to itself only.
class Invariant : public virtual SelectionRule
{
public:
    virtual bool Couples(const Symmetry& bra, const Symmetry& ket) const override
    {return Compare(bra,ket)==0;}
};

//! \brief The second face of a selection rule that has a wave vector: which one.
//!
//! A periodic density change needs the number, because its Fourier components sit at \f$G+q\f$.  A rule without this face acts at \f$q=0\f$.
class WaveVectorShift
{
public:
    virtual ~WaveVectorShift() = default;
    //! \f$q\f$ in fractional reciprocal coordinates, each in [0, 1): one value for every pair of blocks that the rule couples.
    virtual rvec3_t q() const = 0;
};

} // namespace
