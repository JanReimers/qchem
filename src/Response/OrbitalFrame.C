// File: Response/OrbitalFrame.C  The AO <-> MO bridge of a linear response (doc/LinearResponsePlan.md §3c).
//
// WHY A SEPARATE OBJECT FROM THE REFERENCE.  The Reference is R0 in the ORBITAL basis -- scalar-agnostic
// (complex throughout), validated in R0, and it never needed a coefficient.  The response KERNEL speaks the
// AO basis of the Hamiltonian's terms, which is T-typed (real for a molecule, complex for a general k-point).
// This frame is the one place that holds each block's coefficients C and basis, and it answers the two
// OPERATIONS that cross the boundary (the IrrepCD preference: no GetC()):
//   ToAO: δD in the MO basis  ->  a TransitionDensity the kernel can consume,  δD_AO = C δD_MO C^†
//   ToMO: a TransitionFock    ->  δF in the MO basis R0 consumes,             δF_MO = C^† δF_AO C
// It is built block-aligned with its Reference (same order, same orbital counts -- checked).
//
// At q = 0 every block is its own partner, so δD_AO is square, and Hermitian for a Hermitian perturbation.  On a
// REAL block (T = double) the MO δD must be real: its imaginary part is checked, not dropped silently (the
// real-TRIM rule, doc/RealComplexPlan.md).  At q != 0 (R3) a ket block k pairs with its bra k+q, and
// δD_AO = w C_{k+q} δD_MO C_k^† is bra x ket and NOT Hermitian -- complex blocks only (ruling Q8).
export module qchem.Response.OrbitalFrame;
import std.compat;
export import qchem.Response.Reference;
export import qchem.ChargeDensity.TransitionDensity;
export import qchem.Hamiltonian.TransitionFock;

export namespace qchem::Response
{

//! One block of the frame: the block's irrep, its AO basis and its orbital coefficients (AO x orbital).
template <class T> struct FrameBlock
{
    Irrep                            irrep;
    const ChargeDensity::tobs_t<T>*  bs=nullptr;
    mat_t<T>                         C;
    ReadOnly<hmat_t<T>>              S;   //!< the block's overlap, a share of the run's one cached S (handed on to each pair's ketS)
};

template <class T> class OrbitalFrame
{
public:
    //! THROWS unless \a blocks line up with \a ref's (irrep order and orbital count per block).
    OrbitalFrame(const Reference& ref, std::vector<FrameBlock<T>> blocks);
    //! δD (MO basis, on \a rule's pairs) -> the AO transition density, \f$w_k C_{\rm bra}\delta D C_{\rm ket}^\dagger\f$.
    //! THROWS if a self-paired block's δD is not Hermitian, a real block receives a complex δD, or a real block is
    //! paired with another (q != 0 needs the response planned at setup).
    std::unique_ptr<ChargeDensity::TransitionDensity<T>> ToAO(const BlockPairs& dD,
                                                              std::shared_ptr<const Symmetry::SelectionRule> rule) const;
    //! δF (AO basis) -> MO block pairs on \a rule's pairs: \f$C_{\rm bra}^\dagger\,\delta F\,C_{\rm ket}\f$.
    BlockPairs ToMO(const Hamiltonian::TransitionFock<T>& dF, const Symmetry::SelectionRule& rule) const;
    //! The same on the ket blocks \a kets only (a little-group reduction's representatives, doc/KAxisPlan.md P5); every other
    //! entry is 0 x 0.  \a dF need answer only those pairs.
    BlockPairs ToMO(const Hamiltonian::TransitionFock<T>& dF, const Symmetry::SelectionRule& rule, const std::vector<size_t>& kets) const;
    size_t NumBlocks() const {return itsBlocks.size();}
private:
    const Reference&             itsRef;
    std::vector<FrameBlock<T>>   itsBlocks;
};

} // namespace
