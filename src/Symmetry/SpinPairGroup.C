// File: Symmetry/SpinPairGroup.C  The group a run averages the density matrices of its two spins over.
//
// It is to the pair of matrices what StarGroup is to a field: it keeps the operations and does the averaging, so no list of operations travels.  The matrices know nothing of
// symmetry; the functions they are over do (Representation).
//! \brief qchem.Symmetry.SpinPairGroup: averages the density matrices of the two spins over a group whose operations may flip the spin.
//! \ingroup qcSymmetry
//!
//! In an antiferromagnet the density of one spin does not have the full symmetry: some operations take it to the density of the other.  Only the two together can be held to the
//! group.
//!
//! \anchor SymmetrySpinPairGroup_usage
//! \par Usage
//! \include Symmetry/examples/SpinPairGroup.C
export module qchem.Symmetry.SpinPairGroup;
import std.compat;
export import qchem.Symmetry.Representation;

export namespace qchem::Symmetry
{

//! \brief A group that averages the density matrices of the two spins.
//!
//! \c StructureSymmetry::MakeSpinPairGroup makes one from a structure's group.
class SpinPairGroup
{
public:
    //! \brief \a ops must be a group, and each must take the functions that the matrices are over into each other.
    explicit SpinPairGroup(std::vector<SymOp> ops);

    size_t size() const {return itsOps.size();}   //!< The number of operations.

    //! \brief Replaces the density matrices of one block by their mean over the group, in place:
    //! \f$D_s \leftarrow |G|^{-1}\sum_g M_g D_{g(s)} M_g^\dagger\f$, where an operation that flips the spin reads the other matrix.
    //!
    //! Everything computed from the two matrices then has the symmetry too.  Throws \c std::invalid_argument when the matrices differ in size.
    void Average(const Representation<double>& functions, hmat_t<double>& Dup, hmat_t<double>& Ddn) const;
    void Average(const Representation<dcmplx>& functions, hmat_t<dcmplx>& Dup, hmat_t<dcmplx>& Ddn) const;   //!< \overload

private:
    std::vector<SymOp> itsOps;
};

} // namespace qchem::Symmetry
