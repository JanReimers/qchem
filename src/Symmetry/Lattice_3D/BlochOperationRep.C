// File: Symmetry/Lattice_3D/BlochOperationRep.C  A crystal op {W|tau} on a BLOCH orbital basis (doc/KAxisPlan.md P4).
//
// The lattice sibling of Molecule::BuildOperationRep: the same LMultiplet permutation x per-LMultiplet angular rep x per-component
// normalisation, plus what a crystal adds -- the image centre wraps back into the stored cell by a lattice vector t, and
// the Bloch sum turns that wrap into a PHASE.  With the cell-convention Bloch functions every lattice block in this code
// uses (GPW_Evaluator::Eval), \f$\phi_{k,a}(r)=\sum_R e^{ik\cdot R}\chi_a(r-A-R)\f$, which are periodic in k, an op
// \f$g\f$ maps block k onto block \f$k'=W_c k\f$ (any stored block with \f$k'\f$ mod G):
//
//     g phi_{k,Aa} = e^{-2 pi i k'.t} Sum_b (N_a/N_b) D_ba(W_c) phi_{k',A'b},     W A_f + tau = A'_f + t,
//
// with \f$k'_f=W^{-T}k_f\f$ fractional and \f$W_c=AWA^{-1}\f$.  Pure math on the LMultiplet list and the cell: no basis, no
// integrals.  The spin action sigma is NOT applied here -- it swaps the spin BLOCKS, which the caller owns.
// ⚠ That split ASSUMES COLLINEAR order: a spin op is then only a relabel of the up/down blocks.  Non-collinear support needs the
// SU(2) rep acting on a 2n spinor block (M (x) U(g), with time reversal antiunitary), and the callers that swap blocks change.

//! \brief qchem.Symmetry.Lattice_3D.BlochOperationRep: the matrix of a crystal's symmetry operation on the Bloch orbitals of one k point.
//! \ingroup qcSymmetry
//!
//! As for a molecule (\ref SymmetryOperationRep_usage "qchem.Symmetry.Molecule.OperationRep"), with two more steps.  The operation takes the orbitals at \f$k\f$ to those
//! at another point \f$k'=W^{-\mathsf T}k\f$.  And an atom may land in another cell, \f$t\f$ lattice vectors away, which gives a phase:
//! \f[ g\,\phi_{k,Aa} = e^{-2\pi i\,k'\cdot t}\sum_b (N_a/N_b)\,D_{ba}\,\phi_{k',A'b}. \f]
//! Here \f$\phi_{k,a}(r)=\sum_R e^{ik\cdot R}\chi_a(r-A-R)\f$.  What the operation does to the spin is left to the caller.
//!
//! \anchor SymmetryBlochOperationRep_usage
//! \par Usage
//! \include Symmetry/examples/BlochOperationRep.C
export module qchem.Symmetry.Lattice_3D.BlochOperationRep;
import std.compat;
export import qchem.Symmetry.Molecule.OperationRep;   // AoLMultiplet (centre, angular rep, norms, offset)
export import qchem.Symmetry.SymOp;                   // SymOp {W|tau,sigma}, fractional direct frame
export import qchem.Types;                            // mat_t<dcmplx>, rvec3_t, rmat3_t

export namespace qchem::Symmetry::Lattice_3D
{

//! \brief The phase \f$e^{2\pi i\,k\cdot n}\f$ of the cell \a n.
//!
//! \a trim says that \f$2k\f$ is a reciprocal-lattice vector, which the label of the k point knows exactly.  The phase is then 1 or -1 with no rounding, so
//! that the functions of a real block are exactly real.
// The exponential would leave sin(pi) ~ 1e-16 in the imaginary part.
dcmplx BlochPhase(const rvec3_t& kFrac, const ivec3_t& n, bool trim);

//! \brief Where an operation sends \a kFrac: \f$k'=W^{-\mathsf T}k\f$, in fractional reciprocal coordinates, not brought back into the first cell.
rvec3_t ImageOfK(const SymOp& g, const rvec3_t& kFrac);

//! \brief The matrix \f$M\f$ of an operation: \f$g\,\phi_{k,\mu}=\sum_\nu M(\nu,\mu)\,\phi_{k',\nu}\f$, so orbital coefficients go to \f$C_{k'}=MC_k\f$.
//!
//! \a lMultiplets are the functions of one cell with Cartesian centres, the columns of \a A the lattice vectors, and \a g uses fractional coordinates.  \a trim is as in
//! \c BlochPhase: with it the matrix at such a k point is exactly real.  \f$M^\dagger S_{k'}M=S_k\f$.  Throws when \a g is not a symmetry of the basis.
mat_t<dcmplx> BuildBlochOperationRep(const std::vector<Molecule::AoLMultiplet>& lMultiplets, const rmat3_t& A,
                                     const SymOp& g, const rvec3_t& kFrac, double tol=1e-6, bool trim=false);

} //namespace
