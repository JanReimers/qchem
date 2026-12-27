// File: DIIS.C  The linear algebra of Pulay's DIIS.

//! \brief qchem.Math.DIIS: the best combination of earlier iterates, by Pulay's method.
//! \ingroup qcMath
//!
//! An iteration has produced \f$n\f$ trial vectors, each with an error vector \f$\mathbf{e}_i\f$ that would be zero at the solution.  DIIS (Direct Inversion of the Iterative
//! Subspace) asks which combination of them has the smallest error:
//! \f[ \min_{\mathbf{c}}\Big\|\sum_ic_i\mathbf{e}_i\Big\|^2\qquad\text{with}\quad\sum_ic_i=1. \f]
//! With \f$B_{ij}=\langle\mathbf{e}_i,\mathbf{e}_j\rangle\f$ and a Lagrange multiplier \f$\lambda\f$ for the condition, the answer solves the linear system
//! \f[ \begin{pmatrix}\mathbf{B}&\mathbf{1}\\\mathbf{1}^T&0\end{pmatrix}\begin{pmatrix}\mathbf{c}\\\lambda\end{pmatrix}=\begin{pmatrix}\mathbf{0}\\1\end{pmatrix}. \f]
//! P. Pulay, Chem. Phys. Lett. 73, 393 (1980), equation 6; J. Comput. Chem. 3, 556 (1982).
//!
//! \par Why it is here and not with the SCF accelerators
//! Two libraries use it, and neither may depend on the other:
//!
//! | library | the trial vectors | the error vectors |
//! |---|---|---|
//! | \ref qcSCFAccelerator "qcSCFAccelerator" | Fock matrices | the commutators \f$[F,D]\f$ |
//! | \ref qcDensityMixing "qcDensityMixing" | densities | \f$\rho_{out}-\rho_{in}\f$ |
//!
//! So what they share must be in a library below both, and this part is only linear algebra.  Each of them keeps its own history of vectors and its own inner product, and
//! builds \f$\mathbf{B}\f$ itself.
//!
//! \anchor DIIS_usage
//! \par Usage
//! \include Math/examples/DIIS.C
export module qchem.Math.DIIS;
import qchem.Blaze;

//! Pulay's DIIS: see \ref DIIS_usage "qchem.Math.DIIS".
export namespace qchem::Math::DIIS
{

//! The matrix of the linear system, one row and one column larger than \a B.
rsmat_t Bordered(const rsmat_t& B);
//! The smallest singular value of \a Bb.  When it is very small the error vectors are nearly dependent: drop the oldest and try again.
double MinSV(const rsmat_t& Bb);
//! The coefficients \f$c_i\f$, from the matrix that \c Bordered made.  They add up to 1.
rvec_t Coefficients(const rsmat_t& Bb);

} //namespace
