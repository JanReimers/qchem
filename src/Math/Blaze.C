// File: Common/Convert.C
//! \file Math/Blaze.C
//! \ingroup qcMath
export module qchem.Blaze;
import std.compat;   // std::conj (conjs below; blaze::conj is NOT scalar conjugation), <utility>, <type_traits> (NarrowExact)
export import qchem.Blaze.Core;   // Blaze has ONE owner (BlazeCore.C)
export import qchem.Types;
//
//  Export some blaze functions into a new namespace qchem::blazem in order get them into a module BMI file.
//  This is basically a way of making a pre-compiled header for some blaze function we need.
//
export namespace qchem::blazem
{
    template <typename T> smat_t<T> zero(size_t N)
    {
        smat_t<T> z(N);
        for ( size_t j=0; j<z.columns(); ++j) column(z,j)=0.0;
        return z;
    }

    //! \brief EXACT narrow of a Hermitian complex matrix to scalar \a U: identity for \c dcmplx, and for
    //! \c double the real part with the imaginary part CHECKED bitwise zero (throws std::logic_error otherwise).
    //!
    //! The real-TRIM-block faces need it (doc/RealComplexPlan.md Step 3c): at a TRIM k every Bloch phase is
    //! exactly ±1, so a complex-assembled block's imaginary part is 0.0 EXACTLY, not merely small -- and the
    //! check is what keeps that a THEOREM rather than a hope (gate: \c GPW.TRIM_RealBlockMatchesComplexBitwise).  It was an
    //! assert, dead in Release, where a non-zero imaginary part was dropped silently; one compare per element beside the copy
    //! (once per block, not in a hot loop; qcMath review M7).
    //!
    //! It lives here because it now has THREE call sites in two libraries -- \c qcHamiltonian's periodic
    //! terms, the XC quadrature engine, and \c BasisSet::Lattice::ToScalar -- which is exactly the
    //! condition its own comment named for promotion ("consolidate into qcMath if a third copy ever
    //! appears", 2026-08).  Duplicating it a third time inside a module that cannot see the other two
    //! would have been the wrong answer twice over.
    template <class U> hmat_t<U> NarrowExact(const hmat_t<dcmplx>& m)
    {
        if constexpr (std::is_same_v<U,dcmplx>) return m;
        else
        {
            hmat_t<U> r(m.rows());
            for (size_t i=0;i<m.rows();i++)
                for (size_t j=i;j<m.columns();j++)
                {
                    if (std::imag(m(i,j))!=0.0)
                        throw std::logic_error("blazem::NarrowExact: element ("+std::to_string(i)+","+std::to_string(j)+") has imaginary part "
                                               +std::to_string(std::imag(m(i,j)))+"; a real narrow needs it EXACTLY zero");
                    r(i,j)=std::real(m(i,j));
                }
            return r;
        }
    }

    //! Hermitian counterpart of zero(): an NxN zeroed hmat_t (SymmetricMatrix for real T, HermitianMatrix for complex T).  A zero
    //! matrix is trivially Hermitian, so the per-column scalar zeroing keeps the adaptor's invariant.
    template <typename T> hmat_t<T> zeroH(size_t N)
    {
        hmat_t<T> z(N);
        for ( size_t j=0; j<z.columns(); ++j) column(z,j)=0.0;
        return z;
    }

    //
    //  Accumulate a blaze vector when the final length is not known up front.  push_back() grows by
    //  doubling, so N appends cost O(N) total -- a naive resize-by-1 each time would be O(N^2) since
    //  blaze resize copies the whole vector.  take() shrinks to the logical length and hands over the
    //  vector (the builder is empty afterwards).  If you DO know the length, just size the vector once
    //  (`vec_t<T> v(N); v[i]=...;`) -- no builder needed.
    //  NOTE: this is a convenience for setup/parse paths.  It is NOT for hot code.
    //
    template <typename T> class VecBuilder
    {
    public:
        explicit VecBuilder(size_t reserve=8) : itsVec(reserve<1?1:reserve), itsN(0) {}
        void     Append(const T& x)
        {
            if (itsN>=itsVec.size()) itsVec.resize(itsVec.size()*2,true);
            itsVec[itsN++]=x;
        }
        vec_t<T> take()       { itsVec.resize(itsN,true); return std::move(itsVec); }
        size_t   size() const { return itsN; }
    private:
        vec_t<T> itsVec;
        size_t   itsN;
    };
    template <typename T> inline void push_back(VecBuilder<T>& b, const T& x) { b.Append(x); }


    using blaze::DynamicVector;
    using blaze::DiagonalMatrix;
    using blaze::UpperMatrix;
    using blaze::LowerMatrix;
    using blaze::HermitianMatrix;
    using blaze::ctrans;
    using blaze::IdentityMatrix;
    using blaze::Subvector;
    using blaze::eigen;
    using blaze::heevx;   // the LOWEST-N eigenpairs (index range) -- LASolverOrthonormal's band count
    using blaze::syevx;
    using blaze::declherm;   // declare an expression Hermitian/symmetric: += into an hmat_t with no materialised temporary
    using blaze::declsym;
    using blaze::svd;
    using blaze::inv;
    using blaze::solve;
    using blaze::clear;
    using blaze::subvector;
    using blaze::submatrix;
    using blaze::trans;
    using blaze::exp;
    using blaze::acos;
    using blaze::abs;
    using blaze::max;
    using blaze::min;
    using blaze::size;
    using blaze::isnan;
    using blaze::sqrt;
    using blaze::column;
    using blaze::row;
    using blaze::sum;
    using blaze::norm;
    using blaze::outer;
    using blaze::dot;
    using blaze::linspace;
    using blaze::diagonal;
    using blaze::isZero;
    using blaze::isSquare;
    using blaze::conj;
    using blaze::real;

    //! \brief SCALAR complex conjugate -- use this, NOT \c blazem::conj, on a single number.
    //!
    //! \warning \c blaze::conj conjugates a MATRIX or a VECTOR but is the IDENTITY on a \c std::complex
    //! SCALAR.  Measured 2026-08-24 (clang 21, this submodule): \c blaze::conj(cx(1,2)) returns \c (1,2)
    //! while \c blaze::conj(M)(0,0) returns \c (1,-2).  So the natural-looking \c blazem::conj(M(i,j)) --
    //! conjugating an ELEMENT -- silently does nothing, and it did: it built the pivoted-Cholesky factor
    //! as \f$L=PU^T\f$ instead of \f$PU^\dagger\f$, giving \f$LL^\dagger=\bar D\f$ and a wrong
    //! \f$\rho\f$ on every block with a genuinely complex \f$\Phi\f$ (doc/CleanupCandidates.md R2.21).
    //! It is invisible for real scalars and for \f$\Gamma\f$/TRIM blocks, which is why it survived.
    //!
    //! Overloaded rather than templated so the real case stays \c double -> \c double: \c std::conj(double)
    //! returns \c std::complex<double>, which would not assign back into a real matrix.
    inline double        conjs(double x)         {return x;}
    inline dcmplx        conjs(const dcmplx& z)  {return std::conj(z);}
    using blaze::potrf;
    using blaze::pstrf;   // PIVOTED Cholesky (rank-revealing): rank + permutation for truncating ortho
    using blaze::blas_int_t;   // the LAPACK integer width (int32/int64) -- pstrf's pivot array element type
    using blaze::trtri;
    
}

// Export a number of overloaded operators.  These have to go into the global namespace.
export 
{
    using blaze::DenseIterator;
    using blaze::operator==;
    using blaze::operator!=;
    // using blaze::operator<;
    // using blaze::operator<=;
    // using blaze::operator>;
    // using blaze::operator>=;

    using blaze::operator+;
    using blaze::operator/;
    using blaze::operator*;
    using blaze::operator-;

    using blaze::operator+=;
    using blaze::operator-=;
    using blaze::operator*=;
    using blaze::operator/=;

    using blaze::operator<<;

    using qchem::Schur;   // the element-wise product by name (D-BLAZE-PERCENT): no `%` is re-exported

    using blaze::begin;
    using blaze::end;
}

// Mirror the same blaze operators into namespace qchem.  Project code now lives in qchem::*,
// where unqualified operator lookup stops at the qchem scope (which holds Vector3D/Matrix3D's
// own operators) and never reaches the global re-exports above.  Re-exporting here keeps the
// blaze operators visible to qchem-scope code (they are not ADL-reachable: the underlying
// blaze definitions live in this module's global-module fragment, only the using-decls escape).
export namespace qchem
{
    using blaze::operator==;
    using blaze::operator!=;

    using blaze::operator+;
    using blaze::operator/;
    using blaze::operator*;
    using blaze::operator-;

    using blaze::operator+=;
    using blaze::operator-=;
    using blaze::operator*=;
    using blaze::operator/=;

    using blaze::operator<<;

    using blaze::begin;
    using blaze::end;
}

