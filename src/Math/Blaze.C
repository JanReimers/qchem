// File: Math/Blaze.C  The Blaze level client code imports: arithmetic, Blaze's functions, and our own helpers.
//
// ReadOnly was its own module, qchem.Math.ReadOnly (V-CACHED-TABLE-RETURN, user 2026-12-04: "one return type for caching and non caching
// implementations of DB_Cache"), merged here 2026-12-27.  blazem::zero / zeroH (Blaze's symmetric matrices gained a (n, value) constructor) and
// blazem::conjs (Blaze's conj of one complex number was the identity until our pin c90b4a299) went the same day.
module;
#include <cassert>

//! \brief qchem.Blaze: matrices and vectors you can compute with.
//! \ingroup qcMath
//!
//! This is the level of \ref blaze_levels that most code imports.  It re-exports \ref Types_usage "qchem.Types" (the type names) and adds:
//! - the arithmetic operators, visible from the global namespace and from \c qchem;
//! - the Blaze functions we use, in the namespace \c qchem::blazem: \c trans, \c ctrans, \c conj, \c sum, \c dot, \c inv, \c solve, \c eigen, \c svd,
//!   \c submatrix, ...  They are Blaze's own, so Blaze's documentation describes them;
//! - \ref qchem::Schur "Schur(A, B)", the element-by-element product, because \ref blaze_levels_percent "there is no operator%";
//! - three things of our own: \c qchem::blazem::VecBuilder, \c qchem::blazem::NarrowExact and \c qchem::ReadOnly.
//!
//! A Blaze function that is missing here is added in two places: the list in \c Internal/BlazeCore.C and the list in this file.
//!
//! \anchor Blaze_usage
//! \par Usage
//! \include Math/examples/Blaze.C
//!
//! \anchor Schur_usage
//! \par Element by element: Schur
//! \include Math/examples/Schur.C
//!
//! \anchor ReadOnly_usage
//! \par Handing out a table: ReadOnly
//! \include Math/examples/ReadOnly.C
export module qchem.Blaze;
import std.compat;
import qchem.Blaze.Internal.Core;   // the one copy of Blaze (Internal/BlazeCore.C); an importer gets the names listed below, no more
export import qchem.Types;

// The element-wise product by NAME (D-BLAZE-PERCENT, user 2026-12-03: "Lets just use named Schur(A, B) in our code").  Blaze spells it
// `A % B`, but its `%` on two VECTORS is the CROSS product, and a using-declaration cannot export one overload without the other.
export namespace qchem
{
    //! \brief The Schur product \f$(A\circ B)_{ij}=A_{ij}\,B_{ij}\f$: element by element, for two matrices of the same shape.
    //!
    //! Also called the Hadamard product.  A common use is a trace: \f$\mathrm{Tr}(DS)=\sum_{ij}(D\circ S^T)_{ij}\f$ needs \f$n^2\f$ multiplications,
    //! where forming \f$DS\f$ first needs \f$n^3\f$.
    //!
    //! Like Blaze's own operators it returns an expression, not a matrix: nothing is computed, and no temporary is made, until the whole
    //! expression is assigned or summed (\ref blaze_levels_expression).  Two vectors are refused at compile time.  \ref blaze_levels_percent says why
    //! this is not an operator.
    template <class MT1, class MT2>
        requires (blaze::IsMatrix_v<std::remove_cvref_t<MT1>> && blaze::IsMatrix_v<std::remove_cvref_t<MT2>>)
    decltype(auto) Schur(const MT1& a, const MT2& b)
    {
        return blaze::operator%(a, b);
    }
}

//! \brief The Blaze functions qchem uses, under one name, and two helpers of our own.
//!
//! Listing them here is what makes them part of the compiled module.
export namespace qchem::blazem
{
    // The real-TRIM-block faces need it (doc/RealComplexPlan.md Step 3c; gate GPW.TRIM_RealBlockMatchesComplexBitwise).  The check was an assert,
    // dead in Release, where a non-zero imaginary part was dropped silently (qcMath review M7).  Clients: qcHamiltonian's periodic terms, the
    // XC quadrature engine, BasisSet::Lattice::ToScalar.

    //! \brief A complex Hermitian matrix as an `hmat_t<U>`: itself when \a U is \c dcmplx, its real part when \a U is \c double.
    //!
    //! Throws \c std::logic_error if \a U is \c double and any imaginary part is not exactly zero.  A Bloch sum at a \f$\mathbf{k}\f$ with
    //! \f$2\mathbf{k}=\mathbf{G}\f$ has phases \f$\pm1\f$ only, so its imaginary part is zero exactly, not just small; the check keeps it that way.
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

    //! \brief Collects a vector whose length is not known in advance.
    //!
    //! \c push_back doubles the storage when it is full, so \f$N\f$ of them cost \f$O(N)\f$, where resizing by one each time would cost \f$O(N^2)\f$.
    //! \c take shortens the storage to the values collected and hands the vector over; the builder is empty afterwards.  For setup and input code: when
    //! you know the length, size the vector once.
    template <typename T> class VecBuilder
    {
    public:
        explicit VecBuilder(size_t reserve=8) : itsVec(reserve<1?1:reserve), itsN(0) {}   //!< storage for \a reserve values to begin with
        void     Append(const T& x)   //!< adds \a x at the end; so does \c push_back(builder,x)
        {
            if (itsN>=itsVec.size()) itsVec.resize(itsVec.size()*2,true);
            itsVec[itsN++]=x;
        }
        vec_t<T> take()       { itsVec.resize(itsN,true); return std::move(itsVec); }   //!< the vector, at its final length
        size_t   size() const { return itsN; }   //!< how many values so far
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

export namespace qchem
{

//! \brief A matrix you may read, and that stays valid as long as you hold this object.
//!
//! A class that computes a table on request and a class that keeps the table in a cache can both return a \c ReadOnly.  The caller cannot tell, and does
//! not need to: no element is copied in either case, and the caller's table survives if the cache is cleared or its owner destroyed.  Copying a
//! \c ReadOnly costs one counter increment.
//!
//! Read elements with \c R(i,j).  For arithmetic, or a function that takes the matrix itself, use \c R.Ref().  See \ref ReadOnly_usage "the sample".
//!
//! \tparam M the matrix type: \c rmat_t, \c rsmat_t, ...
template <class M> class ReadOnly
{
public:
    using ElementType = typename M::ElementType;
    static constexpr bool storageOrder = M::storageOrder;

    ReadOnly() = default;                                                       //!< empty: 0 x 0
    ReadOnly(const ReadOnly&) = default;                                        //!< shares the table; no element is copied
    ReadOnly& operator=(const ReadOnly&) = default;
    ReadOnly(ReadOnly&& o) noexcept : itsStore(std::move(o.itsStore)) {Bind(); o.Bind();}   //!< leaves \a o empty
    ReadOnly& operator=(ReadOnly&& o) noexcept {if (this!=&o) {itsStore=std::move(o.itsStore); Bind(); o.Bind();} return *this;}
    //! For a producer that does not keep the table: \a m moves in, and this object is its only owner.
    explicit ReadOnly(M&& m) : itsStore(std::make_shared<const M>(std::move(m))) {Bind();}
    //! For a producer that keeps the table: share it.
    explicit ReadOnly(std::shared_ptr<const M> store) : itsStore(std::move(store)) {Bind();}

    //! Element (\a i, \a j), as fast as the matrix's own.  The range is checked by an \c assert only.
    const ElementType& operator()(size_t i, size_t j) const
    {
        assert(i<itsRows && j<itsCols && "ReadOnly: index out of range");
        return storageOrder==blaze::columnMajor ? itsP[i+j*itsLd] : itsP[i*itsLd+j];
    }
    size_t rows   () const {return itsRows;}
    size_t columns() const {return itsCols;}
    //! The matrix itself.  It is valid while this object lives, so do not call it on a temporary.  Throws \c std::logic_error when empty.
    const M& Ref() const [[clang::lifetimebound]]
    {
        if (!itsStore) throw std::logic_error("ReadOnly::Ref: an empty handle");
        return *itsStore;
    }
    long Sharers() const {return itsStore.use_count();}   //!< how many objects share the table, a producer's cache included; for tests
    bool SharesStorageWith(const ReadOnly& o) const {return itsStore && itsStore==o.itsStore;}   //!< true if both read the same table

private:
    void Bind()
    {
        if (!itsStore) {itsP=nullptr; itsRows=itsCols=itsLd=0; return;}
        itsP=itsStore->data(); itsRows=itsStore->rows(); itsCols=itsStore->columns(); itsLd=itsStore->spacing();
    }
    std::shared_ptr<const M> itsStore;   // never handed out: clients see values, not the shared_ptr (user 2026-12-04)
    const ElementType*       itsP=nullptr;
    size_t                   itsRows=0, itsCols=0, itsLd=0;
};

} // namespace qchem
