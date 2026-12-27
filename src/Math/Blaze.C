// File: Common/Convert.C
//! \file Math/Blaze.C
//! \ingroup qcMath
module;
#include <cassert>
export module qchem.Blaze;
import std.compat;
export import qchem.Blaze.Core;   // Blaze has ONE owner (BlazeCore.C)
export import qchem.Types;
//
//  Export some blaze functions into a new namespace qchem::blazem in order get them into a module BMI file.
//  This is basically a way of making a pre-compiled header for some blaze function we need.
//
export namespace qchem::blazem
{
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

//! \brief An owning, read-only, value-semantic handle on a dense Blaze matrix \a M (\c rmat_t, \c rsmat_t, ...).
//!
//! \a M must give its storage as \c data() / \c spacing() (DynamicMatrix and the dense numeric adaptors do).  An adaptor
//! (SymmetricMatrix) keeps its type behind \c Ref().
template <class M> class ReadOnly
{
public:
    using ElementType = typename M::ElementType;
    static constexpr bool storageOrder = M::storageOrder;

    ReadOnly() = default;                                                       //!< 0 x 0, owns nothing
    ReadOnly(const ReadOnly&) = default;                                        //!< one refcount increment, no element copied
    ReadOnly& operator=(const ReadOnly&) = default;
    //! Moves leave the source EMPTY (0 x 0), never holding a pointer into storage it no longer owns.
    ReadOnly(ReadOnly&& o) noexcept : itsStore(std::move(o.itsStore)) {Bind(); o.Bind();}
    ReadOnly& operator=(ReadOnly&& o) noexcept {if (this!=&o) {itsStore=std::move(o.itsStore); Bind(); o.Bind();} return *this;}
    //! The NON-CACHING producer's path: \a m's storage moves in; this handle is its sole owner and no element is copied.
    explicit ReadOnly(M&& m) : itsStore(std::make_shared<const M>(std::move(m))) {Bind();}
    //! The CACHING producer's path: share the table the provider keeps (one refcount increment, no copy).
    explicit ReadOnly(std::shared_ptr<const M> store) : itsStore(std::move(store)) {Bind();}

    //! Full speed: inline, non-virtual, one load.  The bound is an assert (a hot-loop invariant; live in RelChecked).
    const ElementType& operator()(size_t i, size_t j) const
    {
        assert(i<itsRows && j<itsCols && "ReadOnly: index out of range");
        return storageOrder==blaze::columnMajor ? itsP[i+j*itsLd] : itsP[i*itsLd+j];
    }
    size_t rows   () const {return itsRows;}
    size_t columns() const {return itsCols;}
    //! The matrix itself, by \c const reference: for Blaze expressions and any API taking \c const M&.  It does NOT own:
    //! keep this ReadOnly alive while it is used (lifetimebound, so the temporary case warns).  THROWS on an empty handle.
    const M& Ref() const [[clang::lifetimebound]]
    {
        if (!itsStore) throw std::logic_error("ReadOnly::Ref: an empty handle");
        return *itsStore;
    }
    //! How many handles (and the provider's cache, when it keeps one) share the storage.  A diagnostic: the sole-owner
    //! path reads 1, a caching provider's hand-out reads 2 or more.
    long Sharers() const {return itsStore.use_count();}
    bool SharesStorageWith(const ReadOnly& o) const {return itsStore && itsStore==o.itsStore;}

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
