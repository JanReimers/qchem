// File: BlockedMatrix.C  A symmetry-blocked Hermitian matrix: one block per Irrep (spin included), each a ReadOnly share.
//! \file Symmetry/BlockedMatrix.C
//! \brief A symmetry-blocked Hermitian matrix: one block per Irrep (spin included), each a ReadOnly share.
//! \ingroup qcSymmetry
//
// OOD-SOLID-Cleanup V-BLOCKED-MATRIX (user idea 2026-11-06; shape RULED 2026-12-12 on lane B's design note: "Approve the shape",
// "Orthonormal frame").  Per-irrep matrices were a hand-rolled shape repeated across the tree -- std::map<Irrep,hmat_t<T>> in
// the term caches, and POSITION-indexed block lists (the molecule carry's D[b], the atom restore, the solid restore's parallel
// Dr/Dc vectors) that trusted block order: two same-size irreps swapped passed every size check.  This class keys every block
// by its Irrep, so a block is found by what it IS, never by where it sits.
//
// THE SHAPE (the ruling):
//   - tBlockedMatrix<T>: one scalar's blocks, Irrep -> ReadOnly<hmat_t<T>>.  Irrep = {Spin ms, sym}, so spin is in the key.
//   - tBlockedMatrix<T,SpatialIrrep>: the same, for a SPIN-FREE matrix (S, T, V: user rulings Q3/Q5 2026-12-13), one block per
//     spatial symmetry; the mixed Tr(D, S) is the one place a spin-carrying block meets it.
//   - The blocks are ReadOnly SHARES (V-CACHED-TABLE-RETURN): a cache's block enters with no copy, a fresh one moves in.  A block
//     is never written in place; assigning through operator[] and the linear operators REBIND a block to new storage.
//   - Whole-run questions are members or hidden friends (Tr(A,B), the Frobenius norm, the largest element): never a free
//     operator* (a product of two Hermitian blocks is not Hermitian).
//   - BlockedMatrix holds both scalars' maps, an irrep in EXACTLY ONE (a solid's TRIM k is real, a general k complex).  A
//     templated client takes the base it needs (Of<T>()); whole-run questions sum both.
//   - Irrep-keyed maps that hold no matrix (occupations, counts, MOM scores) are out of scope: this class is a MATRIX.
module;
#include <cassert>
export module qchem.Symmetry.BlockedMatrix;
import std.compat;
export import qchem.Symmetry.Irrep;
export import qchem.Blaze;

export namespace qchem
{

//! \brief One scalar's symmetry-blocked Hermitian matrix: each \c Irrep (spin included) holds one \c ReadOnly<hmat_t<T>> block.
//!
//! A block is found by its irrep, never by its position.  READING an irrep that is not held THROWS (no default insert), and every
//! whole-run operation between two blocked matrices THROWS unless both hold the same irreps with the same block sizes.
//!
//! WRITING goes through the non-const \c operator[] (step B2, the user 2026-12-12: "replace Insert and Replace with
//! ReadOnly<block_t>& operator[](const Irrep&)"): it answers a small \c BlockSlot proxy, never a raw reference, so the invariants
//! stay in one place.  Assigning to the slot INSERTS when the irrep is absent (any size) and REBINDS when it is present (same size
//! only: a block's size is its basis block's); a non-square block, a size change, or an irrep the other scalar's map of a
//! \c BlockedMatrix holds THROWS.  A share taken before a rebind keeps the old block.
//!
//! It is a \c std::ranges::range of (Irrep, ReadOnly block) pairs, in \c Irrep order: <tt>for (const auto& [irr, b] : M)</tt>,
//! \c std::views::keys(M), \c std::views::values(M).
//!
//! Keys of different symmetry families or k-meshes never merge: \c Irrep orders by (index space, index, spin) (CleanCode
//! D-IRREP-INDEX-COLLIDE, user ruling 2026-12-16), so the step-B2 one-space guard has retired.
template <class T, class K=Irrep> class tBlockedMatrix
{
    using map_t = std::map<K, ReadOnly<hmat_t<T>>>;
public:
    using block_t        = hmat_t<T>;
    using key_t          = K;                     //!< \c Irrep (spin in the key) or \c SpatialIrrep (a spin-free matrix: S, T, V)
    using const_iterator = typename map_t::const_iterator;
    using value_type     = typename map_t::value_type;

    tBlockedMatrix() = default;
    tBlockedMatrix(const tBlockedMatrix&) = default;              //!< one refcount increment per block, no element copied
    tBlockedMatrix(tBlockedMatrix&&) noexcept = default;
    tBlockedMatrix& operator=(const tBlockedMatrix&) = default;
    tBlockedMatrix& operator=(tBlockedMatrix&&) noexcept = default;
    virtual ~tBlockedMatrix() = default;

    //! \brief The non-const \c operator[]'s answer: the place \a irr's block goes.  Assign a block to insert or rebind it; read it as
    //! a share (THROWS if absent).  It holds a reference to its matrix: use it at once, never keep one.
    class BlockSlot
    {
    public:
        BlockSlot& operator=(ReadOnly<block_t> b) {itsM.Assign(itsIrr, std::move(b)); return *this;}
        BlockSlot& operator=(block_t&& b)         {return *this=ReadOnly<block_t>(std::move(b));}
        BlockSlot& operator=(const BlockSlot& o)  {return *this=ReadOnly<block_t>(o);}   //!< m[a]=m[b] copies the SHARE, not the slot
        operator ReadOnly<block_t>() const {return std::as_const(itsM)[itsIrr];}
        //! One element, BY VALUE, through a share (a read convenience; a loop reads a const matrix's share instead).
        T      operator()(size_t i, size_t j) const {return ReadOnly<block_t>(*this)(i,j);}
        size_t rows   () const {return ReadOnly<block_t>(*this).rows();}
        size_t columns() const {return ReadOnly<block_t>(*this).columns();}
    private:
        friend class tBlockedMatrix;
        BlockSlot(tBlockedMatrix& m, const K& irr) : itsM(m), itsIrr(irr) {}
        tBlockedMatrix& itsM;
        K               itsIrr;
    };

    //! \a irr's block, a share (one refcount increment).  THROWS, naming the irrep, if it is not held (or is from another index space).
    ReadOnly<block_t> operator[](const K& irr) const
    {
        RequireSym(irr);
        auto i=itsBlocks.find(irr);
        if (i==itsBlocks.end()) throw std::logic_error("tBlockedMatrix::operator[]: no block for irrep "+irr.Label());
        return i->second;
    }
    //! The slot for \a irr's block: assign to insert (absent) or rebind (present, same size).
    BlockSlot operator[](const K& irr) {return BlockSlot(*this, irr);}

    bool   Has  (const K& irr) const {RequireSym(irr); return itsBlocks.contains(irr);}
    size_t size ()                 const {return itsBlocks.size();}
    bool   empty()                 const {return itsBlocks.empty();}
    //! (Irrep, ReadOnly block) pairs in \c Irrep order; a read-only walk (a write goes through \c operator[]).
    const_iterator begin() const {return itsBlocks.begin();}
    const_iterator end  () const {return itsBlocks.end();}
    //! The irreps held, in \c Irrep order: a view, valid while this matrix lives.
    auto Irreps() const {return std::views::keys(itsBlocks);}
    //! The same irreps with the same block sizes: what every whole-run operation between two blocked matrices requires.
    bool SameShape(const tBlockedMatrix& o) const
    {
        return size()==o.size() && std::ranges::all_of(std::views::zip(itsBlocks, o.itsBlocks), [](const auto& ab)
        {
            const auto& [a, b]=ab;
            return !(a.first<b.first) && !(b.first<a.first) && a.second.rows()==b.second.rows();   // the key's own order: index, spin AND index space
        });
    }

    //! \name Whole-run questions
    //!@{
    //! Σ over the irreps of Tr(A_Γ B_Γ).  Real: both blocks are Hermitian, so Tr(AB) = Σ_ij A_ij conj(B_ij).  THROWS on a shape mismatch.
    friend double Tr(const tBlockedMatrix& a, const tBlockedMatrix& b)
    {
        a.RequireSameShape(b, "Tr");
        double t=0.0;
        for (const auto& [x, y] : std::views::zip(std::views::values(a.itsBlocks), std::views::values(b.itsBlocks)))
        {
            const block_t& A=x.Ref();
            const block_t& B=y.Ref();
            for (size_t r=0;r<A.rows();r++) for (size_t c=0;c<A.columns();c++) t+=std::real(A(r,c)*B(c,r));
        }
        return t;
    }
    //! Σ over the irreps of Σ_ij |A_ij|², the square of the whole-run Frobenius norm.
    double SquaredNorm() const
    {
        double s=0.0;
        for (const auto& block : std::views::values(itsBlocks))
            for (size_t r=0;r<block.rows();r++) for (size_t c=0;c<block.columns();c++) s+=std::norm(block(r,c));
        return s;
    }
    double FrobeniusNorm() const {return std::sqrt(SquaredNorm());}
    //! The largest |A_ij| over every block (0 for an empty matrix).
    double MaxAbs() const
    {
        double m=0.0;
        for (const auto& block : std::views::values(itsBlocks))
            for (size_t r=0;r<block.rows();r++) for (size_t c=0;c<block.columns();c++)
            {
                const double a=std::abs(block(r,c));
                if (std::isnan(a)) return a;   // a NaN element gives NaN, never a finite max (D-NAN-SWALLOW-PROD)
                m=std::max(m, a);
            }
        return m;
    }
    //!@}

    //! \name Linear operators: each result block is NEW storage (the operands' shares are never written).  THROW on a shape mismatch.
    //!@{
    tBlockedMatrix& operator+=(const tBlockedMatrix& o) {return Combine(o, +1.0, "operator+=");}
    tBlockedMatrix& operator-=(const tBlockedMatrix& o) {return Combine(o, -1.0, "operator-=");}
    tBlockedMatrix& operator*=(double s)
    {
        for (auto& block : std::views::values(itsBlocks)) block=ReadOnly<block_t>(block_t(s*block.Ref()));
        return *this;
    }
    friend tBlockedMatrix operator+(tBlockedMatrix a, const tBlockedMatrix& b) {a+=b; return a;}
    friend tBlockedMatrix operator-(tBlockedMatrix a, const tBlockedMatrix& b) {a-=b; return a;}
    friend tBlockedMatrix operator*(double s, tBlockedMatrix a)                {a*=s; return a;}
    friend tBlockedMatrix operator*(tBlockedMatrix a, double s)                {a*=s; return a;}
    //!@}

protected:
    //! A \c BlockedMatrix answers whether its OTHER scalar's map holds \a irr (the one-map invariant); a lone tBlockedMatrix has none.
    virtual bool HeldInTheOtherScalar(const K&) const {return false;}

private:
    //! THE ONE WRITE: insert \a irr's block (absent: any square size) or rebind it (present: the same size).
    void Assign(const K& irr, ReadOnly<block_t> b)
    {
        RequireSym(irr);
        if (b.rows()!=b.columns()) throw std::logic_error("tBlockedMatrix: block "+irr.Label()+" is not square");
        if (auto i=itsBlocks.find(irr); i!=itsBlocks.end())
        {
            if (b.rows()!=i->second.rows()) throw std::logic_error("tBlockedMatrix: block "+irr.Label()+" changes size");
            i->second=std::move(b);
            return;
        }
        if (HeldInTheOtherScalar(irr)) throw std::logic_error("tBlockedMatrix: irrep "+irr.Label()+" is held in the other scalar's map");
        itsBlocks.emplace(irr, std::move(b));
    }
    //! THROWS for a key with no spatial symmetry (its comparison would dereference null).
    static void RequireSym(const K& irr)
    {
        if (!irr.sym) throw std::logic_error("tBlockedMatrix: an irrep with no spatial symmetry");
    }
    void RequireSameShape(const tBlockedMatrix& o, const char* who) const
    {
        if (!SameShape(o))
            throw std::logic_error(std::string("tBlockedMatrix::")+who+": the two blocked matrices hold different irreps or block sizes");
    }
    tBlockedMatrix& Combine(const tBlockedMatrix& o, double sign, const char* who)
    {
        RequireSameShape(o, who);
        for (auto&& [x, y] : std::views::zip(std::views::values(itsBlocks), std::views::values(o.itsBlocks)))
            x=ReadOnly<block_t>(sign>0.0 ? block_t(x.Ref()+y.Ref()) : block_t(x.Ref()-y.Ref()));
        return *this;
    }

    map_t       itsBlocks;
};

//! \brief THE ASSEMBLY SIDE: mutable blocks keyed by irrep, written in place (a Fock sum, an HF scatter), then frozen into a
//! \c tBlockedMatrix<T> whose blocks are \c ReadOnly (the \c VecBuilder pattern; the ruling's "assembled by a builder").
//!
//! A missing irrep THROWS (no default insert), as does a repeated one: an accumulator writes only into blocks its owner created.
template <class T, class K=Irrep> class tBlockedMatrixBuilder
{
public:
    using block_t = hmat_t<T>;
    //! Add \a irr's block and return it for in-place work.  THROWS if \a irr is already held.
    block_t& Insert(const K& irr, block_t&& block)
    {
        RequireSym(irr);
        auto [i, fresh]=itsBlocks.emplace(irr, std::move(block));
        if (!fresh) throw std::logic_error("tBlockedMatrixBuilder::Insert: irrep "+irr.Label()+" is already held");
        return i->second;
    }
    //! \a irr's block, writable.  THROWS, naming the irrep, if it is not held.
    block_t& operator[](const K& irr)
    {
        RequireSym(irr);
        auto i=itsBlocks.find(irr);
        if (i==itsBlocks.end()) throw std::logic_error("tBlockedMatrixBuilder::operator[]: no block for irrep "+irr.Label());
        return i->second;
    }
    bool   Has  (const K& irr) const {return itsBlocks.contains(irr);}
    size_t size ()                 const {return itsBlocks.size();}
    //! (Irrep, block) pairs in \c Irrep order; the blocks are writable (the assembly side).
    auto begin()       {return itsBlocks.begin();}
    auto end  ()       {return itsBlocks.end();}
    auto begin() const {return itsBlocks.begin();}
    auto end  () const {return itsBlocks.end();}
    //! Scale every block in place.
    tBlockedMatrixBuilder& operator*=(double s) {for (auto& [irr, b] : itsBlocks) b*=s; return *this;}
    //! The finished blocks, each moved into \c ReadOnly storage (no element copied); the builder is left empty.
    tBlockedMatrix<T,K> Freeze() &&
    {
        tBlockedMatrix<T,K> out;
        for (auto& [irr, b] : itsBlocks) out[irr]=std::move(b);
        itsBlocks.clear();
        return out;
    }
private:
    static void RequireSym(const K& irr)
    {
        if (!irr.sym) throw std::logic_error("tBlockedMatrixBuilder: an irrep with no spatial symmetry");
    }
    std::map<K, block_t> itsBlocks;
};

//! \brief Both scalars' blocks of one run: real (\c hmat_t<double>) and complex (\c hmat_t<dcmplx>), a key in EXACTLY ONE map
//! (a solid's TRIM k blocks are real, its general k complex; a molecule's or an atom's are all real).
//!
//! A client takes the scalar's map it needs, \c Of<T>(), and reads or writes there (\c Of<double>()[irr]=block); a write refuses a
//! key the other map holds.  Whole-run questions (\c Has, \c size, \c Tr, the norms) span both maps.  Keyed by \c Irrep (spin in the
//! key: \c BlockedMatrix, a density or a Fock matrix) or by \c SpatialIrrep (spin-free: \c SpatialBlockedMatrix, the basis's S, T, V).
//! The member bodies are in Imp/BlockedMatrix.C, instantiated for both keys.
template <class K> class BlockedMatrixOf
    : public tBlockedMatrix<double,K>
    , public tBlockedMatrix<dcmplx,K>
{
public:
    BlockedMatrixOf() = default;

    template <class T> const tBlockedMatrix<T,K>& Of() const {return *this;}
    template <class T>       tBlockedMatrix<T,K>& Of()       {return *this;}

    bool   Has  (const K& irr) const;
    size_t size () const;
    bool   empty() const;
    //! The real map of a run whose blocks are ALL real (a molecule's, an atom's): a copy shares every block.  THROWS if any is complex.
    const tBlockedMatrix<double,K>& AllReal() const;
    //! The key's block is real (THROWS if it is held in neither map).
    bool   IsReal(const K& irr) const;
    //! Σ over both maps; THROWS on a shape mismatch in either.
    friend double Tr(const BlockedMatrixOf& a, const BlockedMatrixOf& b)
    {
        return Tr(a.template Of<double>(), b.template Of<double>())+Tr(a.template Of<dcmplx>(), b.template Of<dcmplx>());
    }
    double SquaredNorm  () const;
    double FrobeniusNorm() const;
    double MaxAbs       () const;

protected:
    bool HeldInTheOtherScalar(const K& irr) const override;
};

extern template class BlockedMatrixOf<Irrep>;
extern template class BlockedMatrixOf<SpatialIrrep>;

//! A density- or Fock-shaped blocked matrix: spin in the key.
using BlockedMatrix        = BlockedMatrixOf<Irrep>;
//! A spin-free blocked matrix (the basis's overlap, kinetic, nuclear): one block per SPATIAL symmetry (user ruling Q5, 2026-12-13).
using SpatialBlockedMatrix = BlockedMatrixOf<SpatialIrrep>;

//! \name THE MIXED TRACE: where a spin-carrying matrix meets a spin-free one (user rulings Q3 and Q5, 2026-12-13)
//! Σ over \a d's blocks {ms, Γ} of Tr(D_{ms,Γ} S_Γ): every spin channel of a spatial symmetry meets the SAME spin-free block, and this is
//! the ONE place that matching happens (no client strips spin by hand).  THROWS when a block of \a d has no spatial block of \a s, or a
//! different size, or when a block of \a s is met by no block of \a d (\a d does not cover the basis).  Bodies in Imp/BlockedMatrix.C.
//!@{
template <class T> double Tr(const tBlockedMatrix<T,Irrep>& d, const tBlockedMatrix<T,SpatialIrrep>& s);
double Tr(const BlockedMatrix& d, const SpatialBlockedMatrix& s);
//!@}

} // namespace qchem
