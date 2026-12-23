// File: Common/Iterators.C  Range-based iteration over a container with indexed read access.
//! \file
//! \ingroup qcCommon
//! \brief qchem.Iterators: a generic forward iterator over any container with \c operator[](size_t), and \c Iterate<D>, which
//! walks the elements as their \c D face (\c RequireFace: an element that is not a \c D says which element).

//! \brief qchem.Iterators: range-for over a container that offers only \c operator[](size_t), as its elements or as one of their faces.
//! \ingroup qcCommon
//!
//! A container keeps its storage private and hands out ranges built from its index operator.  The plain range yields each element as
//! \c operator[] returns it; the \c D range casts each element to the face \c D, and an element without that face throws
//! \c FaceMissing naming its index.  Both model \c std::forward_iterator, so they also drive the \c std::views adaptors.
//!
//! \par Usage: a container exposing ranges
//! \code
//! import qchem.Iterators;
//! class BasisSet
//! {
//! public:
//!     const IrrepBasisSet* operator[](size_t i) const;
//!     size_t GetNumIBS() const;
//!     auto Iterate() const {return qchem::IndexProxy<const BasisSet>(this, GetNumIBS());}
//!     template <class D> auto Iterate() const {return qchem::D_IndexProxy<const D, const BasisSet>(this, GetNumIBS());}
//! };
//! \endcode
//! \par Usage: a client
//! \code
//! for (const IrrepBasisSet* b : bs.Iterate()) n += b->GetNumFunctions();                 // as stored
//! for (const auto* b : bs.Iterate<BasisSet::Real_IBS>()) blocks.push_back(b->GetNumFunctions());   // as a face
//! \endcode
export module qchem.Iterators;
import std.compat;
import qchem.FaceMissing;   // RequireFace: Iterate<D> over an element that is not a D says which element

namespace qchem {

//----------------------------------------------------------------------------
//
//  Generic forward iterator over any container C that exposes random indexed
//  read access:
//      element_t  C::operator[](std::size_t) const     // element_t is usually a pointer
//
//  The container's storage stays completely private: this iterator only ever
//  calls operator[], so a Structure/BasisSet/... can store its elements in a
//  vector, a deque, or synthesize them on the fly.  It models
//  std::forward_iterator, so it drives range-based for AND the C++20 <ranges>
//  adaptors (views::filter, views::transform, ...).  Element access is by
//  value (a prvalue pointer), hence iterator_category caps at input.
//
export template <class C> class IndexIterator
{
public:
    using reference         = decltype(std::declval<C&>()[std::declval<std::size_t>()]);
    using value_type        = std::remove_cvref_t<reference>;
    using difference_type   = std::ptrdiff_t;
    using iterator_concept  = std::forward_iterator_tag;
    using iterator_category = std::input_iterator_tag;

    IndexIterator() = default;
    IndexIterator(C* c, std::size_t i) : itsC(c), itsI(i) {};

    reference      operator* () const {return (*itsC)[itsI];}
    IndexIterator& operator++()       {++itsI; return *this;}
    IndexIterator  operator++(int)    {IndexIterator t(*this); ++itsI; return t;}

    bool operator==(const IndexIterator&) const = default;
private:
    C*          itsC=nullptr;
    std::size_t itsI=0;
};

//  Range wrapper for IndexIterator: a no-cast Iterate(), yielding each element
//  exactly as operator[] returns it (constness carried by C).
export template <class C> class IndexProxy
{
public:
    IndexProxy(C* c, std::size_t n) : itsC(c), itsN(n) {};
    IndexIterator<C> begin() const {return IndexIterator<C>(itsC,0);}
    IndexIterator<C> end  () const {return IndexIterator<C>(itsC,itsN);}
private:
    C*          itsC;
    std::size_t itsN;
};

//----------------------------------------------------------------------------
//
//  Downcasting flavour of IndexIterator: indexes C via operator[] (which
//  returns some base pointer) and yields it dynamic_cast to D*.  Index-based,
//  so the container's storage type never leaks into its interface -- it only
//  has to expose operator[] and a count.  Constness is carried by C, so the
//  same template serves const iteration (C = const Foo, D = const Bar) and
//  mutable iteration (C = Foo, D = Bar).
//
export template <class D, class C> class D_IndexIterator
{
public:
    using reference         = D*;
    using value_type        = D*;
    using difference_type   = std::ptrdiff_t;
    using iterator_concept  = std::forward_iterator_tag;
    using iterator_category = std::input_iterator_tag;

    D_IndexIterator() = default;
    D_IndexIterator(C* c, std::size_t i) : itsC(c), itsI(i) {};

    D* operator*() const
    {
        return &RequireFace<D>((*itsC)[itsI], "Iterate<D>", "element "+std::to_string(itsI));
    }
    D_IndexIterator& operator++()    {++itsI; return *this;}
    D_IndexIterator  operator++(int) {D_IndexIterator t(*this); ++itsI; return t;}

    bool operator==(const D_IndexIterator&) const = default;
private:
    C*          itsC=nullptr;
    std::size_t itsI=0;
};

export template <class D, class C> class D_IndexProxy
{
public:
    D_IndexProxy(C* c, std::size_t n) : itsC(c), itsN(n) {};
    D_IndexIterator<D,C> begin() const {return D_IndexIterator<D,C>(itsC,0);}
    D_IndexIterator<D,C> end  () const {return D_IndexIterator<D,C>(itsC,itsN);}
private:
    C*          itsC;
    std::size_t itsN;
};


} // namespace qchem