// File: Common/Iterators.C  Range-based iteration over a container with indexed read access.

//! \brief qchem.Iterators: range-for over a container that offers only \c operator[](size_t), as its elements or as one of their faces.
//! \ingroup qcCommon
//!
//! A container keeps its storage private and hands out ranges built from its index operator.  The plain range yields each element as
//! \c operator[] returns it; the \c D range casts each element to the face \c D, and an element without that face throws
//! \c FaceMissing naming its index.  Both model \c std::forward_iterator, so they also drive the \c std::views adaptors.
//!
//! \par What a container must offer
//! \c operator[](size_t) (\c Indexed), and for the \c D range one that returns a pointer to a class with virtual functions (\c IndexedFaces).
//! Both are checked where the range is named, so the container must be complete there: inside its own class write <tt>auto Iterate() const
//! {...}</tt>, as the sample does.  A spelled-out return type is refused, as if the container had no \c operator[].
//!
//! \anchor Iterators_usage
//! \par Usage
//! \include Common/examples/Iterators.C
export module qchem.Iterators;
import std.compat;
import qchem.FaceMissing;   // RequireFace: Iterate<D> over an element that is not a D says which element

namespace qchem {

// User 2026-12-27 ("Yes, include them").
//! \brief A container read by position: \c c[i] takes a \c size_t and returns something.
export template <class C> concept Indexed = requires(C& c, std::size_t i) { {c[i]} -> std::destructible; };

// Whether an ELEMENT has the face is a fact about the object, so that check stays at run time (FaceMissing).
//! \brief An \c Indexed container whose elements can be cast to the face \a D: \c c[i] is a pointer to a class with virtual functions.
export template <class C, class D> concept IndexedFaces = Indexed<C> && std::is_class_v<D>
    && std::is_pointer_v<std::remove_cvref_t<decltype(std::declval<C&>()[std::size_t{}])>>
    && std::is_polymorphic_v<std::remove_pointer_t<std::remove_cvref_t<decltype(std::declval<C&>()[std::size_t{}])>>>;

//! \brief The iterator \c IndexProxy hands out: position \a i in a container \a C, read through \c C::operator[](size_t).
//!
//! The container's storage stays private: this only ever calls \c operator[], so a Structure or a BasisSet can keep its elements in a
//! vector, a deque, or make them on the fly.  It models \c std::forward_iterator, so it drives range-for and the C++20 range adaptors
//! (\c views::filter, \c views::transform, ...).  An element comes back by value (usually a pointer), so \c iterator_category is input.
//!
//! \ref Iterators_usage "Sample"
export template <Indexed C> class IndexIterator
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

//! \brief A range over the \a n elements of a container, each exactly as its \c operator[] returns it: what a no-cast \c Iterate() returns.
//! Constness is carried by \a C (\c IndexProxy<const BasisSet>).  It borrows the container: use it while the container lives.
//!
//! \ref Iterators_usage "Sample"
export template <Indexed C> class IndexProxy
{
public:
    IndexProxy(C* c, std::size_t n) : itsC(c), itsN(n) {};
    IndexIterator<C> begin() const {return IndexIterator<C>(itsC,0);}
    IndexIterator<C> end  () const {return IndexIterator<C>(itsC,itsN);}
private:
    C*          itsC;
    std::size_t itsN;
};

//! \brief The iterator \c D_IndexProxy hands out: \c IndexIterator, with each element cast to its face \a D.
//!
//! \c *it is \c RequireFace<D>, a checked cross-cast: an element without the face throws \c FaceMissing naming its index.  Constness is
//! carried by \a C and \a D, so one template serves const iteration (C = const Foo, D = const Bar) and mutable (C = Foo, D = Bar).
//!
//! \ref Iterators_usage "Sample"
export template <class D, IndexedFaces<D> C> class D_IndexIterator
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

//! \brief A range over the \a n elements of a container, each as its face \a D: what \c Iterate<D>() returns.  It borrows the container.
//!
//! \ref Iterators_usage "Sample"
export template <class D, IndexedFaces<D> C> class D_IndexProxy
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