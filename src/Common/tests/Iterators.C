// File: Common/tests/Iterators.C  What the index ranges accept, and what they promise (user 2026-12-27, "Yes, include them").
#include "gtest/gtest.h"
#include <iterator>
#include <string>
#include <vector>
import qchem.FaceMissing;
import qchem.Iterators;

using namespace qchem;

namespace
{
struct Face     {virtual ~Face()=default; virtual int Id() const=0;};
struct Special  : virtual Face    {virtual int Twice() const=0;};
struct Plain    : virtual Face    {int Id() const override {return 1;}};
struct Both     : virtual Special {int Id() const override {return 2;}  int Twice() const override {return 4;}};
class Container
{
public:
    const Face* operator[](size_t i) const {return i==0 ? static_cast<const Face*>(&itsBoth) : &itsPlain;}
    auto Iterate() const {return IndexProxy<const Container>(this,2);}
    template <class D> auto Iterate() const {return D_IndexProxy<const D,const Container>(this,2);}
private:
    Both  itsBoth;
    Plain itsPlain;
};
struct NoIndex {int i;};
template <class C>          concept HasRange    =requires {typename IndexProxy<C>;};
template <class D, class C> concept HasFaceRange=requires {typename D_IndexProxy<D,C>;};
}

static_assert( HasRange<const Container> && HasRange<const std::vector<int>>);
static_assert(!HasRange<const NoIndex>);
static_assert( HasFaceRange<const Special,const Container>);
static_assert(!HasFaceRange<const Special,const std::vector<int>>);         // an int has no faces
static_assert(!HasFaceRange<const Special,const std::vector<NoIndex*>>);    // nor has a class without virtual functions
static_assert(!HasFaceRange<int,const Container>);                          // and an int is no face
// The module page's promise, which is what lets the ranges drive std::views.
static_assert(std::forward_iterator<IndexIterator<const Container>>);
static_assert(std::forward_iterator<D_IndexIterator<const Special,const Container>>);

TEST(Iterators, TheFaceRangeThrowsAtTheElementWithoutTheFaceAndNamesIt)
{
    const Container c;
    int n=0;
    for (const Face* f : c.Iterate()) n+=f->Id();
    EXPECT_EQ(n, 3);

    auto faces=c.Iterate<Special>();
    auto it=faces.begin();
    EXPECT_EQ((*it)->Twice(), 4);
    ++it;
    try {(void)*it; FAIL() << "element 1 has no Special face";}
    catch (const FaceMissing& e) {EXPECT_NE(std::string(e.what()).find("element 1"), std::string::npos) << e.what();}
}

TEST(Iterators, BothRangesVisitEveryElementOnceInOrder)
{
    const Both a; const Plain b; const Both c;
    const std::vector<const Face*> v{&a,&b,&c};
    using C=const std::vector<const Face*>;
    std::vector<const Face*> seen, faces;
    for (const Face* f : IndexProxy<C>(&v,v.size()))        seen.push_back(f);
    for (const Face* f : D_IndexProxy<const Face,C>(&v,v.size())) faces.push_back(f);
    EXPECT_EQ(seen, v);
    EXPECT_EQ(faces, v);
}

TEST(Iterators, APostfixIncrementReturnsWhereItWas)
{
    const Both a; const Plain b;
    const std::vector<const Face*> v{&a,&b};
    using C=const std::vector<const Face*>;
    IndexIterator<C> i(&v,0);
    EXPECT_EQ(*i++, &a);
    EXPECT_EQ(*i,   &b);
    D_IndexIterator<const Face,C> j(&v,0);
    EXPECT_EQ(*j++, &a);
    EXPECT_EQ(*j,   &b);
}
