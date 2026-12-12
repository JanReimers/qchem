// File: src/Common/tests/FaceMissing.C  RequireFace: the face, or a FaceMissing that says what, which, who and where.
#include "gtest/gtest.h"
#include <string>

import qchem.FaceMissing;

using namespace qchem;

namespace
{
struct Face  { virtual ~Face()=default; virtual int Answer() const=0; };
struct Other { virtual ~Other()=default; };
struct HasFace : public virtual Other, public virtual Face { int Answer() const override { return 42; } };
struct NoFace  : public virtual Other {};
}

TEST(FaceMissing, ARequiredFaceIsReturned)
{
    HasFace h;
    const Other& o=h;
    EXPECT_EQ(RequireFace<Face>(o, "caller").Answer(), 42);
    EXPECT_EQ(RequireFace<Face>(&o, "caller").Answer(), 42);
    Other& m=h;
    EXPECT_EQ(RequireFace<Face>(m, "caller").Answer(), 42);   // the mutable form
}

TEST(FaceMissing, AMissingFaceThrowsWithTheFourFacts)
{
    NoFace n;
    const Other& o=n;
    try
    {
        (void)RequireFace<Face>(o, "Ven_PP_Short", "basis \"dzvp\", block 3", "state a pseudopotential basis");
        FAIL() << "RequireFace returned a face the object does not have";
    }
    catch (const FaceMissing& e)
    {
        EXPECT_NE(e.Found().find("NoFace"), std::string::npos) << e.Found() << ": the DYNAMIC type, demangled";
        EXPECT_NE(e.Wanted().find("Face"), std::string::npos) << e.Wanted();
        EXPECT_EQ(e.Who(), "Ven_PP_Short");
        EXPECT_EQ(e.Context(), "basis \"dzvp\", block 3");
        const std::string w=e.what();
        EXPECT_NE(w.find("Ven_PP_Short"), std::string::npos) << w;
        EXPECT_NE(w.find("block 3"), std::string::npos) << w;
        EXPECT_NE(w.find("NoFace"), std::string::npos) << w;
        EXPECT_NE(w.find("-- To fix this, please state a pseudopotential basis"), std::string::npos) << w;
        EXPECT_EQ(w.find("N12_GLOBAL"), std::string::npos) << w << ": not mangled";
    }
}

TEST(FaceMissing, ANullPointerIsAMissingFace)
{
    const Other* none=nullptr;
    try { (void)RequireFace<Face>(none, "caller", "ctx"); FAIL(); }
    catch (const FaceMissing& e) { EXPECT_EQ(e.Found(), "a null pointer"); EXPECT_EQ(e.Context(), "ctx"); }
}

TEST(FaceMissing, ItIsALogicError)
{
    NoFace n;
    EXPECT_THROW((void)RequireFace<Face>(static_cast<const Other&>(n), "caller"), std::logic_error);
}
