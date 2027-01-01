// File: Symmetry/tests/ListedOperationsUT.C  The operations that a file lists: the notation, what is no operation, where they take an atom, the centring, and the comparison
// with the crystal's own.
#include <gtest/gtest.h>
#include <cmath>
#include <string>
#include <vector>
import qchem.Symmetry.Lattice_3D.ListedOperations;
import qchem.Blaze;

using namespace qchem;
using Symmetry::StructureSymmetry;
using Symmetry::Lattice_3D::ListedOperations;

namespace
{
const rmat3_t kCube(10,0,0, 0,10,0, 0,0,10);
const std::vector<std::string> kFaces{"x,y,z", "x,1/2+y,1/2+z", "1/2+x,y,1/2+z", "1/2+x,1/2+y,z"};

ListedOperations Make(const std::vector<std::string>& ops)
{
    const auto read=ListedOperations::Read(ops);
    if (!read) throw std::runtime_error(read.Error());
    return read.Value();
}
void ExpectAt(const rvec3_t& got, const rvec3_t& want, const std::string& what)
{
    EXPECT_NEAR(got.x, want.x, 1e-12) << what;
    EXPECT_NEAR(got.y, want.y, 1e-12) << what;
    EXPECT_NEAR(got.z, want.z, 1e-12) << what;
}
}

//! Each text against the point that it takes (0.11, 0.23, 0.37) to, worked out by hand.
TEST(ListedOperations, ReadsEveryWayOfWritingAnOperation)
{
    const struct {std::string text; rvec3_t image;} cases[]={
        {"x,1/2+y,-z+1/2",        {0.11, 0.73, 0.13}},
        {"-x+y, -x, z+1/3",       {0.12, 0.89, 0.37+1.0/3}},
        {"+x,+y,+z+1/4",          {0.11, 0.23, 0.62}},
        {"Y,X,-Z",                {0.23, 0.11, 0.63}},
        {"0.5-x , y - 0.25, z",   {0.39, 0.98, 0.37}},
        {"z,x,y",                 {0.37, 0.11, 0.23}},
        {"x-y,x,z+5/6",           {0.88, 0.11, 0.37+5.0/6-1}},
        {"1*x,-1*y,--z+1/8+1/8",  {0.11, 0.77, 0.62}},
        {"2x-x,y-y+y,z",          {0.11, 0.23, 0.37}},
        {"x+1,y-2,-1/2-z",        {0.11, 0.23, 0.13}}};
    for (const auto& c : cases)
    {
        const auto places=Make({"x,y,z", c.text}).Places({0.11,0.23,0.37}, kCube, 1e-6);
        const bool staysInPlace=norm(c.image-rvec3_t(0.11,0.23,0.37))<1e-12;
        ASSERT_EQ(places.size(), staysInPlace ? 1u : 2u) << c.text;
        ExpectAt(places.front(), {0.11,0.23,0.37}, c.text);
        ExpectAt(places.back(), c.image, c.text);
    }
}

TEST(ListedOperations, WhatIsNoOperationIsNamed)
{
    const struct {std::string text, says;} cases[]={
        {"x,y",         "symmetry operation 'x,y' does not have three components"},
        {"x,y,z,+1",    "symmetry operation 'x,y,z,+1' does not have three components"},
        {"",            "symmetry operation '' does not have three components"},
        {"x,,z",        "symmetry operation 'x,,z' has an empty component"},
        {"x,y,w",       "symmetry operation 'x,y,w': cannot read 'w'"},
        {"x,y,z+",      "symmetry operation 'x,y,z+': cannot read 'z+'"},
        {"x,y,z+1/0",   "symmetry operation 'x,y,z+1/0': '1/0' is not a number"},
        {"x,y,z+1/",    "symmetry operation 'x,y,z+1/': '1/' is not a number"},
        {"x,y,z+1/2/3", "symmetry operation 'x,y,z+1/2/3': '1/2/3' is not a number"},
        {"x,y,z+1.2.3", "symmetry operation 'x,y,z+1.2.3': '1.2.3' is not a number"},
        {"x/2,y,z",     "symmetry operation 'x/2,y,z': '/2' is not a number"},
        {"x,y,1/2",     "symmetry operation 'x,y,1/2' does not keep the volume: its determinant is 0"},
        {"2x,y,z",      "symmetry operation '2x,y,z' does not keep the volume: its determinant is 2"}};
    for (const auto& c : cases)
    {
        const auto read=ListedOperations::Read({"x,y,z", c.text});
        ASSERT_FALSE(read) << c.text;
        EXPECT_EQ(read.Error(), c.says);
    }
    for (const std::vector<std::string>& none : std::vector<std::vector<std::string>>{{}, {"-x,-y,-z"}, {"x,y,z+1/2"}})
    {
        const auto read=ListedOperations::Read(none);
        ASSERT_FALSE(read);
        EXPECT_EQ(read.Error(), "its symmetry operations do not include x,y,z");
    }
    EXPECT_TRUE(ListedOperations::Read({"-x,-y,-z", "x+1,y,z"})) << "the identity, a lattice vector further, and not first";
}

//! The distance that makes two images one place is a length in the crystal, across the edge of the cell too; the first image stays.
TEST(ListedOperations, ImagesThatMeetAreOnePlace)
{
    const ListedOperations mirror=Make({"x,y,z", "x,y,-z"});
    EXPECT_EQ(mirror.Places({0.1,0.2,0.0}, kCube, 1e-6).size(), 1u);
    EXPECT_EQ(mirror.Places({0.1,0.2,0.5}, kCube, 1e-6).size(), 1u) << "1/2 and -1/2 differ by a lattice vector";
    EXPECT_EQ(mirror.Places({0.1,0.2,0.3}, kCube, 1e-6).size(), 2u);
    const auto near=mirror.Places({0.1,0.2,0.0004}, kCube, 0.01);                         // 0.008 bohr apart
    ASSERT_EQ(near.size(), 1u);
    ExpectAt(near[0], {0.1,0.2,0.0004}, "the first of the two");
    EXPECT_EQ(mirror.Places({0.1,0.2,0.0004}, kCube, 0.007).size(), 2u);
    EXPECT_EQ(mirror.Places({0.1,0.2,0.0004}, rmat3_t(10,0,0, 0,10,0, 0,0,20), 0.01).size(), 2u) << "twice as far apart in a cell twice as long";
    ExpectAt(Make({"x,y,z"}).Places({-0.25,1.5,1.0}, kCube, 1e-6)[0], {0.75,0.5,0.0}, "brought into the cell");
    EXPECT_EQ(Make(kFaces).Places({0,0,0}, kCube, 1e-6).size(), 4u);
}

TEST(ListedOperations, TheCentringIsWhatTranslatesOnly)
{
    EXPECT_TRUE(Make({"x,y,z", "-x,-y,-z", "-x,y+1/2,-z+1/2"}).Centrings().empty()) << "a screw axis translates, and turns as well";
    EXPECT_TRUE(Make({"x,y,z", "x+1,y,z-1"}).Centrings().empty()) << "a lattice vector";
    std::vector<std::string> twice=kFaces;
    for (const char* more : {"-x,-y,-z", "x,y-1/2,z+1/2", "-x,1/2-y,1/2-z"}) twice.push_back(more);
    const auto centrings=Make(twice).Centrings();
    ASSERT_EQ(centrings.size(), 3u) << "each once";
    ExpectAt(centrings[0], {0,0.5,0.5}, "1");
    ExpectAt(centrings[1], {0.5,0,0.5}, "2");
    ExpectAt(centrings[2], {0.5,0.5,0}, "3");
}

//! Rocksalt, in the file's cube and in the primitive cell.  The rotations of a face-centred cube are whole numbers in both, and other numbers in each.
TEST(ListedOperations, TheListedRotationsAgainstTheCrystals)
{
    const double h=5;
    const rmat3_t primitive(0,h,h, h,0,h, h,h,0);
    const auto inCube=StructureSymmetry::Detect(kCube, {12,12,12,12, 8,8,8,8},
        {{0,0,0},{0,0.5,0.5},{0.5,0,0.5},{0.5,0.5,0}, {0.5,0.5,0.5},{0.5,0,0},{0,0.5,0},{0,0,0.5}}, 1e-3);
    const auto inPrimitive=StructureSymmetry::Detect(primitive, {12,8}, {{0,0,0},{0.5,0.5,0.5}}, 1e-3);

    std::vector<std::string> all;                                       // the 48 of the cube, with the centring
    const std::string axes[]={"x","y","z"};
    const int orders[6][3]={{0,1,2},{1,2,0},{2,0,1},{1,0,2},{0,2,1},{2,1,0}};
    for (const std::array<std::string,3>& t : std::vector<std::array<std::string,3>>{{"","",""},{"","+1/2","+1/2"},{"+1/2","","+1/2"},{"+1/2","+1/2",""}})
        for (const auto& o : orders) for (int s=0;s<8;s++)
            all.push_back(((s&1) ? "-" : "")+axes[o[0]]+t[0]+","+((s&2) ? "-" : "")+axes[o[1]]+t[1]+","+((s&4) ? "-" : "")+axes[o[2]]+t[2]);
    ASSERT_EQ(all.size(), 192u);

    const struct {const char* name; const StructureSymmetry& crystal; rmat3_t B;} cells[]={{"cube", *inCube, kCube}, {"primitive", *inPrimitive, primitive}};
    for (const auto& c : cells)
    {
        const auto full=Make(all).CompareRotations(kCube, c.crystal, c.B);
        EXPECT_EQ(full.listed, 48u) << c.name;
        EXPECT_EQ(full.detected, 48u) << c.name;
        EXPECT_TRUE(full.Agree()) << c.name;
        const auto few=Make({"x,y,z", "-x,-y,-z", "-x,1/2-y,1/2-z", "-y,x,z"}).CompareRotations(kCube, c.crystal, c.B);
        EXPECT_EQ(few.listed, 3u) << c.name << ": the two inversions are one rotation";
        EXPECT_TRUE(few.allFound) << c.name;
        EXPECT_FALSE(few.Agree()) << c.name << ": the crystal has more";
        const auto wrong=Make({"x,y,z", "-y,x-y,z", "-x+y,-x,z"}).CompareRotations(kCube, c.crystal, c.B);   // a hexagonal cell's third of a turn
        EXPECT_EQ(wrong.listed, 3u) << c.name;
        EXPECT_FALSE(wrong.allFound) << c.name;
        EXPECT_FALSE(wrong.Agree()) << c.name;
    }
    // As many as the crystal has, and not the same ones.
    const rmat3_t box(10,0,0, 0,11,0, 0,0,12);
    const auto crystal=StructureSymmetry::Detect(box, {12,8}, {{0,0,0},{0.1,0,0}}, 1e-3);                    // the axis x and two mirrors
    const auto along=Make({"x,y,z", "-x,-y,z", "-x,y,z", "x,-y,z"}).CompareRotations(box, *crystal, box);
    EXPECT_EQ(along.listed, along.detected);
    EXPECT_FALSE(along.Agree());
    EXPECT_TRUE(Make({"x,y,z", "x,-y,-z", "x,y,-z", "x,-y,z"}).CompareRotations(box, *crystal, box).Agree());
}
