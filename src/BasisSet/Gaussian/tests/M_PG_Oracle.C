// File: src/BasisSet/Gaussian/tests/M_PG_Oracle.C
// Thrash PG's M&D primitive integrals against an independent oracle (gbasis, theochem).
//
// reference_integrals.json (tools/oracle/generate_reference.py) holds primitive Cartesian integrals
// from gbasis -- a pure-Python analytic engine, independent of our M&D -- normalized so each Cartesian
// component has unit self-overlap.  PG is UNnormalized + applies the same per-component normalization,
// so we compare  GetNorm(pa)*GetNorm(pb)*Integrate(raw) == oracle.  Each element carries its (lx,ly,lz)
// powers, so matching is ordering-agnostic.  This is the independent check the PG-vs-PG guard cannot
// give (it would miss a bug shared by both M&D trees) -- the gate before scrubbing old PG.
#include "gtest/gtest.h"
#include <nlohmann/json.hpp>
#include <fstream>
#include <filesystem>
#include <cmath>
#include <functional>
#include <vector>

import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;   // GaussianRF named kernels
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization; // Polarization
import qchem.Structure;                                                     // Molecule, Atom, Structure
import qchem.Types;                                                       // rvec3_t
import qchem.BasisSet.Internal.PrimitiveStore;   // S5: the store the kernels take (an Internal module: imported directly, never re-exported)
using namespace qchem;

//! The PrimitiveStore these direct kernel calls look up in (S5: every looking-up kernel takes one).  One per test file, single-threaded.
static const qchem::BasisSet::PrimitiveStore& TestStore() {static const qchem::BasisSet::PrimitiveStore s; return s;}


#ifndef ORACLE_DATA_PATH
#error "ORACLE_DATA_PATH must be defined by CMake"
#endif
using json = nlohmann::json;
namespace PG = ::qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD;
using PG::GaussianRF;
using PG::Polarization;

static const double TOL = 1e-9;

static GaussianRF makeLMultiplet(const json& s)
{
    auto c = s["center"];
    return GaussianRF(s["alpha"].get<double>(), rvec3_t(c[0],c[1],c[2]), s["L"].get<int>());
}
static Polarization pol(const json& p) { return Polarization(p[0],p[1],p[2]); }

static json loadRef()
{
    std::ifstream f(std::filesystem::path(ORACLE_DATA_PATH) / "reference_integrals.json");
    EXPECT_TRUE(f) << "reference_integrals.json missing -- run tools/oracle/generate_reference.py";
    json d; f >> d; return d;
}

// Shared driver for the 2-centre sections (overlap/kinetic/nuclear).  `kern` is the named radial kernel
// to exercise (a.Overlap2C/Grad2/Nuclear); `factor` reconciles any sign/scale convention.
using Kernel2C = std::function<double(const GaussianRF&, const GaussianRF&, const Polarization&, const Polarization&)>;
static void check2C(const json& section, const char* name, Kernel2C kern, double factor)
{
    size_t n=0, fails=0; double maxerr=0;
    for (const auto& rec : section)
    {
        GaussianRF a = makeLMultiplet(rec["a"]), b = makeLMultiplet(rec["b"]);
        for (const auto& e : rec["elements"])
        {
            Polarization pa = pol(e["a"]), pb = pol(e["b"]);
            double got = a.GetNormalization(pa)*b.GetNormalization(pb)*kern(a,b,pa,pb)*factor;
            double ref = e["value"].get<double>();
            double err = std::fabs(got-ref); maxerr = std::max(maxerr,err); ++n;
            if (err>TOL && fails<6)
                ADD_FAILURE() << name << " mismatch a=" << rec["a"] << " b=" << rec["b"]
                              << " pa=" << e["a"] << " pb=" << e["b"]
                              << " pg1=" << got << " oracle=" << ref << " err=" << err;
            if (err>TOL) ++fails;
        }
    }
    std::cout << "[oracle] " << name << ": " << n << " elements, " << fails
              << " > " << TOL << ", max err=" << maxerr << std::endl;
    EXPECT_EQ(fails,0u); EXPECT_GT(n,0u);
}

TEST(M_PG_Oracle, overlap)
{
    check2C(loadRef()["overlap"], "overlap",
            [](const GaussianRF& a, const GaussianRF& b, const Polarization& pa, const Polarization& pb)
              {return a.Overlap2C(TestStore(),b,pa,pb);}, 1.0);
}

TEST(M_PG_Oracle, kinetic)
{
    // PG's 'Grad2' is the bare -nabla^2 (= 2x the -1/2 nabla^2 kinetic; the 1/2 lives in the
    // Hamiltonian), so kinetic = 0.5 * Grad2.  Verified: PG/oracle == 2.0 exactly across the sweep.
    check2C(loadRef()["kinetic"], "kinetic",
            [](const GaussianRF& a, const GaussianRF& b, const Polarization& pa, const Polarization& pb)
              {return a.Grad2(TestStore(),b,pa,pb);}, 0.5);
}

TEST(M_PG_Oracle, nuclear)
{
    json d = loadRef();
    Molecule mol;                                       // nuclei matching the generator's NUCLEI
    for (const auto& nuc : d["nuclei"])
    {
        auto c = nuc["center"];
        mol.Insert(Site{(int)nuc["Z"].get<double>(), Vector3D<double>(c[0],c[1],c[2])});
    }
    check2C(d["nuclear"], "nuclear",
            [&mol](const GaussianRF& a, const GaussianRF& b, const Polarization& pa, const Polarization& pb)
                  {return a.Nuclear(TestStore(),b,pa,pb,&mol);}, 1.0);
}

TEST(M_PG_Oracle, eri)
{
    json d = loadRef();
    size_t n=0, fails=0; double maxerr=0;
    for (const auto& rec : d["eri"])
    {
        GaussianRF a=makeLMultiplet(rec["a"]), b=makeLMultiplet(rec["b"]), c=makeLMultiplet(rec["c"]), e=makeLMultiplet(rec["d"]);
        for (const auto& el : rec["elements"])
        {
            Polarization pa=pol(el["a"]), pb=pol(el["b"]), pc=pol(el["c"]), pd=pol(el["d"]);
            double norm = a.GetNormalization(pa)*b.GetNormalization(pb)
                        * c.GetNormalization(pc)*e.GetNormalization(pd);
            double got = norm * e.Repulsion4C(TestStore(),a,b,c, pa,pb,pc,pd);   // this=d (4th centre)
            double ref = el["value"].get<double>();
            double err = std::fabs(got-ref); maxerr=std::max(maxerr,err); ++n;
            if (err>TOL && fails<6)
                ADD_FAILURE() << "eri mismatch (" << el["a"] << el["b"] << "|" << el["c"] << el["d"]
                              << ") pg1=" << got << " oracle=" << ref << " err=" << err;
            if (err>TOL) ++fails;
        }
    }
    std::cout << "[oracle] eri: " << n << " elements, " << fails << " > " << TOL
              << ", max err=" << maxerr << std::endl;
    EXPECT_EQ(fails,0u); EXPECT_GT(n,0u);
}

// 3-centre (DFT): the named kernel is called on the third centre c, with a,b as args.
using Kernel3C = std::function<double(const GaussianRF&, const GaussianRF&, const GaussianRF&,
                                      const Polarization&, const Polarization&, const Polarization&)>;
static void check3C(const json& section, const char* name, Kernel3C kern)
{
    size_t n=0, fails=0; double maxerr=0;
    for (const auto& rec : section)
    {
        GaussianRF a=makeLMultiplet(rec["a"]), b=makeLMultiplet(rec["b"]), c=makeLMultiplet(rec["c"]);
        for (const auto& el : rec["elements"])
        {
            Polarization pa=pol(el["a"]), pb=pol(el["b"]), pc=pol(el["c"]);
            double norm = a.GetNormalization(pa)*b.GetNormalization(pb)*c.GetNormalization(pc);
            double got = norm * kern(c, a, b, pa, pb, pc);   // this=c
            double ref = el["value"].get<double>();
            double err = std::fabs(got-ref); maxerr=std::max(maxerr,err); ++n;
            if (err>TOL && fails<6)
                ADD_FAILURE() << name << " mismatch a=" << rec["a"] << " b=" << rec["b"] << " c=" << rec["c"]
                              << " pa=" << el["a"] << " pb=" << el["b"] << " pc=" << el["c"]
                              << " pg1=" << got << " oracle=" << ref << " err=" << err;
            if (err>TOL) ++fails;
        }
    }
    std::cout << "[oracle] " << name << ": " << n << " elements, " << fails << " > " << TOL
              << ", max err=" << maxerr << std::endl;
    EXPECT_EQ(fails,0u); EXPECT_GT(n,0u);
}

TEST(M_PG_Oracle, overlap3c)
{
    check3C(loadRef()["overlap3c"], "overlap3c",
            [](const GaussianRF& c, const GaussianRF& a, const GaussianRF& b,
               const Polarization& pa, const Polarization& pb, const Polarization& pc)
              {return c.Overlap3C(TestStore(),a,b,pa,pb,pc);});
}
TEST(M_PG_Oracle, repulsion3c)
{
    check3C(loadRef()["repulsion3c"], "repulsion3c",
            [](const GaussianRF& c, const GaussianRF& a, const GaussianRF& b,
               const Polarization& pa, const Polarization& pb, const Polarization& pc)
              {return c.Repulsion3C(TestStore(),a,b,pa,pb,pc);});
}

// The two-centre Coulomb kernel has no section in the reference file.  It is checked through the three-centre one, which has: (a 1|c) with a constant for
// the second function (an s function whose exponent is next to zero) is (a|c).
TEST(M_PG_Oracle, repulsion2c_IsTheThreeCentreKernelWithAConstant)
{
    const Polarization s(0,0,0);
    const GaussianRF one(1e-14, rvec3_t(0,0,0), 0);
    double worst=0.0;
    for (int la=0;la<=3;la++) for (int lc=0;lc<=3;lc++) for (const rvec3_t& C : {rvec3_t(0,0,0), rvec3_t(0.3,-0.8,1.5)}) for (double alpha : {0.3,4.0})
    {
        const GaussianRF a(alpha, rvec3_t(0,0,0), la), c(0.9, C, lc);
        auto components=[](int l){ std::vector<Polarization> p; for (int x=l;x>=0;x--) for (int y=l-x;y>=0;y--) p.push_back({x,y,l-x-y}); return p; };
        for (const Polarization& pa : components(la)) for (const Polarization& pc : components(lc))
        {
            const double norm=a.GetNormalization(pa)*c.GetNormalization(pc);
            const double two=norm*a.Repulsion2C(TestStore(),c,pa,pc), three=norm*c.Repulsion3C(TestStore(),a,one,pa,s,pc);
            worst=std::max(worst, std::fabs(two-three));
            EXPECT_NEAR(two, three, 1e-10) << "l " << la << "," << lc << " exponent " << alpha;
        }
    }
    std::cout << "[oracle] repulsion2c: worst difference from the three-centre kernel " << worst << std::endl;
}
