// File: src/WaveFunction/tests/EigenRowsUT.C  The level-table ROWS (D10).  Each test below is a bug that was
// previously found only by reading a run log (CleanupHistory2 D10, 2026-08-08/10) -- now a property of a value.
#include "gtest/gtest.h"
#include <memory>

import qchem.WaveFunction.EigenRows;
import qchem.Symmetry.Atom.Internal.SphericalQNs;   // Yl: a constructible atomic symmetry label

using namespace qchem;
using namespace qchem::WaveFunction;
using qchem::Orbitals::EnergyLevel;
using qchem::Orbitals::EnergyLevels;

namespace
{
sym_t Sym(size_t l) { return std::make_shared<const Symmetry::Atom::Internal::Yl>(l); }
EnergyLevel Level(double e, double occ, int degen, size_t n, Spin ms, size_t l) { return EnergyLevel(e, occ, degen, Orbital_QNs(n, ms, Sym(l))); }
EnergyLevels Levels(std::initializer_list<EnergyLevel> ls) { EnergyLevels els; for (const auto& l : ls) els.insert(l); return els; }
}

TEST(EigenRows, OccupationCellKeepsAFractionalOccupationFractional)
{
    EXPECT_EQ(OccupationCell(2.0, 1), "2/1");
    EXPECT_EQ(OccupationCell(0.0, 3), "0/3");
    EXPECT_EQ(OccupationCell(0.996, 1), "1.00/1") << "a smeared 0.996 must show its decimals, not round to an integer configuration";
    EXPECT_EQ(OccupationCell(0.004, 1), "0.00/1") << "...nor 0.004 to \"0/1\"";
    EXPECT_NE(OccupationCell(0.996, 1), "1/1");
}

// The 2026-08-08 bug: the unpolarized table stopped at the first empty level, which under MOM hides a hole BELOW an
// occupied level.  It must run to the highest occupied level and only then stop.
TEST(EigenRows, UnpolarizedTableRunsPastAHoleToTheHighestOccupiedLevel)
{
    const EnergyLevels els=Levels({ Level(-1.29, 0.0, 1, 1, Spin::None, 0),    // an EMPTY level below...
                                    Level(-0.50, 2.0, 1, 2, Spin::None, 0),    // ...an occupied one
                                    Level( 0.75, 0.0, 1, 3, Spin::None, 0),    // a virtual past the frontier
                                    Level( 0.90, 0.0, 1, 4, Spin::None, 0) });
    const auto rows=UnpolarizedEigenRows(els);
    ASSERT_EQ(rows.size(), 2u) << "hole + HOMO kept, the first virtual past the frontier ends the table";
    EXPECT_EQ(rows[0].occ, "0/1");
    EXPECT_EQ(rows[1].occ, "2/1");
}

TEST(EigenRows, UnpolarizedTableStopsByOccupationNotByEnergySign)
{
    // A metal's occupied levels can be POSITIVE (arbitrary energy zero): the old `e>0 => stop` hid all of them.
    const EnergyLevels els=Levels({ Level(0.10, 2.0, 1, 1, Spin::None, 0), Level(0.30, 2.0, 1, 2, Spin::None, 0),
                                    Level(0.50, 0.0, 1, 3, Spin::None, 0) });
    EXPECT_EQ(UnpolarizedEigenRows(els).size(), 2u);
}

// The 2026-08-10 bug (MnO run 29): an ABSENT channel's energy was filled from the other channel, so a row read as a
// level empty at an energy where the opposite spin is occupied, with the splitting printing exactly 0.00000000.
TEST(EigenRows, AnAbsentChannelPrintsDashesNeverTheOtherChannelsNumber)
{
    const EnergyLevels up=Levels({ Level(-0.60, 1.0, 1, 1, Spin::Up, 0) });
    const EnergyLevels dn=Levels({});                                          // the down channel has no such level
    const auto rows=PolarizedEigenRows(up, dn);
    ASSERT_EQ(rows.size(), 1u);
    EXPECT_EQ(rows[0].eUp, "-0.60000000");
    EXPECT_EQ(rows[0].occDn, "--");
    EXPECT_EQ(rows[0].eDn,   "--") << "not the up energy";
    EXPECT_EQ(rows[0].dE,    "--") << "no splitting is computed from a level that does not exist";
    EXPECT_TRUE(rows[0].dnDim);
}

TEST(EigenRows, ExchangeSplittingIsUpMinusDown)
{
    const EnergyLevels up=Levels({ Level(-0.60, 1.0, 1, 1, Spin::Up,   0) });
    const EnergyLevels dn=Levels({ Level(-0.45, 0.0, 1, 1, Spin::Down, 0) });
    const auto rows=PolarizedEigenRows(up, dn);
    ASSERT_EQ(rows.size(), 1u) << "the two combined entries are ONE (n,sym) row";
    EXPECT_EQ(rows[0].dE, "-0.15000000");
    EXPECT_EQ(rows[0].occUp, "1/1");
    EXPECT_EQ(rows[0].occDn, "0/1");
    EXPECT_TRUE(rows[0].dnDim);
}

// A doubly-empty level BELOW the frontier is a HOLE and must be kept; one ABOVE it is a virtual and is dropped.
TEST(EigenRows, ADoublyEmptyLevelIsKeptBelowTheFrontierAndDroppedAbove)
{
    const EnergyLevels up=Levels({ Level(-0.80, 0.0, 1, 1, Spin::Up, 0), Level(-0.60, 1.0, 1, 2, Spin::Up, 0), Level(0.40, 0.0, 1, 3, Spin::Up, 0) });
    const EnergyLevels dn=Levels({ Level(-0.80, 0.0, 1, 1, Spin::Down, 0), Level(-0.55, 1.0, 1, 2, Spin::Down, 0), Level(0.40, 0.0, 1, 3, Spin::Down, 0) });
    const auto rows=PolarizedEigenRows(up, dn);
    ASSERT_EQ(rows.size(), 2u) << "the hole at -0.80 and the occupied level; the virtual at +0.40 is dropped";
    EXPECT_EQ(rows[0].occUp, "0/1");
    EXPECT_EQ(rows[1].occUp, "1/1");
}

TEST(EigenRows, SmearedOccupationsStayFractionalInThePolarizedTableToo)
{
    const EnergyLevels up=Levels({ Level(-0.5, 0.996, 1, 1, Spin::Up,   0) });
    const EnergyLevels dn=Levels({ Level(-0.4, 0.004, 1, 1, Spin::Down, 0) });
    const auto rows=PolarizedEigenRows(up, dn);
    ASSERT_EQ(rows.size(), 1u);
    EXPECT_EQ(rows[0].occUp, "1.00/1");
    EXPECT_EQ(rows[0].occDn, "0.00/1");
}

// D10's open remainder (CleanCode, user 2026-10-02): rows were PAIRED by (n, symmetry), but n indexes a DEGENERATE GROUP
// and the exchange splitting REORDERS levels between the channels.  The O2 triplet (HF, no symmetry: SCFTrace's molecular
// golden): spin up has pi_u (2-fold) BELOW sigma_g, spin down has it ABOVE, so the old table printed up "7" beside "--" and
// down "6" alone, and paired pi_g with nothing like itself.  Degeneracy is the character both channels share.
TEST(EigenRows, PolarizedRowsPairLevelsOfTheSameDegeneracyAcrossAnExchangeReordering)
{
    const EnergyLevels up=Levels({ Level(-1.21, 1.0, 1, 4, Spin::Up, 0),                                  // sigma
                                   Level(-0.85, 2.0, 2, 5, Spin::Up, 0),                                  // pi_u
                                   Level(-0.77, 1.0, 1, 7, Spin::Up, 0),                                  // sigma_g
                                   Level(-0.56, 2.0, 2, 8, Spin::Up, 0),                                  // pi_g, both occupied
                                   Level( 0.60, 0.0, 1, 10, Spin::Up, 0) });                              // sigma_u*
    const EnergyLevels dn=Levels({ Level(-1.00, 1.0, 1, 4, Spin::Down, 0),
                                   Level(-0.70, 1.0, 1, 5, Spin::Down, 0),                                // sigma_g, now BELOW pi_u
                                   Level(-0.58, 2.0, 2, 6, Spin::Down, 0),                                // pi_u
                                   Level( 0.10, 0.0, 2, 8, Spin::Down, 0),                                // pi_g, empty
                                   Level( 0.70, 0.0, 1, 10, Spin::Down, 0) });
    const auto rows=PolarizedEigenRows(up, dn);
    ASSERT_EQ(rows.size(), 4u) << "sigma, pi_u, sigma_g, pi_g; the doubly-empty sigma_u* is past the frontier";
    EXPECT_EQ(rows[0].dE, "-0.21000000");
    EXPECT_EQ(rows[1].eUp, "-0.85000000"); EXPECT_EQ(rows[1].eDn, "-0.58000000") << "pi_u with pi_u, across the reordering";
    EXPECT_EQ(rows[1].occUp, "2/2");       EXPECT_EQ(rows[1].occDn, "2/2");
    EXPECT_EQ(rows[2].eUp, "-0.77000000"); EXPECT_EQ(rows[2].eDn, "-0.70000000") << "sigma_g with sigma_g";
    EXPECT_EQ(rows[3].eUp, "-0.56000000"); EXPECT_EQ(rows[3].eDn, "0.10000000");
    EXPECT_EQ(rows[3].occUp, "2/2");       EXPECT_EQ(rows[3].occDn, "0/2");
    for (const auto& r : rows) EXPECT_NE(r.eUp, "--") << "every level here has a partner";
}

// A degeneracy only ONE channel has (a pair the other channel splits) has no partner: it prints "--" opposite, never
// beside a level of another degeneracy.
TEST(EigenRows, ADegenerateGroupTheOtherChannelSplitsPrintsAlone)
{
    const EnergyLevels up=Levels({ Level(-0.50, 2.0, 2, 2, Spin::Up, 0) });
    const EnergyLevels dn=Levels({ Level(-0.46, 1.0, 1, 2, Spin::Down, 0), Level(-0.44, 1.0, 1, 3, Spin::Down, 0) });
    const auto rows=PolarizedEigenRows(up, dn);
    ASSERT_EQ(rows.size(), 3u);
    EXPECT_EQ(rows[0].eUp, "-0.50000000"); EXPECT_EQ(rows[0].eDn, "--");
    EXPECT_EQ(rows[1].eUp, "--");          EXPECT_EQ(rows[1].eDn, "-0.46000000");
    EXPECT_EQ(rows[2].eUp, "--");          EXPECT_EQ(rows[2].eDn, "-0.44000000");
}

// A merge must leave the two views of the levels AGREEING (CleanCode row, lane G 2026-12-07): the energy multimap fused a
// degenerate partner into its host, but the (n,sym) map kept the host's unmerged copy and never learned the partner, so a lookup
// answered a 2-fold level as 1/1 and a partner's QNs as absent.  The invariant, over EVERY member: the level a member's QNs find is
// the energy map's level holding it.
TEST(EnergyLevels, AToleranceMergeLeavesEveryMembersLookupOnTheMergedLevel)
{
    const Orbital_QNs p1(1, Spin::Up, Sym(1)), p2(2, Spin::Up, Sym(1)), p3(3, Spin::Up, Sym(1)), s(1, Spin::Up, Sym(0));
    EnergyLevels els;
    els.insert(EnergyLevel(-0.50, 1.0, 1, p1));
    els.insert(EnergyLevel(-0.90, 1.0, 1, s));                 // another irrep, far away: never merged
    for (const EnergyLevel& partner : {EnergyLevel(-0.50+1e-9, 1.0, 1, p2), EnergyLevel(-0.50-1e-9, 0.0, 1, p3)})
    {
        EnergyLevels one; one.insert(partner);
        els.merge(one, 1e-6);                                   // two partners, merged one at a time: every earlier member must follow
    }
    for (const auto& [e,level] : els)
    {
        const EnergyLevel* found=els.FindOrNull(level.qns);
        ASSERT_NE(found, nullptr) << "a level's own QNs find it";
        EXPECT_EQ(found->degen, level.degen) << level.qns.Label();
        EXPECT_EQ(found->occ,   level.occ)   << level.qns.Label();
    }
    for (const Orbital_QNs& member : {p1, p2, p3})
    {
        const EnergyLevel* found=els.FindOrNull(member);
        ASSERT_NE(found, nullptr) << "a merged partner's QNs find the level holding it: " << member.Label();
        EXPECT_EQ(found->degen, 3) << member.Label();
        EXPECT_EQ(found->occ,   2.0) << member.Label();
    }
    const EnergyLevel* lone=els.FindOrNull(s);
    ASSERT_NE(lone, nullptr);
    EXPECT_EQ(lone->degen, 1) << "an unmerged level is untouched";
}
