// File: src/Hamiltonian/tests/TermRoles.C  WHAT A TERM IS: the role set's algebra, and the XC functionals answering their own roles.
//
// The roles are the closed physics list of the user's 2026-12-20 rulings ("Yes to both: eight roles, and Outcome from operator-"); an XC
// term answers its FUNCTIONAL's roles, because "[exchange and correlation as one role] this is not true!!" (user, 2026-12-20): Slater
// alone is exchange, VWN alone correlation, and only a jointly-coded functional (or a sum of the two) plays both.  libxc says which by its
// own KIND, so these gates read the ids libxc documents.
#include <memory>
#include <gtest/gtest.h>
import qchem.Hamiltonian.TermRole;
import qchem.Hamiltonian.Internal.ExFunctional;
import qchem.Hamiltonian.Internal.SlaterExchange;
import qchem.Hamiltonian.Internal.VWN_Correlation;
import qchem.Hamiltonian.Internal.Libxc_LDA;
import qchem.Hamiltonian.Internal.GGAFunctional;
import qchem.Hamiltonian.Internal.Libxc_GGA;
import qchem.Hamiltonian.Internal.Terms;   // RestMass, DiracKinetic
using namespace qchem::Hamiltonian;

TEST(TermRoles, ASetHoldsItsRolesAndPrintsThemInListOrder)
{
    const TermRoles none;
    EXPECT_TRUE(none.IsEmpty());
    EXPECT_EQ(ToString(none), "{}");
    const TermRoles one=TermRole::Hartree;   // one role converts implicitly
    EXPECT_TRUE (one.Has(TermRole::Hartree));
    EXPECT_FALSE(one.Has(TermRole::Exchange));
    const TermRoles xc{TermRole::Correlation, TermRole::Exchange};
    EXPECT_EQ(ToString(xc), "{Exchange, Correlation}") << "printed in the enum's order, whatever order it was built in";
    EXPECT_EQ(TermRoles(TermRole::Exchange) | TermRole::Correlation, xc);
    EXPECT_NE(xc, one);
    const TermRoles g0{TermRole::Hartree, TermRole::ElectronNuclear, TermRole::NuclearNuclear};   // a periodic G = 0 combination
    for (std::size_t i=0;i<NumTermRoles;i++)
    {
        const TermRole r=static_cast<TermRole>(i);
        EXPECT_EQ(g0.Has(r), r==TermRole::Hartree || r==TermRole::ElectronNuclear || r==TermRole::NuclearNuclear) << Name(r);
        EXPECT_NE(Name(r), "?") << "every role has a name";
    }
}

TEST(TermRoles, AnLDAFunctionalPlaysItsOwnRoles)
{
    const auto x=std::make_shared<SlaterExchange>();
    const auto c=std::make_shared<VWN_Correlation>();
    EXPECT_EQ(x->Role(), TermRoles(TermRole::Exchange))    << "Slater / Xα is exchange only";
    EXPECT_EQ(c->Role(), TermRoles(TermRole::Correlation)) << "VWN is correlation only";
    const CompositeExFunctional lda(std::vector<std::shared_ptr<ExFunctional>>{x, c});
    EXPECT_EQ(lda.Role(), (TermRoles{TermRole::Exchange, TermRole::Correlation})) << "a sum plays its parts' roles";
    EXPECT_EQ(ScaledExFunctional(0.75, x).Role(), TermRoles(TermRole::Exchange)) << "a weight changes no role";
    EXPECT_EQ(Libxc_LDA( 1).Role(), TermRoles(TermRole::Exchange))    << "LDA_X: libxc kind XC_EXCHANGE";
    EXPECT_EQ(Libxc_LDA(12).Role(), TermRoles(TermRole::Correlation)) << "LDA_C_PW: libxc kind XC_CORRELATION";
    EXPECT_EQ(Libxc_LDA(20).Role(), (TermRoles{TermRole::Exchange, TermRole::Correlation})) << "LDA_XC_TETER93: libxc kind XC_EXCHANGE_CORRELATION";
}

TEST(TermRoles, AGGAFunctionalPlaysItsOwnRoles)
{
    const auto x=std::make_shared<const Libxc_GGA>(101);   // GGA_X_PBE
    const auto c=std::make_shared<const Libxc_GGA>(130);   // GGA_C_PBE
    EXPECT_EQ(x->Role(), TermRoles(TermRole::Exchange));
    EXPECT_EQ(c->Role(), TermRoles(TermRole::Correlation));
    const CompositeGGAFunctional pbe(std::vector<std::shared_ptr<const GGAFunctional>>{x, c});
    EXPECT_EQ(pbe.Role(), (TermRoles{TermRole::Exchange, TermRole::Correlation}));
    EXPECT_EQ(ScaledGGAFunctional(0.75, x).Role(), TermRoles(TermRole::Exchange)) << "PBE0's 0.75 E_x^PBE is still exchange";
}

TEST(TermRoles, TheDiracRestMassIsItsOwnRole)
{
    // User ruling 2026-12-20: "I can sort of see that rational, but no, I think rest mass should be its own Role."
    EXPECT_EQ(RestMass().Role(),     TermRoles(TermRole::RestMass));
    EXPECT_EQ(DiracKinetic().Role(), TermRoles(TermRole::Kinetic)) << "the Dirac c α·p stays Kinetic";
    EXPECT_FALSE(TermRoles(TermRole::RestMass).Has(TermRole::Kinetic));
    EXPECT_EQ(Name(TermRole::RestMass), "RestMass");
    EXPECT_EQ(ToString(TermRoles{TermRole::External, TermRole::RestMass, TermRole::Kinetic}), "{Kinetic, RestMass, External}")
        << "nine roles: the set holds the last one too";
}
