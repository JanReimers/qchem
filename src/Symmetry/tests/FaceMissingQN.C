// File: src/Symmetry/tests/FaceMissingQN.C  THE GATE for V-INTERFACE-TIERS R4 (lane G 2026-12-12): a quantum-number accessor asked of a
// label of ANOTHER family throws a FaceMissing naming the label it found and the caller -- where it was a reference dynamic_cast whose
// failure was a bare std::bad_cast with no context.  (User ruling 2026-12-12: a family's one QN accessor may cast to its concrete label,
// through RequireFace.)
#include "gtest/gtest.h"
#include <string>

import qchem.Symmetry.Atom.Spherical;               // Symmetry::Atom::Getκ
import qchem.Symmetry.Atom.Internal.SphericalQNs;   // Yl: a non-relativistic atom label (tests may import Internal)
import qchem.Symmetry.Lattice_3D.BlochQN;           // Lattice_3D::Getk
import qchem.FaceMissing;

using namespace qchem;

TEST(FaceMissingQN, AKPointAskedOfAnAtomLabelSaysWhatItFound)
{
    const Symmetry::Atom::Internal::Yl yl(2);
    try
    {
        (void)Symmetry::Lattice_3D::Getk(yl);
        FAIL() << "Getk answered for an atom's l label";
    }
    catch (const FaceMissing& e)
    {
        EXPECT_EQ(e.Who(), "BlochQN");
        EXPECT_EQ(e.Context(), "the k-point label");
        EXPECT_NE(e.Found().find("Yl"), std::string::npos) << e.Found();
        EXPECT_NE(e.Wanted().find("BlochQN"), std::string::npos) << e.Wanted();
    }
}

TEST(FaceMissingQN, ADiracKappaAskedOfANonRelativisticLabelSaysSo)
{
    const Symmetry::Atom::Internal::Yl yl(1);
    EXPECT_EQ(Symmetry::Atom::Getl(yl), 1u) << "its own family's accessor answers";
    EXPECT_THROW((void)Symmetry::Atom::Getκ(yl), FaceMissing);
}
