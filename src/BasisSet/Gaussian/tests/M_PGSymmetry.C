// File: BasisSet/Gaussian/tests/M_PGSymmetry.C  PG basis -> symmetry bridge (stage 5 wiring) on a real basis.
#include "gtest/gtest.h"
#include <vector>
#include <stdexcept>
#include <string>
#include <map>
#include <algorithm>
import qchem.BasisSet.Gaussian.MnD_Engine;
import qchem.BasisSet.Gaussian.PG_Cart.Symmetry;  // ExtractAoLMultiplets
import qchem.BasisSet.Gaussian.PG_Cart.SymmetryAdapt;   // DetectSortingGroup
import qchem.BasisSet.Gaussian.PG_Cart;           // Orbital_IBS
import qchem.BasisSet.Orbital_1E_IBS;                         // cached Overlap() accessor (interface)
import qchem.BasisSet.Internal.SymmetryAdapted_IBS;                    // SymmetryAdapted_IBS (1-e decorator)
import qchem.BasisSet.Gaussian.Point.SymmetryAdaptedBasisSet;       // SymmetryAdaptedBasisSet (per-irrep)
import qchem.Symmetry.Molecule.SortingGroup;                        // SortingGroup, IrrepBlocks, BuildOperationRep
import qchem.Structure;                                         // Molecule, Atom
import qchem.Types;
import qchem.Blaze;
using qchem::BasisSet::Gaussian::MakeMnD_Engine;
using namespace qchem;

using namespace qchem::BasisSet::Gaussian::PG_Cart;
// NB: no `using namespace qchem::Symmetry[::Molecule]` -- the Symmetry::Molecule NAMESPACE would collide with
// the Structure `Molecule` class used below.  BuildOperationRep resolves by ADL from its Symmetry::Molecule argument types instead.
using SymmetryAdapted_IBS      = ::qchem::BasisSet::SymmetryAdapted_IBS;          // ::BasisSet (the class clashes)
using SymmetryAdaptedBasisSet  = ::qchem::BasisSet::Gaussian::SymmetryAdaptedBasisSet;

// Build a real Cartesian-Gaussian basis on H2O, extract its LMultiplets, and run the full
// symmetry pipeline (detect the group, sort the functions).  Validates the bridge end to end.
TEST(PGSymmetry, water_extract_and_SALCs)
{
    Molecule h2o;
    h2o.Insert(Site{8, rvec3_t(0, 0,      0.117)});   // O on the C2 (z) axis
    h2o.Insert(Site{1, rvec3_t(0, 0.757, -0.467)});   // H
    h2o.Insert(Site{1, rvec3_t(0,-0.757, -0.467)});   // H

    rvec_t exps{1.0, 0.25};
    Orbital_IBS ibs(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), exps, 1, &h2o);                          // s + p LMultiplets, 2 exponents each

    auto lMultiplets = ExtractAoLMultiplets(ibs);

    // nAO = 3 atoms * (2 s-functions + 2 p-LMultiplets * 3) = 3 * 8 = 24.
    size_t nAO = 0;
    for (const auto& s : lMultiplets) nAO = std::max(nAO, s.offset + s.nComponents());
    EXPECT_EQ(nAO, 24u);

    const auto group=DetectSortingGroup(h2o, 1e-4);
    EXPECT_EQ(group.Name(), "C2v");
    const auto sorted=group.Sort(lMultiplets);

    // Defining property: each column v of irrep Gamma satisfies M(g) v = chi^Gamma(g) v.
    const rvec3_t o=(h2o.Sites()[0].R+h2o.Sites()[1].R+h2o.Sites()[2].R)/3.0;
    std::vector<rmat_t> M;
    for (const auto& W : group.Symmetry()->Rotations()) M.push_back(BuildOperationRep(lMultiplets, W, o, 1e-4));
    size_t columns=0;
    for (size_t r=0;r<sorted.NumBlocks();++r)
    {
        const rmat_t& O=sorted.Columns(r).Partner(0);
        columns+=O.columns();
        for (size_t k=0;k<M.size();++k)
            for (size_t c=0;c<O.columns();++c)
            {
                const rvec_t v=blazem::column(O, c), Mv=M[k]*v, chv=sorted.Characters(r)[k]*v;
                EXPECT_LT(blazem::norm(Mv - chv), 1e-8) << "irrep " << group.Irreps()[r].name << " op " << k;
            }
    }
    EXPECT_EQ(columns, nAO);     // they span the full AO space
}

// The 1-electron decorator: each irrep's SymmetryAdapted_IBS must return the matching block
// of O^T S_raw O, computed from the REAL overlap integrals -- and O must block-diagonalize
// that real overlap (cross-irrep elements vanish).
TEST(PGSymmetry, decorator_blocks_real_overlap)
{
    Molecule h2o;
    h2o.Insert(Site{8, rvec3_t(0, 0,      0.117)});
    h2o.Insert(Site{1, rvec3_t(0, 0.757, -0.467)});
    h2o.Insert(Site{1, rvec3_t(0,-0.757, -0.467)});
    rvec_t exps{1.0, 0.25};
    Orbital_IBS ibs(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), exps, 1, &h2o);

    auto lMultiplets = ExtractAoLMultiplets(ibs);
    const auto group =DetectSortingGroup(h2o, 1e-4);
    const auto sorted=group.Sort(lMultiplets);

    const ::qchem::BasisSet::Orbital_1E_IBS<double>& bsi = ibs;  // cached Overlap() lives on the interface (collides
    const rsmat_t  Sraw = bsi.MakeOverlap();        // with the evaluator kernel on the concrete IBS now)

    for (size_t r=0; r<sorted.NumBlocks(); ++r)
    {
        const rmat_t& O=sorted.Columns(r).Partner(0);
        if (O.columns()==0) continue;
        const std::string name=group.Irreps()[r].name;
        // The sorted functions block-diagonalize the real overlap: cross-irrep elements vanish.
        for (size_t q=0; q<r; ++q)
        {
            const rmat_t cross=blazem::trans(O)*Sraw*sorted.Columns(q).Partner(0);
            for (size_t i=0;i<cross.rows();i++) for (size_t j=0;j<cross.columns();j++) EXPECT_LT(fabs(cross(i,j)), 1e-8) << "cross-irrep " << name << "/" << group.Irreps()[q].name;
        }
        // Each irrep's decorator returns its block of O^T S_raw O.
        const rmat_t own=blazem::trans(O)*Sraw*O;
        SymmetryAdapted_IBS sa(std::make_shared<::qchem::BasisSet::BasisCache>(), &ibs, ReadOnly<rsmat_t>(ibs.MakeOverlap()), ReadOnly<rsmat_t>(ibs.MakeKinetic()), sorted.Columns(r), name, ibs.GetSymt());
        EXPECT_EQ(sa.GetNumFunctions(), O.columns());
        rsmat_t Sblk = sa.MakeOverlap();
        for (size_t a=0;a<O.columns();a++) for (size_t b=0;b<O.columns();b++) EXPECT_LT(fabs(Sblk(a,b) - own(a,b)), 1e-9);
    }
}

// The top-level SymmetryAdaptedBasisSet: one labelled IrrepBasisSet per non-empty irrep,
// iterable exactly like an atomic basis, the irrep blocks summing to the full AO space.
TEST(PGSymmetry, symmetry_adapted_basis_set)
{
    Molecule h2o;
    h2o.Insert(Site{8, rvec3_t(0, 0,      0.117)});
    h2o.Insert(Site{1, rvec3_t(0, 0.757, -0.467)});
    h2o.Insert(Site{1, rvec3_t(0,-0.757, -0.467)});
    rvec_t exps{1.0, 0.25};
    Orbital_IBS ibs(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), exps, 1, &h2o);

    auto lMultiplets = ExtractAoLMultiplets(ibs);
    const auto group =DetectSortingGroup(h2o, 1e-4);
    const auto sorted=group.Sort(lMultiplets);

    SymmetryAdaptedBasisSet sab(&ibs, ReadOnly<rsmat_t>(ibs.MakeOverlap()), ReadOnly<rsmat_t>(ibs.MakeKinetic()), group, sorted);

    // Iterate the irrep IBSs: blocks sum to the full AO count, each carries a valid C2v label.
    size_t nIBS=0, nfunc=0;
    for (auto oi : sab.Iterate<::qchem::BasisSet::Real_OIBS>())
    {
        ++nIBS;
        nfunc += oi->GetNumFunctions();
        std::string lab = oi->GetSymmetry().GetLabel();
        EXPECT_TRUE(lab=="A1"||lab=="A2"||lab=="B1"||lab=="B2") << "unexpected irrep label: " << lab;
    }
    EXPECT_EQ(nfunc, ibs.GetNumFunctions());        // SALC blocks span the AO space
    EXPECT_EQ(sab.GetNumFunctions(), ibs.GetNumFunctions());
    EXPECT_GE(nIBS, 2u);                            // water (s+p) populates A1, B1, B2
}

// The 2-electron (HF Coulomb) path: the decorator builds J per irrep from the per-irrep
// density blocks (linear in D, no 4-index ERI transform), and summed over the cd irreps must
// equal the AO Coulomb built from the total density and sliced -- O_Gamma^T J_AO O_Gamma.
TEST(PGSymmetry, decorator_coulomb_matches_AO_slice)
{
    Molecule h2o;
    h2o.Insert(Site{8, rvec3_t(0, 0,      0.117)});
    h2o.Insert(Site{1, rvec3_t(0, 0.757, -0.467)});
    h2o.Insert(Site{1, rvec3_t(0,-0.757, -0.467)});
    rvec_t exps{1.0, 0.25};
    Orbital_IBS ibs(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), exps, 1, &h2o);

    auto lMultiplets = ExtractAoLMultiplets(ibs);
    const auto group =DetectSortingGroup(h2o, 1e-4);
    const auto sorted=group.Sort(lMultiplets);
    const size_t nAO=ibs.GetNumFunctions();

    // Per-irrep decorators, SALC blocks, and a symmetric non-zero density block per irrep.
    std::vector<SymmetryAdapted_IBS*> sad;
    std::vector<rmat_t>  Ob;
    std::vector<rsmat_t> Db;
    for (size_t r=0; r<sorted.NumBlocks(); ++r)
    {
        const rmat_t& Or=sorted.Columns(r).Partner(0);
        const size_t  dG=Or.columns();
        if (dG==0) continue;
        Ob.push_back(Or);
        sad.push_back(new SymmetryAdapted_IBS(std::make_shared<::qchem::BasisSet::BasisCache>(), &ibs, ReadOnly<rsmat_t>(ibs.MakeOverlap()),
                                              ReadOnly<rsmat_t>(ibs.MakeKinetic()), sorted.Columns(r), group.Irreps()[r].name, ibs.GetSymt()));
        rsmat_t D(dG, 0.0);
        for (size_t a=0;a<dG;a++) D(a,a)=0.5;        // 0.5 * I  (symmetric, non-zero)
        Db.push_back(D);
    }
    size_t nIrr = sad.size();

    // Total AO density and its AO Coulomb (the reference).
    rsmat_t Dtot(nAO, 0.0);
    for (size_t r=0;r<nIrr;r++)
    {
        rmat_t t = Ob[r]*Db[r]*blazem::trans(Ob[r]);
        for (size_t i=0;i<nAO;i++) for (size_t j=0;j<=i;j++) Dtot(i,j) += 0.5*(t(i,j)+t(j,i));
    }
    rsmat_t Jao(nAO, 0.0);
    ibs.AccumulateDirect(Jao, Dtot, &ibs);

    // Each irrep's decorator J, summed over cd irreps, equals O_Gamma^T J_AO O_Gamma.
    for (size_t G=0; G<nIrr; ++G)
    {
        rsmat_t Jg(sad[G]->GetNumFunctions(), 0.0);
        for (size_t C=0; C<nIrr; ++C) sad[G]->AccumulateDirect(Jg, Db[C], sad[C]);
        rmat_t Jref = blazem::trans(Ob[G]) * Jao * Ob[G];
        for (size_t a=0;a<Jg.rows();a++) for (size_t b=0;b<Jg.rows();b++)
            EXPECT_LT(fabs(Jg(a,b) - Jref(a,b)), 1e-8) << "irrep " << G << " (" << a << "," << b << ")";
    }
    for (auto p:sad) delete p;
}

// R1.7 regression: an ERI4-substrate basis handed a partner that has NO ERI4 substrate must say so.
// Before the Orbital_HF_IBS split, SymmetryAdapted_IBS satisfied the ERI4 face with dummy bodies
// returning an empty ERI4{}, so this pairing contracted against a ZERO block -- a wrong Fock
// contribution with no diagnostic anywhere.  It is now a cross-cast that throws (the SALC decorator
// does not derive from the substrate face at all).  The pairing is nonsense either way: there is no
// (ab|cd) block spanning a whole-molecule AO basis and one irrep's SALC columns.
TEST(PGSymmetry, eri4_basis_rejects_a_substrate_free_partner)
{
    Molecule h2o;
    h2o.Insert(Site{8, rvec3_t(0, 0,      0.117)});
    h2o.Insert(Site{1, rvec3_t(0, 0.757, -0.467)});
    h2o.Insert(Site{1, rvec3_t(0,-0.757, -0.467)});
    rvec_t exps{1.0, 0.25};
    Orbital_IBS ibs(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), exps, 1, &h2o);

    auto lMultiplets = ExtractAoLMultiplets(ibs);
    const auto group =DetectSortingGroup(h2o, 1e-4);
    const auto sorted=group.Sort(lMultiplets);
    const size_t nAO=ibs.GetNumFunctions();

    const size_t  dG=sorted.Columns(0).NumFunctions();
    ASSERT_GT(dG,0u);
    SymmetryAdapted_IBS sa(std::make_shared<::qchem::BasisSet::BasisCache>(), &ibs, ReadOnly<rsmat_t>(ibs.MakeOverlap()), ReadOnly<rsmat_t>(ibs.MakeKinetic()), sorted.Columns(0), group.Irreps()[0].name, ibs.GetSymt());

    rsmat_t D(dG, 0.0);
    for (size_t a=0;a<dG;a++) D(a,a)=0.5;          // non-zero, so nothing short-circuits before the cast
    rsmat_t J(nAO, 0.0);

    // Check the DIAGNOSTIC, not merely that something threw: the mismatched block dimensions would also
    // throw further in, and that failure mode would not tell the reader what is actually wrong.
    auto why = [](auto&& call) -> std::string
    {
        try { call(); } catch (const std::exception& e) { return e.what(); }
        return "<no exception -- the silent-zero regression is back>";
    };
    std::string wj=why([&]{ ibs.AccumulateDirect  (J, D, &sa); });
    std::string wk=why([&]{ ibs.AccumulateExchange(J, D, &sa); });
    EXPECT_NE(wj.find("no ERI4 substrate"), std::string::npos) << "Coulomb: " << wj;
    EXPECT_NE(wk.find("no ERI4 substrate"), std::string::npos) << "exchange: " << wk;
}
