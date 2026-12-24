// File: Calculation/tests/ForceFacade.C  The facade-side pieces of the analytic force (doc/GeometryOptimizationPlan.md §4-§6, §13),
// with no Hamiltonian-hub change: the energy-weighted density W (the Pulay term's input), and the PER-TERM FINITE DIFFERENCE AT FIXED D
// -- one term's energy at R ± h with the AO density frozen, no SCF -- gated on the nuclear attraction, whose analytic gradient libcint
// gives (int1e_ipnuc + int1e_iprinv, PG_LibCint::NuclearGradient), and on the kinetic term (int1e_ipkin).
#include <gtest/gtest.h>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <regex>
#include <string>
#include <memory>
#include <vector>
#include <random>
#include "forward.H"
import qchem.MoleculeCalculation;
import qchem.AtomCalculation;         // the one-site H = dE/dD gate on the atom facade (its l = 0 radial route)
import qchem.SolidCalculation;        // the GPW gate: a Bloch basis's MissingdE_dR
import qchem.SCFState;                // SnapshotState (the shared energy-weighted snapshot)
import qchem.SolidState;              // SolidStateBlocks (the k222 gate asserts its blocks are real)
import qchem.Materials;
import qchem.Lattice_3D;
import qchem.UnitCell;
import qchem.BasisSet.Gaussian.Point.Factory;   // BasisSetData::SIPP_SR
import qchem.Mesh;                     // qcMesh::UnitCellKind
import qchem.Mesh.XCPolicy;            // qcMesh::BeckeXCParams
import qchem.Mesh.Maker;               // qcMesh::SymmetrySource (the fold-flipped force gate)
import qchem.StructureData;
import qchem.Structure;
import qchem.SCFParams;
import qchem.SCFAccelerator.Factory;   // SCFAccelerators::Type (the stress gates' session stages)
import qchem.LASolver;                 // CholeskyPivoted (the NaF PBE gate's recipe)
import qchem.ChargeDensity.Seed;       // SeedStrategy::IonicSAD (the NaF PBE gate's recipe)
import qchem.Types;
import qchem.BasisSet;
import qchem.Hamiltonian;
import qchem.Symmetry.Spin;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.PGData;
import qchem.BasisSet.Gaussian.Evaluators.PG_LibCint;
import qchem.BasisSet.AoLMultipletSource;   // the AD kernel's LMultiplets
import qchem.Mesh.Product;             // the AD kernel's one-centre mesh template
import qchem.AD.XCKernel;              // the Enzyme AD spike's kernel
import qchem.Deck;                     // the Li bcc ball-pair gate's inline deck
import qchem.RasterPilotBall;          // BallClimb::RequireDistinct (the Li bcc ball-pair gate)
import qchem.BasisSet.IrrepFoldRecord;  // MakePairWeights: W's block as its pair weights (the overlap pullback, user ruling 2026-12-19)
import qchem.SCFCap;                   // BoundedSCF (a stopped run's saved density)
import qchem.Testing.Scratch;          // ScratchDir (the saved-density gate's files)
import qchem.RunControl;               // QueuedRunControl (a save inside a later stage)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
import qchem.Hamiltonian.Internal.Hamiltonian;   // the per-term lists (MakeTermEnergies/Matrices/Forces/Virials): internal since D-TERMS-OMIT-HF step 4

using namespace qchem;
using StructureData::GetMolecule;
using LibCintEval = BasisSet::Gaussian::Evaluators::PG_LibCint::NR_Evaluator;
using PGData      = BasisSet::Gaussian::Evaluators::PG_Cart_MnD::PGData;
//! A term's label with its point count masked: a mesh term states how many points it samples, and the imposed run's folded XC term
//! samples one per orbit (OpenWork §3, the per-orbit consumer), so two runs' terms are matched by what they are, not by that count.
static std::string WithoutPointCount(const std::string& label) {return std::regex_replace(label, std::regex(R"(\(\d+ points\))"), "(N points)");}

//! A random SYMMETRIC direction with \a D's irreps and block sizes, each element drawn from \a draw (the finite-difference gates'
//! dD).  Drawn block by block in irrep order.
static tBlockedMatrix<double> RandomLike(const tBlockedMatrix<double>& D, const std::function<double()>& draw)
{
    tBlockedMatrix<double> out;
    for (const Irrep& irr : D.Irreps())
    {
        const size_t n=D[irr].rows();
        hmat_t<double> b(n);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) b(i,j)=draw();
        out[irr]=std::move(b);
    }
    return out;
}

//! The term-list Hamiltonian behind a facade's hub (a test may cheat: abstract -> concrete), whose per-term lists are internal faces.
template <class T> const Hamiltonian::tHamiltonianImp<T>& Imp(const Hamiltonian::tHamiltonian<T>& h)
{
    return dynamic_cast<const Hamiltonian::tHamiltonianImp<T>&>(h);
}
//! Every term's own energy in a sample, read through its public difference: \c v − \c v pairs each term with itself, so each reading's
//! \c E is the term's own energy (in the sample's walk order, the per-term lists' order).
std::vector<Hamiltonian::TermEnergy> EnergiesOf(const Hamiltonian::TermEnergyValues& v)
{
    const auto self=v-v;
    if (!self) throw std::logic_error("EnergiesOf: a sample does not pair with itself: "+self.Error().details);
    std::vector<Hamiltonian::TermEnergy> out;
    for (const auto& t : self->MakeΔE()) out.push_back({t.label, t.entries, t.E});
    return out;
}

//! The friend (forward.H): reaches the facade's basis, Hamiltonian and carry -- what a TEST of one term needs, never a client.
class ForceFacadeTests
{
public:
    //! The density ball pair's effective balls (lane B 2026-12-11, A): the private policy faces the Li bcc gate reads.
    static double EffectiveBall(const SolidCalculation& c, double scale) {return c.EffectiveBall(scale);}
    static double RoundBallScale(const SolidCalculation& c)              {return c.RoundBallScale();}
    //! Σ over the blocks of Tr(W S): the orthonormality identity W must satisfy, Σ_levels f ε.
    static double TraceWS(const MoleculeCalculation& c)
    {
        // The basis's ONE spin-free S (user ruling Q5): the mixed Tr pairs every spin block of W with its spatial symmetry's S block,
        // and THROWS on a W block with no S block or a size mismatch -- the shape check the old per-spin copy made by hand.
        return Tr(c.MakeEnergyWeightedDensity().Of<double>(), c.BasisView()->GetOverlap().Of<double>());
    }
    //! THE FIXED-D TESTS' OWN RECORD: a frozen AO density, keyed by irrep, which a test perturbs, zeroes or contracts by hand -- the
    //! definition of "fixed D" every finite difference here moves its atoms or its D under.  (The facade's own carry is a \c SavedState.)
    struct FrozenD { tBlockedMatrix<double> D; };
    //! The converged point's D, block for block (the shared snapshot path, as \c AtomD).
    static FrozenD Carry(const MoleculeCalculation& c)
    {
        const auto D=CheckedBlockedDensity(SnapshotState(c.StateBlocks(true), c.StateKind()), c.StateBlocks(false));
        EXPECT_TRUE(bool(D));
        return FrozenD{D->AllReal()};
    }
    //! \a D frozen on \a b's basis: the density every fixed-D helper below evaluates at.
    static std::unique_ptr<qchem::ChargeDensity::rDM_CD> DensityOn(const MoleculeCalculation& b, const FrozenD& D)
    {
        BlockedMatrix m; m.Of<double>()=D.D;   // a share of every block, no element copied
        return b.DensityOn(m);
    }
    static rvec3vec_t Forces(const MoleculeCalculation& c) {return c.MakeForces();}
    //! The converged point's forces from a Hamiltonian on the SAME mesh with the fold choice FLIPPED (the per-orbit consumer's force gate,
    //! OpenWork §3): folded <-> unfolded, the same ops.  Also checks that Hamiltonian misses no gradient.
    static rvec3vec_t ForcesWithTheFoldFlipped(const MoleculeCalculation& c)
    {
        struct Flipped : qcMesh::SymmetrySource
        {
            std::vector<Symmetry::SymOp> ops; bool averages=false;
            std::vector<Symmetry::SymOp> MeshOps() const override {return ops;}
            bool AveragesDensityOverOrbits() const override {return averages;}
        } f;
        f.ops=c.itsMeshSymmetry->MeshOps();
        f.averages=!c.itsMeshSymmetry->AveragesDensityOverOrbits();
        const std::unique_ptr<Hamiltonian::rHamiltonian> h(c.MakeHamiltonianOn(c.itsSetup->quadratureMesh, f));
        const auto missing=h->MissingdE_dR(c.BasisView(), c.itsStructure.get());
        EXPECT_TRUE(missing.empty()) << (missing.empty() ? std::string() : missing.front().why);
        return h->RefreshFor(c.BasisView(), c.StageDensity()).Forces(c.MakeEnergyWeightedDensity(), c.itsStructure.get());   // the face's own D
    }
    //! The setup's point at the POSITIONS of \a at (V-MESH-FACTORY: a point comes out of the setup's typed builder, with its mesh maker).
    static MoleculeSetup::Point PointAt(const MoleculeSetup& setup, const Structure& at)
    {
        std::vector<rvec3_t> R;
        at.ForEachSite([&](int, const rvec3_t& r, bool){ R.push_back(r); });
        return setup.MakePoint(R);
    }
    //! THE FIXED-D HELPER: every term's energy at structure \a at, with the carried AO density \a D frozen on that point's basis.
    static std::vector<Hamiltonian::TermEnergy> TermEnergiesAt(std::shared_ptr<const MoleculeSetup> setup, const Structure& at,
                                                               const FrozenD& D)
    {
        MoleculeCalculation c(MoleculeCalculation::BuildOnly{}, setup, PointAt(*setup, at), nullptr);
        c.BuildGraph();
        const auto cd=DensityOn(c, D);
        c.Ham()->RefreshForDensity(c.BasisView(), cd.get());
        return Imp(*c.Ham()).MakeTermEnergies(cd.get());
    }
    //! Σ_ij D_ij dM_ij/dR_A by libcint on the converged point's (single, Cartesian) block: \a which 0 = kinetic, 1 = nuclear.
    static std::vector<rvec3_t> Contracted(const MoleculeCalculation& c, const FrozenD& D, int which)
    {
        std::vector<rvec3_t> g;
        const Spin s=SpinIrreps(c.itsSetup->opts.spin).front();
        for (auto ibs : c.BasisView()->Iterate<BasisSet::Real_OIBS>())
        {
            const auto* pg=dynamic_cast<const PGData*>(ibs);   // a test may cheat: the Cartesian block IS its PGData
            EXPECT_NE(pg, nullptr);
            LibCintEval lc(*pg, c.itsStructure.get());
            const auto dM = which==0 ? lc.KineticGradient() : lc.NuclearGradient();
            const ReadOnly<hmat_t<double>> Db=D.D[ibs->GetIrrep(s)];
            if (g.empty()) g.assign(dM.size(), rvec3_t(0,0,0));
            for (size_t A=0;A<dM.size();++A)
            {
                double x[3]={0,0,0};
                for (int k=0;k<3;++k) for (size_t i=0;i<dM[A][k].rows();++i) for (size_t j=0;j<dM[A][k].columns();++j) x[k]+=Db(i,j)*dM[A][k](i,j);
                g[A]+=rvec3_t(x[0],x[1],x[2]);
            }
        }
        return g;
    }
    //! The structure \a c was built AT, with its TRUE charges (the setup's): what TermEnergiesAt / TermForcesAt take as `at`.  Not the
    //! calculation's own point structure, whose sites already carry Z - Zion under a pseudopotential: a point re-entering a calculation
    //! would add the core charge twice (Structure::AddNetCharges, 2026-11-21).  Every caller here builds \a c by Prepare, at the setup's
    //! positions.
    static const Structure& Structure_(const MoleculeCalculation& c) {return *c.itsSetup->structure;}
    //! THE HAMILTONIAN'S FORCE (GeometryOptimizationPlan §13) at the carried density \a D with the energy-weighted density \a W.
    static rvec3vec_t Forces(const MoleculeCalculation& c, const FrozenD& D, const BlockedMatrix& W)
    {
        const auto cd=DensityOn(c, D);
        return c.Ham()->RefreshFor(c.BasisView(), cd.get()).Forces(W, c.itsStructure.get());
    }
    //! The same with a test's own W blocks (a zero W, or D itself): a molecule's real blocks, keyed as the carry's.
    static rvec3vec_t Forces(const MoleculeCalculation& c, const FrozenD& D, const FrozenD& W)
    {
        BlockedMatrix Wm;
        Wm.Of<double>()=W.D;
        return Forces(c, D, Wm);
    }
    //! The molecule's refusals, as any driver asks them: the Hamiltonian's term gaps, the basis's Pulay need, a kinked partition.
    static std::vector<std::string> MissingdE_dR(const MoleculeCalculation& c) {return c.MissingdE_dR();}
    static size_t NumBlocks(const MoleculeCalculation& c) {return c.BasisView()->GetNumIBS();}
    //! The solid's: its Hamiltonian's refusals over the Bloch basis (the Pulay sum included), and every term's force or refusal.
    static std::vector<std::string>        MissingdE_dR(const SolidCalculation& c) {return c.MissingdE_dR();}
    static std::vector<Hamiltonian::TermForce> TermForces(const SolidCalculation& c)
    {
        c.Ham()->RefreshForDensity(c.BasisView(), c.StageDensity());   // the terms' density state (a post-SCF audit may have moved it)
        return Imp(*c.Ham()).MakeTermForces(c.BasisView(), c.StageDensity(), &c.ForceStructure());
    }
    //! The strain gates' door (CellHalf_Design §5): every term's virial, the whole virial, and every term's energy at a strained cell with
    //! the converged per-block D frozen.
    static std::vector<Hamiltonian::TermVirial> TermVirials(const SolidCalculation& c)
    {
        c.Ham()->RefreshForDensity(c.BasisView(), c.StageDensity());   // as TermForces
        return Imp(*c.Ham()).MakeTermVirials(c.BasisView(), c.StageDensity(), &c.ForceStructure());
    }
    static std::vector<std::string>            MissingdE_dε(const SolidCalculation& c) {return c.MissingdE_dε();}
    static rmat3d_t                            Virial(const SolidCalculation& c) {return c.ForceVirial();}
    static std::vector<Hamiltonian::TermEnergy> FrozenAt(const SolidCalculation& c, const UnitCell& cell) {return EnergiesOf(c.FrozenTermEnergiesAt(cell));}
    //! THE SAVED DENSITY READ BACK (StateSinkDesign §8 step 3, "which D"): the energy the run REPORTED (the file's), the energy AT the
    //! file's D on the run's own basis and Hamiltonian (no SCF step; the run's own -TS added), and how far that D is from the density
    //! the run holds.
    //! \c control: E at the same D with its first block scaled by 1.001, less the reported E -- the comparison can see a wrong D.
    struct SavedDensity { double reported, atSavedD, change, control; };
    static std::unique_ptr<qchem::ChargeDensity::rDM_CD> OnTheRun(AtomCalculation& c, const SavedState& st)
    {
        const auto D=CheckedBlockedDensity(st, c.StateBlocks(false));
        if (!D) throw std::logic_error("OnTheRun: "+D.Error().details);
        c.itsRestored=D->AllReal();
        return c.RestoredDensity();
    }
    static std::unique_ptr<qchem::ChargeDensity::rDM_CD> OnTheRun(MoleculeCalculation& c, const SavedState& st)
    {
        const auto D=CheckedBlockedDensity(st, c.StateBlocks(false));
        if (!D) throw std::logic_error("OnTheRun: "+D.Error().details);
        return c.DensityOn(*D);
    }
    static std::unique_ptr<qchem::ChargeDensity::cDM_CD> OnTheRun(SolidCalculation& c, const SavedState& st) {return c.ForceDensityAt(st);}
    template <class Calc> static SavedDensity ReadBack(Calc& c, const std::string& path)
    {
        c.SaveState(path);
        const auto st=ReadState(path);
        if (!st) throw std::logic_error("ReadBack: "+st.Error().details);
        double minusTS=0.0;
        const EnergyBreakdown terms=c.ProofEnergyTerms();
        for (const auto& t : terms.Terms()) if (t.second.role==EnergyRole::Entropy) minusTS+=t.second.E;
        auto EnergyAt=[&](const auto& cd) {return c.Ham()->RefreshFor(nullptr, cd.get()).GetTotalEnergy().GetTotalEnergy()+minusTS;};
        const auto cd=OnTheRun(c, *st);
        const double change=cd->GetChangeFrom(*c.StageDensity());
        SavedState off=*st;
        off.blocks.front().D=st->blocks.front().D.Weighted([](size_t, size_t){return 1.001;});
        const double E=EnergyAt(cd);
        return {st->summary.energy, E, change, EnergyAt(OnTheRun(c, off))-st->summary.energy};
    }
    static SavedState SolidFixedD(const SolidCalculation& c) {return c.FixedD();}   //!< the pin-32a gate's D: the run's last iterate
    //! THE PIN-32a HELPER: every term's energy, and its matrix on every (spin, block) channel (spin outer, blocks inner; \c H[channel][term]),
    //! at \a st's per-block D restored on the run's basis and Hamiltonian, no SCF.  A real TRIM block's matrices are widened (exact).
    struct SolidTerms { std::vector<Hamiltonian::TermEnergy> E; std::vector<std::vector<hmat_t<dcmplx>>> H; };
    static SolidTerms SolidTermsAt(const SolidCalculation& c, const SavedState& st)
    {
        const auto cd=c.ForceDensityAt(st);
        const qchem::ChargeDensity::cDM_CD* d=cd.get();
        c.Ham()->RefreshForDensity(c.BasisView(), d);
        const Hamiltonian::cHamiltonianImp& imp=Imp(*c.Ham());
        const auto& real=static_cast<const Hamiltonian::HamiltonianImp_RealBlock<Hamiltonian::cHamiltonianImp>&>(imp);   // the real-TRIM twin
        SolidTerms R{imp.MakeTermEnergies(d), {}};
        const std::vector<Spin> spins = c.Ham()->GetSpinGroup()==SpinGroup::Polarized ? std::vector<Spin>{Spin::Up,Spin::Down} : std::vector<Spin>{Spin::None};
        for (Spin s : spins)
            c.BasisView()->ForEachBlock([&]<class U>(size_t, const BasisSet::Orbital_1E_IBS<U>* run)
            {
                std::vector<hmat_t<dcmplx>> hs;
                auto take=[&](const auto& ms)
                {
                    for (const auto& m : ms)
                    {
                        const size_t n=m.rows();
                        hmat_t<dcmplx> h(n);
                        for (size_t r=0;r<n;r++) for (size_t q=r;q<n;q++) h(r,q)=dcmplx(m(r,q));
                        hs.push_back(std::move(h));
                    }
                };
                if constexpr (std::is_same_v<U,double>) take(real.MakeTermMatrices(run,s,d));
                else                                    take(imp.MakeTermMatrices(run,s,d));
                R.H.push_back(std::move(hs));
            });
        return R;
    }
    //! EVERY TERM'S FORCE at structure \a at with \a D frozen (MakeTermEnergies' twin, index for index): TermEnergiesAt's analytic partner.
    static std::vector<Hamiltonian::TermForce> TermForcesAt(std::shared_ptr<const MoleculeSetup> setup, const Structure& at,
                                                            const FrozenD& D)
    {
        MoleculeCalculation c(MoleculeCalculation::BuildOnly{}, setup, PointAt(*setup, at), nullptr);
        c.BuildGraph();
        const auto cd=DensityOn(c, D);
        c.Ham()->RefreshForDensity(c.BasisView(), cd.get());
        return Imp(*c.Ham()).MakeTermForces(c.BasisView(), cd.get(), c.itsStructure.get());
    }
    static BlockedMatrix EnergyWeighted(const MoleculeCalculation& c) {return c.MakeEnergyWeightedDensity();}
    static std::vector<StateBlock> Blocks(const MoleculeCalculation& c) {return c.StateBlocks(true);}
    //! THE PULAY SUM, Σ_blocks Tr(W ∂S/∂R) by each block's overlap pullback, in Forces' sign (added to F): for a model whose Forces()
    //! refuses on a term that is identically zero (Xα at α = 0).
    static rvec3vec_t Pulay(const MoleculeCalculation& c, const BlockedMatrix& W)
    {
        rvec3vec_t F(c.itsStructure->GetNumAtoms(), rvec3_t(0,0,0));
        size_t b=0;
        for (Spin s : SpinIrreps(c.itsSetup->opts.spin))
            for (auto ibs : c.BasisView()->Iterate<BasisSet::Real_OIBS>())
            {
                ++b;
                const auto g=ibs->MakeOverlapPullback(*BasisSet::MakePairWeights(W.Of<double>()[ibs->GetIrrep(s)].Ref(), dynamic_cast<const BasisSet::IrrepFold*>(ibs)), c.itsStructure.get());
                EXPECT_TRUE(bool(g));
                if (g) for (size_t A=0;A<F.size();A++) F[A]+=(*g)[A];
            }
        EXPECT_EQ(b, W.size());
        return F;
    }
    static FrozenD Zero(const FrozenD& like)
    {
        return FrozenD{0.0*like.D};
    }
    //! The term's H at the point \a c with the carried \a D frozen: the sum of the blocks whose terms report \a entries (one block: the
    //! unblocked molecular basis).
    static hmat_t<double> TermMatrix(const MoleculeCalculation& c, const FrozenD& D, const std::string& entries)
    {
        MoleculeCalculation b(MoleculeCalculation::BuildOnly{}, c.itsSetup, PointAt(*c.itsSetup, *c.itsStructure), nullptr);
        b.BuildGraph();
        const auto cd=DensityOn(b, D);
        b.Ham()->RefreshForDensity(b.BasisView(), cd.get());
        const auto es=Imp(*b.Ham()).MakeTermEnergies(cd.get());
        const Spin s=SpinIrreps(b.itsSetup->opts.spin).front();
        for (auto ibs : b.BasisView()->Iterate<BasisSet::Real_OIBS>())
        {
            const auto Hs=Imp(*b.Ham()).MakeTermMatrices(ibs, s, cd.get());
            hmat_t<double> H(ibs->GetNumFunctions());   // Blaze zero-initialises
            for (size_t t=0;t<es.size();t++) if (es[t].entries==entries) H+=Hs[t];
            return H;   // one block (checked by the caller against the kernel's nbf)
        }
        return {};
    }
    //! The term \a entries' energy (\c "*": every term's sum) at each of \a Ds on the converged point's geometry, the point BUILT ONCE (TermEnergiesAt builds one per call).
    static std::vector<double> TermEnergyAtEach(const MoleculeCalculation& c, const std::vector<FrozenD>& Ds, const std::string& entries)
    {
        MoleculeCalculation b(MoleculeCalculation::BuildOnly{}, c.itsSetup, PointAt(*c.itsSetup, *c.itsStructure), nullptr);
        b.BuildGraph();
        std::vector<double> E;
        for (const auto& D : Ds)
        {
            const auto cd=DensityOn(b, D);
            b.Ham()->RefreshForDensity(b.BasisView(), cd.get());
            double e=0.0; bool found=false;
            for (const auto& t : Imp(*b.Ham()).MakeTermEnergies(cd.get())) if (entries=="*" || t.entries==entries) { e+=t.E; found=true; }
            EXPECT_TRUE(found) << "no " << entries << " term";
            E.push_back(e);
        }
        return E;
    }
    //! AN ATOM'S converged per-block D (real), keyed by irrep (what \c RestoredDensity reads).
    static tBlockedMatrix<double> AtomD(const AtomCalculation& c)
    {
        const auto D=CheckedBlockedDensity(SnapshotState(c.StateBlocks(true), c.StateKind()), c.StateBlocks(false));
        EXPECT_TRUE(bool(D));
        return D->AllReal();
    }
    //! An atom's term \a entries' energy (\c "*": every term's) at the per-block \a D, on the converged atom's own basis and Hamiltonian.
    static double AtomTermEnergyAt(AtomCalculation& c, const tBlockedMatrix<double>& D, const std::string& entries)
    {
        c.itsRestored=D;
        const auto cd=c.RestoredDensity();
        c.Ham()->RefreshForDensity(c.BasisView(), cd.get());
        double e=0.0;
        for (const auto& t : Imp(*c.Ham()).MakeTermEnergies(cd.get())) if (entries=="*" || t.entries==entries) e+=t.E;
        return e;
    }
    //! An atom's term \a entries' matrix on every block (the first spin: an unpolarized atom), at \a D.
    static tBlockedMatrix<double> AtomTermMatrices(AtomCalculation& c, const tBlockedMatrix<double>& D, const std::string& entries)
    {
        c.itsRestored=D;
        const auto cd=c.RestoredDensity();
        c.Ham()->RefreshForDensity(c.BasisView(), cd.get());
        const auto es=Imp(*c.Ham()).MakeTermEnergies(cd.get());
        const Spin s=SpinIrreps(c.StateSpin()).front();
        tBlockedMatrix<double> out;
        for (auto ibs : c.BasisView()->Iterate<BasisSet::Real_OIBS>())
        {
            const auto Hs=Imp(*c.Ham()).MakeTermMatrices(ibs, s, cd.get());
            hmat_t<double> H(ibs->GetNumFunctions());
            for (size_t t=0;t<es.size();t++) if (entries=="*" || es[t].entries==entries) H+=Hs[t];
            out[ibs->GetIrrep(s)]=std::move(H);
        }
        return out;
    }
    //! TermMatrix on EVERY block of the first spin (a symmetry-blocked run has several), keyed by irrep; \c "*" sums every term.
    static tBlockedMatrix<double> TermMatrices(const MoleculeCalculation& c, const FrozenD& D, const std::string& entries)
    {
        MoleculeCalculation b(MoleculeCalculation::BuildOnly{}, c.itsSetup, PointAt(*c.itsSetup, *c.itsStructure), nullptr);
        b.BuildGraph();
        const auto cd=DensityOn(b, D);
        b.Ham()->RefreshForDensity(b.BasisView(), cd.get());
        const auto es=Imp(*b.Ham()).MakeTermEnergies(cd.get());
        const Spin s=SpinIrreps(b.itsSetup->opts.spin).front();
        tBlockedMatrix<double> out;
        for (auto ibs : b.BasisView()->Iterate<BasisSet::Real_OIBS>())
        {
            const auto Hs=Imp(*b.Ham()).MakeTermMatrices(ibs, s, cd.get());
            hmat_t<double> H(ibs->GetNumFunctions());
            for (size_t t=0;t<es.size();t++) if (entries=="*" || es[t].entries==entries) H+=Hs[t];
            out[ibs->GetIrrep(s)]=std::move(H);
        }
        return out;
    }
    //! The AD kernel's data copied out of the converged point \a c: its positions' order, the (sized) mesh's one-centre template, the
    //! Cartesian LMultiplets of its single block, and the carried total D.
    static AD::XCKernelData XCData(const MoleculeCalculation& c, const FrozenD& D)
    {
        AD::XCKernelData d;
        std::vector<rvec3_t> R; c.itsStructure->ForEachSite([&](int, const rvec3_t& r, bool){ R.push_back(r); });
        d.natom=R.size();
        const qcMesh::MeshParams& mp=c.itsSetup->quadratureMesh;
        d.beckeOrder=mp.beckeOrder;
        const qcMesh::Mesh t=qcMesh::ProductMesh(qcMesh::MakeRadial(mp), qcMesh::MakeAngular(mp));
        for (size_t q=0;q<t.size();q++) { d.u.push_back(t.Points()[q].x); d.u.push_back(t.Points()[q].y); d.u.push_back(t.Points()[q].z); d.w.push_back(t.Weights()[q]); }
        size_t nblock=0;
        for (auto ibs : c.BasisView()->Iterate<BasisSet::Real_OIBS>())
        {
            ++nblock;
            d.nbf=ibs->GetNumFunctions();
            const auto* src=dynamic_cast<const BasisSet::AoLMultipletSource*>(ibs);
            EXPECT_NE(src, nullptr);
            for (const auto& sh : src->GetAoLMultiplets())
            {
                AD::XCLMultiplet x;
                double best=1e300;
                for (size_t A=0;A<R.size();A++) if (norm(R[A]-sh.center)<best) { best=norm(R[A]-sh.center); x.atom=A; }
                EXPECT_LT(best, 1e-12) << "an LMultiplet sits on an atom";
                x.offset=sh.offset;
                const auto mono=sh.rep->Monomials();
                EXPECT_EQ(mono.size(), sh.nComponents()) << "a Cartesian LMultiplet (the kernel's scope)";
                for (const auto& m : mono) x.powers.push_back({m.n, m.l, m.m});
                for (size_t k=0;k<sh.norm.size();k++) x.norms.push_back(sh.norm[k]);
                for (size_t k=0;k<sh.exponents.size();k++) { x.exponents.push_back(sh.exponents[k]); x.coefficients.push_back(sh.coefficients[k]); }
                d.lMultiplets.push_back(std::move(x));
            }
        }
        EXPECT_EQ(nblock, 1u) << "the kernel's scope: one unblocked block";
        EXPECT_EQ(D.D.size(), 1u);
        const ReadOnly<hmat_t<double>> D0=D.D[D.D.Irreps().front()];
        for (size_t i=0;i<d.nbf;i++) for (size_t j=0;j<d.nbf;j++) d.D.push_back(D0(i,j));
        return d;
    }
    static std::vector<double> AOValues(const MoleculeCalculation& c, const rvec3_t& r)
    {
        for (auto ibs : c.BasisView()->Iterate<BasisSet::Real_OIBS>())
        {
            const auto v=(*ibs)(r);
            std::vector<double> out(v.size());
            for (size_t i=0;i<v.size();i++) out[i]=v[i];
            return out;
        }
        return {};
    }
};

namespace
{
SCFParams Tight() {SCFParams p; p.NMaxIter=100; p.MinΔρPerElectron=1e-9; return p;}
//! The gate for a claim that holds at ANY density: a term's analytic force against the finite difference of its energy with D frozen, or an
//! identity among forces at one D.  Such a claim cannot depend on how well the SCF converged, so it takes the DEFAULT gate (MinΔρ/N 1e-4)
//! instead of Tight's 1e-9 (lane A, 2026-11-12).  A claim about the RECONVERGED energy or the converged state keeps Tight: at the default
//! gate the force error is ~1e-6 Ha/bohr (H2O2, the lane A gate table), the size of those tests' 2e-6 tolerance.
SCFParams AnyD() {return SCFParams{};}
double Entry(const std::vector<Hamiltonian::TermEnergy>& es, const std::string& name)
{
    double e=0.0; bool found=false;
    for (const auto& t : es) if (t.entries==name) { e+=t.E; found=true; }
    EXPECT_TRUE(found) << "no term reports " << name;
    return e;
}
double C(const rvec3_t& v, int k) {return k==0 ? v.x : k==1 ? v.y : v.z;}
}

TEST(ForceFacade, TheEnergyWeightedDensityTracesToTheOccupiedEigenvalues)
{
    for (auto model : {Model::HF, Model::LDA})
    {
        auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=model, .scf=Tight(), .molecule={.basis="dzvp"}})).TakeValue(); (void)c->Converge();
        ASSERT_TRUE(c->IsConverged());
        double sum=0.0; for (const auto& l : c->GetLevels()) sum+=l.occupation*l.e;
        EXPECT_NEAR(ForceFacadeTests::TraceWS(*c), sum, 1e-9*std::fabs(sum)) << "Tr(W S) = Σ f ε";
    }
}

TEST(ForceFacade, ATermsEnergyAtFixedDMovesAsItsAnalyticGradientSays)
{
    // All-electron LDA water, unblocked Cartesian DZVP: Ven and the kinetic term at R ± h with the converged D frozen, against
    // Σ D dV/dR and Σ D dK/dR from libcint.  The finite difference sees the basis centres AND (for Ven) the nuclei move.
    const Molecule h2o=GetMolecule("H2O");
    const auto setup=MoleculeSetup::Resolve(h2o, {.model=Model::LDA, .scf=AnyD(), .molecule={.basis="dzvp"}});
    auto c=MoleculeCalculation::Prepare(setup).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->IsConverged());
    const auto D=ForceFacadeTests::Carry(*c);
    // The kinetic TERM's energy is ½ Tr(D <-∇²>) (the project's convention: the matrices carry <-∇²>, the ½ is the Hamiltonian's), so its
    // gradient is ½ of the evaluator's: measured ratio 2.000000 before the ½ was applied (2026-11-07).
    auto gK=ForceFacadeTests::Contracted(*c, D, 0); for (auto& g : gK) g=0.5*g;
    const auto gV=ForceFacadeTests::Contracted(*c, D, 1);
    std::vector<rvec3_t> R0; h2o.ForEachSite([&](int, const rvec3_t& r, bool){ R0.push_back(r); });
    ASSERT_EQ(gV.size(), R0.size());
    const double h=1e-4;
    rvec3_t sV(0,0,0), sK(0,0,0);
    for (size_t A=0;A<R0.size();++A)
    {
        sV+=gV[A]; sK+=gK[A];
        for (int x=0;x<3;++x)
        {
            auto at=[&](double s){ auto R=R0; (x==0 ? R[A].x : x==1 ? R[A].y : R[A].z)+=s; std::shared_ptr<Structure> st=h2o.Clone(); st->MoveSites(R);
                                    return ForceFacadeTests::TermEnergiesAt(setup, *st, D); };
            const auto p=at(h), m=at(-h);
            const double fV=(Entry(p,"Een")-Entry(m,"Een"))/(2*h), fK=(Entry(p,"Kinetic")-Entry(m,"Kinetic"))/(2*h);
            EXPECT_NEAR(C(gV[A],x), fV, 2e-6*std::max(1.0, std::fabs(fV))) << "dEen/dR atom " << A << " axis " << x;
            EXPECT_NEAR(C(gK[A],x), fK, 2e-6*std::max(1.0, std::fabs(fK))) << "dEkin/dR atom " << A << " axis " << x;
        }
    }
    EXPECT_LT(norm(sK), 1e-8) << "the kinetic term is translation invariant";
    EXPECT_GT(norm(gV[0]), 1e-2) << "the oxygen's Een gradient is not trivially zero";
}

// ============================================================================================================================
// THE ENZYME AD SPIKE (doc/GeometryOptimizationPlan.md, "Automatic differentiation spike"; lane B, 2026-11-08).  The Becke-mesh delta
// XC energy at fixed D on water, as qchem.AD.XCKernel's pure kernel of (R, D): the kernel IS the term (its energy and basis values
// equal the library's), its AD gradient in R IS the per-term finite difference (the library term's energy at R +- h with D frozen),
// it sums to zero over the atoms, and its AD gradient in D IS the term's H (pin 32).
// ============================================================================================================================
namespace
{
std::vector<double> Positions(const Structure& st) {std::vector<double> x; st.ForEachSite([&](int, const rvec3_t& r, bool){ x.push_back(r.x); x.push_back(r.y); x.push_back(r.z); }); return x;}
//! Peak RSS since the last reset, and the reset (Linux: /proc/self/clear_refs "5" restarts VmHWM at the current RSS).
long StatusKB(const std::string& key)
{
    std::ifstream f("/proc/self/status"); std::string k; long v=0, out=-1; std::string unit;
    while (f>>k) { if (k==key+":") { f>>v; out=v; break; } std::getline(f,unit); }
    return out;
}
void ResetPeak() {std::ofstream("/proc/self/clear_refs")<<"5";}
}

TEST(ADSpike, TheKernelIsTheDeltaXCTermAtFixedD)
{
    const auto setup=MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::LDA, .scf=Tight(), .molecule={.basis="dzvp"}});
    auto c=MoleculeCalculation::Prepare(setup).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->IsConverged());
    const auto D=ForceFacadeTests::Carry(*c);
    const AD::XCKernelData d=ForceFacadeTests::XCData(*c, D);
    const std::vector<double> R=Positions(ForceFacadeTests::Structure_(*c));
    for (const rvec3_t& r : {rvec3_t(0.1,0.2,0.3), rvec3_t(-0.8,1.1,-0.4), rvec3_t(1.5,-0.3,0.9), rvec3_t(0,1.43,-0.88)})
    {
        const auto lib=ForceFacadeTests::AOValues(*c, r), ker=AD::XCKernelAOValues(d, R, r);
        ASSERT_EQ(lib.size(), ker.size());
        for (size_t i=0;i<lib.size();i++) EXPECT_NEAR(ker[i], lib[i], 1e-13*std::max(1.0,std::fabs(lib[i]))) << "basis function " << i;
    }
    const double Elib=Entry(ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), ForceFacadeTests::Structure_(*c), D), "Exc");
    const double Eker=AD::XCEnergy(d, R);
    std::cout<<"[AD spike] E_xc kernel "<<std::setprecision(14)<<Eker<<"  term "<<Elib<<"  diff "<<Eker-Elib<<std::endl;
    EXPECT_NEAR(Eker, Elib, 1e-11*std::fabs(Elib)) << "the kernel is the production delta XC term";
}

TEST(ADSpike, ItsADForceIsThePerTermFiniteDifferenceAndSumsToZero)
{
    const Molecule h2o=GetMolecule("H2O");
    const auto setup=MoleculeSetup::Resolve(h2o, {.model=Model::LDA, .scf=AnyD(), .molecule={.basis="dzvp"}});
    auto c=MoleculeCalculation::Prepare(setup).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->IsConverged());
    const auto D=ForceFacadeTests::Carry(*c);
    const AD::XCKernelData d=ForceFacadeTests::XCData(*c, D);
    const std::vector<double> R=Positions(ForceFacadeTests::Structure_(*c));
    const auto g=AD::XCEnergyGradientR(d, R);
    // COST: one energy, one gradient (R), one gradient (D), wall time on this process's OpenMP threads; TAPE: the gradient's peak RSS
    // above the RSS it started at.
    using clk=std::chrono::steady_clock;
    auto t0=clk::now(); const double E=AD::XCEnergy(d, R); auto t1=clk::now();
    ResetPeak(); const long rss0=StatusKB("VmRSS");
    auto t2=clk::now(); const auto g2=AD::XCEnergyGradientR(d, R); auto t3=clk::now();
    const long tapeR=StatusKB("VmHWM")-rss0;
    ResetPeak(); const long rss1=StatusKB("VmRSS");
    auto t4=clk::now(); const auto gD=AD::XCEnergyGradientD(d, R); auto t5=clk::now();
    const long tapeD=StatusKB("VmHWM")-rss1;
    const double tE=std::chrono::duration<double>(t1-t0).count(), tR=std::chrono::duration<double>(t3-t2).count(), tD=std::chrono::duration<double>(t5-t4).count();
    std::cout<<"[AD spike] "<<d.w.size()*d.natom<<" mesh points, "<<d.nbf<<" basis functions; E "<<E<<"\n[AD spike] energy "<<tE<<" s, dE/dR "<<tR<<" s ("
             <<tR/tE<<" x), dE/dD "<<tD<<" s ("<<tD/tE<<" x); tape (peak RSS above start) dE/dR "<<tapeR/1024.0<<" MB, dE/dD "<<tapeD/1024.0<<" MB"<<std::endl;
    for (size_t i=0;i<R.size();i++) EXPECT_EQ(g[i], g2[i]) << "the gradient is deterministic (block sums in block order)";
    // THE PER-TERM FINITE DIFFERENCE: the library's delta XC term at R +- h with D frozen (basis centres, mesh points and partition move).
    const double h=1e-4;
    rvec3_t sum(0,0,0);
    for (size_t A=0;A<d.natom;++A)
    {
        sum+=rvec3_t(g[3*A], g[3*A+1], g[3*A+2]);
        for (int x=0;x<3;++x)
        {
            auto at=[&](double s){ std::vector<rvec3_t> Rv; for (size_t B=0;B<d.natom;B++) Rv.push_back(rvec3_t(R[3*B],R[3*B+1],R[3*B+2]));
                                    (x==0 ? Rv[A].x : x==1 ? Rv[A].y : Rv[A].z)+=s; std::shared_ptr<Structure> st=h2o.Clone(); st->MoveSites(Rv);
                                    return Entry(ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), *st, D), "Exc"); };
            const double fd=(at(h)-at(-h))/(2*h);
            std::cout<<"[AD spike] dExc/dR atom "<<A<<" axis "<<x<<": AD "<<std::setprecision(10)<<g[3*A+x]<<"  FD "<<fd<<"  diff "<<g[3*A+x]-fd<<std::endl;
            EXPECT_NEAR(g[3*A+x], fd, 2e-6*std::max(1.0, std::fabs(fd))) << "dExc/dR atom " << A << " axis " << x;
        }
    }
    std::cout<<"[AD spike] Σ_A dExc/dR_A = "<<sum<<std::endl;
    EXPECT_LT(norm(sum), 1e-10) << "translation invariance holds to rounding: the grid response (moving points and partition) is in";
}

TEST(ADSpike, ItsDGradientIsTheTermsH)
{
    const auto setup=MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::LDA, .scf=Tight(), .molecule={.basis="dzvp"}});
    auto c=MoleculeCalculation::Prepare(setup).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->IsConverged());
    const auto D=ForceFacadeTests::Carry(*c);
    const AD::XCKernelData d=ForceFacadeTests::XCData(*c, D);
    const auto g=AD::XCEnergyGradientD(d, Positions(ForceFacadeTests::Structure_(*c)));
    const hmat_t<double> H=ForceFacadeTests::TermMatrix(*c, D, "Exc");
    ASSERT_EQ(H.rows(), d.nbf);
    double worst=0.0, largest=0.0;
    for (size_t i=0;i<d.nbf;i++) for (size_t j=0;j<d.nbf;j++)
    {
        worst=qchem::NanMax(worst, std::fabs(g(i,j)-H(i,j))); largest=qchem::NanMax(largest, std::fabs(H(i,j)));
        EXPECT_NEAR(g(i,j), H(i,j), 1e-11) << "dE/dD_" << i << j << " against the term's H";
    }
    std::cout<<"[AD spike] pin 32: max|dE/dD - H| = "<<worst<<" (max|H| "<<largest<<")"<<std::endl;
}

// ============================================================================================================================
// THE HAMILTONIAN'S FORCE (GeometryOptimizationPlan §13; lane B 2026-11-08), layer by layer on the one-electron model E1 (Kinetic + Ven +
// IonIon, no electron-electron term), where every term has its force: (1) at D = 0 and W = 0 it is the ion-ion force alone; (2) at the
// converged D with W = 0 it is the terms' Hellmann-Feynman sum, the per-term finite difference at fixed D; (3) with W it is the whole force,
// the finite difference of the RE-CONVERGED energy (the Pulay term is what makes the fixed-D sum into that).  MissingdE_dR() is empty
// for E1 and names the electron-electron terms for HF and LDA.
// ============================================================================================================================
namespace
{
std::shared_ptr<Structure> MovedH2O(const Molecule& h2o, size_t A, int x, double s)
{
    std::vector<rvec3_t> R; h2o.ForEachSite([&](int, const rvec3_t& r, bool){ R.push_back(r); });
    (x==0 ? R[A].x : x==1 ? R[A].y : R[A].z)+=s;
    std::shared_ptr<Structure> st=h2o.Clone(); st->MoveSites(R);
    return st;
}
}

TEST(HamiltonianForces, OnBareNucleiTheForceIsTheIonIonForce)
{
    const Molecule h2o=GetMolecule("H2O");
    const auto setup=MoleculeSetup::Resolve(h2o, {.model=Model::E1, .scf=Tight(), .molecule={.basis="dzvp"}});
    auto c=MoleculeCalculation::Prepare(setup).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->IsConverged());
    EXPECT_TRUE(ForceFacadeTests::MissingdE_dR(*c).empty()) << "E1 has every term's force";
    const auto D0=ForceFacadeTests::Zero(ForceFacadeTests::Carry(*c));
    const rvec3vec_t F=ForceFacadeTests::Forces(*c, D0, D0);   // D = 0, W = 0: the electrons contribute nothing
    // E_nn is a closed form, so the FD is limited by its own h²/6 |E‴| ~ 2e-10 at h = 1e-5: 1e-8.
    const double h=1e-5;
    for (size_t A=0;A<F.size();A++) for (int x=0;x<3;x++)
    {
        const double fd=(Entry(ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), *MovedH2O(h2o,A,x,h), D0), "Enn")
                        -Entry(ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), *MovedH2O(h2o,A,x,-h), D0), "Enn"))/(2*h);
        EXPECT_NEAR(C(F[A],x), -fd, 1e-8) << "atom " << A << " axis " << x;
    }
}

TEST(HamiltonianForces, AtFixedDTheTermsForceIsThePerTermFiniteDifference)
{
    const Molecule h2o=GetMolecule("H2O");
    const auto setup=MoleculeSetup::Resolve(h2o, {.model=Model::E1, .scf=AnyD(), .molecule={.basis="dzvp"}});
    auto c=MoleculeCalculation::Prepare(setup).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->IsConverged());
    const auto D=ForceFacadeTests::Carry(*c);
    const rvec3vec_t F=ForceFacadeTests::Forces(*c, D, ForceFacadeTests::Zero(D));   // W = 0: the terms' sum alone
    // The fixed-D energy is smooth in R; at h = 1e-4 the central difference's h²/6 |E‴| is ≲ 1e-8, so 2e-6 (relative above 1).
    const double h=1e-4;
    rvec3_t sum(0,0,0);
    for (size_t A=0;A<F.size();A++)
    {
        sum+=F[A];
        for (int x=0;x<3;x++)
        {
            auto E=[&](double s){ const auto es=ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), *MovedH2O(h2o,A,x,s), D);
                                  return Entry(es,"Kinetic")+Entry(es,"Een")+Entry(es,"Enn"); };
            const double fd=(E(h)-E(-h))/(2*h);
            EXPECT_NEAR(C(F[A],x), -fd, 2e-6*std::max(1.0,std::fabs(fd))) << "atom " << A << " axis " << x;
        }
    }
    EXPECT_LT(norm(sum), 1e-8) << "translation invariance (the basis, the nuclei and the ions all move together)";
}

TEST(HamiltonianForces, WithThePulayTermItIsTheFiniteDifferenceOfTheReconvergedEnergy)
{
    const Molecule h2o=GetMolecule("H2O");
    const auto setup=MoleculeSetup::Resolve(h2o, {.model=Model::E1, .scf=Tight(), .molecule={.basis="dzvp"}});
    auto c=MoleculeCalculation::Prepare(setup).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->IsConverged());
    const rvec3vec_t F=ForceFacadeTests::Forces(*c, ForceFacadeTests::Carry(*c), ForceFacadeTests::EnergyWeighted(*c));
    // Each displaced point is a full SCF (MinΔρ/N 1e-9: its energy error is second order, ≲ 1e-12).  h = 1e-4 puts the FD's h²/6 |E‴| at
    // ≲ 1e-8, so 2e-6 (relative above 1) leaves room for both.
    const double h=1e-4;
    for (size_t A=0;A<F.size();A++) for (int x=0;x<3;x++)
    {
        auto E=[&](double s){ auto m=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(dynamic_cast<const Molecule&>(*MovedH2O(h2o,A,x,s)), {.model=Model::E1, .scf=Tight(), .molecule={.basis="dzvp"}})).TakeValue(); (void)m->Converge();
                              EXPECT_TRUE(m->IsConverged()); return m->Energy(); };
        const double fd=(E(h)-E(-h))/(2*h);
        EXPECT_NEAR(C(F[A],x), -fd, 2e-6*std::max(1.0,std::fabs(fd))) << "atom " << A << " axis " << x;
    }
}

TEST(HamiltonianForces, MissingdE_dRNamesTheTermsWithoutAForce)
{
    // Every DFT and HF XC term has its force since GGA stage 5c (lane S 2026-11-28: the periodic GGA through the GPW block's Bloch Hessian,
    // TheGGAXCForceAndVirialOnAGPWBasis...), so the refusal this gate holds is the ANALYTIC (ij|δ_g) Hartree's: its fitter has no repulsion
    // pullback yet.  It is the ONLY entry on that water run, and it names its term.
    auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::LDA,
        .coulomb={.fit=Hamiltonian::CoulombFit::Delta, .solver=Hamiltonian::CoulombSolver::Analytic}, .molecule={.basis="dzvp"}})).TakeValue();
    // No SCF: MissingdE_dR reads the built Hamiltonian and basis only (a converged water here cost 160 s on this solver).
    const auto missing=ForceFacadeTests::MissingdE_dR(*c);
    for (const auto& m : missing) std::cout << "[forces] missing: " << m << std::endl;
    ASSERT_EQ(missing.size(), 1u) << "exactly the analytic delta Hartree refuses";
    EXPECT_NE(missing[0].find("Hartree"), std::string::npos) << missing[0];
}

//! NO SILENT INCOMPLETE FORCE ON A GPW BLOCK (controller request 2026-11-09, from lane H's factory wiring).  The danger is a term WITHOUT a
//! GPW force that answers MissingdE_dR with "": once its neighbours gain theirs, the force would come back complete-looking and wrong.
//! Since 2026-11-19 (lane B, READY 1-4) EVERY GPW term has its force on a FREE run, on the raster XC route and on the Becke mesh alike: the
//! kinetic, overlap (Pulay) and Hartree pullbacks, the Ewald sum, the three PP terms and XC.  So this gate now holds the remaining refusal to
//! its NAME: XC on an IMPOSED-symmetry Becke mesh (orbit-rotated grids, a star-averaged ρ) names itself and is the only entry; on the free
//! runs MissingdE_dR is empty.  The uniform arm computes every term's force (each one force per atom); the free Becke arm only asks
//! (its force costs ~3 mesh builds, gated by the _Long Becke gates below).
TEST(HamiltonianForces, OnAGPWBlockEveryTermWithoutAPullbackNamesItself)
{
    const auto mat=Materials::Get("Si_diamond");
    SCFParams p; p.NMaxIter=100; p.MinΔρPerElectron=1e-6; p.MinΔE=std::nullopt; p.MinΔFD=std::nullopt; p.MinVirial=std::nullopt; p.MinFD=std::nullopt;
    enum class Arm {Uniform, Becke, BeckeImposed};
    for (Arm arm : {Arm::Uniform, Arm::Becke, Arm::BeckeImposed})
    {
        RunOptions o; o.Nelec=8; o.solid.densityEcut=20.0; o.label="gpw forces"; o.accuracy.eps=0.0;   // stated rasters: no pilot (not the subject)
        if (arm==Arm::Uniform) SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform; else o.quadratureMesh=qcMesh::BeckeXCParams();
        if (arm==Arm::BeckeImposed) o.imposeSymmetry=true;
        const char* name= arm==Arm::Uniform ? "uniform" : arm==Arm::Becke ? "Becke" : "Becke imposed";
        o.scf=p; auto c=SolidCalculation::Prepare(SolidSetup::Resolve(Lattice_3D(UnitCell(*mat.cell), ivec3_t(1,1,1)), {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o)).TakeValue(); (void)c->Converge();
        ASSERT_TRUE(c->Result());
        const auto missing=ForceFacadeTests::MissingdE_dR(*c);
        for (const auto& m : missing) std::cout << "[forces] GPW " << name << " missing: " << m << std::endl;
        if (arm==Arm::BeckeImposed)
        {
            ASSERT_EQ(missing.size(), 1u) << "exactly the XC term on an imposed Becke mesh refuses";
            EXPECT_NE(missing[0].find("cVxc_DFT"), std::string::npos) << missing[0];
            EXPECT_NE(missing[0].find("IMPOSED-symmetry Becke mesh"), std::string::npos) << "the refusal names its cause: " << missing[0];
            for (const auto& t : ForceFacadeTests::TermForces(*c))   // the refusing term computes nothing; the others answer
                if (t.label=="Vxc_DFT") { EXPECT_EQ(t.missing, missing[0]); EXPECT_EQ(t.F.size(), 0u); }
                else EXPECT_TRUE(t.missing.empty()) << t.label;
            continue;
        }
        EXPECT_TRUE(missing.empty()) << name << ": every GPW term has its force on a free run";
        if (arm==Arm::Becke) continue;   // asked, not computed (cost)
        const auto terms=ForceFacadeTests::TermForces(*c);
        ASSERT_FALSE(terms.empty());
        for (const auto& t : terms)
        {
            std::cout << "[forces] GPW " << name << " " << t.label << ": " << (t.missing.empty() ? "HAS ITS FORCE" : t.missing) << std::endl;
            EXPECT_TRUE(t.missing.empty()) << t.label << ": refused on a free GPW run: " << t.missing;
            EXPECT_EQ(t.F.size(), 2u) << t.label << ": one force per Si atom";
        }
    }
}

//! THE PLANE-WAVE WHOLE FORCE (doc/GeometryOptimizationPlan.md §13.2; lane B 2026-11-09).  On a plane-wave basis nothing has a centre: the
//! kinetic, overlap, Hartree (its Coulomb tensor) and XC (the ball fit's overlap tensor) pullbacks are EXACT zeros, the PP terms carry their
//! structure-factor forces and the ion-ion term its Ewald force.  So every term has its force (MissingdE_dR() is empty: no Pulay
//! entry either, since the overlap pullback is an exact zero), the XC term's is identically zero, and their sum is the whole force: the
//! Hellmann-Feynman theorem with no basis motion.  Gated against the central difference of the RE-CONVERGED energy at displaced atoms of a
//! distorted two-atom Si cell (Γ, Ecut 4 Ha).
TEST(HamiltonianForces, OnPlaneWavesTheWholeForceIsTheFiniteDifferenceOfTheReconvergedEnergy)
{
    const double a=10.26, hf=0.5*a;
    Matrix3D<double> Amat(0.0,hf,hf,  hf,0.0,hf,  hf,hf,0.0);
    UnitCell cell(Amat);
    cell.AddAtom(14,rvec3_t(0.0,0.0,0.0));
    cell.AddAtom(14,rvec3_t(0.27,0.24,0.26));   // off the diamond site: every force component nonzero
    // Δρ/N 1e-7: the energy is settled to 1e-15 by then (measured), and Δρ/N floats at ~2e-8 below it on this cell.
    SCFParams p; p.NMaxIter=60; p.MinΔρPerElectron=1e-7; p.MinΔE=std::nullopt; p.MinΔFD=std::nullopt; p.MinVirial=std::nullopt; p.MinFD=std::nullopt;
    auto run=[&](const UnitCell& c)
    {
        RunOptions o; o.Nelec=8; o.species={{"Si",4}}; o.solid.densityEcut=20.0; o.label="pw forces";
        o.solid.orbitalBasis=RunOptions::Solid::OrbitalBasis::PlaneWave; o.solid.planeWaveEcut=4.0;
        o.scf=p;
        auto run=SolidCalculation::Prepare(SolidSetup::Resolve(Lattice_3D(c, ivec3_t(1,1,1)), {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o)).TakeValue();
        (void)run->Converge();
        return run;
    };
    const auto c0=run(cell);
    ASSERT_TRUE(c0->Result());
    const auto missing=ForceFacadeTests::MissingdE_dR(*c0);
    for (const auto& m : missing) ADD_FAILURE() << "a plane-wave term has no force: " << m;
    const auto terms=ForceFacadeTests::TermForces(*c0);
    std::vector<rvec3_t> R; cell.ForEachSite([&](int, const rvec3_t& r, bool){ R.push_back(r); });
    rvec3vec_t F(R.size(), rvec3_t(0,0,0));
    bool sawXC=false;
    for (const auto& t : terms)
    {
        ASSERT_TRUE(t.missing.empty()) << t.label << ": " << t.missing;
        ASSERT_EQ(t.F.size(), R.size()) << t.label;
        std::cout << "[forces] PW " << t.label << ": F0 = " << t.F[0] << "  F1 = " << t.F[1] << std::endl;
        if (t.label=="Vxc_DFT")
        {
            sawXC=true;
            for (size_t A=0;A<R.size();A++) EXPECT_EQ(norm(t.F[A]), 0.0) << t.label << ": a plane wave has no centre, so its XC force at fixed D is EXACTLY zero";
        }
        for (size_t A=0;A<R.size();A++) F[A]+=t.F[A];
    }
    EXPECT_TRUE(sawXC) << "no XC term among the plane-wave terms";
    const double h=1e-3;
    for (size_t A=0;A<R.size();A++) for (int k=0;k<3;k++)
    {
        auto E=[&](double s)
        {
            auto Rs=R; (k==0 ? Rs[A].x : k==1 ? Rs[A].y : Rs[A].z)+=s;
            std::shared_ptr<Structure> m=cell.Clone(); m->MoveSites(Rs);
            const auto c=run(dynamic_cast<const UnitCell&>(*m));
            EXPECT_TRUE(c->Result());
            return c->Result() ? c->Result()->Energy() : 0.0;
        };
        const double fd=-(E(h)-E(-h))/(2*h), an = k==0 ? F[A].x : k==1 ? F[A].y : F[A].z;
        std::cout << "[forces] PW atom " << A << " axis " << k << ": analytic " << an << "  FD " << fd << "  diff " << an-fd << std::endl;
        // Measured 2026-11-09: |an - fd| <= 4.4e-9 at max|F| 0.041, the FD's own h²/6 |E'''| at h = 1e-3; 2e-8 leaves room for it.
        EXPECT_NEAR(an, fd, 2e-8) << "atom " << A << " axis " << k;
    }
}

// A SMEARED FREE ENERGY'S FORCE, EVERY FLAVOUR (2026-12-10, OpenWork §2 "Fermi smearing, finished"): A = E - TS is variational in the
// orbitals AND the occupations for Fermi-Dirac, Methfessel-Paxton and cold smearing alike (qchem.Smearing: w' = y delta), so its force is
// the same Hellmann-Feynman sum with the smeared D, and -dA/dR of the RE-CONVERGED A must match it.  The distorted two-atom Si cell of the
// gate above, plane waves (no Pulay term, no egg box: the FD is exact to its h^2), sigma 0.03 Ha: Si's ~0.02 Ha frontier is fractional
// there for every flavour, so -TS is genuinely nonzero (asserted).  MP order 1 puts NEGATIVE occupations into D.
TEST(HamiltonianForces, ASmearedFreeEnergysForceIsItsFiniteDifferenceForEveryFlavour)
{
    const double a=10.26, hf=0.5*a;
    Matrix3D<double> Amat(0.0,hf,hf,  hf,0.0,hf,  hf,hf,0.0);
    UnitCell cell(Amat);
    cell.AddAtom(14,rvec3_t(0.0,0.0,0.0));
    cell.AddAtom(14,rvec3_t(0.27,0.24,0.26));
    std::vector<rvec3_t> R; cell.ForEachSite([&](int, const rvec3_t& r, bool){ R.push_back(r); });
    using K=Smearing::Kind;
    for (const Smearing& sm : {Smearing{K::FermiDirac,0.03,1}, Smearing{K::MarzariVanderbilt,0.03,1}, Smearing{K::MethfesselPaxton,0.03,1}})
    {
        SCFParams p; p.NMaxIter=80; p.MinΔρPerElectron=1e-8; p.MinΔE=std::nullopt; p.MinΔFD=std::nullopt; p.MinVirial=std::nullopt; p.MinFD=std::nullopt;
        p.SmearingKind=sm.kind; p.SmearingkT=sm.width; p.SmearingOrder=sm.order;
        auto run=[&](const UnitCell& c)
        {
            RunOptions o; o.Nelec=8; o.species={{"Si",4}}; o.solid.densityEcut=20.0; o.label="pw smeared forces";
            o.solid.orbitalBasis=RunOptions::Solid::OrbitalBasis::PlaneWave; o.solid.planeWaveEcut=4.0;
            o.scf=p;
            auto r=SolidCalculation::Prepare(SolidSetup::Resolve(Lattice_3D(c, ivec3_t(1,1,1)), {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o)).TakeValue();
            (void)r->Converge();
            return r;
        };
        const auto c0=run(cell);
        ASSERT_TRUE(c0->Result()) << sm.Name();
        const double mTS=c0->LastIterateTerms()["MinusTS"];
        EXPECT_GT(std::fabs(mTS), 1e-5) << sm.Name() << ": the frontier must be fractional for the gate to test the smearing";
        rvec3vec_t F(R.size(), rvec3_t(0,0,0));
        for (const auto& t : ForceFacadeTests::TermForces(*c0))
        {
            ASSERT_TRUE(t.missing.empty()) << t.label << ": " << t.missing;
            for (size_t A=0;A<R.size();A++) F[A]+=t.F[A];
        }
        const double h=1e-3;
        const size_t A=1;
        for (int k=0;k<3;k++)
        {
            auto E=[&](double s)
            {
                auto Rs=R; (k==0 ? Rs[A].x : k==1 ? Rs[A].y : Rs[A].z)+=s;
                std::shared_ptr<Structure> m=cell.Clone(); m->MoveSites(Rs);
                const auto c=run(dynamic_cast<const UnitCell&>(*m));
                EXPECT_TRUE(c->Result());
                return c->Result() ? c->Result()->Energy() : 0.0;   // A = E - TS: what the smeared SCF made stationary
            };
            // RICHARDSON: (4 FD(h/2) - FD(h))/3 cancels the FD's h^2 E'''/6.  MEASURED 2026-12-10: cold smearing's plain central difference
            // missed by 9.2e-7 / 2.3e-7 / 5.6e-8 at h = 2e-3 / 1e-3 / 5e-4 (exactly h^2: the analytic force is right, E''' is ~200x
            // Fermi-Dirac's at this sparse Gamma spectrum, whose levels the narrower MV / MP functions resolve); FD's own miss was 1.4e-9.
            const double fdh=-(E(h)-E(-h))/(2*h), fdh2=-(E(0.5*h)-E(-0.5*h))/h, fd=(4.0*fdh2-fdh)/3.0;
            const double an = k==0 ? F[A].x : k==1 ? F[A].y : F[A].z;
            std::cout << "[forces] " << sm.Name() << " -TS " << mTS << " atom " << A << " axis " << k << ": analytic " << an << "  FD(h) " << fdh
                      << "  Richardson " << fd << "  diff " << an-fd << std::endl;
            EXPECT_NEAR(an, fd, 2e-8) << sm.Name() << " atom " << A << " axis " << k;
        }
    }
}

// ============================================================================================================================
// THE PLANE-WAVE STRESS (doc/Records/CellHalf_Design.md §5; user ruling §6.2, 2026-11-10; lane H): every term's virial at fixed D against
// the strain finite difference of its own energy, and the whole virial against the strain derivative of the RE-CONVERGED energy.  A
// distorted, sheared two-atom Si cell (Γ, Ecut 4 Ha) so every component is nonzero; the setup carries a 2 % strain allowance, so the
// strained cells keep the reference's G sets and rasters (the frozen rule) and the energy is a smooth function of the strain.
namespace
{
//! The sheared, distorted Si cell the stress gates run on (fractional atom positions), with its cell matrix \a A.
UnitCell PWStressCell(const Matrix3D<double>& A)
{
    UnitCell cell(A);
    cell.AddAtom(14,rvec3_t(0.0,0.0,0.0));
    cell.AddAtom(14,rvec3_t(0.27,0.24,0.26));
    return cell;
}
Matrix3D<double> PWStressA()
{
    const double a=10.26, hf=0.5*a;
    return Matrix3D<double>(1.01,0.02,-0.01,  0.02,0.99,0.015,  -0.01,0.015,1.0)*Matrix3D<double>(0.0,hf,hf,  hf,0.0,hf,  hf,hf,0.0);
}
constexpr double kPWStressAllowance=0.02;
SCFParams PWStressParams()
{
    SCFParams p; p.NMaxIter=60; p.MinΔρPerElectron=1e-8; p.MinΔE=std::nullopt; p.MinΔFD=std::nullopt; p.MinVirial=std::nullopt; p.MinFD=std::nullopt;
    return p;
}
std::shared_ptr<const SolidSetup> PWStressSetup()
{
    RunOptions o; o.Nelec=8; o.species={{"Si",4}}; o.solid.densityEcut=20.0; o.label="pw stress"; o.scf=PWStressParams();
    o.solid.orbitalBasis=RunOptions::Solid::OrbitalBasis::PlaneWave; o.solid.planeWaveEcut=4.0; o.solid.cellStrainAllowance=kPWStressAllowance;
    return SolidSetup::Resolve(Lattice_3D(PWStressCell(PWStressA()), ivec3_t(1,1,1)), {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o);
}
//! The reference cell strained by 1 + s e_ij, the atoms riding it, carrying the reference's sizing box (what SolidSession's FollowCell does).
UnitCell PWStressStrained(size_t i, size_t j, double s)
{
    Matrix3D<double> F; F(i,j)+=s;
    UnitCell cell=PWStressCell(F*PWStressA());
    cell.SetSizingCell((1.0+kPWStressAllowance)*PWStressA());
    return cell;
}
}

TEST(HamiltonianStress, OnPlaneWavesEachTermsVirialAtFixedDIsItsEnergysStrainFiniteDifference)
{
    auto c0=SolidCalculation::Prepare(PWStressSetup()).TakeValue(); (void)c0->Converge();
    ASSERT_TRUE(c0->Result());
    for (const auto& m : ForceFacadeTests::MissingdE_dε(*c0)) ADD_FAILURE() << "a plane-wave term has no virial: " << m;
    const auto V=ForceFacadeTests::TermVirials(*c0);
    const double h=1e-4;
    std::vector<std::vector<Hamiltonian::TermEnergy>> Ep(9), Em(9);
    for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++)
    {
        Ep[3*(i-1)+j-1]=ForceFacadeTests::FrozenAt(*c0, PWStressStrained(i,j, h));
        Em[3*(i-1)+j-1]=ForceFacadeTests::FrozenAt(*c0, PWStressStrained(i,j,-h));
    }
    ASSERT_EQ(Ep[0].size(), V.size()) << "MakeTermVirials is MakeTermEnergies' twin, index for index";
    double largest=0.0;
    for (size_t t=0;t<V.size();t++)
    {
        ASSERT_TRUE(V[t].missing.empty()) << V[t].label << ": " << V[t].missing;
        for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++)
        {
            const size_t k=3*(i-1)+j-1;
            const double fd=(Ep[k][t].E-Em[k][t].E)/(2*h), an=V[t].V(i,j);
            std::cout << "[stress] PW " << V[t].label << " (" << i << "," << j << "): analytic " << an << "  FD " << fd << "  diff " << an-fd << std::endl;
            // h²/6 |E‴| at h = 1e-4 is ~1e-7 on terms of a few Ha; the energies are deterministic (D frozen, no SCF).
            EXPECT_NEAR(an, fd, 1e-6) << V[t].label << " (" << i << "," << j << ")";
            largest=qchem::NanMax(largest, std::fabs(fd));
        }
    }
    EXPECT_GT(largest, 0.1) << "the terms are stressed (far above the gate, so a sign would show)";
}

TEST(HamiltonianStress, OnPlaneWavesTheWholeVirialIsTheStrainDerivativeOfTheReconvergedEnergy)
{
    // THE SESSION'S STRESS (σ = V/Ω at the converged D and its energy-weighted W) is what is gated; the door's virial on a fresh run of
    // the same setup is the same sum, so the two must agree to the SCF's floor.
    const auto setup=PWStressSetup();
    auto c0=SolidCalculation::Prepare(setup).TakeValue(); (void)c0->Converge();
    ASSERT_TRUE(c0->Result());
    const rmat3d_t Vdoor=ForceFacadeTests::Virial(*c0);
    SolidSession pes(setup, {SCFStage{PWStressParams(), SCFAccelerators::Type::Auto}});
    const PESGeometry ref=pes.Reference();
    auto p0=pes.ConvergeAt(ref.cell, ref.R, {.stress=true});
    ASSERT_TRUE(p0) << p0.Error().details;
    ASSERT_TRUE(p0->stress);
    const double Ω=std::fabs(Determinant(*ref.cell));
    rmat3d_t V; for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) V(i,j)=(*p0->stress)(i,j)*Ω;
    for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) EXPECT_NEAR(V(i,j), Vdoor(i,j), 1e-8) << "the session's σΩ is the door's virial (" << i << "," << j << ")";
    const double h=5e-4;
    const std::pair<size_t,size_t> comps[]={{1,1},{2,2},{3,3},{1,2},{2,3},{3,1}};
    for (const auto& [i,j] : comps)
    {
        auto E=[&](double s)
        {
            Matrix3D<double> F; F(i,j)+=s;
            std::vector<rvec3_t> R; for (const auto& r : ref.R) R.push_back(F*r);
            auto p=pes.ConvergeAt(F*(*ref.cell), R);
            EXPECT_TRUE(p) << p.Error().details;
            return p ? p->energy : 0.0;
        };
        const double fd=(E(h)-E(-h))/(2*h);
        std::cout << "[stress] PW whole (" << i << "," << j << "): analytic " << V(i,j) << "  FD " << fd << "  diff " << V(i,j)-fd
                  << "  (V_ji " << V(j,i) << ")" << std::endl;
        // MEASURED 2026-11-10: |V − FD| <= 2.6e-7 over the six components (h²/6 |E‴| at h = 5e-4 plus the SCF's 1e-8-per-electron floor);
        // 1e-6 leaves room for both, and a missing term of this cell's size (>= 1e-4 per component) cannot hide in it.
        EXPECT_NEAR(V(i,j), fd, 1e-6) << "(" << i << "," << j << ")";
        EXPECT_NEAR(V(i,j), V(j,i), 1e-7) << "the converged virial is symmetric (" << i << "," << j << ")";
    }
}

// THE GPW TERMS' VIRIALS AT FIXED D (lane H 2026-11-11, agreed with lane B): on a Bloch Gaussian (GPW) basis, every term that answers a
// virial against the strain finite difference of its own energy, D frozen and the molecular basis remade at the strained centres.  The
// SAME sheared, distorted Si cell and 2 % allowance as the PW gates; the GPW Hartree (Vee_Fit: the fit side and the gather's moment +
// dilation, IntegratePotentialVirial), the kinetic and ion-ion, the three PP terms and the XC term on the raster (the raw gather's
// virial plus the term's dilation; lane B 2026-11-19): every term answers.  A term that names a missing virial is skipped.
TEST(HamiltonianStress, OnAGPWBasisEachTermsVirialAtFixedDIsItsEnergysStrainFiniteDifference)
{
    RunOptions o; o.Nelec=8; o.species={{"Si",4}}; o.solid.densityEcut=20.0; o.label="gpw stress"; o.accuracy.eps=0.0;   // stated rasters
    SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform; o.solid.cellStrainAllowance=kPWStressAllowance;
    // THE 1E SCREEN AT 1e-12 (default 1e-10): a lattice-series term crossing the screen between the ±h strains is a ~screenEps step, read by
    // the central difference as screenEps/h ~ 1e-6 -- MEASURED 2026-11-19 on the short local PP's (3,3), 1.2e-6 against neighbours at 2e-9.
    // The gate tests the derivative of the series, so it runs it where such a step is far below the gate (as M_LatticePullback does).
    o.solid.tolerances.screenEps=1e-12;
    o.scf=PWStressParams(); o.scf.MinΔρPerElectron=1e-6;   // D is frozen: its convergence is not the subject
    const auto setup=SolidSetup::Resolve(Lattice_3D(PWStressCell(PWStressA()), ivec3_t(1,1,1)), {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o);
    auto c0=SolidCalculation::Prepare(setup).TakeValue(); (void)c0->Converge();
    ASSERT_TRUE(c0->Result());
    for (const auto& m : ForceFacadeTests::MissingdE_dε(*c0)) std::cout << "[stress] GPW missing: " << m << std::endl;
    const auto V=ForceFacadeTests::TermVirials(*c0);
    const double h=1e-4;
    std::vector<std::vector<Hamiltonian::TermEnergy>> Ep(9), Em(9);
    for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++)
    {
        Ep[3*(i-1)+j-1]=ForceFacadeTests::FrozenAt(*c0, PWStressStrained(i,j, h));
        Em[3*(i-1)+j-1]=ForceFacadeTests::FrozenAt(*c0, PWStressStrained(i,j,-h));
    }
    ASSERT_EQ(Ep[0].size(), V.size()) << "MakeTermVirials is MakeTermEnergies' twin, index for index";
    double largest=0.0;
    bool sawHartree=false, sawXC=false;
    for (size_t t=0;t<V.size();t++)
    {
        if (!V[t].missing.empty()) { std::cout << "[stress] GPW " << V[t].label << ": " << V[t].missing << std::endl; continue; }
        if (V[t].label=="Vee_Fit") sawHartree=true;
        if (V[t].label=="Vxc_DFT") sawXC=true;
        for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++)
        {
            const size_t k=3*(i-1)+j-1;
            const double fd=(Ep[k][t].E-Em[k][t].E)/(2*h), an=V[t].V(i,j);
            std::cout << "[stress] GPW " << V[t].label << " (" << i << "," << j << "): analytic " << an << "  FD " << fd << "  diff " << an-fd << std::endl;
            EXPECT_NEAR(an, fd, 1e-6) << V[t].label << " (" << i << "," << j << ")";
            largest=qchem::NanMax(largest, std::fabs(fd));
        }
    }
    EXPECT_TRUE(sawHartree) << "the GPW Hartree answers its virial";
    EXPECT_TRUE(sawXC) << "the raster XC answers its virial (the raw gather's)";
    EXPECT_GT(largest, 0.1) << "the terms are stressed (far above the gate, so a sign would show)";
}

// REAL TRIM BLOCKS ON A k-MESH (lane H 2026-11-11, the forces row's "real TRIM block of a lattice basis"): GPW Si at k222, where every
// k is a TRIM point and the blocks run REAL (asserted below), each term that answers gives its force and its virial at fixed D equal to
// the finite difference of its own energy: an atom moved (h 1e-4, three axes) and the cell strained (h 1e-4, six components), D
// frozen on the remade basis.  The sheared, distorted cell and 2 % allowance of the PW gates.  Every term answers since 2026-11-19 (lane
// B: the three PP terms, and XC on this raster through the raw gather's pullback and virial).
TEST(HamiltonianForces, OnRealTRIMBlocksAtK222EachTermsForceAndVirialAtFixedDAreItsEnergysFiniteDifference)
{
    RunOptions o; o.Nelec=8; o.species={{"Si",4}}; o.solid.densityEcut=20.0; o.label="gpw k222"; o.accuracy.eps=0.0;   // stated rasters
    SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform; o.solid.cellStrainAllowance=kPWStressAllowance;
    o.scf=PWStressParams(); o.scf.MinΔρPerElectron=1e-6;   // D is frozen: its convergence is not the subject
    const auto setup=SolidSetup::Resolve(Lattice_3D(PWStressCell(PWStressA()), ivec3_t(2,2,2)), {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o);
    auto c0=SolidCalculation::Prepare(setup).TakeValue(); (void)c0->Converge();
    ASSERT_TRUE(c0->Result());
    const auto blocks=SolidStateBlocks(c0->Basis(), SpinGroup::UnPolarized);
    ASSERT_FALSE(blocks.empty());
    for (const auto& b : blocks) EXPECT_NE(b.real, nullptr) << "every k222 block is a REAL TRIM block (the subject)";
    std::cout << "[k222] " << blocks.size() << " real TRIM blocks" << std::endl;
    const auto F=ForceFacadeTests::TermForces(*c0);
    const auto V=ForceFacadeTests::TermVirials(*c0);
    ASSERT_EQ(F.size(), V.size());
    std::vector<rvec3_t> f0; PWStressCell(PWStressA()).ForEachSite([&](int, const rvec3_t& r, bool){ f0.push_back(r); });   // Cartesian
    const double h=1e-4;
    auto moved=[&](size_t A, int k, double s)
    {
        UnitCell cell=PWStressCell(PWStressA());
        std::vector<rvec3_t> R=f0; (k==0 ? R[A].x : k==1 ? R[A].y : R[A].z)+=s;
        cell.MoveSites(R);
        cell.SetSizingCell((1.0+kPWStressAllowance)*PWStressA());
        return ForceFacadeTests::FrozenAt(*c0, cell);
    };
    size_t gated=0; double bigF=0.0, bigV=0.0;
    // COST (the user's unit-test budget): one atom's three axes and six strain components (the Γ and PW gates take every component);
    // 18 frozen points, ~25 s under a -j4 sweep.
    for (size_t A=1;A<2;A++) for (int k=0;k<3;k++)
    {
        const auto Ep=moved(A,k,h), Em=moved(A,k,-h);
        ASSERT_EQ(Ep.size(), F.size()) << "MakeTermForces is MakeTermEnergies' twin, index for index";
        for (size_t t=0;t<F.size();t++)
        {
            if (!F[t].missing.empty()) continue;
            const double fd=-(Ep[t].E-Em[t].E)/(2*h), an=C(F[t].F[A],k);
            std::cout << "[forces] k222 " << F[t].label.substr(0,30) << " atom " << A << " axis " << k << ": analytic " << an << "  FD " << fd << "  diff " << an-fd << std::endl;
            EXPECT_NEAR(an, fd, 1e-6) << F[t].label << " atom " << A << " axis " << k;
            bigF=qchem::NanMax(bigF, std::fabs(fd));
        }
    }
    const std::pair<size_t,size_t> comps[]={{1,1},{2,2},{3,3},{1,2},{2,3},{3,1}};
    for (const auto& [i,j] : comps)
    {
        const auto Ep=ForceFacadeTests::FrozenAt(*c0, PWStressStrained(i,j, h)), Em=ForceFacadeTests::FrozenAt(*c0, PWStressStrained(i,j,-h));
        for (size_t t=0;t<V.size();t++)
        {
            if (!V[t].missing.empty()) continue;
            const double fd=(Ep[t].E-Em[t].E)/(2*h), an=V[t].V(i,j);
            std::cout << "[stress] k222 " << V[t].label.substr(0,30) << " (" << i << "," << j << "): analytic " << an << "  FD " << fd << "  diff " << an-fd << std::endl;
            EXPECT_NEAR(an, fd, 1e-6) << V[t].label << " (" << i << "," << j << ")";
            bigV=qchem::NanMax(bigV, std::fabs(fd));
        }
    }
    for (size_t t=0;t<F.size();t++) if (F[t].missing.empty() && V[t].missing.empty()) ++gated;
    EXPECT_GE(gated, 3u) << "kinetic, the fitted Hartree and the ion-ion answer both on real TRIM blocks";
    EXPECT_GT(bigF, 1e-2) << "the forces are not trivially small";
    EXPECT_GT(bigV, 0.1)  << "the terms are stressed";
}

// THE +U TERM AT FIXED D (lane A 2026-12-01; OpenWork 3I "+U has no force and no stress", lane H: every battery cathode is PBE+U).  The
// pseudo-atomic projector (the default) on both Si 3p NLManifolds, U 4 eV, on the sheared, distorted Si cell and 2 % allowance of the raster
// gates, at k311: the Γ block is a real TRIM block and the k = ±1/3 blocks are complex Bloch blocks, so both pullback routes run.  The +U
// term's force (one atom, three axes, h 1e-4) and virial (six components) against the finite difference of ITS OWN energy, D frozen on the
// remade basis -- E_U moves only through the projector B = <chi|phi_U>, so the derivative is the basis's overlap pullback at G = 2 D B W.
// Unpolarized: E = 2 E_sigma(n_tot/2).  Polarized: a spin-resolved alpha on site 0 splits D_up from D_dn (the run stays a singlet
// insulator) and puts the alpha shift into W, so a spin or factor-2 slip shows.  Every other term is gated elsewhere; only E_U here.
// The d NLManifold (l = 2) is the NiO gate's (_Long); the pullback is generic in l (the KB walk's per-(l,m) Gaussian terms).
namespace
{
//! \a dMultiplet: site 1's manifold is l = 2 with a STATED two-Gaussian radial (the facade fills atomicFunction only when it is empty; Si's
//! pseudo-atom has no d), so the d expansion's multi-term Gaussian Y_lm (x²-y², 3z²-r²) and mixed manifold sizes (3 + 5 columns) are gated
//! on the same cheap cell.  The derivative never asks what the radial is.
void ExpectTheUForceAndVirialAreItsEnergysFiniteDifference(bool polarized, bool dMultiplet=false)
{
    RunOptions o; o.Nelec=8; o.species={{"Si",4}}; o.solid.densityEcut=20.0; o.accuracy.eps=0.0;   // stated rasters
    o.label=polarized ? "gpw +U pol" : "gpw +U unpol";
    SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform; o.solid.cellStrainAllowance=kPWStressAllowance;
    o.solid.tolerances.screenEps=1e-12;   // the 1E screen's steps, as the raster gates (a series crossing the screen inside ±h reads as eps/h)
    o.solid.hubbard={HubbardU(0,1,4.0), HubbardU(1,1,4.0)};
    if (dMultiplet)
    {
        o.solid.hubbard[1]=HubbardU(1,2,4.0);
        o.solid.hubbard[1].atomicFunction={{1.0,0,0.8},{0.6,0,0.25}};   // {c, n, alpha}: normalised by the set
        o.label+=" d";
    }
    if (polarized)
    {
        o.spin=SpinGroup::Polarized; o.multiplicity=1; o.spins={0,0};
        o.solid.hubbard[0].alphaUp=0.02; o.solid.hubbard[0].alphaDown=-0.02;   // Ha: splits the channels on site 0
    }
    o.scf=PWStressParams(); o.scf.MinΔρPerElectron=1e-6;   // D is frozen: its convergence is not the subject
    const auto setup=SolidSetup::Resolve(Lattice_3D(PWStressCell(PWStressA()), ivec3_t(3,1,1)), {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o);
    auto c0=SolidCalculation::Prepare(setup).TakeValue(); (void)c0->Converge();
    ASSERT_TRUE(c0->Result());
    const auto E0=ForceFacadeTests::FrozenAt(*c0, PWStressStrained(1,1,0.0));
    size_t t=E0.size();
    for (size_t i=0;i<E0.size();i++) if (E0[i].entries=="E_U") t=i;
    ASSERT_LT(t, E0.size()) << "no +U (E_U) term";
    std::cout << "[+U] " << o.label << ": E_U = " << E0[t].E << std::endl;
    EXPECT_GT(std::fabs(E0[t].E), 1e-3) << "the +U term carries energy";
    const auto F=ForceFacadeTests::TermForces(*c0);
    ASSERT_LT(t, F.size());
    ASSERT_TRUE(F[t].missing.empty()) << F[t].missing;
    rvec3_t sum(0,0,0);
    for (size_t A=0;A<F[t].F.size();A++) sum+=F[t].F[A];
    EXPECT_LT(norm(sum), 1e-8) << "translation invariance: B is unchanged when every centre moves together";
    std::vector<rvec3_t> f0; PWStressCell(PWStressA()).ForEachSite([&](int, const rvec3_t& r, bool){ f0.push_back(r); });   // Cartesian
    const double h=1e-4;
    double bigF=0.0, bigV=0.0;
    for (int k=0;k<3;k++)
    {
        auto E=[&](double s)
        {
            UnitCell cell=PWStressCell(PWStressA());
            std::vector<rvec3_t> R=f0; (k==0 ? R[1].x : k==1 ? R[1].y : R[1].z)+=s;
            cell.MoveSites(R);
            cell.SetSizingCell((1.0+kPWStressAllowance)*PWStressA());
            return ForceFacadeTests::FrozenAt(*c0, cell)[t].E;
        };
        const double fd=-(E(h)-E(-h))/(2*h), an=C(F[t].F[1],k);
        std::cout << "[+U force] " << o.label << " atom 1 axis " << k << ": analytic " << an << "  FD " << fd << "  diff " << an-fd << std::endl;
        EXPECT_NEAR(an, fd, 1e-6) << o.label << " atom 1 axis " << k;
        bigF=qchem::NanMax(bigF, std::fabs(fd));
    }
    // THE POLARIZED TWIN GATES THE FORCE ONLY (lane B 2026-12-15, the controller's slow-test pass: 99 s serial, 12 of its 18 frozen-geometry
    // energies were the virial's).  Its own claim is the spin split (E = sum over spins, the alpha shift in W), and a spin or factor-2 slip
    // moves the force and the virial alike (both are the overlap pullback at G = 2 D B W); the unpolarized twin gates the virial.
    if (polarized)
    {
        EXPECT_GT(bigF, 1e-3) << "the +U force is not trivially small (a sign would show)";
        return;
    }
    const auto V=ForceFacadeTests::TermVirials(*c0);
    ASSERT_LT(t, V.size());
    ASSERT_TRUE(V[t].missing.empty()) << V[t].missing;
    const std::pair<size_t,size_t> comps[]={{1,1},{2,2},{3,3},{1,2},{2,3},{3,1}};
    for (const auto& [i,j] : comps)
    {
        const double fd=(ForceFacadeTests::FrozenAt(*c0, PWStressStrained(i,j, h))[t].E-ForceFacadeTests::FrozenAt(*c0, PWStressStrained(i,j,-h))[t].E)/(2*h);
        const double an=V[t].V(i,j);
        std::cout << "[+U stress] " << o.label << " (" << i << "," << j << "): analytic " << an << "  FD " << fd << "  diff " << an-fd << std::endl;
        EXPECT_NEAR(an, fd, 1e-6) << o.label << " (" << i << "," << j << ")";
        bigV=qchem::NanMax(bigV, std::fabs(fd));
    }
    EXPECT_GT(bigF, 1e-3) << "the +U force is not trivially small (a sign would show)";
    EXPECT_GT(bigV, 1e-3) << "the +U term is stressed (a sign would show)";
}
} // namespace
TEST(HamiltonianForces, OnAGPWBasisTheUForceAndVirialAtFixedDAreItsEnergysFiniteDifference)          {ExpectTheUForceAndVirialAreItsEnergysFiniteDifference(false);}
TEST(HamiltonianForces, OnAGPWBasisTheUForceAtFixedDIsItsEnergysFiniteDifference_Pol)                 {ExpectTheUForceAndVirialAreItsEnergysFiniteDifference(true);}
// The two +U projectors WITHOUT a derivative yet (a matrix square root: S^{1/2} for the site LMultiplets, O^{-1/2} for ortho-atomic) are NAMED by
// MissingdE_dR / MissingdE_dε, never a silent zero force: a relax on them is refused before its first SCF.  Prepared, not converged.
TEST(HamiltonianForces, TheUProjectorsWithNoDerivativeAreNamedNotZero)
{
    for (const bool ortho : {true, false})
    {
        RunOptions o; o.Nelec=8; o.species={{"Si",4}}; o.solid.densityEcut=20.0; o.accuracy.eps=0.0; o.label="gpw +U refusal";
        SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;
        o.solid.hubbard = ortho ? std::vector{HubbardU_OrthoAtomic(0,1,4.0), HubbardU_OrthoAtomic(1,1,4.0)}
                                : std::vector{HubbardU_SiteLMultiplets(0,1,4.0), HubbardU_SiteLMultiplets(1,1,4.0)};
        o.scf=PWStressParams(); o.scf.NMaxIter=1;
        const auto setup=SolidSetup::Resolve(Lattice_3D(PWStressCell(PWStressA()), ivec3_t(1,1,1)), {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o);
        auto c=SolidCalculation::Prepare(setup).TakeValue();
        const std::string want = ortho ? "ORTHO-ATOMIC" : "site-LMultiplet";
        for (const auto& list : {ForceFacadeTests::MissingdE_dR(*c), ForceFacadeTests::MissingdE_dε(*c)})
        {
            bool named=false;
            for (const auto& m : list) named = named || (m.find("Hubbard_U")!=std::string::npos && m.find(want)!=std::string::npos);
            EXPECT_TRUE(named) << "the " << want << " +U projector names its missing derivative";
        }
    }
}
TEST(HamiltonianForces, OnAGPWBasisTheUForceAndVirialAtFixedDAreItsEnergysFiniteDifference_DMultiplet)   {ExpectTheUForceAndVirialAreItsEnergysFiniteDifference(false, true);}

// THE BECKE-MESH XC TERM AT FIXED D (lane B 2026-11-19, READY 4): on a FREE Becke mesh every GPW term answers its force and virial, the XC
// term's being its blocks' (the functions moving, the points riding their owners) plus the mesh's weight response contracted against e.  Each
// against the finite difference of its own energy with D frozen and the mesh REBUILT at the moved geometry -- the sheared, distorted Si cell
// and 2 % allowance of the raster gates.  beckeEps 1e-10 (default 1e-6): a P-set member crossing the partition's eps screen inside ±h is an
// eps-sized step the central difference would read as eps/h.  One atom's three axes and the six strain components.  A COARSE mesh (nR 20,
// degree 11): the claim is analytic == FD of the energy on the SAME mesh, which holds on any mesh, and the cost is mesh builds -- MEASURED
// 2026-11-19 on the default (40, 29) mesh, 16740 points: ~115 s per build at beckeEps 1e-10, ~25 builds (the point, the weight responses,
// the 18 displaced points), 46 min, every term <= 5.1e-7 (XC 5.1e-8).  On (20, 11), 1944 points: 8.3 min, every term <= 5.2e-7 (XC 1.5e-7).
TEST(HamiltonianForces, OnAFreeBeckeMeshEachTermsForceAndVirialAtFixedDAreItsEnergysFiniteDifference_Long)
{
    RunOptions o; o.Nelec=8; o.species={{"Si",4}}; o.solid.densityEcut=20.0; o.label="gpw becke"; o.accuracy.eps=0.0;   // stated rasters
    o.quadratureMesh=qcMesh::BeckeXCParams(/*nRadial*/20, /*mhlAlpha: default*/-1.0, /*angularDegree*/11); o.quadratureMesh->beckeEps=1e-10; o.solid.quadratureMeshSymmetric=false; o.solid.cellStrainAllowance=kPWStressAllowance;
    o.solid.tolerances.screenEps=1e-12;   // the 1E screen's steps, as the raster Γ gate (the short PP's (3,3) read 1.2e-6 at the default)
    o.scf=PWStressParams(); o.scf.MinΔρPerElectron=1e-6;   // D is frozen: its convergence is not the subject
    const auto setup=SolidSetup::Resolve(Lattice_3D(PWStressCell(PWStressA()), ivec3_t(1,1,1)), {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o);
    auto c0=SolidCalculation::Prepare(setup).TakeValue(); (void)c0->Converge();
    ASSERT_TRUE(c0->Result());
    EXPECT_TRUE(ForceFacadeTests::MissingdE_dR(*c0).empty());
    EXPECT_TRUE(ForceFacadeTests::MissingdE_dε(*c0).empty());
    const auto F=ForceFacadeTests::TermForces(*c0);
    const auto V=ForceFacadeTests::TermVirials(*c0);
    ASSERT_EQ(F.size(), V.size());
    std::vector<rvec3_t> f0; PWStressCell(PWStressA()).ForEachSite([&](int, const rvec3_t& r, bool){ f0.push_back(r); });
    const double h=1e-4;
    auto moved=[&](size_t A, int k, double s)
    {
        UnitCell cell=PWStressCell(PWStressA());
        std::vector<rvec3_t> R=f0; (k==0 ? R[A].x : k==1 ? R[A].y : R[A].z)+=s;
        cell.MoveSites(R);
        cell.SetSizingCell((1.0+kPWStressAllowance)*PWStressA());
        return ForceFacadeTests::FrozenAt(*c0, cell);
    };
    bool sawXC=false;
    double bigF=0.0, bigV=0.0;
    for (int k=0;k<3;k++)
    {
        const auto Ep=moved(1,k,h), Em=moved(1,k,-h);
        ASSERT_EQ(Ep.size(), F.size());
        for (size_t t=0;t<F.size();t++)
        {
            ASSERT_TRUE(F[t].missing.empty()) << F[t].label;
            const double fd=-(Ep[t].E-Em[t].E)/(2*h), an=C(F[t].F[1],k);
            std::cout << "[forces] Becke " << F[t].label.substr(0,30) << " axis " << k << ": analytic " << an << "  FD " << fd << "  diff " << an-fd << std::endl;
            EXPECT_NEAR(an, fd, 1e-6) << F[t].label << " axis " << k;
            if (F[t].label=="Vxc_DFT") { sawXC=true; bigF=qchem::NanMax(bigF, std::fabs(fd)); }
        }
    }
    const std::pair<size_t,size_t> comps[]={{1,1},{2,2},{3,3},{1,2},{2,3},{3,1}};
    for (const auto& [i,j] : comps)
    {
        const auto Ep=ForceFacadeTests::FrozenAt(*c0, PWStressStrained(i,j, h)), Em=ForceFacadeTests::FrozenAt(*c0, PWStressStrained(i,j,-h));
        for (size_t t=0;t<V.size();t++)
        {
            ASSERT_TRUE(V[t].missing.empty()) << V[t].label;
            const double fd=(Ep[t].E-Em[t].E)/(2*h), an=V[t].V(i,j);
            std::cout << "[stress] Becke " << V[t].label.substr(0,30) << " (" << i << "," << j << "): analytic " << an << "  FD " << fd << "  diff " << an-fd << std::endl;
            EXPECT_NEAR(an, fd, 1e-6) << V[t].label << " (" << i << "," << j << ")";
            if (V[t].label=="Vxc_DFT") bigV=qchem::NanMax(bigV, std::fabs(fd));
        }
    }
    EXPECT_TRUE(sawXC);
    EXPECT_GT(bigF, 1e-3) << "the XC force is not trivially small";
    EXPECT_GT(bigV, 0.1)  << "the XC term is stressed";
}

// THE PBE XC TERM ON A GPW BASIS AT FIXED D (GGA stage 5c, lane S 2026-11-28): the periodic GGA force and virial, the Bloch blocks' {v, w}
// pullback through the GPW block's Hessian-vector product plus the Becke weights' response against e, against the finite difference of each
// term's own energy with D frozen and the mesh rebuilt -- the LDA Becke gate above, on PBE.  Two cells:
//   - Si, the sheared distorted cell of the raster gates at k311: its k = ±1/3 blocks are COMPLEX Bloch blocks and Γ a real TRIM block, so
//     both of the term's block paths run;
//   - NaF rocksalt, distorted the same way with F pulled off its centre, at Γ (two species, a semicore-free cation and a hard anion).
// The coarse (20, 11) mesh and beckeEps 1e-10 of the LDA gate (the claim holds on any mesh; the cost is mesh builds).  One atom's three
// axes and the six strain components each.
namespace
{
struct PBEGateCell { Matrix3D<double> A; std::vector<std::pair<int,rvec3_t>> atoms; };   //!< fractional atoms
UnitCell MakeGateCell(const PBEGateCell& g, const Matrix3D<double>& A)
{
    UnitCell cell(A);
    for (const auto& [Z,f] : g.atoms) cell.AddAtom(Z, f);
    return cell;
}
//! \a minF / \a minV: the floors the largest XC force / virial component must clear, so the 1e-6 gate is not trivially met (each cell's
//! own: measured 2026-11-28, Si k311 0.045 / 0.36, NaF 9.6e-4 / 0.028).
//! \a raster: the uniform XC raster (the raster GGA, lane S 2026-12-09, step R3) instead of the Becke delta mesh.
void PBEForceAndVirialAtFixedDAreTheFiniteDifference(const char* what, const PBEGateCell& g, RunOptions o, GaussianBasisRecipe basis,
                                                     ivec3_t kmesh, size_t atom, double minF, double minV, bool raster=false)
{
    o.model=Hamiltonian::Model::PBE; o.pp=std::string("gth-pbe-valence"); o.accuracy.eps=0.0;   // stated rasters and mesh: no pilot
    if (raster) {o.quadratureMesh=qcMesh::QuadratureMeshDefault(); o.quadratureMesh->cellKind=qcMesh::UnitCellKind::Uniform;}
    else {o.quadratureMesh=qcMesh::BeckeXCParams(/*nRadial*/20, /*mhlAlpha: default*/-1.0, /*angularDegree*/11); o.quadratureMesh->beckeEps=1e-10;}
    o.solid.quadratureMeshSymmetric=false; o.solid.cellStrainAllowance=kPWStressAllowance; o.solid.tolerances.screenEps=1e-12;
    o.scf=PWStressParams(); o.scf.MinΔρPerElectron=1e-6; o.scf.KerkerG0=0.0;   // D is frozen: its convergence is not the subject
    const auto setup=SolidSetup::Resolve(Lattice_3D(MakeGateCell(g, g.A), kmesh), basis, o);
    auto c0=SolidCalculation::Prepare(setup).TakeValue(); (void)c0->Converge();
    ASSERT_TRUE(c0->Result()) << what;
    EXPECT_TRUE(ForceFacadeTests::MissingdE_dR(*c0).empty()) << what << ": every term has its force under PBE";
    EXPECT_TRUE(ForceFacadeTests::MissingdE_dε(*c0).empty())   << what << ": every term has its virial under PBE";
    const auto F=ForceFacadeTests::TermForces(*c0);
    const auto V=ForceFacadeTests::TermVirials(*c0);
    ASSERT_EQ(F.size(), V.size());
    std::vector<rvec3_t> f0; MakeGateCell(g, g.A).ForEachSite([&](int, const rvec3_t& r, bool){ f0.push_back(r); });   // Cartesian
    const double h=1e-4;
    auto moved=[&](int k, double s)
    {
        UnitCell cell=MakeGateCell(g, g.A);
        std::vector<rvec3_t> R=f0; (k==0 ? R[atom].x : k==1 ? R[atom].y : R[atom].z)+=s;
        cell.MoveSites(R);
        cell.SetSizingCell((1.0+kPWStressAllowance)*g.A);
        return ForceFacadeTests::FrozenAt(*c0, cell);
    };
    auto strained=[&](size_t i, size_t j, double s)
    {
        Matrix3D<double> E; E(i,j)+=s;
        UnitCell cell=MakeGateCell(g, E*g.A);
        cell.SetSizingCell((1.0+kPWStressAllowance)*g.A);
        return ForceFacadeTests::FrozenAt(*c0, cell);
    };
    bool sawXC=false;
    double bigF=0.0, bigV=0.0;
    for (int k=0;k<3;k++)
    {
        const auto Ep=moved(k,h), Em=moved(k,-h);
        ASSERT_EQ(Ep.size(), F.size());
        for (size_t t=0;t<F.size();t++)
        {
            ASSERT_TRUE(F[t].missing.empty()) << F[t].label;
            const double fd=-(Ep[t].E-Em[t].E)/(2*h), an=C(F[t].F[atom],k);
            std::cout << "[forces] " << what << " " << F[t].label.substr(0,30) << " axis " << k << ": analytic " << an << "  FD " << fd << "  diff " << an-fd << std::endl;
            EXPECT_NEAR(an, fd, 1e-6) << what << " " << F[t].label << " axis " << k;
            if (F[t].label=="Vxc_DFT") { sawXC=true; bigF=qchem::NanMax(bigF, std::fabs(fd)); }
        }
    }
    const std::pair<size_t,size_t> comps[]={{1,1},{2,2},{3,3},{1,2},{2,3},{3,1}};
    for (const auto& [i,j] : comps)
    {
        const auto Ep=strained(i,j, h), Em=strained(i,j,-h);
        // The raster arm takes the Richardson difference (4 D(h/2) - D(h))/3: a raster strains its own voxels, and the O(h^2) term of the plain
        // central difference sits at ~1e-6 there (the pre-existing LDA raster Hartree read 7.5e-7 at h 1e-4, 2026-12-09).
        std::vector<double> Ep2, Em2;
        if (raster) { for (const auto& x : strained(i,j, h/2)) Ep2.push_back(x.E); for (const auto& x : strained(i,j,-h/2)) Em2.push_back(x.E); }
        for (size_t t=0;t<V.size();t++)
        {
            ASSERT_TRUE(V[t].missing.empty()) << V[t].label;
            const double d1=(Ep[t].E-Em[t].E)/(2*h);
            const double fd= raster ? (4.0*(Ep2[t]-Em2[t])/h - d1)/3.0 : d1, an=V[t].V(i,j);
            std::cout << "[stress] " << what << " " << V[t].label.substr(0,30) << " (" << i << "," << j << "): analytic " << an << "  FD " << fd << "  diff " << an-fd << std::endl;
            EXPECT_NEAR(an, fd, 1e-6) << what << " " << V[t].label << " (" << i << "," << j << ")";
            if (V[t].label=="Vxc_DFT") bigV=qchem::NanMax(bigV, std::fabs(fd));
        }
    }
    EXPECT_TRUE(sawXC) << what << ": the GGA XC term was gated";
    EXPECT_GT(bigF, minF) << what << ": the XC force is not trivially small";
    EXPECT_GT(bigV, minV) << what << ": the XC term is stressed";
}
} // namespace
TEST(HamiltonianForces, OnAGPWBasisThePBEForceAndVirialAtFixedDAreTheirEnergysFiniteDifference_Si_k311_Long)
{
    RunOptions o; o.Nelec=8; o.species={{"Si",4}}; o.solid.densityEcut=20.0; o.label="gpw PBE Si k311";
    PBEForceAndVirialAtFixedDAreTheFiniteDifference("Si k311", {PWStressA(), {{14,rvec3_t(0,0,0)}, {14,rvec3_t(0.27,0.24,0.26)}}}, o,
                                                    {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, ivec3_t(3,1,1), 1, 1e-2, 0.1);
}
// THE RASTER GGA'S FORCE AND STRESS (lane S 2026-12-09, step R3): the same cell and k on the uniform XC raster.  The force is the LDA pair
// pullback at v - div w; the stress adds the strained spectral operator's -sum_sigma int d_a rho_sigma w_sigma,b to the raster's dilation.
TEST(HamiltonianForces, OnAGPWBasisThePBEForceAndVirialAtFixedDAreTheirEnergysFiniteDifference_Si_k311_Raster_Long)
{
    RunOptions o; o.Nelec=8; o.species={{"Si",4}}; o.solid.densityEcut=20.0; o.label="gpw PBE Si k311 raster";
    PBEForceAndVirialAtFixedDAreTheFiniteDifference("Si k311 raster", {PWStressA(), {{14,rvec3_t(0,0,0)}, {14,rvec3_t(0.27,0.24,0.26)}}}, o,
                                                    {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, ivec3_t(3,1,1), 1, 1e-2, 0.1, /*raster*/true);
}
TEST(HamiltonianForces, OnAGPWBasisThePBEForceAndVirialAtFixedDAreTheirEnergysFiniteDifference_NaF_Long)
{
    const Matrix3D<double> A0=Materials::Get("NaF_rocksalt").cell->GetCellMatrix();
    const Matrix3D<double> dist(1.01,0.02,-0.01,  0.02,0.99,0.015,  -0.01,0.015,1.0);   // the Si gate's shear and distortion
    RunOptions o; o.Nelec=8; o.species={{"Na",1},{"F",7}}; o.solid.densityEcut=40.0; o.label="gpw PBE NaF";
    o.seed=ChargeDensity::SeedStrategy::IonicSAD; o.ortho=CholeskyPivoted; o.orthoTol=1e-4;   // the NaF recipe (IntegrationTests/GPW/Harness.C)
    PBEForceAndVirialAtFixedDAreTheFiniteDifference("NaF", {dist*A0, {{11,rvec3_t(0,0,0)}, {9,rvec3_t(0.52,0.49,0.51)}}}, o,
                                                    {.data=BasisSet::Gaussian::BasisSetData::VALENCE_LOWQ_SR2}, ivec3_t(1,1,1), 1, 5e-4, 1e-2);
}

// THE SESSION'S FORCE ON PLANE WAVES: a forces request on the sheared, distorted Si cell carries −dE/dR at the converged D and its
// energy-weighted W (the Pulay sum is a plane wave's exact zero, so W runs but contributes nothing here: the molecular gate below checks W
// itself), against the central difference of the session's own re-converged energies, every atom and axis.  MEASURED 2026-11-11 (h 1e-3,
// the PW whole-force gate's step): |analytic − FD| <= 1.8e-9 at max|F| 0.032; 2e-8 as that gate.
TEST(HamiltonianForces, OnPlaneWavesTheSessionsForceIsTheFiniteDifferenceOfItsEnergy)
{
    SolidSession pes(PWStressSetup(), {SCFStage{PWStressParams(), SCFAccelerators::Type::Auto}});
    const PESGeometry ref=pes.Reference();
    auto p0=pes.ConvergeAt(ref.cell, ref.R, {.forces=true});
    ASSERT_TRUE(p0) << p0.Error().details;
    ASSERT_TRUE(p0->forces);
    const std::vector<rvec3_t>& F=*p0->forces;
    ASSERT_EQ(F.size(), ref.R.size());
    // The XC raster is fixed in space, so a rigid translation is not exact (the egg-box): measured |ΣF| 6.4e-8 on this cell.
    EXPECT_LT(norm(F[0]+F[1]), 1e-6) << "translation invariance, to the raster's egg-box";
    const double h=1e-3;
    double largest=0.0;
    for (size_t A=0;A<F.size();A++) for (int k=0;k<3;k++)
    {
        auto E=[&](double s)
        {
            auto R=ref.R; (k==0 ? R[A].x : k==1 ? R[A].y : R[A].z)+=s;
            auto p=pes.ConvergeAt(ref.cell, R);
            EXPECT_TRUE(p) << p.Error().details;
            return p ? p->energy : 0.0;
        };
        const double fd=-(E(h)-E(-h))/(2*h), an=C(F[A],k);
        std::cout << "[forces] PW session atom " << A << " axis " << k << ": analytic " << an << "  FD " << fd << "  diff " << an-fd << std::endl;
        EXPECT_NEAR(an, fd, 2e-8) << "atom " << A << " axis " << k;
        largest=qchem::NanMax(largest, std::fabs(fd));
    }
    EXPECT_GT(largest, 1e-2) << "the force is not trivially small";
}

// THE WAVE FUNCTION'S W (tWaveFunction::MakeEnergyWeightedDensity, user ruling 2026-12-14) is the band-resolved snapshot with weights f ε
// (qchem.SCFState: SnapshotState(..., weights), an independent loop: the full matrix, held complex), block for block: RHF and UHF water,
// free and SALC-blocked (several blocks, both spins).
TEST(ForceFacade, TheWaveFunctionsWIsTheSnapshotWeightedByFEps)
{
    const std::vector<RunOptions> cases{{.model=Model::HF, .molecule={.basis="dzvp"}}, {.model=Model::HF, .imposeSymmetry=true, .molecule={.basis="dzvp"}},
                                        {.spin=SpinGroup::Polarized, .model=Model::HF, .imposeSymmetry=true, .molecule={.basis="dzvp"}}};
    for (RunOptions o : cases)
    {
        o.scf=Tight(); auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), o)).TakeValue(); (void)c->Converge();
        ASSERT_TRUE(c->IsConverged());
        const BlockedMatrix W=ForceFacadeTests::EnergyWeighted(*c);
        const std::vector<StateBlock> blocks=ForceFacadeTests::Blocks(*c);
        std::vector<rvec_t> fe;
        for (const StateBlock& r : blocks)
        {
            rvec_t w(r.orbitals->GetNumOrbitals());
            size_t i=0;
            for (const auto* o : r.orbitals->Iterate()) w[i++]=o->GetOccupation()*o->GetEigenEnergy();
            fe.push_back(std::move(w));
        }
        const SavedState snap=SnapshotState(blocks, "molecule", fe);
        ASSERT_EQ(snap.blocks.size(), W.size());
        EXPECT_EQ(W.Of<dcmplx>().size(), 0u) << "a molecule's W is real";
        double largest=0.0;
        for (size_t b=0;b<blocks.size();b++)
        {
            const ReadOnly<hmat_t<double>> Wb=W.Of<double>()[blocks[b].irrep];   // the snapshot is in the run's block order, W keyed by irrep
            const size_t n=Wb.rows();
            ASSERT_EQ(snap.blocks[b].D.rows(), n);
            for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++)
            {
                EXPECT_NEAR(snap.blocks[b].D(i,j).real(), Wb(i,j), 1e-13) << "block " << b;
                EXPECT_EQ(snap.blocks[b].D(i,j).imag(), 0.0);
                largest=qchem::NanMax(largest, std::fabs(Wb(i,j)));
            }
        }
        EXPECT_GT(largest, 1.0) << "W is not trivially small";
    }
}

// THE QE ORACLE (channel B, CellHalf_Design §4 step 4): the same sheared, distorted Si cell at Ecut 10 Ha (ecutwfc 20 Ry, the same
// sphere), density ball 40 Ha (ecutrho 80 Ry), Γ, LDA (sla+vwn), our GTH q4 written as a UPF by CLIapps/gth2upf -- and NO strain allowance,
// so the G set IS QE's sphere.  QE's analytic stress is the derivative at its fixed G set too (no constant-Ecut Pulay correction on
// either side).  QE prints −σ (pressure positive); ours is σ = V/Ω, tensile positive.  The deck and output:
// ~/Code/qe-runs/Si/si_shear_e10.scf.{in,out} (pw.x, mpirun -np 1, 2026-11-10): E = −14.57926517 Ry, P = 373.33 kbar.
// THE WHOLE GPW FORCE AND STRESS (lane B 2026-11-19, READY 3): on the raster XC route every GPW term has its fixed-D force and virial
// (kinetic, the three PP terms, the fitted Hartree, the raw-gather XC, the Ewald sum) and the Pulay sum has the Bloch overlap's, so the
// session's force and stress are the derivatives of its RE-CONVERGED energy -- the PW gates' twins on the same sheared, distorted Si cell,
// 2 % allowance and SCF, the orbital basis GPW (SIPP_SR, Γ).  Every atom and axis (h 1e-3) and the six strain components (h 5e-4).
TEST(HamiltonianForces, OnAGPWRasterTheSessionsForceAndStressAreTheDerivativesOfItsEnergy_Long)
{
    RunOptions o; o.Nelec=8; o.species={{"Si",4}}; o.solid.densityEcut=20.0; o.label="gpw whole"; o.scf=PWStressParams(); o.accuracy.eps=0.0;
    SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform; o.solid.cellStrainAllowance=kPWStressAllowance;
    o.solid.quadratureMeshSymmetric=false;   // a FREE geometry run: one plain mesh at every point (SolidSession refuses a group-adapted one)
    const auto setup=SolidSetup::Resolve(Lattice_3D(PWStressCell(PWStressA()), ivec3_t(1,1,1)), {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o);
    SolidSession pes(setup, {SCFStage{PWStressParams(), SCFAccelerators::Type::Auto}});
    const PESGeometry ref=pes.Reference();
    auto p0=pes.ConvergeAt(ref.cell, ref.R, {.forces=true, .stress=true});
    ASSERT_TRUE(p0) << p0.Error().details;
    ASSERT_TRUE(p0->forces && p0->stress);
    const std::vector<rvec3_t>& F=*p0->forces;
    ASSERT_EQ(F.size(), ref.R.size());
    std::cout << "[gpw whole] |ΣF| " << norm(F[0]+F[1]) << " (the raster's egg-box)" << std::endl;
    double worstF=0.0, bigF=0.0;
    const double h=1e-3;
    for (size_t A=0;A<F.size();A++) for (int k=0;k<3;k++)
    {
        auto E=[&](double s)
        {
            auto R=ref.R; (k==0 ? R[A].x : k==1 ? R[A].y : R[A].z)+=s;
            auto p=pes.ConvergeAt(ref.cell, R);
            EXPECT_TRUE(p) << p.Error().details;
            return p ? p->energy : 0.0;
        };
        const double fd=-(E(h)-E(-h))/(2*h), an=C(F[A],k);
        std::cout << "[forces] GPW whole atom " << A << " axis " << k << ": analytic " << an << "  FD " << fd << "  diff " << an-fd << std::endl;
        worstF=qchem::NanMax(worstF, std::fabs(an-fd)); bigF=qchem::NanMax(bigF, std::fabs(fd));
    }
    const double Ω=std::fabs(Determinant(*ref.cell));
    rmat3d_t V; for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) V(i,j)=(*p0->stress)(i,j)*Ω;
    double worstV=0.0, bigV=0.0;
    const double hs=5e-4;
    const std::pair<size_t,size_t> comps[]={{1,1},{2,2},{3,3},{1,2},{2,3},{3,1}};
    for (const auto& [i,j] : comps)
    {
        auto E=[&](double s)
        {
            Matrix3D<double> Fm; Fm(i,j)+=s;
            std::vector<rvec3_t> R; for (const auto& r : ref.R) R.push_back(Fm*r);
            auto p=pes.ConvergeAt(Fm*(*ref.cell), R);
            EXPECT_TRUE(p) << p.Error().details;
            return p ? p->energy : 0.0;
        };
        const double fd=(E(hs)-E(-hs))/(2*hs);
        std::cout << "[stress] GPW whole (" << i << "," << j << "): analytic " << V(i,j) << "  FD " << fd << "  diff " << V(i,j)-fd
                  << "  (V_ji " << V(j,i) << ")" << std::endl;
        worstV=qchem::NanMax(worstV, std::fabs(V(i,j)-fd)); bigV=qchem::NanMax(bigV, std::fabs(fd));
    }
    std::cout << "[gpw whole] worst |F - FD| " << worstF << " of max|F| " << bigF << ";  worst |V - FD| " << worstV << " of max|V| " << bigV << std::endl;
    EXPECT_GT(bigF, 1e-2) << "the force is not trivially small";
    EXPECT_GT(bigV, 1e-2) << "the cell is stressed";
    // MEASURED 2026-11-19: |F - FD| <= 1.8e-7 (max|F| 0.045) and |V - FD| <= 2.3e-6 (max|V| 0.49) -- the SCF's 1e-8-per-electron floor
    // over h plus h^2 |E'''|/6; the raster's egg-box |ΣF| 2.2e-5 is no gate here.  A missing term of this cell's size (>= 1e-3) cannot hide.
    EXPECT_LT(worstF, 1e-6) << "the GPW force is not the derivative of the re-converged energy";
    EXPECT_LT(worstV, 1e-5) << "the GPW virial is not the strain derivative of the re-converged energy";
    for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) EXPECT_NEAR(V(i,j), V(j,i), 1e-7) << "the converged virial is symmetric (" << i << "," << j << ")";
}

TEST(HamiltonianStress, OnPlaneWavesSisStressIsQEs)
{
    RunOptions o; o.Nelec=8; o.species={{"Si",4}}; o.solid.densityEcut=40.0; o.label="pw stress vs QE";
    o.solid.orbitalBasis=RunOptions::Solid::OrbitalBasis::PlaneWave; o.solid.planeWaveEcut=10.0;
    o.scf=PWStressParams();
    const auto setup=SolidSetup::Resolve(Lattice_3D(PWStressCell(PWStressA()), ivec3_t(1,1,1)), {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o);
    auto c=SolidCalculation::Prepare(setup).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->Result());
    const double Ry=0.5, Om=PWStressCell(PWStressA()).GetCellVolume();
    const double Eqe=-14.57926517*Ry;
    const double Sqe[3][3]={{ 0.00253100, 0.00002719,-0.00023264},   // QE's "total stress" (Ry/bohr³) = −σ
                            { 0.00002719, 0.00251660, 0.00010460},
                            {-0.00023264, 0.00010460, 0.00256588}};
    const rmat3d_t V=ForceFacadeTests::Virial(*c);
    std::cout << std::setprecision(10) << "[stress vs QE] E = " << c->Result()->Energy() << "  QE " << Eqe << "  diff " << c->Result()->Energy()-Eqe << std::endl;
    for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++)
    {
        const double ours=V(i,j)/Om, qe=-Sqe[i-1][j-1]*Ry;
        std::cout << "[stress vs QE] σ(" << i << "," << j << ") = " << ours << "  QE " << qe << "  diff " << ours-qe
                  << " Ha/bohr³ (" << (ours-qe)*2.9421015697e5 << " kbar)" << std::endl;
        // MEASURED 2026-11-10: |Δσ| <= 2.7e-9 Ha/bohr³ (0.0008 kbar) -- QE prints the stress to 1e-8 Ry/bohr³ = 5e-9 Ha/bohr³, so this
        // IS its print precision.  1e-8 is two of its last digits; a missing term here is >= 1e-5.
        EXPECT_NEAR(ours, qe, 1e-8) << "σ(" << i << "," << j << ")";
    }
    // The energy at the same sphere: 1.7e-7 Ha (the XC rasters differ: ours is sized from the density ball, QE's is its 24³ FFT grid).
    EXPECT_NEAR(c->Result()->Energy(), Eqe, 1e-6);
}

// THE PZ81 LDA OPTION (xc.ldaCorrelation, lane H 2026-12-22, for policy.qeCompat): the same cell and sphere with pw.x's 'sla+pz'
// (~/Code/qe-runs/Si/si_shear_e10_pz.scf.out: E = -14.58258331 Ry, 1.66 mHa below the VWN5 run, so the option cannot pass by doing
// nothing).  Energy only, on the VWN gate's footing (1.7e-7 Ha there: the XC rasters differ, ours from the density ball, QE's 24^3).
TEST(HamiltonianStress, OnPlaneWavesSisPZ81EnergyIsQEs)
{
    RunOptions o; o.Nelec=8; o.species={{"Si",4}}; o.solid.densityEcut=40.0; o.label="pw PZ81 vs QE";
    o.solid.orbitalBasis=RunOptions::Solid::OrbitalBasis::PlaneWave; o.solid.planeWaveEcut=10.0;
    o.ldaCorrelation=Hamiltonian::LDACorrelation::PZ81;
    o.scf=PWStressParams();
    const auto setup=SolidSetup::Resolve(Lattice_3D(PWStressCell(PWStressA()), ivec3_t(1,1,1)), {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o);
    auto c=SolidCalculation::Prepare(setup).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->Result());
    const double Eqe=-14.58258331*0.5;
    std::cout << std::setprecision(10) << "[PZ81 vs QE] E = " << c->Result()->Energy() << "  QE " << Eqe << "  diff " << c->Result()->Energy()-Eqe << std::endl;
    EXPECT_NEAR(c->Result()->Energy(), Eqe, 1e-6);
}

// The two-species twin: NaF (Na q1, F q7) on the same shear, rocksalt a = 8.73 bohr with F off its site at (0.52, 0.47, 0.51), Ecut
// 15 Ha (ecutwfc 30 Ry), density ball 60 Ha (ecutrho 120 Ry), Γ.  ~/Code/qe-runs/NaF/naf_shear_e15.scf.{in,out} (2026-11-10):
// E = −44.66120417 Ry, P = −1996.64 kbar (the GTH F q7 at this cutoff is far from converged, which is beside the point: both codes
// differentiate the SAME discretised energy).
TEST(HamiltonianStress, OnPlaneWavesNaFsStressIsQEs)
{
    const double a=8.73, hf=0.5*a;
    const Matrix3D<double> A=Matrix3D<double>(1.01,0.02,-0.01,  0.02,0.99,0.015,  -0.01,0.015,1.0)*Matrix3D<double>(0.0,hf,hf,  hf,0.0,hf,  hf,hf,0.0);
    UnitCell cell(A);
    cell.AddAtom(11,rvec3_t(0.0,0.0,0.0));
    cell.AddAtom(9, rvec3_t(0.52,0.47,0.51));
    RunOptions o; o.Nelec=8; o.species={{"Na",1},{"F",7}}; o.solid.densityEcut=60.0; o.label="pw NaF stress vs QE";
    o.solid.orbitalBasis=RunOptions::Solid::OrbitalBasis::PlaneWave; o.solid.planeWaveEcut=15.0;
    // The Gaussian recipe is unread on a plane-wave basis, but it must still cover both elements.
    // PWStressParams' Δρ gate 1e-8 again (lane B 2026-11-25): the SCF used to plateau at Δρ ≈ 2-8e-8 from iteration 14 (E constant to 1e-14),
    // meeting 1e-8 only by a lucky sample, so the gate sat at 1e-7 meanwhile (user 2026-11-24).  The floor was PulayDMixer's bilinear
    // residual inner product (catastrophic cancellation, see its class note); with the residual held the SCF falls geometrically
    // (Δρ 1.7e-8 at 14, 7.0e-9 at 15, 3.9e-13 at 21).
    o.scf=PWStressParams();
    const auto setup=SolidSetup::Resolve(Lattice_3D(cell, ivec3_t(1,1,1)), {.data=BasisSet::Gaussian::BasisSetData::VALENCE_LOWQ}, o);
    auto c=SolidCalculation::Prepare(setup).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->Result());
    const double Ry=0.5, Om=cell.GetCellVolume(), Eqe=-44.66120417*Ry;
    const double Sqe[3][3]={{-0.01330020, 0.00045062,-0.00024944},   // QE's "total stress" (Ry/bohr³) = −σ
                            { 0.00045062,-0.01371509, 0.00021505},
                            {-0.00024944, 0.00021505,-0.01370339}};
    const rmat3d_t V=ForceFacadeTests::Virial(*c);
    std::cout << std::setprecision(10) << "[stress vs QE] NaF E = " << c->Result()->Energy() << "  QE " << Eqe << "  diff " << c->Result()->Energy()-Eqe << std::endl;
    for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++)
    {
        const double ours=V(i,j)/Om, qe=-Sqe[i-1][j-1]*Ry;
        std::cout << "[stress vs QE] NaF σ(" << i << "," << j << ") = " << ours << "  QE " << qe << "  diff " << ours-qe
                  << " Ha/bohr³ (" << (ours-qe)*2.9421015697e5 << " kbar)" << std::endl;
        // MEASURED 2026-11-10: |Δσ| <= 4.8e-9 Ha/bohr³ (0.0014 kbar), QE's print precision (5e-9), as on Si.
        EXPECT_NEAR(ours, qe, 1e-8) << "σ(" << i << "," << j << ")";
    }
    EXPECT_NEAR(c->Result()->Energy(), Eqe, 1e-6) << "measured 1.0e-7 Ha";
}

// ============================================================================================================================
// THE PER-TERM FORCE (MakeTermForces, MakeTermEnergies' derivative twin) and the DUNLAP HARTREE term's force (§13.2; lane B 2026-11-08).
// ============================================================================================================================
TEST(HamiltonianForces, ThePerTermForcesSumToTheForceWithoutItsPulayTerm)
{
    // E1 water: every term has its force, so Σ_t F_t is Forces at W = 0, term order is MakeTermEnergies', and nothing is missing.
    const Molecule h2o=GetMolecule("H2O");
    auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2o, {.model=Model::E1, .scf=AnyD(), .molecule={.basis="dzvp"}})).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->IsConverged());
    const auto D=ForceFacadeTests::Carry(*c);
    const auto Ft=ForceFacadeTests::TermForcesAt(c->SizedSetup(), ForceFacadeTests::Structure_(*c), D);
    const auto Et=ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), ForceFacadeTests::Structure_(*c), D);
    ASSERT_EQ(Ft.size(), Et.size()) << "one force per term energy";
    const rvec3vec_t F=ForceFacadeTests::Forces(*c, D, ForceFacadeTests::Zero(D));
    rvec3vec_t sum(F.size(), rvec3_t(0,0,0));
    for (const auto& t : Ft) { ASSERT_TRUE(t.missing.empty()) << t.missing; ASSERT_EQ(t.F.size(), F.size()); for (size_t A=0;A<F.size();A++) sum[A]+=t.F[A]; }
    for (size_t A=0;A<F.size();A++) EXPECT_LT(norm(sum[A]-F[A]), 1e-12) << "atom " << A;
}

TEST(HamiltonianForces, WithTheDunlapHartreeTheForceIsTheFiniteDifferenceOfTheReconvergedEnergy_Long)
{
    // Xα at α = 0: the XC term adds EXACTLY nothing (energy and potential ∝ α), so the Hamiltonian is Kinetic + Ven + IonIon + the default
    // (Dunlap) Hartree, and the force is their per-term forces plus the Pulay sum -- Forces() itself refuses while the XC term has no face,
    // so the test sums MakeTermForces and Tr(W ∂S/∂R) the way MakeForces does, skipping only that zero.  (The Dunlap term's own fixed-D
    // gate is TheDunlapHartreesForceAtFixedDIsItsEnergysFiniteDifference, since the fit's target is the fixed N.)  Each displaced point is a
    // full SCF (MinΔρ/N 1e-9, energy error second order); h = 1e-4 puts the FD's h²/6 |E‴| at ≲ 1e-8, so 2e-6 (relative above 1).
    // _Long: 18 displaced SCFs, ~59 s CPU serial (2026-11-08).
    const Molecule h2o=GetMolecule("H2O");
    RunOptions opts{.model=Model::Xalpha, .xalpha=0.0, .coulomb={.auxBasis="A1_coul"}, .molecule={.basis="dzvp"}};   // the Dunlap Hartree STATED (the δ default, user ruling 2026-11-22, would make the δ Hartree the subject)
    opts.scf=Tight(); auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2o, opts)).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->IsConverged());
    const auto D=ForceFacadeTests::Carry(*c);
    const auto Ft=ForceFacadeTests::TermForcesAt(c->SizedSetup(), ForceFacadeTests::Structure_(*c), D);
    const auto Et=ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), ForceFacadeTests::Structure_(*c), D);
    ASSERT_EQ(Ft.size(), Et.size());
    rvec3vec_t F=ForceFacadeTests::Pulay(*c, ForceFacadeTests::EnergyWeighted(*c));
    size_t missing=0; bool dunlap=false;
    for (size_t t=0;t<Ft.size();t++)
    {
        if (!Ft[t].missing.empty())
        {
            ++missing;
            EXPECT_EQ(Et[t].E, 0.0) << "only the α = 0 XC term may lack a force: " << Ft[t].missing;
            continue;
        }
        if (Et[t].entries=="Eee") dunlap=true;
        for (size_t A=0;A<F.size();A++) F[A]+=Ft[t].F[A];
    }
    EXPECT_EQ(missing, 0u) << "every term has its force (the α = 0 XC term's is the δ route's, exactly zero here; lane B 2026-11-22)";
    EXPECT_TRUE(dunlap) << "the Dunlap Hartree has its force";
    const double h=1e-4;
    rvec3_t sum(0,0,0);
    double largest=0.0;
    for (size_t A=0;A<F.size();A++)
    {
        sum+=F[A];
        for (int x=0;x<3;x++)
        {
            auto E=[&](double s){ opts.scf=Tight(); auto m=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(dynamic_cast<const Molecule&>(*MovedH2O(h2o,A,x,s)), opts)).TakeValue(); (void)m->Converge();
                                  EXPECT_TRUE(m->IsConverged()); return m->Energy(); };
            const double fd=(E(h)-E(-h))/(2*h);
            EXPECT_NEAR(C(F[A],x), -fd, 2e-6*std::max(1.0,std::fabs(fd))) << "atom " << A << " axis " << x;
            largest=qchem::NanMax(largest, std::fabs(fd));
        }
    }
    EXPECT_GT(largest, 1e-2) << "the force is not trivially small (a sign would show)";
    EXPECT_LT(norm(sum), 1e-8) << "translation invariance";
}

TEST(HamiltonianForces, UnderAPseudopotentialEachTermsForceAtFixedDIsItsEnergysFiniteDifference)
{
    // GTH-LDA water, DZVP, closed-form PP (GeometryOptimizationPlan §13.2): the local PP, the KB projectors, the kinetic term, the ion-ion
    // term (valence charges) and the Dunlap Hartree each against the central difference of its own energy at R ± h with the converged D
    // frozen (the Dunlap fit re-solved at each point under the FIXED N, so no λ piece: 2026-11-09), and since lane B 2026-11-22 the δ XC
    // term on the Becke mesh (its mesh rebuilt at R ± h).  Every term has its force.  Each is smooth in R: at h = 1e-4 the h²/6 |E‴| is ≲ 1e-8, so 2e-6.
    const Molecule h2o=GetMolecule("H2O");
    auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2o, {.model=Model::LDA, .pp="gth-lda-valence", .coulomb={.auxBasis="A1_coul"}, .scf=AnyD(), .molecule={.basis="dzvp"}})).TakeValue(); (void)c->Converge();   // the Dunlap Hartree STATED
    ASSERT_TRUE(c->IsConverged());
    const auto D=ForceFacadeTests::Carry(*c);
    const auto Ft=ForceFacadeTests::TermForcesAt(c->SizedSetup(), ForceFacadeTests::Structure_(*c), D);
    const auto Et=ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), ForceFacadeTests::Structure_(*c), D);
    ASSERT_EQ(Ft.size(), Et.size());
    std::vector<size_t> gated; size_t missing=0; bool local=false, kb=false;
    for (size_t t=0;t<Ft.size();t++)
    {
        if (!Ft[t].missing.empty()) { ++missing; std::cout<<"[forces] PP water still missing: "<<Ft[t].missing<<std::endl; continue; }
        local |= Et[t].label=="Ven_PP_Local";
        kb    |= Et[t].label=="Ven_PP_NonLocal";
        gated.push_back(t);
    }
    EXPECT_EQ(missing, 0u) << "every term has its force (the δ XC term since lane B 2026-11-22)";
    EXPECT_TRUE(local && kb) << "both PP terms have their force";
    const double h=1e-4;
    for (size_t t : gated)
    {
        rvec3_t sum(0,0,0);
        for (size_t A=0;A<Ft[t].F.size();A++)
        {
            sum+=Ft[t].F[A];
            for (int x=0;x<3;x++)
            {
                auto E=[&](double s){ return ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), *MovedH2O(h2o,A,x,s), D)[t].E; };
                const double fd=(E(h)-E(-h))/(2*h);
                EXPECT_NEAR(C(Ft[t].F[A],x), -fd, 2e-6*std::max(1.0,std::fabs(fd))) << Et[t].label << ", atom " << A << " axis " << x;
            }
        }
        EXPECT_LT(norm(sum), 1e-8) << Et[t].label << ": translation invariance";
    }
}

TEST(HamiltonianForces, TheDunlapHartreesForceAtFixedDIsItsEnergysFiniteDifference)
{
    // All-electron LDA water, DZVP, the default (Dunlap) Hartree: its force at the converged D frozen against the central difference of
    // its own energy entry, the fit re-solved at R ± h.  The fit is charge-constrained to the FIXED electron count N (user ruling
    // 2026-11-08, landed with lane S's 3b/3c), so stationarity in c leaves λ dN/dR = 0 and the fixed-D derivative IS the term's force --
    // the gate this term could not have while the target was Tr(DS), which moved with the basis (2e-4 relative on water then).  Smooth
    // in R: at h = 1e-4 the h²/6 |E‴| is ≲ 1e-8, so 2e-6 (relative above 1).
    const Molecule h2o=GetMolecule("H2O");
    auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2o, {.model=Model::LDA, .coulomb={.auxBasis="A1_coul"}, .scf=AnyD(), .molecule={.basis="dzvp"}})).TakeValue(); (void)c->Converge();   // STATED (the δ default, user ruling 2026-11-22, would make the δ Hartree the subject)
    ASSERT_TRUE(c->IsConverged());
    const auto D=ForceFacadeTests::Carry(*c);
    const auto Ft=ForceFacadeTests::TermForcesAt(c->SizedSetup(), ForceFacadeTests::Structure_(*c), D);
    const auto Et=ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), ForceFacadeTests::Structure_(*c), D);
    ASSERT_EQ(Ft.size(), Et.size());
    size_t t=Ft.size();
    for (size_t i=0;i<Ft.size();i++) if (Et[i].entries=="Eee") t=i;
    ASSERT_LT(t, Ft.size()) << "no Hartree (Eee) term";
    ASSERT_TRUE(Ft[t].missing.empty()) << Ft[t].missing;
    const double h=1e-4;
    rvec3_t sum(0,0,0);
    double largest=0.0;
    for (size_t A=0;A<Ft[t].F.size();A++)
    {
        sum+=Ft[t].F[A];
        for (int x=0;x<3;x++)
        {
            auto E=[&](double s){ return ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), *MovedH2O(h2o,A,x,s), D)[t].E; };
            const double fd=(E(h)-E(-h))/(2*h);
            EXPECT_NEAR(C(Ft[t].F[A],x), -fd, 2e-6*std::max(1.0,std::fabs(fd))) << Et[t].label << ", atom " << A << " axis " << x;
            largest=qchem::NanMax(largest, std::fabs(fd));
        }
    }
    EXPECT_GT(largest, 1e-2) << "the force is not trivially small (a sign would show)";
    EXPECT_LT(norm(sum), 1e-8) << "translation invariance";
}

// THE δ XC FORCE ON THE MOLECULAR BECKE MESH (lane B 2026-11-22; the molecular twin of the GPW free-Becke force, READY 4).  E_xc = Σ_g w_g
// e(ρ_D(r_g)) on the atom-centred mesh; at fixed D the functions move, the points ride their owners and the weights respond (the mesh's
// MolecularBeckeResponse, installed by MakeMolecularMesh).  All-electron LDA water, DZVP, the default mesh: the term's force against the
// central difference of its own energy entry ("Exc") with the converged D frozen and the MESH REBUILT at R ± h.  Smooth in R (the Becke
// partition is): at h = 1e-4 the h²/6 |E‴| is ≲ 1e-8, so 2e-6 (relative above 1).
TEST(HamiltonianForces, TheBeckeXCForceAtFixedDIsItsEnergysFiniteDifference)
{
    const Molecule h2o=GetMolecule("H2O");
    // Nothing stated about the Hartree: the route policy's pick (exact J for water); every route has its force.
    auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2o, {.model=Model::LDA, .scf=AnyD(), .molecule={.basis="dzvp"}})).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->IsConverged());
    EXPECT_TRUE(ForceFacadeTests::MissingdE_dR(*c).empty()) << "LDA water: every term has its force";
    const auto D=ForceFacadeTests::Carry(*c);
    const auto Ft=ForceFacadeTests::TermForcesAt(c->SizedSetup(), ForceFacadeTests::Structure_(*c), D);
    const auto Et=ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), ForceFacadeTests::Structure_(*c), D);
    // MakeTermForces lists MakeTermEnergies' terms term for term, the whole-system HF ones included (an exact J: the route policy picks
    // it for small molecules; CleanCode D-TERMS-OMIT-HF step 2).
    ASSERT_EQ(Ft.size(), Et.size()) << "one force per term energy";
    size_t t=Ft.size();
    for (size_t i=0;i<Et.size();i++) if (Et[i].entries=="Exc") t=i;
    ASSERT_LT(t, Ft.size()) << "no XC (Exc) term";
    ASSERT_TRUE(Ft[t].missing.empty()) << Ft[t].missing;
    const double h=1e-4;
    rvec3_t sum(0,0,0);
    double largest=0.0;
    for (size_t A=0;A<Ft[t].F.size();A++)
    {
        sum+=Ft[t].F[A];
        for (int x=0;x<3;x++)
        {
            auto E=[&](double s){ return ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), *MovedH2O(h2o,A,x,s), D)[t].E; };
            const double fd=(E(h)-E(-h))/(2*h);
            std::printf("  [Becke XC force] atom %zu %c  analytic % .10e  FD % .10e  diff %.2e\n", A, "xyz"[x], C(Ft[t].F[A],x), -fd, C(Ft[t].F[A],x)+fd);
            EXPECT_NEAR(C(Ft[t].F[A],x), -fd, 2e-6*std::max(1.0,std::fabs(fd))) << Et[t].label << ", atom " << A << " axis " << x;
            largest=qchem::NanMax(largest, std::fabs(fd));
        }
    }
    EXPECT_GT(largest, 1e-2) << "the force is not trivially small (a sign would show)";
    EXPECT_LT(norm(sum), 1e-8) << "translation invariance";
}

// THE GGA XC FORCE AT FIXED D (GGA stage 5b, lane S 2026-11-27): the Becke-mesh gate above for PBE.  E_xc = Σ_g w_g e(ρ, σ); at fixed D the
// functions move (∂ρ AND ∂∇ρ, the latter through the basis Hessian), the points ride their owners and the weights respond.  The term's force
// against the central difference of its own "Exc" entry, D frozen and the mesh REBUILT at R ± h; h = 1e-4, 2e-6 (relative above 1), as the
// LDA gate.  Closed-shell water (the ζ = 0 collapse) and the O₂ triplet (both channels, σ↑↓ coupling).
static void ExpectTheGGAXCForceIsItsEnergysFiniteDifference(const Molecule& mol, RunOptions o, const char* what)
{
    o.model=Model::PBE; o.scf=AnyD(); o.molecule.basis="dzvp";
    auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(mol, o)).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->IsConverged()) << what;
    const auto missing=ForceFacadeTests::MissingdE_dR(*c);
    for (const auto& m : missing) ADD_FAILURE() << what << ": " << m;
    const auto D=ForceFacadeTests::Carry(*c);
    const auto Ft=ForceFacadeTests::TermForcesAt(c->SizedSetup(), ForceFacadeTests::Structure_(*c), D);
    const auto Et=ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), ForceFacadeTests::Structure_(*c), D);
    // MakeTermForces lists MakeTermEnergies' terms term for term, the whole-system HF ones included (an exact J: the route policy picks
    // it for small molecules; CleanCode D-TERMS-OMIT-HF step 2).
    ASSERT_EQ(Ft.size(), Et.size()) << "one force per term energy";
    size_t t=Ft.size();
    for (size_t i=0;i<Et.size();i++) if (Et[i].entries=="Exc") t=i;
    ASSERT_LT(t, Ft.size()) << what << ": no XC (Exc) term";
    ASSERT_TRUE(Ft[t].missing.empty()) << Ft[t].missing;
    const double h=1e-4;
    rvec3_t sum(0,0,0);
    double largest=0.0;
    for (size_t A=0;A<Ft[t].F.size();A++)
    {
        sum+=Ft[t].F[A];
        for (int x=0;x<3;x++)
        {
            auto E=[&](double s){ return ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), *MovedH2O(mol,A,x,s), D)[t].E; };
            const double fd=(E(h)-E(-h))/(2*h);
            std::printf("  [GGA XC force] %s atom %zu %c  analytic % .10e  FD % .10e  diff %.2e\n", what, A, "xyz"[x], C(Ft[t].F[A],x), -fd, C(Ft[t].F[A],x)+fd);
            EXPECT_NEAR(C(Ft[t].F[A],x), -fd, 2e-6*std::max(1.0,std::fabs(fd))) << what << ", atom " << A << " axis " << x;
            largest=qchem::NanMax(largest, std::fabs(fd));
        }
    }
    EXPECT_GT(largest, 1e-2) << what << ": the force is not trivially small (a sign would show)";
    EXPECT_LT(norm(sum), 1e-8) << what << ": translation invariance";
}
TEST(HamiltonianForces, TheGGAXCForceAtFixedDIsItsEnergysFiniteDifference)
{
    ExpectTheGGAXCForceIsItsEnergysFiniteDifference(GetMolecule("H2O"), {}, "H2O PBE");
}
TEST(HamiltonianForces, TheGGAXCForceAtFixedDIsItsEnergysFiniteDifference_O2Triplet)
{
    Molecule o2;
    o2.Insert(Site{8, Vector3D<double>(0, 0,  1.10)});   // off the PBE bond length: a real force along z
    o2.Insert(Site{8, Vector3D<double>(0.05, 0.03, -1.10)});   // and a little off-axis, so x and y are probed too
    ExpectTheGGAXCForceIsItsEnergysFiniteDifference(o2, {.multiplicity=3}, "O2 triplet PBE");
}

// THE WHOLE PBE FORCE (GGA stage 5b): every term's force plus the Pulay sum against the central difference of the RE-CONVERGED energy, PBE
// water, DZVP, the default Hartree (nothing stated).  As the LDA twin: MinΔρ/N 1e-9, h = 1e-4, 2e-6 (relative above 1).  _Long: 18 SCFs.
TEST(HamiltonianForces, WithTheGGAXCThePBEForceIsTheFiniteDifferenceOfTheReconvergedEnergy_Long)
{
    const Molecule h2o=GetMolecule("H2O");
    RunOptions opts{.model=Model::PBE, .molecule={.basis="dzvp"}};
    opts.scf=Tight(); auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2o, opts)).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->IsConverged());
    ASSERT_TRUE(ForceFacadeTests::MissingdE_dR(*c).empty());
    const rvec3vec_t F=ForceFacadeTests::Forces(*c, ForceFacadeTests::Carry(*c), ForceFacadeTests::EnergyWeighted(*c));
    const double h=1e-4;
    rvec3_t sum(0,0,0);
    double largest=0.0;
    for (size_t A=0;A<F.size();A++)
    {
        sum+=F[A];
        for (int x=0;x<3;x++)
        {
            auto E=[&](double s){ opts.scf=Tight(); auto m=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(dynamic_cast<const Molecule&>(*MovedH2O(h2o,A,x,s)), opts)).TakeValue(); (void)m->Converge();
                                  EXPECT_TRUE(m->IsConverged()); return m->Energy(); };
            const double fd=(E(h)-E(-h))/(2*h);
            std::printf("  [PBE force] atom %zu %c  analytic % .10e  FD % .10e  diff %.2e\n", A, "xyz"[x], C(F[A],x), -fd, C(F[A],x)+fd);
            EXPECT_NEAR(C(F[A],x), -fd, 2e-6*std::max(1.0,std::fabs(fd))) << "atom " << A << " axis " << x;
            largest=qchem::NanMax(largest, std::fabs(fd));
        }
    }
    EXPECT_GT(largest, 1e-2) << "the force is not trivially small (a sign would show)";
    EXPECT_LT(norm(sum), 1e-8) << "translation invariance";
}

// THE WHOLE LDA FORCE (lane B 2026-11-22): every term's force (the δ XC on the Becke mesh with its weight response, the Dunlap Hartree, the
// 1E terms, the ion-ion sum) plus the Pulay sum against the central difference of the RE-CONVERGED energy, all-electron LDA water, DZVP.
// The Coulomb route is STATED (the Dunlap fit), so the claim holds across lane S's δ-default Hartree flip.  Each displaced point is a
// full SCF (MinΔρ/N 1e-9); h = 1e-4, so 2e-6 (relative above 1), as the Dunlap whole-force gate.  _Long: 18 displaced SCFs.
TEST(HamiltonianForces, WithTheBeckeXCTheLDAForceIsTheFiniteDifferenceOfTheReconvergedEnergy_Long)
{
    const Molecule h2o=GetMolecule("H2O");
    RunOptions opts{.model=Model::LDA, .coulomb={.auxBasis="A1_coul"}, .molecule={.basis="dzvp"}};   // STATED: the A1_coul Dunlap fit, not the δ default
    opts.scf=Tight(); auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2o, opts)).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->IsConverged());
    ASSERT_TRUE(ForceFacadeTests::MissingdE_dR(*c).empty());
    const rvec3vec_t F=ForceFacadeTests::Forces(*c, ForceFacadeTests::Carry(*c), ForceFacadeTests::EnergyWeighted(*c));
    const double h=1e-4;
    rvec3_t sum(0,0,0);
    double largest=0.0;
    for (size_t A=0;A<F.size();A++)
    {
        sum+=F[A];
        for (int x=0;x<3;x++)
        {
            auto E=[&](double s){ opts.scf=Tight(); auto m=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(dynamic_cast<const Molecule&>(*MovedH2O(h2o,A,x,s)), opts)).TakeValue(); (void)m->Converge();
                                  EXPECT_TRUE(m->IsConverged()); return m->Energy(); };
            const double fd=(E(h)-E(-h))/(2*h);
            std::printf("  [LDA force] atom %zu %c  analytic % .10e  FD % .10e  diff %.2e\n", A, "xyz"[x], C(F[A],x), -fd, C(F[A],x)+fd);
            EXPECT_NEAR(C(F[A],x), -fd, 2e-6*std::max(1.0,std::fabs(fd))) << "atom " << A << " axis " << x;
            largest=qchem::NanMax(largest, std::fabs(fd));
        }
    }
    EXPECT_GT(largest, 1e-2) << "the force is not trivially small (a sign would show)";
    EXPECT_LT(norm(sum), 1e-8) << "translation invariance";
}

// THE δ HARTREE's FORCE AT FIXED D (lane S 2026-11-23; design note lane-s-DeltaHartree-force-design.md).  E_H = ½ qᵀKq, q_g = w_g ρ_D(r_g),
// on the Hamiltonian's nonlinear mesh (shared with Vxc), K the radial Poisson solve.  Its three legs: the weights' response (lane B's mesh
// face), ρ at the moving points (lane B's block face), and the operator's cross-site reads (K's own pullback).  Legs 1-2 read v̄ = ½(K + Kᵀ)q,
// which the operator answers itself (user ruling 2026-11-23).  With v = Kq in its place this gate missed by 7e-5 Ha/bohr (K's asymmetry on a
// converged all-electron density, 100x the synthetic estimate); with v̄, 1.1e-8.  All-electron LDA water, DZVP, the δ Hartree
// STATED (coulomb.fit Delta: the route policy would pick exact J for water): the term's force against the central difference of its own energy entry ("Eee") with the converged D frozen and the
// mesh REBUILT at R ± h.  2e-6 (relative above 1), as the Dunlap and Becke XC gates.
TEST(HamiltonianForces, TheDeltaHartreeForceAtFixedDIsItsEnergysFiniteDifference)
{
    const Molecule h2o=GetMolecule("H2O");
    auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2o, {.model=Model::LDA, .coulomb={.fit=Hamiltonian::CoulombFit::Delta}, .scf=AnyD(), .molecule={.basis="dzvp"}})).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->IsConverged());
    EXPECT_TRUE(ForceFacadeTests::MissingdE_dR(*c).empty()) << "LDA water on the δ Hartree: every term has its force";
    const auto D=ForceFacadeTests::Carry(*c);
    const auto Ft=ForceFacadeTests::TermForcesAt(c->SizedSetup(), ForceFacadeTests::Structure_(*c), D);
    const auto Et=ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), ForceFacadeTests::Structure_(*c), D);
    ASSERT_EQ(Ft.size(), Et.size());
    size_t t=Ft.size();
    for (size_t i=0;i<Ft.size();i++) if (Et[i].entries=="Eee") t=i;
    ASSERT_LT(t, Ft.size()) << "no Hartree (Eee) term";
    ASSERT_TRUE(Ft[t].missing.empty()) << Ft[t].missing;
    const double h=1e-4;
    rvec3_t sum(0,0,0);
    double largest=0.0, worst=0.0;
    for (size_t A=0;A<Ft[t].F.size();A++)
    {
        sum+=Ft[t].F[A];
        for (int x=0;x<3;x++)
        {
            auto E=[&](double s){ return ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), *MovedH2O(h2o,A,x,s), D)[t].E; };
            const double fd=(E(h)-E(-h))/(2*h);
            std::printf("  [δ Hartree force] atom %zu %c  analytic % .10e  FD % .10e  diff %.2e\n", A, "xyz"[x], C(Ft[t].F[A],x), -fd, C(Ft[t].F[A],x)+fd);
            EXPECT_NEAR(C(Ft[t].F[A],x), -fd, 2e-6*std::max(1.0,std::fabs(fd))) << Et[t].label << ", atom " << A << " axis " << x;
            largest=qchem::NanMax(largest, std::fabs(fd)); worst=qchem::NanMax(worst, std::fabs(C(Ft[t].F[A],x)+fd));
        }
    }
    std::printf("  [δ Hartree force] max |analytic - FD| %.2e Ha/bohr (measured 1.1e-8: the FD's own h² error)\n", worst);
    EXPECT_GT(largest, 1e-2) << "the force is not trivially small (a sign would show)";
    EXPECT_LT(norm(sum), 1e-8) << "translation invariance";
}

// EACH TERM'S H AGAINST ITS OWN ENERGY'S D-GRADIENT, ON THE δ AND MULTIPOLE ROUTES (lane B 2026-12-06, X-a; user: "the required, more
// efficient, more specific *unit* test").  Water LDA dzvp, along several random symmetric directions dD: Tr(H_t dD) against the central
// difference of the term's energy E_t(D ± h dD) at fixed geometry, the error scaled by ‖H_t‖_F ‖dD‖_F (a ratio to Tr(H dD) itself depends on
// how much one direction cancels: 2.7e-7 and 2.3e-6 on two draws).  Hartree energies are exactly quadratic in D, so one central difference
// is exact to roundoff; XC is not, so its difference is Richardson-extrapolated over h and h/2 (error O(h^4)).
//  - δ Hartree (K̄q, the gradient of ½qᵀKq) and δ XC (pin 30's exact pair): H = dE/dD, the controls.
//  - The multipole Hartree operator answers the EXACT ∂E/∂q of its two-leg energy qᵀKq − ½S(q) since X-a-2 (2026-12-06), so it is gated
//    at the δ level.  Before, Kq missed by 6.9e-8 and K̄q by 1.4e-7 here: neither is that energy's gradient on several sites (pin 32a).
//  - The multipole Vxc (VxcFit::Multipole, lane S's MultipoleFitSpace, never MultipoleFit_IBS) is a fitted-potential cell: H is the fitted
//    v, the energy is E_xc[ρ[D]] (pin 28), so H is not dE/dD either.  Its departure is a property of the MESH it fits on, so its ceiling is
//    measured on the run's own climbed mesh, in the _Long twin below.
// The identities hold at ANY D on ANY mesh, so this gate takes the any-D SCF gate and a STATED small mesh, (50, 17) Lebedev (lane B
// 2026-12-15, controller's slow-test pass: 212 s serial -> 16 s; the climbed mesh's pilot and the multipole radial Poisson solves were the
// cost).  The controls measured 5.5e-13 (δ Hartree), 2.6e-12 (δ XC) and 6.8e-13 (multipole Hartree) there; 1.6e-12 / 5.7e-12 on the climbed
// mesh, 2026-12-06.  Worst of 3 directions, scaled by ‖H‖_F ‖dD‖_F.
namespace
{
using Hamiltonian::CoulombFit; using Hamiltonian::VxcFit;
//! Water LDA dzvp on the stated Hartree and Vxc routes, converged at the any-D gate; \a statedMesh: on (50, 17) Lebedev, else the climbed mesh.
std::unique_ptr<MoleculeCalculation> WaterOnRoutes(CoulombFit coulomb, VxcFit vxc, bool statedMesh)
{
    RunOptions o{.model=Model::LDA, .vxcFit=vxc, .coulomb={.fit=coulomb}, .scf=AnyD(), .molecule={.basis="dzvp"}};
    if (statedMesh)
    {
        o.quadratureMesh=qcMesh::MeshParams{};
        o.quadratureMesh->nRadial=50; o.quadratureMesh->angular=qcMesh::AngularKind::Lebedev; o.quadratureMesh->angularDegree=17;
    }
    auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), o)).TakeValue();
    (void)c->Converge();
    EXPECT_TRUE(c->IsConverged());
    return c;
}
//! Random symmetric directions dD and the steps along each: (h, -h), or (h, -h, h/2, -h/2) for a Richardson difference.
struct HvsDirections
{
    static constexpr int    nDir=3;
    static constexpr double h=1e-3;
    std::mt19937 rng{20261206};
    std::uniform_real_distribution<double> u{-1.0, 1.0};
    tBlockedMatrix<double> Draw(const tBlockedMatrix<double>& like) {return RandomLike(like, [&]{return u(rng);});}
};
//! The worst scaled error of \a H against \a c's term \a entries over the random directions: Tr(H dD) - dE/dD, over ‖H‖ ‖dD‖.
double WorstHvsdE(const MoleculeCalculation& c, const tBlockedMatrix<double>& H, const std::string& entries, bool quadratic, HvsDirections& dirs)
{
    const double h=HvsDirections::h;
    const auto D=ForceFacadeTests::Carry(c);
    std::vector<std::remove_cvref_t<decltype(D)>> at;
    std::vector<tBlockedMatrix<double>> dD;
    const std::vector<double> steps= quadratic ? std::vector<double>{h,-h} : std::vector<double>{h,-h,h/2,-h/2};
    for (int n=0;n<HvsDirections::nDir;n++)
    {
        const tBlockedMatrix<double> dir=dirs.Draw(D.D);
        for (double s : steps) {auto x=D; x.D=D.D+s*dir; at.push_back(x);}
        dD.push_back(dir);
    }
    const std::vector<double> E=ForceFacadeTests::TermEnergyAtEach(c, at, entries);
    double w=0.0;
    for (int n=0;n<HvsDirections::nDir;n++)
    {
        const double* e=&E[n*steps.size()];
        const double fd= quadratic ? (e[0]-e[1])/(2*h) : (4*(e[2]-e[3])/h-(e[0]-e[1])/(2*h))/3;
        w=qchem::NanMax(w, std::fabs(Tr(H,dD[n])-fd)/(H.FrobeniusNorm()*dD[n].FrobeniusNorm()));
    }
    return w;
}
} // namespace

TEST(HamiltonianForces, EachTermsHAgainstItsEnergysDGradient_DeltaAndMultipole)
{
    HvsDirections dirs;
    {
        auto c=WaterOnRoutes(CoulombFit::Delta, VxcFit::Auto, true);
        const auto D=ForceFacadeTests::Carry(*c);
        const double eH=WorstHvsdE(*c, ForceFacadeTests::TermMatrices(*c, D, "Eee"), "Eee", true,  dirs);
        const double eX=WorstHvsdE(*c, ForceFacadeTests::TermMatrices(*c, D, "Exc"), "Exc", false, dirs);
        std::printf("  [H vs dE/dD] delta Hartree      %.3e   delta XC %.3e   (worst of %d, scaled by |H| |dD|)\n", eH, eX, HvsDirections::nDir);
        EXPECT_LT(eH, 1e-10) << "δ Hartree: K̄q is dE/dD";
        EXPECT_LT(eX, 1e-10) << "δ XC: pin 30's exact pair";
        // The multipole Hartree at ITS converged D: its H (the exact ∂E/∂q, X-a-2) against its energy.
        auto m=WaterOnRoutes(CoulombFit::Multipole, VxcFit::Auto, true);
        const auto Dm=ForceFacadeTests::Carry(*m);
        const double eK=WorstHvsdE(*m, ForceFacadeTests::TermMatrices(*m, Dm, "Eee"), "Eee", true, dirs);
        std::printf("  [H vs dE/dD] multipole Hartree  %.3e\n", eK);
        EXPECT_LT(eK, 1e-10) << "the multipole Hartree's H is its energy's exact gradient (X-a-2)";
    }
    // NO TERM MISSED (once also checked end to end by a GDM run on the multipole Vxc, retired 2026-12-19 when GDM became refused there):
    // with the multipole for BOTH, along the same directions, the WHOLE H's departure from dE/dD is the Hartree's plus the XC's, every
    // other term exact.
    {
        auto c=WaterOnRoutes(CoulombFit::Multipole, VxcFit::Multipole, true);
        const auto D=ForceFacadeTests::Carry(*c);
        const double h=HvsDirections::h;
        std::vector<tBlockedMatrix<double>> dD;
        std::vector<std::remove_cvref_t<decltype(D)>> at;
        for (int n=0;n<HvsDirections::nDir;n++)
        {
            const tBlockedMatrix<double> dir=dirs.Draw(D.D);
            for (double s : {h,-h,h/2,-h/2}) {auto x=D; x.D=D.D+s*dir; at.push_back(x);}
            dD.push_back(dir);
        }
        auto miss=[&](const std::string& entries)   // per direction: Tr(H dD) - dE/dD (Richardson: exact for the quadratic Hartree too)
        {
            const auto H=ForceFacadeTests::TermMatrices(*c, D, entries);
            const auto E=ForceFacadeTests::TermEnergyAtEach(*c, at, entries);
            std::vector<double> m;
            for (int n=0;n<HvsDirections::nDir;n++) { const double* e=&E[4*n]; m.push_back(Tr(H,dD[n])-(4*(e[2]-e[3])/h-(e[0]-e[1])/(2*h))/3); }
            return m;
        };
        const auto mH=miss("Eee"), mX=miss("Exc"), mAll=miss("*");
        for (int n=0;n<HvsDirections::nDir;n++)
        {
            std::printf("  [H vs dE/dD] both multipole, direction %d: whole H % .3e = Hartree % .3e + XC % .3e (sum % .3e)\n", n, mAll[n], mH[n], mX[n], mH[n]+mX[n]);
            EXPECT_NEAR(mAll[n], mH[n]+mX[n], 1e-3*std::fabs(mAll[n])+1e-9) << "a term other than the multipole Hartree and XC departs from dE/dD";
            EXPECT_GT(std::fabs(mAll[n]), 1e-7) << "the two departures are not trivially small here (else this check proves nothing)";
        }
    }
}

// THE MULTIPOLE VXC's DEPARTURE FROM dE/dD ON THE RUN'S OWN CLIMBED MESH (split from the gate above, lane B 2026-12-15): a ceiling at the
// measured value, 4.7e-7 (2026-12-06; 4.67e-7 again 2026-12-15).  The departure is the fitted-potential cell's (pin 32a, OpenWork §3B) and
// depends on the mesh it fits on: 1.0e-4 on the short gate's (50, 17).  The climbed mesh's pilot is the cost (~40 s serial): the long tier.
TEST(HamiltonianForces, TheMultipoleVxcsHDepartsFromItsEnergysDGradientByItsMeasuredCeiling_Long)
{
    HvsDirections dirs;
    auto c=WaterOnRoutes(CoulombFit::Delta, VxcFit::Multipole, false);
    // The ceiling is the worst of 3 RANDOM directions, so it was measured on a draw: the one gate it came from drew 9 directions (δ Hartree,
    // δ XC, multipole Hartree) before it, so replay them (the same basis, so the same element count).  A fresh draw reads 1.24e-6.
    for (int n=0;n<3*HvsDirections::nDir;n++) (void)dirs.Draw(ForceFacadeTests::Carry(*c).D);
    const double eX=WorstHvsdE(*c, ForceFacadeTests::TermMatrices(*c, ForceFacadeTests::Carry(*c), "Exc"), "Exc", false, dirs);
    std::printf("  [H vs dE/dD] multipole XC       %.3e\n", eX);
    EXPECT_LT(eX, 6e-7) << "the multipole Vxc is a fitted-potential cell (pin 32): measured 4.7e-7";
}

// ONE SITE: THE MULTIPOLE HARTREE'S H AGAINST ITS ENERGY'S D-GRADIENT (lane B 2026-12-06; controller: measure before scoping the multipole
// GDM refusal).  On one site Synthesize at the site's own nodes is Momentsᵀ, so qᵀKq = QᵀSolveQ = S(q) and the two-leg energy is
// ½QᵀSolveQ: H = Kq misses dE/dD by exactly the radial solve's own asymmetry ½(Solve − Solveᵀ), which grows with l.  (The departure is
// NOT cross-site, as X-a's first reading had it.)  MEASURED, worst of 3 random symmetric dD scaled by ‖H‖‖dD‖ (the energy is quadratic, so
// one central difference is exact): a one-site molecule (Ne, multipole stated, channels to lMax) 7.0e-8; the ATOM facade, Hartree unstated
// (Ar, LDA: the radial l = 0 route) 4.5e-10.  The δ controls read 1.6e-12, so neither is roundoff.
TEST(HamiltonianForces, OneSitesMultipoleHartreeHIsItsEnergysDGradient)
{
    std::mt19937 rng(20261206);
    std::uniform_real_distribution<double> u(-1.0,1.0);
    const double h=1e-3;
    auto randomDir=[&](const tBlockedMatrix<double>& D) {return RandomLike(D, [&]{return u(rng);});};
    auto shifted=[](const tBlockedMatrix<double>& D, const tBlockedMatrix<double>& dir, double s) {return D+s*dir;};
    // (a) a one-site molecule on the molecular mesh, the multipole Hartree stated (angular channels to its lMax)
    {
        Molecule ne;
        ne.Insert(Site{10, Vector3D<double>(0,0,0)});
        auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(ne, {.model=Model::LDA, .coulomb={.fit=Hamiltonian::CoulombFit::Multipole}, .molecule={.basis="dzvp"}})).TakeValue();
        (void)c->Converge();
        const auto D=ForceFacadeTests::Carry(*c);
        const auto H=ForceFacadeTests::TermMatrices(*c, D, "Eee");
        double worst=0.0;
        for (int n=0;n<3;n++)
        {
            const auto dir=randomDir(D.D);
            auto xp=D, xm=D; xp.D=shifted(D.D,dir,h); xm.D=shifted(D.D,dir,-h);
            const auto E=ForceFacadeTests::TermEnergyAtEach(*c, {xp, xm}, "Eee");
            worst=qchem::NanMax(worst, std::fabs(Tr(H,dir)-(E[0]-E[1])/(2*h))/(H.FrobeniusNorm()*dir.FrobeniusNorm()));
        }
        std::printf("  [one site] Ne molecule, multipole Hartree: %.3e (worst of 3, scaled)\n", worst);
        EXPECT_LT(worst, 1e-10) << "one site, channels to lMax: the exact gradient (X-a-2; Kq missed by the solve's asymmetry, 7.0e-8)";
    }
    // (b) the ATOM facade, its Hartree unstated (the radial l = 0 multipole route): Ne, Ar and Rn (the user's multipole plan step 2; Rn
    // measured 7e-14..1e-13 on its Slater pools)
    for (int Z : {10, 18, 86})
    {
        auto c=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, {.model=Model::LDA})).TakeValue();
        (void)c->Converge();
        const auto D=ForceFacadeTests::AtomD(*c);
        const auto H=ForceFacadeTests::AtomTermMatrices(*c, D, "Eee");
        ASSERT_EQ(H.size(), D.size());
        double worst=0.0;
        for (int n=0;n<3;n++)
        {
            const auto dir=randomDir(D);
            const double fd=(ForceFacadeTests::AtomTermEnergyAt(*c, shifted(D,dir,h), "Eee")-ForceFacadeTests::AtomTermEnergyAt(*c, shifted(D,dir,-h), "Eee"))/(2*h);
            worst=qchem::NanMax(worst, std::fabs(Tr(H,dir)-fd)/(H.FrobeniusNorm()*dir.FrobeniusNorm()));
        }
        std::printf("  [one site] Z=%d atom facade, Hartree unstated (multipole l = 0): %.3e (worst of 3, scaled, %zu blocks)\n", Z, worst, H.size());
        EXPECT_LT(worst, 1e-10) << "Z=" << Z << ": the atom facade's l = 0 multipole Hartree is the exact gradient (X-a-2; Ar's Kq missed by 4.5e-10)";
    }
}

// THE WHOLE LDA FORCE ON THE δ DEFAULT (lane S 2026-11-23): the δ Hartree's force (above) with lane B's δ XC, the 1E terms, the ion-ion sum
// and the Pulay sum against the central difference of the RE-CONVERGED energy, all-electron LDA water, DZVP, the δ Hartree stated.  Here the
// SCF's own stationarity enters: the Fock is built from v̄ = ½(K + Kᵀ)q, so H = ∂E/∂D and the converged D is stationary for the energy the
// FD differentiates (with v = Kq it missed by 7e-5; measured 6e-9 now).  Each displaced point is a full SCF (MinΔρ/N 1e-9); h = 1e-4, so
// 2e-6 (relative above 1).  _Long: 18 SCFs.
TEST(HamiltonianForces, OnTheDeltaHartreeTheLDAForceIsTheFiniteDifferenceOfTheReconvergedEnergy_Long)
{
    const Molecule h2o=GetMolecule("H2O");
    RunOptions opts{.model=Model::LDA, .coulomb={.fit=Hamiltonian::CoulombFit::Delta}, .molecule={.basis="dzvp"}};   // δ STATED (the route policy would pick exact J)
    opts.scf=Tight(); auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2o, opts)).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->IsConverged());
    ASSERT_TRUE(ForceFacadeTests::MissingdE_dR(*c).empty());
    const rvec3vec_t F=ForceFacadeTests::Forces(*c, ForceFacadeTests::Carry(*c), ForceFacadeTests::EnergyWeighted(*c));
    const double h=1e-4;
    rvec3_t sum(0,0,0);
    double largest=0.0;
    for (size_t A=0;A<F.size();A++)
    {
        sum+=F[A];
        for (int x=0;x<3;x++)
        {
            auto E=[&](double s){ opts.scf=Tight(); auto m=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(dynamic_cast<const Molecule&>(*MovedH2O(h2o,A,x,s)), opts)).TakeValue(); (void)m->Converge();
                                  EXPECT_TRUE(m->IsConverged()); return m->Energy(); };
            const double fd=(E(h)-E(-h))/(2*h);
            std::printf("  [δ LDA force] atom %zu %c  analytic % .10e  FD % .10e  diff %.2e\n", A, "xyz"[x], C(F[A],x), -fd, C(F[A],x)+fd);
            EXPECT_NEAR(C(F[A],x), -fd, 2e-6*std::max(1.0,std::fabs(fd))) << "atom " << A << " axis " << x;
            largest=qchem::NanMax(largest, std::fabs(fd));
        }
    }
    EXPECT_GT(largest, 1e-2) << "the force is not trivially small (a sign would show)";
    EXPECT_LT(norm(sum), 1e-8) << "translation invariance";
}

// ============================================================================================================================
// THE HF FORCE (§13.2; lane B 2026-11-08): the Coulomb and exchange terms through the density's sweep pullbacks, so every HF term has one.
// ============================================================================================================================
TEST(HamiltonianForces, TheHFCoulombAndExchangeForcesAtFixedDAreTheirEnergysFiniteDifference)
{
    // HF water, DZVP, RHF and UHF: the Coulomb (Eee = ½ Tr DJ) and exchange (Exc = ½ Σ_σ Scale Tr D_σ K_σ) forces at the converged D
    // frozen, against the central difference of each one's OWN term energy at R ± h, the same index in MakeTermEnergies (which lists the
    // whole-system HF terms since CleanCode D-TERMS-OMIT-HF step 2, as every other term's gate reads it).  Both are quadratic in D and
    // their matrices are their energies' D-gradients, so nothing is left out.  Smooth in R: at h = 1e-4 the h²/6 |E‴| is ≲ 1e-8, so 2e-6
    // (relative above 1).
    const Molecule h2o=GetMolecule("H2O");
    for (SpinGroup spin : {SpinGroup::UnPolarized, SpinGroup::Polarized})
    {
        auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2o, {.spin=spin, .model=Model::HF, .scf=AnyD(), .molecule={.basis="dzvp"}})).TakeValue(); (void)c->Converge();
        ASSERT_TRUE(c->IsConverged());
        EXPECT_TRUE(ForceFacadeTests::MissingdE_dR(*c).empty()) << "every HF term has its force";
        const auto D=ForceFacadeTests::Carry(*c);
        const auto Ft=ForceFacadeTests::TermForcesAt(c->SizedSetup(), ForceFacadeTests::Structure_(*c), D);
        const auto Et=ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), ForceFacadeTests::Structure_(*c), D);
        ASSERT_EQ(Ft.size(), Et.size()) << "one force per term energy, the HF terms included";
        for (const auto& [label, entry] : {std::pair<std::string,std::string>{"Vee_Exact", "Eee"}, {"Vxc_HF", "Exc"}})
        {
            size_t k=Ft.size();
            for (size_t i=0;i<Ft.size();i++) if (Ft[i].label==label) k=i;
            ASSERT_LT(k, Ft.size()) << "no term labelled " << label;
            ASSERT_EQ(Et[k].label, Ft[k].label) << "the energies and the forces list one term order";
            ASSERT_EQ(Et[k].entries, entry);
            const Hamiltonian::TermForce* t=&Ft[k];
            ASSERT_TRUE(t->missing.empty()) << t->missing;
            const double h=1e-4;
            rvec3_t sum(0,0,0);
            for (size_t A=0;A<t->F.size();A++)
            {
                sum+=t->F[A];
                for (int x=0;x<3;x++)
                {
                    auto E=[&](double s){ return ForceFacadeTests::TermEnergiesAt(c->SizedSetup(), *MovedH2O(h2o,A,x,s), D)[k].E; };
                    const double fd=(E(h)-E(-h))/(2*h);
                    EXPECT_NEAR(C(t->F[A],x), -fd, 2e-6*std::max(1.0,std::fabs(fd)))
                        << (spin==SpinGroup::Polarized ? "UHF " : "RHF ") << label << ", atom " << A << " axis " << x;
                }
            }
            EXPECT_LT(norm(sum), 1e-8) << label << ": translation invariance";
        }
    }
}

TEST(HamiltonianForces, TheHFForceIsTheFiniteDifferenceOfTheReconvergedEnergy)
{
    // RHF water, DZVP: every term has its force, so Forces() is the whole thing (the Pulay sum included), against the central difference
    // of the re-converged energy.  Each displaced point is a full SCF (MinΔρ/N 1e-9, energy error second order); h = 1e-4 puts the FD's
    // h²/6 |E‴| at ≲ 1e-8, so 2e-6 (relative above 1).  The stored water sits within ~1e-4 Ha/bohr of its HF/DZVP minimum, where that
    // tolerance could not tell a sign, so one H is pulled 0.15 bohr off it: forces of ~1e-1, checked non-trivial below.
    const Molecule h2o=dynamic_cast<const Molecule&>(*MovedH2O(GetMolecule("H2O"), 1, 0, 0.15));
    RunOptions opts{.model=Model::HF, .molecule={.basis="dzvp"}};
    opts.scf=Tight(); auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2o, opts)).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->IsConverged());
    const rvec3vec_t F=ForceFacadeTests::Forces(*c, ForceFacadeTests::Carry(*c), ForceFacadeTests::EnergyWeighted(*c));
    const double h=1e-4;
    rvec3_t sum(0,0,0);
    double largest=0.0;
    for (size_t A=0;A<F.size();A++)
    {
        sum+=F[A];
        for (int x=0;x<3;x++)
        {
            auto E=[&](double s){ opts.scf=Tight(); auto m=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(dynamic_cast<const Molecule&>(*MovedH2O(h2o,A,x,s)), opts)).TakeValue(); (void)m->Converge();
                                  EXPECT_TRUE(m->IsConverged()); return m->Energy(); };
            const double fd=(E(h)-E(-h))/(2*h);
            EXPECT_NEAR(C(F[A],x), -fd, 2e-6*std::max(1.0,std::fabs(fd))) << "atom " << A << " axis " << x;
            largest=qchem::NanMax(largest, std::fabs(fd));
        }
    }
    EXPECT_GT(largest, 1e-2) << "the force is not trivially small (a sign would show)";
    EXPECT_LT(norm(sum), 1e-8) << "translation invariance";
}

// ============================================================================================================================
// A SYMMETRY-BLOCKED RUN'S FORCE (§13.2; lane B 2026-11-09): each SALC block's pullback is the raw AO basis's on its density folded up
// (O D Oᵀ), and the HF sweep folds every block first and pulls back once.
// ============================================================================================================================
namespace
{
//! \a h2o scaled by \a f about its nuclear centroid: a similarity about a point every symmetry element holds, so the point group is kept.
Molecule StretchedH2O(const Molecule& h2o, double f)
{
    std::vector<rvec3_t> R; h2o.ForEachSite([&](int, const rvec3_t& r, bool){ R.push_back(r); });
    rvec3_t c(0,0,0); for (const auto& r : R) c+=r; c/=double(R.size());
    for (auto& r : R) r=c+f*(r-c);
    std::shared_ptr<Structure> st=h2o.Clone(); st->MoveSites(R);
    return dynamic_cast<const Molecule&>(*st);
}
}

TEST(HamiltonianForces, ASymmetryBlockedRunsForceIsTheUnblockedRunsForce)
{
    // SALC blocking (.symmetry=true) changes how D is stored, not the physics, so at the same converged density the blocked run's force is
    // the unblocked run's -- whose own gates above check it against the finite difference.  Water stretched 8% about its centroid (C2v kept,
    // forces ~1e-1, checked non-trivial); H2 for HF (below).  Every term's force at fixed D is compared, and the whole force (the Pulay sum included) where the
    // model has every term's.  Both SCFs reach MinΔρ/N 1e-9 and a force is first order in the density's error, so 1e-6.  The cases cover
    // the 1E faces (E1), the HF whole-system sweep (RHF, UHF), and under LDA the Dunlap 3-centre, the PP faces and the δ XC on the Becke
    // mesh (the SALC block forwards the point-set pullback to its raw AO basis on the folded D; lane B 2026-11-22), and the δ Hartree
    // (its block leg rides the same forwarding; lane S 2026-11-23).
    const Molecule h2o=StretchedH2O(GetMolecule("H2O"), 1.08);
    // THE HF CASES RUN ON H2 (lane B 2026-12-15, the controller's slow-test pass): the four-centre derivative sweep on DZVP water was 65 of the
    // gate's 88 s, and the sweep's fold-then-pull-back is the same on any blocked molecule.  H2 stretched 8% (1.4 -> 1.512 bohr) along z keeps
    // D∞h (blocked over its D2h irreps); the polarized case is the TRIPLET, so up != down (water's UHF singlet had up == down).
    Molecule h2;
    h2.Insert(Site{1, Vector3D<double>(0,0,-0.756)});
    h2.Insert(Site{1, Vector3D<double>(0,0, 0.756)});
    const std::vector<RunOptions> cases{{.model=Model::E1, .molecule={.basis="dzvp"}}, {.model=Model::HF, .molecule={.basis="dzvp"}},
                                         {.multiplicity=3, .spin=SpinGroup::Polarized, .model=Model::HF, .molecule={.basis="dzvp"}}, {.model=Model::LDA, .coulomb={.auxBasis="A1_coul"}, .molecule={.basis="dzvp"}},
                                         {.model=Model::LDA, .pp="gth-lda-valence", .coulomb={.auxBasis="A1_coul"}, .molecule={.basis="dzvp"}},   // LDA: the Dunlap 3-centre STATED
                                         {.model=Model::LDA, .coulomb={.fit=Hamiltonian::CoulombFit::Delta}, .molecule={.basis="dzvp"}},   // and the δ Hartree, STATED (lane S 2026-11-23)
                                         {.model=Model::LDA, .pp="gth-lda-valence", .coulomb={.fit=Hamiltonian::CoulombFit::Delta}, .molecule={.basis="dzvp"}},
                                         {.model=Model::LDA, .molecule={.basis="dzvp"}}};                               // nothing stated: the route policy's pick (exact J)
    for (RunOptions free : cases)
    {
        RunOptions blocked=free; blocked.imposeSymmetry=true;
        const std::string what=std::string(*free.model==Model::E1 ? "E1" : *free.model==Model::HF ? "HF H2" : "LDA")
                              +(free.spin==SpinGroup::Polarized ? " triplet" : "")+(free.pp.value_or("").empty() ? "" : " PP")
                              +(*free.model==Model::LDA ? (free.coulomb.auxBasis.empty() ? " δ" : " A1_coul") : "");
        const auto t0=std::chrono::steady_clock::now();
        struct Wall { std::string what; std::chrono::steady_clock::time_point t0;
                      ~Wall() {std::printf("  [blocked force] %s: %.1f s\n", what.c_str(), std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());} }
            wall{what, t0};
        free.scf=Tight(); blocked.scf=Tight();
        if (*free.model==Model::LDA)   // the claim holds on ANY mesh both runs share: a stated small one, never climbed (lane B 2026-12-15)
            for (RunOptions* o : {&free, &blocked})
            {
                o->quadratureMesh=qcMesh::MeshParams{};
                o->quadratureMesh->nRadial=50; o->quadratureMesh->angular=qcMesh::AngularKind::Lebedev; o->quadratureMesh->angularDegree=17;
            }
        const Molecule& mol= *free.model==Model::HF ? h2 : h2o;
        auto f=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(mol, free)).TakeValue();    (void)f->Converge();
        auto b=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(mol, blocked)).TakeValue(); (void)b->Converge();
        ASSERT_TRUE(f->IsConverged() && b->IsConverged()) << what;
        ASSERT_EQ(ForceFacadeTests::NumBlocks(*f), 1u) << what;
        ASSERT_GT(ForceFacadeTests::NumBlocks(*b), 1u) << what << ": the run is blocked";
        EXPECT_NEAR(b->Energy(), f->Energy(), 1e-8) << what << ": the same state";
        EXPECT_EQ(ForceFacadeTests::MissingdE_dR(*b), ForceFacadeTests::MissingdE_dR(*f)) << what;

        const auto Ff=ForceFacadeTests::TermForcesAt(f->SizedSetup(), ForceFacadeTests::Structure_(*f), ForceFacadeTests::Carry(*f));
        const auto Fb=ForceFacadeTests::TermForcesAt(b->SizedSetup(), ForceFacadeTests::Structure_(*b), ForceFacadeTests::Carry(*b));
        ASSERT_EQ(Fb.size(), Ff.size()) << what;
        double largest=0.0; size_t compared=0;
        for (size_t t=0;t<Ff.size();t++)
        {
            ASSERT_EQ(WithoutPointCount(Fb[t].label), WithoutPointCount(Ff[t].label)) << what;   // the folded XC term states its own count
            EXPECT_EQ(Fb[t].missing.empty(), Ff[t].missing.empty()) << what << ", " << Ff[t].label << ": " << Fb[t].missing;
            if (!Fb[t].missing.empty() || !Ff[t].missing.empty()) continue;
            ++compared;
            for (size_t A=0;A<Ff[t].F.size();A++) for (int x=0;x<3;x++)
            {
                EXPECT_NEAR(C(Fb[t].F[A],x), C(Ff[t].F[A],x), 1e-6) << what << ", " << Ff[t].label << ", atom " << A << " axis " << x;
                largest=qchem::NanMax(largest, std::fabs(C(Ff[t].F[A],x)));
            }
        }
        EXPECT_GE(compared, 3u) << what;
        EXPECT_GT(largest, 1e-2) << what << ": the terms' forces are not trivially small";
        if (!ForceFacadeTests::MissingdE_dR(*f).empty()) continue;
        const rvec3vec_t Wf=ForceFacadeTests::Forces(*f, ForceFacadeTests::Carry(*f), ForceFacadeTests::EnergyWeighted(*f));
        const rvec3vec_t Wb=ForceFacadeTests::Forces(*b, ForceFacadeTests::Carry(*b), ForceFacadeTests::EnergyWeighted(*b));
        double total=0.0;
        for (size_t A=0;A<Wf.size();A++) for (int x=0;x<3;x++)
        {
            EXPECT_NEAR(C(Wb[A],x), C(Wf[A],x), 1e-6) << what << ", the whole force, atom " << A << " axis " << x;
            total=qchem::NanMax(total, std::fabs(C(Wf[A],x)));
        }
        EXPECT_GT(total, 1e-2) << what << ": the force is not trivially small";
    }
}

// ============================================================================================================================
// THE HAND-GRADIENT AUDIT (lane B 2026-11-09): the converged state's fields' Gradient(r) -- ρ (the composite of irrep densities, each
// Σ D ∇φ φ), m = ρ↑−ρ↓ (the spin density), and every MO (Σ c ∇φ) -- against the central difference of their own values, RHF and UHF
// water, free and SALC-blocked.  Step h = 1e-5 and tolerance as M_GeometryDerivatives GATE 2 (1e-7, relative above 1); the largest
// derivative probed must be 0.1 or more (the spin density's 0.01: water's UHF m is small), so a sign would show.
// ============================================================================================================================
TEST(HandGradient, TheConvergedStatesFieldsGradientsAreTheFiniteDifferenceOfTheirValues)
{
    const Molecule h2o=GetMolecule("H2O");
    std::vector<rvec3_t> pts; h2o.ForEachSite([&](int, const rvec3_t& r, bool){ pts.push_back(r+rvec3_t(0.23,-0.17,0.31)); });
    pts.push_back(rvec3_t(1.4,-0.9,2.2));
    auto check=[&](const DifferentiableFunction<double>& f, const std::string& who, double floor)
    {
        const double h=1e-5;
        double largest=0.0;
        for (const rvec3_t& r : pts)
        {
            const rvec3_t g=f.Gradient(r);
            for (int k=0;k<3;k++)
            {
                rvec3_t p=r, m=r; (k==0 ? p.x : k==1 ? p.y : p.z)+=h; (k==0 ? m.x : k==1 ? m.y : m.z)-=h;
                const double fd=(f(p)-f(m))/(2*h);
                EXPECT_NEAR(C(g,k), fd, 1e-7*std::max(1.0,std::fabs(fd))) << who << ": axis " << k << " at " << r;
                largest=qchem::NanMax(largest, std::fabs(fd));
            }
        }
        EXPECT_GT(largest, floor) << who << ": the derivatives probed are not trivially small";
    };
    for (SpinGroup spin : {SpinGroup::UnPolarized, SpinGroup::Polarized})
        for (bool sym : {false, true})
        {
            const std::string what=std::string(spin==SpinGroup::Polarized ? "UHF" : "RHF")+(sym ? " SALC" : " free");
            auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2o, {.multiplicity=spin==SpinGroup::Polarized ? 3 : 0, .spin=spin, .model=Model::HF, .imposeSymmetry=sym, .scf=Tight(), .molecule={.basis="dzvp"}})).TakeValue(); (void)c->Converge();
            ASSERT_TRUE(c->IsConverged()) << what;
            const auto R=c->Result();
            check(R->Density(), what+" density", 0.1);
            if (spin==SpinGroup::Polarized) check(R->SpinDensity(), what+" spin density", 0.01);   // the proof's m(r): already the gradient face
            size_t n=0;
            for (const auto& L : c->GetLevels()) if (n++<8) check(*L.phi, what+" MO "+L.label, 0.1);
        }
}

// THE PER-ORBIT XC FORCE (OpenWork §3, lane H 2026-11-24): on a SALC-imposed run, the XC term on the representatives (one point per orbit,
// the full mesh's weight response at |o| e_o, then the A1 projection of the per-site gradient) gives the SAME force as the unfolded mesh.
// The unfolded imposed force is FD-gated (ASymmetryBlockedRunsForceIsTheUnblockedRunsForce and the Becke-force FD gates), so this carries the
// FD claim to the folded route.  Closed shell (H2O C2v) and open shell (O2 triplet, D2h; _Long below).
static void ExpectTheFoldedForceIsTheUnfoldedOne(const Molecule& mol, RunOptions o, const char* what)
{
    o.imposeSymmetry=true; o.scf=Tight(); o.molecule.basis="dzvp";
    auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(mol, o)).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->IsConverged()) << what;
    const rvec3vec_t F=ForceFacadeTests::Forces(*c), Ff=ForceFacadeTests::ForcesWithTheFoldFlipped(*c);
    ASSERT_EQ(F.size(), Ff.size());
    double big=0.0, worst=0.0;
    for (size_t A=0;A<F.size();A++) { big=std::max(big, norm(F[A])); worst=std::max(worst, norm(F[A]-Ff[A])); }
    std::cout << "[fold force] " << what << ": max|F| " << big << ", max|F - F_flipped| " << worst << std::endl;
    EXPECT_GT(big, 1e-5) << what << ": a non-trivial force, else the gate is vacuous";
    EXPECT_LT(worst, 1e-9) << what;
}
TEST(HamiltonianForces, TheFoldedXCForceIsTheUnfoldedOne)
{
    ExpectTheFoldedForceIsTheUnfoldedOne(GetMolecule("H2O"), {.model=Model::LDA}, "H2O C2v LDA");
}
TEST(HamiltonianForces, TheFoldedXCForceIsTheUnfoldedOne_PBE)   // GGA stage 5b: the A1 projection of the {v, w} pullback
{
    ExpectTheFoldedForceIsTheUnfoldedOne(GetMolecule("H2O"), {.model=Model::PBE}, "H2O C2v PBE");
}
TEST(HamiltonianForces, TheFoldedXCForceIsTheUnfoldedOne_O2Triplet_Long)
{
    Molecule o2;
    o2.Insert(Site{8, Vector3D<double>(0, 0,  1.10)});   // off the LSDA bond length: a real force along z
    o2.Insert(Site{8, Vector3D<double>(0, 0, -1.10)});
    ExpectTheFoldedForceIsTheUnfoldedOne(o2, {.multiplicity=3, .model=Model::LDA}, "O2 triplet D2h LSDA");
}



// THE DENSITY BALL PAIR ON Li bcc (controller ruling 2026-12-11, A; lane B's ~/Code/qchem6-runs/laneB-ballladder/probe_li_*.log): under the
// raster ladder's rung gate (L0 below relCutoffSafety x rungGateC x alpha_max, cutoffFactor < 16) a completion level at 2 x L0 carries the
// density's top |G| layer, so cutoffFactor 8 reaches effective 16 -- exactly what cutoffFactor 16 (no completion level) reaches.  Measured at a
// converged D: 8 vs 16 read 3.7e-9 (one G set), 16 vs 32 with the level everywhere 3.6e-8, 8 vs 16 with it nowhere 4.7e-6.  So the pair
// (8, 16) is REFUSED as a reading, and the round at cutoffFactor 8 reads against 32 (effective 16 vs 32).  No SCF: the ladder's sizes only.
TEST(DensityBallPair, LiBccCutoffFactor8And16ReachOneGSetSoTheRoundReadsAgainst32)
{
    const double h=3.260725;
    const qchem::deck::json j={
        {"structure",{{"name","Li_bcc"},{"lattice",{{"vectors_bohr",{{-h,h,h},{h,-h,h},{h,h,-h}}}}},{"atoms",{{{"el","Li"},{"frac",{0.0,0.0,0.0}}}}}}},
        {"kmesh",{1,1,1}},
        {"basis",{{"data","VALENCE_LOWQ_VA"},{"autoTrim",false}}},
        {"species",qchem::deck::json::array({qchem::deck::json::array({"Li",1})})},
        {"solid",{{"tolerances",{{"rasterX",0.0},{"vlocRasterX",0.0},{"xcRasterX",0.0}}},{"cutoffFactor",8.0}}},
        {"accuracy",0}};
    qchem::deck::RunSpec spec; qchem::deck::FromJson(j, spec);
    const auto c=qchem::deck::PrepareAs<SolidCalculation>(spec);
    const double e8 =ForceFacadeTests::EffectiveBall(*c, 1.0);   // cutoffFactor 8
    const double e16=ForceFacadeTests::EffectiveBall(*c, 2.0);   // cutoffFactor 16
    const double e32=ForceFacadeTests::EffectiveBall(*c, 4.0);   // cutoffFactor 32
    EXPECT_NEAR(e8,  16.0, 1e-9) << "the completion level at 2 x L0: cutoffFactor 8 reaches 16";
    EXPECT_NEAR(e16, 16.0, 1e-9) << "at the gate the level drops out: cutoffFactor 16 reaches 16";
    EXPECT_NEAR(e32, 32.0, 1e-9);
    EXPECT_THROW(BallClimb::RequireDistinct({e8, e16, 0.0}), std::logic_error) << "cutoffFactor 8 vs 16 is refused as a pair";
    EXPECT_DOUBLE_EQ(ForceFacadeTests::RoundBallScale(*c), 4.0) << "the round reads cutoffFactor 8 against 32: effective 16 vs 32";
}

// PIN 32a ON A POLARIZED GPW SOLID (lane S 2026-12-16; until then no gate checked H = dE/dD on a spin-polarized solid).  Asked by the Si-box
// triplet's GDM crawl ([F,D] flat at ~2e-4 while E falls linearly, OpenWork 3D): the CLAUDE.md "suspect H != dE/dD FIRST" symptom.  The Si
// atom in the 16-bohr box, integer TRIPLET (OrbitalByOrbital), uniform raster on STATED rasters (eps 0: no pilot), at the D where ProductionGates
// stop.  Every term's H against the Richardson difference of its own energy along 3 random Hermitian dD (real on the real Γ blocks), worst of
// 3 scaled by ‖H‖_F ‖dD‖_F.  MEASURED at h 1e-5 (1 and 4 threads): kinetic and every PP term 1-7e-13, Hartree 0.9-2.6e-11, XC 3.2e-6.
// The step's ROUNDOFF sets the linear terms' ceiling: eps_mach |E| / h ~ 1e-16 x O(1) / 1e-5 = 1e-11 absolute, ~1e-12 scaled, so 1e-11.
// THE XC STEP.  The spin-native XC's difference is limited by a KINK, not by H: a random dD pushes rho (rho_down above all, a triplet's
// minority spin) below zero somewhere in the box's vacuum, where the functional's rho <= 0 guard switches.  Its miss is erratic in h, never
// the constant a wrong H gives: 5.5e-4 at h 1e-3, 2.7e-4 at 1e-4, 3.2e-6 at 1e-5, and roundoff from 1e-6 (1.3e-5).  So the XC is gated at
// h 1e-5 under 1e-4: a wrong H of the size that floors [F,D] at 2e-4 reads ~1e-4 at any h, while the kink at 1e-5 reads 3e-6.
TEST(HamiltonianForces, APolarizedGPWTripletsTermsHAreTheirEnergysDGradient_Uniform)
{
    const auto box=Materials::Get("Si_box16");
    RunOptions o; o.label="Si box triplet, pin 32a"; o.Nelec=box.Nelec(); o.species=box.species;
    o.solid.densityEcut=10.0; o.solid.images=BasisSet::Gaussian::CellImages::HomeCellOnly; o.accuracy.eps=0.0;   // stated rasters: no pilot
    SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;
    o.seed=qchem::ChargeDensity::SeedStrategy::Uniform; o.spin=SpinGroup::Polarized; o.multiplicity=3;
    o.accelerator=SCFAccelerators::Type::Ladder;
    SCFParams p; p.NMaxIter=60; p.MinΔρPerElectron=1e-3; p.MinΔE=1e-6; p.MinΔFD=std::nullopt; p.MinVirial=std::nullopt; p.MinFD=std::nullopt;
    p.StartingRelaxRo=0.3; p.MergeTol=1e-4; p.SmearingkT=0.0; p.DegenerateLevels=SCFParams::DegenerateLevelFill::OrbitalByOrbital;
    o.scf=p;
    std::shared_ptr<const BasisSet::Real_BS> bs(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP, box.cell.get(),
                                                BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    auto c=SolidCalculation::Prepare(SolidSetup::Resolve(Lattice_3D(*box.cell, ivec3_t(1,1,1)), bs, o)).TakeValue(); (void)c->Converge();
    const SavedState st=ForceFacadeTests::SolidFixedD(*c);
    const auto at0=ForceFacadeTests::SolidTermsAt(*c, st);
    ASSERT_EQ(at0.H.size(), st.blocks.size()) << "one channel per saved block";
    const size_t nT=at0.E.size();
    std::mt19937 rng(20261216);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    const double h=1e-5;
    const std::vector<double> steps{h,-h,h/2,-h/2};
    std::vector<double> worst(nT+1, 0.0);   // [nT] = the whole H
    for (int n=0;n<3;n++)
    {
        std::vector<mat_t<dcmplx>> dir;
        for (const auto& b : st.blocks)
        {
            const size_t m=b.D.rows();
            mat_t<dcmplx> X(m,m);
            for (size_t r=0;r<m;r++) for (size_t q=r;q<m;q++)
            {
                const dcmplx v(u(rng), (b.real || r==q) ? 0.0 : u(rng));
                X(r,q)=v; X(q,r)=std::conj(v);
            }
            dir.push_back(std::move(X));
        }
        std::vector<std::vector<double>> E;   // per step, per term
        for (double s : steps)
        {
            SavedState x=st;
            for (size_t i=0;i<x.blocks.size();i++) x.blocks[i].D=SavedMatrix(mat_t<dcmplx>(st.blocks[i].D.As<dcmplx>()+s*dir[i]));
            const auto r=ForceFacadeTests::SolidTermsAt(*c, x);
            std::vector<double> e;
            for (const auto& t : r.E) e.push_back(t.E);
            E.push_back(std::move(e));
        }
        for (size_t t=0;t<=nT;t++)
        {
            auto pick=[&](size_t k) {double a=0.0; for (size_t q=0;q<nT;q++) if (t==nT || q==t) a+=E[k][q]; return a;};
            const double fd=(4*(pick(2)-pick(3))/h-(pick(0)-pick(1))/(2*h))/3;
            double tr=0.0, hn=0.0, dn=0.0;
            for (size_t ch=0;ch<at0.H.size();ch++)
            {
                const auto& X=dir[ch];
                const size_t m=X.rows();
                for (size_t i=0;i<m;i++) for (size_t j=0;j<m;j++)
                {
                    dcmplx Hij(0.0);
                    for (size_t q=0;q<nT;q++) if (t==nT || q==t) Hij+=at0.H[ch][q](i,j);
                    tr+=std::real(Hij*X(j,i)); hn+=std::norm(Hij); dn+=std::norm(X(i,j));
                }
            }
            const double scale=std::sqrt(hn)*std::sqrt(dn);
            if (scale>0.0) worst[t]=qchem::NanMax(worst[t], std::fabs(tr-fd)/scale);
        }
    }
    for (size_t t=0;t<nT;t++) std::printf("  [H vs dE/dD] %-12s %-40.40s %.3e\n", at0.E[t].entries.c_str(), at0.E[t].label.c_str(), worst[t]);
    std::printf("  [H vs dE/dD] whole H                                                 %.3e\n", worst[nT]);
    for (size_t t=0;t<nT;t++)
    {
        const std::string& e=at0.E[t].entries;
        if (e=="Exc")      EXPECT_LT(worst[t], 1e-4) << "the spin-native XC's H is its energy's gradient (the kink at h 1e-5 reads ~3e-6)";
        else if (e=="Eee") EXPECT_LT(worst[t], 1e-9) << "the Hartree's H is its energy's gradient";
        else               EXPECT_LT(worst[t], 1e-11) << at0.E[t].label << ": a linear term's H is exact (to the step's roundoff)";
    }
}

// PIN 32a ON A STEP LADDER: the GPW fitted Hartree's energy is an EXACT QUADRATIC in D (lane A 2026-12-18, OpenWork §3 "Vee_Fit departs
// from dE/dD with a kink").  The D-aware collocation screen (policy.dAwareScreen, the default until that day) sized each box by
// eps/|c_ij|, so rho[D] was not linear in D and E_H jittered 1e-9..1e-8 Ha along a dD while the gather (pin 19: never D-screened) kept
// the floor boxes.  A one-step gate at h ~1e-5 reads that jitter as roundoff; a LADDER does not: an exact quadratic has
//   - a central difference equal to Tr(H X) at EVERY step (the cubic term is zero), and
//   - one curvature (E(s)+E(-s)-2E(0))/s^2 at every step,
// so the gate reads two LARGE steps, 1e-1 and 1e-2, where roundoff is far below either check: a sum's roundoff ~10 eps_mach |E_H| sits
// at ~1e-15 Ha, i.e. ~1e-11 on the curvature at 1e-2, while the old screen's ~1e-9 Ha jitter read ~1e-5 there.  Si diamond k222 at a
// converged D, one random Hermitian X of unit Frobenius norm (real on the real TRIM blocks).
TEST(HamiltonianForces, AGPWHartreesEnergyIsAnExactQuadraticInD_k222)
{
    using qchem::deck::json;
    const json deck={{"structure","Si_diamond"},{"kmesh",{2,2,2}},{"basis",{{"data","SIPP_SR"}}},{"accuracy",0},
                     {"solid",{{"tolerances",{{"rasterX",0.0},{"vlocRasterX",0.0},{"xcRasterX",0.0}}},{"cutoffFactor",4.0}}},
                     {"scf",{{"NMaxIter",100},{"minDeltaRhoPerElectron",1e-8}}}};
    qchem::deck::RunSpec spec; qchem::deck::FromJson(deck, spec);
    const auto c=qchem::deck::PrepareAs<SolidCalculation>(spec);
    ASSERT_TRUE(bool(c->Converge()));
    const SavedState st=ForceFacadeTests::SolidFixedD(*c);
    const auto at0=ForceFacadeTests::SolidTermsAt(*c, st);
    const size_t nT=at0.E.size(), nB=st.blocks.size();
    size_t tH=nT;
    for (size_t t=0;t<nT;t++) if (at0.E[t].entries=="Eee") tH=t;
    ASSERT_LT(tH, nT) << "the run has a Hartree term";
    std::mt19937 rng(20261218);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    std::vector<mat_t<dcmplx>> X;
    double nrm=0.0;
    for (const auto& b : st.blocks)
    {
        const size_t m=b.D.rows();
        mat_t<dcmplx> x(m,m);
        for (size_t r=0;r<m;r++) for (size_t q=r;q<m;q++)
        {
            const dcmplx v(u(rng), (b.real || r==q) ? 0.0 : u(rng));
            x(r,q)=v; x(q,r)=std::conj(v); nrm+=std::norm(v)*(r==q ? 1.0 : 2.0);
        }
        X.push_back(std::move(x));
    }
    for (auto& x : X) x*=1.0/std::sqrt(nrm);
    double tr=0.0;   // E = sum_k w_k Tr(H_k D_k)
    for (size_t b=0;b<nB;b++)
    {
        const size_t m=X[b].rows(); double tb=0.0;
        for (size_t r=0;r<m;r++) for (size_t q=0;q<m;q++) tb+=std::real(at0.H[b][tH](r,q)*X[b](q,r));
        tr+=st.blocks[b].weight*tb;
    }
    auto EH=[&](double s)
    {
        SavedState x=st;
        for (size_t b=0;b<nB;b++) x.blocks[b].D=SavedMatrix(mat_t<dcmplx>(st.blocks[b].D.As<dcmplx>()+s*X[b]));
        return ForceFacadeTests::SolidTermsAt(*c, x).E[tH].E;
    };
    const double E0=EH(0.0);
    struct Step { double s, central, curvature; };
    std::vector<Step> steps;
    for (double s : {1e-1, 1e-2})
    {
        const double ep=EH(s), em=EH(-s);
        steps.push_back({s, (ep-em)/(2*s), (ep+em-2*E0)/(s*s)});
    }
    for (const auto& p : steps)
        std::printf("  [Hartree ladder] s %.0e  central - Tr(HX) % .3e  curvature % .9e  (Tr(HX) % .6e, E_H %.9f)\n",
                    p.s, p.central-tr, p.curvature, tr, E0);
    for (const auto& p : steps)
        EXPECT_LT(std::fabs(p.central-tr), 1e-9*std::max(1.0,std::fabs(tr))) << "step "<<p.s<<": the Hartree's H is its energy's gradient";
    EXPECT_LT(std::fabs(steps[0].curvature-steps[1].curvature), 1e-6*std::fabs(steps[0].curvature)+1e-8)
        << "E_H is one quadratic: the same curvature at both steps (a D-dependent screen changes it)";
}

// WHICH DENSITY IS SAVED (StateSinkDesign §8 step 3; user ruling 2026-12-23: "whichever D ends being least confusing for the user", read as:
// the saved D gives back the energy the run REPORTED).  The two candidates were the density the SCF holds at its end and the one its final
// orbitals make, which is what the file has.  They are one density, and this gate holds it per kind: E at the D read back from the file,
// on the run's own Hamiltonian, is the reported E to roundoff.  The runs STOPPED after 4 iterations are the sharp half: away from
// stationarity E is FIRST order in dD, so a mixed or stale D in the file shows there, where a converged run would hide it.
namespace {
constexpr double kSavedEnergyRoundoff = 1e-10;   // Ha: sums of O(100) Ha terms over ~1e5 points (measured 2026-12-24, serial: <= 6e-14)
template <class Calc> void ExpectTheSavedDensityGivesTheReportedEnergy(Calc& c, const std::string& name)
{
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const auto r=ForceFacadeTests::ReadBack(c, scratch.File("saved_density.h5"));
    std::printf("[saved D] %-28s reported %.12f  E[saved D] - reported % .2e Ha  |saved D - held D| %.2e  control %.1e\n",
                name.c_str(), r.reported, r.atSavedD-r.reported, r.change, r.control);
    EXPECT_NEAR(r.atSavedD, r.reported, kSavedEnergyRoundoff) << name << ": the saved D's energy is the one the run reported";
    EXPECT_GT(std::fabs(r.control), 1e5*kSavedEnergyRoundoff) << name << ": a D 0.1% off in one block must show";
    EXPECT_LT(r.change, 1e-10) << name << ": the saved D is the density the run holds";
}
//! \a make builds the kind's run from its SCF settings: once converged, once stopped after 4 iterations.
template <class Make> void ExpectBothConvergedAndStopped(const Make& make, const SCFParams& p, const std::string& name)
{
    {
        auto c=make(p);
        ASSERT_TRUE(c->Converge()) << name;
        ExpectTheSavedDensityGivesTheReportedEnergy(*c, name);
    }
    SCFParams cut=p; cut.NMaxIter=4;
    qchem::BoundedSCF bounded("the stop is the subject: 4 iterations leave a D away from stationarity");
    auto c=make(cut);
    EXPECT_FALSE(c->Converge()) << name << ": pick a slower case if it converged in 4 iterations";
    ExpectTheSavedDensityGivesTheReportedEnergy(*c, name+", stopped");
}
}

TEST(SavedDensity, AnAtomsGivesBackItsReportedEnergy)
{
    for (auto model : {Model::HF, Model::LDA})
        ExpectBothConvergedAndStopped([&](const SCFParams& p)
        {
            RunOptions o{.model=model, .scf=p}; o.accuracy.eps=0.0;   // the stated grids: no pilot
            return AtomCalculation::Prepare(AtomSetup::Resolve(8, 0, o)).TakeValue();
        }, Tight(), model==Model::HF ? "O atom HF" : "O atom LDA");
}

TEST(SavedDensity, AMoleculesGivesBackItsReportedEnergyOnEveryAccelerator)
{
    using SCFAccelerators::Type;
    for (auto [type, tag] : {std::pair{Type::DIIS,"DIIS"}, {Type::GDM,"GDM"}, {Type::Ladder,"Ladder"}})
        ExpectBothConvergedAndStopped([&,type=type](const SCFParams& p)
        {
            RunOptions o{.multiplicity=3, .model=Model::PBE0, .accelerator=type, .scf=p, .molecule={.basis="dzvp"}}; o.accuracy.eps=0.0;
            qcMesh::MeshParams m=kMolecularMeshDefault; m.nRadial=50; m.angularDegree=17; o.quadratureMesh=m;   // stated: no pilot
            return MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("O2"), o)).TakeValue();
        }, Tight(), std::string("O2 triplet PBE0 ")+tag);
}

TEST(SavedDensity, ASolidsGivesBackItsReportedEnergy)
{
    using SCFAccelerators::Type;
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    struct Arm { const char* name; Type type; double kT; ivec3_t N; };
    for (const Arm& a : {Arm{"Si k222 Null",Type::Null,0.0,{2,2,2}}, {"Si k222 GDM",Type::GDM,0.0,{2,2,2}}, {"Si k222 kT 0.02",Type::Null,0.02,{2,2,2}},
                         {"Si k311 (complex blocks)",Type::Null,0.0,{3,1,1}}})
    {
        SCFParams p; p.NMaxIter=80; p.MinΔρPerElectron=1e-7; p.MinΔE=std::nullopt; p.MinΔFD=std::nullopt; p.MinVirial=std::nullopt; p.MinFD=std::nullopt;
        p.SmearingkT=a.kT;
        ExpectBothConvergedAndStopped([&](const SCFParams& q)
        {
            RunOptions o; o.Nelec=8; o.solid.densityEcut=20.0; o.accuracy.eps=0.0; o.accelerator=a.type; o.scf=q; o.label=a.name;
            return SolidCalculation::Prepare(SolidSetup::Resolve(Lattice_3D(UnitCell(cell), a.N),
                                             {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o)).TakeValue();
        }, p, a.name);
    }
}

// A SAVE IN THE MIDDLE OF A LATER STAGE (controller review 2026-12-24).  A run-control checkpoint is served at an iteration's end, where the
// density a facade keeps is the one an EARLIER stage ended with (the atom's), or none (the molecule and the solid hand theirs to the next
// stage).  The file must hold the density of the orbitals beside it: D = sum_i f_i c_i c_i^dagger of the SAME file's C and f, per block.
namespace {
struct MidStageSave { SavedState midStage2, endOfStage1; };
//! \a make builds the kind's run around an iteration observer.  One run of two stages, checkpointed at stage 2's iteration 2; and stage 1
//! alone, saved at its end: the density a stale save would have written.
template <class Make> MidStageSave SaveInStage2(const Make& make, const SCFParams& loose, const SCFParams& tight)
{
    using SCFAccelerators::Type;
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string mid=scratch.File("mid_stage2.h5"), end=scratch.File("end_stage1.h5");
    {
        auto control=std::make_shared<QueuedRunControl>();
        size_t stage=0;   // counted here: each stage's iterator starts at iteration 1
        auto c=make([&](const auto& row)
        {
            if (row.iteration==1) ++stage;
            if (stage==2 && row.iteration==2) {RunCommand save; save.kind=RunCommand::Kind::Checkpoint; save.path=mid; control->Post(save);}
        });
        c->Control(control);
        EXPECT_TRUE(c->Converge(std::vector<SCFStage>{SCFStage{loose, Type::Auto}, SCFStage{tight, Type::Auto}}));
        EXPECT_EQ(stage, 2u) << "the schedule ran its two stages";
    }
    {
        auto c=make([](const auto&){});
        EXPECT_TRUE(c->Converge(std::vector<SCFStage>{SCFStage{loose, Type::Auto}}));
        c->SaveState(end);
    }
    auto m=ReadState(mid), e=ReadState(end);
    if (!m) throw std::runtime_error("the mid-stage checkpoint was not written: "+m.Error().details);
    if (!e) throw std::runtime_error("the end of stage 1 was not saved: "+e.Error().details);
    return {m.TakeValue(), e.TakeValue()};
}
double MaxAbsDifference(const SavedMatrix& a, const SavedMatrix& b)
{
    if (a.rows()!=b.rows() || a.columns()!=b.columns()) throw std::logic_error("MaxAbsDifference: the shapes differ");
    double worst=0.0;
    for (size_t i=0;i<a.rows();i++) for (size_t j=0;j<a.columns();j++) worst=qchem::NanMax(worst, std::abs(a(i,j)-b(i,j)));
    return worst;
}
template <class Make> void ExpectAMidStageSaveHoldsItsOwnOrbitalsDensity(const Make& make, const SCFParams& loose, const SCFParams& tight,
                                                                         const std::string& name)
{
    constexpr double kElementRoundoff=1e-12;   // elements of O(1), sums of < 20 occupied orbitals
    const MidStageSave s=SaveInStage2(make, loose, tight);
    ASSERT_EQ(s.midStage2.blocks.size(), s.endOfStage1.blocks.size()) << name;
    double own=0.0, stale=0.0;
    for (size_t b=0;b<s.midStage2.blocks.size();b++)
    {
        const SavedBlock& sb=s.midStage2.blocks[b];
        rvec_t f(sb.f.size());
        for (size_t i=0;i<f.size();i++) f[i]=sb.f[i];
        const SavedMatrix D=BandDensity(sb.C, f);
        own  =qchem::NanMax(own,   MaxAbsDifference(sb.D, D));
        stale=qchem::NanMax(stale, MaxAbsDifference(s.endOfStage1.blocks[b].D, D));
    }
    std::printf("[mid-stage save] %-24s |D - sum f c c+| %.1e, with the end of stage 1's D %.1e\n", name.c_str(), own, stale);
    EXPECT_LT(own, kElementRoundoff) << name << ": the file's D is not the density of the file's orbitals";
    EXPECT_GT(stale, 1e6*kElementRoundoff) << name << ": the case must tell stage 1's density from stage 2's";
}
}

TEST(SavedDensity, ASaveInsideALaterStageHoldsTheDensityOfItsOwnOrbitals)
{
    SCFParams loose;   // the density gate alone, wide: stage 1 ends early, so its D is far from stage 2's
    loose.MinΔρPerElectron=1e-2; loose.MinΔE=std::nullopt; loose.MinΔFD=std::nullopt; loose.MinVirial=std::nullopt; loose.MinFD=std::nullopt;
    ExpectAMidStageSaveHoldsItsOwnOrbitalsDensity([](auto onRow)
    {
        RunOptions o{.model=Model::HF, .scf=Tight()}; o.accuracy.eps=0.0;   // the stated grids: no pilot
        return AtomCalculation::Prepare(AtomSetup::Resolve(8, 0, o), onRow).TakeValue();
    }, loose, Tight(), "O atom HF");
    ExpectAMidStageSaveHoldsItsOwnOrbitalsDensity([](auto onRow)
    {
        RunOptions o{.multiplicity=3, .model=Model::HF, .scf=Tight(), .molecule={.basis="dzvp"}}; o.accuracy.eps=0.0;
        return MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("O2"), o), onRow).TakeValue();
    }, loose, Tight(), "O2 triplet HF");
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    SCFParams p; p.NMaxIter=80; p.MinΔρPerElectron=1e-7; p.MinΔE=std::nullopt; p.MinΔFD=std::nullopt; p.MinVirial=std::nullopt; p.MinFD=std::nullopt;
    SCFParams first=p; first.MinΔρPerElectron=1e-2;
    ExpectAMidStageSaveHoldsItsOwnOrbitalsDensity([&](auto onRow)
    {
        RunOptions o; o.Nelec=8; o.solid.densityEcut=20.0; o.accuracy.eps=0.0; o.accelerator=SCFAccelerators::Type::Null; o.scf=p; o.label="mid-stage";
        return SolidCalculation::Prepare(SolidSetup::Resolve(Lattice_3D(UnitCell(cell), ivec3_t(3,1,1)),
                                         {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o), onRow).TakeValue();
    }, first, p, "Si k311 (complex blocks)");
}
