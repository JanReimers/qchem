// File: src/ChargeDensity/tests/MixerParity.C  D9's BIT-IDENTITY GATE: the pre-D9 ρ̃ mixers and GSpaceMixer, driven on the same
// residual sequence, agree to the last bit.
//
// WHY A BIT-LEVEL GATE (controller, 2026-12-12): D9 restructured the mixers (per-channel filters + ONE extrapolator) and claimed
// "same arithmetic, same order".  A claim like that needs a reason and a short unit test of the reduction; this is the test.  The
// REFERENCE is the pre-D9 code itself (b2759b3e4: KerkerMixer, PulayMixer, the two-phase MixJointly protocol, KerkerStep with its
// own N4 loop), kept here verbatim in a test-only namespace with its comment lines stripped.  The polarized PolarizedDensityMixer
// is reproduced by its own Mix rule on the leaves: history-carrying leaves through MixJointly, memoryless ones one by one.
//
// The trajectory exercises every branch the move touched: a field whose G set grows (the union in the filter), priming, the depth
// window pruning, the raw-raster shadow late-activating, switching off and back on (a fake spectral filter: the bookkeeping is the
// subject, both sides call the same RasterKerker), the N4 correction, a mid-run re-seat, and the hand-off.  Compared EXACTLY: every
// field coefficient, every raster value, the residual, the presented density at sample points, its N4 correction and alpha_eff.
// When the reference has served (D9 landed and soaked), this file may be retired with the controller's OK.
#include "gtest/gtest.h"
#include <cassert>
#include <complex>
#include <memory>
#include <vector>
#include <functional>

import qchem.DensityMixing.Internal.GSpaceMixer;          // GSpaceMixer, ChannelSpec, the shared field vocabulary
import qchem.DensityMixing.Internal.FieldExtrapolators;   // NoExtrapolation, PulayExtrapolation
import qchem.DensityMixing.DensityMixer;                  // tDensityMixer (the legacy mixers' face)
import qchem.DensityMixing.FourierMixCD;
import qchem.BasisSet.G_FieldEvaluator;                   // G_SpectralFilter (the fake raster filter)
import qchem.UnitCell;
import qchem.ReciprocalLattice;
import qchem.Math.DIIS;
import qchem.Blaze;
import qchem.Types;

using namespace qchem;
using namespace qchem::ChargeDensity;
using namespace qchem::DensityMixing;

//------------------------------------------------------------------------------------------------------------------------------
//  THE REFERENCE: the pre-D9 mixers (b2759b3e4), verbatim but for stripped comment lines.  GField, DensityGSpace, Present,
//  PresentFromD, RasterKerker, RawCombine and ResidualInnerRe are unchanged by D9 and shared.
//------------------------------------------------------------------------------------------------------------------------------
namespace qchem::DensityMixing::legacy
{
using cd_t = tDensityMixer<dcmplx>::cd_t;

struct KerkerStepResult
{
    ΔG_Map mix;
    ΔG_Map corr;
    double alphaEff=0.0;
};
//! The pre-D9 KerkerStep (Internal/Imp/FieldMixer.C at b2759b3e4) minus its print-only spectrum instrument.
inline KerkerStepResult KerkerStep(const ΔG_Map& in, const ΔG_Map& out, double alpha, double G0,
                                   const ReciprocalLattice& recip, bool withCuspCorrection=false)
{
    const double G0sq = G0*G0;
    auto fK = [&](const ivec3_t& dm)->double
    {
        const double g = recip.GetGLength(dm), g2 = g*g;
        return (g2>0.0) ? g2/(g2+G0sq) : 1.0;
    };
    ΔG_Map mix;
    double num=0.0, den=0.0;
    auto accum=[&](double fk, const dcmplx& d, double) { const double d2=std::norm(d); num += alpha*alpha*fk*fk*d2; den += d2; };
    ΔG_Map corr;
    for (const auto& [dm, rin] : in)
    {
        auto io = out.find(dm);
        const dcmplx rout = (io!=out.end()) ? dcmplx(io->second) : dcmplx(0.0);
        const double f=fK(dm);
        mix[dm] = dcmplx(rin) + alpha*f*(rout - dcmplx(rin));
        if (withCuspCorrection) corr[dm]= dcmplx(mix[dm]) - rout;
        accum(f, rout - dcmplx(rin), recip.GetGLength(dm));
    }
    for (const auto& [dm, rout] : out)
        if (in.find(dm)==in.end())
        {
            const double f=fK(dm);
            mix[dm] = alpha*f*dcmplx(rout);
            if (withCuspCorrection) corr[dm]= dcmplx(mix[dm]) - dcmplx(rout);
            accum(f, dcmplx(rout), recip.GetGLength(dm));
        }
    return KerkerStepResult{std::move(mix), std::move(corr), (den>0.0) ? std::sqrt(num/den) : 0.0};
}

class KerkerPreconditioner
{
public:
    KerkerPreconditioner(double relax, double G0, DensityGSpace g) : itsRelax(relax), itsG0(G0), itsG(std::move(g)) {}
    GField FieldOf(const ρ& d) const
    {
        if (!itsG.rho) throw std::logic_error("KerkerPreconditioner::FieldOf: built with no ρ̃ projector, so it has no G-space to project onto");
        return DensityMixing::FieldOf(d, *itsG.rho, itsG.raster.get());
    }
    KerkerStepResult Step(const ΔG_Map& in, const ΔG_Map& out, bool cusp=false) const
    { return KerkerStep(in, out, itsRelax, itsG0, itsG.recip, cusp); }
    const BasisSet::G_SpectralFilter* RasterEvaluator() const { return itsG.filter.get(); }
    rvec_t RasterStep(const rvec_t& in, const rvec_t& out) const
    { assert(RasterEvaluator()); return RasterKerker(*RasterEvaluator(), in, out, itsRelax, itsG0); }
    double                   Relax()      const { return itsRelax; }
    bool                     HasGFilter() const { return itsG0>0.0; }   //!< G0 = 0 is the linear filter
    const ReciprocalLattice& Recip()      const [[clang::lifetimebound]] { return itsG.recip; }
private:
    double itsRelax, itsG0;
    DensityGSpace itsG;   //!< shared projectors: a preconditioner is copyable
};
class tFieldExtrapolator;
class tFieldMixer
{
public:
    virtual ~tFieldMixer() {}
    virtual double MixField(const GField& out) = 0;
    virtual const GField& Field() const = 0;
    virtual const FourierMixCD& Mixed() const = 0;
    virtual void ReseatField(const GField& current) = 0;
    virtual tFieldExtrapolator* History() { return nullptr; }
};
struct StagedResidual
{
    double  resid=0.0;   //!< ‖out−in‖_∞ for THIS channel (the caller's convergence gate)
    rsmat_t B;           //!< \f$B^{(c)}_{ij}=\langle r^{(c)}_i,r^{(c)}_j\rangle\f$; EMPTY while priming / n<2
};
class tFieldExtrapolator : public virtual tFieldMixer
{
public:
    virtual StagedResidual StageResidual(const GField& out) = 0;
    virtual void ApplyJoint(const rvec_t& c) = 0;
    tFieldExtrapolator* History() override { return this; }
};
inline double MixJointly(const std::vector<tFieldExtrapolator*>& channels, const std::vector<GField>& fields)
{
    assert(channels.size()==fields.size() && !channels.empty());
    std::vector<StagedResidual> staged;
    double resid=0.0;
    for (size_t i=0;i<channels.size();++i)
    {
        staged.push_back(channels[i]->StageResidual(fields[i]));
        resid=std::max(resid,staged[i].resid);
    }
    const size_t n=staged[0].B.rows();
    rvec_t c;                                            // empty = no extrapolation (priming / n<2)
    if (n>=2)
    {
        rsmat_t B=blazem::zero<double>(n);
        for (const auto& s : staged)
        {
            assert(s.B.rows()==n && "MixJointly: the channels' histories are out of step");
            B+=s.B;
        }
        c=qchem::Math::DIIS::Coefficients(qchem::Math::DIIS::Bordered(B));
    }
    for (auto* ch : channels) ch->ApplyJoint(c);
    return resid;
}
class KerkerMixer : public tDensityMixer<dcmplx>, public virtual tFieldMixer
{
public:
    KerkerMixer(KerkerPreconditioner pc, GField seed0, double charge, bool cusp=false)
        : itsPC(std::move(pc)), itsCuspDeficit(cusp), itsCharge(charge), itsIn(std::move(seed0))
        , itsMixedRho(PresentFromD(itsIn, itsPC.Recip(), itsCharge, itsCuspDeficit))
    {}

    double Mix(const cd_t& working, const cd_t& /*old*/) override { return MixField(itsPC.FieldOf(working)); }
    const GField&       Field() const [[clang::lifetimebound]] override { return itsIn; }
    typename tDensityMixer<dcmplx>::ResidualPair ResidualDensities(const cd_t& out) const override
    { return {Present(itsIn, itsPC.Recip(), itsCharge), Present(itsPC.FieldOf(out), itsPC.Recip(), itsCharge)}; }
    const FourierMixCD& Mixed() const override { assert(itsMixedRho); return *itsMixedRho; }
    bool Reseat(const cd_t& current) override { ReseatField(itsPC.FieldOf(current)); return true; }
    void ReseatField(const GField& current) override { itsIn=current; itsMixedRho=PresentFromD(itsIn, itsPC.Recip(), itsCharge, itsCuspDeficit); }

    double MixField(const GField& out) override
    {
        const double resid = MaxAbs(out.tilde - itsIn.tilde);
        KerkerStepResult r = itsPC.Step(itsIn.tilde, out.tilde, itsCuspDeficit);
        itsIn.tilde = std::move(r.mix);
        if (out.raster.size() && itsPC.RasterEvaluator())
        {
            if (itsIn.raster.size()!=out.raster.size()) itsIn.raster=out.raster;      // bootstrap/late-activate
            itsIn.raster=itsPC.RasterStep(itsIn.raster, out.raster);
        }
        else itsIn.raster=rvec_t{};
        itsMixedRho = Present(itsIn, itsPC.Recip(), itsCharge, r.corr, r.alphaEff);
        return resid;
    }
    const ρ* FockDensity(const cd_t&) const override { return itsMixedRho.get(); }
    double GetRelax() const override { return itsPC.Relax(); }
    const char* Tag() const override { return "Ker"; }
    bool HasGFilter() const override { return itsPC.HasGFilter(); }   // G0 = 0 is the plain linear G-space mixer
private:
    KerkerPreconditioner itsPC;      //!< R1.4: the filter (and the G-space) -- this mixer is (filter, no history)
    bool   itsCuspDeficit=false;
    double            itsCharge;
    GField            itsIn;         //!< THE running mixed field (ρ̃_in for the next step + its raster shadow)
    std::shared_ptr<FourierMixCD> itsMixedRho;   //!< its presentation, rebuilt each step
};
class PulayMixer : public tDensityMixer<dcmplx>, public virtual tFieldExtrapolator
{
public:
    PulayMixer(KerkerPreconditioner pc, int depth, int start, GField seed0, double charge, bool cusp=false)
        : itsPC(std::move(pc)), itsDepth(depth), itsStart(start), itsCuspDeficit(cusp)
        , itsCharge(charge), itsIn(std::move(seed0))
        , itsMixedRho(PresentFromD(itsIn, itsPC.Recip(), itsCharge, itsCuspDeficit))
    {}

    double Mix(const cd_t& working, const cd_t&) override { return MixField(itsPC.FieldOf(working)); }
    const GField&       Field() const [[clang::lifetimebound]] override { return itsIn; }
    typename tDensityMixer<dcmplx>::ResidualPair ResidualDensities(const cd_t& out) const override
    { return {Present(itsIn, itsPC.Recip(), itsCharge), Present(itsPC.FieldOf(out), itsPC.Recip(), itsCharge)}; }
    const FourierMixCD& Mixed() const override { assert(itsMixedRho); return *itsMixedRho; }
    bool Reseat(const cd_t& current) override { ReseatField(itsPC.FieldOf(current)); return true; }
    void ReseatField(const GField& current) override
    {
        assert(!itsStaged && "PulayMixer::ReseatField between StageResidual and ApplyJoint");
        itsIn=current;
        itsIns.clear(); itsOuts.clear(); itsResiduals.clear(); itsRawIns.clear(); itsRawOuts.clear();
        itsCount=0;
        itsMixedRho=PresentFromD(itsIn, itsPC.Recip(), itsCharge, itsCuspDeficit);
    }

    double MixField(const GField& field) override
    {
        return MixJointly({this},{field});
    }

    StagedResidual StageResidual(const GField& field) override
    {
        assert(!itsStaged && "PulayMixer: StageResidual twice with no ApplyJoint between");
        const ΔG_Map& out    = field.tilde;
        const rvec_t& rawOut = field.raster;
        ΔG_Map in  = itsIn.tilde;                           // ρ̃_in : the field fed to this iteration's Fock
        ΔG_Map res = out-in;                                // residual = ρ̃_out − ρ̃_in
        StagedResidual sr;
        sr.resid = MaxAbs(res);
        const bool raw = rawOut.size() && itsPC.RasterEvaluator();
        if (raw && itsIn.raster.size()!=rawOut.size()) itsIn.raster=rawOut;            // bootstrap/late-activate
        if (!raw) { itsIn.raster=rvec_t{}; itsRawIns.clear(); itsRawOuts.clear(); }
        itsPending = Pending{in, out, itsIn.raster, rawOut, raw};   // rawIn = the shadow of `in`, before the update
        itsStaged  = true;

        if (++itsCount<=itsStart) return sr;                // no history ⇒ no B ⇒ ApplyJoint takes the plain step
        if (itsStart>0 && itsCount==itsStart+1)             // R1.3: the priming regime gives way to the history
            itsHandOff=HandOffRequest{"Kerker priming", "Pulay history (depth "+std::to_string(itsDepth)+")",
                                      "pulayStart "+std::to_string(itsStart)+" priming steps done"};

        itsIns.push_back(in); itsOuts.push_back(out); itsResiduals.push_back(std::move(res));  // grow the history
        if (raw) { itsRawIns.push_back(itsPending.rawIn); itsRawOuts.push_back(rawOut); }
        while ((int)itsResiduals.size()>itsDepth)                                    // prune to `depth`
            { itsIns.pop_front(); itsOuts.pop_front(); itsResiduals.pop_front(); }
        while (itsRawIns.size()>itsResiduals.size()) { itsRawIns.pop_front(); itsRawOuts.pop_front(); }

        const size_t n=itsResiduals.size();
        if (n>=2)                                           // n<2: not enough history yet → plain Kerker
        {
            sr.B=blazem::zero<double>(n);                   // Bᵢⱼ = ⟨resᵢ,resⱼ⟩ (symmetric)
            for (size_t i=0;i<n;++i)
                for (size_t j=i;j<n;++j) sr.B(i,j)=ResidualInnerRe(itsResiduals[i],itsResiduals[j]);
        }
        return sr;
    }

    void ApplyJoint(const rvec_t& c) override
    {
        assert(itsStaged && "PulayMixer::ApplyJoint with nothing staged");
        itsStaged=false;
        const Pending& p=itsPending;
        ΔG_Map inStar, outStar;
        rvec_t rawInStar=p.rawIn, rawOutStar=p.rawOut;     // raw stars default to the plain pair
        if (c.size()==0) { inStar=p.in; outStar=p.out; }   // priming / no history → plain Kerker
        else
        {
            assert(c.size()==itsResiduals.size() && "PulayMixer::ApplyJoint: c does not span my history");
            inStar =LinearCombination(itsIns ,c);          // ρ̃_in*  = Σ cᵢ ρ̃_inᵢ
            outStar=LinearCombination(itsOuts,c);          // ρ̃_out* = Σ cᵢ ρ̃_outᵢ
            if (p.raw && itsRawIns.size()==c.size())
            {
                rawInStar =c[0]*itsRawIns[0];  for (size_t i=1;i<c.size();++i) rawInStar +=c[i]*itsRawIns[i];
                rawOutStar=c[0]*itsRawOuts[0]; for (size_t i=1;i<c.size();++i) rawOutStar+=c[i]*itsRawOuts[i];
            }
        }
        KerkerStepResult r = itsPC.Step(inStar, outStar);
        itsIn.tilde = std::move(r.mix);
        if (p.raw) itsIn.raster = itsPC.RasterStep(rawInStar, rawOutStar);
        ΔG_Map corr;
        if (itsCuspDeficit) corr = itsIn.tilde - p.out;
        itsMixedRho = Present(itsIn, itsPC.Recip(), itsCharge, corr, r.alphaEff);
    }
    const ρ* FockDensity(const cd_t&) const override { return itsMixedRho.get(); }
    double GetRelax() const override { return itsPC.Relax(); }
    const char* Tag() const override { return itsPC.HasGFilter() ? "Pul+K" : "Pul"; }   // the preconditioner is half the recipe: say it
    bool HasGFilter() const override { return itsPC.HasGFilter(); }   // G0 = 0: an unpreconditioned history
private:
    struct Pending { ΔG_Map in, out; rvec_t rawIn, rawOut; bool raw=false; };

    KerkerPreconditioner itsPC;   //!< R1.4: the filter (and the G-space) applied to the pair the history chose
    int itsDepth, itsStart, itsCount=0;
    std::optional<HandOffRequest> itsHandOff;   //!< the priming -> history change, until the owner takes it (R1.3)
public:
    std::optional<HandOffRequest> TakeHandOff() override {auto h=std::move(itsHandOff); itsHandOff.reset(); return h;}
private:
    bool   itsCuspDeficit=false;   //!< N4: present the cusp-deficit correction (a CONSTRUCTION policy, SCFParams::XCCuspDeficit)
    double itsCharge;
    GField itsIn;                                          //!< THE running mixed field (+ its raster shadow; empty = off)
    std::shared_ptr<FourierMixCD> itsMixedRho;             //!< its presentation, rebuilt each step
    std::deque<ΔG_Map> itsIns, itsOuts, itsResiduals;      // the Pulay history (aligned index-wise)
    std::deque<rvec_t> itsRawIns, itsRawOuts;              //!< its history (aligned with itsIns while active)
    Pending itsPending;                                    //!< staged, not yet committed
    bool    itsStaged=false;
};
} // namespace qchem::DensityMixing::legacy

namespace
{
namespace L = qchem::DensityMixing::legacy;

//! A stand-in for the raster's spectral filter: a deterministic per-point multiplier that reaches k(0) (the G = 0 branch).  Both
//! sides call the same RasterKerker through it, so what is compared is the shadow's BOOKKEEPING (activation, history, stars).
class FakeRasterFilter : public BasisSet::G_SpectralFilter
{
public:
    rvec_t ApplySpectralFilter(const rvec_t& f, const std::function<double(double)>& k) const override
    {
        rvec_t r(f.size());
        for (size_t i=0;i<f.size();++i) r[i]=k(double(i%5))*f[i]*(1.0+0.1*double(i));
        return r;
    }
};

const ivec3_t Z(0,0,0), A(1,0,0), B(0,1,0), C(1,1,0), D(2,0,1);

ΔG_Map Map(double s, bool withD)
{
    ΔG_Map m;
    m[Z]=dcmplx(0.50+0.01*s, 0.0);
    m[A]=dcmplx(0.20+0.03*std::sin(s), 0.02*s);
    m[B]=dcmplx(0.12-0.02*std::cos(1.7*s), -0.01*s);
    m[C]=dcmplx(0.04+0.005*s*s, 0.003);
    if (withD) m[D]=dcmplx(0.01*s, -0.002*s);          // a G the earlier fields lack: the filter's union branch
    return m;
}
rvec_t Raster(double s) { rvec_t r(5); for (size_t i=0;i<5;++i) r[i]=0.3+0.05*double(i)+0.02*std::sin(s+double(i)); return r; }

//! Step k's fresh output of one channel (\a phase separates the channels).  The raster shadow is absent at step 0 (a SAD seed),
//! present from step 1, absent at step 4 (it switches off and forgets its history), back from step 5 (late re-activation).
GField Out(int k, double phase)
{
    const double s=double(k)+phase;
    const bool raw = k!=0 && k!=4;
    return GField{Map(s, k>=2), raw ? Raster(s) : rvec_t{}};
}
constexpr int kSteps=9, kReseatAt=6;

struct Recipe { const char* name; bool pulay; double relax, G0; int depth, start; };
const Recipe kRecipes[]={
    {"Kerker",          false, 0.4, 1.0, 0, 0},
    {"Pulay+Kerker",    true,  0.5, 1.0, 3, 1},   // depth 3 < the history: the window prunes
    {"Pulay (G0 = 0)",  true,  0.7, 0.0, 4, 0},
};

void ExpectSameField(const GField& o, const GField& n, const std::string& what)
{
    ASSERT_EQ(o.tilde.size(), n.tilde.size()) << what;
    for (const auto& [k,v] : o.tilde)
    {
        auto it=n.tilde.find(k);
        ASSERT_TRUE(it!=n.tilde.end()) << what;
        EXPECT_EQ(v.real(), it->second.real()) << what;
        EXPECT_EQ(v.imag(), it->second.imag()) << what;
    }
    ASSERT_EQ(o.raster.size(), n.raster.size()) << what << ": the raster shadow";
    for (size_t i=0;i<o.raster.size();++i) EXPECT_EQ(o.raster[i], n.raster[i]) << what << ": raster point " << i;
}
void ExpectSamePresented(const FourierMixCD& o, const FourierMixCD& n, const std::string& what)
{
    const rvec3_t pts[]={rvec3_t(0.1,0.2,0.3), rvec3_t(1.3,-0.4,2.2), rvec3_t(-0.7,0.9,0.05)};
    for (const auto& r : pts) EXPECT_EQ(o(r), n(r)) << what << ": the presented density";
    EXPECT_EQ(o.EffectiveAlpha(), n.EffectiveAlpha()) << what << ": alpha_eff";
    const auto co=o.XCCorrection(), cn=n.XCCorrection();
    ASSERT_EQ(bool(co), bool(cn)) << what << ": the N4 correction is presented on one side only";
    if (co) for (const auto& r : pts) EXPECT_EQ((*co)(r), (*cn)(r)) << what << ": the N4 correction";
}
void ExpectSameHandOff(const std::optional<HandOffRequest>& o, const std::optional<HandOffRequest>& n, const std::string& what)
{
    ASSERT_EQ(bool(o), bool(n)) << what << ": the hand-off";
    if (o) { EXPECT_EQ(o->from, n->from); EXPECT_EQ(o->to, n->to); EXPECT_EQ(o->why, n->why); }
}

//! The pre-D9 leaf of a recipe.
std::unique_ptr<L::tFieldMixer> OldLeaf(const Recipe& r, double G0, const DensityGSpace& g, double charge, bool cusp)
{
    L::KerkerPreconditioner pc(r.relax, G0, g);
    if (r.pulay) return std::make_unique<L::PulayMixer>(pc, r.depth, r.start, GField{Map(-1.0,false), rvec_t{}}, charge, cusp);
    return std::make_unique<L::KerkerMixer>(pc, GField{Map(-1.0,false), rvec_t{}}, charge, cusp);
}
ChannelSpec NewChannel(const Recipe& r, double G0, const DensityGSpace& g, double charge, bool cusp)
{
    return ChannelSpec{KerkerPreconditioner(r.relax, G0, g), GField{Map(-1.0,false), rvec_t{}}, charge, cusp};
}
std::unique_ptr<FieldExtrapolator> NewExtrapolator(const Recipe& r, size_t n)
{
    if (r.pulay) return std::make_unique<PulayExtrapolation>(r.depth, r.start, n);
    return std::make_unique<NoExtrapolation>();
}

//! Drive the pre-D9 leaves (by the old polarized rule) and the new mixer on the same sequence; compare after every step.
void ExpectParity(const Recipe& r, ChannelBasis basis, bool cusp)
{
    const DensityGSpace g{.filter=std::make_shared<FakeRasterFilter>(), .recip=ReciprocalLattice(UnitCell(7.3).MakeReciprocal())};
    const bool pair = basis!=ChannelBasis::Single, rhoM = basis==ChannelBasis::TotalAndMoment;
    // the factory's channel recipes: (ρ,m) gives m the LINEAR filter and neither channel the N4 correction
    const double G0b = rhoM ? 0.0 : r.G0;
    const bool   cuspLeaf = rhoM ? false : cusp;
    std::vector<std::unique_ptr<L::tFieldMixer>> old;
    old.push_back(OldLeaf(r, r.G0, g, pair ? 7.0 : 8.0, cuspLeaf));
    if (pair) old.push_back(OldLeaf(r, G0b, g, rhoM ? 0.0 : 6.0, cuspLeaf));
    std::vector<ChannelSpec> ch;
    ch.push_back(NewChannel(r, r.G0, g, pair ? 7.0 : 8.0, cuspLeaf));
    if (pair) ch.push_back(NewChannel(r, G0b, g, rhoM ? 0.0 : 6.0, cuspLeaf));
    GSpaceMixer mixer(std::move(ch), NewExtrapolator(r, old.size()), g, basis, rhoM && cusp);

    const std::string tag=std::string(r.name)+(pair ? (rhoM ? " (ρ,m)" : " (↑,↓)") : " single")+(cusp ? " +N4" : "");
    for (int k=0;k<kSteps;++k)
    {
        if (k==kReseatAt)                                          // GDM moved D under the mixer: both re-seat there
        {
            std::vector<GField> at;
            for (size_t c=0;c<old.size();++c) at.push_back(GField{Map(40.0+double(c),true), Raster(40.0+double(c))});
            for (size_t c=0;c<old.size();++c) old[c]->ReseatField(at[c]);
            mixer.ReseatFields(at);
        }
        std::vector<GField> out;
        for (size_t c=0;c<old.size();++c) out.push_back(Out(k, 0.37*double(c)));
        // THE OLD POLARIZED RULE (PolarizedDensityMixer::Mix): history leaves share ONE MixJointly; memoryless ones mix alone.
        double dOld=0.0;
        if (r.pulay)
        {
            std::vector<L::tFieldExtrapolator*> hist;
            for (auto& l : old) hist.push_back(l->History());
            dOld=L::MixJointly(hist, out);
        }
        else for (size_t c=0;c<old.size();++c) dOld=std::max(dOld, old[c]->MixField(out[c]));
        const double dNew=mixer.MixFields(out);
        const std::string at=tag+", step "+std::to_string(k);
        EXPECT_EQ(dOld, dNew) << at << ": the residual";
        for (size_t c=0;c<old.size();++c)
        {
            ExpectSameField(old[c]->Field(), mixer.Field(c), at+", channel "+std::to_string(c));
            ExpectSamePresented(old[c]->Mixed(), mixer.Presented(c), at+", channel "+std::to_string(c));
        }
        auto* oldFace=dynamic_cast<tDensityMixer<dcmplx>*>(old[0].get());   // tests may cast to a concrete
        ASSERT_NE(oldFace, nullptr);
        ExpectSameHandOff(oldFace->TakeHandOff(), mixer.TakeHandOff(), at);
        for (size_t c=1;c<old.size();++c) dynamic_cast<tDensityMixer<dcmplx>*>(old[c].get())->TakeHandOff();   // the old down leaf's copy, dropped
    }
    auto* oldFace=dynamic_cast<tDensityMixer<dcmplx>*>(old[0].get());
    EXPECT_STREQ(oldFace->Tag(), mixer.Tag()) << tag;
    EXPECT_EQ(oldFace->GetRelax(), mixer.GetRelax()) << tag;
    EXPECT_EQ(oldFace->HasGFilter(), mixer.HasGFilter()) << tag;
}

} //namespace

TEST(MixerParity, UnpolarizedIsBitIdenticalToThePreD9Mixers)
{
    for (const Recipe& r : kRecipes) for (bool cusp : {false, true}) ExpectParity(r, ChannelBasis::Single, cusp);
}
TEST(MixerParity, SpinChannelsAreBitIdenticalToThePreD9Mixers)
{
    for (const Recipe& r : kRecipes) for (bool cusp : {false, true}) ExpectParity(r, ChannelBasis::SpinChannels, cusp);
}
TEST(MixerParity, TotalAndMomentChannelsAreBitIdenticalToThePreD9Mixers)
{
    for (const Recipe& r : kRecipes) ExpectParity(r, ChannelBasis::TotalAndMoment, /*the per-spin N4*/true);
}
