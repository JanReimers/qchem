// File: BasisSet/Gaussian/Point/Imp/IrrepBasisSet.C  What every molecular block of Gaussian functions has in common (bodies).
module qchem.BasisSet.Gaussian.Point.IBS;
import std.compat;
import qchem.Blaze;
import qchem.Constants;   // π
import qchem.Math.SolidHarmonics;                 // CartGaussian, MultiplyR2, YlmCartesian
import qchem.BasisSet.Internal.PairWeightTable;   // RealWeightTable: the three-centre pullbacks' dense table
import qchem.Timing;        // report::Timed (the timing ledger)
import qchem.FaceMissing;   // RequireFace: a missing face is said, naming the method

namespace qchem::BasisSet::Gaussian
{
namespace
{
using Pullback=Outcome<rvec3vec_t,AutoDiff::NoGradient>;

//! The engine's face \a Face.  THROWS, naming \a who, when the engine has none.
template <class Face> const Face& Ask(const EngineBlock& b, const char* who) {return RequireFace<Face>(b.Engine(), who, "the integral engine");}
//! The engine's derivatives \a Face, or null when it has none for the functions of these blocks.
template <class Face, class... Blocks> const Face* Differentiates(const EngineBlock& a, const Blocks&... others)
{
    const auto* g=dynamic_cast<const Face*>(&a.Engine());
    const bool takesAll = g && g->CanDifferentiate(a.Functions()) && (g->CanDifferentiate(others.Functions()) && ...);
    return takesAll ? g : nullptr;
}
Pullback NoPullback(const EngineBlock& b, const char* what)
{
    return NoGeometryDerivativeYet<rvec3vec_t>("the "+b.Engine().Name()+" engine on this Gaussian block", what);
}
void RequireStructure(const Structure* st, const char* who)
{
    if (!st) throw std::invalid_argument(std::string(who)+": needs the structure");
}
} // anonymous namespace

// --- one electron ---------------------------------------------------------------------------------
rsmat_t EOrbital_1E_IBS::MakeOverlap() const {return Ask<OneElectronIntegrals>(*this, "Gaussian block, overlap").Overlap(Functions(), Pairs());}
rsmat_t EOrbital_1E_IBS::MakeKinetic() const {return Ask<OneElectronIntegrals>(*this, "Gaussian block, kinetic").Kinetic(Functions(), Pairs());}
rsmat_t EOrbital_1E_IBS::MakeNuclear(const Structure* cl) const {return Ask<OneElectronIntegrals>(*this, "Gaussian block, nuclear").Nuclear(Functions(), Pairs(), cl);}
bool EOrbital_1E_IBS::CanPullbackOverlap() const {return Differentiates<OneElectronGradients>(*this)!=nullptr;}
bool EOrbital_1E_IBS::CanPullbackKinetic() const {return Differentiates<OneElectronGradients>(*this)!=nullptr;}
bool EOrbital_1E_IBS::CanPullbackNuclear() const {return Differentiates<OneElectronGradients>(*this)!=nullptr;}
Pullback EOrbital_1E_IBS::MakeOverlapPullback(const PairWeights& w, const Structure* st) const
{
    if (const auto* g=Differentiates<OneElectronGradients>(*this)) return Pullback::Ok(g->OverlapPullback(Functions(), w, st));
    return NoPullback(*this, "overlap pullback");
}
Pullback EOrbital_1E_IBS::MakeKineticPullback(const PairWeights& w, const Structure* st) const
{
    if (const auto* g=Differentiates<OneElectronGradients>(*this)) return Pullback::Ok(g->KineticPullback(Functions(), w, st));
    return NoPullback(*this, "kinetic pullback");
}
Pullback EOrbital_1E_IBS::MakeNuclearPullback(const PairWeights& w, const Structure* st) const
{
    if (const auto* g=Differentiates<OneElectronGradients>(*this)) return Pullback::Ok(g->NuclearPullback(Functions(), w, st));
    return NoPullback(*this, "nuclear pullback");
}

// --- the pseudopotential --------------------------------------------------------------------------
namespace
{
//! The remedy a user can state when a Gaussian basis meets a pseudopotential with no closed-Gaussian form.
constexpr const char* kNeedsGaussianPP="state a pseudopotential with a closed-Gaussian form (HGH/GTH), or a plane-wave orbital basis";

//! A field as Gaussians and Gaussian charges, each with the site it sits on.
struct FieldGaussians
{
    std::vector<Math::CartGaussian> shortRange;
    std::vector<CentredCharge>      longRange;
    std::vector<size_t>             shortOn, longOn;
};
FieldGaussians AsGaussians(const Structure& st, const SpeciesRadialField& f, FieldRange range)
{
    const auto& gs=RequireFace<SpeciesRadialField_Gaussian>(f, "Gaussian block, species field", "the species field", kNeedsGaussianPP);
    const auto& gc=RequireFace<SpeciesRadialField_GaussianCharge>(f, "Gaussian block, species field", "the species field", kNeedsGaussianPP);
    FieldGaussians r;
    for (const auto& [A, a] : std::views::enumerate(st.Sites()))
    {
        if (range!=FieldRange::Long)
            for (const auto& t : gs.AsGaussians(a.Z,FieldRange::Short))
            {
                r.shortRange.push_back({a.R, t.alpha, Math::MultiplyR2({Math::CartTerm{Math::Monomial{0,0,0},t.c}}, t.n)});
                r.shortOn.push_back(size_t(A));
            }
        if (range!=FieldRange::Short)
        {
            const GaussianCharge q=gc.AsGaussianCharge(a.Z);
            r.longRange.push_back({a.R, q.alpha, -q.q*std::pow(q.alpha/π,1.5)});
            r.longOn.push_back(size_t(A));
        }
    }
    return r;
}

//! Every projector of a structure, one for each m, as a sum of the Gaussians [begin, end) of one list.
struct ProjectorGaussians
{
    struct Projector { size_t begin, end; double weight; };
    std::vector<Math::CartGaussian> g;
    std::vector<size_t>             on;   //!< per Gaussian: the site it sits on
    std::vector<Projector>          projectors;
    //! The overlaps of the functions with projector \a p, from those with the Gaussians.
    static rvec_t Sum(const rmat_t& overlaps, const Projector& p)
    {
        rvec_t b(overlaps.rows(),0.0);
        for (size_t k=p.begin;k<p.end;k++) for (size_t i=0;i<b.size();i++) b[i]+=overlaps(i,k);
        return b;
    }
};
ProjectorGaussians AsGaussians(const Structure& st, const SpeciesProjectorSet& ps)
{
    const auto& gp=RequireFace<SpeciesProjectorSet_Gaussian>(ps, "Gaussian block, projectors", "the projector set", kNeedsGaussianPP);
    ProjectorGaussians r;
    for (const auto& [A, a] : std::views::enumerate(st.Sites()))
        for (size_t p=0; p<ps.Count(a.Z); p++)
        {
            const int l=ps.L(a.Z,p);
            const auto radial=gp.AsGaussians(a.Z,p);
            for (int m=-l; m<=l; m++)
            {
                const size_t begin=r.g.size();
                for (const auto& t : radial)                // c r^{2n} e^{-alpha r^2} x [r^l Y_lm]
                {
                    Math::CartGaussian g{a.R, t.alpha, Math::MultiplyR2(Math::YlmCartesian(l,m), t.n)};
                    for (auto& c : g.terms) c.c*=t.c;
                    r.g.push_back(std::move(g));
                    r.on.push_back(size_t(A));
                }
                r.projectors.push_back({begin, r.g.size(), ps.Weight(a.Z,p)});
            }
        }
    return r;
}
} // anonymous namespace

bool EOrbital_PP_IBS::CanAssembleField(const SpeciesRadialField& f) const
{
    return dynamic_cast<const SpeciesRadialField_Gaussian*>(&f)
        && dynamic_cast<const SpeciesRadialField_GaussianCharge*>(&f);
}
bool EOrbital_PP_IBS::CanAssembleProjectors(const SpeciesProjectorSet& ps) const {return dynamic_cast<const SpeciesProjectorSet_Gaussian*>(&ps);}
rsmat_t EOrbital_PP_IBS::MakeSpeciesFieldMatrix(const Structure* st, const SpeciesRadialField& f, FieldRange range, const IrrepBasisSet_IDs*) const
{
    RequireStructure(st, "Gaussian block, species field");
    const auto& e=Ask<PseudopotentialIntegrals>(*this, "Gaussian block, species field");
    const FieldGaussians v=AsGaussians(*st, f, range);
    rsmat_t V=e.GaussianField(Functions(), v.shortRange);
    V+=e.GaussianCharges(Functions(), v.longRange);
    return V;
}
rsmat_t EOrbital_PP_IBS::MakeProjectorMatrix(const Structure* st, const SpeciesProjectorSet& ps) const
{
    RequireStructure(st, "Gaussian block, projectors");
    const ProjectorGaussians β=AsGaussians(*st, ps);
    const rmat_t overlaps=Ask<PseudopotentialIntegrals>(*this, "Gaussian block, projectors").OverlapWith(Functions(), β.g);
    const size_t n=overlaps.rows();
    rsmat_t V(n);
    for (const auto& p : β.projectors)
    {
        const rvec_t b=ProjectorGaussians::Sum(overlaps, p);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) V(i,j)+=p.weight*b[i]*b[j];
    }
    return V;
}
bool EOrbital_PP_IBS::CanPullbackSpeciesField(const SpeciesRadialField& f, FieldRange) const {return CanAssembleField(f) && Differentiates<PseudopotentialGradients>(*this);}
bool EOrbital_PP_IBS::CanPullbackProjectors(const SpeciesProjectorSet& ps) const {return CanAssembleProjectors(ps) && Differentiates<PseudopotentialGradients>(*this);}
Pullback EOrbital_PP_IBS::MakeSpeciesFieldPullback(const Structure* st, const SpeciesRadialField& f, FieldRange range, const IrrepBasisSet_IDs*, const PairWeights& w) const
{
    const char* who="Gaussian block, species-field pullback";
    const auto* g=Differentiates<PseudopotentialGradients>(*this);
    if (!g) return NoPullback(*this, "species-field pullback");
    if (!CanAssembleField(f)) return NoGeometryDerivativeYet<rvec3vec_t>("this Gaussian block, a field with no closed form", "species-field pullback");
    RequireStructure(st, who);
    const size_t n=Functions().size();
    if (w.NumFunctions()!=n) throw std::invalid_argument(std::string(who)+": D is "+std::to_string(w.NumFunctions())+" square for "+std::to_string(n)+" functions");
    const rmat_t D=RealWeightTable(w, who);
    const FieldGaussians v=AsGaussians(*st, f, range);
    rvec3vec_t F=g->GaussianFieldPullback(Functions(), v.shortRange, v.shortOn, D, st);
    const rvec3vec_t G=g->GaussianChargesPullback(Functions(), v.longRange, v.longOn, D, st);
    for (size_t A=0;A<F.size();A++) F[A]+=G[A];
    return Pullback::Ok(F);
}
// E = Σ_p w_p bᵀ D b with b_i = Σ_k <i|g_k> over projector p's Gaussians, so the weight of <i|g_k> is 2 w_p (D b)_i.
Pullback EOrbital_PP_IBS::MakeProjectorPullback(const Structure* st, const SpeciesProjectorSet& ps, const hmat_t<double>& D) const
{
    const char* who="Gaussian block, projector pullback";
    const auto* g=Differentiates<PseudopotentialGradients>(*this);
    if (!g) return NoPullback(*this, "projector pullback");
    if (!CanAssembleProjectors(ps)) return NoGeometryDerivativeYet<rvec3vec_t>("this Gaussian block, projectors with no closed form", "projector pullback");
    RequireStructure(st, who);
    const size_t n=Functions().size();
    if (D.rows()!=n) throw std::invalid_argument(std::string(who)+": D is "+std::to_string(D.rows())+" square for "+std::to_string(n)+" functions");
    const ProjectorGaussians β=AsGaussians(*st, ps);
    const rmat_t overlaps=Ask<PseudopotentialIntegrals>(*this, who).OverlapWith(Functions(), β.g);
    rmat_t w(n, β.g.size(), 0.0);
    for (const auto& p : β.projectors)
    {
        const rvec_t b=ProjectorGaussians::Sum(overlaps, p);
        for (size_t i=0;i<n;i++)
        {
            double s=0.0;
            for (size_t j=0;j<n;j++) s+=D(i,j)*b[j];
            for (size_t k=p.begin;k<p.end;k++) w(i,k)=2.0*p.weight*s;
        }
    }
    return Pullback::Ok(g->OverlapWithPullback(Functions(), β.g, β.on, w, st));
}

// --- three centres --------------------------------------------------------------------------------
PairProjection<double> Orbital_DFT_IBS::MakeOverlap3C(const rFIT_SF_ABS& c) const
{
    qchem::report::Timed timed("setup: Dunlap <ab|c> Vxc-fit overlap tensor (group blocks)");
    const char* who="Gaussian block, 3-centre overlap";
    return Ask<CoulombFitIntegrals>(*this, who).Overlap3C(Functions(), Pairs(), RequireFace<EngineBlock>(c, who, "the fit").Functions());
}
PairProjection<double> Orbital_DFT_IBS::MakeRepulsion3C(const rFIT_CD_ABS& c) const
{
    qchem::report::Timed timed("setup: Dunlap <ab|c> Coulomb-fit tensor (group blocks)");
    const char* who="Gaussian block, 3-centre Coulomb";
    return Ask<CoulombFitIntegrals>(*this, who).Coulomb3C(Functions(), Pairs(), RequireFace<EngineBlock>(c, who, "the fit").Functions());
}
bool Orbital_DFT_IBS::CanPullbackRepulsion3C(const rFIT_CD_ABS& c) const
{
    const auto* fit=dynamic_cast<const EngineBlock*>(&c);
    return fit && Differentiates<CoulombFitGradients>(*this, *fit);
}
Pullback Orbital_DFT_IBS::MakeRepulsion3CPullback(const rFIT_CD_ABS& c, const hmat_t<double>& D, const rvec_t& a, const Structure* st) const
{
    const char* who="Gaussian block, 3-centre repulsion pullback";
    if (!CanPullbackRepulsion3C(c)) return NoPullback(*this, "3-centre repulsion pullback against this fit");
    RequireStructure(st, who);
    return Pullback::Ok(Ask<CoulombFitGradients>(*this, who).Coulomb3CPullback(Functions(), RequireFace<EngineBlock>(c, who, "the fit").Functions(), rmat_t(D), a, st));
}

// --- four centres ---------------------------------------------------------------------------------
ERI4Block Orbital_ERI4_IBS::BareCoulomb(const std::vector<size_t>& cols) const
{
    return Ask<FourCentreIntegrals>(*this, "Gaussian block, bare Coulomb").Coulomb4C(Functions(), Pairs(), cols);
}
ERI4 Orbital_ERI4_IBS::MakeDirect(const ::qchem::BasisSet::Orbital_ERI4_IBS<double>& c) const
{
    const char* who="Gaussian block, direct table";
    const EngineBlock& other=RequireFace<EngineBlock>(c, who, "the partner block");
    if (&other!=static_cast<const EngineBlock*>(this)) return Ask<FourCentreIntegrals>(*this, who).Direct(Functions(), other.Functions(), Pairs());
    ERI4 J=Unique()->Direct();
    Release(/*direct*/true);
    return J;
}
ERI4 Orbital_ERI4_IBS::MakeExchange(const ::qchem::BasisSet::Orbital_ERI4_IBS<double>& b) const
{
    const char* who="Gaussian block, exchange table";
    const EngineBlock& other=RequireFace<EngineBlock>(b, who, "the partner block");
    if (&other!=static_cast<const EngineBlock*>(this)) return Ask<FourCentreIntegrals>(*this, who).Exchange(Functions(), other.Functions(), Pairs());
    ERI4 K=Unique()->Exchange();
    Release(/*direct*/false);
    return K;
}
std::shared_ptr<const UniqueQuartets> Orbital_ERI4_IBS::Unique() const
{
    std::lock_guard<std::mutex> lock(itsUniqueLock->m);
    if (!itsUnique)
    {
        itsUnique=Ask<FourCentreIntegrals>(*this, "Gaussian block, four-centre integrals").Quartets(Functions(), Pairs());
        itsReadJ=itsReadK=false;
    }
    return itsUnique;
}
void Orbital_ERI4_IBS::Release(bool direct) const
{
    std::lock_guard<std::mutex> lock(itsUniqueLock->m);
    (direct ? itsReadJ : itsReadK)=true;
    if (itsReadJ && itsReadK) itsUnique.reset();
}
bool Orbital_ERI4_IBS::CanPullbackERI4(const ::qchem::BasisSet::Orbital_HF_IBS<double>* other) const
{
    const auto* partner=dynamic_cast<const EngineBlock*>(other);
    return partner && Differentiates<FourCentreGradients>(*this, *partner);
}
Pullback Orbital_ERI4_IBS::MakeDirectPullback(const rsmat_t& Da, const rsmat_t& Db, const ::qchem::BasisSet::Orbital_HF_IBS<double>* other, const Structure* st) const
{
    const char* who="Gaussian block, Coulomb pullback";
    if (!CanPullbackERI4(other)) return NoPullback(*this, "Coulomb pullback against this partner");
    return Pullback::Ok(Ask<FourCentreGradients>(*this, who).DirectPullback(Functions(), RequireFace<EngineBlock>(*other, who, "the partner block").Functions(), Da, Db, st));
}
Pullback Orbital_ERI4_IBS::MakeExchangePullback(const rsmat_t& Da, const rsmat_t& Db, const ::qchem::BasisSet::Orbital_HF_IBS<double>* other, const Structure* st) const
{
    const char* who="Gaussian block, exchange pullback";
    if (!CanPullbackERI4(other)) return NoPullback(*this, "exchange pullback against this partner");
    return Pullback::Ok(Ask<FourCentreGradients>(*this, who).ExchangePullback(Functions(), RequireFace<EngineBlock>(*other, who, "the partner block").Functions(), Da, Db, st));
}

} //namespace
