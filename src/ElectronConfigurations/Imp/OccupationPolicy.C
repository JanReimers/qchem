// File: ElectronConfigurations/Imp/OccupationPolicy.C  The state's reference memory + the policy's decision.
//
// Bodies moved from tIrrepWF (V1.11 increment 3): the seam owns the reference state, so it owns the two
// operations that touch it.  Both read the orbitals through the OrbitalView DIP face -- this library sits
// BELOW qcOrbitals/qcWaveFunction in the DAG and never sees either.
//
// R2.21: the reference operations are now the STATE's (they are memory, not decision), and each stores the
// reference under the BLOCK's own scalar -- see the interface header for why that is the whole point.
module qchem.ElectronConfiguration.OccupationPolicy;
import std.compat;
import qchem.Blaze;   // blazem::ctrans / norm / column (the projection algebra)
import qchem.Types;   // vec_t<T>

namespace qchem {

// ------------------------------------------------------------------ OccupationState (the run's memory)

// Scalar-agnostic "is there a usable reference": present, of either scalar, and non-empty.  An adopted
// reference with no majority-filled columns is stored as monostate (see AdoptReference), so a held
// alternative always has columns -- the visit is belt-and-braces for that invariant.
bool OccupationState::HasReference(const Irrep& q) const
{
    auto i=itsBlocks.find(q);
    if (i==itsBlocks.end()) return false;
    return std::visit([](const auto& m)->bool
    {
        if constexpr (std::is_same_v<std::decay_t<decltype(m)>,std::monostate>) return false;
        else return m.columns()>0;
    }, i->second.ref);
}

void   OccupationState::CountFill(const Irrep& q)           {++itsBlocks[q].fillCount;}
bool   OccupationState::CrossIrrepMOMArmed() const          {return itsCrossIrrepArmed;}
void   OccupationState::ArmCrossIrrepMOM()                  {itsCrossIrrepArmed=true;}
void   OccupationState::BeginFill()                         {itsMinusTS=0.0;}
void   OccupationState::AccumulateEntropy(double wMinusTS)  {itsMinusTS+=wMinusTS;}
double OccupationState::EntropyTerm() const                 {return itsMinusTS;}

int OccupationState::FillCount(const Irrep& q) const
{
    auto i=itsBlocks.find(q);
    return i==itsBlocks.end() ? 0 : i->second.fillCount;
}

// A block's scalar is fixed for the life of a run (the basis decided it at construction), so a reference
// held under the OTHER scalar is a defect -- and a silent nullptr there would read as "no reference yet"
// and quietly restart the IMOM capture clock.  Throw instead: loud in Release too.
template <class T> const mat_t<T>* OccupationState::Reference(const Irrep& q) const
{
    auto i=itsBlocks.find(q);
    if (i==itsBlocks.end() || std::holds_alternative<std::monostate>(i->second.ref)) return nullptr;
    if (const auto* m=std::get_if<mat_t<T>>(&i->second.ref)) return m;
    throw std::logic_error("OccupationState: this block's MOM reference is held under the other scalar -- "
                           "a block does not change type mid-run");
}

// MOM: score each current orbital by the norm of its projection onto the reference occupied subspace.
// Coefficients are in the orthonormal basis (metric = I), so the overlap of orbital j with reference
// orbital i is the (conjugate) dot product; score = sqrt(sum_i |<ref_i|j>|^2) in [0,1].
template <class T> rvec_t OccupationState::Scores(const Irrep& q, const OrbitalView<T>& orbs) const
{
    const mat_t<T>* ref=Reference<T>(q);
    if (!ref || ref->columns()==0) return rvec_t();   // no reference yet
    const size_t n=orbs.NumOrbitals();
    rvec_t scores(n);
    for (size_t j=0;j<n;++j)
    {
        vec_t<T> proj=blazem::ctrans(*ref)*orbs.CoeffPrime(j);   // (nref) conjugate overlaps
        scores[j]=std::real(blazem::norm(proj));
    }
    return scores;
}

// Take a converged/settled block's occupied C' columns as q's fixed reference (grid continuation reads a
// FOREIGN WF's block -- valid because the analytic Bloch overlap, hence the orthonormal metric the C' live
// in, is grid-independent; the delayed-IMOM capture reads the block's OWN orbitals).
// "Occupied" for the reference = MAJORITY-filled (f>0.5), not merely nonzero: under Fermi smearing every
// orbital carries a tiny fractional occupation, so IsOccupied() (occ>0) would snapshot the whole space and
// make the MOM overlap meaningless.  For integer aufbau / grid-continuation (occ = g or 0) this is identical.
template <class T> void OccupationState::AdoptReference(const Irrep& q, const OrbitalView<T>& from)
{
    std::vector<vec_t<T>> cols;
    for (size_t j=0;j<from.NumOrbitals();++j)
        if (from.Occupation(j) > 0.5*from.Degeneracy(j)) cols.push_back(from.CoeffPrime(j));
    BlockState& b=itsBlocks[q];
    if (cols.empty()) { b.ref=std::monostate{}; return; }   // nothing majority-filled: hold NO reference
    mat_t<T> ref(cols.front().size(),cols.size());
    for (size_t j=0;j<cols.size();++j) blazem::column(ref,j)=cols[j];
    b.ref=std::move(ref);                                   // stored under the BLOCK's scalar (R2.21)
}

void OccupationState::ReleaseReferences()
{
    for (auto& [q,b] : itsBlocks) { b.ref=std::monostate{}; b.fillCount=0; }
}

template const mat_t<double>* OccupationState::Reference<double>(const Irrep&) const;
template const mat_t<dcmplx>* OccupationState::Reference<dcmplx>(const Irrep&) const;
template rvec_t OccupationState::Scores<double>(const Irrep&, const OrbitalView<double>&) const;
template rvec_t OccupationState::Scores<dcmplx>(const Irrep&, const OrbitalView<dcmplx>&) const;
template void   OccupationState::AdoptReference<double>(const Irrep&, const OrbitalView<double>&);
template void   OccupationState::AdoptReference<dcmplx>(const Irrep&, const OrbitalView<dcmplx>&);

// ------------------------------------------------------------------ the RANKING axis

// MOM's contribution to the fill spec.  The occupancy has already stamped f.rule, and that is what decides
// which of MOM's two instruments applies -- see the class doc for why they are not two strengths of one.
template <class T> void MOMRanking<T>::Apply(BlockFill& f, const Irrep& q, const OrbitalView<T>& orbs,
                                             const OccupationState& st) const
{
    if (!st.HasReference(q)) return;                  // delayed IMOM: bare aufbau until a reference exists
    if (f.rule==BlockFill::Rule::Integer)
    { f.ranking=st.Scores(q,orbs); return; }          // COLD: the scores ARE the priority order
    if (itsPenalty<=0.0) return;                      // masked Fermi with Λ=0 is plain energy Fermi
    rvec_t s=st.Scores(q,orbs);                       // MASKED FERMI: ε_i + Λ(1−s_i)²
    f.ranking.resize(s.size());
    for (size_t i=0;i<s.size();++i){ double d=1.0-s[i]; f.ranking[i]=itsPenalty*d*d; }
}

template <class T> void MOMRanking<T>::CaptureIfDue(const Irrep& q, const OrbitalView<T>& own, OccupationState& st) const
{
    if (!st.HasReference(q) && st.FillCount(q)>=itsStartIter) st.AdoptReference(q,own);
}

template class MOMRanking<double>;
template class MOMRanking<dcmplx>;

// ------------------------------------------------------------------ the occupancy rules (the axis's small bodies)

double OccupancyRule::kT() const         {return 0.0;}
Smearing OccupancyRule::SmearingFunction() const {return {};}
double OccupancyRule::LevelWidth() const {return 0.0;}
std::optional<SigmaToZeroEstimate> OccupancyRule::SigmaToZero() const {return std::nullopt;}

void IntegerOccupancy::Apply(BlockFill&) const {}   // BlockFill::Rule::Integer, levelTol 0: the defaults
bool IntegerOccupancy::RequiresResolvedGap() const {return true;}

SharedDegenerateOccupancy::SharedDegenerateOccupancy(double levelTol) : itsLevelTol(levelTol) {}
void   SharedDegenerateOccupancy::Apply(BlockFill& f) const {f.levelTol=itsLevelTol;}
double SharedDegenerateOccupancy::LevelWidth() const        {return itsLevelTol;}

SmearedOccupancy::SmearedOccupancy(const Smearing& sm) : itsSmearing(sm)
{
    if (!sm.IsOn()) throw std::logic_error("SmearedOccupancy: width "+std::to_string(sm.width)+" -- an integer fill is IntegerOccupancy");
}
void     SmearedOccupancy::Apply(BlockFill& f) const       {f.rule=BlockFill::Rule::Smeared; f.smearing=itsSmearing;}
double   SmearedOccupancy::kT() const                      {return itsSmearing.width;}
Smearing SmearedOccupancy::SmearingFunction() const        {return itsSmearing;}
bool     SmearedOccupancy::RequiresResolvedGap() const     {return false;}
std::optional<SigmaToZeroEstimate> SmearedOccupancy::SigmaToZero() const
{
    const double w=itsSmearing.SigmaToZeroWeight();
    return SigmaToZeroEstimate{w, w==0.5 ? "(E+A)/2 = A+TS/2: "+itsSmearing.Name()+", the sigma^2 bias removed"
                                  : w==0.0 ? "A: "+itsSmearing.Name()+", no sigma^2 bias (the second moment of its delta is 0)"
                                  : "A - "+std::to_string(w)+"(-TS): "+itsSmearing.Name()};
}

// ------------------------------------------------------------------ the response weights (LinearResponsePlan E1)

double IntegerOccupancy::ResponseWeight(double en, double fn, double em, double fm, std::optional<double>) const
{
    if (fn==fm) return 0.0;   // exact: integer fills are exact counts, and equal partial levels share one fraction
    if (en==em) throw std::logic_error("IntegerOccupancy::ResponseWeight: a degenerate pair with different "
        "occupations -- the caller must gate on the response gap first (RequiresResolvedGap)");
    return (fn-fm)/(en-em);
}

double SmearedOccupancy::ResponseWeight(double en, double fn, double em, double fm, std::optional<double> mu) const
{
    const double d=en-em;
    if (fabs(d)<1e-6*itsSmearing.width)
    {
        if (itsSmearing.kind==Smearing::Kind::FermiDirac)
        {
            const double f=0.5*(fn+fm);
            return -f*(1.0-f)/itsSmearing.width;
        }
        if (!mu)
            throw std::logic_error("SmearedOccupancy::ResponseWeight: the degenerate limit f'(e) of "+itsSmearing.Name()+" needs the "
                                   "chemical potential the levels were filled at, and the caller passed none");
        return -itsSmearing.Delta(0.5*(en+em), *mu)/itsSmearing.width;
    }
    return (fn-fm)/d;
}

// ------------------------------------------------------------------ the FACTORY (the one assembly point)

std::unique_ptr<OccupancyRule> MakeOccupancyRule(const OccupationConfig& cfg)
{
    using DL=OccupationConfig::DegenerateLevels;
    if (cfg.smearing.IsOn())         return std::unique_ptr<OccupancyRule>(new SmearedOccupancy(cfg.smearing));
    if (cfg.degenerate==DL::Shared)  return std::unique_ptr<OccupancyRule>(new SharedDegenerateOccupancy(cfg.levelTol));
    return std::unique_ptr<OccupancyRule>(new IntegerOccupancy());
}

// The two axes are chosen HERE, once per Iterate.  Note what is NOT here: no flag survives into the
// policy's fill path, so `kT>0` and `useMOM` are answered by which objects exist rather than re-asked on
// every block of every iteration.
template <class T> std::unique_ptr<OccupationPolicy<T>> MakeOccupationPolicy(const OccupationConfig& cfg,
                                                                             OccupationState& state)
{
    std::unique_ptr<OccupancyRule> occ = MakeOccupancyRule(cfg);
    std::unique_ptr<RankingRule<T>> rank = cfg.useMOM
        ? std::unique_ptr<RankingRule<T>>(new MOMRanking<T>(cfg.momStartIter, cfg.momPenalty))
        : std::unique_ptr<RankingRule<T>>(new BareRanking<T>());
    return std::make_unique<RunOccupationPolicy<T>>(state, cfg, std::move(occ), std::move(rank));
}

template std::unique_ptr<OccupationPolicy<double>> MakeOccupationPolicy<double>(const OccupationConfig&, OccupationState&);
template std::unique_ptr<OccupationPolicy<dcmplx>> MakeOccupationPolicy<dcmplx>(const OccupationConfig&, OccupationState&);

} // namespace qchem
