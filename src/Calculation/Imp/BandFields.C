// File: Calculation/Imp/BandFields.C  A crystal's orbitals in a 3D view: the fields and the choices behind them.
module qchem.BandFields;
import std.compat;
import qchem.Policy;          // policy::Report: each choice made for the user reports itself where it fires
import qchem.PointSampling;   // PointSampling: a band density samples each spin channel its own way

namespace qchem::BandFields
{
namespace
{
bool SameK(const rvec3_t& a, const rvec3_t& b) {return std::abs(a.x-b.x)<1e-10 && std::abs(a.y-b.y)<1e-10 && std::abs(a.z-b.z)<1e-10;}
std::string KText(const rvec3_t& k)
{
    std::ostringstream s; s<<"("<<k.x<<", "<<k.y<<", "<<k.z<<")"; return s.str();
}

//! \f$\sum_{i\in\text{set}}|\psi_i(\mathbf r)|^2\f$ over borrowed real and complex orbitals.
class Modulus2Field : public virtual ScalarFunction<double>
{
public:
    Modulus2Field(std::vector<const ScalarFunction<double>*> real, std::vector<const ScalarFunction<dcmplx>*> cplx)
        : itsReal(std::move(real)), itsCplx(std::move(cplx)) {}
    double operator()(const rvec3_t& r) const override
    {
        double s=0.0;
        for (const auto* o : itsReal) {const double v=(*o)(r); s+=v*v;}
        for (const auto* o : itsCplx) s+=std::norm((*o)(r));
        return s;
    }
    //! \f$\nabla|\psi|^2 = 2\,\mathrm{Re}(\bar\psi\,\nabla\psi)\f$.
    vec3_t<double> Gradient(const rvec3_t& r) const override
    {
        double gx=0.0, gy=0.0, gz=0.0;
        for (const auto* o : itsReal)
        {
            const double v=(*o)(r); const vec3_t<double> g=o->Gradient(r);
            gx+=2.0*v*g.x; gy+=2.0*v*g.y; gz+=2.0*v*g.z;
        }
        for (const auto* o : itsCplx)
        {
            const dcmplx v=std::conj((*o)(r)); const vec3_t<dcmplx> g=o->Gradient(r);
            gx+=2.0*(v*g.x).real(); gy+=2.0*(v*g.y).real(); gz+=2.0*(v*g.z).real();
        }
        return {gx, gy, gz};
    }
    vec_t<double> operator()(const rvec3vec_t& rs) const override
    {
        vec_t<double> s(rs.size(), 0.0);
        for (const auto* o : itsReal) {const vec_t<double> v=(*o)(rs); for (size_t q=0;q<rs.size();q++) s[q]+=v[q]*v[q];}
        for (const auto* o : itsCplx) {const vec_t<dcmplx> v=(*o)(rs); for (size_t q=0;q<rs.size();q++) s[q]+=std::norm(v[q]);}
        return s;
    }
private:
    std::vector<const ScalarFunction<double>*> itsReal;
    std::vector<const ScalarFunction<dcmplx>*> itsCplx;
};

//! A real orbital, forwarded (borrowed).
class RealOrbitalField : public virtual ScalarFunction<double>
{
public:
    explicit RealOrbitalField(const ScalarFunction<double>& psi) : itsPsi(psi) {}
    double         operator()(const rvec3_t& r)    const override {return itsPsi(r);}
    vec3_t<double> Gradient  (const rvec3_t& r)    const override {return itsPsi.Gradient(r);}
    vec_t<double>  operator()(const rvec3vec_t& r) const override {return itsPsi(r);}
private:
    const ScalarFunction<double>& itsPsi;
};

//! \f$\mathrm{Re}(u\,\psi)\f$ of a borrowed complex orbital, \f$u=e^{-i\theta}\f$ the unphase that makes it real.
class UnphasedField : public virtual ScalarFunction<double>
{
public:
    UnphasedField(const ScalarFunction<dcmplx>& psi, dcmplx unphase) : itsPsi(psi), itsUnphase(unphase) {}
    double operator()(const rvec3_t& r) const override {return (itsUnphase*itsPsi(r)).real();}
    vec3_t<double> Gradient(const rvec3_t& r) const override
    {
        const vec3_t<dcmplx> g=itsPsi.Gradient(r);
        return {(itsUnphase*g.x).real(), (itsUnphase*g.y).real(), (itsUnphase*g.z).real()};
    }
    vec_t<double> operator()(const rvec3vec_t& rs) const override
    {
        const vec_t<dcmplx> v=itsPsi(rs);
        vec_t<double> s(rs.size());
        for (size_t q=0;q<rs.size();q++) s[q]=(itsUnphase*v[q]).real();
        return s;
    }
private:
    const ScalarFunction<dcmplx>& itsPsi;
    dcmplx                        itsUnphase;
};

//! A band density's spin channel: \f$\sum_t a_t\,f_t(\mathbf r)\f$ over channels of ONE density, which it owns.
class ChannelField : public virtual ScalarFunction<double>
{
public:
    using Term=std::pair<const ScalarFunction<double>*, double>;
    ChannelField(std::unique_ptr<const ScalarFunction<double>> owned, std::vector<Term> terms) : itsOwned(std::move(owned)), itsTerms(std::move(terms)) {}
    double operator()(const rvec3_t& r) const override
    {
        double s=0.0;
        for (const auto& [f,a] : itsTerms) s+=a*(*f)(r);
        return s;
    }
    vec3_t<double> Gradient(const rvec3_t& r) const override
    {
        double gx=0.0, gy=0.0, gz=0.0;
        for (const auto& [f,a] : itsTerms) {const vec3_t<double> g=f->Gradient(r); gx+=a*g.x; gy+=a*g.y; gz+=a*g.z;}
        return {gx, gy, gz};
    }
    vec_t<double> operator()(const rvec3vec_t& rs) const override
    {
        vec_t<double> s(rs.size(), 0.0);
        for (const auto& [f,a] : itsTerms) {const vec_t<double> v=(*f)(rs); for (size_t q=0;q<rs.size();q++) s[q]+=a*v[q];}
        return s;
    }
    //! Each channel sampled its own way (a G-space density asks the point set for its sampler).
    vec_t<double> SampleOn(const PointSampling& ps) const override
    {
        vec_t<double> s(ps.Points().size(), 0.0);
        for (const auto& [f,a] : itsTerms) {const vec_t<double> v=f->SampleOn(ps); for (size_t q=0;q<s.size();q++) s[q]+=a*v[q];}
        return s;
    }
private:
    std::unique_ptr<const ScalarFunction<double>> itsOwned;
    std::vector<Term>                             itsTerms;
};
} // anonymous namespace

bool IsTimeReversalInvariant(const rvec3_t& k)
{
    auto integer=[](double x){ return std::abs(x-std::round(x))<1e-8; };
    return integer(2*k.x) && integer(2*k.y) && integer(2*k.z);
}

std::vector<size_t> DegenerateSet(const std::vector<LevelRef>& levels, size_t i, double mergeTol, const std::string& label)
{
    const LevelRef& me=levels.at(i);
    std::vector<size_t> set;
    for (size_t j=0;j<levels.size();j++)
        if (levels[j].s==me.s && SameK(levels[j].k, me.k) && std::abs(levels[j].e-me.e)<=mergeTol) set.push_back(j);
    if (set.size()>1)
        policy::Report("CrystalLevelSet", "summed "+std::to_string(set.size())+" degenerate partners of level "+label, policy::Verdict::Choose,
                       "one partner of a degenerate level depends on an arbitrary rotation inside the set; their sum does not.  Partners are "
                       "the levels at the same k and spin within scf.MergeTol = "+std::to_string(mergeTol)+" Ha");
    return set;
}

Outcome<std::vector<rvec_t>, FieldRefusal> WindowWeights(const std::vector<std::vector<LevelRef>>& blocks, const BandWindow& window,
                                                         SpinChannel channel, bool polarized, double mergeTol)
{
    using O=Outcome<std::vector<rvec_t>, FieldRefusal>;
    using K=BandWindow::Kind;
    // Whose levels set a band EDGE: a polarized run's Up / Down channel finds its own spin's edge; every other case all levels.
    auto setsEdge=[&](Spin s){ return !polarized || channel==SpinChannel::Total || channel==SpinChannel::Moment
                                     || (channel==SpinChannel::Up && s==Spin::Up) || (channel==SpinChannel::Down && s==Spin::Down); };
    std::optional<std::pair<double,double>> eWindow;
    std::optional<std::pair<long,long>>     nWindow;
    if (window.kind==K::VBM || window.kind==K::CBM)
    {
        const bool vbm=window.kind==K::VBM;
        std::optional<double> edge;
        for (const auto& b : blocks) for (const LevelRef& r : b)
        {
            if (!setsEdge(r.s)) continue;
            if ( vbm && r.f>0.0                  && (!edge || r.e>*edge)) edge=r.e;
            if (!vbm && r.f<r.g*(1.0-1e-8)       && (!edge || r.e<*edge)) edge=r.e;
        }
        if (!edge) return O::Fail({FieldRefusal::Why::EmptyWindow, std::string("the run has no ")+(vbm?"occupied":"empty")+" level in this spin channel"});
        eWindow=std::make_pair(*edge-mergeTol, *edge+mergeTol);
        std::ostringstream d; d<<(vbm?"VBM":"CBM")<<" = "<<*edge<<" Ha: the band density of the levels within "<<mergeTol<<" Ha of it";
        policy::Report("CrystalBandEdge", d.str(), policy::Verdict::Choose,
                       std::string("a crystal's ")+(vbm?"HOMO":"LUMO")+" is its band-edge state (user 2026-12-09), with its degenerate set and its "
                       "star; the width is scf.MergeTol, the width the occupations share a level over");
    }
    else if (window.kind==K::Energies) eWindow=std::make_pair(window.lo, window.hi);
    else nWindow=std::make_pair(long(std::llround(window.lo)), long(std::llround(window.hi)));

    std::vector<rvec_t> weights(blocks.size());
    for (size_t b=0;b<blocks.size();b++) {weights[b].resize(blocks[b].size()); weights[b]=0.0;}
    size_t picked=0;
    if (nWindow)
    {
        // Band indices count up from 0 at EACH k and spin, across that k's symmetry blocks (the irreps split a k; a band does not care).
        struct At { size_t b, i; };
        std::vector<At> all;
        for (size_t b=0;b<blocks.size();b++) for (size_t i=0;i<blocks[b].size();i++) all.push_back({b, i});
        std::stable_sort(all.begin(), all.end(), [&](const At& x, const At& y){ return blocks[x.b][x.i].e<blocks[y.b][y.i].e; });
        std::vector<std::pair<LevelRef, long>> seen;   // one (k, spin) each, with the next band index there
        for (const At& a : all)
        {
            const LevelRef& r=blocks[a.b][a.i];
            auto it=std::find_if(seen.begin(), seen.end(), [&](const auto& x){ return x.first.s==r.s && SameK(x.first.k, r.k); });
            if (it==seen.end()) {seen.push_back({r, 0}); it=seen.end()-1;}
            const long n=it->second++;
            if (n>=nWindow->first && n<=nWindow->second) {weights[a.b][a.i]=r.g; picked++;}
        }
    }
    else
        for (size_t b=0;b<blocks.size();b++) for (size_t i=0;i<blocks[b].size();i++)
            if (blocks[b][i].e>=eWindow->first && blocks[b][i].e<=eWindow->second) {weights[b][i]=blocks[b][i].g; picked++;}
    if (picked==0)
    {
        std::ostringstream why;
        if (nWindow) why<<"no level in bands "<<nWindow->first<<".."<<nWindow->second;
        else         why<<"no level between "<<eWindow->first<<" and "<<eWindow->second<<" Ha";
        return O::Fail({FieldRefusal::Why::EmptyWindow, why.str()});
    }
    return O::Ok(std::move(weights));
}

std::unique_ptr<ScalarFunction<double>> MakeChannelField(std::unique_ptr<const ScalarFunction<double>> density, const ScalarFunction<double>* up,
                                                         const ScalarFunction<double>* down, SpinChannel channel)
{
    if ((up==nullptr)!=(down==nullptr)) throw std::logic_error("BandFields::MakeChannelField: one spin channel without the other");
    const ScalarFunction<double>* total=density.get();
    std::vector<ChannelField::Term> terms;
    switch (channel)
    {
    case SpinChannel::Total:  terms={{total, 1.0}}; break;
    case SpinChannel::Up:     terms= up   ? std::vector<ChannelField::Term>{{up,   1.0}} : std::vector<ChannelField::Term>{{total, 0.5}}; break;
    case SpinChannel::Down:   terms= down ? std::vector<ChannelField::Term>{{down, 1.0}} : std::vector<ChannelField::Term>{{total, 0.5}}; break;
    case SpinChannel::Moment: if (up && down) terms={{up, 1.0}, {down, -1.0}}; break;   // unpolarized: the zero field (no terms)
    }
    return std::make_unique<ChannelField>(std::move(density), std::move(terms));
}

std::unique_ptr<ScalarFunction<double>> MakeModulus2(std::vector<const ScalarFunction<double>*> real, std::vector<const ScalarFunction<dcmplx>*> cplx)
{
    return std::make_unique<Modulus2Field>(std::move(real), std::move(cplx));
}

std::unique_ptr<ScalarFunction<double>> MakeSigned(const ScalarFunction<double>& psi) {return std::make_unique<RealOrbitalField>(psi);}

Outcome<std::unique_ptr<ScalarFunction<double>>, FieldRefusal> MakeSigned(const ScalarFunction<dcmplx>& psi, const rvec3vec_t& probe,
                                                                          const std::string& label, const rvec3_t& k)
{
    using O=Outcome<std::unique_ptr<ScalarFunction<double>>, FieldRefusal>;
    // a real ψ times e^{iθ} has Σψ² = e^{2iθ}Σ|ψ|², so θ = ½ arg Σψ²; then the imaginary rest of e^{-iθ}ψ must be roundoff
    const vec_t<dcmplx> v=psi(probe);
    dcmplx s2(0.0); double vmax=0.0;
    for (size_t q=0;q<v.size();q++) {s2+=v[q]*v[q]; vmax=std::max(vmax, std::abs(v[q]));}
    const dcmplx unphase=std::polar(1.0, -0.5*std::arg(s2));
    double imax=0.0;
    for (size_t q=0;q<v.size();q++) imax=std::max(imax, std::abs((unphase*v[q]).imag()));
    constexpr double kRealRest=1e-6;   // relative to max|ψ|: a real-made ψ leaves roundoff (~1e-12); a mixed degenerate pair leaves O(1)
    if (!(vmax>0.0) || imax>kRealRest*vmax)
    {
        std::ostringstream why;
        why<<"level "<<label<<" at k = "<<KText(k)<<" is not real up to one phase (|Im|/max|ψ| = "<<imax/std::max(vmax, 1e-300)
           <<"): its degenerate partners mix into a complex combination";
        policy::Report("CrystalSignedOrbital", "refused", policy::Verdict::Refuse, why.str()+" -- To fix this, please pick |ψ|²");
        return O::Fail({FieldRefusal::Why::NotReal, why.str()+".  -- To fix this, please pick |ψ|², which sums the degenerate set."});
    }
    return O::Ok(std::make_unique<UnphasedField>(psi, unphase));
}

FieldRefusal SignedNotTimeReversalInvariant(const std::string& label, const rvec3_t& k)
{
    const std::string why="level "+label+" is at k = "+KText(k)+", not Γ or a time-reversal-invariant k, so ψ is complex with an "
                          "arbitrary phase and no signed picture of it is a fact";
    policy::Report("CrystalSignedOrbital", "refused", policy::Verdict::Refuse, why+" -- To fix this, please pick |ψ|² or the band density");
    return {FieldRefusal::Why::NotReal, why+".  -- To fix this, please pick |ψ|² or the band density."};
}

} // namespace qchem::BandFields
