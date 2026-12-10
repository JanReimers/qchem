// File: Calculation/Imp/StateView.C  A saved state, drawn: the levels, the orbitals and m(r) from the saved blocks.
module qchem.StateView;
import std.compat;
import qchem.Types;
import qchem.Reporting;
import qchem.Symmetry.Orbital;          // Orbital_QNs: a level's label, spelled as the live orbital spells it
import qchem.BasisSet.Orbital_1E_IBS;   // a real block's functions at a point
import qchem.BasisSet.IrrepBasisSet;    // Evaluatable_IBS<dcmplx>: a complex block's functions at a point

namespace qchem
{
namespace
{
//! m(r) = rho_up(r) - rho_down(r), over two channel VIEWS the view's density owns.
struct ChannelDifference : public virtual DifferentiableFunction<double>
{
    ChannelDifference(const DifferentiableFunction<double>* up, const DifferentiableFunction<double>* down) : itsUp(up), itsDown(down) {}
    double  operator()(const rvec3_t& r) const override {return (*itsUp)(r)-(*itsDown)(r);}
    rvec3_t Gradient  (const rvec3_t& r) const override {return itsUp->Gradient(r)-itsDown->Gradient(r);}
    const DifferentiableFunction<double>* itsUp;
    const DifferentiableFunction<double>* itsDown;
};
//! One saved orbital of a REAL block: \f$\psi(r)=\sum_\mu c_\mu\chi_\mu(r)\f$ on the block's own functions.
struct SavedRealOrbital : public virtual DifferentiableFunction<double>
{
    SavedRealOrbital(const BasisSet::Orbital_1E_IBS<double>* bs, rvec_t c) : itsBS(bs), itsC(std::move(c)) {}
    double operator()(const rvec3_t& r) const override
    {
        const vec_t<double> chi=(*itsBS)(r);
        double psi=0.0;
        for (size_t a=0;a<itsC.size();a++) psi+=itsC[a]*chi[a];
        return psi;
    }
    rvec3_t Gradient(const rvec3_t& r) const override
    {
        const vec3vec_t<double> g=itsBS->Gradient(r);
        rvec3_t out(0.0, 0.0, 0.0);
        for (size_t a=0;a<itsC.size();a++) out+=itsC[a]*g[a];
        return out;
    }
    const BasisSet::Orbital_1E_IBS<double>* itsBS;
    rvec_t itsC;
};
//! One saved orbital of a COMPLEX (Bloch) block: \f$\psi(r)=\sum_\mu c_\mu\chi^k_\mu(r)\f$ on the block's own functions.
struct SavedComplexOrbital : public virtual ScalarFunction<dcmplx>
{
    SavedComplexOrbital(const BasisSet::Evaluatable_IBS<dcmplx>* bs, vec_t<dcmplx> c) : itsBS(bs), itsC(std::move(c)) {}
    dcmplx operator()(const rvec3_t& r) const override
    {
        const vec_t<dcmplx> chi=(*itsBS)(r);
        dcmplx psi(0.0);
        for (size_t a=0;a<itsC.size();a++) psi+=itsC[a]*chi[a];
        return psi;
    }
    vec3_t<dcmplx> Gradient(const rvec3_t& r) const override
    {
        const vec3vec_t<dcmplx> g=itsBS->Gradient(r);
        vec3_t<dcmplx> out(dcmplx(0.0), dcmplx(0.0), dcmplx(0.0));
        for (size_t a=0;a<itsC.size();a++) out+=itsC[a]*g[a];
        return out;
    }
    const BasisSet::Evaluatable_IBS<dcmplx>* itsBS;
    vec_t<dcmplx> itsC;
};
} //anonymous namespace

struct StateView::Imp
{
    // Declaration order IS the lifetime order: the owner (the basis) outlives every field built over it, and rho outlives m's views.
    std::unique_ptr<const Calculation>               owner;
    SavedState                                       saved;
    RestartSummary                                   judged;
    std::vector<StateBlock>                          blocks;
    std::unique_ptr<const ScalarFunction<double>>    rho, m;
    std::vector<Calculation::Level>                  levels;
    //! Level i's orbital, or null with the reason in \c whyNot[i] (a complex block).
    std::vector<std::unique_ptr<const ScalarFunction<double>>> orbitals;
    std::vector<std::string>                         whyNot;
    //! Level i's COMPLEX orbital (a Bloch block's), else null; and where level i sits: its block and its column there.
    std::vector<std::unique_ptr<const ScalarFunction<dcmplx>>> blochOrbitals;
    std::vector<std::pair<size_t,size_t>>            at;
    std::optional<CrystalParts>                      crystal;   //!< a solid's factory's; empty for a molecule or an atom
};

StateView::StateView(std::unique_ptr<const Calculation> owner, SavedState saved, RestartSummary judged, std::vector<StateBlock> blocks,
                     std::unique_ptr<const sf_t> rho, const df_t* up, const df_t* down, std::optional<CrystalParts> crystal)
    : itsImp(std::make_unique<Imp>())
{
    if (!owner || !rho) throw std::logic_error("StateView: a view needs the facade that owns its basis and the density it draws");
    if ((up==nullptr)!=(down==nullptr)) throw std::logic_error("StateView: one spin channel without the other");
    if (blocks.size()!=saved.blocks.size())
        throw std::logic_error("StateView: "+std::to_string(blocks.size())+" basis blocks for "+std::to_string(saved.blocks.size())
                               +" saved blocks -- the facade's judgement should have refused");
    Imp& I=*itsImp;
    I.owner =std::move(owner);
    I.saved =std::move(saved);
    I.judged=std::move(judged);
    I.blocks=std::move(blocks);
    I.rho   =std::move(rho);
    I.crystal=std::move(crystal);
    if (up) I.m=std::make_unique<ChannelDifference>(up, down);
    else    I.m=std::make_unique<ZeroField>();   // m of an unpolarized state: a field, not an absence (qchem.Calculation's)

    // THE LEVELS, built exactly as Calculation::WalkLevels builds the live list: block by block in the saved (canonical) order, each
    // block's orbitals in their saved order (WriteOrbitals walked the live block's Iterate()), then ONE stable sort on e.  The label
    // is the live orbital's: Orbital_QNs(principal offset + its 1-based index, the block's irrep), streamed.
    struct Entry
    {
        Calculation::Level                             level;
        std::unique_ptr<const ScalarFunction<double>>  phi;
        std::string                                    whyNot;
        std::unique_ptr<const ScalarFunction<dcmplx>>  bloch;
        std::pair<size_t,size_t>                       at;
    };
    std::vector<Entry> entries;
    bool any=false;
    for (size_t b=0;b<I.blocks.size();b++)
    {
        const StateBlock& blk=I.blocks[b];
        const SavedBlock& sb =I.saved.blocks[b];
        if (sb.C.columns()==0) continue;   // a state that saved no orbitals: no levels from this block
        any=true;
        if (sb.C.rows()!=blk.n())
            throw std::logic_error("StateView: block "+std::to_string(b)+"'s saved orbitals have "+std::to_string(sb.C.rows())
                                   +" coefficients on a "+std::to_string(blk.n())+"-function block");
        rvec3_t k(0,0,0);
        if (auto it=blk.extras.find("k"); it!=blk.extras.end() && it->second.size()==3) k=rvec3_t(it->second[0], it->second[1], it->second[2]);
        const size_t offset=blk.irrep.sym ? blk.irrep.sym->GetPrincipleOffset() : 0;
        for (size_t i=0;i<sb.C.columns();i++)
        {
            std::ostringstream label;
            label<<Orbital_QNs(offset+i+1, blk.irrep);
            Entry e{.level={.e=sb.eps[i], .occupation=sb.f[i], .spin=blk.irrep.ms, .k=k, .weight=blk.weight, .label=label.str()}, .at={b, i}};
            if (blk.real)
            {
                rvec_t c(sb.C.rows());
                for (size_t a=0;a<c.size();a++) c[a]=sb.C(a,i).real();
                e.phi=std::make_unique<SavedRealOrbital>(blk.real, std::move(c));
            }
            else
            {
                e.whyNot="level "+e.level.label+" is a complex Bloch orbital: a crystal draws its |ψ|² or, at Γ and the TRIMs, its signed "
                         "part (MakeLevelField)";
                if (const auto* ev=dynamic_cast<const BasisSet::Evaluatable_IBS<dcmplx>*>(blk.cplx))   // abstract -> abstract: its functions at a point
                {
                    vec_t<dcmplx> c(sb.C.rows());
                    for (size_t a=0;a<c.size();a++) c[a]=sb.C(a,i);
                    e.bloch=std::make_unique<SavedComplexOrbital>(ev, std::move(c));
                }
            }
            entries.push_back(std::move(e));
        }
    }
    std::stable_sort(entries.begin(), entries.end(), [](const Entry& a, const Entry& b){ return a.level.e < b.level.e; });
    for (Entry& e : entries)
    {
        I.levels.push_back(std::move(e.level));
        I.orbitals.push_back(std::move(e.phi));
        I.whyNot.push_back(std::move(e.whyNot));
        I.blochOrbitals.push_back(std::move(e.bloch));
        I.at.push_back(e.at);
    }

    // THE VIEW REPORTS ITSELF one level in, under the scope its caller opened (report::Section "view").
    namespace rpt = qchem::report;
    const StateSummary& s=I.saved.summary;
    rpt::Set("state",      I.saved.path);
    rpt::Set("savedBy",    s.label);
    rpt::Set("converged",  s.converged);
    rpt::Set("iterations", (long)s.iterations);
    rpt::Set("energy",     s.energy);
    rpt::Set("exact",      I.judged.exact);
    rpt::Set("warm",       I.judged.warm);
    rpt::Set("electrons",  I.judged.electrons);
    rpt::Set("levels",     (long)I.levels.size());
    if (!any) rpt::Set("orbitals", "none saved (a solid 1.x state): the density and the spin density draw, no level does");
}

StateView::~StateView() = default;

const StateView::sf_t& StateView::Density()     const {return *itsImp->rho;}
const StateView::sf_t& StateView::SpinDensity() const {return *itsImp->m;}
const std::vector<Calculation::Level>& StateView::GetLevels() const {return itsImp->levels;}
const StateSummary&   StateView::Summary()   const {return itsImp->saved.summary;}
const RestartSummary& StateView::Judgement() const {return itsImp->judged;}

Outcome<const StateView::sf_t*, RestartRefusal> StateView::Orbital(size_t i) const
{
    using O=Outcome<const sf_t*, RestartRefusal>;
    const Imp& I=*itsImp;
    if (I.levels.empty())
        return O::Fail({RestartRefusal::Why::Format, "'"+I.saved.path+"' saved no orbitals (a solid 1.x state): only the density draws"});
    if (i>=I.levels.size())
        return O::Fail({RestartRefusal::Why::Mismatch, "level "+std::to_string(i)+" asked of a state with "+std::to_string(I.levels.size())+" levels"});
    if (!I.orbitals[i]) return O::Fail({RestartRefusal::Why::Realness, I.whyNot[i]});
    return O::Ok(I.orbitals[i].get());
}

//---------------------------------------------------------------------------------------------------
//  A CRYSTAL'S LEVEL AND BAND FIELDS (qchem.BandFields' choices, from the saved C, eps, f)
//---------------------------------------------------------------------------------------------------
Outcome<std::unique_ptr<StateView::sf_t>, BandFields::FieldRefusal> StateView::MakeLevelField(size_t i, BandFields::LevelField what) const
{
    using O=Outcome<std::unique_ptr<sf_t>, BandFields::FieldRefusal>;
    using R=BandFields::FieldRefusal;
    const Imp& I=*itsImp;
    if (I.levels.empty()) return O::Fail({R::Why::NoState, "'"+I.saved.path+"' saved no orbitals (a solid 1.x state): only the density draws"});
    if (i>=I.levels.size())
        return O::Fail({R::Why::OutOfRange, "level "+std::to_string(i)+" asked of a state with "+std::to_string(I.levels.size())+" levels"});
    const Calculation::Level& me=I.levels[i];
    if (!I.orbitals[i] && !I.blochOrbitals[i]) return O::Fail({R::Why::NoState, I.whyNot[i]});
    if (what==BandFields::LevelField::Signed)
    {
        if (!BandFields::IsTimeReversalInvariant(me.k)) return O::Fail(BandFields::SignedNotTimeReversalInvariant(me.label, me.k));
        if (I.orbitals[i]) return O::Ok(BandFields::MakeSigned(*I.orbitals[i]));
        if (!I.crystal) return O::Fail({R::Why::NoState, "a complex orbital's phase is found on its cell, and this view has no cell"});
        return BandFields::MakeSigned(*I.blochOrbitals[i], I.crystal->probe, me.label, me.k);
    }
    std::vector<BandFields::LevelRef> refs;
    for (const auto& l : I.levels) refs.push_back({.e=l.e, .f=l.occupation, .g=0.0, .k=l.k, .s=l.spin});
    std::vector<const ScalarFunction<double>*> rs;
    std::vector<const ScalarFunction<dcmplx>*> cs;
    for (size_t j : BandFields::DegenerateSet(refs, i, I.crystal ? I.crystal->mergeTol : 1e-4, me.label))
    {
        if      (I.orbitals[j])      rs.push_back(I.orbitals[j].get());
        else if (I.blochOrbitals[j]) cs.push_back(I.blochOrbitals[j].get());
        else return O::Fail({R::Why::NoState, I.whyNot[j]});
    }
    return O::Ok(BandFields::MakeModulus2(std::move(rs), std::move(cs)));
}

Outcome<std::unique_ptr<StateView::sf_t>, BandFields::FieldRefusal> StateView::MakeBandDensity(const BandFields::BandWindow& window,
                                                                                               BandFields::SpinChannel channel) const
{
    using O=Outcome<std::unique_ptr<sf_t>, BandFields::FieldRefusal>;
    using R=BandFields::FieldRefusal;
    const Imp& I=*itsImp;
    if (!I.crystal) return O::Fail({R::Why::NoState, "a band density is a crystal's; a molecule's or an atom's view draws its levels one by one"});
    if (I.levels.empty()) return O::Fail({R::Why::NoState, "'"+I.saved.path+"' saved no orbitals (a solid 1.x state): only the density draws"});
    // The saved levels block by block, in each block's own column order, with their capacity: 2 for an unpolarized block, 1 for a spin's.
    std::vector<std::vector<BandFields::LevelRef>> levels(I.saved.blocks.size());
    bool polarized=false;
    for (size_t b=0;b<I.saved.blocks.size();b++)
    {
        const SavedBlock& sb=I.saved.blocks[b];
        const Spin s=I.blocks[b].irrep.ms;
        polarized = polarized || s!=Spin::None;
        rvec3_t k(0,0,0);
        if (auto it=sb.extras.find("k"); it!=sb.extras.end() && it->second.size()==3) k=rvec3_t(it->second[0], it->second[1], it->second[2]);
        for (size_t i=0;i<sb.C.columns();i++) levels[b].push_back({.e=sb.eps[i], .f=sb.f[i], .g=(s==Spin::None ? 2.0 : 1.0), .k=k, .s=s});
    }
    auto weights=BandFields::WindowWeights(levels, window, channel, polarized, I.crystal->mergeTol);
    if (!weights) return O::Fail(weights.Error());
    // Each block's band D = Σ_i w_i c_i c_i^† in the D slot of a copy of the saved state, rebuilt as rho was (the factory's restore).
    SavedState band=I.saved;
    for (size_t b=0;b<band.blocks.size();b++)
    {
        SavedBlock& sb=band.blocks[b];
        const size_t n=sb.C.rows();
        mat_t<dcmplx> D(n,n);
        for (size_t a=0;a<n;a++) for (size_t c=0;c<n;c++) D(a,c)=dcmplx(0.0);
        for (size_t i=0;i<sb.C.columns();i++)
        {
            const double w=(*weights)[b][i];
            if (w==0.0) continue;
            for (size_t a=0;a<n;a++) for (size_t c=0;c<n;c++) D(a,c)+=w*sb.C(a,i)*std::conj(sb.C(c,i));
        }
        sb.D=std::move(D);
    }
    CrystalParts::Restored r=I.crystal->restore(band);
    return O::Ok(BandFields::MakeChannelField(std::move(r.rho), r.up, r.down, channel));
}

} // namespace qchem
