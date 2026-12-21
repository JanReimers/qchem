// File: Hamiltonian/Imp/Difference.C  The term-by-term difference of two Hamiltonian samples: pairing, the readings, ΔH − ΔH.
module qchem.Hamiltonian.Difference;
import qchem.Blaze;
import qchem.NanMax;   // every max below keeps a NaN (D-NAN-SWALLOW-PROD): a dropped NaN would read as "identical"

namespace qchem::Hamiltonian
{

//! WHICH SAMPLE a TermValues is, so ΔH − ΔH can check that both share their first operand.  A process-wide ATOMIC MONOTONIC ID COUNTER
//! (one of CLAUDE.md's accepted mutable statics): it holds only the next serial, never state a run reads back; per-process is right
//! because a serial only has to differ between samples alive at once; relaxed fetch_add makes it thread-safe.
static std::uint64_t NextSampleSerial()
{
    static std::atomic<std::uint64_t> next{1};
    return next.fetch_add(1, std::memory_order_relaxed);
}

template <class T> TermValues<T>::TermValues(std::vector<Channel> channels, std::vector<Term> terms)
    : itsChannels(std::move(channels)), itsTerms(std::move(terms)), itsSerial(NextSampleSerial())
{
    for (const Term& t : itsTerms)
    {
        if (t.roles.IsEmpty()) throw std::logic_error("TermValues: term '"+t.label+"' plays no TermRole");
        if (t.blocks.size()!=itsChannels.size())
            throw std::logic_error("TermValues: term '"+t.label+"' has "+std::to_string(t.blocks.size())+" blocks for "
                                   +std::to_string(itsChannels.size())+" channels");
    }
}

namespace
{
std::string SpinName(const Spin& s) {return s==Spin::Up ? "up" : s==Spin::Down ? "down" : "none";}

//! The pairing of \a a's terms with \a b's BY ROLE: the k-th term playing a role set on one side with the k-th playing the same set on the
//! other.  pair[i] = b's index for a's term i.  Unpaired terms on either side are named in \a why (empty = every term paired).
template <class Term> std::vector<std::size_t> PairByRole(const std::vector<Term>& a, const std::vector<Term>& b, std::string& why)
{
    std::vector<std::size_t> pair(a.size(), b.size());
    std::vector<bool> taken(b.size(), false);
    for (std::size_t i=0;i<a.size();i++)
        for (std::size_t j=0;j<b.size();j++)
            if (!taken[j] && b[j].roles==a[i].roles) { pair[i]=j; taken[j]=true; break; }
    for (std::size_t i=0;i<a.size();i++)
        if (pair[i]==b.size()) why+="  first operand's term "+std::to_string(i)+" "+ToString(a[i].roles)+" '"+a[i].label+"' has no partner\n";
    for (std::size_t j=0;j<b.size();j++)
        if (!taken[j]) why+="  second operand's term "+std::to_string(j)+" "+ToString(b[j].roles)+" '"+b[j].label+"' has no partner\n";
    return pair;
}

template <class Channel, class Term> std::string ChannelMismatch(const std::vector<Channel>& ca, const std::vector<Channel>& cb,
                                                                 const std::vector<Term>& ta, const std::vector<Term>& tb)
{
    if (ca.size()!=cb.size()) return "  "+std::to_string(ca.size())+" channels against "+std::to_string(cb.size())+"\n";
    for (std::size_t c=0;c<ca.size();c++)
    {
        if (!(ca[c].spin==cb[c].spin) || ca[c].block!=cb[c].block)
            return "  channel "+std::to_string(c)+" is (spin "+SpinName(ca[c].spin)+", block "+std::to_string(ca[c].block)+") against (spin "
                   +SpinName(cb[c].spin)+", block "+std::to_string(cb[c].block)+")\n";
        const std::size_t na = ta.empty() ? 0 : ta[0].blocks[c].rows(), nb = tb.empty() ? 0 : tb[0].blocks[c].rows();
        if (!ta.empty() && !tb.empty() && na!=nb)
            return "  channel "+std::to_string(c)+" (spin "+SpinName(ca[c].spin)+", block "+std::to_string(ca[c].block)+") has "
                   +std::to_string(na)+" functions against "+std::to_string(nb)+": not one index space\n";
    }
    return {};
}
} //namespace

template <class T> Outcome<ΔH<T>,ΔHRefusal> operator-(const TermValues<T>& a, const TermValues<T>& b)
{
    using R=Outcome<ΔH<T>,ΔHRefusal>;
    std::string why=ChannelMismatch(a.itsChannels, b.itsChannels, a.itsTerms, b.itsTerms);
    const std::vector<std::size_t> pair=PairByRole(a.itsTerms, b.itsTerms, why);
    if (!why.empty()) return R::Fail({"ΔH: the two Hamiltonians do not pair term for term:\n"+why});
    std::vector<typename ΔH<T>::Term> terms;
    for (std::size_t i=0;i<a.itsTerms.size();i++)
    {
        const auto& ta=a.itsTerms[i];
        const auto& tb=b.itsTerms[pair[i]];
        typename ΔH<T>::Term d{ta.roles, ta.label, ta.entries, ta.E-tb.E, ta.E};
        if (ta.E!=tb.E) d.scaleE=NanMax(std::fabs(ta.E), std::fabs(tb.E));
        for (std::size_t c=0;c<a.itsChannels.size();c++)
        {
            const hmat_t<T>& x=ta.blocks[c];
            const hmat_t<T>& y=tb.blocks[c];
            if (x.rows()!=y.rows())
                return R::Fail({"ΔH: term "+ToString(ta.roles)+" '"+ta.label+"' has a "+std::to_string(x.rows())+" block on channel "
                                +std::to_string(c)+" against "+std::to_string(y.rows())});
            for (std::size_t i=0;i<x.rows();i++) for (std::size_t j=i;j<x.columns();j++)
                if (x(i,j)!=y(i,j)) d.scaleH=NanMax(d.scaleH, NanMax(std::abs(x(i,j)), std::abs(y(i,j))));
            d.blocks.push_back(hmat_t<T>(x-y));
        }
        terms.push_back(std::move(d));
    }
    return R::Ok(ΔH<T>(a.itsChannels, std::move(terms), a.itsSerial, b.itsSerial));
}

template <class T> Outcome<ΔH<T>,ΔHRefusal> operator-(const ΔH<T>& a, const ΔH<T>& b)
{
    using R=Outcome<ΔH<T>,ΔHRefusal>;
    if (a.itsFirst!=b.itsFirst)
        return R::Fail({"ΔH − ΔH: the two differences do not share their first operand ((A − B) − (A − C) = C − B needs one A)"});
    std::string why=ChannelMismatch(a.itsChannels, b.itsChannels, a.itsTerms, b.itsTerms);
    if (a.itsTerms.size()!=b.itsTerms.size()) why+="  "+std::to_string(a.itsTerms.size())+" terms against "+std::to_string(b.itsTerms.size())+"\n";
    else for (std::size_t t=0;t<a.itsTerms.size();t++)
        if (!(a.itsTerms[t].roles==b.itsTerms[t].roles))
            why+="  term "+std::to_string(t)+" is "+ToString(a.itsTerms[t].roles)+" against "+ToString(b.itsTerms[t].roles)+"\n";
    if (!why.empty()) return R::Fail({"ΔH − ΔH: the two differences hold other terms (one first operand, so they must match):\n"+why});
    std::vector<typename ΔH<T>::Term> terms;
    for (std::size_t t=0;t<a.itsTerms.size();t++)
    {
        const auto& ta=a.itsTerms[t];   // A − B
        const auto& tb=b.itsTerms[t];   // A − C
        typename ΔH<T>::Term d{ta.roles, ta.label, ta.entries, ta.ΔE-tb.ΔE, tb.E-tb.ΔE,   // C − B; E_C = E_A − (E_A − E_C)
                               NanMax(ta.scaleE, tb.scaleE), NanMax(ta.scaleH, tb.scaleH), {}};   // upper bounds (TermMaxAbs::scale)
        for (std::size_t c=0;c<a.itsChannels.size();c++) d.blocks.push_back(hmat_t<T>(ta.blocks[c]-tb.blocks[c]));   // (A−B)−(A−C)
        terms.push_back(std::move(d));
    }
    return R::Ok(ΔH<T>(a.itsChannels, std::move(terms), b.itsSecond, a.itsSecond));
}

template <class T> std::vector<typename ΔH<T>::TermΔE> ΔH<T>::MakeΔE() const
{
    std::vector<TermΔE> out;
    for (const Term& t : itsTerms) out.push_back({t.roles, t.label, t.entries, t.ΔE, t.E, t.scaleE});
    return out;
}
template <class T> double ΔH<T>::MakeTotalΔE() const
{
    double s=0.0;
    for (const Term& t : itsTerms) s+=t.ΔE;
    return s;
}
template <class T> std::vector<typename ΔH<T>::TermMaxAbs> ΔH<T>::MakeMaxAbs() const
{
    std::vector<TermMaxAbs> out;
    for (const Term& t : itsTerms)
    {
        TermMaxAbs m{t.roles, t.label};
        m.scale=t.scaleH;
        bool nan=false;   // a NaN element wins and stays: a max that drops a NaN hides a broken term (CleanCode D-NAN-SWALLOW-GATE)
        for (std::size_t c=0;c<itsChannels.size() && !nan;c++)
        {
            const hmat_t<T>& d=t.blocks[c];
            for (std::size_t i=0;i<d.rows() && !nan;i++) for (std::size_t j=i;j<d.columns() && !nan;j++)
            {
                const double x=std::abs(d(i,j));
                nan=std::isnan(x);
                if (nan || x>m.maxAbs) { m.maxAbs=x; m.spin=itsChannels[c].spin; m.block=itsChannels[c].block; m.i=i; m.j=j; }
            }
        }
        out.push_back(m);
    }
    return out;
}
template <class T> typename ΔH<T>::Fold ΔH<T>::MakeFold(const std::vector<ChannelContext>& ctx) const
{
    if (ctx.size()!=itsChannels.size())
        throw std::logic_error("ΔH::MakeFold: "+std::to_string(ctx.size())+" channel contexts for "+std::to_string(itsChannels.size())+" channels");
    // [X, D'] in the frame, Frobenius: the SCF's own [F,D] measure (OrbitalGradient) applied to a difference.
    auto commutator=[](const hmat_t<T>& X, const hmat_t<T>& Dp)
    {
        const mat_t<T> G(X*Dp-Dp*X);
        double f2=0.0;
        for (std::size_t i=0;i<G.rows();i++) for (std::size_t j=0;j<G.columns();j++) f2+=std::norm(G(i,j));
        return std::sqrt(f2);
    };
    Fold F;
    for (const Term& t : itsTerms) F.terms.push_back({t.roles, t.label, t.entries, t.ΔE, t.E});
    for (std::size_t c=0;c<itsChannels.size();c++)
    {
        const ChannelContext& x=ctx[c];
        if (!x.frame) throw std::logic_error("ΔH::MakeFold: channel "+std::to_string(c)+" has no frame");
        const std::string where="block "+std::to_string(itsChannels[c].block)+" ("+SpinName(itsChannels[c].spin)+")";
        std::optional<hmat_t<T>> sum;   // ΣΔH' over the terms, in the frame
        for (std::size_t t=0;t<itsTerms.size();t++)
        {
            const hmat_t<T>& d=itsTerms[t].blocks[c];
            const std::size_t n=d.rows();
            if (x.D.rows()!=n || x.D.columns()!=n)
                throw std::logic_error("ΔH::MakeFold: "+where+"'s D is "+std::to_string(x.D.rows())+" for a "+std::to_string(n)+" block");
            TermFold& T_=F.terms[t];
            double tr=0.0, largest=0.0;
            for (std::size_t i=0;i<n;i++) for (std::size_t j=0;j<n;j++) tr+=std::real(x.D(i,j)*d(j,i));
            T_.trDdH.push_back(x.weight*tr);
            T_.fdΔByChannel.push_back(0.0);
            for (std::size_t i=0;i<n;i++) for (std::size_t j=i;j<n;j++)
            {
                const double a=std::abs(d(i,j));
                if (std::isnan(a))
                    throw std::runtime_error("ΔH::MakeFold: term '"+T_.label+"' has a NaN ΔH element in "+where
                                             +" -- the term went NaN on one side; no grid raise can answer it");
                largest=std::max(largest, a);
                if (a>T_.maxAbs) { T_.maxAbs=a; T_.spin=itsChannels[c].spin; T_.block=itsChannels[c].block; T_.i=i; T_.j=j; T_.absD=std::abs(x.D(i,j)); }
            }
            if (largest==0.0) continue;   // a term the two sides agree on exactly
            const hmat_t<T> X=x.frame->Transform(d);
            double f2=0.0;
            for (std::size_t i=0;i<X.rows();i++) for (std::size_t j=0;j<X.columns();j++) f2+=std::norm(X(i,j));
            T_.sNorm=NanMax(T_.sNorm, std::sqrt(f2));
            if (x.Dframe)
            {
                const double fd=commutator(X, *x.Dframe);
                T_.fdΔ=NanMax(T_.fdΔ, fd);
                T_.fdΔByChannel.back()=fd;
                if (sum) *sum+=X; else sum=X;
            }
        }
        const double fdSum = sum ? commutator(*sum, *x.Dframe) : 0.0;
        F.fdTotal=NanMax(F.fdTotal, fdSum);
        F.fdTotalByChannel.push_back(fdSum);
    }
    return F;
}

template <class T> std::vector<typename ΔH<T>::ChannelAlong> ΔH<T>::MakeAlong(const std::vector<mat_t<T>>& directions) const
{
    if (directions.size()!=itsChannels.size())
        throw std::logic_error("ΔH::MakeAlong: "+std::to_string(directions.size())+" direction sets for "+std::to_string(itsChannels.size())+" channels");
    std::vector<ChannelAlong> out(itsChannels.size());
    for (std::size_t c=0;c<itsChannels.size();c++)
    {
        const mat_t<T>& U=directions[c];
        if (U.columns()==0 || itsTerms.empty()) continue;
        const std::size_t n=itsTerms[0].blocks[c].rows();
        if (U.rows()!=n)
            throw std::logic_error("ΔH::MakeAlong: channel "+std::to_string(c)+"'s directions have "+std::to_string(U.rows())+" components for a "
                                   +std::to_string(n)+" block");
        hmat_t<T> total(n);
        for (std::size_t i=0;i<n;i++) for (std::size_t j=i;j<n;j++) total(i,j)=T(0.0);
        for (const Term& t : itsTerms) total+=t.blocks[c];
        {
            hmat_t<T> h=total; rvec_t e; mat_t<T> V;
            blazem::eigen(h, e, V);
            for (std::size_t i=0;i<e.size();i++) out[c].spectralNorm=NanMax(out[c].spectralNorm, std::fabs(e[i]));
        }
        for (std::size_t k=0;k<U.columns();k++)
        {
            std::vector<double> row;
            for (const Term& t : itsTerms)
            {
                const hmat_t<T>& d=t.blocks[c];
                T q(0.0);
                for (std::size_t i=0;i<n;i++) { T r(0.0); for (std::size_t j=0;j<n;j++) r+=d(i,j)*U(j,k); q+=blazem::conjs(U(i,k))*r; }
                row.push_back(std::real(q));
            }
            out[c].byTerm.push_back(std::move(row));
        }
    }
    return out;
}

template <class T> ΔH<T> ΔH<T>::Restricted(TermRole r) const
{
    std::vector<Term> keep;
    for (const Term& t : itsTerms) if (t.roles.Has(r)) keep.push_back(t);
    return ΔH(itsChannels, std::move(keep), itsFirst, itsSecond);
}
template <class T> ΔH<T> ΔH<T>::Without(TermRole r) const
{
    std::vector<Term> keep;
    for (const Term& t : itsTerms) if (!t.roles.Has(r)) keep.push_back(t);
    return ΔH(itsChannels, std::move(keep), itsFirst, itsSecond);
}

TermEnergyValues::TermEnergyValues(std::vector<Term> terms) : itsTerms(std::move(terms))
{
    for (const Term& t : itsTerms)
        if (t.roles.IsEmpty()) throw std::logic_error("TermEnergyValues: term '"+t.label+"' plays no TermRole");
}

Outcome<ΔE,ΔHRefusal> operator-(const TermEnergyValues& a, const TermEnergyValues& b)
{
    using R=Outcome<ΔE,ΔHRefusal>;
    std::string why;
    const std::vector<std::size_t> pair=PairByRole(a.itsTerms, b.itsTerms, why);
    if (!why.empty()) return R::Fail({"ΔE: the two Hamiltonians do not pair term for term:\n"+why});
    std::vector<TermΔE> terms;
    for (std::size_t i=0;i<a.itsTerms.size();i++)
    {
        const auto& ta=a.itsTerms[i];
        const auto& tb=b.itsTerms[pair[i]];
        TermΔE d{ta.roles, ta.label, ta.entries, ta.E-tb.E, ta.E};
        if (ta.E!=tb.E) d.scale=NanMax(std::fabs(ta.E), std::fabs(tb.E));
        terms.push_back(std::move(d));
    }
    return R::Ok(ΔE(std::move(terms)));
}

std::vector<TermΔE> ΔE::MakeΔE() const {return itsTerms;}
double ΔE::MakeTotalΔE() const
{
    double s=0.0;
    for (const TermΔE& t : itsTerms) s+=t.ΔE;
    return s;
}
ΔE ΔE::Restricted(TermRole r) const
{
    std::vector<TermΔE> keep;
    for (const TermΔE& t : itsTerms) if (t.roles.Has(r)) keep.push_back(t);
    return ΔE(std::move(keep));
}
ΔE ΔE::Without(TermRole r) const
{
    std::vector<TermΔE> keep;
    for (const TermΔE& t : itsTerms) if (!t.roles.Has(r)) keep.push_back(t);
    return ΔE(std::move(keep));
}

template class TermValues<double>;  template class TermValues<dcmplx>;
template class ΔH<double>;          template class ΔH<dcmplx>;
template Outcome<ΔH<double>,ΔHRefusal> operator-(const TermValues<double>&, const TermValues<double>&);
template Outcome<ΔH<dcmplx>,ΔHRefusal> operator-(const TermValues<dcmplx>&, const TermValues<dcmplx>&);
template Outcome<ΔH<double>,ΔHRefusal> operator-(const ΔH<double>&, const ΔH<double>&);
template Outcome<ΔH<dcmplx>,ΔHRefusal> operator-(const ΔH<dcmplx>&, const ΔH<dcmplx>&);

} //namespace
