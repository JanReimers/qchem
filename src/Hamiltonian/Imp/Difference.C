// File: Hamiltonian/Imp/Difference.C  The term-by-term difference of two Hamiltonian samples: pairing, the readings, ΔH − ΔH.
module qchem.Hamiltonian.Difference;
import qchem.Blaze;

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
        typename ΔH<T>::Term d{ta.roles, ta.label, ta.entries, ta.E-tb.E, ta.E, {}};
        for (std::size_t c=0;c<a.itsChannels.size();c++)
        {
            if (ta.blocks[c].rows()!=tb.blocks[c].rows())
                return R::Fail({"ΔH: term "+ToString(ta.roles)+" '"+ta.label+"' has a "+std::to_string(ta.blocks[c].rows())+" block on channel "
                                +std::to_string(c)+" against "+std::to_string(tb.blocks[c].rows())});
            d.blocks.push_back(hmat_t<T>(ta.blocks[c]-tb.blocks[c]));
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
        typename ΔH<T>::Term d{ta.roles, ta.label, ta.entries, ta.ΔE-tb.ΔE, tb.E-tb.ΔE, {}};   // C − B; E_C = E_A − (E_A − E_C)
        for (std::size_t c=0;c<a.itsChannels.size();c++) d.blocks.push_back(hmat_t<T>(ta.blocks[c]-tb.blocks[c]));   // (A−B)−(A−C)
        terms.push_back(std::move(d));
    }
    return R::Ok(ΔH<T>(a.itsChannels, std::move(terms), b.itsSecond, a.itsSecond));
}

template <class T> std::vector<typename ΔH<T>::TermΔE> ΔH<T>::MakeΔE() const
{
    std::vector<TermΔE> out;
    for (const Term& t : itsTerms) out.push_back({t.roles, t.label, t.entries, t.ΔE, t.E});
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

template class TermValues<double>;  template class TermValues<dcmplx>;
template class ΔH<double>;          template class ΔH<dcmplx>;
template Outcome<ΔH<double>,ΔHRefusal> operator-(const TermValues<double>&, const TermValues<double>&);
template Outcome<ΔH<dcmplx>,ΔHRefusal> operator-(const TermValues<dcmplx>&, const TermValues<dcmplx>&);
template Outcome<ΔH<double>,ΔHRefusal> operator-(const ΔH<double>&, const ΔH<double>&);
template Outcome<ΔH<dcmplx>,ΔHRefusal> operator-(const ΔH<dcmplx>&, const ΔH<dcmplx>&);

} //namespace
