// File: Response/Imp/Reference.C  The independent-particle response R0 by sum over states.
module qchem.Response.Reference;
import std.compat;
import qchem.Blaze;

namespace qchem::Response
{

Reference::Reference(std::vector<ReferenceBlock> blocks, std::unique_ptr<OccupancyRule> rule, std::optional<double> eigenNoise, FoldedBlocks folded)
    : itsBlocks(std::move(blocks)), itsRule(std::move(rule)), itsNoise(eigenNoise), itsFolded(folded)
{
    if (!itsRule) throw std::invalid_argument("Response::Reference: no occupancy rule");
    if (itsBlocks.empty()) throw std::invalid_argument("Response::Reference: no blocks");
    for (const auto& b : itsBlocks)
    {
        if (b.e.size()!=b.f.size()) throw std::invalid_argument("Response::Reference: eigenvalue/occupation length mismatch");
        // D5: one stored block per mesh point.  A star > 1 is an IBZ representative standing for points
        // that are NOT stored, and a k+q partner may be one of them.
        if (b.irrep.sym->GetDegeneracy()!=1 && itsFolded==FoldedBlocks::Refuse)
            throw std::invalid_argument("Response::Reference: an IBZ-reduced block (k-star > 1) -- a linear response "
                "needs the FULL k-mesh stored (doc/LinearResponsePlan.md D5); run without symmetry imposition");
    }
}

Outcome<std::vector<MeshShift>,ResponseFailure> Reference::QMesh(ivec3_t Nq) const
{
    using O=Outcome<std::vector<MeshShift>,ResponseFailure>;
    auto qs=Symmetry::Lattice_3D::CommensurateShifts(*itsBlocks[0].irrep.sym, Nq);
    if (!qs) return O::Fail({ResponseFailure::Why::Incommensurate, qs.Error()});
    return O::Ok(qs.TakeValue());
}

std::vector<size_t> Reference::Partners(const SelectionRule& rule) const
{
    std::vector<size_t> out(itsBlocks.size());
    for (size_t b=0;b<itsBlocks.size();b++)
    {
        size_t n=0;
        for (size_t c=0;c<itsBlocks.size();c++)
            if (itsBlocks[c].irrep.ms==itsBlocks[b].irrep.ms &&
                rule.Couples(*itsBlocks[c].irrep.sym, *itsBlocks[b].irrep.sym)) {out[b]=c; n++;}
        if (n==1 && out[b]!=b && (itsBlocks[b].irrep.sym->GetDegeneracy()!=1 || itsBlocks[out[b]].irrep.sym->GetDegeneracy()!=1))
        {
            std::ostringstream os;
            os << "Response::Reference::Partners: block " << itsBlocks[b].irrep.Label() << " couples to " << itsBlocks[out[b]].irrep.Label()
               << ", and one of them stands for folded copies (FoldedBlocks::SelfPaired): a folded block may couple only to itself";
            throw std::logic_error(os.str());
        }
        if (n!=1)
        {
            std::ostringstream os;
            os << "Response::Reference::Partners: block " << itsBlocks[b].irrep.Label() << " has " << n
               << " stored partners under this selection rule (exactly 1 needed; for a lattice, a full, unreduced"
                  " k-mesh, D5)";
            throw std::logic_error(os.str());
        }
    }
    return out;
}

Outcome<ResponseGap,ResponseFailure> Reference::Gap(const SelectionRule& rule) const
{
    using O=Outcome<ResponseGap,ResponseFailure>;
    ResponseGap r;
    r.noise=itsNoise;
    const std::vector<size_t> p=Partners(rule);
    if (!itsRule->RequiresResolvedGap())   // a smeared weight is bounded: no gap to gate, but the PAIRING still has to make sense
    {
        // A SMEARED pair across two different RESERVOIRS is meaningless: (f_n - f_m)/(e_n - e_m) assumes one f(e), and two blocks
        // filled to different chemical potentials need not even order their occupations by energy -- the weight changes SIGN.
        // Found 2026-10-05 on SrVO3 run with per-k Fermi levels (RunOptions::globalFermi false, now perKFermiLevels true): chi0(q != 0) came out
        // POSITIVE, sign-flipped against hp.x.  (q = 0 pairs a block with itself, and its per-reservoir δμ is consistent.)
        auto partial=[](const ReferenceBlock& b){ for (double f : b.f) if (f>1e-12 && f<1.0-1e-12) return true; return false; };
        for (size_t b=0;b<itsBlocks.size();b++)
        {
            const ReferenceBlock& k=itsBlocks[b];
            const ReferenceBlock& kq=itsBlocks[p[b]];
            if (k.reservoir==kq.reservoir || (!partial(k) && !partial(kq))) continue;
            std::ostringstream os;
            os << "a SMEARED response couples block " << k.irrep.Label() << " and block " << kq.irrep.Label() << ", which were filled to DIFFERENT "
                  "chemical potentials (reservoirs " << k.reservoir << " and " << kq.reservoir << ") -- a metal at q != 0 needs ONE "
                  "Fermi level across the k-mesh: run the ground state WITHOUT solid.perKFermiLevels (and with spinsShareFermi on a polarized metal)";
            return O::Fail({ResponseFailure::Why::Configuration, os.str()});
        }
        return O::Ok(r);
    }
    size_t bw=0, nw=0, mw=0;
    for (size_t b=0;b<itsBlocks.size();b++)
    {
        const ReferenceBlock& k=itsBlocks[b];
        const ReferenceBlock& kq=itsBlocks[p[b]];
        for (size_t n=0;n<k.e.size();n++)
            for (size_t m=0;m<kq.e.size();m++)
            {
                if (k.f[n]==kq.f[m]) continue;
                // Δ = energy of the LESS occupied level minus that of the MORE occupied one: > 0 is aufbau order.
                const double d = k.f[n]>kq.f[m] ? kq.e[m]-k.e[n] : k.e[n]-kq.e[m];
                if (d<r.gap) {r.gap=d; bw=b; nw=n; mw=m;}
            }
    }
    if (r.gap<=0.0 || (itsNoise && r.gap<=*itsNoise))   // an unmeasured noise: only the sign gates
    {
        const ReferenceBlock& k=itsBlocks[bw];
        const ReferenceBlock& kq=itsBlocks[p[bw]];
        std::ostringstream os;
        os << std::setprecision(6)
           << (r.gap<=0.0 ? "INVERTED coupled pair" : "UNRESOLVED coupled pair")
           << ": ket block " << k.irrep.Label() << " orbital " << nw << " (e=" << k.e[nw] << ", f=" << k.f[nw] << ")"
           << " -> bra block " << kq.irrep.Label() << " orbital " << mw << " (e=" << kq.e[mw] << ", f=" << kq.f[mw] << ")"
           << ", gap " << r.gap << " Ha against eigenvalue noise ";
        if (itsNoise) os << *itsNoise << " Ha.";
        else          os << "UNMEASURED (this recipe computes no [F,D]; only the gap's sign was gated).";
        os
           << (r.gap<=0.0 ? "  The per-block integer fill is not an aufbau state ACROSS this pair: the state is"
                            " not a gapped insulator on this mesh -- treat it as a metal (Fermi occupancy)."
                          : "  The gap is not resolved above the reference's own eigenvalue noise.");
        return O::Fail({r.gap<=0.0 ? ResponseFailure::Why::Inverted : ResponseFailure::Why::Unresolved, os.str()});
    }
    return O::Ok(r);
}

BlockPairs Reference::ApplyR0(const SelectionRule& rule, const BlockPairs& dF) const
{
    if (dF.m.size()!=itsBlocks.size()) throw std::invalid_argument("Response::Reference::ApplyR0: one matrix per block");
    const std::vector<size_t> p=Partners(rule);
    // The Fermi shift exists only when the perturbation has a DIAGONAL (δF_nn on one block): every block is
    // its own partner -- q = 0, or a totally symmetric molecular perturbation.  A k -> k+q or A1 -> B1
    // perturbation moves no level at first order, so it cannot move μ.
    bool selfPaired=true;
    for (size_t b=0;b<p.size();b++) selfPaired = selfPaired && p[b]==b;
    BlockPairs dD;
    dD.m.resize(itsBlocks.size());
    // The q = 0 Fermi shift, per reservoir: the numerator and denominator of δμ_r.
    std::vector<dcmplx> num;
    std::vector<double> den;
    auto grow=[&](int r){ if (r>=int(num.size())) {num.resize(r+1,0.0); den.resize(r+1,0.0);} };
    for (size_t b=0;b<itsBlocks.size();b++)
    {
        const ReferenceBlock& k =itsBlocks[b];
        const ReferenceBlock& kq=itsBlocks[p[b]];
        if (k.g!=kq.g) throw std::logic_error("Response::Reference::ApplyR0: a pair of blocks with different level capacities");
        const cmat_t& F=dF.m[b];
        if (F.rows()!=kq.e.size() || F.columns()!=k.e.size())
            throw std::invalid_argument("Response::Reference::ApplyR0: a block pair's matrix has the wrong shape");
        cmat_t& X=dD.m[b];
        X.resize(F.rows(), F.columns());
        for (size_t m=0;m<kq.e.size();m++)
            for (size_t n=0;n<k.e.size();n++)
                X(m,n) = k.g*itsRule->ResponseWeight(k.e[n],k.f[n],kq.e[m],kq.f[m],k.mu) * F(m,n);
        if (selfPaired)
        {
            grow(k.reservoir);
            for (size_t n=0;n<k.e.size();n++)
            {
                const double D=k.g*itsRule->ResponseWeight(k.e[n],k.f[n],k.e[n],k.f[n],k.mu);   // g f'_n (0 for integer)
                num[k.reservoir]+=k.w*D*F(n,n);
                den[k.reservoir]+=k.w*D;
            }
        }
    }
    if (selfPaired)
        for (size_t b=0;b<itsBlocks.size();b++)
        {
            const ReferenceBlock& k=itsBlocks[b];
            if (den[k.reservoir]==0.0) continue;   // an integer reservoir, or no level at the Fermi level
            const dcmplx dmu=num[k.reservoir]/den[k.reservoir];
            for (size_t n=0;n<k.e.size();n++)
                dD.m[b](n,n) -= k.g*itsRule->ResponseWeight(k.e[n],k.f[n],k.e[n],k.f[n],k.mu)*dmu;
        }
    return dD;
}

dcmplx Reference::Contract(const BlockPairs& a, const BlockPairs& x) const
{
    if (a.m.size()!=itsBlocks.size() || x.m.size()!=itsBlocks.size())
        throw std::invalid_argument("Response::Reference::Contract: one matrix per block");
    dcmplx s=0.0;
    for (size_t b=0;b<itsBlocks.size();b++)
    {
        const cmat_t& A=a.m[b];
        const cmat_t& X=x.m[b];
        dcmplx t=0.0;
        for (size_t i=0;i<A.rows();i++)
            for (size_t j=0;j<A.columns();j++) t+=std::conj(A(i,j))*X(i,j);
        s+=itsBlocks[b].w*t;
    }
    return s;
}

BlockPairs Reference::HermitianPart(const BlockPairs& x, const SelectionRule& rule) const
{
    const std::vector<size_t> p=Partners(rule);
    if (x.m.size()!=itsBlocks.size()) throw std::invalid_argument("Response::Reference::HermitianPart: one matrix per block");
    BlockPairs h;
    h.m.reserve(x.m.size());
    for (size_t b=0;b<x.m.size();b++)
    {
        const cmat_t& X=x.m[b];
        const size_t c=p[b];
        if (p[c]!=b) {h.m.push_back(X); continue;}   // a non-TRIM q: the conjugate partner lives in the -q problem
        // The (k+q, k) pair's conjugate partner is the (k, k+q) pair -- block c as ket, whose bra is b again
        // (q ≡ -q).  A Hermitian perturbation's response has X_c = X_b^†; project onto that.  c == b is q = 0.
        const cmat_t& Y=x.m[c];
        if (Y.rows()!=X.columns() || Y.columns()!=X.rows())
            throw std::logic_error("Response::Reference::HermitianPart: a pair and its conjugate partner have mismatched shapes");
        cmat_t H(X.rows(), X.columns());
        for (size_t i=0;i<X.rows();i++)
            for (size_t j=0;j<X.columns();j++) H(i,j)=0.5*(X(i,j)+std::conj(Y(j,i)));
        h.m.push_back(std::move(H));
    }
    return h;
}

std::vector<OrbitalRotation> Reference::OrbitalRotations() const
{
    //! An occupation difference at or below this (in units of the fractional occupation) is roundoff: no charge moves.
    constexpr double kOccupationRoundoff=1e-12;
    std::vector<OrbitalRotation> out;
    for (size_t b=0; b<itsBlocks.size(); ++b)
    {
        const auto& B=itsBlocks[b];
        for (size_t a=0; a<B.e.size(); ++a)
            for (size_t i=0; i<B.e.size(); ++i)
            {
                const double df=B.f[i]-B.f[a];
                if (df>kOccupationRoundoff) out.push_back({b, a, i, B.w*B.g*df, B.e[a]-B.e[i], B.f[a], B.f[i]});
            }
    }
    return out;
}

cvec_t Reference::Pack(const BlockPairs& x) const
{
    if (x.m.size()!=itsBlocks.size()) throw std::invalid_argument("Response::Reference::Pack: one matrix per block");
    size_t n=0;
    for (const auto& m : x.m) n+=m.rows()*m.columns();
    cvec_t v(n);
    size_t i=0;
    for (const auto& m : x.m)
        for (size_t c=0;c<m.columns();c++)
            for (size_t r=0;r<m.rows();r++) v[i++]=m(r,c);
    return v;
}

BlockPairs Reference::Unpack(const cvec_t& v, const SelectionRule& rule) const
{
    const std::vector<size_t> p=Partners(rule);
    BlockPairs x;
    x.m.resize(itsBlocks.size());
    size_t i=0;
    for (size_t b=0;b<itsBlocks.size();b++)
    {
        cmat_t& m=x.m[b];
        m.resize(NumOrbitals(p[b]), NumOrbitals(b));
        if (i+m.rows()*m.columns()>v.size()) throw std::invalid_argument("Response::Reference::Unpack: the vector is too short");
        for (size_t c=0;c<m.columns();c++)
            for (size_t r=0;r<m.rows();r++) m(r,c)=v[i++];
    }
    if (i!=v.size()) throw std::invalid_argument("Response::Reference::Unpack: the vector is too long");
    return x;
}

} // namespace
