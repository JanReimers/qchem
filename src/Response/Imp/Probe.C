// File: Response/Imp/Probe.C  The amplitude probe and the channel response matrix.
module qchem.Response.Probe;
import std.compat;
import qchem.Constants;   // Pi
import qchem.NanMax;   // NanMax / NanMin: a max or min that keeps a NaN (D-NAN-SWALLOW-PROD)
import qchem.Blaze;
import qchem.FormatGuard;   // FormatGuard

namespace qchem::Response
{

AmplitudeProbe::AmplitudeProbe(const Reference& ref, std::vector<std::vector<cmat_t>> amp, std::vector<std::string> labels)
    : itsRef(ref), itsAmp(std::move(amp)), itsLabels(std::move(labels))
{
    if (itsAmp.size()!=ref.NumBlocks()) throw std::invalid_argument("AmplitudeProbe: one amplitude set per reference block");
    for (size_t b=0;b<itsAmp.size();b++)
    {
        if (itsAmp[b].size()!=itsLabels.size()) throw std::invalid_argument("AmplitudeProbe: one amplitude matrix per channel");
        for (size_t J=0;J<itsLabels.size();J++)
        {
            if (itsAmp[b][J].columns()!=ref.NumOrbitals(b))
                throw std::invalid_argument("AmplitudeProbe: an amplitude matrix whose columns are not the block's orbitals");
            if (itsAmp[b][J].rows()!=itsAmp[0][J].rows())
                throw std::invalid_argument("AmplitudeProbe: a channel with a different function count on different blocks");
        }
    }
}

// A^J on the pair (k, k+q): <psi_{m,k+q}| P_J e^{iq.R} |psi_{n,k}> = sum_mu conj(l_{mu m}(k+q)) l_{mu n}(k).
BlockPairs AmplitudeProbe::Perturbation(size_t J, const SelectionRule& rule) const
{
    const std::vector<size_t> p=itsRef.Partners(rule);
    BlockPairs A;
    A.m.reserve(p.size());
    for (size_t b=0;b<p.size();b++) A.m.push_back(cmat_t(blazem::ctrans(itsAmp[p[b]][J])*itsAmp[b][J]));
    return A;
}

cvec_t AmplitudeProbe::Measure(const SelectionRule& rule, const BlockPairs& dD) const
{
    cvec_t n(NumChannels());
    for (size_t I=0;I<NumChannels();I++) n[I]=itsRef.Contract(Perturbation(I,rule), dD);
    return n;
}

OperatorProbe::OperatorProbe(const Reference& ref, std::vector<BlockPairs> ops, std::vector<std::string> labels,
                             std::shared_ptr<const SelectionRule> rule)
    : itsRef(ref), itsOps(std::move(ops)), itsLabels(std::move(labels)), itsRule(std::move(rule))
{
    if (!itsRule) throw std::invalid_argument("OperatorProbe: no selection rule");
    if (itsOps.size()!=itsLabels.size()) throw std::invalid_argument("OperatorProbe: one label per operator");
    for (const auto& o : itsOps)
        if (o.m.size()!=itsRef.NumBlocks()) throw std::invalid_argument("OperatorProbe: an operator without one matrix per block");
}

void OperatorProbe::CheckRule(const SelectionRule& rule) const
{
    if (itsRef.Partners(rule)!=itsRef.Partners(*itsRule))
        throw std::logic_error("OperatorProbe: asked under a selection rule that pairs the blocks differently from "
                               "the one its operators were built on");
}

BlockPairs OperatorProbe::Perturbation(size_t J, const SelectionRule& rule) const
{
    CheckRule(rule);
    return itsOps[J];
}

cvec_t OperatorProbe::Measure(const SelectionRule& rule, const BlockPairs& dD) const
{
    CheckRule(rule);
    cvec_t n(NumChannels());
    for (size_t I=0;I<NumChannels();I++) n[I]=itsRef.Contract(itsOps[I], dD);
    return n;
}

Outcome<ChannelResponse,ResponseFailure> IndependentResponse(const Reference& ref, const ChannelProbe& probe, ivec3_t Nq)
{
    using O=Outcome<ChannelResponse,ResponseFailure>;
    auto qs=ref.QMesh(Nq);
    if (!qs) return O::Fail(qs.Error());
    ChannelResponse r;
    r.Nq=Nq;
    r.gap=std::numeric_limits<double>::infinity();
    r.noise=ref.EigenNoise();
    for (size_t I=0;I<probe.NumChannels();I++) r.labels.push_back(probe.Label(I));
    const size_t nch=probe.NumChannels();
    for (const MeshShift& q : *qs)
    {
        auto g=ref.Gap(q);                          // E1: gate BEFORE any weight is formed
        if (!g) return O::Fail(g.Error());
        r.gap=std::min(r.gap, g->gap);
        cmat_t chi(nch,nch);
        for (size_t J=0;J<nch;J++)
        {
            const cvec_t n=probe.Measure(q, ref.ApplyR0(q, probe.Perturbation(J,q)));
            for (size_t I=0;I<nch;I++) chi(I,J)=n[I];
        }
        r.q.push_back(q);
        r.chi.push_back(chi);
    }
    return O::Ok(std::move(r));
}

rmat_t ToRealSpace(ivec3_t Nq, const std::vector<MeshShift>& q, const std::vector<cmat_t>& X, double relTol, double* imagRatio)
{
    const size_t NR=size_t(Nq.x)*Nq.y*Nq.z;
    if (q.size()!=NR || X.size()!=NR) throw std::logic_error("ToRealSpace: the q set is not the whole q-mesh");
    const size_t nr=X[0].rows(), nc=X[0].columns();
    std::vector<ivec3_t> R;
    for (int x=0;x<Nq.x;x++) for (int y=0;y<Nq.y;y++) for (int z=0;z<Nq.z;z++) R.push_back(ivec3_t(x,y,z));
    rmat_t out(nr*NR, nc*NR);
    double maxRe=0.0, maxIm=0.0;
    for (size_t a=0;a<NR;a++)
        for (size_t c=0;c<NR;c++)
        {
            const rvec3_t d(R[a].x-R[c].x, R[a].y-R[c].y, R[a].z-R[c].z);
            for (size_t I=0;I<nr;I++)
                for (size_t J=0;J<nc;J++)
                {
                    dcmplx s=0.0;
                    for (size_t iq=0;iq<q.size();iq++)
                    {
                        const rvec3_t qq=q[iq].q();
                        const double ph=2.0*Pi*(qq.x*d.x+qq.y*d.y+qq.z*d.z);
                        s+=dcmplx(cos(ph),sin(ph))*X[iq](I,J);
                    }
                    s/=double(NR);
                    out(a*nr+I, c*nc+J)=s.real();
                    maxRe=qchem::NanMax(maxRe,std::abs(s.real()));
                    maxIm=qchem::NanMax(maxIm,std::abs(s.imag()));
                }
        }
    if (imagRatio) *imagRatio=maxIm/std::max(maxRe,1e-300);
    if (!(maxIm<=relTol*std::max(maxRe,1e-300)))   // a NaN probe sum is refused, never read as real
    {
        std::ostringstream os;
        os << "ToRealSpace: the real-space quantity is not real (max |Im| " << maxIm << " vs max |Re| " << maxRe
           << ", tolerance " << relTol << " relative) -- time reversal X(-q)=conj(X(q)) is broken";
        throw std::logic_error(os.str());
    }
    return out;
}

rmat_t ChannelResponse::RealSpace() const {return ToRealSpace(Nq, q, chi, 1e-10);}

std::ostream& ChannelResponse::Write(std::ostream& os, double perUnit, const std::string& unitName) const
{
    qchem::FormatGuard keep(os);
    const size_t nch=labels.size();
    os << "[chi0] independent-particle channel response, q-mesh " << Nq.x << "x" << Nq.y << "x" << Nq.z
       << ", " << nch << " channels, unit " << unitName << "; response gap "
       << std::setprecision(6) << gap << " Ha (eigenvalue noise ";
    if (isfinite(noise)) os << noise << " Ha"; else os << "UNMEASURED";
    if (isfinite(gap) && gap>0 && isfinite(noise)) os << ", chi0 relative bound " << std::setprecision(2) << noise/gap;
    os << ")\n";
    for (size_t iq=0;iq<q.size();iq++)
    {
        os << "[chi0]   q=" << q[iq] << "  diag:";
        for (size_t I=0;I<nch;I++) os << " " << std::fixed << std::setprecision(7) << chi[iq](I,I).real()/perUnit;
        os << std::defaultfloat << "\n";
    }
    const rmat_t R=RealSpace();
    os << "[chi0]   real-space, home cell (R=R'=0):\n";
    for (size_t I=0;I<nch;I++)
    {
        os << "[chi0]     " << std::setw(14) << std::left << labels[I] << std::right;
        for (size_t J=0;J<nch;J++) os << " " << std::fixed << std::setprecision(7) << std::setw(11) << R(I,J)/perUnit;
        os << std::defaultfloat << "\n";
    }
    return os;
}

} // namespace
