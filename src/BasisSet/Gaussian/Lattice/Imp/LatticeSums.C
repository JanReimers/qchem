// File: BasisSet/Gaussian/Lattice/Imp/LatticeSums.C  Which images, then the engine's integrals over them, then the phases.
module qchem.BasisSet.Gaussian.Lattice.LatticeSums;
import std.compat;
import qchem.BasisSet.Gaussian.Lattice.ImageWalk;
import qchem.Blaze;

namespace qchem::BasisSet::Gaussian
{
LatticeSums::LatticeSums(const FunctionList& functions, std::shared_ptr<const LatticeOneElectronIntegrals> integrals, size_t perCall)
    : itsFunctions(functions), itsIntegrals(std::move(integrals)), itsPerCall(perCall), itsBounds(functions)
{
    if (perCall==0) throw std::invalid_argument("LatticeSums: a call must return at least one integral");
}
void LatticeSums::BindScreen(double eps)
{
    if (eps==itsEps) return;
    itsEps=eps;
    itsSeries.clear();
}

const LatticeSums::Series& LatticeSums::Get(Operator op, const UnitCell& cell, const Structure* nuclei) const
{
    Key key{op, {}, {}};
    size_t k=0;
    for (const rvec3_t& e : {rvec3_t(1,0,0),rvec3_t(0,1,0),rvec3_t(0,0,1)})
    {
        const rvec3_t a=cell.ToCartesian(e);
        for (double x : {a.x,a.y,a.z}) key.edges[k++]=x;
    }
    if (nuclei) for (const Site& s : nuclei->Sites()) key.nuclei.push_back({double(s.Z),s.R.x,s.R.y,s.R.z});
    std::lock_guard<std::mutex> lock(itsLock.m);   // concurrent k blocks wait for the one build they all need
    auto it=itsSeries.find(key);
    if (it==itsSeries.end()) it=itsSeries.emplace(std::move(key), std::make_shared<const Series>(Build(op,cell,nuclei))).first;
    return *it->second;
}

LatticeSums::Series LatticeSums::Build(Operator op, const UnitCell& cell, const Structure* nuclei) const
{
    const LatticeOneElectronIntegrals& engine=Provided(itsIntegrals, "LatticeSums");
    const auto& M=itsFunctions.LMultiplets();
    Series s;
    ImageList which;
    // The images of every pair a <= b.  A cell is numbered when it first occurs.
    std::map<std::array<int,3>,unsigned> number;
    size_t integrals=0;
    for (size_t a=0;a<M.size();a++) for (size_t b=a;b<M.size();b++)
    {
        const double reach = op==Operator::Overlap ? itsBounds.Reach(SeriesKernel::Overlap,a,b,itsEps)
                           : op==Operator::Kinetic ? itsBounds.Reach(SeriesKernel::Kinetic,a,b,itsEps) : itsBounds.PrefactorReach(a,b,itsEps);
        s.pairs.push_back({a,b,s.entryCell.size()});
        ForEachImage(cell, itsFunctions.Centre(a)-itsFunctions.Centre(b), reach, [&](const ivec3_t& n, const rvec3_t& R)
        {
            const auto [it,isNew]=number.try_emplace({n.x,n.y,n.z}, unsigned(s.cells.size()));
            if (isNew) {s.cells.push_back(n); which.offsets.push_back(R);}
            s.entryCell.push_back(it->second);
        });
        integrals+=(s.entryCell.size()-s.pairs.back().firstEntry)*M[a].size()*M[b].size();
    }
    s.pairs.push_back({M.size(),M.size(),s.entryCell.size()});
    // Their integrals, a package at a time.
    s.values.reserve(integrals);
    size_t asked=0;
    auto call=[&]
    {
        if (which.entries.empty()) return;
        const std::vector<double> v = op==Operator::Overlap ? engine.Overlap(itsFunctions,itsFunctions,which)
                                    : op==Operator::Kinetic ? engine.Kinetic(itsFunctions,itsFunctions,which)
                                                            : engine.Nuclear(itsFunctions,itsFunctions,which,nuclei);
        if (v.size()!=asked) throw std::logic_error("LatticeSums: "+engine.Name()+" returned "+std::to_string(v.size())+" integrals for "+std::to_string(asked));
        s.values.append_range(v);
        which.entries.clear();
        asked=0;
    };
    for (size_t p=0;p+1<s.pairs.size();p++)
    {
        const auto [a,b,first]=s.pairs[p];
        const size_t block=M[a].size()*M[b].size();
        for (size_t e=first;e<s.pairs[p+1].firstEntry;e++)
        {
            which.entries.push_back({unsigned(a),unsigned(b),s.entryCell[e]});
            asked+=block;
            if (asked>=itsPerCall) call();
        }
    }
    call();
    return s;
}

template <class F> void LatticeSums::ForEntries(const Series& s, F f) const
{
    const auto& M=itsFunctions.LMultiplets();
    const double* v=s.values.data();
    for (size_t p=0;p+1<s.pairs.size();p++)
    {
        const size_t block=M[s.pairs[p].a].size()*M[s.pairs[p].b].size();
        for (size_t e=s.pairs[p].firstEntry;e<s.pairs[p+1].firstEntry;e++, v+=block) f(s.pairs[p], e, v);
    }
}
chmat_t LatticeSums::Sum(const Series& s, const cellphase_t& phase) const
{
    const auto& M=itsFunctions.LMultiplets();
    std::vector<dcmplx> phases;
    phases.reserve(s.cells.size());
    for (const ivec3_t& n : s.cells) phases.push_back(phase(n));
    const size_t N=itsFunctions.size();
    mat_t<dcmplx> full(N,N,dcmplx(0.0));
    ForEntries(s, [&](const Series::Pair& p, size_t e, const double* v)
    {
        const dcmplx f=phases[s.entryCell[e]];
        for (size_t i=M[p.a].begin;i<M[p.a].end;i++) for (size_t j=M[p.b].begin;j<M[p.b].end;j++) full(i,j)+=f*(*v++);
    });
    chmat_t out(N);
    for (size_t i=0;i<N;i++)
    {
        out(i,i)=dcmplx(std::real(full(i,i)),0.0);   // real, because the images of (i,i) come in pairs n, -n
        for (size_t j=i+1;j<N;j++) out(i,j)=full(i,j);
    }
    return out;
}

chmat_t LatticeSums::Overlap(const cellphase_t& phase, const UnitCell& cell) const {return Sum(Get(Operator::Overlap,cell,nullptr), phase);}
chmat_t LatticeSums::Kinetic(const cellphase_t& phase, const UnitCell& cell) const {return Sum(Get(Operator::Kinetic,cell,nullptr), phase);}
chmat_t LatticeSums::Nuclear(const cellphase_t& phase, const UnitCell& cell, const Structure* nuclei) const
{
    if (!nuclei) throw std::invalid_argument("LatticeSums::Nuclear: no nuclei");
    return Sum(Get(Operator::Nuclear,cell,nuclei), phase);
}
double LatticeSums::OverlapTrace(const PairWeights& w, const UnitCell& cell) const
{
    if (w.NumFunctions()!=itsFunctions.size())
        throw std::invalid_argument("LatticeSums::OverlapTrace: pair weights on "+std::to_string(w.NumFunctions())+" functions for "+std::to_string(itsFunctions.size()));
    const Series& s=Get(Operator::Overlap,cell,nullptr);
    const auto& M=itsFunctions.LMultiplets();
    std::vector<double> W;
    double tr=0.0;
    ForEntries(s, [&](const Series::Pair& p, size_t e, const double* v)
    {
        const size_t i0=M[p.a].begin, ni=M[p.a].size(), j0=M[p.b].begin, nj=M[p.b].size();
        W.resize(ni*nj);
        w.Fill(i0, ni, j0, nj, s.cells[s.entryCell[e]], W.data());
        double t=0.0;
        for (size_t i=0;i<ni;i++) for (size_t j=0;j<nj;j++) if (j0+j>=i0+i) t+=(i0+i==j0+j ? 1.0 : 2.0)*W[i*nj+j]*v[i*nj+j];
        tr+=t;
    });
    return tr;
}
} // namespace qchem::BasisSet::Gaussian
