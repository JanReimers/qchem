// File: Symmetry/Imp/StarGroup.C  The star-average group: its star tables, the per-op protocol, and the G-space requests.
module qchem.Symmetry.StarGroup;
import std.compat;
import qchem.Constants;   // π
import qchem.Symmetry.Group;                      // IsClosedGroup
import qchem.Symmetry.Lattice_3D.Internal.Fold;   // FoldGVectors (the general fold)
import qchem.Vector3D;    // KeyString (KeyFragment: exact, never a printed double)
import qchem.Timing;      // report::Timed / TimingWindow (the timing ledger)

namespace qchem::Symmetry
{

//------------------------------------------------------------------------------------------------------------------------------
//  The field's table route (default: none).
//
void StarField::AverageOn(const StarTable&)
{
    throw std::logic_error("StarField::AverageOn: this field named no index space (IndexSpace), so no star table was built for it");
}

//------------------------------------------------------------------------------------------------------------------------------
//  The G list as an index space.
//
namespace
{
//! A Miller index packed into one integer (each component in [-2^20, 2^20)), for the build's image lookup.
long long PackG(const ivec3_t& m)
{
    constexpr long long kHalf=1ll<<20;
    if (m.x<-kHalf || m.x>=kHalf || m.y<-kHalf || m.y>=kHalf || m.z<-kHalf || m.z>=kHalf)
        throw std::logic_error("GIndexSpace: a Miller index outside +-2^20 cannot be packed");
    return ((m.x+kHalf)<<42) | ((m.y+kHalf)<<21) | (m.z+kHalf);
}
}

GIndexImage ImageOfGIndex(const SymOp& g, const ivec3_t& m)
{
    const rvec3_t um=Transpose(g.W)*rvec3_t(double(m.x), double(m.y), double(m.z));
    const ivec3_t mi((int)std::lround(um.x), (int)std::lround(um.y), (int)std::lround(um.z));
    const double off=std::fabs(um.x-mi.x)+std::fabs(um.y-mi.y)+std::fabs(um.z-mi.z);
    if (g.tau.x==0.0 && g.tau.y==0.0 && g.tau.z==0.0) return {mi, dcmplx(1.0, 0.0), off};   // no sincos: a symmorphic op is a permutation
    return {mi, std::polar(1.0, 2.0*π*(m.x*g.tau.x + m.y*g.tau.y + m.z*g.tau.z)), off};
}

GIndexSpace::GIndexSpace(std::vector<ivec3_t> gs) : itsGs(std::move(gs))
{
    itsKey.space="G";
    itsKey.index.reserve(3*itsGs.size());
    for (const ivec3_t& m : itsGs) {itsKey.index.push_back(m.x); itsKey.index.push_back(m.y); itsKey.index.push_back(m.z);}
}

bool GIndexSpace::Images(const SymOp& g, std::span<int> img, std::span<dcmplx> phase) const
{
    if (img.size()!=itsGs.size() || phase.size()!=itsGs.size()) throw std::logic_error("GIndexSpace::Images: the image spans do not match the space");
    if (!itsLookup)   // built once per space object, on the first op of a table build (the only caller)
    {
        itsLookup=std::make_unique<std::unordered_map<long long,int>>();
        itsLookup->reserve(itsGs.size());
        for (size_t i=0;i<itsGs.size();++i) itsLookup->emplace(PackG(itsGs[i]), int(i));
    }
    for (size_t i=0;i<itsGs.size();++i)
    {
        const GIndexImage im=ImageOfGIndex(g, itsGs[i]);
        if (im.offLattice>1e-6) return false;   // not a G-index map (FoldGVectors' test): the per-op route decides
        const auto it=itsLookup->find(PackG(im.m));
        img[i]  =it==itsLookup->end() ? -1 : it->second;
        phase[i]=im.phase;
    }
    return true;
}

//------------------------------------------------------------------------------------------------------------------------------
//  A grid as an index space.
//
GridIndexSpace::GridIndexSpace(const ivec3_t& N) : itsN(N), itsKey{"grid", {N.x, N.y, N.z}}
{
    if (N.x<=0 || N.y<=0 || N.z<=0) throw std::invalid_argument("GridIndexSpace: a grid needs a positive number of divisions on every axis");
}

namespace
{
void FillImages(const Lattice_3D::GridMap& map, std::span<int> img)
{
    size_t i=0;
    for (int x=0; x<map.N.x; x++) for (int y=0; y<map.N.y; y++) for (int z=0; z<map.N.z; z++) img[i++]=map(ivec3_t(x,y,z));
}

Lattice_3D::GridMap RequireMap(const rmat3_t& W, const ivec3_t& N)
{
    const auto map=Lattice_3D::MapOfGrid(W, N);
    if (map) return *map;
    std::ostringstream os;
    os<<"GridIndexSpace: the grid "<<N.x<<"x"<<N.y<<"x"<<N.z<<" is not invariant under an operation of the run's group (its matrix, by rows:";
    for (int a=0;a<3;a++) for (int b=0;b<3;b++) os<<" "<<W(a,b);
    os<<"), so a field on it cannot be averaged over the group -- the grid policy must hand an imposed run an invariant grid";
    throw std::logic_error(os.str());
}
}

bool GridIndexSpace::Images(const SymOp& g, std::span<int> img, std::span<dcmplx> /*phase*/) const
{
    if (img.size()!=Size()) throw std::logic_error("GridIndexSpace::Images: "+std::to_string(img.size())+" places for the images of "+std::to_string(Size())+" points");
    Lattice_3D::GridMap map=RequireMap(g.W, itsN);
    const double steps[3]={g.tau.x*itsN.x, g.tau.y*itsN.y, g.tau.z*itsN.z};
    for (int a=0;a<3;a++)
    {
        map.b[a]=std::lround(steps[a]);
        if (std::fabs(steps[a]-double(map.b[a]))>1e-9) return false;
    }
    FillImages(map, img);
    return true;
}

std::vector<int> GridIndexSpace::Rotated(const SymOp& g) const
{
    std::vector<int> img(Size());
    FillImages(RequireMap(g.W, itsN), img);
    return img;
}

//------------------------------------------------------------------------------------------------------------------------------
//  The table.
//
void StarTable::Average(std::span<dcmplx> v) const
{
    if (v.size()!=Size()) throw std::logic_error("StarTable::Average: the field has "+std::to_string(v.size())+" values, the table "+std::to_string(Size()));
    const size_t nS=Stars();
    for (size_t s=0;s<nS;++s)
    {
        const int b=itsBegin[s], e=itsBegin[s+1];
        if (Phased())
        {
            dcmplx acc(0.0);
            for (int j=b;j<e;++j) acc+=itsGather[j]*v[itsMember[j]];
            for (int j=b;j<e;++j) v[itsMember[j]]=itsExpand[j]*acc;
        }
        else
        {
            dcmplx acc(0.0);
            for (int j=b;j<e;++j) acc+=v[itsMember[j]];
            acc*=1.0/double(e-b);
            for (int j=b;j<e;++j) v[itsMember[j]]=acc;
        }
    }
}

void StarTable::Average(std::span<double> v) const
{
    if (v.size()!=Size()) throw std::logic_error("StarTable::Average: the field has "+std::to_string(v.size())+" values, the table "+std::to_string(Size()));
    if (Phased()) throw std::logic_error("StarTable::Average: a REAL field on a phased star table (its ops move values with a glide phase)");
    const size_t nS=Stars();
    for (size_t s=0;s<nS;++s)
    {
        const int b=itsBegin[s], e=itsBegin[s+1];
        double acc=0.0;
        for (int j=b;j<e;++j) acc+=v[itsMember[j]];
        acc*=1.0/double(e-b);
        for (int j=b;j<e;++j) v[itsMember[j]]=acc;
    }
}

void StarTable::Expand(const std::function<dcmplx(size_t)>& atRep, std::span<dcmplx> out) const
{
    if (out.size()!=Size()) throw std::logic_error("StarTable::Expand: the output has "+std::to_string(out.size())+" values, the table "+std::to_string(Size()));
    const size_t nS=Stars();
    for (size_t s=0;s<nS;++s)
    {
        const int b=itsBegin[s], e=itsBegin[s+1];
        const dcmplx v=atRep(size_t(itsMember[b]));
        for (int j=b;j<e;++j) out[itsMember[j]]=Phased() ? itsExpand[j]*v : v;
    }
}

//------------------------------------------------------------------------------------------------------------------------------
//  The group's cache, and the build.
//
struct StarGroup::TableCache
{
    std::mutex lock;
    int        closed=-1;   //!< -1 not yet asked, 0 the ops are not a closed group (no table), 1 they are
    //! (key, table) in use order, most recent last; a NULL table records a space no table serves (asked once, not per call).
    std::vector<std::pair<StarSpaceKey, std::shared_ptr<const StarTable>>> tables;
    //! How many spaces stay cached.  A run meets a handful (the ρ̃ ball, the ladder levels' {G}, the XC raster of the current L0);
    //! the bound only stops a pilot's raised rasters from piling up.
    static constexpr size_t kMax=16;
};

namespace
{
int Find(std::vector<int>& parent, int i)
{
    while (parent[i]!=i) {parent[i]=parent[parent[i]]; i=parent[i];}   // path halving
    return i;
}
}

StarGroup::StarGroup(std::vector<SymOp> ops) : itsOps(std::move(ops)), itsTables(std::make_shared<TableCache>()) {}

std::string StarGroup::KeyFragment() const
{
    std::string k;
    for (const SymOp& g : itsOps)
        k+="{"+KeyString(g.W.GetRow(0))+KeyString(g.W.GetRow(1))+KeyString(g.W.GetRow(2))+"|"+KeyString(g.tau)+"|"
          +std::to_string(static_cast<int>(g.sigma))+"}";
    return k;
}

void StarGroup::StarAverage(StarField& f) const
{
    if (itsOps.empty()) return;
    if (const StarIndexSpace* s=f.IndexSpace())
        if (const std::shared_ptr<const StarTable> t=StarsOf(*s)) {f.AverageOn(*t); return;}
    f.StartStar();
    for (const SymOp& g : itsOps) f.AddImage(g);
    f.FinishStar(1.0/double(itsOps.size()));
}

std::shared_ptr<const StarTable> StarGroup::StarsOf(const StarIndexSpace& s) const
{
    if (itsOps.empty() || !itsTables) return nullptr;
    TableCache& c=*itsTables;
    std::lock_guard<std::mutex> guard(c.lock);
    if (c.closed<0) c.closed=IsClosedGroup(itsOps) ? 1 : 0;
    if (c.closed==0) return nullptr;   // not a projector: only the per-op protocol means what it says (an oracle's hand-made op list)
    const StarSpaceKey& key=s.Key();
    for (size_t i=0;i<c.tables.size();++i)
        if (c.tables[i].first==key)
        {
            std::rotate(c.tables.begin()+long(i), c.tables.begin()+long(i)+1, c.tables.end());   // most recent last
            return c.tables.back().second;
        }
    std::shared_ptr<const StarTable> t;
    {
        qchem::report::Timed timed("star table build (the stars of one index space, once per space and group)");
        t=BuildStarTable(itsOps, s);
    }
    if (c.tables.size()>=TableCache::kMax) c.tables.erase(c.tables.begin());
    c.tables.emplace_back(key, t);
    return t;
}

std::shared_ptr<const StarTable> StarGroup::BuildStarTable(const std::vector<SymOp>& ops, const StarIndexSpace& s)
{
    const size_t n=s.Size();
    if (n>size_t(std::numeric_limits<int>::max())) throw std::logic_error("StarGroup::BuildStarTable: an index space past 2^31 entries");
    const int nOps=int(ops.size());
    std::vector<int>    img(n);
    std::vector<dcmplx> ph (n);
    // PASS 1: the stars, by union-find over every op's images (each root is its star's LOWEST index, the representative).
    std::vector<int> parent(n);
    std::iota(parent.begin(), parent.end(), 0);
    for (const SymOp& g : ops)
    {
        std::fill(ph.begin(), ph.end(), dcmplx(1.0));
        if (!s.Images(g, img, ph)) return nullptr;       // g does not permute the space: the per-op route
        for (size_t i=0;i<n;++i)
        {
            const int j=img[i];
            if (j<0 || size_t(j)>=n) return nullptr;     // an image outside the space: not a union of whole stars
            int a=Find(parent, int(i)), b=Find(parent, j);
            if (a!=b) {if (a<b) parent[b]=a; else parent[a]=b;}
        }
    }
    std::vector<int> root(n), starOf(n, -1);
    StarTable t;
    std::vector<int> count;
    for (size_t i=0;i<n;++i)
    {
        root[i]=Find(parent, int(i));
        if (root[i]==int(i)) {starOf[i]=int(count.size()); count.push_back(0);}   // roots met in increasing index order
        ++count[size_t(starOf[size_t(root[i])])];
    }
    t.itsBegin.assign(count.size()+1, 0);
    for (size_t k=0;k<count.size();++k) t.itsBegin[k+1]=t.itsBegin[k]+count[k];
    t.itsMember.resize(n);
    std::vector<int> pos(n), next(t.itsBegin.begin(), t.itsBegin.end()-1);
    for (size_t i=0;i<n;++i)   // increasing i, so each star's first slot is its root: the representative
    {
        const int k=starOf[size_t(root[i])];
        pos[i]=next[size_t(k)]++;
        t.itsMember[size_t(pos[i])]=int(i);
    }
    // PASS 2: the coefficients of the exact average (StarTable's derivation), and the multiplicity a closed group must give.
    std::vector<dcmplx> gather(n, dcmplx(0.0)), expand(n, dcmplx(0.0));
    std::vector<char>   expandSet(n, 0);
    std::vector<int>    hits(n, 0);
    bool allOnes=true;
    for (const SymOp& g : ops)
    {
        std::fill(ph.begin(), ph.end(), dcmplx(1.0));
        if (!s.Images(g, img, ph)) throw std::logic_error("StarGroup::BuildStarTable: the space's images changed between two passes");
        for (size_t i=0;i<n;++i)
        {
            if (ph[i]!=dcmplx(1.0)) allOnes=false;
            const size_t pj=size_t(pos[size_t(img[i])]);
            if (img[i]==root[i]) gather[size_t(pos[i])]+=ph[i];   // U_g m_i = the representative: a_i gathers e^{+2πi m_i·τ_g}
            if (root[i]==int(i))                                  // the representative's images: e_k, and how often each member is hit
            {
                ++hits[pj];
                if (!expandSet[pj]) {expand[pj]=ph[i]; expandSet[pj]=1;}
            }
        }
    }
    for (size_t k=0;k+1<t.itsBegin.size();++k)
    {
        const int z=t.itsBegin[k+1]-t.itsBegin[k];
        for (int j=t.itsBegin[k]; j<t.itsBegin[k+1]; ++j)
            if (nOps%z!=0 || hits[size_t(j)]!=nOps/z)
                throw std::logic_error("StarGroup::BuildStarTable: a star of "+std::to_string(z)+" members is not hit uniformly by the "
                                       +std::to_string(nOps)+" ops of a group IsClosedGroup accepted -- the space's images are not a group action");
    }
    if (!allOnes)
    {
        const double w=1.0/double(nOps);
        for (dcmplx& a : gather) a*=w;
        t.itsGather=std::move(gather);
        t.itsExpand=std::move(expand);
    }
    return std::make_shared<const StarTable>(std::move(t));
}

//------------------------------------------------------------------------------------------------------------------------------
//  The G-space requests: the cached table of the G list, else the general fold.
//
namespace
{
//! My reciprocal face: \f$\{U|\tau\}\f$ with \f$U=W^\top\f$, the G-index map the fold works in.
std::vector<SymOp> GIndexOps(const std::vector<SymOp>& ops)
{
    std::vector<SymOp> u;
    u.reserve(ops.size());
    for (const SymOp& g : ops) u.push_back({Transpose(g.W), g.tau});
    return u;
}
}

size_t StarGroup::CountGStars(const std::vector<ivec3_t>& gs) const
{
    if (itsOps.empty()) return gs.size();
    if (const auto t=StarsOf(GIndexSpace(gs))) return t->Stars();
    return Lattice_3D::FoldGVectors(gs, GIndexOps(itsOps)).Reps();
}

std::vector<dcmplx> StarGroup::EvaluateOnGStars(const std::vector<ivec3_t>& gs, const std::function<dcmplx(const ivec3_t&)>& field,
                                                size_t* nReps) const
{
    std::vector<dcmplx> out(gs.size());
    if (itsOps.empty())
    {
        if (nReps) *nReps=gs.size();
        for (size_t i=0;i<gs.size();i++) out[i]=field(gs[i]);
        return out;
    }
    if (const auto t=StarsOf(GIndexSpace(gs)))
    {
        if (nReps) *nReps=t->Stars();
        t->Expand([&](size_t i){return field(gs[i]);}, out);
        return out;
    }
    // The general fold (an op set that is not a closed group, or a list that is not a union of whole stars).
    const std::vector<SymOp> u=GIndexOps(itsOps);
    const Lattice_3D::Fold f=Lattice_3D::FoldGVectors(gs, u);
    if (nReps) *nReps=f.Reps();
    for (size_t r=0;r<f.Reps();++r)
    {
        const ivec3_t& mr=gs[f.repRaw[r]];
        const dcmplx   v =field(mr);
        for (auto [mi, o] : f.members[r])
            if (o<0) out[mi]=field(gs[mi]);                       // no edge op: evaluate directly (still exact)
            else
            {
                const double ph=2.0*π*(mr.x*u[o].tau.x + mr.y*u[o].tau.y + mr.z*u[o].tau.z);
                out[mi]=std::polar(1.0, ph)*v;                    // f(U m_rep) = e^{+2πi m_rep·τ} f(m_rep)
            }
    }
    return out;
}

} // namespace qchem::Symmetry
