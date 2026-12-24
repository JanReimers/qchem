// File: Calculation/Imp/SCFState.C  The saved SCF state every kind shares: the base fingerprint, the comparison, the framing,
// the writer and reader, the Löwdin carry and the restore checks.  (Moved out of Imp/SolidState.C, 2026-11-09, V-FACADE-STATE.)
module qchem.SCFState;
import std.compat;

import qchem.HDF5;
import qchem.SCFAccelerator;   // GDMHistory, BlockTangent (the gdmHistory group)
import qchem.BasisSet.AoLMultipletSource;    // the orbital LMultiplets (the basis half of the fingerprint)
import qchem.Blaze;                     // blazem::eigen (the Löwdin carry's S^{±1/2})
import qchem.NanMax;   // NanMax / NanMin: a max or min that keeps a NaN (D-NAN-SWALLOW-PROD)

namespace qchem
{

static const char* kFormat          = "qchem-state 2.1";         //!< 2.0 (2026-11-09): every kind; + kind, irrep, S.  2.1 (2026-12-23): + /gdmHistory (optional)
static const char* kFormatMajor     = "qchem-state 2";           //!< every 2.x is read: a minor version only ADDS optional fields
static const char* kSolidFormatMajor= "qchem-solid-state 1";     //!< the solid's 1.x (1.0, 1.1): read as kind "solid"

size_t StateBlock::n() const
{
    if (real) return real->GetNumFunctions();
    if (cplx) return cplx->GetNumFunctions();
    throw std::logic_error("StateBlock: a block with no basis");
}
std::string StateBlock::Label() const {return irrep.sym ? irrep.sym->GetLabel() : std::string();}

//---------------------------------------------------------------------------------------------------
//  THE BASE FINGERPRINT
//---------------------------------------------------------------------------------------------------
std::string ComponentConvention(bool libcint, bool spherical)
{
    return !spherical ? "pg-cartesian" : libcint ? "libcint-spherical" : "pg-spherical";
}

void AddStructure(StateFingerprint& fp, const Structure& st)
{
    std::vector<double> Z, R;
    st.ForEachSite([&](int z, const rvec3_t& r, bool){ Z.push_back(z); R.push_back(r.x); R.push_back(r.y); R.push_back(r.z); });
    fp.refuseNum["structure.Z"]=Z;
    fp.warmNum["structure.positions"]=R;      // WARM: a geometry step carries D (the basis centres follow)
}

static std::string SpinGroupName(SpinGroup g) {return g==SpinGroup::Polarized ? "Polarized" : "UnPolarized";}

void AddElectrons(StateFingerprint& fp, int Nelec, SpinGroup g, int multiplicity, const std::string& functional)
{
    fp.refuseNum["electrons.Nelec"]={double(Nelec)};
    fp.refuseStr["spinGroup"]=SpinGroupName(g);
    fp.warmStr["functional"]=functional;
    fp.warmNum["spin.multiplicity"]={double(multiplicity)};
}

void AddBlocks(StateFingerprint& fp, const std::vector<StateBlock>& blocks)
{
    std::vector<double> ms, n;
    std::string labels;
    for (const StateBlock& b : blocks)
    {
        ms.push_back(double(int(b.irrep.ms)));
        n.push_back(double(b.n()));
        labels += (labels.empty() ? "" : ",") + b.Label();
    }
    fp.refuseNum["blocks.ms"]=ms;
    fp.refuseNum["blocks.n"]=n;
    fp.refuseStr["blocks.irrep"]=labels;
    // (No blocks.real entry since 2026-11-18, user ruling: "changing from real to complex really contains no information one way or the
    //  other about whether this is a warm start or not."  A block's working type is REPRESENTATION, not physics: a real block widens to
    //  complex exactly, and complex narrows to real only when Im D is zero to round-off -- judged on load (CheckedBlockDensities), an
    //  Outcome when it is not.  Whether a restart is exact or warm is the PHYSICS entries' business.  Each block's type is still in the
    //  file, as the block's own `real` attribute.)
}

namespace
{
void AddLMultipletList(StateFingerprint& fp, const std::vector<std::vector<Symmetry::Molecule::AoLMultiplet>>& lists)
{
    std::vector<double> L, nc, np, cen, ex, co;
    for (const auto& lMultiplets : lists)
        for (const auto& sh : lMultiplets)
        {
            L.push_back(sh.rep->L());
            nc.push_back(sh.nComponents());
            np.push_back(sh.exponents.size());
            cen.push_back(sh.center.x); cen.push_back(sh.center.y); cen.push_back(sh.center.z);
            for (size_t p=0;p<sh.exponents.size();p++)    ex.push_back(sh.exponents[p]);
            for (size_t p=0;p<sh.coefficients.size();p++) co.push_back(sh.coefficients[p]);
        }
    fp.refuseNum["basis.shellL"]=L;
    fp.refuseNum["basis.shellComponents"]=nc;
    fp.refuseNum["basis.shellPrimitives"]=np;
    fp.warmNum["basis.shellCenters"]=cen;
    fp.refuseNum["basis.exponents"]=ex;
    fp.refuseNum["basis.coefficients"]=co;
}
template <class T> std::vector<Symmetry::Molecule::AoLMultiplet> LMultipletsOf(const BasisSet::Orbital_1E_IBS<T>& b)
{
    const auto* src=dynamic_cast<const BasisSet::AoLMultipletSource*>(&b);
    if (!src) throw std::logic_error("SCFState: a basis block does not report its AO LMultiplets (AoLMultipletSource) -- a saved state "
                                     "cannot identify this basis");
    return src->GetAoLMultiplets();
}
} //anonymous namespace

void AddLMultiplets(StateFingerprint& fp, const std::vector<const BasisSet::Orbital_1E_IBS<double>*>& blocks)
{
    if (blocks.empty()) throw std::logic_error("SCFState::AddLMultiplets: no blocks");
    std::vector<std::vector<Symmetry::Molecule::AoLMultiplet>> lists;
    for (const auto* b : blocks) lists.push_back(LMultipletsOf(*b));
    AddLMultipletList(fp, lists);
}
void AddLMultiplets(StateFingerprint& fp, const BasisSet::Orbital_1E_IBS<dcmplx>& block) {AddLMultipletList(fp, {LMultipletsOf(block)});}

//---------------------------------------------------------------------------------------------------
//  THE COMPARISON
//---------------------------------------------------------------------------------------------------
namespace
{
std::string Show(const std::vector<double>& v)
{
    std::ostringstream os;
    os<<std::setprecision(10)<<"[";
    const size_t shown=std::min<size_t>(v.size(), 6);
    for (size_t k=0;k<shown;k++) os<<(k?",":"")<<v[k];
    if (v.size()>shown) os<<",... ("<<v.size()<<" values)";
    os<<"]";
    return os.str();
}
//! Equal to 1e-10 RELATIVE, with a 1e-14 absolute floor for entries at zero.  (Was 1e-10*max(1,|a|): an ABSOLUTE 1e-10 below 1,
//! so a tolerance recorded as a value -- screenEps 1e-10 vs 1e-12 -- compared as the same run.  Found 2026-10-30 by the gpw.* keys.)
bool Same(const std::vector<double>& a, const std::vector<double>& b)
{
    if (a.size()!=b.size()) return false;
    for (size_t k=0;k<a.size();k++)
        if (std::fabs(a[k]-b[k]) > std::max(1e-14, 1e-10*std::max(std::fabs(a[k]), std::fabs(b[k])))) return false;
    return true;
}

//! WHAT a warm difference MEANS for the restart, keyed on the fingerprint name (exact, else the longest matching prefix ending
//! in '.'): the user's ask (2026-10-29) was the consequence, not only the two values.  An unknown key prints raw.
std::string Consequence(const std::string& key)
{
    static const std::string moves=": the converged ground state moves -- expect iterations to reach the new one";
    static const std::map<std::string, std::string> table=
    {
        {"functional",            "a different XC functional"+moves},
        {"hubbard.",              "the +U term changed"+moves},
        {"spin.multiplicity",     "a different spin state: the occupations are re-filled, expect iterations"},
        {"grids.densityEcut",     "the density grid changed"+moves},
        {"grids.cutoffFactor",    "the density grid's floor changed"+moves},
        {"grids.ladderFactor",    "the multigrid ladder changed"+moves},
        {"grids.raster",          "the density raster changed"+moves},
        {"grids.mesh",            "the quadrature mesh changed"+moves},
        {"grids.beckeEps",        "the Becke partition tolerance changed"+moves},
        {"xc.fit",                "the v_xc fit basis changed"+moves},
        {"xc.",                   "the v_xc route changed"+moves},
        {"coulomb.",              "the Hartree route changed"+moves},
        {"gpw.",                  "a GPW numerical tolerance changed"+moves},
        {"policy.",               "a declared CP2K-deviation route changed the Hamiltonian"+moves},
        {"ortho.",                "the basis orthogonalisation changed: functions may be dropped or kept differently"+moves},
        {"scf.kT",                "the smearing changed: the occupations are re-filled at the new temperature"+moves},
        {"basis.shellCenters",    "the basis centres moved with the atoms"+moves},
    };
    if (auto it=table.find(key); it!=table.end()) return it->second;
    std::string best;
    for (const auto& [k,v] : table)
        if (k.back()=='.' && key.rfind(k,0)==0 && k.size()>best.size()) best=k;
    return best.empty() ? std::string() : table.at(best);
}

//! Every differing entry of one class, one line each.
std::vector<std::string> Differences(const std::map<std::string,std::vector<double>>& sn,
                                     const std::map<std::string,std::vector<double>>& nn,
                                     const std::map<std::string,std::string>& ss,
                                     const std::map<std::string,std::string>& ns)
{
    std::vector<std::string> out;
    std::set<std::string> keys;
    for (const auto& [k,v] : sn) keys.insert(k);
    for (const auto& [k,v] : nn) keys.insert(k);
    for (const std::string& k : keys)
    {
        auto a=sn.find(k), b=nn.find(k);
        if      (a==sn.end()) out.push_back(k+": not in the saved state (now "+Show(b->second)+")");
        else if (b==nn.end()) out.push_back(k+": saved "+Show(a->second)+", absent from this run");
        else if (!Same(a->second, b->second)) out.push_back(k+": saved "+Show(a->second)+", now "+Show(b->second));
    }
    keys.clear();
    for (const auto& [k,v] : ss) keys.insert(k);
    for (const auto& [k,v] : ns) keys.insert(k);
    for (const std::string& k : keys)
    {
        auto a=ss.find(k), b=ns.find(k);
        const std::string sa = a==ss.end() ? "(absent)" : "'"+a->second+"'";
        const std::string sb = b==ns.end() ? "(absent)" : "'"+b->second+"'";
        if (sa!=sb) out.push_back(k+": saved "+sa+", now "+sb);
    }
    for (std::string& l : out)
        if (const std::string c=Consequence(l.substr(0, l.find(':'))); !c.empty()) l+=" -- "+c;
    return out;
}

double Displacement(const std::vector<double>& a, const std::vector<double>& b)
{
    if (a.size()!=b.size() || a.size()%3!=0) return -1.0;
    double m=0.0;
    for (size_t i=0;i<a.size();i+=3)
        m=std::max(m, std::sqrt((a[i]-b[i])*(a[i]-b[i]) + (a[i+1]-b[i+1])*(a[i+1]-b[i+1]) + (a[i+2]-b[i+2])*(a[i+2]-b[i+2])));
    return m;
}
} //anonymous namespace

double MaxDisplacement(const StateFingerprint& saved, const StateFingerprint& now)
{
    const auto sp=saved.warmNum.find("structure.positions"), np=now.warmNum.find("structure.positions");
    if (sp==saved.warmNum.end() || np==now.warmNum.end()) return 0.0;
    return std::max(0.0, Displacement(sp->second, np->second));
}

Outcome<std::vector<std::string>, RestartRefusal> CompareFingerprints(const StateFingerprint& savedAsWritten,
                                                                     const StateFingerprint& now, const FingerprintMigration& migrate)
{
    using O=Outcome<std::vector<std::string>, RestartRefusal>;
    const StateFingerprint saved=migrate ? migrate(savedAsWritten, now) : savedAsWritten;
    const std::vector<std::string> refuse=Differences(saved.refuseNum, now.refuseNum, saved.refuseStr, now.refuseStr);
    if (!refuse.empty())
    {
        std::string d="the saved state was made for a DIFFERENT run:";
        for (const std::string& r : refuse) d+="\n    "+r;
        return O::Fail({RestartRefusal::Why::Mismatch, d});
    }
    std::vector<std::string> warm=Differences(saved.warmNum, now.warmNum, saved.warmStr, now.warmStr);
    // A moved atom is ONE fact: say how far, and drop the basis-centre line that is only its consequence.
    if (const double d=MaxDisplacement(saved, now); d>1e-10)
    {
        std::erase_if(warm, [](const std::string& l){ return l.rfind("structure.positions:",0)==0 || l.rfind("basis.shellCenters:",0)==0; });
        std::ostringstream os;
        os<<"structure.positions: atoms moved, max displacement "<<std::setprecision(6)<<d<<" bohr (the basis follows)";
        warm.push_back(os.str());
    }
    return O::Ok(std::move(warm));
}

//---------------------------------------------------------------------------------------------------
//  THE BLOCK MATRICES (shared by the writer, the snapshot and the carry)
//---------------------------------------------------------------------------------------------------
namespace
{
//! A block's overlap, promoted to complex (a real block's exactly).
mat_t<dcmplx> BlockOverlap(const StateBlock& r)
{
    const size_t n=r.n();
    mat_t<dcmplx> S(n, n);
    if (r.real) { const auto sh=r.Overlap<double>(); const auto& s=sh.Ref(); for (size_t a=0;a<n;a++) for (size_t b=0;b<n;b++) S(a,b)=dcmplx(s(a,b)); }
    else        { const auto sh=r.Overlap<dcmplx>(); const auto& s=sh.Ref(); for (size_t a=0;a<n;a++) for (size_t b=0;b<n;b++) S(a,b)=s(a,b); }
    return S;
}

//! The orbitals of a block, of its basis's scalar.
template <class U> const Orbitals::TOrbitals<U>* Typed(const StateBlock& r)
{
    if (!r.orbitals) throw std::logic_error("SCFState: a block handed over without its orbitals");
    return dynamic_cast<const Orbitals::TOrbitals<U>*>(r.orbitals);
}

// One block's Σ_i w_i c_i c_i^†, held complex (a real block's promotes exactly), \a weight(i, orbital) giving w_i in the block's own
// orbital order: the physical D (w = f, exactly as TOrbital::AddDensityMatrix) or a band-resolved D (w = the caller's).
template <class U, class Weight> mat_t<dcmplx> BlockD(const Orbitals::TOrbitals<U>& os, size_t n, Weight weight)
{
    mat_t<dcmplx> D(n,n);
    for (size_t a=0;a<n;a++) for (size_t b=0;b<n;b++) D(a,b)=dcmplx(0.0);
    size_t i=0;
    for (const auto* o : os.template Iterate<Orbitals::TOrbital<U>>())
    {
        const double f=weight(i++, *o);
        if (f==0.0) continue;
        const vec_t<U>& c=o->GetCoeff();
        if (c.size()!=n) throw std::logic_error("SCFState: an orbital's coefficient count differs from its block's size");
        for (size_t a=0;a<n;a++)
            for (size_t b=0;b<n;b++)
            {
                if constexpr (std::is_same_v<U,double>) D(a,b)+=f*c[a]*c[b];
                else                                    D(a,b)+=f*c[a]*std::conj(c[b]);
            }
    }
    return D;
}
template <class Weight> mat_t<dcmplx> BlockD(const StateBlock& r, Weight weight)
{
    if (const auto* ro=Typed<double>(r); ro && r.real) return BlockD(*ro, r.n(), weight);
    if (const auto* co=Typed<dcmplx>(r); co && r.cplx) return BlockD(*co, r.n(), weight);
    throw std::logic_error("SCFState: a block's orbitals are not of its basis block's scalar");
}
mat_t<dcmplx> BlockD(const StateBlock& r)
{
    return BlockD(r, [](size_t, const Orbitals::Orbital& o){ return o.GetOccupation(); });
}

//! \a S hermitised, as the Löwdin step takes it: \f$\tfrac12(S_{ab}+S_{ba}^*)\f$ (a saved overlap is Hermitian to roundoff).
hmat_t<dcmplx> Hermitian(const mat_t<dcmplx>& S)
{
    const size_t n=S.rows();
    hmat_t<dcmplx> H(n);
    for (size_t a=0;a<n;a++) for (size_t b=a;b<n;b++) H(a,b)=0.5*(S(a,b)+std::conj(S(b,a)));
    return H;
}
} //anonymous namespace

//---------------------------------------------------------------------------------------------------
//  WRITE
//---------------------------------------------------------------------------------------------------
namespace
{
void WriteMaps(H5::Group g, const std::map<std::string,std::vector<double>>& num, const std::map<std::string,std::string>& str)
{
    for (const auto& [k,v] : num) g.Write(k, v);
    for (const auto& [k,v] : str) g.SetAttr(k, v);
}

// One block's D, C, ε, f.  C and D in C order; D = Σ_i f_i c_i c_i^† exactly as TOrbital::AddDensityMatrix.
template <class U> void WriteOrbitals(H5::Group& g, const Orbitals::TOrbitals<U>& os, size_t n)
{
    std::vector<const Orbitals::TOrbital<U>*> orbs;
    for (const auto* o : os.template Iterate<Orbitals::TOrbital<U>>()) orbs.push_back(o);
    const size_t nmo=orbs.size();
    std::vector<U> C(n*nmo), D(n*n, U(0));
    std::vector<double> eps(nmo), f(nmo);
    for (size_t i=0;i<nmo;i++)
    {
        const vec_t<U>& c=orbs[i]->GetCoeff();
        if (c.size()!=n) throw std::logic_error("WriteState: an orbital's coefficient count differs from its block's size");
        eps[i]=orbs[i]->GetEigenEnergy();
        f[i]  =orbs[i]->GetOccupation();
        for (size_t a=0;a<n;a++) C[a*nmo+i]=c[a];
        if (f[i]==0.0) continue;
        for (size_t a=0;a<n;a++)
            for (size_t b=0;b<n;b++)
            {
                if constexpr (std::is_same_v<U,double>) D[a*n+b]+=f[i]*c[a]*c[b];
                else                                    D[a*n+b]+=f[i]*c[a]*std::conj(c[b]);
            }
    }
    g.SetAttr("n",   std::int64_t(n));
    g.SetAttr("nmo", std::int64_t(nmo));
    g.Write("D",   D, {n,n});
    g.Write("C",   C, {n,nmo});
    g.Write("eps", eps);
    g.Write("f",   f);
}

// The block's overlap, in the block's own scalar (a real block's stays real on disk).
void WriteOverlap(H5::Group& g, const StateBlock& r)
{
    const size_t n=r.n();
    if (r.real)
    {
        const auto sh=r.Overlap<double>(); const auto& s=sh.Ref();
        std::vector<double> S(n*n);
        for (size_t a=0;a<n;a++) for (size_t b=0;b<n;b++) S[a*n+b]=s(a,b);
        g.Write("S", S, {n,n});
    }
    else
    {
        const auto sh=r.Overlap<dcmplx>(); const auto& s=sh.Ref();
        std::vector<dcmplx> S(n*n);
        for (size_t a=0;a<n;a++) for (size_t b=0;b<n;b++) S[a*n+b]=s(a,b);
        g.Write("S", S, {n,n});
    }
}

// THE GDM CURVATURE HISTORY (format 2.1; user ruling 2026-12-23).  One isolated writer / reader pair, shaped for StateSink
// (doc/StateSinkDesign.md): when its faces land these become GDMHistory's own Save(StateSink&) / Load(const StateSource&), names unchanged.
//   /gdmHistory                attrs model
//     blocks/<k>               attrs irrep, n, nocc, real; dataset frame (n x nocc, the block's scalar; absent for a passive block)
//     spaces/<j>               datasets blocks (int64), rho; pairs/<p>/s<i>, y<i> (the space's i-th block; absent when empty)
void WriteTangent(H5::Group& g, const std::string& name, const SCFAccelerators::BlockTangent& t)
{
    auto put=[&](const auto& m)
    {
        using U=std::decay_t<decltype(m(0,0))>;
        const size_t r=m.rows(), c=m.columns();
        if (r==0) return;
        std::vector<U> v(r*c);
        for (size_t a=0;a<r;a++) for (size_t b=0;b<c;b++) v[a*c+b]=m(a,b);
        g.Write(name, v, {r,c});
    };
    if (t.isComplex) put(t.cplx); else put(t.real);
}
void WriteGDMHistory(H5::Group h, const SCFAccelerators::GDMHistory& gdm)
{
    h.SetAttr("model", gdm.model);
    H5::Group bg=h.CreateGroup("blocks");
    for (size_t k=0;k<gdm.blocks.size();k++)
    {
        const auto& b=gdm.blocks[k];
        H5::Group g=bg.CreateGroup(std::to_string(k));
        g.SetAttr("irrep", b.irrep);
        g.SetAttr("n",     std::int64_t(b.n));
        g.SetAttr("nocc",  std::int64_t(b.nocc));
        g.SetAttr("real",  std::int64_t(b.frame.isComplex ? 0 : 1));
        WriteTangent(g, "frame", b.frame);
    }
    H5::Group sg=h.CreateGroup("spaces");
    for (size_t j=0;j<gdm.spaces.size();j++)
    {
        const auto& sp=gdm.spaces[j];
        H5::Group g=sg.CreateGroup(std::to_string(j));
        std::vector<std::int64_t> blocks(sp.blocks.begin(), sp.blocks.end());
        g.Write("blocks", blocks);
        g.Write("rho", sp.rho);
        H5::Group pg=g.CreateGroup("pairs");
        for (size_t p=0;p<sp.rho.size();p++)
        {
            H5::Group q=pg.CreateGroup(std::to_string(p));
            for (size_t i=0;i<sp.blocks.size();i++)
            {
                WriteTangent(q, "s"+std::to_string(i), sp.s.at(p).at(i));
                WriteTangent(q, "y"+std::to_string(i), sp.y.at(p).at(i));
            }
        }
    }
}

std::string UTCNow()
{
    const std::time_t t=std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
    char buf[32];
    std::strftime(buf, sizeof(buf), "%Y-%m-%dT%H:%M:%SZ", std::gmtime(&t));
    return buf;
}
} //anonymous namespace

void WriteState(const std::string& path, const std::string& kind, const StateFingerprint& fp, const StateSummary& sum,
                const std::vector<StateBlock>& blocks, const std::optional<SCFAccelerators::GDMHistory>& gdm)
{
    const std::string tmp=path+".tmp";
    {
        H5::File f=H5::File::Create(tmp);
        f.SetAttr("format",     kFormat);
        f.SetAttr("kind",       kind);
        f.SetAttr("created",    UTCNow());
        f.SetAttr("label",      sum.label);
        f.SetAttr("converged",  std::int64_t(sum.converged ? 1 : 0));
        f.SetAttr("iterations", std::int64_t(sum.iterations));
        f.SetAttr("energy",     sum.energy);
        f.SetAttr("charge",     sum.charge);
        f.SetAttr("commutator", sum.commutator);
        f.SetAttr("recipe",     sum.recipe);
        f.SetAttr("densityChange", sum.densityChange);
        {
            H5::Group g=f.CreateGroup("fingerprint");
            WriteMaps(g.CreateGroup("refuse"), fp.refuseNum, fp.refuseStr);
            WriteMaps(g.CreateGroup("warm"),   fp.warmNum,   fp.warmStr);
            WriteMaps(g.CreateGroup("record"), fp.recordNum, fp.recordStr);
        }
        H5::Group bg=f.CreateGroup("blocks");
        for (size_t b=0;b<blocks.size();b++)
        {
            const StateBlock& r=blocks[b];
            H5::Group g=bg.CreateGroup(std::to_string(b));
            g.SetAttr("ms",     std::int64_t(int(r.irrep.ms)));
            g.SetAttr("irrep",  r.Label());
            g.SetAttr("weight", r.weight);
            g.SetAttr("real",   std::int64_t(r.real ? 1 : 0));
            for (const auto& [k,v] : r.extras) g.Write(k, v);
            if      (const auto* ro=Typed<double>(r); ro && r.real) WriteOrbitals(g, *ro, r.n());
            else if (const auto* co=Typed<dcmplx>(r); co && r.cplx) WriteOrbitals(g, *co, r.n());
            else throw std::logic_error("WriteState: block "+std::to_string(b)+"'s orbitals are not of its basis block's scalar");
            WriteOverlap(g, r);
        }
        if (gdm && !gdm->spaces.empty()) WriteGDMHistory(f.CreateGroup("gdmHistory"), *gdm);
        f.Flush();
    }
    std::filesystem::rename(tmp, path);   // atomic on one filesystem: the previous state survives a crash above
}

//---------------------------------------------------------------------------------------------------
//  READ
//---------------------------------------------------------------------------------------------------
namespace
{
void ReadMaps(const H5::Group& g, std::map<std::string,std::vector<double>>& num, std::map<std::string,std::string>& str)
{
    for (const std::string& k : g.Children())  num[k]=g.ReadReal(k);
    for (const std::string& k : g.AttrNames()) str[k]=g.AttrString(k);
}
//! A state written before 2026-12-03 filed its record-only entries in a compared class, and named the engine where the component
//! convention is meant: move them, so an old file judges as a new one would.  accuracy.eps was WARM (the solid's as gpw.accuracyEps).
void RecordOnlyLegacy(StateFingerprint& fp)
{
    if (auto it=fp.refuseStr.find("basis.engine"); it!=fp.refuseStr.end())
    {
        const auto ang=fp.refuseStr.find("basis.angular");
        fp.refuseStr["basis.componentConvention"]=ComponentConvention(it->second=="libcint", ang!=fp.refuseStr.end() && ang->second=="spherical");
        fp.refuseStr.erase("basis.engine");
    }
    // The quadratureMesh rename (user 2026-12-07, "yes rename it, quadratureMesh is fine"): a state written before it names the run's
    // mesh grids.xcMesh (solid, atom) / grids.xcMeshRadial, grids.xcMeshDegree (molecule).  Same values, new names, so an old file
    // judges as a new one would; the vendored states in decks/states/ carry the old names and stay unrefreshed.
    for (auto [o, n] : {std::pair{"grids.xcMesh", "grids.mesh"}, {"grids.xcMeshRadial", "grids.meshRadial"}, {"grids.xcMeshDegree", "grids.meshDegree"}})
    {
        if (auto it=fp.warmNum.find(o); it!=fp.warmNum.end()) { fp.warmNum[n]=std::move(it->second); fp.warmNum.erase(it); }
        if (auto it=fp.warmStr.find(o); it!=fp.warmStr.end()) { fp.warmStr[n]=std::move(it->second); fp.warmStr.erase(it); }
    }
    for (const char* k : {"accuracy.eps", "gpw.accuracyEps"})
        if (auto it=fp.warmNum.find(k); it!=fp.warmNum.end()) { fp.recordNum["accuracy.eps"]=std::move(it->second); fp.warmNum.erase(it); }
    // basis.name and basis.fileChecksum were REFUSE; they are a label wherever the LMultiplets are reported (basis.shellL present).
    if (fp.refuseNum.count("basis.shellL"))
        for (const char* k : {"basis.name", "basis.fileChecksum"})
            if (auto it=fp.refuseStr.find(k); it!=fp.refuseStr.end()) { fp.recordStr[k]=std::move(it->second); fp.refuseStr.erase(it); }
}
bool IsVersionOf(const std::string& fmt, const std::string& major) {return fmt==major || fmt.rfind(major+".",0)==0;}

// The GDM history's reader (the writer's layout, above): a tangent at the block's scalar, EMPTY when absent (a passive block's).
SCFAccelerators::BlockTangent ReadTangent(const H5::Group& g, const std::string& name, bool real)
{
    if (!g.Has(name)) return real ? SCFAccelerators::BlockTangent(mat_t<double>()) : SCFAccelerators::BlockTangent(mat_t<dcmplx>());
    const std::vector<size_t> shape=g.Shape(name);
    if (shape.size()!=2) throw std::runtime_error("ReadState: gdmHistory dataset '"+name+"' is not a matrix");
    const size_t r=shape[0], c=shape[1];
    if (real)
    {
        const std::vector<double> v=g.ReadReal(name);   // THROWS on a complex dataset: a real block's history never narrows
        mat_t<double> m(r,c); for (size_t a=0;a<r;a++) for (size_t b=0;b<c;b++) m(a,b)=v[a*c+b];
        return SCFAccelerators::BlockTangent(std::move(m));
    }
    const std::vector<dcmplx> v=g.ReadComplex(name);
    mat_t<dcmplx> m(r,c); for (size_t a=0;a<r;a++) for (size_t b=0;b<c;b++) m(a,b)=v[a*c+b];
    return SCFAccelerators::BlockTangent(std::move(m));
}
SCFAccelerators::GDMHistory ReadGDMHistory(const H5::Group& h)
{
    SCFAccelerators::GDMHistory gdm;
    gdm.model=h.AttrString("model");
    const H5::Group bg=h.OpenGroup("blocks");
    for (size_t k=0; bg.Has(std::to_string(k)); ++k)
    {
        const H5::Group g=bg.OpenGroup(std::to_string(k));
        const bool real=g.AttrInt("real")!=0;
        gdm.blocks.push_back({g.AttrString("irrep"), size_t(g.AttrInt("n")), size_t(g.AttrInt("nocc")), ReadTangent(g, "frame", real)});
    }
    const H5::Group sg=h.OpenGroup("spaces");
    for (size_t j=0; sg.Has(std::to_string(j)); ++j)
    {
        const H5::Group g=sg.OpenGroup(std::to_string(j));
        SCFAccelerators::GDMHistory::Space sp;
        for (std::int64_t b : g.ReadInt("blocks"))
        {
            if (b<0 || size_t(b)>=gdm.blocks.size()) throw std::runtime_error("ReadState: gdmHistory space "+std::to_string(j)+" names a block it does not hold");
            sp.blocks.push_back(size_t(b));
        }
        sp.rho=g.ReadReal("rho");
        const H5::Group pg=g.OpenGroup("pairs");
        for (size_t p=0;p<sp.rho.size();p++)
        {
            const H5::Group q=pg.OpenGroup(std::to_string(p));
            std::vector<SCFAccelerators::BlockTangent> s, y;
            for (size_t i=0;i<sp.blocks.size();i++)
            {
                const bool real=!gdm.blocks[sp.blocks[i]].frame.isComplex;
                s.push_back(ReadTangent(q, "s"+std::to_string(i), real));
                y.push_back(ReadTangent(q, "y"+std::to_string(i), real));
            }
            sp.s.push_back(std::move(s)); sp.y.push_back(std::move(y));
        }
        gdm.spaces.push_back(std::move(sp));
    }
    return gdm;
}
} //anonymous namespace

Outcome<SavedState, RestartRefusal> ReadState(const std::string& path)
{
    using O=Outcome<SavedState, RestartRefusal>;
    auto opened=H5::File::Open(path);
    if (!opened) return O::Fail({RestartRefusal::Why::Unreadable, opened.Error()});
    H5::File f=opened.TakeValue();
    if (!f.HasAttr("format") || !f.AttrIsString("format"))
        return O::Fail({RestartRefusal::Why::Unreadable, "'"+path+"' is HDF5 but not a qchem state (no format attribute)"});
    // Any 2.x, and the solid's 1.x: the major version is the one that may break a reader, a minor version only adds OPTIONAL
    // fields (read with HasAttr first, below).
    const std::string fmt=f.AttrString("format");
    const bool solid1=IsVersionOf(fmt, kSolidFormatMajor);
    if (!solid1 && !IsVersionOf(fmt, kFormatMajor))
        return O::Fail({RestartRefusal::Why::Format, "'"+path+"' is format '"+fmt+"'; this build reads '"+kFormatMajor+".x' and '"
                        +kSolidFormatMajor+".x'"});

    // Past the format check the file CLAIMS to be ours, so a missing piece is a broken file, not a legitimate "no state" -- the H5
    // layer's throws are allowed through.
    SavedState st;
    st.path=path;
    st.kind=solid1 ? "solid" : f.AttrString("kind");
    st.summary.label      =f.AttrString("label");
    st.summary.converged  =f.AttrInt("converged")!=0;
    st.summary.iterations =size_t(f.AttrInt("iterations"));
    st.summary.energy     =f.AttrReal("energy");
    st.summary.charge     =f.AttrReal("charge");
    st.summary.commutator =f.AttrReal("commutator");
    st.summary.recipe     =f.AttrString("recipe");
    if (f.HasAttr("densityChange")) st.summary.densityChange=f.AttrReal("densityChange");   // solid 1.1 on
    {
        H5::Group g=f.OpenGroup("fingerprint");
        ReadMaps(g.OpenGroup("refuse"), st.fingerprint.refuseNum, st.fingerprint.refuseStr);
        ReadMaps(g.OpenGroup("warm"),   st.fingerprint.warmNum,   st.fingerprint.warmStr);
        if (g.Has("record")) ReadMaps(g.OpenGroup("record"), st.fingerprint.recordNum, st.fingerprint.recordStr);   // 2026-12-03 on
        st.fingerprint.warmNum.erase("blocks.real");   // representation, not physics (see AddBlocks): a state written before 2026-11-18 carries it
        RecordOnlyLegacy(st.fingerprint);
    }
    static const std::set<std::string> payload={"D","C","eps","f","S"};
    H5::Group blocks=f.OpenGroup("blocks");
    for (size_t b=0; blocks.Has(std::to_string(b)); ++b)
    {
        H5::Group g=blocks.OpenGroup(std::to_string(b));
        SavedBlock sb;
        sb.ms    =g.AttrInt("ms");
        sb.weight=g.AttrReal("weight");
        sb.real  =g.AttrInt("real")!=0;
        if (g.HasAttr("irrep")) sb.irrep=g.AttrString("irrep");
        for (const std::string& k : g.Children())
            if (!payload.count(k)) sb.extras[k]=g.ReadReal(k);    // a solid's k (1.x and 2.x alike)
        const size_t n=size_t(g.AttrInt("n"));
        auto square=[&](const char* name)
        {
            if (g.Shape(name)!=std::vector<size_t>{n,n})
                throw std::runtime_error("ReadState ("+path+"): block "+std::to_string(b)+" "+name+" is not n x n");
            const std::vector<dcmplx> v=g.ReadComplex(name);
            mat_t<dcmplx> M(n,n);
            for (size_t a=0;a<n;a++) for (size_t c=0;c<n;c++) M(a,c)=v[a*n+c];
            return M;
        };
        sb.D=square("D");
        if (g.Has("S")) sb.S=square("S");
        if (g.Has("C"))   // the orbitals WriteOrbitals wrote: C (n x nmo, C order), eps, f -- read as written, nothing derived
        {
            const std::vector<size_t> shape=g.Shape("C");
            if (shape.size()!=2 || shape[0]!=n)
                throw std::runtime_error("ReadState ("+path+"): block "+std::to_string(b)+" C is not n x nmo");
            const size_t nmo=shape[1];
            const std::vector<dcmplx> v=g.ReadComplex("C");
            sb.C=mat_t<dcmplx>(n,nmo);
            for (size_t a=0;a<n;a++) for (size_t i=0;i<nmo;i++) sb.C(a,i)=v[a*nmo+i];
            sb.eps=g.ReadReal("eps");
            sb.f  =g.ReadReal("f");
            if (sb.eps.size()!=nmo || sb.f.size()!=nmo)
                throw std::runtime_error("ReadState ("+path+"): block "+std::to_string(b)+" holds "+std::to_string(nmo)
                                         +" orbitals but "+std::to_string(sb.eps.size())+" energies and "+std::to_string(sb.f.size())+" occupations");
        }
        st.blocks.push_back(std::move(sb));
    }
    if (f.Has("gdmHistory")) st.gdmHistory=ReadGDMHistory(f.OpenGroup("gdmHistory"));   // 2.1 on
    if (st.fingerprint.refuseNum.count("blocks.n") && st.fingerprint.refuseNum["blocks.n"].size()!=st.blocks.size())
        throw std::runtime_error("ReadState ("+path+"): the fingerprint lists "
                                 +std::to_string(st.fingerprint.refuseNum["blocks.n"].size())+" blocks, the file holds "
                                 +std::to_string(st.blocks.size()));
    return O::Ok(std::move(st));
}

//---------------------------------------------------------------------------------------------------
//  SNAPSHOT, CARRY, RESTORE CHECKS
//---------------------------------------------------------------------------------------------------
namespace
{
//! The snapshot's shared walk: every block's record, its D slot from \a blockD(b, block).
template <class BlockDOf> SavedState Snapshot(const std::vector<StateBlock>& blocks, const std::string& kind, BlockDOf blockD)
{
    SavedState st;
    st.path="(in memory)";
    st.kind=kind;
    for (size_t b=0;b<blocks.size();b++)
    {
        const StateBlock& r=blocks[b];
        SavedBlock sb;
        sb.ms    =int(r.irrep.ms);
        sb.irrep =r.Label();
        sb.weight=r.weight;
        sb.real  =r.real!=nullptr;
        sb.extras=r.extras;
        sb.D     =blockD(b, r);
        sb.S     =BlockOverlap(r);
        st.blocks.push_back(std::move(sb));
    }
    return st;
}
} // anonymous namespace

SavedState SnapshotState(const std::vector<StateBlock>& blocks, const std::string& kind)
{
    return Snapshot(blocks, kind, [](size_t, const StateBlock& r){ return BlockD(r); });
}

SavedState SnapshotState(const std::vector<StateBlock>& blocks, const std::string& kind, const std::vector<rvec_t>& weights)
{
    if (weights.size()!=blocks.size())
        throw std::logic_error("SnapshotState: "+std::to_string(weights.size())+" weight lists for "+std::to_string(blocks.size())+" blocks");
    return Snapshot(blocks, kind, [&weights](size_t b, const StateBlock& r)
    {
        const rvec_t& w=weights[b];
        if (!r.orbitals || w.size()!=r.orbitals->GetNumOrbitals())
            throw std::logic_error("SnapshotState: block "+std::to_string(b)+" has "+std::to_string(r.orbitals ? r.orbitals->GetNumOrbitals() : 0)
                                   +" orbitals and "+std::to_string(w.size())+" weights");
        return BlockD(r, [&w](size_t i, const Orbitals::Orbital&){ return w[i]; });
    });
}

//---------------------------------------------------------------------------------------------------
//  WHICH SAVED BLOCK IS WHICH RUN BLOCK: by key, never by position
//---------------------------------------------------------------------------------------------------
namespace
{
bool SameK(const std::map<std::string, std::vector<double>>& a, const std::map<std::string, std::vector<double>>& b)
{
    const auto ia=a.find("k"), ib=b.find("k");
    if ((ia==a.end())!=(ib==b.end())) return false;
    if (ia==a.end()) return true;
    if (ia->second.size()!=ib->second.size()) return false;
    for (size_t i=0;i<ia->second.size();i++) if (std::fabs(ia->second[i]-ib->second[i])>1e-10) return false;   // SolidState's Same3 tolerance
    return true;
}
bool SameKey(const SavedBlock& sb, const StateBlock& r) {return sb.ms==int(r.irrep.ms) && sb.irrep==r.Label() && SameK(sb.extras, r.extras);}
bool SameKey(const StateBlock& a, const StateBlock& b) {return a.irrep.ms==b.irrep.ms && a.Label()==b.Label() && SameK(a.extras, b.extras);}
} // anonymous namespace

size_t SavedIndexFor(const SavedState& st, const std::vector<StateBlock>& blocks, size_t b)
{
    if (b>=blocks.size()) throw std::logic_error("SCFState: run block "+std::to_string(b)+" of "+std::to_string(blocks.size()));
    const bool labelled=std::all_of(st.blocks.begin(), st.blocks.end(), [](const SavedBlock& sb){return !sb.irrep.empty();});
    if (!labelled)   // a solid 1.x state: no labels to match, so its order is the one its fingerprint judged
    {
        if (b>=st.blocks.size()) throw std::logic_error("SCFState: a 1.x state has "+std::to_string(st.blocks.size())+" blocks, the run more");
        return b;
    }
    // Blocks that share a key pair in their order: run block b is the r-th of its key, so it takes the r-th saved block of that key.
    size_t rank=0;
    for (size_t a=0;a<b;a++) if (SameKey(blocks[a], blocks[b])) rank++;
    for (size_t s=0;s<st.blocks.size();s++)
        if (SameKey(st.blocks[s], blocks[b]) && rank--==0) return s;
    throw std::logic_error("SCFState: no saved block is run block "+std::to_string(b)+" (spin "+std::to_string(int(blocks[b].irrep.ms))
                           +", irrep '"+blocks[b].Label()+"') -- the fingerprint should have refused");
}

SavedState WithOverlaps(SavedState st, const std::vector<StateBlock>& blocks)
{
    if (st.blocks.size()!=blocks.size())
        throw std::logic_error("WithOverlaps: "+std::to_string(st.blocks.size())+" saved blocks for "+std::to_string(blocks.size())+" basis blocks");
    for (size_t b=0;b<blocks.size();b++)
    {
        SavedBlock& sb=st.blocks[SavedIndexFor(st, blocks, b)];
        if (sb.D.rows()!=blocks[b].n())
            throw std::logic_error("WithOverlaps: saved block "+std::to_string(b)+" is "+std::to_string(sb.D.rows())
                                   +" functions, the basis block "+std::to_string(blocks[b].n()));
        sb.S=BlockOverlap(blocks[b]);
    }
    return st;
}

void CarryToMovedAtoms(SavedState& carry, const std::vector<StateBlock>& blocks)
{
    if (blocks.size()!=carry.blocks.size())
        throw std::logic_error("CarryToMovedAtoms: the carry has "+std::to_string(carry.blocks.size())+" blocks, the basis "+std::to_string(blocks.size()));
    for (size_t b=0;b<blocks.size();b++)
    {
        SavedBlock& sb=carry.blocks[SavedIndexFor(carry, blocks, b)];
        if (sb.D.rows()!=blocks[b].n())
            throw std::logic_error("CarryToMovedAtoms: block "+std::to_string(b)+" has "+std::to_string(sb.D.rows())+" functions, the basis "
                                   +std::to_string(blocks[b].n()));
        sb.S=BlockOverlap(blocks[b]);   // D stays: its AO coefficients follow their atoms
    }
}

void LowdinCarry(SavedState& carry, const std::vector<StateBlock>& blocks)
{
    if (blocks.size()!=carry.blocks.size())
        throw std::logic_error("LowdinCarry: the carry has "+std::to_string(carry.blocks.size())+" blocks, the basis "+std::to_string(blocks.size()));
    for (size_t b=0;b<blocks.size();b++)
    {
        SavedBlock& sb=carry.blocks[SavedIndexFor(carry, blocks, b)];
        const size_t n=blocks[b].n();
        if (sb.S.rows()!=n || sb.D.rows()!=n)
            throw std::logic_error("LowdinCarry: block "+std::to_string(b)+" has no saved overlap of its size (a solid 1.x file has none)");
        const mat_t<dcmplx> Snew=BlockOverlap(blocks[b]);
        const mat_t<dcmplx> A=ChargeDensity::LowdinFrame<dcmplx>(Hermitian(sb.S), Hermitian(Snew));   // the one Löwdin step (the density's MoveOnto takes it too)
        sb.D=A*sb.D*blazem::ctrans(A);
        sb.S=Snew;   // the carry now lives on the new basis
    }
}

void CarryOnto(SavedState& carry, const std::vector<StateBlock>& blocks, CarryRule rule)
{
    switch (rule)
    {
        case CarryRule::AO:     CarryToMovedAtoms(carry, blocks); return;
        case CarryRule::Lowdin: LowdinCarry(carry, blocks);       return;
    }
    throw std::logic_error("CarryOnto: an unknown CarryRule");
}


double Electrons(const SavedState& st, const std::vector<StateBlock>& blocks)
{
    if (blocks.size()!=st.blocks.size()) throw std::logic_error("SCFState::Electrons: the block counts differ");
    double N=0.0;
    for (size_t b=0;b<blocks.size();b++)
    {
        const mat_t<dcmplx> S=BlockOverlap(blocks[b]);
        const mat_t<dcmplx>& D=st.blocks[SavedIndexFor(st, blocks, b)].D;
        if (D.rows()!=S.rows()) throw std::logic_error("SCFState::Electrons: block "+std::to_string(b)+"'s sizes differ");
        double tr=0.0;
        for (size_t a=0;a<D.rows();a++) for (size_t c=0;c<D.rows();c++) tr+=(D(a,c)*S(c,a)).real();
        N+=blocks[b].weight*tr;
    }
    return N;
}

Outcome<std::vector<mat_t<dcmplx>>, RestartRefusal> CheckedBlockDensities(const SavedState& st, const std::vector<StateBlock>& blocks)
{
    using O=Outcome<std::vector<mat_t<dcmplx>>, RestartRefusal>;
    // The fingerprint comparison has already judged these; a disagreement HERE means the fingerprint is missing an entry that
    // matters -- a defect in the code, not the caller's input.
    if (blocks.size()!=st.blocks.size())
        throw std::logic_error("SCFState restore: "+std::to_string(st.blocks.size())+" saved blocks for "+std::to_string(blocks.size())
                               +" in this run -- the fingerprint should have refused");
    std::vector<mat_t<dcmplx>> out;
    for (size_t b=0;b<blocks.size();b++)
    {
        const StateBlock& r=blocks[b];
        const SavedBlock& sb=st.blocks[SavedIndexFor(st, blocks, b)];
        const size_t n=r.n();
        if (sb.D.rows()!=n || sb.ms!=int(r.irrep.ms))
            throw std::logic_error("SCFState restore: block "+std::to_string(b)+" does not match this run's -- the fingerprint should have refused");
        if (r.real)
        {
            // NARROWING: a complex-saved TRIM block restarting REAL.  Exact only when Im D is zero to ROUND-OFF (a phase-invariant
            // D = sum f c c^H of a real Hamiltonian's eigenvectors is real to that); anything larger is a state the real block cannot
            // hold, REFUSED, never cast (user ruling 2026-11-18).  Widening (a real-saved block restarting complex) is always exact.
            double imax=0.0, scale=1.0;
            for (size_t a=0;a<n;a++) for (size_t c=0;c<n;c++) {imax=qchem::NanMax(imax, std::fabs(sb.D(a,c).imag())); scale=qchem::NanMax(scale, std::abs(sb.D(a,c)));}
            if (!(imax<=1e-12*scale))   // written so a NaN saved D is refused too (D-NAN-SWALLOW-PROD)
                return O::Fail({RestartRefusal::Why::Realness, "block "+std::to_string(b)+" restarts REAL but its saved D has |Im D| up to "
                                +std::to_string(imax)+" (a run that plans a response builds complex blocks; or resave)"});
        }
        mat_t<dcmplx> D(n,n);
        for (size_t a=0;a<n;a++)
        {
            D(a,a)=dcmplx(sb.D(a,a).real(), 0.0);
            for (size_t c=a+1;c<n;c++) { D(a,c)=0.5*(sb.D(a,c)+std::conj(sb.D(c,a))); D(c,a)=std::conj(D(a,c)); }
        }
        if (r.real) for (size_t a=0;a<n;a++) for (size_t c=0;c<n;c++) D(a,c)=dcmplx(D(a,c).real(), 0.0);
        out.push_back(std::move(D));
    }
    return O::Ok(std::move(out));
}

Outcome<BlockedMatrix, RestartRefusal> CheckedBlockedDensity(const SavedState& st, const std::vector<StateBlock>& blocks)
{
    using O=Outcome<BlockedMatrix, RestartRefusal>;
    auto D=CheckedBlockDensities(st, blocks);
    if (!D) return O::Fail(D.Error());
    BlockedMatrix out;
    for (size_t b=0;b<blocks.size();b++)
    {
        const StateBlock& r=blocks[b];
        const mat_t<dcmplx>& M=(*D)[b];   // run-block order: CheckedBlockDensities paired each run block with its saved one by key
        if (out.Has(r.irrep))   // two run blocks never share an irrep (the term caches key on it): a repeat is a broken invariant
            throw std::logic_error("CheckedBlockedDensity: two run blocks carry irrep "+r.irrep.Label());
        const double w=r.weight;
        const size_t n=r.n();
        if (r.real)
        {
            hmat_t<double> h(n);
            for (size_t a=0;a<n;a++) for (size_t c=a;c<n;c++) h(a,c)=w*M(a,c).real();
            out.Of<double>()[r.irrep]=std::move(h);
        }
        else
        {
            hmat_t<dcmplx> h(n);
            for (size_t a=0;a<n;a++) for (size_t c=a;c<n;c++) h(a,c)=w*M(a,c);
            out.Of<dcmplx>()[r.irrep]=std::move(h);
        }
    }
    return O::Ok(std::move(out));
}

} //namespace qchem
