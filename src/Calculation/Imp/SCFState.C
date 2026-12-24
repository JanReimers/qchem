// File: Calculation/Imp/SCFState.C  The saved SCF state every kind shares: the base fingerprint, the comparison, the framing,
// the writer and reader, the Löwdin carry and the restore checks.  (Moved out of Imp/SolidState.C, 2026-11-09, V-FACADE-STATE.)
module qchem.SCFState;
import std.compat;

import qchem.StateSink.HDF5;   // the saved-state file: the HDF5 driver of the StateSink faces (doc/StateSinkDesign.md step 1)
import qchem.SCFAccelerator.GDMHistoryState;   // the GDM history saves and loads itself (the /gdmHistory scope, format 2.1)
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
//  ONE SAVED MATRIX AT ITS BLOCK'S SCALAR (SavedMatrix)
//---------------------------------------------------------------------------------------------------
SavedMatrix::SavedMatrix(mat_t<double> m) : itsHeld(Held::Real),    itsReal(std::move(m)) {}
SavedMatrix::SavedMatrix(mat_t<dcmplx> m) : itsHeld(Held::Complex), itsComplex(std::move(m)) {}

size_t SavedMatrix::rows() const
{
    switch (itsHeld)
    {
        case Held::None:    return 0;
        case Held::Real:    return itsReal.rows();
        case Held::Complex: return itsComplex.rows();
    }
    throw std::logic_error("SavedMatrix: an unknown realization");
}
size_t SavedMatrix::columns() const
{
    switch (itsHeld)
    {
        case Held::None:    return 0;
        case Held::Real:    return itsReal.columns();
        case Held::Complex: return itsComplex.columns();
    }
    throw std::logic_error("SavedMatrix: an unknown realization");
}
dcmplx SavedMatrix::operator()(size_t i, size_t j) const
{
    switch (itsHeld)
    {
        case Held::None:    break;
        case Held::Real:    return dcmplx(itsReal(i,j));
        case Held::Complex: return itsComplex(i,j);
    }
    throw std::logic_error("SavedMatrix: an element of an empty matrix");
}
std::string SavedMatrix::HeldName() const
{
    switch (itsHeld)
    {
        case Held::None:    return "nothing";
        case Held::Real:    return "a real one";
        case Held::Complex: return "a complex one";
    }
    return "?";
}
SavedMatrix SavedMatrix::Weighted(const std::function<double(size_t,size_t)>& w) const
{
    auto scaled=[&w](auto m)
    {
        for (size_t a=0;a<m.rows();a++) for (size_t c=0;c<m.columns();c++) m(a,c)*=w(a,c);
        return SavedMatrix(std::move(m));
    };
    switch (itsHeld)
    {
        case Held::None:    return SavedMatrix();
        case Held::Real:    return scaled(itsReal);
        case Held::Complex: return scaled(itsComplex);
    }
    throw std::logic_error("SavedMatrix: an unknown realization");
}
bool operator==(const SavedMatrix& a, const SavedMatrix& b)
{
    if (a.itsHeld!=b.itsHeld || a.rows()!=b.rows() || a.columns()!=b.columns()) return false;
    for (size_t i=0;i<a.rows();i++)
        for (size_t j=0;j<a.columns();j++)
        {
            if (a.itsHeld==SavedMatrix::Held::Real ? a.itsReal(i,j)!=b.itsReal(i,j) : a.itsComplex(i,j)!=b.itsComplex(i,j)) return false;
        }
    return true;
}

double ReTrace(const SavedMatrix& A, const SavedMatrix& B)
{
    const size_t n=A.rows(), m=A.columns();
    if (B.rows()!=m || B.columns()!=n)
        throw std::logic_error("ReTrace: a "+std::to_string(n)+" x "+std::to_string(m)+" times a "+std::to_string(B.rows())+" x "
                               +std::to_string(B.columns()));
    using H=SavedMatrix::Held;
    double t=0.0;
    if (A.itsHeld==H::Real && B.itsHeld==H::Real)   // real arithmetic: the same sum, term for term, as the complex one at zero imaginary part
        for (size_t i=0;i<n;i++) for (size_t j=0;j<m;j++) t+=A.itsReal(i,j)*B.itsReal(j,i);
    else
        for (size_t i=0;i<n;i++) for (size_t j=0;j<m;j++) t+=(A(i,j)*B(j,i)).real();
    return t;
}

SavedMatrix BandDensity(const SavedMatrix& C, const rvec_t& w)
{
    if (w.size()!=C.columns())
        throw std::logic_error("BandDensity: "+std::to_string(w.size())+" weights for "+std::to_string(C.columns())+" orbitals");
    auto band=[&w](const auto& c)
    {
        using U=std::remove_cvref_t<decltype(c(0,0))>;
        const size_t n=c.rows();
        mat_t<U> D(n,n);
        for (size_t a=0;a<n;a++) for (size_t b=0;b<n;b++) D(a,b)=U(0.0);
        for (size_t i=0;i<c.columns();i++)
        {
            if (w[i]==0.0) continue;
            for (size_t a=0;a<n;a++)
                for (size_t b=0;b<n;b++)
                {
                    if constexpr (std::is_same_v<U,double>) D(a,b)+=w[i]*c(a,i)*c(b,i);
                    else                                    D(a,b)+=w[i]*c(a,i)*std::conj(c(b,i));
                }
        }
        return SavedMatrix(std::move(D));
    };
    switch (C.itsHeld)
    {
        case SavedMatrix::Held::None:    return SavedMatrix();
        case SavedMatrix::Held::Real:    return band(C.itsReal);
        case SavedMatrix::Held::Complex: return band(C.itsComplex);
    }
    throw std::logic_error("BandDensity: an unknown realization");
}

//---------------------------------------------------------------------------------------------------
//  THE BLOCK MATRICES (shared by the writer, the snapshot and the carry)
//---------------------------------------------------------------------------------------------------
namespace
{
//! A block's overlap, at the block's own scalar.
SavedMatrix BlockOverlap(const StateBlock& r)
{
    if (r.real) return SavedMatrix(mat_t<double>(r.Overlap<double>().Ref()));
    return SavedMatrix(mat_t<dcmplx>(r.Overlap<dcmplx>().Ref()));
}

//! The orbitals of a block, of its basis's scalar.
template <class U> const Orbitals::TOrbitals<U>* Typed(const StateBlock& r)
{
    if (!r.orbitals) throw std::logic_error("SCFState: a block handed over without its orbitals");
    return dynamic_cast<const Orbitals::TOrbitals<U>*>(r.orbitals);
}

// One block's Σ_i w_i c_i c_i^†, at the block's own scalar, \a weight(i, orbital) giving w_i in the block's own orbital order: the
// physical D (w = f, exactly as TOrbital::AddDensityMatrix) or a band-resolved D (w = the caller's).
template <class U, class Weight> SavedMatrix BlockD(const Orbitals::TOrbitals<U>& os, size_t n, Weight weight)
{
    mat_t<U> D(n,n);
    for (size_t a=0;a<n;a++) for (size_t b=0;b<n;b++) D(a,b)=U(0.0);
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
    return SavedMatrix(std::move(D));
}
template <class Weight> SavedMatrix BlockD(const StateBlock& r, Weight weight)
{
    if (const auto* ro=Typed<double>(r); ro && r.real) return BlockD(*ro, r.n(), weight);
    if (const auto* co=Typed<dcmplx>(r); co && r.cplx) return BlockD(*co, r.n(), weight);
    throw std::logic_error("SCFState: a block's orbitals are not of its basis block's scalar");
}
SavedMatrix BlockD(const StateBlock& r)
{
    return BlockD(r, [](size_t, const Orbitals::Orbital& o){ return o.GetOccupation(); });
}

//! \a S hermitised, as the Löwdin step takes it: \f$\tfrac12(S_{ab}+S_{ba}^*)\f$ (a saved overlap is Hermitian to roundoff).
template <class U> hmat_t<U> Hermitian(const mat_t<U>& S)
{
    const size_t n=S.rows();
    hmat_t<U> H(n);
    for (size_t a=0;a<n;a++)
        for (size_t b=a;b<n;b++)
        {
            if constexpr (std::is_same_v<U,double>) H(a,b)=0.5*(S(a,b)+S(b,a));
            else                                    H(a,b)=0.5*(S(a,b)+std::conj(S(b,a)));
        }
    return H;
}
} //anonymous namespace

//---------------------------------------------------------------------------------------------------
//  WRITE
//---------------------------------------------------------------------------------------------------
namespace
{
std::vector<double> StdVector(const rvec_t& v)
{
    std::vector<double> r(v.size());
    for (size_t i=0;i<v.size();i++) r[i]=v[i];
    return r;
}
rvec_t Rvec(const std::vector<double>& v)
{
    rvec_t r(v.size());
    for (size_t i=0;i<v.size();i++) r[i]=v[i];
    return r;
}
void WriteMaps(StateSink& g, const std::map<std::string,std::vector<double>>& num, const std::map<std::string,std::string>& str)
{
    for (const auto& [k,v] : num) g.Write(k, Rvec(v));
    for (const auto& [k,v] : str) g.SetAttr(k, v);
}

// One block's D, C, ε, f.  D = Σ_i f_i c_i c_i^† exactly as TOrbital::AddDensityMatrix; the sink puts C and D on disk in C order.
template <class U> void WriteOrbitals(StateSink& g, const Orbitals::TOrbitals<U>& os, size_t n)
{
    std::vector<const Orbitals::TOrbital<U>*> orbs;
    for (const auto* o : os.template Iterate<Orbitals::TOrbital<U>>()) orbs.push_back(o);
    const size_t nmo=orbs.size();
    mat_t<U> C(n, nmo), D(n, n);
    for (size_t a=0;a<n;a++) for (size_t b=0;b<n;b++) D(a,b)=U(0);
    rvec_t eps(nmo), f(nmo);
    for (size_t i=0;i<nmo;i++)
    {
        const vec_t<U>& c=orbs[i]->GetCoeff();
        if (c.size()!=n) throw std::logic_error("WriteState: an orbital's coefficient count differs from its block's size");
        eps[i]=orbs[i]->GetEigenEnergy();
        f[i]  =orbs[i]->GetOccupation();
        for (size_t a=0;a<n;a++) C(a,i)=c[a];
        if (f[i]==0.0) continue;
        for (size_t a=0;a<n;a++)
            for (size_t b=0;b<n;b++)
            {
                if constexpr (std::is_same_v<U,double>) D(a,b)+=f[i]*c[a]*c[b];
                else                                    D(a,b)+=f[i]*c[a]*std::conj(c[b]);
            }
    }
    g.SetAttr("n",   std::int64_t(n));
    g.SetAttr("nmo", std::int64_t(nmo));
    g.Write("D",   D);
    g.Write("C",   C);
    g.Write("eps", eps);
    g.Write("f",   f);
}

// The block's overlap, in the block's own scalar (a real block's stays real on disk).
template <class U> void WriteOverlap(StateSink& g, const StateBlock& r)
{
    const size_t n=r.n();
    const auto sh=r.Overlap<U>(); const auto& s=sh.Ref();
    mat_t<U> S(n, n);
    for (size_t a=0;a<n;a++) for (size_t b=0;b<n;b++) S(a,b)=s(a,b);
    g.Write("S", S);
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
        const auto file=H5StateSink::CreateFile(tmp);
        StateSink& f=*file;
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
            const auto g=f.Open("fingerprint");
            WriteMaps(*g->Open("refuse"), fp.refuseNum, fp.refuseStr);
            WriteMaps(*g->Open("warm"),   fp.warmNum,   fp.warmStr);
            WriteMaps(*g->Open("record"), fp.recordNum, fp.recordStr);
        }
        const auto bg=f.Open("blocks");
        for (size_t b=0;b<blocks.size();b++)
        {
            const StateBlock& r=blocks[b];
            const auto g=bg->Open(std::to_string(b));
            g->SetAttr("ms",     std::int64_t(int(r.irrep.ms)));
            g->SetAttr("irrep",  r.Label());
            g->SetAttr("weight", r.weight);
            g->SetAttr("real",   std::int64_t(r.real ? 1 : 0));
            for (const auto& [k,v] : r.extras) g->Write(k, Rvec(v));
            if      (const auto* ro=Typed<double>(r); ro && r.real) { WriteOrbitals(*g, *ro, r.n()); WriteOverlap<double>(*g, r); }
            else if (const auto* co=Typed<dcmplx>(r); co && r.cplx) { WriteOrbitals(*g, *co, r.n()); WriteOverlap<dcmplx>(*g, r); }
            else throw std::logic_error("WriteState: block "+std::to_string(b)+"'s orbitals are not of its basis block's scalar");
        }
        if (gdm && !gdm->spaces.empty()) SCFAccelerators::Save(*gdm, *f.Open("gdmHistory"));
    }   // every scope, then the file, closes here (the file flushes on close)
    std::filesystem::rename(tmp, path);   // atomic on one filesystem: the previous state survives a crash above
}

namespace
{
//! A 2-D dataset at the scalar it was WRITTEN in: a real block's D, S and C stay real (no promotion on the way in, StateSinkDesign §5).  A
//! state written before the writer kept each block's scalar holds a real block's datasets complex: those read complex, and the restore's
//! realness check (\c CheckedBlockDensities) narrows them.
SavedMatrix ReadAsWritten(const StateSource& g, const std::string& name)
{
    if (g.IsComplex(name)) return SavedMatrix(g.ReadComplexMatrix(name));
    return SavedMatrix(mat_t<double>(g.ReadRealMatrix(name)));
}
} // anonymous namespace

//---------------------------------------------------------------------------------------------------
//  READ
//---------------------------------------------------------------------------------------------------
namespace
{
void ReadMaps(const StateSource& g, std::map<std::string,std::vector<double>>& num, std::map<std::string,std::string>& str)
{
    for (const std::string& k : g.Children())  num[k]=StdVector(g.ReadRealVector(k));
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

} //anonymous namespace

Outcome<SavedState, RestartRefusal> ReadState(const std::string& path)
{
    using O=Outcome<SavedState, RestartRefusal>;
    auto opened=H5StateSource::OpenFile(path);
    if (!opened) return O::Fail({RestartRefusal::Why::Unreadable, opened.Error()});
    const auto file=opened.TakeValue();
    const StateSource& f=*file;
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
        const auto g=f.Open("fingerprint");
        ReadMaps(*g->Open("refuse"), st.fingerprint.refuseNum, st.fingerprint.refuseStr);
        ReadMaps(*g->Open("warm"),   st.fingerprint.warmNum,   st.fingerprint.warmStr);
        if (g->Has("record")) ReadMaps(*g->Open("record"), st.fingerprint.recordNum, st.fingerprint.recordStr);   // 2026-12-03 on
        st.fingerprint.warmNum.erase("blocks.real");   // representation, not physics (see AddBlocks): a state written before 2026-11-18 carries it
        RecordOnlyLegacy(st.fingerprint);
    }
    static const std::set<std::string> payload={"D","C","eps","f","S"};
    const auto blocks=f.Open("blocks");
    for (size_t b=0; blocks->Has(std::to_string(b)); ++b)
    {
        const auto blk=blocks->Open(std::to_string(b));
        const StateSource& g=*blk;
        SavedBlock sb;
        sb.ms    =g.AttrInt("ms");
        sb.weight=g.AttrReal("weight");
        sb.real  =g.AttrInt("real")!=0;
        if (g.HasAttr("irrep")) sb.irrep=g.AttrString("irrep");
        for (const std::string& k : g.Children())
            if (!payload.count(k)) sb.extras[k]=StdVector(g.ReadRealVector(k));    // a solid's k (1.x and 2.x alike)
        const size_t n=size_t(g.AttrInt("n"));
        auto square=[&](const char* name)
        {
            if (g.Shape(name)!=std::vector<size_t>{n,n})
                throw std::runtime_error("ReadState ("+path+"): block "+std::to_string(b)+" "+name+" is not n x n");
            return ReadAsWritten(g, name);
        };
        sb.D=square("D");
        if (g.Has("S")) sb.S=square("S");
        if (g.Has("C"))   // the orbitals WriteOrbitals wrote: C (n x nmo), eps, f -- read as written, nothing derived
        {
            const std::vector<size_t> shape=g.Shape("C");
            if (shape.size()!=2 || shape[0]!=n)
                throw std::runtime_error("ReadState ("+path+"): block "+std::to_string(b)+" C is not n x nmo");
            const size_t nmo=shape[1];
            sb.C=ReadAsWritten(g, "C");
            sb.eps=StdVector(g.ReadRealVector("eps"));
            sb.f  =StdVector(g.ReadRealVector("f"));
            if (sb.eps.size()!=nmo || sb.f.size()!=nmo)
                throw std::runtime_error("ReadState ("+path+"): block "+std::to_string(b)+" holds "+std::to_string(nmo)
                                         +" orbitals but "+std::to_string(sb.eps.size())+" energies and "+std::to_string(sb.f.size())+" occupations");
        }
        st.blocks.push_back(std::move(sb));
    }
    if (f.Has("gdmHistory")) st.gdmHistory=SCFAccelerators::LoadGDMHistory(*f.Open("gdmHistory"));   // 2.1 on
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
        SavedMatrix Snew=BlockOverlap(blocks[b]);
        // The one Löwdin step (the density's MoveOnto takes it too), in real arithmetic when the saved D, the saved S and the new S are
        // all real; else in complex (a real piece promotes exactly; a complex D bound for a real block is judged on restore).
        auto move=[&]<class U>()
        {
            const mat_t<U> A=ChargeDensity::LowdinFrame<U>(Hermitian(sb.S.As<U>()), Hermitian(Snew.As<U>()));
            if constexpr (std::is_same_v<U,double>) return SavedMatrix(mat_t<double>(A*sb.D.As<double>()*blaze::trans(A)));
            else                                    return SavedMatrix(mat_t<dcmplx>(A*sb.D.As<dcmplx>()*blazem::ctrans(A)));
        };
        const bool allReal=sb.D.HoldsReal() && sb.S.HoldsReal() && Snew.HoldsReal();
        sb.D=allReal ? move.template operator()<double>() : move.template operator()<dcmplx>();
        sb.S=std::move(Snew);   // the carry now lives on the new basis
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
        const SavedMatrix S=BlockOverlap(blocks[b]);
        const SavedMatrix& D=st.blocks[SavedIndexFor(st, blocks, b)].D;
        if (D.rows()!=S.rows()) throw std::logic_error("SCFState::Electrons: block "+std::to_string(b)+"'s sizes differ");
        N+=blocks[b].weight*ReTrace(D, S);
    }
    return N;
}

Outcome<std::vector<SavedMatrix>, RestartRefusal> CheckedBlockDensities(const SavedState& st, const std::vector<StateBlock>& blocks)
{
    using O=Outcome<std::vector<SavedMatrix>, RestartRefusal>;
    // The fingerprint comparison has already judged these; a disagreement HERE means the fingerprint is missing an entry that
    // matters -- a defect in the code, not the caller's input.
    if (blocks.size()!=st.blocks.size())
        throw std::logic_error("SCFState restore: "+std::to_string(st.blocks.size())+" saved blocks for "+std::to_string(blocks.size())
                               +" in this run -- the fingerprint should have refused");
    std::vector<SavedMatrix> out;
    for (size_t b=0;b<blocks.size();b++)
    {
        const StateBlock& r=blocks[b];
        const SavedBlock& sb=st.blocks[SavedIndexFor(st, blocks, b)];
        const size_t n=r.n();
        if (sb.D.rows()!=n || sb.D.columns()!=n || sb.ms!=int(r.irrep.ms))
            throw std::logic_error("SCFState restore: block "+std::to_string(b)+" does not match this run's -- the fingerprint should have refused");
        if (!r.real)   // a complex run block: the saved D hermitised, a real save promoted exactly (widening is always exact)
        {
            const mat_t<dcmplx> S=sb.D.As<dcmplx>();
            mat_t<dcmplx> D(n,n);
            for (size_t a=0;a<n;a++)
            {
                D(a,a)=dcmplx(S(a,a).real(), 0.0);
                for (size_t c=a+1;c<n;c++) { D(a,c)=0.5*(S(a,c)+std::conj(S(c,a))); D(c,a)=std::conj(D(a,c)); }
            }
            out.push_back(SavedMatrix(std::move(D)));
            continue;
        }
        // A REAL run block.  A real save stays real, never promoted.  A complex save (a TRIM block saved complex) NARROWS: exact only when
        // Im D is zero to ROUND-OFF (a phase-invariant D = sum f c c^H of a real Hamiltonian's eigenvectors is real to that); anything
        // larger is a state the real block cannot hold, REFUSED, never cast (user ruling 2026-11-18).
        if (!sb.D.HoldsReal())
        {
            double imax=0.0, scale=1.0;
            for (size_t a=0;a<n;a++) for (size_t c=0;c<n;c++) {imax=qchem::NanMax(imax, std::fabs(sb.D(a,c).imag())); scale=qchem::NanMax(scale, std::abs(sb.D(a,c)));}
            if (!(imax<=1e-12*scale))   // written so a NaN saved D is refused too (D-NAN-SWALLOW-PROD)
                return O::Fail({RestartRefusal::Why::Realness, "block "+std::to_string(b)+" restarts REAL but its saved D has |Im D| up to "
                                +std::to_string(imax)+" (a run that plans a response builds complex blocks; or resave)"});
        }
        mat_t<double> D(n,n);
        for (size_t a=0;a<n;a++)
        {
            D(a,a)=sb.D(a,a).real();
            for (size_t c=a+1;c<n;c++) { D(a,c)=0.5*(sb.D(a,c).real()+sb.D(c,a).real()); D(c,a)=D(a,c); }
        }
        out.push_back(SavedMatrix(std::move(D)));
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
        const SavedMatrix& M=(*D)[b];   // run-block order: CheckedBlockDensities paired each run block with its saved one by key
        if (out.Has(r.irrep))   // two run blocks never share an irrep (the term caches key on it): a repeat is a broken invariant
            throw std::logic_error("CheckedBlockedDensity: two run blocks carry irrep "+r.irrep.Label());
        const double w=r.weight;
        const size_t n=r.n();
        if (r.real)
        {
            hmat_t<double> h(n);
            const mat_t<double>& m=M.Of<double>();   // CheckedBlockDensities hands a real run block its D real
            for (size_t a=0;a<n;a++) for (size_t c=a;c<n;c++) h(a,c)=w*m(a,c);
            out.Of<double>()[r.irrep]=std::move(h);
        }
        else
        {
            hmat_t<dcmplx> h(n);
            const mat_t<dcmplx>& m=M.Of<dcmplx>();
            for (size_t a=0;a<n;a++) for (size_t c=a;c<n;c++) h(a,c)=w*m(a,c);
            out.Of<dcmplx>()[r.irrep]=std::move(h);
        }
    }
    return O::Ok(std::move(out));
}

} //namespace qchem
