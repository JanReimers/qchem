// File: SCFAccelerator/Imp/GDMHistoryState.C  The GDM history's saver and loader (layout at the declaration, GDMHistoryState.C).
module qchem.SCFAccelerator.GDMHistoryState;
import std.compat;

namespace qchem::SCFAccelerators
{
namespace
{
std::string Key(size_t i) {return std::to_string(i);}

void SaveTangent(StateSink& s, const std::string& name, const BlockTangent& t)
{
    if (t.isComplex) { if (t.cplx.rows()>0) s.Write(name, t.cplx); }
    else             { if (t.real.rows()>0) s.Write(name, t.real); }
}
//! A tangent at the block's scalar; EMPTY when absent (a passive block's).
BlockTangent LoadTangent(const StateSource& s, const std::string& name, bool real)
{
    if (!s.Has(name)) return real ? BlockTangent(mat_t<double>()) : BlockTangent(mat_t<dcmplx>());
    if (s.Shape(name).size()!=2) throw std::runtime_error("LoadGDMHistory: dataset '"+name+"' is not a matrix");
    if (real) return BlockTangent(s.ReadRealMatrix(name));   // THROWS on a complex dataset
    if (!s.IsComplex(name)) throw std::runtime_error("LoadGDMHistory: dataset '"+name+"' of a complex block is real");
    return BlockTangent(s.ReadComplexMatrix(name));
}
} //anonymous namespace

void Save(const GDMHistory& gdm, StateSink& sink)
{
    sink.SetAttr("model", gdm.model);
    const auto bs=sink.Open("blocks");
    for (const auto& [k,b] : std::views::enumerate(gdm.blocks))
    {
        const auto g=bs->Open(Key(size_t(k)));
        g->SetAttr("irrep", b.irrep);
        g->SetAttr("n",     std::int64_t(b.n));
        g->SetAttr("nocc",  std::int64_t(b.nocc));
        g->SetAttr("real",  std::int64_t(b.frame.isComplex ? 0 : 1));
        SaveTangent(*g, "frame", b.frame);
    }
    const auto ss=sink.Open("spaces");
    for (const auto& [j,sp] : std::views::enumerate(gdm.spaces))
    {
        const auto g=ss->Open(Key(size_t(j)));
        g->Write("blocks", std::vector<std::int64_t>(sp.blocks.begin(), sp.blocks.end()));
        rvec_t rho(sp.rho.size());
        for (const auto& [p,r] : std::views::enumerate(sp.rho)) rho[size_t(p)]=r;
        g->Write("rho", rho);
        const auto ps=g->Open("pairs");
        for (size_t p=0;p<sp.rho.size();p++)
        {
            const auto q=ps->Open(Key(p));
            for (size_t i=0;i<sp.blocks.size();i++)
            {
                SaveTangent(*q, "s"+Key(i), sp.s.at(p).at(i));
                SaveTangent(*q, "y"+Key(i), sp.y.at(p).at(i));
            }
        }
    }
}

GDMHistory LoadGDMHistory(const StateSource& src)
{
    GDMHistory gdm;
    gdm.model=src.AttrString("model");
    const auto bs=src.Open("blocks");
    for (size_t k=0; bs->Has(Key(k)); ++k)
    {
        const auto g=bs->Open(Key(k));
        const bool real=g->AttrInt("real")!=0;
        gdm.blocks.push_back({g->AttrString("irrep"), size_t(g->AttrInt("n")), size_t(g->AttrInt("nocc")), LoadTangent(*g, "frame", real)});
    }
    const auto ss=src.Open("spaces");
    for (size_t j=0; ss->Has(Key(j)); ++j)
    {
        const auto g=ss->Open(Key(j));
        GDMHistory::Space sp;
        for (std::int64_t b : g->ReadInt("blocks"))
        {
            if (b<0 || size_t(b)>=gdm.blocks.size())
                throw std::runtime_error("LoadGDMHistory: space "+Key(j)+" names a block it does not hold");
            sp.blocks.push_back(size_t(b));
        }
        const rvec_t rho=g->ReadRealVector("rho");
        sp.rho.assign(rho.begin(), rho.end());
        const auto ps=g->Open("pairs");
        for (size_t p=0;p<sp.rho.size();p++)
        {
            const auto q=ps->Open(Key(p));
            std::vector<BlockTangent> s, y;
            for (size_t i=0;i<sp.blocks.size();i++)
            {
                const bool real=!gdm.blocks[sp.blocks[i]].frame.isComplex;
                s.push_back(LoadTangent(*q, "s"+Key(i), real));
                y.push_back(LoadTangent(*q, "y"+Key(i), real));
            }
            sp.s.push_back(std::move(s)); sp.y.push_back(std::move(y));
        }
        gdm.spaces.push_back(std::move(sp));
    }
    return gdm;
}
} //namespace qchem::SCFAccelerators
