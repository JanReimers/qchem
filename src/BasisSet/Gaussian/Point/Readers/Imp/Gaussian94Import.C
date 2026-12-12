// File: BasisSet/Gaussian/Point/Readers/Imp/Gaussian94Import.C  The translator itself (see the interface for what it rewrites).
module qchem.BasisSet.Gaussian.Point.Readers.Gaussian94Import;
import std.compat;
import qchem.PeriodicTable;

namespace qchem::BasisSet::Gaussian
{
namespace
{
constexpr const char* kLabels = "SPDFGHI";   //!< the angular labels the Gaussian94Reader builds (l = 0..6)

std::vector<std::string> Tokens(const std::string& line)
{
    std::istringstream is(line);
    std::vector<std::string> t;
    for (std::string w; is >> w;) t.push_back(w);
    return t;
}

//! A Fortran real ("1.30D+01", "0.5D-3") as C text ("1.30E+01"); false when it is not a number.
bool CNumber(std::string s, std::string& out)
{
    for (char& c : s) if (c=='D' || c=='d') c='E';
    char* end=nullptr;
    (void)std::strtod(s.c_str(), &end);
    if (s.empty() || end!=s.c_str()+s.size()) return false;
    out=s;
    return true;
}

//! The provenance preamble may hold anything except the reader's "!" marker token: every '!' goes.
std::string Preamble(std::string s)
{
    s.erase(std::remove(s.begin(), s.end(), '!'), s.end());
    while (!s.empty() && std::isspace((unsigned char)s.front())) s.erase(s.begin());
    while (!s.empty() && std::isspace((unsigned char)s.back())) s.pop_back();
    return s;
}

struct ExponentSet   // one Gaussian-94 block: one exponent list shared by its labels (SP = an S and a P contraction)
{
    std::string                           labels;    //!< "S", "SP", "D", ...
    std::vector<std::string>              exponents;
    std::vector<std::vector<std::string>> coeffs;    //!< [primitive][label]
};
}

Outcome<ImportedBasis, std::string> ImportGaussian94(const std::string& text, const std::string& title,
                                                     const std::vector<std::string>& provenance)
{
    using O=Outcome<ImportedBasis, std::string>;
    std::vector<std::string> lines;
    {
        std::istringstream is(text);
        for (std::string l; std::getline(is, l);)
        {
            if (!l.empty() && l.back()=='\r') l.pop_back();
            lines.push_back(l);
        }
    }

    ImportedBasis out;
    std::vector<std::string> comments;
    std::vector<std::pair<std::string,std::string>> blocks;   // (SYM, its written block), file order
    std::set<std::string> seen, ecp;
    bool hadD=false;
    int splitSP=0;
    size_t i=0;
    auto blank=[](const std::string& l){ return std::all_of(l.begin(), l.end(), [](unsigned char c){ return std::isspace(c); }); };
    auto where=[&](size_t k){ return " (line "+std::to_string(k+1)+")"; };

    while (i<lines.size())
    {
        const std::string& l=lines[i];
        if (blank(l)) { ++i; continue; }
        const auto t=Tokens(l);
        if (t[0][0]=='!') { comments.push_back(Preamble(l)); ++i; continue; }
        if (t[0]=="ECP") return O::Fail("a bare 'ECP' line"+where(i)+": expected '<symbol> 0' then '<SYMBOL>-ECP <lmax> <ncore>'");
        // An element block: "<symbol> 0".
        if (t.size()!=2 || t[1]!="0")
            return O::Fail("expected an element header '<symbol> 0'"+where(i)+", found '"+l+"'");
        std::string sym=t[0];
        for (char& c : sym) c=(char)std::tolower((unsigned char)c);
        sym[0]=(char)std::toupper((unsigned char)sym[0]);
        if (thePeriodicTable().GetZ(sym)==0) return O::Fail("'"+t[0]+"' is not an element"+where(i));
        std::string SYM=sym;
        for (char& c : SYM) c=(char)std::toupper((unsigned char)c);
        ++i;
        while (i<lines.size() && blank(lines[i])) ++i;
        // AN ECP SECTION: "<SYM>-ECP <lmax> <ncore>", then lmax+1 potentials, each a label line, a term count n and n lines of
        // (r power, exponent, coefficient).  Read strictly (it is untrusted text), recorded, and not translated: the element is left out.
        if (i<lines.size() && lines[i].find("-ECP")!=std::string::npos)
        {
            const auto e=Tokens(lines[i]);
            char* end=nullptr;
            const long lmax=e.size()==3 ? std::strtol(e[1].c_str(), &end, 10) : -1;
            if (e.size()!=3 || *end || lmax<0 || lmax>7) return O::Fail("element "+sym+": an ECP header '<SYM>-ECP <lmax> <ncore>'"+where(i)+", found '"+lines[i]+"'");
            ++i;
            for (long k=0; k<=lmax; ++k)
            {
                if (i>=lines.size()) return O::Fail("element "+sym+": its ECP ends before potential "+std::to_string(k));
                ++i;                                                           // the potential's label ("f-ul potential", "s-f potential")
                if (i>=lines.size()) return O::Fail("element "+sym+": its ECP potential "+std::to_string(k)+" has no term count");
                const long n=std::strtol(lines[i].c_str(), &end, 10);
                if (Tokens(lines[i]).size()!=1 || n<=0) return O::Fail("element "+sym+": an ECP term count"+where(i)+", found '"+lines[i]+"'");
                ++i;
                for (long q=0; q<n; ++q, ++i)
                {
                    if (i>=lines.size()) return O::Fail("element "+sym+": its ECP potential "+std::to_string(k)+" ends early");
                    const auto p=Tokens(lines[i]);
                    std::string x;
                    if (p.size()!=3 || !CNumber(p[0],x) || !CNumber(p[1],x) || !CNumber(p[2],x))
                        return O::Fail("element "+sym+": an ECP term needs 3 numbers"+where(i)+", found '"+lines[i]+"'");
                }
            }
            if (!ecp.insert(SYM).second) return O::Fail("element "+sym+" has two ECP sections");
            continue;
        }
        if (!seen.insert(SYM).second) return O::Fail("element "+sym+" appears twice"+where(i));

        std::vector<ExponentSet> sets;
        for (;;)
        {
            if (i>=lines.size()) return O::Fail("element "+sym+" has no '****' terminator");
            if (blank(lines[i])) { ++i; continue; }
            const auto h=Tokens(lines[i]);
            if (h[0]=="****") { ++i; break; }
            if (lines[i].find("-ECP")!=std::string::npos)
                return O::Fail("an ECP header inside element "+sym+"'s ExponentSets"+where(i)+": an ECP section opens with its own '<symbol> 0'");
            if (h.size()!=3) return O::Fail("element "+sym+": expected a shell header '<L> <n> <scale>'"+where(i)+", found '"+lines[i]+"'");
            ExponentSet s;
            for (char c : h[0])
            {
                const char* p=std::strchr(kLabels, std::toupper((unsigned char)c));
                if (!p || !*p) return O::Fail("element "+sym+": angular label '"+h[0]+"'"+where(i)+" -- the reader builds S through I");
                s.labels+=(char)std::toupper((unsigned char)c);
                out.maxL=std::max(out.maxL, int(p-kLabels));
            }
            char* end=nullptr;
            const long n=std::strtol(h[1].c_str(), &end, 10);
            if (*end || n<=0) return O::Fail("element "+sym+": primitive count '"+h[1]+"'"+where(i));
            std::string scale;
            if (!CNumber(h[2], scale)) return O::Fail("element "+sym+": scale factor '"+h[2]+"'"+where(i));
            if (std::abs(std::strtod(scale.c_str(), nullptr)-1.0)>1e-12)
                return O::Fail("element "+sym+": an ExponentSet scale factor of "+h[2]+where(i)+" (the library reads unscaled exponents only)");
            ++i;
            for (long k=0; k<n; ++k, ++i)
            {
                if (i>=lines.size()) return O::Fail("element "+sym+": the "+s.labels+" ExponentSet ends before its "+std::to_string(n)+" primitives");
                const auto p=Tokens(lines[i]);
                if (p.size()!=1+s.labels.size())
                    return O::Fail("element "+sym+": a "+s.labels+" primitive needs "+std::to_string(1+s.labels.size())
                                   +" numbers"+where(i)+", found '"+lines[i]+"'");
                std::vector<std::string> row;
                std::string x;
                for (size_t c=0; c<p.size(); ++c)
                {
                    if (!CNumber(p[c], x)) return O::Fail("element "+sym+": '"+p[c]+"' is not a number"+where(i));
                    if (x!=p[c]) hadD=true;
                    (c==0 ? s.exponents.push_back(x) : row.push_back(x));
                }
                s.coeffs.push_back(row);
            }
            sets.push_back(std::move(s));
        }
        if (sets.empty()) return O::Fail("element "+sym+" has no ExponentSets");

        // Write the element: one contraction per label (an SP ExponentSet is its S and its P on the same exponents -- exact).
        std::ostringstream body;
        body<<" "<<SYM<<"   0\n";
        for (const ExponentSet& s : sets)
        {
            if (s.labels.size()>1) ++splitSP;
            for (size_t c=0; c<s.labels.size(); ++c)
            {
                body<<" "<<s.labels[c]<<"   "<<s.exponents.size()<<"  1.00\n";
                for (size_t k=0; k<s.exponents.size(); ++k)
                    body<<"   "<<s.exponents[k]<<"   "<<s.coeffs[k][c]<<"\n";
            }
        }
        body<<" ****\n";
        blocks.push_back({SYM, body.str()});
    }
    // THE PER-ELEMENT ADMISSION: an element its source pairs with an ECP is left out, whole.
    std::ostringstream body;
    for (const auto& [SYM, text] : blocks)
    {
        if (ecp.count(SYM)) {out.ecpOmitted.push_back(SYM); continue;}
        out.elements.push_back(SYM);
        body<<text;
    }
    for (const std::string& e : ecp)   // an ECP with no orbital block: nothing to leave out, but say it
        if (!seen.count(e)) out.notes.push_back("an ECP for "+e+" with no orbital block in the set: ignored");
    if (out.elements.empty())
        return O::Fail(out.ecpOmitted.empty() ? std::string("no element block: the text holds no basis")
                       : "every element of the set is paired with an effective core potential, which the library cannot apply yet -- "
                         "choose an all-electron set");
    if (!out.ecpOmitted.empty())
    {
        std::string list;
        for (const std::string& e : out.ecpOmitted) list+=(list.empty() ? "" : " ")+e;
        out.notes.push_back("left out (their source pairs them with an effective core potential, which the library cannot apply "
                            "yet): "+list);
    }

    if (splitSP) out.notes.push_back(std::to_string(splitSP)+" shared-exponent shell(s) (SP) written as separate S and P contractions");
    if (hadD)    out.notes.push_back("Fortran D exponents written as E");

    std::ostringstream f;
    f<<Preamble(title)<<"\n";
    for (const std::string& p : provenance) f<<Preamble(p)<<"\n";
    for (const std::string& c : comments)   // the source's comments; a line that would read as one of OUR preamble keys is set off
        if (!c.empty() && c.find_first_not_of('-')!=std::string::npos)
        {
            const auto w=Tokens(c);
            f<<(w.empty() || (w[0]!="KIND" && w[0]!="ECP-OMITTED") ? "" : "# ")<<c<<"\n";
        }
    if (!out.ecpOmitted.empty())
    {
        f<<"ECP-OMITTED";
        for (const std::string& e : out.ecpOmitted) f<<" "<<e;
        f<<"\n";
    }
    f<<"\n!\nBASIS=\""<<Preamble(title)<<"\"\n"<<body.str();
    out.bsd=f.str();
    return O::Ok(std::move(out));
}

std::vector<std::string> EcpOmittedElements(const std::string& bsd)
{
    std::vector<std::string> out;
    std::istringstream is(bsd);
    for (std::string l; std::getline(is, l);)
    {
        const auto t=Tokens(l);
        if (t.empty()) continue;
        if (t[0]=="!") break;                                   // the end of the preamble
        if (t[0]!="ECP-OMITTED") continue;
        for (size_t k=1;k<t.size();k++) { std::string e=t[k]; for (char& c : e) c=(char)std::toupper((unsigned char)c); out.push_back(e); }
    }
    return out;
}

Outcome<std::string, std::string> SubsetBasis(const std::string& bsd, const std::vector<std::string>& elements)
{
    using O=Outcome<std::string, std::string>;
    std::set<std::string> want;
    for (std::string e : elements) { for (char& c : e) c=(char)std::toupper((unsigned char)c); want.insert(e); }
    std::istringstream is(bsd);
    std::ostringstream out;
    std::set<std::string> found;
    bool body=false, keep=true, inBlock=false;
    std::vector<std::string> pre;
    for (std::string l; std::getline(is, l);)
    {
        const auto t=Tokens(l);
        if (!body)                                              // the preamble, through the BASIS= line
        {
            pre.push_back(l);
            if (!t.empty() && t[0].rfind("BASIS=",0)==0)
            {
                for (const std::string& p : pre) out<<p<<"\n";      // verbatim: the attribution exactly as the file states it
                body=true;
            }
            continue;
        }
        if (!inBlock)
        {
            if (t.empty()) continue;
            if (t.size()!=2 || t[1]!="0") break;               // past the last block: a free-text trailer
            std::string sym=t[0];
            for (char& c : sym) c=(char)std::toupper((unsigned char)c);
            keep=want.count(sym)>0;
            if (keep) found.insert(sym);
            inBlock=true;
        }
        if (keep) out<<l<<"\n";
        if (!t.empty() && t[0]=="****") inBlock=false;
    }
    if (!body) return O::Fail("no BASIS= header: not a BasisSetData-layout file");
    for (const std::string& e : want)
        if (!found.count(e)) return O::Fail("the basis has no block for "+e);
    return O::Ok(out.str());
}
}
