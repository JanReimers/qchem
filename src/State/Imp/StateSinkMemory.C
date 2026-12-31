// File: State/Imp/StateSinkMemory.C  Implementation of qchem.StateSink.Memory.
module qchem.StateSink.Memory;
import std.compat;

namespace qchem
{
//! One dataset: EXACTLY ONE realization populated, named by \c kind (private to this driver).
struct MemoryData
{
    enum class Kind { RealVector, ComplexVector, RealMatrix, ComplexMatrix, Int } kind = Kind::RealVector;
    rvec_t rv; cvec_t cv; rmat_t rm; mat_t<dcmplx> cm; std::vector<std::int64_t> iv;
};
//! One attribute: a string, an integer or a real.
struct MemoryAttr
{
    enum class Kind { String, Int, Real } kind = Kind::Real;
    std::string s; std::int64_t i=0; double x=0.0;
};
struct MemoryNode
{
    std::map<std::string, std::shared_ptr<MemoryNode>> scopes;
    std::map<std::string, MemoryData>                  data;
    std::map<std::string, MemoryAttr>                  attrs;
};

namespace
{
[[noreturn]] void Fail(const std::string& what, const std::string& name, const std::string& why)
{
    throw std::runtime_error("MemoryStateSource/Sink::"+what+": '"+name+"' "+why);
}
void Fresh(const MemoryNode& n, const std::string& name, const char* what)
{
    if (n.scopes.count(name) || n.data.count(name)) Fail(what, name, "already exists");
}
const MemoryData& DataOf(const MemoryNode& n, const std::string& name, const char* what)
{
    const auto it=n.data.find(name);
    if (it==n.data.end()) Fail(what, name, "is not a dataset here");
    return it->second;
}
const MemoryAttr& AttrOf(const MemoryNode& n, const std::string& name, const char* what)
{
    const auto it=n.attrs.find(name);
    if (it==n.attrs.end()) Fail(what, name, "is not an attribute here");
    return it->second;
}
using K=MemoryData::Kind;
bool IsVector(K k) {return k==K::RealVector || k==K::ComplexVector || k==K::Int;}
} // anonymous namespace

//---------------------------------------------------------------------------------------------------
//  MemoryStateSink
//---------------------------------------------------------------------------------------------------
MemoryStateSink::MemoryStateSink() : itsNode(std::make_shared<MemoryNode>()) {}
MemoryStateSink::MemoryStateSink(std::shared_ptr<MemoryNode> n) : itsNode(std::move(n)) {}
MemoryStateSink::~MemoryStateSink() = default;

std::unique_ptr<StateSink> MemoryStateSink::Open(const std::string& name)
{
    Fresh(*itsNode, name, "Open");
    auto child=std::make_shared<MemoryNode>();
    itsNode->scopes[name]=child;
    return std::unique_ptr<StateSink>(new MemoryStateSink(child));
}
void MemoryStateSink::Write(const std::string& name, const rvec_t& v)
{
    Fresh(*itsNode, name, "Write"); MemoryData& d=itsNode->data[name]; d.kind=K::RealVector; d.rv=v;
}
void MemoryStateSink::Write(const std::string& name, const cvec_t& v)
{
    Fresh(*itsNode, name, "Write"); MemoryData& d=itsNode->data[name]; d.kind=K::ComplexVector; d.cv=v;
}
void MemoryStateSink::Write(const std::string& name, const rmat_t& M)
{
    Fresh(*itsNode, name, "Write"); MemoryData& d=itsNode->data[name]; d.kind=K::RealMatrix; d.rm=M;
}
void MemoryStateSink::Write(const std::string& name, const mat_t<dcmplx>& M)
{
    Fresh(*itsNode, name, "Write"); MemoryData& d=itsNode->data[name]; d.kind=K::ComplexMatrix; d.cm=M;
}
void MemoryStateSink::Write(const std::string& name, const std::vector<std::int64_t>& v)
{
    Fresh(*itsNode, name, "Write"); MemoryData& d=itsNode->data[name]; d.kind=K::Int; d.iv=v;
}
void MemoryStateSink::SetAttr(const std::string& name, double x)             {MemoryAttr& a=itsNode->attrs[name]; a=MemoryAttr{}; a.kind=MemoryAttr::Kind::Real; a.x=x;}
void MemoryStateSink::SetAttr(const std::string& name, std::int64_t i)       {MemoryAttr& a=itsNode->attrs[name]; a=MemoryAttr{}; a.kind=MemoryAttr::Kind::Int; a.i=i;}
void MemoryStateSink::SetAttr(const std::string& name, const std::string& s) {MemoryAttr& a=itsNode->attrs[name]; a=MemoryAttr{}; a.kind=MemoryAttr::Kind::String; a.s=s;}

//---------------------------------------------------------------------------------------------------
//  MemoryStateSource
//---------------------------------------------------------------------------------------------------
MemoryStateSource::MemoryStateSource(const MemoryStateSink& sink) : itsNode(sink.itsNode) {}
MemoryStateSource::MemoryStateSource(std::shared_ptr<const MemoryNode> n) : itsNode(std::move(n)) {}
MemoryStateSource::~MemoryStateSource() = default;

std::unique_ptr<StateSource> MemoryStateSource::Open(const std::string& name) const
{
    const auto it=itsNode->scopes.find(name);
    if (it==itsNode->scopes.end()) Fail("Open", name, "is not a scope here");
    return std::unique_ptr<StateSource>(new MemoryStateSource(std::shared_ptr<const MemoryNode>(it->second)));
}
bool MemoryStateSource::Has(const std::string& name) const {return itsNode->scopes.count(name) || itsNode->data.count(name);}
std::vector<std::string> MemoryStateSource::Children() const
{
    std::vector<std::string> names;
    for (const auto& [k,v] : itsNode->scopes) names.push_back(k);
    for (const auto& [k,v] : itsNode->data)   names.push_back(k);
    std::ranges::sort(names);
    return names;
}
bool MemoryStateSource::IsComplex(const std::string& name) const
{
    const K k=DataOf(*itsNode, name, "IsComplex").kind;
    return k==K::ComplexVector || k==K::ComplexMatrix;
}
std::vector<size_t> MemoryStateSource::Shape(const std::string& name) const
{
    const MemoryData& d=DataOf(*itsNode, name, "Shape");
    switch (d.kind)
    {
        case K::RealVector:    return {d.rv.size()};
        case K::ComplexVector: return {d.cv.size()};
        case K::Int:           return {d.iv.size()};
        case K::RealMatrix:    return {d.rm.rows(), d.rm.columns()};
        case K::ComplexMatrix: return {d.cm.rows(), d.cm.columns()};
    }
    throw std::logic_error("MemoryStateSource::Shape: unknown kind");
}
rvec_t MemoryStateSource::ReadRealVector(const std::string& name) const
{
    const MemoryData& d=DataOf(*itsNode, name, "ReadRealVector");
    if (d.kind==K::RealVector) return d.rv;
    if (d.kind==K::Int) { rvec_t v(d.iv.size()); for (size_t i=0;i<d.iv.size();i++) v[i]=double(d.iv[i]); return v; }
    Fail("ReadRealVector", name, IsVector(d.kind) ? "is complex: a real read never narrows" : "is not 1-D");
}
cvec_t MemoryStateSource::ReadComplexVector(const std::string& name) const
{
    const MemoryData& d=DataOf(*itsNode, name, "ReadComplexVector");
    if (d.kind==K::ComplexVector) return d.cv;
    if (!IsVector(d.kind)) Fail("ReadComplexVector", name, "is not 1-D");
    const rvec_t r=ReadRealVector(name);
    cvec_t v(r.size());
    for (size_t i=0;i<r.size();i++) v[i]=dcmplx(r[i]);
    return v;
}
rmat_t MemoryStateSource::ReadRealMatrix(const std::string& name) const
{
    const MemoryData& d=DataOf(*itsNode, name, "ReadRealMatrix");
    if (d.kind==K::RealMatrix) return d.rm;
    Fail("ReadRealMatrix", name, d.kind==K::ComplexMatrix ? "is complex: a real read never narrows" : "is not 2-D");
}
mat_t<dcmplx> MemoryStateSource::ReadComplexMatrix(const std::string& name) const
{
    const MemoryData& d=DataOf(*itsNode, name, "ReadComplexMatrix");
    if (d.kind==K::ComplexMatrix) return d.cm;
    if (d.kind!=K::RealMatrix) Fail("ReadComplexMatrix", name, "is not 2-D");
    mat_t<dcmplx> M(d.rm.rows(), d.rm.columns());
    for (size_t i=0;i<M.rows();i++) for (size_t j=0;j<M.columns();j++) M(i,j)=dcmplx(d.rm(i,j));
    return M;
}
std::vector<std::int64_t> MemoryStateSource::ReadInt(const std::string& name) const
{
    const MemoryData& d=DataOf(*itsNode, name, "ReadInt");
    if (d.kind!=K::Int) Fail("ReadInt", name, "is not an integer dataset");
    return d.iv;
}
bool MemoryStateSource::HasAttr(const std::string& name) const {return itsNode->attrs.count(name)>0;}
bool MemoryStateSource::AttrIsString(const std::string& name) const {return AttrOf(*itsNode, name, "AttrIsString").kind==MemoryAttr::Kind::String;}
double MemoryStateSource::AttrReal(const std::string& name) const
{
    const MemoryAttr& a=AttrOf(*itsNode, name, "AttrReal");
    if (a.kind==MemoryAttr::Kind::String) Fail("AttrReal", name, "is a string");
    return a.kind==MemoryAttr::Kind::Int ? double(a.i) : a.x;
}
std::optional<double> MemoryStateSource::AttrMeasured(const std::string& name) const
{
    if (!HasAttr(name)) return std::nullopt;
    const double x=AttrReal(name);
    return std::isnan(x) ? std::nullopt : std::optional<double>(x);
}
std::int64_t MemoryStateSource::AttrInt(const std::string& name) const
{
    const MemoryAttr& a=AttrOf(*itsNode, name, "AttrInt");
    if (a.kind==MemoryAttr::Kind::String) Fail("AttrInt", name, "is a string");
    return a.kind==MemoryAttr::Kind::Int ? a.i : std::int64_t(a.x);
}
std::string MemoryStateSource::AttrString(const std::string& name) const
{
    const MemoryAttr& a=AttrOf(*itsNode, name, "AttrString");
    if (a.kind!=MemoryAttr::Kind::String) Fail("AttrString", name, "is a number");
    return a.s;
}
std::vector<std::string> MemoryStateSource::AttrNames() const
{
    std::vector<std::string> names;
    for (const auto& [k,v] : itsNode->attrs) names.push_back(k);
    return names;
}

} // namespace qchem
