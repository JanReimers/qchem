// File: State/Imp/StateSinkHDF5.C  Implementation of qchem.StateSink.HDF5 over the qchem.HDF5 carrier.
module qchem.StateSink.HDF5;
import std.compat;
import qchem.HDF5;

namespace qchem
{
namespace
{
// Blaze matrices are column-major in memory; the file is C (row-major) order, h5py's.
template <class T> std::vector<T> RowMajor(const mat_t<T>& M)
{
    const size_t n=M.rows(), m=M.columns();
    std::vector<T> flat(n*m);
    for (size_t i=0;i<n;i++) for (size_t j=0;j<m;j++) flat[i*m+j]=M(i,j);
    return flat;
}
template <class T> mat_t<T> FromRowMajor(const std::vector<T>& flat, size_t n, size_t m)
{
    mat_t<T> M(n, m);
    for (size_t i=0;i<n;i++) for (size_t j=0;j<m;j++) M(i,j)=flat[i*m+j];
    return M;
}
template <class T> std::vector<T> Flat(const vec_t<T>& v)
{
    std::vector<T> flat(v.size());
    for (size_t i=0;i<v.size();i++) flat[i]=v[i];
    return flat;
}
template <class T> vec_t<T> FromFlat(const std::vector<T>& flat)
{
    vec_t<T> v(flat.size());
    for (size_t i=0;i<flat.size();i++) v[i]=flat[i];
    return v;
}
//! The shape of \a name, which must have \a rank dimensions.
std::vector<size_t> ShapeOfRank(const H5::Group& g, const std::string& name, size_t rank, const char* what)
{
    const std::vector<size_t> s=g.Shape(name);
    if (s.size()!=rank)
        throw std::runtime_error(std::string("H5StateSource::")+what+": '"+name+"' has "+std::to_string(s.size())+" dimensions, not "
                                 +std::to_string(rank));
    return s;
}
} // anonymous namespace

//---------------------------------------------------------------------------------------------------
//  H5StateSink
//---------------------------------------------------------------------------------------------------
H5StateSink::H5StateSink(std::shared_ptr<H5::File> f, std::unique_ptr<H5::Group> g) : itsFile(std::move(f)), itsGroup(std::move(g)) {}
H5StateSink::~H5StateSink() = default;

std::unique_ptr<H5StateSink> H5StateSink::CreateFile(const std::string& path)
{
    auto f=std::make_shared<H5::File>(H5::File::Create(path));
    return std::unique_ptr<H5StateSink>(new H5StateSink(std::move(f), nullptr));
}
H5::Group& H5StateSink::G() {return itsGroup ? *itsGroup : static_cast<H5::Group&>(*itsFile);}

std::unique_ptr<StateSink> H5StateSink::Open(const std::string& name)
{
    return std::unique_ptr<StateSink>(new H5StateSink(itsFile, std::make_unique<H5::Group>(G().CreateGroup(name))));
}
void H5StateSink::Write(const std::string& name, const rvec_t& v)        {G().Write(name, Flat(v));}
void H5StateSink::Write(const std::string& name, const cvec_t& v)        {G().Write(name, Flat(v));}
void H5StateSink::Write(const std::string& name, const rmat_t& M)        {G().Write(name, RowMajor(M), {M.rows(), M.columns()});}
void H5StateSink::Write(const std::string& name, const mat_t<dcmplx>& M) {G().Write(name, RowMajor(M), {M.rows(), M.columns()});}
void H5StateSink::Write(const std::string& name, const std::vector<std::int64_t>& v) {G().Write(name, v);}
void H5StateSink::SetAttr(const std::string& name, double x)             {G().SetAttr(name, x);}
void H5StateSink::SetAttr(const std::string& name, std::int64_t x)       {G().SetAttr(name, x);}
void H5StateSink::SetAttr(const std::string& name, const std::string& s) {G().SetAttr(name, s);}

//---------------------------------------------------------------------------------------------------
//  H5StateSource
//---------------------------------------------------------------------------------------------------
H5StateSource::H5StateSource(std::shared_ptr<H5::File> f, std::unique_ptr<H5::Group> g) : itsFile(std::move(f)), itsGroup(std::move(g)) {}
H5StateSource::~H5StateSource() = default;

Outcome<std::unique_ptr<H5StateSource>, std::string> H5StateSource::OpenFile(const std::string& path)
{
    using O=Outcome<std::unique_ptr<H5StateSource>, std::string>;
    auto opened=H5::File::Open(path);
    if (!opened) return O::Fail(opened.Error());
    auto f=std::make_shared<H5::File>(opened.TakeValue());
    return O::Ok(std::unique_ptr<H5StateSource>(new H5StateSource(std::move(f), nullptr)));
}
const H5::Group& H5StateSource::G() const {return itsGroup ? *itsGroup : static_cast<const H5::Group&>(*itsFile);}

std::unique_ptr<StateSource> H5StateSource::Open(const std::string& name) const
{
    return std::unique_ptr<StateSource>(new H5StateSource(itsFile, std::make_unique<H5::Group>(G().OpenGroup(name))));
}
bool H5StateSource::Has(const std::string& name) const                  {return G().Has(name);}
std::vector<std::string> H5StateSource::Children() const                {return G().Children();}
bool H5StateSource::IsComplex(const std::string& name) const            {return G().IsComplex(name);}
std::vector<size_t> H5StateSource::Shape(const std::string& name) const {return G().Shape(name);}
rvec_t H5StateSource::ReadRealVector(const std::string& name) const
{
    ShapeOfRank(G(), name, 1, "ReadRealVector");
    return FromFlat(G().ReadReal(name));
}
cvec_t H5StateSource::ReadComplexVector(const std::string& name) const
{
    ShapeOfRank(G(), name, 1, "ReadComplexVector");
    return FromFlat(G().ReadComplex(name));
}
rmat_t H5StateSource::ReadRealMatrix(const std::string& name) const
{
    const auto s=ShapeOfRank(G(), name, 2, "ReadRealMatrix");
    return FromRowMajor(G().ReadReal(name), s[0], s[1]);
}
mat_t<dcmplx> H5StateSource::ReadComplexMatrix(const std::string& name) const
{
    const auto s=ShapeOfRank(G(), name, 2, "ReadComplexMatrix");
    return FromRowMajor(G().ReadComplex(name), s[0], s[1]);
}
std::vector<std::int64_t> H5StateSource::ReadInt(const std::string& name) const {return G().ReadInt(name);}
bool         H5StateSource::HasAttr     (const std::string& name) const {return G().HasAttr(name);}
bool         H5StateSource::AttrIsString(const std::string& name) const {return G().AttrIsString(name);}
std::optional<double> H5StateSource::AttrMeasured(const std::string& name) const {return G().AttrMeasured(name);}
double       H5StateSource::AttrReal    (const std::string& name) const {return G().AttrReal(name);}
std::int64_t H5StateSource::AttrInt     (const std::string& name) const {return G().AttrInt(name);}
std::string  H5StateSource::AttrString  (const std::string& name) const {return G().AttrString(name);}
std::vector<std::string> H5StateSource::AttrNames() const               {return G().AttrNames();}

} // namespace qchem
