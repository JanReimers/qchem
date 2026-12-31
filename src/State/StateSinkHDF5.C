// File: State/StateSinkHDF5.C  The HDF5 driver of qchem.StateSink: the saved-state file.
//! \file State/StateSinkHDF5.C
//! \brief qchem.StateSink.HDF5: \c H5StateSink / \c H5StateSource, the HDF5 driver of the \c StateSink faces (the saved-state file).

//! \brief qchem.StateSink.HDF5: the HDF5 driver of \c StateSink / \c StateSource.  A scope is an HDF5 group, a dataset a dataset, an
//! attribute an attribute; a matrix goes on disk in C (row-major) order, a complex one as the {r,i} compound, so h5py reads it as written.
//! \ingroup qcState
//!
//! \anchor StateSinkHDF5_usage
//! \par Usage
//! \code
//! import qchem.StateSink.HDF5;
//! {
//!     auto file = qchem::H5StateSink::CreateFile(path + ".tmp");      // THROWS if the path cannot be written
//!     file->SetAttr("format", "qchem-state 2.0");
//!     thing.Save(*file->Open("blocks"));
//! }                                                               // closed (and flushed) here
//! std::filesystem::rename(path + ".tmp", path);
//! auto opened = qchem::H5StateSource::OpenFile(path);                 // an Outcome: a missing or foreign file is ordinary
//! if (!opened) return Refuse(opened.Error());
//! const auto src = opened.TakeValue();
//! \endcode
export module qchem.StateSink.HDF5;
export import qchem.StateSink;
export import qchem.Outcome;
import qchem.HDF5;

export namespace qchem
{

//! \brief A scope of an HDF5 file being written.  The file closes when the root sink and every scope opened from it are gone.
//!
//! \ref StateSinkHDF5_usage "Sample"
class H5StateSink : public virtual StateSink
{
public:
    //! The ROOT of a new file (TRUNCATING an existing one).  THROWS when the path cannot be written.
    static std::unique_ptr<H5StateSink> CreateFile(const std::string& path);
    ~H5StateSink() override;

    std::unique_ptr<StateSink> Open(const std::string& name) override;
    void Write(const std::string& name, const rvec_t&) override;
    void Write(const std::string& name, const cvec_t&) override;
    void Write(const std::string& name, const rmat_t&) override;
    void Write(const std::string& name, const mat_t<dcmplx>&) override;
    void Write(const std::string& name, const std::vector<std::int64_t>&) override;
    using StateSink::SetAttr;
    void SetAttr(const std::string& name, double) override;
    void SetAttr(const std::string& name, std::int64_t) override;
    void SetAttr(const std::string& name, const std::string&) override;
private:
    H5StateSink(std::shared_ptr<H5::File>, std::unique_ptr<H5::Group>);
    std::shared_ptr<H5::File>  itsFile;    //!< shared by the root and every scope opened from it
    std::unique_ptr<H5::Group> itsGroup;   //!< null at the root, where the file IS the group
    H5::Group& G();
};

//! \brief A scope of an HDF5 file being read.
//!
//! \ref StateSinkHDF5_usage "Sample"
class H5StateSource : public virtual StateSource
{
public:
    //! The ROOT of an existing file, read-only.  FAILS (a value) when the file is absent or is not HDF5.
    static Outcome<std::unique_ptr<H5StateSource>, std::string> OpenFile(const std::string& path);
    ~H5StateSource() override;

    std::unique_ptr<StateSource> Open(const std::string& name) const override;
    bool Has(const std::string& name) const override;
    std::vector<std::string> Children() const override;
    bool IsComplex(const std::string& name) const override;
    std::vector<size_t> Shape(const std::string& name) const override;
    rvec_t                    ReadRealVector   (const std::string& name) const override;
    cvec_t                    ReadComplexVector(const std::string& name) const override;
    rmat_t                    ReadRealMatrix   (const std::string& name) const override;
    mat_t<dcmplx>             ReadComplexMatrix(const std::string& name) const override;
    std::vector<std::int64_t> ReadInt          (const std::string& name) const override;
    bool         HasAttr     (const std::string& name) const override;
    bool         AttrIsString(const std::string& name) const override;
    double       AttrReal    (const std::string& name) const override;
    std::optional<double> AttrMeasured(const std::string& name) const override;
    std::int64_t AttrInt     (const std::string& name) const override;
    std::string  AttrString  (const std::string& name) const override;
    std::vector<std::string> AttrNames() const override;
private:
    H5StateSource(std::shared_ptr<H5::File>, std::unique_ptr<H5::Group>);
    std::shared_ptr<H5::File>  itsFile;
    std::unique_ptr<H5::Group> itsGroup;
    const H5::Group& G() const;
};

} // export namespace qchem
