//! \file State/HDF5.C
//! \brief qchem.HDF5: \c H5::File and \c H5::Group over the serial HDF5 library (saved SCF states; h5py reads them).

//! \brief qchem.HDF5: \c H5::File and \c H5::Group, a thin RAII carrier over the serial HDF5 library, the on-disk format of a saved
//! SCF state (h5py reads what we write).  The HDF5 DRIVER of \c qchem.StateSink (\c H5StateSink / \c H5StateSource) is its one
//! production client; code that saves an object writes through \c StateSink, never here.
//! \ingroup qcState
//!
//! \anchor HDF5_usage
//! \par Usage: write a file
//! \code
//! import qchem.HDF5;
//! qchem::H5::File f = qchem::H5::File::Create("state.h5");   // truncates; THROWS if the path cannot be written
//! f.SetAttr("format", "2.1");                                // attributes: double, int64, string
//! qchem::H5::Group blocks = f.CreateGroup("blocks");
//! qchem::H5::Group g = blocks.CreateGroup("0");
//! g.Write("eps", eps);                                       // a std::vector<double>: a 1-D dataset
//! f.Flush();
//! \endcode
//!
//! \par Usage: write a Blaze matrix
//! Write through \c qchem.StateSink, whose \c Write(name, rmat_t) / \c Write(name, mat_t<dcmplx>) take the matrix whole and put it on
//! disk in C (row-major) order, h5py's (doc/StateSinkDesign.md; the HDF5 driver is \c qchem.StateSink.HDF5).  This carrier's own datasets
//! are flat \c std::vectors plus a shape, in that order; a complex one (\c std::vector<std::complex<double>>) is stored as the {r,i}
//! compound, which h5py reads as complex128.
//!
//! \par Usage: read it back
//! \code
//! auto opened = qchem::H5::File::Open("state.h5");     // an Outcome: a missing or foreign file is ordinary, not an error
//! if (!opened) return Refuse(opened.Error());
//! qchem::H5::File f = opened.TakeValue();
//! qchem::H5::Group g = f.OpenGroup("blocks").OpenGroup("0");
//! auto shape = g.Shape("D");                           // check it before trusting the data
//! std::vector<double> flat = g.ReadReal("D");
//! \endcode
//!
//! \par What it is not
//! It knows no Blaze type and no physics: datasets are flat buffers plus a shape.  Moved from qcCommon to qcState 2026-12-23 (the
//! StateSink ruling, placement (b)), so the file format and its one system dependency, libhdf5_serial, live in one library.
//!
//! \par Errors
//! Every failure THROWS (the project's "throw is a marker" policy) with the path and the name, and HDF5's own stderr error stack is
//! silenced: the thrown message is the report.  The one exception is \c File::Open, which returns an Outcome -- a missing or foreign
//! file is the ordinary "no saved state yet" case a restarting campaign must act on, not a broken invariant.
export module qchem.HDF5;
import std.compat;
export import qchem.Outcome;

export namespace qchem::H5
{

//! \brief A group: a directory of datasets, sub-groups and attributes, like a folder in the file.  Move-only; closes itself.
//! A dataset is a flat \c std::vector (double, complex or int64) plus a shape in C order; an attribute is a scalar or a string.
//!
//! \ref HDF5_usage "Sample"
class Group
{
public:
    Group(Group&&) noexcept;
    Group& operator=(Group&&) noexcept;
    Group(const Group&)            = delete;
    Group& operator=(const Group&) = delete;
    virtual ~Group();

    //! \name Sub-groups
    //!@{
    Group CreateGroup(const std::string& name);      //!< THROWS if \a name already exists
    Group OpenGroup  (const std::string& name) const;//!< THROWS if \a name is absent
    bool  Has        (const std::string& name) const;//!< a dataset or a group of that name exists here
    //! Every dataset and sub-group name directly here, in NAME order (a generic reader walks them).
    std::vector<std::string> Children() const;
    //!@}

    //! \name Datasets: data in C (row-major) order, as many elements as the shape's product (an empty shape = a 1-D array)
    //!@{
    void Write(const std::string& name, const std::vector<double>&               data, std::vector<size_t> shape={});
    void Write(const std::string& name, const std::vector<std::complex<double>>& data, std::vector<size_t> shape={});
    void Write(const std::string& name, const std::vector<std::int64_t>&         data, std::vector<size_t> shape={});
    //! Is the stored dataset the {r,i} complex compound?
    bool IsComplex(const std::string& name) const;
    //! The stored shape, for a caller that must check it before trusting the data.
    std::vector<size_t> Shape(const std::string& name) const;
    std::vector<double>               ReadReal   (const std::string& name) const;  //!< THROWS on a complex dataset
    std::vector<std::complex<double>> ReadComplex(const std::string& name) const;  //!< a REAL dataset is promoted
    std::vector<std::int64_t>         ReadInt    (const std::string& name) const;   //!< no production reader yet: its unit test's (HDF5 tests)
    //!@}

    //! \name Attributes: scalars and strings on this group
    //!@{
    void SetAttr(const std::string& name, double);
    void SetAttr(const std::string& name, std::int64_t);
    void SetAttr(const std::string& name, const std::string&);
    void SetAttr(const std::string& name, const char* s) {SetAttr(name, std::string(s));}
    bool         HasAttr   (const std::string& name) const;
    double       AttrReal  (const std::string& name) const;   //!< THROWS on a NaN, as the dataset reads do
    //! A number that may not have been MEASURED: absent, or NaN as files written before 2026-12-31 spell it, gives nothing.
    std::optional<double> AttrMeasured(const std::string& name) const;
    std::int64_t AttrInt   (const std::string& name) const;
    std::string  AttrString(const std::string& name) const;
    //! Is the attribute a string (else a number)?  A generic reader needs to know which to ask for.
    bool         AttrIsString(const std::string& name) const;
    std::vector<std::string> AttrNames() const;   //!< in NAME order
    //!@}

protected:
    Group(std::int64_t id, std::string path);
    std::int64_t itsId = -1;   //!< the hid_t (int64 since HDF5 1.10; the Imp static_asserts it)
    std::string  itsPath;      //!< "file.h5:/blocks/3" -- for the error messages only
};

//! \brief A file, which IS its root group.
//!
//! \ref HDF5_usage "Sample"
class File : public Group
{
public:
    //! Create (TRUNCATING an existing file).  THROWS when the path cannot be written.
    static File Create(const std::string& path);
    //! Open read-only.  FAILS (a value) when the file is absent or is not HDF5 -- the ordinary "nothing saved
    //! yet" case of a restarting campaign.
    static Outcome<File,std::string> Open(const std::string& path);
    File(File&&) noexcept;
    File& operator=(File&&) noexcept;
    ~File() override;
    //! Push buffered writes to disk (a checkpoint writer calls it before renaming the file into place).
    void Flush();
private:
    File(std::int64_t file, std::int64_t root, std::string path);
    std::int64_t itsFile = -1;
};

} //export namespace qchem::H5
