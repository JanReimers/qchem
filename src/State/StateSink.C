// File: State/StateSink.C  The abstract faces an object saves itself through, and reads itself back from.
//! \file State/StateSink.C
//! \brief qchem.StateSink: \c StateSink (write) and \c StateSource (read), the abstract faces of a saved state; a FORMAT is a driver.

//! \brief qchem.StateSink: where an object writes what it must keep (\c StateSink), and where it reads it back (\c StateSource).
//! \ingroup qcState
//!
//! The user (2026-12-23): "StateSink& is our abs. interface?  If yes that is perfect.  Then when in compatible HDF6 comes out we just write
//! a new driver derived from StateSink and we have SOLID::OCP working for us."  So these faces know no file format.  The drivers:
//! \c qchem.StateSink.HDF5 (the saved-state file, today's layout) and \c qchem.StateSink.Memory (a tree in RAM, for unit tests and an
//! in-memory snapshot).  Design and ruling: doc/StateSinkDesign.md.
//!
//! THE PATTERN is the run report's: the CALLER opens the scope (\c Open), the object writes ONE LEVEL IN and never chooses a path above
//! its own.  Unlike the report the sink is an explicit argument, not a process global: a state file is an object its caller owns.
//!
//! \anchor StateSink_usage
//! \par Usage: save
//! \code
//! import qchem.StateSink;
//! void Thing::Save(qchem::StateSink& out) const          // the object writes one level in
//! {
//!     out.SetAttr("n", std::int64_t(itsN));
//!     out.Write("D", itsD);                              // an rmat_t or a mat_t<dcmplx>, whole: the driver owns the disk order
//!     out.Write("eps", itsEps);                          // an rvec_t
//! }
//! auto blocks = sink.Open("blocks");                     // the caller opens the scope
//! thing.Save(*blocks->Open("0"));
//! \endcode
//!
//! \par Usage: read back
//! \code
//! const auto blk = source.Open("blocks")->Open("0");     // THROWS if absent: ask Has first where absence is legitimate
//! const rmat_t D = blk->ReadRealMatrix("D");             // THROWS on a complex dataset: a real read never narrows
//! const std::int64_t n = blk->AttrInt("n");
//! \endcode
//!
//! \par Errors
//! Past a file's opening (the driver's factory, which returns an \c Outcome), a missing dataset, a wrong rank or a wrong scalar in a
//! state that claims to be ours is a broken file: every call THROWS with the path and the name.
export module qchem.StateSink;
export import qchem.Types;   // rvec_t, cvec_t, rmat_t, mat_t<dcmplx>: the faces' typed writes

export namespace qchem
{

//! \brief Where an object writes what it must keep.  Abstract and data-free: a format is a driver.
//!
//! A matrix goes on disk in C (row-major) order whatever Blaze's storage order, a complex one as the {r,i} compound (h5py: complex128).
//!
//! \ref StateSink_usage "Sample"
class StateSink
{
public:
    virtual ~StateSink() = default;
    //! A named sub-scope (a group): CREATED here; THROWS if \a name already exists.  The caller opens it, the object writes one level in.
    virtual std::unique_ptr<StateSink> Open(const std::string& name) = 0;
    //! \name Datasets (THROW if \a name already exists here)
    //!@{
    virtual void Write(const std::string& name, const rvec_t&) = 0;
    virtual void Write(const std::string& name, const cvec_t&) = 0;
    virtual void Write(const std::string& name, const rmat_t&) = 0;
    virtual void Write(const std::string& name, const mat_t<dcmplx>&) = 0;
    virtual void Write(const std::string& name, const std::vector<std::int64_t>&) = 0;
    //!@}
    //! \name Attributes on this scope
    //!@{
    virtual void SetAttr(const std::string& name, double) = 0;
    virtual void SetAttr(const std::string& name, std::int64_t) = 0;
    virtual void SetAttr(const std::string& name, const std::string&) = 0;
    void SetAttr(const std::string& name, const char* s) {SetAttr(name, std::string(s));}
    //!@}
};

//! \brief The matching read face.  Abstract and data-free.
//!
//! \ref StateSink_usage "Sample"
class StateSource
{
public:
    virtual ~StateSource() = default;
    //! The named sub-scope.  THROWS if absent (\c Has first where absence is legitimate).
    virtual std::unique_ptr<StateSource> Open(const std::string& name) const = 0;
    //! A dataset or a sub-scope of that name exists here.
    virtual bool Has(const std::string& name) const = 0;
    //! Every dataset and sub-scope name directly here, in NAME order.
    virtual std::vector<std::string> Children() const = 0;
    //! \name Datasets
    //!@{
    //! Is the stored dataset complex?
    virtual bool IsComplex(const std::string& name) const = 0;
    //! The stored shape (one entry per dimension), for a caller that must check it before trusting the data.
    virtual std::vector<size_t> Shape(const std::string& name) const = 0;
    virtual rvec_t                    ReadRealVector   (const std::string& name) const = 0;   //!< a 1-D dataset; THROWS on a complex one
    virtual cvec_t                    ReadComplexVector(const std::string& name) const = 0;   //!< a 1-D dataset; a REAL one is promoted
    virtual rmat_t                    ReadRealMatrix   (const std::string& name) const = 0;   //!< a 2-D dataset; THROWS on a complex one
    virtual mat_t<dcmplx>             ReadComplexMatrix(const std::string& name) const = 0;   //!< a 2-D dataset; a REAL one is promoted
    virtual std::vector<std::int64_t> ReadInt          (const std::string& name) const = 0;
    //!@}
    //! \name Attributes
    //!@{
    virtual bool         HasAttr     (const std::string& name) const = 0;
    virtual bool         AttrIsString(const std::string& name) const = 0;
    virtual double       AttrReal    (const std::string& name) const = 0;
    //! A number that may not have been MEASURED: absent, or NaN as files written before 2026-12-31 spell it, gives nothing.
    virtual std::optional<double> AttrMeasured(const std::string& name) const = 0;
    virtual std::int64_t AttrInt     (const std::string& name) const = 0;
    virtual std::string  AttrString  (const std::string& name) const = 0;
    virtual std::vector<std::string> AttrNames() const = 0;   //!< in NAME order
    //!@}
};

} // export namespace qchem
