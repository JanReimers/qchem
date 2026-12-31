// File: State/StateSinkMemory.C  The in-memory driver of qchem.StateSink: a tree in RAM.
//! \file State/StateSinkMemory.C
//! \brief qchem.StateSink.Memory: \c MemoryStateSink / \c MemoryStateSource, a tree in RAM behind the \c StateSink faces.

//! \brief qchem.StateSink.Memory: the in-memory driver of \c StateSink / \c StateSource.  For a saver's unit test (a save -> load round
//! trip with no file, and an assert on what was written, by name) and for a state kept in RAM.  It behaves as the HDF5 driver does: a
//! scope or a dataset written twice THROWS, a real read of a complex dataset THROWS, a complex read of a real one promotes, a numeric
//! attribute reads as either number.
//! \ingroup qcState
//!
//! \anchor StateSinkMemory_usage
//! \par Usage
//! \code
//! import qchem.StateSink.Memory;
//! qchem::MemoryStateSink sink;
//! thing.Save(sink);
//! const qchem::MemoryStateSource src(sink);              // reads the same tree (a view: later writes show)
//! EXPECT_EQ(src.ReadRealMatrix("D"), expected);
//! \endcode
export module qchem.StateSink.Memory;
export import qchem.StateSink;

namespace qchem
{
struct MemoryNode;   //!< one scope of the tree (Imp)
}

export namespace qchem
{

//! \brief A scope of a tree in RAM, being written.  A default-constructed sink is a new root.
//!
//! \ref StateSinkMemory_usage "Sample"
class MemoryStateSink : public virtual StateSink
{
public:
    MemoryStateSink();
    ~MemoryStateSink() override;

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
    friend class MemoryStateSource;
    explicit MemoryStateSink(std::shared_ptr<MemoryNode>);
    std::shared_ptr<MemoryNode> itsNode;
};

//! \brief A scope of a tree in RAM, being read.  Built from a sink, it VIEWS that sink's tree.
//!
//! \ref StateSinkMemory_usage "Sample"
class MemoryStateSource : public virtual StateSource
{
public:
    explicit MemoryStateSource(const MemoryStateSink&);
    ~MemoryStateSource() override;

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
    explicit MemoryStateSource(std::shared_ptr<const MemoryNode>);
    std::shared_ptr<const MemoryNode> itsNode;
};

} // export namespace qchem
