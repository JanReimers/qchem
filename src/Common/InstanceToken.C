// File: Common/InstanceToken.C  An object's INSTANCE identity: a never-reused serial, and a weak handle that says whether it still lives.
//
// HISTORY (doc/IntegralCacheOwnershipPlan.md §3b).  Keying by address was the June 2026 density-pointer bug: a new density at a freed one's
// address got its entries, and M_DFT_Water diverged at iteration 5.

//! \brief qchem.InstanceToken: an object's identity for a cache keyed by it: a serial number never reused, and a "still alive?" handle.
//! \ingroup qcCommon
//!
//! \anchor InstanceToken_usage
//! \par Usage
//! \include Common/examples/InstanceToken.C
//!
//! \par Why not the address, or the content
//! An address is used again after its object is freed, so a new object could be given the dead one's cache entries.  A key built from the
//! content is large (a fit basis's whole point set), and two objects with equal content are still two objects.  A serial number from a
//! process-wide counter has neither problem.  64 bits are enough: no cache key outlives its process.
export module qchem.InstanceToken;
import std.compat;

export namespace qchem
{

//! \brief An object's identity for a cache keyed by it: a serial never reused in the process, and a weak handle that expires when the
//! object dies.  The owner holds one as a member; a cache keys by \c Serial and keeps \c Alive beside it.  Thread-safe to construct.
//!
//! \ref InstanceToken_usage "Sample"
class InstanceToken
{
public:
    InstanceToken() : itsLife(std::make_shared<const uint64_t>(Next())) {}
    //! A copy is a NEW instance: it mints its own serial even when the two objects are equal.
    InstanceToken(const InstanceToken&) : InstanceToken() {}
    //! Assignment keeps this object's own identity: the identity belongs to the object, not to its value.
    InstanceToken& operator=(const InstanceToken&) {return *this;}

    //! This instance's serial: unique among every token the process has made, and never reused.
    uint64_t Serial() const {return *itsLife;}
    //! The weak handle a cache keeps beside the serial: expired exactly when the owning object is gone.
    std::weak_ptr<const uint64_t> Alive() const {return itsLife;}

private:
    static uint64_t Next()
    {
        // An atomic monotonic ID (CLAUDE.md, mutable statics): process-wide by design (no two live objects may share a serial,
        // whichever run made them), never reused, thread-safe by the atomic increment.
        static std::atomic<uint64_t> theSerial{0};
        return ++theSerial;
    }
    std::shared_ptr<const uint64_t> itsLife;   //!< holds the serial; its control block is what the weak handles watch
};

} // namespace qchem
