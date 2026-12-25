//! \file Common/InstanceToken.C
//! \brief An object's INSTANCE identity: a never-reused serial, and a weak handle that says whether it still lives.

//! \brief qchem.InstanceToken: an object's identity for a cache keyed by it, a never-reused serial plus a weak "still alive?" handle.
//! \ingroup qcCommon
//!
//! \anchor InstanceToken_usage
//! \par Usage
//! \code
//! import qchem.InstanceToken;
//! class FitBasis
//! {
//! public:
//!     const qchem::InstanceToken& Instance() const {return itsInstance;}
//! private:
//!     qchem::InstanceToken itsInstance;   // a copy of the object mints a NEW serial
//! };
//! // A cache keyed by the partner, never by its address:
//! std::map<uint64_t, Entry> cache;
//! cache[fit.Instance().Serial()] = Entry{fit.Instance().Alive(), table};
//! // Later: an entry whose partner is gone can never be hit again.
//! if (entry.alive.expired()) cache.erase(serial);
//! \endcode
//!
//! \par Design
//! doc/IntegralCacheOwnershipPlan.md §3b.  A cache that keys a table by ANOTHER object (an orbital block's ⟨ab|c⟩ against a fit basis c)
//! needs that object's identity.  Not its pointer: an address is reused after the object is freed, so a new partner at the old address
//! would get the dead one's entries (the June 2026 density-pointer bug, M_DFT_Water diverging at iteration 5).  Not a content string:
//! the key would be huge (a δ fit's point set) and two equal partners built apart are still two partners.  So a serial from a
//! process-wide counter, stamped at construction and never reused, held in a shared_ptr the owner keeps: the cache holds a weak_ptr
//! beside the serial and can tell on its own (expired()) that the partner is gone and its entries can never be hit again.
//!
//! A 64-bit serial, not a GUID: no cache key outlives its process (the stores are RAM only), so uniqueness inside one process is all a
//! key needs, and a serial is cheap, ordered and readable in a report.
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
    //! A copy is a NEW instance: it mints its own serial (an immutable exact copy sharing the serial would buy nothing, §3b).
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
