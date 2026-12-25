// File: Common/stl_io.C  Print a vector's or a set's elements.
//! \file Common/stl_io.C
//! \brief qchem.stl_io: \c operator<< for a \c std::vector or \c std::set, printing the elements space-separated, and the \c Write
//! it calls.

//! \brief qchem.stl_io: print a container's elements: \c operator<< for \c std::vector and \c std::set, and the \c Write it uses.
//! \ingroup qcCommon
//!
//! \anchor stl_io_usage
//! \par Usage
//! \code
//! import qchem.stl_io;
//! std::vector<int> v{1, 2, 3};
//! std::cout << v << "\n";          // "1 2 3 " (elements, space-separated; no size, no brackets)
//! qchem::Write(std::cout, owned);  // a vector of unique_ptr: prints each pointee
//! \endcode
//! For a test or a debug print; a run's output goes through the run report.
//!
//! \par Design
//! The \c operator<< sits in the GLOBAL namespace, so argument-dependent lookup reaches it from any namespace (kept there: moving it
//! risks lookup for no gain, user 2026-12-22, module review of qcCommon step 7 #9).
export module qchem.stl_io;
import std.compat;

export 
{
//
//  Write the elements, space-separated (no size: the commented-out line below was the old size prefix)
//
template <template<class> class V,class T> std::ostream& Write(std::ostream& os,const V<T>& v)
{
    // os << v.size() << " ";
    for (auto i:v) os << i << " ";
    return os;
}
template <template<class> class V,class T> std::ostream& Write(std::ostream& os,const V<std::unique_ptr<T>>& v)
{
    for (auto& i:v) os << *i.get() << " ";
    return os;
}

//
//  Generic streaming operators.
//
template <class T> std::ostream& operator<<(std::ostream& os,const std::vector<T>& v) {return Write(os,v);}
template <class T> std::ostream& operator<<(std::ostream& os,const std::set   <T>& s) {return Write(os,s);}

} //export block

// These container op<< live in the global namespace (std-container args put nothing useful into ADL).
// Project code now lives in qchem::*, where unqualified operator lookup stops at the qchem scope
// (which holds Vector3D/blaze operators) before reaching global -- so re-expose them in qchem too.
export namespace qchem { using ::operator<<; }