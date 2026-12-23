// File: Common/stl_io.C  Write/read a container's size and elements, and print a vector or a list.
//! \file
//! \brief qchem.stl_io: \c Write / \c Read of a container's size and data, and a generic \c operator<< for a vector or a list.
//!
//! The \c operator<< sits in the GLOBAL namespace, so argument-dependent lookup reaches it from any namespace (kept there: moving it
//! risks lookup for no gain, user 2026-12-22, module review of qcCommon step 7 #9).
export module qchem.stl_io;
import std.compat;

export 
{
//
//  W/R size and data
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