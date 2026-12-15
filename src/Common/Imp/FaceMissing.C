// File: Common/Imp/FaceMissing.C  The demangler and FaceMissing's message.
module;
#include <cxxabi.h>
module qchem.FaceMissing;

namespace qchem
{

std::string DemangledName(const std::type_info& t)
{
    int status=0;
    std::unique_ptr<char, void(*)(void*)> d(abi::__cxa_demangle(t.name(), nullptr, nullptr, &status), std::free);
    return (status==0 && d) ? std::string(d.get()) : std::string(t.name());
}

namespace
{
std::string Message(const std::string& found, const std::string& wanted, const std::string& who, const std::string& context,
                    const std::string& fix)
{
    std::string m=who+": ";
    if (!context.empty()) m+="("+context+") ";
    m+=found+" does not provide the required face "+wanted+".";
    if (!fix.empty()) m+="  -- To fix this, please "+fix;
    return m;
}
} //namespace

FaceMissing::FaceMissing(std::string found, std::string wanted, std::string who, std::string context, std::string fix)
    : std::logic_error(Message(found, wanted, who, context, fix))
    , itsFound(std::move(found)), itsWanted(std::move(wanted)), itsWho(std::move(who)), itsContext(std::move(context))
{}

} //namespace qchem
