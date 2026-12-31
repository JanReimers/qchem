// File: Common/Imp/ParseNumber.C  A number read from text: a finite number, or a refusal, never a NaN.
module qchem.ParseNumber;
import std.compat;

std::optional<double> qchem::ParseNumber(const std::string& text)
{
    if (text.empty() || std::isspace(static_cast<unsigned char>(text.front()))) return std::nullopt;
    char* end=nullptr;
    const double x=std::strtod(text.c_str(), &end);
    const bool wholeText = end==text.c_str()+text.size();
    return wholeText && std::isfinite(x) ? std::optional<double>(x) : std::nullopt;
}

double qchem::StatedNumber(const std::string& text, const std::string& what)
{
    if (const auto x=ParseNumber(text)) return *x;
    throw std::invalid_argument(what+" is not a number: '"+text+"'");
}
