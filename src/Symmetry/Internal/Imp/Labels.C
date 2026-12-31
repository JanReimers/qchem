// File: Symmetry/Internal/Imp/Labels.C  See the interface.
module qchem.Symmetry.Internal.Labels;
import std.compat;

namespace qchem
{
std::string_view LLabel(int l)
{
    static constexpr std::string_view kLetters[]={"s","p","d","f","g","h","i","k"};
    constexpr int n=static_cast<int>(std::size(kLetters));
    if (l<0 || l>=n) throw std::out_of_range("LLabel: l="+std::to_string(l)+" has no spectroscopic letter here (0.."+std::to_string(n-1)+")");
    return kLetters[l];
}

std::string JLabel(int twoj)
{
    if (twoj<1 || twoj%2==0) throw std::invalid_argument("JLabel: 2j="+std::to_string(twoj)+" is not an odd positive integer");
    return std::to_string(twoj)+"/2";
}

std::string Superscript(int n)
{
    static constexpr std::string_view kDigits[]={"⁰","¹","²","³","⁴","⁵","⁶","⁷","⁸","⁹"};
    if (n<0) throw std::out_of_range("Superscript: n="+std::to_string(n)+" is negative");
    std::string r;
    for (char c : std::to_string(n)) r+=kDigits[c-'0'];
    return r;
}
}
