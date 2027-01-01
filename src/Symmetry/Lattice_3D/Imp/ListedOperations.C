// File: Symmetry/Lattice_3D/Imp/ListedOperations.C
module qchem.Symmetry.Lattice_3D.ListedOperations;
import std.compat;
import qchem.Blaze;         // norm of an rvec3_t
import qchem.ParseNumber;

namespace qchem::Symmetry::Lattice_3D
{
namespace
{

double  Wrap(double x) { const double w=x-std::floor(x); return w>=1.0-1e-12 ? 0.0 : w; }
rvec3_t Wrap(const rvec3_t& f) { return rvec3_t(Wrap(f.x), Wrap(f.y), Wrap(f.z)); }
//! The shortest of the vectors that differ from \a d by whole numbers.
rvec3_t Nearest(const rvec3_t& d) { return rvec3_t(d.x-std::round(d.x), d.y-std::round(d.y), d.z-std::round(d.z)); }

using Parsed=Outcome<SymOp,std::string>;

//! "3", "0.25" or "1/3"; empty for anything else, a zero denominator included.
std::optional<double> Fraction(const std::string& s)
{
    const auto slash=s.find('/');
    if (slash==std::string::npos) return ParseNumber(s);
    const auto above=ParseNumber(s.substr(0, slash)), below=ParseNumber(s.substr(slash+1));
    if (!above || !below || *below==0.0) return std::nullopt;
    return *above / *below;
}

//! One operation: three sums of signed terms, a term being a number, a letter, or a number times a letter.
Parsed ReadOperation(const std::string& s)
{
    auto fail=[&](const std::string& why) {return Parsed::Fail("symmetry operation '"+s+"'"+why);};
    std::vector<std::string> parts;
    { std::string p; std::istringstream is(s); while (std::getline(is, p, ',')) parts.push_back(p); }
    if (parts.size()!=3) return fail(" does not have three components");
    SymOp op{rmat3_t(0,0,0, 0,0,0, 0,0,0), rvec3_t(0,0,0)};
    double tau[3]={0,0,0};
    for (int r=0;r<3;r++)
    {
        std::string e;
        for (const char c : parts[r]) if (!std::isspace((unsigned char)c)) e+=char(std::tolower((unsigned char)c));
        if (e.empty()) return fail(" has an empty component");
        size_t i=0;
        while (i<e.size())
        {
            double sign=1.0;
            while (i<e.size() && (e[i]=='+' || e[i]=='-')) { if (e[i]=='-') sign=-sign; i++; }
            std::string number;
            while (i<e.size() && (std::isdigit((unsigned char)e[i]) || e[i]=='.' || e[i]=='/')) number+=e[i++];
            if (i<e.size() && e[i]=='*') i++;
            double v=1.0;
            if (!number.empty())
            {
                const auto read=Fraction(number);
                if (!read) return fail(": '"+number+"' is not a number");
                v=*read;
            }
            if (i<e.size() && (e[i]=='x' || e[i]=='y' || e[i]=='z')) { op.W(r, e[i]-'x')+=sign*v; i++; }
            else if (!number.empty()) tau[r]+=sign*v;
            else return fail(": cannot read '"+e+"'");
        }
    }
    op.tau=rvec3_t(tau[0], tau[1], tau[2]);
    if (!(std::fabs(std::fabs(Determinant(op.W))-1.0)<=1e-6)) return fail(" does not keep the volume: its determinant is "+std::format("{:g}", Determinant(op.W)));
    return Parsed::Ok(op);
}

bool IsTranslation(const SymOp& op) { return SameLinearPart(op.W, rmat3_t(), 1e-9); }

using IntW=std::array<int,9>;
//! The matrix as whole numbers, or empty when it has none.
std::optional<IntW> Integer(const rmat3_t& W)
{
    IntW k;
    for (int i=0;i<3;i++) for (int j=0;j<3;j++)
    {
        const double r=std::round(W(i,j));
        if (std::fabs(W(i,j)-r)>1e-6) return std::nullopt;
        k[3*i+j]=(int)r;
    }
    return k;
}

} // anonymous

Outcome<ListedOperations,std::string> ListedOperations::Read(const std::vector<std::string>& operations)
{
    using Made=Outcome<ListedOperations,std::string>;
    std::vector<SymOp> ops;
    for (const std::string& s : operations)
    {
        const Parsed op=ReadOperation(s);
        if (!op) return Made::Fail(op.Error());
        ops.push_back(op.Value());
    }
    if (std::ranges::none_of(ops, [](const SymOp& op) {return IsTranslation(op) && norm(Nearest(op.tau))<1e-9;}))
        return Made::Fail("its symmetry operations do not include x,y,z");
    return Made::Ok(ListedOperations(std::move(ops)));
}

std::vector<rvec3_t> ListedOperations::Places(const rvec3_t& f, const rmat3_t& A, double tol) const
{
    std::vector<rvec3_t> places;
    for (const SymOp& op : itsOps)
    {
        const rvec3_t image=Wrap(op.W*f+op.tau);
        if (std::ranges::none_of(places, [&](const rvec3_t& p) {return norm(A*Nearest(image-p))<tol;})) places.push_back(image);
    }
    return places;
}

std::vector<rvec3_t> ListedOperations::Centrings() const
{
    std::vector<rvec3_t> centrings;
    for (const SymOp& op : itsOps)
    {
        if (!IsTranslation(op) || norm(Nearest(op.tau))<=1e-6) continue;
        const rvec3_t t=Wrap(op.tau);
        if (std::ranges::none_of(centrings, [&](const rvec3_t& u) {return norm(Nearest(u-t))<1e-6;})) centrings.push_back(t);
    }
    return centrings;
}

RotationComparison ListedOperations::CompareRotations(const rmat3_t& A, const StructureSymmetry& crystal, const rmat3_t& B) const
{
    const rmat3_t BInv=Invert(B);
    std::set<IntW> detected;
    for (const rmat3_t& R : crystal.Rotations())
    {
        const auto k=Integer(BInv*R*B);
        if (!k) throw std::logic_error("ListedOperations::CompareRotations: an operation of the crystal does not map the lattice B onto itself");
        detected.insert(*k);
    }
    RotationComparison c{.listed=0, .detected=detected.size(), .allFound=true};
    const rmat3_t toFile=Invert(A)*B, toCrystal=Invert(toFile);   // the columns of B along those of A
    std::vector<rmat3_t> seen;
    for (const SymOp& op : itsOps)
    {
        if (std::ranges::any_of(seen, [&](const rmat3_t& W) {return SameLinearPart(W, op.W, 1e-6);})) continue;
        seen.push_back(op.W);
        const auto k=Integer(toCrystal*op.W*toFile);
        c.allFound=c.allFound && k && detected.contains(*k);
    }
    c.listed=seen.size();
    return c;
}

} // namespace
