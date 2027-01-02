// File: Symmetry/Molecule/Internal/Imp/PointGroupIrreps.C  The regular representation, and the rules for the names.
module qchem.Symmetry.Molecule.Internal.PointGroupIrreps;
import std.compat;
import qchem.Symmetry.Molecule.Internal.PointGroup;   // Op
import qchem.Constants;                               // π
import qchem.Vector3D;                                // Cross

namespace qchem::Symmetry::Molecule
{
constexpr double kSame=1e-6;   // of two matrices, or two characters

static double Trace(const rmat3_t& R) {return R(0,0)+R(1,1)+R(2,2);}

//! A group's operations, looked up by their matrices.
class Lookup
{
public:
    explicit Lookup(const std::vector<rmat3_t>& ops) : itsOps(ops) {}
    std::optional<size_t> operator()(const rmat3_t& R) const
    {
        for (const auto& [k, op] : std::views::enumerate(itsOps))
        {
            double d=0;
            for (int i=0;i<3;i++) for (int j=0;j<3;j++) d=std::max(d, std::fabs(op(i,j)-R(i,j)));
            if (d<kSame) return size_t(k);
        }
        return std::nullopt;
    }
    std::optional<size_t> operator()(const SymOp& op) const {return (*this)(op.W);}
    //! How many times the operation must be repeated to give the identity.
    int Order(size_t k) const
    {
        int n=1;
        for (rmat3_t R=itsOps[k]; Trace(R)<3.0-kSame && n<int(itsOps.size()); R=R*itsOps[k]) n++;
        return n;
    }
private:
    const std::vector<rmat3_t>& itsOps;
};

//! \f$M(g)\f$ takes operation \f$j\f$ to \f$gj\f$.
static std::vector<rmat_t> RegularRepresentation(const std::vector<rmat3_t>& ops, const Lookup& find)
{
    std::vector<rmat_t> M;
    for (const rmat3_t& g : ops)
    {
        rmat_t m(ops.size(), ops.size(), 0.0);
        for (const auto& [j, op] : std::views::enumerate(ops))
        {
            const auto product=find(rmat3_t(g*op));
            if (!product) throw std::logic_error("PointGroupIrreps: the operations are not a group");
            m(*product, j)=1.0;
        }
        M.push_back(std::move(m));
    }
    return M;
}

//! What the names are read from: for each irrep, whether a certain operation leaves it (1) or reverses it (-1).
class Names
{
public:
    Names(const std::vector<rmat3_t>& ops, const Lookup& find, const rvec3_t& z, const rvec3_t& x);
    std::string operator()(const IrrepMatrices<double>& irrep) const;
    std::optional<AxialNumber> Axis(const IrrepMatrices<double>& irrep) const;
private:
    std::string Cubic(size_t d, const rvec_t& chi) const;
    std::string Axial(size_t d, const rvec_t& chi) const;
    int         Λ    (size_t d, const rvec_t& chi) const;

    std::optional<size_t> itsInversion, itsMirrorAcross;   //!< g or u; ' or ''
    bool                  itsCubic=false, itsIcosahedral=false;
    std::optional<size_t> itsKey;          //!< cubic and icosahedral groups: what tells A1 from A2 and T1 from T2
    std::vector<size_t>   itsHalfTurns;    //!< D2 and D2h: the half turns about z, y and x, which give B1, B2 and B3
    std::optional<size_t> itsAlternating;  //!< a turn about z, with or without a reflection, of even order: A keeps its sign and B does not
    std::optional<size_t> itsSecond;       //!< a half turn about x, or else the mirror that holds x: 1 or 2
    std::optional<size_t> itsMirror;       //!< the mirror that holds z and x
    std::optional<size_t> itsTurn;         //!< the turn that numbers E1, E2, ...
    int                   itsTurnOrder=1;
};

Names::Names(const std::vector<rmat3_t>& ops, const Lookup& find, const rvec3_t& z, const rvec3_t& x)
{
    const rvec3_t y=Cross(z,x);
    itsInversion=find(Op::Inversion());

    auto any=[&](bool proper, double trace, int order) -> std::optional<size_t>
    {
        for (size_t k=0; k<ops.size(); k++)
            if ((Determinant(ops[k])>0)==proper && std::fabs(Trace(ops[k])-trace)<kSame && find.Order(k)==order) return k;
        return std::nullopt;
    };
    const auto threefold=std::ranges::count_if(ops, [](const rmat3_t& R) {return Determinant(R)>0 && std::fabs(Trace(R))<kSame;});
    if (threefold>=8)   // four axes or more
    {
        itsCubic=true;
        const auto fiveFold=any(true, 1.0+2.0*std::cos(2.0*π/5), 5), fourFold=any(true, 1.0, 4), turnAndReflection=any(false, -1.0, 4);
        itsIcosahedral=fiveFold.has_value();
        itsKey= fiveFold ? fiveFold : fourFold ? fourFold : turnAndReflection;
        return;
    }

    itsMirrorAcross=find(Op::Sigma(z));
    int n=1;
    for (int m=2; m<=int(ops.size()); m++) if (find(Op::Cn(z,m))) n=m;
    const auto turn=find(Op::Cn(z,n)), improper=itsMirrorAcross ? std::nullopt : find(Op::Sn(z,2*n));   // S_2n of a group S_2n or D_nd
    const auto halfTurn=find(Op::Cn(x,2));
    itsMirror=find(Op::Sigma(y));
    itsSecond= halfTurn ? halfTurn : itsMirror;
    if (n==2 && halfTurn && !improper) itsHalfTurns={turn.value(), find(Op::Cn(y,2)).value(), *halfTurn};
    if (n%2==0) itsAlternating= improper ? improper : turn;
    // With an inversion and n odd, S_2n is the inversion times a turn: g and u say that already.
    const bool byImproper= improper && !itsInversion;
    itsTurn     = byImproper ? improper : turn;
    itsTurnOrder= byImproper ? 2*n : n;
}

std::string Names::Cubic(size_t d, const rvec_t& chi) const
{
    static constexpr std::array<std::string_view,6> letter{"","A","E","T","G","H"};
    std::string name(letter.at(d));
    const bool numbered= itsKey && (d==3 || (d==1 && !itsIcosahedral));
    return numbered ? name+(chi[*itsKey]>0 ? "1" : "2") : name;
}

int Names::Λ(size_t d, const rvec_t& chi) const   // chi = d cos(2 pi Λ / n) on the turn
{
    for (int k=0; 2*k<=itsTurnOrder; k++)
        if (std::fabs(chi[itsTurn.value()]-double(d)*std::cos(2.0*π*k/itsTurnOrder))<kSame) return k;
    throw std::logic_error("PointGroupIrreps: z is not the group's axis");
}

std::optional<AxialNumber> Names::Axis(const IrrepMatrices<double>& irrep) const
{
    if (itsCubic) return std::nullopt;
    const rvec_t& chi=irrep.characters;
    AxialNumber a{.Λ=Λ(irrep.Dimension(), chi), .even={}, .mirrors={}};
    if (itsInversion)                         a.even   =chi[*itsInversion]>0;
    if (itsMirror && irrep.Dimension()==1)    a.mirrors=chi[*itsMirror]>0;
    return a;
}

std::string Names::Axial(size_t d, const rvec_t& chi) const
{
    if (d==2) return "E"+std::to_string(Λ(d, chi));
    if (d!=1) throw std::logic_error("PointGroupIrreps: a group with one axis has an irrep of dimension "+std::to_string(d));
    if (!itsHalfTurns.empty())
    {
        if (std::ranges::all_of(itsHalfTurns, [&](size_t k) {return chi[k]>0;})) return "A";
        return "B"+std::to_string(1+(std::ranges::find_if(itsHalfTurns, [&](size_t k) {return chi[k]>0;})-itsHalfTurns.begin()));
    }
    const std::string letter= itsAlternating && chi[*itsAlternating]<0 ? "B" : "A";
    return itsSecond ? letter+(chi[*itsSecond]>0 ? "1" : "2") : letter;
}

std::string Names::operator()(const IrrepMatrices<double>& irrep) const
{
    const rvec_t&     chi =irrep.characters;
    const std::string name= itsCubic ? Cubic(irrep.Dimension(), chi) : Axial(irrep.Dimension(), chi);
    if (itsInversion)    return name+(chi[*itsInversion]>0 ? "g" : "u");
    if (itsMirrorAcross) return name+(chi[*itsMirrorAcross]>0 ? "'" : "''");
    return name;
}

//! The place of a name in the usual tables.
static std::tuple<bool,size_t,size_t,std::string> Place(const std::string& name)
{
    const bool second=name.ends_with("u") || name.ends_with("''");
    return {second, std::string_view("ABETGH").find(name.at(0)), name.size(), name};   // by length first: E2 before E10
}

std::vector<NamedIrrep> PointGroupIrreps(const std::vector<rmat3_t>& ops, const rvec3_t& z, const rvec3_t& x)
{
    const Lookup find(ops);
    std::vector<IrrepMatrices<double>> irreps=FindIrreps(RegularRepresentation(ops, find));

    const Names nameOf(ops, find, z, x);
    std::vector<NamedIrrep> named;
    for (auto& irrep : irreps)
    {
        std::string name=nameOf(irrep);
        const auto  axial=nameOf.Axis(irrep);
        named.push_back({std::move(name), std::move(irrep), axial});
    }
    // A number that would be 1 for every E is left out.
    const bool numbered=std::ranges::any_of(named, [](const NamedIrrep& i) {return i.name.size()>1 && i.name[0]=='E' && i.name[1]>'1' && i.name[1]<='9';});
    if (!numbered) for (auto& i : named) if (i.name.starts_with("E1")) i.name.erase(1,1);
    std::ranges::sort(named, {}, [](const NamedIrrep& i) {return Place(i.name);});
    if (const auto twice=std::ranges::adjacent_find(named, {}, &NamedIrrep::name); twice!=named.end())
        throw std::logic_error("PointGroupIrreps: two irreps are called "+twice->name+": z and x are not the group's axes");
    return named;
}

} //namespace
