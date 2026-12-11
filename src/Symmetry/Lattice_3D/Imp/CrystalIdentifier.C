// File: Symmetry/Lattice_3D/Imp/CrystalIdentifier.C  Our own identifier behind the face, and the face's shared pieces (the identity's
// invariant, the operation-set comparison).  No spglib here: that is Imp/SpglibIdentifier.C alone.
module qchem.Symmetry.Lattice_3D.CrystalIdentifier;
import std.compat;

namespace qchem::Symmetry::Lattice_3D
{

const StandardSetting* CrystalIdentity::RequireStandard(std::string& why) const
{
    if (standard.has_value()==!whyNoStandard.empty())
        throw std::logic_error("CrystalIdentity: whyNoStandard must be filled exactly when standard is empty");
    if (!standard) {why=whyNoStandard; return nullptr;}
    return &*standard;
}

bool SameOperations(const CrystalIdentity& a, const CrystalIdentity& b, double tolerance)
{
    if (a.operations.size()!=b.operations.size()) return false;
    auto sameW=[](const Matrix3D<double>& x, const Matrix3D<double>& y)
    {
        for (int i=1;i<=3;i++) for (int j=1;j<=3;j++) if (std::abs(x(i,j)-y(i,j))>1e-9) return false;
        return true;
    };
    auto sameTau=[&](const rvec3_t& x, const rvec3_t& y)
    {
        const rvec3_t d=x-y;
        for (double c : {d.x, d.y, d.z}) if (std::abs(c-std::round(c))>tolerance) return false;
        return true;
    };
    std::vector<bool> used(b.operations.size(), false);
    for (const SpaceGroupOp& p : a.operations)
    {
        bool found=false;
        for (size_t j=0;j<b.operations.size() && !found;j++)
            if (!used[j] && sameW(p.W, b.operations[j].W) && sameTau(p.tau, b.operations[j].tau)) {used[j]=true; found=true;}
        if (!found) return false;
    }
    return true;
}

namespace
{
//! Ours: \c SpaceGroup::DetectWithin's operations.  It cannot yet NAME the group (no Hall-symbol table) or Niggli-reduce a lattice (no
//! Krivy-Gruber): both are refused by name, so a client keyed on a standard setting says why it has none.
class OwnIdentifier final : public CrystalIdentifier
{
public:
    std::string Name() const override {return "qchem SpaceGroup::DetectWithin";}
    Outcome<CrystalIdentity, IdentifyRefusal> Identify(const Matrix3D<double>& cell, const std::vector<AtomSite>& atoms, double tolerance) const override
    {
        CrystalIdentity id;
        id.operations=SpaceGroup::DetectWithin(cell, atoms, tolerance).Ops();
        id.whyNoStandard="qchem's own identifier finds the operations but cannot name the group yet (no Hall-symbol table)";
        return Outcome<CrystalIdentity, IdentifyRefusal>::Ok(std::move(id));
    }
    Outcome<Matrix3D<double>, IdentifyRefusal> NiggliReduce(const Matrix3D<double>&, double) const override
    {
        return Outcome<Matrix3D<double>, IdentifyRefusal>::Fail({IdentifyRefusal::Why::NotImplemented,
            "qchem's own identifier has no Niggli reduction yet (Krivy-Gruber, OpenWork) -- To fix this, please use the spglib identifier"});
    }
};
} // namespace

std::unique_ptr<CrystalIdentifier> MakeOwnIdentifier() {return std::make_unique<OwnIdentifier>();}

} // namespace qchem::Symmetry::Lattice_3D
