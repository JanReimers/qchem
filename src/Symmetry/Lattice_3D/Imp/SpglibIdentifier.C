// File: Symmetry/Lattice_3D/Imp/SpglibIdentifier.C  spglib behind the CrystalIdentifier face: the ONLY file that includes spglib.h (the user's
// shape 2026-12-11: no C struct, raw pointer or malloc'd array leaves it).  spg_get_dataset's result is copied into our CrystalIdentity at
// once and freed through a unique_ptr with spg_free_dataset as its deleter.  spglib (BSD-3-Clause, https://github.com/spglib/spglib) is
// pinned in the root CMakeLists (QCHEM_SPGLIB_PIN, with its smoke check); the record is doc/Records/SpglibBuild.md.
module;
#include <spglib.h>
module qchem.Symmetry.Lattice_3D.CrystalIdentifier;
import std.compat;

namespace qchem::Symmetry::Lattice_3D
{
namespace
{
void ToArray(const Matrix3D<double>& M, double out[3][3]) { for (int i=0;i<3;i++) for (int j=0;j<3;j++) out[i][j]=M(i+1,j+1); }
Matrix3D<double> FromArray(const double in[3][3])
{
    Matrix3D<double> M;
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) M(i+1,j+1)=in[i][j];
    return M;
}

class SpglibIdentifier final : public CrystalIdentifier
{
public:
    std::string Name() const override
    {
        return "spglib "+std::to_string(spg_get_major_version())+"."+std::to_string(spg_get_minor_version())+"."+std::to_string(spg_get_micro_version());
    }
    Outcome<CrystalIdentity, IdentifyRefusal> Identify(const Matrix3D<double>& cell, const std::vector<AtomSite>& atoms, double tolerance) const override
    {
        using O=Outcome<CrystalIdentity, IdentifyRefusal>;
        double lattice[3][3];
        ToArray(cell, lattice);   // spglib's lattice holds the vectors as COLUMNS, as our cell does
        std::vector<std::array<double,3>> pos(atoms.size());
        std::vector<int> types(atoms.size());
        for (size_t i=0;i<atoms.size();i++) {pos[i]={atoms[i].f.x, atoms[i].f.y, atoms[i].f.z}; types[i]=atoms[i].species;}
        const std::unique_ptr<SpglibDataset, decltype(&spg_free_dataset)>
            d(spg_get_dataset(lattice, reinterpret_cast<const double(*)[3]>(pos.data()), types.data(), int(atoms.size()), tolerance), &spg_free_dataset);
        if (!d) return O::Fail({IdentifyRefusal::Why::NoSymmetryFound, std::string("spglib finds no space group at tolerance ")
                                +std::to_string(tolerance)+" bohr ("+spg_get_error_message(spg_get_error_code())+")"});
        CrystalIdentity id;
        for (int k=0;k<d->n_operations;k++)
        {
            SpaceGroupOp op;
            for (int i=0;i<3;i++) for (int j=0;j<3;j++) op.W(i+1,j+1)=d->rotations[k][i][j];
            auto wrap=[](double t){ t-=std::floor(t); return t>=1.0-1e-12 ? 0.0 : t; };
            op.tau=rvec3_t(wrap(d->translations[k][0]), wrap(d->translations[k][1]), wrap(d->translations[k][2]));
            id.operations.push_back(op);
        }
        StandardSetting s;
        s.number=d->spacegroup_number;
        s.hallNumber=d->hall_number;
        s.international=d->international_symbol;
        s.hall=d->hall_symbol;
        s.centring=spg_get_spacegroup_type(d->hall_number).international_short[0];
        s.transformation=FromArray(d->transformation_matrix);
        s.originShift=rvec3_t(d->origin_shift[0], d->origin_shift[1], d->origin_shift[2]);
        s.conventional=FromArray(d->std_lattice);
        for (int i=0;i<d->n_atoms;i++) s.wyckoff.push_back(std::string(1, char('a'+d->wyckoffs[i])));
        id.standard=std::move(s);
        return O::Ok(std::move(id));
    }
    Outcome<Matrix3D<double>, IdentifyRefusal> NiggliReduce(const Matrix3D<double>& lattice, double tolerance) const override
    {
        using O=Outcome<Matrix3D<double>, IdentifyRefusal>;
        double l[3][3];
        ToArray(lattice, l);
        if (!spg_niggli_reduce(l, tolerance)) return O::Fail({IdentifyRefusal::Why::NotALattice, "spglib cannot Niggli-reduce this lattice"});
        return O::Ok(FromArray(l));
    }
};
} // namespace

std::unique_ptr<CrystalIdentifier> MakeSpglibIdentifier() {return std::make_unique<SpglibIdentifier>();}

} // namespace qchem::Symmetry::Lattice_3D
