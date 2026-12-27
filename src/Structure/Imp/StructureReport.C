// File: Structure/Imp/StructureReport.C  A structure's facts in the run report.
module qchem.Structure.Report;
import std.compat;
import qchem.UnitCell;        // CellGeometry: the box, when the structure has one
import qchem.PeriodicTable;   // the element symbols
import qchem.Reporting;
import qchem.Constants;   // Pi

namespace qchem
{
static report::json CellJson(const CellGeometry& cell)
{
    const Matrix3D<double> A=cell.GetCellMatrix();   // 1-based; its COLUMNS are the lattice vectors
    std::array<rvec3_t,3> a;
    for (int i=0;i<3;i++) a[size_t(i)]=rvec3_t(A(1,i+1), A(2,i+1), A(3,i+1));
    const auto degrees=[](const rvec3_t& u, const rvec3_t& v) {return std::acos(std::clamp(u*v/(norm(u)*norm(v)), -1.0, 1.0))*180.0/Pi;};
    const report::Unit bohr{"bohr", 6, true}, angle{"°", 6};
    report::json vectors=report::json::array();
    for (const auto& [name, v] : std::views::zip(std::array{"a","b","c"}, a))
        vectors.push_back(report::WithUnits({{"vector",name}, {"length",norm(v)}, {"x",v.x}, {"y",v.y}, {"z",v.z}},
                                            {{"length",bohr}, {"x",bohr}, {"y",bohr}, {"z",bohr}}));
    return report::WithUnits({{"alpha",degrees(a[1],a[2])}, {"beta",degrees(a[0],a[2])}, {"gamma",degrees(a[0],a[1])},
                              {"volume",cell.GetCellVolume()}, {"vectors",vectors}},
                             {{"alpha",angle}, {"beta",angle}, {"gamma",angle}, {"volume",{"bohr³", 6}}});
}

void ReportStructure(const Structure& st, const std::function<double(int)>& coreChargeOf)
{
    report::Set("nAtoms", (long)st.GetNumAtoms());
    // One value, not a scope of its own: a nested scope renders itself, and the caller's section would print the cell a second time.
    if (const auto* cell=dynamic_cast<const CellGeometry*>(&st)) report::Set("cell", CellJson(*cell));   // the site set's box, when it has one
    const report::Unit position{"bohr", 6, true};
    report::json atoms=report::json::array();
    for (const Site& s : st.Sites())
        atoms.push_back(report::WithUnits({{"element",thePeriodicTable().GetSymbol(size_t(s.Z))}, {"x",s.R.x}, {"y",s.R.y}, {"z",s.R.z},
                                           {"netCharge", s.netCharge-(coreChargeOf ? coreChargeOf(s.Z) : 0.0)}},
                                          {{"x",position}, {"y",position}, {"z",position}}));
    report::Set("atoms", atoms);
}
}
