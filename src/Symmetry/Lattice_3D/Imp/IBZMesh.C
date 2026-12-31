// File: Symmetry/Lattice_3D/Imp/IBZMesh.C
module qchem.Symmetry.Lattice_3D.IBZMesh;
import std.compat;

namespace qchem::Symmetry::Lattice_3D
{

double IBZMesh::WeightSum() const
{
    double s = 0.0;
    for (const auto& p : points) s += p.weight;
    return s;
}

} // namespace
