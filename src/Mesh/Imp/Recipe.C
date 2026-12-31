// File: Mesh/Imp/Recipe.C  The bodies of qchem.Mesh.Recipe: the uniform-mesh resolution bridge.
module;
#include <cassert>
module qchem.Mesh.Recipe;
import std.compat;
import qchem.Constants;   // π

namespace qchem::qcMesh
{

int UniformDivisions(double cellEdge, double eCut)
{
    assert(cellEdge>0.0 && "UniformDivisions: a cell edge is a positive length");
    assert(eCut>0.0 && "UniformDivisions: a cutoff of 0 does not select a resolution (use nUniform)");
    return std::max(1, int(ceil(2.0*cellEdge*sqrt(2.0*eCut)/π)));
}

double UniformCutoff(double cellEdge, int n)
{
    assert(cellEdge>0.0 && "UniformCutoff: a cell edge is a positive length");
    assert(n>0 && "UniformCutoff: a mesh has at least one division per axis");
    const double G=n*π/(2.0*cellEdge);   // invert n = 2 a sqrt(2E)/pi for sqrt(2E)
    return 0.5*G*G;
}

} //namespace qchem::qcMesh
