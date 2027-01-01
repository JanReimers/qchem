module;
#include <cassert>

module qchem.Structure;
import std.compat;

namespace qchem {

Molecule::Molecule(const Structure& atoms)
{
    for (const Site& a:atoms.Sites()) itsSites.push_back(a);
}

void Molecule::Insert(const Site& a)
{
    assert(a.Z>0 && a.Z<150);   // the Atom ctor's range check, now that a Site needs no Atom to be stored
    itsSites.push_back(a);
}


// Moved from the interface (D-BUILD-BLAST, lane B 2026-11-18): an edit here recompiles this TU, not the ~450 importers of qchem.Structure.
Molecule::Molecule() {}
std::shared_ptr<Structure> Molecule::Clone() const {return std::make_shared<Molecule>(*this);}
size_t Molecule::GetNumAtoms() const {return itsSites.size();}
Symmetry::StructureSymmetryPtr Molecule::DetectSymmetry(double tolLength) const
{
    std::vector<int> Z; std::vector<rvec3_t> R;
    for (const Site& s : itsSites) {Z.push_back(s.Z); R.push_back(s.R);}
    return Symmetry::StructureSymmetry::Detect(Z, R, tolLength);
}
Symmetry::GroupPtr Molecule::MakeSymmetry(const Symmetry::GroupTolerance& tol) const {return DetectSymmetry(tol.length)->MakeGroup(tol);}
const Site& Molecule::GetSite(size_t i) const {return itsSites[i];}
      Site& Molecule::GetSite(size_t i)       {return itsSites[i];}

} // namespace qchem