// File: Calculation/Imp/MoleculeGeometryModel.C  The molecule's model (V-PES-ISP step 2a): MoleculeSession's geometry half, moved unchanged.
module qchem.MoleculeGeometryModel;
import std.compat;
import qchem.Structure;                        // Structure (a point's atoms)

namespace qchem
{

MoleculeGeometryModel::MoleculeGeometryModel(std::shared_ptr<const MoleculeSetup> setup, CarryRule carry) : itsSetup(std::move(setup)), itsCarry(carry)
{
    if (!itsSetup) throw std::invalid_argument("MoleculeGeometryModel: no setup");
    itsSetup->RefuseUnderAWholeGroup("moving the atoms");
}

PESGeometry MoleculeGeometryModel::Reference() const
{
    PESGeometry g;   // no cell
    itsSetup->structure->ForEachSite([&](int Z, const rvec3_t& r, bool){ g.R.push_back(r); g.Z.push_back(Z); });
    return g;
}

void MoleculeGeometryModel::CheckGeometry(const std::optional<rmat3_t>& cell, const std::vector<rvec3_t>& R) const
{
    if (cell) throw std::invalid_argument("MoleculeSession::ConvergeAt: a molecule has no cell -- pass an empty one (Reference().cell)");
    const size_t nAtoms=itsSetup->structure->GetNumAtoms();
    if (R.size()!=nAtoms)
        throw std::invalid_argument("MoleculeSession::ConvergeAt: "+std::to_string(R.size())+" positions for "+std::to_string(nAtoms)+" atoms");
}

Outcome<MoleculeSetup::Point, PESFailure> MoleculeGeometryModel::At(const std::optional<rmat3_t>& cell, const std::vector<rvec3_t>& R) const
{
    CheckGeometry(cell, R);
    // The setup's TYPED point builder: the moved structure, the mesh maker over it, and the imposed group on it -- which must survive the step (Q4), so it throws there.
    return Outcome<MoleculeSetup::Point, PESFailure>::Ok(itsSetup->MakePoint(R));
}

} //namespace qchem
