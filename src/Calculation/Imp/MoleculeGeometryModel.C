// File: Calculation/Imp/MoleculeGeometryModel.C  The molecule's model (V-PES-ISP step 2a): MoleculeSession's geometry half, moved unchanged.
module qchem.MoleculeGeometryModel;
import std.compat;
import qchem.Structure;                        // Structure (a point's atoms)
import qchem.Symmetry.Molecule.AbelianGroup;   // BuildAbelianGroup (a step must keep the SALC group)

namespace qchem
{

MoleculeGeometryModel::MoleculeGeometryModel(std::shared_ptr<const MoleculeSetup> setup, CarryRule carry) : itsSetup(std::move(setup)), itsCarry(carry)
{
    if (!itsSetup) throw std::invalid_argument("MoleculeGeometryModel: no setup");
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
    MoleculeSetup::Point at=itsSetup->MakePoint(R);   // the setup's TYPED point builder: the moved structure and the mesh maker over it

    // THE IMPOSED GROUP must survive (Q4): the SALC blocks are built on the abelian point group, so a step that changes it changes
    // the blocks the carry and the energy surface are written in -- a NEW setup, the user's choice.  A THROW: every driver that moves
    // atoms off the group runs a lower-group setup, so an off-group R here is a wiring defect (PotentialEnergySurface.C).
    if (itsSetup->imposed)
    {
        auto abelian=[&](const Structure& st)
        {
            std::vector<qchem::Symmetry::Molecule::SymPoint> pts;
            st.ForEachSite([&](int Z, const rvec3_t& r, bool){ pts.push_back({Z, r}); });
            return qchem::Symmetry::Molecule::BuildAbelianGroup(pts, itsSetup->opts.symmetryTol).table.symbol;
        };
        if (const std::string now=abelian(*at.structure), was=abelian(*itsSetup->structure); now!=was)
            throw std::invalid_argument("MoleculeSession::ConvergeAt: these positions lower the imposed abelian group "+was+" to "+now
                                        +" -- step through a map given the group's operations (CartesianMap), or resolve a new setup without the symmetry");
    }
    return Outcome<MoleculeSetup::Point, PESFailure>::Ok(std::move(at));
}

} //namespace qchem
