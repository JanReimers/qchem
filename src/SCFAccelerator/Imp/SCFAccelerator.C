// File: SCFAccelerator/Imp/SCFAccelerator.C  The bodies of qchem.SCFAccelerator's free functions.
module qchem.SCFAccelerator;

namespace qchem::SCFAccelerators
{

OccupiedNorm BlockShare(const Irrep& irrep, double blockNorm, double traceDp)
{
    if (!irrep.sym) throw std::logic_error("SCFAccelerators::BlockShare: an irrep with no spatial symmetry");
    return OccupiedNorm::Block(blockNorm, irrep.sym->GetWeight(), double(irrep.sym->GetDegeneracy()), double(irrep.GetDegeneracy()), traceDp);
}

} //namespace
