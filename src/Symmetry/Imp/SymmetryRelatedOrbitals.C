// File: Symmetry/Imp/SymmetryRelatedOrbitals.C
module qchem.Symmetry.SymmetryRelatedOrbitals;
import std.compat;
import qchem.Symmetry.Lattice_3D.BlochQN;            // Getk
import qchem.Symmetry.Lattice_3D.BlochOperationRep;  // ImageOfK

namespace qchem::Symmetry
{

namespace
{
//! The same k point, up to a reciprocal-lattice vector.
bool SameK(const rvec3_t& a, const rvec3_t& b)
{
    const rvec3_t d=a-b;
    return std::abs(d.x-std::round(d.x))<1e-9 && std::abs(d.y-std::round(d.y))<1e-9 && std::abs(d.z-std::round(d.z))<1e-9;
}
} //anon

SymmetryRelatedOrbitals::SymmetryRelatedOrbitals(std::vector<SymOp> ops, const std::vector<Block>& blocks)
    : itsOps(std::move(ops))
{
    for (const Block& b : blocks)
    {
        if (!b.functions) throw std::invalid_argument("SymmetryRelatedOrbitals: block "+b.irrep.Label()+" has no functions");
        itsBlocks.push_back({Lattice_3D::Getk(b.irrep.sym), b.irrep.ms, b.functions});
    }
}

std::optional<size_t> SymmetryRelatedOrbitals::ImageOf(size_t op, size_t block) const
{
    const SymOp& g=itsOps.at(op);
    const AtK& from=itsBlocks.at(block);
    Spin spin=from.spin;
    if (g.sigma==SpinAction::Flip && spin!=Spin::None) spin = spin==Spin::Up ? Spin::Down : Spin::Up;
    const rvec3_t k=Lattice_3D::ImageOfK(g, from.k);
    for (size_t b=0; b<itsBlocks.size(); b++) if (itsBlocks[b].spin==spin && SameK(itsBlocks[b].k, k)) return b;
    return std::nullopt;
}

Outcome<mat_t<dcmplx>,std::string> SymmetryRelatedOrbitals::Matrix(size_t op, size_t block) const
{
    using O=Outcome<mat_t<dcmplx>,std::string>;
    try                                  {return O::Ok(itsBlocks.at(block).functions->OrbitalImage(itsOps.at(op)));}
    catch (const std::runtime_error& e)  {return O::Fail(e.what());}
}

std::string SymmetryRelatedOrbitals::Describe(size_t op) const
{
    const SymOp& g=itsOps.at(op);
    std::ostringstream os;
    os<<"W=";
    for (int i=0;i<3;i++) {os<<(i>0 ? "," : "["); for (int j=0;j<3;j++) os<<(j>0 ? " " : "")<<std::lround(g.W(i,j));}
    os<<"]  tau=("<<std::setprecision(4)<<g.tau.x<<","<<g.tau.y<<","<<g.tau.z<<")"<<(g.sigma==SpinAction::Flip ? " sigma" : "");
    return os.str();
}

} //namespace
