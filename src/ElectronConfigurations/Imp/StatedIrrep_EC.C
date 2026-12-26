// File: ElectronConfigurations/Imp/StatedIrrep_EC.C  Occupations stated per irrep and spin.
module qchem.ElectronConfiguration.StatedIrrep;
import std.compat;
import qchem.Symmetry.Factory;   // UnitFactory

namespace qchem {

StatedIrrep_EC::StatedIrrep_EC(std::map<std::string,Count> counts) : itsCounts(std::move(counts)) {}

int StatedIrrep_EC::GetN(const Irrep& irr) const
{
    const auto it=itsCounts.find(SpatialIrrep(irr.sym).Label());
    if (it==itsCounts.end()) return 0;   // an unstated irrep holds no electrons
    if (irr.ms==Spin::Up)   return it->second.up;
    if (irr.ms==Spin::Down) return it->second.down;
    return it->second.up+it->second.down;   // Spin::None: the unpolarized block holds both
}

ElectronConfiguration::syms_t StatedIrrep_EC::GetIrreps() const
{
    syms_t ret;
    ret.insert(Symmetry::UnitFactory());
    return ret;
}

void StatedIrrep_EC::Display() const
{
    std::cout << "stated per irrep:";
    for (const auto& [l,c] : itsCounts) std::cout << " " << l << " " << c.up << "/" << c.down;
    std::cout << std::endl;
}

StatedBlocks_EC::StatedBlocks_EC(std::vector<Block> blocks) : itsBlocks(std::move(blocks)) {}

int StatedBlocks_EC::GetN(const Irrep& irr) const
{
    for (const auto& b : itsBlocks)
        if (Symmetry::Compare(*b.sym, *irr.sym)==0)
            return irr.ms==Spin::Up ? b.up : irr.ms==Spin::Down ? b.down : b.up+b.down;
    return 0;
}

ElectronConfiguration::syms_t StatedBlocks_EC::GetIrreps() const
{
    syms_t ret;
    for (const auto& b : itsBlocks) ret.insert(b.sym);
    return ret;
}

void StatedBlocks_EC::Display() const
{
    std::cout << "stated per block:";
    for (const auto& b : itsBlocks) std::cout << " " << b.sym->GetLabel() << " " << b.up << "/" << b.down;
    std::cout << std::endl;
}

} // namespace qchem
