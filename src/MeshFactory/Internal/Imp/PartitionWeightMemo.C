// File: MeshFactory/Internal/Imp/PartitionWeightMemo.C  The kept partition weights: lookup, insertion, release.
module qchem.MeshFactory.Internal.PartitionWeightMemo;
import std.compat;

namespace qchem
{

PartitionRule::PartitionRule(const qcMesh::MeshParams& mp, size_t s, const rvec3vec_t& dirs, std::vector<size_t> rep)
    : partition(mp.partition), order(mp.beckeOrder), eps(mp.beckeEps), site(s), representative(std::move(rep))
{
    directions.reserve(3*dirs.size());
    for (size_t j=0; j<dirs.size(); j++) directions.insert(directions.end(), {dirs[j].x, dirs[j].y, dirs[j].z});
}

void PartitionWeightMemo::Keep(bool on)
{
    const std::lock_guard<std::mutex> held(itsLock);
    itsKeep=on;
    if (!on) std::vector<Entry>().swap(itsEntries);
}

std::vector<std::vector<double>> PartitionWeightMemo::Find(const PartitionRule& rule, const rvec_t& radii) const
{
    std::vector<std::vector<double>> found(radii.size());
    const std::lock_guard<std::mutex> held(itsLock);
    for (const Entry& e : itsEntries)
    {
        if (!(e.rule==rule)) continue;
        for (size_t i=0; i<radii.size(); i++) if (auto row=e.rows.find(radii[i]); row!=e.rows.end()) found[i]=row->second;
    }
    return found;
}

void PartitionWeightMemo::Add(const PartitionRule& rule, double radius, std::vector<double> row)
{
    const std::lock_guard<std::mutex> held(itsLock);
    if (!itsKeep) return;
    auto e=std::ranges::find_if(itsEntries, [&](const Entry& x){return x.rule==rule;});
    if (e==itsEntries.end()) e=itsEntries.insert(itsEntries.end(), Entry{rule, {}});
    e->rows.emplace(radius, std::move(row));
}

double PartitionWeightMemo::Bytes() const
{
    const std::lock_guard<std::mutex> held(itsLock);
    double b=0.0;
    for (const Entry& e : itsEntries)
    {
        b+=double(sizeof(double)*e.rule.directions.size()+sizeof(size_t)*e.rule.representative.size());
        for (const auto& row : std::views::values(e.rows)) b+=double(sizeof(double)*row.size());
    }
    return b;
}

} //namespace qchem
