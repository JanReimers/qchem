// File: EnergyLevel.C  Energy level with degeneracy and orbital list.
module;
#include <cassert>
module qchem.EnergyLevel;
import std.compat;
import qchem.FormatGuard;   // FormatGuard

namespace qchem::Orbitals
{

EnergyLevel::EnergyLevel(const Orbital* o)
    : e(o->GetEigenEnergy()), occ(o->GetOccupation()), degen(o->GetDegeneracy()), qns(o->GetQNs())
{};

EnergyLevel::EnergyLevel(const EnergyLevel& el) 
: e(el.e), occ(el.occ), degen(el.degen), qns(el.qns)//, orbital(el.orbital)
{}


void EnergyLevel::merge(const EnergyLevel& el)
{
    occ+=el.occ;
    // if (occ==1 && el.occ==1)
    //     std::cout << "adding first electron" << std::endl;
    // if (occ >1)
    //     std::cout << "occ=" << occ << std::endl;
    degen+=el.degen;
    assert(qns.ms==el.qns.ms);
    // Should we had lists of QNs and Orbitals?
}

void EnergyLevel::Report(std::ostream& os) const
{
    qchem::FormatGuard keep(os);
    os.setf(std::ios::fixed,std::ios::floatfield);
    os << std::setw(14) << std::setprecision(8) << e 
       << " (" << std::setw(2) << std::setprecision(0) << occ 
       << "/"  << std::setw(2) << degen 
       << ") " << qns.Label();
}

const EnergyLevel& EnergyLevels::find(const Orbital_QNs& oqns) const
{
    auto i=itsQNLevels.find(oqns);
    if (i==itsQNLevels.end())
    {
        std::cout << "EnergyLevels cannot find:" << oqns.Label() << " int this list:" << std::endl;
        for (auto o:itsQNLevels)
            std::cout << "   " << o.first.Label() << std::endl;
    }
    assert(i!=itsQNLevels.end());
    return i->second;
}

void EnergyLevels::merge(const EnergyLevels& els)
{
    for (auto& el:els) insert(el.second);
}

void EnergyLevels::merge(const EnergyLevels& els, double tol)
{
    for (auto& el:els)
    {
        const Irrep el_qns(el.second.qns);
        // Scan the WHOLE ±tol window for a mergeable host (the old code tested only the FIRST level in
        // the window -- an order-dependent miss).  A host is: the SAME irrep (the historical rule), or --
        // when BOTH symmetries opt in (Symmetry::MergeAcrossIrreps, i.e. crystal k-points) -- any level of
        // the same spin channel: a k-STAR of band levels is one degenerate multiplet of the crystal group, and
        // MergeTol's contract is to fuse it (display/cfg layer; the occupation decisions are per-block,
        // upstream in tIrrepWF::FillOrbitals).
        auto il=itsELevels.lower_bound(el.first-tol);
        auto iu=itsELevels.upper_bound(el.first+tol);
        auto host=itsELevels.end();
        for (auto i=il; i!=iu; ++i)
        {
            const Irrep i_qns(i->second.qns);
            const bool symmatch  = (i_qns.SequenceIndex() == el_qns.SequenceIndex());
            const bool starmatch = el_qns.sym->MergeAcrossIrreps() && i_qns.sym->MergeAcrossIrreps()
                                && i->second.qns.ms == el.second.qns.ms;
            if (symmatch || starmatch) { host=i; break; }
        }
        if (host==itsELevels.end()) {insert(el.second); continue;}
        // Fuse the partner into its host in BOTH views.  The (n,sym) map holds one entry per MEMBER of a level (the host's and
        // each earlier partner's), each a copy of the whole level stamped with the host's QNs: refresh every one of them, then
        // file the new partner's QNs on the merged level too.  (Until 2026-12-12 only the energy view was updated, so a lookup
        // answered a 2-fold level as 1/1 and a partner as absent.)
        const Orbital_QNs hostQNs=host->second.qns;
        host->second.merge(el.second);
        // (Copy-constructed, not assigned: EnergyLevel's user-provided copy constructor makes its implicit assignment deprecated.)
        std::vector<Orbital_QNs> members{el.second.qns};
        for (const auto& [q,level] : itsQNLevels)
            if (!(level.qns<hostQNs) && !(hostQNs<level.qns)) members.push_back(q);
        for (const Orbital_QNs& q : members) {itsQNLevels.erase(q); itsQNLevels.emplace(q, host->second);}
    }
}


void EnergyLevels::Report(std::ostream& os) const
{
    for (auto el:itsELevels) 
    if (el.second.occ>0)
    {
        el.second.Report(os);
        os << std::endl;
        // if (el.first>0.0) break;
    }
}

} //namespace