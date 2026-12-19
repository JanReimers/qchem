// File: SCFAccelerator/Factory.H  Create SCFAccelerators
module;
#include <cassert>
module qchem.SCFAccelerator.Factory;
import std.compat;
import qchem.SCFAccelerator.Internal.SCFAcceleratorDIIS;
import qchem.SCFAccelerator.Internal.SCFAcceleratorGDM;
import qchem.SCFAccelerator.Internal.SCFAcceleratorLadder;
import qchem.SCFAccelerator.Internal.SCFIrrepAcceleratorNull;
import qchem.Reporting;   // each Ladder rung files itself into a `rungs` row opened here, its builder

namespace qchem::SCFAccelerators
{

// The TYPED front door (see the interface doc), every structure: the only one since the json door retired (V-JSON-AT-THE-EDGE slice 1).
//! A knob \a type needs: stated, or refused by name (the struct holds no recipe; the caller's policy layer states it).
template <class V> static const V& Need(const std::optional<V>& v, const char* knob, Type type)
{
    if (!v) throw std::invalid_argument(std::string("SCFAccelerators::Factory: the ")+(type==Type::DIIS ? "DIIS" : type==Type::GDM ? "GDM" : "Ladder")
                                        +" chain needs AcceleratorParams::"+knob+", and it is unstated -- the caller states its recipe "
                                        "(a facade: qchem::SolidAcceleratorDefaults / MolecularAcceleratorDefaults)");
    return *v;
}

//! THE ONE PLACE the GDM direction seam is wired (DIP: the manager demands a model factory, this chooses it from the user's
//! vocabulary GDMParams::DirectionModel / BlockPartition).
static SCFAccelerator* MakeGDM(const GDMParams& p)
{
    GDM_ModelFactory models;
    switch (p.DirectionModel)
    {
        case GDMParams::Direction::PolakRibiereCG: models=[]{return std::unique_ptr<GDM_DirectionModel>(new PolakRibiereCG());}; break;
        case GDMParams::Direction::LBFGS:
        {
            const size_t m=p.LBFGSDepth;
            models=[m]{return std::unique_ptr<GDM_DirectionModel>(new LBFGS(m));};
            break;
        }
    }
    return new SCFAcceleratorGDM(p, p.BlockPartition, models);
}

SCFAccelerator* Factory(Type type, const AcceleratorParams& o)
{
    switch (type)
    {
        case Type::Auto: throw std::invalid_argument("SCFAccelerators::Factory: Type::Auto must be resolved by the caller's policy first");
        case Type::Null: return new SCFAcceleratorNull();
        case Type::DIIS: return new SCFAcceleratorDIIS(Need(o.diis,"diis",type));
        case Type::GDM : return MakeGDM(Need(o.gdm, "gdm", type));
        case Type::Ladder:
        {
            // DIIS does the heavy lifting; GDM finishes once DIIS runs out of steam, on the stated trigger signal.
            const DIISParams& diis=Need(o.diis,"diis",type);
            const GDMParams&  gdm =Need(o.ladderGdm,"ladderGdm",type);
            const double eThresh=Need(o.ladderEThresh,"ladderEThresh",type), floor=Need(o.ladderFloor,"ladderFloor",type),
                         switchAt=Need(o.ladderSwitchAt,"ladderSwitchAt",type);
            const int    stall=Need(o.ladderStall,"ladderStall",type);
            const ScheduleSignal signal=Need(o.ladderSignal,"ladderSignal",type);
            std::vector<std::unique_ptr<SCFAccelerator>> rungs;
            { report::Row r("rungs"); rungs.emplace_back(new SCFAcceleratorDIIS(diis)); }
            { report::Row r("rungs"); rungs.emplace_back(MakeGDM(gdm)); }
            const size_t start=o.ladderStartOnGDM ? rungs.size()-1 : 0;
            if (start>0) std::cout << "  *** SCF accelerator ladder: starting on rung " << start
                                   << " (GDM) -- the seed is a restored state ***" << std::endl;
            return new SCFAcceleratorLadder(std::move(rungs), eThresh, stall, floor, switchAt, signal, start);
        }
    }
    assert(false && "SCFAccelerators::Factory: unhandled Type");
    return nullptr;
}

} //namespace 
