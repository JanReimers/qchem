// File: SCFAccelerator/Factory.H  Create SCFAccelerators
module;
#include <cassert>
module qchem.SCFAccelerator.Factory;
import std.compat;
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)
import qchem.SCFAccelerator.Internal.SCFAcceleratorDIIS;
import qchem.SCFAccelerator.Internal.SCFAcceleratorGDM;
import qchem.SCFAccelerator.Internal.SCFAcceleratorLadder;
import qchem.SCFAccelerator.Internal.SCFIrrepAcceleratorNull;
import qchem.Reporting;   // each Ladder rung files itself into a `rungs` row opened here, its builder
using json = nlohmann::json;

namespace qchem::SCFAccelerators
{

SCFAccelerator* Factory(Type type,const nlohmann::json& js)
{
    // "EMax" is RETIRED (user ruling 2026-11-17, "removing keys is fine as long as we update all our decks accordingly"): the gate is
    // on the residual [F,D], never an energy, so the old name was a trap (DIISParams::EngageBelowFD).  Refused, naming the new key.
    if (js.contains("EMax"))
        throw std::invalid_argument("SCFAccelerators::Factory: the json key \"EMax\" is retired -- it was never an energy maximum but the "
                                    "[F,D] gate: spell it \"EngageBelowFD\"");
    SCFAccelerator* acc=0;
    switch (type)
    {
        case Type::DIIS:
        {
            size_t Nproj=js["NProj"].template get<size_t>();
            // "EMin" (the old DIISParams::FDMin) is still accepted in the json but was never read (D-DIIS-FDMIN).  DESIGNATED, so a
            // field deleted from DIISParams cannot shift the rest: the positional {Nproj,EngageBelowFD,EMin,SVTol} silently became
            // SVTol=EMin, SVTolRel=SVTol when FDMin went, and moved every molecular DIIS run (Si2_PP_U, A_SL_HF_ion, 2026-10-30).
            double EngageBelowFD=js["EngageBelowFD"].template get<double>(),SVTol=js["SVTol"].template get<double>();
            double SVTolRel = js.contains("SVTolRel") ? js["SVTolRel"].template get<double>() : 0.0;   // absent = the old door (off)
            acc=new SCFAcceleratorDIIS({.Nproj=Nproj, .EngageBelowFD=EngageBelowFD, .SVTol=SVTol, .SVTolRel=SVTolRel});
            break;
        }
        case Type::GDM:
        {
            double EngageBelowFD = js.contains("EngageBelowFD") ? js["EngageBelowFD"].template get<double>() : 1e10;
            double Trust = js.contains("Trust") ? js["Trust"].template get<double>() : 0.1;
            acc=new SCFAcceleratorGDM({.EngageBelowFD=EngageBelowFD, .Trust=Trust});
            break;
        }
        case Type::Ladder:
        {
            // DIIS does the heavy lifting; GDM finishes once DIIS runs out of steam.
            size_t Nproj = js.contains("NProj") ? js["NProj"].template get<size_t>() : 4;
            double EngageBelowFD = js.contains("EngageBelowFD") ? js["EngageBelowFD"].template get<double>() : 1.0;
            double SVTol = js.contains("SVTol") ? js["SVTol"].template get<double>() : 5e-9;
            double SVTolRel= js.contains("SVTolRel") ? js["SVTolRel"].template get<double>() : 0.0;
            double Trust   = js.contains("Trust")   ? js["Trust"].template get<double>()   : 0.1;
            double ethresh = js.contains("ethresh") ? js["ethresh"].template get<double>() : 1e-8;
            int    stall   = js.contains("stall")   ? js["stall"].template get<int>()      : 5;
            double floor   = js.contains("floor")   ? js["floor"].template get<double>()   : 1e-8;
            double swat    = js.contains("switchat")? js["switchat"].template get<double>(): 0.0;
            // The tail trigger's signal: "Error" ([F,D], the door's default) or "EnergyChange" (|ΔE/E|) -- anything else is refused.
            ScheduleSignal signal=ScheduleSignal::Error;
            if (js.contains("signal"))
            {
                const std::string sg=js["signal"].template get<std::string>();
                if      (sg=="EnergyChange") signal=ScheduleSignal::EnergyChange;
                else if (sg!="Error") throw std::invalid_argument("SCFAccelerators::Factory: Ladder signal '"+sg+"' is not Error or EnergyChange");
            }
            std::vector<std::unique_ptr<SCFAccelerator>> rungs;
            { report::Row r("rungs"); rungs.emplace_back(new SCFAcceleratorDIIS({.Nproj=Nproj, .EngageBelowFD=EngageBelowFD, .SVTol=SVTol, .SVTolRel=SVTolRel})); }
            { report::Row r("rungs"); rungs.emplace_back(new SCFAcceleratorGDM ({.EngageBelowFD=1e10, .Trust=Trust})); } //always steps once it is the active rung
            // "startOnGDM": the seed is a RESTORED state (a molecule's or an atom's exact resume): start on the GDM rung, as the solid
            // door's ladderStartOnGDM does, so DIIS does not step the restored density away (NaF, 2026-10-02).
            const size_t start = js.contains("startOnGDM") && js["startOnGDM"].template get<bool>() ? rungs.size()-1 : 0;
            if (start>0) std::cout << "  *** SCF accelerator ladder: starting on rung " << start
                                   << " (GDM) -- the seed is a restored state ***" << std::endl;
            acc=new SCFAcceleratorLadder(std::move(rungs),ethresh,stall,floor,swat,signal,start);
            break;
        }
        case Type::Null: acc=new SCFAcceleratorNull(); break;
        case Type::Auto: throw std::invalid_argument("SCFAccelerators::Factory: Type::Auto must be resolved by the caller's policy first");
    }
    
    assert(acc);
    return acc;
}

// The TYPED front door (see the interface doc), every structure.  Same scalar-agnostic managers as the json door (kept for the
// atom's accelerator-sweep escape hatch) -- only the knob transport differs.
//! A knob \a type needs: stated, or refused by name (the struct holds no recipe; the caller's policy layer states it).
template <class V> static const V& Need(const std::optional<V>& v, const char* knob, Type type)
{
    if (!v) throw std::invalid_argument(std::string("SCFAccelerators::Factory: the ")+(type==Type::DIIS ? "DIIS" : type==Type::GDM ? "GDM" : "Ladder")
                                        +" chain needs AcceleratorParams::"+knob+", and it is unstated -- the caller states its recipe "
                                        "(a facade: qchem::SolidAcceleratorDefaults / MolecularAcceleratorDefaults)");
    return *v;
}

SCFAccelerator* Factory(Type type, const AcceleratorParams& o)
{
    switch (type)
    {
        case Type::Auto: throw std::invalid_argument("SCFAccelerators::Factory: Type::Auto must be resolved by the caller's policy first");
        case Type::Null: return new SCFAcceleratorNull();
        case Type::DIIS: return new SCFAcceleratorDIIS(Need(o.diis,"diis",type));
        case Type::GDM : return new SCFAcceleratorGDM (Need(o.gdm, "gdm", type));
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
            { report::Row r("rungs"); rungs.emplace_back(new SCFAcceleratorGDM (gdm)); }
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
