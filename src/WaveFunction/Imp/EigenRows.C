// File: WaveFunction/Imp/EigenRows.C  The pure row builders behind the level tables (D10).
module qchem.WaveFunction.EigenRows;
import std.compat;
import qchem.NanMax;   // NanMax / NanMin: a max or min that keeps a NaN (D-NAN-SWALLOW-PROD)

namespace qchem::WaveFunction
{
using Orbitals::EnergyLevel;
using Orbitals::EnergyLevels;

std::string OccupationCell(double occ, int degen)
{
    std::ostringstream os;
    // Integer occ (gapped insulator) unchanged; FRACTIONAL (Fermi-smeared) shown with decimals.  setprecision(0)
    // alone rounded a smeared 0.996 to "1/1" and 0.004 to "0/1" -- an integer configuration for a run whose own
    // trace column was flagging partial occupancy every iteration.
    if (std::fabs(occ-std::round(occ)) < 1e-6) os << std::fixed << std::setprecision(0) << occ;
    else                                       os << std::fixed << std::setprecision(2) << occ;
    os << "/" << degen;
    return os.str();
}

static std::string Fixed8(double x) { std::ostringstream os; os << std::fixed << std::setprecision(8) << x; return os.str(); }

static std::string LabelOf(const EnergyLevel& el) { std::ostringstream os; os << el.qns.n << *el.qns.sym; return os.str(); }

std::vector<EigenRow> UnpolarizedEigenRows(const EnergyLevels& els)
{
    // The HIGHEST occupied energy -- the honest end of the table.  Occupations are monotonic in energy under one
    // mu, so for AUFBAU this is the level before the first empty one.  It is NOT monotonic under MOM: a
    // character-pinned run can leave a level EMPTY well BELOW an occupied one (the hole the 0h guard watches for),
    // and a plain `break` at the first empty level then truncates the table exactly AT the anomaly.  So run to the
    // highest OCCUPIED level, never stopping short of it (measured on MnO: a -1.29 Ha EMPTY level, invisible in a
    // table that happily printed a +0.75 Ha virtual).
    double eHomo=-1e300;
    for (const auto& [e,el] : els) if (el.occ >= 1e-6) eHomo=e;
    std::vector<EigenRow> rows;
    for (const auto& [e,el] : els)
    {
        // Stop past the frontier by OCCUPATION, not energy sign.  The old `e>0.0` cutoff is a MOLECULAR idiom; in a
        // SOLID the energy zero is arbitrary, so the Fermi level -- and every occupied level -- can be POSITIVE.
        if (el.occ < 1e-6 && e > eHomo) break;
        rows.push_back({OccupationCell(el.occ, el.degen), Fixed8(e), LabelOf(el), el.qns.sym->GetPrincipleOffset()});
    }
    return rows;
}

std::vector<PolarizedEigenRow> PolarizedEigenRows(const EnergyLevels& up, const EnergyLevels& dn)
{
    // The HIGHEST occupied energy over BOTH channels: a doubly-empty level is dropped only when it sits ABOVE the
    // frontier, where it is one virtual among many.  BELOW the frontier it is a HOLE -- the whole point of looking.
    // (The old rule was silently inconsistent between cold and smeared runs: under Fermi smearing no occupation is
    // exactly 0.0, so nothing was ever dropped.)
    double eHomo=-1e300;
    for (const EnergyLevels* ch : {&up, &dn}) for (const auto& [e,el] : *ch) if (el.occ > 0.0) eHomo=qchem::NanMax(eHomo, e);

    // PAIRING (D10).  n indexes a DEGENERATE GROUP, and the exchange splitting reorders levels between the channels, so
    // pairing by (n, symmetry) mispaired every row past the first crossing (O2 triplet HF, no symmetry: sigma_g lies
    // ABOVE pi_u for spin up and BELOW it for spin down).  A level's degeneracy is a symmetry property the channels share
    // even when the imposed group is smaller than the true one, so a level pairs with the level of the other channel
    // that has the same symmetry label AND degeneracy and the same RANK in energy among those.  No energy tolerance to
    // get wrong (an exchange splitting can exceed any: several eV on MnO d levels).  LIMIT: a group one channel keeps
    // degenerate and the other splits has no partner and prints "--" opposite; within one (label, degeneracy) class a
    // crossing still pairs by rank.
    struct Slot {const EnergyLevel* u=nullptr; const EnergyLevel* d=nullptr; double e=0.0;};
    auto classOf=[](const EnergyLevel& el) {std::ostringstream os; os << *el.qns.sym << "|" << el.degen; return os.str();};
    std::map<std::string, std::map<int, Slot>> byClass;   // (symmetry label, degeneracy) -> rank in energy -> the pair
    for (const auto& [ch, isUp] : {std::pair{&up, true}, std::pair{&dn, false}})
    {
        std::map<std::string, int> rank;
        for (const auto& [e,el] : *ch)
        {
            const std::string c=classOf(el);
            Slot& slot=byClass[c][rank[c]++];
            (isUp ? slot.u : slot.d)=&el;
        }
    }
    std::vector<Slot> slots;
    for (auto& [c,ranks] : byClass) for (auto& [k,slot] : ranks)
    {
        slot.e=std::min(slot.u ? slot.u->e : 1e300, slot.d ? slot.d->e : 1e300);
        slots.push_back(slot);
    }
    std::stable_sort(slots.begin(), slots.end(), [](const Slot& a, const Slot& b) {return a.e<b.e;});

    std::vector<PolarizedEigenRow> rows;
    for (const Slot& slot : slots)
    {
        const EnergyLevel* u=slot.u;
        const EnergyLevel* d=slot.d;
        const double upOcc=u?u->occ:0.0, dnOcc=d?d->occ:0.0;
        if (upOcc==0.0 && dnOcc==0.0 && slot.e>eHomo) continue;
        // ABSENT IS NOT EMPTY (2026-08-10, MnO run 29).  An absent channel used to fall back to the COMBINED level's
        // energy -- the OTHER channel's number -- and a fabricated occupancy of 0, so the row read as a level empty
        // AT THE SAME ENERGY with the splitting printing exactly 0.00000000; on MnO that manufactured a spin-up
        // "hole".  Now an absent level prints "--" and contributes no difference.
        const int upDeg=u?u->degen:(d?d->degen:1), dnDeg=d?d->degen:upDeg;
        const EnergyLevel& named=u ? *u : *d;
        PolarizedEigenRow r;
        r.occUp = u ? OccupationCell(upOcc, upDeg) : "--";
        r.eUp   = u ? Fixed8(u->e) : "--";
        r.label = LabelOf(named);
        r.occDn = d ? OccupationCell(dnOcc, dnDeg) : "--";
        r.eDn   = d ? Fixed8(d->e) : "--";
        r.dE    = (u && d) ? Fixed8(u->e-d->e) : "--";
        r.l     = named.qns.sym->GetPrincipleOffset();
        r.dnDim = (dnOcc==0.0);
        rows.push_back(std::move(r));
    }
    return rows;
}

} // namespace qchem::WaveFunction
