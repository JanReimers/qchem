// File: Calculation/Imp/ValenceBasisGen.C  Implementation of the valence-basis generator (see ValenceBasisGen.C).
module;
#include <cmath>

module qchem.ValenceBasisGen;
import std.compat;
import qchem.Constants;   // π
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)

import qchem.PeriodicTable;                    // thePeriodicTable (symbol <-> Z)
import qchem.SCFIterator;                       // SCFParams (Verbose -> the per-iteration trace)
import qchem.Pseudopotential.GTH_Potentials;   // GetGTH (default Zion)
import qchem.ChargeDensity;                    // ChannelOf + Spin (the spin-resolved channel sampling)
import qchem.Types;                            // rvec3_t (radial sampling point)
import qchem.AtomCalculation;
import qchem.SetupDecisions;                   // AcceleratorTypeByName (an unknown name is refused)
import qchem.Policy;                           // policy::Refused (a build refusal throws, as the converging constructor did)

namespace qchem
{

// The recipe's valence-electron count: unset (-1) => Zion (neutral); a fully-stripped ion (0) or a negative
// count is refused (see ValenceBasisRecipe::electrons).
static int ValenceElectrons(const ValenceBasisRecipe& r, int Zion)
{
    if (r.electrons < 0) return Zion;
    if (r.electrons == 0)
        throw std::invalid_argument("valgen: " + r.element + " with 0 valence electrons is a fully-stripped ion -- "
                                    "there is no density to validate a basis in or to seed from, and IonicSAD needs "
                                    "no library entry for it (SeedCD seeds a target<=0 species as nothing).  "
                                    "Validate the basis on the neutral atom (leave electrons unset).");
    return r.electrons;
}

std::vector<double> EvenTemperedWindow(int N, double emin, double emax)
{
    std::vector<double> es(N > 0 ? N : 0);
    const double beta = (N > 1) ? std::pow(emax/emin, 1.0/(N-1)) : 1.0;
    double e = emin;
    for (auto& a : es) { a = e; e *= beta; }
    return es;
}

// Append one uncontracted ExponentSet (one primitive per exponent) in Gaussian94 form.
static void WriteExponentSet(std::ostringstream& os, int l, const std::vector<double>& es)
{
    const char L = "SPDFGH"[(l >= 0 && l < 6) ? l : 0];
    for (double e : es)
    {
        os << ' ' << L << "   1  1.00\n";
        os << "      " << std::fixed << std::setprecision(8) << std::setw(16) << e
           << "      " << std::setw(12) << 1.0 << '\n';
    }
}

namespace {
//! THE VALIDATING SCF IS GATED ON ITS ENERGY (2026-10-29).  The pseudo-atom Hamiltonian is FITTED (FittedVee + FittedVxc), so
//! its [F,D] has a fit floor -- F- in its 8s+6p window floors at 3e-5 under GDM while E is flat to 1e-9 -- and a [F,D] gate
//! below that floor can never pass (the SCFParams note on non-variational SCFs).  The generator's product IS the energy.
void GateOnEnergy(SCFParams& p) {p.MinΔE=1e-10; p.MinFD=std::nullopt;}
//! The pseudo-atom built and converged once on its setup's settings (V-FACADE-PARITY R8: Prepare, then Converge).  A build refusal
//! THROWS, carrying its policy's name: the generator has no Outcome door, and a caller (the floor's NaN) catches it.
std::unique_ptr<AtomCalculation> SolvedAtom(std::shared_ptr<const AtomSetup> setup)
{
    auto built=AtomCalculation::Prepare(std::move(setup));
    if (!built) throw policy::Refused(built.Error().policy, built.Error().reason);
    auto atom=built.TakeValue();
    (void)atom->Converge();   // the callers read IsConverged()
    return atom;
}
} // namespace

GeneratedBasis GenerateValenceBasis(const ValenceBasisRecipe& r, bool showIterations)
{
    const int Z    = int(thePeriodicTable().GetZ(r.element));
    const int Zion = r.Zion > 0 ? r.Zion : Pseudopotential::GetGTH(r.element, r.functional).zion;
    const int nel  = ValenceElectrons(r, Zion);      // neutral pseudo-atom by default
    const int charge = Zion - nel;                              // the ion's REAL net charge (q - electrons)

    // --- validate: run the spherical pseudo-atom SCF in EXACTLY these per-l ExponentSets (LDA XC, GTH q=Zion).
    //     The atomic EC occupies only the l's the charge state fills; extra (polarization) l's ride along. ---
    RunOptions o;
    o.atom.type=AtomType::Gaussian;
    o.pp                   = "gth-lda-valence";   // the radial pseudo-atom's set (it realizes an LDA set's GTH potentials only)
    o.species              = {{r.element, Zion}};
    if (!r.accelerator.empty()) o.accelerator=AcceleratorTypeByName(r.accelerator, "qchem::ValenceBasisGen");   // the type's one home
    o.atom.exponentsByL    = r.exponentSets;           // per-l independent lists: validate exactly what is emitted
    SCFParams p; p.Verbose = showIterations; // print the per-iteration convergence trace when asked
    if (r.nMaxIter>0) p.NMaxIter=size_t(r.nMaxIter);   // the recipe's cap (see ValenceBasisRecipe::nMaxIter)
    GateOnEnergy(p);                          // the pseudo-atom SCF is FITTED (see GateOnEnergy)
    p.MinVirial = std::nullopt;                       // the virial theorem does NOT hold under a pseudopotential (the PP
                                              //  replaces -Z/r), so |2+V/K| never -> 0: don't gate convergence on
                                              //  it here (this is the valence-gen backend only, NOT the system
                                              //  default -- the all-electron A_* path still uses the virial gate).
    o.scf=p; auto atom=SolvedAtom(AtomSetup::Resolve(Z, charge, o));

    // --- emit: the per-l ExponentSets as a Gaussian94 ELEMENT BLOCK (` EL 0 <Contractions> ****`) ---
    // The reader compares the file symbol against the UPPER-cased element (FindAtom), so upper-case it
    // (matching sipp.bsd's "SI"/"O").
    std::string sym = r.element;
    for (char& c : sym) c = char(std::toupper((unsigned char)c));
    std::ostringstream os;
    os << ' ' << sym << "   0\n";
    for (const auto& [l, es] : r.exponentSets) WriteExponentSet(os, l, es);
    os << " ****\n";

    return { atom->Energy(), atom->IsConverged(), os.str() };
}

std::optional<double> GenerateFloorEnergy(const ValenceBasisRecipe& r)
{
    const int Z    = int(thePeriodicTable().GetZ(r.element));
    const int Zion = r.Zion > 0 ? r.Zion : Pseudopotential::GetGTH(r.element, r.functional).zion;
    const int nel  = ValenceElectrons(r, Zion);
    const int charge = Zion - nel;                              // the ion's REAL net charge (q - electrons)

    // Same element/PP/charge, but a large accuracy-POOL Gaussian basis (no exponentsByL) -- the near-complete
    // reference the recipe's window is measured against.
    RunOptions o;
    o.atom.type=AtomType::Gaussian;
    o.pp                   = "gth-lda-valence";   // the radial pseudo-atom's set (it realizes an LDA set's GTH potentials only)
    o.species              = {{r.element, Zion}};
    if (!r.accelerator.empty()) o.accelerator=AcceleratorTypeByName(r.accelerator, "qchem::ValenceBasisGen");   // the type's one home
    o.atom.basisPool        = BasisSetAccuracy::High;
    SCFParams p; p.MinVirial = std::nullopt;          // no virial gate under a PP (see GenerateValenceBasis)
    GateOnEnergy(p);
    if (r.nMaxIter>0) p.NMaxIter=size_t(r.nMaxIter);
    try   { o.scf=p; auto atom=SolvedAtom(AtomSetup::Resolve(Z, charge, o)); return atom->Energy(); }
    catch (...) { return std::nullopt; }      // pool conditioning can fail for some elements -> "floor unavailable"
}

GeneratedSeedDensity GenerateSeedDensity(const ValenceBasisRecipe& r, int Ngrid, double rmin, double rmax)
{
    const int Z    = int(thePeriodicTable().GetZ(r.element));
    const int Zion = r.Zion > 0 ? r.Zion : Pseudopotential::GetGTH(r.element, r.functional).zion;
    const int nel  = ValenceElectrons(r, Zion);      // valence electrons of THIS charge state
    const int charge = Zion - nel;                              // the ion's REAL net charge (q - electrons)

    // The SAME pseudo-atom SCF the basis generator runs (identical ExponentSets/PP/functional) -- one validated SCF.
    // spinResolved runs it POLARIZED: the atomic EC assigns the Hund unpaired electrons (e.g. Mn q7 -> S=5/2),
    // and the converged density resolves its channels, which we sample alongside the total.
    RunOptions o;
    o.atom.type=AtomType::Gaussian;
    o.pp                   = "gth-lda-valence";   // the radial pseudo-atom's set (it realizes an LDA set's GTH potentials only)
    o.species              = {{r.element, Zion}};
    if (!r.accelerator.empty()) o.accelerator=AcceleratorTypeByName(r.accelerator, "qchem::ValenceBasisGen");   // the type's one home
    o.atom.exponentsByL    = r.exponentSets;
    if (r.spinResolved) o.spin = SpinGroup::Polarized;
    SCFParams p; p.MinVirial = std::nullopt;          // no virial gate under a PP (see GenerateValenceBasis)
    GateOnEnergy(p);
    if (r.nMaxIter>0) p.NMaxIter=size_t(r.nMaxIter);
    o.scf=p; auto atom=SolvedAtom(AtomSetup::Resolve(Z, charge, o));

    // The per-channel faces (spinResolved only): the polarized run's LastAttemptDensity() (converged or not: the file records which) answers its Up/Down channels
    // through the spin-resolved face (V1.37) -- an honest capability ask, no container type named.
    const auto* sr = r.spinResolved ? dynamic_cast<const ChargeDensity::SpinResolved_CD*>(&atom->LastAttemptDensity()) : nullptr;
    const ChargeDensity::ρ* chUp = sr ? sr->GetChannel(Spin::Up  ) : nullptr;
    const ChargeDensity::ρ* chDn = sr ? sr->GetChannel(Spin::Down) : nullptr;
    if (r.spinResolved && !(chUp && chDn))
        throw std::runtime_error("GenerateSeedDensity: polarized run did not yield a spin-resolved density for "+r.element);

    // Sample the spherical valence rho(r) (and the spin channels) on a LOG mesh (schema of
    // atomic_valence_densities.json), and integrate 4*pi*int r^2 rho dr (trapezoid) as the validation charge.
    const double beta = (Ngrid > 1) ? std::pow(rmax/rmin, 1.0/(Ngrid-1)) : 1.0;
    std::vector<double> rs(Ngrid), rho(Ngrid), up(Ngrid), dn(Ngrid);
    double rr = rmin;
    for (int i = 0; i < Ngrid; i++)
    {
        rs[i]  = rr;
        rho[i] = atom->LastAttemptDensity()(rvec3_t(rr,0,0));
        if (chUp)
        {
            up[i] = (*chUp)(rvec3_t(rr,0,0));
            dn[i] = (*chDn)(rvec3_t(rr,0,0));
        }
        rr *= beta;
    }
    auto radInt = [&](const std::vector<double>& f, int rpow)     // 4pi int r^(2+rpow) f dr, trapezoid
    {
        double sum = 0.0;
        for (int i = 0; i+1 < Ngrid; i++)
        {
            const double dr = rs[i+1]-rs[i];
            sum += 0.5*dr*(std::pow(rs[i],2+rpow)*f[i] + std::pow(rs[i+1],2+rpow)*f[i+1]);
        }
        return 4.0*π*sum;
    };
    const double q     = radInt(rho, 0);
    const double meanR = q > 0.0 ? radInt(rho, 1)/q : 0.0;                                // <r> (diffuseness)

    // UP-MAJORITY storage convention (doc/SCFSeedingPlan.md sec 10): rho_up is the MAJORITY channel; which
    // physical channel the SCF polarized is an arbitrary label, so swap if it landed the other way.
    double moment = 0.0;
    if (chUp)
    {
        moment = radInt(up, 0) - radInt(dn, 0);                                           // ~ 2S
        if (moment < 0.0) { std::swap(up, dn); moment = -moment; }
    }

    // Emit the library entry (JSON object matching atomic_valence_densities.json).  rho stays the spin SUM
    // (spin-agnostic readers untouched); the pair rides as sibling arrays on the same grid.
    std::string sym = r.element;
    std::ostringstream os;
    os << std::setprecision(12);
    os << "{\"symbol\": \"" << sym << "\", \"Z\": " << Z << ", \"q\": " << Zion << ", \"Nelec\": " << nel
       << ", \"charge\": " << q << ", \"functional\": \"" << r.functional << "\", \"kind\": \"valence\", "
       << "\"grid\": {\"kind\": \"log\", \"N\": " << Ngrid << ", \"rmin\": " << rmin << ", \"rmax\": " << rmax << "}, "
       << "\"rho\": [";
    for (int i = 0; i < Ngrid; i++) { if (i) os << ", "; os << rho[i]; }
    os << "]";
    if (chUp)
    {
        os << ", \"moment\": " << moment;
        os << ", \"rho_up\": [";  for (int i = 0; i < Ngrid; i++) { if (i) os << ", "; os << up[i]; }  os << "]";
        os << ", \"rho_dn\": [";  for (int i = 0; i < Ngrid; i++) { if (i) os << ", "; os << dn[i]; }  os << "]";
    }
    os << "}";

    return { q, meanR, atom->IsConverged(), os.str(), moment };
}

SplicedLibrary SpliceSeedEntry(const std::string& library, const std::string& entry)
{
    using ojson=nlohmann::ordered_json;
    const ojson e=ojson::parse(entry);
    for (const char* k : {"Z","q","Nelec","functional"})
        if (!e.contains(k)) throw std::runtime_error(std::string("SpliceSeedEntry: the entry has no \"")+k+"\" (its identity is Z, q, Nelec, functional)");
    auto same=[&](const nlohmann::json& x)
    {
        return x.contains("q") && x.value("Z",-1)==e["Z"].get<int>() && x["q"].get<int>()==e["q"].get<int>()
            && x.value("Nelec",-1)==e["Nelec"].get<int>() && x.value("functional",std::string())==e["functional"].get<std::string>();
    };
    // The entry in the file's style: one tab per level, nested one level in (the array's).
    std::string rendered;
    {
        std::istringstream in(e.dump(1,'\t'));
        std::string line;
        for (bool first=true; std::getline(in,line); first=false) rendered+=(first?"":"\n")+std::string("\t")+line;
    }
    // The top-level objects of the array, as [line start, one past '}'] spans; strings are skipped, so a brace in one is inert.
    const size_t open=library.find_first_not_of(" \t\r\n");
    if (open==std::string::npos || library[open]!='[') throw std::runtime_error("SpliceSeedEntry: the library is not a JSON array");
    std::vector<std::pair<size_t,size_t>> spans;
    int depth=0; bool inString=false; size_t start=0;
    for (size_t i=open+1; i<library.size(); ++i)
    {
        const char c=library[i];
        if (inString) { if (c=='\\') ++i; else if (c=='"') inString=false; continue; }
        if (c=='"') inString=true;
        else if (c=='{' || c=='[') { if (depth++==0) start=i; }
        else if (c=='}' || c==']')
        {
            if (depth==0) break;   // the array's own ']'
            if (--depth==0) spans.push_back({start, i+1});
        }
    }
    SplicedLibrary out;
    std::vector<size_t> hits;
    for (size_t k=0;k<spans.size();++k)
        if (same(nlohmann::json::parse(library.substr(spans[k].first, spans[k].second-spans[k].first)))) hits.push_back(k);
    if (hits.size()>1) throw std::runtime_error("SpliceSeedEntry: the library already holds this (Z, q, Nelec, functional) "+std::to_string(hits.size())+" times");
    if (hits.size()==1)
    {
        // Replace from the start of the object's LINE (its indentation is in \c rendered) to its closing brace.
        const auto [b,f]=spans[hits[0]];
        // A spin pair is DATA the IonicSAD seed reads (HasAtomicSpinPair): an unpolarized run must not silently drop it.
        if (nlohmann::json::parse(library.substr(b, f-b)).contains("rho_up") && !e.contains("rho_up"))
            throw std::runtime_error("SpliceSeedEntry: the library's "+e.value("symbol",std::string("?"))+" entry (Z "+std::to_string(e["Z"].get<int>())
                                     +", q "+std::to_string(e["q"].get<int>())+", Nelec "+std::to_string(e["Nelec"].get<int>())
                                     +") is SPIN-RESOLVED and this one is not: replacing it would drop rho_up/rho_dn -- regenerate with --spin");
        const size_t lineStart=library.rfind('\n', b)+1;
        if (library.find_first_not_of(" \t", lineStart)!=b) throw std::runtime_error("SpliceSeedEntry: an entry does not start its own line");
        out.text=library.substr(0,lineStart)+rendered+library.substr(f);
        out.replaced=true;
    }
    else if (!spans.empty())
        out.text=library.substr(0,spans.back().second)+",\n"+rendered+library.substr(spans.back().second);
    else
        out.text=library.substr(0,open+1)+"\n"+rendered+library.substr(open+1);
    return out;
}

std::string AssembleBasisFile(const std::string& name, const std::vector<std::string>& blocks,
                              const std::vector<std::pair<std::string,int>>& ppValence, const std::string& ppSet)
{
    std::ostringstream os;
    os << name << "\n";
    if (!ppSet.empty()) os << "KIND pp-valence " << ppSet << "\n";
    if (!ppValence.empty())
    {
        os << "PP-PROVENANCE";
        for (const auto& [el,q] : ppValence) os << " " << el << "=" << q;
        os << "\n";
    }
    os << "\n!\nBASIS=\"" << name << "\"\n";
    for (const std::string& b : blocks) os << b;
    return os.str();
}

} // namespace qchem
