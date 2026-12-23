// File: Common/Imp/PeriodicTable.C
module;
#include <cassert>

module qchem.PeriodicTable;
import std.compat;
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)
import qchem.FormatGuard;   // FormatGuard

namespace qchem
{


std::ostream& operator<<(std::ostream& os, const OrbitalRecordSaito& o)
{
    qchem::FormatGuard keep(os);
    os << std::fixed;
    os << "    " << o.Symbol << " " << std::setw(14) << std::setprecision(11) << o.Energy_HF;
    os << std::fixed;
    for (auto r:o.r_moments)
        os << " " << std::setw(11) << std::setprecision(6) << r;
    return os;
}

std::ostream& operator<<(std::ostream& os, const ElementRecordSaito& e)
{
    qchem::FormatGuard keep(os);
    os << e.Symbol << "(" << e.Z << ") " << e.ValConfigString << " " << e.Term
    << " E_HF=" << std::setw(14) << std::setprecision(6) << e.Energy_HF
    << " E_DHF=" << std::setw(14) << std::setprecision(6) << e.Energy_DHF
    << " NUnpaired=" << e.NUnpaired << std::endl;
    // for (auto o:e.Orbitals)
    //     os << o << std::endl;
    return os;
}

// THE FORMAT READERS (OOD-SOLID V-JSON-AT-THE-EDGE remainder, lane B 2026-12-03): the records are plain data in the interface; only this
// file knows the json layout of saito.json, so the interface no longer imports qchem.Json (every importer paid its BMI).
static OrbitalRecordSaito ReadOrbital(nlohmann::json& j)
{
    OrbitalRecordSaito o;
    o.Symbol=j["name"]; o.Energy_HF=j["e"];
    for (auto r:j["rs"])
        o.r_moments.push_back(r);
    return o;
}

namespace { constexpr size_t nobleGasZ[]={2,10,18,36,54,86,118}; }   // a constant: was a mutable namespace-scope std::set

#ifndef COMMON_DATA_PATH
#error "COMMON_DATA_PATH must be defined by CMake"
#endif

// Construct-on-first-use: this path is read from the ctors of static PeriodicTable* objects that may
// live in other translation units (e.g. QchemTester::itsPT).  A namespace-scope global would be a
// static-initialization-order fiasco -- it could still be zero-initialized when such a ctor runs,
// giving a null path string and a crash.  A function-local static is initialized on first call.
static const std::filesystem::path& common_data_dir()
{
    static const std::filesystem::path p = COMMON_DATA_PATH;
    return p;
}

static ElementRecordSaito ReadElement(nlohmann::json& j)
{
    ElementRecordSaito e;
    e.Z=j["Z"]; e.Symbol=j["symbol"]; e.ValConfigString=j["valance"]; e.Term=j["term"]; e.MaxL=0; e.Energy_HF=j["HFEnergy"];
    for (auto o:j["Orbitals"])
        e.Orbitals.push_back(ReadOrbital(o));
    e.NUnpaired=std::atoi(&e.Term[0])-1;
    assert(e.NUnpaired<=8);
    size_t spos=e.ValConfigString.find('s'),ppos=e.ValConfigString.find('p'),dpos=e.ValConfigString.find('d'),fpos=e.ValConfigString.find('f');
    bool bs=spos!=std::string::npos,bp=ppos!=std::string::npos,bd=dpos!=std::string::npos,bf=fpos!=std::string::npos;
    std::string nss="0",nps="0",nds="0",nfs="0";

    if (bs)
        nss=e.ValConfigString.substr(spos+1,1); //number of s electron is always one digit.
    if (bp)
        nps=e.ValConfigString.substr(ppos+1,1); //number of p electron is always one digit.
    if (bd)
    {
        if (bp)
            nds=e.ValConfigString.substr(dpos+1,ppos-dpos-2); //d is always just before p.
        else
            nds=e.ValConfigString.substr(dpos+1,e.ValConfigString.length()-dpos-1);
    }
    if (bf)
    {
        if (bd)
            nfs=e.ValConfigString.substr(fpos+1,dpos-fpos-2); //f is usually just before d.
        else if (bp)
            nfs=e.ValConfigString.substr(fpos+1,ppos-fpos-2); //No d, so f is just before p.
        else
            nfs=e.ValConfigString.substr(fpos+1,e.ValConfigString.length()-fpos-1);
    }
    e.ValConfig[0]=stoi(nss);
    e.ValConfig[1]=stoi(nps);
    e.ValConfig[2]=stoi(nds);
    e.ValConfig[3]=stoi(nfs);

    if (e.Z>4) e.MaxL=1;
    if (e.Z>20) e.MaxL=2;
    if (e.Z>57) e.MaxL=3;

    for (size_t l=0; l<4; l++)   // (plain loop: PeriodicTable no longer pulls qchem.Types for iv_t)
    {
        assert(e.ValConfig[l]<=2*(2*l+1));
        if (std::ranges::find(nobleGasZ, e.Z)!=std::end(nobleGasZ)) e.ValConfig[l]=0; //Clear out full manifolds.
    }
    return e;
}


PeriodicTableSaito::PeriodicTableSaito()
{
    // Read in Saito HF data.
    {
        std::ifstream file(common_data_dir() / "saito.json");
        if (!file) throw std::runtime_error("PeriodicTable: cannot open "+(common_data_dir() / "saito.json").string());
        nlohmann::json jsondata;
        file >> jsondata;
        for (auto e:jsondata)
            elements.push_back(ReadElement(e));
    }
    // Read in NIST DFT data
    {
        std::ifstream file(common_data_dir() / "nistLDA.json");
        if (!file) throw std::runtime_error("PeriodicTable: cannot open "+(common_data_dir() / "nistLDA.json").string());
        nlohmann::json jsondata;
        file >> jsondata;
        for (auto& jse:jsondata)
        {
            size_t Z=jse["Z"].template get<size_t>();
            ElementRecordSaito& e=elements[Z-1];
            e.Energy_DFT=jse["Etot"].template get<double>();
            for (auto& o:e.Orbitals)
            {
                o.Energy_DFT=jse[o.Symbol].template get<double>();
            }
        }
    }
    // NIST's first-cation configurations (q = +1, Z 2..92; the LSD and LDA tables carry the same ones).
    {
        std::ifstream file(common_data_dir() / "nistLSDcations.json");
        if (!file) throw std::runtime_error("PeriodicTable: cannot open "+(common_data_dir() / "nistLSDcations.json").string());
        nlohmann::json jsondata;
        file >> jsondata;
        for (auto& jse:jsondata)
            if (jse.contains("config")) elements[jse["Z"].template get<size_t>()-1].FirstCationConfig=jse["config"].template get<std::string>();
    }
    // The Bragg-Slater radii (the size-adjusted site partitions): angstrom in the file, as published; bohr here (a.u. inside).
    {
        const std::filesystem::path f=common_data_dir() / "bragg_slater_radii.json";
        std::ifstream file(f);
        if (!file) throw std::runtime_error("PeriodicTable: cannot open "+f.string());
        nlohmann::json jsondata;
        file >> jsondata;
        if (jsondata.at("unit")!="angstrom") throw std::runtime_error("PeriodicTable: "+f.string()+" states a unit other than angstrom");
        constexpr double kAngstromPerBohr=0.529177210903;   // CODATA 2018
        braggSlater.assign(elements.size()+1, 0.0);
        for (const auto& [symbol, r] : jsondata.at("radii").items())
        {
            const size_t Z=GetZ(symbol);
            if (Z==0) throw std::runtime_error("PeriodicTable: "+f.string()+" names an unknown element '"+symbol+"'");
            braggSlater[Z]=r.template get<double>()/kAngstromPerBohr;
        }
    }
    // Read in the relativistic DHF total energies.  (The file also holds the spin-orbit split orbital eigenvalues; nothing read them, so
    // their record DHFOrbitalRecord, the accessor GetDHFOrbitals and this reader's loop over them were deleted in commit d68dd8acb
    // (module review of qcCommon, 2026-12-23): `git show d68dd8acb` brings them back.)
    {
        std::ifstream file(common_data_dir() / "DHF_GS_Energies_rel.json");
        if (!file) throw std::runtime_error("PeriodicTable: cannot open "+(common_data_dir() / "DHF_GS_Energies_rel.json").string());
        nlohmann::json jsondata;
        file >> jsondata;
        for (auto& jse:jsondata)
        {
            size_t Z=jse["Z"].template get<size_t>();
            ElementRecordSaito& e=elements[Z-1];
            e.Energy_DHF=jse["TE_rel"].template get<double>();
        }
    }

}

const PeriodicTableSaito& thePeriodicTable()
{
    static const PeriodicTableSaito theTable;   // loaded once, on first use
    return theTable;
}

// THE ACCESSORS (bodies out of the interface, module review of qcCommon: a body edit rewrote the BMI every importer reads).
const ElementRecordSaito& PeriodicTableSaito::get(size_t Z) const
{
    if (Z<1 || Z>elements.size())
        throw std::out_of_range("PeriodicTable: Z="+std::to_string(Z)+" is not an element of the table (1.."
                                +std::to_string(elements.size())+"; GetZ gives 0 for an unknown symbol)");
    return elements[Z-1];
}
std::string        PeriodicTableSaito::GetSymbol              (size_t Z) const {return get(Z).Symbol;}
size_t             PeriodicTableSaito::GetNumElements         ()         const {return elements.size();}
double             PeriodicTableSaito::GetEnergyHF            (size_t Z) const {return get(Z).Energy_HF;}
double             PeriodicTableSaito::GetEnergyDFT           (size_t Z) const {return get(Z).Energy_DFT;}
double             PeriodicTableSaito::GetEnergyDHF           (size_t Z) const {return get(Z).Energy_DHF;}
double             PeriodicTableSaito::GetNumUnpairedElectrons(size_t Z) const {return get(Z).NUnpaired;}
int                PeriodicTableSaito::GetMaxL                (size_t Z) const {return get(Z).MaxL;}
const size_t*      PeriodicTableSaito::GetValanceConfiguration(size_t Z) const {return &(get(Z).ValConfig[0]);}
const std::string& PeriodicTableSaito::GetFirstCationConfiguration(size_t Z) const {return get(Z).FirstCationConfig;}

size_t PeriodicTableSaito::GetZ(const std::string& symbol) const
{
    for (size_t i=0; i<elements.size(); i++)
        if (elements[i].Symbol==symbol) return i+1;   // Z = index+1
    return 0;                                         // not found
}

// Schwarz X-alpha optimized exchange parameters (J.C. Slater / K. Schwarz).  Tabulated only for
// H..Ca; everything else defaults to 0.70 via GetSlaterAlpha.  Z-indexed (slot 0 is a filler).
namespace
{
    const double theSlaterAlpha[] =
    {
        0.0,     //filler
        0.77679, //H
        0.77224, //He
        0.79118, //Li
        0.79526, //Be
        0.78744, //B
        0.77657, //C
        0.76654, //N
        0.76454, //O
        0.75954, //F
        0.73100, //Ne
        0.75110, //Na
        0.74942, //Mg
        0.74797, //Al
        0.74521, //Si
        0.74309, //P
        0.74270, //S
        0.74183, //Cl
        0.722,   //Ar
        0.7227,  //K
        0.7220,  //Ca
    };
    const size_t nSlaterAlpha = sizeof(theSlaterAlpha)/sizeof(theSlaterAlpha[0]);
}

double PeriodicTableSaito::GetSlaterAlpha(size_t Z) const
{
    if (Z==0) throw std::out_of_range("PeriodicTable::GetSlaterAlpha: Z=0 is not an element (GetZ gives 0 for an unknown symbol)");
    double ret = (Z<nSlaterAlpha) ? theSlaterAlpha[Z] : 0.0;
    if (ret==0.0) ret=0.70;   // default for un-tabulated / zero entries
    return ret;
}

// Pauling electronegativity, Z-indexed (slot 0 filler).  Standard textbook scale, H..Rn.  Noble gases (and
// a few unmeasured species) are left 0.0 -- they do not form ions, so the IonicSAD heuristic skips a 0.
namespace
{
    const double thePaulingEN[] =
    {
        0.0,                                                     // filler
        2.20, 0.0,                                               // H  He
        0.98, 1.57, 2.04, 2.55, 3.04, 3.44, 3.98, 0.0,           // Li Be B  C  N  O  F  Ne
        0.93, 1.31, 1.61, 1.90, 2.19, 2.58, 3.16, 0.0,           // Na Mg Al Si P  S  Cl Ar
        0.82, 1.00,                                              // K  Ca
        1.36, 1.54, 1.63, 1.66, 1.55, 1.83, 1.88, 1.91, 1.90, 1.65,  // Sc..Zn
        1.81, 2.01, 2.18, 2.55, 2.96, 3.00,                      // Ga Ge As Se Br Kr
        0.82, 0.95,                                              // Rb Sr
        1.22, 1.33, 1.60, 2.16, 1.90, 2.20, 2.28, 2.20, 1.93, 1.69,  // Y..Cd
        1.78, 1.96, 2.05, 2.10, 2.66, 2.60,                      // In Sn Sb Te I  Xe
        0.79, 0.89,                                              // Cs Ba
        1.10, 1.12, 1.13, 1.14, 1.13, 1.17, 1.20, 1.20, 1.10, 1.22, 1.23, 1.24, 1.25, 1.10, 1.27,  // La..Lu
        1.30, 1.50, 2.36, 1.90, 2.20, 2.20, 2.28, 2.54, 2.00,    // Hf Ta W  Re Os Ir Pt Au Hg
        1.62, 2.33, 2.02, 2.00, 2.20, 0.0,                       // Tl Pb Bi Po At Rn
    };
    const size_t nPaulingEN = sizeof(thePaulingEN)/sizeof(thePaulingEN[0]);
}

std::optional<double> PeriodicTableSaito::GetBraggSlaterRadius(size_t Z) const
{
    if (Z==0 || Z>=braggSlater.size() || braggSlater[Z]==0.0) return std::nullopt;
    return braggSlater[Z];
}

double PeriodicTableSaito::GetElectronegativity(size_t Z) const
{
    if (Z==0) throw std::out_of_range("PeriodicTable::GetElectronegativity: Z=0 is not an element (GetZ gives 0 for an unknown symbol)");
    return (Z<nPaulingEN) ? thePaulingEN[Z] : 0.0;   // 0.0 = un-tabulated / noble gas (no ion)
}


} //namespace qchem
