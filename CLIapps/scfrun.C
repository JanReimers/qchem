// File: UnitTests/scfrun.C  Command-line SCF driver for tuning accelerators without recompiling.
//
// Example:
//   scfrun --Z 5 --model HF  --pol P --basis Slater     --acc Low    --accel Ladder --floor 1e-4 --stall 5
//   scfrun --Z 10 --model DHF --pol U --basis Slater_RKB --acc Medium --accel GDM    --engageBelowFD 1e-3
//
#include <iostream>
#include <iomanip>
#include <fstream>
#include <string>
#include <vector>
#include <map>
#include <memory>
#include <algorithm>
#include <nlohmann/json.hpp>

import qchem.AtomCalculation;             // AtomCalculation, RunOptions, AtomType, BasisSetAccuracy, Model, SpinGroup
import qchem.MoleculeCalculation;                 // MoleculeCalculation, RunOptions, AcceleratorOptions (the MOLECULAR facade)
import qchem.Structure;                    // Molecule, Atom (build a molecular geometry)
import qchem.Hamiltonian.Factory;         // XCFunctional (the exchange-functional selector)
import qchem.PeriodicTable;               // thePeriodicTable(): symbol / per-Z Slater alpha; RelativeHF/DHFError (Z-keyed oracle)
import qchem.SCFIterator;                 // SCFParams
import qchem.Reporting;                    // report::SetConsole -- render the run header to the terminal
import qchem.Symmetry.Irrep;              // Irrep
import qchem.Symmetry.Spin;               // Spin
import qchem.Orbitals;                    // Orbital (valence-density build)
import qchem.Math;                        // Pi
import qchem.Types;                       // rvec3_t
import qchem.ScalarFunction;              // ScalarFunction<double> (density / orbital evaluation)
import qchem.Mesh.Quadrature;             // qcMesh::RadialMesh, MakeRadial, Integrate (radial quadrature)
import qchem.ChargeDensity;               // rSpinResolved_CD, rChargeDensity: a polarized atom's Up/Down channels
import qchem.Mesh.Radial;   // MakeRadial (V-MESH-FACTORY step 5: qchem.Mesh.Quadrature no longer re-exports the radial factory)
using namespace qchem;

using std::cout;
using std::endl;
using std::string;
using namespace qchem::Hamiltonian;       // Model, SpinGroup, XCFunctional, XC

// A valence density rho_val(r) = sum over the outermost orbitals of occ*|phi(r)|^2.  Built from a converged
// spherical all-electron atom (the round-hole solver) by keeping only the top-Nval-electron orbitals -- the
// pseudo-VALENCE source for the plane-wave SAD seed without a (square-peg) cubic plane-wave box.  The core
// region is too peaked vs a true pseudo density, but a seed only needs the bonding region in the ballpark.
class ValenceDensity : public virtual ScalarFunction<double>
{
    std::vector<std::pair<double,const ScalarFunction<double>*>> itsOrbs;   // (occupation, phi) -- phi owned by the WF
public:
    void Add(double occ, const ScalarFunction<double>* phi) { itsOrbs.push_back({occ,phi}); }
    virtual double  operator()(const rvec3_t& r) const
    { double rho=0; for (const auto& [occ,phi]:itsOrbs){ double v=(*phi)(r); rho+=occ*v*v; } return rho; }
    virtual rvec3_t Gradient(const rvec3_t&) const { return rvec3_t(0,0,0); }   // unused by the radial sampler
};

// Take the converged atom's occupied orbitals, sort by energy (descending), and accumulate whole orbitals
// until \a Nval electrons -- i.e. the outermost (valence) shells.
static ValenceDensity BuildValenceDensity(const AtomCalculation& t, int Nval)
{
    std::vector<std::tuple<double,double,const ScalarFunction<double>*>> occ;   // (energy, occupation, phi)
    for (const Irrep& irr : t.GetIrreps(Spin::None))
        for (const auto* o : t.Orbitals(irr)->template Iterate<qchem::Orbitals::Orbital>())
            if (o->IsOccupied())
            {
                const auto* phi = dynamic_cast<const ScalarFunction<double>*>(o);
                assert(phi && "ValenceDensity: orbital is not a ScalarFunction");
                occ.push_back({o->GetEigenEnergy(), o->GetOccupation(), phi});
            }
    std::sort(occ.begin(), occ.end(), [](const auto& a, const auto& b){ return std::get<0>(a) > std::get<0>(b); });
    ValenceDensity v; double cum=0;
    for (const auto& [e,oc,phi] : occ) { if (cum >= Nval-1e-6) break; v.Add(oc,phi); cum+=oc; }
    return v;
}

// Sample a density rho(r) on a log-radial grid (spherically averaged over a fixed direction set), then MERGE
// the element's entry into the JSON database at `out` (saito.json-style array, one object per element x
// functional).  Prints the integral 4*pi*int r^2 rho dr as a charge sanity check.  `extra` adds fields to
// the entry (e.g. kind=valence).
//! A POLARIZED run (\a up, \a dn both set) also writes the spin pair the IonicSAD seed reads: rho_up / rho_dn in the UP-MAJORITY
//! convention of atomic_valence_densities.json (doc/SCFSeedingPlan.md sec 10; rho stays the spin SUM) and moment = 4pi int r^2 (rho_up-rho_dn).
static void DumpRadialDensity(const ScalarFunction<double>& cd, int Z, int Nelec, const string& functional,
                              const string& out, double rmin, double rmax, int ngrid,
                              const nlohmann::json& extra = nlohmann::json::object(),
                              const ScalarFunction<double>* up=nullptr, const ScalarFunction<double>* dn=nullptr)
{
    // 26 directions (cube faces+edges+corners), normalized -> a cheap spherical average.
    std::vector<rvec3_t> dirs;
    const double b=1.0/std::sqrt(2.0), c=1.0/std::sqrt(3.0);
    const int s[]={-1,1};
    for (int x:s){ dirs.push_back(rvec3_t(x,0,0)); dirs.push_back(rvec3_t(0,x,0)); dirs.push_back(rvec3_t(0,0,x)); }
    for (int x:s) for (int y:s){ dirs.push_back(rvec3_t(b*x,b*y,0)); dirs.push_back(rvec3_t(b*x,0,b*y)); dirs.push_back(rvec3_t(0,b*x,b*y)); }
    for (int x:s) for (int y:s) for (int z:s) dirs.push_back(rvec3_t(c*x,c*y,c*z));

    // Sample on the shared Log radial mesh (nodes r_i = rmin*q^i; weights fold in the r^2 jacobian).
    qcMesh::RadialMesh mesh = qcMesh::MakeRadial({.radial=qcMesh::RadialKind::Log, .nRadial=ngrid,
                                                  .logStart=rmin, .logStop=rmax});
    const rvec_t& R=mesh.R();
    auto sample=[&](const ScalarFunction<double>& f)
    {
        std::vector<double> v(ngrid);
        for (int i=0;i<ngrid;i++)
        {
            double avg=0;
            for (const auto& u:dirs) avg += f(u*R[i]);
            v[i]=avg/dirs.size();
        }
        return v;
    };
    auto integral=[&](const std::vector<double>& v){ return 4.0*Pi*qcMesh::Integrate(mesh, rvec_t(v.size(), v.data())); };   // 4*pi*int r^2 v dr
    std::vector<double> rho=sample(cd);
    double charge = integral(rho);

    nlohmann::json entry = {
        {"Z", Z}, {"symbol", thePeriodicTable().GetSymbol(Z)}, {"Nelec", Nelec},
        {"functional", functional},
        {"grid", {{"kind","log"},{"rmin",rmin},{"rmax",rmax},{"N",ngrid}}},
        {"charge", charge},          // 4*pi*int r^2 rho dr (~ Nelec)
        {"rho", rho},
    };
    if (up && dn)
    {
        std::vector<double> ru=sample(*up), rd=sample(*dn);
        double moment=integral(ru)-integral(rd);
        if (moment<0.0) { std::swap(ru,rd); moment=-moment; }   // which channel the SCF polarized is a label: store the majority as up
        entry["moment"]=moment;
        entry["rho_up"]=ru;
        entry["rho_dn"]=rd;
    }
    for (const auto& [k,v] : extra.items()) entry[k]=v;

    nlohmann::json db = nlohmann::json::array();
    { std::ifstream in(out); if (in) in >> db; }       // load existing database (if any)
    if (!db.is_array()) db = nlohmann::json::array();
    // Replace the existing entry for this CHARGE STATE only: (Z, functional, Nelec, q).  An ion (Nelec = Z - charge) sits BESIDE its
    // neutral, the entry IonicSAD reads (AtomicDensity's FindAtomicEntry).  An entry without `q` is pre-schema data, whose q is its
    // own Nelec (the reader's rule), so a fresh neutral still replaces an old q-less one.
    const auto qOf=[](const nlohmann::json& e){ return e.value("q", e.value("Nelec",-1)); };
    for (auto it=db.begin(); it!=db.end(); )
        if ((*it).value("Z",-1)==Z && (*it).value("functional",string())==functional
            && (*it).value("Nelec",-1)==Nelec && qOf(*it)==qOf(entry)) it=db.erase(it);
        else ++it;
    db.push_back(entry);
    std::sort(db.begin(), db.end(), [](const nlohmann::json& a, const nlohmann::json& b2)    // by Z, the neutral first, then ions
              { return std::make_pair(a.value("Z",0), -a.value("Nelec",0)) < std::make_pair(b2.value("Z",0), -b2.value("Nelec",0)); });
    std::ofstream(out) << db.dump(1,'\t') << endl;

    cout << "density dump: " << functional << " Z=" << Z << " -> " << out
         << "  (grid log " << rmin << ".." << rmax << " N=" << ngrid
         << ", charge=" << std::setprecision(6) << charge << " vs Nelec=" << Nelec << ")" << endl;
}

// A few built-in molecules at experimental geometry (bohr).  Enough to flex the SCF framework on real
// molecular cases (open-shell O2, closed-shell N2/CO/H2/H2O) with the same CLI + knobs as the atomic path.
static Molecule MakeMolecule(const string& name)
{
    Molecule m;
    auto at=[&](int Z,double x,double y,double z){ m.Insert(Site{Z, rvec3_t(x,y,z)}); };
    if      (name=="H2")  { at(1,0,0, 0.7005); at(1,0,0,-0.7005); }                 // 0.741 Å
    else if (name=="N2")  { at(7,0,0, 1.037 ); at(7,0,0,-1.037 ); }                 // 1.098 Å
    else if (name=="O2")  { at(8,0,0, 1.141 ); at(8,0,0,-1.141 ); }                 // 1.208 Å (triplet: --mult 3)
    else if (name=="CO")  { at(6,0,0, 0.0   ); at(8,0,0, 2.132 ); }                 // 1.128 Å
    else if (name=="H2O") { at(8,0,0,0); at(1,0, 1.431,1.107); at(1,0,-1.431,1.107); }
    else if (name=="CH4") { const double a=1.18816;                                // 1.089 Å, Td: t2 splits over 3 irreps of D2/C2v
                            at(6,0,0,0); at(1,a,a,a); at(1,-a,-a,a); at(1,-a,a,-a); at(1,a,-a,-a); }
    else { cout<<"unknown --mol \""<<name<<"\" (have: H2 N2 O2 CO H2O CH4)"<<endl; }
    return m;
}

static int Main(int argc, char** argv)
{
    // ---- defaults ----
    int    Z=2, q=0, maxiter=50;
    string model="HF", pol="U", basis="", acc="Low", accel="DIIS";
    string molname=""; int mult=0; bool sym=false;       // --sym => point-group SALC blocking (molecules)                        // --mol <name> => MOLECULAR path (facade); --mult 2S+1
    nlohmann::json accj;   // accelerator config (forwarded to AtomCalculation)
    // SCF convergence criteria (-1 => Z-scaled default); raise precision with --minfd/--virial.
    double minro=-1, minde=1e-5, virial=5e-1, minfd=-1, relax=0.5, mergetol=1e-4;
    // Occupation / mixing knobs (the latest SCFParams surface).
    bool   useMOM=false; int momStart=10;                 // Maximum Overlap Method (occupied-subspace continuity)
    double kerkerG0=0.0; int pulayDepth=0, pulayStart=0;  // periodic ρ̃ mixing (no-op on the atomic path)
    // SAD atomic-density generation (DFT models only): dump rho(r) on a log grid to a JSON database.
    string out=""; double rmin=1e-4, rmax=20.0, alpha=-1; int ngrid=400;
    nlohmann::json entryTags=nlohmann::json::object();   // --entry key=value: provenance strings stamped on the --out entry
    int valence=0;   // >0: dump only the outermost `valence` electrons' density (pseudo-VALENCE for PW SAD)
    string configuration;   // --config: the atom's STATED electron configuration (NIST notation; empty = derived)
    int xcNRadial=0, hNRadial=0, hLMax=0; string coulombFit;   // the atom's XC radial mesh and Hartree route (0 / empty = the facade's)
    string xcRadial; double de2Alpha=0.0, de2RMax=0.0;   // the XC radial RULE (empty = the facade's MHL) and its DE2 shape knobs (0 = the rule's default)

    // ---- help text ----
    auto usage=[&](std::ostream& os){
        os <<
        "Usage: scfrun [options]\n"
        "  Runs one SCF calculation for a single atom.  With no options it runs a quick\n"
        "  default (He, HF, DIIS).  Each option takes a value, written either as\n"
        "  \"--flag value\" or \"--flag=value\".\n"
        "\n"
        " System / method:\n"
        "  --mol <name>       MOLECULE instead of an atom: H2 | N2 | O2 | CO | H2O | CH4 (facade path)\n"
        "  --mult <int>       spin multiplicity 2S+1 (molecules; e.g. O2 triplet => --mult 3)\n"
        "  --sym              point-group SALC blocking + per-irrep aufbau (molecules)\n"
        "  --Z <int>          atomic number                          (default 2)\n"
        "  --q <int>          net charge (electrons = Z - q)          (default 0)\n"
        "  --config <text>    the atom's electron configuration, NIST notation (\"[Ar] 3d^6 4s^1\"; default: derived)\n"
        "  --model <name>     HF | DHF | E1 | DE1 | LDA | Xalpha | PP  (default HF)\n"
        "                       (LDA/Xalpha are atom-DFT, for SAD density generation;\n"
        "                        PP = local-pseudopotential pseudo-atom, needs --valence)\n"
        "  --alpha <float>    Xalpha exchange parameter (default: per-Z optimized)\n"
        "  --pol <U|P>        Unpolarized or Polarized                (default U)\n"
        "  --basis <name>     atoms: Slater|Gaussian|BSpline6|BSpliner6|Slater_RKB|Gaussian_RKB\n"
        "                       (default Slater, or Slater_RKB for Dirac models);\n"
        "                     molecules: a basis file stem (dzvp, ...), REQUIRED -- unstated is refused, naming the bases that cover it\n"
        "  --acc <name>       Low | Medium | High basis pool         (default Low)\n"
        "  --accel <name>     DIIS | GDM | Ladder | directmin         (default DIIS)\n"
        "  --maxiter <int>    max SCF iterations                      (default 50)\n"
        "\n"
        " Accelerator tuning (forwarded as JSON to the accelerator factory):\n"
        "  --nproj <int>      DIIS subspace size\n"
        "  --engageBelowFD <float>  DIIS / GDM: start extrapolating once [F,D] < this (was --emax)\n"
        "  --trust <float>    GDM: trust radius (max geodesic angle per step)\n"
        "  --ethresh <float>  Ladder: hand off only while |dE/E| > ethresh\n"
        "  --stall <int>      Ladder: # no-improve steps before a stall hand-off\n"
        "  --floor <float>    Ladder: [F,D] noise floor (never hand off below it)\n"
        "  --switchat <float> Ladder: hand off to the direct-min polisher once [F,D] < switchat\n"
        "\n"
        " Convergence criteria (-1 => Z-scaled default):\n"
        "  --minfd <float>    converge when [F,D] < minfd             (default Z*2e-5)\n"
        "  --minde <float>    converge when |dE/E| < minde            (default 1e-5)\n"
        "  --virial <float>   converge when |2+V/K| < virial          (default 0.5)\n"
        "  --minro <float>    converge when charge-density change < minro (default Z*1e-4)\n"
        "  --relax <float>    initial density relaxation factor       (default 0.5)\n"
        "  --merge <float>    merge eigenlevels equal within +/- this (default 1e-4; the m-split p\n"
        "                       levels break the spherical symmetry -- too LARGE re-averages them)\n"
        "  --mom              Maximum Overlap Method: pin the occupied subspace (open-shell/near-degenerate)\n"
        "  --momstart <int>   delayed-IMOM reference-capture iteration (default 10)\n"
        "  --kerker <float>   Kerker G0 for periodic ρ̃-mixing         (default 0; atoms: no-op)\n"
        "  --pulay <int>      periodic Pulay (density-DIIS) depth      (default 0; atoms: no-op)\n"
        "  --pulaystart <int> prime with Kerker this many iters before Pulay\n"
        "\n"
        " SAD atomic-density generation (LDA/Xalpha models only):\n"
        "  --out <file>       merge rho(r) for this element into JSON database <file>\n"
        "  --rmin <float>     log-grid inner radius (bohr)            (default 1e-4)\n"
        "  --rmax <float>     log-grid outer radius (bohr)            (default 20)\n"
        "  --ngrid <int>      number of log-grid points               (default 400)\n"
        "  --entry key=value  stamp a provenance string on the --out entry (repeatable; e.g. config=\"[Ar] 3d^5 4s^1\")\n"
        "  --valence <int>    dump only the outermost <n> electrons' density (pseudo-valence\n"
        "                       for the plane-wave SAD seed); 0 => full all-electron (default 0)\n"
        "\n"
        " Atom integration (DFT models):\n"
        "  --nradial <int>    XC radial mesh points, stated (audited, never raised; default: sized from eps)\n"
        "  --radial <name>    XC radial rule: MHL (the default) | DE2 (Mitani's double exponential)\n"
        "  --de2alpha <dbl>   DE2's mapping parameter alpha (0 => MeshParams' default)\n"
        "  --de2rmax <dbl>    DE2's outermost node, bohr (0 => MeshParams' default)\n"
        "  --coulomb <name>   Hartree route: multipole (radial Poisson, the default) | aux (the Dunlap fit) | delta (refused on an atom)\n"
        "  --hnradial <int>   the multipole Hartree's radial points, stated (default: sized from eps)\n"
        "  --hlmax <int>      the Hartree route's l cut (0 => its default; the atom's rule allows 0 only)\n"
        "\n"
        "  -h, --help         show this help and exit\n";
    };

    // ---- parse "--flag value" / "--flag=value" pairs ----
    for (int i=1;i<argc;i++)
    {
        string a=argv[i], inlineVal; bool hasInline=false;
        auto eq=a.find('=');                       // accept --flag=value as well as --flag value
        if (eq!=string::npos){ inlineVal=a.substr(eq+1); a.erase(eq); hasInline=true; }
        auto need=[&](int& i){
            if (hasInline) return inlineVal;
            if (i+1>=argc){cout<<"missing value for "<<argv[i]<<endl; exit(1);}
            return string(argv[++i]);
        };
        if      (a=="-h"||a=="--help") { usage(cout); return 0; }
        else if (a=="--Z")       Z=std::stoi(need(i));
        else if (a=="--mol")     molname=need(i);
        else if (a=="--mult")    mult=std::stoi(need(i));
        else if (a=="--q")       q=std::stoi(need(i));
        else if (a=="--config")  configuration=need(i);
        else if (a=="--model")   model=need(i);
        else if (a=="--pol")     pol=need(i);
        else if (a=="--basis")   basis=need(i);
        else if (a=="--acc")     acc=need(i);
        else if (a=="--accel")   accel=need(i);
        else if (a=="--maxiter") maxiter=std::stoi(need(i));
        else if (a=="--floor")   accj["floor"]=std::stod(need(i));
        else if (a=="--ethresh") accj["ethresh"]=std::stod(need(i));
        else if (a=="--stall")   accj["stall"]=std::stoi(need(i));
        else if (a=="--switchat")accj["switchat"]=std::stod(need(i));
        else if (a=="--trust")   accj["Trust"]=std::stod(need(i));
        else if (a=="--engageBelowFD") accj["EngageBelowFD"]=std::stod(need(i));
        else if (a=="--emax")    { std::cerr<<"scfrun: --emax is retired (it was the [F,D] gate, never an energy): use --engageBelowFD"<<std::endl; return 1; }
        else if (a=="--nproj")   accj["NProj"]=(size_t)std::stoi(need(i));
        else if (a=="--minfd")   minfd=std::stod(need(i));
        else if (a=="--minde")   minde=std::stod(need(i));
        else if (a=="--virial")  virial=std::stod(need(i));
        else if (a=="--minro")   minro=std::stod(need(i));
        else if (a=="--relax")   relax=std::stod(need(i));
        else if (a=="--merge")   mergetol=std::stod(need(i));
        else if (a=="--mom")     useMOM=true;
        else if (a=="--sym")     sym=true;
        else if (a=="--momstart")momStart=std::stoi(need(i));
        else if (a=="--kerker")  kerkerG0=std::stod(need(i));
        else if (a=="--pulay")   pulayDepth=std::stoi(need(i));
        else if (a=="--pulaystart")pulayStart=std::stoi(need(i));
        else if (a=="--alpha")   alpha=std::stod(need(i));
        else if (a=="--out")     out=need(i);
        else if (a=="--rmin")    rmin=std::stod(need(i));
        else if (a=="--rmax")    rmax=std::stod(need(i));
        else if (a=="--ngrid")   ngrid=std::stoi(need(i));
        else if (a=="--valence") valence=std::stoi(need(i));
        else if (a=="--nradial") xcNRadial=std::stoi(need(i));
        else if (a=="--radial")  xcRadial=need(i);
        else if (a=="--de2alpha")de2Alpha=std::stod(need(i));
        else if (a=="--de2rmax") de2RMax=std::stod(need(i));
        else if (a=="--coulomb") coulombFit=need(i);
        else if (a=="--hnradial")hNRadial=std::stoi(need(i));
        else if (a=="--hlmax")   hLMax=std::stoi(need(i));
        else if (a=="--entry")
        {
            const string kv=need(i); const auto e2=kv.find('=');
            if (e2==string::npos || e2==0) { cout<<"--entry wants key=value, got \""<<kv<<"\""<<endl; return 1; }
            entryTags[kv.substr(0,e2)]=kv.substr(e2+1);
        }
        else { cout<<"unknown option "<<argv[i]<<endl; usage(cout); return 1; }
    }
    // Dogfood the reporting framework: render each run's report sections (today: the scf
    // recipe header, emitted by the MoleculeCalculation facade) to the terminal as they complete.
    qchem::report::SetConsole(cout, qchem::report::Detail::Normal);

    bool dirac = (model=="DHF" || model=="DE1");
    bool dft   = (model=="LDA" || model=="DFT" || model=="Xalpha");
    bool ppmodel = (model=="PP"); // local-pseudopotential pseudo-atom (Ham_PP); --valence = valence e- count
    if (basis.empty() && molname.empty()) basis = dirac ? "Slater_RKB" : "Slater";  // atomic default (a molecule has none: it states a basis file)
    // `directmin` is GDM stepping from the first iteration: the type GDM with its engage gate wide open (the atom's json "type" key and
    // its alias were retired 2026-12-03, OOD "The common Setup" seam (3): the type's one home is RunOptions::accelerator).
    if (accel=="directmin" || accel=="DirectMin") { accel="GDM"; if (!accj.contains("EngageBelowFD")) accj["EngageBelowFD"]=1e10; }

    // ---- string -> enum maps ----
    std::map<string,Model> models={{"HF",Model::HF},{"DHF",Model::DHF},{"E1",Model::E1},{"DE1",Model::DE1}};
    SpinGroup pp = (pol=="P"||pol=="Polarized") ? SpinGroup::Polarized : SpinGroup::UnPolarized;
    using BT=AtomType;
    std::map<string,BT> bases={{"Slater",BT::Slater},{"Gaussian",BT::Gaussian},{"BSpline6",BT::BSpline6},
                               {"BSpliner6",BT::BSpliner6},{"Slater_RKB",BT::Slater_RKB},{"Gaussian_RKB",BT::Gaussian_RKB}};
    // Only the SCF-grade pools (Low/Medium/High).  (The tiny fixed N3/N5 pools were removed -- ill-
    // conditioned, invalid for SCF.)
    std::map<string,BasisSetAccuracy> accs={{"Low",BasisSetAccuracy::Low},{"Medium",BasisSetAccuracy::Medium},
                               {"High",BasisSetAccuracy::High}};

    // SCFParams (built by NAMED fields -- a positional aggregate silently misaligns when a field is inserted,
    // which had frozen StartingRelaxRo to 1e-7 and MergeTol to 1.0: glacial convergence + m-merged open shells).
    auto makePar=[&](double mro,double mfd){
        qchem::SCFParams p;
        p.NMaxIter=(size_t)maxiter; p.MinΔρPerElectron=mro; p.MinΔE=minde; p.MinVirial=virial; p.MinFD=mfd;
        p.StartingRelaxRo=relax; p.MergeTol=mergetol; p.Verbose=true;
        p.UseMOM=useMOM; p.MOMStartIter=momStart; p.KerkerG0=kerkerG0; p.PulayDepth=pulayDepth; p.PulayStart=pulayStart;
        return p;
    };

    // ---- MOLECULAR path (the facade -- same knobs, per-iteration trace, iters/energy report) ----
    if (!molname.empty())
    {
        // The molecular basis is a file stem (dzvp, valence_lowq_sr, ...): NO fallback -- an unstated one is the setup's refusal
        // (BasisUnstated), which names the bases that cover this molecule (one rule for every driver, 2026-11-07).
        const string& mbasis = basis;
        RunOptions copts; copts.molecule.basis=mbasis; copts.multiplicity=mult; copts.imposeSymmetry=sym;
        if (dft) { copts.model=(model=="Xalpha")?Model::Xalpha:Model::LDA; if(model=="Xalpha") copts.xalpha=alpha>0?alpha:0.7; }
        else if (models.count(model)) copts.model=models[model];
        else { cout<<"molecular --model must be HF|LDA|Xalpha"<<endl; return 1; }
        copts.scf=makePar(minro<0?1e-4:minro, minfd<0?1e-5:minfd);   // the requested re-converge's settings live in the setup (R10)
        AcceleratorOptions aopts; copts.accelerator=AcceleratorTypeByName(accel, "scfrun --accel");   // the type's one home: the options (V-FACADE-PARITY P2)
        if (accj.contains("EngageBelowFD")) aopts.diis.engageBelowFD=(double)accj["EngageBelowFD"];   // the standalone GDM gate follows it (unstated)
        if (accj.contains("NProj")) aopts.diis.nProj=(size_t)(int)accj["NProj"];
        if (accj.contains("Trust"))    { aopts.gdm.trust=(double)accj["Trust"]; aopts.ladder.gdm.trust=(double)accj["Trust"]; }   // both, as the json door read it
        if (accj.contains("ethresh"))  aopts.ladder.eThresh =(double)accj["ethresh"];
        if (accj.contains("stall"))    aopts.ladder.stall   =(int)accj["stall"];
        if (accj.contains("floor"))    aopts.ladder.floor   =(double)accj["floor"];
        if (accj.contains("switchat")) aopts.ladder.switchAt=(double)accj["switchat"];
        cout << "scfrun: mol="<<molname<<" model="<<model<<" mult="<<mult<<" basis="<<mbasis<<" accel="<<accel<<endl;
        Molecule mol = MakeMolecule(molname);
        // scfrun is the DRIVER, so it opens the report run (a facade never does, user ruling D 2026-11-02): Setup -> Prepare -> Converge
        // (V-FACADE-PARITY R8), one SCF on the setup's settings.
        std::unique_ptr<MoleculeCalculation> mcalcp;
        {   // a command line is user input: a refusal is reported, not thrown (MoleculeSetup::Admit, then the build's)
            qchem::report::Run run(mol.ID());
            auto setup=MoleculeSetup::Admit(mol, copts, aopts);
            if (!setup) { cout<<"scfrun: REFUSED (policy "<<setup.Error().policy<<"): "<<setup.Error().reason<<endl; return 1; }
            auto built=MoleculeCalculation::Prepare(setup.TakeValue());
            if (!built) { cout<<"scfrun: REFUSED (policy "<<built.Error().policy<<"): "<<built.Error().reason<<endl; return 1; }
            mcalcp=built.TakeValue();
            (void)mcalcp->Converge();   // the RESULT line reports converged yes/no
        }
        MoleculeCalculation& mcalc=*mcalcp;
        cout << "RESULT  E="<<std::setprecision(10)<<mcalc.Energy()
             << "  iters="<<mcalc.IterationCount()
             << "  converged="<<(mcalc.IsConverged()?"yes":"no") << endl;
        return 0;
    }

    // DFT models (LDA/Xalpha) and PP bypass the Model enum (they build the Hamiltonian directly, not Factory(Model,...)).
    if ((!dft && !ppmodel && !models.count(model))||!bases.count(basis)||!accs.count(acc)){cout<<"bad model/basis/acc"<<endl;return 1;}
    if (ppmodel && valence<=0){cout<<"--model PP requires --valence <n> (valence electron count)"<<endl;return 1;}

    cout << "scfrun: Z="<<Z<<" q="<<q<<" model="<<model<<" pol="<<pol
         << " basis="<<basis<<" acc="<<acc<<" accel="<<accel<<" : "<<accj.dump()<<endl;

    // ---- run (one AtomCalculation, the model/functional/PP chosen by options) ----
    RunOptions opts;
    opts.atom.type   = bases[basis];
    opts.atom.basisPool    = accs[acc];
    opts.accelerator = AcceleratorTypeByName(accel, "scfrun --accel");   // the type's one home: the options
    opts.atom.accelerator = accj;                  // the tuned knobs -- the escape hatch
    if (xcNRadial>0) AtomXCMesh(opts).nRadial=xcNRadial;   // a stated XC radial count (default: sized from eps by the atom pilot)
    if (!xcRadial.empty())
    {
        static const std::map<string,qcMesh::RadialKind> rks={{"MHL",qcMesh::RadialKind::MHL},{"DE2",qcMesh::RadialKind::DE2}};
        if (!rks.count(xcRadial)) {cout<<"--radial takes MHL | DE2"<<endl; return 1;}
        AtomXCMesh(opts).radial=rks.at(xcRadial);
    }
    if (de2Alpha>0.0) AtomXCMesh(opts).de2_alpha=de2Alpha;
    if (de2RMax >0.0) AtomXCMesh(opts).de2_rMax =de2RMax;
    if (!coulombFit.empty())
    {
        using CF=qchem::Hamiltonian::CoulombFit;
        static const std::map<string,CF> cfs={{"aux",CF::Auxiliary},{"delta",CF::Delta},{"multipole",CF::Multipole}};
        if (!cfs.count(coulombFit)) {cout<<"--coulomb takes aux | delta | multipole"<<endl; return 1;}
        opts.coulomb.fit=cfs.at(coulombFit);
    }
    opts.coulomb.nRadial=hNRadial;
    opts.coulomb.lMax=hLMax;
    if (ppmodel)
    {
        opts.atom.pseudopotential = true;
        opts.atom.valence         = valence;       // GTH Zion (electrons = Zion - net charge)
        opts.spin            = pp;            // --pol P: the Hund pseudo-atom, whose --out entry carries the spin pair (as the all-electron atom)
    }
    else if (dft)
    {
        opts.spin = pp;   // --pol P: the Hund (LSD) atom, whose --out entry carries the spin pair; default U as before
        if (model=="Xalpha") { opts.model=Model::Xalpha; opts.xalpha = alpha>0 ? alpha : thePeriodicTable().GetSlaterAlpha(Z); }
        else                   opts.model=Model::LDA;    // real LSDA: Dirac exchange + VWN5
    }
    else { opts.model = models[model]; opts.spin = pp; }   // HF / Dirac (AtomCalculation picks the EC from the model)
    opts.atom.configuration = configuration;   // stated (NIST notation), or empty = derived -- every model (Dirac refuses a stated one)

    if (minro<0) minro=Z*1e-4;
    if (minfd<0) minfd=Z*2e-5;
    // electrons = Z - q normally; for a pseudo-ion, electrons = Zion - q  (charge so that Z-charge = that count).
    const int charge = ppmodel ? Z-(valence-q) : q;
    std::unique_ptr<AtomCalculation> calcp;   // scfrun opens the run (user ruling D, 2026-11-02: drivers own the runs)
    opts.scf=makePar(minro, minfd);
    {
        qchem::report::Run run("scfrun Z="+std::to_string(Z));
        auto built=AtomCalculation::Prepare(AtomSetup::Resolve(Z, charge, opts));
        if (!built) { cout<<"scfrun: REFUSED (policy "<<built.Error().policy<<"): "<<built.Error().reason<<endl; return 1; }
        calcp=built.TakeValue();
        (void)calcp->Converge();
    }
    AtomCalculation& calc=*calcp;

    // ---- report ----
    double E=calc.Energy();
    cout << "RESULT  E="<<std::setprecision(14)<<E
         << "  iters="<<calc.IterationCount()
         << "  Nelec="<<calc.TotalCharge()
         << "  converged="<<(calc.IsConverged()?"yes":"no") << endl;
    if (model=="HF")  RelativeHFError (E, Z);
    if (model=="DHF") RelativeDHFError(E, Z);

    // ---- SAD density file (DFT + PP models) ----
    if ((dft || ppmodel) && !out.empty())
    {
        const string functional = (model=="Xalpha"?"Xalpha":"LDA");
        // A polarized run (--pol P) resolves its channels, and the entry carries the spin pair IonicSAD plants a moment with.
        const auto* sr = dynamic_cast<const ChargeDensity::rSpinResolved_CD*>(&calc.Density());
        const ChargeDensity::rChargeDensity* chUp = sr ? sr->GetChannel(Spin::Up  ) : nullptr;
        const ChargeDensity::rChargeDensity* chDn = sr ? sr->GetChannel(Spin::Down) : nullptr;
        if (pp==SpinGroup::Polarized && !(chUp && chDn)) { cout<<"scfrun: a polarized atom yielded no spin-resolved density"<<endl; return 1; }
        // The provenance every generated entry carries: the caller's --entry tags, the run's energy and whether it converged, and the
        // VALENCE CHARGE q of the neutral it belongs to (the reader's neutral is Nelec == q, so an ion with Nelec < q sits beside it).
        const auto stamp=[&](int qNeutral){ nlohmann::json x=entryTags; x["Etot"]=E; x["converged"]=calc.IsConverged(); x["q"]=qNeutral; return x; };
        if (ppmodel)             // pseudo-VALENCE: the pseudo-atom's converged density IS the smooth valence density; q = the GTH Zion
        {
            nlohmann::json x=stamp(valence); x["kind"]="valence";
            DumpRadialDensity(calc.Density(), Z, valence-q, functional, out, rmin, rmax, ngrid, x, chUp, chDn);
        }
        else if (valence>0)      // all-electron pseudo-VALENCE proxy: the outermost `valence` orbitals only
        {
            ValenceDensity vd = BuildValenceDensity(calc, valence);
            DumpRadialDensity(vd, Z, valence, functional, out, rmin, rmax, ngrid, {{"kind","valence"}});
        }
        else                     // full all-electron density (for the molecular SAD seed); a polarized run adds its spin pair
            DumpRadialDensity(calc.Density(), Z, Z-q, functional, out, rmin, rmax, ngrid,
                              stamp(Z), chUp, chDn);   // the all-electron "valence" charge is Z: an ion (Nelec<Z) is not a second neutral
    }
    return 0;
}

//! A refusal (a policy's std::invalid_argument, a missing file) is said in one line and exits 2, as rundeck does -- not std::terminate.
int main(int argc, char** argv)
{
    try { return Main(argc, argv); }
    catch (const std::exception& e) { std::cerr<<"scfrun: "<<e.what()<<std::endl; return 2; }
}
