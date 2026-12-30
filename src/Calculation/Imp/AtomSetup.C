// File: Calculation/Imp/AtomSetup.C  The radial atom's run setup: every decision made ONCE, before its graph is built.
module qchem.AtomSetup;
import std.compat;
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)

import qchem.BasisTrimPolicy;   // RequireLtrimLeavesExponents
import qchem.Policy;            // policy::Refuse / Report: each policy files its row where it fires
import qchem.SCFRecipe;          // ResolveStageMixer: policies DensityMixerGSpace / DensityMixer at Admit
import qchem.SetupDecisions;    // AcceleratorTypeByName, DIISEngageGate, ResolveAcceleratorParams: the decisions every setup shares
import qchem.KindDefaultsPolicy;  // ReportKindDefaults: each unstated option the atom fills, named
import qchem.XCRhoPolicy;       // RefuseGradientConsumers (pin 32)
import qchem.ChargeDensity.Seed;   // SeedStrategy
import qchem.Types;                // rvec3_t (the atom at the origin)
import qchem.Structure.MeshFactory;   // StructureMeshMaker<Atom> (meshMaker)
import qchem.ElectronConfiguration.StatedIrrep;   // StatedBlocks_EC: a stated per-block fill, held
import qchem.ElectronConfiguration.AtomNR;      // Atom_EC, PseudoAtom_EC, the configuration text tools (policy AtomConfiguration)
import qchem.ElectronConfiguration.AtomDirac;   // AtomDirac_EC
import qchem.PeriodicTable;                     // GetSymbol, GetFirstCationConfiguration
import qchem.Reporting;                         // report::Set (a stated configuration's record)
import qchem.Symmetry.Irrep;                    // Irrep (the spin channels' counts)
import qchem.Symmetry.Factory;                  // YFactory: a stated atom block's symmetry

namespace qchem
{

// THE ATOM'S VIEW OF THE ONE OPTIONS TREE (V-FACADE-PARITY P0b-2): its defaults and its refusals of what it does not consume.
RunOptions AtomOptions(const RunOptions& asked)
{
    RunOptions o=asked;
    const RunOptions def;
    auto refuse=[](const std::string& what, const std::string& why)
    { policy::Refuse("ForeignOption", what+" stated for an ATOM", why); };
    if (asked.dispersion!=def.dispersion)
        refuse("dispersion "+Hamiltonian::Name(asked.dispersion), "the D3 term is wired into the SOLID Hamiltonian only so far (OpenWork §2 D3 row) -- drop it");
    if (asked.ldaCorrelation)
        refuse("xc.ldaCorrelation", "the LDA correlation option is wired into the SOLID route only so far (policy.qeCompat, doc/Records/QECompatInventory.md) "
                                    "-- drop it");
    if (!(asked.molecule==def.molecule)) refuse("the `molecule` block", "an atom's basis is its radial exponent pool (the `atom` block)");
    if (!(asked.solid==def.solid))       refuse("the `solid` block", "it holds periodic-only options an atom cannot run");
    if (asked.Nelec!=0 || asked.charge!=0 || asked.multiplicity!=0)
        refuse("Nelec / charge / multiplicity", "an atom's Z and charge are its structure's and its spin is the configuration's");
    if (asked.imposeSymmetry || asked.symmetryTol!=def.symmetryTol || asked.snapToSymmetry!=def.snapToSymmetry)
        refuse("imposeSymmetry / symmetryTol / snapToSymmetry", "an atom's symmetry is spherical by construction");
    if (asked.subgroup)
        refuse("subgroup "+asked.subgroup->group, "an atom has no point group to take a subgroup of: its blocks are l and sets of m_l -- To fix this, please "
               "state the blocks and their fill in `occupations`, e.g. {\"irrep\": \"p{1,0}\", \"up\": 2}");
    // `spins` is accepted: it seeds an unpolarized state restored into a polarized run (policy SpinWiden); a run that widens nothing
    // refuses it there (Calculation::JudgeRestart) or at its cold door (AtomCalculation::Prepare).
    if (asked.exactExchange) refuse("xc.exactExchange", "a hybrid is a molecule's for now (the radial atom's XC factory builds no mixer)");
    if (asked.label!=def.label) refuse("label", "an atom names itself by its element in its own output");
    if (asked.lambdaMinColumn) refuse("lambdaMinColumn", "the per-iteration λmin column reads a molecule's orbital Hessian; the radial atom's is not built (MinimumCheckPlan M7) -- drop it");
    if (!asked.coulomb.auxBasis.empty() || asked.generatedFit.AnyStated())
        refuse("coulomb.auxBasis / coulomb.generated", "the radial atom's Coulomb fit is its own exponent pool's (the fit-rung ladder), not a Gaussian fit file");
    std::vector<policy::KindDefault> filled;
    if (!o.pp)
    {
        o.pp=std::string();
        filled.push_back({"pp", "all-electron", "the radial atom keeps its core unless it states a pseudopotential set"});
    }
    if (!o.model)   // a PSEUDO-atom's default is the model its route builds (lane G 2026-12-12: it was HF, and the route ran LDA under it)
    {
        const bool APseudopotentialIsStated = !o.pp->empty();
        o.model = APseudopotentialIsStated ? Hamiltonian::Model::LDA : kAtomDefaultModel;
        filled.push_back(APseudopotentialIsStated
            ? policy::KindDefault{"model", "LDA", "the radial pseudo-atom builds Dirac + VWN5 (or PADE, stated) on its GTH potentials, which are "
                                                  "LDA-fitted (state model HF or PADE for those routes)"}
            : policy::KindDefault{"model", Hamiltonian::Name(kAtomDefaultModel), "the radial atom's reference model (Saito's HF tables are its oracle)"});
    }
    if (!o.quadratureMesh)
    {
        o.quadratureMesh=kAtomMeshDefault;
        filled.push_back({"mesh", "radial-only MHL", "the atom's density is spherical by construction, so one direction is exact; nRadial climbs to eps"});
    }
    if (!o.ortho)
    {
        o.ortho=kAtomDefaultOrtho;
        filled.push_back({"ortho", "Auto", "the solver finds its own gap in the exponent pool's overlap"});
    }
    if (o.seed==ChargeDensity::SeedStrategy::Default)
    {
        o.seed=kAtomDefaultSeed;
        filled.push_back({"seed", "CoreGuess", "the radial atom seeds from the core-Hamiltonian guess; the molecule's and solid's Auto rule "
                                               "(AutoSeed: the SAD superposition) reads a structure the atom's options do not see"});
    }
    policy::ReportKindDefaults("atom", filled);
    if (o.quadratureMesh) RefuseUntabulatedAngularRule(*o.quadratureMesh, "atom");   // policy AngularRule
    return o;
}

// THE CONFIGURATION POLICY (OpenWork row "All-electron ION seeds", 2026-11-15): STATED (opts.atom.configuration, NIST's notation) or derived --
// the isoelectronic neutral all-electron, the pseudo-ion rule under a pseudopotential, the j-coupled one for Dirac.  Either way the run
// report files the configuration the SCF occupies (policy AtomConfiguration: Choose when derived; a stated one that cannot run is REFUSED).
// AN UNSTATED ALL-ELECTRON CATION (OpenWork row 196 step 3, controller ruling 2026-11-16): Fe+ is not Mn, so the isoelectronic neutral is the
// wrong configuration.  Two branches, each named in the policy row with the Hund multiplicity it occupies:
//  - q = +1, Z <= 92: NIST's first-cation configuration (thePeriodicTable().GetFirstCationConfiguration), which no rule reproduces;
//  - q >= +2, or Z > 92 (NIST tabulates no first cation there): CationByRemoval, from the neutral, highest n first then highest l.
// A result the radial atom cannot hold is REFUSED by name, never substituted.
namespace {
ElectronConfiguration* MakeCationConfiguration(int Z, const std::string& el, int q)
{
    const std::string ion=el+"+"+(q>1 ? std::to_string(q) : std::string());
    const std::string& nist = q==1 ? thePeriodicTable().GetFirstCationConfiguration(Z) : std::string();
    NLManifoldOccupations manifolds;
    std::string branch;
    if (!nist.empty())
    {
        const auto parsed=ParseConfiguration(nist);
        if (!parsed) throw std::logic_error("AtomSetup: the shipped NIST first-cation configuration of "+el+" does not parse: "+parsed.Error());
        manifolds=parsed.Value().All();
        branch="NIST's first cation (q = +1, Z <= 92; dftdata/configurations)";
    }
    else
    {
        const auto removed=CationByRemoval(Z, q);
        if (!removed) policy::Refuse("AtomConfiguration", ion+" unstated", removed.Error());
        manifolds=removed.Value();
        branch=std::string("the removal rule from the neutral (")+(q>1 ? "q >= +2" : "Z > 92: NIST tabulates no first cation")
               +"; highest n first, highest l within an n)";
    }
    if (const std::string why=WhyNotRepresentable(manifolds, /*fromLowestN*/true); !why.empty())
        policy::Refuse("AtomConfiguration", ion+" derived "+ConfigurationText(manifolds), why+"; state the configuration to run another");
    const int mult=HundMultiplicity(manifolds);
    policy::Report("AtomConfiguration", el+" "+ConfigurationText(manifolds)+" (multiplicity "+std::to_string(mult)+")", policy::Verdict::Choose,
                   "unstated cation "+ion+": "+branch+"; Hund's high spin", std::nullopt,
                   qchem::report::json{{"branch", q==1 && !nist.empty() ? "NISTFirstCation" : "RemovalRule"}, {"multiplicity", mult}});
    return new Atom_EC(manifolds);
}

//! The electron configuration the SCF occupies: \c opts.atom.configuration STATED (checked, refused when it cannot run) or derived (filed
//! under policy AtomConfiguration).  The EC follows the model: a pseudo-atom the valence-only PseudoAtom_EC (keyed by the full Z and the
//! net charge Zion - electrons), a relativistic model the j-coupled AtomDirac_EC, everything else a plain Atom_EC.
//! One stated atom block: \a text is "<l>" (every m of l: "p") or "<l>{m,...}" (a set of m_l: "p{1,0}").  Empty \a why on success.
static ivec_t ToIvec(const std::vector<int>& v) { ivec_t r(v.size()); for (size_t i=0;i<v.size();i++) r[i]=v[i]; return r; }
struct AtomBlockName { int l=-1; std::vector<int> m; std::string why; };
static AtomBlockName ParseAtomBlock(const std::string& text)
{
    AtomBlockName b;
    std::string t; for (char c : text) if (!std::isspace((unsigned char)c)) t+=c;
    const std::string letters="spdfg";
    if (t.empty() || letters.find(t[0])==std::string::npos) { b.why="it does not start with an l letter (s, p, d, f, g)"; return b; }
    b.l=int(letters.find(t[0]));
    if (t.size()==1) { for (int m=-b.l;m<=b.l;m++) b.m.push_back(m); return b; }
    if (t[1]!='{' || t.back()!='}') { b.why="an m set is written {m,...} after the l letter, e.g. p{1,0}"; return b; }
    std::stringstream ss(t.substr(2, t.size()-3));
    for (std::string x; std::getline(ss, x, ',');)
    {
        int m=0;
        try { size_t used=0; m=std::stoi(x, &used); if (used!=x.size()) throw std::invalid_argument(x); }
        catch (const std::exception&) { b.why="\""+x+"\" is not an integer m"; return b; }
        if (m<-b.l || m>b.l) { b.why="m = "+std::to_string(m)+" is outside -l..l for l = "+std::to_string(b.l); return b; }
        if (std::find(b.m.begin(), b.m.end(), m)!=b.m.end()) { b.why="m = "+std::to_string(m)+" is listed twice"; return b; }
        b.m.push_back(m);
    }
    if (b.m.empty()) b.why="its m set is empty";
    return b;
}

//! POLICY StatedOccupations on an ATOM (user ruling 2026-12-17: one key for every kind): the stated blocks ARE the atom's blocks -- each l
//! whole, or split into sets of m_l (the radial atom's irreps; complex m, so p{1,0} is the maximally stretched p pair p+1 p0).  An l's sets
//! must not overlap; the m they leave out become one EMPTY block (reported).  The counts include any core in that block and must add up to
//! the electrons the run carries; the spin channels are the fill's own (an atom states no multiplicity).
static ElectronConfiguration* StatedAtomFill(const AtomSetup* itsSetup)
{
    const auto& o=itsSetup->opts;
    if (!o.atom.configuration.empty())
        policy::Refuse("StatedOccupations", "occupations AND atom.configuration stated", "each states the atom's fill -- To fix this, please state "
                       "one: occupations (per irrep and spin) or atom.configuration (per nl manifold)");
    if (IsDirac(*o.model))
        policy::Refuse("StatedOccupations", "occupations stated on a Dirac atom", "a j-coupled atom's blocks are kappa, not l and m -- To fix "
                       "this, please leave occupations unstated on a Dirac model");
    std::vector<StatedBlocks_EC::Block> blocks;
    std::map<int,std::vector<int>> used;   // per l, the m already in a stated block
    int up=0, down=0;
    std::string held;
    for (const auto& x : o.occupations)
    {
        const AtomBlockName b=ParseAtomBlock(x.irrep);
        if (!b.why.empty())
            policy::Refuse("StatedOccupations", "atom irrep \""+x.irrep+"\"", b.why+" -- To fix this, please state an atom's irrep as an l letter "
                           "(\"p\": every m) or an l letter with its m set (\"p{1,0}\")");
        for (int m : b.m)
            if (std::find(used[b.l].begin(), used[b.l].end(), m)!=used[b.l].end())
                policy::Refuse("StatedOccupations", "atom irrep \""+x.irrep+"\" overlapping another stated block of the same l",
                               "m = "+std::to_string(m)+" is in two blocks -- To fix this, please state each m of an l in one block only");
        if (x.up<0 || x.down<0)
            policy::Refuse("StatedOccupations", "a negative occupation of atom irrep \""+x.irrep+"\"", "To fix this, please state counts of 0 or more");
        if (!itsSetup->Polarized() && x.up!=x.down)
            policy::Refuse("StatedOccupations", "an unpolarized atom stating different up and down counts for \""+x.irrep+"\"",
                           "an unpolarized run holds one density for both channels -- To fix this, please state spin Polarized, or equal up and down counts");
        used[b.l].insert(used[b.l].end(), b.m.begin(), b.m.end());
        const bool whole = int(b.m.size())==2*b.l+1;
        blocks.push_back({whole ? Symmetry::YFactory(b.l) : Symmetry::YFactory(b.l, ToIvec(b.m)), x.up, x.down});
        up+=x.up; down+=x.down;
        held+=(held.empty()?"":", ")+x.irrep+" "+std::to_string(x.up)+"↑ "+std::to_string(x.down)+"↓";
    }
    std::string completed;
    for (auto& [l,ms] : used)
        if (int(ms.size())<2*l+1)
        {
            std::vector<int> rest;
            for (int m=-l;m<=l;m++) if (std::find(ms.begin(), ms.end(), m)==ms.end()) rest.push_back(m);
            blocks.push_back({Symmetry::YFactory(l, ToIvec(rest)), 0, 0});
            std::string r; for (int m : rest) r+=(r.empty()?"":",")+std::to_string(m);
            completed+=std::string(completed.empty()?"":", ")+"spdfg"[l]+"{"+r+"}";
        }
    if (up+down!=itsSetup->Ne)
        policy::Refuse("StatedOccupations", "stated atom occupations holding "+std::to_string(up+down)+" electrons where the run carries "
                       +std::to_string(itsSetup->Ne), "the counts include every electron the SCF carries (an all-electron atom's core too, in its "
                       "l's blocks) -- To fix this, please state counts that sum to "+std::to_string(itsSetup->Ne));
    policy::Report("StatedOccupations", "hold the stated atom fill: "+held+(completed.empty() ? std::string() : "; the m left out form the empty block(s) "+completed),
                   policy::Verdict::Choose, "a stated fill is held through the SCF (never re-ranked between blocks); the spin channels are the fill's own ("
                   +std::to_string(up)+"↑ "+std::to_string(down)+"↓)");
    return new StatedBlocks_EC(std::move(blocks));
}

ElectronConfiguration* MakeConfiguration(const AtomSetup* itsSetup)
{
    if (!itsSetup->opts.occupations.empty()) return StatedAtomFill(itsSetup);
    const std::string el=thePeriodicTable().GetSymbol(itsSetup->Z);
    const int zion=itsSetup->PseudoValence();
    const int core=itsSetup->PseudoAtom() ? itsSetup->Z-zion : 0;   // the electrons the SCF does not carry
    if (itsSetup->opts.atom.configuration.empty())
    {
        if (IsDirac(*itsSetup->opts.model)) return new AtomDirac_EC(itsSetup->Ne);
        const int q=itsSetup->Z-itsSetup->Ne;
        if (!itsSetup->PseudoAtom() && q>0) return MakeCationConfiguration(itsSetup->Z, el, q);
        Atom_EC* ec=itsSetup->PseudoAtom() ? new PseudoAtom_EC(itsSetup->Z, zion-itsSetup->Ne, zion) : new Atom_EC(itsSetup->Ne);
        policy::Report("AtomConfiguration", el+" "+ConfigurationText(ec->NLManifolds()), policy::Verdict::Choose,
                       itsSetup->PseudoAtom() ? "unstated: the pseudo-ion rule (a cation empties s before d)"
                                               : "unstated: the isoelectronic neutral's configuration (a neutral atom, or an anion: its extra "
                                                 "electrons fill the lowest open l)");
        return ec;
    }
    const std::string stated="configuration \""+itsSetup->opts.atom.configuration+"\"";
    if (IsDirac(*itsSetup->opts.model))
        policy::Refuse("AtomConfiguration", stated+" on a Dirac atom", "a stated configuration on a j-coupled (Dirac) atom is not realized yet "
                       "(doc/OpenWork.md); leave it unstated for the derived one");
    const auto parsed=ParseConfiguration(itsSetup->opts.atom.configuration);
    if (!parsed) policy::Refuse("AtomConfiguration", stated, parsed.Error());
    const StatedConfiguration& c=parsed.Value();
    // A pseudo-atom's [X] is the core its pseudopotential REPLACES (the SCF carries only the named manifolds); an all-electron atom carries its
    // [X] too, so there the electron count below is the whole check.
    if (itsSetup->PseudoAtom() && c.CoreElectrons()!=core)
        policy::Refuse("AtomConfiguration", stated+" for "+el+" q"+std::to_string(zion),
                       "its ["+c.coreSymbol+"] core holds "+std::to_string(c.CoreElectrons())+" electrons, but the pseudopotential replaces "
                       +std::to_string(core)+" (Z - q): write the core it replaces and name the rest");
    const NLManifoldOccupations carried=itsSetup->PseudoAtom() ? c.named : c.All();
    int n=0; for (const auto& o : carried) n+=o.count;
    if (n!=itsSetup->Ne)
        policy::Refuse("AtomConfiguration", stated+" for "+el+" at charge "+std::to_string(itsSetup->Z-itsSetup->Ne-core),
                       "it holds "+std::to_string(n)+" electrons where the run carries "+std::to_string(itsSetup->Ne));
    if (const std::string why=WhyNotRepresentable(carried, /*fromLowestN*/!itsSetup->PseudoAtom()); !why.empty())
        policy::Refuse("AtomConfiguration", stated, why);
    qchem::report::Set("configuration", ConfigurationText(carried));   // a stated one is the caller's: no policy row, but the record carries it
    return new Atom_EC(carried);
}

//! THE SPIN CHANNELS the configuration occupies (per spin, summed over its spatial irreps).  A j-coupled (Dirac) configuration has none:
//! both stay 0.
std::pair<int,int> SpinChannelsOf(const ElectronConfiguration& ec, bool dirac)
{
    if (dirac) return {0, 0};
    int up=0, dn=0;
    for (const auto& sym : ec.GetIrreps()) { up+=ec.GetN(Irrep(Spin::Up, sym)); dn+=ec.GetN(Irrep(Spin::Down, sym)); }
    return {up, dn};
}
} // namespace

Outcome<std::shared_ptr<const AtomSetup>, SetupRefusal> AtomSetup::Admit(const Structure& atom, const RunOptions& opts, const AcceleratorOptions& acc)
{
    return AdmitBy([&]{ return Resolve(atom, opts, acc); });
}

//! A pseudo-atom is a density model exactly when its model is (an HF pseudo-atom is not, lane G 2026-12-12; the setup admits LDA, PADE, HF).
bool AtomSetup::DensityFock() const {return opts.atom.xc.has_value() || Hamiltonian::IsDFT(*opts.model);}

SCFAccelerators::Type AtomSetup::AdmitAccelerator(SCFAccelerators::Type asked, const std::string& who) const
{
    const SCFAccelerators::Type t=MolecularAcceleratorType(asked, who);   // Auto = DIIS; Null refused
    if (DensityFock()) RefuseGradientConsumers(opts.vxcFit, opts.xcRho, NameOf(t));   // GDM needs H = dE/dD (pin 32)
    return t;
}

int AtomSetup::PseudoValence() const
{
    return pp ? pp->Valence(thePeriodicTable().GetSymbol(Z)) : 0;
}

std::shared_ptr<const AtomSetup> AtomSetup::Resolve(int Z, int charge, const RunOptions& opts, const AcceleratorOptions& acc)
{
    return Resolve(Atom(Z, double(charge)), opts, acc);
}

std::shared_ptr<const AtomSetup> AtomSetup::Resolve(const Structure& atom, const RunOptions& asked, const AcceleratorOptions& acc)
{
    if (atom.GetNumAtoms()!=1)
        policy::Refuse("AtomStructure", "a structure of "+std::to_string(atom.GetNumAtoms())+" atoms for the radial atom",
                       "the radial atom solves ONE atom at the origin -- run a molecule for more");
    auto s=std::make_shared<AtomSetup>();
    s->opts=AtomOptions(asked);   // the kind's defaults filled, what an atom does not consume refused
    s->acc =acc;
    RunOptions& o=s->opts;
    s->Z =int(std::lround(atom.GetNuclearCharge()));
    const int charge=int(std::lround(atom.GetNetCharge()));   // the ion's REAL net charge, every kind's meaning
    const std::string el=thePeriodicTable().GetSymbol(s->Z);
    // THE PSEUDO-ATOM (OOD row "Atom options", 2026-12-03): stated as every kind states its pseudopotentials, the top-level `pp` set with
    // `species` over it (the retired atom.pseudopotential + atom.valence).  The radial atom realizes an LDA set's GTH potentials only.
    if (!o.pp->empty())
    {
        const auto names=Pseudopotential::PseudopotentialSet::Names();
        if (std::find(names.begin(), names.end(), *o.pp)==names.end())
        {
            std::string known; for (const auto& n : names) known += (known.empty() ? "" : ", ") + n;
            policy::Refuse("AtomPseudopotential", "pp \""+*o.pp+"\" for an atom", "no such set in pseudopotentials.json; known: "+known);
        }
        Pseudopotential::PseudopotentialSet set=Pseudopotential::PseudopotentialSet::Get(*o.pp).With(o.species);
        if (set.Functional()!=kAtomPseudoAtomFunctional)
            policy::Refuse("AtomPseudopotential", "pp \""+*o.pp+"\" ("+set.Functional()+") for an atom",
                           std::string("the radial pseudo-atom builds the GTH potentials of an ")+kAtomPseudoAtomFunctional+" set only (its GGA "
                           "route is not built yet, GGA stage 1): state an "+kAtomPseudoAtomFunctional+" set; never substituted");
        if (!set.Covers(el))
            policy::Refuse("AtomPseudopotential", "pp \""+*o.pp+"\" for "+el, "the set holds no "+el+": state its q in `species`");
        // THE PSEUDO-ATOM'S MODEL (lane G 2026-12-12).  The radial pseudo-atom builds LDA (Dirac + VWN5), PADE, HF (exact exchange on the
        // pseudized one-electron part), or an atom.xc override: any other model (Xalpha, GGA, Dirac) would not be what ran, so it is refused
        // here, before anything is built.
        const bool ThePseudoAtomRouteBuildsThisModel = o.atom.xc.has_value() || *o.model==Hamiltonian::Model::LDA || *o.model==Hamiltonian::Model::PADE
                                                    || *o.model==Hamiltonian::Model::HF;
        if (!ThePseudoAtomRouteBuildsThisModel)
            policy::Refuse("AtomPseudopotentialModel", "pp \""+*o.pp+"\" for an atom with model "+Hamiltonian::Name(*o.model),
                           "the radial pseudo-atom builds LDA (Dirac + VWN5), PADE or HF only, so "+Hamiltonian::Name(*o.model)+" would not be what ran "
                           "-- To fix this, please state model LDA, PADE or HF, or run the atom all-electron (no pp)");
        s->pp=std::move(set);
    }
    else if (!o.species.empty())
        policy::Refuse("AtomPseudopotential", "species stated for an all-electron atom", "`species` sets a pseudopotential's q: state the `pp` set too");
    for (const auto& [e,q] : o.species)
        if (e!=el) policy::Refuse("AtomPseudopotential", "species "+e+" for a "+el+" atom", "the radial atom holds one element: name only "+el);
    // A pseudo-atom's structure is re-expressed as its VALENCE ion (the molecule's rule, MoleculeSetup's TypedPointBuilder): the core Z - q
    // joins the net charge, so every term that counts electrons off the structure counts the q - charge the SCF carries.
    const int core = s->pp ? s->Z-s->pp->Valence(el) : 0;
    s->Ne=s->Z-core-charge;
    if (s->Ne<=0)
        policy::Refuse("AtomStructure", el+" at charge "+std::to_string(charge)+(s->pp ? " (q"+std::to_string(s->Z-core)+")" : std::string()),
                       "it carries no electrons");
    {
        auto at=std::make_shared<const Atom>(s->Z, double(charge+core), rvec3_t(0,0,0));   // at the origin, whatever the caller's position
        s->structure=at;
        s->meshMaker=std::make_shared<const StructureMeshMaker<Atom>>(at);
    }
    // THE RADIAL-ONLY ALIAS (V-XC-ONE-TERM step 5, controller 2026-11-14: deck backward compatibility).  Before AngularKind::None the atom
    // spelled its radial-only set Lebedev at degree 0, the 1-direction rule: the SAME points (one direction at 4 pi).  On the atom that
    // spelling still reads as it always did, now under its own name, so the admission rule and the reports see what the mesh IS.
    if (o.quadratureMesh->angular==qcMesh::AngularKind::Lebedev && o.quadratureMesh->angularDegree==0) o.quadratureMesh->angular=qcMesh::AngularKind::None;
    if (o.quadratureMesh->angular==qcMesh::AngularKind::None) o.quadratureMesh->angularDegree=0;   // not read by the rule: one value, one mesh ID
    s->quadratureMesh=*o.quadratureMesh;
    // The seed: filled by AtomOptions (kAtomDefaultSeed, the core guess) unless stated, and a stated SAD reads the run's own atom: the GTH
    // pseudo-atom at its Zion (the valence library), else all-electron.
    if (o.seed==ChargeDensity::SeedStrategy::Default) throw std::logic_error("AtomSetup: AtomOptions left the seed unfilled");
    RefuseMatrixFreeSeedUnderDirac(*o.model, o.seed);   // policy DiracSeed: a stated SAD under DHF has no matrix-free bootstrap
    // The pseudo-atom keys the seed library at its set's functional and its valence.
    if (s->pp) s->seedKey=ChargeDensity::SeedKey(s->pp->Functional(), {{s->Z, s->pp->Valence(el)}});

    // THE ACCELERATOR: the options' type, its ONE home for every kind (V-FACADE-PARITY P2; Auto = DIIS, Null refused).  The atom block's json
    // escape hatch is RETIRED (seam (3) of OOD "The common Setup", then OOD "Atom options", 2026-12-03), and its `directmin` alias with it
    // (= accelerator GDM with gdm.engageBelowFD 1e10: GDM stepping from the first iteration).
    // A GGA (stated model, or an atom.xc override): built, but the radial atom route does not sample the gradient yet (GGA stage 1).
    RefuseUnroutedGradient(*o.model, "an atom");
    if (o.atom.xc) RefuseUnroutedGradient(*o.atom.xc, "an atom (atom.xc)");
    s->accelerator=s->AdmitAccelerator(o.accelerator, "qchem::AtomCalculation");   // Auto = DIIS; Null refused; pin 32
    // Policies DensityMixerGSpace and DensityMixer, before anything is built: the run's own resolve (no G space; the accelerator admitted).
    (void)ResolveStageMixer(o.scf, /*gSpace: an atom mixes its density matrix*/false, s->accelerator, AutoMixingRecipe(), "an atom");
    const bool densityFock = s->DensityFock();
    // THE RADIAL BASIS'S DFT FACE (policy AtomBasisDFT, lane B 2026-12-06): a basis family may support the integrals of only some theories,
    // BY DESIGN (user, 2026-12-06: the B-splines are HF-only).  A density run needs the DFT integrals face (the three-centre integrals its
    // fit or sampler reads); on a basis without it the run threw std::bad_cast inside its first Hartree fit.  Asked here, before anything is
    // built, of the capability, so a future partial family is covered the day the factory builds it.
    if (densityFock && !BasisSet::Radial::ProvidesDFTIntegrals(o.atom.type))
        policy::Refuse("AtomBasisDFT", "a density-functional atom on a basis without DFT integrals",
            "this basis (atom.type) provides no DFT integrals face, so the density cannot be fitted or sampled on it -- To fix this, please "
            "state a basis that supports DFT, or HF");
    // POLICY BasisTrim: the list atom.ltrim cuts must keep an exponent for each occupied l (exponentsByL outranks the list, and is not cut).
    if (!o.atom.exponents.empty() && o.atom.exponentsByL.empty()) policy::RequireLtrimLeavesExponents(o.atom.exponents.size(), o.atom.ltrim);
    // The Vxc product space's admission (pin 30), asked HERE, before the basis and the Hamiltonian are built, as the molecule and the cell
    // ask it (Group face step 3b): until then the atom met it only as the Hamiltonian factory's throw, after the work was done.
    if (densityFock) RequireVxcAdmitted(*s->structure, o.vxcFit, s->quadratureMesh, "atom");
    // THE CONFIGURATION (OOD row "The common Setup", seam (1), 2026-12-03): resolved HERE, so a configuration that cannot run is refused by
    // Admit as a value, and the setup carries the spin channels it occupies, as every other kind's does.
    {
        ElectronConfiguration* ec=MakeConfiguration(s.get());
        s->ec.reset(ec);
        std::tie(s->nUp, s->nDown)=SpinChannelsOf(*s->ec, IsDirac(*o.model));
    }
    // The stated knobs (the typed block every kind reads) over the molecular defaults.  The DIIS engage gate is the molecule's rule: a
    // density-functional atom engages DIIS from iteration 0, an HF atom keeps the Z-scaled gate (user ruling 2026-12-15, OOD G4 "Per-kind
    // defaults"; the measurement is at \c DIISEngageGate).  GDM's gate is its own, as on a molecule (lane B's review 2026-12-07): a stated
    // diis.engageBelowFD moves DIIS only.
    const double eMax=DIISEngageGate(acc.diis.engageBelowFD.value_or(0.0), s->Z, densityFock);
    const double gdmGate=DIISEngageGate(0.0, s->Z, /*Z-scaled*/false);
    s->accParams=ResolveAcceleratorParams(acc, MolecularAcceleratorDefaults(eMax, gdmGate));
    ReportEngageGates("atom", s->accParams.diis->EngageBelowFD, s->accParams.gdm->EngageBelowFD, acc, densityFock);
    return s;
}

} // namespace qchem
