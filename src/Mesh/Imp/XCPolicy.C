// File: src/Mesh/Imp/XCPolicy.C  The bodies of qchem.Mesh.XCPolicy (CleanCode D-BODIES-TU-LOCAL: the interface holds declarations only;
// its static helpers -- the Becke ladder tables, AtBeckeDegree, WarnRadialAdequacy, RequireNoRecipeUnderAuto -- stay TU-local here).
module;
#include <cassert>
module qchem.Mesh.XCPolicy;
import std.compat;

//-----------------------------------------------------------------------------------------------
namespace qchem::qcMesh
{

MeshParams BeckeXCParams(int nRadial, double mhlAlpha, int angularDegree)
{
    // The Becke recipe is stated, never read from the environment (D-ENV step 6a): a negative argument means "the default".  The settings
    // are the deck's `xcMesh.*`; the retired QCHEM_BECKE_* variables are ignored (and reported) by qchem::WarnRetiredEnvironment.
    if (nRadial      <0)   nRadial      =40;
    if (mhlAlpha     <0.0) mhlAlpha     =2.0;
    if (angularDegree<0)   angularDegree=29;
    MeshParams mp;
    mp.cellKind=CellKind::RecipeStated(UnitCellKind::Becke);
    mp.radial =RadialKind::MHL;            mp.nRadial =nRadial; mp.mhl_m=2; mp.mhl_alpha=mhlAlpha;
    // Lebedev by DEFAULT at the MEASURED-SAFE degree (R2.15 decision 7, flipped 2026-08-17), GL below it.
    // The degree gate is not caution for its own sake: at LOW degree Lebedev's small special orbits sit ON
    // bond axes (the 5-10x rho-weighted loss at degree 11), and the first sweep with an ungated flip
    // caught it live -- the MnO seed-mirror gate's own degree-11 recipe put Leb-50's <111> orbit straight
    // into neighbour Mn cores (orphan w*rho 0.04 against an eps-tail contract of 1e-8).  Degrees 15-23
    // are UNMEASURED for this hazard, so they stay GL until someone measures them; >=29 is where the
    // Si/NaF/Al equality was established.  A caller wanting the other scheme sets MeshParams::angular afterwards.
    mp.angular = (angularDegree>=29) ? AngularKind::Lebedev : AngularKind::GaussLegendre;
    mp.angularDegree=angularDegree;   // ONE meaning for both schemes: GL takes it directly, Lebedev resolves
                                      // it to the cheapest rule of at least that degree (R2.15).
    // Lebedev rotated off the cubic axes: free, and it reaches only the plain mesh (a site-adapted rule is the site's own, UnitCell.C).
    // MEASURED 2026-11-06 at 40/29 against GL: max|dH| 2-9x and |dE| 1.5-3.4x better on MnO, NaF, TeF6 at equal points (doc/Records/
    // OpenWork_History5.md, "40/29 on an energy run").  The price is exact cubic invariance on a symmetric geometry: at 40/29 the rule
    // and its C4 image differ by 9.6e-6 on NaF, 1.7e-5 on TeF6 per H element, under the rule's own error, and by 2e-7 Ha along a path.
    if (mp.angular==AngularKind::Lebedev) mp.angRot=BeckeLadderCalibration{}.angRot;
    return mp;
}

MeshParams XCAuditReference(MeshParams m, int nRadial, int angularDegree, const BeckeLadderCalibration& cal)
{
    m.cellKind=CellKind::RecipeStated(UnitCellKind::Becke); m.nRadial=nRadial; m.angularDegree=angularDegree;
    m.angular = (angularDegree>=29 && angularDegree<=35) ? AngularKind::Lebedev : AngularKind::GaussLegendre;
    if (m.angRot==0.0) m.angRot=cal.angRot;
    return m;
}

static constexpr int kBeckeDegrees[]={29,35,41,47,53,65,77,89};
static constexpr int kBeckeRadials[] ={40,60,80,100,120,140};

static MeshParams AtBeckeDegree(MeshParams m, int degree, const BeckeLadderCalibration& cal)
{
    m.cellKind=CellKind::RecipeStated(UnitCellKind::Becke);
    m.angularDegree=degree;
    bool tabulated=false;
    for (const auto& r : LebedevMenu()) tabulated=tabulated || r.degree==degree;
    m.angular = tabulated ? AngularKind::Lebedev : AngularKind::GaussLegendre;
    m.angRot=cal.angRot;
    return m;
}

std::optional<MeshParams> BeckeAngularRungAbove(const MeshParams& mp, const BeckeLadderCalibration& cal)
{
    for (int L : kBeckeDegrees)
        if (L>mp.angularDegree) return AtBeckeDegree(mp, L, cal);
    return std::nullopt;
}

std::optional<MeshParams> BeckeRadialRungAbove(const MeshParams& mp)
{
    for (int n : kBeckeRadials)
        if (n>mp.nRadial)
        {
            MeshParams m=mp;
            m.cellKind=CellKind::RecipeStated(UnitCellKind::Becke);
            m.nRadial=n;
            return m;
        }
    return std::nullopt;
}

MeshParams BeckeRungAt(const MeshParams& from, int nRadial, int degree, const BeckeLadderCalibration& cal)
{
    MeshParams m=AtBeckeDegree(from, degree, cal);
    m.nRadial=nRadial;
    return m;
}

MeshParams BeckeEntryRung(const MeshParams& from, double target, const BeckeLadderCalibration& cal)
{
    int L=from.angularDegree;
    for (int d : kBeckeDegrees)
    {
        L=std::max(L, d);
        if (cal.angularError53*std::pow(cal.angularFactor, (d-53)/6.0)<=target) break;
    }
    int nR=from.nRadial;
    for (int n : kBeckeRadials)
    {
        nR=std::max(nR, n);
        if (cal.radialError100*std::pow(cal.radialFactor, (n-100)/20.0)<=cal.radialShare*target) break;
    }
    MeshParams m=AtBeckeDegree(from, L, cal);
    m.nRadial=nR;
    return m;
}

int AngularDirections(AngularKind kind, int degree)
{
    assert(degree>=0);
    if (kind==AngularKind::GaussLegendre)
        return ((degree+1)/2)*(degree+1);   // n_theta * n_phi, exactly as GaussLegendreAngular builds it
    // Lebedev: the cheapest tabulated rule of at least this degree.  Walks the menu directly rather than
    // calling ResolveLebedev, whose job is to ANNOUNCE the rounding -- correct for a real build, wrong for a
    // cost probe on a grid we may not end up building.
    const LebedevRule* best=nullptr;
    for (const auto& r : LebedevMenu())
        if (r.degree>=degree && (!best || r.nDir<best->nDir)) best=&r;
    return best ? best->nDir : LebedevMenu().back().nDir;   // past the menu: price the densest rule we have
}

double RequiredUniformCutoff(const XCMeshSharpness& s, double cutoffFactor)
{
    assert(s.alphaMax>0.0 && "RequiredUniformCutoff: no basis sharpness to size against");
    return cutoffFactor*s.alphaMax + s.alphaPP;
}

double RadialResolutionRatio(const MeshParams& mp, double alphaMax)
{
    assert(alphaMax>0.0 && "RadialResolutionRatio: no basis sharpness to size against");
    if (mp.radial!=RadialKind::MHL) return std::numeric_limits<double>::infinity();  // no claim off-MHL
    const double rPeak=1.0/std::sqrt(2.0*alphaMax);              // peak of r^2 exp(-2 alpha_max r^2)
    const double t=std::pow(rPeak/mp.mhl_alpha, 1.0/mp.mhl_m);   // solve r(x)=rPeak: x/(1-x)=t
    const double x=t/(1.0+t);
    const double drdx=mp.mhl_alpha*mp.mhl_m*std::pow(x,mp.mhl_m-1)/std::pow(1.0-x,mp.mhl_m+1);
    return rPeak/(drdx/mp.nRadial);                              // MHLRadial: x uniform, del=1/nRadial
}

// The V2.7 diagnostic, spoken whenever a Becke mesh is the outcome and the sharpness is known.  One level
// only, and deliberately quiet for every production config (NaF, the tightest, sits at 3.1): the two-level
// version with a metal info-line was considered and rejected -- it would print on every NaF run to warn
// about a metallicity the cost model cannot see.  The metal fact rides in the text instead.
static void WarnRadialAdequacy(const MeshParams& mp, const XCMeshSharpness& s)
{
    const double ratio=RadialResolutionRatio(mp, s.alphaMax);
    if (ratio>=kRadialRatioFloor) return;
    std::cerr<<"[XC grid] WARNING: the Becke RADIAL mesh (nRadial="<<mp.nRadial<<", MHL alpha="<<mp.mhl_alpha
             <<") resolves the sharpest density feature (alpha_max="<<s.alphaMax<<") with only "
             <<ratio<<" nodes per peak radius at the peak -- measurement (V2.6 ladders) puts every rung "
               "below ~"<<kRadialRatioFloor<<" OUTSIDE the XC gate, by up to 50x.  Raise nRadial.  NB the "
               "floor is insulator-fitted: a simple METAL needs ~4.2 (Al, nR=40), so passing this check "
               "is not adequacy evidence for one."<<std::endl;
}

long UniformMeshCost(const XCMeshSharpness& s, double cutoffFactor)
{
    const long n=UniformDivisions(s.cellEdge, RequiredUniformCutoff(s,cutoffFactor));
    return n*n*n;
}

long BeckeMeshCost(const MeshParams& mp, const XCMeshSharpness& s)
{
    assert(s.nAtoms>0 && "BeckeMeshCost: a Becke mesh is one atom-centred grid per atom");
    const long dirs=AngularDirections(mp.angular, mp.angularDegree);
    return long(s.nAtoms)*mp.nRadial*dirs*(s.invariantMesh ? 2 : 1);
}

// The one place the choice is made and narrated.  Both branches print, because the standing pin is that a run
// always says which XC route is in play -- and here it must also say WHY, since the answer now depends on the
// system rather than on a fixed default.
MeshParams ResolveXCMesh(const MeshParams& mp, const XCMeshSharpness& s, bool allowBecke)
{
    if (allowBecke) return ResolveXCMesh(mp,s);
    // CP2K PARITY: the atom-centred mesh is off the table, so resolve to the uniform grid AT THE CUTOFF THIS
    // SYSTEM NEEDS -- the same sizing the Auto branch applies, never the caller's (or nUniform's) guess.
    MeshParams u=mp;
    u.cellKind=UnitCellKind::Uniform;
    u.eCut    = s.Known() ? RequiredUniformCutoff(s) : mp.eCut;
    std::cout<<"[XC grid choice] BECKE VETOED by run policy (policy.beckeXC / policy.cp2kCompat) -> UNIFORM (eCut="
             <<u.eCut<<" Ha)"<<std::endl;
    return u;
}

MeshParams XCMeshDefault()
{
    MeshParams mp=BeckeXCParams();
    mp.cellKind=UnitCellKind::Auto;
    return mp;
}

// AUTO PICKS THE KIND, NOT THE RECIPE (OpenWork §3 "xcMesh knobs are DROPPED SILENTLY when cellKind is Auto", 2026-10-26).  Auto
// resolves to a CALIBRATED recipe (BeckeXCParams, or a uniform mesh sized to the system), so a grid field the caller set beside Auto
// used to be discarded -- a β-MnO₂ mesh-convergence run came back bit-identical.  The recipe fields' defaults (MeshParams{}) are not
// the Becke recipe's, so "honour what was set" cannot tell a stated field from a default: a set field THROWS instead, naming it.
// "Not set" = equal to the facade default (XCMeshDefault) OR to the bare struct default: records written before 2026-11-01 carry the
// struct values under Auto (ToJson writes every field), and library callers default-construct one -- neither ever stated a recipe.
static void RequireNoRecipeUnderAuto(const MeshParams& mp)
{
    if (mp.cellKind!=UnitCellKind::Auto) return;
    const MeshParams d, f=XCMeshDefault();
    std::string set;
    auto note=[&set](bool differs, const char* name){ if (differs) set+=(set.empty()?"":", ")+std::string(name); };
    note(mp.radial!=d.radial && mp.radial!=f.radial,"radial");           note(mp.nRadial!=d.nRadial && mp.nRadial!=f.nRadial,"nRadial");
    note(mp.mhl_m!=d.mhl_m && mp.mhl_m!=f.mhl_m,"mhlM");               note(mp.mhl_alpha!=d.mhl_alpha && mp.mhl_alpha!=f.mhl_alpha,"mhlAlpha");
    note(mp.logStart!=d.logStart && mp.logStart!=f.logStart,"logStart");     note(mp.logStop!=d.logStop && mp.logStop!=f.logStop,"logStop");
    note(mp.de2_alpha!=d.de2_alpha && mp.de2_alpha!=f.de2_alpha,"de2Alpha");   note(mp.de2_rMin!=d.de2_rMin && mp.de2_rMin!=f.de2_rMin,"de2RMin");
    note(mp.de2_rMax!=d.de2_rMax && mp.de2_rMax!=f.de2_rMax,"de2RMax");
    note(mp.angular!=d.angular && mp.angular!=f.angular,"angular");        note(mp.angularDegree!=d.angularDegree && mp.angularDegree!=f.angularDegree,"angularDegree");
    note(mp.angRot!=d.angRot && mp.angRot!=f.angRot,"angRot");           note(mp.beckeOrder!=d.beckeOrder && mp.beckeOrder!=f.beckeOrder,"beckeOrder");
    note(mp.nUniform!=d.nUniform && mp.nUniform!=f.nUniform,"nUniform");     note(mp.eCut!=d.eCut && mp.eCut!=f.eCut,"eCut");
    note(mp.beckeEps!=d.beckeEps && mp.beckeEps!=f.beckeEps,"beckeEps");
    if (!set.empty())
        throw std::invalid_argument("xcMesh: cellKind Auto picks the grid KIND and its calibrated recipe, so the grid field(s) set here ("
                                    +set+") would be IGNORED.  State cellKind Becke or Uniform to set a recipe.");
}

MeshParams ResolveXCMesh(const MeshParams& mp, const XCMeshSharpness& s)
{
    RequireNoRecipeUnderAuto(mp);
    if (!s.Known()) return ResolveXCMesh(mp);   // caller could not state the sharpness -> the safe grid

    const MeshParams becke  =BeckeXCParams();
    const long       cBecke =BeckeMeshCost(becke,s);
    const long       cUnif  =UniformMeshCost(s);
    const double     eReq   =RequiredUniformCutoff(s);
    const bool       uniformWins = double(cUnif)*kUniformMargin <= double(cBecke);

    if (mp.cellKind==UnitCellKind::Auto)
    {
        // ALWAYS announce the comparison: this line is the calibration instrument (see the interface warning).
        std::cout<<"[XC grid choice] Auto: uniform "<<cUnif<<" pts (eCut="<<eReq<<" Ha) vs Becke "<<cBecke
                 <<" pts  [alpha_max="<<s.alphaMax<<", alpha_pp="<<s.alphaPP
                 <<(s.invariantMesh?", invariant mesh":", plain mesh")<<"]  => selector would pick "
                 <<(uniformWins?"UNIFORM":"BECKE")<<std::endl;
        // ARMED 2026-08-08 (V2.4).  Opt-OUT now, not opt-in: the two systems the selector routes to uniform
        // were measured by converged-run A/B (GPW_SCF.DISABLED_GridRouteAB_*) and uniform at its own cutoff
        // matched the fine reference at least as well as the PRODUCTION Becke mesh, for 4-15x fewer points.
        // To get the unconditional Becke, state it: xcMesh.cellKind=CellKind::RecipeStated(UnitCellKind::Becke) (the old env valve
        // GPW_XCGRID_NOSELECT was a second, silent way to say the same thing -- removed, D-ENV).
        if (!uniformWins)
        {
            std::cout<<"[XC grid choice] Auto -> BECKE"<<std::endl;
            WarnRadialAdequacy(becke, s);   // V2.7: the chosen Becke mesh must also be radially adequate
            return becke;
        }
        // SIZE the uniform mesh from the basis.  Handing back a bare cellKind would leave nUniform's
        // basis-blind default of 20 in charge, which is the under-resolution this selector exists to prevent.
        MeshParams u=mp;
        u.cellKind=UnitCellKind::Uniform;
        u.eCut    =eReq;
        std::cout<<"[XC grid choice] Auto -> UNIFORM (eCut="
                 <<eReq<<" Ha)"<<std::endl;
        return u;
    }

    // EXPLICIT: honoured either way.  The two mistakes are not symmetric, so neither are the two messages --
    // Becke is never WRONG, only sometimes wasteful, while an under-resolved uniform grid is wrong.
    if (mp.cellKind==UnitCellKind::Uniform)
    {
        // Is the mesh the caller actually specified fine enough?  This is the question `nUniform` cannot
        // answer on its own, which is what UniformCutoff is for.
        const double eHave = mp.eCut>0.0 ? mp.eCut : UniformCutoff(s.cellEdge, mp.nUniform);
        if (eHave < eReq)
            std::cerr<<"[XC grid] WARNING: the requested UNIFORM XC mesh resolves eCut="<<eHave
                     <<" Ha but this system needs "<<eReq<<" Ha (alpha_max="<<s.alphaMax
                     <<", alpha_pp="<<s.alphaPP<<"): rho is under-resolved on it -- charge leaks off-grid and "
                       "the XC energy is quadratured on an aliased density.  Raise eCut/nUniform (the remedy "
                       "that is always right), or switch to UnitCellKind::Becke (estimated "<<cBecke
                     <<" pts) IF the system suits it -- see the degenerate-density caveat on the sibling "
                       "warning."<<std::endl;
        if (cBecke < cUnif)
            std::cerr<<"[XC grid] WARNING: UNIFORM was requested but is the DEARER choice here -- resolving "
                       "this system on it WOULD NEED "<<cUnif<<" pts against Becke's "<<cBecke
                     <<", and a uniform grid is also the weaker quadrature for the pointwise-nonlinear "
                       "v_xc(rho).  Becke is usually the better trade here -- but check it suits the system "
                       "first (a freely-rotating DEGENERATE density gets orientation-dependent error on "
                       "Becke's fixed-axis angular grid)."<<std::endl;
        return mp;
    }
    assert(mp.cellKind==UnitCellKind::Becke);
    if (double(cUnif)*kUniformMargin <= double(cBecke))
        std::cout<<"[XC grid] note: BECKE was requested ("<<cBecke<<" pts) where a uniform mesh would cost "
                 <<cUnif<<" -- honoured, and never wrong, just denser than this smooth system needs."<<std::endl;
    WarnRadialAdequacy(mp, s);              // V2.7: an explicit Becke mesh gets the radial check too
    return mp;
}

MeshParams ResolveXCMesh(const MeshParams& mp)
{
    RequireNoRecipeUnderAuto(mp);
    if (mp.cellKind!=UnitCellKind::Auto) return mp;
    return BeckeXCParams();   // the calibrated default recipe (nR=40, alpha=2, GL degree 29; GPW_BECKE_* sweepable)
}

} //namespace qchem::qcMesh
