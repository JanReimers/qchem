// File: Calculation/Imp/XCRoutePolicy.C  The point-count XC mesh selector and selector A's switch rule (the derivations are at the
// declarations).
module qchem.XCRoutePolicy;
import std.compat;
import qchem.Policy;   // policy::Report: each row files where the selector fired (the setup's cursor)

namespace qchem::policy
{

namespace
{
std::string Num(double v) {std::ostringstream os; os<<std::defaultfloat<<std::setprecision(6)<<v; return os.str();}

//! A Becke mesh the run will take, checked radially (V2.7): warn and run below the measured floor.  NOT a selector -- the floor is
//! insulator-fitted (a simple METAL needs ~4.2: Al, nR=40), so the row carries that caveat rather than refusing.
void ReportRadialAdequacy(const qcMesh::MeshParams& mp, const qcMesh::QuadratureMeshSharpness& s)
{
    const double ratio=qcMesh::RadialResolutionRatio(mp, s.alphaMax);
    if (ratio>=qcMesh::kRadialRatioFloor) return;
    Report("SolidQuadratureMeshRadial", "the Becke radial mesh (nRadial "+std::to_string(mp.nRadial)+", MHL alpha "+Num(mp.mhl_alpha)+") runs as stated",
           Verdict::Warn, "it resolves the sharpest density feature (alpha_max "+Num(s.alphaMax)+") with only "+Num(ratio)+" nodes per peak "
           "radius at the peak; the V2.6 ladders put every rung below ~"+Num(qcMesh::kRadialRatioFloor)+" OUTSIDE the XC gate, by up to 50x: "
           "raise nRadial.  The floor is insulator-fitted: a simple METAL needs ~4.2 (Al, nR=40), so passing it is no adequacy evidence for one");
}
} // namespace

std::string UniformXCRouteName(bool planeWaveFit, double eCut)
{
    return planeWaveFit ? std::string("the uniform XC route: v_xc on the density's own L0 raster (no XC mesh is built)")
                        : "the uniform XC mesh (eCut "+Num(eCut)+" Ha)";
}

qcMesh::MeshParams ResolveQuadratureMesh(const qcMesh::MeshParams& mp, const qcMesh::QuadratureMeshSharpness& s, bool allowBecke, bool planeWaveFit)
{
    using qcMesh::UnitCellKind; using qcMesh::MeshParams;
    if (!allowBecke)   // checked before the Auto-recipe rule, as the library selector did: the veto sizes its own mesh
    {
        // CP2K PARITY: the atom-centred mesh is off the table, so the uniform grid AT THE CUTOFF THIS SYSTEM NEEDS -- the same sizing the
        // Auto branch applies, never the caller's (or nUniform's) guess.
        MeshParams u=mp;
        u.cellKind=UnitCellKind::Uniform;
        u.eCut    = s.Known() ? qcMesh::RequiredUniformCutoff(s) : mp.eCut;
        Report("SolidQuadratureMeshVetoed", UniformXCRouteName(planeWaveFit, u.eCut), Verdict::Choose,
               planeWaveFit ? "the Becke mesh is vetoed by the run policy (policy.beckeXC / policy.cp2kCompat / policy.qeCompat): the plane-wave Vxc fit samples "
                              "rho[D] at the density raster's own points, as CP2K's XC grid does"
                            : "the Becke mesh is vetoed by the run policy (policy.beckeXC / policy.cp2kCompat / policy.qeCompat): the uniform mesh is sized from the basis");
        return u;
    }
    RefuseRecipeUnderAuto(mp);
    if (!s.Known()) return mp.cellKind==UnitCellKind::Auto ? qcMesh::BeckeXCParams(mp.partition) : mp;   // no sharpness: the safe grid, or what was stated

    const MeshParams becke =qcMesh::BeckeXCParams(mp.partition);
    const long       cBecke=qcMesh::BeckeMeshCost(becke, s);
    const long       cUnif =qcMesh::UniformMeshCost(s);
    const double     eReq  =qcMesh::RequiredUniformCutoff(s);
    const bool       uniformWins = double(cUnif)*kUniformMargin <= double(cBecke);
    const std::string counts="uniform "+std::to_string(cUnif)+" points (eCut "+Num(eReq)+" Ha) vs Becke "+std::to_string(cBecke)
                            +" (alpha_max "+Num(s.alphaMax)+", alpha_pp "+Num(s.alphaPP)+(s.invariantMesh ? ", invariant mesh)" : ", plain mesh)");

    if (mp.cellKind==UnitCellKind::Auto)   // the verdict's row is the setup's SolidXCRoute, which names these counts
    {
        if (!uniformWins) { ReportRadialAdequacy(becke, s); return becke; }
        MeshParams u=mp;
        u.cellKind=UnitCellKind::Uniform;
        u.eCut    =eReq;   // SIZED: a bare cellKind would leave nUniform's basis-blind default of 20 in charge
        return u;
    }
    // STATED: honoured either way.  The two mistakes are not symmetric, so neither are the rows: Becke is never WRONG, only sometimes
    // wasteful, while an under-resolved uniform grid is wrong.
    if (mp.cellKind==UnitCellKind::Uniform)
    {
        const double eHave = mp.eCut>0.0 ? mp.eCut : qcMesh::UniformCutoff(s.cellEdge, mp.nUniform);
        if (eHave < eReq)
            Report("SolidQuadratureMeshUniformCoarse", "the stated uniform XC mesh (eCut "+Num(eHave)+" Ha) runs as stated", Verdict::Warn,
                   "this system needs eCut "+Num(eReq)+" Ha (alpha_max "+Num(s.alphaMax)+", alpha_pp "+Num(s.alphaPP)+"): rho is under-resolved "
                   "on it, charge leaks off-grid and the XC energy is quadratured on an aliased density.  Raise eCut / nUniform (always right), "
                   "or state the Becke mesh (about "+std::to_string(cBecke)+" points) if the system suits it: a freely rotating DEGENERATE "
                   "density gets orientation-dependent error on Becke's fixed-axis angular grid");
        if (cBecke < cUnif)
            Report("SolidQuadratureMeshUniformDearer", "the stated uniform XC mesh runs as stated", Verdict::Warn,
                   "it is the DEARER choice here ("+counts+"), and a uniform grid is the weaker quadrature for the pointwise-nonlinear v_xc(rho); "
                   "Becke is usually the better trade, if it suits the system (the degenerate-density caveat)");
        return mp;
    }
    if (mp.cellKind!=UnitCellKind::Becke) throw std::logic_error("policy::ResolveQuadratureMesh: a stated XC mesh kind is Uniform or Becke");
    if (uniformWins)
        Report("SolidQuadratureMeshBeckeDenser", "the stated Becke XC mesh runs as stated", Verdict::Warn,
               "a uniform mesh would do here ("+counts+"): honoured, and never wrong, just denser than this smooth system needs");
    ReportRadialAdequacy(mp, s);
    return mp;
}

UniformXCJudgement JudgeUniformXC(bool over, bool demandStalled, bool pilotEnds, double delivered, double target)
{
    if (!over) return {};
    auto sci=[](double v){std::ostringstream os; os<<std::scientific<<std::setprecision(3)<<v; return os.str();};
    const std::string reading="the uniform XC term delivers "+sci(delivered)+" Ha against the target "+sci(target)+" Ha";
    if (demandStalled) return {UniformXCVerdict::Stalled,  reading+" and raising L0, the uniform XC demand's one knob, did not reduce it"};
    if (pilotEnds)     return {UniformXCVerdict::EndsOver, reading+" and the pilot would end here NOT SETTLED on the uniform route"};
    return {};
}

void RefuseRecipeUnderAuto(const qcMesh::MeshParams& mp)
{
    const std::string set=qcMesh::RecipeFieldsSetUnderAuto(mp);
    if (set.empty()) return;
    Refuse("MeshRecipeUnderAuto", "mesh: the grid field(s) "+set+" stated beside cellKind Auto",
           "Auto picks the grid KIND and its calibrated recipe, so they would be IGNORED -- To fix this, please state cellKind Becke or "
           "Uniform to set a recipe, or drop the field(s)");
}

} // namespace qchem::policy
