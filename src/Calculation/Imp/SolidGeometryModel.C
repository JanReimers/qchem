// File: Calculation/Imp/SolidGeometryModel.C  The solid's model (V-PES-ISP step 2a): SolidSession's geometry half, moved unchanged.
module qchem.SolidGeometryModel;
import std.compat;
import qchem.Lattice_3D;
import qchem.Structure;
import qchem.BasisSet;
import qchem.BasisSet.Lattice.BasisSet;   // VetStageTrim / VetTrimResult (the re-vet at R), LMultipletTrim
import qchem.Structure.MeshFactory;       // MakeMeshMaker (the re-vet's mesh maker at the point's cell)
import qchem.Symmetry.SymOp;              // SymOp: KeptOps' answer (the imposed group's check)
import qchem.Reporting;                   // report::Scope (the re-vet files its verdict one level in)
import qchem.Blaze;                       // blazem::eigen (the largest principal stretch)

namespace qchem
{

//------------------------------------------------------------------------------------------------------------------------------------
// THE CELL-FOLLOWING RULE (the cell half, doc/Records/CellHalf_Design.md §3 and §4 step 2; ruled 2026-11-10).  A free function of the
// setup and the asked geometry; V-PES-ISP step 2a moved it, unchanged, from SolidSession into the solid's model.
//
// THE FROZEN RULE: a strained point decides no size of its own.  The setup's reference cell carries its SIZING BOX ((1+s) A_ref, set
// by SolidSetup's strain-allowance policy), the point's cell is built at the asked A with that same sizing box, and every library that
// sizes a discrete set (BuildGs, a raster's Nyquist count, a uniform mesh) decides it on the sizing box -- so every point keeps the
// reference's index sets and grid counts, and E(A) is smooth.  The allowance is what makes that sound: within it no G set is short of
// its cutoff at the actual cell (|B' m| <= σ_max |B m|, σ_max the largest principal stretch of F = A A_ref⁻¹) and no raster short
// of its demand (|a'_i| <= σ_max |a_i|).  Beyond it the point is REFUSED (CellChange): re-resolving at the new cell is the NEXT run's
// business (pin 31 catch 2), and silently re-sizing would make the surface jump.
namespace
{
struct FollowedCell
{
    UnitCell cell;
    bool     cellMoved=false;
};

//! The largest principal stretch of F: √ of the largest eigenvalue of FᵀF.
double LargestStretch(const rmat3d_t& F)
{
    const rmat3d_t C=Transpose(F)*F;
    rhmat_t M(3);
    for (size_t i=0;i<3;++i) for (size_t j=i;j<3;++j) M(i,j)=C(i+1,j+1);
    rvec_t w; rmat_t U;
    blazem::eigen(M, w, U);
    double l=0.0; for (size_t i=0;i<3;++i) l=std::max(l, w[i]);
    return std::sqrt(l);
}

Outcome<FollowedCell, PESFailure> FollowCell(const SolidSetup& S, const rmat3d_t& A, const std::vector<rvec3_t>& R)
{
    using O=Outcome<FollowedCell, PESFailure>;
    using Why=PESFailure::Why;
    const UnitCell& ref=S.lattice.GetUnitCell();
    const rmat3d_t& Aref=ref.GetCellMatrix();
    double dA=0.0, scale=0.0;
    for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) { dA=std::max(dA, std::fabs(A(i,j)-Aref(i,j))); scale=std::max(scale, std::fabs(Aref(i,j))); }
    if (!(dA>1e-12*scale))
    {
        FollowedCell f{ref, false};
        f.cell.MoveSites(R);
        return O::Ok(std::move(f));
    }
    const double s=S.opts.solid.cellStrainAllowance;
    if (s==0.0)
        return O::Fail({Why::CellChange, "the cell moved (max |dA| = "+std::to_string(dA)+" bohr) and the setup states no strain allowance: its "
                        "sizes were decided for ONE cell -- resolve it with RunOptions::cellStrainAllowance > 0 to let a geometry "
                        "run follow the cell (the frozen rule), or resolve a new setup at that cell"});
    const double stretch=LargestStretch(A*Invert(Aref));
    if (stretch>1.0+s)
        return O::Fail({Why::CellChange, "the cell's largest principal stretch from the reference is "+std::to_string(stretch)+", beyond the "
                        "setup's strain allowance 1+"+std::to_string(s)+": its frozen G sets and rasters would fall short of their cutoffs "
                        "-- resolve a new setup at a cell nearer this one (or with a larger allowance)"});
    FollowedCell f{UnitCell(A), true};
    f.cell.SetSizingCell(ref.SizingGeometry().GetCellMatrix());   // the frozen rule: the REFERENCE's sizing box, never this cell's
    size_t a=0;
    for (Site site : ref.Sites()) { site.R=R[a++]; f.cell.Insert(site); }   // every site's decoration rides (spinFlip, netCharge)
    return O::Ok(std::move(f));
}
}


SolidGeometryModel::SolidGeometryModel(std::shared_ptr<const SolidSetup> setup, bool lowdinCarry)
    : itsSetup(std::move(setup)), itsLowdinCarry(lowdinCarry)
{
    if (!itsSetup) throw std::invalid_argument("SolidGeometryModel: no setup");
    // A SESSION'S POINTS ARE GEOMETRY CLIENTS (they consume H): their image-tail screen and pair routing are the matrix-element calibrations (policies ImageTailScreen, PairRoutingEps), bound HERE
    // so every point's basis, made from this setup's frozen recipe (or the reference basis itself), carries it.  MakePoint's
    // GeometryClientSetup then finds it already re-bound.
    if (auto h=itsSetup->ForClient(BasisSet::Gaussian::ClientConsumes::MatrixElements)) itsSetup=std::move(h);
    if (!itsSetup->imposed && !itsSetup->planeWave && itsSetup->opts.solid.quadratureMeshSymmetric.value())
        throw std::invalid_argument("SolidSession: a FREE setup with meshSymmetric=true builds its XC mesh invariant under the group "
                                    "detected at EACH geometry, so the mesh switches as the atoms move and the surface jumps -- resolve "
                                    "the setup with RunOptions::Solid::quadratureMeshSymmetric=false (deck solid.meshSymmetric false) (the plain atom-centred mesh)");
}

PESGeometry SolidGeometryModel::Reference() const
{
    PESGeometry g;
    g.cell=itsSetup->lattice.GetUnitCell().GetCellMatrix();
    itsSetup->structure->ForEachSite([&](int Z, const rvec3_t& r, bool){ g.R.push_back(r); g.Z.push_back(Z); });
    return g;
}

bool SolidGeometryModel::FollowsCell() const {return itsSetup->opts.solid.cellStrainAllowance>0.0;}

void SolidGeometryModel::CheckGeometry(const std::optional<rmat3d_t>& cell, const std::vector<rvec3_t>& R) const
{
    const size_t nAtoms=itsSetup->lattice.GetUnitCell().GetNumAtoms();
    if (R.size()!=nAtoms)
        throw std::invalid_argument("SolidSession::ConvergeAt: "+std::to_string(R.size())+" positions for "+std::to_string(nAtoms)+" atoms");
    if (!cell)
        throw std::invalid_argument("SolidSession::ConvergeAt: a solid's geometry has a cell -- pass Reference().cell for a fixed-cell step");
}

void SolidGeometryModel::AdoptSizing(std::shared_ptr<const SolidSetup> sized)
{
    if (!itsSetup->rastersResolved) itsSetup=std::move(sized);
}

Outcome<SolidGeometryPoint, PESFailure> SolidGeometryModel::At(const std::optional<rmat3d_t>& cell, const std::vector<rvec3_t>& R) const
{
    using O=Outcome<SolidGeometryPoint, PESFailure>;
    using Why=PESFailure::Why;
    CheckGeometry(cell, R);
    const SolidSetup& S=*itsSetup;
    const UnitCell&   ref=S.lattice.GetUnitCell();
    const size_t      nAtoms=ref.GetNumAtoms();
    // THE POINT'S CELL, under the setup's frozen rule (FollowCell): the reference's, or a strained one within the allowance.
    auto followed=FollowCell(S, *cell, R);
    if (!followed) return O::Fail(followed.Error());
    const bool cellMoved=followed->cellMoved;
    const UnitCell& cellR=followed->cell;
    double moved=0.0;
    for (size_t a=0;a<nAtoms;a++) moved=std::max(moved, norm(R[a]-ref.Sites()[a].R));
    const Lattice_3D latR=S.lattice.WithCell(cellR);

    // THE IMPOSED GROUP must survive (Q4): a geometry that lowers it is a NEW setup, the user's choice -- never a silent re-fold.  A
    // THROW, not an Outcome: every driver that moves atoms off the group runs a lower-group setup, so this is a wiring defect.
    if (S.imposed && (moved>0.0 || cellMoved))
    {
        if (const size_t now=S.KeptOps(latR).size(), was=S.KeptOps(S.lattice).size(); now<was)
            throw std::invalid_argument("SolidSession::ConvergeAt: these positions keep "+std::to_string(now)+" of the imposed group's "+std::to_string(was)
                                        +" operations -- step through a map that keeps the group (WyckoffMap, CellWyckoffMap), or resolve a new setup with the lower group");
    }

    SolidGeometryPoint point{.cell=cellR, .lattice=latR, .structure=latR.GetStructure(), .mol=nullptr, .moved=(moved>0.0 || cellMoved)};
    if (moved==0.0 && !cellMoved) point.mol=S.mol;   // the reference itself: the setup's own basis, bit for bit
    else if (S.planeWave)    point.mol=S.mol;   // a plane-wave basis does not follow the atoms or the cell (the Gaussian one is unread)
    else if (!S.recipe)
        throw std::invalid_argument("SolidSession: the atoms moved, but the setup was resolved from a PRE-BUILT basis that cannot follow "
                                    "them -- resolve it from a GaussianBasisRecipe");
    else
    {
        // THE FROZEN RECIPE at R -- and the conditioning window it was trimmed in (Q3).  The vet loop, asked about this geometry
        // with the frozen trim as its base, must find NOTHING more to drop at the run's orthoTol; if it does, the point is refused
        // rather than silently run on a different basis (re-trimming per step would make the surface discontinuous).
        const GaussianBasisRecipe& recipe=*S.recipe;
        if (S.opts.orthoTol>0.0)
        {
            auto make=[&](const BasisSet::Gaussian::LMultipletTrim& t)
            {
                GaussianBasisRecipe r=recipe;
                r.trim.removed.insert(r.trim.removed.end(), t.removed.begin(), t.removed.end());
                return r.Make(*point.structure, latR.GetUnitCell(), *S.pp);
            };
            BasisSet::Lattice::VetTrimResult vet;
            {
                qchem::report::Scope here("basisTrim");   // the re-vet files its verdict one level in (as SolidSetup's first vet)
                vet=BasisSet::Lattice::VetStageTrim(latR, MakeMeshMaker(latR.GetUnitCell()), make, {.images=S.opts.solid.images, .kShift=S.opts.solid.kShift, .tol=recipe.tolerances}, S.opts.orthoTol);   // the tolerances make() binds
            }
            if (!vet.trim.empty())
            {
                std::ostringstream os; vet.trim.Write(os);
                return O::Fail({Why::BasisConditioning, "at these positions the frozen basis is near-dependent at orthoTol "
                                +std::to_string(S.opts.orthoTol)+": the ortho step would drop "+os.str()+" -- the basis left the window "
                                "its trim was decided in (resolve a new setup at a geometry nearer this one)"});
            }
            point.mol=std::move(vet.mol);
        }
        else point.mol=recipe.Make(*point.structure, latR.GetUnitCell(), *S.pp);
    }
    return O::Ok(std::move(point));
}

} //namespace qchem
