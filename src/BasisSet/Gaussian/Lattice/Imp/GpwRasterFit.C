// File: src/BasisSet/Gaussian/Lattice/Imp/GpwRasterFit.C  A GPW raster fit carrying its ladder (GridOwnershipDesign S4c step 1).
module qchem.BasisSet.Gaussian.Lattice.GpwRasterFit;
import qchem.BasisSet;            // BasisCache
import qchem.Symmetry.Factory;    // BlochFactory (a fit carries the Γ irrep: the raster is cell-periodic)
import qchem.Mesh.RasterGrid;     // qcMesh::RasterRecipe (the refusals read it)

namespace qchem::BasisSet::Gaussian
{
namespace
{
const PlaneWave::PW_Grid_Evaluator& RequireDensityGrid(const std::shared_ptr<const GpwRasterLadder>& ladder)
{
    if (!ladder) throw std::invalid_argument("GpwRasterFit: no raster ladder");
    if (!ladder->DensityGrid())
        throw std::invalid_argument("GpwRasterFit: the raster ladder has no density grid (densityEcut 0: a density-less basis makes no raster fit)");
    return *ladder->DensityGrid();
}
// A STATED FFT raster (S4a, FitRecipe_*::raster.statedFFT) is refused: a GPW fit's raster is its LADDER's answer, sized from the accuracy
// target or the stated densityEcut, so a stated division count has nothing to state.  A refusal, never ignored.
void RefuseStatedRaster(const qcMesh::RasterRecipe& raster, const std::string& who)
{
    if (raster.statedFFT)
        throw std::invalid_argument(who+": a stated FFT raster ("+std::to_string(raster.statedFFT->x)+"x"
                                    +std::to_string(raster.statedFFT->y)+"x"+std::to_string(raster.statedFFT->z)+") is plane-wave only: a GPW "
                                    "fit's raster is its ladder's.  To fix: leave basis.fftGrid unstated on a Gaussian basis, and state "
                                    "solid.densityEcut to size the GPW density raster");
}
} //anon

GpwRasterFit::GpwRasterFit(std::shared_ptr<const GpwRasterLadder> ladder, const std::string& role)
    : PlaneWave::PlaneWaveFit_IBS(std::make_shared<BasisCache>(),   // a fit basis gets its OWN cache from its factory (S3a)
                                  RequireDensityGrid(ladder), Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0)), role)
    , itsLadder(std::move(ladder))
{}

GpwRasterFit* MakeGpwDensityFit(const std::shared_ptr<const GpwRasterLadder>& ladder, const FitRecipe_CD& recipe, const std::string& who)
{
    RefuseStatedRaster(recipe.raster, who);
    // {G}_rho = the ladder's density grid (cutoffFactor*alpha_max, resolving the density product); no relCutoff on the CD grid.
    return new GpwRasterFit(ladder, "densityFit");
}
GpwRasterFit* MakeGpwVxcFit(const std::shared_ptr<const GpwRasterLadder>& ladder, const FitRecipe_Vxc& recipe, const std::string& who)
{
    // {G}_vxc = relCutoff * {G}_rho.  INTERNAL invariant, not a user choice (checked 2026-11-22): no functional returns GridCutoffFactor() > 1
    // (the GGAs answer 1 too, and the raster GGA runs on this same density raster, as CP2K does without xc_smooth).  A functional that
    // raises it must wire the denser grid here first.  A REFUSAL, not an assert (GridOwnershipDesign S1, 2026-12-21): the factor arrives in
    // the caller's recipe, and an assert is dead in Release.
    RefuseStatedRaster(recipe.raster, who);
    if (recipe.raster.cover>1.0)
        throw std::invalid_argument(who+": a GPW Vxc fit is the density ball, and a raster cover of "
                                    +std::to_string(recipe.raster.cover)+" (a denser Vxc grid, relCutoff > 1) is not wired; state 1");
    // ROLE = "vxcFitGrid", NOT "xcQuadrature" (2026-08-20): whether this grid is the run's XC QUADRATURE is the Hamiltonian's route
    // decision, which a basis factory cannot see; the route owns that report key.
    return new GpwRasterFit(ladder, "vxcFitGrid");
}

} //namespace
