// File: src/BasisSet/Gaussian/Lattice/GpwRasterFit.C  A GPW raster fit: the plane-wave fit on a ladder's density grid that CARRIES the ladder.
module;
//! \file
//! \ingroup qcGaussian_BS
//! \brief GridOwnershipDesign S4c step 1: the collocation recipe (the raster ladder) rides on the FIT, not on the orbital block.
//!
//! A GPW orbital block meets the collocation only through calls that already take the fit (\c Repulsion3C(fit), \c Overlap3C(fit), the
//! response transition maps, and -- from step 2 -- the local-PP long range).  So the fit is the natural carrier of the ladder that built its
//! grid: a reference at another raster hands its own fit, and a block reads the ladder from the fit it is handed instead of holding one.
//! The block asks through the data-free face \c CollocationRecipeSource (an abstract-to-abstract cross-cast); a fit without it is refused.
export module qchem.BasisSet.Gaussian.Lattice.GpwRasterFit;
export import qchem.BasisSet.PlaneWave.PlaneWaveFit_IBS;
export import qchem.BasisSet.Gaussian.Lattice.RasterLadder;
export import qchem.BasisSet.Fit_Types;   // FitRecipe_CD / FitRecipe_Vxc (the factories' recipes)
import std.compat;

export namespace qchem::BasisSet::Gaussian
{

//! \brief What a fit tells a GPW orbital block: the raster ladder (the collocation recipe) its grid is the density grid of.
//! CLIENT: a GPW block building a pair projection, an XC feed, a transition ladder or V_loc long against this fit.  A data-free face, so
//! any fit realization can carry a ladder without inheriting a concrete fit class.
class CollocationRecipeSource
{
public:
    virtual ~CollocationRecipeSource() = default;
    //! The ladder whose density grid this fit's grid is.  Never null.
    virtual const std::shared_ptr<const GpwRasterLadder>& Collocation() const [[clang::lifetimebound]] =0;
};

//! \brief A plane-wave fit on a raster ladder's density grid, carrying the ladder (S4c).  Made by the GPW whole set's fit factories.
class GpwRasterFit
    : public PlaneWave::PlaneWaveFit_IBS
    , public virtual CollocationRecipeSource
{
public:
    //! \a role labels the grid's job in the run report ("densityFit" / "vxcFitGrid"), as for \c PlaneWaveFit_IBS.  Throws if the ladder has
    //! no density grid (a densityEcut-0 ladder: the vet trim, the A1 block): such a recipe has no raster to fit on.
    GpwRasterFit(std::shared_ptr<const GpwRasterLadder> ladder, const std::string& role);
    const std::shared_ptr<const GpwRasterLadder>& Collocation() const [[clang::lifetimebound]] override {return itsLadder;}
private:
    std::shared_ptr<const GpwRasterLadder> itsLadder;
};

//! \brief THE GPW density fit over \a ladder (the whole set's \c CreateCDFitBasisSet, and the block's until S4c step 3).  Refuses a stated FFT
//! raster: a GPW fit's raster is its ladder's answer.  \a who names the asking factory in the refusal.
GpwRasterFit* MakeGpwDensityFit(const std::shared_ptr<const GpwRasterLadder>& ladder, const FitRecipe_CD& recipe, const std::string& who);
//! \brief THE GPW Vxc fit over \a ladder: the SAME ball as the density fit (it stores no crystal ops; the run's group star-averages the raster),
//! with the role "vxcFitGrid".  Refuses a stated FFT raster and a raster cover above 1 (a denser Vxc grid is not wired).
GpwRasterFit* MakeGpwVxcFit(const std::shared_ptr<const GpwRasterLadder>& ladder, const FitRecipe_Vxc& recipe, const std::string& who);

} //namespace
