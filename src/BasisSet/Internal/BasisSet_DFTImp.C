// File: src/BasisSet/Internal/BasisSet_DFTImp.C  What every density-functional basis set shares: the choice of the Vxc fit's representation.
//! \file BasisSet/Internal/BasisSet_DFTImp.C
//! \brief What every density-functional basis set shares: the choice of the Vxc fit's representation.
//! \ingroup qcBasisSet
export module qchem.BasisSet.Internal.BasisSet_DFTImp;
import std.compat;
export import qchem.BasisSet;

export namespace qchem::BasisSet
{

//! \brief The common part of a \c BasisSet_DFT (OOD-SOLID V-DFT-BASISSET stage A).  THE ONE SITE THAT CHOOSES A REPRESENTATION of the Vxc fit:
//!   - \c Delta: the delta basis over the caller's quadrature, built here from the set's blocks, the same for every lineage;
//!   - the lineage's own fitted representation (its natural one, and an unresolved \c Auto): \c MakeLineageVxcFit, the family's;
//!   - the representation the lineage has no realization of (a plane-wave fit on a molecule or an atom, an auxiliary fit on a periodic
//!     set) THROWS: an open gap of the Vxc product space (pin 30), named, not substituted.
template <class T> class BasisSet_DFTImp
    : public virtual BasisSet_DFT<T>
    , public virtual tBasisSet<T>      // the delta fit is wired to the set's blocks
{
public:
    virtual FIT_SF_ABS<T>* CreateVxcFitBasisSet(const Structure* cl, VxcFit fit, const FitRecipe_Vxc& recipe) const override;
    virtual BlockedPairProjection<T> Overlap3C    (const std::shared_ptr<const FIT_SF_ABS<T>>& fit) const override;
    virtual BlockedPairProjection<T> Repulsion3C  (const std::shared_ptr<const FIT_CD_ABS<T>>& fit) const override;
    virtual BlockedPairProjection<T> GradOverlap3C(const std::shared_ptr<const FIT_SF_ABS<T>>& fit) const override;
private:
    //! \brief The set whose DENSITY my fits will project, when it is not my own: a band path's basis reads the converged density, which is on the
    //! run's blocks.  Its blocks' tables join mine.  Null (the default): the density is on my blocks.
    virtual const tBasisSet<T>* DensityBasis() const {return nullptr;}
    //! \a insert(tables, block) for each of my blocks, then for each of \c DensityBasis's that is not one of mine.
    template <class Fit, class F> BlockedPairProjection<T> Tables(const std::shared_ptr<const Fit>& fit, F insert) const;
    //! The family's own fitted Vxc basis: a Gaussian or radial auxiliary set on \a recipe.quad, a G-grid ball on \a recipe.raster.
    virtual FIT_SF_ABS<T>* MakeLineageVxcFit(const Structure* cl, const FitRecipe_Vxc& recipe) const=0;
    FIT_SF_ABS<T>* MakeDeltaVxcFit(const FitRecipe_Vxc& recipe) const;
};

//! A fit that is not a Gaussian auxiliary set refuses the recipe's Gaussian part (\c generated, \c fitFile), naming itself (\a who): it never substitutes.
void RefuseGaussianFit(const FitRecipe_CD&  recipe, std::string_view who);
void RefuseGaussianFit(const FitRecipe_Vxc& recipe, std::string_view who);

} //namespace
