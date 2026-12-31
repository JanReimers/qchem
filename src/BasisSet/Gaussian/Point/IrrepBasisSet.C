// File: BasisSet/Gaussian/Point/IrrepBasisSet.C  What every molecular block of Gaussian functions has in common.
//! \file BasisSet/Gaussian/Point/IrrepBasisSet.C
//! \brief What every molecular block of Gaussian functions has in common: the integral faces, answered by the block's engine.
//! \ingroup qcGaussian_BS
//
// Each class below answers one face of an orbital block through the integral handles it was given (qchem.BasisSet.Gaussian.IntegralEngine), with the block's
// functions.  Nothing here knows which engine that is, or whether the functions are Cartesian or spherical.
//  - The kinetic matrix is <p^2>=<-nabla^2>: no 1/2, which is the Hamiltonian's, and no centrifugal part.
//  - A derivative the engine cannot give is refused by the Can... question and by the Outcome of the method.
export module qchem.BasisSet.Gaussian.Point.IBS;
import std.compat;
import qchem.BasisSet.Orbital_1E_IBS;
import qchem.BasisSet.Orbital_DFT_IBS;
export import qchem.BasisSet.Orbital_PP_IBS;            // the species-field service the PP mixin answers
import qchem.BasisSet.Internal.Orbital_ERI4_IBS;
import qchem.BasisSet.Internal.CachedIntegrals;   // the Cached* mixins the family lists beside its Make* (D-BASISCACHE-FANIN)
import qchem.BasisSet.Internal.ERI4;
import qchem.BasisSet.Gaussian.Internal.UniqueQuartets;
export import qchem.BasisSet.Gaussian.IntegralEngine;   // the integral handles
export import qchem.BasisSet.AoLMultipletSource;              // the GetAoLMultiplets face (+ Symmetry::Molecule::AoLMultiplet)
export import qchem.BasisSet.FunctionLabels;             // AoLMultipletLabels: the blocks' function labels, from their LMultiplets
export import qchem.BasisSet.BareCoulombSource;          // the BareCoulomb face (+ ERI4Block) -- ACBN0 (+U increment 3)
import qchem.Structure;
import qchem.Symmetry.Representation;               // DenseRepresentation (AoLMultipletRepresentation, S3)
import qchem.Symmetry.Molecule.OperationRep;         // BuildOperationRep (the Cartesian SymOp overload)
import qchem.Types;

export namespace qchem::BasisSet::Gaussian
{

// --- The molecular orbital 1E IBS interface -------------------------------------------------------
// The non-templated interface that ADDS molecule-specific operations to the generic Real_OIBS
// (::qchem::BasisSet::Orbital_1E_IBS<double>) -- currently just GetAoLMultiplets (the point-group SALC seam).
// A client (PG::SymmetryAdapt) can Iterate<Gaussian::Orbital_1E_IBS> to reach every molecular orbital basis
// polymorphically; EOrbital_1E_IBS below supplies the integrals.  Real-space by nature, so it lives on the molecule side and
// is absent from the dcmplx plane-wave path.
class Orbital_1E_IBS
    : public virtual ::qchem::BasisSet::Orbital_1E_IBS<double>
    , public virtual ::qchem::BasisSet::AoLMultipletSource   // GetAoLMultiplets -- the face moved UP (2026-09-19) so a
                                                        // Bloch block over this one can answer it too
{
};

//! \brief A molecular Gaussian AO block's REPRESENTATION (V-BS-SYMMETRY S3): \f$M_g\f$ is the LMultiplet permutation times each
//! LMultiplet's angular rep, built from the block's own LMultiplets (\c GetAoLMultiplets) for an op \f$\{W|\tau\}\f$ in the Cartesian frame
//! -- the molecular twin of a GPW block at Γ.  Dense (n_AO is small); built per op on first use and cached by the base.
//! THROWS for an op that maps an LMultiplet onto no LMultiplet (not a symmetry of the molecule's basis).
class AoLMultipletRepresentation
    : public virtual Symmetry::DenseRepresentation<double>
    , public virtual ::qchem::BasisSet::AoLMultipletSource
{
protected:
    virtual rmat_t MakeRepMatrix(const Symmetry::SymOp& g) const override
    {
        return Symmetry::Molecule::BuildOperationRep(GetAoLMultiplets(), g, 1e-6);
    }
};

//! \brief The one-electron matrices and their derivatives, from the handles it is given.  Like the three classes below, it holds the handles
//! it uses and no others; the leaf class is the \c GaussianBlock.
class EOrbital_1E_IBS
    : public virtual Orbital_1E_IBS         // the molecule 1E interface (IS-A Real_OIBS + GetAoLMultiplets)
    , public virtual AoLMultipletRepresentation  // every molecular Gaussian AO block states its representation (S3)
    , public virtual ::qchem::BasisSet::AoLMultipletLabels   // ... and names its functions from the same LMultiplets (the usage heat map's labels)
    , public virtual GaussianBlock
{
protected:
    EOrbital_1E_IBS(std::shared_ptr<const OneElectronIntegrals> integrals, std::shared_ptr<const OneElectronGradients> gradients);
    virtual rsmat_t MakeOverlap() const override;
    virtual rsmat_t MakeKinetic() const override;   //!< \f$\langle p^2\rangle\f$, no ½
    virtual rsmat_t MakeNuclear(const Structure* cl) const override;
public:
    virtual bool CanPullbackOverlap() const override;
    virtual bool CanPullbackKinetic() const override;
    virtual bool CanPullbackNuclear() const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeOverlapPullback(const PairWeights& w, const Structure* st) const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeKineticPullback(const PairWeights& w, const Structure* st) const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeNuclearPullback(const PairWeights& w, const Structure* st) const override;
private:
    std::shared_ptr<const OneElectronIntegrals> itsIntegrals;   //!< null = not provided, as the next
    std::shared_ptr<const OneElectronGradients> itsGradients;
};

//! \brief The finite-structure \c Orbital_PP_IBS of a Gaussian basis, in closed form: a Gaussian short part, an erf long part, Gaussian-\f$Y_{lm}\f$
//! projectors.  Exact, so no mesh enters these integrals.  A field without the closed-form faces cannot be assembled here, and \c CanAssembleField says so.
//! The pullback of the projectors weighs with the values of this block's own handle, exactly as the matrix does.
class EOrbital_PP_IBS
    : public virtual Orbital_PP_IBS<double>
    , public virtual GaussianBlock
{
protected:
    EOrbital_PP_IBS(std::shared_ptr<const PseudopotentialIntegrals> integrals, std::shared_ptr<const PseudopotentialGradients> gradients);
public:
    virtual bool CanAssembleField     (const SpeciesRadialField&  f ) const override;
    virtual bool CanAssembleProjectors(const SpeciesProjectorSet& ps) const override;
    virtual rsmat_t MakeSpeciesFieldMatrix(const Structure* st, const SpeciesRadialField& f, FieldRange range, const IrrepBasisSet_IDs* /*raster: analytic*/) const override;
    virtual rsmat_t MakeProjectorMatrix   (const Structure* st, const SpeciesProjectorSet& ps) const override;

    virtual bool CanPullbackSpeciesField(const SpeciesRadialField& f, FieldRange) const override;
    virtual bool CanPullbackProjectors  (const SpeciesProjectorSet& ps) const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeSpeciesFieldPullback(const Structure* st, const SpeciesRadialField& f, FieldRange range, const IrrepBasisSet_IDs* /*raster: analytic*/,
                                                                        const PairWeights& w) const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeProjectorPullback(const Structure* st, const SpeciesProjectorSet& ps, const hmat_t<double>& D) const override;
private:
    std::shared_ptr<const PseudopotentialIntegrals> itsIntegrals;   //!< null = not provided, as the next
    std::shared_ptr<const PseudopotentialGradients> itsGradients;
};

//! \brief The three-centre tables against a density or potential fit.  The fit may be Cartesian or spherical, whatever this block is.
class Orbital_DFT_IBS
    : public virtual ::qchem::BasisSet::CachedFit3C<double>   // Overlap3C / Repulsion3C cached in the parent's cache (D-BASISCACHE-FANIN)
    , public virtual ::qchem::BasisSet::Orbital_DFT_IBS<double>
    , public virtual GaussianBlock
{
protected:
    Orbital_DFT_IBS(std::shared_ptr<const ThreeCentreIntegrals> integrals, std::shared_ptr<const ThreeCentreGradients> gradients);
    virtual PairProjection<double> MakeOverlap3C  (const rFIT_SF_ABS& c) const override;
    virtual PairProjection<double> MakeRepulsion3C(const rFIT_CD_ABS& c) const override;
public:
    virtual bool CanPullbackRepulsion3C(const rFIT_CD_ABS& c) const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeRepulsion3CPullback(const rFIT_CD_ABS& c, const hmat_t<double>& D, const rvec_t& a,
                                                                       const Structure* st) const override;
private:
    std::shared_ptr<const ThreeCentreIntegrals> itsIntegrals;   //!< null = not provided, as the next
    std::shared_ptr<const ThreeCentreGradients> itsGradients;
};

//! \brief The four-centre tables.  The contractions with a density are inherited (\c BasisSet::Orbital_ERI4_IBS).
class Orbital_ERI4_IBS
    : public virtual ::qchem::BasisSet::Orbital_ERI4_IBS<double>
    , public virtual ::qchem::BasisSet::BareCoulombSource   // the raw (m1m2|m3m4) over a subset (ACBN0, 2026-09-21)
    , public virtual GaussianBlock
{
protected:
    Orbital_ERI4_IBS(std::shared_ptr<const FourCentreIntegrals> integrals, std::shared_ptr<const FourCentreGradients> gradients);
public:
    virtual bool CanPullbackERI4(const ::qchem::BasisSet::Orbital_HF_IBS<double>* other) const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeDirectPullback  (const rsmat_t& Da, const rsmat_t& Db, const ::qchem::BasisSet::Orbital_HF_IBS<double>* other, const Structure* st) const override;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeExchangePullback(const rsmat_t& Da, const rsmat_t& Db, const ::qchem::BasisSet::Orbital_HF_IBS<double>* other, const Structure* st) const override;
    //! \copydoc BasisSet::BareCoulombSource::BareCoulomb
    virtual ERI4Block BareCoulomb(const std::vector<size_t>& cols) const override;
protected:
    virtual ERI4 MakeDirect  (const ::qchem::BasisSet::Orbital_ERI4_IBS<double>& c) const override;
    virtual ERI4 MakeExchange(const ::qchem::BasisSet::Orbital_ERI4_IBS<double>& b) const override;
private:
    //! The unique quartets of this block against itself, computed on first use under a lock (the Coulomb and the exchange table may be asked for by different
    //! workers): they are a pure function of the fixed basis.  A SHARED handle: the caller holds it while it reads, so another worker's \c Release drops
    //! only this block's share.
    std::shared_ptr<const UniqueQuartets> Unique() const;
    //! Once BOTH tables have read the quartets nothing else will (the integrals cache keeps the tables), so they are dropped: about N⁴/8 doubles.  A later
    //! ask computes them again.
    void Release(bool direct) const;
    struct Lock { std::mutex m; };
    mutable std::shared_ptr<const UniqueQuartets> itsUnique;
    mutable bool itsReadJ=false, itsReadK=false;
    std::shared_ptr<Lock> itsUniqueLock=std::make_shared<Lock>();
    std::shared_ptr<const FourCentreIntegrals> itsIntegrals;   //!< null = not provided, as the next
    std::shared_ptr<const FourCentreGradients> itsGradients;
};

//! \brief All four together, as the Cartesian and the spherical orbital block have them: hands each its handles out of the basis set's record.
class EOrbital_IBS
    : public EOrbital_1E_IBS
    , public Orbital_ERI4_IBS
    , public Orbital_DFT_IBS
    , public EOrbital_PP_IBS
{
protected:
    explicit EOrbital_IBS(const IntegralHandles& integrals);
};

} //namespace
