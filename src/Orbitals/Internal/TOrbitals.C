// File: TOrbitals.C  
//! \file Orbitals/Internal/TOrbitals.C
//! \ingroup qcOrbitals
export module qchem.Orbitals.Internal.OrbitalsImp;
import std.compat;
export import qchem.Orbitals;
export import qchem.Symmetry.Irrep;
export import qchem.Types;

import qchem.StateSink;               // Save
import qchem.Orbitals.Types;
import qchem.ChargeDensity.Factory;   // DensityMaker


export namespace qchem::Orbitals
{

using qchem::ChargeDensity::rDM_CD;

template <class T> class TOrbitalsImp
    : public virtual Orbitals
    , public virtual TOrbitals<T>
{
    typedef typename TOrbitals<T>::FillResult ds_t; //named-field fill result (V1.11)
public:
    TOrbitalsImp(const tobs_t<T>*, ReadOnly<hmat_t<T>> S, Spin s, const ChargeDensity::DensityMaker& maker);
    virtual ~TOrbitalsImp();


    virtual ds_t      Fill(const qchem::BlockFill&) override;   // the ONE fill primitive (V1.11 inc 4)
    virtual double    GetChemicalPotential   () const override {return itsMu;}
    virtual const tobs_t<T>* GetBasisSet     () const override {return itsBasisSet;}
    virtual size_t    GetNumOrbitals     (               ) const override;
    virtual size_t    GetNumOccOrbitals  (               ) const override;
    virtual double    GetEigenValueChange(const Orbitals&) const override;
    virtual std::unique_ptr<tDM_CD<T>> MakeChargeDensity() const override;   //!< BUILDS it (V1.25: owning return)
    virtual const hmat_t<T>& GetDensityMatrix() const [[clang::lifetimebound]] override {return itsD;}
    virtual std::unique_ptr<tDM_CD<T>> MakeChargeDensity(const hmat_t<T>& D) const override;
    virtual rvec_t    GetBasisPopulations(const hmat_t<T>& S) const override;
    virtual void      UpdateOrbitals     (const mat_t<T>& U, const mat_t<T>& UPrime, const rvec_t& e) override;
    virtual Irrep GetQNs() const override;
    //! \copydoc Orbitals::Save
    virtual void  Save(StateSink& block) const override;

    // OrbitalView<T> (the OccupationPolicy's DIP face -- V1.11 inc 3)
    virtual size_t   NumOrbitals()         const override {return itsOrbitals.size();}
    virtual double   Occupation (size_t i) const override {return itsOrbitals[i]->GetOccupation();}
    virtual double   Degeneracy (size_t i) const override {return itsOrbitals[i]->GetDegeneracy();}
    virtual vec_t<T> CoeffPrime (size_t i) const override;
    
    virtual vec_t    <T> operator() (const rvec3_t&) const override;
    virtual vec3vec_t<T> Gradient   (const rvec3_t&) const override;


    virtual const Orbital* GetOrbital(size_t i) const override {return itsOrbitals[i].get();}
    virtual       Orbital* GetOrbital(size_t i) override       {return itsOrbitals[i].get();}


    virtual std::ostream&          Write(std::ostream&) const override;

private:
    // The five ex-TakeElectrons* bodies, now Fill's private realizations (one per meaningful point of the
    // BlockFill product -- V1.11 inc 4; they stopped being face members, not being code).
    //! The integer (kT = 0) fill: \c ShareDegenerateLevels over this block's orbitals (\a priority empty = energy
    //! order; \a levelTol <= 0 = orbital by orbital, the held fill).
    ds_t TakeElectrons      (double ne, const rvec_t& priority, double levelTol);
    ds_t TakeElectronsFermi (double ne, const Smearing& s, const rvec_t& eShift);
    ds_t SetFermiOccupationsAtMu (double mu, const Smearing& s, const rvec_t& eShift);
    TOrbitalsImp(const TOrbitalsImp&);
    ds_t BuildDensity(double ne);   //!< build D/D' from the occupied orbitals (shared by both TakeElectrons)

    //! μ of the last Fermi fill -- captured in SetFermiOccupationsAtMu, the ONE funnel both the per-block
    //! solve and the shared-reservoir fill pass through.  NaN until a Fermi fill runs (a cold fill has no μ).
    double            itsMu=std::numeric_limits<double>::quiet_NaN();
    const tobs_t<T>*  itsBasisSet;
    ReadOnly<hmat_t<T>> itsS;   //!< the block's overlap: a share of the basis's one cached S, handed to every density MakeChargeDensity makes
    ChargeDensity::DensityMaker itsMaker;   //!< the run's density maker: MakeChargeDensity's route (its setup's, group E)
    std::vector<std::unique_ptr<Orbital>> itsOrbitals;
    Irrep         itsQNs;
    hmat_t<T>         itsD; // density matrix D=C*Cd (outer product); Hermitian (= symmetric for real T)
    size_t            itsM; // orthonormal-basis dim (columns of the ortho transform V): n, or n-k after a
                            // canonical-ortho truncation.  Sizes the orthonormal D' (D stays n x n).
};

} //namespace