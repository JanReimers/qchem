// File: ChargeDensity/NumericCD.C  A DFT-only charge density built as a sum of (fitted) atomic
//! \file ChargeDensity/NumericCD.C
//! \brief A DFT-only charge density built as a sum of (fitted) atomic densities -- the molecular SAD seed (see doc/SCFSeedingPlan.md
//! section 9).
//! \ingroup qcChargeDensity
// densities -- the molecular SAD seed (see doc/SCFSeedingPlan.md section 9).
//
// It is a superposition of per-atom real-space densities rho(r) (e.g. RecentredAtomicDensity).  It carries
// NO density matrix, so it is a DFT seed only: the Hamiltonian's DFT terms consume it purely through rho(r)
// (FittedVxc samples op(r); a density fitter projects it through its own ProjectField).
// op(r) (plus its total charge) is the ONLY state this object holds.
//
// It is a slim ρ (rho(r) + total charge), NOT a tDM_CD: it has no density matrix, so it cannot
// (and need not) provide the matrix-only operations (DM contraction, SCF mixing, HF J/K) -- the DFT Fock build
// consumes it through the ρ/ScalarFunction face, and the HF terms (which DO need a matrix) cross-
// cast to tDM_CD and so simply never see this object.  A density fit reaches it through ρ::Project's
// default, p.ProjectField(*this): the fitter samples the field in its own metric (V-ONE-OF-N 3c).
//
// ★ IT OWNS ITS QUADRATURE (2026-11-11).  A Coulomb fit has no integration grid (user, doc/Pins.md): its projections are the fit
// basis's exact operations.  This field is only a function on space (radial tables on log grids), so the integral <g_a|1/r12|rho> that
// a Gaussian Coulomb fit needs is the FIELD's to give, on points the field owns (BasisSet::SelfIntegratingField): the run's XC
// MeshParams, chosen by its factory (MakeSeedDensity) and built under the seed's own report section.  Until then the A1_coul fit
// basis built a private mesh from the same MeshParams to do it.
export module qchem.ChargeDensity.NumericCD;
import std.compat;
export import qchem.ChargeDensity;             // ρ
export import qchem.BasisSet.PairProjector;    // SelfIntegratingField (the capability a Coulomb fit asks of a field)
export import qchem.Mesh;                      // qcMesh::Mesh (the quadrature this field owns)
import qchem.ScalarFunction;                   // ScalarFunction<double>
import qchem.BasisSet.Orbital_DFT_IBS;                 // rFIT_CD_ABS (the fitter's narrow density-fit-basis face)
import qchem.ChargeDensity.AtomicDensity;      // DensityWithPotential (an atom of the superposition)

export namespace qchem::ChargeDensity
{

class NumericCD
    : public virtual ρ
    , public virtual BasisSet::SelfIntegratingField
{
public:
    //! \a totalCharge is the seed's electron count N (the fit charge constraint).  \a quadrature: the points this field integrates
    //! itself on (\c CoulombWith); required -- THROWS on null.
    NumericCD(double totalCharge, std::shared_ptr<const qcMesh::Mesh> quadrature);

    //! Add one atom's (recentred) real-space density to the superposition.
    void Insert(std::shared_ptr<const DensityWithPotential>);

    // ScalarFunction -- the superposed rho(r) (FittedVxc samples it) and gradient.
    virtual double  operator()(const rvec3_t&) const override;
    virtual rvec3_t Gradient  (const rvec3_t&) const override;

    // No matrix, so a fitter asks for the seed's FIELD: ρ::Project's default, p.ProjectField(*this) (V-ONE-OF-N 3c).
    //! \copydoc BasisSet::SelfIntegratingField::CoulombWith
    //! Each atom's potential is known in closed form, so this is \f$\int g_a V\f$ on the quadrature this seed was built with.
    virtual rvec_t CoulombWith(const VectorFunction<double>& g) const override;

    // ρ -- the matrix-free face (everything a DFT seed needs).
    virtual double GetTotalCharge() const override {return itsScale*itsCharge;}
    virtual size_t Version       () const override {return itsVersion;}
    virtual void   ReScale(double factor) override;

private:
    std::vector<std::shared_ptr<const DensityWithPotential>> itsDensities;  //!< per-atom rho(r)
    std::shared_ptr<const qcMesh::Mesh>                        itsQuadrature; //!< where CoulombWith integrates
    double itsCharge;        //!< total electron count N (fit constraint), pre-scale
    double itsScale=1.0;     //!< uniform scale applied by ReScale
    size_t itsVersion;       //!< transient freshness serial (newCD cache check)
};

//! \brief The SPIN-POLARIZED molecular SAD seed: two channel \c NumericCD s (the matrix-free molecular twin of the plane-wave
//! \c PolarizedSeedCD, doc/OldPlans/SCFSeedingPlan.md §10).  Each channel is a superposition of per-site channel densities -- a site's
//! library Hund pair (majority, minority), swapped on a flipped site, or rho/2 where the library holds no pair -- assembled by
//! \c MakeSeedDensity.  The spin-native XC engine reads the channels through the \c SpinResolved_CD face; the total-density consumers
//! (the Coulomb fit's \c CoulombWith, op(r)) see the up+down sum.  No density matrix, so none of the tDM_CD contract appears.
class PolarizedNumericCD
    : public virtual ρ
    , public virtual BasisSet::SelfIntegratingField
    , public virtual SpinResolved_CD
{
public:
    //! Takes the two channels (both required, on the SAME quadrature -- THROWS on null).
    PolarizedNumericCD(std::unique_ptr<NumericCD> up, std::unique_ptr<NumericCD> down);

    // SpinResolved_CD -- the spin-native XC engine's channel access.
    virtual const ρ* GetChannel(const Spin&) const override;

    // ScalarFunction -- the up+down total.
    virtual double  operator()(const rvec3_t&) const override;
    virtual rvec3_t Gradient  (const rvec3_t&) const override;
    //! The total's Coulomb projections: the sum of the channels' (each on the shared quadrature).
    virtual rvec_t  CoulombWith(const VectorFunction<double>& g) const override;

    // ρ
    virtual double GetTotalCharge() const override;
    virtual size_t Version       () const override {return itsVersion;}
    virtual void   ReScale(double factor) override;   //!< both channels alike (the fit's charge constraint)

private:
    std::unique_ptr<NumericCD> itsUp, itsDn;
    size_t itsVersion;   //!< one serial for the pair
};

} //namespace
