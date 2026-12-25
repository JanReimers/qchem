// File: Orbital.C  Interface for Orbitals.
//! \file Orbitals/Orbitals.C
//! \brief Interface for Orbitals.
//! \ingroup qcOrbitals
export module qchem.Orbitals;
import std.compat;
export import qchem.ChargeDensity;
export import qchem.Symmetry.Orbital;
export import qchem.ElectronConfiguration.OrbitalView;  // the OccupationPolicy's DIP view (V1.11 inc 3)

import qchem.ChargeDensity.Types;   // tobs_t (GetBasisSet, the ACBN0 feed)
import qchem.ScalarFunction;
import qchem.VectorFunction;
import qchem.Streamable;
import qchem.StateSink;             // where a block of orbitals saves itself
import qchem.Iterators;

export namespace qchem::Orbitals
{

using qchem::ChargeDensity::rDM_CD;
using qchem::ChargeDensity::tDM_CD;

//#############################################################
//
//  An orbital is 1) a real space function, 2) it holds some number
//  and type of electrons, 3) it has an eigen energy.  This non
//  templated portion is independant of whether the orbital real
//  or complex valued.
//
class Orbital
    : public virtual Streamable
{
public:
    virtual ~Orbital() {};
    virtual bool   IsOccupied   (       ) const=0;
    virtual double GetOccupation(       ) const=0;
    virtual void   Empty        (       )      =0;
    virtual double TakeElectrons(double )      =0;
    //! Set this orbital's occupation directly (the whole level, i.e. degeneracy*f for a Fermi-smeared
    //! state).  Aufbau uses TakeElectrons; Fermi smearing sets g*f_i explicitly (doc/GPWPlan1.md 4b).
    virtual void   SetOccupation(double )      =0;
    virtual int    GetDegeneracy(       ) const=0;
    
    virtual double      GetEigenEnergy () const=0;
    virtual Orbital_QNs GetQNs         () const=0; //Should have principle QN + spin QN + any symmetry QNs.
    virtual std::string GetLabel       () const=0; //A text version of the QNs.
};

//---------------------------------------------------------
//
//  Templated depending or whether it is a real or
//  complex valued orbital.
//
template <class T> class TOrbital
    : public virtual Orbital
    , public virtual DifferentiableFunction<T>
{
public:
    virtual void AddDensityMatrix(hmat_t<T> & D, hmat_t<T> & DPrime) const=0;  // DM is Hermitian (=symmetric for real T)
    //! Coefficients in the *orthonormal* basis (C'); the metric there is the identity, so MOM
    //! orbital overlaps are plain dot products of these vectors.
    virtual const vec_t<T>& GetCoeffPrime() const=0;
    //! Coefficients in the block's OWN (non-orthogonal AO) basis, \f$\psi_i=\sum_\mu c_{\mu i}\phi_\mu\f$ --
    //! what a projection onto a subset of the basis functions needs (the ACBN0 Löwdin charges of DFT+U
    //! increment 3, 2026-09-21: \f$\ell_i=T^\dagger c_i\f$ per orbital, which no density matrix can give back).
    virtual const vec_t<T>& GetCoeff() const=0;
};



//---------------------------------------------------------------------------
//
//  A group of orbitals is usually for one irreducable representation.
//  The most interesting member function is MakeChargeDensity().  This non
//  templated portion is independant of whether the orbitals are real
//  or complex valued.
//
class Orbitals : public virtual Streamable
{
public:
    virtual ~Orbitals() {};
    virtual size_t         GetNumOrbitals     (               ) const=0;
    virtual size_t         GetNumOccOrbitals  (               ) const=0;
    virtual double         GetEigenValueChange(const Orbitals&) const=0;
    // MakeChargeDensity moved to TOrbitals<T> (it returns the T-typed density tDM_CD<T>*; a complex
    // orbital group yields a complex density, which the non-templated base cannot express).
    //! This will hold spin and symmetry QNs, without the principle QN.
    virtual Irrep      GetQNs() const=0;
    //! \brief SAVE every orbital, occupied and virtual, one level into \a block (doc/StateSinkDesign.md §4): the attribute "nmo" and the
    //! datasets "C" (n x nmo, column i = orbital i's coefficients in the block's own functions, at the orbitals' scalar), "eps" (hartree)
    //! and "f" (occupations, without a Brillouin-zone weight).
    virtual void       Save(StateSink& block) const=0;

    //  Iterate() with no type argument yields the base Orbital* directly (no
    //  cast); Iterate<D>() dynamic_cast's each to the requested derived type D.
    //  Both come in const and mutable flavours (the latter for e.g. Empty()),
    //  over storage kept private by the concrete Orbitals.
    auto Iterate() const {return IndexProxy<const Orbitals>(this, GetNumOrbitals());}
    auto Iterate()       {return IndexProxy<      Orbitals>(this, GetNumOrbitals());}
    template <class D> auto Iterate() const {return D_IndexProxy<const D, const Orbitals>(this, GetNumOrbitals());}
    template <class D> auto Iterate()       {return D_IndexProxy<D, Orbitals>(this, GetNumOrbitals());}

    const Orbital* operator[](size_t i) const {return GetOrbital(i);}
          Orbital* operator[](size_t i)       {return GetOrbital(i);}

protected:
    virtual const Orbital* GetOrbital(size_t) const=0; //the only storage-specific
    virtual       Orbital* GetOrbital(size_t)      =0; //primitives
};

//---------------------------------------------------------
//
//  Templated depending or whether it is a real or
//  complex valued orbital.
//
//! Fermi–Dirac occupancy fraction \f$f=1/(1+e^{(e-\mu)/kT})\f$, overflow-guarded (\f$|x|>40\f$ saturates to 0/1).  \a kT>0.
//! \c Smearing::FermiDirac(kT).Occupation: kept as the short spelling for the Fermi-Dirac callers.
double FermiOccupancy(double e, double mu, double kT);
//! \brief Solve the chemical potential μ so \f$\sum_i g_i\,f_\sigma(e_i-\mu)=\text{target}\f$, for any \a smearing.
//! BISECTION ON A BRACKET: μ starts in \f$[e_{min}-R\sigma,\,e_{max}+R\sigma]\f$ (\f$R\f$ = \c Smearing::Reach, where every \f$f\f$ is
//! exactly 0 or 1), so \f$N(lo)=0\le\text{target}\le N(hi)=\sum g\f$.  Fermi-Dirac's \f$N(\mu)\f$ is monotone, so the root is unique;
//! Methfessel-Paxton's and cold smearing's \f$\tilde\delta\f$ dip below zero, so \f$N(\mu)\f$ can wiggle on a sparse spectrum and
//! bisection then returns ONE crossing inside the bracket (QE's efermig does the same).  On a k mesh dense enough for those
//! flavours to be the right choice the wiggles are below the count's roundoff.
//! The energies \a e are EFFECTIVE (bare ε plus any MOM eShift, already folded in by the caller); \a g are the
//! per-level capacities -- the degeneracy for a single block, or BZ-weight×degeneracy for the composite
//! cross-k fill, so ONE unweighted solver serves both (the global weight rides in \a g).  Requires
//! \a e.size()==g.size()>0 and \f$\sum g\ge\text{target}\f$ (capacity).  Returns μ (doc/GPWPlan1.md item 3).
double FermiLevel(const rvec_t& e, const rvec_t& g, double target, const Smearing& smearing);
//! \brief THE kT = 0 FILL: distribute \a ne electrons over orbitals of energy \a e and capacity \a g; returns each
//! orbital's occupation (sum = min(ne, sum g)).
//!
//! A DEGENERATE LEVEL is the set of orbitals within \a levelTol of its lowest energy (energies sorted, a new level
//! starts where e - e_start > levelTol).  Levels fill whole, in turn, and the one the budget only partly fills gives
//! every member the SAME share, occ_i = g_i x left / G (G = the level's capacity): the kT -> 0 limit of the Fermi fill.
//! WHY (user ruling 2026-11-08, D-DEGEN-FILL): filled orbital by orbital, a degenerate level's occupied subspace is
//! whichever orbitals the eigensolver happened to list first, so D depends on an arbitrary rotation inside the level
//! and a roundoff change elsewhere can flip the converged state (PW_NaF Γ: 4 e- into a 6-fold level filled 2+2+0,
//! the SCF capped 0.147 Ha high; GPW_Al Γ: one 3p electron).  Shared equally, D is invariant to that rotation.
//!
//! ONLY AN UNSTATED AUFBAU SHARES (controller/user 2026-11-08): the fill shares a level that nothing chose among.  A STATED
//! order wins exactly -- \a rank non-empty (a MOM ranking: the overlap with a reference picks the orbitals) or \a levelTol <= 0
//! (a HELD fill, which must reproduce the very block a geodesic rotated) is the orbital-by-orbital fill, in \a rank's order
//! (descending) or the stored one.  A configuration stated per irrep (Atom_EC per m) never reaches a shared level: each of
//! its blocks has its own prescribed count and one orbital per energy.
rvec_t ShareDegenerateLevels(const rvec_t& e, const rvec_t& g, const rvec_t& rank, double ne, double levelTol);

template <class T> class TOrbitals
    : public virtual Orbitals
    , public virtual VectorFunction<T>
    , public virtual qchem::OrbitalView<T>   // the OccupationPolicy reads occupations/C' through this (DIP)
{
public:
    virtual size_t GetVectorSize() const
    {
        return GetNumOrbitals();
    }
    //! \brief The result of ONE orbital-block fill -- NAMED fields, each with ONE meaning (V1.11 increment 1:
    //! kills the old {double, DPrime} tuple whose double meant LEFTOVER ELECTRONS for the integer fills but
    //! −TS for the Fermi ones -- its own doc had to warn about it).  Integer fills set \c electronsLeft
    //! (and −TS is identically 0); Fermi fills set \c minusTS (and μ absorbs the count, so leftovers are 0).
    struct FillResult
    {
        double    electronsLeft=0.0;  //!< undistributed electrons (integer/aufbau fills; the caller asserts 0)
        double    minusTS=0.0;        //!< this fill's Mermin \f$-TS\le0\f$ (Fermi fills; 0 for integer fills)
        hmat_t<T> DPrime;             //!< the orthonormal-basis density built from the new occupations
    };
    //! \brief Execute ONE block fill (V1.11 inc 4): the \c BlockFill spec carries the §5b two-axis
    //! product -- occupancy rule (Integer count-down / Fermi at own μ / Fermi at a given shared μ) ×
    //! effective-energy ranking (Integer priority order / Fermi eShift) -- PRODUCED by the
    //! OccupationPolicy, EXECUTED here.  This one primitive replaced five TakeElectrons* virtuals, each
    //! of which a new occupation policy had added to this face (the OCP violation V1.11 named).
    //! Fermi rules: μ solved by bisection on \f$\sum_i g_i f_i(\varepsilon_i)=n_e\f$ per block (or taken
    //! from the spec for a shared reservoir), occupations \f$g_i f_i\f$, and \c FillResult::minusTS
    //! carries the Mermin \f$-TS=kT\sum_i g_i[f_i\ln f_i+(1-f_i)\ln(1-f_i)]\le0\f$.  The fractional
    //! occupations flow through the
    //! existing density build unchanged (AddDensityMatrix already scales |C⟩⟨C| by the occupation).
    virtual FillResult Fill(const qchem::BlockFill&)=0;
    virtual void  UpdateOrbitals(const mat_t<T>& U, const mat_t<T>& UPrime, const rvec_t& e)=0;
    //! \brief The chemical potential of the LAST Fermi fill -- this block's own μ (one per constrained
    //! channel) or a shared reservoir's, whichever the last \c Fill's rule used.
    //! NaN before any Fermi fill has run.
    //!
    //! It is REPORTED, not just used, because Δμ between channels is the diagnostic that says whether a
    //! fixed-(nUp,nDn) fill is doing work: two μ ARE the Lagrange multipliers of the two count constraints,
    //! so their difference is the field holding the moment apart, and a run that never prints them cannot
    //! tell a free moment from a constrained one.  (Had this been printed, MnO's 27 mHa would have been read
    //! off a trace instead of inverted by hand out of an eigen table -- user, 2026-08-10.)
    //! \note Only sharp where the occupations are FRACTIONAL.  With integer fills μ is pinned no better than
    //! the channel's HOMO-LUMO gap, so compare gaps, not digits.
    virtual double GetChemicalPotential() const=0;
    //! \brief BUILDS this orbital set's density matrix -- it ALLOCATES, hence the owning return (V1.25).
    //! It was a raw `tDM_CD<T>*` from a `Get*`, which reads as an accessor handing back a member; every
    //! caller had to know otherwise, and AtomCalculation::TotalCharge did not, leaking a whole composite
    //! per call.  Ownership now lives in the TYPE.
    virtual std::unique_ptr<tDM_CD<T>> MakeChargeDensity() const=0;
    //! \brief The density matrix \f$D=\sum_i n_i|C_i\rangle\langle C_i|\f$ (BZ weight NOT applied) -- the cached
    //! member.  Loosened for ONE client (2026-10-29): the composite wave function's Shubnikov PAIR projection
    //! (\c tBasisSet::ProjectSpinPair) needs \f$D_\uparrow\f$ and \f$D_\downarrow\f$ of one spatial block
    //! TOGETHER, which no single block's \c MakeChargeDensity() can supply.  Everyone else asks for the density.
    virtual const hmat_t<T>& GetDensityMatrix() const=0;
    //! \brief BUILDS the density of a GIVEN density matrix \a D on this block (BZ weight applied, exactly as
    //! \c MakeChargeDensity() does for its own \f$D\f$) -- the projected pair's way back in.
    virtual std::unique_ptr<tDM_CD<T>> MakeChargeDensity(const hmat_t<T>& D) const=0;

    //! Per-basis-function occupation-weighted Mulliken gross population \f$P_i=(DS)_{ii}\f$, given this irrep's
    //! AO overlap \a S (supplied by the caller's IrrepBasisSet).  The density \f$D=\sum_{occ} n|C\rangle\langle
    //! C|\f$ already folds in the occupations, so \f$\sum_i P_i=\mathrm{Tr}(DS)\f$ = the irrep's electron count.
    //! A basis-USAGE diagnostic -- which primitives actually carry the density -- for tuning a valence window
    //! (peak at a window boundary => extend it; ~0 there => shrink it).  Keeps \f$D\f$ hidden: the caller hands
    //! in only its own \a S.  Real part taken (exact for a real basis; the physical gross population otherwise).
    virtual rvec_t GetBasisPopulations(const hmat_t<T>& S) const=0;
    //! The block these orbitals' coefficients are expressed in (a per-orbital consumer needs the basis
    //! beside \c TOrbital::GetCoeff: the ACBN0 estimator projects each orbital onto a Hubbard manifold of it).
    virtual const ChargeDensity::tobs_t<T>* GetBasisSet() const=0;
};

} //namespace