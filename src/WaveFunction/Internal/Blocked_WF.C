// File: Blocked_WF.H  Wave function as a list of Irrep wave functions.
//! \file WaveFunction/Internal/Blocked_WF.C
//! \brief Wave function as a list of Irrep wave functions.
//! \ingroup qcWaveFunction
export module qchem.WaveFunction.Internal.Blocked_WF;
import std.compat;
export import qchem.WaveFunction.SCF;
import qchem.SCFAccelerator;
import qchem.SCFAccelerator.FDFloor;
import qchem.ElectronConfiguration;
import qchem.WaveFunction.Internal.IrrepWF;
import qchem.ChargeDensity.Factory;   // DensityMaker
import qchem.WaveFunction.Types;
import qchem.StateSink;   // SaveBlock
import qchem.LASolver.Blocked;   // Blocked_LASolver: the RUN's solvers, one per spatial block, borrowed (user ruling Q4 2026-12-14)

export namespace qchem::WaveFunction
{

using SCFAccelerators::SCFAccelerator;
using qchem::Hamiltonian::tHamiltonian;
using ChargeDensity::tDM_CD;
using ChargeDensity::ρ;

//! R2.4 (doc/SCFRobustnessPlan.md P2): throw unless a reservoir's filled charge \a n (Σ w·n) is its count \a N to 1e-10·N
//! (\a where names the reservoir).  A broken invariant no caller can act on -> throw.  Exported for the unit test.
void RequireReservoirCharge(double n, double N, const std::string& where);

//! \brief THE WF CHILD SLOT (doc/RealComplexPlan.md §4, Step 2b): one per-irrep wave function, typed by
//! ITS block's scalar rather than the composite's face -- the WF twin of tBlocked_CD's cd_child_t, so a
//! real TRIM block's eigensolve/C/D can live beside general-k complex blocks on a mixed mesh.  Aggregation
//! stays single-source: scalar-signature calls (GetIrrep, GetOrbitals -- the Orbitals base is non-template,
//! DoSCFIteration, ComputeStep, MoveOrbitals, MakeChargeDensity -- 2a's typed Inserts take either) visit with
//! ONE generic lambda; the T-typed calls (CalculateH's Hamiltonian, the fills' OccupationPolicy) forward to
//! the same-scalar alternative, with the cross arm throwing until Step 2c/3 land the narrowing.
using iwf_child_t = std::variant<std::unique_ptr<tIrrepWF<double>>, std::unique_ptr<tIrrepWF<dcmplx>>>;
//! Non-owning mirror of the child slot (the Irrep/Spin lookup maps + the reservoir grouping).
using iwf_ref_t   = std::variant<tIrrepWF<double>*, tIrrepWF<dcmplx>*>;

// THE wave function: ONE composite of per-irrep wave functions over the FULL Irrep (spatial ⊗ Spin) --
// doc/CleanupCandidates.md V1.37.  Templated on the matrix element type T (rX/cX); Blocked_WF is the
// <double> alias (atoms/molecules), cBlocked_WF the <dcmplx> (plane-wave / single-k Bloch-irrep)
// instantiation.
//
// Pol/UnPol is the IMPOSED SPIN SUBGROUP (qchem::SpinGroup), a ctor argument like the point group is a
// property of the basis -- NOT a pair of thin subclasses (tPolarizedWF / tUnPolarizedWF are gone).  It
// decides only which spin irreps the per-irrep children are built for: Spin::None (one folded doublet
// per spatial irrep, degeneracy 2 -- the CLAUDE.md "UnPol is the efficient special case", carried by the
// LABEL) or Spin::Up + Spin::Down.  Everything else -- the fills, the density, the levels -- is one code
// path over the children.  The subgroup shows in exactly two places: the level DISPLAY (a side-by-side
// ↑/↓ table vs. one column) and GetSpinDensity (m ≡ 0 under SU(2), so it is not built).
template <class T> class tBlocked_WF
    : public virtual tSCFWaveFunction<T>
{
public:
    typedef typename tWaveFunction<T>::sf_t   sf_t;

    //! \a g is the imposed spin subgroup (see the class note).
    //! \a maker: the run's density maker (its setup's resolved rho route), handed to every block's orbitals.
    //! \a frames: the RUN's solvers on THIS basis, one per spatial block, BORROWED (user ruling Q4 2026-12-14: "calculation builds it and
    //! owns it"), so it must outlive this wave function.  Every spin child of a spatial block solves on that block's ONE solver (a polarized
    //! run built two identical ones per block until stage c1), and the run's ortho choice (Cholesky / Eigen / SVD / Auto, its truncation,
    //! a partial eigensolve) is the frames', stated once by the facade.  A block of \a bs the frames do not hold, or hold at another size,
    //! THROWS.
    tBlocked_WF(const tbs_t<T>*,const ElectronConfiguration*,SpinGroup g,SCFAccelerator*, const ChargeDensity::DensityMaker& maker,
                 const Blocked_LASolver& frames);
    ~tBlocked_WF();

    virtual void            DoSCFIteration  (tHamiltonian<T>&,const ρ*   )      ;
    //! Iteration-0 seed.  BUILDS and hands over the first real density (V1.25: owning return).
    virtual std::unique_ptr<tDM_CD<T>> Init(tHamiltonian<T>&,const ρ*,
                                            OccupationPolicy<T>&, double mergeTol);
    virtual bool            BuildFockAndComputeSteps(const qchem::Hamiltonian::tHamiltonianAt<T>&);
    virtual SCFAccelerators::FDReading FDAt(const qchem::Hamiltonian::tHamiltonianAt<T>&);
    virtual SCFAccelerators::FDFloor FDFloor(const qchem::Hamiltonian::tHamiltonianAt<T>&) const;
    virtual void            MoveOrbitals    (OccupationPolicy<T>&, double t, bool commit, double mergeTol);
    virtual const Orbitals* GetOrbitals     (const Irrep&) const;
    virtual       Orbitals* GetOrbitals     (const Irrep&)      ;
    virtual EnergyLevels    GetEnergyLevels () const {return itsELevels;}   //!< all spin irreps merged
    virtual void            FillOrbitals    (OccupationPolicy<T>&, double mergeTol);
    virtual BasisUsage      MakeBasisUsage  () const;
    virtual BasisLabels     MakeBasisLabels () const;
    // (SetMOM/SetSmearing/GetEntropyTerm/AdoptMOMReference/ReleaseMOMReference are GONE -- the
    //  SCFIterator's OccupationPolicy slot owns that configuration and state, V1.11 inc 3.)
    virtual std::vector<OrbitalBlock> OrbitalBlocks() const;   //!< every child, in Irrep order (itsQNWFs')
    virtual void            DisplayEigen    () const;
    virtual SpinGroup       GetSpinGroup    () const {return itsSpinGroup;}

    //! BUILDS the whole-system density (V1.25): ONE tBlocked_CD over EVERY child block, in the order
    //! they were built (spin irrep by spin irrep) -- a polarized run's Up blocks then its Down blocks, and
    //! the composite's channel views are what a spin-native consumer reads.
    virtual std::unique_ptr<tDM_CD<T>> MakeChargeDensity() const;
    //! BUILDS one spin irrep's density alone (V1.25) -- the channel as a composite of its own, for the
    //! spin density and for tests; the SCF consumes the whole-system one above.
    virtual std::unique_ptr<tDM_CD<T>> MakeChargeDensity(Spin) const;
    //! \copydoc tWaveFunction::MakeEnergyWeightedDensity
    //! Each child makes its own block (\c tIrrepWF::MakeEnergyWeightedDensity), filed under its irrep in its scalar's map.
    virtual BlockedMatrix MakeEnergyWeightedDensity() const;
    //! \copydoc tWaveFunction::SaveBlock
    virtual void SaveBlock(const Irrep& irrep, StateSink& block) const;
    //! \copydoc tWaveFunction::GetSpinDensity
    virtual std::unique_ptr<sf_t> GetSpinDensity() const;
    virtual EnergyLevels    GetEnergyLevels (Spin) const;


protected:
    void MakeIrrepWFs(Spin);
    //! One block's WF child, typed by the BLOCK's scalar U (Step 3c-2): the single-source body behind the
    //! mixed MakeIrrepWFs walk -- U==T is the native path, U==double under a complex face is the real
    //! TRIM child (its accelerator comes from the §6 typed Create; its density Inserts 2a's `<double>` arm).
    template <class U> void MakeOneIrrepWF(const tobs_t<U>*, Spin);

private:
    //! The per-block Fock loop: every child reads its block from \a H and feeds its own accelerator (OOD V1.41).
    void AssembleFock(const qchem::Hamiltonian::tHamiltonianAt<T>& H);
    typedef tIrrepWF<T> iwf_t;   // the same-face child kind (what MakeIrrepWFs builds today)
    //! RANKED integer fill of one reservoir (the molecular cross-irrep aufbau, one spin channel): pick which
    //! orbitals across the reservoir's blocks are occupied, then fill each block with its resulting count.
    void FillReservoirRanked    (OccupationPolicy<T>&, const std::vector<iwf_ref_t>&, double mergeTol, bool useMOM);
    //! Smeared fill of one reservoir: solve ONE μ over the reservoir's blocks -- across the Bloch mesh when
    //! the partition spans spatial (doc/GPWPlan1.md item 3), across SPIN when it spans spin (free moment).
    void FillReservoirAtSharedMu(OccupationPolicy<T>&, const std::vector<iwf_ref_t>&, double mergeTol);
    //! The two level tables: the subgroup picks one (see the class note).
    void DisplayEigenPolarized  () const;
    void DisplayEigenUnPolarized() const;

    const tbs_t<T>*              itsBS;
    ChargeDensity::DensityMaker  itsMaker;         //the run's density maker, handed to every block's orbitals (group E)
    const ElectronConfiguration* itsEC;
    SpinGroup                    itsSpinGroup;     //the imposed spin subgroup (V1.37)
    const Blocked_LASolver&      itsFrames;        //the run's solvers, one per spatial block: BORROWED from the facade (ruling Q4)
    ReservoirPartition           itsPartition;     //how the EC pools its electrons (V1.11 increment 2)
    SCFAccelerator*              itsAccelerator;   // NON-template manager (RealComplexPlan §6)
    EnergyLevels                 itsELevels;
    std::map<Spin,EnergyLevels>  itsSpin_ELevels;
    //! Each block's electron count as the last NON-held fill left it: what a HELD fill (the direct minimiser's trials) re-applies.  Kept
    //! here because a geodesic move rebuilds the block's orbitals (UpdateOrbitals), so their occupations are gone by the held fill.
    std::map<Irrep,double>       itsLastBlockN;
    std::map<Spin,std::map<Irrep,double>> itsAufbauNe; //per-irrep electron count, keyed by irrep (recomputed each iteration)

    std::vector<iwf_child_t>                itsIWFs;   // the §4 child slot: per-block scalar
    std::vector<size_t>                     itsBlockOf;   //!< per child: its basis block's index in itsBS (AssembleFock's task)
    bool                                    itsFockWarm=false;   //!< has a Fock assembly filled the geometry lazies? (AssembleFock)
    std::map<Irrep,iwf_ref_t>               itsQNWFs;  //sort by Irrep for easy lookup.
    std::map<Spin,std::vector<iwf_ref_t>>   itsSpinWFs; //Sort by spin.
};

using Blocked_WF  = tBlocked_WF<double>;
using cBlocked_WF = tBlocked_WF<dcmplx>;

} //namespace
