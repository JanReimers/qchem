// File: IrrepWF.H  Wave function for an irreducable representation.
//! \file WaveFunction/Internal/IrrepWF.C
//! \brief Wave function for an irreducable representation.
//! \ingroup qcWaveFunction
export module qchem.WaveFunction.Internal.IrrepWF;
import std.compat;
import qchem.WaveFunction.Types;
import qchem.SCFAccelerator;
import qchem.SCFAccelerator.FDFloor;
export import qchem.EnergyLevel;
export import qchem.Orbitals;
export import qchem.LASolver;
import qchem.LASolver.Blocked;   // EigenBlock: this block's share of the run's blocked solve (stage c2)
export import qchem.Hamiltonian;
export import qchem.ChargeDensity;
import qchem.ChargeDensity.Factory;   // DensityMaker (handed to the orbitals)
export import qchem.Symmetry.Irrep;
export import qchem.BasisSet.FunctionLabels;   // FunctionLabels_IBS (MakeFunctionLabels' cross-cast)
export import qchem.ElectronConfiguration.OccupationPolicy;  // the fills consult the iterator's policy (V1.11 inc 3)

export namespace qchem::WaveFunction
{

using ChargeDensity::rDM_CD;
using ChargeDensity::tDM_CD;
using ChargeDensity::ρ;
using qchem::Hamiltonian::tHamiltonian;
// tbs_t (the whole composite basis = the cross-irrep view threaded to the dynamic Fock terms) comes from
// qchem.WaveFunction.Types; it is the same BasisSet::tBasisSet<T> the Hamiltonian layer's GetMatrix expects.
using Orbitals::TOrbitals;
using Orbitals::EnergyLevels;
using Orbitals::Orbitals; //Keep this one here, otherwise it interferes with the two previous declarations!
using SCFAccelerators::tSCFIrrepAccelerator;

// Per-irrep wave function, templated on the matrix element type T (rX/cX); IrrepWF is the <double>
// alias (atom/molecule), cIrrepWF the dcmplx (plane-wave / Bloch-irrep) instantiation.
template <class T> class tIrrepWF
{
public:
    using scalar_t=T;   //!< the block's scalar (the composite's blocked step keys the block's F' and solution by it)
    //! \a S: the block's overlap, a share of the basis's one cached S (\c tBasisSet::GetOverlap, user ruling Q1 2026-12-13).
    //! \a las: the block's solver, BORROWED from the run's Blocked_LASolver (stage c1: the spin children of one spatial block share it).
    tIrrepWF(const tobs_t<T>*, ReadOnly<hmat_t<T>> S, const LASolver<T>& las, const Irrep& ,tSCFIrrepAccelerator<T>*, const ChargeDensity::DensityMaker& maker);
    ~tIrrepWF();

    //! Read this block's Fock from the Hamiltonian AT the iteration's density (OOD V1.41) and feed (F, D') to the
    //! accelerator.  \a TRun is the RUN's scalar: \c T for the native path; \c dcmplx for a REAL child inside a complex
    //! run (Step 3c-2: the value's real-block query; itsF comes back real).  Touches only this block's state, so the
    //! blocks of one iteration may run concurrently (tBlocked_WF).
    template <class TRun> void CalculateH(const qchem::Hamiltonian::tHamiltonianAt<TRun>&);
    //! This block's [F',D'] at \a H, measured as the accelerators measure it (\c GradientNorm of \c OrbitalGradient) against the
    //! block's CURRENT D', with no side effect: neither itsF nor the accelerator is touched (a line-search trial's gradient).
    template <class TRun> double GradientNormAt(const qchem::Hamiltonian::tHamiltonianAt<TRun>&) const;
    //! This block's [F,D] roundoff floor (\c tSCFWaveFunction::FDFloor): the transform's bound at the last build's itsF and the current D',
    //! and the terms' own roundoff bound at \a H carried to the same measure.
    //! \a termBound: the Hamiltonian's \c MakeRoundoffBound for this block's spin (keyed by spatial irrep; empty optional = unavailable).
    SCFAccelerators::FDFloor FDFloorAt(const std::optional<tBlockedMatrix<double>>& termBound) const;
    //! Tr D' of the block's CURRENT density: its weight in the stop measure [F,D]_occ (\c SCFAccelerators::BlockShare; OpenWork row 386).
    double TraceDPrime() const {return SCFAccelerators::TraceOf<T>(itsDPrime);}
    //! \name THE BLOCKED STEP (stage c2): the next-orbitals step split at its diagonalisation, so the composite solves every block's F'
    //! in ONE \c Blocked_LASolver::SolveOrtho.  \c DiagonalisingFock() first; then \c TakeDiagonalised with that F''s solution, or
    //! \c SelfStep when it gave nothing (a geodesic).
    //!@{
    std::optional<hmat_t<T>> DiagonalisingFock();
    void                     TakeDiagonalised(const EigenBlock<T>&);
    void                     SelfStep();
    //!@}
    bool                ComputeStep     ()      ; //direct-min: accelerator computes its step
    void                MoveOrbitals    (double t, bool commit)      ; //move to geodesic fraction t
    std::unique_ptr<tDM_CD<T>> MakeChargeDensity() const;   //!< BUILDS it (V1.25: owning return)
    //! BUILDS this block's energy-weighted density W = w Σ_i f_i ε_i c_i c_i^† (\c tWaveFunction::MakeEnergyWeightedDensity), with the
    //! block's irrep weight w, as its charge density carries it.
    hmat_t<T> MakeEnergyWeightedDensity() const;
    const Orbitals*     GetOrbitals     () const;
          Orbitals*     GetOrbitals     ()      ;
    //! Occupy with a given electron count: the POLICY decides the fill (DecideBlockFill -- occupancy rule +
    //! ranking, including the direct minimiser's HeldOccupationPolicy keeping the stored block), the
    //! orbitals execute, and this block accumulates its BZ-weighted −TS into \a pol (V1.11).
    const EnergyLevels& FillOrbitals    (OccupationPolicy<T>& pol, double ne) [[clang::lifetimebound]];
    //! Occupy at a GIVEN chemical potential μ (the global-μ metal fill, doc/GPWPlan1.md item 3): empties, sets
    //! g_i·f_i on THIS block's orbitals at \a mu (plain energy Fermi -- the composite solved μ on bare ε across
    //! the mesh), stores this block's D'/levels and accumulates its −TS into \a pol.  Requires smearing on.
    //! No MOM (a metal fills by energy).
    const EnergyLevels& FillOrbitalsAtMu(OccupationPolicy<T>& pol, double mu) [[clang::lifetimebound]];
    // NB: the MOM machinery (scores, reference capture/adopt/release) and the smearing/MOM configuration
    // are GONE from this class -- they are OccupationPolicy state, keyed by this block's Irrep (V1.11
    // inc 3).  The −TS side-channel (GetEntropyTerm) went with them: each fill accumulates
    // w_k·(−TS_block) into the policy, and the SCFIterator reads the run total from there.

    void                DisplayEigen    () const;
    const Irrep&    GetIrrep        () const [[clang::lifetimebound]] {return itsIrrep;}   // this WF's irrep (the proper map key)
    rvec_t      Get_BS_Diagonal () const;
    //! Occupation-weighted Mulliken gross population per basis function (the basis-usage heat map, doc/GPWPlan1
    //! §1): delegate to the orbitals (which own D) with THIS irrep's AO overlap.  Sum = the irrep's electrons.
    rvec_t      GetBasisPopulations() const {return itsOrbitals->GetBasisPopulations(itsS.Ref());}
    //! My block's function labels, when it names them (an abstract-to-abstract cross-cast to the opt-in face); none otherwise.
    std::optional<std::vector<BasisSet::FunctionLabel>> MakeFunctionLabels() const
    {
        if (const auto* f=dynamic_cast<const BasisSet::FunctionLabels_IBS*>(itsBasisSet))
            if (auto labels=f->MakeFunctionLabels(); !labels.empty()) return labels;   // empty: the block cannot name them after all
        return std::nullopt;
    }

 private:
    tIrrepWF(const tIrrepWF&);

    const tobs_t<T>*         itsBasisSet;
    ReadOnly<hmat_t<T>>      itsS;        //!< the block's overlap (a share of the basis's one cached S)
    const LASolver<T>&       itsLASolver; //!< borrowed: the run's solver for this spatial block
    TOrbitals<T>*            itsOrbitals; //Owned
    Irrep                    itsIrrep;
    EnergyLevels             itsELevels;
    tSCFIrrepAccelerator<T>* itsAccelerator;
    hmat_t<T>                itsDPrime; // DPrime=C'*Cd',  U*D*Ud, D=C*Cd (outer product)
    hmat_t<T>                itsF;
    // (The MOM reference / fill-count / smearing-config members moved to OccupationPolicy -- V1.11 inc 3.)
};

using IrrepWF  = tIrrepWF<double>;
using cIrrepWF = tIrrepWF<dcmplx>;

} //namespace
