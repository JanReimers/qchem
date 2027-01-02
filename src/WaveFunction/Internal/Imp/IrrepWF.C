// File: IrrepWF.C  Wave function for one irrep (templated on T; IrrepWF=<double>, cIrrepWF=<dcmplx>).
module;
#include <cassert>
module qchem.WaveFunction.Internal.IrrepWF;
import std.compat;
import qchem.Diagnostics;                     // the ONE diagnostics registry (D-ENV)
import qchem.SCFAccelerator;
import qchem.SCFAccelerator.FDFloor;
import qchem.Orbitals.Factory;
import qchem.Blaze;
import qchem.FormatGuard;   // FormatGuard

namespace qchem::WaveFunction
{

using std::cout;
using std::endl;

template <class T> tIrrepWF<T>::tIrrepWF(const tobs_t<T>* bs, ReadOnly<hmat_t<T>> S, const LASolver<T>& lasb,const Irrep& qns,tSCFIrrepAccelerator<T>* acc,
                                         const ChargeDensity::DensityMaker& maker)
    : itsBasisSet   (bs)
    , itsS          (S)
    , itsLASolver   (lasb)
    , itsOrbitals   (qchem::Orbitals::Factory(bs,std::move(S),qns.ms,maker))
    , itsIrrep      (qns)
    , itsAccelerator(acc)
    , itsDPrime     (lasb.GetOrthoDim(), 0.0)   // ORTHONORMAL D': m=n-k after truncation, not n
{
    assert(itsOrbitals);
    assert(itsAccelerator);
};

template <class T> tIrrepWF<T>::~tIrrepWF()
{
    delete itsOrbitals;
    delete itsAccelerator;
}

// QCHEM_DUMP_H=1: a fingerprint of the Fock/Hamiltonian matrix AS ASSEMBLED, per block per call --
// ||F||, its trace, and its largest imaginary part.  Added for the k=1/4 hunt (doc/Benchmark.md
// footnote 1), where every INPUT matrix is provably smooth in k while the SCF's spectrum jumps: the
// question "is the H the SCF diagonalises the sum of the pieces I can check?" had no readout at all.
// Deliberately a fingerprint and not the matrix: three numbers per call diff cleanly across two runs.
static bool DumpHOn()
{
    // A cache of the environment (QCHEM_DIAGNOSTICS, a fixed input of the process): const after its thread-safe first-use init.
    static const bool on=qchem::Diagnostics::Enabled("dump_h");
    return on;
}
//! \a Fprev: this BLOCK's previous F (its own itsF before the rebuild), null on the first build.
template <class M> static void DumpH(const M& F, const M* Fprev)   // on the MATRIX type: hmat_t<T> is an alias template, so
                                                                   // T is not deducible through it
{
    // The Fock blocks may be built concurrently: one block's three-number line must not interleave with another's.  A mutex is
    // stateless serialisation, per process by nature (std::cout is).
    static std::mutex lock; std::lock_guard<std::mutex> g(lock);
    double fro=0.0, maxIm=0.0; dcmplx tr(0.0);
    for (size_t i=0;i<F.rows();i++)
    {
        tr+=dcmplx(F(i,i));
        for (size_t j=0;j<F.columns();j++)
        { fro+=std::norm(dcmplx(F(i,j))); maxIm=std::max(maxIm,std::abs(std::imag(dcmplx(F(i,j))))); }
    }
    // ALSO the DELTA against this block's previous F: F(iter n) - F(iter n-1) is the
    // density-dependent part (Hartree+XC), which is the piece the 1E gates cannot see.  Its imaginary part
    // is the quantity of interest at complex k: a potential matrix that comes out REAL there has dropped
    // every pair whose Bloch phase is purely imaginary.
    // (Until 2026-11-23 the previous F was a function-local static keyed by SIZE alone, so at several k it diffed one k-block
    // against another; D-MUTABLE-STATICS.)
    double dFro=0.0, dMaxIm=0.0; const bool havePrev = Fprev && Fprev->rows()==F.rows() && Fprev->columns()==F.columns();
    if (havePrev)
        for (size_t i=0;i<F.rows();i++)
            for (size_t j=0;j<F.columns();j++)
            { const dcmplx d=dcmplx(F(i,j))-dcmplx((*Fprev)(i,j));
              dFro+=std::norm(d); dMaxIm=std::max(dMaxIm,std::abs(std::imag(d))); }
    qchem::FormatGuard keep(std::cout);
    std::cout << "[H dump] n=" << F.rows() << "  ||F||=" << std::setprecision(12) << std::sqrt(fro)
              << "  Tr=" << std::real(tr) << "  maxIm=" << maxIm;
    if (havePrev) std::cout << "   | dV=F-Fprev: ||dV||=" << std::sqrt(dFro) << "  maxIm(dV)=" << dMaxIm;
    std::cout << std::endl;
}

// DIAGNOSTIC fd_measures (OpenWork row 386, lane H 2026-12-21): per Fock build, this block's [F',D'] beside the candidate INTENSIVE
// measures, so a size / basis / k series can be read off one run.  In the pseudo-canonical basis of D' (occupied = eigenvalue above half
// the largest; the occ-occ and virt-virt blocks of F' diagonalised), F_vo: its Frobenius norm, its largest element, and the largest Newton
// rotation |F_ai|/(e_a - e_i).  Integer fills only (a smeared D' splits at half the largest occupation).  Never changes a number.
static bool FDMeasuresOn()
{
    // A cache of the environment (QCHEM_DIAGNOSTICS, a fixed input of the process): const after its thread-safe first-use init.
    static const bool on=qchem::Diagnostics::Enabled("fd_measures");
    return on;
}
template <class T> static hmat_t<T> HermPart(const mat_t<T>& B)
{
    const size_t n=B.rows();
    hmat_t<T> H(n);
    for (size_t i=0;i<n;i++)
        for (size_t j=0;j<=i;j++)
            H(i,j)=0.5*(B(i,j)+blazem::conj(B(j,i)));
    return H;
}
template <class T> static void FDMeasures(const hmat_t<T>& Fp, const hmat_t<T>& Dp, const Irrep& irrep)
{
    const size_t n=Dp.rows();
    if (n==0) return;
    rvec_t occ; mat_t<T> U;
    blazem::eigen(Dp, occ, U);                                   // ascending: the occupied orbitals are the last
    double nmax=0.0; for (double x : occ) nmax=std::max(nmax,x);
    size_t no=0; for (double x : occ) if (x>0.5*nmax) no++;
    const double comm=SCFAccelerators::GradientNorm<T>(SCFAccelerators::OrbitalGradient<T>(Fp, Dp));
    qchem::FormatGuard keep(cout);
    cout << std::scientific << std::setprecision(4) << "[fd_measures] " << irrep.Label() << " n=" << n << " nocc=" << no << " g=" << nmax << " comm=" << comm;
    if (no==0 || no==n || nmax<1e-12) {cout << " fro=0 max=0 newton=0" << endl; return;}
    const size_t nv=n-no;
    const mat_t<T> Ft=blazem::ctrans(U)*Fp*U;                    // columns 0..nv-1 virtual, nv..n-1 occupied
    rvec_t ev, eo; mat_t<T> Rv, Ro;
    blazem::eigen(HermPart<T>(blazem::submatrix(Ft,0 ,0 ,nv,nv)), ev, Rv);
    blazem::eigen(HermPart<T>(blazem::submatrix(Ft,nv,nv,no,no)), eo, Ro);
    const mat_t<T> Fvo=blazem::ctrans(Rv)*blazem::submatrix(Ft,0,nv,nv,no)*Ro;
    double fro2=0.0, mx=0.0, newton=0.0;
    for (size_t a=0;a<nv;a++)
        for (size_t i=0;i<no;i++)
        {
            const double f=std::abs(Fvo(a,i));
            fro2+=f*f; mx=std::max(mx,f);
            const double gap=ev[a]-eo[i];
            newton=std::max(newton, gap>1e-8 ? f/gap : std::numeric_limits<double>::infinity());
        }
    cout << " fro=" << std::sqrt(fro2) << " max=" << mx << " newton=" << newton << " homo=" << eo[no-1] << " lumo=" << ev[0] << endl;
}

template <class T> template <class TRun> void tIrrepWF<T>::CalculateH(const qchem::Hamiltonian::tHamiltonianAt<TRun>& H)
{
    assert(itsOrbitals);
    if constexpr (std::is_same_v<T,TRun>)
    {
        const bool dump=DumpHOn();
        const auto Fprev = dump && itsF.rows()>0 ? std::optional<std::remove_cvref_t<decltype(itsF)>>(itsF) : std::nullopt;   // a copy only under dump_h
        itsF=H.MakeMatrix(itsBasisSet,itsIrrep.ms); //Hamiltonian or Fock matrix in the non-orthogonal basis.
        if (dump) DumpH(itsF, Fprev ? &*Fprev : nullptr);
    }
    else
    {
        // The REAL child's Fock build inside a COMPLEX run (Step 3c-2): the value's real-block query -- the fold over
        // the terms' real-block capabilities.  itsF is hmat_t<double>; everything downstream (the accelerator child,
        // the eigensolve, C/D) is already real.
        static_assert(std::is_same_v<T,double> && std::is_same_v<TRun,dcmplx>, "a complex child inside a real-faced run is impossible");
        itsF=H.MakeMatrix(itsBasisSet,itsIrrep.ms);
    }
    if (FDMeasuresOn()) FDMeasures<T>(itsLASolver.Transform(itsF), itsDPrime, itsIrrep);
    itsAccelerator->UseFD(itsF,itsDPrime); //Feed non-ortho F into the accelerator with the (orthogonal-basis) density matrix.
}
template <class T> template <class TRun> double tIrrepWF<T>::GradientNormAt(const qchem::Hamiltonian::tHamiltonianAt<TRun>& H) const
{
    assert(itsOrbitals);
    // The same read as CalculateH (a real child inside a complex run takes the value's real-block query), then the accelerators'
    // own measure: F' = V^dag F V, the Frobenius norm of [F',D'].
    const auto F=H.MakeMatrix(itsBasisSet,itsIrrep.ms);
    return SCFAccelerators::GradientNorm<T>(SCFAccelerators::OrbitalGradient<T>(itsLASolver.Transform(F), itsDPrime));
}
template <class T> SCFAccelerators::FDFloor tIrrepWF<T>::FDFloorAt(const std::optional<tBlockedMatrix<double>>& termBound) const
{
    assert(itsOrbitals);
    if (itsF.rows()==0) throw std::logic_error("tIrrepWF::FDFloorAt: no Fock built yet (the floor is read at the last CalculateH's F)");
    const size_t m=itsLASolver.GetOrthoDim();
    mat_t<T> I(m,m,T(0)); for (size_t i=0;i<m;i++) I(i,i)=T(1);
    const mat_t<T> V=itsLASolver.BackTransform(I);
    const rmat_t absV=SCFAccelerators::AbsOf<T>(V), absD=SCFAccelerators::AbsOf<T>(itsDPrime);
    SCFAccelerators::FDFloor f;
    f.rigorousT=SCFAccelerators::RoundoffGamma(2.0*double(V.rows()))*SCFAccelerators::PropagatedFockBound(absV, SCFAccelerators::AbsOf<T>(itsF), absD);
    if (!termBound) f.contractionBounded=false;
    else if (const Irrep key(Spin::None, itsIrrep.sym); termBound->Has(key))   // spatial key, as the HF terms key their blocks
        f.rigorousJK=SCFAccelerators::PropagatedFockBound(absV, rmat_t((*termBound)[key].Ref()), absD);
    return f;
}
template double tIrrepWF<double>::GradientNormAt<double>(const qchem::Hamiltonian::tHamiltonianAt<double>&) const;
template double tIrrepWF<dcmplx>::GradientNormAt<dcmplx>(const qchem::Hamiltonian::tHamiltonianAt<dcmplx>&) const;
template double tIrrepWF<double>::GradientNormAt<dcmplx>(const qchem::Hamiltonian::tHamiltonianAt<dcmplx>&) const;
template void tIrrepWF<double>::CalculateH<double>(const qchem::Hamiltonian::tHamiltonianAt<double>&);
template void tIrrepWF<dcmplx>::CalculateH<dcmplx>(const qchem::Hamiltonian::tHamiltonianAt<dcmplx>&);
template void tIrrepWF<double>::CalculateH<dcmplx>(const qchem::Hamiltonian::tHamiltonianAt<dcmplx>&);

//----------------------------------------------------------------------------
//
//  This function will create unoccupied orbtials.
//
// THE BLOCKED STEP (stage c2): the accelerator's NextOrbitals, with the diagonalisation done by the composite for every block at once:
// DIIS extrapolates F' and the composite diagonalizes it; a direct minimizer (GDM) rotates the current orbitals along the Grassmann manifold.
template <class T> std::optional<hmat_t<T>> tIrrepWF<T>::DiagonalisingFock()
{
    return itsAccelerator->DiagonalisingFock();
}
template <class T> void tIrrepWF<T>::TakeDiagonalised(const EigenBlock<T>& b)
{
    assert(itsOrbitals);
    const typename LASolver<T>::UUd_t t{b.C, b.Cprime, b.e};
    itsAccelerator->AdoptDiagonalised(t);
    itsOrbitals->UpdateOrbitals(std::get<0>(t), std::get<1>(t), std::get<2>(t));
}
template <class T> void tIrrepWF<T>::SelfStep()
{
    assert(itsOrbitals);
    auto [U,Up,e]=itsAccelerator->SelfStep();
    itsOrbitals->UpdateOrbitals(U,Up,e);
}

// Direct-minimization: ask the accelerator to compute its step (false in the seed step).
template <class T> bool tIrrepWF<T>::ComputeStep()
{
    assert(itsOrbitals);
    return itsAccelerator->ComputeStep();
}
// Direct-minimization: move the orbitals to geodesic fraction t (commit=false is a trial).
template <class T> void tIrrepWF<T>::MoveOrbitals(double t, bool commit)
{
    assert(itsOrbitals);
    auto [U,Up,e]=itsAccelerator->OrbitalsAt(t,commit);
    itsOrbitals->UpdateOrbitals(U,Up,e);
}
//
//  Now populate the orbitals with electrons, consulting the run's occupation policy (V1.11 inc 3).
//
template <class T> const EnergyLevels& tIrrepWF<T>::FillOrbitals(OccupationPolicy<T>& pol, double ne)
{
    // Empty first: the aufbau occupation can shift between iterations, and TakeElectrons only
    // overwrites the orbitals it fills (leaving stale occupation on the rest).
    for (auto o:itsOrbitals->Iterate()) o->Empty();
    // WITHIN-IRREP MOM (doc/GPWPlan §0b″): when enabled and a reference occupied subspace exists (from a
    // previous iteration), occupy by MAX OVERLAP onto it instead of lowest-energy -- so a diving diffuse
    // virtual cannot be aufbau-captured (the NaF Γ occupation swap).  The crystal fills each k-block via
    // THIS path (fixed per-irrep EC), so this is where its MOM lives (the molecular cross-irrep aufbau is
    // in tBlocked_WF::FillReservoirRanked).  Reference is (re)captured at the end for the next iteration.
    // Delayed IMOM (SCFParams::UseMOM/MOMStartIter, on the policy): use MOM only AFTER a reference
    // has been locked (past the settling delay); before that, plain aufbau so the SCF descends to the fixed point.
    // FERMI SMEARING (doc/GPWPlan1.md 4b) takes precedence when on: solve μ per block by bisection on
    // Σg_i f_i=ne, fill fractionally, and keep the Mermin −TS for the free-energy gate.  It cures the
    // near-gapless occupation FLAPPING (NaF Ecut=160) that MOM (an occupied-subspace pin) cannot -- the
    // frontier here IS near-degenerate, so no integer configuration is stable; the fractional fill is.
    // (This solves THIS block's OWN μ -- the insulator / Γ path; a metal solves ONE μ across the mesh via
    // the composite's shared-μ reservoir fill -> FillOrbitalsAtMu, doc/GPWPlan1.md item 3.)
    // (No held-fill branch: the direct minimiser passes a HeldOccupationPolicy whose DecideBlockFill IS the
    //  stored-order fill, which adds no −TS of its own (the last real fill's stands: OccupationPolicy::BeginFill), and whose capture is a no-op --
    //  V1.11 inc 5.  One flow, the policy decides.)
    const bool haveRef = pol.UseMOM() && pol.HasReference(itsIrrep);
    // MOM SCORE SEPARATION (QCHEM_MOM_SCORES=1): the two MOM paths use the reference DIFFERENTLY, and which
    // one can discriminate depends on a property of the scores that nothing else reports.  The cold path RANKS
    // by s (any separation, however small, decides the fill); the smeared path SHIFTS by Λ(1−s)² (only a
    // separation worth more than Λ in ENERGY decides anything).  So when a run holds its configuration cold
    // but collapses under masked Fermi, the question is whether the scores separate at all -- printed here as
    // the sorted head of s with the cut at ne, once per fill, for the caller to read against Λ.  Off by
    // default, zero cost.
    if (haveRef && qchem::Diagnostics::Enabled("mom_scores"))
    {
        rvec_t s=pol.Scores(itsIrrep,*itsOrbitals);
        // Copy by INDEX, not by iterator range: a std::vector range ctor needs std::distance, and the
        // exported Blaze iterator op== is not visible to it (the documented qchem.Blaze/std interop gotcha).
        std::vector<double> sorted(s.size());
        for (size_t i=0;i<s.size();++i) sorted[i]=s[i];
        std::sort(sorted.begin(),sorted.end(),std::greater<double>());
        const size_t n=std::min<size_t>(sorted.size(), (size_t)ne+3);
        cout<<"[MOM scores] spin "<<(itsIrrep.ms==Spin::Down?"dn":"up")<<" ne="<<ne<<" s(sorted):";
        for (size_t i=0;i<n;++i) cout<<(i==(size_t)ne?" |":" ")<<sorted[i];
        cout<<"   (cut gap s["<<(size_t)ne-1<<"]-s["<<(size_t)ne<<"]="
            <<((size_t)ne<sorted.size() ? sorted[(size_t)ne-1]-sorted[(size_t)ne] : 0.0)<<")"<<endl;
    }
    // THE fill (V1.11 inc 4): the POLICY decides the occupancy rule + ranking (the §5b two-axis product,
    // incl. the MOM-masked-Fermi Λ(1−s)² shift and its calibration lore -- see DecideBlockFill); the
    // orbitals execute.  This 4-way branch used to live here.
    {
        auto r=itsOrbitals->Fill(pol.DecideBlockFill(itsIrrep,*itsOrbitals,ne));
        pol.AccumulateEntropy(itsIrrep.sym->GetWeight()*r.minusTS);  // Σ_k w_k(−TS_k), beside the BZ-weighted E
        itsDPrime=std::move(r.DPrime);
        assert(r.electronsLeft==0.0); //enough orbitals to take all electrons; if not the basis set is too small.
        // GPW_METALTRACE: report THIS block's own μ, so a constrained (fixed nUp/nDn) run is as legible as a
        // shared-reservoir one.  Δμ between the channels is the diagnostic: two μ are the Lagrange multipliers
        // of the two count constraints, so their difference is the force the constraint is holding -- and for
        // a collinear AFM at nUp=nDn it must VANISH, since the sublattice-exchanging spin flip makes the two
        // spectra unitarily equivalent.  NB only sharp under FRACTIONAL occupations; with integer fills μ is
        // pinned no better than the channel's HOMO-LUMO gap.
        if (pol.SmearingkT()>0.0 && qchem::Diagnostics::Enabled("metal_trace"))
            std::cout<<"[fill]   block="<<itsIrrep.Label()<<" ne="<<ne<<" kT="<<pol.SmearingkT()
                     <<" OWN μ="<<itsOrbitals->GetChemicalPotential().value()<<std::endl;
    }

    // List of energy levels.  Degenerate levels should get merged.
    itsELevels.clear();
    for (auto o:itsOrbitals->Iterate())
        itsELevels.insert(qchem::Orbitals::EnergyLevel(o));

    // IMOM (Initial MOM): the policy captures the reference ONCE, after the settling delay, from the (now
    // physical) occupied subspace, then holds it FIXED for the rest of the run.  Capturing too early (the
    // raw seed, mid-transient) locks onto garbage (measured: +5 Ha states occupied, −112 Ha empty); running
    // MOM (re-capturing every iteration) DRIFTS and a spike corrupts the reference.  A fixed, physical
    // reference keeps the diving diffuse virtual (low overlap with {F 2s, F 2p}) OUT of the occupied set.
    pol.OnBlockFilled(itsIrrep,*itsOrbitals);   // R2.21: one hook -- clock + the ranking's capture-if-due
    return itsELevels;
}

// Occupy at a GIVEN μ -- the per-block half of the global-μ metal fill (doc/GPWPlan1.md item 3).  The composite
// solved ONE μ over the whole mesh (Σ_k w_k Σ_i g_i f_i = N_total) and calls this on each block so charge
// sloshes between k-points.  Same empties/levels bookkeeping as FillOrbitals(ne), but SETS occupations at the
// shared μ instead of solving this block's own.  Plain energy Fermi (no MOM eShift: the μ was solved on bare ε).
template <class T> const EnergyLevels& tIrrepWF<T>::FillOrbitalsAtMu(OccupationPolicy<T>& pol, double mu)
{
    assert(pol.SmearingkT()>0.0 && "FillOrbitalsAtMu is a smeared (metal) path -- SmearingkT must be > 0");
    for (auto o:itsOrbitals->Iterate()) o->Empty();
    qchem::BlockFill f; f.rule=qchem::BlockFill::Rule::SmearedAtMu; f.mu=mu; f.smearing=pol.SmearingFunction();
    auto r=itsOrbitals->Fill(f);
    pol.AccumulateEntropy(itsIrrep.sym->GetWeight()*r.minusTS);
    itsDPrime=std::move(r.DPrime);
    itsELevels.clear();
    for (auto o:itsOrbitals->Iterate())
        itsELevels.insert(qchem::Orbitals::EnergyLevel(o));
    pol.CountFill(itsIrrep);
    return itsELevels;
}

// (MOMScores / CaptureMOMReference / AdoptMOMReference moved to OccupationPolicy -- V1.11 inc 3: the
//  policy owns the reference state, so it owns the operations that touch it.)

template <class T> std::unique_ptr<tDM_CD<T>> tIrrepWF<T>::MakeChargeDensity() const
{
    assert(itsOrbitals);
    return itsOrbitals->MakeChargeDensity();
}

// W = w Σ_i f_i ε_i c_i c_i^† on the upper triangle, orbital by orbital (the molecular facade's loop, which this replaces, bit for bit).  The
// diagonal of a complex block is the real part of the same product (a Hermitian matrix holds a real diagonal).  An orbital with f ε = 0
// adds nothing.
template <class T> hmat_t<T> tIrrepWF<T>::MakeEnergyWeightedDensity() const
{
    assert(itsOrbitals);
    const size_t n=itsBasisSet->GetNumFunctions();
    hmat_t<T> W(n);
    for (size_t a=0;a<n;a++) for (size_t b=a;b<n;b++) W(a,b)=T(0.0);
    for (const auto* o : itsOrbitals->template Iterate<qchem::Orbitals::TOrbital<T>>())
    {
        const double f=o->GetOccupation()*o->GetEigenEnergy();
        if (f==0.0) continue;
        const vec_t<T>& c=o->GetCoeff();
        if (c.size()!=n) throw std::logic_error("tIrrepWF::MakeEnergyWeightedDensity: an orbital's coefficient count differs from its block's size");
        for (size_t a=0;a<n;a++)
        {
            if constexpr (std::is_same_v<T,double>) { for (size_t b=a;b<n;b++) W(a,b)+=f*c[a]*c[b]; }
            else
            {
                W(a,a)+=std::real(f*c[a]*std::conj(c[a]));
                for (size_t b=a+1;b<n;b++) W(a,b)+=f*c[a]*std::conj(c[b]);
            }
        }
    }
    const double w=itsIrrep.sym->GetWeight();   // as TOrbitals::MakeChargeDensity weights the density matrix
    if (w!=1.0) W=hmat_t<T>(w*W);
    return W;
}

template <class T> const Orbitals* tIrrepWF<T>::GetOrbitals() const
{
    assert(itsOrbitals);
    return itsOrbitals;
}
template <class T> Orbitals* tIrrepWF<T>::GetOrbitals()
{
    assert(itsOrbitals);
    return itsOrbitals;
}

template <class T> rvec_t tIrrepWF<T>::Get_BS_Diagonal() const
{
    return itsLASolver.Get_BS_Diagonal();
}

template <class T> void tIrrepWF<T>::DisplayEigen() const
{
    itsELevels.Report(std::cout);
}

template class tIrrepWF<double>;
template class tIrrepWF<dcmplx>;

} //namespace
