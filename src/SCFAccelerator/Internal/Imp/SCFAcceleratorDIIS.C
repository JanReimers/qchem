// FIle: SCFAcceleratorDIIS.C  Direct Inversion of the Iterative Subspace (DIIS) algorithm
module;
#include <cassert>
module qchem.SCFAccelerator.Internal.SCFAcceleratorDIIS;
import std.compat;
import qchem.NanMax;   // NanMax: the error scale must not drop a NaN (D-NAN-SWALLOW-PROD)
import qchem.SCFAccelerator.Internal.SCFIrrepAcceleratorNull;
import qchem.Blaze;
import qchem.Reporting;   // the accelerator files what it was BUILT with, one level into its builder's context
import qchem.FormatGuard;   // FormatGuard
import qchem.Math.DIIS;   // the shared Pulay bordered-solve (Bordered/MinSV/Coefficients) -- serves Fock-DIIS too

namespace qchem::SCFAccelerators
{
using std::cout;
using std::endl;

template <class T> tSCFIrrepAcceleratorDIIS<T>::
tSCFIrrepAcceleratorDIIS(const DIISParams& p,const LASolver<T>* lasb,const Irrep& qns,const rvec_t& cs)
    : itsParams(p)
    , itsIrrep(qns)
    , itsEn(0.0)
    , itsCs(cs)
    , itsLASolver(lasb)
{
    assert(itsLASolver);
};
template <class T> tSCFIrrepAcceleratorDIIS<T>::~tSCFIrrepAcceleratorDIIS()
{

};


template <class T> void tSCFIrrepAcceleratorDIIS<T>::UseFD(const hmat_t<T>& F, const hmat_t<T>& DPrime)
{
    itsFPrime=itsLASolver->Transform(F); // Fprime = Vd*F*V
    assert(itsFPrime.rows()==DPrime.rows());
    assert(itsFPrime.columns()==DPrime.columns());
    itsDPrime=DPrime;
    itsE=OrbitalGradient<T>(itsFPrime, itsDPrime);   // [F',D'] (anti-Hermitian)
    itsEn=GradientNorm<T>(itsE);
    itsShare=BlockShare(itsIrrep, itsEn, TraceOf<T>(itsDPrime));
}

template <class T> typename LASolver<T>::UUd_t tSCFIrrepAcceleratorDIIS<T>::NextOrbitals()
{
    // Fock-extrapolation accelerator: extrapolate F' then diagonalize it.
    return itsLASolver->SolveOrtho(Project());
}

template <class T> hmat_t<T> tSCFIrrepAcceleratorDIIS<T>::Project()
{
    if (itsCs.size()<2)
        return itsFPrime;
    else
    {
        double err=fabs(blazem::sum(itsCs)-1.0);
        if (err>1e-13)
            cout << "Warning: tSCFIrrepAcceleratorDIIS::Project() fabs(Sum(itsCs)-1.0)<>e-13 ." << endl;
        assert(itsCs.size()==itsFPrimes.size());
        // Now do the projection for the Fock matrix (real coefficients * Hermitian F' = Hermitian).
        hmat_t<T> Fproj(itsFPrime.rows(), 0.0) ;
        size_t  i=0;
        for (const auto& f:itsFPrimes) Fproj+=itsCs[i++]*f;
        return Fproj;
    }
}

template <class T> void tSCFIrrepAcceleratorDIIS<T>::Append1()
{
    assert(itsEs.size()==itsFPrimes.size());
    assert(itsEns.size()==itsFPrimes.size());
    itsEs     .push_back(itsE);
    itsEns    .push_back(itsEn);
    itsFPrimes.push_back(itsFPrime);
}
template <class T> void tSCFIrrepAcceleratorDIIS<T>::Purge1()
{
    assert(itsEs.size()==itsFPrimes.size());
    assert(itsEns.size()==itsFPrimes.size());
    itsEns    .pop_front();
    itsEs     .pop_front();
    itsFPrimes.pop_front();
}

//----------------------------------------------------------------------------------------------------------------------------
//
// Non irrep code
//


SCFAcceleratorDIIS::SCFAcceleratorDIIS(const DIISParams& p)
: itsParams(p)
{
    // Cursor-relative, at its own construction (CLAUDE.md "THE RUN REPORT"): the builder opened the context; inert outside a run.
    report::Set("type",          "DIIS");
    report::Set("nProj",         (long)p.Nproj);
    report::Set("engageBelowFD", p.EngageBelowFD);
    report::Set("svTol",         p.SVTol);
    report::Set("svTolRel",      p.SVTolRel);
};

SCFAcceleratorDIIS::~SCFAcceleratorDIIS() {};
// ONE templated body behind the two typed Create overloads (§6): the child is typed by the BLOCK, the
// manager registers only its scalar DIIS_Block face.
template <class T> tSCFIrrepAccelerator<T>* SCFAcceleratorDIIS::CreateT(const LASolver<T>* lasb,const Irrep& qns, int occ)
{
    if (occ>0)
    {
        auto* irrep=new tSCFIrrepAcceleratorDIIS<T>(itsParams,lasb,qns,itsCs);
        itsIrreps.push_back(irrep);
        return irrep;
    }
    else
        return new tSCFIrrepAcceleratorNull<T>(lasb,qns);
}
tSCFIrrepAccelerator<double>* SCFAcceleratorDIIS::Create(const LASolver<double>* lasb,const Irrep& qns, int occ)
{ return CreateT(lasb,qns,occ); }
tSCFIrrepAccelerator<dcmplx>* SCFAcceleratorDIIS::Create(const LASolver<dcmplx>* lasb,const Irrep& qns, int occ)
{ return CreateT(lasb,qns,occ); }

size_t SCFAcceleratorDIIS::GetNProj() const
{
    size_t N=itsIrreps[0]->GetNproj();
#ifdef DEBUG
    for (auto k:itsIrreps) assert(N==k->GetNproj());
#endif
    return N;
}

SCFAcceleratorDIIS::md_t SCFAcceleratorDIIS::BuildB() const
{
    size_t  N=GetNProj();
    rsmat_t Braw(N, 0.0);           // raw error-overlap Bᵢⱼ = Σ_irreps ⟨Eᵢ,Eⱼ⟩ (upper-tri)
    double  scale=0.0;                              // the history's own error scale: max_i ⟨Eᵢ,Eᵢ⟩
    for (size_t  i=0;i<N;i++)
        for (size_t  j=i;j<N;j++)
            for (auto k:itsIrreps) Braw(i,j)+=k->GetError(i,j);
    for (size_t  i=0;i<N;i++) scale=NanMax(scale,double(Braw(i,i)));
    // A NaN error norm is a NaN Fock or density upstream: no prune or extrapolation can act on it, and std::max would have DROPPED it (the
    // history then purged as "exact", or the relative prune blind).  Said here, where it is first seen (D-NAN-SWALLOW-PROD).
    if (std::isnan(scale))
        throw std::runtime_error("SCFAcceleratorDIIS: a NaN in the DIIS error history (an <E_i,E_i> of the "+std::to_string(N)
                                 +" entries) -- the Fock matrix or the density went NaN upstream");
    rsmat_t B=qchem::Math::DIIS::Bordered(Braw);    // the (N+1) bordered Pulay system
    return {B,qchem::Math::DIIS::MinSV(B),scale};
}
// Prune the oldest history entries while B is ill-conditioned by EITHER test: the ABSOLUTE svmin (the
// historical gate -- fires near convergence, where the whole B collapses with |[F,D]|^2), or the RELATIVE
// one (svMin < SVTolRel * scale -- fires on a DEPENDENT history at a plateau, where B's scale stays finite
// and the absolute gate is blind; see DIISParams::SVTolRel for the MnO run-32 measurement that bit).
rsmat_t SCFAcceleratorDIIS::BuildPrunedB(double svmin)
{
    md_t B=BuildB(); //Returns a SMat,double,double struct.
    // scale==0: every stored residual is exactly zero (a one-electron or already-exact run), so nothing in the history is independent.
    while ((B.sv<svmin || B.sv<itsParams.SVTolRel*B.scale || B.scale==0.0) && GetNProj()>=2)
    {
        Purge1(); //Must be a member function for this.
        B=BuildB();
    }
    itsLastSVMin=B.sv;
    return B.B;
}
size_t SCFAcceleratorDIIS::Purge1()
{
    for (auto k:itsIrreps) k->Purge1();
    itsStamps.pop_front();
    return GetNProj();
}
size_t SCFAcceleratorDIIS::Append1()
{
    for (auto k:itsIrreps) k->Append1();
    itsStamps.push_back(itsCalls);
    return GetNProj();
}
std::vector<std::pair<size_t,double>> SCFAcceleratorDIIS::ExtrapolationWeights() const
{
    if (!HasProjection()) return {};
    if (itsCs.size()!=itsStamps.size())
        throw std::logic_error("SCFAcceleratorDIIS::ExtrapolationWeights: "+std::to_string(itsCs.size())+" coefficients for "
                               +std::to_string(itsStamps.size())+" history entries");
    std::vector<std::pair<size_t,double>> w;
    for (size_t i=0;i<itsCs.size();i++) w.emplace_back(itsCalls-itsStamps[i], itsCs[i]);
    return w;
}

bool SCFAcceleratorDIIS::CalculateProjections()
{
    ++itsCalls;
    blazem::clear(itsCs);
    itsEn=0.0;
    bailoutReason="            ";
    if (itsSeedRow)
    {   // SeedRow: an exact resume's first row reads [F,D] ~1e-14 by construction; an entry at that error would carry every later
        // extrapolation's weight.  No entry, and the error reads 0, "no real error yet", as a zero-density start's does.
        itsSeedRow=false;
        bailoutReason="seed row    ";
        return false;
    }
    // A zero error guards two distinct cases: (1) the zero-initial-density first iterations (every
    // channel's [F',D']==0 until it has a density -- atoms rely on this), and (2) a permanently-empty
    // irrep (e.g. A2 for H2O).  We must still BAIL on (1) but SKIP (2), else symmetric molecules
    // never extrapolate.  Discriminator: once any irrep has shown a nonzero error we are "seeded"
    // (past case 1), so from then on an exactly-zero error means a permanently-empty irrep.
    for (auto k:itsIrreps) if (k->GetError()!=0.0) itsSeeded=true;
    for (auto k:itsIrreps)
    {
        double Enk=k->GetError();
        if (Enk==0.0)
        {
            if (itsSeeded) continue;            // permanently-empty irrep: contributes nothing, skip it
            bailoutReason="Enk==0.0    ";       // not yet seeded (zero-density start): must bail
            return false;
        }
        itsEn=WorstIrrep(itsEn, Enk);   // the WORST irrep (was sqrt(sum of squares): user ruling 2026-10-28)
    }
    // cout << "itsEn=" << itsEn << endl;
    if (itsEn>itsParams.EngageBelowFD)
    {
        bailoutReason="FD>EngageBelowFD    ";
        itsStuckCount=0;        //early (pre-DIIS) phase, not "out of steam"
        return false;
    }

    if (Append1()>itsParams.Nproj) Purge1();
    assert(GetNProj()<=itsParams.Nproj);
    if (GetNProj()<2)
    {
        bailoutReason="Nproj<2     ";
        itsStuckCount++;
        return false;
    }

    rsmat_t B=BuildPrunedB(itsParams.SVTol);
    if (B.rows()<=2)
    {
        bailoutReason="B.rows()<=2 ";
        itsStuckCount++;
        return false;
    }

    itsCs=qchem::Math::DIIS::Coefficients(B); //Irreps have a reference to this in order to do the projections.
    itsStuckCount=0;
    return true;
}


void SCFAcceleratorDIIS::ShowLabels(std::ostream& os) const
{
    os << " [F,D]   Nproj    SVMin   Bail   ";
}
void SCFAcceleratorDIIS::ShowConvergence(std::ostream& os) const
{
    qchem::FormatGuard keep(os);
    os << std::scientific << std::setw(7) << std::setprecision(1) << itsEn << " ";
    if (HasProjection())
    {
        os << std::setw(3) << GetNProj() << "    ";
        os << std::scientific << std::setw(7) << std::setprecision(1) << itsLastSVMin.value() << "  ";   // a projection was made, so its SV was read
    }
        else
        os << "                ";
    os << bailoutReason;
}
double SCFAcceleratorDIIS::GetError() const
{

    return itsEn;
}
OccupiedNorm SCFAcceleratorDIIS::GetOccupiedNorm() const
{
    if (itsEn==0.0) return {};   // not measured on this row (seed row, unseeded start): as GetError reads
    OccupiedNorm s;
    for (const DIIS_Block* k : itsIrreps) s+=k->GetOccupiedShare();
    return s;
}

template class tSCFIrrepAcceleratorDIIS<double>;
template class tSCFIrrepAcceleratorDIIS<dcmplx>;

} //namespace
