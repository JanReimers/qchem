// File: ExactIrrepCD.C  Exact implementation of the charged density.
module;
#include <cassert>
#include <stdlib.h>

module qchem.ChargeDensity.Imp.IrrepCD;
import std.compat;
import qchem.NanMax;                          // NanMax: the Δρ gate must not drop a NaN element (D-NAN-SWALLOW-PROD)
import qchem.Diagnostics;                     // the ONE diagnostics registry (D-ENV)
import qchem.Reporting;                       // report::Accumulate: the factored route's health (E-c)
import qchem.Symmetry;
import qchem.Blaze;
import qchem.Parallel;                         // InnerThreads(): the batch op() threads over its point chunks
import qchem.BasisSet.Orbital_DFT_IBS;   // cast the basis UP to the G-space capability (dcmplx path)
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where
import qchem.BasisSet.IrrepFold;         // IrrepFoldForward: the density of a block with partners is its parent's
import qchem.BasisSet.IrrepFoldRecord;   // MakePairWeights + the IrrepFold face: a block's D as pair weights (V-BLOCK-DENSITY-SEAL)

namespace qchem::ChargeDensity
{

// The density-freshness serial source (Version()) now lives in qchem.ChargeDensity as a SINGLE shared
// counter (NextDensityVersion): every density kind must draw from the same global clock or their serials
// collide across kinds and a dynamic term reuses a stale cached matrix (see the module doc + the SAD seed
// types NumericCD/SeedCD, which also stamp from it).

typedef Vector3D<std::complex<double> > Vec3;

rvec3_t  GradientContraction(const vec_t<rvec3_t >&, const vec_t<double>&, const rsmat_t&);
// rvec3_t  GradientContraction(const Vector<Vec3 >&, const Vector<std::complex<double> >&, const smat_t<std::complex<double> >&);

//------------------------------------------------------------------------------------
//
//  Construction zone.
//
template <class T> IrrepCD_Core<T>::IrrepCD_Core()
    : itsVersion(NextDensityVersion())
{};

template <class T> IrrepCD_Core<T>::IrrepCD_Core(DenSMat D,const tobs_t<T>* theBasisSet,ReadOnly<hmat_t<T>> S,Irrep qns)
    : itsDensityMatrix(std::move(D))
    , itsBasisSet(theBasisSet)
    , itsS(std::move(S))
    , itsSpin(qns.ms)
    , itsIrrep(qns)
    , itsVersion(NextDensityVersion())
{
    assert(itsBasisSet);
    if (itsS.Ref().rows()!=itsBasisSet->GetNumFunctions())
        throw std::logic_error("IrrepCD: the overlap handed in is not this block's ("+std::to_string(itsS.Ref().rows())+" functions, the block has "
                               +std::to_string(itsBasisSet->GetNumFunctions())+")");
};

template <class T> bool IrrepCD_Core<T>::IsZero() const
{
    // return max(abs(itsDensityMatrix))==0.0;
    return blazem::isZero(itsDensityMatrix);
}


//-----------------------------------------------------------------------------
//
//  Total energy terms for a charge density.
//
void FiniteIrrepCD::AccumulateDirect(rsmat_t& Jii) const
{
    const rohfbs_t* bs=&RequireFace<rohfbs_t>(itsBasisSet, "IrrepCD::AccumulateDirect", "basis "+itsBasisSet->GetID());
    if (!IsZero()) bs->AccumulateDirect(Jii,itsDensityMatrix,bs);   // diagonal: this block's basis on both sides
}

void FiniteIrrepCD::AccumulateExchange(rsmat_t& Kii) const
{
    const rohfbs_t* bs=&RequireFace<rohfbs_t>(itsBasisSet, "IrrepCD::AccumulateExchange", "basis "+itsBasisSet->GetID());
    if (!IsZero()) bs->AccumulateExchange(Kii,itsDensityMatrix,bs);
}

// One canonical irrep pair (this=i, other=j, i<=j) scattered into both irreps' Coulomb blocks.  This is the
// SOLE entry point the composite loops over (i<=j, so the DIAGONAL i==j lands here too): when other IS this
// (the self-pair) there is no bra-ket partner, so it collapses to a single localized contraction --
// ScatterBoth on the diagonal would add J.D + J^T.D = 2 J.D (the block is bra-ket symmetric).  Off-diagonal:
// the partner density is reached by a same-class cast (the leaf<->leaf idiom used by MixIn /
// GetChangeFrom); both empty -> nothing to build; the basis fetches ONLY the canonical J(i,j) block, so
// J(j,i) is never materialized.
template <class Leaf> void IrrepCD_HFPair<Leaf>::AccumulateDirectBoth(rsmat_t& Ji, rsmat_t& Jj, const tHF_Pair_CD<double>& other) const
{
    if (&other==this) { self().AccumulateDirect(Ji); return; }  // diagonal self-pair: single-block contraction
    // V1.8: no cast to the partner's concrete type.  We hand IT our block and let it finish with its own --
    // the contraction belongs to the BASIS, and a partner's only job is to present its matrix to that
    // routine.  Asking "give me your density matrix" would have reintroduced the getter IrrepCD is
    // deliberately without (CLAUDE.md cites this very class).
    const rohfbs_t* bs_i=&RequireFace<rohfbs_t>(self().itsBasisSet, "IrrepCD::AccumulateDirectBoth", "basis "+self().itsBasisSet->GetID());
    other.CompleteDirectPair(Ji,Jj,self().itsDensityMatrix,bs_i);
}

// The partner's half: our own block completes the caller's pair.  Ji/Jj and Di/bs_i belong to the CALLER
// (irrep i); this object is irrep j.  The zero pre-screen lives here because only now are both blocks known.
template <class Leaf> void IrrepCD_HFPair<Leaf>::CompleteDirectPair(rsmat_t& Ji, rsmat_t& Jj, const rsmat_t& Di,
                                                    const BasisSet::Orbital_HF_IBS<double>* bs_i) const
{
    if (blazem::isZero(Di) && self().IsZero()) return;          // both empty: nothing to build
    const rohfbs_t* bs_j=&RequireFace<rohfbs_t>(self().itsBasisSet, "IrrepCD::CompleteDirectPair", "basis "+self().itsBasisSet->GetID());
    bs_i->AccumulateDirectBoth(Ji,Jj,Di,self().itsDensityMatrix,bs_j);
}

// The pullback twins (GeometryOptimizationPlan §13.2): the same hand-over as the contraction -- our block to the partner, the partner's
// block to the basis -- for EVERY ordered pair, the diagonal included (Σ D^i D^i ∂(..) is its own pair; there is no bra-ket fusion to undo).
template <class Leaf> rvec3vec_t IrrepCD_HFPair<Leaf>::DirectPullbackWith(const tHF_Pair_CD<double>& other, const Structure* st) const
{
    const rohfbs_t* bs_i=dynamic_cast<const rohfbs_t*>(self().itsBasisSet);
    if (!bs_i) throw std::logic_error("IrrepCD::DirectPullbackWith: this block's basis has no HF contraction face");
    return other.CompleteDirectPullback(self().itsDensityMatrix, bs_i, st);
}
template <class Leaf> rvec3vec_t IrrepCD_HFPair<Leaf>::ExchangePullbackWith(const tHF_Pair_CD<double>& other, const Structure* st) const
{
    const rohfbs_t* bs_i=dynamic_cast<const rohfbs_t*>(self().itsBasisSet);
    if (!bs_i) throw std::logic_error("IrrepCD::ExchangePullbackWith: this block's basis has no HF contraction face");
    return other.CompleteExchangePullback(self().itsDensityMatrix, bs_i, st);
}
template <class Leaf> rvec3vec_t IrrepCD_HFPair<Leaf>::CompleteDirectPullback(const rsmat_t& Di, const BasisSet::Orbital_HF_IBS<double>* bs_i,
                                                                             const Structure* st) const
{return CompletePullback(Di, bs_i, st, false);}
template <class Leaf> rvec3vec_t IrrepCD_HFPair<Leaf>::CompleteExchangePullback(const rsmat_t& Di, const BasisSet::Orbital_HF_IBS<double>* bs_i,
                                                                               const Structure* st) const
{return CompletePullback(Di, bs_i, st, true);}
template <class Leaf> rvec3vec_t IrrepCD_HFPair<Leaf>::CompletePullback(const rsmat_t& Di, const BasisSet::Orbital_HF_IBS<double>* bs_i,
                                                                       const Structure* st, bool exchange) const
{
    if (!st) throw std::invalid_argument("IrrepCD: a geometry pullback needs the structure");
    if (blazem::isZero(Di) || self().IsZero()) return rvec3vec_t(st->GetNumAtoms(), rvec3_t(0,0,0));   // bilinear: either empty gives zero
    const rohfbs_t* bs_j=dynamic_cast<const rohfbs_t*>(self().itsBasisSet);
    if (!bs_j) throw std::logic_error("IrrepCD::CompletePullback: this block's basis has no HF contraction face");
    const auto r = exchange ? bs_i->MakeExchangePullback(Di, self().itsDensityMatrix, bs_j, st)
                            : bs_i->MakeDirectPullback  (Di, self().itsDensityMatrix, bs_j, st);
    if (!r) throw std::logic_error("IrrepCD: "+r.Error().why+" (the HF term's MissingdE_dR() names it before a force is asked)");
    return *r;
}

// --- V1.31 whole-system route ---------------------------------------------------------------------------
// The basis answers whether it has one; this block only has to fold its own density up to the AO space.  The
// SLICE back down needs no density, so the composite drives that through the basis face directly.
const BasisSet::WholeSystemFock_IBS<double>* FiniteIrrepCD::WholeSystemFock() const
{
    return dynamic_cast<const BasisSet::WholeSystemFock_IBS<double>*>(itsBasisSet);
}

void FiniteIrrepCD::AddAODensity(rsmat_t& Dao) const
{
    const BasisSet::WholeSystemFock_IBS<double>* ws=WholeSystemFock();
    assert(ws && "IrrepCD::AddAODensity: this block's basis has no whole-system Fock route");
    if (!IsZero()) ws->AddAODensity(Dao,itsDensityMatrix);
}

// Exchange counterpart (see AccumulateDirectBoth): diagonal -> single AccumulateExchange, else the canonical
// Exchange block is fetched once.
template <class Leaf> void IrrepCD_HFPair<Leaf>::AccumulateExchangeBoth(rsmat_t& Ki, rsmat_t& Kj, const tHF_Pair_CD<double>& other) const
{
    if (&other==this) { self().AccumulateExchange(Ki); return; }  // diagonal self-pair: single-block contraction
    const rohfbs_t* bs_i=&RequireFace<rohfbs_t>(self().itsBasisSet, "IrrepCD::AccumulateExchangeBoth", "basis "+self().itsBasisSet->GetID());
    other.CompleteExchangePair(Ki,Kj,self().itsDensityMatrix,bs_i);
}

template <class Leaf> void IrrepCD_HFPair<Leaf>::CompleteExchangePair(rsmat_t& Ki, rsmat_t& Kj, const rsmat_t& Di,
                                                      const BasisSet::Orbital_HF_IBS<double>* bs_i) const
{
    if (blazem::isZero(Di) && self().IsZero()) return;
    const rohfbs_t* bs_j=&RequireFace<rohfbs_t>(self().itsBasisSet, "IrrepCD::CompleteExchangePair", "basis "+self().itsBasisSet->GetID());
    bs_i->AccumulateExchangeBoth(Ki,Kj,Di,self().itsDensityMatrix,bs_j);
}

// THE ROUNDOFF-BOUND TWINS (OpenWork row 381; user ruling 2026-12-20): the same hand-over as the contraction, with magnitudes.  The
// diagonal pair hands the basis this block on both sides (cd == this: only Ji is fed).  Both blocks empty: nothing to add, and that is
// an answer (true), not an unavailable bound.
template <class Leaf> bool IrrepCD_HFPair<Leaf>::AccumulateDirectBoundBoth(rsmat_t& Ji, rsmat_t& Jj, const tHF_Pair_CD<double>& other) const
{
    const rohfbs_t* bs_i=&RequireFace<rohfbs_t>(self().itsBasisSet, "IrrepCD::AccumulateDirectBoundBoth", "basis "+self().itsBasisSet->GetID());
    const rsmat_t absDi=blazem::abs(self().itsDensityMatrix);
    if (&other==this) return self().IsZero() || bs_i->AccumulateDirectBoundBoth(Ji,Ji,absDi,absDi,bs_i);
    return other.CompleteDirectBoundPair(Ji,Jj,absDi,bs_i);
}
template <class Leaf> bool IrrepCD_HFPair<Leaf>::AccumulateExchangeBoundBoth(rsmat_t& Ki, rsmat_t& Kj, const tHF_Pair_CD<double>& other) const
{
    const rohfbs_t* bs_i=&RequireFace<rohfbs_t>(self().itsBasisSet, "IrrepCD::AccumulateExchangeBoundBoth", "basis "+self().itsBasisSet->GetID());
    const rsmat_t absDi=blazem::abs(self().itsDensityMatrix);
    if (&other==this) return self().IsZero() || bs_i->AccumulateExchangeBoundBoth(Ki,Ki,absDi,absDi,bs_i);
    return other.CompleteExchangeBoundPair(Ki,Kj,absDi,bs_i);
}
template <class Leaf> bool IrrepCD_HFPair<Leaf>::CompleteDirectBoundPair(rsmat_t& Ji, rsmat_t& Jj, const rsmat_t& absDi,
                                                                         const BasisSet::Orbital_HF_IBS<double>* bs_i) const
{
    if (blazem::isZero(absDi) && self().IsZero()) return true;
    const rohfbs_t* bs_j=&RequireFace<rohfbs_t>(self().itsBasisSet, "IrrepCD::CompleteDirectBoundPair", "basis "+self().itsBasisSet->GetID());
    return bs_i->AccumulateDirectBoundBoth(Ji,Jj,absDi,blazem::abs(self().itsDensityMatrix),bs_j);
}
template <class Leaf> bool IrrepCD_HFPair<Leaf>::CompleteExchangeBoundPair(rsmat_t& Ki, rsmat_t& Kj, const rsmat_t& absDi,
                                                                           const BasisSet::Orbital_HF_IBS<double>* bs_i) const
{
    if (blazem::isZero(absDi) && self().IsZero()) return true;
    const rohfbs_t* bs_j=&RequireFace<rohfbs_t>(self().itsBasisSet, "IrrepCD::CompleteExchangeBoundPair", "basis "+self().itsBasisSet->GetID());
    return bs_i->AccumulateExchangeBoundBoth(Ki,Kj,absDi,blazem::abs(self().itsDensityMatrix),bs_j);
}

//------------------------------------------------------------------------------
//
//  Required by fitting routines.
//
// AO density-fit projection <rho|c> = Sum_ab D_ab <ab|c>: the molecular lineage of ρ::Project.
// The periodic density is NOT a ProjectedDensity_AO and does not inherit this leaf at all, so there is
// nothing to guard: V1.32 removed the if-constexpr along with the template parameter it tested.
Projections FiniteIrrepCD::Project(const BasisSet::PairProjector<double>& p) const
{
    if (this->IsZero()) return p.Zero();
    // R1.0q (2026-09-19), the analytic instance of the pattern IrrepCD_Core::ProjectOnto already runs on the
    // periodic route: ask the projector for the FORWARD of this block, then contract MY D into it.  What
    // crosses is D -- which this class owns -- and what stays inside the integrator is the basis's own
    // <ab|c> tensor.  This method used to fetch that tensor itself (Repulsion3C(fbs).dense) and loop over
    // it here, while the fitter looped over the same borrowed array for the adjoint -- two callers on one
    // tensor, agreeing by convention; both now come off the one object the fitter built.
    return p.Forward(*this->itsBasisSet).Forward(this->itsDensityMatrix);   // <rho|c> = Sum_ab D_ab <ab|c>, per block
}


// Energy = trace(D V) = Sum_ij D_ij V_ji = Sum_ij D_ij trans(V)_ij = sum(D % trans(V)).  For real
// symmetric V this is identical to sum(D % V) (the old form); for complex HERMITIAN D,V the transpose
// matters -- sum(D % V) would silently give the wrong (still-real) value.
template <class T> double IrrepCD_Core<T>::DM_Contract(const tStatic_CC<T>* v) const
{
    T ComplexE=blazem::sum(Schur(itsDensityMatrix, blazem::trans(v->GetMatrix(itsBasisSet,itsSpin).Ref())));
    assert(fabs(std::imag(ComplexE))<1e-8);
    return std::real(ComplexE);
}

template <class T> double IrrepCD_Core<T>::DM_Contract(const tDynamic_CC<T>* v,const tDM_CD<T>* cd) const
{
    T ComplexE=blazem::sum(Schur(itsDensityMatrix, blazem::trans(v->GetEMatrix(itsBasisSet,itsSpin,DensityID(cd)).Ref())));
    assert(fabs(std::imag(ComplexE))<1e-8);
    return std::real(ComplexE);
}

// This irrep's contribution to a whole-system energy: sum(D % B_i^T) with B_i the block for this basis.
// Same contraction as DM_Contract above, but the Fock block comes from a caller-supplied map (the HF
// term's cached blocks) instead of a per-irrep GetMatrix call -- so no GetMatrix round-trip.
template <class T> double IrrepCD_Core<T>::DM_ContractBlocks(const tBlockedMatrix<T>& blocks) const
{
    if (IsZero()) return 0.0;
    const ReadOnly<hmat_t<T>> B=blocks[itsBasisSet->GetIrrep(Spin::None)];   // THROWS, naming the irrep, if the caller has no block for it
    T ComplexE=blazem::sum(Schur(itsDensityMatrix, blazem::trans(B.Ref())));
    assert(fabs(std::imag(ComplexE))<1e-8);
    return std::real(ComplexE);
}

// This irrep's rho at the caller's points from its pre-evaluated basis table (the FIELD dual of
// DM_ContractBlocks above): rho_g = Re[Phi D Phi^dag]_gg = Re sum_j (Phi D)_gj conj(Phi_gj) -- one
// (npts x n)(n x n) GEMM + a cheap rowwise dot, matching operator()(r)'s trans(phi) D conj(phi) per row.
// No table for this basis -> self-evaluate pointwise (correct; the caller's first pass may not have
// built every block's table yet).
// GPW_DM_RANK=1: the LOW-RANK CENSUS of D (doc/OpenWork.md Step 3, the rho-GEMM plan).  rho_g =
// Phi_g^dag D Phi_g costs O(npts n^2) here; if D = L L^dag with rank r, rho_g = ||L^dag Phi_g||^2 costs
// O(npts n r) and the win is n/r.  D is a density matrix so r SHOULD be the occupied count (~13/spin on
// MnO against n=118 => 6-9x), but SMEARING puts a fractional tail on the occupations, so the NUMERICAL
// rank at a usable tolerance is the quantity that decides it.  Measure before building any of it.
//
// Reports BOTH questions at once:
//   * lambda_min < 0 answers "is D PSD?".  A pivoted Cholesky needs PSD, and PSD is a property of the
//     MIXERS, not a theorem: linear mixing with alpha in [0,1] is CONVEX and preserves it, an
//     EXTRAPOLATION (density-space Pulay, alpha>1, MP/cold smearing's negative occupations) does not.
//     Today only LinearMixer touches D and its alpha is clamped <= 1, so this should read >= 0 -- and if
//     it ever does not, that IS the canary, not a surprise.
//   * the rank at a ladder of tolerances is the achievable n/r.
//! \a version is D's serial; \a prevVersion / \a prevModes are the block's own memory of the last serial it censused (the
//! \c [DM subspace] line compares the two).
template <class T> void ReportDMRank(const hmat_t<T>& D, const Irrep& ir, size_t version, size_t& prevVersion, mat_t<T>& prevModes)
{
    static const bool on=qchem::Diagnostics::Enabled("dm_rank");
    if (!on || D.rows()==0) return;
    const size_t n=D.rows();
    rvec_t w; mat_t<T> U;
    blazem::eigen(D, w, U);                       // ascending; O(n^3), nothing beside the npts n^2 GEMM
    double tr=0.0; for (size_t i=0;i<n;i++) tr+=w[i];
    const double wmax=w[n-1];
    // PSD test on a RELATIVE floor, not on w[0]<0: an eigensolver returns O(eps*wmax) negative values for a
    // numerically-PSD matrix, so a strict <0 test cries wolf on every run (it did, first cut: lambda_min
    // ~ -1.8e-15 against wmax 13.2, i.e. ~1 ulp).  Below the floor = roundoff; a REAL negative eigenvalue
    // from an extrapolated D would sit orders of magnitude above it.
    const double psdFloor=-1e-12*wmax;
    std::cout<<"[DM rank] irrep="<<ir.Label()<<" n="<<n<<" Tr(D)="<<tr        // NB Tr(D), not Tr(DS)=N_elec
             <<" lambda: min="<<w[0]<<" ("<<w[0]/wmax<<" rel) max="<<wmax
             <<(w[0]<psdFloor ? "  ** NOT PSD **" : "  PSD(to roundoff)");
    for (double rel : {1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 1e-14})
    {
        size_t rk=0; for (size_t i=0;i<n;i++) if (w[i]>rel*wmax) rk++;
        std::cout<<"  r("<<rel<<")="<<rk;
    }
    std::cout<<std::endl;
    // THE EIGEN FACTOR'S LOCALITY, for side-by-side with the Cholesky factor's ([DM factor] below).
    // The eigenvectors are the NATURAL ORBITALS: the minimal-rank factorisation, but expected DELOCALISED.
    // The literature claim for pivoted Cholesky is the opposite -- localized MOs straight from D -- so this
    // pair of lines is the direct test of it, and it matters because THE TWO CONSUMERS WANT DIFFERENT
    // FACTORS: the rho GEMM is O(npts n r) so it wants the SMALLEST r (eigen), while collocation wants
    // compact boxes so it wants LOCALITY (Cholesky).  IPR is scale-free, so U vs U*sqrt(lambda) is moot.
    {
        const double keep=1e-10*wmax;
        double iprSum=0.0, iprMin=1e300, iprMax=0.0; size_t cnt=0; double ladder[5]={0,0,0,0,0};
        for (size_t k=0;k<n;k++)
        {
            if (w[k]<=keep) continue;                 // ascending: these are the surviving modes
            double s2=0.0,s4=0.0,cmax=0.0;
            for (size_t i=0;i<n;i++)
            { const double a=std::norm(std::complex<double>(U(i,k))); s2+=a; s4+=a*a; cmax=std::max(cmax,a); }
            const double ipr=(s4>0.0)?s2*s2/s4:0.0;
            iprSum+=ipr; iprMin=std::min(iprMin,ipr); iprMax=std::max(iprMax,ipr); cnt++;
            for (size_t t=0;t<5;t++)
            {
                const double f=std::pow(10.0,-2.0*double(t+1));
                size_t c=0; for (size_t i=0;i<n;i++)
                    if (std::norm(std::complex<double>(U(i,k)))>f*cmax) c++;
                ladder[t]+=double(c);
            }
        }
        // DOES LOCALITY CORRELATE WITH lambda? (user, 2026-08-21)  With lambda kept SEPARATE,
        // rho = sum_m lambda_m |phi_m|^2 is a SUM OF PER-MODE DENSITIES, so each mode can be collocated on
        // its OWN ladder level and the level densities summed -- exactly as pairs are.  If the modes'
        // spatial character tracks lambda, the level assignment is then free: read it off the spectrum.
        // Printed per mode, descending in lambda, so the correlation (or its absence) is visible directly.
        {
            // DOES THE OCCUPIED SUBSPACE MOVE, OR DO THE MODES JUST ROTATE INSIDE IT? (user, 2026-08-21)
        // The SCF is solving FOR this subspace, so it must move -- but non-uniformly: core-like modes
        // barely shift while the frontier rotates.  What matters is HOW MUCH.  Measured as the subspace
        // overlap between consecutive iterations' kept eigenvectors,
        //     ov = ||U_prev^H U_now||_F^2 / r = sum_k cos^2(theta_k) / r,
        // which is 1 for an identical subspace and r^-1 x (dimension of the shared part) otherwise.
        // D is Hermitian so U is orthonormal and the range is well defined; the RANGE is what the
        // occupied subspace is, independent of the S metric.
        // WHY IT MATTERS: the rank r helps the rho GEMM but NOT the H_xc GEMM (Phi^dag W Phi is
        // O(npts n^2) with no D in it).  A subspace that barely moves would let Phi be projected to
        // npts x d ONCE, making the per-iteration H build O(npts d^2) -- the one cost the rank cannot touch.
        {
            // The previous serial OF THIS BLOCK (its own memory, D-MUTABLE-STATICS).  A second projection of the same serial
            // (Hartree, then XC) is not an iteration: it neither compares nor overwrites.
            size_t rk=0; for (size_t i=0;i<n;i++) if (w[i]>keep) rk++;
            mat_t<T> Uk(n, rk);
            { size_t c=0; for (size_t k=n; k-- > 0; ) if (w[k]>keep) { for (size_t i=0;i<n;i++) Uk(i,c)=U(i,k); c++; } }
            if (version!=prevVersion && prevModes.rows()==n && prevModes.columns()==rk)
            {
                const mat_t<T>& Up=prevModes;
                double f2=0.0;
                for (size_t a=0;a<rk;a++) for (size_t b=0;b<rk;b++)
                {
                    T d{}; for (size_t i=0;i<n;i++) d+=blazem::conj(Up(i,a))*Uk(i,b);
                    f2+=std::norm(std::complex<double>(d));
                }
                std::cout<<"[DM subspace] r="<<rk<<"  overlap with previous iteration = "<<f2/double(rk)
                         <<"  (1 = unchanged)   dims that MOVED = "<<double(rk)-f2<<std::endl;
            }
            if (version!=prevVersion) { prevModes=std::move(Uk); prevVersion=version; }
        }
        std::cout<<"[DM lambda-vs-IPR]";
            for (size_t k=n; k-- > 0; )
            {
                if (w[k]<=keep) continue;
                double s2=0.0,s4=0.0;
                for (size_t i=0;i<n;i++)
                { const double a=std::norm(std::complex<double>(U(i,k))); s2+=a; s4+=a*a; }
                std::cout<<"  ("<<w[k]<<","<<((s4>0.0)?s2*s2/s4:0.0)<<")";
            }
            std::cout<<std::endl;
        }
        if (cnt>0)
            std::cout<<"[DM eigen] modes(1e-10)="<<cnt<<"  IPR: min="<<iprMin<<" mean="<<iprSum/double(cnt)
                     <<" max="<<iprMax
                     <<"  decay (mean #fns > 10^-t*max) t=1:"<<ladder[0]/double(cnt)
                     <<" t=2:"<<ladder[1]/double(cnt)<<" t=3:"<<ladder[2]/double(cnt)
                     <<" t=4:"<<ladder[3]/double(cnt)<<" t=5:"<<ladder[4]/double(cnt)<<std::endl;
    }
}

//! What \c LowRankFactor made of D: the factor, nothing (an empty or degenerate D: the full-rank path, silently), or D outside
//! the PSD cone (the full-rank path, and the caller's canary: pin 21).
enum class FactorOutcome {Factored, Declined, NotPSD};

//! \brief LOW-RANK FACTOR of a density matrix: \f$D=LL^\dagger\f$ with \a L (n x rank), by PIVOTED
//! Cholesky.  Anything but \c Factored leaves the caller on the full-rank path; \a warn prints the
//! not-PSD canary (the caller owns WHEN: once per episode of its block).
//!
//! WHY THIS PAYS (doc/OpenWork.md Step 3).  \f$\rho_g=\Phi_g^\dagger D\,\Phi_g\f$ costs O(npts n^2); with
//! \f$D=LL^\dagger\f$ it is \f$\lVert L^\dagger\Phi_g\rVert^2\f$, i.e. O(npts n r).  D is a density matrix,
//! so its rank is the OCCUPIED count: MEASURED at 14-17 against n=118 on the MnO benchmark (GPW_DM_RANK=1)
//! => 7-8.4x, and AT kT=0 the rank is the same from tol 1e-6 to 1e-12, so the occupied block is cleanly separated
//! from the null space (at kT>0 the pivot spectrum has a thermal tail ~7e-6 at kT=5e-3 and the rank
//! DOES depend on tol -- see doc/Pins.md pin 21) and the cut is not a tuning decision.
//!
//! PIVOTED CHOLESKY, NOT A TRIMMED EIGENDECOMPOSITION (user pin).  Both give an L; the eigen route trims
//! clustered near-null eigenvectors, which are ill-conditioned (free to rotate within the cluster) and
//! carry that noise into the factor.  In the user's experience that damages LATE GDM CONVERGENCE.  The
//! objection is strictly weaker HERE, since we only ever MULTIPLY the factor and never invert it -- but
//! Cholesky is also ~3x cheaper and greedy on the diagonal, so there is no reason to prefer the other.
//!
//! EXACT, NOT AN APPROXIMATION: the pivot floor is LAPACK's own default (tol<0 => ~n*eps*max diag), so the
//! discarded residual sits AT ROUNDOFF.  This is not an accuracy trade like the Becke eps.
template <class T> FactorOutcome LowRankFactor(const hmat_t<T>& D, mat_t<T>& L, size_t& rank, bool warn)
{
    const size_t n=D.rows();
    if (n==0) return FactorOutcome::Declined;
    mat_t<T> Um(D);                                   // pstrf needs a plain (non-adaptor) matrix
    std::vector<blazem::blas_int_t> piv(n);
    const size_t m=(size_t)blazem::pstrf(Um, 'U', piv.data(), -1.0);   // P^T D P = U^H U, LAPACK default floor
    if (m==0 || m>n) return FactorOutcome::Declined;

    // L = P U^H, i.e. L(piv[a],k) = conj(U(k,a)) -- U is m x n upper TRAPEZOIDAL, so k<=a only, and pstrf
    // leaves the strict-lower part undefined (never read here).  Then L L^H = P U^H U P^T = D.
    // The conjugate matters only for a complex Phi: without it L L^H = D^T, which a real Phi (every TRIM block) cannot see.  Gate:
    // RealComplexTerms.FactoredLeafMatchesDirectLeafBothScalars.
    L=mat_t<T>(n, m, T(0));
    for (size_t a=0;a<n;++a)
        for (size_t k=0;k<m && k<=a;++k)
            L(piv[a],k)=blazem::conj(Um(k,a));

    // PSD GUARD.  LAPACK pstrf does NOT fail on an indefinite matrix -- it simply stops when the pivot goes
    // non-positive and reports the rank it reached, so a non-PSD D would silently yield a TRUNCATED (wrong)
    // rho rather than an error.  Catch it on conserved mass: Tr(L L^H) = ||L||_F^2 must reproduce Tr(D).
    // A negative eigenvalue leaves that unaccounted for.  Cheap (O(n m)) beside the O(npts n r) GEMM.
    double trD=0.0;  for (size_t i=0;i<n;++i) trD+=blazem::real(D(i,i));
    double trL=0.0;  for (size_t i=0;i<n;++i) for (size_t k=0;k<m;++k) trL+=std::norm(std::complex<double>(L(i,k)));
    if (std::abs(trL-trD) > 1e-8*std::max(std::abs(trD),1.0))
    {
        // LOUD, NOT SILENT (doc/Pins.md pin 21: a failing Cholesky is the canary).  The caller falls back to the
        // exact full-rank route, so the NUMBER is right -- but D has left the PSD cone, which no mixer is supposed
        // to allow, and the run should say so.  The caller decides when (\a warn): once each time its block leaves the cone.
        if (warn)
            std::cout<<"[DM factor] WARNING: D is not positive semi-definite (n="<<n<<", pivoted rank "<<m
                     <<", Tr(LL^H)="<<trL<<" vs Tr(D)="<<trD<<") -- low-rank rho route stands down, using the exact "
                     <<"full-rank route.  A mixer or occupation scheme is producing a D outside the PSD cone."<<std::endl;
        return FactorOutcome::NotPSD;
    }
    rank=m;

    // GPW_DM_RANK=1: ARE THE CHOLESKY ORBITALS LOCALIZED?  THE decisive unmeasured quantity for the
    // "factor D" idea (doc/OpenWork.md, its own section).  psi_m = sum_i L_im chi_i collocates over the
    // UNION of the boxes of the chi_i it actually touches -- so if each column of L is carried by a few
    // basis functions the orbitals have COMPACT boxes and the singles route can beat pair collocation; if
    // the columns are spread over all n, each psi_m costs the whole grid and that route is dead.
    // Measured centre-free by the INVERSE PARTICIPATION RATIO, IPR_m = (sum_i |L|^2)^2 / sum_i |L|^4 = the
    // EFFECTIVE number of basis functions carrying orbital m (n = fully delocalised, few = localised),
    // plus the count above a relative floor.  Pivoted Cholesky is greedy on the diagonal, so the
    // literature expectation ("Cholesky orbitals") is that these come out LOCALISED -- this measures it.
    static const bool on=qchem::Diagnostics::Enabled("dm_rank");
    if (on)
    {
        double iprMin=1e300, iprMax=0.0, iprSum=0.0; size_t sigMax=0, sigSum=0;
        double ladder[5]={0,0,0,0,0};
        for (size_t k=0;k<m;++k)
        {
            double s2=0.0, s4=0.0, cmax=0.0;
            for (size_t i=0;i<n;++i)
            {
                const double a=std::norm(std::complex<double>(L(i,k)));
                s2+=a; s4+=a*a; cmax=std::max(cmax,a);
            }
            const double ipr = (s4>0.0) ? s2*s2/s4 : 0.0;
            iprMin=std::min(iprMin,ipr); iprMax=std::max(iprMax,ipr); iprSum+=ipr;
            size_t sig=0; for (size_t i=0;i<n;++i)
                if (std::norm(std::complex<double>(L(i,k))) > 1e-6*cmax) sig++;   // 1e-3 in amplitude
            sigMax=std::max(sigMax,sig); sigSum+=sig;
            for (size_t t=0;t<5;++t)                      // the DECAY PROFILE: |L|>10^-(t+1) * max
            {
                const double f=std::pow(10.0,-2.0*double(t+1));   // in |L|^2
                size_t c=0; for (size_t i=0;i<n;++i)
                    if (std::norm(std::complex<double>(L(i,k)))>f*cmax) c++;
                ladder[t]+=double(c);
            }
        }
        // THE PIVOTS ARE THE CHOLESKY ANALOGUE OF lambda (user, 2026-08-21).  Split U = D_p * Ubar with
        // D_p = diag(pivots) and Ubar unit-upper-triangular: D = (P Ubar^H) D_p^2 (Ubar P^T), so
        // rho = sum_k d_k^2 |psi_k|^2 -- the same per-mode-density form the eigen route has, with d_k^2 in
        // lambda's place.  And pstrf pivots on the largest remaining diagonal residual, so the sequence is
        // MONOTONE by construction: it IS the rank-revealing criterion.  Printed to compare against the
        // eigen spectrum -- if the two agree on where the physics stops, either factor can drive the cut.
        std::cout<<"[DM pivots^2]";
        for (size_t k=0;k<m;++k) std::cout<<"  "<<std::norm(std::complex<double>(Um(k,k)));
        std::cout<<std::endl;
        std::cout<<"[DM factor] rank="<<m<<" of n="<<n
                 <<"  IPR(effective basis fns/orbital): min="<<iprMin<<" mean="<<iprSum/double(m)
                 <<" max="<<iprMax
                 <<"  |L|>1e-3*max count: mean="<<double(sigSum)/double(m)<<" max="<<sigMax
                 <<"\n[DM factor] coefficient DECAY (mean #fns with |L| > 10^-t * max), n="<<n
                 <<", ~"<<n/4<<" fns/atom:  t=1:"<<ladder[0]/double(m)<<"  t=2:"<<ladder[1]/double(m)
                 <<"  t=3:"<<ladder[2]/double(m)<<"  t=4:"<<ladder[3]/double(m)
                 <<"  t=5:"<<ladder[4]/double(m)<<std::endl;
    }
    return FactorOutcome::Factored;
}

template <class T> bool IrrepCD_Core<T>::JoinFold(const BasisSet::PairProjector<dcmplx>&, std::vector<BasisSet::FoldBlockRef>& blocks,
                                                    std::vector<BasisSet::FoldBlockD>& Ds) const
{
    if (IsZero()) return false;   // my Project answers the projector's own zero; nothing to collocate
    BasisSet::FoldBlockRef o;
    if constexpr (std::is_same_v<T,double>) o.real =itsBasisSet;
    else                                    o.bloch=itsBasisSet;
    blocks.push_back(o); Ds.push_back(BasisSet::FoldBlockD(itsDensityMatrix));   // LENT for the one call (sealed: only the fold reads it)
    return true;
}

// MY PAIR WEIGHTS (V-BLOCK-DENSITY-SEAL, user rulings 2026-12-19): through my block's fold record (an abstract -> abstract cross-cast to the
// IrrepFold face; a block with none is its own parent), asked at the call -- the block a density sits on can change (MoveOnto), so the
// weights are never cached.  DEVIATION from ruling (c)'s "the factory hands each IrrepCD its fold record": the record is the block's own,
// read off the block the density holds at that moment, which survives MoveOnto with no second pointer to keep in step.
template <class T> std::unique_ptr<BasisSet::PairWeights> IrrepCD_Core<T>::MakePairWeights() const
{
    return BasisSet::MakePairWeights(itsDensityMatrix, dynamic_cast<const BasisSet::IrrepFold*>(itsBasisSet));
}
template <class T> rvec3vec_t IrrepCD_Core<T>::DM_Pullback(const tStatic_PC<T>* v, const Structure* st) const
{
    const auto w=MakePairWeights();
    return v->Pullback(itsBasisSet, itsSpin, *w, st);
}
template <class T> rmat3_t IrrepCD_Core<T>::DM_Virial(const tStatic_VC<T>* v, const Structure* st) const
{
    const auto w=MakePairWeights();
    return v->Virial(itsBasisSet, itsSpin, *w, st);
}
// The whole-density derivative's list (user ruling 2026-11-22 "yes"): myself, answering what my DM_Pullback hands the term.  A real block of
// a complex run joins the real list; a complex block has no place in a real run's list (that run has no complex blocks).
template <class T> bool IrrepCD_Core<T>::JoinPullback(WeightedBlocks<double>& b) const
{
    if constexpr (std::is_same_v<T,double>) { b.blocks.push_back(this); return true; }
    else return false;
}
template <class T> bool IrrepCD_Core<T>::JoinPullback(WeightedBlocks<dcmplx>& b) const
{
    if constexpr (std::is_same_v<T,double>) b.real.push_back(this);
    else                                    b.blocks.push_back(this);
    return true;
}

template <class T> Projections IrrepCD_Core<T>::Project(const BasisSet::PairProjector<dcmplx>& p) const
{
    // A zero block answers in the PROJECTOR's own realization (a G-space projector's empty map, a δ projector's zero
    // vector), so a composite summing its blocks never meets two realizations.
    if (IsZero()) return p.Zero();
    // ASK THE BASIS FOR ITS INTEGRAL, then contract MY matrix into it (R1.0; the 3-centre form,
    // 2026-08-23).  <delta_g|rho> = Sum_ij D_ij <delta_g|chi_i chi_j>, so what crosses is D -- which this
    // class owns -- and what stays inside is the basis's own Phi table and weights.  The GEMM itself, its
    // BLAS-dispatch constraints and its output-block threading moved with the integral, into
    // BasisSet::DeltaFit_IBS, where they sit beside the adjoint contraction that must match them.
    ReportDMRank<T>(itsDensityMatrix, itsIrrep, itsVersion, itsModesVersion, itsModes);   // hmat_t<T> is a conditional_t: T is non-deduced
    // My block is only a KEY here: the projector holds the orbital set's 3-centre tables (V-DFT-BASISSET stage B, 2026-12-30), and
    // overload resolution on the block's scalar picks the real (TRIM) or the Bloch one.
    // TWO STEPS, AND THEY ARE DIFFERENT VERBS DESPITE THE SHARED NAME -- one SELECTS an operator, the
    // other APPLIES it:
    //
    //   p.Forward(*this->itsBasisSet)   pick the forward integrator for THIS orbital block, i.e. the 3-centre overlap
    //                    of my fit basis with that block's orbital pairs,
    //                        \f$ W^{(a)}_{ij} \;=\; \langle f_a \,|\, \chi_i \chi_j \rangle \f$
    //                    (a is the fit-function index, i/j the orbital indices of this block).
    //
    //   .Forward(D)      contract MY density matrix through it, giving rho's COEFFICIENTS on the fit basis
    //                        \f$ \rho_a \;=\; \sum_{ij} D_{ij}\, W^{(a)}_{ij}
    //                                  \;=\; \langle f_a \,|\, \rho \rangle \f$
    //                    which is \f$\int f_a(r)\,\rho(r)\,d^3r\f$ with
    //                    \f$\rho(r)=\sum_{ij}D_{ij}\chi_i(r)\chi_j(r)\f$.
    //
    // What crosses the boundary is D (mine) one way and the coefficients the other; the Phi table, the
    // weights and any grid stay inside the integrator.
    //
    // THE ABSTRACTION, NOT THE TENSOR (2026-09-09).  This used to take a `const PairProjection<T>&` back and
    // reach into its `applyRaw` std::function, with an assert for the case where it was empty.  A density
    // owns D and wants ONE thing done with it; naming the concrete 3-centre tensor to get that was the
    // dependency inversion this face was missing.  The assert is gone with it: if you hold a
    // MatrixForward, it forwards.
    return p.Forward(*this->itsBasisSet).Forward(itsDensityMatrix);
}

template <class T> double IrrepCD_Core<T>::GetTotalCharge() const
{
    // N = integral rho = Sum_ij D_ij S_ji = Tr(D S) = sum(Schur(D, trans(S))), the element-wise product.
    // The trans matters for a genuinely COMPLEX Hermitian D,S (the complex-k Bloch case): sum(D % S) would be
    // Tr(D S^T) -- a different (still-real) value.  Same transpose fix as DM_Contract above; a no-op for real
    // symmetric S (trans(S)==S, byte-identical at Gamma / half-integer k).
    return std::real(blazem::sum(Schur(itsDensityMatrix, blazem::trans(itsS.Ref()))));
}


//-------------------------------------------------------------------------
//
//  SCF convergence stuff.
//
template <class T> void IrrepCD_Core<T>::ReScale(double factor)
{
    if (factor==1.0) return;           // exact identity: no mutation, no version bump
    itsDensityMatrix*=factor;
    itsVersion=NextDensityVersion();   // a mutation is logically a new density
}

//-------------------------------------------------------------------------
//
//  The geometry step (V-PES-ISP step 5b, user 2026-12-18 "1. yes, MoveOnto"): this block moves onto the moved basis, in place.
//
template <class T> template <class U> Outcome<size_t,MoveRefusal> IrrepCD_Core<T>::MoveOntoBasis(const BasisSet::tBasisSet<U>& moved, CarryRule rule)
{
    using O=Outcome<size_t,MoveRefusal>;
    const SpatialIrrep mine(itsIrrep.sym);
    const tobs_t<T>* b=MovedBlock<T>(moved, mine);
    if (!b) return O::Fail({"the moved basis has no "+std::string(std::is_same_v<T,double> ? "real" : "complex")+" block of irrep '"
                            +mine.Label()+"' (a symmetry-changing move)"});
    const size_t n=itsDensityMatrix.rows();
    if (b->GetNumFunctions()!=n)
        throw std::logic_error("IrrepCD::MoveOnto: irrep '"+mine.Label()+"' is "+std::to_string(n)+" functions here and "
                               +std::to_string(b->GetNumFunctions())+" in the moved basis (the same recipe at moved atoms never resizes a block)");
    ReadOnly<hmat_t<T>> S=moved.GetOverlap().template Of<T>()[mine];   // a share of the moved basis's one cached S
    switch (rule)
    {
        case CarryRule::AO: break;   // D stays: its AO coefficients follow their atoms
        case CarryRule::Lowdin:
        {
            const mat_t<T> A=LowdinFrame<T>(itsS.Ref(), S.Ref());
            const mat_t<T> M=A*itsDensityMatrix*blazem::ctrans(A);
            DenSMat D(n);
            for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=0.5*(M(i,j)+blazem::conj(M(j,i)));   // Hermitian to roundoff: made exact
            itsDensityMatrix=std::move(D);
            break;
        }
        default: throw std::logic_error("IrrepCD::MoveOnto: an unknown CarryRule");
    }
    itsBasisSet=b;
    itsS=std::move(S);
    itsVersion=NextDensityVersion();   // a new density: every term rebuilds in RefreshForDensity
    return O::Ok(1);
}
template <class T> Outcome<size_t,MoveRefusal> IrrepCD_Core<T>::MoveOnto(const BasisSet::Real_BS& moved, CarryRule rule)
{
    return MoveOntoBasis(moved, rule);
}
template <class T> Outcome<size_t,MoveRefusal> IrrepCD_Core<T>::MoveOnto(const BasisSet::Complex_BS& moved, CarryRule rule)
{
    return MoveOntoBasis(moved, rule);
}

template <class T> void IrrepCD_Core<T>::SaveBlock(const Irrep& irrep, StateSink& block) const
{
    if (irrep<itsIrrep || itsIrrep<irrep)
        throw std::logic_error("IrrepCD::SaveBlock: asked for block "+irrep.Label()+", this one is "+itsIrrep.Label());
    mat_t<T> D(itsDensityMatrix);                      // whole and dense: the sink owns the disk order
    const double w=itsIrrep.sym->GetWeight();          // the weight TOrbitals::MakeChargeDensity put on; 1 off a Bloch mesh
    if (w!=1.0)
        for (size_t i=0;i<D.rows();i++) for (size_t j=0;j<D.columns();j++) D(i,j)/=w;
    block.Write("D", D);
}

template <class T> void IrrepCD_Core<T>::Axpy(double c, const tMixableDensity<T>& cd)
{
    if (c==0.0) return;                // exact identity: no mutation, no version bump
    // Same-KIND cast to the CORE: both leaves (finite, periodic) mix identically -- D is D.  The
    // basis-ID assert below still pins that only matching blocks ever pair.
    // The partner of a binary operation is another block of the SAME lineage (one mixer, one density family): a different
    // realization is a wiring defect, said with who asked.  (The basis-ID check stays an assert: the ID is a long string.)
    const IrrepCD_Core<T>* eicd = &RequireFace<IrrepCD_Core<T>>(cd, "IrrepCD::Axpy", "the partner density block");
    assert(itsBasisSet->GetID() == eicd->itsBasisSet->GetID());
    if (eicd==this) itsDensityMatrix*=(1.0+c);             // this += c*this
    else            itsDensityMatrix+=eicd->itsDensityMatrix*c;
    itsVersion=NextDensityVersion();   // a mutation is logically a new density
}

template <class T> double IrrepCD_Core<T>::GetChangeFrom(const tMixableDensity<T>& cd) const
{
    // The partner of a binary operation is another block of the SAME lineage (one mixer, one density family): a different
    // realization is a wiring defect, said with who asked.  (The basis-ID check stays an assert: the ID is a long string.)
    const IrrepCD_Core<T>* eicd = &RequireFace<IrrepCD_Core<T>>(cd, "IrrepCD::GetChangeFrom", "the partner density block");
    assert(itsBasisSet->GetID() == eicd->itsBasisSet->GetID());
    return std::real(blazem::norm(itsDensityMatrix - eicd->itsDensityMatrix));
}
template <class T> double IrrepCD_Core<T>::Dot(const tMixableDensity<T>& cd) const
{
    // The partner of a binary operation is another block of the SAME lineage (one mixer, one density family): a different
    // realization is a wiring defect, said with who asked.  (The basis-ID check stays an assert: the ID is a long string.)
    const IrrepCD_Core<T>* eicd = &RequireFace<IrrepCD_Core<T>>(cd, "IrrepCD::Dot", "the partner density block");
    assert(itsBasisSet->GetID() == eicd->itsBasisSet->GetID());
    double d=0.0;
    const size_t n=itsDensityMatrix.rows();
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++)
        d+=std::real(std::conj(T(itsDensityMatrix(i,j)))*T(eicd->itsDensityMatrix(i,j)));
    return d;
}
template <class T> double IrrepCD_Core<T>::GetMaxChangeFrom(const tMixableDensity<T>& cd) const
{
    // The partner of a binary operation is another block of the SAME lineage (one mixer, one density family): a different
    // realization is a wiring defect, said with who asked.  (The basis-ID check stays an assert: the ID is a long string.)
    const IrrepCD_Core<T>* eicd = &RequireFace<IrrepCD_Core<T>>(cd, "IrrepCD::GetMaxChangeFrom", "the partner density block");
    assert(itsBasisSet->GetID() == eicd->itsBasisSet->GetID());
    double mx=0.0;
    const size_t n=itsDensityMatrix.rows();
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++)
        mx=NanMax(mx, std::abs(T(itsDensityMatrix(i,j))-T(eicd->itsDensityMatrix(i,j))));   // a NaN element FAILS the MaxΔD gate (D-NAN-SWALLOW-PROD)
    return mx;
}

// Tr(ΔD S ΔD S) = Tr(X X) = sum(X % trans(X)) with X = ΔD S.  The trans is the same one GetTotalCharge needs for a complex block.
template <class T> double IrrepCD_Core<T>::SquaredDistanceTo(const tMixableDensity<T>& cd) const
{
    // The partner of a binary operation is another block of the SAME lineage (one mixer, one density family): a different
    // realization is a wiring defect, said with who asked.  (The basis-ID check stays an assert: the ID is a long string.)
    const IrrepCD_Core<T>* eicd = &RequireFace<IrrepCD_Core<T>>(cd, "IrrepCD::SquaredDistanceTo", "the partner density block");
    assert(itsBasisSet->GetID() == eicd->itsBasisSet->GetID());
    const mat_t<T> X=(itsDensityMatrix-eicd->itsDensityMatrix)*itsS.Ref();
    return std::max(0.0, std::real(blazem::sum(Schur(X, blazem::trans(X)))));   // >= 0 exactly; the max takes off roundoff at the fixed point
}

//-------------------------------------------------------------------------
//
//  Real space function stuff.
//
// A BLOCK WHOSE D HOLDS SEVERAL PARTNERS (doc/SymmetryGroupTheory.md F6): its own functions are the first partner's, so phi^T D phi puts all
// electrons there.  The density is that of D on the parent's functions.  A finite block's question only: the degeneracy of a k block counts its star.
namespace
{
const BasisSet::IrrepFoldForward<double>* FoldOfSeveralPartners(const tobs_t<double>* bs)
{
    const auto* fold=dynamic_cast<const BasisSet::IrrepFoldForward<double>*>(bs);   // abstract -> abstract cross-cast
    return fold && bs->GetSymmetry().GetDegeneracy()>1 ? fold : nullptr;   // an atom's l block has no parent
}

//! \a rho, the density at \a pts; returns its gradient there when asked for, else nothing.
rvec3vec_t ParentDensity(const BasisSet::IrrepFoldForward<double>& fold, const rsmat_t& D, const rvec3vec_t& pts, rvec_t& rho, bool gradient)
{
    const auto   w=fold.FoldTransform().Weights(D);
    const size_t n=w->NumFunctions(), nq=pts.size();
    mat_t<double> Dp(n,n);
    for (size_t i=0; i<n; i++)
    {
        std::vector<double> row(n);
        w->Fill(i, 1, 0, n, ivec3_t(0,0,0), row.data());
        for (size_t j=0; j<n; j++) Dp(i,j)=row[j];
    }
    const auto parent=fold.ParentRows(pts, false);
    const mat_t<double>& P=parent[0].DenseRows();
    const mat_t<double>  PD=P*Dp;
    rho.resize(nq);
    for (size_t q=0; q<nq; q++) {double s=0; for (size_t i=0; i<n; i++) s+=PD(q,i)*P(q,i); rho[q]=s;}
    rvec3vec_t grad;
    if (!gradient) return grad;
    grad.resize(nq);
    const auto parentGradient=fold.ParentRows(pts, true);
    for (size_t q=0; q<nq; q++)
    {
        std::array<double,3> g{};
        for (size_t a=0; a<3; a++) {const mat_t<double>& G=parentGradient[a].DenseRows(); for (size_t i=0; i<n; i++) g[a]+=2.0*PD(q,i)*G(q,i);}
        grad[q]=rvec3_t(g[0],g[1],g[2]);
    }
    return grad;
}
constexpr size_t kPointsAtOnce=256;   //!< of one parent table, in the batch below
} // namespace

template <class T> double IrrepCD_Core<T>::operator()(const rvec3_t& r) const
{
    vec_t<T> phir=(*itsBasisSet)(r);
    return std::real(blazem::trans(phir)*itsDensityMatrix*blazem::conj(phir));
}

// The batch op(): the pointwise op() above, threaded over the points -- bit-identical to it point by point.  NOT through the basis's own
// batch table: on GPW NaF (lane G, 2026-12-01; IntegrationTests GPW_NaF.Γ_Imp_BatchDensityIsPointwise, 64k points) the table route
// (Phi = basis(rs) in chunks, then Phi*D) ran 1.21 s serial against 0.53 s pointwise -- the block's batch Bloch sum costs more per point
// than its single-point one here, so threading it only bought back the loss (0.56 s at 4 threads).
template <class T> rvec_t IrrepCD_Core<T>::operator()(const rvec3vec_t& rs) const
{
    rvec_t out(rs.size());
#ifdef QCHEM_OPENMP
    #pragma omp parallel for schedule(dynamic, 256) num_threads(qchem::InnerThreads())
#endif
    for (size_t q=0; q<rs.size(); q++) out[q]=(*this)(rs[q]);
    return out;
}

double FiniteIrrepCD::operator()(const rvec3_t& r) const
{
    const auto* fold=FoldOfSeveralPartners(this->itsBasisSet);
    if (!fold) return IrrepCD_Core<double>::operator()(r);
    rvec_t rho;
    ParentDensity(*fold, this->itsDensityMatrix, rvec3vec_t{r}, rho, false);
    return rho[0];
}

rvec_t FiniteIrrepCD::operator()(const rvec3vec_t& rs) const
{
    const auto* fold=FoldOfSeveralPartners(this->itsBasisSet);
    if (!fold) return IrrepCD_Core<double>::operator()(rs);
    rvec_t out(rs.size());
    for (size_t first=0; first<rs.size(); first+=kPointsAtOnce)
    {
        rvec3vec_t some(std::min(kPointsAtOnce, rs.size()-first));
        for (size_t q=0; q<some.size(); q++) some[q]=rs[first+q];
        rvec_t rho;
        ParentDensity(*fold, this->itsDensityMatrix, some, rho, false);
        for (size_t q=0; q<some.size(); q++) out[first+q]=rho[q];
    }
    return out;
}

rvec3_t FiniteIrrepCD::Gradient(const rvec3_t& r) const
{
    if (const auto* fold=FoldOfSeveralPartners(this->itsBasisSet)) {rvec_t rho; return ParentDensity(*fold, this->itsDensityMatrix, rvec3vec_t{r}, rho, true)[0];}
    rvec_t phir=(*this->itsBasisSet)(r);
    vec_t<rvec3_t > gphir=this->itsBasisSet->Gradient(r);
    return GradientContraction(gphir,phir,this->itsDensityMatrix);
}

template class IrrepCD_Core<double>;
template class IrrepCD_Core<dcmplx>;
template class IrrepCD_HFPair<FiniteIrrepCD>;   // the finite leaf itself is no longer a template (V1.32)

// --- THE PERIODIC LEAF (both scalars; Step 3c-2b).  Note what is NOT here: no HF denials, no AO-face
// denial -- the leaf simply never inherits those capabilities, so nothing has to be denied (the R2.8
// smell the old finite-complex specializations carried is GONE).

// (The periodic leaf's own GetTotalCharge is gone, BasisSet stage 2: both scalars read the core's itsS share, so the core's body serves.)

// rho(r) = Re[phi^T D conj(phi)] (operator() above), so grad rho = Re[grad phi^T D conj(phi) + phi^T D conj(grad phi)], one Cartesian
// component at a time, on the block's own functions and their gradient (the basis's VectorFunction face: GPW_Evaluator::EvalGradient
// for a Bloch block, FD-gated in HandGradientUT).  Pointwise: a GUI / diagnostic path (the GGA contracts D through its projector).
template <class T> rvec3_t PeriodicIrrepCD<T>::Gradient(const rvec3_t& r) const
{
    const vec_t<T>     phir =(*this->itsBasisSet)(r);
    const vec3vec_t<T> gphir=this->itsBasisSet->Gradient(r);
    const size_t n=phir.size();
    if (gphir.size()!=n) throw std::logic_error("PeriodicIrrepCD::Gradient: the basis returned "+std::to_string(gphir.size())
                                                +" gradients for "+std::to_string(n)+" functions");
    const vec_t<T> Dphi=this->itsDensityMatrix*blazem::conj(phir);   // D conj(phi)
    vec_t<T> gk(n);
    double out[3];
    for (int k=0;k<3;k++)
    {
        for (size_t i=0;i<n;i++) gk[i]= k==0 ? gphir[i].x : k==1 ? gphir[i].y : gphir[i].z;
        const T a=blazem::trans(gk)*Dphi;                                          // grad_k phi^T D conj(phi)
        const T b=blazem::trans(phir)*(this->itsDensityMatrix*blazem::conj(gk));   // phi^T D conj(grad_k phi)
        out[k]=std::real(a+b);
    }
    return rvec3_t(out[0], out[1], out[2]);
}

// The run-typed energy contraction (Step 3c-2b): this REAL block's D against the complex run's dynamic
// term, through the term's real block face for the run's density \a id.  Same trace identity as the core's DM_Contract.
template <class Leaf> double PeriodicIrrepCD_RealEnergy<Leaf>::DM_ContractE(const tDynamic_CC<double>* v, DensityID id) const
{
    const Leaf& b=self();
    return blazem::sum(Schur(b.itsDensityMatrix, blazem::trans(v->GetEMatrix(b.itsBasisSet,b.itsSpin,id).Ref())));
}

template class PeriodicIrrepCD<double>;
template class PeriodicIrrepCD<dcmplx>;
template class PeriodicIrrepCD_RealEnergy<PeriodicIrrepCD<double>>;

//-------------------------------------------------------------------------
//
//  FactoredRho<Leaf> -- the factored rho(r) route (see the class doc).
//
// rho_g = ||L^dag Phi_g||^2 with D = L L^dag: the (npts x n)(n x r) thin GEMM replaces the (npts x n)(n x n)
// square one, and a row NORM replaces the row DOT.  Everything else -- D, MixIn, the contractions, the
// lineage capabilities -- is the Leaf's, inherited untouched.
//
// THE MEMO IS THE POINT AS MUCH AS THE GEMM.  Before this leaf existed the factorisation ran INSIDE
// ProjectOnto, i.e. an O(n^3) pstrf on EVERY call -- and DensitySampler::RhoPol calls it twice per
// iteration (one per spin channel).  Keyed on the density serial, the factor is now built once per D.
//
// THE PAY TEST of the factored rho forward (D-MUTABLE-STATICS-RUNPOLICY E-c, 2026-11-24; CLAUDE.md: a RIGOROUS formula and its EMPIRICAL
// correction live apart, and combine in one visible place).
namespace
{
//! \brief RIGOROUS: the operation count of the factored rho forward relative to the direct one, for one block of \a n functions whose D
//! has pivoted-Cholesky rank \a r, on npts coefficients.
//! Direct  \f$\rho_g=\Phi_g^\dagger D\Phi_g\f$: the (npts x n)(n x n) GEMM plus a row dot, npts(n^2+n) multiply-adds.
//! Factored \f$\rho_g=\lVert L^\dagger\Phi_g\rVert^2\f$: the (npts x n)(n x r) GEMM plus a row norm, npts(nr+r).
//! npts cancels, and the O(n^3/3) pstrf is SUNK here: it runs once per density serial before this question can be asked (the factor
//! is what reveals r).  Ratio = r(n+1)/(n(n+1)) = r/n, so the factored forward does fewer operations whenever r < n.
double FactoredRhoOpRatio(size_t n, size_t r) {return n ? double(r)/double(n) : 1.0;}

//! \brief CALIBRATION (empirical): the factored forward is taken only when it is cheaper than the direct one by at least this FACTOR in
//! operations.  A thin (n x r) GEMM runs at a lower rate per operation than the square one, and the route adds a row-norm pass.
//! VALUE 2: set 2026-08 with the factored leaf (it was the literal in `2*itsRank >= n`), never measured AT its threshold.
//! RECORD (E-c, lane B 2026-11-24; logs ~/Code/qchem6-runs/{Si,Li,MnO}/laneB_Ec/, doc/Records/RunPolicyOnTheRun.md §4.3): Becke-mesh rho
//! sampling, direct/factored wall per call 1.20-2.15 at r/n 0.11-0.16 (MnO AFM-II Γ, n=122, kT 1e-3..2e-2), 1.33-1.55 at r/n 0.17-0.42
//! (Si k222, n=24, kT 0..2e-2), 1.01-1.08 at r/n 0.20-0.40 (Li k444, n=5); same Etot to 1e-10 on both routes in all 27 runs.  No block in
//! any case reached r/n >= 1/2, so the margin is UNEXERCISED: the data say only that the factored forward was never slower below it.
//! Move it only with a measurement at r/n in [0.5, 1).
//! NO kT RULE (the user, 2026-11-24, on this record, asked "kT, item (c): do you accept no kT rule": "yes I am convinced."): this
//! per-block test, on the rank each density ACHIEVES, is the whole decision.  No setup switches the route on kT before the SCF and no
//! policy revises it between SCFs (doc/Records/RunPolicyOnTheRun.md §4.3).
constexpr double kFactoredRhoMargin = 2.0;

//! The ONE place the two combine: take the factored forward iff its operation count, times the margin, is below the direct one's.
bool FactoredForwardPays(size_t n, size_t r) {return kFactoredRhoMargin*FactoredRhoOpRatio(n, r) < 1.0;}

//! The factored route's HEALTH, once per density serial of each block that asked: how many densities took the thin GEMM, how many fell
//! back and why, and the achieved ranks (Σr / Σn is the run's mean r/n).  It goes where the caller's context is, one level in, and
//! accumulates (thread-safe, a no-op outside a run), so a run that lives on the fallback -- a hot metal on a small basis -- says so, on
//! the console too (\c TallyConsole::AtRunEnd: filed at the run root during the SCF, where no Section renders it).
void ReportFactorHealth(FactorOutcome made, size_t n, size_t r)
{
    namespace rpt=qchem::report;
    rpt::Accumulate("densityFactor", "densities", 1.0, rpt::TallyConsole::AtRunEnd);   // the run's console shows it once, at its end
    switch (made)
    {
    case FactorOutcome::Declined: rpt::Accumulate("densityFactor", "declined", 1.0); return;
    case FactorOutcome::NotPSD:   rpt::Accumulate("densityFactor", "fallbackNotPSD", 1.0); return;
    case FactorOutcome::Factored: break;
    }
    rpt::Accumulate("densityFactor", FactoredForwardPays(n, r) ? "factored" : "fallbackRank", 1.0);
    rpt::Accumulate("densityFactor", "rankSum", double(r));
    rpt::Accumulate("densityFactor", "functionSum", double(n));
}
} // namespace

template <class Leaf> bool FactoredRho<Leaf>::JoinFold(const BasisSet::PairProjector<dcmplx>& p, std::vector<BasisSet::FoldBlockRef>& blocks,
                                                         std::vector<BasisSet::FoldBlockD>& Ds) const
{
    if (this->IsZero()) return false;
    if (p.Forward(*this->itsBasisSet).FactorPays()) return false;   // my Project may take the factored path: it stays my own call
    return Leaf::JoinFold(p, blocks, Ds);
}

template <class Leaf> Projections FactoredRho<Leaf>::Project(const BasisSet::PairProjector<dcmplx>& p) const
{
    if (this->IsZero()) return p.Zero();   // as IrrepCD_Core::Project
    {   // A forward with no native factored path wants D itself: no factorisation, no rebuilt L L^dagger (MatrixForward::FactorPays).
        if (!p.Forward(*this->itsBasisSet).FactorPays()) return Leaf::Project(p);
    }

    // Tr(D) -- the memo's integrity check AND, on a miss, the value to remember.  A STALE FACTOR IS A
    // SILENTLY WRONG rho, so the version key is not trusted alone: any mutation of D that failed to bump
    // itsVersion would move the trace, and O(n) is free beside the O(npts n r) GEMM below.  (Verified today:
    // ReScale and MixIn are the only two mutators and both bump.  The assert is for the third one.)
    double trD=0.0;
    for (size_t i=0;i<this->itsDensityMatrix.rows();++i) trD+=blazem::real(this->itsDensityMatrix(i,i));

    if (itsFactorVersion==this->Version())
        assert(std::abs(trD-itsFactorTrace) <= 1e-10*std::max(std::abs(trD),1.0) &&
               "FactoredRho: the memoized factor is STALE -- D changed without bumping IrrepCD_Core::itsVersion");
    else
    {
        // GUARDED, NOT ASSUMED.  LowRankFactor returns false for a non-PSD D (LAPACK pstrf does not error on
        // one -- it stops early and reports a rank, which would silently TRUNCATE rho), and then the whole
        // route stands down for this serial.  D is PSD for any density assembled from orbitals with
        // non-negative occupations, which is every one today: the only mixer touching D is LINEAR with alpha
        // in [0,1], a CONVEX combination, while Kerker/Pulay/Broyden extrapolate the FIELD.  The fallback is
        // for what would break that -- a density-space Pulay, alpha>1, MP/cold smearing's negative
        // occupations, or a DIFFERENCE of densities behind a DM face.
        // The census rides the memo MISS, which is the right cadence for it: once per density serial, not
        // once per call.  (It lives in the Leaf too, for the Direct route -- the factored route never
        // reaches that body, so without this line GPW_DM_RANK=1 would go dark exactly here.)
        ReportDMRank<T>(this->itsDensityMatrix, this->itsIrrep, this->Version(), this->itsModesVersion, this->itsModes);
        itsL.clear(); itsRank=0;
        // The not-PSD canary prints when THIS block leaves the cone, and re-arms when it is back (itsNotPSDWarned).
        const FactorOutcome made = LowRankFactor<T>(this->itsDensityMatrix, itsL, itsRank, /*warn*/ !itsNotPSDWarned);
        itsFactorable    = made==FactorOutcome::Factored;
        if (made==FactorOutcome::NotPSD) itsNotPSDWarned=true;
        else if (itsFactorable)          itsNotPSDWarned=false;
        ReportFactorHealth(made, this->itsBasisSet->GetNumFunctions(), itsRank);
        itsFactorVersion = this->Version();
        itsFactorTrace   = trD;
    }
    // THE PAY-FOR-ITSELF TEST (FactoredForwardPays: the rigorous r/n times the calibrated margin).  A fat rank is not an error -- it is
    // the answer for a metal at large smearing, where the thermal tail fills the spectrum -- so it takes the fallback, not a throw.
    if (!itsFactorable || !FactoredForwardPays(this->itsBasisSet->GetNumFunctions(), itsRank)) return Leaf::Project(p);

    // ONE integral, TWO representations of D (2026-08-23).  Which form this density holds -- and whether
    // the rank pays -- is decided HERE, where the factor and its memo live; the contraction against
    // <delta_g|chi_i chi_j> is the BASIS's, exactly as the full quadratic form above is.
    // The same two steps as ProjectOnto above, with D in FACTORED form \f$D=LL^\dagger\f$ (L thin,
    // \f$n\times r\f$):
    //     \f$ \rho_a \;=\; \sum_{ij}[LL^\dagger]_{ij}\,\langle f_a|\chi_i\chi_j\rangle
    //             \;=\; \sum_{m}^{r} \big\langle f_a \,\big|\, |[\Phi L]_{m}|^2 \big\rangle \f$
    // -- the same integral, summed over r columns instead of n^2 pairs, i.e. \f$O(n_{pts}nr)\f$ rather
    // than \f$O(n_{pts}n^2)\f$.  Which form is cheaper is this class's call, because the factor and its
    // rank memo are density-matrix state.
    //
    // The FACTORED overload of the same face -- and note there is no longer anything to assert.  It used
    // to test `applyRawFactored` because a tensor that cannot left-multiply a value table leaves that
    // closure empty; MatrixForward's factored overload has a DEFAULT (form D=LL^dagger, delegate), so
    // every implementation answers and which path runs is an optimisation, not a capability (user,
    // 2026-09-09).
    return p.Forward(*this->itsBasisSet).Forward(itsL);
}

template class FactoredRho<FiniteIrrepCD>;
template class FactoredRho<PeriodicIrrepCD<double>>;
template class FactoredRho<PeriodicIrrepCD<dcmplx>>;




rvec3_t GradientContraction(const vec_t<rvec3_t>& g, const vec_t<double>& v, const rsmat_t& m)
{
    // No UT coverage
    assert(v.size      ()==m.columns());
    assert(g.size      ()==m.columns());

    rvec3_t ret(0,0,0);
    for (unsigned int i=0; i<v.size(); i++)
        for (unsigned int j=0; j<v.size(); j++)
            ret+=m(i,j)*(g[i]*v[j]+v[i]*g[j]);
    return ret;
}

// rvec3_t GradientContraction(const Vector<Vec3>& g, const Vector<std::complex<double> >& v, const smat_t<std::complex<double> >& m)
// {
//     // No UT coverage
//     assert(v.size      ()==m.columns());
//     assert(g.size      ()==m.columns());

//     Vec3 ret(0,0,0);
//     for (unsigned int i=1; i<=v.size(); i++)
//         for (unsigned int j=1; j<=v.size(); j++)
//             ret+=m(i-1,j-1)*(g(i)*conj(v(j))+v(i)*conj(g(j)));
//     return real(ret);
// }

} //namespace