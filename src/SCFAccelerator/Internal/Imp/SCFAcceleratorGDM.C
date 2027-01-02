// File: SCFAcceleratorGDM.C  Implementation of Grassmann-manifold direct minimization.
//
// TEMPLATED on T (double | dcmplx).  The COMPLEX generalisation of every step is mechanical but
// must be got exactly right (a stray transpose-instead-of-conjugate-transpose is a no-op for real
// and silently wrong for complex): (a) every M^T becomes M^H (blazem::ctrans); (b) every tangent-
// space inner product <A,B> is the REAL part of the Hermitian Frobenius product Re Tr(A^H B)
// (ReDot below); (c) the diagonal-Hessian denominator sums |d|^2 (Abs2), not d^2.  For T=double
// conj is the identity, so this is bit-identical to the original real GDM.
module;
#include <cassert>
module qchem.SCFAccelerator.Internal.SCFAcceleratorGDM;
import std.compat;
import qchem.SCFAccelerator.Internal.SCFIrrepAcceleratorNull;
import qchem.Diagnostics;   // gdm_angle: the stage-switch measure, printed only
import qchem.Reporting;   // the accelerator files what it was BUILT with, one level into its builder's context
import qchem.FormatGuard;   // FormatGuard
import qchem.Blaze;

namespace qchem::SCFAccelerators
{
using std::cout;
using std::endl;

// ONE [GDM] diagnostic line, written as ONE piece: formatted into its own buffer, then handed to cerr's streambuf in a single sputn when
// the temporary dies.  The per-block accelerators run on threads, and a plain `std::cerr << a << b` chain interleaved with another block's
// and raced on cerr's format state (TSan weekly, 2026-12-07).  (std::osyncstream would do this; libc++ still ships it as experimental.)
struct DiagLine : std::ostringstream
{
    ~DiagLine() { const std::string s=str(); std::cerr.rdbuf()->sputn(s.data(), (std::streamsize)s.size()); }
};

// Scalar conjugate that is the IDENTITY for real T (std::conj(double) would promote to complex).
static inline double Conj(double x){return x;}
static inline dcmplx Conj(dcmplx z){return std::conj(z);}
// Squared magnitude |x|^2 as a real, for both T.
static inline double Abs2(double x){return x*x;}
static inline double Abs2(dcmplx z){return std::norm(z);}

// Tangent-space inner product Re Tr(A^H B) = Re sum_ij conj(A_ij) B_ij (real for both T; the
// Grassmann metric).  For T=double conj is a no-op so this is the ordinary sum(A % B).
template <class T> static double ReDot(const mat_t<T>& A, const mat_t<T>& B)
{
    return std::real(blazem::sum(Schur(blazem::conj(A), B)));
}

// Hermitian part 1/2 (B + B^H) as an hmat_t<T> (symmetric part for real T).  Filled on the lower
// triangle so the HermitianMatrix auto-mirrors the upper as its conjugate and the diagonal is real.
template <class T> static hmat_t<T> hermpart(const mat_t<T>& B)
{
    size_t n=B.rows();
    hmat_t<T> S(n);
    for (size_t i=0;i<n;i++)
        for (size_t j=0;j<=i;j++)
            S(i,j)=0.5*(B(i,j)+Conj(B(j,i)));   // diagonal (j==i) -> real by construction
    return S;
}

// Parallel-transport operator along the Grassmann geodesic whose tangent has SVD H = U diag(theta) V^H
// and start point Y (n x no orthonormal).  Edelman-Arias-Smith eq 2.65 (complex form, V = Vt^H):
//   T = (-Y V sin(theta) + U cos(theta)) U^H + (I - U U^H).
// A tangent W at Y is transported to T*W at the geodesic endpoint.
template <class T> static mat_t<T> TransportOp(const mat_t<T>& Y, const mat_t<T>& U, const rvec_t& theta, const mat_t<T>& Vt)
{
    size_t n=Y.rows(), no=Y.columns();
    blazem::DiagonalMatrix<mat_t<T>> Dc(no),Ds(no);
    for (size_t k=0;k<no;k++){ Dc(k,k)=std::cos(theta[k]); Ds(k,k)=std::sin(theta[k]); }
    mat_t<T> A = -Y*blazem::ctrans(Vt)*Ds + U*Dc;               // n x no  (V = Vt^H)
    mat_t<T> Tm = A*blazem::ctrans(U) - U*blazem::ctrans(U);    // n x n
    for (size_t k=0;k<n;k++) Tm(k,k)+=T(1.0);                   // + I  (the (I - U U^H) part)
    return Tm;
}

//! A GDM_TangentSpace over a set of blocks: component k of every Tangent belongs to itsBlocks[k].  A cheap VIEW (a vector of pointers),
//! built where it is used: the manager's Directions (one per partition cell) and a block stepping alone (one block).
class BlockSpace : public GDM_TangentSpace
{
public:
    explicit BlockSpace(std::vector<GDM_Block*> b) : itsBlocks(std::move(b)) {}
    bool AnyActive() const {for (auto k:itsBlocks) if (k->Active()) return true; return false;}
    virtual bool Continues() const {for (auto k:itsBlocks) if (!k->Continues()) return false; return true;}
    virtual Tangent Gradient() const              {return Each([](const GDM_Block* k){return k->Gradient();});}
    virtual Tangent PreconditionedGradient() const{return Each([](const GDM_Block* k){return k->PreconditionedGradient();});}
    virtual Tangent LastStep() const              {return Each([](const GDM_Block* k){return k->LastStep();});}
    virtual Tangent Precondition(const Tangent& x) const
    {
        Tangent r(x.size()); for (size_t k=0;k<x.size();k++) r[k]=itsBlocks[k]->Precondition(x[k]); return r;
    }
    virtual Tangent Transport(const Tangent& x) const
    {
        Tangent r(x.size()); for (size_t k=0;k<x.size();k++) r[k]=itsBlocks[k]->Transport(x[k]); return r;
    }
    virtual double ModelCurvature(const Tangent& d) const
    {
        double c=0.0; for (size_t k=0;k<d.size();k++) c+=itsBlocks[k]->ModelCurvature(d[k]); return c;
    }
    virtual void SetDirection(const Tangent& d) {for (size_t k=0;k<d.size();k++) itsBlocks[k]->SetDirection(d[k]);}
    virtual Tangent OccupiedFrame() const {return Each([](const GDM_Block* k){return k->OccupiedFrame();});}
    virtual Tangent CarryFrom(const Tangent& x, const Tangent& f) const
    {
        if (x.size()!=itsBlocks.size() || f.size()!=itsBlocks.size())
            throw std::logic_error("BlockSpace::CarryFrom: a stored tangent or frame over another set of blocks");
        Tangent r(x.size()); for (size_t k=0;k<x.size();k++) r[k]=itsBlocks[k]->CarryFrom(x[k], f[k]); return r;
    }
private:
    template <class F> Tangent Each(F f) const {Tangent r; r.reserve(itsBlocks.size()); for (auto k:itsBlocks) r.push_back(f(k)); return r;}
    std::vector<GDM_Block*> itsBlocks;
};

template <class T> tSCFIrrepAcceleratorGDM<T>::tSCFIrrepAcceleratorGDM(const GDMParams& p,const LASolver<T>* las,const Irrep& ir,int /*occ: the RESERVOIR count -- see UseFD*/,
                                                    std::shared_ptr<GDM_DirectionModel> solo, bool soloKeepsHistory)
: itsParams(p), itsSolo(std::move(solo)), itsSoloKeepsHistory(soloKeepsHistory), itsLASolver(las), itsIrrep(ir), itsNocc(0), itsHaveC(false), itsEn(0.0), itsActive(false)
, itsTrust(p.Trust)
{
    assert(itsLASolver);
    if (!itsSolo) throw std::invalid_argument("tSCFIrrepAcceleratorGDM: no solo direction model (the manager's factory must wire one)");
}
template <class T> tSCFIrrepAcceleratorGDM<T>::~tSCFIrrepAcceleratorGDM() {}

template <class T> void tSCFIrrepAcceleratorGDM<T>::UseFD(const hmat_t<T>& F, const hmat_t<T>& DPrime)
{
    itsFp = itsLASolver->Transform(F);           // F' = Vd F V (orthonormal basis)
    const mat_t<T> E = OrbitalGradient<T>(itsFp, DPrime);   // [F',D'] commutator (anti-Hermitian)
    itsEn = GradientNorm<T>(E);
    itsShare = BlockShare(itsIrrep, itsEn, TraceOf<T>(DPrime));
    // Did this reading see a DENSITY (orbitals held, or a non-zero D')?  The composite decides from every block at once (see
    // SCFAcceleratorGDM::CanLineSearch): one block's zero D' may be an honest empty irrep or spin block.
    itsSawADensity = itsHaveC || std::real(blazem::norm(DPrime))>0.0;
    // STANDING-PRECONDITION half 1 (Engageable): is D' IDEMPOTENT, i.e. integer occupations?  For Hermitian
    // D', Tr(D'^2) = sum_ij |D'_ij|^2, so the defect Tr(D') - Tr(D'^2) is >= 0 and vanishes iff every
    // occupation is 0 or 1.  Fermi smearing makes it O(kT * N_frontier) -- enormous beside the tolerance --
    // and it needs NO orbitals, so the ladder can veto a hand-off before this rung ever runs (a smeared MnO
    // measured Tr(D'P_block)=12.80 of 13: the geodesic then ASCENDS and the run degrades to bare mixed
    // steps under the GDM tag -- run 31).
    {
        double trD=0, trD2=0;
        const size_t n=DPrime.rows();
        for (size_t i=0;i<n;i++)
        {
            trD += std::real(T(DPrime(i,i)));
            for (size_t j=0;j<n;j++) { const T d=DPrime(i,j); trD2 += std::real(d*Conj(d)); }
        }
        // Level capacity g (2 for an unpolarized folded doublet D'=2P, 1 per spin channel), read off D' itself:
        // for D'=gP with P a projector, Tr(D'^2)=g Tr(D').  D' is "integer-occupied" iff Tr D'(g-D')=0.
        // THE BLOCK'S OCCUPIED COUNT IS READ OFF D' TOO: Tr(D')/g.  NOT the Create 'occ' -- that is the RESERVOIR's
        // electron count, and a molecular reservoir spans every irrep (the aufbau floats electrons across them), so it
        // is the whole molecule's: CH4 C2v HF handed a1 (3 orbitals occupied) and b1/b2 (1 each) all 10 electrons ->
        // 5 expected orbitals, and GDM declined in EVERY block (OpenWork, user 2026-11-03).  Per block the count is
        // whatever the hand-off's aufbau left there; GDM rotates within the block, so it holds that count.
        const int g = (trD>0) ? std::max(1,(int)std::lround(trD2/trD)) : 1;
        const bool idem = std::fabs(g*trD-trD2) < 1e-6*std::max(1.0,g*trD);
        if (idem) { itsCap=g; itsNocc=(size_t)std::lround(trD/g); }
        if (itsIdempotent && !idem)
            DiagLine() << "[GDM] DECLINING to engage: D' is not idempotent (Tr(D')=" << trD
                      << " vs Tr(D'^2)=" << trD2 << ", capacity " << g << ") -- fractional (Fermi-smeared) occupations are outside "
                         "the integer-occupation determinant manifold GDM rotates." << std::endl;
        itsIdempotent = idem;
    }
    // PRECONDITION CHECK (itsBlockOccupied): is the density actually the projector onto our LEADING itsNocc
    // columns?  Tr(D' P_block) counts how many occupied electrons live in the block GDM is about to rotate:
    // exactly itsNocc under aufbau, short of it under MOM (a different set) or Fermi smearing (fractional
    // over all states).  Checked HERE because this is the only place the true D' is in hand.  Cheap beside
    // the commutator above: nocc x O(n^2).  Only on an idempotent D': a smeared one has no integer count to compare.
    if (itsIdempotent && itsHaveC && itsNocc>0 && itsNocc<=itsCp.columns())
    {
        // Tr(D' P_block) = sum_k <c_k| D' |c_k> over the leading itsNocc columns.  Written as an explicit
        // double loop rather than a Blaze expression: the operand is a column VIEW of itsCp and a symmetric/
        // Hermitian matrix product, and spelling out the contraction keeps the conj() convention unambiguous
        // for both the real and the complex instantiation.
        double inBlock=0.0;
        for (size_t k=0;k<itsNocc;k++)
        {
            T acc{};
            for (size_t i=0;i<itsCp.rows();i++)
                for (size_t j=0;j<itsCp.rows();j++)
                    acc += Conj(itsCp(i,k))*DPrime(i,j)*itsCp(j,k);
            inBlock += std::real(acc);
        }
        const bool ok = std::fabs(inBlock-(double)(itsCap*itsNocc)) < 1e-6*(double)(itsCap*itsNocc);
        if (itsBlockOccupied && !ok)
            DiagLine() << "[GDM] DECLINING to engage: the occupied density is NOT this block's leading " << itsNocc
                      << " orbitals (Tr(D')/" << itsCap << " = " << itsNocc << " occupied, but Tr(D'P_leading) = " << inBlock
                      << " of " << itsCap*itsNocc << ").  D' is idempotent, so the occupied set is a non-aufbau one -- MOM's"
                         " overlap pick.  GDM rotates a leading-index block, so its gradient would sit on a different"
                         " manifold than the density.  Falling back to diagonalizing steps." << std::endl;
        itsBlockOccupied = ok;
    }
}

template <class T> typename LASolver<T>::UUd_t tSCFIrrepAcceleratorGDM<T>::NextOrbitals()
{
    if (const auto F=DiagonalisingFock())        // seed / diagonalize case
    {
        auto t = itsLASolver->SolveOrtho(*F);
        AdoptDiagonalised(t);
        return t;
    }
    return SelfStep();                           // take the full (diagonal-model) step and commit
}
template <class T> std::optional<hmat_t<T>> tSCFIrrepAcceleratorGDM<T>::DiagonalisingFock()
{
    if (ComputeStep()) return std::nullopt;      // a geodesic (or a passive block's own step): SelfStep takes it
    return itsFp;
}
template <class T> void tSCFIrrepAcceleratorGDM<T>::AdoptDiagonalised(const typename LASolver<T>::UUd_t& t)
{
    itsCp    = std::get<1>(t);                   // orthonormal-basis orbitals (n x n)
    itsHaveC = true;
    itsHavePrev = false; itsPrevPassive=false;   // a diagonalizing step breaks every direction model's history
    itsForceDiag = false;                        // the forced diagonalize has now HAPPENED: re-arm the geodesic
    itsTrust = itsParams.Trust;                  // and give the fresh direction the full trust radius back
}
// A step OUTSIDE the direct-min loop (a fixed-point step: another block not ready, or the mixing phase), taken at full length.
// THE BLOCKED STEP runs the manager's direction phase between every block's ComputeStep and this call (tBlocked_WF::DoSCFIteration), so
// the direction normally comes from the PARTITION's model: under Joint the joint model steps over every block that computed a step, and
// the history runs on through the fixed-point step as it does under PerBlock (OpenWork "GDM direction chosen by data", lane A 2026-12-22:
// Joint used to reset its history at every lone step, which cost a one-block run 9 -> 15 iterations on LiCoO2 and kept the polarized atoms
// from ever continuing).  A block stepped with no direction phase (NextOrbitals called directly) steps ALONE on its solo model: under
// PerBlock that is its partition model; under Joint the lone step breaks the history (the joint model cannot follow one block alone).
template <class T> typename LASolver<T>::UUd_t tSCFIrrepAcceleratorGDM<T>::SelfStep()
{
    const bool alone=!itsManagerDirected;
    if (alone) StepAlone();
    auto r=OrbitalsAt(1.0,true);
    if (alone && !itsSoloKeepsHistory) { itsHavePrev=false; itsPrevPassive=false; }
    return r;
}

// Compute the search direction and geodesic for the current Fock, WITHOUT moving the
// orbitals.  Caches everything OrbitalsAt() needs (geodesic SVD, pc orbitals/energies and
// the pending CG history).  Returns false in the seed/diagonalize case (no step computed).
template <class T> bool tSCFIrrepAcceleratorGDM<T>::ComputeStep()
{
    itsActive=false;
    size_t n=itsFp.rows(), no=itsNocc;
    // itsForceDiag: an EXHAUSTED RejectStep armed a diagonalizing step.  Report "no geodesic" WITHOUT
    // clearing the flag -- it is cleared only when a diagonalize has actually happened (NextOrbitals),
    // so a query cannot consume the guarantee the bail-out contract owes the caller.
    if (itsForceDiag) return false;
    // The leading-block precondition (see UseFD): refuse rather than optimise the wrong manifold.  This must
    // gate ComputeStep and not merely Ready(), because NextOrbitals() TAKES the step whenever ComputeStep
    // succeeds -- a check only in Ready() would still let the fallback path commit a full geodesic step.
    if (!itsBlockOccupied) return false;
    // The idempotency half, for the same reason (D-DEGEN-FILL, 2026-11-08): a declined (fractional) D' must not get a geodesic either.
    // Only Ready() checked it, so the fallback path took ONE held integer step from a shared degenerate level -- boron LDA's first
    // iterate jumped to the symmetry-broken state and GDM re-engaged on it (2.4 mHa below the shared state the Ladder converged).
    if (!itsIdempotent) return false;
    if (!itsHaveC || itsEn>=itsParams.EngageBelowFD) return false;
    // A PASSIVE block (no electrons, or every orbital full) has no occupied-virtual pair, so no geodesic: its density is
    // 0 or g*1 whatever its orbitals, and its step is a plain diagonalization of F' -- exact, and it keeps the block's
    // levels honest for the aufbau and the gap.  It must still report a step: the composite takes a geodesic only when
    // EVERY block does, and an empty a2 (CH4 C2v) would otherwise veto the whole minimizer.
    if (no==0 || no>=n)
    {
        itsPassiveStep = itsLASolver->SolveOrtho(itsFp);
        return true;
    }
    itsActive=true;
    size_t nv=n-no;

    rvec_t eo, ev; mat_t<T> Ro, Rv, CoccPC, CvirPC, Fov;
    // Fock in the current MO (orthonormal) basis, its blocks, and (1) the pseudo-canonical split: diagonalize
    // the occ-occ and virt-virt blocks (Hermitian -> real energies).  A lambda because the aufbau re-pick
    // below redoes it once on the re-picked block.
    auto pseudoCanonical=[&]()
    {
        mat_t<T> FMO  = blazem::ctrans(itsCp)*itsFp*itsCp;
        hmat_t<T> Foo = hermpart<T>(blazem::submatrix(FMO,0 ,0 ,no,no));
        hmat_t<T> Fvv = hermpart<T>(blazem::submatrix(FMO,no,no,nv,nv));
        Fov = blazem::submatrix(FMO,no,0,nv,no);
        blazem::eigen(Foo, eo, Ro);
        blazem::eigen(Fvv, ev, Rv);
        CoccPC = blazem::submatrix(itsCp,0,0 ,n,no)*Ro;
        CvirPC = blazem::submatrix(itsCp,0,no,n,nv)*Rv;
    };
    pseudoCanonical();
    // (1b) AUFBAU RE-PICK (GDMParams::AufbauTol).  The geodesic only ever rotates WITHIN the block it holds, so
    // a virtual of this block lying below one of its occupied levels is never repaired by descent: GDM crawls
    // to the best state OF THAT MANIFOLD.  Re-choose the occupied set as the lowest-energy `no` of the
    // pseudo-canonical orbitals (both sets are orthonormal and span the whole space, so the re-picked columns
    // are a valid orbital set), restart CG on the new manifold, and redo the split.  Eigenvalues come back
    // ascending, so the test is one comparison: lowest virtual vs highest occupied.
    if (itsParams.AufbauTol>0 && ev[0] < eo[no-1]-itsParams.AufbauTol)
    {
        if (itsRepicks < itsParams.AufbauMaxRepicks)
        {
            std::vector<std::pair<double,size_t>> all;          // (energy, column in [CoccPC | CvirPC])
            for (size_t i=0;i<no;i++) all.push_back({eo[i],i});
            for (size_t a=0;a<nv;a++) all.push_back({ev[a],no+a});
            std::stable_sort(all.begin(),all.end(),[](const auto& x,const auto& y){return x.first<y.first;});
            size_t moved=0;
            mat_t<T> Cnew(n,n);
            for (size_t k=0;k<n;k++)
            {
                const size_t c=all[k].second;
                if (k<no && c>=no) moved++;                     // a virtual promoted into the occupied block
                blazem::column(Cnew,k) = (c<no) ? blazem::column(CoccPC,c) : blazem::column(CvirPC,c-no);
            }
            DiagLine() << "[GDM] AUFBAU RE-PICK (block occ " << no << "): lowest virtual " << ev[0]
                      << " < highest occupied " << eo[no-1] << " Ha -- " << moved
                      << " orbital(s) swapped into the occupied block, CG restarted" << std::endl;
            itsCp = Cnew;
            itsHavePrev = false;
            itsRepicks++;
            pseudoCanonical();
        }
        else if (itsRepicks == itsParams.AufbauMaxRepicks)
        {
            DiagLine() << "[GDM] AUFBAU RE-PICK GAVE UP after " << itsRepicks << " swaps in this block (occ " << no
                      << "): the frontier crosses back after every swap, so it has NO integer aufbau solution -- the"
                         " ground state is fractional (use smearing).  Continuing on the non-aufbau manifold." << std::endl;
            itsRepicks++;                                       // say it once
        }
    }
    mat_t<T> g = blazem::ctrans(Rv)*Fov*Ro;      // nv x no  orbital gradient (o-v block)

    // (2) Preconditioned gradient (compact).  The gap is FLOORED to keep the preconditioner positive-definite
    // (GDMParams::PCFloor): it vanishes on a near-degenerate pair and goes NEGATIVE on a non-aufbau one (a hole), and an
    // unfloored quotient then either explodes or flips sign into an ascent direction.  A preconditioner is a metric, not the
    // Hessian, so flooring rescales stiff modes and never costs the descent property.
    mat_t<T> PG(nv,no);
    for (size_t a=0;a<nv;a++)
        for (size_t i=0;i<no;i++)
            PG(a,i) = g(a,i)/std::max(ev[a]-eo[i], itsParams.PCFloor);

    // THE STAGE-SWITCH MEASURE, printed only (row "GDM direction chosen by data"; row 392's (ii): intensive, free of g and block size): the
    // largest Newton rotation angle max_ai |F_ai|/(e_a - e_i) at the floored denominator, beside [F,D] and the frontier gap.
    if (qchem::Diagnostics::Enabled("gdm_angle"))
    {
        double theta=0.0;
        for (size_t a=0;a<nv;a++) for (size_t i=0;i<no;i++) theta=std::max(theta, std::abs(PG(a,i)));
        DiagLine() << "[gdm_angle] occ " << no << "/" << n << (itsHavePrev ? " cont " : " FRESH ") << "FD " << itsEn << " gap " << ev[0]-eo[no-1]
                   << " theta " << theta << std::endl;
    }
    // (3) The transport from the last point, when a committed geodesic connects us to it (the direction model's history
    // crosses it through Transport/LastStep).  Built here, at the point, because it is a pure function of this point.
    if (itsHavePrev) itsSTr = TransportOp<T>(itsYprev,itsUgeo,itsSgeo,itsVtgeo);

    itsScoccPC=CoccPC; itsScvirPC=CvirPC; itsSeo=eo; itsSev=ev; itsSRo=Ro; itsSg=g; itsSPG=PG;
    itsHaveDir=false;   // the direction comes from the manager (ComputeDirection) or StepAlone
    itsManagerDirected=false;
    return true;
}

//=== The tangent face (GDMDirection): what a space asks of this block at its current point ===================================
template <class T> bool tSCFIrrepAcceleratorGDM<T>::Continues() const
{
    return itsActive ? itsHavePrev : itsPrevPassive;
}
template <class T> BlockTangent tSCFIrrepAcceleratorGDM<T>::Gradient() const
{
    if (!itsActive) return BlockTangent(mat_t<T>());
    return BlockTangent(mat_t<T>(itsScvirPC*itsSg));
}
template <class T> BlockTangent tSCFIrrepAcceleratorGDM<T>::PreconditionedGradient() const
{
    if (!itsActive) return BlockTangent(mat_t<T>());
    return BlockTangent(mat_t<T>(itsScvirPC*itsSPG));
}
template <class T> BlockTangent tSCFIrrepAcceleratorGDM<T>::Precondition(const BlockTangent& x) const
{
    if (!itsActive) return BlockTangent(mat_t<T>());
    const size_t no=itsSeo.size(), nv=itsSev.size();
    mat_t<T> c = blazem::ctrans(itsScvirPC)*x.As<T>();
    for (size_t a=0;a<nv;a++)
        for (size_t i=0;i<no;i++)
            c(a,i) /= std::max(itsSev[a]-itsSeo[i], itsParams.PCFloor);
    return BlockTangent(mat_t<T>(itsScvirPC*c));
}
// The diagonal model's curvature <d, P^-1 d>, with the SAME floor as the preconditioner: an indefinite <d,Hd> would make the
// model step -<g,d>/<d,Hd> meaningless, so a hole would cost the model step rather than merely bias it.
template <class T> double tSCFIrrepAcceleratorGDM<T>::ModelCurvature(const BlockTangent& x) const
{
    if (!itsActive) return 0.0;
    const size_t no=itsSeo.size(), nv=itsSev.size();
    const mat_t<T> d = blazem::ctrans(itsScvirPC)*x.As<T>();
    double dHd=0.0;
    for (size_t a=0;a<nv;a++)
        for (size_t i=0;i<no;i++) dHd += Abs2(d(a,i))*std::max(itsSev[a]-itsSeo[i], itsParams.PCFloor);
    return dHd;
}
// Parallel transport along the last committed geodesic, then into this point's pseudo-canonical occupied frame (Ro).
template <class T> BlockTangent tSCFIrrepAcceleratorGDM<T>::Transport(const BlockTangent& x) const
{
    if (!itsActive) return BlockTangent(mat_t<T>());
    if (!itsHavePrev) throw std::logic_error("GDM Transport: no committed geodesic connects this point to the last one");
    return BlockTangent(mat_t<T>(itsSTr*x.As<T>()*itsSRo));
}
// The committed step s = frac * H at the last point, carried here (a geodesic's own tangent transported along it).
template <class T> BlockTangent tSCFIrrepAcceleratorGDM<T>::LastStep() const
{
    if (!itsActive) return BlockTangent(mat_t<T>());
    if (!itsHavePrev) throw std::logic_error("GDM LastStep: no committed geodesic");
    return BlockTangent(mat_t<T>(itsFracPrev*(itsSTr*itsHprev*itsSRo)));
}
// A stored tangent carried to this point at the same density (a restore).  A block passive NOW has nothing to carry: its component is
// empty, as every passive block's tangent is.  A block ACTIVE now whose saved frame or tangent is empty (the block was passive, or stepped
// without a geodesic, when the history was saved) gets the ZERO tangent of its own shape: the saved pair holds nothing in it, and the
// active-block algebra (Dot, Precondition, Transport) needs the n x nocc shape.  A frame of another shape is a broken invariant: the
// manager's hand-over (HandOverAdopted) has already dropped a history whose irrep, n or occupied count differs from this run's.
template <class T> BlockTangent tSCFIrrepAcceleratorGDM<T>::CarryFrom(const BlockTangent& x, const BlockTangent& frame) const
{
    if (!itsActive) return BlockTangent(mat_t<T>());
    const mat_t<T>& X=x.As<T>();
    const mat_t<T>& Y=frame.As<T>();
    if (X.rows()==0 || Y.rows()==0) return BlockTangent(mat_t<T>(itsScoccPC.rows(), itsScoccPC.columns(), T(0)));
    if (Y.rows()!=itsScoccPC.rows() || Y.columns()!=itsScoccPC.columns() || X.rows()!=Y.rows() || X.columns()!=Y.columns())
        throw std::logic_error("GDM CarryFrom: a saved frame or tangent of another shape than this block's occupied orbitals");
    return BlockTangent(CarryToFrame<T>(X, Y, itsScoccPC));
}
template <class T> GDMHistory::Block tSCFIrrepAcceleratorGDM<T>::Identity() const
{
    return GDMHistory::Block{itsIrrep.Label(), size_t(itsFp.rows()), itsNocc, OccupiedFrame()};
}

// Take d (ambient, any components outside the virtual span drop out) as the line search's t = 1: project, SVD -> geodesic.
template <class T> void tSCFIrrepAcceleratorGDM<T>::SetDirection(const BlockTangent& x)
{
    itsManagerDirected=true;   // a passive block is directed too: its step is its diagonalization, and the space's history holds
    if (!itsActive) return;
    const mat_t<T> d = blazem::ctrans(itsScvirPC)*x.As<T>();
    itsSH = itsScvirPC*d;
    blazem::svd(itsSH,itsSU,itsSs,itsSVt);
    itsHaveDir=true;
}
// A block on its own: the diagonal-model steepest-descent step, t* = <g,Pg>/<Pg,P^-1 Pg> (= 1 for this pure diagonal model).
template <class T> void tSCFIrrepAcceleratorGDM<T>::StepAlone()
{
    if (!itsActive) { itsSolo->Reset(); return; }   // passive: it diagonalizes (as Directions resets an all-passive space's model)
    if (!itsSoloKeepsHistory) itsSolo->Reset();      // Joint: the solo model never carries history from step to step
    BlockSpace sp({this});
    itsSolo->Step(sp);
}

// BAIL-OUT (the RejectStep contract): the caller evaluated the step we proposed and it was NOT acceptable.
// Two things are wrong with a rejected direction and we address both.  (1) The CONJUGACY HISTORY: a CG
// direction is built from the previous one, so one bad direction poisons every direction after it -- drop it
// and fall back to steepest descent, which is the direction a line search can always make progress along IF
// the energy is a continuous function of t.  (2) The STEP SCALE: shrink the trust radius, so the retry probes
// a genuinely smaller neighbourhood instead of re-proposing the same rotation the caller just rejected.
//
// Backing off has a floor.  Below TrustMin we are no longer testing the direction, we are testing whether
// E(t) -> E(0) at all -- and it does not when the CALLER's occupation decision jumps branch between trial
// points (measured on MnO: the best of 12 backtracks still +14.5 Ha at t=2.4e-4, which is a DISCONTINUITY in
// t, not a bad direction; doc/SymmetryUpgradePlan.md 7 step 7).  No trust radius can fix that, so we stop
// pretending and declare EXHAUSTED -- arming itsForceDiag, which is what makes the caller's fallback safe.
template <class T> bool tSCFIrrepAcceleratorGDM<T>::ShrinkTrust()
{
    itsHavePrev = false;                 // (1) the history produced a rejected direction -- every model restarts
    itsTrust   *= itsParams.TrustBackoff;// (2) and probe a smaller neighbourhood
    if (itsTrust < itsParams.TrustMin)
    {
        itsForceDiag = true;             // EXHAUSTED: Ready()/ComputeStep() now false => caller may fall back
        return false;
    }
    return true;
}
template <class T> bool tSCFIrrepAcceleratorGDM<T>::RejectStep()
{
    if (!ShrinkTrust()) return false;
    if (!ComputeStep()) return false;    // rebuild the point (unchanged orbitals); false => also exhausted
    StepAlone();                         // ShrinkTrust broke the history: the solo model restarts (-Pg, tighter trust)
    return true;
}

template <class T> double tSCFIrrepAcceleratorGDM<T>::StepFraction(double t) const
{
    double frac = t;                   // t is a fraction of the direction model's step
    // Trust radius: cap the largest principal rotation angle (cf. ComputeStep).
    const double amax = (itsSs.size()>0) ? blazem::max(itsSs)*frac : 0.0;
    // The optimizer evaluates itsTrust/amax past this guard (inf at amax=0), then 0*inf at t=0: a discarded NaN that trips the NaN trap
    // (doc/Records/FPTrap.md site 3).  max(amax, DBL_MIN) keeps that speculated quotient finite; where the cap applies amax > itsTrust >= 0,
    // so the max IS amax and the bits are the old ones, for any trust.
    if (amax>itsTrust) frac *= itsTrust/std::max(amax, std::numeric_limits<double>::min());
    return frac;
}

// dE/ds(0) = 2 g w Re<Gradient, H>, times the fraction s the trial at t moves (the declaration derives it).
template <class T> double tSCFIrrepAcceleratorGDM<T>::LinearΔE(double t) const
{
    if (!itsActive) return 0.0;   // PASSIVE (no occupied-virtual pair): its density is 0 or g, whatever its orbitals
    if (!itsHaveDir) throw std::logic_error("GDM LinearΔE: no direction for this point (the manager's ComputeDirection was not called)");
    const double w = itsIrrep.sym ? itsIrrep.sym->GetWeight() : 1.0;   // the block's weight in the run's density (1: no symmetry)
    const double slope = 2.0*double(itsCap)*w*Dot(Gradient(), BlockTangent(mat_t<T>(itsSH)));
    return slope*StepFraction(t);
}

// Orbitals at geodesic fraction t of the default step (subject to the trust radius).  With
// commit=true the orbitals and the CG history are updated (a real step); with commit=false
// it is a pure trial used to evaluate the energy in a line search.
template <class T> typename LASolver<T>::UUd_t tSCFIrrepAcceleratorGDM<T>::OrbitalsAt(double t, bool commit)
{
    size_t n=itsCp.rows(), no=itsNocc, nv=n-no;
    if (no==0 || no>=n)   // PASSIVE (see ComputeStep): the diagonalization, at every t
    {
        if (commit) { itsCp = std::get<1>(itsPassiveStep); itsHavePrev=false; itsPrevPassive=true; }
        return itsPassiveStep;
    }
    if (!itsHaveDir) throw std::logic_error("GDM OrbitalsAt: no direction for this point (the manager's ComputeDirection was not called)");
    const double frac = StepFraction(t);   // t, trust-capped
    rvec_t theta = itsSs*frac;
    blazem::DiagonalMatrix<mat_t<T>> Dc(no),Ds(no);
    for (size_t k=0;k<no;k++){ Dc(k,k)=std::cos(theta[k]); Ds(k,k)=std::sin(theta[k]); }
    // Geodesic Y(t) = Y V cos(theta) V^H + U sin(theta) V^H, with V = itsSVt^H (SVD H = U s itsSVt).
    mat_t<T> Co = itsScoccPC*blazem::ctrans(itsSVt)*Dc*itsSVt + itsSU*Ds*itsSVt;   // new occupied

    // THE VIRTUALS RIDE THE SAME GEODESIC (OpenWork §3, fixed 2026-10-27).  The step is the unitary exp(A) whose occ->vir
    // block is H = U s V^H; on the virtual block it acts as  X_v(theta) = X_v + U (cos theta - 1) U^H X_v - Y V sin theta U^H X_v,
    // so virtual column a stays the continuation of pseudo-canonical virtual a and keeps its energy itsSev[a] to O(theta).
    // It USED TO complete the set by an SVD of the projected virtuals: their singular values are all ~1, so the SVD returned
    // an ARBITRARY rotation and reordering of the virtual space, and e[no+a]=itsSev[a] then labelled each virtual with another
    // one's energy (up to 2.7 Ha on Si k211) -- harmless to GDM (every step re-derives its energies from F) but fatal to every
    // consumer of the wave function's (C, eps): the response's sum over states (chi0 5x too small on Si, 400x on NiO), the gap.
    blazem::DiagonalMatrix<mat_t<T>> Dcm1(no);
    for (size_t k=0;k<no;k++) Dcm1(k,k)=std::cos(theta[k])-1.0;
    const mat_t<T> UhXv = blazem::ctrans(itsSU)*itsScvirPC;                                   // no x nv
    mat_t<T> Cv = itsScvirPC + itsSU*Dcm1*UhXv - itsScoccPC*blazem::ctrans(itsSVt)*Ds*UhXv;   // new virtuals

    mat_t<T> Cnew(n,n);
    blazem::submatrix(Cnew,0,0 ,n,no) = Co;
    blazem::submatrix(Cnew,0,no,n,nv) = Cv;
    rvec_t e(n);
    for (size_t i=0;i<no;i++) e[i]    = itsSeo[i];
    for (size_t a=0;a<nv;a++) e[no+a] = itsSev[a];

    if (commit)
    {
        itsTrust = itsParams.Trust;   // an ACCEPTED step earns the full trust radius back (see RejectStep)
        itsYprev=itsScoccPC; itsUgeo=itsSU; itsVtgeo=itsSVt; itsSgeo=theta;
        itsHprev=itsSH; itsFracPrev=frac; itsHavePrev=true; itsPrevPassive=false;
        itsCp = Cnew;
    }
    mat_t<T> Uao = itsLASolver->BackTransform(Cnew);
    return std::make_tuple(Uao,Cnew,e);
}

//----------------------------------------------------------------------------------------
// Non-irrep (aggregate) code
//
SCFAcceleratorGDM::SCFAcceleratorGDM(const GDMParams& p, GDMParams::Partition part, GDM_ModelFactory models)
    : itsParams(p), itsPartition(part), itsModelFactory(std::move(models)), itsEn(0.0)
{
    if (!itsModelFactory) throw std::invalid_argument("SCFAcceleratorGDM: no direction-model factory (the seam is not optional)");
    auto probe=itsModelFactory();
    if (!probe) throw std::invalid_argument("SCFAcceleratorGDM: the direction-model factory made a null model");
    // Cursor-relative, at its own construction (as DIIS): the builder opened the context; inert outside a run.
    report::Set("type",          "GDM");
    report::Set("engageBelowFD", p.EngageBelowFD);
    report::Set("trust",         p.Trust);
    report::Set("trustBackoff",  p.TrustBackoff);
    report::Set("trustMin",      p.TrustMin);
    report::Set("direction",     probe->Name());
    report::Set("partition",     part==GDMParams::Partition::Joint ? "Joint" : "PerBlock");
    if (part==GDMParams::Partition::Joint) itsJointModel=std::move(probe);
}
SCFAcceleratorGDM::~SCFAcceleratorGDM() {}

// ONE templated body behind the two typed Create overloads (§6): the child is typed by the BLOCK, the
// manager registers only its scalar GDM_Block face.
template <class T> tSCFIrrepAccelerator<T>* SCFAcceleratorGDM::CreateT(const LASolver<T>* las,const Irrep& qns,int occ)
{
    if (occ>0)
    {
        std::shared_ptr<GDM_DirectionModel> model(itsModelFactory());
        if (!model) throw std::invalid_argument("SCFAcceleratorGDM: the direction-model factory made a null model");
        auto* irrep=new tSCFIrrepAcceleratorGDM<T>(itsParams,las,qns,occ,model,itsPartition==GDMParams::Partition::PerBlock);
        itsIrreps.push_back(irrep);
        itsBlockModels.push_back(std::move(model));
        return irrep;
    }
    return new tSCFIrrepAcceleratorNull<T>(las,qns);
}
std::optional<double> SCFAcceleratorGDM::LinearΔE(double t) const
{
    double sum=0.0;
    for (const GDM_Block* b : itsIrreps) sum += b->LinearΔE(t);
    return sum;
}

tSCFIrrepAccelerator<double>* SCFAcceleratorGDM::Create(const LASolver<double>* las,const Irrep& qns,int occ)
{ return CreateT(las,qns,occ); }
tSCFIrrepAccelerator<dcmplx>* SCFAcceleratorGDM::Create(const LASolver<dcmplx>* las,const Irrep& qns,int occ)
{ return CreateT(las,qns,occ); }

double SCFAcceleratorGDM::GetError() const
{
    double e=0.0;
    for (auto k:itsIrreps) e=WorstIrrep(e, k->GetError());
    return e;
}
OccupiedNorm SCFAcceleratorGDM::GetOccupiedNorm() const
{
    if (GetError()==0.0) return {};
    OccupiedNorm s;
    for (auto k:itsIrreps) s+=k->GetOccupiedShare();
    return s;
}

// The DIRECTION phase (every block has its gradient): each partition cell's model Steps over a view of its blocks.  A cell whose blocks
// are all passive diagonalizes, so its model resets.
void SCFAcceleratorGDM::ComputeDirection() {Directions();}

void SCFAcceleratorGDM::SeedRow()
{
    itsSeeded=true;
    for (auto* k : itsIrreps) k->ArmDiagonalise();
}

std::optional<GDMHistory> SCFAcceleratorGDM::MakeGDMHistory() const
{
    // An exact resume that converged on its seed row never handed the saved history over: the state is still the one it was saved with.
    // (Without a seed row a waiting history is not returned: another rung may have moved the density since.)
    if (itsSeeded && itsAdopted) return itsAdopted;
    GDMHistory h;
    for (const auto* k : itsIrreps) h.blocks.push_back(k->Identity());
    auto add=[&](const GDM_DirectionModel& m, std::vector<size_t> blocks)
    {
        auto mh=m.MakeHistory();
        if (!mh) return;
        if (h.model.empty()) h.model=m.Name();
        // The frame the pairs live against is the model's own (where it last stepped), which may be one point behind the blocks'.
        for (size_t j=0;j<blocks.size() && j<mh->frame.size();j++) h.blocks[blocks[j]].frame=mh->frame[j];
        GDMHistory::Space sp{std::move(blocks), mh->rho, {}, {}};
        for (auto& v:mh->s) sp.s.push_back(std::move(v));
        for (auto& v:mh->y) sp.y.push_back(std::move(v));
        h.spaces.push_back(std::move(sp));
    };
    if (itsPartition==GDMParams::Partition::Joint)
    {
        std::vector<size_t> all(itsIrreps.size()); for (size_t k=0;k<all.size();k++) all[k]=k;
        if (itsJointModel) add(*itsJointModel, all);
    }
    else
        for (size_t k=0;k<itsBlockModels.size();k++) add(*itsBlockModels[k], {k});
    if (h.spaces.empty()) return std::nullopt;
    return h;
}

bool SCFAcceleratorGDM::AdoptGDMHistory(const GDMHistory& h)
{
    if (itsParams.DirectionModel!=GDMParams::Direction::LBFGS) return false;   // PR-CG keeps no curvature to start from
    itsAdopted=h;
    return true;
}

// THE SAVED HISTORY'S HAND-OVER, at the first direction phase (the blocks exist and every block has read its first D'): each model takes
// its space's pairs.  The saved blocks must be this run's, block for block (irrep, size): the restore's fingerprint refused anything else,
// so a mismatch there throws.  The OCCUPIED COUNT can legitimately differ: a restored stage may run DIIS first (the Ladder's first rung)
// and move an electron between irreps or k blocks before GDM engages.  Then the whole history is DROPPED, with a line and a report entry
// (the policy row RestoredGDMHistory's KEEP says so), and the models start cold.  A space saved under another partition is not this run's
// and is dropped with a line (a stated partition differs from the producer's).
void SCFAcceleratorGDM::HandOverAdopted()
{
    if (!itsAdopted) return;
    GDMHistory h=std::move(*itsAdopted);
    itsAdopted.reset();
    if (h.blocks.size()!=itsIrreps.size())
        throw std::logic_error("GDM history: saved over "+std::to_string(h.blocks.size())+" blocks, this run has "+std::to_string(itsIrreps.size()));
    for (size_t k=0;k<itsIrreps.size();k++)
    {
        const GDMHistory::Block now=itsIrreps[k]->Identity();
        if (now.irrep!=h.blocks[k].irrep || now.n!=h.blocks[k].n)
            throw std::logic_error("GDM history: saved block "+std::to_string(k)+" is "+h.blocks[k].irrep+" (n "+std::to_string(h.blocks[k].n)
                                   +"), this run's is "+now.irrep+" (n "+std::to_string(now.n)+")");
    }
    for (size_t k=0;k<itsIrreps.size();k++)
    {
        const GDMHistory::Block now=itsIrreps[k]->Identity();
        if (now.nocc==h.blocks[k].nocc) continue;
        const std::string why="block "+std::to_string(k)+" ("+now.irrep+") held "+std::to_string(h.blocks[k].nocc)+" occupied when saved, "
                              +std::to_string(now.nocc)+" now (an electron moved between blocks before GDM engaged)";
        report::Set("savedHistory", "DROPPED: "+why);
        DiagLine() << "[GDM] saved history DROPPED: " << why << "; the L-BFGS starts cold" << std::endl;
        return;
    }
    auto modelHistory=[&](const GDMHistory::Space& sp)
    {
        GDM_DirectionModel::History mh;
        mh.rho=sp.rho;
        for (const auto& v:sp.s) mh.s.push_back(v);
        for (const auto& v:sp.y) mh.y.push_back(v);
        for (size_t b:sp.blocks) mh.frame.push_back(h.blocks.at(b).frame);
        return mh;
    };
    size_t taken=0;
    for (const auto& sp : h.spaces)
    {
        const bool joint=sp.blocks.size()==itsIrreps.size() && itsIrreps.size()>1;
        if (itsPartition==GDMParams::Partition::Joint && (joint || itsIrreps.size()==1))
            taken+=itsJointModel->Adopt(modelHistory(sp)) ? sp.rho.size() : 0;
        else if (itsPartition==GDMParams::Partition::PerBlock && sp.blocks.size()==1)
            taken+=itsBlockModels[sp.blocks[0]]->Adopt(modelHistory(sp)) ? sp.rho.size() : 0;
    }
    DiagLine() << "[GDM] saved history: " << taken << " of " << h.Pairs() << " pair(s) handed to the models"
               << (taken<h.Pairs() ? " (a space saved under another partition is dropped)" : "") << std::endl;
}

void SCFAcceleratorGDM::Directions()
{
    HandOverAdopted();
    if (itsPartition==GDMParams::Partition::Joint)
    {
        BlockSpace sp(itsIrreps);
        if (sp.AnyActive()) itsJointModel->Step(sp); else itsJointModel->Reset();
        return;
    }
    for (size_t k=0;k<itsIrreps.size();k++)
    {
        if (!itsIrreps[k]->Active()) { itsBlockModels[k]->Reset(); continue; }
        BlockSpace sp({itsIrreps[k]});
        itsBlockModels[k]->Step(sp);
    }
}

// The direct-min driver runs only when EVERY irrep can take a geodesic step; if any is still seeding or
// above EngageBelowFD, the iterator falls back to a stable MIXED fixed-point step instead.
bool SCFAcceleratorGDM::RejectStep()
{
    // Reject in EVERY irrep -- they all contributed to the step the caller rejected, and every one of them
    // must arm its own forced diagonalize if it is exhausted, or the fallback is unsafe for that block.
    // Deliberately NOT short-circuited: `all &= k->ShrinkTrust()` would skip the rest on the first false.
    // A PASSIVE block (no occupied-virtual pair: its step is a diagonalization) took no geodesic, so it has nothing to shrink and
    // casts no vote -- it would otherwise "retry" forever and an all-passive composite would never fall back.  So: at least one
    // block that stepped (Active), and every one of those can retry.
    bool all=false;
    for (auto k:itsIrreps) if (k->Active()) all=true;
    for (auto k:itsIrreps) if (k->Active()) { const bool retry=k->ShrinkTrust(); all = all && retry; }
    // A retry is offered only if EVERY irrep can still retry: the line search takes ONE t across all of
    // them, so a retry is only meaningful when they all still hold a usable direction.
    if (!all) return false;
    // The retry's directions: every model restarts (the shrink broke each block's history), so this is the diagonal-model
    // steepest-descent step in every space, under the tighter trust radius.
    for (auto& m:itsBlockModels) m->Reset();
    if (itsJointModel) itsJointModel->Reset();
    Directions();
    return true;
}

// A READING AGAINST NO DENSITY IS NOT A MEASUREMENT (OpenWork §3D "GDM from a molecule's SAD seed", lane A 2026-12-07; decided here, at
// the composite, per lane B's review).  Before the wave function's first fill every block's D' is the ZERO placeholder (tIrrepWF's
// constructor), so the seed Fock's UseFD read [F',0] = 0 exactly in every block -- under any engage gate -- and a standalone GDM then
// line-searched iteration 1 from the raw seed orbitals (H2O LDA from its matrix-free SAD seed: E(t=0) +45.7 Ha, refused at +42 Ha, where
// DIIS's first diagonalisation lands at -9.3).  The placeholder is zero in EVERY block at once, while an honest empty block (an empty irrep,
// CH4 C2v's a2; an empty spin block) sits beside occupied ones whose D' is not: so the reading is unmeasured only when NO block saw a density.
// Decided per block it held a Ladder's GDM rung back one iteration after hand-off on the empty block's zero (lane B's review).
bool SCFAcceleratorGDM::CanLineSearch() const
{
    if (itsIrreps.empty()) return false;
    bool sawADensity=false;
    for (auto k:itsIrreps)
    {
        if (!k->Ready()) return false;
        sawADensity = sawADensity || k->SawADensity();
    }
    return sawADensity;
}

// The STANDING precondition, per irrep (see the interface contract): optimistically true before any UseFD
// (nothing is known yet -- the per-iteration CanLineSearch still gates the actual step), false as soon as
// any irrep has seen a non-idempotent D' (smearing) or a non-leading-block occupation (MOM).
bool SCFAcceleratorGDM::Engageable() const
{
    for (auto k:itsIrreps) if (!k->Engageable()) return false;
    return true;
}

void SCFAcceleratorGDM::ShowLabels(std::ostream& os) const { os << "  |∇|  Nactive"; }
void SCFAcceleratorGDM::ShowConvergence(std::ostream& os) const
{
    qchem::FormatGuard keep(os);
    os << std::scientific << GetError() << " ";
    size_t nactive=0;
    for (auto k:itsIrreps)
        if (k->Active()) nactive++;

    if (nactive>0)
        os << std::setw(4) << nactive;
    else
        os << "    ";

    os << "    ";
}

template class tSCFIrrepAcceleratorGDM<double>;
template class tSCFIrrepAcceleratorGDM<dcmplx>;

} //namespace
