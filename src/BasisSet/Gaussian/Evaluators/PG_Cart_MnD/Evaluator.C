// File: BasisSet/Gaussian/Evaluators/PG_Cart_MnD/Evaluator.C
//! \file BasisSet/Gaussian/Evaluators/PG_Cart_MnD/Evaluator.C
//! \brief First concrete molecular evaluator (Goal B): the NON-RELATIVISTIC, CARTESIAN polarized-Gaussian basis integrated by
//! McMurchie-Davidson (hence PG_Cart_MnD::NR_Evaluator).
//! \ingroup qcGaussian_BS
//
// First concrete molecular evaluator (Goal B): the NON-RELATIVISTIC, CARTESIAN polarized-Gaussian basis
// integrated by McMurchie-Davidson (hence PG_Cart_MnD::NR_Evaluator).  IS-A PolarizedGaussian PGData --
// the flattened (radial x polarization) component set -- and is meant to be a base subobject of the PG
// IrrepBasisSet (the atom evaluators relate to their IBS the same way).  The inline 1E kernels are thin
// wrappers over GaussianRF::Integrate, the very primitives that M_PG_Oracle validates to machine
// precision, with the per-component normalization n_i*n_j folded in as PolarizedGaussian's MakeIntegrals.
//
// Satisfies is1E_Evaluator, isDFT_Evaluator and isHF_Evaluator (checked below).  The VectorFunction
// grid-eval (operator()(r), needed before isOpr can fold into isDFT) comes in a later increment.
//
// Sibling evaluators anticipated: PG_Spherical_MnD, PG_Cart_PRISM, ... each a new Evaluator over (mostly)
// the same shared PGData -- which is why PGData is kept separate, not absorbed here.
module;
#include <cassert>
export module qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators;                             // Evaluator + concepts
import qchem.Parallel;                                                // InnerThreads (QCHEM_OPENMP_THREADS) + LazyLock
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.PGData;      // PGData
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;  // GaussianRF named kernels
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;// Polarization
import qchem.Math.SolidHarmonics;                                         // Monomial
import qchem.BasisSet.PairWeights;   // the density's pair weights the derivative walks read (V-BLOCK-DENSITY-SEAL, user 2026-12-19)
import qchem.Structure;
import qchem.Types;
import qchem.Blaze;                                                // rsmat_t, chmat_t
import qchem.BasisSet.Internal.PrimitiveStore;   // S5: the store the kernels take (an Internal module: imported directly, never re-exported)
import qchem.BasisSet.Gaussian.Evaluators.Internal.MnD;   // RNLM: PointCoulombPass's per-worker scratch (same family; never re-exported)

export namespace qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD
{

class NR_Evaluator : public virtual Evaluator, public PGData
{
public:
    // The evaluator OWNS its data (IS-A PGData) rather than viewing one: it is a base subobject of the PG
    // IrrepBasisSet, exactly as the atom evaluators are bases of their IBS.  The default constructor builds
    // an empty PGData; the host IBS fills it via PGData::Init.  The structure is NOT evaluator state -- it is
    // passed per call to the Nuclear kernel.
    NR_Evaluator() = default;
    //! Over a Cartesian list, for an integral engine: PGData::Init(list, store).
    NR_Evaluator(const FunctionList& list, std::shared_ptr<const PrimitiveStore> store) {PGData::Init(list, std::move(store));}

    // --- cold-path Evaluator interface ---
    virtual size_t        size    () const {return PGData::size();}
    virtual rvec_t        Norm    () const {return ns;}
    virtual std::string   Name    () const {return "PolarizedGaussian";}

    // --- 1E inline kernels (hot loops) ---
    // Grad2 is the FULL Cartesian \f$\langle p^2\rangle=\langle-\nabla^2\rangle\f$ block: NO 1/2 (that is
    // the Hamiltonian's), NO centrifugal term (atom-only).  Nuclear is the multi-centre attraction.
    double Norm   (size_t i)          const {return ns[i];}
    // Lookups over this block's (and its parent's other blocks') own primitives land in the parent's store, Primitives() (S5).
    double Overlap(size_t i,size_t j) const {return radials[i]->Overlap2C(Primitives(), *radials[j], pols[i], pols[j]) * ns[i]*ns[j];}
    double Grad2  (size_t i,size_t j) const {return radials[i]->Grad2    (Primitives(), *radials[j], pols[i], pols[j]) * ns[i]*ns[j];}
    double Nuclear(size_t i,size_t j,const Structure* cl=0) const
    {
        return radials[i]->Nuclear(Primitives(), *radials[j], pols[i], pols[j], cl) * ns[i]*ns[j];
    }

    //! g's highest polynomial degree, which sizes a Hermite table.
    static int GaussDegree(const Math::CartGaussian& g)
    {
        int Lg=0;
        for (const auto& t : g.terms) Lg=std::max(Lg, t.p.n+t.p.l+t.p.m);
        return Lg;
    }
    // The three kernels of an analytic species field (isPP_Evaluator).  g is integrated RAW.
    double OverlapWith(size_t i, const Math::CartGaussian& g) const
    {
        const PrimitiveStore scratch;
        return ns[i]*GaussOverlapTerm(i, g, g.center, GaussDegree(g), scratch);
    }
    double OperatorThreeC(size_t i, size_t j, const Math::CartGaussian& g) const
    {
        GaussianRF gr(g.alpha, g.center, GaussDegree(g));
        const PrimitiveStore scratch;   // gr is a temporary of this call
        double s=0.0;
        for (const auto& t : g.terms) s += t.c*gr.Overlap3C(scratch, *radials[i], *radials[j], pols[i], pols[j], Polarization(t.p));
        return s*ns[i]*ns[j];
    }
    double RepulsionThreeC(size_t i, size_t j, const rvec3_t& c, double alpha) const
    {
        GaussianRF gr(alpha, c, 0);
        const PrimitiveStore scratch;   // gr is a temporary of this call
        return ns[i]*ns[j]*gr.Repulsion3C(scratch, *radials[i], *radials[j], pols[i], pols[j], Polarization(Math::Monomial{0,0,0}));
    }
    double GaussOverlapTerm(size_t i, const Math::CartGaussian& g,
                            const rvec3_t& c, int Lg, const PrimitiveStore& ps) const   //!< \a ps: the caller's scratch (g is not this block's)
    {
        GaussianRF gr(g.alpha, c, Lg);
        double sr=0.0;
        for (const auto& t : g.terms)
            sr += t.c * radials[i]->Overlap2C(ps, gr, pols[i], Polarization(t.p));
        return sr;
    }

    //! \brief An LMultiplet: the contiguous run of basis-function indices \f$[begin,end)\f$ sharing one contracted
    //! radial.  \c PGData::Init flattens the basis \c Block by \c Block (one \c GaussianRF + its
    //! polarizations), so an LMultiplet IS a contiguous run over which \c radials[i] is the same object -- the
    //! same fact the pointwise sweep's LMultiplet hoist uses (PG_Cart::IrrepBasisSet::operator()).
    struct LMultiplet { size_t begin=0, end=0; };
    //! The LMultiplet partition of the function index range, built once (geometry-fixed) by scanning \c radials
    //! for runs of the same object.  NOT a pointer-keyed container -- an adjacency scan over a flat vector.
    const std::vector<LMultiplet>& LMultiplets() const
    {
        std::lock_guard<std::mutex> lock(itsLMultipletsLock.m);   // lazy, and k-block workers may arrive first (KAxisPlan P1)
        if (!itsLMultiplets.empty() || size()==0) return itsLMultiplets;
        const GaussianRF* last=nullptr;
        for (size_t i=0;i<size();i++)
        {
            if (radials[i]!=last) { itsLMultiplets.push_back({i,i}); last=radials[i]; }
            itsLMultiplets.back().end=i+1;
        }
        return itsLMultiplets;
    }

    //! \brief THE MOLECULAR S / T GEOMETRY PULLBACK: per atom, \f$\sum_{ij}A_{ij}\,\partial M_{ij}/\partial R_{atom}\f$, M = the overlap
    //! (\a K Overlap) or the \f$\langle p^2\rangle\f$ block (\a K Grad2) of this molecular block, over the full symmetric adjoint \a A.
    //! Enzyme over the MnD kernel
    //! (\c GaussianRF::KetGradient), so the force differentiates the formula the energy sums.  CLIENT: Gaussian::EOrbital_1E_IBS (PG_Cart).
    //! THROWS on a missing structure, a mis-sized adjoint or a stray centre.
    rvec3vec_t MolecularOneElectronPullback(GaussianRF::TwoCentre K, const PairWeights& w, const Structure* st) const
    {
        const char* what = K==GaussianRF::TwoCentre::Overlap ? "the overlap pullback" : "the kinetic pullback";
        CheckPullbackArgs(what, w.NumFunctions(), st);
        rvec3vec_t g(st->GetNumAtoms(), rvec3_t(0,0,0));
        TwoCentrePullbackWalk(K, ComponentSites(st, what), w, g);
        return g;
    }
    //! \brief THE MOLECULAR NUCLEAR-ATTRACTION GEOMETRY PULLBACK, every centre moving: per site, \f$\sum_{ij}A_{ij}\,\partial V_{ij}/\partial R\f$,
    //! V = \c Nuclear(i,j,st) of this block (the attraction of every site of \a st, charge Z), over the full symmetric adjoint \a A.  Per
    //! ORDERED LMultiplet pair, Enzyme over the MnD kernel (\c GaussianRF::NuclearGradient: the bra, the ket and every nucleus in one reverse
    //! pass), so the force differentiates the formula the energy sums.  CLIENT: Gaussian::EOrbital_1E_IBS (PG_Cart).  THROWS on a missing
    //! structure, a mis-sized adjoint or a stray centre.
    rvec3vec_t MolecularNuclearPullback(const PairWeights& w, const Structure* st) const
    {
        const char* what="the nuclear pullback";
        CheckPullbackArgs(what, w.NumFunctions(), st);
        const std::vector<size_t> atom=ComponentSites(st, what);
        std::vector<rvec3_t> C; std::vector<double> Z;
        for (const Site& s : st->Sites()) { C.push_back(s.R); Z.push_back(double(s.Z)); }
        rvec3vec_t g(st->GetNumAtoms(), rvec3_t(0,0,0));
        std::vector<double> W; std::vector<rvec3_t> gC;
        for (const LMultiplet& si : LMultiplets())
            for (const LMultiplet& sj : LMultiplets())
            {
                const size_t i0=si.begin, j0=sj.begin, ni=si.end-si.begin, nj=sj.end-sj.begin;
                W.assign(ni*nj, 0.0);
                w.Fill(i0, ni, j0, nj, ivec3_t(0,0,0), W.data());   // the density's weights (V-BLOCK-DENSITY-SEAL)
                for (size_t p=0;p<ni;p++)
                    for (size_t q=0;q<nj;q++)
                        W[p*nj+q]=W[p*nj+q]*ns[i0+p]*ns[j0+q];
                rvec3_t gA, gB;
                radials[i0]->NuclearGradient(*radials[j0], &pols[i0], ni, &pols[j0], nj, W.data(), C, Z, gA, gB, gC);
                g[atom[i0]]+=gA;
                g[atom[j0]]+=gB;
                for (size_t k=0;k<gC.size();k++) g[k]+=gC[k];
            }
        return g;
    }
    //! \brief THE PP PULLBACKS (the molecular closed-form species fields; GeometryOptimizationPlan §13.2), Enzyme over the MnD kernels.
    //! Each returns, per site of \a st, the derivative w.r.t. that site of every centre involved (the basis functions' and the field
    //! Gaussian's, which sits on site \a gAtom).  CLIENT: Gaussian::EOrbital_PP_IBS (PG_Cart).  THROW on a stray centre or a mis-sized input.
    //!
    //! \f$\sum_i w_i\,\partial\langle i|g\rangle/\partial R\f$, \f$\langle i|g\rangle\f$ = \c OverlapWith (the KB projectors).  Per LMultiplet, the ket is
    //! g's radial at g's centre (\c GaussianRF::KetGradient), the bra derivative its negative.
    rvec3vec_t OverlapWithPullback(const Math::CartGaussian& g, size_t gAtom, const rvec_t& w, const Structure* st) const
    {
        const char* what="the projector pullback";
        CheckPullbackArgs(what, w.size(), st);
        const std::vector<size_t> atom=ComponentSites(st, what);
        const GaussianRF gr(g.alpha, g.center, GaussDegree(g));   // as GaussOverlapTerm
        std::vector<Polarization> pt; std::vector<double> ct;
        for (const auto& t : g.terms) { pt.push_back(Polarization(t.p)); ct.push_back(t.c); }
        rvec3vec_t F(st->GetNumAtoms(), rvec3_t(0,0,0));
        std::vector<double> W;
        for (const LMultiplet& si : LMultiplets())
        {
            const size_t i0=si.begin, ni=si.end-si.begin;
            W.assign(ni*pt.size(), 0.0);
            for (size_t p=0;p<ni;p++) for (size_t u=0;u<pt.size();u++) W[p*pt.size()+u]=w[i0+p]*ns[i0+p]*ct[u];
            const rvec3_t gk=radials[i0]->KetGradient(GaussianRF::TwoCentre::Overlap, gr, g.center, &pols[i0], ni, pt.data(), pt.size(), W.data());
            F[atom[i0]]-=gk;
            F[gAtom]+=gk;
        }
        return F;
    }
    //! \f$\sum_{ij}D_{ij}\,\partial\langle i|g|j\rangle/\partial R\f$, \f$\langle i|g|j\rangle\f$ = \c OperatorThreeC (the local field's short part).
    rvec3vec_t OperatorThreeCPullback(const Math::CartGaussian& g, size_t gAtom, const rmat_t& D, const Structure* st) const
    {
        const GaussianRF gr(g.alpha, g.center, GaussDegree(g));   // as OperatorThreeC
        std::vector<Polarization> pt; std::vector<double> ct;
        for (const auto& t : g.terms) { pt.push_back(Polarization(t.p)); ct.push_back(t.c); }
        return ThreeCentrePullback(GaussianRF::ThreeCentre::Overlap, gr, pt, ct, gAtom, D, st, "the local-field (short) pullback");
    }
    //! \f$\sum_{ij}D_{ij}\,\partial(ij|e^{-\alpha|r-R_{gAtom}|^2})/\partial R\f$ = \c RepulsionThreeC (the local field's long part).
    rvec3vec_t GaussianRepulsionPullback(size_t gAtom, double alpha, const rmat_t& D, const Structure* st) const
    {
        if (!st || gAtom>=st->GetNumAtoms()) throw std::invalid_argument("GaussianRepulsionPullback: the Gaussian's site is not in the structure");
        const GaussianRF gr(alpha, st->Sites()[gAtom].R, 0);   // as RepulsionThreeC
        return ThreeCentrePullback(GaussianRF::ThreeCentre::Repulsion, gr, {Polarization(0,0,0)}, {1.0}, gAtom, D, st, "the local-field (long) pullback");
    }
    //! \brief THE DUNLAP 3-CENTRE GEOMETRY PULLBACK, every centre moving: per site, \f$\sum_{ijk}D_{ij}a_k\,\partial(ij|k)/\partial R\f$ with
    //! (ij|k) = \c RepulsionThreeC(i, *this, j, fit, k), over the full \a D.  A fit LMultiplet's components share one radial, so the LMultiplet's
    //! whole share \f$\sum_{k\in s}a_kn_k(ij|k)\f$ is ONE 3-centre repulsion against the polynomial \f$\sum_k a_kn_k\,p_k\f$ on that radial:
    //! one Enzyme pass per fit LMultiplet and ordered LMultiplet pair of this block (\c GaussianRF::ThreeCentreGradient, the twin of Repulsion3C that the
    //! PP's local field uses), so the force differentiates the formula the energy sums.  CLIENT: Gaussian::Orbital_DFT_IBS (PG_Cart).
    //! THROWS on a missing structure, a mis-sized \a D or \a a, or a stray centre.
    rvec3vec_t RepulsionThreeCPullback(const NR_Evaluator& fit, const rmat_t& D, const rvec_t& a, const Structure* st) const
    {
        const char* what="the Coulomb-fit 3-centre pullback";
        CheckPullbackArgs(what, D.rows(), st);
        if (D.columns()!=size() || a.size()!=fit.size())
            throw std::invalid_argument(std::string(what)+": D is "+std::to_string(D.rows())+"x"+std::to_string(D.columns())+" and a has "
                                        +std::to_string(a.size())+", for "+std::to_string(size())+" orbital and "+std::to_string(fit.size())+" fit functions");
        const std::vector<size_t> atom=ComponentSites(st, what), fitAtom=fit.ComponentSites(st, what);
        rvec3vec_t F(st->GetNumAtoms(), rvec3_t(0,0,0));
        std::vector<double> ct;
        for (const LMultiplet& s : fit.LMultiplets())
        {
            ct.resize(s.end-s.begin);
            for (size_t k=s.begin;k<s.end;k++) ct[k-s.begin]=a[k]*fit.ns[k];
            ThreeCentreAccumulate(GaussianRF::ThreeCentre::Repulsion, *fit.radials[s.begin], &fit.pols[s.begin], ct.data(), ct.size(),
                                  fitAtom[s.begin], D, atom, F);
        }
        return F;
    }
    //! \brief THE COULOMB METRIC'S GEOMETRY PULLBACK (the Dunlap force's 2-centre piece): per site, \f$\sum_{kl}A_{kl}\,\partial(k|l)/\partial R\f$,
    //! (k|l) = this (fit) block's \c Repulsion2C with its norms, over the full symmetric \a A.  The one-electron walk over
    //! \c GaussianRF::TwoCentre::Repulsion (Enzyme over the cache-free twin of PrimGaussian::Repulsion2C).  CLIENT: PG_Cart::EFit_IBS.
    //! THROWS on a missing structure, a mis-sized adjoint or a stray centre.
    rvec3vec_t RepulsionTwoCPullback(const rsmat_t& A, const Structure* st) const
    {
        const char* what="the Coulomb-metric pullback";
        CheckPullbackArgs(what, A.rows(), st);
        rvec3vec_t g(st->GetNumAtoms(), rvec3_t(0,0,0));
        TwoCentrePullbackWalk(GaussianRF::TwoCentre::Repulsion, ComponentSites(st, what), DensePairWeights<double>(A), g);   // a fit block is its own parent: its weights are A
        return g;
    }
    //! \brief THE HF ERI4 GEOMETRY PULLBACK, every centre moving: per site, the derivative of
    //! \f$f=\sum D^a_{ij}D^b_{kl}\,(ij|kl)\f$ (Coulomb) or \f$\sum D^a_{ij}D^b_{kl}\,(ik|jl)\f$ (\a exchange), i, j on this block, k, l on
    //! \a other, (ab|cd) = \c FourC with its four norms, over the full symmetric \a Da, \a Db.  One Enzyme pass per LMultiplet quartet
    //! (\c GaussianRF::FourCentreGradient, the cache-free twin of Repulsion4C), so the force differentiates the formula the energy sums.
    //! The index symmetries with symmetric densities halve the walk: Coulomb visits i0 <= j0 and k0 <= l0, an off-diagonal pair counted
    //! twice ((ij|kl) = (ji|kl) = (ij|lk)); exchange visits the LMultiplet pair (i0,k0) <= (j0,l0), an off-diagonal one counted twice
    //! ((ik|jl) = (jl|ik)).  The value f is the J / K contraction \c AccumulateDirect / \c AccumulateExchange give.
    //! CLIENT: Gaussian::Orbital_ERI4_IBS (PG_Cart).  THROWS on a missing structure, a mis-sized density or a stray centre.
    rvec3vec_t ERI4Pullback(const NR_Evaluator& other, const rsmat_t& Da, const rsmat_t& Db, bool exchange, const Structure* st) const
    {
        const char* what = exchange ? "the HF exchange pullback" : "the HF Coulomb pullback";
        CheckPullbackArgs(what, Da.rows(), st);
        if (Db.rows()!=other.size())
            throw std::invalid_argument(std::string(what)+": the partner density is "+std::to_string(Db.rows())+" square for "
                                        +std::to_string(other.size())+" functions");
        const std::vector<size_t> atomA=ComponentSites(st, what), atomB=other.ComponentSites(st, what);
        const std::vector<LMultiplet>& SA=LMultiplets();
        const std::vector<LMultiplet>& SB=other.LMultiplets();
        rvec3vec_t F(st->GetNumAtoms(), rvec3_t(0,0,0));
        std::vector<double> W;
        // One quartet: slots 0..3 on the evaluators e[], LMultiplets sh[], sites at[]; W = factor * weight(P,Q,R,S) * the four norms.
        auto quartet=[&](const NR_Evaluator* const e[4], const LMultiplet* const sh[4], const std::vector<size_t>* const at[4], double factor, auto weight)
        {
            const size_t o0=sh[0]->begin, o1=sh[1]->begin, o2=sh[2]->begin, o3=sh[3]->begin;
            const size_t n0=sh[0]->end-o0, n1=sh[1]->end-o1, n2=sh[2]->end-o2, n3=sh[3]->end-o3;
            W.assign(n0*n1*n2*n3, 0.0);
            for (size_t a=0;a<n0;a++) for (size_t b=0;b<n1;b++) for (size_t c=0;c<n2;c++) for (size_t d=0;d<n3;d++)
                W[((a*n1+b)*n2+c)*n3+d]=factor*weight(o0+a,o1+b,o2+c,o3+d)*e[0]->ns[o0+a]*e[1]->ns[o1+b]*e[2]->ns[o2+c]*e[3]->ns[o3+d];
            rvec3_t g0, g1, g2, g3;
            e[3]->radials[o3]->FourCentreGradient(*e[0]->radials[o0], *e[1]->radials[o1], *e[2]->radials[o2], &e[0]->pols[o0], n0,
                                                  &e[1]->pols[o1], n1, &e[2]->pols[o2], n2, &e[3]->pols[o3], n3, W.data(), g0, g1, g2, g3);
            F[(*at[0])[o0]]+=g0; F[(*at[1])[o1]]+=g1; F[(*at[2])[o2]]+=g2; F[(*at[3])[o3]]+=g3;
        };
        // THE SELF PAIR (the same block, the same density OBJECT: a pair sweep's diagonal, the whole-system route's one call): f is then
        // Σ w(P,Q,R,S) (PQ|RS) with one D, and (PQ|RS) is invariant under its 8 index permutations, so f is unchanged when w is replaced by
        // its average over them: Coulomb D_PQ D_RS (already invariant), exchange ½(D_PR D_QS + D_PS D_QR).  The walk then keeps one
        // LMultiplet quartet per orbit -- i <= j, k <= l, the pair (i,j) <= the pair (k,l) -- weighted by the orbit's size: the 8-fold walk,
        // half the Coulomb quartets of the 4-fold walk below and a quarter of the exchange quartets of the 2-fold one (lane B 2026-12-16,
        // OpenWork §4 "HF force").  A different density object with equal values takes the general walk: correct, only slower.
        if (&other==this && &Da==&Db)
        {
            const NR_Evaluator* const e[4]={this, this, this, this};
            const std::vector<size_t>* const at[4]={&atomA, &atomA, &atomA, &atomA};
            const rsmat_t& D=Da;
            const size_t n=SA.size();
            for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
                for (size_t k=i;k<n;k++) for (size_t l=k;l<n;l++)
                {
                    const size_t ij=i*n+j, kl=k*n+l;
                    if (kl<ij) continue;
                    const LMultiplet* const sh[4]={&SA[i], &SA[j], &SA[k], &SA[l]};
                    const double orbit=(i<j ? 2.0 : 1.0)*(k<l ? 2.0 : 1.0)*(ij<kl ? 2.0 : 1.0);
                    if (!exchange) quartet(e, sh, at, orbit, [&D](size_t P, size_t Q, size_t R, size_t S){ return double(D(P,Q))*double(D(R,S)); });
                    else           quartet(e, sh, at, orbit, [&D](size_t P, size_t Q, size_t R, size_t S)
                                           { return 0.5*(double(D(P,R))*double(D(Q,S))+double(D(P,S))*double(D(Q,R))); });
                }
        }
        else if (!exchange)
        {
            const NR_Evaluator* const e[4]={this, this, &other, &other};
            const std::vector<size_t>* const at[4]={&atomA, &atomA, &atomB, &atomB};
            for (size_t i=0;i<SA.size();i++) for (size_t j=i;j<SA.size();j++)
                for (size_t k=0;k<SB.size();k++) for (size_t l=k;l<SB.size();l++)
                {
                    const LMultiplet* const sh[4]={&SA[i], &SA[j], &SB[k], &SB[l]};
                    quartet(e, sh, at, (i<j ? 2.0 : 1.0)*(k<l ? 2.0 : 1.0),
                            [&](size_t P, size_t Q, size_t R, size_t S){ return double(Da(P,Q))*double(Db(R,S)); });
                }
        }
        else
        {
            const NR_Evaluator* const e[4]={this, &other, this, &other};
            const std::vector<size_t>* const at[4]={&atomA, &atomB, &atomA, &atomB};
            const size_t nB=SB.size();
            for (size_t i=0;i<SA.size();i++) for (size_t k=0;k<nB;k++)
                for (size_t j=0;j<SA.size();j++) for (size_t l=0;l<nB;l++)
                {
                    const size_t P=i*nB+k, Q=j*nB+l;   // the LMultiplet pairs (i,k) and (j,l)
                    if (Q<P) continue;
                    const LMultiplet* const sh[4]={&SA[i], &SB[k], &SA[j], &SB[l]};
                    quartet(e, sh, at, P<Q ? 2.0 : 1.0,
                            [&](size_t I, size_t K, size_t J, size_t L){ return double(Da(I,J))*double(Db(K,L)); });
                }
        }
        return F;
    }
private:
    void CheckPullbackArgs(const char* what, size_t adjointRows, const Structure* st) const
    {
        if (!st) throw std::invalid_argument(std::string(what)+": needs the structure (the sites the functions sit on)");
        if (adjointRows!=size()) throw std::invalid_argument(std::string(what)+": the adjoint is "+std::to_string(adjointRows)+
                                                             " square for "+std::to_string(size())+" functions");
    }
    rvec3vec_t ThreeCentrePullback(GaussianRF::ThreeCentre K, const GaussianRF& gr, const std::vector<Polarization>& pt, const std::vector<double>& ct,
                                   size_t gAtom, const rmat_t& D, const Structure* st, const char* what) const
    {
        CheckPullbackArgs(what, D.rows(), st);
        if (D.columns()!=size()) throw std::invalid_argument(std::string(what)+": D is not square");
        rvec3vec_t F(st->GetNumAtoms(), rvec3_t(0,0,0));
        ThreeCentreAccumulate(K, gr, pt.data(), ct.data(), pt.size(), gAtom, D, ComponentSites(st, what), F);
        return F;
    }
    //! Per ORDERED LMultiplet pair (i0, j0) of this block, \f$W_{pq}=D_{PQ}n_Pn_Q\f$ and one \c GaussianRF::ThreeCentreGradient against the
    //! polynomial \f$\sum_t c_t\,p_t\f$ on the radial \a gr (centre C on site \a gAtom): \a F gains the bra's, the ket's and C's shares.
    void ThreeCentreAccumulate(GaussianRF::ThreeCentre K, const GaussianRF& gr, const Polarization* pt, const double* ct, size_t nt, size_t gAtom,
                               const rmat_t& D, const std::vector<size_t>& atom, rvec3vec_t& F) const
    {
        std::vector<double> W;
        for (const LMultiplet& si : LMultiplets())
            for (const LMultiplet& sj : LMultiplets())
            {
                const size_t i0=si.begin, j0=sj.begin, ni=si.end-si.begin, nj=sj.end-sj.begin;
                W.assign(ni*nj, 0.0);
                for (size_t p=0;p<ni;p++) for (size_t q=0;q<nj;q++) W[p*nj+q]=D(i0+p,j0+q)*ns[i0+p]*ns[j0+q];
                rvec3_t gA, gB, gC;
                gr.ThreeCentreGradient(K, *radials[i0], *radials[j0], &pols[i0], ni, &pols[j0], nj, pt, ct, nt, W.data(), gA, gB, gC);
                F[atom[i0]]+=gA;
                F[atom[j0]]+=gB;
                F[gAtom]+=gC;
            }
    }
    //! The one walk the two-centre pullbacks share: per ORDERED LMultiplet pair (i0, j0), the weights \f$W_{pq}=w_{PQ}\,n_Pn_Q\f$ (\a weight, the
    //! density's pair weights), \f$w=\partial_B\sum_{pq}W_{pq}K_{pq}\f$ at the ket centre (Enzyme, \c GaussianRF::KetGradient), then
    //! \f$g_a\mathrel{-}=w\f$, \f$g_b\mathrel{+}=w\f$: K depends on the two centres' difference alone.
    void TwoCentrePullbackWalk(GaussianRF::TwoCentre kernel, const std::vector<size_t>& atom, const PairWeights& weight, rvec3vec_t& g) const
    {
        std::vector<double> W;
        for (const LMultiplet& si : LMultiplets())
            for (const LMultiplet& sj : LMultiplets())
            {
                const size_t i0=si.begin, j0=sj.begin, ni=si.end-si.begin, nj=sj.end-sj.begin;
                W.assign(ni*nj, 0.0);
                weight.Fill(i0, ni, j0, nj, ivec3_t(0,0,0), W.data());   // the density's weights (V-BLOCK-DENSITY-SEAL)
                for (size_t p=0;p<ni;p++)
                    for (size_t q=0;q<nj;q++)
                        W[p*nj+q]=W[p*nj+q]*ns[i0+p]*ns[j0+q];
                const rvec3_t w=radials[i0]->KetGradient(kernel, *radials[j0], radials[j0]->GetCenter(), &pols[i0], ni, &pols[j0], nj, W.data());
                g[atom[i0]]-=w;
                g[atom[j0]]+=w;
            }
    }
public:
    // --- 3-centre (DFT) and 4-centre (HF) kernels ---------------------------------------------------
    // General multi-evaluator elements: each (evaluator, index) pair names one basis component, so the
    // same kernel serves both Coulomb/Exchange (the caller just maps its loop indices into the slots).
    // `this` is the A slot.  Normalizations of every slot are folded in, matching MakeOverlap3C /
    // MakeDirect / MakeExchange.  (A member may read another same-type evaluator's private data.)

    // <ab|c> 3-centre integrals (M&D, evaluated on the C radial) -- one named function per kind.
    // \a eC is the FIT (another owner), so its primitives never enter the parent's store: a whole fill passes ONE scratch store to the
    // overloads taking \a ps, and the bare forms (the concept's, the gates' reference) make one per call (S5).
    double OverlapThreeC(const PrimitiveStore& ps, size_t iA, const NR_Evaluator& eB, size_t iB, const NR_Evaluator& eC, size_t iC) const
    {
        return eC.radials[iC]->Overlap3C(ps, *radials[iA], *eB.radials[iB], pols[iA], eB.pols[iB], eC.pols[iC])
             * ns[iA] * eB.ns[iB] * eC.ns[iC];
    }
    double RepulsionThreeC(const PrimitiveStore& ps, size_t iA, const NR_Evaluator& eB, size_t iB, const NR_Evaluator& eC, size_t iC) const
    {
        return eC.radials[iC]->Repulsion3C(ps, *radials[iA], *eB.radials[iB], pols[iA], eB.pols[iB], eC.pols[iC])
             * ns[iA] * eB.ns[iB] * eC.ns[iC];
    }
    double OverlapThreeC  (size_t iA, const NR_Evaluator& eB, size_t iB, const NR_Evaluator& eC, size_t iC) const
        {const PrimitiveStore scratch; return OverlapThreeC  (scratch, iA, eB, iB, eC, iC);}
    double RepulsionThreeC(size_t iA, const NR_Evaluator& eB, size_t iB, const NR_Evaluator& eC, size_t iC) const
        {const PrimitiveStore scratch; return RepulsionThreeC(scratch, iA, eB, iB, eC, iC);}

    // (ab|cd) 4-centre electron-repulsion integral (M&D, evaluated on the D radial).
    double FourC(size_t iA,
                 const NR_Evaluator& eB, size_t iB,
                 const NR_Evaluator& eC, size_t iC,
                 const NR_Evaluator& eD, size_t iD) const
    {
        return eD.radials[iD]->Repulsion4C(Primitives(), *radials[iA], *eB.radials[iB], *eC.radials[iC],   // four blocks of one parent
                                           pols[iA], eB.pols[iB], eC.pols[iC], eD.pols[iD])
             * ns[iA] * eB.ns[iB] * eC.ns[iC] * eD.ns[iD];
    }
    //! The LMultiplet partition as half-open function ranges [begin, end): what an LMultiplet-blocked ERI loop walks (\c LMultipletRanges).
    std::vector<std::pair<size_t,size_t>> LMultipletRanges() const
    {
        std::vector<std::pair<size_t,size_t>> r;
        for (const LMultiplet& s : LMultiplets()) r.push_back({s.begin, s.end});
        return r;
    }
    //! \brief An LMultiplet QUARTET of \c FourC at once: \a out[((a*nb+b)*nc+c)*nd+d] = FourC(a0+a, eB, b0+b, eC, c0+c, eD, d0+d), each the
    //! SAME value FourC gives (\c GaussianRF::Repulsion4CBlock, then the four norms in FourC's order).  The LMultiplets start at a0.. and
    //! hold na.. functions (one radial each).
    void FourCBlock(size_t a0, size_t na, const NR_Evaluator& eB, size_t b0, size_t nb,
                    const NR_Evaluator& eC, size_t c0, size_t nc, const NR_Evaluator& eD, size_t d0, size_t nd, double* out) const
    {
        eD.radials[d0]->Repulsion4CBlock(Primitives(), *radials[a0], *eB.radials[b0], *eC.radials[c0],
                                         &pols[a0], na, &eB.pols[b0], nb, &eC.pols[c0], nc, &eD.pols[d0], nd, out);
        size_t q=0;
        for (size_t a=0;a<na;a++) for (size_t b=0;b<nb;b++) for (size_t c=0;c<nc;c++) for (size_t d=0;d<nd;d++,q++)
            out[q] = out[q] * ns[a0+a] * eB.ns[b0+b] * eC.ns[c0+c] * eD.ns[d0+d];
    }

    //! \brief THE EXPONENTSETS (CP2K's "set"; user naming ruling 2026-12-07): the LMultiplets on ONE site built on ONE exponent list, of ANY l,
    //! wherever the basis file lists them (user 2026-12-07: "this is where we want as much sharing of exponents as possible, across
    //! polarization/l 'shells'").  Read from the basis's \c ExponentSetTable (by content: the centre and the exponents, bit for bit, after
    //! the reader's 0.1 % merge), not from the file's grouping.  Each entry lists its member LMultiplet indices into \c LMultiplets(),
    //! ascending; entries in order of their first member.  Coarser than \c LContractionGroups (one l, consecutive members).
    const std::vector<std::vector<size_t>>& ExponentSets() const
    { return SetTableOverLMultiplets().Members(); }
    //! The basis's \c ExponentSetTable (PGData builds it at Init: ExponentSet note step S1, lane S 2026-12-08), checked to index the
    //! same contractions as \c LMultiplets (both are the runs of consecutive functions on one radial).  THROWS on a mismatch.
    const ExponentSetTable& SetTableOverLMultiplets() const
    {
        const ExponentSetTable& t=SetTable();
        if (t.NumContractions()!=LMultiplets().size())
            throw std::logic_error("NR_Evaluator: the ExponentSet table indexes "+std::to_string(t.NumContractions())
                                   +" contractions, the LMultiplets are "+std::to_string(LMultiplets().size()));
        return t;
    }
    //! \brief THE L-CONTRACTION GROUPS (OpenWork §4, lane H 2026-11-11; name: user ruling 2026-12-08): the LMultiplets cut into maximal
    //! runs of CONSECUTIVE contractions of ONE l on the same primitives (one ExponentSet, the same component list) --
    //! the slice of an \c ExponentSets entry at a single l.  This is Raffenetti's GENERAL contraction: k coefficient vectors over one
    //! exponent list (MOLOPT's two s contractions on one set are one group of k = 2).  A basis whose groups all have k = 1 is Raffenetti's
    //! SEGMENTED basis.  Each entry is a half-open range of LMultiplet indices into \c LMultipletRanges().  Consecutive only, so a
    //! group-ordered loop visits the LMultiplets in order (the canonical-quartet logic of the callers relies on it).  Read from the
    //! basis's \c ExponentSetTable (ExponentSet note step S1).
    const std::vector<std::pair<size_t,size_t>>& LContractionGroups() const
    { return SetTableOverLMultiplets().LContractionGroups(); }
    //! \brief A GROUP QUARTET of \c FourC at once (groups \a gA.. index each evaluator's \c LContractionGroups): for member LMultiplets
    //! (ia, ib, ic, id) of the four groups, \a out[m*n+q] with m=((ia*mb+ib)*mc+ic)*md+id and q=((a*nb+b)*nc+c)*nd+d (n=na*nb*nc*nd, the
    //! components of one member) is FourC of those functions, BIT FOR BIT (\c GaussianRF::Repulsion4CGroupBlock, then the four norms in
    //! FourC's order).  The per-primitive-quartet integrals are evaluated once per group quartet, not once per member quartet.
    void FourCGroupBlock(size_t gA, const NR_Evaluator& eB, size_t gB, const NR_Evaluator& eC, size_t gC,
                         const NR_Evaluator& eD, size_t gD, double* out) const
    {
        const GroupSlot A(*this,gA), B(eB,gB), C(eC,gC), D(eD,gD);
        GaussianRF::Repulsion4CGroupBlock(Primitives(), A.r.data(),A.m, B.r.data(),B.m, C.r.data(),C.m, D.r.data(),D.m,
                                          A.p,A.n, B.p,B.n, C.p,C.n, D.p,D.n, out);
        NormFourC(A, eB, B, eC, C, eD, D, out);
    }
    //! \brief THE THREADED ERI4 FILL'S INPUT (OpenWork §3 "thread-safe only by the serial-phase rule", lane H 2026-11-11): every group
    //! pair (gA <= gB) of this evaluator against itself, its primitive pairs' charge distributions, [Pair(gA,gB)][i*nj+j] (\c
    //! GaussianRF::PairTable).  Built SERIALLY -- it is the only place the threaded fill meets the parent's store -- and read by \c
    //! FourCGroupBlock(table, ...) on the workers.  An uncached compute (a Make): the fill builds it once per UniqueQuartets.
    using GroupPairΩ=std::vector<PrimitivePairTable>;
    GroupPairΩ MakeGroupPairΩ() const
    {
        const auto& G=LContractionGroups();
        const std::vector<LMultiplet>& sh=LMultiplets();
        GroupPairΩ t(G.size()*(G.size()+1)/2);
        for (size_t gb=0;gb<G.size();gb++) for (size_t ga=0;ga<=gb;ga++)
            t[gb*(gb+1)/2+ga]=GaussianRF::PairTable(Primitives(), *radials[sh[G[ga].first].begin], *radials[sh[G[gb].first].begin]);
        return t;
    }
    //! \c FourCGroupBlock of this evaluator against itself (gA <= gB, gC <= gD) with the Ω read from \a t (\c MakeGroupPairΩ): no
    //! cache is touched, so a worker may call it.  The same kernel body as the overload above, so the same bits.
    void FourCGroupBlock(const GroupPairΩ& t, size_t gA, size_t gB, size_t gC, size_t gD, double* out) const
    {
        if (gB<gA || gD<gC) throw std::invalid_argument("NR_Evaluator::FourCGroupBlock(table): a group pair out of order");
        const GroupSlot A(*this,gA), B(*this,gB), C(*this,gC), D(*this,gD);
        GaussianRF::Repulsion4CGroupBlock(A.r.data(),A.m, B.r.data(),B.m, C.r.data(),C.m, D.r.data(),D.m,
                                          A.p,A.n, B.p,B.n, C.p,C.n, D.p,D.n,
                                          t.at(gB*(gB+1)/2+gA), t.at(gD*(gD+1)/2+gC), out);
        NormFourC(A, *this, B, *this, C, *this, D, out);
    }
    //! \brief THE THREADED CROSS-BLOCK ERI4 FILL'S INPUT (lane H 2026-11-16, OpenWork §3 "thread-safe only by the serial-phase rule"):
    //! every group pair (gA of \a eA, gB of \a eB), its primitive pairs' charge distributions, [gA*nGroups(eB)+gB].  Looked up through
    //! THIS evaluator's store, where the store overload of \c FourCGroupBlock (called on this evaluator) puts them, so the Ω are the
    //! same objects and the fill the same bits.  SERIAL ONLY; read by \c FourCGroupBlock(ab, ..., cd, out) on the workers.
    GroupPairΩ MakeGroupPairΩ(const NR_Evaluator& eA, const NR_Evaluator& eB) const
    {
        const auto& GA=eA.LContractionGroups(); const auto& GB=eB.LContractionGroups();
        const std::vector<LMultiplet>& sa=eA.LMultiplets(); const std::vector<LMultiplet>& sb=eB.LMultiplets();
        GroupPairΩ t(GA.size()*GB.size());
        for (size_t ga=0;ga<GA.size();ga++) for (size_t gb=0;gb<GB.size();gb++)
            t[ga*GB.size()+gb]=GaussianRF::PairTable(Primitives(), *eA.radials[sa[GA[ga].first].begin], *eB.radials[sb[GB[gb].first].begin]);
        return t;
    }
    //! \c FourCGroupBlock with both pairs' Ω handed in (\a ab: slots A and B's, \a cd: slots C and D's, from \c MakeGroupPairΩ(eA,eB)):
    //! no store is touched, so a worker may call it.  The same kernel body as the store overload, so the same bits.
    void FourCGroupBlock(const PrimitivePairTable& ab, size_t gA, const NR_Evaluator& eB, size_t gB, const NR_Evaluator& eC, size_t gC,
                         const NR_Evaluator& eD, size_t gD, const PrimitivePairTable& cd, double* out) const
    {
        const GroupSlot A(*this,gA), B(eB,gB), C(eC,gC), D(eD,gD);
        GaussianRF::Repulsion4CGroupBlock(A.r.data(),A.m, B.r.data(),B.m, C.r.data(),C.m, D.r.data(),D.m,
                                          A.p,A.n, B.p,B.n, C.p,C.n, D.p,D.n, ab, cd, out);
        NormFourC(A, eB, B, eC, C, eD, D, out);
    }
    //! The worker count for a group-block fill: \c QCHEM_OPENMP_THREADS (serial by default).  (A store never evicts, so the \c
    //! MakeGroupPairΩ pointers always outlive the fill: the old "one worker under a lattice cache budget" case is gone with S5.)
    static int GroupBlockThreads()
    {
#ifdef QCHEM_OPENMP
        return qchem::InnerThreads();
#else
        return 1;
#endif
    }
    //! \brief A GROUP TRIPLE of \c RepulsionThreeC / \c OverlapThreeC at once (this is the A slot, \a eC the fit): \a out[m*n+q] with
    //! m=(ia*mb+ib)*mc+ic and q=(a*nb+b)*nc+c is the per-element kernel's value BIT FOR BIT (the three norms in its order).
    void RepulsionThreeCGroupBlock(size_t gA, const NR_Evaluator& eB, size_t gB, const NR_Evaluator& eC, size_t gC, double* out) const
    {
        const GroupSlot A(*this,gA), B(eB,gB), C(eC,gC);   // the ab Ω are this parent's own; the fit's c only meets a local RNLM
        GaussianRF::Repulsion3CGroupBlock(Primitives(), A.r.data(),A.m, B.r.data(),B.m, C.r.data(),C.m, A.p,A.n, B.p,B.n, C.p,C.n, out);
        NormThreeC(A, eB, B, eC, C, out);
    }
    //! \c RepulsionThreeCGroupBlock of this block against itself (gA <= gB) and the fit \a eC, with the ab Ω read from \a t (\c
    //! MakeGroupPairΩ): no store is touched, so a worker may call it.  The same kernel body, so the same bits.
    void RepulsionThreeCGroupBlock(const GroupPairΩ& t, size_t gA, size_t gB, const NR_Evaluator& eC, size_t gC, double* out) const
    {
        if (gB<gA) throw std::invalid_argument("NR_Evaluator::RepulsionThreeCGroupBlock(table): a group pair out of order");
        const GroupSlot A(*this,gA), B(*this,gB), C(eC,gC);
        GaussianRF::Repulsion3CGroupBlock(A.r.data(),A.m, B.r.data(),B.m, C.r.data(),C.m, A.p,A.n, B.p,B.n, C.p,C.n, t.at(gB*(gB+1)/2+gA), out);
        NormThreeC(A, *this, B, eC, C, out);
    }
    //! \brief THE POINT-CHARGE COULOMB INTEGRALS of this block at the points \a pts[p0, p1) (lane S 2026-11-25, the δ-projection Hartree):
    //! for each point g and each function pair fa <= fb, \a sink(g, fa, fb, value) with value \f$(\chi_{fa}\chi_{fb}|\delta_g)=\int\chi_{fa}
    //! \chi_{fb}(r)/|r-r_g|\,dr\f$, normalized as \c Nuclear (whose single-unit-charge value it is, sign +).  \a t = \c MakeGroupPairΩ(),
    //! built serially by the caller: no store is touched here, so each worker runs its own point range.  Every (point, group pair) is one
    //! \c GaussianRF::PointCoulombGroupBlock.  No screening yet: every pair at every point.
    template <class Sink> void PointCoulombPass(const GroupPairΩ& t, const rvec3vec_t& pts, size_t p0, size_t p1, Sink&& sink) const
    {
        const auto& G=LContractionGroups();
        if (t.size()!=G.size()*(G.size()+1)/2) throw std::invalid_argument("NR_Evaluator::PointCoulombPass: the Ω table is not this block's group pairs");
        std::vector<GroupSlot> slot; slot.reserve(G.size());
        for (size_t g=0;g<G.size();g++) slot.emplace_back(*this,g);
        ::qchem::BasisSet::Gaussian::Evaluators::Internal::MnD::RNLM R;   // fully qualified: GaussianRF's alias of it is not exported
        std::vector<double> scratch, blk;
        for (size_t p=p0;p<p1;p++)
            for (size_t gb=0;gb<G.size();gb++) for (size_t ga=0;ga<=gb;ga++)
            {
                const GroupSlot &A=slot[ga], &B=slot[gb];
                const size_t n=A.n*B.n;
                blk.resize(A.m*B.m*n);
                GaussianRF::PointCoulombGroupBlock(A.r.data(),A.m, B.r.data(),B.m, A.p,A.n, B.p,B.n, t[gb*(gb+1)/2+ga], pts[p], R, scratch, blk.data());
                const double* o=blk.data();
                for (size_t ia=0;ia<A.m;ia++) for (size_t ib=0;ib<B.m;ib++, o+=n)
                    for (size_t a=0;a<A.n;a++) for (size_t b=0;b<B.n;b++)
                    {
                        const size_t fa=A.f0[ia]+a, fb=B.f0[ib]+b;
                        if (fb<fa) continue;   // the other orientation of a same-group pair: its (fb, fa) is visited too
                        sink(p, fa, fb, o[a*B.n+b]*ns[fa]*ns[fb]);
                    }
            }
    }
    //! Worker-safe as it stands (its kernel builds each Hermite3 locally).
    void OverlapThreeCGroupBlock(size_t gA, const NR_Evaluator& eB, size_t gB, const NR_Evaluator& eC, size_t gC, double* out) const
    {
        const GroupSlot A(*this,gA), B(eB,gB), C(eC,gC);
        GaussianRF::Overlap3CGroupBlock(A.r.data(),A.m, B.r.data(),B.m, C.r.data(),C.m, A.p,A.n, B.p,B.n, C.p,C.n, out);
        NormThreeC(A, eB, B, eC, C, out);
    }
    //! A GROUP PAIR of the Coulomb metric (this is the A slot): \a out[m*n+q], m=ia*mb+ib over member LMultiplets and q=a*nb+b over their
    //! components, is (a|b) with both norms.  No store is touched, so a worker may call it.
    void RepulsionTwoCGroupBlock(size_t gA, const NR_Evaluator& eB, size_t gB, double* out) const
    {
        const GroupSlot A(*this,gA), B(eB,gB);
        GaussianRF::Repulsion2CGroupBlock(A.r.data(),A.m, B.r.data(),B.m, A.p,A.n, B.p,B.n, out);
        double* o=out;
        for (size_t ia=0;ia<A.m;ia++) for (size_t ib=0;ib<B.m;ib++)
            for (size_t a=0;a<A.n;a++) for (size_t b=0;b<B.n;b++) *o++ *= ns[A.f0[ia]+a]*eB.ns[B.f0[ib]+b];
    }
    //! \brief The species field's 3-centre matrix by group pair: \a sink(i, j, v) for every j >= i with v = \c OperatorThreeC(i, j, g) to
    //! roundoff.  One Hermite3 per primitive triple serves every member pair, component pair and term of \a g.
    template <class Sink> void ForOperatorThreeC(const Math::CartGaussian& g, Sink&& sink) const
    {
        const GaussianRF gr(g.alpha, g.center, GaussDegree(g));
        std::vector<Polarization> pg; std::vector<double> wg;
        for (const auto& t : g.terms) { pg.push_back(Polarization(t.p)); wg.push_back(t.c); }
        std::vector<double> T;
        for (size_t gb=0;gb<LContractionGroups().size();gb++) for (size_t ga=0;ga<=gb;ga++)
        {
            const GroupSlot A(*this,ga), B(*this,gb);
            const std::vector<const Polarization*> pa(A.m,A.p), pb(B.m,B.p);
            const std::vector<size_t> na(A.m,A.n), nb(B.m,B.n);
            T.assign(A.m*A.n*B.m*B.n, 0.0);
            GaussianRF::Overlap3CSetBlock(A.r.data(),pa.data(),na.data(),A.m, B.r.data(),pb.data(),nb.data(),B.m, gr, pg.data(),wg.data(),pg.size(), T.data());
            for (size_t ia=0;ia<A.m;ia++) for (size_t a=0;a<A.n;a++) for (size_t ib=0;ib<B.m;ib++) for (size_t b=0;b<B.n;b++)
                SinkPair(A.f0[ia]+a, B.f0[ib]+b, T[(ia*A.n+a)*B.m*B.n+ib*B.n+b], sink);
        }
    }
    //! The same for \c RepulsionThreeC(i, j, c, alpha), the field's long range.  \a t = \c MakeGroupPairΩ(), so one table serves every charge.
    template <class Sink> void ForRepulsionThreeC(const GroupPairΩ& t, const rvec3_t& c, double alpha, Sink&& sink) const
    {
        const GaussianRF gr(alpha, c, 0);
        const GaussianRF* rc=&gr;
        const Polarization s0(Math::Monomial{0,0,0});
        std::vector<double> T;
        for (size_t gb=0;gb<LContractionGroups().size();gb++) for (size_t ga=0;ga<=gb;ga++)
        {
            const GroupSlot A(*this,ga), B(*this,gb);
            T.resize(A.m*A.n*B.m*B.n);
            GaussianRF::Repulsion3CGroupBlock(A.r.data(),A.m, B.r.data(),B.m, &rc,1, A.p,A.n, B.p,B.n, &s0,1, t.at(gb*(gb+1)/2+ga), T.data());
            const double* o=T.data();
            for (size_t ia=0;ia<A.m;ia++) for (size_t ib=0;ib<B.m;ib++) for (size_t a=0;a<A.n;a++) for (size_t b=0;b<B.n;b++)
                SinkPair(A.f0[ia]+a, B.f0[ib]+b, *o++, sink);
        }
    }
private:
    //! A raw matrix element of a group pair ga <= gb, normed, if it is the pair's j >= i one (the other is visited too, in the same group).
    template <class Sink> void SinkPair(size_t i, size_t j, double raw, Sink& sink) const {if (j>=i) sink(i, j, raw*ns[i]*ns[j]);}
    //! One slot of a group block: the group's member radials, their first functions, and the shared component list.
    struct GroupSlot
    {
        std::vector<const GaussianRF*> r;
        std::vector<size_t>            f0;
        const Polarization*            p=nullptr;
        size_t                         n=0, m=0;
        GroupSlot(const NR_Evaluator& e, size_t g)
        {
            const std::vector<LMultiplet>& sh=e.LMultiplets();
            const auto& G=e.LContractionGroups();
            if (g>=G.size()) throw std::out_of_range("NR_Evaluator group block: group "+std::to_string(g)+" of "+std::to_string(G.size()));
            for (size_t s=G[g].first;s<G[g].second;s++) { r.push_back(e.radials[sh[s].begin]); f0.push_back(sh[s].begin); }
            m=r.size(); n=sh[G[g].first].end-sh[G[g].first].begin; p=&e.pols[f0[0]];
        }
    };
    //! The four norms, in FourC's order, onto a group quartet's block.
    void NormFourC(const GroupSlot& A, const NR_Evaluator& eB, const GroupSlot& B, const NR_Evaluator& eC, const GroupSlot& C,
                   const NR_Evaluator& eD, const GroupSlot& D, double* out) const
    {
        const size_t n=A.n*B.n*C.n*D.n;
        double* o=out;
        for (size_t ia=0;ia<A.m;ia++) for (size_t ib=0;ib<B.m;ib++) for (size_t ic=0;ic<C.m;ic++) for (size_t id=0;id<D.m;id++, o+=n)
        {
            size_t q=0;
            for (size_t a=0;a<A.n;a++) for (size_t b=0;b<B.n;b++) for (size_t c=0;c<C.n;c++) for (size_t d=0;d<D.n;d++,q++)
                o[q] = o[q] * ns[A.f0[ia]+a] * eB.ns[B.f0[ib]+b] * eC.ns[C.f0[ic]+c] * eD.ns[D.f0[id]+d];
        }
    }
    void NormThreeC(const GroupSlot& A, const NR_Evaluator& eB, const GroupSlot& B, const NR_Evaluator& eC, const GroupSlot& C, double* out) const
    {
        const size_t n=A.n*B.n*C.n;
        double* o=out;
        for (size_t ia=0;ia<A.m;ia++) for (size_t ib=0;ib<B.m;ib++) for (size_t ic=0;ic<C.m;ic++, o+=n)
        {
            size_t q=0;
            for (size_t a=0;a<A.n;a++) for (size_t b=0;b<B.n;b++) for (size_t c=0;c<C.n;c++,q++)
                o[q] = o[q] * ns[A.f0[ia]+a] * eB.ns[B.f0[ib]+b] * eC.ns[C.f0[ic]+c];
        }
    }
    mutable std::vector<LMultiplet>         itsLMultiplets;          //!< the LMultiplet partition (lazy; geometry-fixed)
    qchem::LazyLock                    itsLMultipletsLock;
};

static_assert(is1E_Evaluator <NR_Evaluator>, "NR_Evaluator must satisfy is1E_Evaluator");
static_assert(isDFT_Evaluator<NR_Evaluator>, "NR_Evaluator must satisfy isDFT_Evaluator (ThreeC kernel)");
static_assert( isHF_Evaluator<NR_Evaluator>, "NR_Evaluator must satisfy isHF_Evaluator (FourC kernel)");

} //namespace
