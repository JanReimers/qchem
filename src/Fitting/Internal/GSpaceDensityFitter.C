// File: Fitting/Internal/GSpaceDensityFitter.C  The first-order density fit on a PLANE-WAVE fit basis.
//! \file Fitting/Internal/GSpaceDensityFitter.C
//! \brief The first-order density fit on a PLANE-WAVE fit basis.
//! \ingroup qcFitting
//
// V-ONE-OF-N 3b (user rulings 2026-11-08, doc/Records/VOneOfN_D2Design.md §1a, §2a row 7).  An orthonormal {G} basis is an
// ordinary fit basis whose metric happens to be diagonal, so this is the plane-wave member of the same family as the δ-mesh
// fitter (DeltaDensityFitter), reached through the same face (FirstOrderDensityFit) by the same term (Vee_Fit):
//   - PROJECTION.  The density projects through the OVERLAP 3-centre tensor: ρ̃(G).  On an orthonormal basis that projection IS
//     the fit (the fit metric is irrelevant, role 1 of §1a), so the coefficients are ρ̃ itself, held PRIVATELY as a ΔG_Map.
//     No kernel anywhere in this class.
//   - PHYSICS.  The repulsion is the fit basis's COULOMB 3-centre integral, ⟨ab|1/r|G⟩ = k(G)⟨ab|G⟩ (Repulsion3C's adjoint),
//     contracted with the private ρ̃ -- the physics round the Hartree term triggers by asking for it (role 2).  The energy is
//     ½ ρ̃ᵀ⟨G|1/r|G'⟩ρ̃ = ½Ω Σ k(G)|ρ̃(G)|², the basis's diagonal Coulomb metric.
//   - It replaces the hand-written V_H field the PW Hartree term used to hold (Vee_Hartree), and the kernel the density used to
//     bake into its own answer.
export module qchem.Fitting.Internal.GSpaceDensityFitter;
import std.compat;
export import qchem.Fitting.CoulombOperator;   // FirstOrderDensityFit<dcmplx>
import qchem.BasisSet.Orbital_DFT_IBS;          // Orbital_DFT_IBS<U,dcmplx>, cFIT_CD_ABS / cFIT_SF_ABS
import qchem.BasisSet.PairProjection;           // GSpacePairProjectionIntegrator
import qchem.BasisSet.G_FieldEvaluator;         // G_PoissonKernel, G_RasterTransform (the PW fit basis's own faces)
import qchem.Blaze;                             // blazem::NarrowExact
import qchem.Timing;      // report::Timed / TimingWindow (the timing ledger)
import qchem.Structure;                         // the pullbacks' atoms

namespace qchem::Fitting
{
//! THE HARTREE FORCE/VIRIAL FOLD reads each block's lent D here, and only here: a \c FoldBorrower (OOD-SOLID V-PAIRPROJECTOR-D-BORROW,
//! user ruling 2026-12-17).  Adds block \a c's term to a folded group: its D on the complex face, a real TRIM block's widened into
//! \a widened (reserved by the caller: the terms point into it).
struct FoldedRepulsionTerms : private BasisSet::FoldBorrower
{
    using Terms=std::vector<std::pair<const chmat_t*, const PairProjection<dcmplx>*>>;
    static void Add(const BasisSet::FoldBlockD& D, const PairProjection<dcmplx>* g, std::vector<chmat_t>& widened, Terms& terms,
                    const char* what, size_t c)
    {
        const Lent d=LentD(D);
        if (d.bloch) { terms.push_back({d.bloch, g}); return; }
        if (!d.real) throw std::logic_error(std::string("GSpaceDensityFitter: ")+what+": block "+std::to_string(c)+" has no density matrix");
        const hmat_t<double>& r=*d.real;
        chmat_t w(r.rows());
        for (size_t i=0;i<r.rows();i++) for (size_t j=i;j<r.rows();j++) w(i,j)=dcmplx(r(i,j),0.0);
        widened.push_back(std::move(w));
        terms.push_back({&widened.back(), g});
    }
};
} //namespace

export namespace qchem::Fitting
{

class GSpaceDensityFitter : public virtual FirstOrderDensityFit<dcmplx>
{
public:
    typedef std::shared_ptr<const BasisSet::cFIT_CD_ABS> fbs_t;
    typedef std::unique_ptr<const BasisSet::PairProjector<dcmplx>> projector_t;
    //! The constructor DEMANDS what it uses (CLAUDE.md "Constructors pass concrete objects"): the fit basis's Coulomb face \a pw
    //! (co-owned), its Poisson-kernel and raster faces of the SAME object, and the ρ̃ projector \a projector over that basis's
    //! overlap face (the projection half; \c BasisSet::MakeGSpaceDensityProjector).  Gathering them is the factory's job
    //! (\c MakeGSpaceDensityFitter), so this class casts nothing.
    GSpaceDensityFitter(fbs_t pw, const BasisSet::G_PoissonKernel& pk, const BasisSet::G_RasterTransform& rt, projector_t projector)
        : itsCD(std::move(pw)), itsPK(&pk), itsRT(&rt), itsProjector(std::move(projector))
    {
        if (!itsProjector) throw std::logic_error("GSpaceDensityFitter: no projector");
        if (!itsCD) throw std::logic_error("GSpaceDensityFitter: no fit basis");
        // Its projection is its fit: carried by the projector's type (built over cFIT_SF_Ortho, R1.0), not asked of the CD face.
        itsVolume=itsRT->Integral(rvec_t(itsRT->RasterSize(),1.0));                 // Ω through the raster's own rule
    }

    // --- the projector the density contracts its D into (PairProjector<dcmplx>): ρ̃ on my {G}, by the shared projector
    const qcMesh::MatrixForward<double>& Forward(const BasisSet::Orbital_DFT_IBS<double,dcmplx>& orb) const override {return itsProjector->Forward(orb);}
    const qcMesh::MatrixForward<dcmplx>& Forward(const BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>& orb) const override {return itsProjector->Forward(orb);}
    Projections ProjectField(const DifferentiableFunction<double>& f) const override {return itsProjector->ProjectField(f);}
    //! The k-fold: the shared projector's own multi-block forward (one collocation for the blocks of one lattice basis).
    std::unique_ptr<BasisSet::MultiBlockForward> ForwardBlocks(std::vector<BasisSet::FoldBlockRef> blocks) const override
        {return itsProjector->ForwardBlocks(std::move(blocks));}
    size_t NumCoefficients() const override {return itsProjector->NumCoefficients();}
    Projections Zero() const override {return itsProjector->Zero();}
    void StarAverage(Projections& p, const Symmetry::StarGroup& group) const override
        {itsProjector->StarAverage(p,group);}
    //! Every projection face above is my projector's, so its answer is mine.
    std::optional<BasisSet::ProjectionKey> ContentKey() const override {return itsProjector->ContentKey();}
    //! The ρ̃ projector's stage and finish (lane G option A step 2), so the Hartree fit shares the density's kept level collocation.
    const BasisSet::PairProjector<dcmplx>* Stage(const std::vector<BasisSet::FoldBlockRef>& blocks) const override {return itsProjector->Stage(blocks);}
    Projections Finish(const Projections& staged) const override {return itsProjector->Finish(staged);}

    // --- the first-order fitted Hartree face
    //! The fit, and its field's bound (built HERE, the refresh: \c RepulsionBound is then a pure read).
    void DoFit(const Projections& rho) override
    {
        itsRho=rho.GMap(); itsFitted=true;
        // \f$v(\mathbf r)=\sum_{\mathbf G\ne0}k(\mathbf G)\tilde\rho(\mathbf G)e^{i\mathbf G\cdot\mathbf r}\f$ (\f$\rho=\sum\tilde\rho e^{iG\cdot r}\f$, the
        // normalization HartreeEnergy uses), so \f$|v|\le\sum_{\mathbf G\ne0}k(\mathbf G)|\tilde\rho(\mathbf G)|\f$: a FINITE sum over the fit's own {G},
        // exact for the fitted field (the fit has no other G: no cut, pin 1).  k = 4 pi / G^2, the basis's Poisson kernel; k(0) = 0.
        // The outer layers' Hartree energy rides the same pass (BallTail): k = 4 pi/G^2, so a layer in G^2 is one in 1/k.
        double kmin=0.0;   // at the ball's last G, of THIS density: a seed's ball can be smaller than the run's
        for (const auto& [dm,r] : itsRho) if (const double k=itsPK->CoulombKernel(dm); k>0.0 && (kmin==0.0 || k<kmin)) kmin=k;
        double B=0.0;
        std::array<double,2> layer{0.0,0.0};
        for (const auto& [dm,r] : itsRho)
            if (const double k=itsPK->CoulombKernel(dm); k>0.0)
            {
                B+=k*std::abs(r);
                const double x=kmin/k;   // G^2 over the ball's own
                if (x>1.0-2.0*kTailLayer) layer[x>1.0-kTailLayer ? 1 : 0]+=k*std::norm(r);
            }
        itsRepulsionBound=B;
        itsBallTail=GeometricTail(0.5*itsVolume*layer[0], 0.5*itsVolume*layer[1]);
    }
    std::optional<double> RepulsionBound() const override {RequireFit("a field bound"); return itsRepulsionBound;}
    //! \copydoc FirstOrderDensityFit<dcmplx>::BallTail
    //! The two outermost layers of \f$G^2\f$, each \c kTailLayer of the ball: a pair of exponent p decays as \f$e^{-G^2/2p}\f$ in the energy, so equal
    //! steps in \f$G^2\f$ fall by one ratio and the rest is the geometric series (\c GeometricTail).  MEASURED 2026-12-29 (lane S,
    //! doc/Records/ErrorColumns.md) against the ball doubled at fixed D: within 3.5 either way on Si (4 balls) and 1.6 on NaF (3 balls).
    std::optional<double> BallTail() const override {RequireFit("a ball tail"); return itsBallTail;}
    hmat_t<double> Repulsion(const BasisSet::Orbital_DFT_IBS<double,dcmplx>& orb) const override {return RepulsionT<double>(orb);}
    hmat_t<dcmplx> Repulsion(const BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>& orb) const override {return RepulsionT<dcmplx>(orb);}
    //! \f$E_H=\tfrac12\Omega\sum_G k(G)|\tilde\rho(G)|^2\f$: first order is exact on an orthonormal basis.
    double HartreeEnergy() const override
    {
        RequireFit("an energy");
        qchem::report::Timed timer("scf: E_H G-space pairing (no matrix)");
        double e=0.0;
        for (const auto& [dm,r] : itsRho)
            if (const double k=itsPK->CoulombKernel(dm); k>0.0) e+=k*std::norm(r);
        return 0.5*itsVolume*e;
    }
    //! \f$\int\tilde\rho=\Omega\,\tilde\rho(0)\f$.
    double Integral() const override
    {
        RequireFit("a charge");
        auto it=itsRho.find(ivec3_t(0,0,0));
        return it==itsRho.end() ? 0.0 : itsVolume*std::real(it->second);
    }

    //! The pullback of the physics round at my FIXED ρ̃: the fit functions are plane waves (no centre), so only the block's moving
    //! centres contribute, through the Coulomb tensor's own derivative realization (GPW: the jet walk of the gather; a plane-wave
    //! block: exactly zero).  A real TRIM block's D is promoted: the tensor is complex for both block scalars.
    bool CanPullbackRepulsion(const BasisSet::Orbital_DFT_IBS<double,dcmplx>& orb) const override {return RealisesAdjointPullback(orb.Repulsion3C(*itsCD));}
    bool CanPullbackRepulsion(const BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>& orb) const override {return RealisesAdjointPullback(orb.Repulsion3C(*itsCD));}
    Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeRepulsionPullback(const BasisSet::Orbital_DFT_IBS<double,dcmplx>& orb, const hmat_t<double>& D,
                                                             const Structure* st) const override
    {
        chmat_t Dc(D.rows());
        for (size_t i=0;i<D.rows();i++) for (size_t j=i;j<D.rows();j++) Dc(i,j)=dcmplx(D(i,j),0.0);
        return RepulsionPullbackT(orb, Dc, st);
    }
    Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeRepulsionPullback(const BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>& orb, const hmat_t<dcmplx>& D,
                                                             const Structure* st) const override
    {return RepulsionPullbackT(orb, D, st);}
    //! The fit side is EXACTLY ZERO: plane waves have no centre and the kernel \f$4\pi/G^2\f$ does not move, so the blocks' pullbacks are the
    //! whole fixed-D force.
    bool CanPullbackHartree() const override {return true;}
    Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeHartreePullback(const Structure* st) const override
    {
        if (!st) return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Fail({"a plane-wave fit's Hartree pullback needs the structure (its atom count)"});
        rvec3vec_t g(st->GetNumAtoms());
        for (size_t a=0;a<g.size();a++) g[a]=rvec3_t(0,0,0);
        return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Ok(std::move(g));
    }

    //! THE FIT SIDE of the virial (CellHalf_Design §5): \f$E_H=\tfrac1{2\Omega}\sum_G k(G)|N_G|^2\f$ with the counts \f$N_G=\Omega\tilde\rho(G)\f$
    //! held, so \f$\partial E_H/\partial\varepsilon_{ab}=-\delta_{ab}E_H+\tfrac12\Omega\sum_G\partial_{ab}k(G)\,|\tilde\rho(G)|^2\f$.
    bool CanHartreeVirial() const override {return true;}
    Outcome<rmat3_t,AutoDiff::NoGradient> MakeHartreeVirial() const override
    {
        RequireFit("a Hartree virial");
        const double E=HartreeEnergy();
        rmat3_t V(0,0,0, 0,0,0, 0,0,0);
        for (const auto& [dm,r] : itsRho)
        {
            const rmat3_t dk=itsPK->CoulombKernelStrain(dm);
            const double w=0.5*itsVolume*std::norm(r);
            for (size_t a=0;a<3;a++) for (size_t b=0;b<3;b++) V(a,b)+=w*dk(a,b);
        }
        for (size_t a=0;a<3;a++) V(a,a)-=E;
        return Outcome<rmat3_t,AutoDiff::NoGradient>::Ok(V);
    }
    //! THE ORBITAL SIDE (CellHalf_Design §5): the Coulomb tensor's own realization at my fixed ρ̃ (a plane-wave block: exactly zero).
    bool CanVirialRepulsion(const BasisSet::Orbital_DFT_IBS<double,dcmplx>& orb) const override {return RealisesAdjointVirial(orb.Repulsion3C(*itsCD));}
    bool CanVirialRepulsion(const BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>& orb) const override {return RealisesAdjointVirial(orb.Repulsion3C(*itsCD));}
    Outcome<rmat3_t,AutoDiff::NoGradient> MakeRepulsionVirial(const BasisSet::Orbital_DFT_IBS<double,dcmplx>& orb, const hmat_t<double>& D,
                                                         const Structure* st) const override
    {
        chmat_t Dc(D.rows());
        for (size_t i=0;i<D.rows();i++) for (size_t j=i;j<D.rows();j++) Dc(i,j)=dcmplx(D(i,j),0.0);
        return RepulsionVirialT(orb, Dc, st);
    }
    Outcome<rmat3_t,AutoDiff::NoGradient> MakeRepulsionVirial(const BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>& orb, const hmat_t<dcmplx>& D,
                                                         const Structure* st) const override
    {return RepulsionVirialT(orb, D, st);}

    //! THE k-FOLD of the two orbital sides (user ruling 2026-11-22 "yes"): blocks whose Coulomb tensors share a fold domain (one lattice
    //! basis and ladder at several k) are pulled back in ONE jet walk through the first one's folded realization; the rest block by block.
    Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeRepulsionPullbackBlocks(const std::vector<BasisSet::FoldBlockRef>& blocks,
                                                                   const std::vector<BasisSet::FoldBlockD>& Ds, const Structure* st) const override
    {
        return FoldedRepulsionT<rvec3vec_t>(blocks, Ds, st, "a repulsion pullback", rvec3vec_t{},
            [](const PairProjection<dcmplx>& g){return bool(g.applyAdjointPullbackFolded);},
            [&](const PairProjection<dcmplx>& g, const auto& f, const auto& terms){return g.applyAdjointPullbackFolded(f, terms, st);},
            [&](size_t b){return FirstOrderDensityFit<dcmplx>::MakeRepulsionPullbackBlocks({blocks[b]}, {Ds[b]}, st);},
            [](rvec3vec_t& F, const rvec3vec_t& f)
            {
                if (F.size()==0) { F=f; return; }
                if (f.size()!=F.size()) throw std::logic_error("GSpaceDensityFitter::MakeRepulsionPullbackBlocks: two blocks answered for different atom counts");
                for (size_t A=0;A<F.size();A++) F[A]+=f[A];
            });
    }
    Outcome<rmat3_t,AutoDiff::NoGradient> MakeRepulsionVirialBlocks(const std::vector<BasisSet::FoldBlockRef>& blocks,
                                                               const std::vector<BasisSet::FoldBlockD>& Ds, const Structure* st) const override
    {
        return FoldedRepulsionT<rmat3_t>(blocks, Ds, st, "a repulsion virial", rmat3_t(0,0,0, 0,0,0, 0,0,0),
            [](const PairProjection<dcmplx>& g){return bool(g.applyAdjointVirialFolded);},
            [&](const PairProjection<dcmplx>& g, const auto& f, const auto& terms){return g.applyAdjointVirialFolded(f, terms, st);},
            [&](size_t b){return FirstOrderDensityFit<dcmplx>::MakeRepulsionVirialBlocks({blocks[b]}, {Ds[b]}, st);},
            [](rmat3_t& V, const rmat3_t& v){V+=v;});
    }

private:
    //! The fold's body for both: group the blocks by their Coulomb tensors' fold domain, widen a real block's D onto the complex face, and
    //! sum the groups' folded answers and the singles' own.
    template <class Res, class CanFold, class Fold, class Single, class Add> Outcome<Res,AutoDiff::NoGradient>
    FoldedRepulsionT(const std::vector<BasisSet::FoldBlockRef>& blocks, const std::vector<BasisSet::FoldBlockD>& Ds, const Structure*,
                     const char* what, Res total, CanFold canFold, Fold fold, Single single, Add add) const
    {
        using R=Outcome<Res,AutoDiff::NoGradient>;
        RequireFit(what);
        if (blocks.size()!=Ds.size()) throw std::logic_error(std::string("GSpaceDensityFitter: ")+what+": the blocks and their density matrices differ in count");
        std::vector<const PairProjection<dcmplx>*> g(blocks.size(), nullptr);
        for (size_t b=0;b<blocks.size();b++)
        {
            if      (blocks[b].real ) g[b]=&blocks[b].real ->Repulsion3C(*itsCD);
            else if (blocks[b].bloch) g[b]=&blocks[b].bloch->Repulsion3C(*itsCD);
            else throw std::logic_error(std::string("GSpaceDensityFitter: ")+what+": block "+std::to_string(b)+" names no orbital block");
        }
        const ΔG_Map& rho=itsRho;
        const std::function<dcmplx(const ivec3_t&)> f=[&rho](const ivec3_t& dm)->dcmplx
            { auto it=rho.find(dm); return it==rho.end() ? dcmplx(0.0) : it->second; };
        std::vector<bool> done(blocks.size(), false);
        for (size_t b=0;b<blocks.size();b++)
        {
            if (done[b]) continue;
            done[b]=true;
            std::vector<size_t> grp{b};
            if (g[b]->FoldDomain()[0]!=0 && canFold(*g[b]))
                for (size_t c=b+1;c<blocks.size();c++)
                    if (!done[c] && g[c]->FoldDomain()==g[b]->FoldDomain() && canFold(*g[c])) { grp.push_back(c); done[c]=true; }
            if (grp.size()==1) { const R r=single(b); if (!r) return r; add(total, *r); continue; }
            std::vector<chmat_t> widened; widened.reserve(grp.size());   // reserved: the terms point into it
            FoldedRepulsionTerms::Terms terms;
            for (size_t c : grp) FoldedRepulsionTerms::Add(Ds[c], g[c], widened, terms, what, c);
            add(total, fold(*g[b], f, terms));
        }
        return R::Ok(std::move(total));
    }
    template <class U> Outcome<rmat3_t,AutoDiff::NoGradient> RepulsionVirialT(const BasisSet::Orbital_DFT_IBS<U,dcmplx>& orb, const chmat_t& D,
                                                                         const Structure* st) const
    {
        RequireFit("a repulsion virial");
        const PairProjection<dcmplx>& g=orb.Repulsion3C(*itsCD);
        if (!RealisesAdjointVirial(g))
            return Outcome<rmat3_t,AutoDiff::NoGradient>::Fail({"the block "+orb.Name()+"'s Coulomb tensor against the plane-wave fit gives no virial"});
        const ΔG_Map& rho=itsRho;
        return Outcome<rmat3_t,AutoDiff::NoGradient>::Ok(ContractAdjointVirial(g, [&rho](const ivec3_t& dm)->dcmplx
            { auto it=rho.find(dm); return it==rho.end() ? dcmplx(0.0) : it->second; }, D, st));
    }
    template <class U> Outcome<rvec3vec_t,AutoDiff::NoGradient> RepulsionPullbackT(const BasisSet::Orbital_DFT_IBS<U,dcmplx>& orb, const chmat_t& D,
                                                                             const Structure* st) const
    {
        RequireFit("a repulsion pullback");
        const PairProjection<dcmplx>& g=orb.Repulsion3C(*itsCD);
        if (!RealisesAdjointPullback(g))
            return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Fail({"the block "+orb.Name()+"'s Coulomb tensor against the plane-wave fit gives no pullback"});
        const ΔG_Map& rho=itsRho;
        return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Ok(ContractAdjointPullback(g, [&rho](const ivec3_t& dm)->dcmplx
            { auto it=rho.find(dm); return it==rho.end() ? dcmplx(0.0) : it->second; }, D, st));
    }
    void RequireFit(const char* what) const
    { if (!itsFitted) throw std::logic_error(std::string("GSpaceDensityFitter: asked for ")+what+" before any DoFit"); }
    //! The PHYSICS round: my private ρ̃ contracted with the fit basis's Coulomb 3-centre integrals (k applied in its adjoint).
    template <class U> hmat_t<U> RepulsionT(const BasisSet::Orbital_DFT_IBS<U,dcmplx>& orb) const
    {
        RequireFit("a repulsion");
        // Adjoint-only: the Coulomb tensor has no forward (V-ONE-OF-N 3c), so no integrator pair is built over it.
        const ΔG_Map& rho=itsRho;
        return blazem::NarrowExact<U>(ContractAdjoint(orb.Repulsion3C(*itsCD), [&rho](const ivec3_t& dm)->dcmplx
            { auto it=rho.find(dm); return it==rho.end() ? dcmplx(0.0) : it->second; }));
    }
    fbs_t itsCD;                                    //!< the plane-wave fit basis (its Coulomb face)
    const BasisSet::G_PoissonKernel*   itsPK=nullptr;   //!< ...its diagonal Coulomb metric
    const BasisSet::G_RasterTransform* itsRT=nullptr;   //!< ...its raster
    double itsVolume=0.0;                           //!< Ω
    ΔG_Map itsRho;                                  //!< the fit = ρ̃(G), private
    bool   itsFitted=false;
    double itsRepulsionBound=0.0;   //!< sum_{G!=0} k(G)|rho~(G)| of the last fit (DoFit)
    //! \brief The rest of a series whose last two layers hold \a a then \a b, continued geometrically: \f$b\,r/(1-r)\f$, \f$r=b/a\f$.  \f$r\f$ is held at
    //! \c kMaxTailRatio: a series that has not begun to fall is not converged, and the answer says so by being large (9 b).
    static constexpr double kMaxTailRatio=0.9;
    static double GeometricTail(double a, double b)
    {
        if (b==0.0) return 0.0;
        const double r = b<kMaxTailRatio*a ? b/a : kMaxTailRatio;
        return b*r/(1.0-r);
    }
    static constexpr double kTailLayer=1.0/6.0;   //!< a tail layer's share of the ball's G^2: wide enough to hold many G, narrow enough to be the tail
    std::optional<double> itsBallTail;   //!< of the last fit (\c BallTail)
    projector_t itsProjector;                       //!< the projection half (ρ̃ on the same basis's overlap face)
};

} //namespace
