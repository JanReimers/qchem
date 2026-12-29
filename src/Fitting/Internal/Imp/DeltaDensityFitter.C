// File: Fitting/Internal/Imp/DeltaDensityFitter.C  The bodies of qchem.Fitting.Internal.DeltaDensityFitter: a density fit on a δ fit basis, its
// Hartree energy and its fixed-D force legs (the interface carries the design and the rulings).
module qchem.Fitting.Internal.DeltaDensityFitter;
import std.compat;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem::Fitting
{

DeltaDensityFitter::DeltaDensityFitter(fbs_t fbs, const BasisSet::PointCoulombIntegrals& coulomb, const BasisSet::FitQuadrature& quad,
                                       BasisSet::FoldPlan folds)
    : itsFitBasis(std::move(fbs)), itsCoulomb(&coulomb), itsQuad(quad), itsMesh(quad.GetMesh()), itsFoldPlan(std::move(folds))
{
    if (!itsFitBasis) throw std::logic_error("DeltaDensityFitter: needs a fit basis");
    if (!itsMesh) throw std::logic_error("DeltaDensityFitter: needs the fit basis's mesh");
    itsW=std::make_shared<const rvec_t>(itsFitBasis->OverlapDiagonal());
    double total=0.0;   // <f_g|1> = w_g on a δ basis: its diagonal IS its charge
    for (size_t g=0; g<itsW->size(); g++) total+=(*itsW)[g];
    itsC=rvec_t(itsW->size(),1.0/total);   // the initial guess: a uniform density of unit charge, as ConstrainedFF's guess is
}

double DeltaDensityFitter::HartreeEnergy() const
{
    if (itsV.size()==0) throw std::logic_error("DeltaDensityFitter: asked for an energy before any DoFit");
    return itsCoulomb->HartreeEnergy(Projection(), itsV);
}

void DeltaDensityFitter::DoFit(const Projections& rho)
{
    itsC=rho.Vector();
    qcMesh::PotentialLTail p=itsCoulomb->PotentialAndLTail(Projection());
    itsV=std::move(p.v); itsLTail=p.lTail;
}

hmat_t<double> DeltaDensityFitter::Repulsion(const BasisSet::Orbital_DFT_IBS<double,double>& orb) const
{
    if (itsV.size()==0) throw std::logic_error("DeltaDensityFitter: asked for a repulsion before any DoFit");
    return Integrator(orb).Adjoint(itsV);   // sum_g w_g v_g chi_i chi_j
}

// THE RESPONSE FIT (lane A 2026-12-19): q = w c, v = K q, H = O^T(w v) are linear, so δv = K(w δc) and δH = Integrator(orb).Adjoint(δv) --
// Repulsion's steps on δρ's values at my points.  δv lives in the answer, never in itsV.
class DeltaDensityFitter::Response : public DensityResponseFit
{
public:
    Response(const DeltaDensityFitter& f, rvec_t dv) : itsFit(f), itsDv(std::move(dv)) {}
    hmat_t<double> Repulsion(const BasisSet::Orbital_DFT_IBS<double,double>& orb) const override {return itsFit.Integrator(orb).Adjoint(itsDv);}
private:
    const DeltaDensityFitter& itsFit;
    rvec_t                    itsDv;
};

std::unique_ptr<const DensityResponseFit> DeltaDensityFitter::FitResponse(const Projections& dp) const
{
    const rvec_t& dc=dp.Vector();
    if (dc.size()!=itsW->size())
        throw std::logic_error("DeltaDensityFitter::FitResponse: "+std::to_string(dc.size())+" projections for "+std::to_string(itsW->size())+" points");
    return std::make_unique<Response>(*this, itsCoulomb->Potential(rvec_t((*itsW)*dc)));
}

bool DeltaDensityFitter::CanPullbackRepulsion(const BasisSet::Orbital_DFT_IBS<double,double>& orb) const
{
    if (!ForceGap().empty()) return false;
    const BasisSet::CentreAdjoint<double>& face=orb;   // the block's adjoint face, an implicit upcast (D-POINTSET-CAST)
    return face.CanAdjoint();
}

Outcome<rvec3vec_t,AutoDiff::NoGradient> DeltaDensityFitter::MakeRepulsionPullback(const BasisSet::Orbital_DFT_IBS<double,double>& orb, const hmat_t<double>& D,
                                                                              const Structure* st) const
{
    using R=Outcome<rvec3vec_t,AutoDiff::NoGradient>;
    if (const std::string gap=AtomsGap(st); !gap.empty()) return R::Fail({gap});
    const BasisSet::CentreAdjoint<double>& face=orb;
    if (!face.CanAdjoint()) return R::Fail({"the orbital block "+orb.Name()+" gives no point-set pullback"});
    const auto p=face.Adjoint(itsMesh->Points(), LegTwoField(), D, st);
    if (!p) return R::Fail(p.Error());
    return R::Ok(FinishLegTwo(*p));
}
rvec_t DeltaDensityFitter::LegTwoField() const
{
    rvec_t c(itsMesh->size());
    for (size_t g=0; g<c.size(); g++) c[g]=(*itsW)[g]*itsV[g];
    return c;
}
rvec3vec_t DeltaDensityFitter::FinishLegTwo(const BasisSet::CentreAdjoint<double>::Result& p) const
{
    const qcMesh::Mesh& m=*itsMesh;
    rvec3vec_t G=p.gradient;
    for (size_t a=0; a<m.NSites(); a++)
        for (size_t g=m.SiteBegin(a); g<m.SiteEnd(a); g++) G[a]+=p.perPoint[g];   // the point rides its owner
    ProjectOntoA1(G);   // on the representatives, c_o = W_o v_o took each orbit |o| times: g~, and P g~ is the full mesh's
    return G;
}

// THE IRREP FOLD of leg 2 (D-IRREPFOLD-SALC): one field for every block, so every block my plan names with one fold domain is one group,
// whatever its spin.  Linear end to end: the finish (owners, the A1 projection) of a summed result is the sum of the finishes.
Outcome<rvec3vec_t,AutoDiff::NoGradient> DeltaDensityFitter::MakeRepulsionPullbackBlocks(const std::vector<const BasisSet::Orbital_DFT_IBS<double,double>*>& blocks,
                                                                                  const std::vector<const hmat_t<double>*>& Ds, const Structure* st) const
{
    using R=Outcome<rvec3vec_t,AutoDiff::NoGradient>;
    if (itsFoldPlan.empty()) return FirstOrderDensityFit<double>::MakeRepulsionPullbackBlocks(blocks, Ds, st);
    if (blocks.size()!=Ds.size()) throw std::logic_error("DeltaDensityFitter::MakeRepulsionPullbackBlocks: "+std::to_string(Ds.size())+" density matrices for "+std::to_string(blocks.size())+" blocks");
    if (const std::string gap=AtomsGap(st); !gap.empty()) return R::Fail({gap});
    std::vector<const BasisSet::IrrepFoldAdjoint<double>*> fold(blocks.size(), nullptr);
    for (size_t b=0;b<blocks.size();b++)
    {
        if (!blocks[b] || !Ds[b]) throw std::logic_error("DeltaDensityFitter::MakeRepulsionPullbackBlocks: block "+std::to_string(b)+" or its density matrix is missing");
        fold[b]=itsFoldPlan.Find(*blocks[b]);   // THROWS for a block a non-empty plan does not know
    }
    rvec3vec_t F;
    auto add=[&](const rvec3vec_t& g)
    {
        if (F.size()==0) { F=g; return; }
        if (g.size()!=F.size()) throw std::logic_error("DeltaDensityFitter::MakeRepulsionPullbackBlocks: two blocks answered for different atom counts");
        for (size_t A=0;A<F.size();A++) F[A]+=g[A];
    };
    std::vector<bool> done(blocks.size(), false);
    for (size_t i=0;i<blocks.size();i++)
    {
        if (done[i]) continue;
        done[i]=true;
        std::vector<size_t> grp{i};
        if (fold[i] && fold[i]->FoldDomain()[0]!=0)
            for (size_t j=i+1;j<blocks.size();j++)
                if (!done[j] && fold[j] && fold[j]->FoldDomain()==fold[i]->FoldDomain()) { grp.push_back(j); done[j]=true; }
        if (grp.size()==1)
        {
            const R r=MakeRepulsionPullback(*blocks[i], *Ds[i], st);
            if (!r) return r;
            add(*r);
            continue;
        }
        const BasisSet::CentreAdjoint<double>& face=*blocks[i];
        if (!face.CanAdjoint()) return R::Fail({"the orbital block "+blocks[i]->Name()+" gives no point-set pullback"});
        std::vector<chmat_t> widened; widened.reserve(grp.size());   // reserved: the terms point into it
        std::vector<BasisSet::IrrepFoldTerm> terms;
        for (size_t j : grp)
        {
            const hmat_t<double>& D=*Ds[j];
            chmat_t d(D.rows());
            for (size_t r=0;r<d.rows();r++) for (size_t s=r;s<d.rows();s++) d(r,s)=dcmplx(D(r,s),0.0);
            widened.push_back(std::move(d));
            terms.push_back({fold[j], &widened.back()});
        }
        const auto p=fold[i]->AdjointFolded(itsMesh->Points(), LegTwoField(), terms, st);
        if (!p) return R::Fail(p.Error());
        add(FinishLegTwo(*p));
    }
    return R::Ok(std::move(F));
}

Outcome<rvec3vec_t,AutoDiff::NoGradient> DeltaDensityFitter::MakeHartreePullback(const Structure* st) const
{
    using R=Outcome<rvec3vec_t,AutoDiff::NoGradient>;
    if (const std::string gap=AtomsGap(st); !gap.empty()) return R::Fail({gap});
    const qcMesh::Mesh& m=*itsMesh;
    rvec_t f(m.size());
    for (size_t g=0; g<f.size(); g++) f[g]=itsV[g]*itsC[g];
    // Leg 1.  On the representatives: the PARENT's weight response at |o| f_o on each representative (g~), projected below.
    const qcMesh::FoldedMesh* P=itsQuad.Parent();
    const auto w= P ? P->GetMesh()->WeightResponse()->Pullback(*P->GetMesh(), P->ScatterToRepresentatives(f))
                    : m.WeightResponse()->Pullback(m, f);
    // Leg 3, scaled as qᵀKq.  A folded operator takes it on the full charges, so it is already the full mesh's (P leaves it as it is).
    const rvec3vec_t k=itsCoulomb->MakeSelfRepulsionPullback(Projection());
    rvec3vec_t G(m.NSites());
    for (size_t a=0; a<G.size(); a++) G[a]=w.gradient[a]+0.5*k[a];
    ProjectOntoA1(G);
    return R::Ok(std::move(G));
}

double DeltaDensityFitter::Integral() const
{
    double n=0.0;
    for (size_t g=0; g<itsC.size(); g++) n+=(*itsW)[g]*itsC[g];
    return n;
}

std::string DeltaDensityFitter::ForceGap() const
{
    if (!itsCoulomb->CanPullbackSelfRepulsion())
        return "the δ fit's Coulomb operator gives no pullback (the direct sum; the multipole's second energy leg, its own row)";
    const qcMesh::Mesh& m=*itsMesh;
    if (m.size()!=itsW->size()) return "the δ fit's functions are not its mesh's points";
    if (m.NSites()==0 || m.OwnerOffsets().size()!=m.size()) return "the δ fit's mesh records no point owners (not an atom-centred build)";
    if (const qcMesh::FoldedMesh* P=itsQuad.Parent())
    {
        const qcMesh::Mesh& pm=*P->GetMesh();
        if (!P->RelatedAtoms()) return "the folded δ fit mesh's builder supplied no related atoms (which atom each op carries onto which)";
        if (!pm.WeightResponse()) return "the folded δ fit mesh's builder installed no weight response";
        if (pm.NSites()!=m.NSites()) return "the representatives' site blocks are not the folded mesh's";
        return "";
    }
    if (!m.WeightResponse()) return "the δ fit's mesh builder installed no weight response";
    return "";
}

std::string DeltaDensityFitter::AtomsGap(const Structure* st) const
{
    if (std::string gap=ForceGap(); !gap.empty()) return gap;
    if (itsV.size()==0) return "a δ fit asked for a force before any DoFit";
    if (!st || st->GetNumAtoms()!=itsMesh->NSites()) return "the δ fit's mesh site blocks are not the structure's atoms";
    return "";
}

const ScreenedMatrixIntegrator<double>& DeltaDensityFitter::Integrator(const BasisSet::Orbital_DFT_IBS<double,double>& orb) const
{
    std::lock_guard<std::mutex> lock(itsCacheLock.m);
    return itsInt.GetOrFill(orb.Instance(), [&]   // by the block's INSTANCE, not its symmetry (lane H 2026-11-15)
    {
        const auto& face=RequireFace<BasisSet::Integrals_Overlap3C<double,double>>(*itsFitBasis, "DeltaDensityFitter", "the fit basis");
        return ScreenedMatrixIntegrator<double>(face.Overlap3C(orb), itsW);   // the weights are shared, not copied per block
    });
}

} //namespace
