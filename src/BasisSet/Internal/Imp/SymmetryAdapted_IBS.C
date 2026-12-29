// File: BasisSet/Internal/Imp/SymmetryAdapted_IBS.C
module;
#include <cassert>
module qchem.BasisSet.Internal.SymmetryAdapted_IBS;
import std.compat;
import qchem.Blaze;          // trans, submatrix, matrix/vector ops
import qchem.FaceMissing;   // FaceMissing: the HF partner fold needs the raw basis's HF face

namespace qchem::BasisSet
{

// Symmetrize a (numerically near-symmetric) square matrix into an rsmat_t.
static rsmat_t SymCopy(const rmat_t& P)
{
    size_t n = P.rows();
    rsmat_t S(n);
    for (size_t i=0;i<n;i++) for (size_t j=0;j<=i;j++) S(i,j) = 0.5*(P(i,j)+P(j,i));
    return S;
}

// Fab += O^T Mao O (symmetrized): slice an AO matrix down to this irrep's block.
static void AddSlice(rsmat_t& Fab, const rmat_t& O, const rsmat_t& Mao)
{
    rmat_t B = blazem::trans(O) * Mao * O;
    for (size_t i=0;i<B.rows();++i) for (size_t j=0;j<=i;++j) Fab(i,j) += 0.5*(B(i,j)+B(j,i));
}

// --- WholeSystemFock_IBS (V1.31) -----------------------------------------------------------------
// The three primitives the composite density drives instead of the per-irrep-pair loop.  Between them they
// say the whole physics of this class's 2-electron path: fold each block's density up to AO, build ONCE,
// slice back down.  J and K are both LINEAR in D, which is what makes the single build exact rather than an
// approximation -- sum(J_AO(O_C D_C O_C^T)) == J_AO(sum(O_C D_C O_C^T)).
void SymmetryAdapted_IBS::AddAODensity(rsmat_t& Dao, const rsmat_t& D) const
{
    Dao += SymCopy(itsO * D * blazem::trans(itsO));
}

rsmat_t SymmetryAdapted_IBS::MakeAOFock(const rsmat_t& Dao, bool exchange) const
{
    assert(itsRawHF);
    rsmat_t M(itsO.rows(), 0.0);
    if (blazem::max(blazem::abs(Dao)) > 0.0)          // pre-screen (the raw basis asserts non-zero)
    {
        if (exchange) itsRawHF->AccumulateExchange(M, Dao, itsRawHF);
        else          itsRawHF->AccumulateDirect  (M, Dao, itsRawHF);
    }
    return M;
}

void SymmetryAdapted_IBS::SliceAOFock(rsmat_t& Fab, const rsmat_t& Fao) const
{
    AddSlice(Fab, itsO, Fao);
}

SymmetryAdapted_IBS::SymmetryAdapted_IBS(const std::shared_ptr<BasisCache>& cache, const Orbital_1E_IBS<double>* raw,
                                         ReadOnly<rsmat_t> rawS, ReadOnly<rsmat_t> rawT, const rmat_t& Oblock,
                                         const std::string& label, const sym_t& sym,
                                         std::shared_ptr<const std::vector<Symmetry::SymOp>> group)
    : IrrepBasisSetImp<double>(sym, cache)
    , Symmetry::IdentityRepresentation<double>(group ? Symmetry::Stabiliser::OpList(std::move(group)) : Symmetry::Stabiliser())
    , itsRaw(raw)
    , itsRawHF (dynamic_cast<const Orbital_HF_IBS <double>*>(raw))  // same object, HF  face
    , itsRawDFT(dynamic_cast<const Orbital_DFT_IBS<double>*>(raw))  // same object, DFT face
    , itsRawS(std::move(rawS)), itsRawT(std::move(rawT))
    , itsO(Oblock), itsLabel(label)
{
    if (itsRawS.Ref().rows()!=raw->GetNumFunctions() || itsRawT.Ref().rows()!=raw->GetNumFunctions())
        throw std::logic_error("SymmetryAdapted_IBS: the raw S/T handed in are not the raw block's");
}

// O^T Mraw O, explicitly symmetrized (the product is symmetric only up to roundoff).
rsmat_t SymmetryAdapted_IBS::Transform(const rsmat_t& Mraw) const
{
    return SymCopy(blazem::trans(itsO) * Mraw * itsO);   // dGamma x dGamma
}

// Transform each fit-function matrix of a 3C tensor: O^T m O (linear in the AO 3C, like J/K).
PairProjection<double> SymmetryAdapted_IBS::Transform3C(const PairProjection<double>& raw) const
{
    PairProjection<double> out; out.dense.reserve(raw.dense.size());
    for (const auto& m : raw.dense) out.dense.push_back(Transform(m));         // dGamma x dGamma per fit fn
    return out;
}

// DFT 3-centre integrals in the irrep basis.  These are the cache-miss compute hooks invoked by
// the inherited Overlap3C/Repulsion3C accessors; they transform the raw basis's *cached* 3C (the
// integral cache is re-entrant now, so the nested cached access is safe).  The raw 3C is therefore
// computed once and shared across all irreps; only the cheap O^T (.) O transform is per irrep.
PairProjection<double> SymmetryAdapted_IBS::MakeOverlap3C  (const rFIT_SF_ABS& c) const { return Transform3C(itsRawDFT->Overlap3C(c));   }
PairProjection<double> SymmetryAdapted_IBS::MakeRepulsion3C(const rFIT_CD_ABS& c) const { return Transform3C(itsRawDFT->Repulsion3C(c)); }

// Fit bases are atom-centred (geometry, not symmetry), so reuse the raw basis's unchanged.
rFIT_CD_ABS* SymmetryAdapted_IBS::CreateCDFitBasisSet (const Structure* cl, const FitRecipe_CD& recipe) const { return itsRawDFT->CreateCDFitBasisSet(cl,recipe);  }
rFIT_SF_ABS* SymmetryAdapted_IBS::CreateVxcFitBasisSet(const Structure* cl, const FitRecipe_Vxc& recipe) const { return itsRawDFT->CreateVxcFitBasisSet(cl,recipe); }

// Coulomb / exchange are linear in the density, so build the AO matrix from the cd-irrep's
// density block and slice to this irrep (no 4-index ERI transform).  The AO build depends only
// on the cd-irrep, so a shared cache builds it once per iteration (N instead of N^2 builds);
// without a cache it is built directly each call.
// V1.10: no cast to the partner's CONCRETE type.  These used to reach into a sibling for its private itsO
// (its SALC columns) purely to fold the partner's density up to AO.  That operation already exists as an
// abstract question -- WholeSystemFock_IBS::AddAODensity, added by V1.31 -- so the three steps are now three
// calls on the face: the PARTNER folds its own block up, we build once, we slice into ours.  Nobody hands
// out their columns, and the cast is abstract->abstract (the sanctioned direction).
rsmat_t SymmetryAdapted_IBS::PairAOFock(const rsmat_t& Dcd, const Orbital_HF_IBS<double>* bs_cd,
                                        bool exchange) const
{
    auto* ws = dynamic_cast<const WholeSystemFock_IBS<double>*>(bs_cd);
    if (!ws) throw std::runtime_error("SymmetryAdapted_IBS: the HF partner basis has no whole-system Fock "
                                      "face, so its density block cannot be folded up to the AO space.");
    if (!itsRawHF) throw FaceMissing(DemangledName(typeid(*this)), "an HF raw basis (Orbital_HF_IBS<double>)",
                                     "SymmetryAdapted_IBS::MakeFockFromPartner", itsLabel);
    rsmat_t Dao(AODimension(), 0.0);
    ws->AddAODensity(Dao, Dcd);              // Dao = O_cd D_cd O_cd^T -- the partner uses its OWN columns
    return MakeAOFock(Dao, exchange);
}

void SymmetryAdapted_IBS::AccumulateDirect(rsmat_t& Jab, const rsmat_t& Dcd,
                                           const Orbital_HF_IBS<double>* bs_cd) const
{
    SliceAOFock(Jab, PairAOFock(Dcd, bs_cd, false));
}

void SymmetryAdapted_IBS::AccumulateExchange(rsmat_t& Kab, const rsmat_t& Dcd,
                                             const Orbital_HF_IBS<double>* bs_cd) const
{
    SliceAOFock(Kab, PairAOFock(Dcd, bs_cd, true));
}

// No per-irrep-pair ERI4 here (see the header): serve the bra-ket partner as two independent AO slices.
// Ji=irrep i's block (this=irrep i's SALC basis); Jj=irrep j's block (cd=irrep j's SALC basis).  The
// per-side zero guard mirrors the density's pre-screen and skips the (cheap) O^T(.)O transform on an
// empty block.
void SymmetryAdapted_IBS::AccumulateDirectBoth(rsmat_t& Ji, rsmat_t& Jj, const rsmat_t& Di, const rsmat_t& Dj,
                                               const Orbital_HF_IBS<double>* cd) const
{
    if (blazem::max(blazem::abs(Dj))>0.0)     AccumulateDirect(Ji, Dj, cd);   // Ji += J(i,j)·Dj
    if (blazem::max(blazem::abs(Di))>0.0) cd->AccumulateDirect(Jj, Di, this); // Jj += J(j,i)·Di
}

// Exchange counterpart: same AO-slice fallback (no per-irrep-pair ERI4 in the SALC path).
void SymmetryAdapted_IBS::AccumulateExchangeBoth(rsmat_t& Ki, rsmat_t& Kj, const rsmat_t& Di, const rsmat_t& Dj,
                                                 const Orbital_HF_IBS<double>* cd) const
{
    if (blazem::max(blazem::abs(Dj))>0.0)     AccumulateExchange(Ki, Dj, cd);   // Ki += K(i,j)·Dj
    if (blazem::max(blazem::abs(Di))>0.0) cd->AccumulateExchange(Kj, Di, this); // Kj += K(j,i)·Di
}

// Transform the raw basis's 1-e matrix: S and <p^2> are the raw basis's ONE cached copy (the shares the factory handed in, BasisSet
// stage 2), so the raw matrix is computed once and shared by every irrep.  The nuclear matrix is uncached (ruling Q2): each irrep
// builds the raw one.
rsmat_t SymmetryAdapted_IBS::MakeOverlap()                 const {return Transform(itsRawS.Ref());}
// Kinetic() here is the \f$\langle p^2\rangle=\langle-\nabla^2\rangle\f$ block (no 1/2), just transformed
// into the SALC basis -- the 1/2 / energy meaning is applied later (see BasisSet/Orbital_1E_IBS.C).
rsmat_t SymmetryAdapted_IBS::MakeKinetic()                 const {return Transform(itsRawT.Ref());}
rsmat_t SymmetryAdapted_IBS::MakeNuclear(const Structure* cl) const {return Transform(itsRaw->MakeNuclear(cl));}

bool SymmetryAdapted_IBS::CanAssembleField(const SpeciesRadialField& f) const
{
    const auto* pp=dynamic_cast<const Orbital_PP_IBS<double>*>(itsRaw);
    return pp && pp->CanAssembleField(f);
}
bool SymmetryAdapted_IBS::CanAssembleProjectors(const SpeciesProjectorSet& ps) const
{
    const auto* pp=dynamic_cast<const Orbital_PP_IBS<double>*>(itsRaw);
    return pp && pp->CanAssembleProjectors(ps);
}
rsmat_t SymmetryAdapted_IBS::MakeSpeciesFieldMatrix(const Structure* st, const SpeciesRadialField& f, FieldRange r, const IrrepBasisSet_IDs* raster) const
{
    return Transform(RequireFace<Orbital_PP_IBS<double>>(*itsRaw, "SymmetryAdapted_IBS", "the raw basis").MakeSpeciesFieldMatrix(st,f,r,raster));
}
rsmat_t SymmetryAdapted_IBS::MakeProjectorMatrix(const Structure* st, const SpeciesProjectorSet& ps) const
{
    return Transform(RequireFace<Orbital_PP_IBS<double>>(*itsRaw, "SymmetryAdapted_IBS", "the raw basis").MakeProjectorMatrix(st,ps));
}

// --- d/dR (GeometryOptimizationPlan §13.2; lane B 2026-11-09) --------------------------------------------------
// Every pullback is the RAW basis's on this block's density folded up to AO (see the header): Tr(D ∂(Oᵀ M O)) = Tr(O D Oᵀ ∂M), O fixed.
rsmat_t SymmetryAdapted_IBS::FoldUp(const rsmat_t& D) const
{
    rsmat_t Dao(AODimension(), 0.0);
    AddAODensity(Dao, D);
    return Dao;
}
namespace
{
const Orbital_PP_IBS<double>* RawPP(const Orbital_1E_IBS<double>* raw) {return dynamic_cast<const Orbital_PP_IBS<double>*>(raw);}  // abstract -> abstract
Outcome<rvec3vec_t,AutoDiff::NoGradient> NoRaw(const char* face, const char* what)
{return NoGeometryDerivativeYet<rvec3vec_t>(std::string("a symmetry-adapted (SALC) block whose raw basis has no ")+face, what);}
}

bool SymmetryAdapted_IBS::CanPullbackOverlap() const {return itsRaw->CanPullbackOverlap();}
bool SymmetryAdapted_IBS::CanPullbackKinetic() const {return itsRaw->CanPullbackKinetic();}
bool SymmetryAdapted_IBS::CanPullbackNuclear() const {return itsRaw->CanPullbackNuclear();}
Outcome<rvec3vec_t,AutoDiff::NoGradient> SymmetryAdapted_IBS::MakeOverlapPullback(const PairWeights& w, const Structure* st) const
{return itsRaw->MakeOverlapPullback(OnRaw(w, "overlap pullback"), st);}
Outcome<rvec3vec_t,AutoDiff::NoGradient> SymmetryAdapted_IBS::MakeKineticPullback(const PairWeights& w, const Structure* st) const
{return itsRaw->MakeKineticPullback(OnRaw(w, "kinetic pullback"), st);}
bool SymmetryAdapted_IBS::CanAdjoint() const {return itsRaw->CanAdjoint();}
Outcome<CentreAdjoint<double>::Result,AutoDiff::NoGradient>
SymmetryAdapted_IBS::Adjoint(const rvec3vec_t& pts, const rvec_t& c, const hmat_t<double>& D, const Structure* st) const
{
    if (!itsRaw->CanAdjoint())
        return Outcome<CentreAdjoint<double>::Result,AutoDiff::NoGradient>::Fail({"the raw basis under the SALC block "+Name()+" gives no point-set pullback"});
    return itsRaw->Adjoint(pts, c, FoldUp(D), st);
}
// THE IRREP FOLD (D-IRREPFOLD-SALC, lane B 2026-12-05).  My domain is my raw basis (its instance serial; no grid ladder: 0), so every SALC
// block over one raw basis folds with me and nothing else does.
std::array<uint64_t,2> SymmetryAdapted_IBS::FoldDomain() const {return {itsRaw->Instance().Serial(), 0};}
rsmat_t SymmetryAdapted_IBS::FoldUp(const std::vector<IrrepFoldTerm>& terms) const
{
    rsmat_t Dao(AODimension(), 0.0);
    for (const IrrepFoldTerm& t : terms)
    {
        if (!t.member || !t.D) throw std::logic_error("SymmetryAdapted_IBS::AdjointFolded: a fold term without its member or its D");
        if (t.member->FoldDomain()!=FoldDomain())
            throw std::logic_error("SymmetryAdapted_IBS::AdjointFolded: a fold member over another raw basis than "+Name()+"'s");
        const rmat_t& O=t.member->FoldTransform().SALC();   // THROWS for a member of another family
        const chmat_t& Dc=*t.D;
        if (O.rows()!=AODimension() || O.columns()!=Dc.rows())
            throw std::logic_error("SymmetryAdapted_IBS::AdjointFolded: a member's SALC columns and its D disagree in size");
        rsmat_t D(Dc.rows());   // the member's D, widened onto the complex face by the sampler: real by construction, so the imaginary part is 0
        for (size_t r=0;r<D.rows();r++) for (size_t s=r;s<D.rows();s++)
        {
            if (Dc(r,s).imag()!=0.0) throw std::logic_error("SymmetryAdapted_IBS::AdjointFolded: a SALC block's D is not real");
            D(r,s)=Dc(r,s).real();
        }
        Dao += SymCopy(O * D * blazem::trans(O));
    }
    return Dao;
}
Outcome<CentreAdjoint<double>::Result,AutoDiff::NoGradient>
SymmetryAdapted_IBS::AdjointFolded(const rvec3vec_t& pts, const rvec_t& c, const std::vector<IrrepFoldTerm>& terms, const Structure* st) const
{
    if (!itsRaw->CanAdjoint())
        return Outcome<CentreAdjoint<double>::Result,AutoDiff::NoGradient>::Fail({"the raw basis under the SALC block "+Name()+" gives no point-set pullback"});
    return itsRaw->Adjoint(pts, c, FoldUp(terms), st);
}
Outcome<CentreAdjoint<double>::Result,AutoDiff::NoGradient>
SymmetryAdapted_IBS::AdjointGGAFolded(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b, const std::vector<IrrepFoldTerm>& terms,
                                      const Structure* st) const
{
    if (!itsRaw->CanAdjointGGA())
        return Outcome<CentreAdjoint<double>::Result,AutoDiff::NoGradient>::Fail({"the raw basis under the SALC block "+Name()+" gives no GGA point-set pullback"});
    return itsRaw->AdjointGGA(pts, c, b, FoldUp(terms), st);
}

bool SymmetryAdapted_IBS::CanAdjointGGA() const {return itsRaw->CanAdjointGGA();}
Outcome<CentreAdjoint<double>::Result,AutoDiff::NoGradient>
SymmetryAdapted_IBS::AdjointGGA(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b, const hmat_t<double>& D, const Structure* st) const
{
    if (!itsRaw->CanAdjointGGA())
        return Outcome<CentreAdjoint<double>::Result,AutoDiff::NoGradient>::Fail({"the raw basis under the SALC block "+Name()+" gives no GGA point-set pullback"});
    return itsRaw->AdjointGGA(pts, c, b, FoldUp(D), st);
}
bool SymmetryAdapted_IBS::CanExpandHartree() const
{
    const auto* f=dynamic_cast<const HartreeExpansionSource<double>*>(itsRaw);   // abstract -> abstract cross-cast
    return f && f->CanExpandHartree();
}
std::shared_ptr<const HartreeExpansion<double>> SymmetryAdapted_IBS::MakeHartreeExpansion() const
{
    //! The raw basis's functions, reached from an irrep's D.
    class Folded : public virtual HartreeExpansion<double>
    {
    public:
        Folded(const SymmetryAdapted_IBS& b, std::shared_ptr<const HartreeExpansion<double>> raw) : itsBlock(b), itsRaw(std::move(raw)) {}
        size_t     size() const override {return itsRaw->size();}
        rvec_t     Expand(const hmat_t<double>& D) const override {return itsRaw->Expand(itsBlock.FoldUp(D));}
        SelfEnergy SelfRepulsion(const rvec_t& h, double tolerance) const override {return itsRaw->SelfRepulsion(h,tolerance);}
    private:
        const SymmetryAdapted_IBS& itsBlock;   //!< as MakePointCoulomb's closures: the block outlives what it vends
        std::shared_ptr<const HartreeExpansion<double>> itsRaw;
    };
    const auto* f=dynamic_cast<const HartreeExpansionSource<double>*>(itsRaw);
    if (!f || !f->CanExpandHartree())
        throw std::logic_error("SymmetryAdapted_IBS: the raw basis under the SALC block "+Name()+" gives no Hartree expansion (ask CanExpandHartree first)");
    return std::make_shared<const Folded>(*this, f->MakeHartreeExpansion());
}

bool SymmetryAdapted_IBS::CanPointCoulomb() const
{
    const auto* f=dynamic_cast<const PointCoulomb<double>*>(itsRaw);   // abstract -> abstract cross-cast
    return f && f->CanPointCoulomb();
}
PairProjection<double> SymmetryAdapted_IBS::MakePointCoulomb(const rvec3vec_t& pts) const
{
    const auto* f=dynamic_cast<const PointCoulomb<double>*>(itsRaw);
    if (!f || !f->CanPointCoulomb())
        throw std::logic_error("SymmetryAdapted_IBS: the raw basis under the SALC block "+Name()+" gives no point-charge Coulomb integrals "
                               "(ask CanPointCoulomb first)");
    auto raw=std::make_shared<const PairProjection<double>>(f->MakePointCoulomb(pts));
    PairProjection<double> out;
    out.applyRaw       =[this,raw](const hmat_t<double>& D){return raw->applyRaw(FoldUp(D));};
    out.applyRawAdjoint=[this,raw](const rvec_t& q){return Transform(raw->applyRawAdjoint(q));};
    return out;
}
bool SymmetryAdapted_IBS::CanVirialOverlap() const {return itsRaw->CanVirialOverlap();}
bool SymmetryAdapted_IBS::CanVirialKinetic() const {return itsRaw->CanVirialKinetic();}
Outcome<rmat3_t,AutoDiff::NoGradient> SymmetryAdapted_IBS::MakeOverlapVirial(const PairWeights& w, const Structure* st) const
{return itsRaw->MakeOverlapVirial(OnRaw(w, "overlap virial"), st);}
Outcome<rmat3_t,AutoDiff::NoGradient> SymmetryAdapted_IBS::MakeKineticVirial(const PairWeights& w, const Structure* st) const
{return itsRaw->MakeKineticVirial(OnRaw(w, "kinetic virial"), st);}
Outcome<rvec3vec_t,AutoDiff::NoGradient> SymmetryAdapted_IBS::MakeNuclearPullback(const PairWeights& w, const Structure* st) const
{return itsRaw->MakeNuclearPullback(OnRaw(w, "nuclear pullback"), st);}
const PairWeights& SymmetryAdapted_IBS::OnRaw(const PairWeights& w, const char* what) const
{
    if (w.NumFunctions()!=AODimension())
        throw std::logic_error("SymmetryAdapted_IBS "+Name()+"'s "+what+": pair weights on "+std::to_string(w.NumFunctions())+" functions, not on my raw "
                               "basis's "+std::to_string(AODimension())+" (a block's weights are on its parent's pairs: MakePairWeights folds them up)");
    return w;
}

bool SymmetryAdapted_IBS::CanPullbackSpeciesField(const SpeciesRadialField& f, FieldRange r) const
{
    const auto* pp=RawPP(itsRaw);
    return pp && pp->CanPullbackSpeciesField(f, r);
}
bool SymmetryAdapted_IBS::CanPullbackProjectors(const SpeciesProjectorSet& ps) const
{
    const auto* pp=RawPP(itsRaw);
    return pp && pp->CanPullbackProjectors(ps);
}
Outcome<rvec3vec_t,AutoDiff::NoGradient> SymmetryAdapted_IBS::MakeSpeciesFieldPullback(const Structure* st, const SpeciesRadialField& f, FieldRange r, const IrrepBasisSet_IDs* raster,
                                                                                const PairWeights& w) const
{
    const auto* pp=RawPP(itsRaw);
    if (!pp) return NoRaw("species-field face", "species-field pullback");
    return pp->MakeSpeciesFieldPullback(st, f, r, raster, OnRaw(w, "species-field pullback"));
}
Outcome<rvec3vec_t,AutoDiff::NoGradient> SymmetryAdapted_IBS::MakeProjectorPullback(const Structure* st, const SpeciesProjectorSet& ps, const hmat_t<double>& D) const
{
    const auto* pp=RawPP(itsRaw);
    if (!pp) return NoRaw("species-field face", "projector pullback");
    return pp->MakeProjectorPullback(st, ps, FoldUp(D));
}

bool SymmetryAdapted_IBS::CanPullbackRepulsion3C(const rFIT_CD_ABS& c) const {return itsRawDFT && itsRawDFT->CanPullbackRepulsion3C(c);}
Outcome<rvec3vec_t,AutoDiff::NoGradient> SymmetryAdapted_IBS::MakeRepulsion3CPullback(const rFIT_CD_ABS& c, const hmat_t<double>& D, const rvec_t& a,
                                                                               const Structure* st) const
{
    if (!itsRawDFT) return NoRaw("DFT face", "3-centre repulsion pullback");
    return itsRawDFT->MakeRepulsion3CPullback(c, FoldUp(D), a, st);
}

// The partner must fold its own block up (the whole-system face) into the SAME AO space; the raw basis must pull back against itself.
bool SymmetryAdapted_IBS::CanPullbackERI4(const Orbital_HF_IBS<double>* other) const
{
    const auto* ws=dynamic_cast<const WholeSystemFock_IBS<double>*>(other);
    return ws && ws->AODimension()==AODimension() && itsRawHF && itsRawHF->CanPullbackERI4(itsRawHF);
}
static Outcome<rvec3vec_t,AutoDiff::NoGradient> PairERI4(const SymmetryAdapted_IBS& self, const Orbital_HF_IBS<double>* rawHF, const rsmat_t& Dao_a,
                                                    const rsmat_t& Db, const Orbital_HF_IBS<double>* other, const Structure* st, bool exchange)
{
    const char* what = exchange ? "exchange pullback" : "Coulomb pullback";
    if (!self.CanPullbackERI4(other))
        return NoGeometryDerivativeYet<rvec3vec_t>("a symmetry-adapted (SALC) block against a partner it cannot fold into its AO space, or "
                                                   "over a raw basis with no ERI pullback", what);
    rsmat_t Dao_b(self.AODimension(), 0.0);
    RequireFace<WholeSystemFock_IBS<double>>(*other, "SymmetryAdapted_IBS", "the raw basis").AddAODensity(Dao_b, Db);   // the partner uses its OWN columns
    return exchange ? rawHF->MakeExchangePullback(Dao_a, Dao_b, rawHF, st) : rawHF->MakeDirectPullback(Dao_a, Dao_b, rawHF, st);
}
Outcome<rvec3vec_t,AutoDiff::NoGradient> SymmetryAdapted_IBS::MakeDirectPullback(const rsmat_t& Da, const rsmat_t& Db, const Orbital_HF_IBS<double>* other,
                                                                          const Structure* st) const
{return PairERI4(*this, itsRawHF, FoldUp(Da), Db, other, st, false);}
Outcome<rvec3vec_t,AutoDiff::NoGradient> SymmetryAdapted_IBS::MakeExchangePullback(const rsmat_t& Da, const rsmat_t& Db, const Orbital_HF_IBS<double>* other,
                                                                            const Structure* st) const
{return PairERI4(*this, itsRawHF, FoldUp(Da), Db, other, st, true);}

// The whole-system twin of MakeAOFock: ONE raw pullback with the assembled AO density on both sides.
Outcome<rvec3vec_t,AutoDiff::NoGradient> SymmetryAdapted_IBS::MakeAOPullback(const rsmat_t& Dao, bool exchange, const Structure* st) const
{
    const char* what = exchange ? "exchange pullback" : "Coulomb pullback";
    if (!itsRawHF || !itsRawHF->CanPullbackERI4(itsRawHF)) return NoRaw("ERI pullback", what);
    if (!st) throw std::invalid_argument("SymmetryAdapted_IBS::MakeAOPullback: a geometry pullback needs the structure");
    if (Dao.rows()!=AODimension()) throw std::logic_error("SymmetryAdapted_IBS::MakeAOPullback: the AO density is not AO-sized");
    if (blazem::max(blazem::abs(Dao))==0.0) return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Ok(rvec3vec_t(st->GetNumAtoms(), rvec3_t(0,0,0)));   // bilinear: an empty density gives zero
    return exchange ? itsRawHF->MakeExchangePullback(Dao, Dao, itsRawHF, st) : itsRawHF->MakeDirectPullback(Dao, Dao, itsRawHF, st);
}

std::string SymmetryAdapted_IBS::BasisSetID() const {return itsRaw->BasisSetID() + "[" + itsLabel + "]";}
std::string SymmetryAdapted_IBS::Name()       const {return itsRaw->Name() + "[" + itsLabel + "]";}

rvec_t SymmetryAdapted_IBS::operator()(const rvec3_t& r) const
{
    return blazem::trans(itsO) * (*itsRaw)(r);     // dGamma SALC values from nAO AO values
}

mat_t<double> SymmetryAdapted_IBS::FromRaw(const mat_t<double>& rawRows) const
{
    if (rawRows.columns()!=itsO.rows())
        throw std::logic_error("SymmetryAdapted_IBS::FromRaw: "+std::to_string(rawRows.columns())+" raw columns for a block of "
                               +std::to_string(itsO.rows())+" raw functions ("+Name()+")");
    return rawRows*itsO;   // (rows x nAO)(nAO x dGamma)
}
std::array<FoldParentRows,3> SymmetryAdapted_IBS::ParentRows(const rvec3vec_t& pts, bool gradient) const
{
    std::array<FoldParentRows,3> r;
    if (!gradient) {r[0]=FoldParentRows::Dense((*itsRaw)(pts)); return r;}
    std::array<mat_t<double>,3> g=itsRaw->Gradients(pts);
    for (size_t a=0; a<3; a++) r[a]=FoldParentRows::Dense(std::move(g[a]));
    return r;
}
std::array<mat_t<double>,3> SymmetryAdapted_IBS::Gradients(const rvec3vec_t& rs) const
{
    std::array<mat_t<double>,3> g=itsRaw->Gradients(rs);
    for (auto& ga : g) ga=FromRaw(ga);
    return g;
}

rvec3vec_t SymmetryAdapted_IBS::Gradient(const rvec3_t& r) const
{
    rvec3vec_t g = itsRaw->Gradient(r);            // nAO gradients
    size_t nAO = itsO.rows(), dG = itsO.columns();
    rvec3vec_t out(dG);
    for (size_t a=0;a<dG;a++)
    {
        rvec3_t s(0,0,0);
        for (size_t i=0;i<nAO;i++) s += itsO(i,a)*g[i];
        out[a] = s;
    }
    return out;
}

std::vector<FunctionLabel> SymmetryAdapted_IBS::MakeFunctionLabels() const
{
    const auto* rawLabels=dynamic_cast<const FunctionLabels_IBS*>(itsRaw);
    if (!rawLabels) return {};
    const std::vector<FunctionLabel> ao=rawLabels->MakeFunctionLabels();
    if (ao.size()!=itsO.rows())
        throw std::logic_error("SymmetryAdapted_IBS::MakeFunctionLabels: the raw block names "+std::to_string(ao.size())
                               +" functions but the SALC transform has "+std::to_string(itsO.rows())+" AO rows");
    std::vector<FunctionLabel> labels(itsO.columns());
    for (size_t c=0;c<itsO.columns();c++)
    {
        FunctionLabel& f=labels[c];
        bool first=true;
        for (size_t a=0;a<itsO.rows();a++)
        {
            if (std::fabs(itsO(a,c))<1e-10) continue;          // not in this SALC
            const FunctionLabel& g=ao[a];
            for (const rvec3_t& r : g.centres)
            {
                bool seen=false;
                for (const rvec3_t& q : f.centres) if (norm(q-r)<1e-8) {seen=true; break;}
                if (!seen) f.centres.push_back(r);
            }
            if (first) { f.l=g.l; f.component=g.component; f.exponents=g.exponents; f.radial=g.radial; first=false; continue; }
            if (f.l!=g.l)                 f.l=-1;
            if (f.component!=g.component) f.component="";
            if (f.exponents!=g.exponents) f.exponents.clear();
            if (f.radial!=g.radial)       f.radial="";
        }
    }
    return labels;
}

}
