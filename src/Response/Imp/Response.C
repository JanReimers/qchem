// File: Response/Imp/Response.C  Walk a converged Bloch wave function into the response vocabulary.
module qchem.Response;
import std.compat;
import qchem.NanMax;   // NanMax / NanMin: a max or min that keeps a NaN (D-NAN-SWALLOW-PROD)
import qchem.Orbitals;                   // TOrbitals / TOrbital (the per-block orbital sets)
import qchem.BasisSet.Orbital_DFT_IBS;   // the block basis the projector amplitudes are asked on
import qchem.Mesh.Quadrature;            // MatrixOverlap: <chi_a| r_i |chi_b> on a mesh (the dipole probe)
import qchem.ScalarFunction;
import qchem.BasisSet.OrbitalImageSource;          // M_g(k): an op on a Bloch orbital block (KAxisPlan P4)
import qchem.Symmetry.Lattice_3D.BlochOperationRep; // ImageOfK
import qchem.Blaze;
import qchem.Blocked_CD;                 // tBlocked_CD: MakeRotatedDensity's whole density

namespace qchem::Response
{

namespace {

// Every block is visited in the wave function's own QN order, by both adapters -- so block b of the
// Reference and block b of the probe are the same (k, σ).  A block's orbitals are either scalar (a real
// TRIM block inside a complex run is TOrbitals<double>); the visitor hands each branch its native type.
template <class T, class Visit> void ForEachBlock(const WaveFunction::tWaveFunction<T>& wf, Visit&& visit)
{
    for (const auto& [ir, blockOrbitals] : wf.OrbitalBlocks())
    {
        const Orbitals::Orbitals* os=&blockOrbitals;
        if (const auto* c=dynamic_cast<const Orbitals::TOrbitals<dcmplx>*>(os)) visit(ir, *c);
        else if (const auto* r=dynamic_cast<const Orbitals::TOrbitals<double>*>(os)) visit(ir, *r);
        else throw std::logic_error("Response: an orbital block of unknown scalar");
    }
}

template <class U> mat_t<U> Coefficients(const Orbitals::TOrbitals<U>& os, size_t nbasis)
{
    const size_t norb=os.GetNumOrbitals();
    mat_t<U> C(nbasis, norb);
    size_t i=0;
    for (const auto* o : os.template Iterate<Orbitals::TOrbital<U>>())
    {
        const vec_t<U>& c=o->GetCoeff();
        for (size_t a=0;a<c.size();a++) C(a,i)=c[a];
        i++;
    }
    return C;
}

cmat_t ToComplex(const mat_t<double>& m) {cmat_t c(m.rows(),m.columns()); for (size_t i=0;i<m.rows();i++) for (size_t j=0;j<m.columns();j++) c(i,j)=m(i,j); return c;}
cmat_t ToComplex(const mat_t<dcmplx>& m) {return m;}

//! One Cartesian coordinate \f$r_i\f$ as a scalar field: the dipole operator's multiplicative kernel.
class Coordinate : public DifferentiableFunction<double>
{
public:
    explicit Coordinate(int i) : itsI(i) {}
    virtual double  operator()(const rvec3_t& r) const override {return itsI==0 ? r.x : itsI==1 ? r.y : r.z;}
    virtual rvec3_t Gradient  (const rvec3_t&  ) const override {return rvec3_t(itsI==0, itsI==1, itsI==2);}
private:
    int itsI;
};

} // namespace

namespace {
//! Every block's values with the wave function's STORED energies, reservoirs assigned.
template <class T> std::vector<ReferenceBlock> StoredBlocks(const WaveFunction::tWaveFunction<T>& wf, Reservoirs res)
{
    std::vector<ReferenceBlock> blocks;
    ForEachBlock(wf, [&]<class U>(const Irrep& ir, const Orbitals::TOrbitals<U>& os)
    {
        ReferenceBlock b;
        b.irrep=ir;
        b.w=ir.sym->GetWeight();
        const size_t n=os.GetNumOrbitals();
        b.e.resize(n); b.f.resize(n);
        b.mu=os.GetChemicalPotential();   // the last smeared fill's μ (absent for an integer fill): MP / cold smearing's f' needs it
        size_t i=0;
        for (const auto* o : os.Iterate())
        {
            const double g=o->GetDegeneracy();
            if (i==0) b.g=g;
            else if (g!=b.g) throw std::logic_error("Response::MakeReference: orbitals of one block with different capacities");
            b.e[i]=o->GetEigenEnergy();
            b.f[i]=o->GetOccupation()/g;
            i++;
        }
        blocks.push_back(std::move(b));
    });
    // The reservoir: one id per chemical potential, keyed on the block's k-point and spin unless the run
    // shares μ across them.
    {
        std::vector<std::string> keys;
        size_t b=0;
        for (const Irrep& ir : wf.OrbitalBlocks() | std::views::transform(&WaveFunction::OrbitalBlock::irrep))
        {
            std::ostringstream key;
            if (!res.acrossK)    key << ir.sym->SequenceIndex() << ":";
            if (!res.acrossSpin) key << int(ir.ms);
            size_t id=0;
            while (id<keys.size() && keys[id]!=key.str()) id++;
            if (id==keys.size()) keys.push_back(key.str());
            blocks[b++].reservoir=int(id);
        }
    }
    return blocks;
}
} // namespace

template <class T> Reference MakeReference(const WaveFunction::tWaveFunction<T>& wf, const OccupationConfig& occ,
                                           Reservoirs res, std::optional<double> eigenNoise, FoldedBlocks folded)
{
    return Reference(StoredBlocks(wf, res), MakeOccupancyRule(occ), eigenNoise, folded);
}

template <class T> Reference MakeReference(const WaveFunction::tWaveFunction<T>& wf, const OccupationConfig& occ, Reservoirs res,
                                           const CanonicalOrbitals<T>& own, FoldedBlocks folded)
{
    std::vector<ReferenceBlock> blocks=StoredBlocks(wf, res);
    if (own.blocks.size()!=blocks.size()) throw std::invalid_argument("Response::MakeReference: canonical orbitals of another wave function (block count)");
    for (auto&& [b, c] : std::views::zip(blocks, own.blocks))
    {
        if (b.irrep.Label()!=c.irrep.Label() || b.e.size()!=c.e.size())
            throw std::invalid_argument("Response::MakeReference: canonical orbitals of another wave function (block "+b.irrep.Label()+")");
        b.e=c.e;
    }
    return Reference(std::move(blocks), MakeOccupancyRule(occ), std::nullopt, folded);
}
template Reference MakeReference<double>(const WaveFunction::tWaveFunction<double>&, const OccupationConfig&, Reservoirs, const CanonicalOrbitals<double>&, FoldedBlocks);
template Reference MakeReference<dcmplx>(const WaveFunction::tWaveFunction<dcmplx>&, const OccupationConfig&, Reservoirs, const CanonicalOrbitals<dcmplx>&, FoldedBlocks);

template <class T> CanonicalOrbitals<T> MakeCanonicalOrbitals(const WaveFunction::tWaveFunction<T>& wf, Hamiltonian::tHamiltonian<T>& H,
                                                              const BasisSet::tBasisSet<T>* wholeBasis, const ChargeDensity::ρ* D)
{
    //! Fractional occupations this close are equal (roundoff of one fill): their orbitals may mix.  \c Reference::OrbitalRotations' own bound.
    constexpr double kSameOccupation=1e-12;
    H.RefreshForDensity(wholeBasis, D);   // the contract: refresh before any block query
    CanonicalOrbitals<T> out;
    double fd2=0.0;
    ForEachBlock(wf, [&]<class V>(const Irrep& ir, const Orbitals::TOrbitals<V>& os)
    {
        if constexpr (!std::is_same_v<V,T>)
            throw std::logic_error("Response::MakeCanonicalOrbitals: block "+ir.Label()+" has another scalar than the run (a REAL TRIM block inside a complex run)");
        else
        {
            const auto* bs=dynamic_cast<const ChargeDensity::tobs_t<T>*>(os.GetBasisSet());
            if (!bs) throw std::logic_error("Response::MakeCanonicalOrbitals: an orbital block that is not an Orbital_1E_IBS");
            const size_t m=os.GetNumOrbitals();
            const mat_t<T> C=Coefficients(os, bs->GetNumFunctions());
            const mat_t<T> F=blazem::ctrans(C)*mat_t<T>(H.MakeMatrix(bs, ir.ms, D, wholeBasis))*C;
            rvec_t n(m), f(m);
            size_t p=0;
            for (const auto* o : os.Iterate()) {n[p]=o->GetOccupation(); f[p]=n[p]/o->GetDegeneracy(); p++;}
            double block2=0.0;
            for (size_t i=0;i<m;i++) for (size_t j=0;j<m;j++) {const double c=(n[i]-n[j])*std::abs(F(i,j)); block2+=c*c;}
            fd2+=ir.sym->GetWeight()*block2;
            typename CanonicalOrbitals<T>::Block b{ir, rvec_t(m), mat_t<T>(m, m, T(0.0))};
            std::vector<bool> done(m, false);
            for (size_t i=0;i<m;i++)
            {
                if (done[i]) continue;
                std::vector<size_t> set;   // the orbitals that share orbital i's occupation, in stored order
                for (size_t j=i;j<m;j++) if (!done[j] && std::abs(f[j]-f[i])<=kSameOccupation) {set.push_back(j); done[j]=true;}
                hmat_t<T> Fs(set.size());
                for (size_t r=0;r<set.size();r++) for (size_t c=r;c<set.size();c++)
                    Fs(r,c)= r==c ? T(std::real(F(set[r],set[r]))) : T(0.5*(F(set[r],set[c])+blazem::conj(F(set[c],set[r]))));
                rvec_t e; mat_t<T> Us;
                blazem::eigen(Fs, e, Us);   // ascending
                for (size_t c=0;c<set.size();c++)
                {
                    b.e[set[c]]=e[c];
                    for (size_t r=0;r<set.size();r++) b.U(set[r],set[c])=Us(r,c);
                }
            }
            out.blocks.push_back(std::move(b));
        }
    });
    out.fdAllBlocks=std::sqrt(fd2);
    return out;
}
template CanonicalOrbitals<double> MakeCanonicalOrbitals<double>(const WaveFunction::tWaveFunction<double>&, Hamiltonian::tHamiltonian<double>&, const BasisSet::tBasisSet<double>*, const ChargeDensity::ρ*);
template CanonicalOrbitals<dcmplx> MakeCanonicalOrbitals<dcmplx>(const WaveFunction::tWaveFunction<dcmplx>&, Hamiltonian::tHamiltonian<dcmplx>&, const BasisSet::tBasisSet<dcmplx>*, const ChargeDensity::ρ*);

vec_t<double> ToStoredOrbitals(const Reference& ref, const CanonicalOrbitals<double>& own, const vec_t<double>& y)
{
    const std::vector<OrbitalRotation> rot=ref.OrbitalRotations();
    if (y.size()!=rot.size() || own.blocks.size()!=ref.NumBlocks())
        throw std::invalid_argument("Response::ToStoredOrbitals: the vector or the canonical orbitals are not this reference's");
    // A pair's weight depends on its occupations alone and U mixes equal occupations only, so sqrt(w) commutes with the rotation: y turns as X does.
    std::vector<rmat_t> X;
    for (size_t b=0;b<ref.NumBlocks();b++) X.emplace_back(ref.NumOrbitals(b), ref.NumOrbitals(b), 0.0);
    for (auto&& [r, yk] : std::views::zip(rot, y)) X[r.block](r.a, r.i)=yk;
    for (auto&& [x, c] : std::views::zip(X, own.blocks)) x=rmat_t(c.U*x*blazem::trans(c.U));
    vec_t<double> out(y.size());
    for (size_t k=0;k<rot.size();k++) out[k]=X[rot[k].block](rot[k].a, rot[k].i);
    return out;
}
template Reference MakeReference<double>(const WaveFunction::tWaveFunction<double>&, const OccupationConfig&, Reservoirs, std::optional<double>, FoldedBlocks);
template Reference MakeReference<dcmplx>(const WaveFunction::tWaveFunction<dcmplx>&, const OccupationConfig&, Reservoirs, std::optional<double>, FoldedBlocks);

OrbitalImages MakeOrbitalImages(const Reference& ref, const WaveFunction::cWaveFunction& wf, const SpatialBlockedMatrix& S,
                                const std::vector<Symmetry::SymOp>& ops, double tol)
{
    struct Block { rvec3_t k; Spin s; const ChargeDensity::tobs_t<dcmplx>* bs; const BasisSet::OrbitalImageSource* img;
                   cmat_t C, S; rvec_t e, f; };
    std::vector<Block> blocks;
    ForEachBlock(wf, [&]<class U>(const Irrep& ir, const Orbitals::TOrbitals<U>& os)
    {
        if constexpr (!std::is_same_v<U,dcmplx>)
            throw std::logic_error("Response::MakeOrbitalImages: a REAL TRIM block -- plan the response at setup (RunOptions::Solid::responseQMeshes)");
        else
        {
            const auto* bs=dynamic_cast<const ChargeDensity::tobs_t<dcmplx>*>(os.GetBasisSet());
            const auto* img=dynamic_cast<const BasisSet::OrbitalImageSource*>(os.GetBasisSet());   // abstract -> abstract
            if (!bs || !img) throw std::logic_error("Response::MakeOrbitalImages: a block basis that cannot image its orbitals");
            Block b{Symmetry::Lattice_3D::Getk(ir.sym), ir.ms, bs, img, Coefficients(os, bs->GetNumFunctions()),
                    cmat_t(S.Of<dcmplx>()[SpatialIrrep(bs->GetSymt())].Ref()), rvec_t(os.GetNumOrbitals()), rvec_t(os.GetNumOrbitals())};
            size_t i=0;
            for (const auto* o : os.Iterate()) {b.e[i]=o->GetEigenEnergy(); b.f[i]=o->GetOccupation()/o->GetDegeneracy(); i++;}
            blocks.push_back(std::move(b));
        }
    });
    if (blocks.size()!=ref.NumBlocks()) throw std::invalid_argument("Response::MakeOrbitalImages: wf is not ref's wave function");
    auto same=[](const rvec3_t& a, const rvec3_t& b)
    {
        const rvec3_t d=a-b;
        return std::abs(d.x-std::round(d.x))<1e-9 && std::abs(d.y-std::round(d.y))<1e-9 && std::abs(d.z-std::round(d.z))<1e-9;
    };
    OrbitalImages out;
    out.tol=tol;
    out.tried=ops.size();
    const double inf=std::numeric_limits<double>::infinity();
    for (const auto& g : ops)
    {
        OrbitalOp image{g, {}, {}};
        OrbitalImages::Rejection worst{g, 0.0, "", 0};
        auto note=[&](double r, const char* test, size_t b) {if (!std::isnan(worst.resid) && !(r<=worst.resid)) worst={g, r, test, b};};   // a NaN residual sticks and rejects the op
        for (size_t b=0;b<blocks.size() && worst.resid<inf;b++)   // every block: a rejection names its WORST test
        {
            const Block& src=blocks[b];
            // ⚠ COLLINEAR: a σ op only relabels the up/down blocks (the spatial U below serves both).  Non-collinear order needs the
            // SU(2) rep on a spinor block here (doc/KAxisPlan.md P4).
            Spin s=src.s;
            if (g.sigma==Symmetry::SpinAction::Flip && s!=Spin::None) s = s==Spin::Up ? Spin::Down : Spin::Up;
            const rvec3_t kp=Symmetry::Lattice_3D::ImageOfK(g, src.k);
            size_t t=blocks.size();
            for (size_t c=0;c<blocks.size();c++) if (blocks[c].s==s && same(blocks[c].k, kp)) {t=c; break;}
            if (t==blocks.size()) {note(inf, "image k not stored", b); break;}   // the mesh does not have this op
            const Block& dst=blocks[t];
            cmat_t M;
            try { M=src.img->OrbitalImage(g); }
            catch (const std::runtime_error&) { note(inf, "basis cannot image", b); break; }   // not a symmetry of the basis
            const cmat_t U=blazem::ctrans(dst.C)*dst.S*M*src.C;
            const cmat_t UU=blazem::ctrans(U)*U;
            for (size_t i=0;i<U.rows();i++)
                for (size_t j=0;j<U.columns();j++)
                {
                    const double u=std::abs(U(i,j));
                    note(u*std::fabs(dst.e[i]-src.e[j]), "eigenvalue", b);
                    note(u*std::fabs(dst.f[i]-src.f[j]), "occupation", b);
                    note(std::abs(UU(i,j)-(i==j ? 1.0 : 0.0)), "unitarity", b);
                }
            image.target.push_back(t);
            image.U.push_back(U);
        }
        if (worst.resid<=tol) {out.ops.push_back(std::move(image)); out.worstKept=std::max(out.worstKept, worst.resid);}
        else out.rejected.push_back(worst);
    }
    return out;
}

double EigenpairResidual(const WaveFunction::cWaveFunction& wf, Hamiltonian::cHamiltonian& H,
                         const BasisSet::tBasisSet<dcmplx>* wholeBasis)
{
    const auto D=wf.MakeChargeDensity();
    H.RefreshForDensity(wholeBasis, D.get());   // the contract: refresh before any GetMatrix (KAxisPlan P2)
    double worst=0.0;
    ForEachBlock(wf, [&]<class U>(const Irrep& ir, const Orbitals::TOrbitals<U>& os)
    {
        if constexpr (std::is_same_v<U,dcmplx>)
        {
            const auto* bs=dynamic_cast<const ChargeDensity::tobs_t<dcmplx>*>(os.GetBasisSet());
            if (!bs) throw std::logic_error("Response::EigenpairResidual: an orbital block that is not an Orbital_1E_IBS");
            const cmat_t C=Coefficients(os, bs->GetNumFunctions());
            const cmat_t CFC=blazem::ctrans(C)*cmat_t(H.MakeMatrix(bs, ir.ms, D.get(), wholeBasis))*C;
            size_t i=0;
            for (const auto* o : os.Iterate())
            {
                for (size_t j=0;j<CFC.columns();j++)
                    worst=qchem::NanMax(worst, std::abs(CFC(i,j)-(i==j ? dcmplx(o->GetEigenEnergy()) : dcmplx(0.0))));
                i++;
            }
        }
    });
    return worst;
}

namespace
{
//! Every block's frame on the wave function's STORED orbitals.
template <class T> std::vector<FrameBlock<T>> StoredFrame(const WaveFunction::tWaveFunction<T>& wf, const SpatialBlockedMatrix& S)
{
    std::vector<FrameBlock<T>> blocks;
    ForEachBlock(wf, [&]<class U>(const Irrep& ir, const Orbitals::TOrbitals<U>& os)
    {
        if constexpr (!std::is_same_v<U,T>)
            throw std::logic_error("Response::MakeOrbitalFrame: a REAL TRIM block inside a complex run -- the response "
                                   "faces serve complex blocks only (the real-block sibling is not built): plan the response "
                                   "at setup (RunOptions::Solid::responseQMeshes)");
        else
        {
            const auto* bs=dynamic_cast<const ChargeDensity::tobs_t<T>*>(os.GetBasisSet());
            if (!bs) throw std::logic_error("Response::MakeOrbitalFrame: an orbital block that is not an Orbital_1E_IBS");
            blocks.push_back({ir, bs, Coefficients(os, bs->GetNumFunctions()), S.template Of<T>()[SpatialIrrep(bs->GetSymt())]});
        }
    });
    return blocks;
}
} // namespace

template <class T> OrbitalFrame<T> MakeOrbitalFrame(const Reference& ref, const WaveFunction::tWaveFunction<T>& wf, const SpatialBlockedMatrix& S)
{
    return OrbitalFrame<T>(ref, StoredFrame(wf, S));
}
template <class T> OrbitalFrame<T> MakeOrbitalFrame(const Reference& ref, const WaveFunction::tWaveFunction<T>& wf, const SpatialBlockedMatrix& S,
                                                    const CanonicalOrbitals<T>& own)
{
    std::vector<FrameBlock<T>> blocks=StoredFrame(wf, S);
    if (own.blocks.size()!=blocks.size()) throw std::invalid_argument("Response::MakeOrbitalFrame: canonical orbitals of another wave function (block count)");
    for (auto&& [b, c] : std::views::zip(blocks, own.blocks)) b.C=mat_t<T>(b.C*c.U);
    return OrbitalFrame<T>(ref, std::move(blocks));
}
template OrbitalFrame<double> MakeOrbitalFrame<double>(const Reference&, const WaveFunction::tWaveFunction<double>&, const SpatialBlockedMatrix&, const CanonicalOrbitals<double>&);
template OrbitalFrame<dcmplx> MakeOrbitalFrame<dcmplx>(const Reference&, const WaveFunction::tWaveFunction<dcmplx>&, const SpatialBlockedMatrix&, const CanonicalOrbitals<dcmplx>&);

namespace
{
//! exp(X) for a real antisymmetric X by scaling and squaring: the series on X / 2^s (norm <= 1/2, terms below 1e-17 within ~20), squared
//! s times.  Exact to roundoff for the rotations a line search tries (|t X| of order 1).
rmat_t ExpAntisymmetric(const rmat_t& X)
{
    const size_t m=X.rows();
    double norm=0.0; for (size_t i=0;i<m;i++) for (size_t j=0;j<m;j++) norm=std::max(norm, std::abs(X(i,j)));
    norm*=double(m);   // >= the 2-norm
    int s=0; while (norm>0.5) { norm*=0.5; s++; }
    const rmat_t A=X*std::ldexp(1.0, -s);
    rmat_t U(m, m, 0.0), term(m, m, 0.0);
    for (size_t i=0;i<m;i++) {U(i,i)=1.0; term(i,i)=1.0;}
    for (int k=1; k<40; ++k)
    {
        term=term*A/double(k);
        U+=term;
        double tn=0.0; for (size_t i=0;i<m;i++) for (size_t j=0;j<m;j++) tn=std::max(tn, std::abs(term(i,j)));
        if (!(tn>1e-18)) break;   // NaN-safe: a NaN term ends the series, and the NaN stays in U
    }
    for (int k=0;k<s;k++) U=U*U;
    return U;
}
} // namespace

std::unique_ptr<ChargeDensity::rDM_CD> MakeRotatedDensity(const Reference& ref, const WaveFunction::tWaveFunction<double>& wf,
                                                          const SpatialBlockedMatrix& S, const ChargeDensity::DensityMaker& maker,
                                                          const vec_t<double>& y, double t)
{
    const std::vector<OrbitalRotation> rot=ref.OrbitalRotations();
    if (y.size()!=rot.size()) throw std::invalid_argument("Response::MakeRotatedDensity: y has "+std::to_string(y.size())+" components for "+std::to_string(rot.size())+" rotations");
    auto cd=std::make_unique<ChargeDensity::tBlocked_CD<double>>();
    size_t b=0;
    ForEachBlock(wf, [&]<class U>(const Irrep& ir, const Orbitals::TOrbitals<U>& os)
    {
        if constexpr (!std::is_same_v<U,double>)
            throw std::logic_error("Response::MakeRotatedDensity: a complex orbital block (the real rotation serves real blocks; M6 builds the complex one)");
        else
        {
            const auto* bs=dynamic_cast<const ChargeDensity::tobs_t<double>*>(os.GetBasisSet());   // abstract -> abstract
            if (!bs) throw std::logic_error("Response::MakeRotatedDensity: an orbital block that is not an Orbital_1E_IBS");
            const size_t n=bs->GetNumFunctions(), m=os.GetNumOrbitals();
            const rmat_t C=Coefficients(os, n);
            rvec_t occ(m); size_t p=0;
            for (const auto* o : os.Iterate()) occ[p++]=o->GetOccupation();
            rmat_t X(m, m, 0.0);
            for (size_t k=0;k<rot.size();k++)
                if (rot[k].block==b) { const double kappa=t*y[k]/std::sqrt(rot[k].weight); X(rot[k].a, rot[k].i)+=kappa; X(rot[k].i, rot[k].a)-=kappa; }
            const rmat_t CU=C*ExpAntisymmetric(X);
            hmat_t<double> D(n);
            for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
            {
                double d=0.0;
                for (size_t q=0;q<m;q++) if (occ[q]!=0.0) d+=occ[q]*CU(i,q)*CU(j,q);
                D(i,j)=d;
            }
            cd->Insert(maker.Make<double>(std::move(D), bs, S.template Of<double>()[SpatialIrrep(bs->GetSymt())], ir), ir);
        }
        b++;
    });
    return cd;
}

template OrbitalFrame<double> MakeOrbitalFrame<double>(const Reference&, const WaveFunction::tWaveFunction<double>&, const SpatialBlockedMatrix&);
template OrbitalFrame<dcmplx> MakeOrbitalFrame<dcmplx>(const Reference&, const WaveFunction::tWaveFunction<dcmplx>&, const SpatialBlockedMatrix&);

template <class T> OperatorProbe MakeDipoleProbe(const Reference& ref, const OrbitalFrame<T>& frame,
                                                 const WaveFunction::tWaveFunction<T>& wf, const qcMesh::Mesh& mesh)
{
    // ⚠ ONE SPATIAL BLOCK ONLY.  A dipole component that is not totally symmetric (x is B1 in C2v) couples
    // DIFFERENT irreps; under the Invariant rule its within-block matrix elements vanish by symmetry, so a
    // symmetry-adapted molecule would get a SILENTLY zero alpha_xx.  Refused until the point-group product
    // SelectionRule (and bra != ket frame pairs) exist -- doc/LinearResponsePlan.md §5c.
    for (size_t b=1;b<ref.NumBlocks();b++)
        if (ref.BlockIrrep(b).sym->SequenceIndex()!=ref.BlockIrrep(0).sym->SequenceIndex())
            throw std::logic_error("Response::MakeDipoleProbe: the reference has more than one spatial symmetry block "
                                   "(a symmetry-adapted molecule, or a k-mesh).  A dipole couples DIFFERENT irreps, which "
                                   "needs the point-group product selection rule -- run the molecule without symmetry");
    auto rule=std::make_shared<Symmetry::Invariant>();
    std::vector<Hamiltonian::AO_TransitionFock<T>> ao(3, Hamiltonian::AO_TransitionFock<T>(rule));
    ForEachBlock(wf, [&]<class U>(const Irrep& ir, const Orbitals::TOrbitals<U>& os)
    {
        if constexpr (std::is_same_v<U,T>)
        {
            const auto* bs=dynamic_cast<const ChargeDensity::tobs_t<T>*>(os.GetBasisSet());
            if (!bs) throw std::logic_error("Response::MakeDipoleProbe: an orbital block that is not an Orbital_1E_IBS");
            for (int i=0;i<3;i++) ao[i].Add(ir, ir, mat_t<T>(qcMesh::MatrixOverlap<T>(mesh, *bs, Coordinate(i))));
        }
        else throw std::logic_error("Response::MakeDipoleProbe: a block whose scalar is not the run's");
    });
    std::vector<BlockPairs> ops;
    for (int i=0;i<3;i++) ops.push_back(frame.ToMO(ao[i], *rule));
    return OperatorProbe(ref, std::move(ops), {"x","y","z"}, rule);
}
template OperatorProbe MakeDipoleProbe<double>(const Reference&, const OrbitalFrame<double>&, const WaveFunction::tWaveFunction<double>&, const qcMesh::Mesh&);
template OperatorProbe MakeDipoleProbe<dcmplx>(const Reference&, const OrbitalFrame<dcmplx>&, const WaveFunction::tWaveFunction<dcmplx>&, const qcMesh::Mesh&);

AmplitudeProbe MakeHubbardProbe(const Reference& ref, const WaveFunction::cWaveFunction& wf,
                                const Hamiltonian::HubbardChannels& hub)
{
    return std::move(MakeHubbardProbe(ref, wf, hub, HubbardResolution::Manifold).probe);
}

namespace {
//! An orthonormal basis of the range of the orthogonal projector \a P (its eigenvectors at eigenvalue 1).
rmat_t RangeBasis(const rmat_t& P)
{
    const size_t m=P.rows();
    rsmat_t S(m);
    for (size_t a=0;a<m;a++) for (size_t b=a;b<m;b++) S(a,b)=0.5*(P(a,b)+P(b,a));
    rvec_t lam; rmat_t v; blazem::eigen(S, lam, v);
    std::vector<size_t> keep;
    for (size_t i=0;i<m;i++)
    {
        if (std::abs(lam[i]-1.0)<1e-6) keep.push_back(i);
        else if (std::abs(lam[i])>1e-6) throw std::logic_error("Response::MakeHubbardProbe: a slot projector that is not a projector");
    }
    rmat_t Y(m, keep.size());
    for (size_t c=0;c<keep.size();c++) for (size_t a=0;a<m;a++) Y(a,c)=v(a,keep[c]);
    return Y;
}
//! "z2:1.00 x2-y2:1.00": how much of each named projector function lies in the channel spanned by \a X's columns
//! (\f$\sum_c X_{ac}^2\f$), names repeated across a multi-LMultiplet manifold averaged; weights below 0.005 left out.
//! A ONE-dimensional channel over distinct names prints its SIGNED coefficients instead ("x:+0.71 y:-0.71"), the
//! largest made positive (an eigenvector's overall sign is arbitrary): weights alone cannot tell (x+y)/sqrt2 from
//! (x-y)/sqrt2 -- on rutile O that is the sigma bond vs the plane normal (beta-MnO2's "O pz", 2026-10-22).
std::string Composition(const rmat_t& X, const std::vector<std::string>& names)
{
    if (names.size()!=X.rows()) return "";
    const bool distinct=[&]{ for (size_t a=0;a<names.size();a++) for (size_t b=a+1;b<names.size();b++) if (names[a]==names[b]) return false; return true; }();
    if (X.columns()==1 && distinct)
    {
        size_t big=0; for (size_t a=1;a<X.rows();a++) if (std::abs(X(a,0))>std::abs(X(big,0))) big=a;
        const double s = X(big,0)<0.0 ? -1.0 : 1.0;
        std::ostringstream os; os<<std::fixed<<std::setprecision(2)<<std::showpos;
        for (size_t a=0;a<X.rows();a++) if (X(a,0)*X(a,0)>=0.005) os<<(os.tellp()>0 ? " " : "")<<names[a]<<":"<<s*X(a,0);
        return os.str();
    }
    std::vector<std::string> order; std::vector<double> sum, count;
    for (size_t a=0;a<X.rows();a++)
    {
        double w=0.0; for (size_t c=0;c<X.columns();c++) w+=X(a,c)*X(a,c);
        size_t k=0; while (k<order.size() && order[k]!=names[a]) k++;
        if (k==order.size()) { order.push_back(names[a]); sum.push_back(0.0); count.push_back(0.0); }
        sum[k]+=w; count[k]+=1.0;
    }
    std::ostringstream os; os<<std::fixed<<std::setprecision(2);
    for (size_t k=0;k<order.size();k++) if (sum[k]/count[k]>=0.005) os<<(os.tellp()>0 ? " " : "")<<order[k]<<":"<<sum[k]/count[k];
    return os.str();
}
} // namespace

HubbardProbe MakeHubbardProbe(const Reference& ref, const WaveFunction::cWaveFunction& wf,
                              const Hamiltonian::HubbardChannels& hub, HubbardResolution res)
{
    // Per block, per MANIFOLD: the amplitudes, and (for the eigen resolution) the block's weight and occupations.
    std::vector<std::vector<cmat_t>> ell;
    std::vector<double> weight;
    std::vector<rvec_t> occ;
    ForEachBlock(wf, [&]<class U>(const Irrep& ir, const Orbitals::TOrbitals<U>& os)
    {
        const Irrep& mine=ref.BlockIrrep(ell.size());
        if (ir<mine || mine<ir)   // Irrep is ordered, not equality-comparable
            throw std::logic_error("Response::MakeHubbardProbe: the wave function's blocks are not the reference's");
        const auto* blk=dynamic_cast<const BasisSet::Orbital_DFT_IBS<U,dcmplx>*>(os.GetBasisSet());
        if (!blk) throw std::logic_error("Response::MakeHubbardProbe: an orbital block that is not an Orbital_DFT_IBS");
        std::vector<cmat_t> perManifold;
        for (const auto& l : hub.ProjectorAmplitudes(*blk, Coefficients(os, blk->GetNumFunctions())))
            perManifold.push_back(ToComplex(l));
        ell.push_back(std::move(perManifold));
        weight.push_back(ir.sym->GetWeight());
        rvec_t f(os.GetNumOrbitals()); size_t i=0;
        for (const auto* o : os.template Iterate<Orbitals::TOrbital<U>>()) f[i++]=o->GetOccupation();
        occ.push_back(std::move(f));
    });
    const auto ch=hub.Channels();
    // The channels: per manifold, the columns X (m_M x k, orthonormal) of each channel's subspace of its projector functions.
    std::vector<rmat_t> X; std::vector<size_t> man; std::vector<std::string> labels, comp;
    for (size_t M=0;M<ch.size();M++)
    {
        const size_t m=ell.empty() ? 0 : ell[0][M].rows();
        std::ostringstream base; base<<"site"<<ch[M].site<<" l="<<ch[M].l;
        const Hamiltonian::HubbardSlots hs = res==HubbardResolution::Manifold ? Hamiltonian::HubbardSlots{} : hub.SlotProjectors(M);
        if (hs.slots.empty())                                    // one channel: the manifold itself
        {
            rmat_t I(m,m,0.0); for (size_t a=0;a<m;a++) I(a,a)=1.0;
            X.push_back(I); man.push_back(M); labels.push_back(base.str()); comp.push_back("");
            continue;
        }
        rmat_t n(m,m,0.0);                                       // the spin-summed, k-summed occupation matrix (eigen only)
        if (res==HubbardResolution::Eigen)
        {
            cmat_t nc(m,m,dcmplx(0.0));
            for (size_t b=0;b<ell.size();b++)
                for (size_t i=0;i<occ[b].size();i++)
                {
                    if (occ[b][i]==0.0) continue;
                    const double f=weight[b]*occ[b][i];
                    for (size_t a=0;a<m;a++) for (size_t c=0;c<m;c++) nc(a,c)+=dcmplx(f)*ell[b][M](a,i)*std::conj(dcmplx(ell[b][M](c,i)));
                }
            for (size_t a=0;a<m;a++) for (size_t c=0;c<m;c++) n(a,c)=nc(a,c).real();
        }
        for (const auto& slot : hs.slots)
        {
            const rmat_t Y=RangeBasis(slot.P);
            if (res==HubbardResolution::Slot)
            {
                X.push_back(Y); man.push_back(M); labels.push_back(base.str()+" "+slot.label); comp.push_back(Composition(Y, hs.components));
                continue;
            }
            // Eigen: diagonalise n inside the slot, then group the eigenvalues in runs of the irrep's dimension (the partners of
            // one copy are degenerate by symmetry; the copies are not).  Ascending order, so a run is a degenerate set.
            const size_t d=Y.columns(), k=slot.irrepDim;
            if (k==0 || d%k) throw std::logic_error("Response::MakeHubbardProbe: a slot whose dimension is not a multiple of its irrep's");
            const rmat_t ns=blazem::trans(Y)*n*Y;
            rsmat_t S(d); for (size_t a=0;a<d;a++) for (size_t c=a;c<d;c++) S(a,c)=0.5*(ns(a,c)+ns(c,a));
            rvec_t lam; rmat_t Z; blazem::eigen(S, lam, Z);
            for (size_t g=0;g<d/k;g++)
            {
                rmat_t Zg(d,k);
                for (size_t c=0;c<k;c++) for (size_t a=0;a<d;a++) Zg(a,c)=Z(a,g*k+c);
                const rmat_t Xg=Y*Zg;
                double mean=0.0; for (size_t c=0;c<k;c++) mean+=lam[g*k+c]/double(k);
                std::ostringstream lab; lab<<base.str()<<" "<<slot.label<<"."<<g<<" n="<<std::fixed<<std::setprecision(3)<<mean;
                X.push_back(Xg); man.push_back(M); labels.push_back(lab.str()); comp.push_back(Composition(Xg, hs.components));
            }
        }
    }
    // Amplitudes per block per channel: X_c^T ell_M.
    std::vector<std::vector<cmat_t>> amp(ell.size());
    for (size_t b=0;b<ell.size();b++)
        for (size_t c=0;c<X.size();c++)
        {
            cmat_t Xc(X[c].rows(), X[c].columns());
            for (size_t a=0;a<X[c].rows();a++) for (size_t j=0;j<X[c].columns();j++) Xc(a,j)=X[c](a,j);
            amp[b].push_back(cmat_t(blazem::trans(Xc)*ell[b][man[c]]));
        }
    return HubbardProbe{AmplitudeProbe(ref, std::move(amp), labels), std::move(man), std::move(comp)};
}

void FeedOccupiedOrbitals(Hamiltonian::ACBN0Estimator& est, const WaveFunction::cWaveFunction& wf)
{
    ForEachBlock(wf, [&]<class U>(const Irrep& ir, const Orbitals::TOrbitals<U>& os)
    {
        const auto* blk=dynamic_cast<const BasisSet::Orbital_DFT_IBS<U,dcmplx>*>(os.GetBasisSet());
        if (!blk) throw std::logic_error("Response::FeedOccupiedOrbitals: an orbital block that is not an Orbital_DFT_IBS");
        std::vector<const Orbitals::TOrbital<U>*> occ;
        for (const auto* o : os.template Iterate<Orbitals::TOrbital<U>>()) if (o->GetOccupation()!=0.0) occ.push_back(o);   // negative (Methfessel-Paxton) included: they are in D
        mat_t<U> C(blk->GetNumFunctions(), occ.size());
        rvec_t f(occ.size());
        for (size_t i=0;i<occ.size();i++)
        {
            const vec_t<U>& c=occ[i]->GetCoeff();
            for (size_t a=0;a<c.size();a++) C(a,i)=c[a];
            f[i]=occ[i]->GetOccupation();
        }
        est.Accumulate(*blk, ir.ms, ir.sym->GetWeight(), C, f);
    });
}

} // namespace
