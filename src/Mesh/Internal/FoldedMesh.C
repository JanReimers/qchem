// File: Mesh/Internal/FoldedMesh.C  FoldedMesh -- the checked pairing of a mesh with its orbit partition.
module;
#include <cassert>
module qchem.Mesh.Folded;
import std.compat;
import qchem.NanMax;   // NanMax / NanMin: a max or min that keeps a NaN (D-NAN-SWALLOW-PROD)

namespace qchem::qcMesh
{

FoldedMesh::FoldedMesh(std::shared_ptr<const Mesh> mesh, Fold fold,
                       std::vector<SpinAction> sigmas, std::vector<char> flipFixed,
                       std::vector<Matrix3D<double>> rotations)
    : itsMesh(std::move(mesh)), itsFold(std::move(fold))
    , itsSigmas(std::move(sigmas)), itsFlipFixed(std::move(flipFixed))
    , itsRotations(std::move(rotations))
{
    // A free run: nothing to check, and nothing below will do anything.
    if (!itsMesh || itsFold.owner.empty()) return;

    const size_t n=itsMesh->size();
    auto fail=[&](const std::string& what)
    {
        throw std::runtime_error("qcMesh::FoldedMesh: "+what+".  The orbit partition and the mesh must "
            "come from the same construction -- a fold built against a DIFFERENT point set produces "
            "silently wrong star averages wherever its indices happen to land in range, which is why this "
            "is checked once here instead of asserted at every use.");
    };
    if (itsFold.owner.size()!=n)
        fail("the fold indexes "+std::to_string(itsFold.owner.size())+" points but the mesh has "
             +std::to_string(n));
    for (size_t o=0; o<itsFold.repRaw.size(); ++o)
        if (itsFold.repRaw[o]<0 || size_t(itsFold.repRaw[o])>=n)
            fail("orbit "+std::to_string(o)+" names representative point "
                 +std::to_string(itsFold.repRaw[o])+", which is not a point of this mesh");
    // A σ-tagged fold reads a CHARACTER off every edge (SymmetrizeValuesSigned), so every edge must name its op.
    // A -1 edge means the fold's orbits are not orbits of the group -- checked here, once, because the assert at
    // the use is dead under NDEBUG, where the 2026-11-01 O2 box ran its star average through exactly this.
    if (!itsSigmas.empty())
        for (size_t r=0; r<itsFold.Reps(); ++r)
            for (auto [m, o] : itsFold.members[r])
                if (o<0 || size_t(o)>=itsSigmas.size())
                    fail("orbit "+std::to_string(r)+" (rep point "+std::to_string(itsFold.repRaw[r])+", "
                         +std::to_string(itsFold.members[r].size())+" members) reaches point "+std::to_string(m)
                         +" by no single op of the "+std::to_string(itsSigmas.size())+" spin-tagged ones, so that "
                         "edge cannot carry a character");
    if (!itsFlipFixed.empty() && itsFlipFixed.size()!=n)
        fail("the flip-fixed flags cover "+std::to_string(itsFlipFixed.size())+" points, not "
             +std::to_string(n));
    itsRepIndex.reserve(itsFold.Reps());
    for (int r : itsFold.repRaw) itsRepIndex.push_back(size_t(r));
    std::sort(itsRepIndex.begin(), itsRepIndex.end());
    if (itsRotations.empty()) return;

    // THE VECTOR STAR AVERAGE'S PRECONDITIONS (SymmetrizeGradSpin): every edge names its op, every op has its rotation, and every orbit
    // carries its stabiliser.  Checked once here; the per-point loop then indexes without a test.
    const size_t nops=itsRotations.size();
    if (!itsSigmas.empty() && itsSigmas.size()!=nops)
        fail("supplies "+std::to_string(nops)+" op rotations but "+std::to_string(itsSigmas.size())+" spin tags -- both must be parallel to "
             "the op list the fold was built under");
    if (itsFold.stab.size()!=itsFold.Reps())
        fail("supplies op rotations, but the fold records the stabilisers of "+std::to_string(itsFold.stab.size())+" of its "
             +std::to_string(itsFold.Reps())+" orbits -- a vector star average needs every orbit's (a hand-made Fold has none)");
    for (size_t r=0; r<itsFold.Reps(); ++r)
    {
        for (auto [m, o] : itsFold.members[r])
            if (o<0 || size_t(o)>=nops)
                fail("orbit "+std::to_string(r)+" reaches point "+std::to_string(m)+" by no single op of the "+std::to_string(nops)
                     +" rotated ones, so that edge cannot rotate a vector");
        if (itsFold.stab[r].empty())
            fail("orbit "+std::to_string(r)+" has an empty stabiliser -- the identity always fixes the representative, so the op list "
                 "does not hold it, or the fold was not built under these ops");
        Matrix3D<double> Pe(0,0,0, 0,0,0, 0,0,0), Po(0,0,0, 0,0,0, 0,0,0);
        for (int h : itsFold.stab[r])
        {
            if (h<0 || size_t(h)>=nops) fail("orbit "+std::to_string(r)+"'s stabiliser names op "+std::to_string(h)+", not one of the rotated ops");
            const Matrix3D<double> Wt=Transpose(itsRotations[size_t(h)]);
            Pe+=Wt;
            if (!itsSigmas.empty()) Po+= (itsSigmas[size_t(h)]==SpinAction::Flip ? -1.0 : 1.0)*Wt;
        }
        const double inv=1.0/double(itsFold.stab[r].size());
        itsStabEven.push_back(inv*Pe);
        if (!itsSigmas.empty()) itsStabOdd.push_back(inv*Po);
    }
}

FoldedMesh::FoldedMesh(std::shared_ptr<const Mesh> mesh, Fold fold, SiteAction sites)
    : FoldedMesh(std::move(mesh), std::move(fold), {}, {}, sites.W)   // the site action's Cartesian W are the ops' rotations: vectors fold too
{
    auto fail=[](const std::string& what)
        {throw std::runtime_error("qcMesh::FoldedMesh: the site action "+what+" -- it must come from the construction that built the "
                                  "mesh's site blocks and the fold's ops");};
    if (!itsMesh) fail("was supplied without a mesh");
    if (sites.W.size()!=sites.image.size())
        fail("has "+std::to_string(sites.W.size())+" rotations but "+std::to_string(sites.image.size())+" site images");
    const size_t ns=itsMesh->NSites();
    for (size_t k=0; k<sites.image.size(); ++k)
    {
        if (sites.image[k].size()!=ns)
            fail("of op "+std::to_string(k)+" maps "+std::to_string(sites.image[k].size())+" sites, but the mesh has "+std::to_string(ns));
        std::vector<char> hit(ns, 0);
        for (size_t a : sites.image[k])
        {
            if (a>=ns || hit[a]) fail("of op "+std::to_string(k)+" is not a permutation of the site blocks");
            hit[a]=1;
        }
    }
    itsSites=std::move(sites);
}

void FoldedMesh::Symmetrize(rvec_t& f) const
{
    if (itsFold.owner.empty()) return;              // free run: the projector is the identity
    assert(f.size()==itsFold.owner.size() && "FoldedMesh::Symmetrize: one value per mesh point");
    Symmetry::Lattice_3D::SymmetrizeValues(itsFold, f);
}

void FoldedMesh::SymmetrizeSpin(rvec_t& rho, rvec_t& m) const
{
    // Grey/free semantics: no partition, or no spin tags => average each channel independently.
    if (itsFold.owner.empty() || itsSigmas.empty()) {Symmetrize(rho); Symmetrize(m); return;}
    for (size_t g=0; g<itsFlipFixed.size(); ++g) if (itsFlipFixed[g]) m[g]=0.0;
    Symmetry::Lattice_3D::SymmetrizeValues      (itsFold, rho);
    Symmetry::Lattice_3D::SymmetrizeValuesSigned(itsFold, itsSigmas, m);
}

// THE VECTOR STAR AVERAGE of one field (see the declaration): s = P_H (1/n) sum_m chi_m W_m^T g(r_m) at the representative, chi_m W_m s at
// each member.  chi = 1 on an even field; the Shubnikov character on an odd one.
void FoldedMesh::SymmetrizeVectors(rvec3vec_t& g, bool odd) const
{
    if (g.size()!=itsFold.owner.size())
        throw std::invalid_argument("qcMesh::FoldedMesh::SymmetrizeGradSpin: "+std::to_string(g.size())+" vectors for "
                                    +std::to_string(itsFold.owner.size())+" mesh points");
    auto chi=[&](int o){return odd && itsSigmas[size_t(o)]==SpinAction::Flip ? -1.0 : 1.0;};
    const std::vector<Matrix3D<double>>& P= odd ? itsStabOdd : itsStabEven;
    for (size_t r=0; r<itsFold.Reps(); ++r)
    {
        rvec3_t s(0,0,0);
        for (auto [m, o] : itsFold.members[r]) s+=chi(o)*(Transpose(itsRotations[size_t(o)])*g[size_t(m)]);
        s=(1.0/double(itsFold.members[r].size()))*(P[r]*s);
        for (auto [m, o] : itsFold.members[r]) g[size_t(m)]=chi(o)*(itsRotations[size_t(o)]*s);
    }
}

void FoldedMesh::SymmetrizeGradSpin(rvec3vec_t& gUp, rvec3vec_t& gDn) const
{
    if (!HasFold()) return;   // free run: the identity
    if (itsRotations.empty())
        throw std::logic_error("qcMesh::FoldedMesh::SymmetrizeGradSpin: this fold was built without its ops' Cartesian rotations, so it can "
                               "star-average a scalar but not a vector -- the builder must supply them (the solid MakeFoldedMesh does)");
    if (gUp.size()!=gDn.size())
        throw std::invalid_argument("qcMesh::FoldedMesh::SymmetrizeGradSpin: the two channels' gradients differ in length");
    if (itsSigmas.empty()) {SymmetrizeVectors(gUp, false); SymmetrizeVectors(gDn, false); return;}   // grey: each channel
    const size_t n=gUp.size();
    rvec3vec_t t(n), m(n);
    for (size_t i=0; i<n; ++i) {t[i]=gUp[i]+gDn[i]; m[i]=gUp[i]-gDn[i];}
    SymmetrizeVectors(t, false);   // grad rho: even
    SymmetrizeVectors(m, true);    // grad m: odd, NOT zeroed at the flip-fixed points (see the declaration)
    for (size_t i=0; i<n; ++i) {gUp[i]=0.5*(t[i]+m[i]); gDn[i]=0.5*(t[i]-m[i]);}
}

double FoldedMesh::VectorGroupResidual(const rvec3vec_t& wUp, const rvec3vec_t& wDn) const
{
    if (!HasFold()) return 0.0;
    rvec3vec_t pu=wUp, pd=wDn;
    SymmetrizeGradSpin(pu, pd);
    double num=0.0, den=0.0;
    for (size_t i=0; i<wUp.size(); ++i)
    {
        num=qchem::NanMax(num, qchem::NanMax(norm(pu[i]-wUp[i]), norm(pd[i]-wDn[i])));   // a NaN adjoint never reads as invariant
        den=qchem::NanMax(den, qchem::NanMax(norm(wUp[i]), norm(wDn[i])));
    }
    return den>0.0 ? num/den : 0.0;
}

Mesh FoldedMesh::MakeRepresentativeMesh() const
{
    if (!HasFold()) throw std::logic_error("qcMesh::FoldedMesh::MakeRepresentativeMesh: no fold -- a free run has no orbits to represent");
    const Mesh& m=*itsMesh;
    const size_t nr=itsRepIndex.size();
    rvec3vec_t r(nr);
    rvec_t     w(nr);
    for (size_t o=0; o<itsFold.Reps(); ++o)   // W_o: the orbit's summed weight, written at its representative's slot below
    {
        double W=0.0;
        for (auto [g, k] : itsFold.members[o]) W+=m.Weights()[size_t(g)];
        const size_t i=size_t(std::lower_bound(itsRepIndex.begin(), itsRepIndex.end(), size_t(itsFold.repRaw[o]))-itsRepIndex.begin());
        w[i]=W;
    }
    for (size_t i=0; i<nr; ++i) r[i]=m.Points()[itsRepIndex[i]];
    std::vector<size_t> siteStart;
    if (m.NSites()>0)
    {   // a site's block is the representatives inside its full block; the indices ascend, so the restriction stays contiguous
        siteStart.resize(m.NSites());
        for (size_t a=0; a<m.NSites(); ++a)
            siteStart[a]=size_t(std::lower_bound(itsRepIndex.begin(), itsRepIndex.end(), m.SiteBegin(a))-itsRepIndex.begin());
    }
    rvec3vec_t u;
    if (m.OwnerOffsets().size()>0)
    {
        u.resize(nr);
        for (size_t i=0; i<nr; ++i) u[i]=m.OwnerOffsets()[itsRepIndex[i]];
    }
    Mesh out=siteStart.empty() ? Mesh(std::move(r), std::move(w)) : Mesh(std::move(r), std::move(w), std::move(siteStart), std::move(u));
    out.InstallForces(m.Forces());   // a field sampled here is the invariant field's: the same group as the full set
    return out;
}

FoldedMesh FoldedMesh::MakeRepresentatives() const
{
    FoldedMesh r(std::make_shared<const Mesh>(MakeRepresentativeMesh()), Fold{});
    r.itsParent=std::make_shared<const FoldedMesh>(*this);
    r.itsRole=itsRole;   // the representatives serve the same role
    return r;
}

rvec_t FoldedMesh::ScatterToRepresentatives(const rvec_t& repValues) const
{
    if (!HasFold()) throw std::logic_error("qcMesh::FoldedMesh::ScatterToRepresentatives: no fold");
    if (repValues.size()!=itsRepIndex.size())
        throw std::invalid_argument("qcMesh::FoldedMesh::ScatterToRepresentatives: "+std::to_string(repValues.size())+" values for "
                                    +std::to_string(itsRepIndex.size())+" representatives");
    rvec_t full(itsMesh->size(), 0.0);
    for (size_t o=0; o<itsFold.Reps(); ++o)
    {
        const size_t raw=size_t(itsFold.repRaw[o]);
        const size_t i=size_t(std::lower_bound(itsRepIndex.begin(), itsRepIndex.end(), raw)-itsRepIndex.begin());
        full[raw]=double(itsFold.members[o].size())*repValues[i];
    }
    return full;
}

void FoldedMesh::SymmetrizeTensor(rmat3d_t& V) const
{
    if (!HasSiteAction()) throw std::logic_error("qcMesh::FoldedMesh::SymmetrizeTensor: no site action was supplied with this fold");
    rmat3d_t out(0,0,0, 0,0,0, 0,0,0);
    for (const auto& W : itsSites.W) out+=W*V*Transpose(W);
    V=(1.0/double(itsSites.W.size()))*out;
}

rvec_t FoldedMesh::CopyOut(const rvec_t& repValues) const
{
    if (!HasFold()) return repValues;
    if (repValues.size()!=itsRepIndex.size())
        throw std::invalid_argument("qcMesh::FoldedMesh::CopyOut: "+std::to_string(repValues.size())+" values for "
                                    +std::to_string(itsRepIndex.size())+" representatives");
    rvec_t full(itsMesh->size());
    for (size_t o=0; o<itsFold.Reps(); ++o)
    {
        const size_t i=size_t(std::lower_bound(itsRepIndex.begin(), itsRepIndex.end(), size_t(itsFold.repRaw[o]))-itsRepIndex.begin());
        for (auto [g, k] : itsFold.members[o]) full[size_t(g)]=repValues[i];
    }
    return full;
}

void FoldedMesh::SymmetrizeSiteVectors(rvec3vec_t& g) const
{
    if (!HasSiteAction()) throw std::logic_error("qcMesh::FoldedMesh::SymmetrizeSiteVectors: no site action was supplied with this fold");
    const size_t ns=itsSites.image.front().size();
    if (g.size()!=ns)
        throw std::invalid_argument("qcMesh::FoldedMesh::SymmetrizeSiteVectors: "+std::to_string(g.size())+" vectors for "
                                    +std::to_string(ns)+" sites");
    const double inv=1.0/double(itsSites.image.size());
    rvec3vec_t out(ns, rvec3_t(0,0,0));
    for (size_t k=0; k<itsSites.image.size(); ++k)
    {
        const Matrix3D<double> Wt=Transpose(itsSites.W[k]);
        for (size_t a=0; a<ns; ++a) out[a]+=Wt*g[itsSites.image[k][a]];
    }
    for (size_t a=0; a<ns; ++a) g[a]=inv*out[a];
}

} // namespace
