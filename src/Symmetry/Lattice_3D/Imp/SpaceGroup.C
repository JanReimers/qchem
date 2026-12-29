// File: Symmetry/Lattice_3D/Imp/SpaceGroup.C  Space-group detection implementation.
module;
#include <cassert>
module qchem.Symmetry.Lattice_3D.SpaceGroup;
import std.compat;

namespace qchem::Symmetry::Lattice_3D
{

//---------------------------------------------------------------------------------------
//  Small local helpers (file-internal).
//
static double dot(const rvec3_t& a, const rvec3_t& b) {return a.x*b.x + a.y*b.y + a.z*b.z;}

//! A 3x3 matrix from its three columns.
static Matrix3D<double> FromColumns(const rvec3_t& c1, const rvec3_t& c2, const rvec3_t& c3)
{
    return Matrix3D<double>(c1.x, c2.x, c3.x,
                            c1.y, c2.y, c3.y,
                            c1.z, c2.z, c3.z);
}

//! Reduce one coordinate into [0,1); a value within \a tol of an integer is exactly 0.
static double Frac1(double x, double tol)
{
    double r = x - floor(x);
    return r > 1.0 - tol || r < tol ? 0.0 : r;
}

//! Do two fractional positions coincide modulo a lattice translation, within \a tol?
static bool SameSiteModLattice(const rvec3_t& a, const rvec3_t& b, double tol)
{
    for (int c = 0; c < 3; ++c)
    {
        double d = ((&a.x)[c]) - ((&b.x)[c]);
        d -= floor(d + 0.5);            // nearest-integer wrap into (-1/2, 1/2]
        if (fabs(d) > tol) return false;
    }
    return true;
}

//! How Detect compares two fractional sites mod the lattice: a FRACTIONAL box (\c Detect: every component within \a tol), or a
//! CARTESIAN ball (\c DetectWithin: |A d| within \a tol bohr, d the nearest-integer-wrapped fractional difference).
struct SiteMatch
{
    const Matrix3D<double>* A;   //!< null: the fractional box
    double                  tol;
    bool operator()(const rvec3_t& a, const rvec3_t& b) const
    {
        if (!A) return SameSiteModLattice(a, b, tol);
        rvec3_t d(a.x-b.x, a.y-b.y, a.z-b.z);
        d=rvec3_t(d.x-floor(d.x+0.5), d.y-floor(d.y+0.5), d.z-floor(d.z+0.5));
        const rvec3_t c=(*A)*d;
        return dot(c,c) <= tol*tol;
    }
};

//---------------------------------------------------------------------------------------
//  Holohedry: all integer ops W (lattice coordinates) with W^T M W = M, found by searching
//  for images of the three lattice vectors that preserve every pairwise dot product.  The
//  image candidates are enumerated lattice vectors of the matching length.
//
static std::vector<Matrix3D<double>> Holohedry(const Matrix3D<double>& A, double tol)
{
    const Matrix3D<double> M = Transpose(A) * A;   // metric: M(i,j) = a_i . a_j

    // Length tolerance on |v|^2 (scaled so tol is a fractional length tolerance).
    const double cellScale = M(0,0) + M(1,1) + M(2,2);
    const double len2tol = 2.0 * tol * cellScale + tol * tol;

    // An image v = A n of a lattice vector a has a's length, and n_i = b_i.v with b_i the reciprocal vector, so |n_i| <= |a| |b_i|: every
    // image lies inside that box, however the cell is stated.  (A fixed box of [-2,2] lost images of a sheared or an elongated cell.)
    const Matrix3D<double> Minv = Invert(M);
    std::vector<rvec3_t> cand[3];
    for (int col = 0; col < 3; ++col)
    {
        const double longest2 = M(col,col) + len2tol;
        int n[3];
        for (int i = 0; i < 3; ++i) n[i] = int(floor(sqrt(longest2*Minv(i,i)) + 1e-6));
        for (int i = -n[0]; i <= n[0]; ++i)
            for (int j = -n[1]; j <= n[1]; ++j)
                for (int k = -n[2]; k <= n[2]; ++k)
                {
                    const rvec3_t nv{double(i), double(j), double(k)}, v = A*nv;
                    if (fabs(dot(v,v) - M(col,col)) <= len2tol) cand[col].push_back(nv);
                }
    }

    std::vector<Matrix3D<double>> ops;
    for (const auto& n1 : cand[0])
    for (const auto& n2 : cand[1])
    {
        if (fabs(dot(A*n1, A*n2) - M(0,1)) > len2tol) continue;   // the pair already fails: no third image can mend it
        for (const auto& n3 : cand[2])
        {
            Matrix3D<double> W = FromColumns(n1, n2, n3);   // columns = integer images
            // Metric preservation  W^T M W == M  <=>  (A n_p).(A n_q) == M(p,q) for all p,q.
            if (SameLinearPart(Transpose(W) * M * W, M, len2tol)) ops.push_back(W);
        }
    }
    return ops;
}

//---------------------------------------------------------------------------------------
//  Space-group compatibility: which fractional translations tau make {W|tau} map the basis onto
//  itself?  Trial tau values come from mapping atom 0 onto each same-species atom.
//
//  ★ EVERY VALID COSET IS KEPT, NOT THE FIRST (2026-09-07, doc/SymmetryUpgradePlan.md "SUPERCELLS").
//  This used to return the first tau that worked, documented as "the primitive-cell assumption" -- and
//  on a NON-PRIMITIVE cell that assumption is false in a way that silently corrupts results.  There tau
//  is defined only MODULO the cell's internal translations, so one arbitrary representative per W need
//  not COMPOSE with the others: the returned set is not a group, the star-average built from it is not a
//  projector, and the density is wrong from the first Fock.  MEASURED on a Si 2x2x2 supercell: 48 ops
//  with 864 of 2304 products falling outside the set, and an SCF that diverged to +215 Ha.
//
//  Keeping every coset fixes it at the root, because the missing operations are exactly the pure-
//  translation coset: with all of them present the set closes (the "difference" between {W1|t1}{W2|t2}
//  and the entry for W1W2 is a pure translation that is itself a symmetry, hence in the set).
//  ⇒ A supercell now yields |G_prim| x |internal translations| ops -- 48 x 8 = 384 for Si 2x2x2 -- so
//  imposition on a supercell folds HARDER than on the primitive cell, which is the physical truth.
//
//  ⚠ A PRIMITIVE CELL IS UNCHANGED, and that is what keeps every banked anchor safe: two distinct valid
//  tau for one W differ by a pure-translation symmetry, which exists only if the cell is non-primitive.
//  So this loop returns exactly one tau per W there, as before.
//  (ShubnikovOps has always enumerated all cosets -- it needed the anti-translation on a magnetically
//  doubled cell.  This brings Detect into line with the function that already knew better.)
static void FindAllTau(const Matrix3D<double>& W, const std::vector<AtomSite>& basis,
                       double tol, const SiteMatch& same, std::vector<rvec3_t>& tausOut)
{
    tausOut.clear();
    if (basis.empty()) { tausOut.push_back(rvec3_t(0,0,0)); return; }

    const AtomSite& a0 = basis.front();
    const rvec3_t   Wf0 = W * a0.f;

    for (const AtomSite& aj : basis)
    {
        if (aj.species != a0.species) continue;
        rvec3_t tau(Frac1(aj.f.x - Wf0.x, tol),
                    Frac1(aj.f.y - Wf0.y, tol),
                    Frac1(aj.f.z - Wf0.z, tol));
        bool dup = false;                                  // two atoms can give the SAME tau
        for (const rvec3_t& t : tausOut) if (same(t, tau)) { dup = true; break; }
        if (dup) continue;

        bool ok = true;
        for (const AtomSite& ak : basis)
        {
            rvec3_t g = W * ak.f + tau;
            bool matched = false;
            for (const AtomSite& am : basis)
                if (am.species == ak.species && same(g, am.f))
                    { matched = true; break; }
            if (!matched) { ok = false; break; }
        }
        if (ok) tausOut.push_back(tau);
    }
}

//---------------------------------------------------------------------------------------
SpaceGroup SpaceGroup::Detect(const Matrix3D<double>& A,
                              const std::vector<AtomSite>& basis, double tol)
{
    std::vector<SymOp> ops;
    std::vector<rvec3_t> taus;
    for (const Matrix3D<double>& W : Holohedry(A, tol))
    {
        FindAllTau(W, basis, tol, SiteMatch{nullptr, tol}, taus);   // every coset, not the first (see FindAllTau)
        for (const rvec3_t& tau : taus) ops.push_back({W, tau});
    }
    assert(!ops.empty());   // the identity is always a symmetry
    return SpaceGroup(A, std::move(ops));
}

SpaceGroup SpaceGroup::DetectWithin(const Matrix3D<double>& A, const std::vector<AtomSite>& basis, double tolLength)
{
    // The fractional tolerance the holohedry's metric test and the tau snap read: tolLength over the longest edge (a lattice
    // vector's image moves by <= tolLength in length, |a|^2 by <= 2|a| tolLength, which the holohedry's 2 tol trace(M) covers).
    double longest=0.0;
    for (int j=0;j<3;j++) longest=std::max(longest, std::sqrt(A(0,j)*A(0,j)+A(1,j)*A(1,j)+A(2,j)*A(2,j)));
    const double fracTol=tolLength/longest;
    std::vector<SymOp> ops;
    std::vector<rvec3_t> taus;
    for (const Matrix3D<double>& W : Holohedry(A, fracTol))
    {
        FindAllTau(W, basis, fracTol, SiteMatch{&A, tolLength}, taus);
        for (const rvec3_t& tau : taus) ops.push_back({W, tau});
    }
    assert(!ops.empty());   // the identity is always a symmetry
    return SpaceGroup(A, std::move(ops));
}

bool SpaceGroup::isSymmorphic() const
{
    for (const auto& op : itsOps)
        if (fabs(op.tau.x) > 1e-9 || fabs(op.tau.y) > 1e-9 || fabs(op.tau.z) > 1e-9)
            return false;
    return true;
}

std::vector<Matrix3D<double>> SpaceGroup::ReciprocalPointOps(bool includeTimeReversal,
                                                            bool symmorphicOnly) const
{
    // In the reciprocal fractional basis, direct-space op W acts on k as U = (W^{-1})^T.
    std::vector<Matrix3D<double>> U;
    auto add = [&](const Matrix3D<double>& u)
    {
        for (const auto& e : U) if (SameLinearPart(e, u, 1e-9)) return;   // dedup
        U.push_back(u);
    };
    for (const auto& op : itsOps)
    {
        // The W-only guard: skip non-symmorphic (tau != 0) ops -- their linear parts need the e^{-iG.tau}
        // symmetrization phase to be correct, which the W-only path does not have (doc/GPWPlan1.md item 3).
        if (symmorphicOnly &&
            (fabs(op.tau.x) > 1e-9 || fabs(op.tau.y) > 1e-9 || fabs(op.tau.z) > 1e-9)) continue;
        Matrix3D<double> u = Transpose(Invert(op.W));
        add(u);
        if (includeTimeReversal) add(-1.0 * u);   // time reversal k -> -k
    }
    return U;
}

std::vector<SymOp> SpaceGroup::LittleGroup(const rvec3_t& kFrac, double tol) const
{
    // g fixes k iff (W^{-1})^T k = k + K for an integer K -- test each component against its nearest integer.
    std::vector<SymOp> lg;
    for (const auto& op : itsOps)
    {
        const rvec3_t uk = Transpose(Invert(op.W))*kFrac;
        const rvec3_t d(uk.x-kFrac.x, uk.y-kFrac.y, uk.z-kFrac.z);
        if (fabs(d.x-lround(d.x))<tol && fabs(d.y-lround(d.y))<tol && fabs(d.z-lround(d.z))<tol)
            lg.push_back(op);
    }
    return lg;
}

std::vector<SymOp> SpaceGroup::SiteStabilizer(const rvec3_t& f, double tol) const
{
    std::vector<SymOp> stab;
    for (const auto& op : itsOps)
        if (SameSiteModLattice(op.W*f + op.tau, f, tol)) stab.push_back(op);
    return stab;
}

//---------------------------------------------------------------------------------------
//  §7-step-7 S1: the collinear magnetic (Shubnikov) group of a spin-decorated basis.
//
//  Every valid tau of each detected W is found again on the decorated basis, because the caller's positions and tolerance
//  need not be the detection's.  W coverage needs no re-enumeration: a magnetic op's linear part must be a holohedry op
//  admitting SOME tau on the species-only basis, and Detect kept exactly those.
//
std::vector<SymOp> SpaceGroup::ShubnikovOps(const std::vector<AtomSite>& basis, double tol) const
{
    assert(!basis.empty());
    std::vector<SymOp> ops;
    // Whatever its spin action: a {W|tau} is classified once.
    auto have=[&](const Matrix3D<double>& W, const rvec3_t& tau)
        { return std::ranges::any_of(ops, [&](const SymOp& o){ return SameModLattice({o.W, o.tau}, {W, tau}, 1e-9, tol); }); };
    for (const auto& g : itsOps)                       // a W with several cosets comes several times: `have` skips the repeats
    {
        const Matrix3D<double>& W = g.W;
        const rvec3_t Wf0 = W * basis.front().f;
        for (const AtomSite& aj : basis)               // tau candidates: map site 0 onto every same-species site
        {
            if (aj.species != basis.front().species) continue;
            const rvec3_t tau(Frac1(aj.f.x - Wf0.x, tol),
                              Frac1(aj.f.y - Wf0.y, tol),
                              Frac1(aj.f.z - Wf0.z, tol));
            if (have(W, tau)) continue;
            // One sweep does the site map AND the spin classification.  s=0 sites satisfy both spin
            // rules (0 == -0), so an undecorated basis classifies every op None -- the grey group.
            bool none=true, flip=true, ok=true;
            for (const AtomSite& ak : basis)
            {
                const rvec3_t gk = W*ak.f + tau;
                const AtomSite* match=nullptr;
                for (const AtomSite& am : basis)
                    if (am.species==ak.species && SameSiteModLattice(gk, am.f, tol)) { match=&am; break; }
                if (!match) { ok=false; break; }
                if (match->spin !=  ak.spin) none=false;
                if (match->spin != -ak.spin) flip=false;
            }
            if (!ok || (!none && !flip)) continue;     // not a symmetry of the MAGNETIC crystal: dropped
            ops.push_back({W, tau, none ? SpinAction::None : SpinAction::Flip});
        }
    }
    return ops;
}

std::vector<SymOp> CommonOps(const std::vector<std::vector<SymOp>>& groups, double tol)
{
    assert(!groups.empty());
    std::vector<SymOp> out;
    for (const auto& op : groups.front())
    {
        bool all=true;
        for (size_t g=1; g<groups.size() && all; g++)
        {
            bool found=false;
            for (const auto& o : groups[g])
                if (SameModLattice(o, op, 1e-9, tol)) { found=true; break; }
            all=found;
        }
        if (all) out.push_back(op);
    }
    return out;
}

} // namespace
