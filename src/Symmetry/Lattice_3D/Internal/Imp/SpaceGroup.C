// File: Symmetry/Lattice_3D/Internal/Imp/SpaceGroup.C  The search for a crystal's operations: the lattice's own, then the translations that fit the atoms.
module qchem.Symmetry.Lattice_3D.Internal.SpaceGroup;
import std.compat;

namespace qchem::Symmetry::Lattice_3D
{

//---------------------------------------------------------------------------------------
//  Small local helpers (file-internal).
//
static double dot(const rvec3_t& a, const rvec3_t& b) {return a.x*b.x + a.y*b.y + a.z*b.z;}

//! A 3x3 matrix from its three columns.
static rmat3_t FromColumns(const rvec3_t& c1, const rvec3_t& c2, const rvec3_t& c3)
{
    return rmat3_t(c1.x, c2.x, c3.x,
                   c1.y, c2.y, c3.y,
                   c1.z, c2.z, c3.z);
}

//! Reduce one coordinate into [0,1); a value within \a tol of an integer is exactly 0.
static double Frac1(double x, double tol)
{
    double r = x - floor(x);
    return r > 1.0 - tol || r < tol ? 0.0 : r;
}

//! Do two fractional sites lie within \a tol bohr of each other, a lattice vector more or less?
static bool SameSite(const rmat3_t& A, const rvec3_t& a, const rvec3_t& b, double tol)
{
    rvec3_t d(a.x-b.x, a.y-b.y, a.z-b.z);
    d=rvec3_t(d.x-floor(d.x+0.5), d.y-floor(d.y+0.5), d.z-floor(d.z+0.5));
    const rvec3_t c=A*d;
    return dot(c,c) <= tol*tol;
}

//---------------------------------------------------------------------------------------
//  Holohedry: all integer ops W (lattice coordinates) with W^T M W = M, found by searching
//  for images of the three lattice vectors that preserve every pairwise dot product.  The
//  image candidates are enumerated lattice vectors of the matching length.
//
static std::vector<rmat3_t> Holohedry(const rmat3_t& A, double tol)
{
    const rmat3_t M = Transpose(A) * A;   // metric: M(i,j) = a_i . a_j

    // Length tolerance on |v|^2 (scaled so tol is a fractional length tolerance).
    const double cellScale = M(0,0) + M(1,1) + M(2,2);
    const double len2tol = 2.0 * tol * cellScale + tol * tol;

    // An image v = A n of a lattice vector a has a's length, and n_i = b_i.v with b_i the reciprocal vector, so |n_i| <= |a| |b_i|: every
    // image lies inside that box, however the cell is stated.  (A fixed box of [-2,2] lost images of a sheared or an elongated cell.)
    const rmat3_t Minv = Invert(M);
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

    std::vector<rmat3_t> ops;
    for (const auto& n1 : cand[0])
    for (const auto& n2 : cand[1])
    {
        if (fabs(dot(A*n1, A*n2) - M(0,1)) > len2tol) continue;   // the pair already fails: no third image can mend it
        for (const auto& n3 : cand[2])
        {
            rmat3_t W = FromColumns(n1, n2, n3);   // columns = integer images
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
//! Every \f$\tau\f$ of \a W.  \a fracTol: a component this near a whole number is zero.
static std::vector<rvec3_t> DetectTranslations(const rmat3_t& A, const rmat3_t& W, const std::vector<int>& species, const std::vector<rvec3_t>& f, double fracTol, double tolLength)
{
    if (f.empty()) return {rvec3_t(0,0,0)};
    auto lands=[&](size_t atom, const rvec3_t& at)
    {
        for (size_t m=0; m<f.size(); m++) if (species[m]==species[atom] && SameSite(A, at, f[m], tolLength)) return true;
        return false;
    };
    std::vector<rvec3_t> taus;
    const rvec3_t Wf0=W*f[0];
    for (size_t j=0; j<f.size(); j++)
    {
        if (species[j]!=species[0]) continue;
        const rvec3_t tau(Frac1(f[j].x-Wf0.x, fracTol), Frac1(f[j].y-Wf0.y, fracTol), Frac1(f[j].z-Wf0.z, fracTol));
        if (std::ranges::any_of(taus, [&](const rvec3_t& t) {return SameSite(A, t, tau, tolLength);})) continue;   // two atoms can give the SAME tau
        bool all=true;
        for (size_t k=0; k<f.size() && all; k++) all=lands(k, W*f[k]+tau);
        if (all) taus.push_back(tau);
    }
    return taus;
}

//---------------------------------------------------------------------------------------
std::vector<SymOp> DetectSpaceGroup(const rmat3_t& A, const std::vector<int>& species, const std::vector<rvec3_t>& fractional, double tolLength)
{
    // The fractional tolerance the holohedry's metric test and the tau snap read: tolLength over the longest edge (a lattice
    // vector's image moves by <= tolLength in length, |a|^2 by <= 2|a| tolLength, which the holohedry's 2 tol trace(M) covers).
    double longest=0.0;
    for (int j=0;j<3;j++) longest=std::max(longest, std::sqrt(A(0,j)*A(0,j)+A(1,j)*A(1,j)+A(2,j)*A(2,j)));
    const double fracTol=tolLength/longest;
    std::vector<SymOp> ops;
    for (const rmat3_t& W : Holohedry(A, fracTol))
        for (const rvec3_t& tau : DetectTranslations(A, W, species, fractional, fracTol, tolLength)) ops.push_back({W, tau});
    if (ops.empty()) throw std::logic_error("DetectSpaceGroup: not even the identity maps the crystal onto itself");
    return ops;
}

} // namespace
