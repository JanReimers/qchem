// File: Symmetry/Imp/OperationRep.C  Whole-basis operation rep: center permutation + per-LMultiplet angular rep.
module qchem.Symmetry.Molecule.OperationRep;
import std.compat;

namespace qchem::Symmetry::Molecule
{

rmat_t BuildOperationRep(const std::vector<AoLMultiplet>& lMultiplets, const rmat3_t& R, const rvec3_t& origin, double tol)
{
    return BuildOperationRep(lMultiplets, SymOp{R, origin-R*origin}, tol);   // the rotation about the origin given
}

rmat_t BuildOperationRep(const std::vector<AoLMultiplet>& lMultiplets, const SymOp& g, double tol)
{
    size_t nAO = 0;
    for (const auto& s : lMultiplets) nAO = std::max(nAO, s.offset + s.nComponents());
    rmat_t M(nAO, nAO, 0.0);
    const rmat3_t R = g.W;
    double tol2 = tol*tol;
    for (const auto& B : lMultiplets)
    {
        rvec3_t img = R*B.center + g.tau;
        const AoLMultiplet* Bp = nullptr;
        for (const auto& C : lMultiplets)
            if (C.lMultipletType==B.lMultipletType)
            {
                rvec3_t d = C.center - img;
                if (d*d <= tol2) { Bp = &C; break; }
            }
        // A throw, not an assert: a basis that had lost one site's functions dereferenced the null below in Release.
        if (!Bp) throw std::logic_error("BuildOperationRep: an LMultiplet has no image under the op -- it is not a symmetry of this basis");
        // The multiplet's own angular rep D(b,a), Cartesian or spherical: the builder does not distinguish.
        rmat_t D = B.rep->Rep(R);
        size_t nc = B.nComponents();
        for (size_t a=0;a<nc;a++) for (size_t b=0;b<nc;b++)
            // normalized rep: (N^B_a / N^B'_b) D(b,a), placed at (image row, source col)
            M(Bp->offset+b, B.offset+a) = (B.norm[a]/Bp->norm[b]) * D(b,a);
    }
    return M;
}

std::vector<rmat_t> BuildOnSiteRep(const std::vector<AoLMultiplet>& lMultiplets, const std::vector<rmat3_t>& ops)
{
    size_t m=0; for (const auto& sh : lMultiplets) m+=sh.nComponents();
    std::vector<rmat3_t> R=ops; if (R.empty()) R.push_back(rmat3_t(1.0,0,0, 0,1.0,0, 0,0,1.0));
    std::vector<rmat_t> D;
    for (const rmat3_t& r : R)
    {
        rmat_t d(m,m,0.0); size_t at=0;
        for (const auto& sh : lMultiplets)
        {
            const rmat_t b=sh.rep->Rep(r); const size_t k=sh.nComponents();
            if (sh.norm.size()!=k) throw std::logic_error("BuildOnSiteRep: an LMultiplet without its per-component norms");
            // normalised rep (BuildOperationRep's convention): phi_a(R^-1 r) = Sum_b (N_a/N_b) Rep(b,a) phi_b(r)
            for (size_t bb=0;bb<k;bb++) for (size_t a=0;a<k;a++) d(at+bb,at+a)=(sh.norm[a]/sh.norm[bb])*b(bb,a);
            at+=k;
        }
        D.push_back(std::move(d));
    }
    return D;
}

} //namespace
