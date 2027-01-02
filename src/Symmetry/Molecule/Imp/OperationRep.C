// File: Symmetry/Imp/OperationRep.C  Whole-basis operation rep: where the centres go, and how the functions of each seed turn.
module qchem.Symmetry.Molecule.OperationRep;
import std.compat;

namespace qchem::Symmetry::Molecule
{

rmat_t BuildOperationRep(const SeedList& seeds, const rmat3_t& R, const rvec3_t& origin, double tol)
{
    return BuildOperationRep(seeds, SymOp{R, origin-R*origin}, tol);   // the rotation about the origin given
}

rmat_t BuildOperationRep(const SeedList& seeds, const SymOp& g, double tol)
{
    rmat_t M(seeds.NumFunctions(), seeds.NumFunctions(), 0.0);
    const double tol2=tol*tol;
    for (size_t i=0;i<seeds.NumSeeds();i++)
    {
        const AnalyticSeed& from=seeds[i];
        const rvec3_t image=g.W*from.Centre()+g.tau;
        size_t j=0;
        for (;j<seeds.NumSeeds();j++)
            if (seeds[j].Kind()==from.Kind())
            {
                const rvec3_t d=seeds[j].Centre()-image;
                if (d*d<=tol2) break;
            }
        // A throw, not an assert: a basis that had lost one site's functions read past the list's end in Release.
        if (j==seeds.NumSeeds()) throw std::logic_error("BuildOperationRep: a seed has no image under the op -- it is not a symmetry of this basis");
        const rmat_t  D=from.Angular().Rep(g.W);   // D(b,a), of the functions without their norms
        const rvec_t& N=from.Norms();
        const rvec_t& Nj=seeds[j].Norms();
        for (size_t a=0;a<D.columns();a++) for (size_t b=0;b<D.rows();b++) M(seeds.First(j)+b, seeds.First(i)+a)=(N[a]/Nj[b])*D(b,a);
    }
    return M;
}

std::vector<rmat_t> BuildOnSiteRep(const SeedList& seeds, const std::vector<rmat3_t>& ops)
{
    std::vector<rmat3_t> R=ops; if (R.empty()) R.push_back(rmat3_t(1.0,0,0, 0,1.0,0, 0,0,1.0));
    std::vector<rmat_t> matrices;
    for (const rmat3_t& r : R)
    {
        rmat_t M(seeds.NumFunctions(), seeds.NumFunctions(), 0.0);
        for (size_t i=0;i<seeds.NumSeeds();i++)
        {
            const rmat_t  D=seeds[i].Angular().Rep(r);
            const rvec_t& N=seeds[i].Norms();
            for (size_t a=0;a<D.columns();a++) for (size_t b=0;b<D.rows();b++) M(seeds.First(i)+b, seeds.First(i)+a)=(N[a]/N[b])*D(b,a);   // as in BuildOperationRep
        }
        matrices.push_back(std::move(M));
    }
    return matrices;
}

} //namespace
