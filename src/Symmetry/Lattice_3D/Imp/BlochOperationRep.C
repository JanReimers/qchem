// File: Symmetry/Lattice_3D/Imp/BlochOperationRep.C  Where the centres go x angular rep x Bloch phase.
module qchem.Symmetry.Lattice_3D.BlochOperationRep;
import std.compat;
import qchem.Constants;   // π
import qchem.Matrix3D;

namespace qchem::Symmetry::Lattice_3D
{

rvec3_t ImageOfK(const SymOp& g, const rvec3_t& kFrac)
{
    return Transpose(Invert(g.W))*kFrac;
}

dcmplx BlochPhase(const rvec3_t& kFrac, const ivec3_t& n, bool trim)
{
    if (trim)
    {
        const long p = std::lround(2.0*kFrac.x)*n.x + std::lround(2.0*kFrac.y)*n.y
                     + std::lround(2.0*kFrac.z)*n.z;
        return dcmplx((p & 1L) ? -1.0 : 1.0, 0.0);
    }
    const double kn=kFrac.x*n.x + kFrac.y*n.y + kFrac.z*n.z;
    return std::exp(dcmplx(0.0, 2.0*π*kn));
}

mat_t<dcmplx> BuildBlochOperationRep(const SeedList& seeds, const rmat3_t& A,
                                     const SymOp& g, const rvec3_t& kFrac, double tol, bool trim)
{
    const rmat3_t Ainv=Invert(A);
    const rmat3_t Wc  =A*g.W*Ainv;                 // the Cartesian rotation the angular reps act with
    const rvec3_t  kp  =ImageOfK(g, kFrac);
    const double   twoPi=8.0*std::atan(1.0);

    mat_t<dcmplx> M(seeds.NumFunctions(), seeds.NumFunctions(), dcmplx(0.0));

    for (size_t i=0;i<seeds.NumSeeds();i++)
    {
        const AnalyticSeed& from=seeds[i];
        const rvec3_t y=g.W*(Ainv*from.Centre())+g.tau;  // the image centre, fractional
        rvec3_t t(0,0,0);
        size_t j=0;
        for (;j<seeds.NumSeeds();j++)
        {
            if (seeds[j].Kind()!=from.Kind()) continue;
            const rvec3_t d=y-Ainv*seeds[j].Centre();
            const rvec3_t n(std::round(d.x), std::round(d.y), std::round(d.z));
            const rvec3_t r=A*(d-n);                // Cartesian miss, modulo the lattice
            if (r*r<=tol*tol) {t=n; break;}
        }
        if (j==seeds.NumSeeds()) throw std::runtime_error("BuildBlochOperationRep: a seed has no image under the op -- it is not a "
                                                          "symmetry of this basis on this cell");
        // e^{-2 pi i k'.t}: exact parity at a TRIM block (its functions' own realification), the transcendental form elsewhere.
        const dcmplx phase=trim ? BlochPhase(kp, ivec3_t(-std::lround(t.x), -std::lround(t.y), -std::lround(t.z)), true)
                                : std::polar(1.0, -twoPi*(kp*t));
        const rmat_t  D=from.Angular().Rep(Wc);
        const rvec_t& N=from.Norms();
        const rvec_t& Nj=seeds[j].Norms();
        for (size_t a=0;a<D.columns();a++)
            for (size_t b=0;b<D.rows();b++)
                M(seeds.First(j)+b, seeds.First(i)+a)=phase*((N[a]/Nj[b])*D(b,a));
    }
    return M;
}

} //namespace
