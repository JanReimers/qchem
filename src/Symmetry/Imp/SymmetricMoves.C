// File: Symmetry/Imp/SymmetricMoves.C  The average over a group is a projector: what it keeps is what has the symmetry.
module qchem.Symmetry.SymmetricMoves;
import std.compat;
import qchem.Blaze;      // eigen
import qchem.Vector3D;

namespace qchem::Symmetry
{

namespace
{
rhmat_t Zero(size_t n) {rhmat_t P(n); for (size_t i=0;i<n;++i) for (size_t j=i;j<n;++j) P(i,j)=0.0; return P;}

//! An orthonormal basis (columns) of what the average \a P over a group keeps.  The average of a group has the eigenvalues 0 and 1 alone; anything between says that the
//! operations are no group.  The margin is wide on purpose: a cell found symmetric within a loose tolerance is a little off, a missing operation is far off.
rmat_t Kept(const rhmat_t& P, const char* who)
{
    rvec_t w; rmat_t U;
    blazem::eigen(P, w, U);
    std::vector<size_t> ones;
    for (size_t e=0;e<w.size();++e)
    {
        if (!(std::fabs(w[e])<0.01 || std::fabs(w[e]-1.0)<0.01))
            throw std::logic_error(std::string(who)+": the operations are not a group of rotations and reflections (their average has the eigenvalue "+std::to_string(w[e])+")");
        if (w[e]>0.5) ones.push_back(e);
    }
    rmat_t K(P.rows(), ones.size());
    for (size_t c=0;c<ones.size();++c) for (size_t i=0;i<P.rows();++i) K(i,c)=U(i,ones[c]);
    return K;
}

//! An orthonormal basis of the symmetric 3x3 matrices: e_i e_iᵀ, and (e_i e_jᵀ + e_j e_iᵀ)/√2.
std::vector<rmat3_t> SymmetricBasis()
{
    const rmat3_t zero(0,0,0, 0,0,0, 0,0,0);
    std::vector<rmat3_t> B;
    for (int i=0;i<3;++i) { rmat3_t m=zero; m(i,i)=1.0; B.push_back(m); }
    for (int i=0;i<3;++i) for (int j=i+1;j<3;++j) { rmat3_t m=zero; m(i,j)=m(j,i)=1.0/std::sqrt(2.0); B.push_back(m); }
    return B;
}
double Dot(const rmat3_t& a, const rmat3_t& b) {double s=0; for (int i=0;i<3;++i) for (int j=0;j<3;++j) s+=a(i,j)*b(i,j); return s;}
}

// An atom's own displacements u are those that the rotations which leave it in place keep; they are the free x, y, z of its Wyckoff position.  The related atoms follow:
// atom b moves by R_b u, with R_b the rotation from the representative to b, and 1/√m makes the column's length 1 for m related atoms.
rmat_t SymmetricDisplacements(const SymmetryRelatedAtoms& atoms)
{
    const size_t N=atoms.NumAtoms();
    std::vector<rvec_t> columns;
    for (size_t a=0;a<N;++a)
    {
        if (atoms.RepresentativeOf(a)!=a) continue;
        std::vector<size_t> related;
        for (size_t b=a;b<N;++b) if (atoms.RepresentativeOf(b)==a) related.push_back(b);
        const std::vector<rmat3_t> about=atoms.RotationsAbout(a);
        rhmat_t P=Zero(3);
        for (const rmat3_t& R : about) for (size_t i=0;i<3;++i) for (size_t j=i;j<3;++j) P(i,j)+=0.5*(R(i,j)+R(j,i));
        for (size_t i=0;i<3;++i) for (size_t j=i;j<3;++j) P(i,j)/=double(about.size());
        const rmat_t U=Kept(P, "SymmetricDisplacements");
        const double scale=1.0/std::sqrt(double(related.size()));
        for (size_t e=0;e<U.columns();++e)
        {
            const rvec3_t u(U(0,e), U(1,e), U(2,e));
            rvec_t col(3*N, 0.0);
            for (const size_t b : related)
            {
                const rvec3_t d=atoms.RotationFromRepresentative(b)*u;
                col[3*b]=scale*d.x; col[3*b+1]=scale*d.y; col[3*b+2]=scale*d.z;
            }
            columns.push_back(col);
        }
    }
    rmat_t J(3*N, columns.size());
    for (size_t c=0;c<columns.size();++c) for (size_t i=0;i<3*N;++i) J(i,c)=columns[c][i];
    // Orthonormal by construction, unless a rotation is not orthogonal: a cell that the operations do not keep.
    const rmat_t JtJ=blazem::trans(J)*J;
    for (size_t i=0;i<JtJ.rows();++i) for (size_t j=0;j<JtJ.columns();++j)
        if (!(std::fabs(JtJ(i,j)-(i==j ? 1.0 : 0.0))<=1e-8))
            throw std::logic_error("SymmetricDisplacements: the operations do not keep the shape of the cell (the displacements are not orthonormal, off by "
                                   +std::to_string(JtJ(i,j)-(i==j))+")");
    return J;
}

// The average of E -> R E Rᵀ over the group, as a 6x6 matrix on the symmetric matrices.
std::vector<rmat3_t> SymmetricStrains(const std::vector<rmat3_t>& rotations)
{
    if (rotations.empty()) throw std::invalid_argument("SymmetricStrains: no operations; a structure without symmetry has the identity");
    const std::vector<rmat3_t> B=SymmetricBasis();
    rhmat_t P=Zero(6);
    for (const rmat3_t& R : rotations)
        for (size_t n=0;n<6;++n)
        {
            const rmat3_t moved=R*B[n]*Transpose(R);
            for (size_t m=0;m<=n;++m) P(m,n)+=Dot(B[m], moved)/double(rotations.size());
        }
    const rmat_t U=Kept(P, "SymmetricStrains");
    std::vector<rmat3_t> strains;
    for (size_t e=0;e<U.columns();++e)
    {
        rmat3_t E(0,0,0, 0,0,0, 0,0,0);
        for (size_t m=0;m<6;++m) E+=U(m,e)*B[m];
        strains.push_back(E);
    }
    return strains;
}

} // namespace qchem::Symmetry
