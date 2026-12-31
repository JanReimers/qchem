// File: Symmetry/Imp/SymmetryRelatedAtoms.C  The mean over a group of one expansion in spherical harmonics per atom.
module qchem.Symmetry.SymmetryRelatedAtoms;
import std.compat;
import qchem.Parallel;   // OuterFor: each atom writes only its own coefficients
import qchem.NanMax;     // a NaN residual must not read as zero

namespace qchem::Symmetry
{

namespace
{
//! Solve the symmetric positive definite \a A (n x n, row-major) X = B for the n x m \a B in place, by Cholesky.  THROWS on a non-positive pivot.
void CholeskySolve(std::vector<double> A, std::vector<double>& B, size_t n, size_t m)
{
    for (size_t j=0; j<n; j++)
    {
        double d=A[j*n+j];
        for (size_t k=0; k<j; k++) d-=A[j*n+k]*A[j*n+k];
        if (!(d>0.0)) throw std::logic_error("SymmetryRelatedAtoms::MakeExpansionAverage: the harmonics are not independent (a singular normal matrix)");
        A[j*n+j]=std::sqrt(d);
        for (size_t i=j+1; i<n; i++)
        {
            double s=A[i*n+j];
            for (size_t k=0; k<j; k++) s-=A[i*n+k]*A[j*n+k];
            A[i*n+j]=s/A[j*n+j];
        }
    }
    for (size_t c=0; c<m; c++)
    {
        for (size_t i=0; i<n; i++)
        {
            double s=B[i*m+c];
            for (size_t k=0; k<i; k++) s-=A[i*n+k]*B[k*m+c];
            B[i*m+c]=s/A[i*n+i];
        }
        for (size_t i=n; i-- >0;)
        {
            double s=B[i*m+c];
            for (size_t k=i+1; k<n; k++) s-=A[k*n+i]*B[k*m+c];
            B[i*m+c]=s/A[i*n+i];
        }
    }
}

//! Unit vectors in general position (a Fibonacci sphere).  Not the directions of a quadrature rule: a small rule has too few, and its own symmetry makes the harmonics of
//! high l dependent on it.
rvec3vec_t GenericDirections(size_t n)
{
    rvec3vec_t u(n);
    for (size_t d=0; d<n; d++)
    {
        const double z=1.0-(2.0*d+1.0)/double(n), rho=std::sqrt(1.0-z*z), phi=d*std::numbers::pi*(3.0-std::sqrt(5.0));
        u[d]=rvec3_t(rho*std::cos(phi),rho*std::sin(phi),z);
    }
    return u;
}

//! What the function of \c MakeExpansionAverage keeps.
struct ExpansionAverage
{
    int lMax;
    std::vector<std::vector<size_t>>              image;   //!< per operation, the atom it takes each atom to
    std::vector<std::vector<std::vector<double>>> D;       //!< per operation and l, D^l as a (2l+1)^2 row-major block

    void operator()(SymmetryRelatedAtoms::expansions_t& c) const;
};

void ExpansionAverage::operator()(SymmetryRelatedAtoms::expansions_t& c) const
{
    const size_t nA=image.front().size(), nLM=size_t(lMax+1)*(lMax+1);
    if (c.size()!=nA)
        throw std::invalid_argument("the average of expansions: "+std::to_string(c.size())+" expansions for "+std::to_string(nA)+" atoms");
    for (const auto& one : c)
        if (one.size()!=c.front().size() || one.size()%nLM!=0)
            throw std::invalid_argument("the average of expansions: "+std::to_string(one.size())+" coefficients, not whole rows of "+std::to_string(nLM)+", the same for every atom");
    const size_t nRow=c.front().size()/nLM;
    const double inv=1.0/double(image.size());
    SymmetryRelatedAtoms::expansions_t out(nA,std::vector<double>(nRow*nLM,0.0));
    OuterFor(nA, [&](size_t a)
    {
        for (size_t k=0; k<image.size(); k++)
        {
            const std::vector<double>& src=c[image[k][a]];
            for (int l=0; l<=lMax; l++)
            {
                const size_t n=2*l+1, o=size_t(l)*l;
                const std::vector<double>& Dl=D[k][l];
                for (size_t i=0; i<nRow; i++)
                {
                    const double* in=&src[i*nLM+o];
                    double* to=&out[a][i*nLM+o];
                    for (size_t m=0; m<n; m++)
                        for (size_t mp=0; mp<n; mp++) to[mp]+=Dl[m*n+mp]*in[m];   // D^T in
                }
            }
        }
        for (double& x : out[a]) x*=inv;
    });
    c=std::move(out);
}
} //anonymous namespace

std::function<void(SymmetryRelatedAtoms::expansions_t&)>
SymmetryRelatedAtoms::MakeExpansionAverage(int lMax, const std::function<rvec_t(const rvec3_t&)>& harmonics) const
{
    if (lMax<0) throw std::invalid_argument("SymmetryRelatedAtoms::MakeExpansionAverage: lMax must not be negative");
    const std::vector<rmat3_t>& W=Rotations();
    const size_t nLM=size_t(lMax+1)*(lMax+1);
    auto Y=[&](const rvec3_t& u)
    {
        rvec_t y=harmonics(u);
        if (y.size()!=nLM)
            throw std::invalid_argument("SymmetryRelatedAtoms::MakeExpansionAverage: "+std::to_string(y.size())+" harmonics for lMax "+std::to_string(lMax));
        return y;
    };
    auto average=std::make_shared<ExpansionAverage>();   // shared: a copy of the function copies no matrix
    average->lMax=lMax;
    average->image.assign(W.size(), std::vector<size_t>(NumAtoms()));
    for (size_t k=0; k<W.size(); k++) for (size_t a=0; a<NumAtoms(); a++) average->image[k][a]=ImageOf(k,a);
    average->D.assign(W.size(), std::vector<std::vector<double>>(lMax+1));

    const rvec3vec_t dirs=GenericDirections(2*nLM);        // twice as many as unknowns: the residual below is then a check
    const size_t nD=dirs.size();
    std::vector<rvec_t> yU(nD), yW(nD);
    for (size_t d=0; d<nD; d++) yU[d]=Y(dirs[d]);
    for (size_t k=0; k<W.size(); k++)
    {
        for (size_t d=0; d<nD; d++) yW[d]=Y(W[k]*dirs[d]);
        for (int l=0; l<=lMax; l++)
        {
            const size_t n=2*l+1, o=size_t(l)*l;
            // Rows d: A_d = Y_l(u_d), B_d = Y_l(W u_d) = A_d D^T.  Normal equations (A^T A) D^T = A^T B.
            std::vector<double> AtA(n*n,0.0), AtB(n*n,0.0);
            for (size_t d=0; d<nD; d++)
                for (size_t i=0; i<n; i++)
                    for (size_t j=0; j<n; j++) {AtA[i*n+j]+=yU[d][o+i]*yU[d][o+j]; AtB[i*n+j]+=yU[d][o+i]*yW[d][o+j];}
            CholeskySolve(AtA,AtB,n,n);   // AtB now holds D^T
            std::vector<double>& D=average->D[k][l];
            D.assign(n*n,0.0);
            for (size_t i=0; i<n; i++) for (size_t j=0; j<n; j++) D[i*n+j]=AtB[j*n+i];
            double res=0.0;
            for (size_t d=0; d<nD; d++)
                for (size_t i=0; i<n; i++)
                {
                    double s=0.0;
                    for (size_t j=0; j<n; j++) s+=D[i*n+j]*yU[d][o+j];
                    res=NanMax(res,std::fabs(s-yW[d][o+i]));
                }
            if (!(res<1e-9))
                throw std::logic_error("SymmetryRelatedAtoms::MakeExpansionAverage: Y_l(W u) is not D^l Y_l(u) (residual "+std::to_string(res)
                                       +" at l="+std::to_string(l)+"): the harmonics given are not a whole l, or W is not a rotation");
        }
    }
    return [average](expansions_t& c) {(*average)(c);};
}

} //namespace
