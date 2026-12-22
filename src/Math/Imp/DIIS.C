// File: Math/Imp/DIIS.C  The DIIS bordered-system bodies (moved out of the interface, qcMath review M6).
module qchem.Math.DIIS;

namespace qchem::Math::DIIS
{

rsmat_t Bordered(const rsmat_t& B)
{
    size_t n=B.rows();
    rsmat_t Bb=blazem::zero<double>(n+1);
    for (size_t i=0;i<n;++i)
    {
        Bb(i,n)=1.0;                             // the border of 1 (symmetric storage mirrors Bb(n,i))
        for (size_t j=i;j<n;++j) Bb(i,j)=B(i,j); // B in the top-left (upper triangle; rsmat_t is symmetric)
    }
    return Bb;                                   // Bb(n,n)=0 already
}

double MinSV(const rsmat_t& Bb)
{
    rvec_t s; rmat_t U,Vt;
    blazem::svd(Bb,U,s,Vt);
    return s[s.size()-1];
}

rvec_t Coefficients(const rsmat_t& Bb)
{
    size_t N=Bb.rows();                          // n+1
    rvec_t rhs(N,0.0); rhs[N-1]=1.0;             // [0,…,0,1]
    rvec_t c=blazem::solve(Bb,rhs);
    return blazem::subvector(c,0,N-1);           // the n coefficients c (drop λ)
}

} //namespace
