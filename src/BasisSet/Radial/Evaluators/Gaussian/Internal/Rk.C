// File: BasisSet/Radial/Evaluators/Gaussian/Internal/Rk.C  Slater inrtegrals for radial Gaussian functions. 
//! \file BasisSet/Radial/Evaluators/Gaussian/Internal/Rk.C
//! \brief Slater inrtegrals for radial Gaussian functions.
//! \ingroup qcRadial_BS
module;
export module qchem.BasisSet.Radial.Evaluators.Gaussian.Internal.Rk; 
export import qchem.BasisSet.Radial.Evaluators.Internal.Rk;

export namespace qchem::Gaussian
{
//
// Store exponents and the two half-integral tables for a 4 electron charge distribution ab|cd formed from a product of Gaussian
// orbitals: a cache over Math::Rk_GaussianHalves (the one Gaussian R^k kernel, CleanCode D-RK-ONCE), Iab with ab outside, Icd with cd.
// eab = ea + eb
// ecd = ec + ed
//
class RkEngine : public virtual Rk
{
public:
    RkEngine(double eab, double ecd, size_t LMax);
    virtual double DirectR0  (size_t la,size_t lc) const; //R_0(la,la,lc,lc);
    virtual double DirectRk  (size_t la,size_t lc,const rvec11_t& Ak) const; //sum{k,A_k*R_k(la,la,lc,lc)};
    virtual double ExchangeRk(size_t la,size_t lb,const rvec11_t& Ak) const; //sum{k,A_k*R_k(la,lb,la,lb)};

    virtual size_t RAMsize() const;
private:
    double eab, ecd;
    size_t itsLMax;
    rmat_t Iab,Icd; //Half-integral tables: (n, m) = H_{n+1}(m), the outer density first.
};

};
