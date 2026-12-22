// File: BasisSet/Radial/Evaluators/Slater/Internal/Imp/Rk.C  Slater integrals for radial Slater functions.
module;
#include <cassert>
module qchem.BasisSet.Radial.Evaluators.Slater.Internal.Rk; 
import std.compat;
import qchem.BasisSet.Radial.Internal.PascalTriangle;
import qchem.Blaze;

namespace qchem::Slater
{
//
//  Ranges:  
//    0 <= k <= 2LMax  in steps of 2
//    3 <= Lab_p=la+lb+3+k <= 4LMax+3
//    1 <= Lcd_m=lc+ld+1-k <= 2LMax+1
//    3 <= Lab_m=la+lb+1-k <= 4LMax+3
//    1 <= Lcd_p=lc+ld+3+k <= 2LMax+1
//
//  Build up the derivative look up tables.
//
RkEngine::RkEngine(double _eab, double _ecd, size_t _LMax)
 : eab(_eab), ecd(_ecd), itsLMax(_LMax), Iab(2*itsLMax+2,4*itsLMax+4,0.0), Icd(2*itsLMax+2,4*itsLMax+4,0.0)
 {
    // The loops below index qchem::Fact up to (4*LMax+3)-1 (the L2 loop) and 2*LMax+1 (fk's k): checked HERE, once, and thrown --
    // a raw table read past NMax is garbage in Release (CLAUDE.md "Where to check"; qcMath review M4).
    if (4*itsLMax+2 > size_t(qchem::NMax))
        throw std::out_of_range("Slater::RkEngine: LMax="+std::to_string(itsLMax)+" needs factorials to "+std::to_string(4*itsLMax+2)
                                +", past the table's NMax="+std::to_string(qchem::NMax));
    rvec_t f(2*itsLMax+1,0.0);
    const PascalTriangle& c1(PascalTriangle::thePascalTriangle); //Binomial coefficients.
    double eabcd=eab+ecd;
    for (size_t L2:iv_t(3,4*itsLMax+4))
    {
        double fL2=qchem::Fact[L2-1]; //(L2-1)!
        for (auto ik:iv_t(0,2*itsLMax+1)) f[ik]=fk(eab,eabcd,ik,L2);
        Iab(0,L2)=fL2/(eab*pow(eabcd,L2)); //This is what gets differentiated.
        for (size_t ik=1;ik<=2*itsLMax+1;ik++)
            for (size_t jk=0;jk<=ik-1;jk++)
                Iab(ik,L2)+=c1(ik-1,jk)*Iab(jk,L2)*f[ik-1-jk];  
            
        for (auto ik:iv_t(0,2*itsLMax+1)) f[ik]=fk(ecd,eabcd,ik,L2);
        Icd(0,L2)=fL2/(ecd*pow(eabcd,L2)); //This is what gets differentiated.
        for (size_t ik=1;ik<=2*itsLMax+1;ik++)
            for (size_t jk=0;jk<=ik-1;jk++)
                Icd(ik,L2)+=c1(ik-1,jk)*Icd(jk,L2)*f[ik-1-jk];  
    }
        
 }
 
 double RkEngine::fk(double a, double ab, size_t k,size_t n)
{
    assert(n>0);
    assert(k>=0);
    assert(k<=qchem::NMax);
    return qchem::Fact[k]*(n/pow(ab,k+1)+1/pow(a,k+1));
}

double RkEngine::DirectR0  (size_t la,size_t lc) const
{
    assert(la<=itsLMax);
    assert(lc<=itsLMax);
    size_t Lab_p=2*la+3; // first term r_1^2
    size_t Lcd_m=2*lc+1; // first term r_2
    size_t Lab_m=2*la+1; // second term r_1
    size_t Lcd_p=2*lc+3; // second term r_2^2
    //cout << la << " " << lc << " " << k << " " << Lab_p << " " << Lcd_p << endl;
    return (Iab(Lab_m,Lcd_p)+Icd(Lcd_m,Lab_p));
}


double RkEngine::DirectRk  (size_t la,size_t lc, const rvec11_t& Ak) const
{
    assert(la>=0);
    assert(lc>=0);
    assert(la<=itsLMax);
    assert(lc<=itsLMax);
    double ret(0.0);
    for (size_t k=0;k<=2*std::min(la,lc);k+=2)
    {
        size_t Lab_p=2*la+3+k; // first term r_1^2
        size_t Lcd_m=2*lc+1-k; // first term r_2
        size_t Lab_m=2*la+1-k; // second term r_1
        size_t Lcd_p=2*lc+3+k; // second term r_2^2
        //cout << la << " " << lc << " " << k << " " << Lab_p << " " << Lcd_p << endl;
        ret+=(Iab(Lab_m,Lcd_p)+Icd(Lcd_m,Lab_p))*Ak[k];
    }
    return ret;
}

double RkEngine::ExchangeRk(size_t la,size_t lb, const rvec11_t& Ak) const
{
    assert(la>=0);
    assert(lb>=0);
    assert(la<=itsLMax);
    assert(lb<=itsLMax);
    size_t kmin=abs((int)la-(int)lb);
    size_t kmax=la+lb;
    double ret(0.0);
    for (size_t k=kmin;k<=kmax;k+=2)
    {
        size_t Lab_p=la+lb+3+k; // first term r_1^2
        size_t Lcd_m=la+lb+1-k; // first term r_2
        size_t Lab_m=la+lb+1-k; // second term r_1
        size_t Lcd_p=la+lb+3+k; 
        ret+=(Iab(Lab_m,Lcd_p)+Icd(Lcd_m,Lab_p))*Ak[k]; //(2*k+1)???
    }
    return ret;
}

size_t RkEngine::RAMsize() const
{
    return blazem::size(Iab)+blazem::size(Icd);
}

} //namespace