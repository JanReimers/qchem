// File: BasisSet/Radial/Evaluators/Slater/Internal/Imp/Rk.C  Slater integrals for radial Slater functions.
module;
#include <cassert>
module qchem.BasisSet.Radial.Evaluators.Slater.Internal.Rk; 
import std.compat;
import qchem.Math.Rk_Slater;   // Rk_SlaterHalves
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
//  The look-up tables come from Math::Rk_SlaterHalves (its declaration carries the derivation).
//
RkEngine::RkEngine(double _eab, double _ecd, size_t _LMax)
 : eab(_eab), ecd(_ecd), itsLMax(_LMax), Iab(2*itsLMax+2,4*itsLMax+4,0.0), Icd(2*itsLMax+2,4*itsLMax+4,0.0)
{
    // Column L (3..4LMax+3) of Iab is the s<r half with ab OUTSIDE and the inner power q=L-1, for outer powers p = the row; Icd the
    // same with cd outside.  Columns below 3 are never read: every density carries r^2.
    for (size_t L=3;L<Iab.columns();L++)
    {
        const rvec_t hab=Math::Rk_SlaterHalves(eab, ecd, int(L-1), int(Iab.rows()-1));
        const rvec_t hcd=Math::Rk_SlaterHalves(ecd, eab, int(L-1), int(Icd.rows()-1));
        for (size_t p=0;p<Iab.rows();p++) { Iab(p,L)=hab[p]; Icd(p,L)=hcd[p]; }
    }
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
