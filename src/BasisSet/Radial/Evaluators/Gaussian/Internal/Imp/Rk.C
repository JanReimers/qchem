// File: Gaussian::Rk.C  2 electron Charge distribution of Gaussian orbitals. 
module;
#include <cassert>
module qchem.BasisSet.Radial.Evaluators.Gaussian.Internal.Rk; 
import std.compat;
import qchem.Math.GaussianSlater;   // SlaterHalves: the one Gaussian R^k kernel (D-RK-ONCE)
import qchem.Blaze;

using std::cout;
using std::endl;

namespace qchem::Gaussian
{
//
//  Ranges:  
//    0 <= k <= 2LMax  in steps of 2
//    1 <= Lab_p=0.5*(la+lb+2+k) <= 2LMax+1
//    0 <= Lcd_m=0.5*(lc+ld  -k) <=  LMax
//    0 <= Lab_m=0.5*(la+lb  -k) <= 2LMax+1
//    1 <= Lcd_p=0.5*(lc+ld+2+k) <=  LMax
//
//  The look-up tables come from Math::SlaterHalves (its declaration carries the derivation).
//
RkEngine::RkEngine(double _eab, double _ecd, size_t _LMax)
 : eab(_eab), ecd(_ecd), itsLMax(_LMax), Iab(itsLMax+1,2*itsLMax+2,0.0), Icd(itsLMax+1,2*itsLMax+2,0.0)
{
    // Column m (1..2LMax+1) of Iab is the s<r half with ab OUTSIDE, for outer powers b=n+1 (row n): Math::SlaterHalves, the one Gaussian
    // R^k kernel (CleanCode D-RK-ONCE); Icd the same with cd outside.  Column 0 is never read (m >= 1: every density carries r^2).
    for (size_t m=1;m<Iab.columns();m++)
    {
        const rvec_t hab=Math::SlaterHalves(eab, ecd, int(m), int(itsLMax+1));
        const rvec_t hcd=Math::SlaterHalves(ecd, eab, int(m), int(itsLMax+1));
        for (size_t n=0;n<=itsLMax;n++) { Iab(n,m)=hab[n]; Icd(n,m)=hcd[n]; }
    }
}

double RkEngine::DirectR0  (size_t la,size_t lc) const
{
    assert(la<=itsLMax);
    assert(lc<=itsLMax);
    size_t Lab_p=la+1; // (la+lb+2)/2 
    size_t Lcd_m=lc;   // (lc+ld)/2   
    size_t Lab_m=la;   // (la+lb)/2   
    size_t Lcd_p=lc+1; // (lc+ld+2)/2
    //cout << "Lab_m Lcd_m Lab_p Lcd_p" << Lab_m << " " << Lcd_m << " " << Lab_p << " " << Lcd_p << endl;
    //cout << "Iab Icd = " << Iab(Lab_m,Lcd_p) << " " << Icd(Lcd_m,Lab_p) << endl;
    return Iab(Lab_m,Lcd_p)+Icd(Lcd_m,Lab_p);
}


double RkEngine::DirectRk  (size_t la,size_t lc, const rvec11_t& Ak) const
{
    assert(la<=itsLMax);
    assert(lc<=itsLMax);
    double ret(0.0);
    for (size_t k=0;k<=2*std::min(la,lc);k+=2)
    {
        size_t Lab_p=la+1+k/2; 
        size_t Lcd_m=lc-k/2; 
        size_t Lab_m=la-k/2; 
        size_t Lcd_p=lc+1+k/2;
        //cout << la << " " << lc << " " << k << " " << Lab_p << " " << Lcd_p << endl;
        ret+=(Iab(Lab_m,Lcd_p)+Icd(Lcd_m,Lab_p))*Ak[k];
    }
    return ret;
}

double RkEngine::ExchangeRk(size_t la,size_t lb, const rvec11_t& Ak) const
{
    assert(la<=itsLMax);
    assert(lb<=itsLMax);
    size_t kmin=std::abs((int)la-(int)lb);
    size_t kmax=la+lb;
    double ret(0.0);
    for (size_t k=kmin;k<=kmax;k+=2)
    {
        assert((la+lb+k)%2==0);
        size_t Lab_p=(la+lb+k)/2+1; 
        size_t Lcd_m=(la+lb-k)/2; 
        size_t Lab_m=(la+lb-k)/2; 
        size_t Lcd_p=(la+lb+k)/2+1;

        ret+=(Iab(Lab_m,Lcd_p)+Icd(Lcd_m,Lab_p))*Ak[k]; //(2*k+1)???
    }
    return ret;
}

size_t RkEngine::RAMsize() const
{
    return blazem::size(Iab)+blazem::size(Icd);
}

} //namespace

