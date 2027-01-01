// File: Symmetry/Atom/Internal/AngularIntegrals.C  Handle the angular part of 2-electron ERIs

//! \brief qchem.Symmetry.Atom.Internal.AngularIntegrals: the angular factors \f$A_k\f$ of two whole levels \f$l\f$, or of one \f$m_l\f$ in each.
//! \ingroup qcSymmetry
//!
//! \ref SymmetryAngularCoupling_usage "AngularCoupling" takes the means over lists of \f$m_l\f$, and is what other libraries ask.
export module qchem.Symmetry.Atom.Internal.AngularIntegrals;
import qchem.Types;

export namespace qchem::AngularIntegrals
{
    double Exchange(int k,int la,int lb);
    double Direct  (int k,int la,int lc,int ma,int mc);            
    double Exchange(int k,int la,int lb,int ma,int mb);            

    rvec11_t Direct  (int la,int lc);            
    rvec11_t Exchange(int la,int lb);            
    rvec11_t Direct  (int la,int lc,int ma,int mc);            
    rvec11_t Exchange(int la,int lb,int ma,int mb);            

};
