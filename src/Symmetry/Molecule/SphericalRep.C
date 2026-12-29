// File: Symmetry/Molecule/SphericalRep.C

//! \brief qchem.Symmetry.Molecule.SphericalRep: how the real spherical harmonics of one \f$l\f$ mix under a rotation.
//! \ingroup qcSymmetry
//!
//! Each harmonic is a sum of \f$x^ay^bz^c\f$ with the coefficients \f$C\f$, and a rotation takes harmonics of one \f$l\f$ to harmonics of the same \f$l\f$.  So the matrix follows
//! exactly from that of the \f$x^ay^bz^c\f$ (\ref SymmetryCartesianRep_usage "CartesianLMultipletRep"):
//! \f[ D_{sph} = (C C^{\mathsf T})^{-1} C\, D_{cart}\, C^{\mathsf T}. \f]
//! The caller gives the coefficients, in the order its basis uses.
//!
//! \anchor SymmetrySphericalRep_usage
//! \par Usage
//! \include Symmetry/examples/SphericalRep.C
export module qchem.Symmetry.Molecule.SphericalRep;
import std.compat;
export import qchem.Symmetry.Molecule.CartesianRep;   // IVec3(=Monomial), CartesianLMultipletRep, LMultipletRep; re-exports qcMath Angular

export namespace qchem::Symmetry::Molecule
{

//! The harmonics, each as a list of terms (exponents, coefficient), in the basis's own order of \f$m\f$.  A factor common to one harmonic does not matter.
using qchem::Math::CartTerm;
using HarmonicC2S = qchem::Math::HarmonicC2S;

//! \brief The \f$2l+1\f$ real spherical harmonics of one \f$l\f$.
class SphericalLMultipletRep : public LMultipletRep
{
public:
    explicit SphericalLMultipletRep(HarmonicC2S c2s) : itsC2S(std::move(c2s)) {}
    virtual size_t nComponents() const override {return itsC2S.size();}
    virtual rmat_t Rep(const rmat3_t& R) const override;
    //! The degree of the first term; all terms have the same.
    virtual int    L() const override
    {return (itsC2S.empty()||itsC2S[0].empty()) ? 0 : itsC2S[0][0].p.n+itsC2S[0][0].p.l+itsC2S[0][0].p.m;}
private:
    HarmonicC2S itsC2S;
};

} //namespace
