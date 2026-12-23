// File: TOrbitalImp.C  Implementation of an orbital.
//! \file Orbitals/Internal/TOrbital.C
//! \brief Implementation of an orbital.
//! \ingroup qcOrbitals
export module qchem.Orbitals.Internal.OrbitalImp;
import std.compat;
import qchem.Orbitals;
import qchem.Orbitals.Types;
import qchem.Symmetry.Orbital;

export namespace qchem::Orbitals
{

class OrbitalImp
    : public virtual Orbital
{
public:
    OrbitalImp();
    OrbitalImp(double e,const Orbital_QNs&);

    virtual int    GetDegeneracy(       ) const;
    virtual bool   IsOccupied   (       ) const;
    virtual double GetOccupation(       ) const;
    virtual void   Empty        (       )      ;
    virtual double TakeElectrons(double )      ;
    virtual void   SetOccupation(double )      ;
    virtual double GetEigenEnergy () const;
    virtual Orbital_QNs GetQNs         () const;
    virtual std::string GetLabel       () const; //A text version of the QNs.

    virtual std::ostream& Write(std::ostream&) const;

private:
    double itsEigenEnergy;
    double itsOccupation;
    Orbital_QNs itsQNs;
};

template <class T> class TOrbitalImp
    : public virtual TOrbital<T>
    , protected      OrbitalImp  
{
public:
    TOrbitalImp() {};
    TOrbitalImp(const tobs_t<T>*,const vec_t<T>& C, const vec_t<T>& CPrime, double e, const Orbital_QNs&);

    virtual void   AddDensityMatrix(hmat_t<T>& D, hmat_t<T>& DPrime) const;
    virtual const vec_t<T>& GetCoeffPrime() const [[clang::lifetimebound]] {return itsCoeffPrime;}
    virtual const vec_t<T>& GetCoeff     () const [[clang::lifetimebound]] {return itsCoeff;}

    virtual T         operator()(const rvec3_t&) const;
    virtual vec3_t<T> Gradient  (const rvec3_t&) const;

    virtual std::ostream& Write(std::ostream&) const;
   
private:
    vec_t<T>         itsCoeff;  //C=V*CPrime
    vec_t<T>         itsCoeffPrime; //Un transdormed coefficients.
    const tobs_t<T>* itsBasisSet;
};

} //namespace