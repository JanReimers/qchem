// File: Symmetry/Molecule/Internal/LMultipletRep.C  The two kinds of functions behind the LMultipletRep face.
//! \file Symmetry/Molecule/Internal/LMultipletRep.C
//! \brief The two kinds of functions behind the LMultipletRep face.
//! \ingroup qcSymmetry
export module qchem.Symmetry.Molecule.Internal.LMultipletRep;
import std.compat;
export import qchem.Symmetry.Molecule.LMultipletRep;

export namespace qchem::Symmetry::Molecule
{

//! \brief All functions \f$x^ay^bz^c\f$ of one degree, in the order given.  For \f$l=1\f$ the matrix of \f$R\f$ is \f$R\f$ itself.
class CartesianLMultipletRep : public LMultipletRep
{
public:
    //! Throws \c std::invalid_argument for a list that mixes degrees, repeats a function or lacks one.
    explicit CartesianLMultipletRep(std::vector<Math::Monomial> functions);
    virtual size_t nComponents() const override {return itsFunctions.size();}
    virtual int    L() const override {return itsL;}
    virtual rmat_t Rep(const rmat3_t& R) const override;
    virtual rmat_t Harmonics() const override;
    virtual std::vector<std::string> Names() const override;

    size_t IndexOf(const Math::Monomial& p) const {return itsIndex.at(p);}
private:
    std::vector<Math::Monomial>     itsFunctions;
    std::map<Math::Monomial,size_t> itsIndex;
    int                             itsL;
};

//! \brief The \f$2l+1\f$ real harmonics of one \f$l\f$, each a sum of \f$x^ay^bz^c\f$.
class SphericalLMultipletRep : public LMultipletRep
{
public:
    //! Throws \c std::invalid_argument for a list that mixes degrees, has another number of functions than \f$2l+1\f$, whose functions depend on each other, or that are not harmonics.
    explicit SphericalLMultipletRep(const Math::HarmonicC2S& functions);
    virtual size_t nComponents() const override {return itsC.rows();}
    virtual int    L() const override {return itsCartesian.L();}
    virtual rmat_t Rep(const rmat3_t& R) const override;
    virtual rmat_t Harmonics() const override {return itsHarmonics;}
    virtual std::vector<std::string> Names() const override;
private:
    CartesianLMultipletRep itsCartesian;
    rmat_t                 itsC;           //!< a function per row, in x^a y^b z^c
    rmat_t                 itsGramInverse; //!< (C C^T)^-1: the same for every rotation
    rmat_t                 itsHarmonics;
};

} //namespace
