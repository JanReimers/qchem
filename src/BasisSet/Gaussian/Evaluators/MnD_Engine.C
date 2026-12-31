// File: BasisSet/Gaussian/Evaluators/MnD_Engine.C  The McMurchie-Davidson integral engine.

//! \brief qchem.BasisSet.Gaussian.MnD_Engine: our own McMurchie-Davidson integrals, behind the engine faces.
//! \ingroup qcGaussian_BS
//!
//! \anchor MnD_Engine_usage
//! \par Usage
//! \include BasisSet/Gaussian/Evaluators/examples/IntegralEngine.C
export module qchem.BasisSet.Gaussian.MnD_Engine;
import std.compat;
export import qchem.BasisSet.Gaussian.IntegralEngine;
import qchem.BasisSet.Internal.PrimitiveStore;
import qchem.Structure;
import qchem.Types;

export namespace qchem::BasisSet::Gaussian
{
//! \brief The McMurchie-Davidson engine.  When every list of a call is Cartesian it uses the Cartesian kernels as they are; otherwise it runs them on the
//! monomials and transforms.
class MnD_Engine
    : public virtual OneElectronIntegrals
    , public virtual CoulombFitIntegrals
{
public:
    virtual std::string Name() const override {return "McMurchie-Davidson";}

    virtual rsmat_t Overlap(const FunctionList& a, const PairTable& pairs) const override;
    virtual rsmat_t Kinetic(const FunctionList& a, const PairTable& pairs) const override;
    virtual rsmat_t Nuclear(const FunctionList& a, const PairTable& pairs, const Structure* nuclei) const override;

    virtual rsmat_t Coulomb2C(const FunctionList& f) const override;
    virtual rmat_t  Coulomb2C(const FunctionList& f, const FunctionList& g) const override;
    virtual PairProjection<double> Overlap3C(const FunctionList& a, const PairTable& pairs, const FunctionList& f) const override;
    virtual PairProjection<double> Coulomb3C(const FunctionList& a, const PairTable& pairs, const FunctionList& f) const override;
    virtual int MaxCoulombL() const override;
};
//! One, as a basis set takes it.
EngineHandle MakeMnD_Engine();

} // namespace qchem::BasisSet::Gaussian
