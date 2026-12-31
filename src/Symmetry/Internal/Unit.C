// File: Symmetry/Internal/Unit.C  The label of no symmetry.
//! \brief qchem.Symmetry.Internal.Unit: the label of a calculation without symmetry.  \c UnitFactory makes it (\ref SymmetryFactory_usage "qchem.Symmetry.Factory").
//! \ingroup qcSymmetry
//!
//! Such a calculation has one block, which holds every orbital.  Code that works block by block needs no special case for it.
export module qchem.Symmetry.Internal.Unit;
import std.compat;
export import qchem.Symmetry;
export import qchem.Types;

namespace qchem {

export class UnitQN
    : public virtual Symmetry::Symmetry
{
public:
    UnitQN();
    virtual size_t SequenceIndex() const override {return 1;} //Used for op<
    virtual ::qchem::Symmetry::IndexSpaceKey Space() const override {return {.family=::qchem::Symmetry::Family::Unit};}
    virtual size_t GetDegeneracy() const override;
    virtual size_t GetPrincipleOffset() const override {return 0;}

    virtual std::string GetLabel() const override;
};



} // namespace qchem
