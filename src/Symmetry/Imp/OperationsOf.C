// File: Symmetry/Imp/OperationsOf.C
module qchem.Symmetry.OperationsOf;

namespace qchem::Symmetry
{

namespace
{
//! Only a class that derives from it may read a StructureSymmetry's list.
struct Reader : public virtual StructureSymmetry
{
    static const std::vector<SymOp>& Read(const StructureSymmetry& s) {return OperationsIn(s);}
};
} //anon

const std::vector<SymOp>& OperationsOf(const StructureSymmetry& symmetry) {return Reader::Read(symmetry);}

} //namespace
