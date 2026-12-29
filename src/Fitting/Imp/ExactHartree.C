// File: Fitting/Imp/ExactHartree.C  The exact Hartree energy of a density matrix, beside a Coulomb fit's.
module qchem.Fitting.ExactHartree;
import std.compat;
import qchem.BasisSet.Orbital_DFT_IBS;
import qchem.Blaze;

namespace qchem::Fitting
{
namespace
{
const BasisSet::HartreeExpansionSource<double>* Source(const BasisSet::Orbital_DFT_IBS<double,double>& orb)
{
    const auto* s=dynamic_cast<const BasisSet::HartreeExpansionSource<double>*>(&orb);   // abstract -> abstract, as PointCoulomb's
    return s && s->CanExpandHartree() ? s : nullptr;
}
const BasisSet::HartreeExpansionSource<double>& RequireSource(const BasisSet::Orbital_DFT_IBS<double,double>& orb)
{
    if (const auto* s=Source(orb)) return *s;
    throw std::logic_error("ExactHartree: the orbital block "+orb.Name()+" cannot expand its density (BasisSet::HartreeExpansionSource)");
}
}

//! One orbital block's D into the shared functions.
struct ExactHartree::Block : public virtual qcMesh::MatrixForward<double>
{
    explicit Block(std::shared_ptr<const BasisSet::HartreeExpansion<double>> x) : itsX(std::move(x)) {}
    using qcMesh::MatrixForward<double>::Forward;   // un-hide the factored overload
    Projections Forward(const hmat_t<double>& D) const override {return Projections(itsX->Expand(D));}
    size_t NumCoefficients() const override {return itsX->size();}
    std::shared_ptr<const BasisSet::HartreeExpansion<double>> itsX;
};

bool ExactHartree::CanMeasure(const BasisSet::tBasisSet<double>& bs)
{
    bool any=false;
    for (auto b : bs.Iterate<BasisSet::Orbital_DFT_IBS<double,double>>())
    {
        if (!Source(*b)) return false;
        any=true;
    }
    return any;
}

ExactHartree::ExactHartree(const BasisSet::tBasisSet<double>& bs, double tolerance) : itsTolerance(tolerance)
{
    if (!(tolerance>0.0)) throw std::invalid_argument("ExactHartree: needs a tolerance > 0");
    for (auto b : bs.Iterate<BasisSet::Orbital_DFT_IBS<double,double>>())
    {
        if (!itsExpansion) itsExpansion=RequireSource(*b).MakeHartreeExpansion();
        (void)RequireSource(*b);
    }
    if (!itsExpansion) throw std::logic_error("ExactHartree: the basis has no orbital block with a density fit's integrals");
}
ExactHartree::~ExactHartree() = default;

double ExactHartree::Energy(const Projections& h) const {return itsExpansion->SelfRepulsion(h.Vector(), itsTolerance).E;}

const qcMesh::MatrixForward<double>& ExactHartree::Forward(const BasisSet::Orbital_DFT_IBS<double,double>& orb) const
{
    std::lock_guard<std::mutex> lock(itsCacheLock.m);
    return *itsBlocks.GetOrFill(orb.Instance(), [&]
    {
        auto x=RequireSource(orb).MakeHartreeExpansion();
        if (x->size()!=itsExpansion->size())
            throw std::logic_error("ExactHartree: block "+orb.Name()+" expands in "+std::to_string(x->size())+" functions, the basis's first in "
                                   +std::to_string(itsExpansion->size())+" -- not blocks of one basis set");
        return std::make_unique<Block>(std::move(x));
    });
}

Projections ExactHartree::ProjectField(const DifferentiableFunction<double>&) const
{
    throw std::logic_error("ExactHartree: a density with no density matrix (a field) has no exact pair expansion");
}

} //namespace
