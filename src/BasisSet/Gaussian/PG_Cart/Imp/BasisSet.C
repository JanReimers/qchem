// File: BasisSet/Gaussian/PG_Cart/Imp/BasisSet.C  Polarized Gaussian (Cartesian) basis set.
module;

// namespace qchem::BasisSet::Gaussian::PG_Cart{class Reader;} /* g++-15.2 BUG? not handling forward class decs as well as clang++ 20,21*/

module qchem.BasisSet.Gaussian.PG_Cart;
import std.compat;
import qchem.BasisSet.Gaussian.Point.Reader;
import qchem.Structure;

namespace qchem::BasisSet::Gaussian::PG_Cart
{


BasisSet::BasisSet( Reader* reader, const Structure* cl)
{
    Insert(new ::qchem::BasisSet::Gaussian::PG_Cart::Orbital_IBS(BlockCache(),reader,cl));
}

void BasisSet::BindTolerances(const GPWTolerances& t)
{
    for (auto& c : itsBasisSets)
        std::visit([&](auto& b){ if (auto* tb=dynamic_cast<Gaussian::ToleranceBinding*>(b.get())) tb->BindTolerances(t); }, c);
}

void BasisSet::BindImageScreen(const CellGeometry& cell, double tau)
{
    for (auto& c : itsBasisSets)
        std::visit([&](auto& b){ if (auto* tb=dynamic_cast<Gaussian::ToleranceBinding*>(b.get())) tb->BindImageScreen(cell, tau); }, c);
}

void BasisSet::Insert(obs_t* bs)
{
    ::qchem::BasisSet::BasisSetImp<double>::Insert(bs);
    // auto oibs=dynamic_cast<const Orbital_HF_IBS<double>*>(bs);
    // assert(oibs);
    // Append(oibs);
}


} //namespace
