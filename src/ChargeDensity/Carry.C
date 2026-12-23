// File: ChargeDensity/Carry.C  How a density reaches a basis at MOVED atoms: the rule, the refusal, the one Löwdin step (V-PES-ISP step 5b).
//! \file ChargeDensity/Carry.C
//! \brief How a density reaches a basis at MOVED atoms: the rule, the refusal, the one Löwdin step (V-PES-ISP step 5b).
//! \ingroup qcChargeDensity
//
// THE RULING (user 2026-12-18, "1. yes, MoveOnto.  2. yes, AO default"): a geometry step's density MOVES ITSELF onto the next point's basis
// (\c tDM_CD::MoveOnto), in place -- the old instance is reused, never copied out and rebuilt.  This module holds the vocabulary that face
// speaks (the rule and the refusal), so the hub re-exports it and the file-restart path (\c qchem.SCFState) shares it, and the Löwdin step
// both paths take, written once.
export module qchem.ChargeDensity.Carry;
import std.compat;
export import qchem.Types;   // hmat_t / mat_t / dcmplx (the Löwdin step's types)
import qchem.BasisSet;       // tBasisSet::ForEachBlock: MovedBlock's walk
import qchem.Symmetry.Irrep; // SpatialIrrep: the key a block is found by

export namespace qchem::ChargeDensity
{

//! \brief HOW A CARRIED DENSITY REACHES A MOVED BASIS: the ONE rule every kind's geometry model holds (V-PES-ISP step 5a; moved down here
//! from \c qchem.SCFState in step 5b, so the density's own \c MoveOnto speaks it).
//!  - \c AO: D unchanged, as AO coefficients that follow their atoms; only the overlap is the new basis's.  The measured best first
//!    iterate of a Born-Oppenheimer step (lane A 2026-11-09, the table at \c qchem::CarryToMovedAtoms), so the default for every kind.
//!  - \c Lowdin: \f$D'=ADA^\dagger,\ A=S_{new}^{-1/2}S_{old}^{1/2}\f$ (\c LowdinFrame): N-exact and idempotent in the new metric for any
//!    occupations, the rule a Car-Parrinello step needs (design note §9); opt-in.
enum class CarryRule { AO, Lowdin };

//! The rule's words, for a run's console line: "as AO coefficients", "through the Löwdin frame".
std::string CarryRuleName(CarryRule rule);

//! Why a density cannot move onto a basis: a block whose irrep the moved basis has no block for, at the block's scalar (a
//! symmetry-changing move).  The caller starts that point fresh.
struct MoveRefusal
{
    std::string why;
};

//! \brief THE LÖWDIN FRAME CHANGE \f$A=S_{new}^{-1/2}S_{old}^{1/2}\f$ of one block: the orbitals' Löwdin coefficients \f$S^{1/2}C\f$ held
//! fixed, so \f$D'=ADA^\dagger\f$ keeps \f$\mathrm{Tr}\,D'S_{new}=\mathrm{Tr}\,DS_{old}\f$ for ANY occupations, and D' idempotent in the
//! new metric where D was in the old.  The powers go through the eigenpairs; an eigenvalue below 1e-12 of the largest is a null direction
//! and contributes NOTHING (the inverse root would amplify noise there; the ortho step drops those functions anyway).  THROWS when the
//! two overlaps differ in size.  Callers: the density's own \c MoveOnto (\c CarryRule::Lowdin) and the file restart's \c LowdinCarry.
template <class T> mat_t<T> LowdinFrame(const hmat_t<T>& Sold, const hmat_t<T>& Snew);

//! \brief THE BLOCK A MOVING DENSITY BLOCK LANDS ON: \a moved's block of scalar \a T whose spatial irrep is \a irrep, or null when it
//! has none (a real TRIM block of a complex run is found among \a moved's real blocks: \c ForEachBlock hands each block at the scalar it
//! was built with).  The ONE lookup the leaf's \c MoveOnto and the composite's all-or-nothing check share, so they cannot disagree.
template <class T, class U> const BasisSet::Orbital_1E_IBS<T>* MovedBlock(const BasisSet::tBasisSet<U>& moved, const SpatialIrrep& irrep)
{
    const BasisSet::Orbital_1E_IBS<T>* found=nullptr;
    moved.ForEachBlock([&]<class V>(size_t, const BasisSet::Orbital_1E_IBS<V>* b)
    {
        if constexpr (std::is_same_v<V,T>)
        {
            const SpatialIrrep k(b->GetSymt());
            if (!(k<irrep) && !(irrep<k))
            {
                if (found) throw std::logic_error("MovedBlock: two blocks of irrep '"+irrep.Label()+"' in one basis");
                found=b;
            }
        }
    });
    return found;
}

} //export namespace qchem::ChargeDensity
