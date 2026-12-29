// File: Symmetry/Molecule/SALC.C

//! \brief qchem.Symmetry.Molecule.SALC: combines atomic functions so that each belongs to one irrep (symmetry-adapted linear combinations).
//! \ingroup qcSymmetry
//!
//! For each irrep \f$\Gamma\f$ of a group with \f$h\f$ operations,
//! \f[ P^\Gamma = \frac{1}{h}\sum_g \chi^\Gamma(g)\,M(g) \f]
//! keeps the part of a function that belongs to \f$\Gamma\f$; \f$M(g)\f$ comes from \ref SymmetryOperationRep_usage "BuildOperationRep".  An orthonormal basis of what each
//! \f$P^\Gamma\f$ keeps gives the columns of a square matrix \f$O\f$, irrep by irrep.  \f$O^{\mathsf T}AO\f$ then falls into one block per irrep, for every matrix \f$A\f$ with the
//! molecule's symmetry.
//!
//! \anchor SymmetrySALC_usage
//! \par Usage
//! \include Symmetry/examples/SALC.C
export module qchem.Symmetry.Molecule.SALC;
import std.compat;
export import qchem.Symmetry.Molecule.AbelianGroup;   // AbelianGroup (SymOp, CharacterTable)
export import qchem.Symmetry.Molecule.OperationRep;   // AoLMultiplet, BuildOperationRep, rmat_t (depends only on LMultipletRep)
import qchem.Symmetry.SymOp;                          // SALCs::ops (the group as Cartesian {R|o-Ro})

export namespace qchem::Symmetry::Molecule
{

//! The matrix \f$O\f$, and which of its columns belong to which irrep.
struct SALCs
{
    rmat_t                   O;          //!< \f$n_{AO}\times n_{AO}\f$; columns = SALCs grouped by irrep
    std::vector<std::string> irrep;      //!< Mulliken irrep label of each column (size \f$n_{AO}\f$)
    std::vector<size_t>      blockStart; //!< first column of each irrep block (size \f$n_{irreps}+1\f$)
    //! The group's operations about the origin \f$o\f$ of the build, as \f$\{R|o-Ro\}\f$ in Cartesian axes.  A block's matrices do not change under them.
    std::vector<::qchem::Symmetry::SymOp> ops;
    std::string              group;      //!< the abelian group's Schoenflies symbol (\c CharacterTable::symbol): the irreps' index space
};

//! \brief Build the SALC transform \f$O\f$ for an AO basis (described by \a lMultiplets) under the abelian
//! group \a g, about \a origin (the point set centroid), matching centres to a tolerance \a tol.
SALCs BuildSALCs(const std::vector<AoLMultiplet>& lMultiplets, const AbelianGroup& g,
                 const rvec3_t& origin, double tol);

} //namespace
