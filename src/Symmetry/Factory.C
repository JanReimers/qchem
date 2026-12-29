// File:: Symmetry/Factory.C  Create instances for various symmetry classes.

//! \brief qchem.Symmetry.Factory: makes the labels of atoms and crystals, and the label of no symmetry.
//! \ingroup qcSymmetry
//!
//! The labels of a molecule are made from its character table: \ref SymmetryMoleculeIrrep_usage "qchem.Symmetry.Molecule.Irrep".
//!
//! \anchor SymmetryFactory_usage
//! \par Usage
//! \include Symmetry/examples/Factory.C
export module qchem.Symmetry.Factory;
import std.compat;
export import qchem.Symmetry;

export namespace qchem::Symmetry
{
    sym_t     YFactory(size_t l=0);                     //!< Spherical harmonics, every m.
    sym_t     YFactory(size_t l, const ivec_t& mls);    //!< Those of the listed m.  Throws \c std::invalid_argument on an empty list.
    sym_t     ΩFactory(int κ=-1);                       //!< Spherical spinors, every \f$m_j\f$.
    sym_t     ΩFactory(int κ, const rvec_t& mjs);       //!< Those of the listed \f$m_j\f$.  Throws \c std::invalid_argument on an empty list.
    //! Bloch irrep: finite-lattice divisions \a N + integer grid index \a k + BZ weight, with an optional
    //! fractional Monkhorst-Pack \a shift so the wave vector is \f$(k+shift)/N\f$ (shift=½ = classic MP offset).
    sym_t BlochFactory(ivec3_t N, ivec3_t k, double weight=1.0, rvec3_t shift={0,0,0});
    sym_t  UnitFactory(); //No symmetry
    // Need to add point group symmetry and space group symmetry.
}





