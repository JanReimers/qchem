// File: Hamiltonian/XCQuadrature.C  The XC quadrature a caller hands a Hamiltonian factory, built: the record and the molecular share.
//
// Split out of qchem.Hamiltonian.Factory (CleanCode D-BUILD-BLAST, lane B 2026-12-12).  MoleculeCalculation HOLDS a share between its
// builds, so its interface needs the record's definition, and a definition cannot be forward-declared across modules: with the records in
// Factory, every factory edit rebuilt MoleculeCalculation's 46 importers.  The builders (MakeXCQuadrature, XCQuadratureDiffers, TermInputs,
// the factories) stay in Factory, which re-exports this module.  Plain records only: no builder belongs here.
export module qchem.Hamiltonian.XCQuadrature;
import std.compat;
export import qchem.Hamiltonian.Types;   // rbs_t, BasisSet::FIT_SF_ABS (the share's orbital basis and delta fits)
export import qchem.Mesh.Recipe;         // qcMesh::MeshParams (the recipe a quadrature was built from)
export import qchem.Mesh.Folded;         // qcMesh::FoldedMesh (the quadrature and its representatives)
export import qchem.Mesh.Maker;          // qcMesh::MeshGeometry (the geometry a quadrature was built over)
export import qchem.Symmetry.SymOp;      // Symmetry::SymOp (the symmetry source's mesh ops)

export namespace qchem::Hamiltonian
{
    //! \brief A built XC quadrature together with EVERYTHING it was built from, so a factory handed it can check it is the one it would build.
    //! A pure value of (geometry, recipe, ops): it does not depend on the basis, the density, the rasters or the pair tolerances, so a fixed-D
    //! reference at the run's geometry and XC mesh reuses the run's instead of rebuilding the Becke mesh, its partition and its fold (β-MnO₂:
    //! 37.6 s each).  Made only by \c MakeXCQuadrature, so a caller cannot pair a mesh with the wrong recipe by hand; held through a
    //! \c shared_ptr<const>, never copied (RAM is the limit).
    struct XCQuadrature
    {
        qcMesh::FoldedMesh           quadrature;   //!< the mesh, its orbit fold and Shubnikov tags (= \c BasisSet::FitQuadrature)
        qcMesh::MeshParams           params;       //!< the recipe as the factory resolves it (the functional's relCutoff set)
        std::vector<Symmetry::SymOp> ops;          //!< the symmetry source's mesh ops
        bool                         averaged=false;   //!< did the source fold the mesh (density averaged over the ops' orbits)?
        qcMesh::MeshGeometry         geometry;     //!< the mesh maker's geometry: Z, positions, cell
        std::string                  builtBy;      //!< who built it, for the report line of every factory handed it
    };

    //! \brief THE MOLECULAR TWIN OF THE HAND-IN (OpenWork §4 "A molecule's Coulomb-fit check rebuilds the run's XC mesh and its Φ tables", lane S
    //! 2026-12-11): the XC quadrature AND the δ fit bases on it, built by the FIRST molecular Hamiltonian handed this share and read by every
    //! later one at the same geometry, mesh, ops and orbital basis.  A molecule's \f$\Phi_{gi}=\chi_i(r_g)\f$ tables live INSIDE its δ fit (one
    //! per orbital block, filled on first use), so sharing the fit object shares the tables -- the solid's \c PhiTableStore keys on lattice
    //! image sources a molecular block does not have.  CACHE RULE: every member is a pure function of fixed inputs (geometry, recipe, ops,
    //! basis), filled in a Hamiltonian's BUILD phase, never density state; so two Hamiltonians on one share cannot write into each other
    //! (each term owns its density state, as the two terms of ONE Hamiltonian always did on the context's shared δ fit).
    //! LIFETIME = the run point's mesh: \c MoleculeCalculation makes a fresh share whenever it builds its run Hamiltonian (a pilot's raised
    //! rung, a session step), so a reference on another mesh, basis or geometry is never handed a stale one (and a factory THROWS if it is).
    struct MolecularXCShare
    {
        std::shared_ptr<const XCQuadrature>                 quadrature;        //!< the mesh + what it was built from (the factory's check)
        const rbs_t*                                        basis=nullptr;     //!< the orbital basis the δ fits tabulate (identity only, never a key)
        std::shared_ptr<const BasisSet::FIT_SF_ABS<double>> delta;             //!< the δ fit on \c quadrature (its Φ tables)
        qcMesh::FoldedMesh                                  representatives;   //!< a folded run's one point per orbit (empty otherwise)
        std::shared_ptr<const BasisSet::FIT_SF_ABS<double>> repDelta;          //!< the δ fit on \c representatives
        std::string                                         owner;             //!< who made the share, for the report line of every later reader
    };

} // namespace
