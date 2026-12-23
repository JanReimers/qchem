// File: Hamiltonian/XCQuadrature.C  The XC quadrature a caller hands a Hamiltonian factory, built: the record and the molecular share.
//! \file Hamiltonian/XCQuadrature.C
//! \brief The XC quadrature a caller hands a Hamiltonian factory, built: the record and the molecular share.
//! \ingroup qcHamiltonian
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
export import qchem.Symmetry.BlockedMatrix;   // SpatialBlockedMatrix (the nuclear share's whole-basis V)
export import qchem.Structure;           // Structure (the nuclear share's identity check)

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

    //! \brief THE RUN POINT'S ONE NUCLEAR MATRIX, shared by every Hamiltonian the point builds (lane B 2026-12-13, BasisSet note stage 1;
    //! controller, after the MakeNuclear guard found the repeats: "One nuclear share per point in MoleculeCalculation, the MolecularXCShare
    //! pattern, handed to the run, seed and reference Hamiltonians").  The user's ruling Q2: "'The Ven term caches it.' yes ... make sure
    //! that basisSet.MakeNuclear does not accidentally get called many time".  It was called once per Hamiltonian: H2O LDA dzvp built it 5
    //! times (2 at the run root, 3 in the mesh pilot's references), a GeometryCache point 6 and 2; once each now.  Each \c Ven term
    //! reads this share: the FIRST one asked fills it, inside its \c BuildBlocks (the refresh), and every later one reads it.
    //! CACHE RULE: \c V is a pure function of (basis, structure), which a point never changes, so the share lives as long as the point.
    //! A \c Ven handed a share filled for another basis or structure THROWS (identity checks only, never a key).  A \c Ven handed none keeps
    //! its own (a unit test, the basis-free 1E and Dirac doors).  Thread-safe: \c once guards the fill.
    struct NuclearShare
    {
        std::once_flag       once;               //!< guards the one fill
        const rbs_t*         basis=nullptr;      //!< the basis \c V was built on (identity only, never a key)
        const Structure*     structure=nullptr;  //!< the structure \c V was built for (identity only, never a key)
        SpatialBlockedMatrix V;                  //!< the whole-basis nuclear matrix; empty until the first fill
    };

} // namespace
