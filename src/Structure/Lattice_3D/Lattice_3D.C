// File: Structure/Lattice_3D/Lattice_3D.C Define a 3D infinite lattice.
//! \file Structure/Lattice_3D/Lattice_3D.C
//! \brief Define a 3D infinite lattice.
//! \ingroup qcStructure
export module qchem.Lattice_3D;
import std.compat;
export import qchem.Structure;
export import qchem.UnitCell;
import qchem.StateSink;   // Save
export import qchem.ReciprocalLattice;
export import qchem.KMesh;
import qchem.Symmetry.StructureSymmetry;              // StructureSymmetryPtr (SymmetryUnder)
export import qchem.Symmetry.Lattice_3D.SpaceGroup;   // the crystal OWNS its space group (2026-08-01, plan §6a)

namespace qchem {

//! \brief A crystal lattice: a UnitCell repeated on a Bravais lattice, together
//! with the Brillouin-zone sampling used for plane-wave / band-structure work.
//!
//! A lattice is a block of unit cells.  A molecule-type structure inserted at
//! construction is repeated in every cell; the spatial extent then fixes the
//! number of k-points in the first zone and the plane-wave normalization.
//!
//! \par Symbol and units conventions (Hartree atomic units throughout)
//! Lengths are in Bohr \f$a_0\f$, energies in Hartree, reciprocal-space
//! quantities in \f$a_0^{-1}\f$.  Capitals denote \f$3\times3\f$ matrices (or
//! the lattice vectors that form their columns); lower case denotes lengths,
//! continuous points, or dimensionless fractional coordinates.
//!
//! \par Direct (real) space
//!  - \f$A\f$ — cell matrix; columns are the primitive lattice vectors
//!    \f$a_1,a_2,a_3\f$.  A Cartesian position is \f$r = A f\f$.  [length]
//!  - \f$a_i\f$ — primitive lattice vectors (columns of \f$A\f$).  [length]
//!  - \f$a,b,c\f$ — cell edge lengths \f$|a_i|\f$.  [length]
//!  - \f$\alpha,\beta,\gamma\f$ — cell angles, \f$\alpha=\angle(a_2,a_3)\f$,
//!    \f$\beta=\angle(a_1,a_3)\f$, \f$\gamma=\angle(a_1,a_2)\f$.  [rad, dimensionless]
//!  - \f$M\f$ — metric tensor \f$M = A^\top A\f$, so \f$\lVert r\rVert^2 = f^\top M f\f$.  [length\f$^2\f$]
//!  - \f$R\f$ — a direct lattice translation, \f$R = A n,\; n\in\mathbb{Z}^3\f$.  [length]
//!  - \f$r\f$ — a Cartesian position.  [length]
//!  - \f$f,n\f$ — fractional cell coordinates (\f$n\f$ integer); \f$r = A f\f$.  [dimensionless]
//!
//! \par Reciprocal space (the \f$2\pi\f$ lives in \f$B\f$, so \f$b_i\cdot a_j = 2\pi\delta_{ij}\f$)
//!  - \f$B\f$ — reciprocal cell matrix, \f$B = 2\pi A^{-\top}\f$; columns \f$b_i\f$.  [1/length]
//!  - \f$b_i\f$ — primitive reciprocal lattice vectors.  [1/length]
//!  - \f$G\f$ — a reciprocal lattice vector \f$G = B m,\; m\in\mathbb{Z}^3\f$; the
//!    plane-wave label in \f$e^{iG\cdot r}\f$.  [1/length]
//!  - \f$k\f$ — a crystal momentum, i.e. a continuous point in the Brillouin zone.  [1/length]
//!  - \f$K\f$ — a sampled \f$k\f$-point (a node of the Monkhorst–Pack mesh).  [1/length]
//!
//! \par Cutoffs
//! \f$E_{\max}\f$ (Hartree) bounds the plane-wave set \f$\{\,G : \tfrac12\lVert k+G\rVert^2 < E_{\max}\,\}\f$.
//
//! The point group of the atoms around a site (\c Lattice_3D::SiteEnvironmentRotations), and how it was found.
export struct SiteEnvironment
{
    std::vector<rmat3_t> rotations;            //!< the group, Cartesian
    double               tol=0.0;              //!< the tolerance it was found at: the caller's, or smaller when the caller's gave no group
    bool                 sitesOwnGroup=false;  //!< no tolerance gave a group that holds the site's own rotations: \c rotations are those
};

export class Lattice_3D
{
public:
    typedef std::shared_ptr<Structure> st_t;
    //! \a symmetryTol: the lattice's symmetry tolerance, a CARTESIAN length (bohr) -- every symmetry question below answers at it
    //! unless it states its own (the run's \c symmetryTol; one tolerance for molecules and solids, user ruling 2026-11-30).
    Lattice_3D(const UnitCell&, const Vector3D<int>&, double symmetryTol=kDefaultSymmetryTol);
    //! The same lattice (k divisions, symmetry tolerance) on another cell: a geometry step, a strained or snapped cell.
    Lattice_3D WithCell(const UnitCell& cell) const {return Lattice_3D(cell, itsLimits, itsSymmetryTol);}
    double GetSymmetryTol() const {return itsSymmetryTol;}   //!< bohr
    
    const  UnitCell& GetUnitCell() const
    {
        return itsUnitCell;
    }

    //! \brief The crystal's atomic structure -- a copy of the unit cell's atom basis (Cartesian a.u.) as
    //! an abstract Structure.  The Hamiltonian's external term consumes this: the lattice carries all the
    //! information needed to build the external potential's structure factor.
    std::shared_ptr<const Structure> GetStructure() const;

    double GetLatticeVolume() const
    {
        return GetNumUnitCells()*itsUnitCell.GetCellVolume();
    }
    //! The dual reciprocal lattice (\f$B = 2\pi A^{-\top}\f$).  Apply the energy /
    //! \f$|G|\f$ cutoff later via ReciprocalLattice::GetGVectors().
    ReciprocalLattice Reciprocal() const;
    //! Monkhorst–Pack Brillouin-zone sampling using itsLimits as the divisions.  \a shift is the fractional
    //! grid-step offset (\f$0\f$ = Γ-centred; \f$½\f$ = the classic MP offset, i.e. CP2K's default for even grids).
    KMesh       MakeKMesh(const rvec3_t& shift={0,0,0}) const {return KMesh(itsLimits,shift);}
    ivec3_t     GetLimits() const {return itsLimits;}

    //! \brief The crystal's SPACE GROUP -- detected (\c UnitCell::DetectSpaceGroup, closed) from the cell matrix + fractional atom
    //! basis at the CARTESIAN tolerance \a tolLength (bohr; the lattice's own when unstated), on first call at each \a tolLength and
    //! cached per tolerance (geometry is immutable; a different tolerance can detect a different group).  The
    //! UnitCell \f$\to\f$ {A, fractional sites} adapter lives HERE, common to EVERY lattice basis
    //! flavour (PW/GPW/APW/LAPW) instead of private to one factory (doc/SymmetryUpgradePlan.md §6a:
    //! qcStructure is where Mesh and Symmetry meet).  What a run IMPOSES from this group remains the
    //! §3 run-level policy, owned by the driver -- the lattice only answers what the symmetry IS.
    const Symmetry::Lattice_3D::SpaceGroup& GetSpaceGroup(std::optional<double> tolLength={}) const;

    //! \brief The COLLINEAR magnetic (Shubnikov) group of this lattice under the per-atom decoration
    //! \a spins (Shubnikov S3, doc/SymmetryUpgradePlan.md §7 step 7): the same UnitCell \f$\to\f$
    //! {A, sites} adapter as \c GetSpaceGroup, with \c AtomSite::spin filled from \a spins (parallel to
    //! the cell's atom order -- assemble it with \c ChargeDensity::MagneticDecoration so it follows the
    //! seed's own species resolution).  They are the operations of \c GetSpaceGroup, every translation included, that keep all the
    //! moments or reverse them all: a group at every geometry, because the space group is one.
    //! \a tolLength: bohr, the lattice's own when unstated.
    std::vector<Symmetry::Lattice_3D::SymOp> ShubnikovOps(const std::vector<int>& spins,
                                                          std::optional<double> tolLength={}) const;

    //! \brief How \a ops, a group that this lattice's detection found (or a subgroup of one), moves the cell's atoms.
    //!
    //! \a tolLength is the detection's, the lattice's own when unstated.  Throws \c std::logic_error for operations that are not this lattice's.
    Symmetry::StructureSymmetryPtr SymmetryUnder(const std::vector<Symmetry::SymOp>& ops, std::optional<double> tolLength={}) const;

    //! \brief THE SITE ROTATIONS of atom \a atom (cell atom order): the CARTESIAN rotation parts
    //! \f$R=AWA^{-1}\f$ of the ops of the decoration's Shubnikov group that fix the atom
    //! (\f$Wf+\tau\equiv f \pmod 1\f$) WITHOUT a spin flip.  Why σ=None only: an op that fixes a
    //! magnetic site with a flip is a time-reversal partner linking \f$n^\uparrow\leftrightarrow n^\downarrow\f$
    //! -- a constraint between channels, not a symmetry of one channel's occupation matrix.  Why the
    //! Shubnikov group and not the grey one: a grey group would be blind to the order that splits t2g into
    //! a1g + eg.  An all-zero \a spins gives the grey stabiliser OF THE CELL -- ⚠ which is a SPACE-GROUP
    //! property: on the rhombohedral AFM-II MnO supercell it is \f$D_{3d}\f$ (12), not the rock-salt
    //! \f$O_h\f$ (measured 2026-09-21; the earlier claim here that it was \f$O_h\f$ was wrong) -- the
    //! chemical parent group is \c SiteEnvironmentRotations.  The client is the DFT+U term's orbital
    //! resolution (doc/OpenWork.md step 5 increment 2): it names the eigenvectors of the site's occupation
    //! block by the irreps of these ops.  Always contains the identity.
    std::vector<rmat3_t> SiteRotations(size_t atom, const std::vector<int>& spins, std::optional<double> tolLength={}) const;

    //! \brief THE SITE'S ENVIRONMENT ROTATIONS: the Cartesian orthogonal ops fixing atom \a atom that map
    //! its LOCAL COORDINATION -- every periodic image of every atom within the first \a coordinationSpheres distinct
    //! neighbour distances, species-matched -- onto itself.  This is the point group of the coordination
    //! polyhedron, NOT of the cell: on the AFM-II MnO supercell (rhombohedral, R-3m) the space-group
    //! stabiliser at Mn is \f$D_{3d}\f$ with or without decoration, while the MnO\f$_6\f$ octahedron and
    //! the fcc Mn\f$_{12}\f$ CoordinationSphere around it are exactly cubic -- the \f$O_h\f$ that names a d level
    //! \f$t_{2g}\f$ or \f$e_g\f$ is a property of the CHEMISTRY, and a supercell cannot see it (measured
    //! 2026-09-21: \c SiteRotations(atom, {}) gave 12 ops on that cell).  The client is the DFT+U term's
    //! PARENTAGE labels (\c HubbardManifold::greyOps): which chemical irrep a site-group level descends
    //! from.  Enumeration: every op maps a fixed non-coplanar triple of first-CoordinationSphere neighbours onto some
    //! same-species triple, so the candidates are \f$R=BA^{-1}\f$ over those triples, kept when
    //! orthogonal and a symmetry of the whole environment.  ALWAYS A GROUP that holds every \c SiteRotations op (a crystal symmetry
    //! fixing the site maps its environment onto itself), near a symmetric geometry too: there the tolerance halves until the
    //! operations found are one, and the site's own group is the answer when no tolerance gives one.  The answer says which.
    SiteEnvironment SiteEnvironmentRotations(size_t atom, size_t coordinationSpheres=3, double tol=1e-4) const;

    size_t    GetNumSites     () const;
    size_t    GetNumBasisSites() const;
    size_t    GetNumUnitCells () const;

    size_t    GetSiteNumber   (const rvec3_t&  ) const;
    size_t    GetBasisNumber  (const rvec3_t&  ) const;
    size_t    GetBasisNumber  (size_t SiteNumber) const;

    Vector3D<int> GetCellCoord   (const rvec3_t&  ) const;
    rvec3_t         GetCoordinate  (size_t SiteNumber) const;
    void          SplitCoordinate(const rvec3_t& r, rvec3_t& basis, Vector3D<int>& cell) const;

    rvec_t      GetDistances    (size_t NumCoordinationSpheres) const;
    rvec3vec_t  GetBonds        (size_t BasisNumber, double distance) const;
    rvec3vec_t  GetBondsInSphere(size_t BasisNumber, double distance) const;
    //! The direct translations \f$R=A\,n\f$ of this lattice with \f$|R|\le\f$ \a distance, as integer triples \a n -- the
    //! images an image sum visits (V-STRUCTURE-ISP F2: renamed from GetCellsInSphere; the cell no longer enumerates them).
    std::vector<ivec3_t>  TranslationsInSphere(double distance) const;

    //! \brief WRITES ITSELF into the scope its caller opened (user 2026-12-25: "Lattice has Nx,Ny,Nz which decide the k grid.  SO these
    //! should also be saved"): its unit cell (\c UnitCell::Save: \c Z, \c positions, \c cell) and the dataset \c kMesh[3], the k divisions.
    void Save(StateSink& s) const;

private:
    size_t      Find(const rvec3_t&               ) const; //Search unit cell.
    size_t      Find(double,const std::vector<double>&) const;
    rvec3vec_t  GetSuperCells(double MaxDistance) const;
    rvec3_t        GetBasisVector(size_t BasisNumber  ) const;

    UnitCell       itsUnitCell;  //Unit cell dimensions, no atoms.
    Vector3D<int>  itsLimits;    //Number of unit cell in each direction.
    double         itsTolerence; //Positions closer than this are considered the same.
    double         itsSymmetryTol; //!< bohr: the default tolerance of every symmetry question (GetSpaceGroup, ShubnikovOps, SiteRotations)
    //! Lazily-detected space groups, ONE PER TOLERANCE: the detection depends on \c tol, so \c tol is the cache key (EXACT, the
    //! double itself; V-SPACEGROUP-TOL-KEY, 2026-11-21: a single slot returned the first tolerance's group for every later one).
    //! shared_ptr values: copies of an immutable lattice share what was detected before the copy.
    mutable std::map<double, std::shared_ptr<const Symmetry::Lattice_3D::SpaceGroup>> itsSpaceGroups;
};


} // namespace qchem