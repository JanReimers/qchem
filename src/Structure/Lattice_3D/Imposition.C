// File: Structure/Lattice_3D/Imposition.C  THE RUN'S SYMMETRY IMPOSITION: what a crystal run imposes, decided once from the
//! \file Structure/Lattice_3D/Imposition.C
//! \brief THE RUN'S SYMMETRY IMPOSITION: what a crystal run imposes, decided once from the lattice and the options (V-BS-SYMMETRY, user +
//! controller 2026-11-02).
//! \ingroup qcStructure
// lattice and the options (V-BS-SYMMETRY, user + controller 2026-11-02).
//
// DETECTION is the lattice's (Lattice_3D::GetSpaceGroup / ShubnikovOps); the DECISION -- which of the detected ops a run
// imposes, and on what (the k fold, the density star-average, the raster, the XC mesh, the spin pair) -- was resolved
// inside the GPW basis factory (DetectPointOps), and the plane-wave factory resolved its Shubnikov group a second time.  It
// lives here now, beside detection, so a basis is HANDED the ops it is built under instead of deciding them.
export module qchem.Lattice_3D.Imposition;
import std.compat;
export import qchem.Lattice_3D;
export import qchem.Symmetry.Lattice_3D.SpaceGroup;   // SymOp, AtomSite
export import qchem.Symmetry.Imposition;              // SymmetryImposition: the face its consumers ask (S3)
export import qchem.Symmetry.StructureSymmetry;       // StructureSymmetryPtr (kFold)
export import qchem.Mesh.Maker;                       // qcMesh::SymmetrySource: the face a mesh maker asks for the ops
import qchem.Types;

export namespace qchem
{

//! What the caller asserted about the run's symmetry: the inputs \c ResolveImposition decides from.
struct ImpositionOptions
{
    bool             imposeSymmetry    = false;   //!< impose the detected group (impose-on-assert, doc/SymmetryUpgradePlan.md §3)
    std::vector<int> siteSpins         = {};      //!< collinear magnetic decoration per site (+1/-1/0); a staggering imposes Shubnikov
    bool             freeMeshInvariant = true;    //!< FREE run only: the XC mesh invariant under the detected group (KAxisPlan ruling 1)
    rvec3_t          kShift            = rvec3_t(0,0,0);   //!< the MP offset: the density group is restricted to ops mapping the mesh onto itself
    //! A STATED SUBGROUP (user ruling 2026-12-17): the linear parts W (fractional, integer) of its ops; the imposed group keeps only the
    //! detected ops whose W is one of them.  Empty = the whole detected group.  The policy layer checks every W is a detected op first
    //! (\c WhyNotSubgroupOf); one that is not THROWS here.
    std::vector<Matrix3D<double>> subgroupW = {};
    std::string      subgroupName      = {};      //!< its name, for the report
    bool operator==(const ImpositionOptions&) const = default;
};

//! \brief The crystal symmetry a run IMPOSES, from ONE detection (nothing when not imposing -- the k fold and the density
//! star-average are one package, so a free run averages no density).
//!
//! Members and their consumers.  Each group is a subgroup of the detected one, asked of \c Symmetry::StructureSymmetry:
//!  - \c kFold: the ops without a translation (\f$\tau=0\f$) that keep the spin.  The basis folds its k mesh to the irreducible points with it (time reversal supplies the
//!    inversion a non-symmorphic Td subgroup lacks, so the fold is maximal without the glide), and a k-summed quantity outside the density, the +U occupations, is
//!    completed over it: one object, so the fold and its completion are one group by construction.
//!  - \c densityGroup: the ops with fractional translations {W|τ} that keep the spin, as the GROUP the composite density
//!    star-averages under (ρ̃ in G-space with the glide phase, the raster ρ with the voxel shift N·τ).  No time reversal.
//!    The GPW blocks ask it too: the T1 {G}-star fold (\c StarGroup::EvaluateOnGStars) and the grid report's star column
//!    (\c StarGroup::CountGStars).
//!  - \c directDensity {W|τ}: the same ops as a list, read only by the collocation stream fold (a representation of the group
//!    on AO pairs; it waits on the S3 \c Representation<T> design -- the remainder of V-SYM-SEQUESTER-OPS).
//!  - \c meshOps: what \c MeshOps answers.  An imposed run: the whole imposed group {W|τ,σ}, spin flips included (the XC engine's (ρ,m)
//!    star-average reads them).  A FREE run: the detected spatial group the XC mesh is built invariant under (no density average), if asked.
//!  - \c spinPairOps: the Shubnikov group again, but only where every op maps every orbital block onto ITSELF -- a magnetic
//!    imposition of a single Γ block with no k shift -- so the (D↑, D↓) pair projection is defined; {} otherwise.
//! For a SYMMORPHIC crystal every τ=0 and the density's ops are the W-only ones.
//! It REALIZES \c Symmetry::SymmetryImposition, the face the composite density and wave function ask (V-BS-SYMMETRY S3), and
//! \c qcMesh::SymmetrySource, the ops a mesh maker builds the run's meshes invariant under (V-MESH-FACTORY §4.1 as built): the imposition
//! supplies OPS only, never geometry -- the maker owns the cell (step 4 retired \c XCMeshSource, which built the mesh over a cell copy held
//! here).  Both faces are public; a non-public base would go BEFORE them (CLAUDE.md, the cross-cast trap).
class CrystalImposition : public virtual Symmetry::SymmetryImposition, public virtual qcMesh::SymmetrySource
{
public:
    //! THE OPS A CRYSTAL RUN'S MESH MUST RESPECT (controller + user rulings 2026-11-22).  The mesh, its invariance under them (site-adapted by construction for Becke, W2b;
    //! group-averaged for uniform) and the orbit fold are the MAKER's: the geometry is its.
    std::vector<Symmetry::SymOp> MeshOps() const override {return meshOps;}
    bool AveragesDensityOverOrbits() const override {return densityGroup!=nullptr;}
    const std::vector<Symmetry::SymOp>&               SpinPairOps   () const override {return spinPairOps;}
    std::shared_ptr<const Symmetry::StarGroup> DensityGroup() const override {return densityGroup;}

    bool Imposes() const {return options.imposeSymmetry;}   //!< does the run impose its group (the caller's assertion)?

    ImpositionOptions                          options;        //!< what this was resolved from (a consumer handed both checks they agree)
    Symmetry::StructureSymmetryPtr             kFold;          //!< the group of the k fold and of the +U completion (null unless imposed)
    std::shared_ptr<const Symmetry::StarGroup> densityGroup;   //!< the density's star-average group (null = {E}: not imposed)
    std::vector<Symmetry::SymOp>               directDensity;  //!< the density group's ops as a list, for the stream fold only ({} unless imposed)
    std::vector<Symmetry::SymOp>               meshOps;        //!< the ops the XC mesh is invariant under ({} = none asked)
    std::vector<Symmetry::SymOp>               spinPairOps;    //!< the magnetic group on a single unshifted Γ block, else {}
};

//! \brief THE ONE PLACE a crystal run decides what it imposes (doc/SymmetryUpgradePlan.md §3).  Detection always runs (it is
//! the lattice's, and cached there); the imposed faces fill only when \a o.imposeSymmetry.  A genuine staggering in
//! \a o.siteSpins resolves to the magnetic (Shubnikov) group -- the grey group would star-average +m onto -m sites and erase
//! the order.  Every imposed set is checked to be a group where it is made (a star-average is a projector only over a group), so an
//! open set throws here rather than diverging later (the Si 2x2x2 supercell, 2026-09-07).
CrystalImposition ResolveImposition(const Lattice_3D& lat, const ImpositionOptions& o);

//! Why the linear parts \a W are NOT a subgroup of \a lat's detected group (empty when they are): a W that is no detected op's linear part
//! (or that the decoration \a siteSpins' Shubnikov group lacks), or a set that is not closed.  The policy layer refuses with it.
std::string WhyNotSubgroupOf(const Lattice_3D& lat, const std::vector<Matrix3D<double>>& W, const std::vector<int>& siteSpins);

} // namespace qchem
