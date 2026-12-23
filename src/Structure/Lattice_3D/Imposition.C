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
export import qchem.Symmetry.Lattice_3D.SpaceGroup;   // SymmetryPolicy, ReciprocalOp, DirectOp, SymOp
export import qchem.Symmetry.Imposition;              // SymmetryImposition: the face its consumers ask (S3)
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

//! \brief The crystal point ops a run IMPOSES, from ONE space-group detection (or {} when not imposing -- the k fold and the
//! density star-average are one package, so a free run carries no density ops = trivial {E}).
//!
//! Faces and their consumers:
//!  - \c recipFold: reciprocal LINEAR ops U (+time reversal, τ=0 W-only guard) -- the basis folds its k-mesh to the IBZ.
//!    Time reversal supplies the inversion a non-symmorphic Td subgroup lacks, so the fold is maximal without the glide.
//!  - \c densityGroup: the full crystal point group with fractional translations {W|τ}, as the GROUP the composite density
//!    star-averages under (ρ̃ in G-space with the glide phase, the raster ρ with the voxel shift N·τ).  No time reversal.
//!    The GPW blocks ask it too: the T1 {G}-star fold (\c StarGroup::EvaluateOnGStars) and the grid report's star column
//!    (\c StarGroup::CountGStars).
//!  - \c directDensity {W|τ}: the same ops as a list, read only by the collocation stream fold (a representation of the group
//!    on AO pairs; it waits on the S3 \c Representation<T> design -- the remainder of V-SYM-SEQUESTER-OPS).
//!  - \c magneticDirect {W|τ,σ}: the Shubnikov group on a magnetic imposition ({} otherwise).  The two density faces are then
//!    its σ=None subgroup only (a sublattice swap is not a symmetry of ONE channel); σ is consumed by the spin-pair machinery.
//!  - \c meshInvariance: FREE run only, the detected spatial group the XC mesh is built invariant under (no density average).
//!  - \c spinPairOps: the Shubnikov group again, but only where every op maps every orbital block onto ITSELF -- a magnetic
//!    imposition of a single Γ block with no k shift -- so the (D↑, D↓) pair projection is defined; {} otherwise.
//! For a SYMMORPHIC crystal every τ=0 and the density faces collapse to the W-only ops.
//! It REALIZES \c Symmetry::SymmetryImposition, the face the composite density and wave function ask (V-BS-SYMMETRY S3), and
//! \c qcMesh::SymmetrySource, the ops a mesh maker builds the run's meshes invariant under (V-MESH-FACTORY §4.1 as built): the imposition
//! supplies OPS only, never geometry -- the maker owns the cell (step 4 retired \c XCMeshSource, which built the mesh over a cell copy held
//! here).  Both faces are public; a non-public base would go BEFORE them (CLAUDE.md, the cross-cast trap).
class CrystalImposition : public virtual Symmetry::SymmetryImposition, public virtual qcMesh::SymmetrySource
{
public:
    std::vector<Symmetry::SymOp> MeshOps() const override;
    bool AveragesDensityOverOrbits() const override;
    const std::vector<Symmetry::SymOp>&               SpinPairOps   () const override {return spinPairOps;}
    std::shared_ptr<const Symmetry::StarGroup> DensityGroup() const override {return densityGroup;}

    ImpositionOptions                                    options;        //!< what this was resolved from (a consumer handed both checks they agree)
    Symmetry::Lattice_3D::SymmetryPolicy                 policy;         //!< the ONE run-level imposition decision (§3)
    std::vector<Matrix3D<double>>                        recipFold;      //!< linear reciprocal ops (+TR) for the k-fold ({} unless imposed)
    std::vector<Matrix3D<double>>                        foldDirect;     //!< the SAME fold's direct linear parts W (τ=0, no TR): what a k-summed
                                                                         //!< quantity outside the density (the +U n) is completed over ({} unless imposed)
    std::shared_ptr<const Symmetry::StarGroup>           densityGroup;   //!< the density's star-average group (null = {E}: not imposed)
    std::vector<Symmetry::Lattice_3D::DirectOp>          directDensity;  //!< the same {W|τ} as a list, for the stream fold only ({} unless imposed)
    std::vector<Symmetry::Lattice_3D::SymOp>             magneticDirect; //!< the Shubnikov group of a magnetic imposition ({} = grey or free)
    std::vector<Symmetry::Lattice_3D::SymOp>             meshInvariance; //!< free run: the XC mesh's invariance group ({} when imposing)
    std::vector<Symmetry::SymOp>                         spinPairOps;    //!< magneticDirect on a single unshifted Γ block, else {}
};

//! \brief THE ONE PLACE a crystal run decides what it imposes (doc/SymmetryUpgradePlan.md §3).  Detection always runs (it is
//! the lattice's, and cached there); the imposed faces fill only when \a o.imposeSymmetry.  A genuine staggering in
//! \a o.siteSpins resolves to the magnetic (Shubnikov) group -- the grey group would star-average +m onto -m sites and erase
//! the order.  Every imposed set passes the IMPOSITION GATE (closure: a star-average is a projector only over a group), so an
//! open set throws here rather than diverging later (the Si 2x2x2 supercell, 2026-09-07).
CrystalImposition ResolveImposition(const Lattice_3D& lat, const ImpositionOptions& o);

//! Why the linear parts \a W are NOT a subgroup of \a lat's detected group (empty when they are): a W that is no detected op's linear part
//! (or that the decoration \a siteSpins' Shubnikov group lacks), or a set that is not closed.  The policy layer refuses with it.
std::string WhyNotSubgroupOf(const Lattice_3D& lat, const std::vector<Matrix3D<double>>& W, const std::vector<int>& siteSpins);

} // namespace qchem
