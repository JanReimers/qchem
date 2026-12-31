// File: Symmetry/Lattice_3D/IBZMesh.C  The k points that a crystal needs out of a regular mesh.

//! \brief qchem.Symmetry.Lattice_3D.IBZMesh: the k points of a regular mesh that a crystal needs, with their weights.
//! \ingroup qcSymmetry
//!
//! \c StructureSymmetry::IrreducibleKPoints makes it (\ref SymmetryStructureSymmetry_usage "qchem.Symmetry.StructureSymmetry").
//!
//! \anchor SymmetryIBZMesh_usage
//! \par Usage
//! \include Symmetry/examples/IBZMesh.C
export module qchem.Symmetry.Lattice_3D.IBZMesh;
import std.compat;
export import qchem.Types;       // ivec3_t, rvec3_t

export namespace qchem::Symmetry::Lattice_3D
{

//! One irreducible k-point: the representative grid point of a star.
struct IBZPoint
{
    ivec3_t index;     //!< Grid index of the representative, each component in \f$[0,N)\f$.
    rvec3_t k;         //!< Fractional reciprocal coordinates \f$(\mathrm{index}+\mathrm{shift})/N\f$.
    double  weight;    //!< BZ-integration weight \f$|\mathrm{star}|/N_\mathrm{tot}\f$.
    int     starSize;  //!< Orbit multiplicity (number of full-grid points folded into this one).
};

//! The irreducible Brillouin zone of a Monkhorst-Pack grid.
struct IBZMesh
{
    ivec3_t               N;            //!< Grid divisions per axis.
    rvec3_t               shift;        //!< Fractional grid shift (units of one grid step).
    std::vector<IBZPoint> points;       //!< Irreducible representatives (lowest-index per star).
    std::vector<int>      ownerOfGrid;  //!< Per full-grid point: index into \c points (KMesh loop order).
    size_t                numOps=0;     //!< How many operations on k it was reduced under.

    size_t FullSize()  const {return size_t(N.x) * N.y * N.z;}   //!< \f$N_x N_y N_z\f$.
    double WeightSum() const;                                    //!< \f$\sum_k w_k\f$ (should be 1).
};

} // namespace
