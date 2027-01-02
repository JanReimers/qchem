// File: BasisSet/Gaussian/Lattice/ImageWalk.C  The one enumeration of lattice images behind every Gaussian lattice sum.

//! \brief qchem.BasisSet.Gaussian.Lattice.ImageWalk: the one enumeration of lattice images behind every Gaussian lattice sum.
//! \ingroup qcGaussian_BS
//!
//! \par Usage
//! \include BasisSet/Gaussian/examples/ImageWalk.C
export module qchem.BasisSet.Gaussian.Lattice.ImageWalk;
import std.compat;
import qchem.LatticePoints;   // LatticePointsInSphere
import qchem.UnitCell;
import qchem.Types;

export namespace qchem::BasisSet::Gaussian
{

//! \brief Calls \a visit(n, R_n) for every lattice image \f$R_n\f$ with \f$|d-R_n|\le\f$ \a reach, where \f$d=R_a-R_b\f$ is the separation
//! of the two centres in the home cell: the images at which function b, moved by \f$R_n\f$, is within \a reach of function a.
//! n rises in the order (x, y, z), x slowest.
//!
//! \a reach must come from an \f$\varepsilon\f$ bound on the quantity that the caller sums, never from a chosen radius (doc/Pins.md pin 1).
//! It must be positive.
//!
//! The lattice points are enumerated in a sphere about \f$R_n=0\f$, but the kept ones lie about \f$d\f$, so that sphere has the radius
//! \a reach + \f$|d|\f$ (triangle inequality).  A smaller allowance, such as \a reach + the longest cell edge, misses whole layers of images:
//! in the rhombohedral cell of antiferromagnetic MnO, \f$|d|\f$ is up to 2.1 times the edge.
template <class Visit> void ForEachImage(const UnitCell& cell, const rvec3_t& d, double reach, Visit&& visit)
{
    for (const ivec3_t& n : LatticePointsInSphere(cell, reach+norm(d)))
    {
        const rvec3_t R=cell.ToCartesian(rvec3_t(double(n.x),double(n.y),double(n.z)));
        const rvec3_t s=d-R;
        if (s.x*s.x+s.y*s.y+s.z*s.z <= reach*reach) visit(n, R);
    }
}

} // namespace
