// File: Mesh/SitePartition.C  The site partition of ANY point set: how much of each point belongs to each atom of a structure.
//! \file Mesh/SitePartition.C
//! \brief The site partition of ANY point set: how much of each point belongs to each atom of a structure.
//! \ingroup qcMesh
//
// WHY (controller ruling 2026-11-28, lane B; the user's framework-vs-efficiency rule): the integrated site moments and charges
// \f$\mu_A=\int w_A(\rho_\uparrow-\rho_\downarrow)\f$ were answerable only on an atom-centred Becke mesh, whose points come in site
// blocks.  A uniform XC raster has no site blocks, so a run on it lost the moments AND the order-collapse detector built on them -- a
// hole in the library, not a policy.  The partition is a property of the STRUCTURE (where the atoms are), not of the quadrature, so it
// can be asked at any point: this face answers it for a point set the caller holds, and the caller integrates with its own weights.
//
// One partition, two homes for its arithmetic (qchem.Mesh.BeckePartition): the molecular Becke weights and the periodic ones summed over
// each cell atom's images.  The atom-centred mesh and this face therefore integrate the SAME observable by two quadratures.
export module qchem.Mesh.SitePartition;
import std.compat;
export import qchem.Types;   // rvec_t, rvec3vec_t
export namespace qchem::qcMesh
{

//! \brief THE SHARES OF A POINT SET among the sites (one value per (point, site) pair with a non-zero share; CSR by point).
//! Built once for a fixed point set and a fixed geometry -- a pure function of fixed inputs, which is why its holder may cache it.
class SiteShares
{
public:
    SiteShares()=default;
    //! \a begin has NPoints()+1 entries; point g's shares are \a site / \a share over [begin[g], begin[g+1]).
    SiteShares(size_t nSites, std::vector<size_t> begin, std::vector<uint32_t> site, std::vector<double> share);
    size_t NSites () const {return itsNSites;}
    size_t NPoints() const {return itsBegin.empty() ? 0 : itsBegin.size()-1;}
    //! \f$\int s_A f = \sum_g w\,s_A(r_g)\,f_g\f$ per site, for a field \a f at the points (NPoints() values) on a rule with the SAME
    //! weight \a w at every point (a uniform raster's \f$\Omega/N\f$).  Throws on a length mismatch.
    rvec_t Integrals(const rvec_t& f, double w) const;
    //! The same on a rule with its own weight \a w[g] at each point (a general mesh's \c Weights()).
    rvec_t Integrals(const rvec_t& f, const rvec_t& w) const;
    //! \f$\max_g|\sum_A s_A(r_g)-1|\f$: the partition-of-unity residual (roundoff for a converged gather).
    double MaxUnitDeviation() const;
    //! \f$\max_{g,A}|s_A(r_g)-s'_A(r_g)|\f$ against \a other on the same points and sites (a share absent from one record reads 0 there).
    //! CLIENT: the orbit route's identity gate, two routes to one partition compared share by share.  Throws on a shape mismatch.
    double MaxDeviationFrom(const SiteShares& other) const;
    size_t Entries() const {return itsShare.size();}   //!< the stored (point, site) shares
    double Bytes  () const {return double(itsBegin.size()*sizeof(size_t)+itsSite.size()*(sizeof(uint32_t)+sizeof(double)));}
    //! \a f(site, share) for each stored share of point \a g, in ascending site order.
    template <class Fn> void ForEachShare(size_t g, Fn&& f) const
    {
        for (size_t q=itsBegin[g]; q<itsBegin[g+1]; q++) f(itsSite[q], itsShare[q]);
    }
private:
    size_t                itsNSites=0;
    std::vector<size_t>   itsBegin;
    std::vector<uint32_t> itsSite;
    std::vector<double>   itsShare;
};

//! \brief THE SITE PARTITION of one fixed structure: the share of each of its sites at any point.  Realized where the structure's type
//! is known (qchem.Structure.MeshFactory: a cell's periodic partition, a molecule's, an atom's), handed out by the structure's
//! \c MeshMaker.  CLIENT: a quadrature whose points carry no site blocks (the uniform raster's \c DensitySampler::SiteIntegrals).
class SitePartition
{
public:
    virtual ~SitePartition()=default;
    virtual size_t      NSites  () const=0;
    //! The shares at \a points (Cartesian, bohr).  Threaded over the points; the cost is the partition's (a periodic Becke gather per
    //! point), so the caller builds this ONCE per point set.
    virtual SiteShares  Shares  (const rvec3vec_t& points) const=0;
    //! One line for the run report: which partition, at which parameters.
    virtual std::string Describe() const=0;
};

} // namespace qchem::qcMesh
