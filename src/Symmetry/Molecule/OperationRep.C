// File: Symmetry/OperationRep.C  Representation of an orthogonal operation on a whole AO basis.
//! \file Symmetry/Molecule/OperationRep.C
//! \brief Representation of an orthogonal operation on a whole AO basis.
//! \ingroup qcSymmetry
//
// The angular-agnostic "whole-basis" layer above the per-LMultiplet reps: it combines the center
// permutation (an LMultiplet's center C -> R C, matched by lMultipletType) with each LMultiplet's own angular rep --
// CartesianLMultipletRep for a Cartesian-monomial LMultiplet, SphericalLMultipletRep for a real-solid-harmonic LMultiplet --
// plus the per-component normalization.  Living above BOTH per-LMultiplet reps is what lets one AoLMultiplet list
// mix conventions and resolves the CartesianRep <-> SphericalRep dependency (SphericalRep reuses
// CartesianLMultipletRep, so the dispatcher cannot live in either).
export module qchem.Symmetry.Molecule.OperationRep;
import std.compat;
import qchem.Symmetry.SymOp;                       // SymOp {W|tau} (the Cartesian-frame overload)
export import qchem.Symmetry.Molecule.LMultipletRep;   // LMultipletRep (the angular rep abstraction), rmat_t / rmat3d_t / rvec_t

export namespace qchem::Symmetry::Molecule
{

//---------------------------------------------------------------------------------------
// One angular LMultiplet as the representation builder sees it: its place in the permutation structure (center,
// lMultipletType so symmetry-equivalent LMultiplets match, offset in the global AO ordering) + per-component
// normalization + its angular rep.  The angular rep is an LMultipletRep (Cartesian or spherical -- the builder
// neither knows nor cares): AoLMultiplet owns no monomials/c2s and no angular-kind flag, so there is nothing to
// discriminate.  The per-basis extractor constructs the concrete LMultipletRep.
struct AoLMultiplet
{
    int                             lMultipletType;
    rvec3_t                         center;
    rvec_t                          norm;    //!< per-component normalization N_a (size = number of components)
    size_t                          offset;
    std::shared_ptr<const LMultipletRep> rep;     //!< the LMultiplet's angular operation rep (Cartesian or spherical)
    //! The LMultiplet's RADIAL function as a Gaussian contraction \f$\sum_k c_k\,r^l e^{-\alpha_k r^2}\f$ (raw
    //! coefficients; empty when the source is not Gaussian).  Informational -- what a consumer needs to
    //! RECOGNISE an LMultiplet (match it to an atomic calculation in the same primitives: the DFT+U contracted
    //! manifold, 2026-09-21), never to evaluate it.
    rvec_t                          exponents;
    rvec_t                          coefficients;

    size_t nComponents() const { return rep->nComponents(); }
};

// Representation matrix of the operation R (acting about `origin`) on the whole AO basis described by
// `lMultiplets`: a permutation of LMultiplets combined with each LMultiplet's angular rep (Cartesian or spherical) and
// per-component normalization.  Entry M(I,J) is the coefficient of normalized AO I in the transform of
// normalized AO J, so phi_J(R^{-1} r) = sum_I M(I,J) phi_I(r).  R |-> M(R) is a representation:
// M(R1) M(R2) = M(R1 R2).
rmat_t BuildOperationRep(const std::vector<AoLMultiplet>& lMultiplets, const rmat3d_t& R,
                         const rvec3_t& origin, double tol);
//! The same rep for an op given as \f$\{W|\tau\}\f$ in the CARTESIAN frame (\f$r\to Wr+\tau\f$, the molecular case of
//! \c Symmetry::SymOp: A = 1).  THROWS (std::logic_error) when an LMultiplet has no image -- \a g is not a symmetry of the basis --
//! because a caller can hand any op (the Representation face, V-BS-SYMMETRY S3).  σ is ignored (a spatial rep).
rmat_t BuildOperationRep(const std::vector<AoLMultiplet>& lMultiplets, const ::qchem::Symmetry::SymOp& g, double tol);
//! \brief The rep of the Cartesian ops \a ops on LMultiplets that all sit on ONE site and map onto THEMSELVES: block-diagonal,
//! one block per LMultiplet in \a lMultiplets order, each \f$(N_a/N_b)\,\mathrm{Rep}(b,a)\f$ -- the LMultiplet's angular rep carried
//! from its RAW components to its NORMALISED ones by \c AoLMultiplet::norm, exactly as \c BuildOperationRep does.  No centre
//! permutation and no image search (the centres, offsets and LMultiplet types are not read): a manifold of several
//! same-type LMultiplets on a site under its site group, where \c BuildOperationRep would match an LMultiplet to the FIRST
//! same-type LMultiplet at its image.  An empty op list is \f$C_1\f$ (the identity only).  One matrix per op.
std::vector<rmat_t> BuildOnSiteRep(const std::vector<AoLMultiplet>& lMultiplets, const std::vector<rmat3d_t>& ops);

} //namespace
