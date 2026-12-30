// File: BasisSet/GSpaceDensityProjector.C  A density's ρ̃(G) on a plane-wave fit basis: the OVERLAP projector over {G}.
//! \file BasisSet/GSpaceDensityProjector.C
//! \brief A density's ρ̃(G) on a plane-wave fit basis: the OVERLAP projector over {G}.
//! \ingroup qcBasisSet
//
// V-ONE-OF-N 3c (doc/Records/VOneOfN_D2Design.md §2a row 10, §3): what every G-space client of a density asks for -- the Hartree
// fitter (GSpaceDensityFitter), the ρ̃ mixers, the XC and local-PP terms -- is the density's overlap projections on an orthonormal
// {G} basis, ρ̃(G).  Before 3c each asked the density through its own face (FourierDensity::GetFourierDensity), a second entry
// beside ρ::Project.  Now the density projects itself onto THIS object and nobody names a Fourier face:
//   - a density with a matrix contracts its D into the per-block OVERLAP forward (GSpacePairProjectionIntegrator);
//   - a density with no D is asked for its field: its own Fourier components when it knows them (AnalyticFourier), else sampled on
//     the raster and transformed;
//   - a k-composite star-averages the sum once (StarAverage), with the ops it owns.
// No kernel anywhere: the Coulomb kernel is the Hartree physics round's (GSpaceDensityFitter::Repulsion), never a projection's.
export module qchem.BasisSet.GSpaceDensityProjector;
import std.compat;
export import qchem.BasisSet.PairProjector;     // what the factory returns: the one projection face a density answers
export import qchem.BasisSet.Orbital_DFT_IBS;   // cFIT_SF_ABS (the fit basis it projects onto)
export import qchem.BasisSet;                   // BasisSet_DFT (whose blocks' tables it holds)

export namespace qchem::BasisSet
{

//! \brief The ρ̃ projector of densities on \a orbitals' blocks onto the plane-wave fit basis \a sf: the overlap projection on its orthonormal {G}, with the k-composite's
//! star-average timed under \a starAverageBucket (each client keeps its own ledger row).  Clients hold the FACE: they only ever ask
//! \c density.Project(*p).  THROWS when \a sf is not orthonormal or has no raster.
std::unique_ptr<PairProjector<dcmplx>> MakeGSpaceDensityProjector(const BasisSet_DFT<dcmplx>& orbitals, std::shared_ptr<const cFIT_SF_ABS> sf,
                                                                  std::string starAverageBucket="scf: rho-tilde IBZ star-average (SymmetrizeGMap)");

//! \brief THE DENSITY FIT'S PROJECTION FACE: the plane-wave density fit \a densityFit (the Hartree ball, from
//! \c BasisSet_DFT::CreateCDFitBasisSet) as the overlap basis its ρ̃ projectors read, co-owned through \a densityFit (an aliasing
//! \c shared_ptr).  The CD-to-SF association of ONE object lives here, the factory's abstract-to-abstract cross-cast, shared by the
//! Hartree fitter's factory and the ρ̃ mixers' (V-MIXER-GBALL: the mixer's G-space is the density's).  THROWS when the fit has none.
std::shared_ptr<const cFIT_SF_ABS> ProjectionFaceOf(const std::shared_ptr<const cFIT_CD_ABS>& densityFit);

} //namespace
