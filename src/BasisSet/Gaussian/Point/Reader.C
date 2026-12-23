// File: BasisSet/Gaussian/Point/Reader.C  Abstract interface for a molecular basis-set reader.
//! \file BasisSet/Gaussian/Point/Reader.C
//! \brief Abstract interface for a molecular basis-set reader.
//! \ingroup qcGaussian_BS
export module qchem.BasisSet.Gaussian.Point.Reader;
import std.compat;
export import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
export import qchem.Structure;
 
export namespace qchem::BasisSet::Gaussian
{
using namespace ::qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD;  // Cartesian glue moved out to PG_Cart_MnD

//-------------------------------------------------------------------------
//
//  Derived classes all read particular formats for the basis sets.
//
class Reader
{
public:
    virtual ~Reader() {};

    virtual GaussianRF*  ReadNext(const Site&)      =0;
    //! Position the reader at \a atom's entry.  THROWS when the file has no entry for that element: every
    //! caller goes on to ReadNext, so an absent element used to read the NEXT bytes as a Contraction (a garbage
    //! "angular-momentum label", 2026-10-21) -- an input error no basis construction can act on.
    virtual void             FindAtom(const Site&)      =0;
    virtual std::vector<int> GetLs   (           ) const=0;
};

//! One Contraction as read (its radial function) and the Ls it carries (two or more for a shared-exponent SP block).
struct ReadContraction { std::unique_ptr<GaussianRF> rf; std::vector<int> Ls; };
//! Every Contraction \a bsr holds for every atom of \a cl -- the ONE copy of the loop the three Gaussian IrrepBasisSet readers
//! (PG_Cart, PG_Spherical, PG_LibCint) each used to carry verbatim.  When two LMultiplets on one atom share a radial (same centre,
//! same exponents within 0.1 % -- \c GaussianRF::operator==, which ignores L), a duplicate is the same radial AND the same
//! l-set; a same-exponent LMultiplet of ANOTHER l is its own block.  For EVERY basis, orbital and fit alike:
//!   - orbital bases since 2026-10-26 (OpenWork "Two shells of DIFFERENT l sharing one exponent ... MERGED -- silently": NiO's
//!     Ni p 0.30 beside the Ni d window starting at 0.30 loaded +2 functions, not +12);
//!   - the FIT bases since 2026-10-31 (OpenWork "The molecular FIT bases drop their D shells"): they kept a historical merge
//!     that never added a new l, and every A1 file puts SP and D contractions on the same exponents, so N2's A1_coul loaded 32
//!     functions, not 68 -- the Coulomb fit 4-62 mHa low against PySCF's own A1_coul density fit.  The "Si2 size-consistency"
//!     that once argued for keeping it was an ill-posed SCF the d-less (spherical) Hartree had masked: a degenerate 3p^2 at
//!     integer occupation does not converge in PySCF either, with exact integrals or with the full fit.
//!
//! THE BASIS REPORT'S PER-ELEMENT CONTRACTIONS (OpenWork "The basis report has nFunctions per irrep but no shells per element", lane B
//! 2026-11-18): while it reads, this loop files one `basis.elements` row per ELEMENT of \a cl -- {element, Z, atoms, contractions
//! ("3s 2p 1d", Contractions per l as read, after the duplicate drop; an SP block counts once as s and once as p; the key was "shells" before V-NO-SHELL), nFunctions (per
//! atom: 2l+1 per l when \a spherical, else (l+1)(l+2)/2)}.  Silent unless a "basis" section is open (the caller's context: an
//! orbital build is, a fit basis built under "hamiltonian" is not), so the run report holds what the file gave the run and a
//! client (the GUI's Basis tab) reads it there instead of parsing the .bsd a second time.
std::vector<ReadContraction> ReadContractions(Reader& bsr, const Structure& cl, bool spherical);

} //namespace qchem::BasisSet::Gaussian

