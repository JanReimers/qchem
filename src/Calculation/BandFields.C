// File: Calculation/BandFields.C  A crystal's orbitals in a 3D view: a level's |psi|^2 or signed psi, and the band density of a window.
//! \file Calculation/BandFields.C
//! \brief A crystal's orbitals in a 3D view: a level's |psi|^2 or signed psi, and the band density of a window.
//! \ingroup qchem
//
// WHY (OpenWork §2 "Crystal orbitals in the GUI's 3D view"; lane G design note lane-g-crystal-orbitals-DESIGN.md, the user's picks
// 2026-12-09: |psi|^2 of a level, the band density in total / up / down / up - down, the signed orbital at Γ and the TRIMs only).
// A converged molecule draws every orbital; a crystal drew only rho and m, because a Bloch orbital at k is complex and what to show
// of it is a choice.  The choices live HERE, once, for both doors that draw one: the live facade (\c SolidCalculation::MakeLevelField /
// \c MakeBandDensity) and a saved state's view (\c StateView), so a reopened run draws the same field as the live one.
//
// THE CHOICES (each files a \c policy row where it fires, priority 3: a run reports what it chose for the user):
//  - |psi|^2 of one partner of a DEGENERATE level depends on an arbitrary rotation inside the set; their sum does not.  So a level's
//    |psi|^2 is summed over its set: the levels at the same k and spin within scf.MergeTol (the width the occupations share a level over).
//  - Re psi at a general k is not a fact: psi carries an arbitrary global phase.  At Γ and at a time-reversal-invariant k (2k a
//    reciprocal-lattice vector) one phase makes psi real; elsewhere the signed orbital is REFUSED with the reason.
//  - A band density counts each picked level FULL (its capacity g: VASP PARCHG's convention), so a conduction band draws; it goes through
//    the run's own density maker, so the band density of every occupied band of an insulator IS rho.
//  - A crystal's HOMO / LUMO is its band-edge state, VBM / CBM (the user's pick): the highest occupied / lowest not-full level, widened
//    by scf.MergeTol so the degenerate set at the band-edge k is whole.
module;
export module qchem.BandFields;
import std.compat;
export import qchem.Types;            // rvec3_t, rvec_t, dcmplx
export import qchem.ScalarFunction;   // what every answer is
export import qchem.Outcome;          // the refusals
export import qchem.Symmetry.Spin;    // Spin: a level's channel

export namespace qchem::BandFields
{

//! What a level's field shows.
enum class LevelField
{
    Modulus2,   //!< \f$|\psi_{nk}|^2\f$ summed over the level's degenerate set at its k and spin (each orbital integrates to 1 over the cell)
    Signed      //!< the real orbital \f$\mathrm{Re}(e^{-i\theta}\psi)\f$, at Γ or a time-reversal-invariant k only, where one phase θ makes ψ real
};

//! Which levels a band density sums.  Each picked level counts FULL (its capacity, whatever its occupation: VASP PARCHG's convention),
//! so a window shows band CHARACTER, not the occupied density: it is the run's density only when it picks exactly the occupied levels
//! and each is full (an insulator).  A part-filled level (smearing, a fixed moment) enters the occupied density at its occupation, which
//! a window cannot state: that client weights the level's own field (\c LevelField) by it.
struct BandWindow
{
    enum class Kind
    {
        Bands,      //!< band indices [lo, hi], counted from 0 at EACH k and spin across that k's symmetry blocks
        Energies,   //!< eigenvalues in [lo, hi] hartree
        VBM,        //!< the highest occupied level and its degenerate set (within scf.MergeTol): a crystal's HOMO; lo, hi unused
        CBM         //!< the lowest level that is not full, likewise: a crystal's LUMO
    };
    Kind   kind = Kind::Bands;
    double lo   = 0.0;
    double hi   = 0.0;
};

//! The spin channel of a band density.  An unpolarized run's Up and Down are each half its total, and its Moment is the zero field.
enum class SpinChannel { Total, Up, Down, Moment };

//! Why a crystal-orbital field was not drawn.
struct FieldRefusal
{
    enum class Why { NoState, OutOfRange, NotReal, EmptyWindow };
    Why         why = Why::NoState;
    std::string details;   //!< one sentence, with "-- To fix this, please ..." where the user can act
};

//! True when \f$k\equiv-k\f$ modulo the reciprocal lattice (2k integer, k fractional): Γ and the TRIMs, where a Bloch orbital can be real.
bool IsTimeReversalInvariant(const rvec3_t& k);

//! One level as these choices see it: its energy, PHYSICAL occupation, capacity, k (fractional) and spin.
struct LevelRef
{
    double  e = 0.0;
    double  f = 0.0;
    double  g = 0.0;
    rvec3_t k{0.0, 0.0, 0.0};
    Spin    s = Spin::None;
};

//! \brief The indices of level \a i's DEGENERATE SET in \a levels: the levels at its k and spin within \a mergeTol of it (itself included).
//! Files a \c CrystalLevelSet row when the set has more than one member (\a label names the level).
std::vector<size_t> DegenerateSet(const std::vector<LevelRef>& levels, size_t i, double mergeTol, const std::string& label);

//! \brief THE WINDOW'S WEIGHTS: for every block (its levels in their own orbital order), the capacity g of each level \a window picks and 0
//! for the rest, over BOTH spins.  \a channel and \a polarized only choose whose band EDGE a VBM / CBM window is (a polarized Up channel
//! finds the up edge); the channel itself is read off the restored density (\c MakeChannelField), because a magnetic group's spin-pair
//! projection mixes the two spins' D.  Files a \c CrystalBandEdge row for VBM / CBM.  REFUSED (\c EmptyWindow) when no level is picked.
Outcome<std::vector<rvec_t>, FieldRefusal> WindowWeights(const std::vector<std::vector<LevelRef>>& blocks, const BandWindow& window,
                                                         SpinChannel channel, bool polarized, double mergeTol);

//! \brief The asked spin channel of a band density: \a density with its channel VIEWS \a up and \a down (both null when it resolves no
//! spin), owned by the answer.  Unpolarized: Up and Down are half the total, Moment the zero field.
std::unique_ptr<ScalarFunction<double>> MakeChannelField(std::unique_ptr<const ScalarFunction<double>> density, const ScalarFunction<double>* up,
                                                         const ScalarFunction<double>* down, SpinChannel channel);

//! \brief \f$\sum_i|\psi_i|^2\f$ over a degenerate set, its real and complex members BORROWED (they must outlive the answer).
std::unique_ptr<ScalarFunction<double>> MakeModulus2(std::vector<const ScalarFunction<double>*> real, std::vector<const ScalarFunction<dcmplx>*> cplx);

//! \brief The signed orbital: a REAL orbital is itself (borrowed).
std::unique_ptr<ScalarFunction<double>> MakeSigned(const ScalarFunction<double>& psi);
//! \brief The signed orbital of a COMPLEX one at Γ or a TRIM: \f$\mathrm{Re}(e^{-i\theta}\psi)\f$ with \f$\theta=\tfrac12\arg\sum_p\psi(r_p)^2\f$
//! over the \a probe points (a grid of the cell: basis-neutral, a plane-wave orbital included), \a psi borrowed.  REFUSED (\c NotReal) when
//! the imaginary rest on the probe exceeds 1e-6 of max|psi| (degenerate partners mixed into a combination no global phase makes real),
//! filing a \c CrystalSignedOrbital row.  \a label and \a k name the level in the refusal.
Outcome<std::unique_ptr<ScalarFunction<double>>, FieldRefusal> MakeSigned(const ScalarFunction<dcmplx>& psi, const rvec3vec_t& probe,
                                                                          const std::string& label, const rvec3_t& k);
//! \brief The refusal of a signed orbital at a k that is not Γ or a TRIM (\a label, \a k name the level), filing its \c CrystalSignedOrbital row.
FieldRefusal SignedNotTimeReversalInvariant(const std::string& label, const rvec3_t& k);

} // namespace qchem::BandFields
