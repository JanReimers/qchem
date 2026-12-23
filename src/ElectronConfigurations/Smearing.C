// File: ElectronConfigurations/Smearing.C  The occupation SMEARING functions: Fermi-Dirac, Methfessel-Paxton (order N, N = 0 is Gaussian) and
//! \file ElectronConfigurations/Smearing.C
//! \brief The occupation SMEARING functions: Fermi-Dirac, Methfessel-Paxton (order N, N = 0 is Gaussian) and Marzari-Vanderbilt (cold).
//! \ingroup qcElConfig
// Marzari-Vanderbilt (cold).
//
// One value type answers, for one level at energy e under a chemical potential mu, with y = (e - mu)/sigma:
//   f(y)        the occupation fraction (MP order >= 1 dips slightly NEGATIVE, so D is not PSD; MP and cold smearing overshoot 1);
//   delta(y)    = -df/dy, so df/de = -delta/sigma (the response weight's intraband limit, the mu solve's slope);
//   sigma w(y)  this level's share of the generalised entropy term "-TS" (per unit capacity), w(y) = INT_{-inf}^{y} t delta(t) dt.
// WHY that w: with A = sum_i g_i [f_i e_i + sigma w(y_i)] (+ the density's own terms), dA/de_i - mu dN/de_i = g_i f_i exactly when
// w'(y) = y delta(y), so A is variational in the levels at fixed N for EVERY flavour (Methfessel & Paxton PRB 40, 3616 (1989);
// Marzari et al. PRL 82, 3296 (1999)), and forces / stress keep the Fermi-Dirac form.  For Fermi-Dirac w = f ln f + (1-f) ln(1-f),
// the Mermin entropy.  Each closed form below is checked against w' = y delta by the unit gates (src/ElectronConfigurations/tests/
// Smearing.C), never trusted from a table.
//
// Electronic-structure physics, so it lives in qcElConfig (below both its importers, OrbitalView and SCFParams): moved from qcMath by
// the qcMath module review (user ruling 2026-12-22, "yes qcElConfig").
export module qchem.Smearing;
import std.compat;

export namespace qchem
{

struct Smearing
{
    enum class Kind { FermiDirac, MethfesselPaxton, MarzariVanderbilt };
    Kind   kind  = Kind::FermiDirac;
    double width = 0.0;   //!< sigma, Hartree (kT for Fermi-Dirac); 0 = OFF (integer fills)
    int    order = 1;     //!< Methfessel-Paxton only: N >= 0 (0 is plain Gaussian smearing)

    static Smearing FermiDirac(double kT) { return {Kind::FermiDirac, kT, 1}; }

    bool   IsOn() const { return width>0.0; }
    //! \f$f\f$ of a level at \a e under \a mu.  THROWS on width <= 0 (an integer fill is not a smearing).
    double Occupation(double e, double mu) const;
    //! \f$\tilde\delta(y)=-df/dy\f$: \f$df/de=-\tilde\delta/\sigma\f$.  Negative in places for MP (order >= 1) and MV.
    double Delta(double e, double mu) const;
    //! The level's \f$-TS\f$ share per unit capacity, \f$\sigma\,w(y)\f$ (\f$\le0\f$ for Fermi-Dirac and Gaussian; either sign otherwise).
    double MinusTS(double e, double mu) const;
    //! Can an occupation go NEGATIVE (so \f$D=\sum f|C\rangle\langle C|\f$ is not positive semi-definite, doc/Pins.md pin 7)?  Methfessel-
    //! Paxton order \f$\ge1\f$ only.  Cold smearing stays \f$\ge0\f$ (it overshoots 1 instead, to ~1.08); Fermi-Dirac and Gaussian stay in [0,1].
    bool   NegativeOccupations() const { return width>0.0 && kind==Kind::MethfesselPaxton && order>=1; }
    //! \f$|y|\f$ beyond which \f$f\f$ is exactly 0 or 1 in double precision: the mu solve pads its bracket by \f$\pm\f$Reach\f$\cdot\sigma\f$.
    double Reach() const;
    //! \brief THE ZERO-WIDTH WEIGHT \f$w_0\f$: \f$E(\sigma\to0)\approx A-w_0(-TS)\f$.  DERIVATION (a smooth DOS \f$g\f$ at \f$\varepsilon_F\f$,
    //! \f$M_2=\int y^2\tilde\delta\,dy\f$): \f$E-E_0=\tfrac12 g\sigma^2M_2\f$ and \f$-TS=g\sigma^2\int w\,dy=-g\sigma^2M_2\f$ (by parts), so
    //! \f$A-E_0=-\tfrac12g\sigma^2M_2\f$ and \f$E_0=A-\tfrac12(-TS)+O(\sigma^3)\f$.  Fermi-Dirac and Gaussian (\f$M_2\ne0\f$) take \f$\tfrac12\f$
    //! (the Sommerfeld \f$(E+A)/2\f$); MP order \f$\ge1\f$ and MV are BUILT with \f$M_2=0\f$, so their \f$A\f$ has no \f$\sigma^2\f$ bias and is
    //! itself the estimate (\f$w_0=0\f$): its residual is \f$O(\sigma^{2N+2})\f$ (MP) or \f$O(\sigma^3)\f$ (MV).
    double SigmaToZeroWeight() const;
    //! "Fermi-Dirac", "Gaussian", "Methfessel-Paxton order N", "Marzari-Vanderbilt (cold)".  (The deck's spellings, "fd", "gaussian",
    //! "mp", "mv", are the deck reader's: Calculation/Imp/DeckJson.C, beside the parser of the same words.)
    std::string Name() const;

    friend bool operator==(const Smearing&, const Smearing&) = default;
};

} // namespace qchem
