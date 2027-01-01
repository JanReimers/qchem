// File: BasisSet/Gaussian/Point/Factory.C  Public entry point for building a molecular orbital basis set.
//! \file BasisSet/Gaussian/Point/Factory.C
//! \brief Public entry point for building a molecular orbital basis set.
//! \ingroup qcGaussian_BS
//
// A molecular basis is chosen along THREE ORTHOGONAL axes; every combination is valid.  Mind the word
// "basis": in code a `BasisSet` is an OBJECT (what this Factory returns) -- it is NOT what the first axis
// selects.  The three axes are:
//
//   1. BasisSetData -- WHICH canned data set.  A named, externally generated, optimized table of (mostly
//      radial) exponents + contraction coefficients, shipped as a data file (DZVP, TZVP, ...).  This is the
//      "basis set" a chemist names; it says nothing about how the functions are represented or integrated.
//   2. Engine       -- HOW the integrals over that basis are computed: MnD (McMurchie-Davidson, our native
//      code) or LibCint (the external library).  Same functions, same numbers, different machinery -- a cross-check /
//      performance axis.  (LibCint has no pseudopotential, point-charge and gradient integrals: IntegralsProvided says so.)
//   3. Angular      -- the ANGULAR representation of the in-code basis functions: Cartesian Gaussians
//      ((l+1)(l+2)/2 per LMultiplet, carrying l>0 contaminants) or real Spherical harmonics (2l+1 per LMultiplet).
//
// A basis named by its file STEM (any .bsd in the data directory, e.g. a deck's "dzvp") is
// FactoryFromFile(BasisFileOfName(stem), ...).  The library takes no json: a deck's names are read in the
// policy layer (OOD-SOLID V-JSON-AT-THE-EDGE, lane B 2026-12-03, which retired the json door).
export module qchem.BasisSet.Gaussian.Point.Factory;
import std.compat;
export import qchem.BasisSet;
export import qchem.Structure;
export import qchem.BasisSet.Gaussian.IntegralEngine;         // IntegralGroup
export import qchem.BasisSet.Gaussian.Point.LMultipletTrim;   // the vet-stage trim the data file is read through

export namespace qchem::BasisSet::Gaussian
{
    // Axis 1 -- the canned, optimized, externally generated (mostly-radial) basis-set DATA FILE.  The
    // "...Data" suffix disambiguates from the BasisSet OBJECT in code.  A basis is NAMED by its file stem
    // (qchem.BasisSet.Gaussian.Point.BasisFiles: BasisNames / BasisFileOfName) -- every .bsd in the data
    // directory is usable by name (json "basis", the deck's basis.data) with NO registration.  This enum is
    // only the compile-time-checked C++ HANDLE for the files code names directly: one value + one stem in
    // Imp/Factory.C's theStems, whose enum name is the stem upper-cased (CleanCode D-BASIS-REGISTRY).
    // (SIPP = ad-hoc Si/O valence set used only by the pseudopotential regression tests in A_PP.
    //  SIPP_SR = the same, most-diffuse primitives dropped, so the periodic Bloch overlap stays
    //  well-conditioned in a solid -- for GPW bulk crystals; see BasisSetData/sipp_sr.bsd.)
    //  VALENCE_LOWQ = the low-q GTH-pseudopotential valence basis GENERATED from atomic pseudo-atom SCFs
    //  (qchem.ValenceBasisGen); organised by TYPE (one file, all elements) for GPW multi-species work
    //  (NaF/CsI, doc/GPWPlan.md sec 1).  Grows one element block at a time; Low/Medium/High + SZ/DZ/TZ
    //  variants will be sibling files.
    //! VALENCE_LOWQ_SPH: the SR file with the Mn TRUE-s window restored -- SPHERICAL-d arms ONLY
    //! (under Cartesian d it reproduces the contaminant rank deficiency; doc/SphericalLatticePlan.md I3).
    //! VALENCE_LOWQ_VA / _VB: the EXACT-SPAN variants of _SPH that CP2K also holds function-for-function
    //! (its VALENCE-LOWQ-V{A,B} entries) -- VA = N 118 on the MnO magnetic cell, VB = N 128.  Both codes
    //! hold VA at FULL RANK, which is what makes doc/Benchmark.md's MnO rows a comparison.  Spherical-d only.
    enum class BasisSetData { DZVP, DZVP2, TZVP, ORB, ORB1, SIPP, SIPP_SR, VALENCE_LOWQ, VALENCE_LOWQ_SR, VALENCE_LOWQ_SR2, VALENCE_LOWQ_SPH, VALENCE_LOWQ_VA, VALENCE_LOWQ_VB };

    //! PROVENANCE (C4 step 4, D-BASIS-PP): a valence basis file may declare, in its preamble (before the first lone `!`),
    //! the pseudopotential valence count each element block was generated for -- the line
    //! `PP-PROVENANCE F=7 O=6 Mn=7` (valgen writes it).  \c CheckPPProvenance THROWS, naming file, element, declared
    //! and requested q, when \a species asks for a different q than a block declares; an element or a whole file
    //! that declares nothing is accepted (legacy all-electron files carry no tag).  Pure parse of the file's
    //! own header: the BasisSet library does not know the pseudopotential library, the caller passes {element, q}.
    void CheckPPProvenance(const std::string& bsdFile, const std::vector<std::pair<std::string,int>>& species);
    void CheckPPProvenance(BasisSetData data,          const std::vector<std::pair<std::string,int>>& species);

    //! THE ANGULAR VIEW A BLOCK NEEDS (2026-11-14, OpenWork "The deck's basis.spherical refusal reads basis.data"): a file may declare, in
    //! its preamble, the elements whose block is CARTESIAN-ONLY -- the line `CARTESIAN-ONLY Mn` -- because that block's s span lives in
    //! the s-type contaminants r^2 e^{-a r^2} of its Cartesian d LMultiplets, which the spherical view removes (valence_lowq_sr's Mn: 2 s
    //! functions, the d contaminants doing the mid-s work).  Returns those symbols upper-cased; empty = nothing declared.  The property is
    //! the FILE's, so a caller judges the file a run reads, never the name it is labelled with.  Pure parse of the preamble (before the
    //! first lone `!`), as \c CheckPPProvenance's.
    std::set<std::string> CartesianOnlyElements(std::istream& bsd);
    //! \c CartesianOnlyElements of the basis file \a bsdFile (a stem in BasisSetData/, or a path).
    std::set<std::string> CartesianOnlyElements(const std::string& bsdFile);

    //! The file STEM a registered handle names ("valence_lowq_sr2") -- its name everywhere outside C++.
    std::string BasisName(BasisSetData data);
    //! The handle of a registered NAME (any case), or false: the deck keeps a typed \c data for a registered file and a
    //! \c file for any other stem.
    bool RegisteredBasis(const std::string& name, BasisSetData& data);

    // Axis 2 -- the integral engine (orthogonal to the data set and the angular representation).
    enum class Engine { MnD, LibCint };
    //! \brief The engine of every group of integrals: one for all of them, and another for each group stated in \c groups.
    //!
    //! A mix is only ever what the user states; nothing in the code makes one.  \c Engine converts to it, so naming one engine is enough where one is meant.
    struct EngineChoice
    {
        Engine                         everything = Engine::MnD;
        std::map<IntegralGroup,Engine> groups;   //!< the groups another engine computes
        EngineChoice() = default;
        EngineChoice(Engine all, std::map<IntegralGroup,Engine> others = {}) : everything(all), groups(std::move(others)) {}
        bool operator==(const EngineChoice&) const = default;
    };

    //! \brief The groups of integrals a basis on \a engine provides, each with the name of the engine that computes it.  The setup asks before anything is
    //! computed (policy IntegralEngines).
    std::map<IntegralGroup,std::string> IntegralsProvided(const EngineChoice& engine);

    // Axis 3 -- the angular representation of the in-code basis functions (orthogonal to the other two).
    enum class Angular { Cartesian, Spherical };

    // C++ entry point (compile-time typo-proof).  The three axes are independent; all combinations are valid.
    //! \a trim: LMultiplets to read the file WITHOUT (doc/Pins.md pin 22's vet-stage trim) -- empty = the file as
    //! written.  Applied by a Reader decorator, so every engine/angular combination honours it alike.
    Real_BS* Factory(BasisSetData data, const Structure* cl,
                     const EngineChoice& engine = {}, Angular angular = Angular::Cartesian,
                     const LMultipletTrim& trim = {});
    //! The retired json door (OOD-SOLID V-JSON-AT-THE-EDGE, lane B 2026-12-03) fails to COMPILE: nlohmann::json converts implicitly to any
    //! enum, so a leftover \c Factory(json, cl) would otherwise bind to the \c BasisSetData overload and throw a json type_error at RUN
    //! time (two ResponseKernel tests did, on the first sweep).  Any first argument but a \c BasisSetData lands here, deleted.
    template <class Arg> requires (!std::is_same_v<std::remove_cvref_t<Arg>, BasisSetData>)
    Real_BS* Factory(const Arg&, const Structure*, const EngineChoice& = {}, Angular = Angular::Cartesian, const LMultipletTrim& = {}) = delete;

    //! The same, from a basis FILE rather than a registered \c BasisSetData: \a bsdFile is a bare name in the shipped
    //! BasisSetData directory, or any path (contains a '/') -- the deck's \c basis.file override, so a new .bsd can be
    //! tried without touching the registry or rebuilding.  \c Factory(BasisSetData,...) is this with the registered name.
    Real_BS* FactoryFromFile(const std::string& bsdFile, const Structure* cl,
                             const EngineChoice& engine = {}, Angular angular = Angular::Cartesian,
                             const LMultipletTrim& trim = {});

    //! The Coulomb (Dunlap) fit basis read from \a bsdFile (a bare name in the shipped BasisSetData directory, e.g. "A1_coul.bsd", or a
    //! path), in the angular form of the orbital basis it pairs with and on the run's \a engine.  MECHANISM only: WHICH file is the setup's policy
    //! (\c MoleculeSetup, policy \c CoulombFit), never chosen here.  \a name is the fit basis's reported name.
    rFIT_CD_ABS* CoulombFitFromFile(const std::string& bsdFile, const std::string& name, const Structure* cl, const EngineChoice& engine, Angular angular);

    //! The highest l of \a engine's Coulomb integrals: the highest a Coulomb fit function of its may have.
    int CoulombIntegralLMax(const EngineChoice& engine);
}
