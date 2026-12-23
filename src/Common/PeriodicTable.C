// File: Common/PeriodicTable.C  The periodic table: reference data per element.
//! \file
//! \ingroup qcCommon
//! \brief qchem.PeriodicTable: per-element reference data read once from src/Common/Data (symbols and valence configurations,
//! Saito's HF energies, NIST's LDA energies and first-cation configurations, Tatewaki's DHF energies, Bragg-Slater radii, Slater's
//! alpha and Pauling electronegativities), through \c thePeriodicTable().  Pure data: the oracle printers that compare a run against
//! it live in qcOracle (CLIapps/Oracle; user ruling 2026-12-22).
module;

//! \brief qchem.PeriodicTable: per-element reference data (symbols, valence configurations, reference atom energies, radii), read once.
//! \ingroup qcCommon
//!
//! \par Usage
//! \code
//! import qchem.PeriodicTable;
//! const auto& pt = qchem::thePeriodicTable();      // the one shared, immutable table
//! size_t Z  = pt.GetZ("Fe");                       // 26; 0 for an unknown symbol
//! std::string s = pt.GetSymbol(8);                 // "O"
//! double Ehf = pt.GetEnergyHF(Z);                  // Saito's HF energy (Ha), an oracle for the atom tests
//! std::optional<double> r = pt.GetBraggSlaterRadius(Z);   // bohr; empty where the table has none
//! \endcode
//! A \a Z outside the table THROWS (it is a run-time value, so the table checks it at its entry).
export module qchem.PeriodicTable;
import std.compat;
// (no math import: the periodic table is pure data -- string/double -- so qcCommon stays math-free.  The json readers are the Imp's:
// the records are plain data, V-JSON-AT-THE-EDGE remainder.)

export namespace qchem   // was the global namespace (module review of qcCommon, step 7 finding 3)
{
    const int N_Elements=110;

        struct OrbitalRecordSaito
    {
        OrbitalRecordSaito() = default;
        //! Built by the Imp's json reader only.  A json argument is a COMPILE error: without this deleted constructor the struct is an
        //! aggregate, and C++20's parenthesized aggregate init would feed the json to the FIRST field (json converts implicitly to any
        //! number) and throw a json type_error at run time -- as a leftover call to the retired json constructor did.
        template <class J> requires (!std::is_same_v<std::remove_cvref_t<J>, OrbitalRecordSaito>) explicit OrbitalRecordSaito(const J&) = delete;
        std::string Symbol;
        double  Energy_HF;
        double  Energy_DFT;
        std::vector<double> r_moments; //<r^2>, <r^1>, <r^-1>, <r^-2>, <r^-3>,
    };

    struct ElementRecordSaito
    {
        ElementRecordSaito() = default;
        //! Built by the Imp's json reader only.  A json argument is a COMPILE error: without this deleted constructor the struct is an
        //! aggregate, and C++20's parenthesized aggregate init would feed the json to the FIRST field (json converts implicitly to any
        //! number) and throw a json type_error at run time -- as a leftover call to the retired json constructor did.
        template <class J> requires (!std::is_same_v<std::remove_cvref_t<J>, ElementRecordSaito>) explicit ElementRecordSaito(const J&) = delete;
        size_t      Z;
        std::string Symbol;
        std::string ValConfigString;
        std::string Term;
        size_t      NUnpaired;
        size_t      MaxL;
        size_t      ValConfig[4]; //spdf
        double      Energy_HF;  //Saito, Shiro L. Hartree–Fock–Roothaan energies and expectation values for the neutral atoms He to Uuo: The B-spline expansion method, Atomic Data and Nuclear Data Tables, 95,6, 836--870
        double      Energy_DFT; //NIST https://math.nist.gov/DFTdata/atomdata/tables/ptable.html
        double      Energy_DHF=0.0; //Relativistic DHF total energy (TE_rel) from doc/DHF_GS_Energies_rel.json
        std::string FirstCationConfig; //NIST's q = +1 configuration ("[Ar] 3d^4"); empty where NIST tabulates none (H, Z > 92)
        std::vector<OrbitalRecordSaito> Orbitals;
    };

    std::ostream& operator<<(std::ostream& os, const OrbitalRecordSaito& o);
    std::ostream& operator<<(std::ostream& os, const ElementRecordSaito& e);

    class PeriodicTableSaito
    {
        public:
        PeriodicTableSaito();
        std::string GetSymbol(size_t Z) const;
        size_t      GetZ     (const std::string& symbol) const;        //!< reverse symbol -> Z lookup (0 if not found)
        size_t      GetNumElements() const;                            //!< tabulated element count (max valid Z)
        double GetSlaterAlpha         (size_t Z) const;                //!< Schwarz X-alpha optimized exchange parameter (0.70 default)
        double GetElectronegativity   (size_t Z) const;                //!< Pauling electronegativity (0.0 = noble gas / un-tabulated)
        //! \brief The BRAGG-SLATER radius of element \a Z in BOHR (J. C. Slater, J. Chem. Phys. 41, 3199 (1964); H is Becke's 0.35 Å),
        //! read from src/Common/Data/bragg_slater_radii.json, or EMPTY for an element the table does not carry (the noble gases, At,
        //! Fr, Z > 95): a client that needs one refuses that element rather than guess.  CLIENT: the size-adjusted site partitions.
        std::optional<double> GetBraggSlaterRadius(size_t Z) const;
        double GetEnergyHF            (size_t Z) const;   //!< Saito, Atomic Data and Nuclear Data Tables 95, 836 (2009): HF-Roothaan, B-spline expansion
        double GetEnergyDFT           (size_t Z) const;   //!< NIST https://math.nist.gov/DFTdata/atomdata/tables/ptable.html
        double GetEnergyDHF           (size_t Z) const;   //!< Tatewaki et al., ACS Omega 2, 6072 (2017): relativistic DHF total energy
        double GetNumUnpairedElectrons(size_t Z) const;
        int    GetMaxL                (size_t Z) const;
        const size_t*   GetValanceConfiguration(size_t Z) const;   //!< the s, p, d, f valence counts (4 entries)
        //! \brief NIST's configuration of the FIRST CATION (q = +1), in NIST's notation ("[Ar] 3d^4"), or EMPTY where NIST tabulates none
        //! (H, and Z > 92).  It is the LDA/LSD ground state, which follows no removal rule (V+ 3d^4, Y+ 5s^2, La+ 5d^2, Hf+ 5d^1 6s^2,
        //! U+ 5f^3 7s^2).  Read from the `config` field of src/Common/Data/nistLSDcations.json, which scripts/import-nist-configurations
        //! copies from the vendored doc/GSData/NIST-dftdata-tar.gz (dftdata/configurations): an importer at the edge, JSON inside.
        const std::string& GetFirstCationConfiguration(size_t Z) const;
    private:
        //! The record of element \a Z.  THROWS on a Z outside 1..N: Z is a run-time value (a deck's species, \c GetZ's 0 for an unknown
        //! symbol), so the table checks it at its entry, never with an assert that Release compiles out (CLAUDE.md, fixed-size tables).
        const ElementRecordSaito& get(size_t Z) const;
        std::vector<ElementRecordSaito> elements;
        std::vector<double> braggSlater;   //!< bohr, Z-indexed (slot 0 a filler); 0 = not tabulated
    };

    //! The one shared periodic table.  Construct-on-first-use (function-local static): the ctor reads several
    //! JSON files, so a single instance replaces the ~handful of per-TU copies that each reloaded everything;
    //! the function-local static also side-steps the static-initialization-order fiasco (see common_data_dir).
    //! Returned by const reference -- the table is immutable reference data, safe to share everywhere.
    const PeriodicTableSaito& thePeriodicTable();
} //export namespace qchem
