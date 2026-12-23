// File: BasisSet/Gaussian/Point/Readers/Gaussian94Import.C  A Gaussian94 basis from OUTSIDE (the Basis Set Exchange's
//! \file BasisSet/Gaussian/Point/Readers/Gaussian94Import.C
//! \brief A Gaussian94 basis from OUTSIDE (the Basis Set Exchange's "gaussian94" format, a journal's supplement) translated into the
//! BasisSetData layout the Gaussian94Reader reads.
//! \ingroup qcGaussian_BS
// "gaussian94" format, a journal's supplement) translated into the BasisSetData layout the Gaussian94Reader reads.
//
// OpenWork §2 "GUI: browse and download a basis from the Basis Set Exchange" (user 2026-11-05; lane G 2026-11-10).  The
// Exchange serves the same layout our .bsd files use, but not exactly: Fortran D exponents (1.30D+01), element symbols in
// mixed case (Fe), a header of "!" comment lines where the reader expects ONE "!" and a BASIS= title, and Pople SP shells
// whose S and P coefficients differ (the reader builds a multi-L Contraction only when they agree).  The importer is a TRANSLATOR:
// it rewrites those four, and refuses by name what the library cannot represent -- an ExponentSet scale factor other than 1, an
// angular label beyond I -- instead of dropping it.  An SP ExponentSet is split into its S and P contractions on the same exponents,
// which is the same function space exactly.
//
// EFFECTIVE CORE POTENTIALS, PER ELEMENT (OpenWork "GUI: browse and download a basis" remainder; lane G 2026-12-11).  The library
// has no ECP route, and an element's valence basis without its ECP is a different, wrong model (its core electrons have nowhere
// to go).  A set that pairs SOME elements with an ECP (def2-SVP: Rb onward) is still right for the rest, so the importer reads
// each ECP section, LEAVES OUT the orbital block of every element it names, and records them on a preamble line
// "ECP-OMITTED <SYM> ..." (\c EcpOmittedElements reads it).  A run on such an element then meets the basis-coverage refusal,
// which says why the element is missing.  Water on def2-SVP imports and runs; a set whose every element has an ECP imports
// nothing and fails, naming them.
//
// The input is UNTRUSTED TEXT (a network download): it is parsed as data, never executed, and nothing in it chooses a path.
export module qchem.BasisSet.Gaussian.Point.Readers.Gaussian94Import;
import std.compat;
export import qchem.Outcome;

export namespace qchem::BasisSet::Gaussian
{
//! One imported basis: the file text and what it holds.
struct ImportedBasis
{
    std::string              bsd;        //!< the .bsd text: title and provenance preamble, "!", BASIS="<title>", element blocks
    std::vector<std::string> elements;   //!< element symbols in file order, as the reader spells them (upper case)
    int                      maxL = 0;   //!< the highest angular momentum in the set (0 = s)
    std::vector<std::string> notes;      //!< what the translation rewrote, one line each (SP ExponentSets split, D exponents, ECPs)
    std::vector<std::string> ecpOmitted; //!< elements the source pairs with an ECP, left out (upper case, file order)
};

//! \brief TRANSLATE Gaussian94 text into the BasisSetData layout.  \a title becomes the BASIS= line and the first line;
//! \a provenance lines (source, version, citations) go into the free-text preamble the reader skips, as do the input's own
//! "!" comment lines.  An element the source pairs with an ECP is LEFT OUT (see the file comment).  FAILS (the reason, naming the
//! element and ExponentSet) on a malformed ECP section, a scale factor other than 1, an unknown angular label, a malformed number or count, a
//! repeated element, or no element left at all.
Outcome<ImportedBasis, std::string> ImportGaussian94(const std::string& text, const std::string& title,
                                                     const std::vector<std::string>& provenance = {});

//! \brief The part of a BasisSetData-layout file a run USES: the whole preamble (title, attribution, PP-PROVENANCE, the "!" and
//! BASIS= lines) verbatim and the blocks of \a elements (symbols, any case), in file order -- what a deck inlines (user ruling
//! 2026-11-10: a deck carries a non-shipped basis inline, for the elements it uses, with its attribution).  FAILS naming an element
//! the file has no block for.
Outcome<std::string, std::string> SubsetBasis(const std::string& bsd, const std::vector<std::string>& elements);

//! The elements the preamble of a BasisSetData-layout text \a bsd names on its "ECP-OMITTED" lines (upper case): those the importer
//! left out because their source pairs them with an ECP.  Empty for a file without such a line (every shipped file).
std::vector<std::string> EcpOmittedElements(const std::string& bsd);
}
