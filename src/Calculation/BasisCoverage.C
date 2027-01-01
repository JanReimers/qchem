// File: Calculation/BasisCoverage.C  The basis-coverage policy: a basis that lacks an element of the structure is refused at SETUP,
//! \file Calculation/BasisCoverage.C
//! \brief The basis-coverage policy: a basis that lacks an element of the structure is refused at SETUP, before anything is built, naming
//! the element, the basis and the registered bases that DO cover it.
//! \ingroup qchem
// before anything is built, naming the element, the basis and the registered bases that DO cover it.
//
// The test is the reader's own (Gaussian94Reader::FindAtom), so the pre-flight cannot disagree with the build that would follow --
// it only moves the refusal ahead of the work and says what to do.  A policy of the policy layer (doc/OpenWork.md, the policy row):
// it files a `policy` row, BasisCoverage, before it throws.
export module qchem.BasisCoverage;
import std.compat;
import qchem.BasisSet.Gaussian.Point.BasisFiles;        // BasisFile, BasisNames
import qchem.BasisSet.Gaussian.Point.Factory;           // RegisteredBasis: the orbital bases worth suggesting
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94; // Gaussian94Reader::FindAtom: the build's own test
import qchem.BasisSet.Gaussian.Point.Reader;            // GaussianRF: what ReadNext hands back (CountBasisFunctions owns it)
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94Import;   // EcpOmittedElements: an imported set's elements left out for their ECP
import qchem.PeriodicTable;
import qchem.Policy;
import qchem.Structure;

export namespace qchem
{

//! Does the basis file \a bsdFile (a bare name in the data directory, or a path) hold a block for element \a Z?
inline bool BasisCovers(const std::string& bsdFile, int Z)
{
    try
    {
        BasisSet::Gaussian::Gaussian94Reader reader(BasisSet::Gaussian::BasisFile(bsdFile));
        reader.FindAtom(Site{Z});
        return true;
    }
    catch (const std::runtime_error&) { return false; }
}

//! The number of basis FUNCTIONS element \a Z has in \a bsdFile (Cartesian components, or 2l+1 when \a spherical), read by the build's own
//! reader: what a setup-time cost prediction counts before any basis is built (policy CoulombRoute).  0 when the file has no block for Z.
inline size_t CountBasisFunctions(const std::string& bsdFile, int Z, bool spherical)
{
    try
    {
        BasisSet::Gaussian::Gaussian94Reader reader(BasisSet::Gaussian::BasisFile(bsdFile));
        const Site atom{Z};
        reader.FindAtom(atom);
        size_t n=0;
        while (std::unique_ptr<BasisSet::Gaussian::Evaluators::PG_Cart_MnD::GaussianRF> rf{reader.ReadNext(atom)})
            for (int l : reader.GetLs()) n+= spherical ? size_t(2*l+1) : size_t((l+1)*(l+2)/2);
        return n;
    }
    catch (const std::runtime_error&) { return 0; }
}

//! The elements of \a st, by Z.
inline std::set<int> ElementsOf(const Structure& st)
{
    std::set<int> elements;
    st.ForEachSite([&](int Z, const auto&, bool){ elements.insert(Z); });
    return elements;
}

//! The number of primitives in the longest contraction \a bsdFile has for an element of \a st.  0 when it has no block for any of them.
inline size_t LongestContraction(const std::string& bsdFile, const Structure& st)
{
    size_t longest=0;
    for (int Z : ElementsOf(st)) if (BasisCovers(bsdFile, Z))
    {
        BasisSet::Gaussian::Gaussian94Reader reader(BasisSet::Gaussian::BasisFile(bsdFile));
        const Site atom{Z};
        reader.FindAtom(atom);
        while (std::unique_ptr<BasisSet::Gaussian::Evaluators::PG_Cart_MnD::GaussianRF> rf{reader.ReadNext(atom)})
            longest=std::max(longest, size_t(rf->GetExponents().size()));
    }
    return longest;
}

//! The highest l of the functions that \a elements have in \a bsdFile; 0 when the file has no block for any of them.  What the whole group of a linear
//! molecule needs to know before any basis is built.
inline int HighestL(const std::string& bsdFile, const std::set<int>& elements)
{
    int highest=0;
    for (const int Z : elements)
    {
        if (!BasisCovers(bsdFile, Z)) continue;
        BasisSet::Gaussian::Gaussian94Reader reader(BasisSet::Gaussian::BasisFile(bsdFile));
        const Site atom{Z};
        reader.FindAtom(atom);
        while (std::unique_ptr<BasisSet::Gaussian::Evaluators::PG_Cart_MnD::GaussianRF> rf{reader.ReadNext(atom)})
            for (const int l : reader.GetLs()) highest=std::max(highest, l);
    }
    return highest;
}

//! The registered orbital bases (fit and test files are not suggested) that hold a block for every element of \a elements, comma
//! separated ("" when none does).
inline std::string BasesCovering(const std::set<int>& elements)
{
    std::string out;
    for (const std::string& name : BasisSet::Gaussian::BasisNames())
    {
        BasisSet::Gaussian::BasisSetData data{};
        if (!BasisSet::Gaussian::RegisteredBasis(name, data)) continue;
        if (std::all_of(elements.begin(), elements.end(), [&](int Z){ return BasisCovers(name+".bsd", Z); }))
            out += (out.empty() ? "" : ", ") + name;
    }
    return out;
}

//! Refuse a run that STATES NO BASIS: there is no default (a default that cannot build is a silent trap -- RunOptions' old "sto-3g"
//! had no file), and a refusal that names the bases covering this structure costs the user one line.  Policy row BasisUnstated.
inline void RequireBasisStated(const std::string& basis, const Structure& st)
{
    if (!basis.empty()) return;
    std::string symbols;
    for (int Z : ElementsOf(st)) symbols += (symbols.empty() ? "" : ", ") + thePeriodicTable().GetSymbol(Z);
    const std::string covering = BasesCovering(ElementsOf(st));
    policy::Refuse("BasisUnstated", "no basis stated",
                   covering.empty() ? "there is no default basis; no registered basis covers "+symbols+" -- state a basis file"
                                    : "there is no default basis; these cover "+symbols+": "+covering);
}

//! The elements of \a st that \a bsdFile has no block for, by symbol ("I, Xe"); empty when it covers them all.
inline std::string ElementsNotIn(const std::string& bsdFile, const Structure& st)
{
    std::string missing;
    for (int Z : ElementsOf(st)) if (!BasisCovers(bsdFile, Z)) missing += (missing.empty() ? "" : ", ") + thePeriodicTable().GetSymbol(Z);
    return missing;
}

//! Refuse \a st on the basis \a bsdFile (shown as \a basisName, the deck's own word) when some element has no block: a policy row
//! BasisCoverage, then std::invalid_argument naming each missing element and the registered bases that cover all of them.
inline void RequireBasisCovers(const std::string& bsdFile, const std::string& basisName, const Structure& st)
{
    const std::set<int> elements = ElementsOf(st);
    std::vector<int> missing;
    for (int Z : elements) if (!BasisCovers(bsdFile, Z)) missing.push_back(Z);
    if (missing.empty()) return;
    std::string what;
    for (int Z : missing) what += (what.empty() ? "" : ", ") + thePeriodicTable().GetSymbol(Z);
    // An IMPORTED set says why an element is missing: its source paired it with an ECP, so the import left it out (ECP-OMITTED).
    std::string ecp;
    {
        std::string text;
        try
        {
            std::ifstream in(BasisSet::Gaussian::BasisFile(bsdFile));
            text.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
        }
        catch (const std::exception&) {}
        const std::vector<std::string> omitted=BasisSet::Gaussian::EcpOmittedElements(text);
        for (int Z : missing)
        {
            std::string S=thePeriodicTable().GetSymbol(Z);
            for (char& c : S) c=(char)std::toupper((unsigned char)c);
            if (std::find(omitted.begin(), omitted.end(), S)!=omitted.end()) ecp += (ecp.empty() ? "" : ", ") + thePeriodicTable().GetSymbol(Z);
        }
    }
    const std::string why = ecp.empty() ? std::string()
        : " ("+ecp+": its source pairs it with an effective core potential, which the library cannot apply yet, so the import left it out)";
    const std::string alternatives = BasesCovering(elements);
    policy::Refuse("BasisCoverage", "basis "+basisName+" has no block for "+what+why,
                   alternatives.empty() ? std::string("no registered basis covers every element of this structure -- To fix this, please state "
                                                      "a basis file (basis.file) that does")
                                        : "To fix this, please state a basis that covers every element: "+alternatives);
}

} // namespace qchem
