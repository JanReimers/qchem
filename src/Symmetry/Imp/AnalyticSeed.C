// File: Symmetry/Imp/AnalyticSeed.C  The seed that holds its answers, and the numbering of a list's functions.
module qchem.Symmetry.AnalyticSeed;
import std.compat;

namespace qchem::Symmetry
{

static void RequireOneNormEach(const AnalyticSeed& s, const char* who)
{
    if (s.Norms().size()!=s.NumFunctions())
        throw std::invalid_argument(std::string(who)+": a seed of "+std::to_string(s.NumFunctions())+" functions with "+std::to_string(s.Norms().size())+" norms");
}

StoredSeed::StoredSeed(const rvec3_t& centre, SeedKind kind, Molecule::lrep_t angular, rvec_t norms)
    : itsCentre(centre), itsKind(kind), itsAngular(std::move(angular)), itsNorms(std::move(norms))
{
    if (!itsAngular) throw std::invalid_argument("StoredSeed: no angular functions");
    RequireOneNormEach(*this, "StoredSeed");
}

void SeedList::Append(const AnalyticSeed& s)
{
    RequireOneNormEach(s, "SeedList");
    for (const AnalyticSeed* other : itsSeeds)
        if (other->Kind()==s.Kind())
        {
            if (other->NumFunctions()!=s.NumFunctions())
                throw std::invalid_argument("SeedList: two seeds of one kind, with "+std::to_string(other->NumFunctions())+" and "+std::to_string(s.NumFunctions())+" functions");
            break;   // the others of this kind were compared with that one
        }
    itsSeeds.push_back(&s);
    itsFirst.push_back(itsNumFunctions);
    itsNumFunctions+=s.NumFunctions();
}

} //namespace
