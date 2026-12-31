// File: BasisSet/Gaussian/Evaluators/Internal/UniqueQuartets.C  The four-centre integrals of one list of functions, each stored once.  ENGINE-FREE.

//! \brief qchem.BasisSet.Gaussian.Internal.UniqueQuartets: the four-centre integrals \f$(ab|cd)\f$ of one list of functions, each stored once.
//! \ingroup qcGaussian_BS
export module qchem.BasisSet.Gaussian.Internal.UniqueQuartets;
import std.compat;
import qchem.BasisSet.Internal.ERI4;
import qchem.Types;

export namespace qchem::BasisSet::Gaussian
{
//! \brief THE UNIQUE QUARTETS of one list of functions: every \f$(ab|cd)\f$ with the 8-fold permutation symmetry used once, so the Coulomb and the exchange
//! tables read one set of integrals.
//!
//! An engine makes one, fills it task by task (\c Tasks, \c Put), and hands it over.  How the numbers lie is this class's own business: a client reads by
//! function index, or takes a whole table.
class UniqueQuartets
{
public:
    using Ranges=std::vector<std::pair<size_t,size_t>>;   //!< half-open
    //! Four groups, as indices into the \a groups of the constructor.
    struct Task { size_t ga, gb, gc, gd; };

    //! \a contractions: the functions of each contraction.  \a groups: the contractions an engine computes at once, consecutive and of one size.
    UniqueQuartets(Ranges contractions, Ranges groups);

    std::vector<Task> Tasks() const;                //!< the group quartets to compute.  Each is needed once
    size_t            BlockSize(const Task&) const; //!< how many numbers a task's block holds
    //! Take a task's block: \f$(ab|cd)\f$, norms included, at [m*n+q] with m=((ia*mb+ib)*mc+ic)*md+id over the member contractions of the four groups and
    //! q=((a*nb+b)*nc+c)*nd+d over the n functions of one member quartet.  Different tasks write different numbers, so workers may call it.
    void Put(const Task&, const double* block);

    double operator()(size_t a, size_t b, size_t c, size_t d) const;   //!< \f$(ab|cd)\f$, any order of the indices
    ERI4   Direct  () const;   //!< the Coulomb table \f$J(a,b)_{cd}=(ab|cd)\f$
    ERI4   Exchange() const;   //!< the exchange table \f$K(a,c)_{bd}=\frac12[(ab|cd)+(ad|cb)]\f$

private:
    //! The integrals of four contractions in the order they were asked for: \f$(ab|cd)\f$ at values[a*da+b*db+c*dc+d*dd], a..d counted in their contractions.
    struct View { const double* values; size_t da, db, dc, dd; };
    View At(size_t sa, size_t sb, size_t sc, size_t sd) const;
    static size_t Pair(size_t s, size_t t) {return t*(t+1)/2+s;}   // s <= t
    size_t Rank (size_t s, size_t t) const {return itsRank[Pair(s,t)];}
    size_t Width(size_t s) const {return itsContractions[s].second-itsContractions[s].first;}
    size_t Members(size_t g) const {return itsGroups[g].second-itsGroups[g].first;}

    Ranges              itsContractions, itsGroups;
    std::vector<size_t> itsContractionOf, itsPlaceIn;   // per function: its contraction, and its place in it
    std::vector<size_t> itsRank;                        // per pair of contractions: its place in the pair order
    std::vector<size_t> itsBlockStart;                  // per stored quartet: where its numbers start
    std::vector<double> itsValues;
};

} // namespace qchem::BasisSet::Gaussian
