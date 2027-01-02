// File: Symmetry/SymmetryRelatedPairs.C  Which products of two functions of a crystal's basis the operations take into each other.
//
// WHY IT IS HERE: doc/SymmetryClientsPlan.md, case 12 (user 2027-01-02: "If we can, finish symop work first.").  The collocation of the density took the list of operations and worked out
// for each which function goes to which, with which sign and into which cell, and then sorted the pairs.  The algebra: doc/Records/SymmetryUpgradePlan.md section 6b.
//! \brief qchem.Symmetry.SymmetryRelatedPairs: which pairs of functions of a crystal's basis the operations take into each other.
//! \ingroup qcSymmetry
//!
//! A sum over pairs of functions, such as the density \f$\sum_{ij,n}D_{ij}\,\phi_i(r)\,\phi_j(r-n)\f$ with \f$n\f$ the cells, needs one pair of each star when \f$D\f$ has the symmetry:
//! a star is the set of pairs that the operations take into each other.  \c StructureSymmetry::RelatedPairs (qchem.Symmetry.StructureSymmetry) makes the object that sorts them.
//!
//! Only operations that take each function to one function, or to minus one, are used: \f$x\to y\f$, but not \f$x\to(x+y)/\sqrt2\f$.  The others are left out.  The stars are then
//! smaller, and every answer still holds.
//!
//! \anchor SymmetryRelatedPairs_usage
//! \par Usage
//! \include Symmetry/examples/SymmetryRelatedPairs.C
export module qchem.Symmetry.SymmetryRelatedPairs;
import std.compat;
export import qchem.Symmetry.SymOp;
export import qchem.Symmetry.AnalyticSeed;   // SeedList
export import qchem.Types;

export namespace qchem::Symmetry
{

//! \brief The pairs \f$(i,j)\f$, \f$i\le j\f$, of a crystal's functions, sorted into stars.
//!
//! The functions are numbered as in the \c SeedList.  Matrices over them are those of the Bloch functions \f$\phi_{k,i}(r)=\sum_n e^{2\pi i\,k\cdot n}\phi_i(r-n)\f$ at one
//! \f$k\f$, and real at \f$k=0\f$.
class SymmetryRelatedPairs
{
public:
    //! \brief For the group.  Other code asks \c StructureSymmetry::RelatedPairs for one.
    //! \param ops       Along the lattice vectors.
    //! \param A         The lattice vectors, in columns, in bohr.
    //! \param functions The functions of one cell, with their centres in bohr.
    //! \param k         Along the reciprocal lattice vectors.
    //! \param tol       In bohr: how far an image may be from the centre of its function.  Throws \c std::invalid_argument when this accepts operations that are not a group.
    SymmetryRelatedPairs(const std::vector<SymOp>& ops, const rmat3_t& A, const SeedList& functions, const rvec3_t& k, double tol);

    size_t NumFunctions() const {return itsNumFunctions;}
    //! \brief How many operations are used.
    //!
    //! Left out are those that mix functions, that flip the spin, that take \f$k\f$ to another point, and that take a function to a place where there is none like it.
    size_t NumOps      () const {return itsMoves.size();}
    //! \brief The same text for two objects that sort the pairs of one basis in the same way: for the key of a cache.
    const std::string& Key() const [[clang::lifetimebound]] {return itsKey;}

    //! \brief Is this the pair of its star to be computed?  One is, the first; but none of a star whose matrix elements vanish by symmetry.
    bool   Represents(size_t i, size_t j) const {const Pair& p=At(i,j); return !p.vanishes && p.first==Slot(i,j);}
    //! \brief The number of pairs in its star.
    size_t StarSize  (size_t i, size_t j) const {return At(i,j).starSize;}
    //! \brief The cells \f$n'\f$ for which an operation takes the product \f$\phi_i(r)\phi_j(r-n)\f$ to \f$\phi_i(r)\phi_j(r-n')\f$, \a n itself first.
    //!
    //! For a pair that \c Represents its star.
    std::vector<ivec3_t> CellsLike(size_t i, size_t j, const ivec3_t& n) const;

    //! \name Matrices
    //! They throw \c std::invalid_argument for a matrix over another number of functions.
    //!@{
    //! \brief The mean of \a D over the stars.  The density of the mean is the mean of the density over the operations.
    //!
    //! For a matrix without the symmetry, one element of each star is not enough: it would be a sample of the star and not its mean.
    chmat_t Average(const chmat_t& D) const;
    //! \brief Fills in a symmetric matrix of which only the elements that \c Represents selects are right.
    void    Complete(chmat_t& M) const;
    //! \brief The largest \f$|M_{ij}|\f$ of each star, for all its pairs, and zero where \c Average gives zero.  A NaN stays one.
    //!
    //! For a bound that must treat the pairs of a star alike.  The mean would not do: elements of opposite signs cancel.
    rsmat_t Largest(const chmat_t& M) const;
    //!@}

private:
    //! What one operation does to the functions.
    struct Move {rmat3_t W; std::vector<size_t> to; std::vector<int> sign; std::vector<ivec3_t> cell;};
    //! \f$M_{ij}=\zeta M_{first}\f$, or the conjugate of that when \a exchanged: then the operation took the first pair to (j,i).
    struct Pair {size_t first; dcmplx factor=1.0; bool exchanged=false, vanishes=false; size_t starSize=1;};
    //! What an operation that keeps a pair does to the cell of its second function: \f$n\to\pm(Wn+d)\f$.
    struct Shift {rmat3_t W; ivec3_t d; bool reversed;};

    std::optional<Move> MoveOf(const SymOp& op, const rmat3_t& A, const SeedList& functions, double tol) const;
    void                SortPairs(const rvec3_t& k, double tol);
    size_t              Slot(size_t i, size_t j) const {return i*itsNumFunctions+j;}
    const Pair&         At  (size_t i, size_t j) const {return itsPairs[Slot(i,j)];}
    void                Require(size_t n, const char* who) const;

    size_t                          itsNumFunctions;
    std::vector<Move>               itsMoves;
    std::vector<Pair>               itsPairs;    //!< by slot, i<=j
    std::vector<std::vector<Shift>> itsShifts;   //!< by slot, for the first pair of each star
    std::string                     itsKey;
};

} //namespace
