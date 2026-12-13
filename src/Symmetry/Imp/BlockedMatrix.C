// File: Imp/BlockedMatrix.C  BlockedMatrixOf<K>: the whole-run questions that span both scalars' maps; the mixed Tr(D, S).
module qchem.Symmetry.BlockedMatrix;
import std.compat;

namespace qchem
{

template <class K> bool BlockedMatrixOf<K>::Has(const K& irr) const
{
    return tBlockedMatrix<double,K>::Has(irr) || tBlockedMatrix<dcmplx,K>::Has(irr);
}
// Called by either base's Insert after it has checked its own map: so asking both is asking the other.
template <class K> bool BlockedMatrixOf<K>::HeldInTheOtherScalar(const K& irr) const {return Has(irr);}

// Both bases ask this; each needs the OTHER map's own space (its own is checked first by IndexSpace()).  Whichever map holds blocks
// recorded the space; the other's own is then empty, so returning the non-empty one of the two serves both callers.
template <class K> std::string BlockedMatrixOf<K>::OtherScalarsIndexSpace() const
{
    const std::string& r=tBlockedMatrix<double,K>::OwnIndexSpace();
    return !r.empty() ? r : tBlockedMatrix<dcmplx,K>::OwnIndexSpace();
}

template <class K> size_t BlockedMatrixOf<K>::size () const {return tBlockedMatrix<double,K>::size()+tBlockedMatrix<dcmplx,K>::size();}
template <class K> bool   BlockedMatrixOf<K>::empty() const {return size()==0;}

template <class K> bool BlockedMatrixOf<K>::IsReal(const K& irr) const
{
    if (tBlockedMatrix<double,K>::Has(irr)) return true;
    if (tBlockedMatrix<dcmplx,K>::Has(irr)) return false;
    throw std::logic_error("BlockedMatrix::IsReal: no block for "+irr.Label());
}

template <class K> const tBlockedMatrix<double,K>& BlockedMatrixOf<K>::AllReal() const
{
    if (!tBlockedMatrix<dcmplx,K>::empty())
        throw std::logic_error("BlockedMatrix::AllReal: "+std::to_string(tBlockedMatrix<dcmplx,K>::size())+" block(s) are complex");
    return *this;
}

template <class K> double BlockedMatrixOf<K>::SquaredNorm  () const
{
    return tBlockedMatrix<double,K>::SquaredNorm()+tBlockedMatrix<dcmplx,K>::SquaredNorm();
}
template <class K> double BlockedMatrixOf<K>::FrobeniusNorm() const {return std::sqrt(SquaredNorm());}
template <class K> double BlockedMatrixOf<K>::MaxAbs       () const
{
    return std::max(tBlockedMatrix<double,K>::MaxAbs(), tBlockedMatrix<dcmplx,K>::MaxAbs());
}

template class BlockedMatrixOf<Irrep>;
template class BlockedMatrixOf<SpatialIrrep>;

// THE MIXED TRACE (user rulings Q3/Q5, 2026-12-13): each block {ms, Γ} of d meets s's block Γ -- the one place spin meets a spin-free
// matrix.  Both blocks are Hermitian, so Tr(AB) = Σ_rc A_rc B_cr, real.  Every block of s must be met (d covers the basis).
template <class T> double Tr(const tBlockedMatrix<T,Irrep>& d, const tBlockedMatrix<T,SpatialIrrep>& s)
{
    std::set<size_t> met;   // the spatial blocks of s some block of d met (by SequenceIndex: the symmetry, never a pointer)
    double t=0.0;
    for (const auto& [irr, x] : d)
    {
        const SpatialIrrep g(irr.sym);
        if (!s.Has(g)) throw std::logic_error("Tr(D,S): the block "+irr.Label()+" has no spin-free block "+g.Label());
        const ReadOnly<hmat_t<T>> y=s[g];
        const hmat_t<T>& A=x.Ref();
        const hmat_t<T>& B=y.Ref();
        if (A.rows()!=B.rows())
            throw std::logic_error("Tr(D,S): the block "+irr.Label()+" is "+std::to_string(A.rows())+" wide, its spin-free block "
                                   +std::to_string(B.rows()));
        for (size_t r=0;r<A.rows();r++) for (size_t c=0;c<A.columns();c++) t+=std::real(A(r,c)*B(c,r));
        met.insert(g.SequenceIndex());
    }
    if (met.size()!=s.size())
        throw std::logic_error("Tr(D,S): "+std::to_string(s.size()-met.size())+" spin-free block(s) are met by no block of D "
                               "(D does not cover the basis)");
    return t;
}
template double Tr(const tBlockedMatrix<double,Irrep>&, const tBlockedMatrix<double,SpatialIrrep>&);
template double Tr(const tBlockedMatrix<dcmplx,Irrep>&, const tBlockedMatrix<dcmplx,SpatialIrrep>&);

double Tr(const BlockedMatrix& d, const SpatialBlockedMatrix& s)
{
    return Tr(d.Of<double>(), s.Of<double>())+Tr(d.Of<dcmplx>(), s.Of<dcmplx>());
}

} // namespace qchem
