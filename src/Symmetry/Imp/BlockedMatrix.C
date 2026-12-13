// File: Imp/BlockedMatrix.C  BlockedMatrix: the whole-run questions that span both scalars' maps.
module qchem.Symmetry.BlockedMatrix;
import std.compat;

namespace qchem
{

bool BlockedMatrix::Has(const Irrep& irr) const
{
    return tBlockedMatrix<double>::Has(irr) || tBlockedMatrix<dcmplx>::Has(irr);
}
// Called by either base's Insert after it has checked its own map: so asking both is asking the other.
bool BlockedMatrix::HeldInTheOtherScalar(const Irrep& irr) const {return Has(irr);}

// Both bases ask this; each needs the OTHER map's own space (its own is checked first by IndexSpace()).  Whichever map holds blocks
// recorded the space; the other's own is then empty, so returning the non-empty one of the two serves both callers.
std::string BlockedMatrix::OtherScalarsIndexSpace() const
{
    const std::string& r=tBlockedMatrix<double>::OwnIndexSpace();
    return !r.empty() ? r : tBlockedMatrix<dcmplx>::OwnIndexSpace();
}

size_t BlockedMatrix::size () const {return tBlockedMatrix<double>::size()+tBlockedMatrix<dcmplx>::size();}
bool   BlockedMatrix::empty() const {return size()==0;}

bool BlockedMatrix::IsReal(const Irrep& irr) const
{
    if (tBlockedMatrix<double>::Has(irr)) return true;
    if (tBlockedMatrix<dcmplx>::Has(irr)) return false;
    throw std::logic_error("BlockedMatrix::IsReal: no block for irrep "+irr.Label());
}

const tBlockedMatrix<double>& BlockedMatrix::AllReal() const
{
    if (!tBlockedMatrix<dcmplx>::empty())
        throw std::logic_error("BlockedMatrix::AllReal: "+std::to_string(tBlockedMatrix<dcmplx>::size())+" block(s) are complex");
    return *this;
}

double Tr(const BlockedMatrix& a, const BlockedMatrix& b)
{
    return Tr(a.Of<double>(), b.Of<double>())+Tr(a.Of<dcmplx>(), b.Of<dcmplx>());
}
double BlockedMatrix::SquaredNorm  () const {return tBlockedMatrix<double>::SquaredNorm()+tBlockedMatrix<dcmplx>::SquaredNorm();}
double BlockedMatrix::FrobeniusNorm() const {return std::sqrt(SquaredNorm());}
double BlockedMatrix::MaxAbs       () const {return std::max(tBlockedMatrix<double>::MaxAbs(), tBlockedMatrix<dcmplx>::MaxAbs());}

} // namespace qchem
