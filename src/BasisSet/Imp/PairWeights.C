// File: BasisSet/Imp/PairWeights.C  The weight realizations' bodies (qchem.BasisSet.PairWeights's interface holds declarations only).
//
// The arithmetic is the derivative walks' own of 2026-12-18, operation for operation, so moving the weight into the density moved no
// number: the lattice walks formed Re[conj(dcmplx(A_PQ)) phase(n)], the molecular walks read A_PQ, a SALC block folded up as
// SymCopy(O D Oᵀ) (SymmetryAdapted_IBS::FoldUp), and the GPW short-PP virial traced Re Tr(D† S) over the upper triangle.
module qchem.BasisSet.PairWeights;
import std.compat;
import qchem.Blaze;   // trans, zero (the SALC fold)

namespace qchem::BasisSet
{

namespace
{
void NoImage(const ivec3_t& n, const char* who)
{
    if (n.x!=0 || n.y!=0 || n.z!=0)
        throw std::logic_error(std::string(who)+": a weight object with no lattice images was asked for image ("+std::to_string(n.x)+","
                               +std::to_string(n.y)+","+std::to_string(n.z)+")");
}
//! The symmetric part of a (numerically near-symmetric) square matrix, as SymmetryAdapted_IBS's SymCopy.
hmat_t<double> SymCopy(const rmat_t& P)
{
    const size_t n=P.rows();
    hmat_t<double> S(n);
    for (size_t i=0;i<n;i++) for (size_t j=0;j<=i;j++) S(i,j)=0.5*(P(i,j)+P(j,i));
    return S;
}
} // namespace

rmat_t RealWeightTable(const PairWeights& w, const char* who)
{
    const size_t n=w.NumFunctions();
    rmat_t A(n, n);
    std::vector<double> row(n);
    for (size_t i=0;i<n;i++)
    {
        w.Fill(i, 1, 0, n, ivec3_t(0,0,0), row.data());
        for (size_t j=0;j<n;j++) A(i,j)=row[j];
    }
    (void)who;
    return A;
}
mat_t<dcmplx> ComplexWeightTable(const PairWeights& w, const char* who)
{
    const size_t n=w.NumFunctions();
    mat_t<dcmplx> A(n, n);
    std::vector<dcmplx> row(n);
    for (size_t i=0;i<n;i++)
    {
        w.Fill(i, 1, 0, n, row.data());
        for (size_t j=0;j<n;j++) A(i,j)=row[j];
    }
    (void)who;
    return A;
}

// --- DensePairWeights: the block is its own parent ----------------------------------------------------------------------------------
template <class T> void DensePairWeights<T>::Fill(size_t i0, size_t ni, size_t j0, size_t nj, const ivec3_t& n, double* W) const
{
    NoImage(n, "DensePairWeights");
    for (size_t p=0;p<ni;p++)
        for (size_t q=0;q<nj;q++)
        {
            if constexpr (std::is_same_v<T,double>) W[p*nj+q]=double(itsD(i0+p,j0+q));
            else                                    W[p*nj+q]=std::real(itsD(i0+p,j0+q));
        }
}
template <class T> void DensePairWeights<T>::Fill(size_t i0, size_t ni, size_t j0, size_t nj, dcmplx* W) const
{
    for (size_t p=0;p<ni;p++) for (size_t q=0;q<nj;q++) W[p*nj+q]=dcmplx(itsD(i0+p,j0+q));
}

// --- BlochPairWeights: Re[conj(D) phase(n)], the phase the block's own fold record gives ------------------------------------------
template <class T> void BlochPairWeights<T>::Fill(size_t i0, size_t ni, size_t j0, size_t nj, const ivec3_t& n, double* W) const
{
    const dcmplx ph=itsPhases.FoldPhase(n);
    for (size_t p=0;p<ni;p++)
        for (size_t q=0;q<nj;q++)
            W[p*nj+q]=std::real(std::conj(dcmplx(itsD(i0+p,j0+q)))*ph);
}
template <class T> void BlochPairWeights<T>::Fill(size_t i0, size_t ni, size_t j0, size_t nj, dcmplx* W) const
{
    for (size_t p=0;p<ni;p++) for (size_t q=0;q<nj;q++) W[p*nj+q]=dcmplx(itsD(i0+p,j0+q));
}

// --- SALCPairWeights: O D Oᵀ on the raw basis ------------------------------------------------------------------------------------
SALCPairWeights::SALCPairWeights(const hmat_t<double>& D, const rmat_t& O) : itsD(D), itsDao(blazem::zero<double>(O.rows()))
{
    if (O.columns()!=D.rows())
        throw std::logic_error("SALCPairWeights: "+std::to_string(O.columns())+" SALC columns for a "+std::to_string(D.rows())+"-square D");
    itsDao+=SymCopy(O*D*blazem::trans(O));
}
void SALCPairWeights::Fill(size_t i0, size_t ni, size_t j0, size_t nj, const ivec3_t& n, double* W) const
{
    NoImage(n, "SALCPairWeights");
    for (size_t p=0;p<ni;p++) for (size_t q=0;q<nj;q++) W[p*nj+q]=itsDao(i0+p,j0+q);
}
void SALCPairWeights::Fill(size_t, size_t, size_t, size_t, dcmplx*) const
{
    throw std::logic_error("SALCPairWeights: a SALC block's parent is the raw basis, so it has no complex weights of its own functions");
}

// --- SummedPairWeights: a fold of one parent's blocks ------------------------------------------------------------------------------
SummedPairWeights::SummedPairWeights(std::vector<const PairWeights*> members) : itsMembers(std::move(members))
{
    if (itsMembers.empty()) throw std::logic_error("SummedPairWeights: a fold of no blocks");
    for (const PairWeights* m : itsMembers)
        if (!m || m->NumFunctions()!=itsMembers.front()->NumFunctions())
            throw std::logic_error("SummedPairWeights: the folded blocks' weights are not on one parent (function counts differ)");
}
void SummedPairWeights::Fill(size_t i0, size_t ni, size_t j0, size_t nj, const ivec3_t& n, double* W) const
{
    // PER-THREAD SCRATCH (CLAUDE.md, user 2026-12-15): the second member's fill on; rewritten before every use, never handed out.  It saves
    // an allocation per (pair chunk, image) in the hot lattice walks, which may fill from several threads at once.
    static thread_local std::vector<double> scratch;
    itsMembers.front()->Fill(i0, ni, j0, nj, n, W);
    scratch.resize(ni*nj);
    for (size_t m=1;m<itsMembers.size();m++)
    {
        itsMembers[m]->Fill(i0, ni, j0, nj, n, scratch.data());
        for (size_t k=0;k<ni*nj;k++) W[k]+=scratch[k];
    }
}
void SummedPairWeights::Fill(size_t, size_t, size_t, size_t, dcmplx*) const
{
    throw std::logic_error("SummedPairWeights: a fold has real weights only (a plane-wave basis has no fold domain)");
}
FoldBlockD SummedPairWeights::Lend() const
{
    throw std::logic_error("SummedPairWeights: a fold has no one block to lend (a borrower walks block by block: PullbackEachBlock)");
}

template class DensePairWeights<double>;
template class DensePairWeights<dcmplx>;
template class BlochPairWeights<double>;
template class BlochPairWeights<dcmplx>;

} // namespace qchem::BasisSet
