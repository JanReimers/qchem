// File: Response/Imp/OrbitalFrame.C  The AO <-> MO bridge.
module qchem.Response.OrbitalFrame;
import std.compat;
import qchem.NanMax;   // NanMax / NanMin: a max or min that keeps a NaN (D-NAN-SWALLOW-PROD)
import qchem.Blaze;

namespace qchem::Response
{

namespace {

template <class T> cmat_t Complexify(const mat_t<T>& m)
{
    cmat_t c(m.rows(), m.columns());
    for (size_t i=0;i<m.rows();i++) for (size_t j=0;j<m.columns();j++) c(i,j)=dcmplx(m(i,j));
    return c;
}

//! The Hermitian part of \a M as a \c hmat_t<T>, THROWING if \a M is not Hermitian (relative 1e-8), or -- on a
//! real block -- not real.  Neither is a rounding question: R0 maps Hermitian to Hermitian, so either is a defect.
template <class T> hmat_t<T> HermitianAO(const cmat_t& M, const Irrep& ir)
{
    double scale=0, antiH=0, imag=0;
    for (size_t i=0;i<M.rows();i++)
        for (size_t j=0;j<M.columns();j++)
        {
            scale=qchem::NanMax(scale, std::abs(M(i,j)));
            antiH=qchem::NanMax(antiH, std::abs(M(i,j)-std::conj(M(j,i))));
            imag =qchem::NanMax(imag,  std::fabs(M(i,j).imag()));
        }
    const double tol=1e-8*scale+1e-300;
    std::ostringstream os;
    if (!(antiH<=tol)) os << "OrbitalFrame::ToAO: block " << ir.Label() << " -- δD is not Hermitian (" << antiH << " vs " << scale << ")";
    if constexpr (std::is_floating_point_v<T>)
        if (!(imag<=tol)) os << "OrbitalFrame::ToAO: block " << ir.Label() << " is REAL but δD has an imaginary part (" << imag << ")";
    if (!os.str().empty()) throw std::logic_error(os.str());
    const size_t n=M.rows();
    hmat_t<T> H(n);
    for (size_t i=0;i<n;i++)
        for (size_t j=i;j<n;j++)
        {
            const dcmplx h=0.5*(M(i,j)+std::conj(M(j,i)));
            if constexpr (std::is_floating_point_v<T>) H(i,j)=h.real();
            else                                       H(i,j)=h;
        }
    return H;
}

} // namespace

template <class T> OrbitalFrame<T>::OrbitalFrame(const Reference& ref, std::vector<FrameBlock<T>> blocks)
    : itsRef(ref), itsBlocks(std::move(blocks))
{
    if (itsBlocks.size()!=itsRef.NumBlocks()) throw std::invalid_argument("OrbitalFrame: not one frame block per reference block");
    for (size_t b=0;b<itsBlocks.size();b++)
    {
        const auto& f=itsBlocks[b];
        const Irrep& r=itsRef.BlockIrrep(b);
        if (f.irrep<r || r<f.irrep) throw std::invalid_argument("OrbitalFrame: the blocks are not in the reference's order");
        if (!f.bs) throw std::invalid_argument("OrbitalFrame: a block with no basis");
        if (f.C.columns()!=itsRef.NumOrbitals(b) || f.C.rows()!=f.bs->GetNumFunctions())
            throw std::invalid_argument("OrbitalFrame: a block's coefficients do not match its basis / orbital count");
    }
}

template <class T> std::unique_ptr<ChargeDensity::TransitionDensity<T>>
OrbitalFrame<T>::ToAO(const BlockPairs& dD, std::shared_ptr<const Symmetry::SelectionRule> rule) const
{
    const std::vector<size_t> p=itsRef.Partners(*rule);
    if (dD.m.size()!=itsBlocks.size()) throw std::invalid_argument("OrbitalFrame::ToAO: one matrix per block");
    std::vector<ChargeDensity::TransitionBlock<T>> out;
    out.reserve(itsBlocks.size());
    for (size_t b=0;b<itsBlocks.size();b++)
    {
        const auto& ket=itsBlocks[b];
        const auto& bra=itsBlocks[p[b]];
        // ⛔ THE BZ WEIGHT (found 2026-09-29, the first MULTI-k kernel run: NiO k222 chi came out 14x the
        // finite-difference chi).  R0 hands back each block's δD UNWEIGHTED (the Reference weights only its
        // Contract), but a block's AO density carries w_k -- the composite sums blocks "already BZ-weighted"
        // (tBlocked_CD::Project) -- so the transition density must too, or δρ is N_k times too large.  Every
        // Γ-only gate had w = 1 and could not see it.  (A pair's two blocks share w: a full mesh, D5.)
        const cmat_t M=itsRef.Weight(b)*Complexify(bra.C)*dD.m[b]*blazem::ctrans(Complexify(ket.C));
        mat_t<T> A(M.rows(), M.columns());
        if (p[b]==b)
        {
            // A block paired with itself (q = 0): Hermitian for a Hermitian perturbation -- checked, then its
            // Hermitian part (and, on a real block, its real part).
            const hmat_t<T> H=HermitianAO<T>(M, ket.irrep);
            for (size_t i=0;i<A.rows();i++) for (size_t j=0;j<A.columns();j++) A(i,j)=H(i,j);
        }
        else if constexpr (std::is_floating_point_v<T>)
            throw std::logic_error("OrbitalFrame::ToAO: a (k+q, k) pair of REAL blocks -- q != 0 needs the response planned at setup "
                                   "(doc/LinearResponsePlan.md §3d Q8)");
        else
            A=M;                                   // q != 0: bra x ket, NOT Hermitian (its partner is the (k, k+q) pair)
        out.push_back({bra.irrep, ket.irrep, bra.bs, ket.bs, A, ket.S});
    }
    return ChargeDensity::AO_TransitionDensity_Factory<T>(std::move(out), std::move(rule));
}

template <class T> std::unique_ptr<ChargeDensity::TransitionDensity<T>>
OrbitalFrame<T>::ToAO(const BlockPairs& up, const BlockPairs& dn, std::shared_ptr<const Symmetry::SelectionRule> rule) const
{
    const std::vector<size_t> p=itsRef.Partners(*rule);
    if (up.m.size()!=itsBlocks.size() || dn.m.size()!=itsBlocks.size())
        throw std::invalid_argument("OrbitalFrame::ToAO (spin-resolved): one matrix per block and spin");
    std::vector<ChargeDensity::TransitionBlock<T>> out;
    out.reserve(2*itsBlocks.size());
    for (size_t b=0;b<itsBlocks.size();b++)
    {
        const auto& f=itsBlocks[b];
        if (f.irrep.ms!=Spin::None)
        {
            std::ostringstream os;
            os << "OrbitalFrame::ToAO (spin-resolved): block " << f.irrep.Label() << " already resolves spin -- a Polarized frame's own blocks carry "
                  "the spin-polarising rotations";
            throw std::logic_error(os.str());
        }
        if (p[b]!=b) throw std::logic_error("OrbitalFrame::ToAO (spin-resolved): q = 0 only (every block paired with itself)");
        for (const auto& [s, dD] : {std::pair<Spin, const cmat_t*>{Spin::Up, &up.m[b]}, {Spin::Down, &dn.m[b]}})
        {
            const cmat_t M=itsRef.Weight(b)*Complexify(f.C)*(*dD)*blazem::ctrans(Complexify(f.C));   // the BZ weight: see ToAO above
            const Irrep ir=f.bs->GetIrrep(s);
            const hmat_t<T> H=HermitianAO<T>(M, ir);
            mat_t<T> A(M.rows(), M.columns());
            for (size_t i=0;i<A.rows();i++) for (size_t j=0;j<A.columns();j++) A(i,j)=H(i,j);
            out.push_back({ir, ir, f.bs, f.bs, A, f.S});
        }
    }
    return ChargeDensity::AO_TransitionDensity_Factory<T>(std::move(out), std::move(rule));
}

template <class T> BlockPairs OrbitalFrame<T>::ToMO(const Hamiltonian::TransitionFock<T>& dF, const Spin& s) const
{
    BlockPairs X;
    X.m.reserve(itsBlocks.size());
    for (const auto& f : itsBlocks)
    {
        const Irrep ir=f.bs->GetIrrep(s);
        const cmat_t F=Complexify(dF.Matrix(ir, ir));
        X.m.push_back(cmat_t(blazem::ctrans(Complexify(f.C))*F*Complexify(f.C)));
    }
    return X;
}

template <class T> BlockPairs OrbitalFrame<T>::ToMO(const Hamiltonian::TransitionFock<T>& dF, const Symmetry::SelectionRule& rule) const
{
    const std::vector<size_t> p=itsRef.Partners(rule);
    BlockPairs X;
    X.m.reserve(itsBlocks.size());
    for (size_t b=0;b<itsBlocks.size();b++)
    {
        const auto& ket=itsBlocks[b];
        const auto& bra=itsBlocks[p[b]];
        const cmat_t F=Complexify(dF.Matrix(bra.irrep, ket.irrep));
        X.m.push_back(cmat_t(blazem::ctrans(Complexify(bra.C))*F*Complexify(ket.C)));
    }
    return X;
}

template <class T> BlockPairs OrbitalFrame<T>::ToMO(const Hamiltonian::TransitionFock<T>& dF, const Symmetry::SelectionRule& rule,
                                                   const std::vector<size_t>& kets) const
{
    const std::vector<size_t> p=itsRef.Partners(rule);
    BlockPairs X;
    X.m.resize(itsBlocks.size());
    for (size_t b : kets)
    {
        if (b>=itsBlocks.size()) throw std::out_of_range("OrbitalFrame::ToMO: a ket block beyond the frame");
        const auto& ket=itsBlocks[b];
        const auto& bra=itsBlocks[p[b]];
        const cmat_t F=Complexify(dF.Matrix(bra.irrep, ket.irrep));
        X.m[b]=cmat_t(blazem::ctrans(Complexify(bra.C))*F*Complexify(ket.C));
    }
    return X;
}

template class OrbitalFrame<double>;
template class OrbitalFrame<dcmplx>;

} // namespace
