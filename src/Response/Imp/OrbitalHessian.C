// File: Response/Imp/OrbitalHessian.C  The orbital Hessian, matrix-free.
//
// THE DERIVATION (one block, real orbitals for brevity; the block weight w_b and the complex case carry through).  D = diag(n) in the
// canonical orbitals, X anti-Hermitian with X_ai = κ_ai, D(κ) = e^X D e^{-X} = D + [X,D] + ½[X,[X,D]] + O(κ^3).
//   E(κ) = E0 + Tr(F [X,D]) + ½ Tr(F [X,[X,D]]) + ½ Tr(δF δD),   δD = [X,D],  δF = K δD.
// The first-order term vanishes at a stationary point (F_ai = 0 where n_i != n_a).  Tr(F [X,Y]) = Tr([F,X] Y), and F = diag(ε), so
//   ½ Tr(F [X,[X,D]]) = ½ Σ_pq (ε_p - ε_q)(n_p - n_q) X_pq X_qp = Σ_ai (ε_a - ε_i)(n_i - n_a) |κ_ai|^2,
//   ½ Tr(δF δD)      = Σ_ai Re( conj(δF_ai) δD_ai ),   δD_ai = (n_i - n_a) κ_ai.
// With w_ai = n_i - n_a and y = sqrt(w) κ: E2 = Σ (ε_a - ε_i)|y_ai|^2 + Re Σ sqrt(w_ai) conj(δF_ai) y_ai = y^T H y.  The frame's ToAO
// multiplies a block's MO δD by w_b, so the MO δD handed to it is sqrt(w_ai) y_ai / w_b (w_ai already holds w_b).
module qchem.Response.OrbitalHessian;
import qchem.Blaze;

namespace qchem::Response
{

template <class T> OrbitalHessian<T>::OrbitalHessian(const Reference& ref, const OrbitalFrame<T>& frame, const Hamiltonian::ResponseKernel<T>& kernel,
                                                     RotationKind kind)
    : itsRef(ref), itsFrame(frame), itsK(kernel), itsRule(std::make_shared<Symmetry::Invariant>()), itsRot(ref.OrbitalRotations()), itsKind(kind)
{
    if (kind==RotationKind::SpinPolarising)
        for (size_t b=0; b<itsRef.NumBlocks(); ++b)
            if (itsRef.BlockIrrep(b).ms!=Spin::None)
            {
                std::ostringstream os;
                os << "Response::OrbitalHessian: the spin-polarising rotations are the external check of an UNPOLARIZED reference; block "
                   << itsRef.BlockIrrep(b) << " already resolves spin (its internal check holds them)";
                throw std::invalid_argument(os.str());
            }
    if (itsRot.empty()) throw std::invalid_argument("Response::OrbitalHessian: the reference has no orbital rotation that moves charge");
    const auto partners=itsRef.Partners(*itsRule);
    for (size_t b=0; b<partners.size(); ++b)
        if (partners[b]!=b) throw std::logic_error("Response::OrbitalHessian: a block is not its own partner under the Invariant rule");
    itsGap.resize(itsRot.size());
    for (size_t k=0; k<itsRot.size(); ++k) itsGap[k]=itsRot[k].gap;
}

template <class T> vec_t<double> OrbitalHessian<T>::Apply(const vec_t<double>& y, double) const
{
    if (y.size()!=itsRot.size()) throw std::invalid_argument("Response::OrbitalHessian::Apply: the vector does not match the rotations");
    if (itsKind==RotationKind::SpinPolarising) return ApplySpinPolarising(y);
    BlockPairs dD;
    for (size_t b=0; b<itsRef.NumBlocks(); ++b) dD.m.emplace_back(itsRef.NumOrbitals(b), itsRef.NumOrbitals(b), dcmplx(0.0));
    for (size_t k=0; k<itsRot.size(); ++k)
    {
        const auto& r=itsRot[k];
        const double v=std::sqrt(r.weight)*y[k]/itsRef.Weight(r.block);
        dD.m[r.block](r.a, r.i)+=v;
        dD.m[r.block](r.i, r.a)+=v;   // Hermitian (real here): the (i, a) partner of the rotation
    }
    const BlockPairs dF=InducedFockMO(itsFrame, itsK, dD, itsRule);
    itsApplications++;
    vec_t<double> Hy(y.size());
    for (size_t k=0; k<itsRot.size(); ++k)
    {
        const auto& r=itsRot[k];
        Hy[k]=r.gap*y[k]+std::sqrt(r.weight)*dF.m[r.block](r.a, r.i).real();
    }
    return Hy;
}

// THE TRIPLET CHANNEL (the derivation is at RotationKind): δD↑ = -δD↓ on the same blocks, through the frame's spin-resolved door.
template <class T> vec_t<double> OrbitalHessian<T>::ApplySpinPolarising(const vec_t<double>& y) const
{
    BlockPairs up, dn;
    for (size_t b=0; b<itsRef.NumBlocks(); ++b)
    {
        up.m.emplace_back(itsRef.NumOrbitals(b), itsRef.NumOrbitals(b), dcmplx(0.0));
        dn.m.emplace_back(itsRef.NumOrbitals(b), itsRef.NumOrbitals(b), dcmplx(0.0));
    }
    for (size_t k=0; k<itsRot.size(); ++k)
    {
        const auto& r=itsRot[k];
        const double v=0.5*std::sqrt(r.weight)*y[k]/itsRef.Weight(r.block);
        up.m[r.block](r.a, r.i)+=v;  up.m[r.block](r.i, r.a)+=v;
        dn.m[r.block](r.a, r.i)-=v;  dn.m[r.block](r.i, r.a)-=v;
    }
    const auto dF=itsK.InducedFock(*itsFrame.ToAO(up, dn, itsRule));
    const BlockPairs Fu=itsFrame.ToMO(*dF, Spin::Up), Fd=itsFrame.ToMO(*dF, Spin::Down);
    itsApplications++;
    vec_t<double> Hy(y.size());
    for (size_t k=0; k<itsRot.size(); ++k)
    {
        const auto& r=itsRot[k];
        Hy[k]=r.gap*y[k]+0.5*std::sqrt(r.weight)*(Fu.m[r.block](r.a, r.i)-Fd.m[r.block](r.a, r.i)).real();
    }
    return Hy;
}

template <class T> RotationShare OrbitalHessian<T>::Dominant(const vec_t<double>& y) const
{
    if (y.size()!=itsRot.size()) throw std::invalid_argument("Response::OrbitalHessian::Dominant: the vector does not match the rotations");
    double tot=0.0; size_t best=0;
    for (size_t k=0; k<y.size(); ++k) { tot+=y[k]*y[k]; if (std::abs(y[k])>std::abs(y[best])) best=k; }
    const auto& r=itsRot[best];
    return {itsRef.BlockIrrep(r.block), r.a, r.i, tot>0.0 ? y[best]*y[best]/tot : 0.0};
}

template class OrbitalHessian<double>;

} // namespace
