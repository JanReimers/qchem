// File: LASolver/Imp/Davidson.C  Davidson-Liu for the lowest eigenpairs of a matrix-free Hermitian operator.
module qchem.LASolver.Davidson;
import qchem.Blaze;

namespace qchem
{
namespace
{
using KrylovDetail::Dot; using KrylovDetail::Norm; using KrylovDetail::Cj;

//! Orthogonalise \a t against \a V (modified Gram-Schmidt, twice: "twice is enough", Giraud et al. 2005) and normalise it.
//! Returns false when \a t lies in span(V) to roundoff: its norm fell by more than kDependent.
template <class T> bool OrthonormaliseAgainst(vec_t<T>& t, const std::vector<vec_t<T>>& V)
{
    //! A new direction whose norm falls below this fraction of its input is roundoff inside span(V), not a new direction.
    constexpr double kDependent=1e-10;
    const double n0=Norm(t);
    if (!(n0>0.0)) return false;
    for (int pass=0; pass<2; ++pass)
        for (const auto& v : V) t-=Dot(v, t)*v;
    const double n1=Norm(t);
    if (!(n1>kDependent*n0)) return false;
    t/=T(n1);
    return true;
}

//! The default start: unit vectors at the smallest diagonal entries (ties broken by index), or the first ones.
template <class T> std::vector<vec_t<T>> UnitStart(size_t n, size_t k, const rvec_t* d)
{
    std::vector<size_t> idx(n);
    std::iota(idx.begin(), idx.end(), size_t(0));
    if (d) std::stable_sort(idx.begin(), idx.end(), [d](size_t a, size_t b){return (*d)[a]<(*d)[b];});
    std::vector<vec_t<T>> out;
    for (size_t i=0; i<std::min(k,n); ++i) { vec_t<T> e(n, T(0)); e[idx[i]]=T(1); out.push_back(std::move(e)); }
    return out;
}

//! The preconditioned correction t_i = r_i / (θ - d_i).  A denominator within kDenFloor of zero is clamped to ±kDenFloor (sign
//! kept): the standard guard, so a root sitting on a diagonal entry does not divide by zero (it then expands along r there).
template <class T> vec_t<T> Precondition(const vec_t<T>& r, double theta, const rvec_t* d)
{
    constexpr double kDenFloor=1e-8;
    if (!d) return r;
    vec_t<T> t(r.size());
    for (size_t i=0; i<r.size(); ++i)
    {
        double den=theta-(*d)[i];
        if (std::abs(den)<kDenFloor) den = den<0.0 ? -kDenFloor : kDenFloor;
        t[i]=r[i]/T(den);
    }
    return t;
}
} // namespace

template <class T> Outcome<DavidsonSolution<T>,DavidsonFailure>
SolveDavidson(const LinearOperator<T>& A, const rvec_t* diagonal, const std::vector<vec_t<T>>& start, const DavidsonParams& p)
{
    using O=Outcome<DavidsonSolution<T>,DavidsonFailure>;
    using S=typename DavidsonSolution<T>::Sign;
    const size_t n=A.Dimension();
    if (p.nRoots==0) throw std::invalid_argument("SolveDavidson: nRoots must be >= 1");
    if (p.nRoots>n) throw std::invalid_argument(std::format("SolveDavidson: {} roots asked of a dimension-{} operator", p.nRoots, n));
    if (p.maxSubspace<2*p.nRoots) throw std::invalid_argument("SolveDavidson: maxSubspace must be >= 2 nRoots (the restart keeps 2 nRoots Ritz vectors)");
    if (diagonal && diagonal->size()!=n) throw std::invalid_argument("SolveDavidson: the diagonal does not match the operator's dimension");
    for (const auto& s : start)
        if (s.size()!=n) throw std::invalid_argument("SolveDavidson: a start vector does not match the operator's dimension");

    DavidsonSolution<T> sol;
    std::vector<vec_t<T>> V, W;
    auto add=[&](vec_t<T> t) -> bool
    {
        if (V.size()>=n || !OrthonormaliseAgainst(t, V)) return false;
        W.push_back(A.Apply(t, p.tol));
        sol.iterations++;
        V.push_back(std::move(t));
        return true;
    };
    for (const auto& s : start) add(s);
    if (V.size()<p.nRoots)   // top up from the unit vectors at the smallest diagonals
        for (auto& e : UnitStart<T>(n, n, diagonal)) { if (V.size()>=p.nRoots) break; add(std::move(e)); }

    std::vector<std::vector<T>> Yprev;   // the previous step's Ritz vectors as COEFFICIENTS on V (V only grows between restarts): GD+1
    for (;;)
    {
        // Rayleigh-Ritz on G = V†W, symmetrised; the antisymmetric part is the asymmetry reading.
        const size_t k=V.size();
        mat_t<T> G(k, k);
        for (size_t i=0; i<k; ++i) for (size_t j=0; j<k; ++j) G(i,j)=Dot(V[i], W[j]);
        hmat_t<T> Hs(k);
        double asym2=0.0;
        for (size_t i=0; i<k; ++i)
            for (size_t j=i; j<k; ++j)
            {
                const T a=G(i,j), b=Cj(G(j,i));
                if (i==j) Hs(i,i)=T(std::real(a)); else Hs(i,j)=T(0.5)*(a+b);
                asym2 += (i==j ? std::norm(T(std::imag(a))) : 2.0*std::norm(T(0.5)*(a-b)));
            }
        sol.asymmetry=std::sqrt(asym2);
        rvec_t theta; mat_t<T> Y;
        blazem::eigen(Hs, theta, Y);   // ascending

        // The roots asked for: Ritz vectors, A x through W, residuals.
        const size_t m=p.nRoots;
        std::vector<vec_t<T>> X(m, vec_t<T>(n, T(0))), AX(m, vec_t<T>(n, T(0)));
        sol.values.resize(m); sol.residuals.resize(m);
        double rmax=0.0;
        for (size_t r=0; r<m; ++r)
        {
            for (size_t i=0; i<k; ++i) { X[r]+=Y(i,r)*V[i]; AX[r]+=Y(i,r)*W[i]; }
            sol.values[r]=theta[r];
            vec_t<T> res=AX[r]-T(theta[r])*X[r];
            sol.residuals[r]=Norm(res);
            rmax=std::max(rmax, sol.residuals[r]);
            if (!std::isfinite(sol.residuals[r]) || !std::isfinite(theta[r])) rmax=std::numeric_limits<double>::infinity();   // not a number: no residual at all
        }
        if (p.observer) p.observer({sol.iterations, k, theta[0], rmax});
        if (!std::isfinite(rmax))
            return O::Fail({rmax, sol.iterations, "a Ritz value or residual is not finite"});

        const double th1=theta[0], r1=sol.residuals[0];
        const bool wholeSpace = k==n;   // Rayleigh-Ritz is exact: every root is there, so none can be missed and the inclusion bound alone gives the sign
        sol.sign = th1<-p.signMargin ? S::Negative : ((r1<=p.tol || wholeSpace) && th1-r1>p.signMargin ? S::Positive : S::Undecided);
        const bool convergedButSignOpen = p.stop==DavidsonParams::Stop::Sign && sol.sign==S::Undecided && r1<=p.tol;
        const bool goesOnToTheMargin = convergedButSignOpen && p.signMargin>0.0 && r1>p.signMargin && !wholeSpace;
        sol.zeroToMargin = convergedButSignOpen && p.signMargin>0.0 && r1<=p.signMargin;
        if (sol.sign!=S::Undecided && sol.signIterations==0) sol.signIterations=sol.iterations;
        const bool negativeProven = p.stop==DavidsonParams::Stop::Sign && sol.sign==S::Negative;
        const bool vectorResolved = r1<=p.negativeResolution*std::abs(th1);
        // What is known already stands (a proven sign, or a root converged to tol): these two only sharpen it past tol, so neither can fail.
        const bool goesOnForTheVector = negativeProven && !vectorResolved && !wholeSpace;
        const bool sharpensTheLowest = goesOnToTheMargin || goesOnForTheVector;
        const bool converged = (rmax<=p.tol && !sharpensTheLowest) || wholeSpace;
        const bool signSettled = p.stop==DavidsonParams::Stop::Sign && sol.sign!=S::Undecided && (!negativeProven || vectorResolved);
        const bool outOfApplications = sol.iterations>=p.maxIter;
        if (converged || signSettled || (sharpensTheLowest && outOfApplications))   // the last: what is known stands, the vector is as good as it got
        {
            sol.vectors=std::move(X);
            return O::Ok(std::move(sol));
        }
        if (outOfApplications)
            return O::Fail({rmax, sol.iterations, std::format("Davidson did not reach tol={:.3g} in {} operator applications (residual {:.3g}, lowest Ritz value {:.6g})",
                                                              p.tol, sol.iterations, rmax, th1)});

        // Restart when the next expansion would pass maxSubspace: keep the 2 nRoots lowest Ritz vectors AND the previous step's
        // Ritz vectors (GD+1, Stathopoulos & Saad 1998).  The previous ones carry the search direction a plain thick restart throws
        // away (the CG-like recurrence), which is what keeps a small subspace converging.  Everything is done on the COEFFICIENTS
        // (V only grows between restarts, so the previous Ritz vectors are the old y padded with zeros): Z is orthonormalised in
        // the small space and V, W both become V Z, W Z -- no subtraction of nearly equal long vectors, so W stays A V to roundoff.
        auto needsWork=[&](size_t r) {return sol.residuals[r]>p.tol || (r==0 && sharpensTheLowest);};
        size_t unconverged=0;
        for (size_t r=0; r<m; ++r) if (needsWork(r)) unconverged++;
        if (k+unconverged>p.maxSubspace)   // the next expansion adds one direction per UNCONVERGED root
        {
            const size_t keep=std::min(k, 2*m);
            std::vector<std::vector<T>> Z;
            for (size_t r=0; r<keep; ++r) { std::vector<T> z(k); for (size_t i=0; i<k; ++i) z[i]=Y(i,r); Z.push_back(std::move(z)); }
            //! A previous Ritz vector whose part outside the kept Ritz vectors is below this fraction is roundoff, not a direction.
            //! Small on purpose: that part SHRINKS as a root converges, and it is exactly the CG-like direction convergence needs
            //! then; the orthogonalisation is in the small coefficient space, so it is accurate far below this.
            constexpr double kNewDirection=1e-10;
            for (auto z : Yprev)
            {
                if (Z.size()>=p.maxSubspace) break;
                z.resize(k, T(0));
                for (int pass=0; pass<2; ++pass)
                    for (const auto& q : Z) { T c=T(0); for (size_t i=0; i<k; ++i) c+=Cj(q[i])*z[i]; for (size_t i=0; i<k; ++i) z[i]-=c*q[i]; }
                double nz=0.0; for (const auto& x : z) nz+=std::norm(x);
                nz=std::sqrt(nz);
                if (!(nz>kNewDirection)) continue;   // z was a unit vector: nz is the fraction outside span(Z)
                for (auto& x : z) x/=T(nz);
                Z.push_back(std::move(z));
            }
            std::vector<vec_t<T>> V2(Z.size(), vec_t<T>(n, T(0))), W2(Z.size(), vec_t<T>(n, T(0)));
            for (size_t c=0; c<Z.size(); ++c)
                for (size_t i=0; i<k; ++i) { V2[c]+=Z[c][i]*V[i]; W2[c]+=Z[c][i]*W[i]; }
            V=std::move(V2); W=std::move(W2);
            Yprev.assign(m, std::vector<T>(V.size(), T(0)));   // the current Ritz vectors are the first m columns of the new V
            for (size_t r=0; r<m; ++r) Yprev[r][r]=T(1);
        }
        else
        {
            Yprev.assign(m, std::vector<T>(k));
            for (size_t r=0; r<m; ++r) for (size_t i=0; i<k; ++i) Yprev[r][i]=Y(i,r);
        }
        // Expand along each unconverged root's preconditioned residual.
        size_t added=0;
        for (size_t r=0; r<m; ++r)
        {
            if (!needsWork(r)) continue;
            const vec_t<T> res=AX[r]-T(theta[r])*X[r];
            if (add(Precondition(res, theta[r], diagonal))) added++;
            else if (add(res)) added++;   // the preconditioned direction fell inside V: try the raw residual
            if (sol.iterations>=p.maxIter) break;
        }
        if (added==0 && sharpensTheLowest) { sol.vectors=std::move(X); return O::Ok(std::move(sol)); }   // no better vector to be had: what is known stands
        if (added==0)
            return O::Fail({rmax, sol.iterations, std::format("Davidson STAGNATED: no new direction outside the subspace (dimension {}, residual {:.3g})", V.size(), rmax)});
    }
}

template Outcome<DavidsonSolution<double>,DavidsonFailure> SolveDavidson(const LinearOperator<double>&, const rvec_t*, const std::vector<vec_t<double>>&, const DavidsonParams&);
template Outcome<DavidsonSolution<dcmplx>,DavidsonFailure> SolveDavidson(const LinearOperator<dcmplx>&, const rvec_t*, const std::vector<vec_t<dcmplx>>&, const DavidsonParams&);

} // namespace
