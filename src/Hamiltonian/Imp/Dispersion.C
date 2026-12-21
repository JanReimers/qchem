// File: Hamiltonian/Imp/Dispersion.C  The parts of qchem.Hamiltonian.Dispersion that do not depend on whether simple-dftd3 is linked:
// the names, and the radius-convergence loop over EvaluateD3AtRadius (which is the library-dependent unit's).
module qchem.Hamiltonian.Dispersion;
import std;
import qchem.NanMax;   // NanMax: the D3 settle must not drop a NaN component (D-NAN-SWALLOW-PROD)

namespace qchem::Hamiltonian
{
    std::string Name(Dispersion d)
    {
        switch (d)
        {
            case Dispersion::None:     return "none";
            case Dispersion::D3BJ:     return "D3(BJ)";
            case Dispersion::D3BJ_ATM: return "D3(BJ)-ATM";
        }
        throw std::logic_error("Name(Dispersion): unknown value");
    }
    std::optional<Dispersion> DispersionFromName(const std::string& s)
    {
        for (Dispersion d : {Dispersion::None, Dispersion::D3BJ, Dispersion::D3BJ_ATM}) if (Name(d)==s) return d;
        return std::nullopt;
    }

    // THE RADIUS CONVERGENCE (doc/Pins.md pin 1: no cut is a model choice; the sum is converged to eps).
    // THE LAW: beyond a radius r_c every pair term is its undamped dispersion -s6 C6/r^6 (the damping (a1 R0 + a2)^6 is ~1e-6 of r^6 at
    // 60 bohr), so in a solid the CoordinationSpheres past r_c sum to a continuum T(r_c) = -(2π/3) Σ_A Σ_B n_B s6 C6^AB / r_c^3 (+ the r^-8 term's r^-5 and
    // the lattice's discreteness, both faster): the leading tail falls as r_c^-3.  MEASURED on CoO2 (PBE, 2026-12-02): the step differences
    // E(q r) - E(r) fall by 0.511 per step at q = 1.25 (q^-3 = 0.512) from 75 to 1700 bohr, and the tail at simple-dftd3's default 60 bohr is
    // ~6e-6 Ha/atom (8e-6 in tr V) -- far above an eps of 1e-7, and reaching 1e-9 by direct summation needs > 2000 bohr.
    // THE EXTRAPOLATION (Richardson on the known exponent): X_∞(r) = X(r) + [X(r) - X(r/q)] / (q^3 - 1) removes the r^-3 term exactly, for E,
    // the gradient and the virial ALIKE -- one fixed linear combination of two smooth functions of the geometry (the radii are fixed while
    // the atoms move), so the extrapolated gradient and virial are EXACTLY the derivatives of the extrapolated energy (a geometry run's
    // forces stay consistent with its energy).  What is left falls faster than r^-3 (measured: 7e-9 Ha/atom at 94 bohr, 1e-9 at 146).
    // THE STOP: one more step changes the extrapolated E, every virial component and every gradient component by <= eps/2 per atom.  A
    // finite structure stops as soon as both radii pass its diameter (the differences are then 0 and the extrapolation adds nothing).
    // The pairs are switched off smoothly over the outer fifth of each radius (Dispersion_dftd3.C says why); the law holds for the CoordinationSpheres the
    // step adds whatever the switch, since both radii carry the same switch shape.  The three-body radius (s9 != 0) moves with the two-body
    // one at the library's default ratio 40/60: its r^-9 tail is the faster one, and the stop measures it too.
    namespace
    {
        constexpr double kStartRadius2=60.0;       //!< bohr: simple-dftd3's default two-body radius (the loop's first point, not its answer)
        constexpr double kRadius3Ratio=40.0/60.0;  //!< the library's default three-body / two-body radii
        constexpr double kRadiusStep  =1.25;       //!< q above
        constexpr double kMaxRadius2  =2000.0;     //!< bohr: a sum that has not converged here is a defect (or an absurd eps), not a radius

        //! X_∞ from the pair (X(r/q) = \a inner, X(r) = \a outer): the r^-3 term removed from E, the gradient and the virial alike.
        D3Result Extrapolate(const D3Result& inner, const D3Result& outer)
        {
            const double c=1.0/(kRadiusStep*kRadiusStep*kRadiusStep-1.0);
            D3Result x=outer;
            x.energy+=c*(outer.energy-inner.energy);
            for (size_t a=0;a<x.gradient.size();a++) x.gradient[a]+=c*(outer.gradient[a]-inner.gradient[a]);
            for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) x.virial(i,j)+=c*(outer.virial(i,j)-inner.virial(i,j));
            return x;
        }
        //! The largest change, per atom, between two extrapolated answers: E, each virial component, each gradient component.
        double Change(const D3Result& a, const D3Result& b, double N)
        {
            double d=std::fabs(a.energy-b.energy)/N;
            // NanMax: a NaN component must not read as settled (std::max and std::max({..}) drop it; D-NAN-SWALLOW-PROD)
            for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) d=NanMax(d, std::fabs(a.virial(i,j)-b.virial(i,j))/N);
            for (size_t k=0;k<a.gradient.size();k++)
                d=NanMax(NanMax(NanMax(d, std::fabs(a.gradient[k].x-b.gradient[k].x)), std::fabs(a.gradient[k].y-b.gradient[k].y)),
                         std::fabs(a.gradient[k].z-b.gradient[k].z));
            return d;
        }
    }

    Outcome<D3Result,std::string> EvaluateD3(const D3Geometry& g, const D3Params& p, double epsPerAtom)
    {
        using R=Outcome<D3Result,std::string>;
        if (!(epsPerAtom>0.0)) return R::Fail("EvaluateD3: eps must be > 0 (got "+std::to_string(epsPerAtom)+")");
        const double N=double(std::max<size_t>(1,g.Z.size()));
        double r=kStartRadius2;
        auto at=[&](double radius){ return EvaluateD3AtRadius(g, p, radius, radius*kRadius3Ratio); };
        auto a=at(r);            if (!a) return a;
        auto b=at(r*=kRadiusStep); if (!b) return b;
        D3Result inner=a.TakeValue(), outer=b.TakeValue();
        D3Result last=Extrapolate(inner, outer);
        while (true)
        {
            r*=kRadiusStep;
            if (r>kMaxRadius2)
                return R::Fail("EvaluateD3: the dispersion sum did not converge to "+std::to_string(epsPerAtom)+" Ha/atom by a "
                               +std::to_string(kMaxRadius2)+" bohr radius");
            auto c=at(r); if (!c) return c;
            inner=std::move(outer); outer=c.TakeValue();
            D3Result next=Extrapolate(inner, outer);
            next.tailBound=Change(next, last, N);
            if (2.0*next.tailBound<=epsPerAtom) return R::Ok(std::move(next));
            last=std::move(next);
        }
    }
}
