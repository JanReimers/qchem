// File: Hamiltonian/Imp/Dispersion_dftd3.C  qchem.Hamiltonian.Dispersion WITH simple-dftd3 (CMake compiles this unit when
// QCHEM_DFTD3_FOUND; Dispersion_absent.C otherwise -- the one place that decides, lane G's ruling 2026-12-02).
//
// Conventions (pinned by cmake/Dftd3Smoke.cpp against the library's CLI and finite differences): bohr and Hartree; positions[n][3]
// Cartesian; lattice[3][3] ONE VECTOR PER ROW (the code's cell matrix holds them as columns); gradient = dE/dR; sigma = dE/dε, symmetric,
// not divided by the volume -- the same object as the code's virial.
module;
#include "dftd3.h"
module qchem.Hamiltonian.Dispersion;
import std;

namespace qchem::Hamiltonian
{
namespace
{
    constexpr double kSwitchWidth=0.2;   //!< the share of each radius the switch takes the pair terms from 1 to 0 over

    //! RAII over the library's handles (its C API hands out opaque pointers with explicit delete functions).
    struct Handles
    {
        dftd3_error error=dftd3_new_error();
        dftd3_structure mol=nullptr;
        dftd3_model model=nullptr;
        dftd3_param param=nullptr;
        ~Handles()
        {
            if (param) dftd3_delete_param(&param);
            if (model) dftd3_delete_model(&model);
            if (mol)   dftd3_delete_structure(&mol);
            dftd3_delete_error(&error);
        }
        std::string Failed(const char* where) const
        {
            if (!dftd3_check_error(error)) return "";
            char msg[512]; const int n=sizeof(msg);
            dftd3_get_error(error, msg, &n);
            return std::string("simple-dftd3 ")+where+": "+msg;
        }
    };

    std::string LibraryName()
    {
        const int v=dftd3_get_version();
        return "simple-dftd3 v"+std::to_string(v/10000)+"."+std::to_string((v/100)%100)+"."+std::to_string(v%100);
    }

    //! The structure and model for \a g with the radii set; then \a makeParam builds the damping parameters.
    template <class MakeParam> Outcome<D3Result,std::string> Evaluate(const D3Geometry& g, double radius2, double radius3, D3Radius end, MakeParam&& makeParam)
    {
        using R=Outcome<D3Result,std::string>;
        const int n=int(g.Z.size());
        if (n==0 || g.R.size()!=g.Z.size()) return R::Fail("EvaluateD3: the geometry has "+std::to_string(g.Z.size())+" atomic numbers and "
                                                         +std::to_string(g.R.size())+" positions");
        std::vector<double> xyz(3*size_t(n));
        for (int a=0;a<n;a++) { xyz[3*a]=g.R[a].x; xyz[3*a+1]=g.R[a].y; xyz[3*a+2]=g.R[a].z; }
        double lat[3][3]={};
        bool periodic[3]={false,false,false};
        if (g.lattice)
        {
            for (int v=0;v<3;v++) for (int k=0;k<3;k++) lat[v][k]=(*g.lattice)(k+1,v+1);   // column v of A -> row v
            periodic[0]=periodic[1]=periodic[2]=true;
        }
        Handles h;
        h.mol=dftd3_new_structure(h.error, n, g.Z.data(), xyz.data(), g.lattice ? &lat[0][0] : nullptr, periodic);
        if (auto e=h.Failed("structure"); !e.empty()) return R::Fail(e);
        h.model=dftd3_new_d3_model(h.error, h.mol);
        if (auto e=h.Failed("model"); !e.empty()) return R::Fail(e);
        // A SMOOTH radius (the library's quintic switch over the outer kSwitchWidth of each radius, C2, its derivative in the gradient and
        // the virial): a HARD radius makes E jump whenever a strain or a step carries a pair across it, so the virial (which has no boundary
        // term) misses the energy's finite difference by ~1e-4 relative on CoO2 at 60 bohr, and a relaxation sees the jumps as noise -- the
        // Gibbs wrecking ball of doc/Pins.md pin 1 in miniature.  The coordination-number radius is the MODEL's (Grimme's 40 bohr): D3's
        // counting function tends to 1/(1+e^16) ~ 1.1e-7 per pair, not to zero, so it has no converged limit to sum to (Dispersion.C).
        if (end==D3Radius::Smooth) dftd3_set_model_realspace_cutoff_smooth(h.error, h.model, radius2, radius3, 40.0, kSwitchWidth*radius2, kSwitchWidth*radius3);
        else                       dftd3_set_model_realspace_cutoff(h.error, h.model, radius2, radius3, 40.0);
        if (auto e=h.Failed("radii"); !e.empty()) return R::Fail(e);
        h.param=makeParam(h.error);
        if (auto e=h.Failed("parameters"); !e.empty()) return R::Fail(e);
        D3Result r;
        std::vector<double> grad(3*size_t(n));
        double sigma[3][3]={};
        dftd3_get_dispersion(h.error, h.mol, h.model, h.param, &r.energy, grad.data(), &sigma[0][0]);
        if (auto e=h.Failed("dispersion"); !e.empty()) return R::Fail(e);
        r.gradient.resize(size_t(n));
        for (int a=0;a<n;a++) r.gradient[a]=rvec3_t(grad[3*a], grad[3*a+1], grad[3*a+2]);
        for (int i=0;i<3;i++) for (int j=0;j<3;j++) r.virial(i+1,j+1)=g.lattice ? sigma[i][j] : 0.0;
        r.radius2=radius2; r.radius3=radius3;
        r.library=LibraryName();
        return R::Ok(std::move(r));
    }
}

    bool D3Available() {return true;}
    std::string D3Unavailable() {return "";}

    Outcome<D3Result,std::string> EvaluateD3AtRadius(const D3Geometry& g, const D3Params& p, double radius2, double radius3, D3Radius end)
    {
        return Evaluate(g, radius2, radius3, end, [&](dftd3_error e){ return dftd3_new_rational_damping(e, p.s6, p.s8, p.s9, p.a1, p.a2, p.alp); });
    }

    Outcome<D3Result,std::string> EvaluateD3LibraryParams(const D3Geometry& g, const std::string& functional, bool atm, double radius2, double radius3, D3Radius end)
    {
        std::string name=functional;
        return Evaluate(g, radius2, radius3, end, [&](dftd3_error e){ return dftd3_load_rational_damping(e, name.data(), atm); });
    }
}
