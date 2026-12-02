// File: Calculation/Imp/DispersionPolicy.C  The dispersion policy's bodies.
module qchem.DispersionPolicy;
import std.compat;

namespace qchem::policy
{
    std::optional<Hamiltonian::D3Params> D3ParamsFor(Hamiltonian::Dispersion d, Hamiltonian::Model model)
    {
        if (d==Hamiltonian::Dispersion::None) return std::nullopt;
        for (const D3BJRow& r : kD3BJTable)
            if (r.model==model)
            {
                Hamiltonian::D3Params p;
                p.s6=1.0; p.s8=r.s8; p.a1=r.a1; p.a2=r.a2;
                p.s9 = d==Hamiltonian::Dispersion::D3BJ_ATM ? 1.0 : 0.0;   // "D3(BJ)" is two-body: s9 = 0 EXPLICITLY (the library defaults it on)
                p.alp=kD3ATMAlpha;
                p.functional=r.functional; p.doi=r.doi;
                return p;
            }
        return std::nullopt;
    }

    Hamiltonian::D3Geometry D3GeometryOf(const Lattice_3D& lat)
    {
        Hamiltonian::D3Geometry g;
        const auto st=lat.GetStructure();
        g.R.resize(st->GetNumAtoms());
        size_t a=0;
        for (const Site& s : st->Sites()) { g.Z.push_back(s.Z); g.R[a++]=s.R; }
        g.lattice=lat.GetUnitCell().GetCellMatrix();
        return g;
    }

    Hamiltonian::DispersionTerm ResolveSolidDispersion(Hamiltonian::Dispersion d, Hamiltonian::Model model, const Lattice_3D& lat, double accuracyEps)
    {
        Hamiltonian::DispersionTerm t;
        if (d==Hamiltonian::Dispersion::None) return t;
        const std::string what="dispersion "+Hamiltonian::Name(d)+" with model "+Hamiltonian::Name(model);
        if (!Hamiltonian::D3Available()) Refuse("Dispersion", what, Hamiltonian::D3Unavailable());
        const auto p=D3ParamsFor(d, model);
        if (!p)
        {
            std::string have;
            for (const D3BJRow& r : kD3BJTable) have+=(have.empty() ? "" : ", ")+Hamiltonian::Name(r.model);
            Refuse("Dispersion", what, "there is no D3(BJ) fit for "+Hamiltonian::Name(model)+" (D3 corrects a GGA's or a hybrid's missing "
                   "dispersion; LDA's spurious binding is a different error) -- state a model with one: "+have);
        }
        t.model=d;
        t.params=*p;
        t.epsPerAtom = accuracyEps>0.0 ? kD3EpsFraction*accuracyEps : kD3EpsUnstated;
        const auto r=Hamiltonian::EvaluateD3(D3GeometryOf(lat), t.params, t.epsPerAtom);
        if (!r) Refuse("Dispersion", what, r.Error());
        qchem::report::json detail={{"s6",p->s6},{"s8",p->s8},{"a1",p->a1},{"a2_bohr",p->a2},{"s9",p->s9},{"alp",p->alp},{"doi",p->doi},
                               {"epsPerAtom",t.epsPerAtom},{"radius2_bohr",r->radius2},{"radius3_bohr",r->radius3},{"tail",r->tailBound},
                               {"Edisp",r->energy},{"library",r->library}};
        std::ostringstream os;
        os<<std::setprecision(6)<<Hamiltonian::Name(d)<<" with the "<<p->functional<<" fit (s6 1, s8 "<<p->s8<<", a1 "<<p->a1<<", a2 "<<p->a2
          <<" bohr, s9 "<<p->s9<<"), summed to "<<r->radius2<<" bohr; E_disp "<<r->energy<<" Ha at the reference geometry";
        Report("Dispersion", os.str(), Verdict::Choose,
               "the model is stated; its parameters are the functional's published fit ("+std::string(p->doi)+"); the real-space sum is "
               "converged to "+[&]{ std::ostringstream e; e<<t.epsPerAtom; return e.str(); }()+" Ha/atom (a tenth of the run's eps, doc/Pins.md pin 1)"
               +(p->s9==0.0 ? "; two-body only (state D3(BJ)-ATM for the three-body term)" : "; with the ATM three-body term"),
               std::nullopt, detail);
        return t;
    }
}
