// File: Hamiltonian/Internal/Dispersion.C  The empirical dispersion ENERGY term (Grimme's D3, through qchem.Hamiltonian.Dispersion).
//! \file Hamiltonian/Internal/Dispersion.C
//! \brief The empirical dispersion ENERGY term (Grimme's D3, through qchem.Hamiltonian.Dispersion).
//! \ingroup qcHamiltonian
//
// The IonIon<T> shape (its sibling: a geometry-only constant): NO matrix contribution, one energy, its force and its virial -- all three
// from ONE library call at construction, because all three depend only on the geometry, which a Hamiltonian never changes (a moved
// geometry is a new Hamiltonian, SolidSession's rule).  The model (the damping parameters per functional) is the caller's choice, made in
// the policy layer (qchem.DispersionPolicy) and handed in as numbers; the real-space radius is converged to the caller's eps here
// (doc/Pins.md pin 1).  Name: <Operator>_<Theory> (CLAUDE.md, user 2026-11-06), the operator E_disp, the theory D3.
//
// Fully inline, as IonIon: a template term's definition must be visible where it is instantiated.
module;
#include <cassert>
export module qchem.Hamiltonian.Internal.Dispersion;
import std.compat;
import qchem.Hamiltonian.Internal.Term;
import qchem.Hamiltonian.Dispersion;
import qchem.Structure;
import qchem.Blaze;
import qchem.Hamiltonian.Internal.GeometryGradient;

export namespace qchem::Hamiltonian
{

//! \brief The D3 dispersion energy \f$E_{disp}\f$ of the structure, for any matrix element type \a T: a constant (density-independent)
//! energy, with its force and virial.  Reported as \c EnergyBreakdown "Edisp".
template <class T> class Edisp_D3
    : public virtual tStatic_HT<T>
    , private        tStatic_HT_Imp<T>
    , public         StaticRealBlockBase<T,Edisp_D3<T>>
    , public virtual tGeometryGradient_HT<T>            // after the private base (the cross-cast trap, CLAUDE.md)
    , public virtual tStrainGradient_HT<T>
{
public:
    //! \copydoc IonIon::BuildBlocks
    virtual void BuildBlocks(const tbs_t<T>* bs, const ρ* cd) const override
    {
        tStatic_HT_Imp<T>::BuildBlocks(bs, cd);
        if constexpr (std::is_same_v<T,dcmplx>) StaticRealBlockBase<T,Edisp_D3<T>>::BuildBlocks(bs, cd);
    }
    virtual Spin CacheSpin(const Spin&) const override {return Spin::None;}

    //! D3 of \a st (its sites, in atom order) in the cell \a lattice (columns = lattice vectors; absent for a finite structure) with the
    //! damping \a params, its radius converged to \a epsPerAtom Ha per atom.  THROWS when the library refuses: the policy layer evaluated
    //! the same model at setup and refused there with the reason, so a refusal here is a broken invariant.
    Edisp_D3(const std::shared_ptr<const Structure>& st, std::optional<rmat3d_t> lattice, const D3Params& params, double epsPerAtom)
        : tStatic_HT_Imp<T>()
        , itsParams(params)
        , itsNumAtoms(st->GetNumAtoms())
    {
        D3Geometry g;
        g.lattice=std::move(lattice);
        g.R.resize(st->GetNumAtoms());
        size_t a=0;
        for (const Site& s : st->Sites()) { g.Z.push_back(s.Z); g.R[a++]=s.R; }
        auto r=EvaluateD3(g, params, epsPerAtom);
        if (!r) throw std::runtime_error("Edisp_D3: "+r.Error()+" (the setup's policy should have refused this model)");
        itsResult=r.TakeValue();
    }

    virtual void GetEnergy(EnergyBreakdown& te, const tDM_CD<T>*) const override
    {
        te.Add("Edisp", itsResult.energy, EnergyRole::Constant, 0.0);
    }

    virtual std::string MissingdE_dR(const tbs_t<T>*, const Structure* st) const override
    {
        return st ? "" : "Edisp_D3: no structure";
    }
    virtual void AddForces(rvec3vec_t& F, const tDM_CD<T>*, const Structure*) const override
    {
        if (F.size()!=itsResult.gradient.size())
            throw std::logic_error("Edisp_D3::AddForces: the force array and the evaluated structure differ in atom count");
        for (size_t A=0;A<F.size();A++) F[A]-=itsResult.gradient[A];   // the force is minus the gradient
    }
    virtual std::string MissingdE_dε(const tbs_t<T>*, const Structure* st) const override
    {
        return st ? "" : "Edisp_D3: no structure";
    }
    virtual void AddVirial(rmat3d_t& V, const tDM_CD<T>*, const Structure*) const override
    {
        for (size_t a=1;a<=3;a++) for (size_t b=1;b<=3;b++) V(a,b)+=itsResult.virial(a,b);
    }
    virtual TermRoles Role() const override {return TermRole::Correlation;}   //!< dispersion is correlation (user rulings 2026-12-20)
    virtual std::string_view Name() const override {return "Edisp_D3";}   //!< my canonical name (CLAUDE.md term naming)
    //! One line (the audit tables label the term with it); the parameters and the radius are the policy row's and the run report's.
    virtual std::ostream& Write(std::ostream& os) const override
    {
        os << "    Dispersion D3(BJ)" << (itsParams.s9!=0.0 ? "-ATM" : "") << " (" << itsParams.functional << " fit): E_disp = " << itsResult.energy << " Ha";
        return os;
    }

private:
    virtual hmat_t<T> MakeMatrix(const tobs_t<T>* bs, const Spin& s) const override {return MakeBlock<T>(bs,s);}
    template <class U> hmat_t<U> MakeBlock(const tobs_t<U>* bs, const Spin&) const
    {
        return blazem::zeroH<U>(bs->GetNumFunctions());
    }
    friend class Static_HT_RealBlock_Of<Edisp_D3<T>>;

    D3Params itsParams;
    size_t   itsNumAtoms=0;
    D3Result itsResult;
};

} //namespace
