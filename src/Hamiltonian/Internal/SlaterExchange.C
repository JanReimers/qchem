// File: SlaterExchange.C Slater exchange potential.
//! \file Hamiltonian/Internal/SlaterExchange.C
//! \brief Slater exchange potential.
//! \ingroup qcHamiltonian
export module qchem.Hamiltonian.Internal.SlaterExchange;
import std.compat;
import qchem.Hamiltonian.Internal.ExFunctional;

export namespace qchem::Hamiltonian
{

class SlaterExchange
    : public  ExFunctional
{
public:
    SlaterExchange(               );
    SlaterExchange(double theAlpha);
    //! The closed-shell (\f$\zeta=0\f$) potential of the TOTAL density: \f$v_x(\rho)=-3\alpha(3(\rho/2)/4\pi)^{1/3}\f$
    //! -- each channel holds \f$\rho/2\f$.  The per-channel \f$v_x^\sigma(\rho_\sigma)\f$ is the base
    //! class's channel-separable default, \f$v_x(2\rho_\sigma)\f$; the Spin-tagged ctor that used to select
    //! between the two is gone (V1.37 step 3) -- a functional does not know which subgroup is imposed.
    //!
    //! DERIVATIVES ARE ENZYME'S (2026-11-09, the OpenWork "Enzyme REQUIRED" row, family 2): the functional is written once,
    //! as \f$\varepsilon_x(\rho)=-\tfrac94\alpha(3\rho/8\pi)^{1/3}\f$; \f$v_x=d(\rho\varepsilon_x)/d\rho\f$ and the kernel
    //! are its derivatives (Imp/SlaterExchange.C).
    using ExFunctional::GetVxc;     // keep the two-channel face visible beside the scalar override
    using ExFunctional::GetEpsXc;
    virtual double GetVxc(double ChargeDensity) const override;
    virtual double GetEpsXc(double ChargeDensity) const override;
    //! Exchange is channel-separable, so the cross-channel kernel is exactly 0, and
    //! \f$f^{\sigma\sigma}=d\,v_x(2\rho_\sigma)/d\rho_\sigma\f$ (Enzyme, forward over reverse).
    virtual double GetFxc(double up, double dn, const Spin& s, const Spin& t) const override;


    virtual std::ostream& Write(std::ostream&) const override;
    virtual TermRoles Role() const override {return TermRole::Exchange;}   //!< Slater / Xα: exchange only

private:
    double itsAlpha;
};

} //namespace
