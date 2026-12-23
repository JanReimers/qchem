// File: ChargeDensity/XCSourceRoute.C  The XC-from-D source route, as the XC sampler consumes it.
//! \file ChargeDensity/XCSourceRoute.C
//! \brief The XC-from-D source route, as the XC sampler consumes it.
//! \ingroup qcChargeDensity
//
// Lives beside the sampler that consumes it (module review of qcCommon, step 3; user 2026-12-22, "yes those sound like good sensible
// moves to me").  It was the one piece of qchem.RunPolicy a LIBRARY needed; the policy that resolves it (qchem.RunPolicy) is the policy
// layer's, and answers one through RunPolicy::XCSource().
export module qchem.XCSourceRoute;

export namespace qchem
{

//! \brief The XC-from-D SOURCE route, RESOLVED (D-MUTABLE-STATICS-RUNPOLICY group D): the setup reads it off its \c RunPolicy and the
//! Hamiltonian hands it to the XC sampler that consumes it (\c XCRoute::xcSource).  \c fromDM: V_xc reads the wholesale rho[D] a mixed
//! field retained (policy.xcFromDM); \c mix / \c boost: that route's damping controls (policy.xcDMMix / xcDMBoost), consulted only when
//! \c fromDM is armed.  Default = the qchem default (off).
struct XCSourceRoute
{
    bool   fromDM = false;
    double mix    = -1.0;   //!< the alpha override; negative = none (the mix's own alpha)
    double boost  = 1.0;    //!< the alpha scale
    bool operator==(const XCSourceRoute&) const = default;
};

} //namespace qchem
