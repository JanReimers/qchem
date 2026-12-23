// File: Calculation/NearNullTracePolicy.C  POLICY NearNullTrace: which overlap directions the SCF trace's nnW column counts as near-null
//! \file Calculation/NearNullTracePolicy.C
//! \brief POLICY NearNullTrace: which overlap directions the SCF trace's nnW column counts as near-null (lane S 2026-12-19; OpenWork §3 "An
//! iteration column that says BASIS CONDITIONING vs GRIDS when an SCF fails", user 2026-12-18: "Maybe we need another column in the
//! iteration log.
//! \ingroup qchem
// (lane S 2026-12-19; OpenWork §3 "An iteration column that says BASIS CONDITIONING vs GRIDS when an SCF fails", user 2026-12-18: "Maybe we
// need another column in the iteration log.  Something that (immediatly) points us in the right direction (grids vs. orbital basis
// conditioning) when convergence fails."; on nnW: "yes this sounds like a very good idea").
//
// The column itself (the iterator's \c FrontierNearNull) is a definition: a frontier orbital's share of its S-norm in the directions below a
// level.  The LEVEL is a choice, so it lives here, named, with its record, and the row reports it with the basis's own λ_min.
export module qchem.NearNullTracePolicy;
import std.compat;
export import qchem.LASolver.NearNullSubspace;

export namespace qchem::policy
{

//! EMPIRICAL: the near-null level of the nnW column.  A direction below it amplifies a matrix error by more than 10⁴ in its level (1/λ).
//! Measured (lane S 2026-12-18, the near-null anatomy probes): LiCoO2 PBE+U k222 TZV2P (λ_min 1.4e-6, the failing SCF) was read at 1e-4;
//! its DZVP twin (λ_min 1.24e-4, converges) has no direction below it, so it shows no column; β-MnO2 dense-d (λ_min 7e-7) shows one.  Li
//! k444 (λ_min 1.5e-9) shows one too, harmlessly: a small nnW there is the column telling a reader the near-null space is NOT the story.
inline constexpr double kNearNullTraceLambda=1e-4;

//! The near-null subspace of the run's \a frames' KEPT spans for the trace at \c kNearNullTraceLambda (user ruling 2026-12-19: nnW reads
//! what the frames keep, so it counts the kept directions between the floor lambda_min and the level), and the policy row: the level, the
//! directions found, their λ_min, and whether the column shows.
std::shared_ptr<const NearNullSubspace> NearNullTrace(const Blocked_LASolver& frames);
//! The policy row of a kind whose basis has no near-null directions to watch, saying \a why (a plane-wave basis is orthonormal).
void ReportNoNearNullTrace(const std::string& why);

} // namespace qchem::policy
