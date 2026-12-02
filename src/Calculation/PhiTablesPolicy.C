// File: Calculation/PhiTablesPolicy.C  How the δ fit holds its per-k orbital tables on the XC mesh: a memory-vs-speed choice, made at setup.
//
// THE CHOICE (lane S 2026-11-19; user via the controller, the FINAL SHAPE in the design note).  The δ fit needs \f$\Phi^k_{gi}=\chi^k_i(r_g)\f$
// for every k-block.  Two realizations give the SAME numbers (the image record is the dense table bit for bit; the contractions agree to
// roundoff):
//   dense   one table per k-block, nk x npts x n x 16 B (8 B on a real TRIM block).  The contractions are single whole-table GEMMs.
//   images  one k-independent record per lattice basis (~25-30 B per (g,i), whatever nk), phased a point batch at a time when a contraction
//           needs rows.  The phase sum is ~1/60 of the GEMM's flops, so the cost is a few percent of wall, not a factor.
// Neither is "right": it is the user's trade.  So the user can state it (the solid options' \c xcOrbitalTables), and a stated value WINS;
// a stated value this policy finds peculiar runs with a WARNING saying why and what \c auto would have picked -- never a silent override.
//
// THE AUTO RULE (user, verbatim: "would we trade double peak memory for a 5% speed improvement?  Probably not"): prefer the realization with
// the LOWER PEAK.  Take the higher-peak one only if BOTH hold:
//   - its measured speed gain exceeds kPhiSpeedGainThreshold (a JUDGEMENT knob, declared as one, kept apart from the measured ratio), and
//   - its peak fits within kPhiPeakHeadroom of the run's MEMORY BUDGET.
// The budget is DETERMINISTIC (controller 2026-11-19): the nearest cgroup limit or MemTotal (\c QueryMemoryBudget), never the memory free right
// now.  The choice changes the numbers by roundoff (the two realizations sum in different orders), so the same input on the same machine must
// make the same choice: a live-headroom choice moved a GPW MnO2 anchor by 2.8e-7 Ha between two sweeps.
// When the chosen peak cannot fit the memory AVAILABLE (live: whether it can run at all), the run is REFUSED ON RESOURCES (ERI4MemoryPolicy's
// verdict and wording).
//
// RIGOROUS vs EMPIRICAL kept apart (CLAUDE.md): the byte counts are the δ fit's footprint (dense: a count; images: an exact count on a
// subsample, extrapolated, labelled as an estimate); the wall ratio is a named MEASURED calibration; the threshold and the headroom are
// named judgement knobs.  They combine in ONE place (\c Decide), and the [policy] line prints every input and the result.
export module qchem.PhiTablesPolicy;
import std.compat;
export import qchem.BasisSet.PointImages;   // PhiFootprint, PhiRealization, PhiRealizationChooser: the δ fit's side of the door
import qchem.AuditFootprint;    // QueryAvailableMemory / AvailableMemory
import qchem.Policy;            // policy::Report
import qchem.Reporting;

export namespace qchem::policy
{

//! \brief What the USER states for the δ fit's orbital tables (the solid options' \c xcOrbitalTables): a memory-vs-speed trade-off.
enum class XCOrbitalTables { Auto, Dense, Images };
inline const char* NameOf(XCOrbitalTables t)
{
    switch (t)
    {
        case XCOrbitalTables::Dense:  return "dense";
        case XCOrbitalTables::Images: return "images";
        default:                      return "auto";
    }
}
inline const char* NameOf(BasisSet::PhiRealization r) {return r==BasisSet::PhiRealization::Images ? "images" : "dense";}

//! \brief THE MEASURED CALIBRATION: the images realization's SCF wall in the δ fit's two per-iteration buckets (H_xc + the ρ sampling) over
//! the dense one's (< 1 = images faster).  Measured 2026-11-19 on the TiO₂ rutile k222 little-group deck (147,600 Becke points, 152 spherical
//! functions, 8 COMPLEX k-blocks, forceComplex), 6 capped iterations, energies equal to 1e-12, rundeck under memsafe:
//!   8 threads: H_xc 109.6 -> 46.8 s, ρ 9.3 -> 42.4 s, sum 118.9 -> 89.2 s = 0.75; wall 3:17 -> 2:32; peak RSS 4.08 -> 1.86 GB
//!   1 thread:  H_xc 197.7 -> 114.3 s, ρ 97.5 -> 97.3 s, sum 295.2 -> 211.6 s = 0.72; wall 9:36 -> 5:43; peak RSS 3.94 -> 2.01 GB
//! (and the setup: Φ tables 107.6 s -> one image record 9.6 s at 1 thread).  The dense H_xc is ONE zgemm (serial at the pinned BLAS
//! thread count), the images one threads over a fixed group partition, which is most of the H_xc gain; the images ρ forward re-forms its
//! rows per (block, spin), which is its 8-thread loss.  The LESS favourable of the two counts is taken.  Scope: COMPLEX blocks only -- a
//! real TRIM block's dense GEMMs are real, unmeasured here -- so a run with real blocks is predicted at 1.0 (no gain claimed).
//! ⚠ THE REGIME it was measured in is 8 complex blocks sharing ONE record.  Its H_xc gain (the threaded partition) does not depend on nk,
//! but nothing at nk = 1 was measured, and there the record shares nothing across k; so the ratio is claimed only from
//! \c kPhiImagesWallRatioMinComplexBlocks complex blocks up, and below that the prediction is 1.0 (no speed claim: the lower peak wins).
//! Controller 2026-11-19: applying it to a single Γ block made auto take images at 4x the dense peak.
//! It moves no number: it feeds the wall column of the [policy] line and the speed side of the auto rule.
inline constexpr double kPhiImagesWallRatio=0.75;
//! The calibration's measured regime (above): the fewest complex blocks the wall ratio is claimed for.
inline constexpr size_t kPhiImagesWallRatioMinComplexBlocks=8;
//! \brief THE JUDGEMENT KNOB (not a measurement): the speed gain the HIGHER-PEAK realization must beat before auto spends the extra peak
//! memory on it.  25 % is where the user's question ("double peak memory for a 5 % speed improvement?  Probably not") puts the bar: a
//! gain the user would notice on a long run.  Revisit with the user, not with a measurement.
inline constexpr double kPhiSpeedGainThreshold=0.25;
//! \brief THE HEADROOM (a judgement, ERI4MemoryPolicy's kERI4WarnFraction is the precedent): the fraction of the run's memory budget a
//! realization's peak may take and still count as fitting comfortably.  The rest of the run (the other terms' tables, the SCF's matrices
//! and history, the collocation scratch) is not predicted here, and on the GPW decks of this box it is of the same order as Φ.
inline constexpr double kPhiPeakHeadroom=0.5;

//! One realization's predicted cost: bytes (peak and time-averaged) and the wall relative to dense.
struct PhiPrediction {double peakBytes=0.0, averageBytes=0.0, wallRelative=1.0;};
//! Dense: the tables fill one block at a time and stay (peak = average = the count).
inline PhiPrediction PredictDense(const BasisSet::PhiFootprint& f) {return {f.denseBytes, f.denseBytes, 1.0};}
//! Is the measured wall ratio claimed for \a f?  Only inside its measured regime: complex blocks only, and at least as many as it was measured on.
inline bool ImagesWallClaimed(const BasisSet::PhiFootprint& f)
{return f.realBlocks==0 && f.complexBlocks>=kPhiImagesWallRatioMinComplexBlocks;}
//! Images: the record stays (average); the build briefly holds its chunks beside the merged record, and every contraction holds its
//! row batches and partial sums beside the record (peak = the larger of the two).
inline PhiPrediction PredictImages(const BasisSet::PhiFootprint& f)
{
    const double peak=std::max(f.imagesBytes+f.imagesBuildBytes, f.imagesBytes+f.imagesWorkBytes);
    return {peak, f.imagesBytes+f.imagesWorkBytes, ImagesWallClaimed(f) ? kPhiImagesWallRatio : 1.0};
}

//! The verdict before anything is reported: the realization, whether a STATED value is peculiar, and why.
struct PhiDecision
{
    BasisSet::PhiRealization realization=BasisSet::PhiRealization::Dense;
    BasisSet::PhiRealization autoPick=BasisSet::PhiRealization::Dense;   //!< what auto picks on these numbers (named in a warning)
    bool        warn=false;       //!< a stated value this policy finds peculiar
    bool        refuse=false;     //!< cannot fit at all (REFUSE ON RESOURCES)
    std::string why;
};

//! \brief THE ONE PLACE the counts, the calibration and the judgement knobs combine.  Pure (no report, no throw): \c XCOrbitalTablesPolicy
//! reports what it returns.  \a budgetBytes: the run's DETERMINISTIC memory budget (the choice and its warnings read it); \a availableBytes:
//! the memory the run may still take right now (only the refusal reads it; negative = the budget).
inline PhiDecision Decide(XCOrbitalTables stated, const BasisSet::PhiFootprint& f, double budgetBytes, double availableBytes=-1.0)
{
    if (availableBytes<0.0) availableBytes=budgetBytes;
    using BasisSet::PhiRealization;
    const PhiPrediction d=PredictDense(f), im=PredictImages(f);
    PhiDecision r;
    if (!f.imagesAvailable)
    {
        r.realization=r.autoPick=PhiRealization::Dense;
        r.warn = stated==XCOrbitalTables::Images;
        r.why  = "a block has no lattice images (a home-cell-only block), so dense tables are the only realization";
        r.refuse = d.peakBytes>availableBytes;
        return r;
    }
    // AUTO: the lower peak, unless the other is faster by more than the threshold AND fits within the headroom.
    const bool imagesLower = im.peakBytes<=d.peakBytes;
    const PhiPrediction& lo = imagesLower ? im : d;
    const PhiPrediction& hi = imagesLower ? d  : im;
    const double gain = lo.wallRelative/hi.wallRelative-1.0;          // the higher-peak one's speed gain over the lower-peak one
    const bool takeHigh = gain>kPhiSpeedGainThreshold && hi.peakBytes<=kPhiPeakHeadroom*budgetBytes;
    r.autoPick = (imagesLower!=takeHigh) ? PhiRealization::Images : PhiRealization::Dense;
    const std::string autoWhy = takeHigh
        ? std::format("the higher-peak {} is {:.0f}% faster (over the {:.0f}% threshold) and fits within {:.0f}% of the memory budget",
                      imagesLower ? "dense" : "images", 100.0*gain, 100.0*kPhiSpeedGainThreshold, 100.0*kPhiPeakHeadroom)
        : std::format("the lower peak ({} {:.2f} GB vs {:.2f} GB){}", imagesLower ? "images" : "dense", lo.peakBytes/1073741824.0,
                      hi.peakBytes/1073741824.0,
                      gain>kPhiSpeedGainThreshold ? std::format("; the other is {:.0f}% faster but would not fit within {:.0f}% of the memory budget",
                                                               100.0*gain, 100.0*kPhiPeakHeadroom)
                                                  : std::format("; the other's speed gain {:.0f}% is under the {:.0f}% threshold",
                                                               100.0*std::max(gain,0.0), 100.0*kPhiSpeedGainThreshold));
    switch (stated)
    {
        case XCOrbitalTables::Auto:
            r.realization=r.autoPick;
            r.why=autoWhy;
            break;
        case XCOrbitalTables::Dense:
            r.realization=PhiRealization::Dense;
            if (d.peakBytes>kPhiPeakHeadroom*budgetBytes)
            {
                r.warn=true;
                r.why=std::format("stated dense: its peak {:.2f} GB is over {:.0f}% of the {:.2f} GB budget (auto would pick {}: {})",
                                  d.peakBytes/1073741824.0, 100.0*kPhiPeakHeadroom, budgetBytes/1073741824.0, NameOf(r.autoPick), autoWhy);
            }
            else r.why="stated dense";
            break;
        case XCOrbitalTables::Images:
            r.realization=PhiRealization::Images;
            if (im.averageBytes>d.averageBytes)
            {
                r.warn=true;
                r.why=std::format("stated images: on {} complex and {} real block(s) the image record ({:.2f} GB) is LARGER than the dense tables "
                                  "({:.2f} GB) -- images pay from about two complex k-blocks (auto would pick {}: {})",
                                  f.complexBlocks, f.realBlocks, im.averageBytes/1073741824.0, d.averageBytes/1073741824.0,
                                  NameOf(r.autoPick), autoWhy);
            }
            else r.why="stated images";
            break;
    }
    r.refuse = (r.realization==PhiRealization::Images ? im.peakBytes : d.peakBytes)>availableBytes;
    return r;
}

//! \brief The policy door the solid setup hands the δ fit's factory (\c PhiRealizationChooser): decides, prints the [policy] line, files the row,
//! and REFUSES ON RESOURCES (throws) when the chosen realization cannot fit at all.  \a budget: the run's deterministic memory budget (the
//! choice); \a available: the memory this run may still take (the refusal).
inline BasisSet::PhiRealization XCOrbitalTablesPolicy(XCOrbitalTables stated, const BasisSet::PhiFootprint& f, const MemoryBudget& budget,
                                                      const AvailableMemory& available)
{
    const PhiDecision dec=Decide(stated, f, budget.bytes, available.bytes);
    const PhiPrediction d=PredictDense(f), im=PredictImages(f);
    const double GB=1073741824.0;
    report::json detail={{"stated", NameOf(stated)}, {"autoPick", NameOf(dec.autoPick)},
                         {"densePeakBytes", d.peakBytes}, {"denseAverageBytes", d.averageBytes}, {"denseWallRelative", d.wallRelative},
                         {"imagesPeakBytes", im.peakBytes}, {"imagesAverageBytes", im.averageBytes}, {"imagesWallRelative", im.wallRelative},
                         {"imagesBytesSampleStride", f.sampleStride}, {"imagesAvailable", f.imagesAvailable},
                         {"complexBlocks", f.complexBlocks}, {"realBlocks", f.realBlocks}, {"points", f.points},
                         {"budgetBytes", budget.bytes}, {"budgetSource", budget.source},
                         {"availableBytes", available.bytes}, {"availableSource", available.source},
                         {"speedGainThreshold", kPhiSpeedGainThreshold}, {"peakHeadroom", kPhiPeakHeadroom},
                         {"imagesWallRatio", kPhiImagesWallRatio}, {"imagesWallRatioMinComplexBlocks", kPhiImagesWallRatioMinComplexBlocks}};
    const double chosenPeak = dec.realization==BasisSet::PhiRealization::Images ? im.peakBytes : d.peakBytes;
    if (dec.refuse)
    {
        const std::string what=std::format("the XC orbital tables need {:.2f} GB at their peak ({}) and {:.2f} GB is available [{}]",
                                           chosenPeak/GB, NameOf(dec.realization), available.bytes/GB, available.source);
        Report("XCOrbitalTables", "refused: the XC orbital tables cannot be held in RAM", Verdict::Resource,
               what+" -- use fewer k-points, a coarser XC mesh, or a machine with more memory", Cost{.memoryBytes=chosenPeak}, detail);
        throw std::runtime_error("REFUSED ON RESOURCES: "+what);
    }
    Report("XCOrbitalTables", std::string("the XC orbital tables are held as ")+NameOf(dec.realization),
           dec.warn ? Verdict::Warn : Verdict::Choose, dec.why, Cost{.memoryBytes=chosenPeak}, detail);
    return dec.realization;
}
//! The door as the δ fit's factory takes it, on this machine's memory budget (the choice) and its free memory (the refusal).
inline BasisSet::PhiRealizationChooser MakeXCOrbitalTablesChooser(XCOrbitalTables stated)
{
    return [stated](const BasisSet::PhiFootprint& f){return XCOrbitalTablesPolicy(stated, f, QueryMemoryBudget(), QueryAvailableMemory());};
}

//! \brief WHETHER A REFERENCE'S XC POINTS (its quadrature and tables) ARE KEPT ACROSS PILOT ROUNDS (hub option B stage 3 (2); controller
//! 2026-12-01, the RAM condition).  The pilot's per-round references audit on Becke rung-up meshes that are the SAME every round while the
//! mesh holds, so keeping them saves their rebuild each round (LiCoO₂ PBE+U k222: 2 x 3 builds of 380k / 306k points) -- but keeping holds
//! up to three meshes' tables at once where today a reference's are freed with it (that run peaked at 6.15 GB on a 6 GB cap).  A stated value
//! WINS; \c auto keeps an entry only when everything held, it included, fits within \c kPhiPeakHeadroom of the run's memory budget.  The
//! run's own entry is always kept (it is not asked).
enum class XCPointsRetention { Auto, Keep, Rebuild };
inline const char* NameOf(XCPointsRetention r)
{
    switch (r) { case XCPointsRetention::Keep: return "keep"; case XCPointsRetention::Rebuild: return "rebuild"; default: return "auto"; }
}
//! The decision, pure: keep when stated, rebuild when stated, else keep iff \a heldBytes (every OTHER entry held) + \a entryBytes fits.
inline bool DecideXCPointsRetention(XCPointsRetention stated, double heldBytes, double entryBytes, double budgetBytes)
{
    if (stated==XCPointsRetention::Keep)    return true;
    if (stated==XCPointsRetention::Rebuild) return false;
    return heldBytes+entryBytes<=kPhiPeakHeadroom*budgetBytes;
}
//! The rule as the run asks it: decides and files the [policy] row (kept / rebuilt, the bytes, the budget).  \a entry names the point set.
inline bool XCPointsRetentionPolicy(XCPointsRetention stated, const std::string& entry, double heldBytes, double entryBytes, const MemoryBudget& budget)
{
    const bool keep=DecideXCPointsRetention(stated, heldBytes, entryBytes, budget.bytes);
    constexpr double GB=1024.0*1024.0*1024.0;
    const std::string why = stated!=XCPointsRetention::Auto
        ? std::string("stated: ")+NameOf(stated)
        : std::format("{:.3f} GB held + {:.3f} GB for this entry {} {:.0f}% of the {:.2f} GB budget", heldBytes/GB, entryBytes/GB,
                      keep ? "fits within" : "exceeds", 100.0*kPhiPeakHeadroom, budget.bytes/GB);
    Report("XCPointsRetention", (keep ? "kept across rounds: " : "rebuilt each round: ")+entry, Verdict::Choose, why,
           Cost{.memoryBytes=heldBytes+entryBytes},
           report::json{{"stated", NameOf(stated)}, {"entry", entry}, {"heldBytes", heldBytes}, {"entryBytes", entryBytes},
                        {"budgetBytes", budget.bytes}, {"budgetSource", budget.source}, {"peakHeadroom", kPhiPeakHeadroom}, {"kept", keep}});
    return keep;
}

//! \brief THE GGA RULE (GGA stage 3, the periodic point route): the shared-Φ IMAGES realization has no gradient yet, so a GGA's δ tables are
//! DENSE -- the Φ tables and the three ∂Φ tables beside them, 4x the dense count.  A stated \c images is refused before this, by the setup
//! (\c RouteSolidGradient); here the dense tables are taken with a WARN AND RUN row carrying the predicted RAM (4x the dense count), and
//! refused on resources when they cannot be held, exactly as \c XCOrbitalTablesPolicy refuses its own pick.
inline BasisSet::PhiRealization GGAOrbitalTablesPolicy(const BasisSet::PhiFootprint& f, const MemoryBudget& budget, const AvailableMemory& available)
{
    constexpr double GB=1024.0*1024.0*1024.0;
    const double bytes=4.0*f.denseBytes;   // Phi + dPhi/dx, dPhi/dy, dPhi/dz
    const report::json detail={{"denseBytes", f.denseBytes}, {"gradientTablesBytes", bytes}, {"complexBlocks", f.complexBlocks},
                               {"realBlocks", f.realBlocks}, {"points", f.points}, {"budgetBytes", budget.bytes},
                               {"availableBytes", available.bytes}, {"availableSource", available.source}};
    if (available.bytes>0.0 && bytes>available.bytes)
    {
        const std::string what=std::format("a GGA's dense XC orbital tables (Phi and its gradient) need {:.2f} GB and {:.2f} GB is available [{}]",
                                           bytes/GB, available.bytes/GB, available.source);
        Report("XCOrbitalTables", "refused: a GGA's XC orbital tables cannot be held in RAM", Verdict::Resource,
               what+" -- use fewer k-points or a coarser XC mesh", Cost{.memoryBytes=bytes}, detail);
        throw std::runtime_error("REFUSED ON RESOURCES: "+what);
    }
    Report("XCOrbitalTables", "the XC orbital tables are held as dense (a GGA: Phi and its gradient)", Verdict::Warn,
           "the shared-image realization has no gradient tables yet (GGA stage 3), so a GGA takes the dense Phi with its three gradient "
           "tables beside it: 4x the dense count", Cost{.memoryBytes=bytes}, detail);
    return BasisSet::PhiRealization::Dense;
}
inline BasisSet::PhiRealizationChooser MakeGGAOrbitalTablesChooser()
{
    return [](const BasisSet::PhiFootprint& f){return GGAOrbitalTablesPolicy(f, QueryMemoryBudget(), QueryAvailableMemory());};
}

} // namespace qchem::policy
