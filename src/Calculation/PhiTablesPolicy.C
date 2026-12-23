// File: Calculation/PhiTablesPolicy.C  How the δ fit holds its per-k orbital tables on the XC mesh: a memory-vs-speed choice, made at setup.
//! \file Calculation/PhiTablesPolicy.C
//! \brief How the δ fit holds its per-k orbital tables on the XC mesh: a memory-vs-speed choice, made at setup.
//! \ingroup qchem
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
//! what the refusal reads (negative = the budget): the run's CEILING, RAM room + swap (\c ResourceRoom::Ceiling, user ruling 2026-12-12; until
//! then the LIVE figure, which refused CoO2's arms on a box with 16 GB of swap: "8.02 GB available").  The choice stays on RAM: a
//! realization that runs at swap speed is the wrong pick (controller, the memory-policy list).
//! \brief The bytes realization \a r would ADD to what the run holds: its peak less what the run's store already holds of it (reused, not
//! built; \c PhiFootprint::denseHeldBytes).  The refusal and the swap warning read it; the auto pick compares the full peaks (a realization's
//! speed does not depend on what is already built).
inline double NewPhiBytes(const BasisSet::PhiFootprint& f, BasisSet::PhiRealization r, double peakBytes)
{
    const double held = r==BasisSet::PhiRealization::Images ? f.imagesHeldBytes : f.denseHeldBytes;
    return std::max(0.0, peakBytes-held);
}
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
        r.refuse = NewPhiBytes(f, PhiRealization::Dense, d.peakBytes)>availableBytes;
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
    r.refuse = NewPhiBytes(f, r.realization, r.realization==PhiRealization::Images ? im.peakBytes : d.peakBytes)>availableBytes;
    return r;
}

//! \brief The policy door the solid setup hands the δ fit's factory (\c PhiRealizationChooser): decides, prints the [policy] line, files the row,
//! and REFUSES ON RESOURCES (throws) when the chosen realization cannot fit at all.  \a budget: the run's deterministic memory budget (the
//! choice); \a available: the memory this run may still take (the refusal).
//! \brief A GGA's tables (lane S 2026-12-01): \f$\Phi\f$ and its three \f$\partial_a\Phi\f$ beside it, in the SAME realization, so every byte
//! count of the footprint is 4x.  Dense: a COUNT (each \f$\partial_a\Phi\f$ is npts x n like \f$\Phi\f$).  Images: an ESTIMATE, each direction's
//! record taken at the value record's size (its entries are the value's images and reach screens; a component that is exactly 0 is
//! dropped, so the gradient records are at most that).  The build and per-contraction working sets carry the three batches too.
inline BasisSet::PhiFootprint WithGradientTables(BasisSet::PhiFootprint f)
{
    constexpr double kTables=4.0;   // Phi + dPhi/dx, dPhi/dy, dPhi/dz
    f.denseBytes*=kTables; f.imagesBytes*=kTables; f.imagesBuildBytes*=kTables; f.imagesWorkBytes*=kTables;
    return f;
}
inline BasisSet::PhiRealization XCOrbitalTablesPolicy(XCOrbitalTables stated, const BasisSet::PhiFootprint& f0, const MemoryBudget& budget,
                                                      const ResourceRoom& room, bool gradientTables=false)
{
    const BasisSet::PhiFootprint f = gradientTables ? WithGradientTables(f0) : f0;
    const PhiDecision dec=Decide(stated, f, budget.bytes, room.Ceiling());
    const PhiPrediction d=PredictDense(f), im=PredictImages(f);
    const double GB=1073741824.0;
    report::json detail={{"stated", NameOf(stated)}, {"autoPick", NameOf(dec.autoPick)},
                         {"densePeakBytes", d.peakBytes}, {"denseAverageBytes", d.averageBytes}, {"denseWallRelative", d.wallRelative},
                         {"imagesPeakBytes", im.peakBytes}, {"imagesAverageBytes", im.averageBytes}, {"imagesWallRelative", im.wallRelative},
                         {"imagesBytesSampleStride", f.sampleStride}, {"imagesAvailable", f.imagesAvailable},
                         {"complexBlocks", f.complexBlocks}, {"realBlocks", f.realBlocks}, {"points", f.points},
                         {"budgetBytes", budget.bytes}, {"budgetSource", budget.source},
                         {"ceilingBytes", room.Ceiling()}, {"fixedRoomBytes", room.Fixed()}, {"swapBytes", room.swap.bytes},
                         {"swapSource", room.swap.source}, {"liveBytes", room.live.bytes}, {"liveSource", room.live.source},
                         {"speedGainThreshold", kPhiSpeedGainThreshold}, {"peakHeadroom", kPhiPeakHeadroom},
                         {"imagesWallRatio", kPhiImagesWallRatio}, {"imagesWallRatioMinComplexBlocks", kPhiImagesWallRatioMinComplexBlocks},
                         {"gradientTables", gradientTables}};
    const std::string tables = gradientTables ? "the XC orbital tables (a GGA: Phi and its three gradient tables)" : "the XC orbital tables";
    const double chosenPeak = dec.realization==BasisSet::PhiRealization::Images ? im.peakBytes : d.peakBytes;
    const double newBytes   = NewPhiBytes(f, dec.realization, chosenPeak);   // what is not already held in the run's store
    detail["denseHeldBytes"]=f.denseHeldBytes; detail["imagesHeldBytes"]=f.imagesHeldBytes; detail["newBytes"]=newBytes;
    if (dec.refuse)
    {
        const std::string what=std::format("{} need {:.2f} GB more at their peak ({}; {:.2f} GB, of which the run's store already holds {:.2f}) "
                                           "and RAM + swap holds {:.2f} GB [{}]", tables, newBytes/GB, NameOf(dec.realization), chosenPeak/GB,
                                           (chosenPeak-newBytes)/GB, room.Ceiling()/GB, DescribeRoom(room));
        Report("XCOrbitalTables", "refused: the XC orbital tables cannot be held in RAM + swap", Verdict::Resource,
               what+" -- use fewer k-points, a coarser XC mesh, or a machine with more memory", Cost{.memoryBytes=chosenPeak}, detail);
        throw std::runtime_error("REFUSED ON RESOURCES: "+what);
    }
    const SwapExpectation swap=ExpectSwap(newBytes, room);
    detail["expectedSwapBytes"]=swap.bytes; detail["swapShare"]=swap.share;
    if (swap.Swaps()) std::cout<<"[XC orbital tables] WARNING (expected to swap): "<<tables<<" peak at "<<std::format("{:.2f}", chosenPeak/GB)<<" GB; "<<swap.line<<std::endl;
    Report("XCOrbitalTables", tables+" are held as "+NameOf(dec.realization)+(swap.Swaps() ? ", partly on the swap" : ""),
           dec.warn || swap.Swaps() ? Verdict::Warn : Verdict::Choose, dec.why+(swap.Swaps() ? "; "+swap.line : std::string()),
           Cost{.memoryBytes=chosenPeak}, detail);
    return dec.realization;
}
//! The door as the δ fit's factory takes it, on this machine's memory budget (the choice) and its RAM + swap (the refusal).
inline BasisSet::PhiRealizationChooser MakeXCOrbitalTablesChooser(XCOrbitalTables stated)
{
    return [stated](const BasisSet::PhiFootprint& f){return XCOrbitalTablesPolicy(stated, f, QueryMemoryBudget(), QueryResourceRoom());};
}

//! \brief WHETHER A REFERENCE'S XC POINTS (its quadrature and tables) ARE KEPT ACROSS PILOT ROUNDS (hub option B stage 3 (2); controller
//! 2026-12-01, the RAM condition).  The pilot's per-round references audit on Becke rung-up meshes that are the SAME every round while the
//! mesh holds, so keeping them saves their rebuild each round (LiCoO₂ PBE+U k222: 2 x 3 builds of 380k / 306k points) -- but keeping holds
//! up to three meshes' tables at once where today a reference's are freed with it (that run peaked at 6.15 GB on a 6 GB cap).  A stated value
//! WINS.  \c auto reads the ONE LEDGER every reference door reads (OpenWork row 287, controller 2026-12-16; user's memory ruling: refuse only
//! beyond RAM + swap, WARN AND RUN between): the run's \c ResourceRoom, whose own bytes already include every point set held.  A retained set
//! is a CACHE: kept while the run sits inside its RAM room (\c Fixed() > 0, so the cache never lives on the swap), and RELEASED before any
//! reference that would otherwise swap (\c ReleaseRetainedForReference, applied in the facade's one admission door).  Until 2026-12-16 \c auto
//! judged 50% of a separate memory budget while the admission judged the RAM room, and subtracted the retained sets as the run's own: LiCoO2's
//! climb read 13.0 GB of "own" against 5.8 GB at the preflight (cloud 20261212-184558).  The run's own entry is always kept (it is not asked).
enum class XCPointsRetention { Auto, Keep, Rebuild };
inline const char* NameOf(XCPointsRetention r)
{
    switch (r) { case XCPointsRetention::Keep: return "keep"; case XCPointsRetention::Rebuild: return "rebuild"; default: return "auto"; }
}
//! The decision, pure: keep when stated, rebuild when stated, else keep iff the run (every point set it holds counted in \a room's own bytes)
//! still sits inside its RAM room.
inline bool DecideXCPointsRetention(XCPointsRetention stated, const ResourceRoom& room)
{
    if (stated==XCPointsRetention::Keep)    return true;
    if (stated==XCPointsRetention::Rebuild) return false;
    return room.Fixed()>0.0;
}
//! The rule as the run asks it: decides and files the [policy] row (kept / rebuilt, the bytes, the budget).  \a entry names the point set.
inline bool XCPointsRetentionPolicy(XCPointsRetention stated, const std::string& entry, double heldBytes, double entryBytes, const ResourceRoom& room)
{
    const bool keep=DecideXCPointsRetention(stated, room);
    constexpr double GB=1.0e9;   // decimal GB, as DescribeRoom prints the room beside it
    const std::string why = stated!=XCPointsRetention::Auto
        ? std::string("stated: ")+NameOf(stated)
        : std::format("{:.3f} GB held + {:.3f} GB for this entry: the run {} its RAM room ({:.2f} GB left; {}); a kept set is a cache, released "
                      "before any reference that would swap", heldBytes/GB, entryBytes/GB, keep ? "sits inside" : "is beyond",
                      room.Fixed()/GB, DescribeRoom(room));
    Report("XCPointsRetention", (keep ? "kept across rounds: " : "rebuilt each round: ")+entry, Verdict::Choose, why,
           Cost{.memoryBytes=heldBytes+entryBytes},
           report::json{{"stated", NameOf(stated)}, {"entry", entry}, {"heldBytes", heldBytes}, {"entryBytes", entryBytes},
                        {"ramRoomBytes", room.Fixed()}, {"ownBytes", room.ownBytes}, {"limitBytes", room.limit.bytes}, {"kept", keep}});
    return keep;
}

//! \brief RELEASE ON DEMAND (controller 2026-12-12, measured on LiCoO2's day-23 box; every reference door since 2026-12-16, OpenWork row 287):
//! the point sets retention KEPT across rounds are reused there (x + 8 + L65 and the ball x 2 reference, handed in "not rebuilt" in every later
//! round), so they stay -- until a reference would otherwise RUN ON THE SWAP.  Then they are released first (a cache gives way to a measurement) and rebuilt next round if
//! room allows.  LiCoO2 U0: L77 (estimate 19.7 GB) beside 7.8 GB retained in a 16.4 GB RAM room swapped 3.3 GB; released, it fits.  True
//! when \a estimateBytes swaps in \a room and \a retainedBytes are held; the swap it leaves is ExpectSwap on the room plus them.
inline bool ReleaseRetainedForReference(double estimateBytes, const ResourceRoom& room, double retainedBytes)
{
    return retainedBytes>0.0 && ExpectSwap(estimateBytes, room).Swaps();
}

//! The door for a GGA: the same judgement on the 4x footprint (\c WithGradientTables), a stated value honoured as for an LDA.
inline BasisSet::PhiRealizationChooser MakeGGAOrbitalTablesChooser(XCOrbitalTables stated)
{
    return [stated](const BasisSet::PhiFootprint& f){return XCOrbitalTablesPolicy(stated, f, QueryMemoryBudget(), QueryResourceRoom(), true);};
}

} // namespace qchem::policy
