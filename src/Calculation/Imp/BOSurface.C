// File: Calculation/Imp/BOSurface.C  The Born-Oppenheimer driver's loop, written once (V-PES-ISP step 3.5); instantiated for the solid and
// the molecule at the end of this file.
module qchem.BOSurface;
import std.compat;
import qchem.Reporting;              // report::Set (the point's row), report::TimingWindow (its breakdown)
import qchem.Timing;      // the timing ledger
import qchem.Policy;      // policy::RunTimingGroups: the totals a point's timing window sums
import qchem.FormatGuard;   // FormatGuard
import qchem.SolidCalculation;       // SolidCalculation, SolidGeometryModel: the solid's instantiation
import qchem.MoleculeCalculation;    // MoleculeCalculation, MoleculeGeometryModel: the molecule's
import qchem.SolidGeometryModel;
import qchem.MoleculeGeometryModel;

namespace qchem
{

template <class Model, class Calc> tBOSurface<Model,Calc>::tBOSurface(std::unique_ptr<Model> model, std::vector<SCFStage> schedule,
                                                                      Observer onIteration)
    : itsModel(std::move(model)), itsSchedule(std::move(schedule)), itsObserver(std::move(onIteration))
{
    if (!itsModel) throw std::invalid_argument("qchem::tBOSurface: no model");
    if (itsSchedule.empty())
        throw std::invalid_argument("qchem::tBOSurface ("+itsModel->Kind()+"): an EMPTY schedule has no meaning -- pass at least one stage.");
}

template <class Model, class Calc> tBOSurface<Model,Calc>::~tBOSurface() = default;

template <class Model, class Calc> void tBOSurface<Model,Calc>::AdoptConverged(std::unique_ptr<Calc> converged)
{
    if (!converged) throw std::invalid_argument("qchem::tBOSurface ("+itsModel->Kind()+"): no converged run to adopt");
    if (!converged->Result())
        throw std::invalid_argument("qchem::tBOSurface ("+itsModel->Kind()+"): the run to adopt has not converged -- it would seed the "
                                    "next point with a density that is not one");
    Control(converged->GetControl());   // the adopted run's control reaches every later point (the deck's relax: rundeck's runctl)
    const PESGeometry ref=itsModel->Reference();
    itsHeld=std::make_unique<Held>(Held{.calc=std::move(converged), .A=ref.cell, .R=ref.R});
    itsLastSizing="piloted";   // the adopted run's own pilot
    itsPointsRun=1;
}

template <class Model, class Calc> PESGeometry tBOSurface<Model,Calc>::Reference() const {return itsModel->Reference();}

template <class Model, class Calc> Outcome<PESPoint, PESFailure> tBOSurface<Model,Calc>::ConvergeAt(const std::optional<rmat3d_t>& cell,
                                                                                                    const std::vector<rvec3_t>& R,
                                                                                                    const PESRequest& want)
{
    using O=Outcome<PESPoint, PESFailure>;
    using Why=PESFailure::Why;
    itsModel->CheckGeometry(cell, R);   // a geometry the model cannot take (the wrong count, a cell where there is none): THROWS
    if (want.stress && !cell) return O::Fail({Why::NoGradient, "stress: a "+itsModel->Kind()+" has no cell to strain"});
    // THE POINT'S TIMING BREAKDOWN (user 2026-11-22): build + SCF + forces + stress of THIS point, written one level into the row the
    // caller opened for it and printed, however the point ends.  A driver window: the point's calculation does not print its own.
    size_t pointIterations=0;
    struct PointTiming
    {
        report::TimingWindow w; const size_t& it;
        ~PointTiming() { w.Report(it); }
    } timing{report::TimingWindow((itsModel->Setup()->opts.label.empty() ? itsModel->Kind() : itsModel->Setup()->opts.label)
                                  +" point "+std::to_string(++itsPointsRun), /*driver*/true, policy::RunTimingGroups()), pointIterations};

    // FORCES: the point's own Hamiltonian names what it lacks (GeometryOptimizationPlan §13), and NO SCF is spent finding out: the term
    // set is the SETUP's, the same at every point, so a surface that already holds a point asks THAT one here; the first point is built
    // up to its Hamiltonian, asked, and discarded (below).  STRESS the same way, through the virials.
    auto missing=[](const char* what, const char* gradient, const std::vector<std::string>& names)
    {
        std::string why=std::string(what)+": these cannot give their "+gradient+" gradient yet (Hamiltonian::"
                        +(std::string(what)=="forces" ? "MissingdE_dR" : "MissingdE_dε")+"):";
        for (const auto& m : names) why+="\n    "+m;
        return O::Fail({Why::NoGradient, why});
    };
    if (want.forces && itsHeld)
        if (auto m=itsHeld->calc->MissingdE_dR(); !m.empty()) return missing("forces", "geometry", m);
    if (want.stress && itsHeld)
        if (auto m=itsHeld->calc->MissingdE_dε(); !m.empty()) return missing("stress", "cell", m);

    auto answer=[&](const Calc& c, const auto& out, size_t iterations)
    {
        PESPoint p{.energy=out.Energy(), .forces={}, .iterations=iterations};
        if (want.forces)
        {
            const rvec3vec_t F=c.MakeForces();
            std::vector<rvec3_t> f(F.size());
            for (size_t a=0;a<F.size();a++) f[a]=F[a];
            p.forces=std::move(f);
        }
        if (want.stress) p.stress=c.MakeStress();
        return p;
    };
    // THE HELD POINT'S OWN GEOMETRY is answered from it, no SCF re-run: same setup, same schedule, same geometry, so the same point (an
    // adopted run's reference, or a driver re-asking the incumbent).  Exact equality: a geometry that moved by roundoff is a new point.
    if (itsHeld && itsHeld->A==cell && itsHeld->R==R)
        if (auto held=itsHeld->calc->Result())
        {
            report::Set("heldPoint", true);   // the row says it re-answered (no build, no SCF)
            return O::Ok(answer(*itsHeld->calc, *held, 0));
        }

    // THE POINT'S GEOMETRY (the MODEL's): the cell under the model's rule, the imposed group kept, the basis at R.
    auto at=itsModel->At(cell, R);
    if (!at) return O::Fail(at.Error());

    // THE CARRY (V-PES-ISP step 5b; user 2026-12-18, "1. yes, MoveOnto"): the previous point's density is not copied out, it MOVES
    // ITSELF onto the next point's basis.  The previous point hands it over and drops its graph FIRST (ReleaseForMove: iterator,
    // Hamiltonian, accelerator), so the next point's Hamiltonian is never built beside its own; its basis lives until the move.
    std::unique_ptr<typename Calc::cd_t> moving;
    std::unique_ptr<Calc> previous;   // the previous point, its graph down: only its basis is still read (by moving's blocks)
    double dmax=0.0;
    if (itsHeld)
    {
        for (size_t i=0;i<R.size();i++) dmax=std::max(dmax, norm(R[i]-itsHeld->R[i]));
        moving=itsHeld->calc->ReleaseForMove();
        previous=std::move(itsHeld->calc);
    }
    itsHeld.reset();
    // THE START RULE (ConvergeFrom's): a cold point starts on the first stage, a carried one on the last.
    const SCFParams& start = moving ? itsSchedule.back().params : itsSchedule.front().params;
    std::unique_ptr<Calc> point=Calc::MakePoint(*itsModel, *at, start, itsObserver, GetControl());
    // unconverged when it names a gap: never held, so it never seeds the next point
    if (want.forces)
        if (auto m=point->MissingdE_dR(); !m.empty()) return missing("forces", "geometry", m);
    if (want.stress)
        if (auto m=point->MissingdE_dε(); !m.empty()) return missing("stress", "cell", m);
    // THE MOVE, onto the point's FINAL basis: after its Hamiltonian, because that build may raise a raster and rebuild the basis (the
    // solid's quotient-range audit).  REFUSED (a symmetry-changing move; the model keeps an imposed group, so this is a guard): the point
    // starts cold, and its row says why.
    std::optional<typename Calc::GeometryCarry> carry;
    if (moving)
    {
        const CarryRule rule=itsModel->DensityCarry();
        if (auto moved=point->MoveOntoThisBasis(*moving, rule))
            carry=typename Calc::GeometryCarry{.density=std::move(moving), .displacement=dmax, .rule=rule};
        else
        {
            report::Set("carryRefused", moved.Error().why);
            qchem::FormatGuard keep(std::cout);
            std::cout<<"["<<itsModel->Kind()<<" session] the previous point's density cannot move onto this point's basis ("
                     <<moved.Error().why<<"): this point starts from the seed"<<std::endl;
            moving.reset();
        }
    }
    previous.reset();   // nothing reads the previous point's basis now
    point->ConvergeFrom(std::move(carry), itsSchedule);
    itsHeld=std::make_unique<Held>(Held{.calc=std::move(point), .A=cell, .R=R});

    auto out=itsHeld->calc->Result();
    if (!out) return O::Fail({Why::SCF, out.Error().details, out.Error()});
    // THE SIZING IS FROZEN at the first converged point (C2 step 3; §2 rule 4): every later point samples on what this one's pilot settled,
    // as it runs on the basis the setup froze -- a size re-decided per point would make the surface jump.
    itsLastSizing = itsModel->SizingFrozen() ? "frozen" : "piloted";
    report::Set(itsModel->SizingKey(), itsLastSizing);   // what this point paid (lane H, relax item 5)
    if (!itsModel->SizingFrozen()) itsModel->AdoptSizing(itsHeld->calc->SizedSetup());
    PESPoint p=answer(*itsHeld->calc, *out, out->IterationCount());
    pointIterations=p.iterations;
    return O::Ok(std::move(p));
}

template class tBOSurface<SolidGeometryModel,    SolidCalculation>;      // SolidSession
template class tBOSurface<MoleculeGeometryModel, MoleculeCalculation>;   // MoleculeSession

} //namespace qchem
