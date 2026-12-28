// File: src/Calculation/Imp/GeometryOptimizer.C  The bodies of qchem.GeometryOptimizer (CleanCode D-BODIES-TU-LOCAL: the interface holds declarations only, its anonymous-namespace helpers stay TU-local here).
module qchem.GeometryOptimizer;
import std.compat;
import qchem.PotentialEnergySurface;   // the surface it drives, PESGeometry, PESFailure
import qchem.Optimize;                 // the cost faces, the stepper, Minimize, BFGS-RFO
import qchem.Types;                    // rvec_t, rmat_t, rvec3_t, rmat3d_t
import qchem.Blaze;                           // eigen
import qchem.Reporting;                       // the point's SCF iterations, into the minimizer's row
import qchem.Timing;      // the timing ledger
import qchem.Policy;                          // the Auto algorithm choice reports itself

namespace qchem
{

namespace
{
double  Comp(const rvec3_t& v, size_t k) {return k==0 ? v.x : k==1 ? v.y : v.z;}
rvec3_t Unit(size_t k)                   {return rvec3_t(k==0, k==1, k==2);}
double  Norm(const rvec_t& v)            {return blazem::norm(v);}
double  Dot(const rvec_t& a, const rvec_t& b) {return blazem::dot(a, b);}
}

//------------------------------------------------------------------------------------------------------------------------------------
// CartesianMap

CartesianMap::CartesianMap(const PESGeometry& reference, External external, std::vector<SymmetryOperation> ops, double symTol)
    : itsRef(reference), itsExternal(external), itsOps(std::move(ops))
{
    if (itsRef.R.empty()) throw std::invalid_argument("CartesianMap: the reference has no atoms");
    if (itsRef.cell)      throw std::invalid_argument("CartesianMap: the reference carries a cell -- a solid maps through WyckoffMap");
    for (size_t k=0;k<itsOps.size();++k)
        if (itsOps[k].perm.size()!=itsRef.R.size())
            throw std::invalid_argument("CartesianMap: operation "+std::to_string(k)+" permutes "+std::to_string(itsOps[k].perm.size())+" atoms, the reference has "
                                        +std::to_string(itsRef.R.size()));
    if (const double a=Asymmetry(Start()); a>symTol)
        throw std::invalid_argument("CartesianMap: the reference is not symmetric under the stated operations (off by "+std::to_string(a)+" bohr)");
}

rvec_t CartesianMap::Start() const
{
    rvec_t q(Dimension());
    for (size_t a=0;a<itsRef.R.size();++a) for (size_t k=0;k<3;++k) q[3*a+k]=Comp(itsRef.R[a], k);
    return q;
}

PESGeometry CartesianMap::At(const rvec_t& q) const
{
    if (q.size()!=Dimension()) throw std::invalid_argument("CartesianMap::At: q has "+std::to_string(q.size())+" entries for "+std::to_string(Dimension()));
    PESGeometry g=itsRef;
    for (size_t a=0;a<g.R.size();++a) g.R[a]=rvec3_t(q[3*a], q[3*a+1], q[3*a+2]);
    return g;
}

rvec_t CartesianMap::Gradient(const rvec_t&, const PESPoint& point) const
{
    if (!point.forces) throw std::invalid_argument("CartesianMap::Gradient: the point carries no forces");
    const std::vector<rvec3_t>& forces=*point.forces;
    if (forces.size()!=itsRef.R.size()) throw std::invalid_argument("CartesianMap::Gradient: "+std::to_string(forces.size())+" forces for "
                                                                    +std::to_string(itsRef.R.size())+" atoms");
    rvec_t g(Dimension());
    for (size_t a=0;a<forces.size();++a) for (size_t k=0;k<3;++k) g[3*a+k]=-Comp(forces[a], k);
    return g;
}

double CartesianMap::Asymmetry(const rvec_t& q) const
{
    double worst=0.0;
    const PESGeometry g=At(q);
    for (const auto& op : itsOps)
        for (size_t a=0;a<g.R.size();++a) worst=std::max(worst, norm(op.rotation*g.R[a]-g.R[op.perm[a]]));
    return worst;
}

rvec_t CartesianMap::Project(const rvec_t& q, const rvec_t& v) const
{
    const size_t n=itsRef.R.size();
    rvec_t out=v;
    if (!itsOps.empty())   // the totally symmetric part: (1/|G|) Σ_g g·v, with g moving atom a's displacement to atom perm[a]
    {
        rvec_t s(out.size(), 0.0);
        for (const auto& op : itsOps)
            for (size_t a=0;a<n;++a)
            {
                const rvec3_t d=op.rotation*rvec3_t(out[3*a], out[3*a+1], out[3*a+2]);
                for (size_t k=0;k<3;++k) s[3*op.perm[a]+k]+=Comp(d, k);
            }
        out=s/double(itsOps.size());
    }
    if (itsExternal==External::Rigid && n>1)
    {
        // The rigid modes at q: three translations, three rotations about the centroid; Gram-Schmidt drops the null one of a linear molecule.
        const PESGeometry g=At(q);
        rvec3_t c(0,0,0); for (const auto& r : g.R) c+=r; c/=double(n);
        std::vector<rvec_t> modes;
        for (size_t k=0;k<3;++k)
        {
            rvec_t t(3*n, 0.0); for (size_t a=0;a<n;++a) t[3*a+k]=1.0;
            modes.push_back(t);
            const rvec3_t axis=Unit(k);
            rvec_t r(3*n, 0.0);
            for (size_t a=0;a<n;++a) { const rvec3_t d=Cross(axis, g.R[a]-c); for (size_t j=0;j<3;++j) r[3*a+j]=Comp(d, j); }
            modes.push_back(r);
        }
        std::vector<rvec_t> basis;
        for (rvec_t m : modes)
        {
            for (const auto& b : basis) m-=Dot(b, m)*b;
            const double l=Norm(m);
            if (l>1e-8*std::sqrt(double(n))) basis.push_back(m/l);
        }
        for (const auto& b : basis) out-=Dot(b, out)*b;
    }
    return out;
}

//------------------------------------------------------------------------------------------------------------------------------------
// OptimizerOptions

OptimizerOptions OptimizerOptions::FromEps(double eps, const ForceThresholdCalibration& cal)
{
    if (!(eps>0.0)) throw std::invalid_argument("OptimizerOptions::FromEps: eps must be > 0");
    OptimizerOptions o;
    o.maxGradient =cal.ForceThreshold(eps);
    o.rmsGradient =o.maxGradient*(2.0/3.0);
    o.maxStep     =o.maxGradient*4.0;
    o.energyChange=eps;
    o.energyNoise =eps;
    return o;
}

Optimize::GradientStepValue OptimizerOptions::Rule() const
{
    return Optimize::GradientStepValue(maxGradient, rmsGradient, maxStep, energyChange, maxSteps);
}

//------------------------------------------------------------------------------------------------------------------------------------
// PESCost

PESCost::PESCost(PotentialEnergySurface& surface, const CoordinateMap& map, double energyNoise, double atomCurvature)
    : itsSurface(surface), itsMap(map), itsNoise(energyNoise), itsAtomCurvature(atomCurvature)
{
    if (!(itsNoise>=0.0))        throw std::invalid_argument("PESCost: the energy noise must be >= 0");
    if (!(itsAtomCurvature>0.0)) throw std::invalid_argument("PESCost: the atom curvature must be > 0");
}

Outcome<Optimize::CostValue, PESFailure> PESCost::EvaluateTyped(const rvec_t& q, const Optimize::Want&)
{
    using O=Outcome<Optimize::CostValue, PESFailure>;
    // ONE ROW PER EVALUATION (the caller sets the context): the point writes its own records one level in -- its SCF's result (with its
    // iterations, under `scf.result`) and its timing -- where at the run's root every evaluation overwrote the previous one.
    const report::Row row("geometryPoints");
    const PESGeometry geo=itsMap.At(q);
    const PESRequest want=itsMap.PointRequest();
    auto p=itsSurface.ConvergeAt(geo.cell, geo.R, want);
    if (!p) return O::Fail(p.Error());
    if (want.forces && !p->forces) return O::Fail(PESFailure{PESFailure::Why::NoGradient, "the surface returned no forces for a forces request", std::nullopt});
    if (want.stress && !p->stress) return O::Fail(PESFailure{PESFailure::Why::NoGradient, "the surface returned no stress for a stress request", std::nullopt});
    return O::Ok(Optimize::CostValue{p->energy, itsMap.Gradient(q, *p)});
}

// itsNoise bounds the difference of TWO points; the face bounds ONE, and the minimizer adds two of them.
double PESCost::Noise(const rvec_t&, double value) const {return std::max(0.5*itsNoise, Optimize::RoundoffNoise(value));}

//------------------------------------------------------------------------------------------------------------------------------------
// GeometryOptimizer

namespace
{
//! THE FACTORY for the default stepper, with the \c Auto policy.
std::unique_ptr<Optimize::Stepper> MakeStepper(const OptimizerOptions& o, size_t n)
{
    using A=OptimizerOptions::Algorithm;
    A a=o.algorithm;
    if (a==A::Auto)
    {
        a = n<=kDenseStepperMaxDimension ? A::BFGS_RFO : A::L_BFGS;
        policy::Report("GeometryOptimizer.Algorithm", a==A::BFGS_RFO ? "BFGS-RFO" : "L-BFGS", policy::Verdict::Choose,
                       std::to_string(n)+" parameters "+(a==A::BFGS_RFO ? "<=" : ">")+" "+std::to_string(kDenseStepperMaxDimension)
                       +": BFGS-RFO diagonalises a dense step-space projector every step, O(n³)");
    }
    if (a==A::BFGS_RFO)
    {
        Optimize::BFGS_RFO::Options b; b.trust=o.trust; b.initialCurvature=o.initialCurvature;
        return std::make_unique<Optimize::BFGS_RFO>(b);
    }
    Optimize::L_BFGS::Options l; l.trust=o.trust; l.initialCurvature=o.initialCurvature; l.memory=o.memory;
    return std::make_unique<Optimize::L_BFGS>(l);
}
}

GeometryOptimizer::GeometryOptimizer(PotentialEnergySurface& surface, const CoordinateMap& map, const OptimizerOptions& options)
    : GeometryOptimizer(surface, map, options, MakeStepper(options, map.Dimension())) {}

GeometryOptimizer::GeometryOptimizer(PotentialEnergySurface& surface, const CoordinateMap& map, const OptimizerOptions& options,
                                     std::unique_ptr<Optimize::Stepper> stepper)
    : itsCost(surface, map, options.energyNoise, options.initialCurvature), itsMap(map), itsOpts(options), itsStepper(std::move(stepper))
{
    if (!itsStepper) throw std::invalid_argument("GeometryOptimizer: no stepper");
}

Outcome<OptimizedGeometry, OptimizeFailure> GeometryOptimizer::Run()
{
    using O=Outcome<OptimizedGeometry, OptimizeFailure>;
    const rvec_t start=itsMap.Start();
    if (start.size()!=itsMap.Dimension())
        throw std::logic_error("GeometryOptimizer: the map's start has "+std::to_string(start.size())+" coordinates for its dimension "+std::to_string(itsMap.Dimension()));
    // THE RUN'S TOTAL beside each point's own breakdown (user 2026-11-22): every evaluation's point reports itself into its row; this is
    // the sum over them and the optimizer's own work, written at the run's level and printed, however the run ends.
    struct RunTiming { report::TimingWindow w{"geometry run total", /*driver*/true, policy::RunTimingGroups()}; ~RunTiming() { w.Report(); } } timing;
    auto r=Optimize::Minimize(itsCost, *itsStepper, itsOpts.Rule(), start);
    if (!r) return O::Fail(r.Error());
    OptimizedGeometry g;
    static_cast<Optimize::Minimum&>(g)=r.TakeValue();
    g.geometry=itsMap.At(g.q);
    return O::Ok(std::move(g));
}

std::optional<Optimize::CarriedCurvature> GeometryOptimizer::Carried() const
{
    if (const auto* c=dynamic_cast<const Optimize::CurvatureCarrier*>(itsStepper.get())) return c->Carried();
    return std::nullopt;
}
bool GeometryOptimizer::Seed(const Optimize::CarriedCurvature& carried)
{
    auto* c=dynamic_cast<Optimize::CurvatureCarrier*>(itsStepper.get());
    if (c) c->Seed(carried);
    return c!=nullptr;
}
bool GeometryOptimizer::CurvatureWasSeeded() const
{
    const auto* c=dynamic_cast<const Optimize::CurvatureCarrier*>(itsStepper.get());
    return c && c->Seeded();
}

} // namespace qchem
