// File: ChargeDensity/Imp/NumericCD.C  Superposition-of-atomic-densities DFT seed (impl).
module;
#include <cassert>

module qchem.ChargeDensity.NumericCD;
import std.compat;
import qchem.Blaze;                        // rvec3_t vector arithmetic (Gradient accumulation) + rvec_t
import qchem.Parallel;                      // OuterFor

namespace qchem::ChargeDensity
{

NumericCD::NumericCD(double totalCharge, std::shared_ptr<const qcMesh::Mesh> quadrature)
    : itsQuadrature(std::move(quadrature)), itsCharge(totalCharge), itsVersion(NextDensityVersion())   // shared global clock (no cross-kind collisions)
{
    // An EMPTY channel is a density (a one-electron doublet's minority channel: H, Na q1); a negative or non-finite count is not, and no
    // caller can act on one (the seed computed it), so it throws -- an assert would be dead in Release (D-SEED-EMPTY-CHANNEL, 2026-11-23).
    if (!(totalCharge>=0.0) || totalCharge==std::numeric_limits<double>::infinity())
        throw std::logic_error("NumericCD: a channel's electron count must be finite and >= 0, got "+std::to_string(totalCharge));
    if (!itsQuadrature || itsQuadrature->size()==0)
        throw std::logic_error("NumericCD: a matrix-free seed needs the quadrature it integrates itself on (it is only a function on space)");
}

//! The superposition's electrostatic potential as a function on space, for the quadrature.  A view, alive for one CoulombWith.
class AtomPotentials : public virtual ScalarFunction<double>
{
public:
    AtomPotentials(const std::vector<std::shared_ptr<const DensityWithPotential>>& atoms, double scale) : itsAtoms(atoms), itsScale(scale) {}
    virtual double operator()(const rvec3_t& r) const override
    {
        double V=0;
        for (const auto& a : itsAtoms) V+=a->Potential(r);
        return itsScale*V;
    }
private:
    const std::vector<std::shared_ptr<const DensityWithPotential>>& itsAtoms;
    double itsScale;
};

rvec_t NumericCD::CoulombWith(const VectorFunction<double>& g) const
{
    // Fixed blocks of points, concurrently, their sums added in block order: the same bits at any thread count.
    constexpr size_t      blockSize=256;
    const AtomPotentials  V(itsDensities, itsScale);
    const rvec3vec_t&     R=itsQuadrature->Points();
    const rvec_t&         W=itsQuadrature->Weights();
    std::vector<rvec_t>   sums((R.size()+blockSize-1)/blockSize);
    qchem::OuterFor(sums.size(), [&](size_t b)
    {
        const size_t first=b*blockSize, n=std::min(blockSize, R.size()-first);
        rvec3vec_t points(n);
        rvec_t     wV(n);
        for (size_t k=0; k<n; k++) {points[k]=R[first+k]; wV[k]=W[first+k]*V(points[k]);}
        sums[b]=blazem::trans(g(points))*wV;
    });
    rvec_t total(g.GetVectorSize(), 0.0);
    for (const rvec_t& s : sums) total+=s;
    return total;
}

void NumericCD::Insert(std::shared_ptr<const DensityWithPotential> d)
{
    assert(d);
    itsDensities.push_back(std::move(d));
    itsVersion=NextDensityVersion();   // mutated -> a new logical density
}

double NumericCD::operator()(const rvec3_t& r) const
{
    double rho=0;
    for (const auto& d : itsDensities) rho += (*d)(r);
    return itsScale*rho;
}

rvec3_t NumericCD::Gradient(const rvec3_t& r) const
{
    rvec3_t g(0,0,0);
    for (const auto& d : itsDensities) g += d->Gradient(r);
    return itsScale*g;
}

void NumericCD::ReScale(double factor)
{
    itsScale *= factor;
    itsVersion = NextDensityVersion();
}


PolarizedNumericCD::PolarizedNumericCD(std::unique_ptr<NumericCD> up, std::unique_ptr<NumericCD> down)
    : itsUp(std::move(up)), itsDn(std::move(down)), itsVersion(NextDensityVersion())
{
    if (!itsUp || !itsDn) throw std::logic_error("PolarizedNumericCD: both spin channels are required");
}

const ρ* PolarizedNumericCD::GetChannel(const Spin& s) const
{
    if (s==Spin::Up)   return itsUp.get();
    if (s==Spin::Down) return itsDn.get();
    throw std::logic_error("PolarizedNumericCD::GetChannel: ask for Up or Down (None is the whole density, ChannelOf answers it)");
}

double  PolarizedNumericCD::operator()(const rvec3_t& r) const {return (*itsUp)(r)+(*itsDn)(r);}
rvec3_t PolarizedNumericCD::Gradient  (const rvec3_t& r) const {return itsUp->Gradient(r)+itsDn->Gradient(r);}
rvec_t  PolarizedNumericCD::CoulombWith(const VectorFunction<double>& g) const {return itsUp->CoulombWith(g)+itsDn->CoulombWith(g);}
double  PolarizedNumericCD::GetTotalCharge() const {return itsUp->GetTotalCharge()+itsDn->GetTotalCharge();}

void PolarizedNumericCD::ReScale(double factor)
{
    itsUp->ReScale(factor);
    itsDn->ReScale(factor);
    itsVersion=NextDensityVersion();
}

} //namespace
