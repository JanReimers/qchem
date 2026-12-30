// File: Fitting/Imp/FunctionFitter.C  Factory for the fitter faces.
module;
#include <cassert>
module qchem.Fitting.FunctionFitter;
import std.compat;
import qchem.Fitting.Internal.FunctionFitterImp;   // FunctionFitterImp (the Gaussian scalar fit)
import qchem.Fitting.Internal.OrthoNormalFunctionFitter; // OrthoNormalScalarFitter (the orthoNORMAL potential fit)
import qchem.Fitting.Internal.DeltaFunctionFitter;       // DeltaScalarFitter (the delta/identity potential fit)
import qchem.BasisSet.Orbital_DFT_IBS;                     // FIT_CD_NonOrtho (the Coulomb metric-solve face)
import qchem.BasisSet.G_FieldEvaluator;            // G_FieldEvaluator / G_RasterTransform (the raster half of the contract)
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem::Fitting
{

//  (2026-09-19) The Coulomb metric solve c0 = J^-1 <rho|c> no longer lives on the projection: it is the
//  FITTER's -- ConstrainedFF::DoFit applies its own metric to the RHS the density hands it
//  through the DensityProjector face (R1.0q: the fitter owns the metric, the density owns D, one integrator
//  object owns the tensor).  This TU keeps only the factories.

// THE SCALAR FITTER, ONE FACTORY (2026-10-31).  There were two overloads, on rFIT_SF_ABS and cFIT_SF_ABS, and the real one
// ASSERTED !isOrtho and down-cast to FIT_SF_NonOrtho: the scalar T stood in for the metric axis, so a real δ basis (diagonal
// metric) could not be fitted at all.  The complex overload's own rule -- CAPABILITY decides -- now serves both axes.  The
// three capabilities are INDEPENDENT axes of a fit basis, asked in order of specificity:
//   G_RasterTransform -- the TRANSFORM axis: the FFT pair the projection is batched through.  Reciprocal-space BY INTERFACE
//                        (ΔG_Map, ForwardFFT, GridCoeff keyed by an integer reciprocal-index difference), so only a raster-backed
//                        G-space basis implements it, and its fitter is complex.  (The fitter's op(r) additionally consumes the
//                        G_FieldEvaluator evaluate face -- checked with it, same seam, since the concrete engine carries both.)
//   the METRIC axis   -- AcceptMetric (R1.0): FIT_SF_Ortho, DIAGONAL, so no linear solve -- the projection IS the fit up to that
//                        known diagonal (a δ basis, metric diag(w_g), on either axis); or FIT_SF_NonOrtho, the overlap-metric SOLVE
//                        face (S, S^-1, its norms): the Gaussian/Slater/BSpline auxiliary bases.  A visitor, so no type test.
// The checks used to live at FIRST USE (OrthoScalarFitter::FitGrid): a basis constructed happily and tripped later, somewhere
// else -- so every contract is established here, once, where the object is made.
template <class T> std::unique_ptr<ScalarFit<T>>
Factory(const BasisSet::BasisSet_DFT<T>& orbitals, const std::shared_ptr<const BasisSet::FIT_SF_ABS<T>>& bs)
{
    if (!bs) throw std::logic_error("Fitting::Factory: no fit basis");
    if (dynamic_cast<const BasisSet::G_RasterTransform*>(bs.get()))
    {
        // A raster fit basis must stay evaluatable (the fitted v_xc,fit(r): GUI / fit residual).
        (void)RequireFace<BasisSet::G_FieldEvaluator>(bs.get(), "Fitting::Factory", "a raster fit basis");
        // The raster fitter is reciprocal-space -- complex -- BY ITS FACE, not by a choice made here: a REAL basis claiming a
        // raster transform has no fitter to go to, and that is a design defect to name, not an input to refuse quietly.
        if constexpr (std::is_same_v<T,dcmplx>) return std::make_unique<OrthoNormalScalarFitter>(BasisSet::RequireDiagonalMetric(bs, "Fitting::Factory (a raster fit basis)"),
                                                                                                             orbitals.Overlap3C(bs));
        else throw std::logic_error("Fitting::Factory: a REAL fit basis offers G_RasterTransform, whose fitter is reciprocal-space "
                                    "(complex) by its face -- there is no real raster fitter (an OOD gap, pin 30)");
    }
    // No raster: the METRIC decides, by double dispatch (R1.0).  Each case re-wraps the face it is shown in bs's own shared_ptr (the
    // aliasing constructor: co-owning, no cast).
    struct Pick : BasisSet::FitMetricVisitor<T>
    {
        const BasisSet::BasisSet_DFT<T>& orbitals;
        const std::shared_ptr<const BasisSet::FIT_SF_ABS<T>>& bs;
        std::unique_ptr<ScalarFit<T>> fitter;
        Pick(const BasisSet::BasisSet_DFT<T>& o, const std::shared_ptr<const BasisSet::FIT_SF_ABS<T>>& b) : orbitals(o), bs(b) {}
        void Diagonal(const BasisSet::FIT_SF_Ortho<T>& o) override   // projection / metric diagonal
            {fitter=std::make_unique<DeltaScalarFitter<T>>(std::shared_ptr<const BasisSet::FIT_SF_Ortho<T>>(bs, &o), orbitals.Overlap3C(bs));}
    };
    if constexpr (std::is_same_v<T,double>)
    {
        struct PickReal : Pick
        {
            using Pick::Pick;
            void Solve(const BasisSet::FIT_SF_NonOrtho& n) override   // the overlap-metric solve
            {
                std::shared_ptr<const BasisSet::FIT_SF_NonOrtho> nonOrtho(this->bs, &n);   // FunctionFitterImp takes an lvalue
                this->fitter=std::make_unique<FunctionFitterImp<double>>(nonOrtho, this->orbitals.Overlap3C(this->bs));
            }
        } v(orbitals, bs);
        bs->AcceptMetric(v);
        return std::move(v.fitter);
    }
    else
    {
        Pick v(orbitals, bs);
        bs->AcceptMetric(v);
        return std::move(v.fitter);
    }
}
template std::unique_ptr<ScalarFit<double>> Factory<double>(const BasisSet::BasisSet_DFT<double>&, const std::shared_ptr<const BasisSet::FIT_SF_ABS<double>>&);
template std::unique_ptr<ScalarFit<dcmplx>> Factory<dcmplx>(const BasisSet::BasisSet_DFT<dcmplx>&, const std::shared_ptr<const BasisSet::FIT_SF_ABS<dcmplx>>&);

template <class T> std::unique_ptr<DeltaScalarFit<T>>
MakeDeltaScalarFitter(const BasisSet::BasisSet_DFT<T>& orbitals, const std::shared_ptr<const BasisSet::FIT_SF_ABS<T>>& bs)
{
    if (!bs) throw std::logic_error("Fitting::MakeDeltaScalarFitter: no fit basis");
    if (dynamic_cast<const BasisSet::G_RasterTransform*>(bs.get()))
        throw std::logic_error("Fitting::MakeDeltaScalarFitter: the fit basis '"+bs->Name()+"' is not a delta basis (it has a raster)");
    return std::make_unique<DeltaScalarFitter<T>>(BasisSet::RequireDiagonalMetric(bs, "Fitting::MakeDeltaScalarFitter"), orbitals.Overlap3C(bs));
}
template std::unique_ptr<DeltaScalarFit<double>> MakeDeltaScalarFitter<double>(const BasisSet::BasisSet_DFT<double>&, const std::shared_ptr<const BasisSet::FIT_SF_ABS<double>>&);
template std::unique_ptr<DeltaScalarFit<dcmplx>> MakeDeltaScalarFitter<dcmplx>(const BasisSet::BasisSet_DFT<dcmplx>&, const std::shared_ptr<const BasisSet::FIT_SF_ABS<dcmplx>>&);

} //namespace
