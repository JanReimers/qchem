// File: BasisSet/Radial/Evaluators/BSpline/Internal/EvaluatorCommon.C
//! \file BasisSet/Radial/Evaluators/BSpline/Internal/EvaluatorCommon.C
//! \ingroup qcRadial_BS
module;
#include <bspline/Core.h>

export module qchem.BasisSet.Radial.Evaluators.BSpline.Internal.Common;
import std.compat;
export import qchem.BasisSet.Radial.Evaluators;
export import qchem.Symmetry;
import qchem.BasisSet.Radial.Evaluators.BSpline.Internal.Rk;
import qchem.BasisSet.Radial.Evaluators.Internal.Grouper;
// required by Cache4
import qchem.BasisSet.Radial.Evaluators.BSpline.Internal.GLQuadrature;
import qchem.BasisSet.Radial.Evaluators.BSpline.Internal.SplineGrouper;

export namespace qchem::BasisSet::Radial::Evaluators::BSpline::Internal
{
std::ostream& operator<<(std::ostream& os, const bspline::Support<double>& sup)
{
    return os << "[" << sup.front() << "," << sup.back() << "]";
}
std::ostream& operator<<(std::ostream& os, const bspline::Grid<double>& grid)
{
    os << "{";
    for (auto g:grid) os << g << ",";

    return os << "}";
}


template <size_t K> class EvaluatorCommon : public virtual Evaluators::Evaluator , public virtual Evaluators::HF_Evaluator
{
protected:
    typedef bspline::Spline<double, K> spline_t;
    using rvec11_t=rvec11_t;
public: 
    EvaluatorCommon(size_t Ngrid, double rmin, double rmax, const sym_t& ylm);
    virtual void   Register(Grouper*) override; //Set up unique spline or exponent indexes.
    virtual int    Getl    () const override {return l;}
    virtual size_t maxSpan () const override {return size_t(Getl())<=K ? K-Getl() : 0;}  //assume no overlap for indices separated by > maxSpan
    virtual size_t size    () const override { return ns.size(); }
    virtual size_t es_index(size_t i     ) const {return es_indices[i];}
    virtual rvec_t Norm    () const override { return ns; }
    static double direct(const Cacheable4* c, size_t la, size_t lc,const rvec11_t& Ak)
    {
        // Survey fix 2026-09-08: was an unchecked dynamic_cast dereferenced on the next line --
        // a segfault, not a diagnosis, if a Cache4 from another radial family ever arrived.
        const ::qchem::BSpline::RkEngine<K>& cd = qchem::RequireEngine<::qchem::BSpline::RkEngine<K>>(c, "BSpline::EvaluatorCommon::direct");
        return cd.DirectRk  (la,lc,Ak); // contract over k Rk*Ak
    }
    static double exchange(const Cacheable4* c, size_t la, size_t lc,const rvec11_t& Ak)
    {
        // Survey fix 2026-09-08: was an unchecked dynamic_cast dereferenced on the next line --
        // a segfault, not a diagnosis, if a Cache4 from another radial family ever arrived.
        const ::qchem::BSpline::RkEngine<K>& cd = qchem::RequireEngine<::qchem::BSpline::RkEngine<K>>(c, "BSpline::EvaluatorCommon::exchange");
        return cd.ExchangeRk(la,lc,Ak); // contract over k Rk*Ak, exchange version is more complicated
    }
    virtual std::string   RadialID  () const override;
    virtual std::string   RadialType() const override;

    const spline_t& operator[](int index) const {return splines[index];}
    const bspline::Grid<double>& GetGrid() const [[clang::lifetimebound]] {return itsGrid;}

protected:
    std::vector<double> MakeLogKnots(size_t NGrid, double rmin, double rmax, int l);

    int    l;
    double rmin,rmax; //This might be needed for creating fit basis sets.
    std::vector<double>   knots;
    std::vector<spline_t> splines;
    bspline::Grid<double> itsGrid;
    rvec_t ns;
    std::vector<size_t> es_indices; //Unique spline index
};

// Grid-specific quadrature + Rk-moment tables.  A single "BSpline<K>" Cache4 now serves EVERY grid of
// order K (RadialType()==Name(), like SG/SL), so the grid-dependent Gauss-Legendre caches live here --
// one bundle per distinct grid -- instead of forcing a whole separate Cache4 (and grid string in the key)
// per grid.
template <size_t K> struct GridData
{
    GridData(const bspline::Grid<double>& g, size_t Kp) : grid(g), gl1(g,K+Kp), gl2(g,2*K+Kp,K+3) {}
    bspline::Grid<double> grid;
    GLCache1D gl1;
    GLCache2D gl2;
    mutable std::unique_ptr<::qchem::BSpline::RkCache<K>> rkcache; //built lazily on first Create (see below)
};

template <size_t K> class Cache4 : public  ::qchem::Cache4
{
    using func_t=::qchem::BSpline::RkEngine<K>::func_t;
public:
    Cache4(const func_t& wp, const func_t& wm, size_t Kp);
    virtual void   Register(Cache4_Client * eval);
    virtual Rk*    Create  (size_t ia,size_t ic,size_t ib,size_t id) const;
    //! An Rk for these four splines must reach the largest l any registered client uses them at (R2.23: loop_4 grows a smaller one).
    virtual size_t Level   (size_t i1,size_t i2,size_t i3,size_t i4) const {return grouper.LMax(i1,i2,i3,i4);}
    virtual size_t RAMsize () const;

private:
    GridData<K>&       ensureGrid(const bspline::Grid<double>& g) [[clang::lifetimebound]];       //find-or-build the per-grid bundle
    const GridData<K>& gridFor   (const bspline::Grid<double>& g) const [[clang::lifetimebound]]; //Create() only asks for built grids

    func_t wp,wm; //Weight functions for Slater integrals.
    size_t Kp;
    size_t itsMaxl;
    SplineGrouper<K> grouper; //lossless across grids -- separates splines from different knot vectors
    std::vector<std::unique_ptr<GridData<K>>> itsGrids; //one per distinct grid, keyed by GridData::grid
};

} //namespace