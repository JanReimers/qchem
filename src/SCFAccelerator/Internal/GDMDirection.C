// File: GDMDirection.C  The GDM SEARCH-DIRECTION seam: a block-blind direction model over a tangent space.
//! \file SCFAccelerator/Internal/GDMDirection.C
//! \brief The GDM SEARCH-DIRECTION seam: a block-blind direction model over a tangent space.
//! \ingroup qcSCFAccelerator
//
// GDM (SCFAcceleratorGDM) keeps the GEOMETRY: the Grassmann manifold of each block, its pseudo-canonical frame, the
// preconditioner, parallel transport, the geodesic and the trust radius.  WHICH direction to take -- steepest descent,
// Polak-Ribiere CG, L-BFGS -- is a separate, injected decision (user + controller, 2026-11-13): the Mn-O dimer stalled on a
// 6.955 mHa plateau because the per-block PR-CG direction 2-cycled in the minority spin and set the one line-search t both
// blocks share, while CP2K's OT walked off the same plateau (doc/Records: lane A OT study).
//
// THE TWO INDEPENDENT CHOICES (so "per block vs joint" is a deck value, not a rewrite):
//   * the MODEL (GDM_DirectionModel): PolakRibiereCG | LBFGS.  It knows NOTHING about blocks -- only a GDM_TangentSpace.
//   * the PARTITION (GDMPartition): which blocks share one space.  PerBlock = one space (and one model) per block, Joint =
//     one space over every block.  Today's GDM is exactly PolakRibiereCG x PerBlock.
// The manager builds one space per partition cell and one model per space from an injected model FACTORY.
export module qchem.SCFAccelerator.Internal.GDMDirection;
import std.compat;
export import qchem.SCFAccelerator;
import qchem.Blaze;

export namespace qchem::SCFAccelerators
{

// BlockTangent (one block's tangent vector) lives in qchem.SCFAccelerator: the saved GDM history (GDMHistory) carries it.

//! The Grassmann metric of one block, Re Tr(A^H B); 0 for a passive block (both empty).  Throws on a real/complex mismatch.
double Dot (const BlockTangent&, const BlockTangent&);
//! y += a x (the same realization; an empty y takes the shape of x).
void   Axpy(BlockTangent& y, double a, const BlockTangent& x);

//! \brief CARRY a tangent stored against occupied frame \a Yold to the frame \a Ynew AT THE SAME DENSITY (a restore: the run starts
//! at the saved D, so span Ynew = span Yold up to the move or grid change the restore made).  Ambient tangents at a point are
//! X = Cvir A with columns labelled by the frame's occupied orbitals, so a change of occupied frame Ynew = Yold U relabels them,
//! X U with U = Yold^H Ynew, and what leaks into the new occupied span (a moved or re-gridded run's frames differ to first order)
//! is projected out: (1 - Ynew Ynew^H) X Yold^H Ynew.  Exact for a pure rotation of the frame.  Every matrix is n x nocc.
template <class T> mat_t<T> CarryToFrame(const mat_t<T>& X, const mat_t<T>& Yold, const mat_t<T>& Ynew)
{
    mat_t<T> r = X*mat_t<T>(blazem::ctrans(Yold)*Ynew);
    r -= Ynew*mat_t<T>(blazem::ctrans(Ynew)*r);
    return r;
}

//! A tangent vector of a SPACE: one BlockTangent per block the space covers, in the space's block order.
using Tangent = std::vector<BlockTangent>;
Tangent Scaled(const Tangent&, double);
Tangent Negated(const Tangent&);

//! \brief A TANGENT SPACE over a set of GDM blocks: its vectors, its inner product and the geometry a direction model may ask of
//! it.  Joint = one space over every block, PerBlock = one per block.  Implemented by the GDM manager over its blocks (and by a
//! flat toy in the unit tests).  Every vector it returns lives at the CURRENT point.
class GDM_TangentSpace
{
public:
    virtual ~GDM_TangentSpace() {}
    //! Did every block of this space COMMIT the last direction handed to it, with nothing breaking the history since (a
    //! diagonalizing step, an aufbau re-pick, a rejected step, a block turning passive)?  Only then do Transport and LastStep mean
    //! anything, and a model must Reset otherwise.
    virtual bool    Continues() const=0;
    virtual Tangent Gradient() const=0;                          //!< g (the occupied-virtual Fock block, lifted to ambient form)
    virtual Tangent PreconditionedGradient() const=0;            //!< P g, P = 1/max(eps_a - eps_i, PCFloor) (the diagonal model)
    virtual Tangent Precondition(const Tangent&) const=0;        //!< P x for any tangent x at this point
    virtual double  ModelCurvature(const Tangent& d) const=0;    //!< <d, P^-1 d>: the diagonal model's curvature along d
    virtual Tangent Transport(const Tangent&) const=0;           //!< carry a vector stored at the LAST point to this one
    virtual Tangent LastStep() const=0;                          //!< the step actually committed (trust cap applied), carried here
    virtual void    SetDirection(const Tangent& d)=0;            //!< hand each block its part of d; line-search t = 1 is d itself
    //! This point's pseudo-canonical occupied orbitals per block (the orthonormal basis; EMPTY for a passive block): the frame a stored
    //! tangent is expressed against, saved with the history (\c GDMHistory).
    virtual Tangent OccupiedFrame() const=0;
    //! \brief A tangent \a x stored at a point whose frame was \a frame, carried to THIS point at the same density (a restore):
    //! \c CarryToFrame per block.  Not a parallel transport: no geodesic connects the two runs, only the shared density.
    virtual Tangent CarryFrom(const Tangent& x, const Tangent& frame) const=0;
    //! The inner product of THIS space: the sum of its blocks' Grassmann metrics.  Virtual so a space may change the metric.
    virtual double  Dot (const Tangent&, const Tangent&) const;
    virtual void    Axpy(Tangent& y, double a, const Tangent& x) const;
};

//! \brief THE INJECTED SEAM: the search-direction update.  It OWNS its history and moves it between points ONLY through the
//! space's Transport -- GDM never reaches into it.  It is BLOCK-BLIND: per-block vs joint is the PARTITION the manager was built
//! with (N one-block spaces, N models, vs one space, one model), so nothing here changes when that choice does.
class GDM_DirectionModel
{
public:
    virtual ~GDM_DirectionModel() {}
    //! Read the space's gradient, update the history (if the space Continues), and SetDirection(d) with t = 1 the model's step.
    virtual void        Step(GDM_TangentSpace&)=0;
    //! Drop the history: the next Step is the preconditioned steepest-descent model step.
    virtual void        Reset()=0;
    virtual std::string Name() const=0;
    //! What a model has LEARNED, for a state file: its stored pairs at the point it last stepped, with that point's frame.
    struct History
    {
        std::vector<double>  rho;     //!< 1/<s,y> per pair, oldest first
        std::vector<Tangent> s, y;
        Tangent              frame;   //!< the space's \c OccupiedFrame where the pairs were last formed
    };
    //! EMPTY for a model that keeps no curvature (PR-CG), or holds no pair yet.
    virtual std::optional<History> MakeHistory() const {return std::nullopt;}
    //! Start the next FRESH step from \a h, carried onto that step's space (\c CarryFrom).  FALSE: this model keeps no such history.
    virtual bool Adopt(History /*h*/) {return false;}
};
using GDM_ModelFactory = std::function<std::unique_ptr<GDM_DirectionModel>()>;

//! \brief Polak-Ribiere CG with parallel transport and the diagonal-model step length: GDM's direction until 2026-11 (moved
//! here unchanged).  beta = max(0, <g, Pg - T(Pg_prev)> / <g_prev, Pg_prev>); a direction that is not a descent one restarts as
//! -Pg; the step is t* = -<g,d>/<d,P^-1 d>, and a non-positive one restarts as -Pg with t = 1.
class PolakRibiereCG : public GDM_DirectionModel
{
public:
    virtual void        Step(GDM_TangentSpace&);
    virtual void        Reset() {itsHave=false;}
    virtual std::string Name() const {return "PR-CG";}
private:
    bool    itsHave=false;
    Tangent itsPG, itsD;        //the last preconditioned gradient and (unscaled) direction, at the last point
    double  itsDenom=0.0;       //<g,Pg> there
};

//! \brief L-BFGS on the space (Riemannian: the stored pairs are carried to each new point by Transport).  The initial inverse
//! Hessian is gamma P, the diagonal preconditioner scaled by gamma = <s,y>/<y,Py> of the newest pair; a pair failing the
//! curvature condition <s,y> > 0 is not stored; a non-descent direction resets.  With no history it takes the same step as
//! PolakRibiereCG's first (-Pg at the diagonal-model length), so the two models start identically; with history t = 1 IS the
//! quasi-Newton step.
class LBFGS : public GDM_DirectionModel
{
public:
    explicit LBFGS(size_t depth);
    virtual void        Step(GDM_TangentSpace&);
    virtual void        Reset();
    virtual std::string Name() const;
    size_t              Pairs() const {return itsS.size();}   //!< stored (s,y) pairs (the unit tests read it)
    virtual std::optional<History> MakeHistory() const;
    virtual bool        Adopt(History h);
private:
    size_t              itsDepth;
    Tangent             itsFrame;                //the space's frame where the pairs were last formed (MakeHistory)
    std::optional<History> itsAdopted;          //a saved history the next fresh Step carries in (Adopt)
    bool                itsHave=false;
    Tangent             itsGprev;                //the gradient at the last point
    std::deque<Tangent> itsS, itsY;              //newest at the back
    std::deque<double>  itsRho;                  //1/<s,y>
};

} //namespace
