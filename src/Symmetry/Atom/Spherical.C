// File: Symmetry/Atom/Spherical.C Common interface for various atomic (spherical) symmetries.
module;
//! \brief qchem.Symmetry.Atom.Spherical: the faces of an atom's labels, and the functions that read \f$l\f$, \f$m\f$, \f$\kappa\f$ and \f$m_j\f$ out of one.
//! \ingroup qcSymmetry
//!
//! A label is usually held as a \c sym_t, which does not know \f$l\f$.  \c Getl and its siblings look; a label of another family throws \c qchem::FaceMissing with its
//! name.  \c Spherical is the label of a non-relativistic atom, \c SphericalSpinor of a relativistic one, where \f$\kappa\f$ stands for both \f$l\f$ and \f$j\f$.
//!
//! \anchor SymmetrySpherical_usage
//! \par Usage
//! \include Symmetry/examples/Spherical.C
export module qchem.Symmetry.Atom.Spherical;
export import qchem.Symmetry;

//---------------------------------------------------------------------------------
//
// Spherical symmetry for atoms
//
export namespace qchem::Symmetry::Atom
{

//---------------------------------------------------------------------------------
//
// Shared interface for all atom-specific symmetries: anything that carries l.
//
class AtomicSymmetry : public virtual qchem::Symmetry::Symmetry
{
public:
    virtual size_t GetPrincipleOffset() const {return Getl();}
    virtual size_t Getl  () const=0;
    virtual ivec_t Getmls() const=0;
};

//---------------------------------------------------------------------------------
//
// Spherical symmetry for non-relativistic atoms (Ylm)
//
class Spherical : public AtomicSymmetry
{
public:
    //! ONE index space for \c Yl and \c Ylm: \c Ylm's SequenceIndex starts after every \c Yl index (an atom mixes them in one run).
    virtual IndexSpaceKey Space() const {return {.family=Family::Spherical};}
    virtual size_t Getl  () const=0;
    virtual ivec_t Getmls() const=0;
};

//---------------------------------------------------------------------------------
//
// Spherical spinor symmetry for Dirac/relativistic atoms (Ωκmj)
//
class SphericalSpinor : public AtomicSymmetry
{
public:
    virtual size_t Getl  () const {return l(Getκ());}
    virtual ivec_t Getmls() const {return {};} //Stub: RKB ERIs not yet implemented
    virtual double Getj  () const {return j(Getκ());}
    virtual bool   CarriesSpin() const {return true;} //!< κ encodes j=l±½: spin-orbit is already in the label
    //! ONE index space for \c Ωκ and \c Ωκmj: \c Ωκmj's SequenceIndex is offset past every \c Ωκ index.
    virtual IndexSpaceKey Space() const {return {.family=Family::SphericalSpinor};}
    virtual int    Getκ  () const=0;
    virtual rvec_t Getmjs() const=0;

    static double j (int κ) {return κ>0 ? κ-0.5 : -κ-0.5;}
    static size_t l (int κ) {return κ>0 ? κ     : -κ-1;}
    static int     κ(size_t l, double s) {return s>0 ? -l-1 : l;}
    static double  j(size_t l, double s) {return l+s;}
};

} // namespace qchem::Symmetry::Atom

//---------------------------------------------------------------------------------
// Free pry-out helpers that downcast an abstract sym_t to the atomic concretes above (a family's quantum-number accessor may
// cast to its concrete label, user 2026-12-12).  A mismatch throws qchem::FaceMissing naming the label found.  Because they now live in ::Atom (not the Symmetry root), the argument
// type -- the base Symmetry -- does NOT bring them in by ADL, so callers qualify them: Symmetry::Atom::Getl.
// (Qualification also disambiguates them from the like-named Evaluator::Getl() / SphericalSpinor::Getκ()
// member functions.)
export namespace qchem::Symmetry::Atom
{
size_t Getl  (const sym_t&);   // l without knowing NR vs Dirac
size_t Getl  (const qchem::Symmetry::Symmetry&);
ivec_t Getmls(const sym_t&);   // used in one place by the atom Evaluator class
ivec_t Getmls(const qchem::Symmetry::Symmetry&);
int    Getκ  (const sym_t&);
int    Getκ  (const qchem::Symmetry::Symmetry&);
rvec_t Getmjs(const sym_t&);
rvec_t Getmjs(const qchem::Symmetry::Symmetry&);

} // namespace qchem::Symmetry::Atom