// File: Symmetry/Lattice_3D/BlochQN.C  A Quantum Number translational symmetry, i.e. a wave vector.

//! \brief qchem.Symmetry.Lattice_3D.BlochQN: the symmetry label of a crystal's block: a k point of a mesh.
//! \ingroup qcSymmetry
//!
//! The label holds whole numbers, the mesh and the position on it, so questions about it have exact answers: whether the orbitals can be real, and whether
//! two k points differ by a given \f$q\f$.  A \c MeshShift is such a \f$q\f$: a step from one point of the mesh to another.
//!
//! \anchor SymmetryBlochQN_usage
//! \par Usage
//! \include Symmetry/examples/BlochQN.C
export module qchem.Symmetry.Lattice_3D.BlochQN;
import std.compat;
export import qchem.Types;
export import qchem.Symmetry;
export import qchem.Symmetry.SelectionRule;   // MeshShift IS the lattice's selection rule (k -> k+q)
export import qchem.Outcome;   // CommensurateShifts: an incommensurate q-mesh is a configuration error, not a throw
//---------------------------------------------------------------------------------
//
//  Translational symmetry, Bloch function wave vector.
//

namespace qchem::Symmetry::Lattice_3D {

export class BlochQN;

//! \brief A wave vector \f$q\f$ that leads from one point of a k mesh to another.
//!
//! A response at \f$q\f$ couples the block at \f$k\f$ to the one at \f$k+q\f$, which exists only when \f$q\f$ is a difference of two mesh points.  Only
//! \c BlochQN::CommensurateShifts makes a \c MeshShift, so one that does not fit the mesh cannot exist.
//! \note Our Bloch functions are the same at \f$k\f$ and \f$k+G\f$, so \f$k+q\f$ may leave the first cell without a phase.
export class MeshShift : public virtual qchem::Symmetry::SelectionRule, public virtual qchem::Symmetry::WaveVectorShift
{
public:
    //! Is \a bra the point \f$k+q\f$ for \a ket?
    virtual bool Couples(const qchem::Symmetry::Symmetry& bra, const qchem::Symmetry::Symmetry& ket) const override;
    ivec3_t Grid () const {return N;}    //!< the divisions of the mesh
    ivec3_t Steps() const {return d;}    //!< the steps along each axis, in [0, N)
    virtual rvec3_t q() const override;  //!< steps / N, in fractional reciprocal coordinates
    bool    IsZero() const {return d.x==0 && d.y==0 && d.z==0;}
private:
    friend class BlochQN;
    MeshShift(ivec3_t _N, ivec3_t _d);
    ivec3_t N, d;
};
export std::ostream& operator<<(std::ostream&, const MeshShift&);

//! \brief The k point \f$(i+s)/N\f$ of a mesh with \f$N\f$ divisions and shift \f$s\f$.
export class BlochQN : public virtual qchem::Symmetry::Symmetry
{
public:
    //! \a _N: the divisions of the mesh.  \a _ik: the point's whole-number position.  \a _shift: the shift in steps of the mesh, 0 for a mesh through \f$\Gamma\f$ and 1/2
    //! for the usual Monkhorst-Pack one.  \a _weight: the point's share of the full mesh, \f$1/N\f$ for a point alone and more for one that stands for its star.
    //!
    //! The size of the star, \f$wN\f$, becomes the label's degeneracy, and \c GetWeight is always \f$1/N\f$.  An atom's level does the same: one radial function stands for
    //! \f$2l+1\f$ orbitals.
    BlochQN(ivec3_t _N, ivec3_t _ik, double _weight=1.0, rvec3_t _shift={0,0,0});
    virtual size_t SequenceIndex() const override;
    virtual IndexSpaceKey Space() const override;     //!< the mesh and its shift
    //! The size of the star the point stands for; 1 on a full mesh.
    virtual size_t GetDegeneracy() const override {return star;}
    virtual size_t GetPrincipleOffset() const override  {return 1;}
    virtual double GetWeight() const override; // the UNIFORM per-point sampling weight 1/N_mesh (star lives in GetDegeneracy)
    //! The points of a star have the same bands, so equal levels at two k points are one level.
    virtual bool   MergeAcrossIrreps() const override {return true;}
    //! \brief Is \f$2k\f$ a reciprocal-lattice vector?  Decided in whole numbers, so exactly.  \f$\Gamma\f$ and the points half-way to a neighbour say yes.
    virtual bool   IsReal() const override {return isReal;}
    virtual std::string GetLabel() const override;   //!< k in fractional reciprocal coordinates, "(0.5,0,0)"

    rvec3_t   Getk() const {return k;}
    //! \brief The points \f$q\f$ of a mesh with \a Nq divisions.  Fails, with the reason, unless \a Nq divides this point's mesh along each axis.
    Outcome<std::vector<MeshShift>,std::string> CommensurateShifts(ivec3_t Nq) const;
    //! Is this point \f$k+q\f$, up to a reciprocal-lattice vector?  False when \a k or \a q belongs to another mesh.
    bool IsShiftOf(const BlochQN& k, const MeshShift& q) const;

private:
    ivec3_t N;      //This is the Brillouin zone grid size which gives context for the k vector. Used for calculating the sequence index.
    ivec3_t ik;     //Integer rep. of k.
    rvec3_t k;      //Real values.
    rvec3_t shift;  //The Monkhorst-Pack offset in grid steps (0 = Γ-centred) -- two points share a mesh only if equal.
    size_t  star;   //k-star multiplicity w_k·N_mesh (the block's spatial degeneracy; 1 on an unfolded mesh).
    bool    isReal; //TRIM fact N_i | 2(ik_i+shift_i), computed EXACTLY in the ctor (see IsReal).
};

//! \brief The wave vector of a label, in fractional reciprocal coordinates.  Throws \c qchem::FaceMissing, with the label's name, when it has none.
export rvec3_t Getk(const sym_t&);
export rvec3_t Getk(const qchem::Symmetry::Symmetry&);
//! Is \a kq the point \f$k+q\f$ for \a k?  Throws as \c Getk does.
export bool IsShiftOf(const qchem::Symmetry::Symmetry& kq, const qchem::Symmetry::Symmetry& k, const MeshShift& q);
//! \c BlochQN::CommensurateShifts for a label of any type.  Throws as \c Getk does.
export Outcome<std::vector<MeshShift>,std::string> CommensurateShifts(const qchem::Symmetry::Symmetry& anyK, ivec3_t Nq);
} // namespace qchem::Symmetry::Lattice_3D

