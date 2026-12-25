// File: WaveFunction.C  Interface for a wave function.
//! \file WaveFunction/WaveFunction.C
//! \brief Interface for a wave function.
//! \ingroup qcWaveFunction
export module qchem.WaveFunction;
import std.compat;
export import qchem.EnergyLevel;
export import qchem.Hamiltonian;
export import qchem.ChargeDensity;
export import qchem.Symmetry.Irrep;   // Irrep + Spin + SpinGroup (the imposed spin subgroup)
import qchem.ScalarFunction;
import qchem.StateSink;                    // where a block's orbitals save themselves (SaveBlock)
export import qchem.Orbitals;


namespace qchem::WaveFunction
{

export using qchem::ChargeDensity::rDM_CD;
export using qchem::ChargeDensity::tDM_CD;
export using qchem::Orbitals::EnergyLevels;
using Orbitals::Orbitals; //Keep this one last, otherwise it interferes with the two previous declarations!

//! \brief ONE BLOCK of a wave function, as its keyed walk hands it out (user ruling Q7 2026-12-14, replacing \c GetQNs: "Good idea,
//! GetQNs was a bad name anyway"): the block's FULL irrep (spatial ⊗ spin) and its orbitals, a reference the wave function keeps (valid
//! while it lives, until its next SCF step).  Read it with a structured binding: \c for (const auto& [irr, os] : wf.OrbitalBlocks()).
export struct OrbitalBlock
{
    Irrep           irrep;
    const Orbitals& orbitals;
};

// The const, queryable interface to a wave function: "what is the electronic state".
// Every client (testers, persistence, future property/post-HF code) depends on this.
// The mutating, SCF-loop-driving methods live in SCFWaveFunction (see SCFWaveFunction.C),
// which only the SCFIterator uses -- an Interface Segregation split.
//
// Templated on the matrix element type T (rX/cX); WaveFunction is the <double> alias (atoms/
// molecules), cWaveFunction the <dcmplx> instantiation (plane-wave / Bloch-irrep) -- only the
// charge-density type varies with T (the spin density stays a real ScalarFunction).
export template <class T> class tWaveFunction
{
public:
    typedef ScalarFunction<double> sf_t;
    virtual ~tWaveFunction() {};

    virtual const Orbitals* GetOrbitals     (const Irrep&         ) const=0;
    //! \brief THE KEYED WALK over every block, in \c Irrep order (user ruling Q7 2026-12-14): each block's irrep beside its orbitals, so a
    //! client never pairs a list of labels with a second lookup.  \c GetOrbitals(irr) stays for a client that holds one label.
    virtual std::vector<OrbitalBlock> OrbitalBlocks() const=0;
    //! \brief BUILDS the whole-system density -- ALLOCATES, hence the owning return (V1.25); a Make, not a Get (user ruling 2026-12-14: "I
    //! agree GetChargeDensity should be renamed MakeChargeDensity()").
    virtual std::unique_ptr<tDM_CD<T>> MakeChargeDensity() const=0;
    //! \brief BUILDS the ENERGY-WEIGHTED density matrix W = Σ_i f_i ε_i c_i c_i^† of every block, keyed by its irrep (user ruling
    //! 2026-12-14: "I agree 'WaveFunction::MakeEnergyWeightedDensity(), returning a BlockedMatrix' and it is distinct from D or charge
    //! densities").  The force's and the stress's Pulay term, Tr(W ∂S/∂R), take it (\c tHamiltonianAt::Forces / \c Stress).  Each block
    //! carries its irrep's weight (1 for a molecule or an atom, w_k for a Bloch block), exactly as the density matrix the charge density
    //! holds does, and a real TRIM block of a complex run sits in the real map.  It is a MATRIX, not a density: it has no field, no
    //! charge and no mixing.
    virtual BlockedMatrix MakeEnergyWeightedDensity() const=0;
    //! \brief SAVE ONE BLOCK'S ORBITALS into \a block, a scope the caller opened for \a irrep: \c Orbitals::Save (C, eps, f, nmo), each at
    //! the block's own scalar.  User ruling 2026-12-23 on doc/StateSinkDesign.md §4: "Agree with those hub changes".  THROWS on an \a
    //! irrep this wave function does not hold.
    virtual void SaveBlock(const Irrep& irrep, StateSink& block) const=0;
    virtual EnergyLevels    GetEnergyLevels () const=0;
    virtual void            DisplayEigen    () const=0;
    //! \brief THE IMPOSED SPIN SUBGROUP this state was built under (V1.37) -- a property of the run, like
    //! the point group, not of a type: \c UnPolarized = one folded doublet per spatial irrep (Spin::None),
    //! \c Polarized = the collinear Up/Down pair.
    virtual SpinGroup       GetSpinGroup    () const=0;
    //! \brief BUILDS the collinear magnetization \f$m(r)=\rho_\uparrow-\rho_\downarrow\f$ -- ALLOCATES,
    //! hence the owning return (V1.25).  Under imposed SU(2) (\c UnPolarized) \f$m\equiv0\f$ by symmetry
    //! and this THROWS rather than raster a field of zeros: the caller has \c GetSpinGroup() to ask first,
    //! which is exactly what the facade does.  (This used to be a separate \c tSpinResolvedWF capability
    //! face carried by the polarized TYPE; with one wave-function class the subgroup is the only thing
    //! left to ask, so it is asked.)
    virtual std::unique_ptr<sf_t> GetSpinDensity() const=0;
    // (No Emit*() here.  V1.14: a class does not tell another class WHEN to report -- the composite WF
    // announces its basis usage itself, from FillOrbitals, the moment the occupations exist.)

private:
    tWaveFunction& operator=(const tWaveFunction&);
};

export using WaveFunction  = tWaveFunction<double>;
export using cWaveFunction = tWaveFunction<dcmplx>;


} //namespace
