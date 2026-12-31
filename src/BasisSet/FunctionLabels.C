// File: BasisSet/FunctionLabels.C  "Name my functions": the OPT-IN capability face a report reader needs to label a per-function table
//! \file BasisSet/FunctionLabels.C
//! \brief "Name my functions": the OPT-IN capability face a report reader needs to label a per-function table (the basis-usage heat map,
//! D-EMITAT-LOOP spec item 3; user ruling 2026-12-03 "Heat-map labels: Yes a) ...
//! \ingroup qcBasisSet
// (the basis-usage heat map, D-EMITAT-LOOP spec item 3; user ruling 2026-12-03 "Heat-map labels: Yes a) ... heat map is probably pointless
// for PW or delta").
//
// Beside the hubs, never on them (CleanCode D-USAGE-LABELS option A): a block answers when it can, and a report cross-casts to this face
// (abstract to abstract).  A block that does not implement it is filed as "labels":"none" -- visible, not silent.  Plane-wave and δ-fit
// blocks deliberately do not: a function there is a G vector or a grid point, and a heat map over it says nothing.
export module qchem.BasisSet.FunctionLabels;
import std.compat;
export import qchem.Types;                     // rvec3_t
export import qchem.BasisSet.AoLMultipletSource;    // AoLMultipletSource + Symmetry::Molecule::AoLMultiplet (the LMultiplet-built blocks' labels)

export namespace qchem::BasisSet
{
//! \brief WHAT ONE BASIS FUNCTION IS, for a reader: where it sits, its angular part, its radial part.  Geometry, not identity: a report
//! maps \c centres onto the structure's sites (index, element) -- the basis does not know the structure's numbering.
struct FunctionLabel
{
    std::vector<rvec3_t> centres;    //!< the atom(s) it lives on (Cartesian a.u.): one for an AO or a Bloch sum, the orbit for a SALC
    int                  l=-1;       //!< its angular momentum; -1 = mixed (a SALC over LMultiplets of different l) or none
    std::string          component;  //!< its angular component in the LMultiplet ("x", "xy", "x2-y2"; LMultipletRep::Names says how); "" = the block IS one l
    std::vector<double>  exponents;  //!< its radial primitive exponent(s) (a contraction lists them all); empty when not exponent-built
    std::string          radial;     //!< the radial part when it is not exponents (a B-spline: "B-spline 4/15"); "" otherwise
};

class FunctionLabels_IBS
{
public:
    virtual ~FunctionLabels_IBS() = default;
    //! One label per function of this block, in the block's own order -- or EMPTY when this block cannot name them after all (a
    //! libcint-spherical block, whose component convention is not ours; a SALC over such a block): filed "none", like a block without
    //! the face.  A \c Make: it computes, nothing is cached.
    virtual std::vector<FunctionLabel> MakeFunctionLabels() const = 0;
};

//! The labels of a block built from atom-centred LMultiplets, one per component, in the block's order (each LMultiplet at its \c offset).
std::vector<FunctionLabel> LabelsFromAoLMultiplets(const std::vector<Symmetry::Molecule::AoLMultiplet>& lMultiplets);

//! \brief THE MIXIN for every block that already answers \c GetAoLMultiplets (the molecular Gaussian blocks, the GPW Bloch blocks over them):
//! its labels ARE its LMultiplets.  The \c AoLMultipletRepresentation pattern: a data-free face implemented once from the LMultiplets.
class AoLMultipletLabels
    : public virtual FunctionLabels_IBS
    , public virtual AoLMultipletSource
{
public:
    virtual std::vector<FunctionLabel> MakeFunctionLabels() const override {return LabelsFromAoLMultiplets(GetAoLMultiplets());}
};
}
