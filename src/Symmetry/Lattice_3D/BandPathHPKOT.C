// File: Symmetry/Lattice_3D/BandPathHPKOT.C  The literature band path of any crystal: Hinuma, Pizzi, Kumagai, Oba and Tanaka's HPKOT
//! \file Symmetry/Lattice_3D/BandPathHPKOT.C
//! \brief The literature band path of any crystal: Hinuma, Pizzi, Kumagai, Oba and Tanaka's HPKOT convention, "Band structure diagram paths
//! based on crystallography", Comp.
//! \ingroup qcSymmetry
// convention, "Band structure diagram paths based on crystallography", Comp. Mat. Sci. 128, 140 (2017), DOI 10.1016/j.commatsci.2016.10.015.
//
// WHY (OpenWork "Band paths from the space group"; user ruling 2026-12-11, "A: link spglib (Recommended)").  A band plot's path is a
// literature convention over the crystal's STANDARDIZED conventional cell and its space-group number, so every cell -- triclinic and
// monoclinic included -- gets the path a reader expects, under its published labels.  The standardization and the number come through the
// CrystalIdentifier FACE (today spglib's adapter supplies them; this file never sees spglib); the convention's rules and tables are a PORT of seekpath's HPKOT
// module (https://github.com/materialscloud-org/seekpath, hpkot/__init__.py, spg_mapping.py, tools.py and band_path_data/), which carries:
//
//     The MIT License (MIT).  Copyright (c), 2016-2023, Giovanni Pizzi, PAUL SCHERRER INSTITUT (Laboratory for Materials Simulations),
//     ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE (Theory and Simulation of Materials (THEOS) and National Centre for Computational Design
//     and Discovery of Novel Materials (NCCR MARVEL)), Switzerland.  The list of point coordinates was provided by Yoyo Hinuma, Kyoto
//     University, Japan.
//     Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files
//     (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge,
//     publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do
//     so, subject to the following conditions: The above copyright notice and this permission notice shall be included in all copies or
//     substantial portions of the Software.  THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED.
//
// (The copyright holder list above is as seekpath's LICENSE.txt opens; its first lines were read 2026-12-11.)
//
// THE MAP TO THE RUN'S CELL is exact and rational: with the standard setting's (a_s b_s c_s) = (a b c) P^{-1} (its transformation P), the
// rotation R of its idealization, and HPKOT's primitive (a_p b_p c_p) = (a_s b_s c_s) Q (Table 3's P, or the Niggli cell for aP), a point k_p in the
// primitive reciprocal basis is k = (Q^{-1} P)^T k_p in the run's reciprocal basis -- R and the idealization drop out.
export module qchem.Symmetry.Lattice_3D.BandPathHPKOT;
import std.compat;
export import qchem.Types;                           // rvec3_t
export import qchem.Matrix3D;                        // the cell matrix
export import qchem.Outcome;                         // a refusal with its reason
export import qchem.Symmetry.Lattice_3D.CrystalIdentifier;   // CrystalIdentity: what the tables are keyed on

export namespace qchem::Symmetry::Lattice_3D
{

//! A crystal's HPKOT band path, in the RUN'S reciprocal basis.
struct HPKOTPath
{
    int                       spaceGroup = 0;    //!< the International number (1..230), from the identity's standard setting
    std::string               international;     //!< its short Hermann-Mauguin symbol ("Fd-3m")
    std::string               bravais;           //!< the Bravais lattice ("cF", "tP", "aP", ...)
    std::string               extendedBravais;   //!< HPKOT's case ("cF2", "tI1", "aP3", ...): what picks the labels and the path
    std::vector<std::string>  labels;            //!< every point the case defines, HPKOT's labels in display form ("Γ", "X", "Σ₀", "W₂")
    std::vector<rvec3_t>      points;            //!< ... at k FRACTIONAL in the run's reciprocal basis (labels' order)
    //! The path, as HPKOT states it: (from, to) label pairs.  Consecutive pairs that do not share a label are a JUMP (a new segment).
    std::vector<std::pair<std::string,std::string>> segments;
    std::vector<std::string>  notes;             //!< HPKOT's edge-case warnings (a cell on the border between two cases), one line each
    //! The point labelled \a label; THROWS when the case has none.
    rvec3_t Point(const std::string& label) const;
};

//! \brief THE HPKOT PATH of a crystal whose identity is \a id (a \c CrystalIdentifier's answer for its cell), with time reversal (a
//! non-magnetic crystal's convention: no augmented -k path), in the identified cell's reciprocal basis.  \a reducer: the face whose Niggli
//! reduction standardizes a TRICLINIC cell (asked only for aP); \a tolerance its tolerance.  FAILS (the reason) when \a id has no
//! standard setting (\c CrystalIdentity::whyNoStandard) or the reduction is refused.
Outcome<HPKOTPath, std::string> MakeHPKOTPath(const CrystalIdentity& id, const CrystalIdentifier& reducer, double tolerance);

} // namespace qchem::Symmetry::Lattice_3D
