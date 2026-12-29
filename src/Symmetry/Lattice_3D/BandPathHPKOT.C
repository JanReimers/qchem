// File: Symmetry/Lattice_3D/BandPathHPKOT.C  The literature band path of any crystal: Hinuma, Pizzi, Kumagai, Oba and Tanaka's HPKOT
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

//! \brief qchem.Symmetry.Lattice_3D.BandPathHPKOT: the lines in k space along which a crystal's bands are usually drawn.
//! \ingroup qcSymmetry
//!
//! The convention of Hinuma, Pizzi, Kumagai, Oba and Tanaka, Comp. Mat. Sci. 128, 140 (2017), DOI 10.1016/j.commatsci.2016.10.015.  It gives each crystal a list of named
//! points and the lines between them, chosen by its space group and the shape of its cell.
//!
//! \anchor SymmetryBandPath_usage
//! \par Usage
//! \include Symmetry/examples/BandPathHPKOT.C
export module qchem.Symmetry.Lattice_3D.BandPathHPKOT;
import std.compat;
export import qchem.Types;                           // rvec3_t
export import qchem.Matrix3D;                        // the cell matrix
export import qchem.Outcome;                         // a refusal with its reason
export import qchem.Symmetry.Lattice_3D.CrystalIdentifier;   // CrystalIdentity: what the tables are keyed on

export namespace qchem::Symmetry::Lattice_3D
{

//! A band path: named points and the lines between them, in the reciprocal axes of the given cell.
struct HPKOTPath
{
    int                       spaceGroup = 0;    //!< its number, 1 to 230
    std::string               international;     //!< its symbol, "Fd-3m"
    std::string               bravais;           //!< the lattice: "cF", "tP", "aP", ...
    std::string               extendedBravais;   //!< the convention's case: "cF2", "tI1", "aP3", ...
    std::vector<std::string>  labels;            //!< the names of the points: "Γ", "X", "Σ₀", ...
    std::vector<rvec3_t>      points;            //!< where they are, in the order of the names
    //! The lines, each from one name to another.  Where a line does not start at the end of the one before, the path jumps.
    std::vector<std::pair<std::string,std::string>> segments;
    std::vector<std::string>  notes;             //!< warnings, such as a cell on the border between two cases
    //! Where the point \a label is.  Throws when there is none of that name.
    rvec3_t Point(const std::string& label) const;
};

//! \brief The band path of the crystal \a id, without magnetic moments.
//!
//! \a reducer and \a tolerance serve a cell without any symmetry, whose lattice must first be reduced.  Fails, with the reason, when \a id has no standard cell.
Outcome<HPKOTPath, std::string> MakeHPKOTPath(const CrystalIdentity& id, const CrystalIdentifier& reducer, double tolerance);

} // namespace qchem::Symmetry::Lattice_3D
