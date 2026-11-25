// File: BlazeCore.C  The ONE owner of Blaze's headers (module qchem.Blaze.Core).
//
// Blaze is textual (header-only expression templates), so whichever module interface #includes it absorbs it into its BMI.
// Before this module two interfaces did (qchem.Types and qchem.Blaze), so every importer of both saw two copies of each Blaze
// partial specialization, and clang 23's reduced BMIs could not merge them (MultTraitEval2, SolveTraitEval2 ... ambiguous).
// Here the headers sit in exactly one BMI, and what the rest of the code uses is EXPORTED by name -- the same pattern as
// libc++'s std.cppm (`export namespace std { using std::vector; }`) -- so a client never depends on reaching a declaration
// through another module's global-module fragment.
module;
#include <blaze/Math.h>
export module qchem.Blaze.Core;

export namespace blaze
{
    // Types and tags (qchem.Types' aliases, qchem.Blaze's helpers).
    using blaze::DynamicMatrix;
    using blaze::DynamicVector;
    using blaze::StaticVector;
    using blaze::SymmetricMatrix;
    using blaze::HermitianMatrix;
    using blaze::DiagonalMatrix;
    using blaze::UpperMatrix;
    using blaze::LowerMatrix;
    using blaze::IdentityMatrix;
    using blaze::Subvector;
    using blaze::DenseIterator;
    using blaze::blas_int_t;
    // Functions (qchem.Blaze re-exports them into qchem::blazem).
    using blaze::ctrans;
    using blaze::eigen;
    using blaze::heevx;
    using blaze::syevx;
    using blaze::declherm;
    using blaze::declsym;
    using blaze::svd;
    using blaze::inv;
    using blaze::solve;
    using blaze::clear;
    using blaze::subvector;
    using blaze::submatrix;
    using blaze::trans;
    using blaze::exp;
    using blaze::acos;
    using blaze::abs;
    using blaze::max;
    using blaze::min;
    using blaze::size;
    using blaze::isnan;
    using blaze::sqrt;
    using blaze::column;
    using blaze::row;
    using blaze::sum;
    using blaze::norm;
    using blaze::outer;
    using blaze::dot;
    using blaze::linspace;
    using blaze::diagonal;
    using blaze::isZero;
    using blaze::isSquare;
    using blaze::conj;
    using blaze::real;
    using blaze::potrf;
    using blaze::pstrf;
    using blaze::trtri;
    using blaze::begin;
    using blaze::end;
    // Operators (qchem.Blaze re-exports them into the global namespace).
    using blaze::operator==;
    using blaze::operator!=;
    using blaze::operator+;
    using blaze::operator-;
    using blaze::operator*;
    using blaze::operator/;
    using blaze::operator+=;
    using blaze::operator-=;
    using blaze::operator*=;
    using blaze::operator/=;
    using blaze::operator%;
    using blaze::operator<<;
}
// Blaze's storage-order / transpose flags are namespace-scope `constexpr bool`: INTERNAL linkage, so no module can export them
// (a modular Blaze fork would make them `inline constexpr`).  Until then they are re-declared here with external linkage.
export namespace qchem::blazeflags
{
    inline constexpr bool columnMajor  = blaze::columnMajor;
    inline constexpr bool rowMajor     = blaze::rowMajor;
    inline constexpr bool columnVector = blaze::columnVector;
    inline constexpr bool rowVector    = blaze::rowVector;
}
