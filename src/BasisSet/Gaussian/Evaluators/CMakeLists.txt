# Molecular evaluators (Goal B: lift the atom Evaluator pattern to PG).  Copied from
# Atom/Evaluators and diverging; interface-only for now (no Imp yet).
target_sources(qcGaussian_BS PRIVATE
    Internal/Boys/Imp/AuxillaryFJ.C
    Internal/Boys/Imp/AuxillaryData.C
    Internal/MnD/Imp/Triangle3D.C
    Internal/MnD/Imp/RNLM.C
    # PG_Cart_MnD Cartesian glue (Imp)
    Imp/ExponentSets.C                   # the ExponentSet partition (engine-free)
    Imp/FunctionList.C                   # a basis as plain data: what a block hands to an engine (engine-free)
    Internal/Imp/UniqueQuartets.C        # the stored four-centre integrals (engine-free)
    Imp/IntegralEngine.C
    Imp/MnD_Engine.C                     # the McMurchie-Davidson engine
    Imp/LibCint_Engine.C                 # the libcint engine
    PG_Cart_MnD/Imp/PGData.C
    PG_Cart_MnD/Internal/Imp/HermiteDensity.C
    PG_Cart_MnD/Imp/Polarization.C
    PG_Cart_MnD/Imp/GaussianRF.C
    PG_Cart_MnD/Imp/GaussianRF_AD.C      # GaussianRF::Gradient, Enzyme's (the plugin rides this file only)
    PG_Cart_MnD/Internal/Imp/Block.C
    PG_Cart_MnD/Internal/Imp/Hermite3.C
    PG_Cart_MnD/Internal/Imp/Hermite1.C
    PG_Cart_MnD/Internal/Imp/Hermite2.C
    # PG_Spherical_MnD (reuses PG_Cart_MnD + a cart->spherical transform)
    PG_Spherical_MnD/Imp/Evaluator.C
    # PG_LibCint: libcint's geometry gradients, the tests' check of ours
    PG_LibCint/Imp/Evaluator.C
)
target_sources(qcGaussian_BS PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    Evaluator.C
    ExponentSets.C
    FunctionList.C
    Internal/UniqueQuartets.C
    IntegralEngine.C
    MnD_Engine.C
    LibCint_Engine.C
    PG_Cart_MnD/Evaluator.C

    Internal/Boys/AuxillaryFJ.C
    Internal/MnD/Index3.C
    Internal/MnD/Triangle3D.C
    Internal/MnD/RNLM.C
    Internal/MnD/MnD.C

    # PG_Cart_MnD Cartesian glue (module interfaces)
    PG_Cart_MnD/PGData.C
    PG_Cart_MnD/Internal/HermiteDensity.C   # a density in Hermite Gaussians: its exact Hartree energy (lane H 2026-12-29)
    PG_Cart_MnD/Polarization.C
    PG_Cart_MnD/GaussianRF.C
    PG_Cart_MnD/Internal/Block.C
    PG_Cart_MnD/Internal/Hermite.C     # Hermite1/2/3 (Imp split below)

    PG_Spherical_MnD/Evaluator.C

    PG_LibCint/Evaluator.C
)
target_include_directories(qcGaussian_BS SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_include_directories(qcGaussian_BS PRIVATE ${PROJECT_SOURCE_DIR}/src)   # forward.H (the collocation-route tests' friend, E-b)
# libcint: the libcint engine's Imp includes cint_funcs.h (-> generated cint.h in the build tree) and links
# the static cint target.  PUBLIC link so UTGaussian_BS resolves the libcint symbols transitively.
target_include_directories(qcGaussian_BS PRIVATE
    ${QCHEM_LIBCINT_SOURCE}/include
    ${QCHEM_LIBCINT_BUILD}/include)
target_link_libraries(qcGaussian_BS PUBLIC cint)

# The Cartesian basis gradient is Enzyme's AD of the inline value leaves (doc/GeometryOptimizationPlan.md, the AD verdict).
qchem_enzyme_sources(qcGaussian_BS PG_Cart_MnD/Imp/GaussianRF_AD.C)
add_subdirectory(examples)
