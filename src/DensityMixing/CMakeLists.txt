# qcDensityMixing: the SCF density mixers (user 2026-12-22, doc/DensityMixingHomeDesign.md).  Every mixer mixes a DENSITY in one of its
# representations -- the density matrix D (linear, Pulay), the field rho-tilde(G) (Kerker, the G-space mixer), the spin channels (rho,m)
# or (up,dn) -- through the hub qchem.ChargeDensity's faces; the hand-off line comes from qcSCFAccelerator.  Its client is the SCF iterator.
add_library(qcDensityMixing)
target_sources(qcDensityMixing PRIVATE
    Imp/DensityMixer.C                    # the mixer factories (the one unit that names the concretes)
    Imp/FourierMixCD.C
    Internal/Imp/FieldMixer.C             # KerkerStep (the field algebra's one non-inline body)
    Internal/Imp/FieldExtrapolators.C     # the Pulay extrapolation over every channel's history
    Internal/Imp/GSpaceMixer.C            # the rho-tilde mixer's step (D9)
)
target_sources(qcDensityMixing PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    DensityMixer.C                        # abstract face + factories: the whole client surface
    FourierMixCD.C                        # the mixed field presented as a density
    Internal/FieldMixer.C                 # the G-space mixing vocabulary (GField, the filter, the ONE extrapolator face)
    Internal/LinearMixer.C
    Internal/FieldExtrapolators.C         # NoExtrapolation (Kerker), PulayExtrapolation
    Internal/PolarizedMixCD.C             # the polarized presentation + the channel basis
    Internal/GSpaceMixer.C                # the rho-tilde mixer (D9)
)

add_subdirectory(tests)

set_property(TARGET qcDensityMixing PROPERTY CXX_STANDARD 23)
target_include_directories(qcDensityMixing PRIVATE ${QCHEM_JSON_INCLUDE})
target_include_directories(qcDensityMixing SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(qcDensityMixing PUBLIC qcChargeDensity qcSCFAccelerator qcBasisSet qcStructure qcMesh qcMath qcCommon)
target_compile_definitions(qcDensityMixing PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
