add_library(qcChargeDensity) 
target_sources(qcChargeDensity PRIVATE 
    Imp/ChargeDensity.C  
    Imp/Carry.C                           # the carry rule's words, the one Löwdin step (V-PES-ISP 5b)
    Imp/Blocked_CD.C  
    Imp/TransitionDensity.C
    Imp/Factory.C
    Internal/Imp/IrrepCD.C
    Imp/Seed.C
    Imp/AtomicDensity.C
    Imp/NumericCD.C
    Imp/SeedCD.C
    Imp/FourierMixCD.C
    Imp/DensityMixer.C                    # the mixer factories (the one unit that names the concretes)
    Internal/Imp/FieldMixer.C             # KerkerStep (the field algebra's one non-inline body)
    Internal/Imp/FieldExtrapolators.C     # the Pulay extrapolation over every channel's history
    Internal/Imp/GSpaceMixer.C            # the ρ̃ mixer's step (D9)
    Imp/DensitySampler.C                  # the factory (public module's own Imp unit)
    Internal/Imp/DensitySampler_Singles.C
    Internal/Imp/DensitySampler_Pair.C
    Internal/Imp/DensitySampler_Projected.C   # P rho: the plane-wave ball (V-XC-ONE-TERM step 2)
    Internal/Imp/DensitySampler_FitAtPoints.C   # XC of a fitted density at a point set: the PW ball (I3), the periodic A1 (V-XC-ONE-TERM 4, 6)
)
target_sources(qcChargeDensity PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    ChargeDensity.C
    Carry.C                               # CarryRule, MoveRefusal, LowdinFrame: what MoveOnto speaks (V-PES-ISP 5b)
    Blocked_CD.C
    DensityMatrixDistance.C
    TransitionDensity.C
    Factory.C
    Seed.C
    AtomicDensity.C
    NumericCD.C
    SeedCD.C
    FourierMixCD.C
    DensityMixer.C                        # abstract face + factories: the whole client surface
    Internal/FieldMixer.C                 # the G-space mixing vocabulary (GField, the filter, the ONE extrapolator face)
    Internal/LinearMixer.C
    Internal/FieldExtrapolators.C         # NoExtrapolation (Kerker), PulayExtrapolation
    Internal/PolarizedMixCD.C             # the polarized presentation + the channel basis
    Internal/GSpaceMixer.C                # the ρ̃ mixer (D9)
    Types.C
    DensitySampler.C                      # abstract face + factory: the whole client surface
    Internal/DensitySampler.C             # the three concrete strategies
    Internal/FoldableBlock.C              # the k-fold face a periodic block answers (the composite gathers them)
    Internal/IrrepCD.C
    Internal/TransitionDensity.C          # the AO transition density concrete (friend: the FD oracle)
)

add_subdirectory(tests)

set_property(TARGET qcChargeDensity PROPERTY CXX_STANDARD 23)
target_include_directories(qcChargeDensity PRIVATE
    ${PROJECT_SOURCE_DIR}/src                       # forward.H (the unit-test friend declarations)
    ${QCHEM_JSON_INCLUDE})
target_include_directories(qcChargeDensity SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(qcChargeDensity PUBLIC qcFitting qcBasisSet qcSymmetry qcStructure qcMesh qcMath qcCommon)
target_compile_definitions(qcChargeDensity PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
target_compile_definitions(qcChargeDensity PRIVATE ${ChargeDensityDataPath})
