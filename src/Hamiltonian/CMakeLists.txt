add_library(qcHamiltonian) 
target_sources(qcHamiltonian PRIVATE 
    Imp/Energy.C 
    Imp/Factory.C
    Imp/Model.C                           # the model vocabulary's bodies (split from Factory, D-BUILD-BLAST)
    Imp/Difference.C                      # ΔH: the term-by-term difference of two Hamiltonian samples (D-TERMS-OMIT-HF step 3b)
    Imp/TermRole.C                        # the term role set's printed form (D-TERMS-OMIT-HF step 3, user rulings 2026-12-20)
    Imp/Dispersion.C                      # the D3 names and radius convergence (OpenWork §2 D3 row, lane A 2026-12-02)
    Internal/Imp/DiracKinetic.C
    Internal/Imp/RestMass.C 
    Internal/Imp/Ven.C
    Internal/Imp/Ven_Forces.C             # Ven's force (GeometryOptimizationPlan §13.2; 2026-11-08)
    Internal/Imp/Vee_FitDunlap_Forces.C   # the Dunlap Hartree force (GeometryOptimizationPlan §13.2; 2026-11-08)
    Internal/Imp/Vee_Fit_Forces.C         # the first-order fitted Hartree force (GeometryOptimizationPlan §13.2; 2026-11-09)
    Internal/Imp/Vee_Fit_Virials.C        # its virial (CellHalf_Design §5; lane H 2026-11-10)
    Internal/Imp/PP_Forces.C              # the two PP terms' forces (GeometryOptimizationPlan §13.2; 2026-11-08)
    Internal/Imp/HF_Forces.C              # the HF Coulomb and exchange forces (GeometryOptimizationPlan §13.2; 2026-11-08)
    Internal/Imp/PP_Local.C
    Internal/Imp/PP_NonLocal.C
    Internal/Imp/HF_HT.C
    Internal/Imp/Vee.C
    Internal/Imp/Vxc.C
    Internal/Imp/Vee_Fit.C
    # The periodic (plane-wave / GPW) term set -- ONE module interface, five implementation units, the
    # same shape Internal/Terms.C has always had.  Split 2026-09-08 out of a single 1213-line TU.
    Internal/Imp/PWTerms_PP.C
    Internal/Imp/PWTerms_PP_Forces.C      # the PW PP structure-factor forces (GeometryOptimizationPlan §13.2; 2026-11-08)
    Internal/Imp/PWTerms_PP_Virials.C     # the PW PP virials (CellHalf_Design §5; lane H 2026-11-10)
    Internal/Imp/PWTerms_XC.C
    Internal/Imp/Vxc_Forces.C             # the XC term's force at fixed D (GeometryOptimizationPlan §13.2; lane B)
    Internal/Imp/Vxc_Virials.C            # its virial at fixed D (CellHalf_Design §5; lane H 2026-11-10)
    Internal/Imp/Hubbard.C                # DFT+U (programme step 5, 2026-09-19)
    Internal/Imp/Hubbard_Forces.C         # DFT+U force and virial at fixed D (lane A 2026-12-01)
    Internal/Imp/ACBN0.C                  # DFT+U increment 3: the ACBN0 (U,J) estimator (2026-09-21)
    # ⚠ THE SAMPLING ENGINE -- its OWN module since 2026-09-08 (qchem.Hamiltonian.Internal.DensitySampler).
    # It is not "H_ij and E from a density" and does not belong in this library; the module boundary is the
    # step that makes the library move a CMake change instead of surgery.  The HOME is an open decision:
    # it cannot go to qcFitting (that would close a cycle -- see the module header).
    # doc/CleanupCandidates.md R1.0e.
        Internal/Imp/HamiltonianImp.C
    Internal/Imp/HamiltonianForces.C      # the force fold over the terms (GeometryOptimizationPlan §13; 2026-11-08)
    Internal/Imp/Hamiltonians.C 
    Internal/Imp/TermFactories.C          # the molecular term factories (V-HAM-COMPOSE, lane S 2026-11-25)
    Internal/Imp/PWTermFactories.C        # the plane-wave term factories (V-HAM-COMPOSE PW remainder, lane G 2026-12-12)
    Internal/Imp/Mixed.C                  # the linear mixer term (V-HAM-COMPOSE step 3, lane S 2026-11-26)
    Internal/Imp/SlaterExchange.C         # e_x, and Enzyme's v_x / f_x (the plugin rides this file)
    Internal/Imp/VWN_Correlation.C        # e_c, and Enzyme's v_c / f_c (the plugin rides this file)
    Internal/Imp/Libxc_LDA.C
    Internal/Imp/Libxc_GGA.C              # one libxc GGA functional, the batch face (GGA stage 1, 2026-11-20)
    Internal/Imp/GGAFunctional.C          # the forgotten-gradient detector (GGA stage 2, 2026-11-21)
    Internal/Imp/Vxc_DFT_GGA.C            # the GGA XC term on the density-gradient quadrature (GGA stage 2, 2026-11-21)
    )
target_sources(qcHamiltonian PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES 
    Energy.C  
    Hamiltonian.C 
    HubbardEstimator.C
    HubbardChannels.C                     # the +U projectors, public (LinearResponsePlan R0)
    HubbardUTarget.C                      # the writes a U estimator makes to the +U term (LinearResponsePlan §3d Q6)
    HubbardHandle.C                       # the run's handle on its +U term, beside the Hamiltonian (user ruling 2026-12-12)
    TransitionFock.C                      # δF, the response kernel's answer (LinearResponsePlan C2)
    Factory.C
    Model.C                               # the model vocabulary + admission rules, light imports (D-BUILD-BLAST)
    XCQuadrature.C                        # the built XC quadrature + molecular share records a caller hands in (D-BUILD-BLAST)
    Dispersion.C                          # the dispersion model and its D3 evaluation (simple-dftd3, OPTIONAL)
    Types.C
    Difference.C                          # TermValues + ΔH, built by operator- (user rulings 2026-12-20)
    TermRole.C                            # what a term IS: the closed physics role list (user rulings 2026-12-20)
    Internal/HamiltonianImp.C 
    Internal/GeometryGradient.C           # the term face of the analytic force (GeometryOptimizationPlan §13.2; 2026-11-08)
    Internal/HamiltonianTerm.C 
    Internal/Hamiltonians.C 
    Internal/TermFactories.C              # the molecular term factories (V-HAM-COMPOSE, lane S 2026-11-25)
    Internal/PWTermFactories.C            # the plane-wave term factories (V-HAM-COMPOSE PW remainder, lane G 2026-12-12)
    Internal/Mixed.C                      # the linear mixer term (V-HAM-COMPOSE step 3, lane S 2026-11-26)
    Internal/ExchangeFunctional.C  
    Internal/SlaterExchange.C
    Internal/VWN_Correlation.C
    Internal/Hubbard.C                    # DFT+U: Hubbard_U + LowdinProjector (born on MatrixForward/Adjoint)
    Internal/ACBN0.C                      # DFT+U increment 3: ACBN0 realises HubbardUEstimator over HubbardProjection
    Internal/Libxc_LDA.C
    Internal/GGAFunctional.C
    Internal/Libxc_GGA.C
    Internal/Vxc_DFT_GGA.C                # the GGA XC term (GGA stage 2, 2026-11-21)
    Internal/IonIon.C
    Internal/Dispersion.C                 # Edisp_D3: the D3 dispersion term (IonIon's shape)
    Internal/Kinetic.C
    Internal/Terms.C
      Internal/PWTerms.C
)

   
set_property(TARGET qcHamiltonian PROPERTY CXX_STANDARD 23)
target_include_directories(qcHamiltonian PRIVATE 
    ${QCHEM_LIBXC_BUILD}
    )
target_include_directories(qcHamiltonian SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(qcHamiltonian PUBLIC qcAutoDiff qcBasisSet qcFitting qcOrbitals qcSymmetry qcMeshFactory qcStructure qcMesh qcMath qcCommon qcLASolver qcPseudopotential xc)
target_compile_definitions(qcHamiltonian PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})

# THE ONE PLACE THAT DECIDES whether D3 exists (lane G's ruling 2026-12-02: simple-dftd3 is OPTIONAL, no #ifdef): qchem.Hamiltonian.Dispersion's
# library-dependent unit is the one that calls simple-dftd3 when the prefix has it, and the one that refuses by name when it does not.
if(QCHEM_DFTD3_FOUND)
    target_sources(qcHamiltonian PRIVATE Imp/Dispersion_dftd3.C)
    target_link_libraries(qcHamiltonian PRIVATE dftd3)
else()
    target_sources(qcHamiltonian PRIVATE Imp/Dispersion_absent.C)
endif()



add_subdirectory(tests)

# The LDA functionals' potentials and kernels are Enzyme's derivatives of their energies (Enzyme REQUIRED, family 2,
# 2026-11-09); only these two files carry the plugin.
qchem_enzyme_sources(qcHamiltonian Internal/Imp/SlaterExchange.C Internal/Imp/VWN_Correlation.C)
