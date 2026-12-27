# Tests for qcHamiltonian

add_executable(UTHamiltonian ../../Common/tests/gtestmain.C
   Libxc.C
   LDA_XC.C
   DensityProjectionMemo.C   # a density keeps its own projections: once per key, bit-identical across threads (lane G option A, 2026-12-06)
   GGA_Periodic.C       # the periodic point route: grad rho and the w gather on Bloch + real TRIM blocks (GGA stage 3, 2026-11-21)
   GGA_Raster.C         # the raster GGA: spectral grad rho, the v - div w gather, H = dE/dD (lane S 2026-12-09)
   GGA_Term.C           # the GGA XC term on the molecular point route: H = dE/dD (GGA stage 2, 2026-11-21)
   GGA_XC.C             # the libxc GGAs: derivatives vs FD of e, the batch face vs the point face (GGA stage 1, 2026-11-20)
   EagerRefresh.C
   EnergyBreakdown.C
   EnergyIsARead.C      # each term's energy reads what its refresh built and refuses another density (V-ENERGY-LAZY-FIT, 2026-12-26)
   RealComplexTerms.C   # the real/complex term twins on the GPW basis (from IntegrationTests 2026-09-15, TE phase 5)
   GPW_XC_FD.C          # the E_xc/H_xc FD-consistency probes (idem)
   Orthogonalize.C      # LASolver orthogonalization through a real atomic Hamiltonian (idem)
   PW_Terms.C           # the plane-wave term tests against the basis's direct-grid oracles (idem)
   Hubbard.C            # DFT+U: the LowdinProjector forward/adjoint pair (2026-09-19)
   VxcProductSpace.C    # V-XC-ONE-TERM: every {structure} x {fit} x {points} cell vs its table row (2026-10-31)
   DeltaFitHartree.C    # the δ-fit Hartree route: the direct Coulomb sum against a closed form (2026-11-06)
   MolecularHartreeResponse.C   # the fitted molecular Hartree's linear response: Dunlap at Delta N = 0 = FD of its Fock (lane A 2026-12-19)
   Mixed.C              # the linear mixer term: 1*T+0*T' = T bit for bit, a*T+(1-a)*T = T (V-HAM-COMPOSE step 3, 2026-11-26)
   XCQuadratureHandIn.C # the handed-in XC quadrature: accepted at its own geometry/recipe/ops, a throw elsewhere (hub option B stage 1, 2026-11-30)
   RangeAudit.C         # the quotient range audit's term body on a toy near-singular block (2026-11-26)
   Difference.C         # ΔH = H1[D] - H2[D]: pairing by role, refusals, readings, ΔH - ΔH, a real sample (D-TERMS-OMIT-HF step 3b)
   TermRoles.C          # what a term IS: the role set and the XC functionals' own roles (D-TERMS-OMIT-HF step 3, user rulings 2026-12-20)
   Dispersion.C         # D3 in the code's conventions (FD of E), its radius converged to eps (OpenWork §2 D3 row, lane A 2026-12-02)
)

target_compile_definitions(UTHamiltonian PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET UTHamiltonian PROPERTY CXX_STANDARD 23)

target_include_directories(UTHamiltonian PRIVATE
    ${QCHEM_JSON_INCLUDE}
    ${QCHEM_BSPLINE_INCLUDE}
    ${QCHEM_GTEST_INCLUDE}
    ${QCHEM_LIBXC_BUILD}
)
target_include_directories(UTHamiltonian SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)

# xc supplies the raw libxc C API exercised by Libxc.C and the oracle side of LDA_XC.C;
# qcHamiltonian supplies the production VWN_Correlation under test.
# qcLattice_BS + qcChargeDensity + qcFactory: the moved tests build GPW / periodic densities / a hydrogen atom
# basis as FIXTURES for the terms under test.  Siblings and leaves of qcHamiltonian, never anything above it.
target_link_libraries(UTHamiltonian PRIVATE qcPW_TestFields qcHamiltonian qcLattice_BS qcChargeDensity qcFactory xc lapack blas qcTesting gtest)

qchem_discover_tests(UTHamiltonian)
