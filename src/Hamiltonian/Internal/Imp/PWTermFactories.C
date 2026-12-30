// File: Hamiltonian/Internal/Imp/PWTermFactories.C  The plane-wave term factories (V-HAM-COMPOSE, the PW remainder; lane G 2026-12-12).
// The bodies moved here unchanged from Ham_PW_DFT::BuildTerms (Imp/Hamiltonians.C): a pure move, no number moves.
module qchem.Hamiltonian.Internal.PWTermFactories;
import std.compat;
import qchem.Hamiltonian.Internal.Hamiltonians;    // BuildsXCQuadrature, XCQuadratureParams, RequireBuiltFrom: the solid door's quadrature rules
import qchem.Hamiltonian.Internal.Terms;           // Vee_Fit
import qchem.Hamiltonian.Internal.PWTerms;         // Ven_PP_Short/Long/NonLocal, cVxc_DFT
import qchem.Hamiltonian.Internal.IonIon;          // IonIon<dcmplx>: the Ewald sum
import qchem.Hamiltonian.Internal.Vxc_DFT_GGA;     // the GGA XC term (GGA stage 3)
import qchem.Hamiltonian.Internal.SlaterExchange;  // OrDefaultLDA
import qchem.Hamiltonian.Internal.VWN_Correlation;
import qchem.Types;                                // dcmplx
import qchem.Fitting.CoulombOperator;              // MakeGSpaceDensityFitter
import qchem.Structure;
import qchem.Reporting;                            // the nonlinearMesh route announcement, the setup buckets
import qchem.Timing;      // the timing ledger
import qchem.BasisSet.G_FieldEvaluator;            // G_OrbitalPairBall: does the plane-wave Vxc ball hold every orbital pair (the rho axis)
import qchem.ChargeDensity.DensitySampler;         // MakeDensitySampler, MakeDensityGradientSampler, MakeAuxiliaryFitSampler

namespace qchem::Hamiltonian
{

std::vector<std::shared_ptr<ExFunctional>> OrDefaultLDA(std::vector<std::shared_ptr<ExFunctional>> xc)
{
    if (xc.empty()) return {std::make_shared<SlaterExchange>(2.0/3.0), std::make_shared<VWN_Correlation>()};
    return xc;
}

std::vector<cTerm> MakePWPPTerms(const PWTermContext& ctx, const Pseudopotential::LocalPotential& loc, const Pseudopotential::SeparablePotential* nl,
                                 std::shared_ptr<const BasisSet::cFIT_CD_ABS> raster)
{
    // The local-PP RANGE SPLIT is three separate terms, so the term list states the physics and no term has to re-ask at run time what the
    // model is (see the PWTerms.C header).  A future no-local-PP build would simply not call this factory's two Ven_PP_* lines.
    std::vector<cTerm> out;
    out.push_back(cTerm::Of(new Ven_PP_Short(ctx.St(), &loc, ctx.NumElectrons())));   // electron-ion SHORT-range local (+ short G=0, N fixed)
    out.push_back(cTerm::Of(new Ven_PP_Long (ctx.St(), &loc, ctx.NumElectrons(), std::move(raster))));   // electron-ion LONG-range core charge (+ long G=0, N fixed)
    if (nl) out.push_back(cTerm::Of(new Ven_PP_NonLocal(ctx.St(), nl)));              // KB projectors -- omitted for a local-only PP
    return out;
}

cTerm MakePWCoulombTerm(const PWTermContext& ctx, const CoulombFitSlot<dcmplx>& coulombFit)
{
    // The Hartree (CD) fit basis is created ONCE from the basis's factory (never assuming orbital==fit), exactly as the molecular DFT
    // factory builds Vee_FitDunlap's fit basis -- rho is cell-periodic so it is Gamma (k=0).  Analytic: no mesh
    // (BasisSet_DFT::CreateCDFitBasisSet).  The density (CD) fit takes no knob: its ball is the exact difference-set cover of rho[D]
    // (2026-11-11).
    const auto& orbitals=BasisSet::RequireDFT(ctx.Basis(), "MakePWCoulombTerm");
    std::shared_ptr<const BasisSet::cFIT_CD_ABS> CFitBasis;
    {
        qchem::report::Timed timed("setup: Hartree CD fit basis");
        // The run's ONE Coulomb fit (S2b): every Hamiltonian the facade builds on this basis shares it through the slot.
        CFitBasis=BuildTermFit<BasisSet::cFIT_CD_ABS>("Vee_Fit", "Hartree ρ fit",
            [&]{return OneCoulombFit(coulombFit, [&]{return orbitals.CreateCDFitBasisSet(ctx.St().get(), {});});});
    }
    // electron-electron Hartree V_H[rho]: the first-order fitted term on the plane-wave density fitter (V-ONE-OF-N 3b); the fit basis also
    // carries the response half's δV_H(G+q).  The cell's VALENCE count (the run's resolved Nelec, the same N the two Ven_PP_* G=0 terms
    // fix): the fit's Ω ρ̃(0) against it is the Hartree charge diagnostic (D-PW-HARTREE-N; it was 0, off, before every constructor took N).
    return cTerm::Of(new Vee_Fit<dcmplx>(Fitting::MakeGSpaceDensityFitter(orbitals, CFitBasis), ctx.NumElectrons(), CFitBasis));
}

namespace {
//! The handed-in XC quadrature, checked against this call's inputs (\c RequireBuiltFrom throws on any difference) and reported in place of
//! the build rows.  SHARED, never copied: the mesh is immutable once built, and each consumer owns its sampling slot (its sampler's
//! \c SamplingTarget, sized from this call's \c MeshParams::sampling), so two Hamiltonians on one quadrature cannot write into each other.
BasisSet::FitQuadrature HandedInQuadrature(const XCQuadrature& q, const qcMesh::MeshParams& mp, const qcMesh::MeshMaker& meshMaker,
                                           const qcMesh::SymmetrySource& symmetry)
{
    RequireBuiltFrom(q, mp, meshMaker, symmetry);
    {
        qchem::report::Scope here("nonlinearMesh");
        qchem::report::Set("xcQuadrature", "handed in, built by "+q.builtBy);
        qchem::report::Set("points", (long)q.quadrature.size());   // the console line's count, in the report too: a pilot-settled solid's mesh size
    }
    std::cout<<"[XC quadrature] handed in, built by "<<q.builtBy<<" ("<<q.quadrature.size()<<" points): not rebuilt"<<std::endl;
    return q.quadrature;   // a FoldedMesh copy shares its shared_ptr<const Mesh>: no point is copied
}
//! WHICH BLOCKS FOLD (D-KFOLDABLE-CAST F, user rulings 2026-12-04): this factory holds the run's lattice basis, so it is the one place that
//! knows which of its blocks are irrep blocks of one parent; it hands the XC sampler their fold faces, and no client discovers one on a
//! block.  The one cross-cast (abstract -> abstract, onto the fold face) is the factory's: the constructor/factory convention concentrates
//! concrete knowledge here.  A real TRIM child joins under its own scalar.  A plane-wave basis has no fold face: an empty plan.
BasisSet::FoldPlan FoldPlanOf(const cbs_t& bs)
{
    BasisSet::FoldPlan plan;
    bs.ForEachBlock([&]<class U>(size_t, const BasisSet::Orbital_1E_IBS<U>* b)
    {
        if (const auto* f=dynamic_cast<const BasisSet::IrrepFoldAdjoint<U>*>(b)) plan.Add(*b, *f);
    });
    return plan;
}
} //anon

cTerm MakePWXCTerm(const PWTermContext& ctx, const XCChoice& xcChoice, const XCRoute& route, ChargeDensity::LatticeSummedSet vxcAux,
                   std::shared_ptr<const XCQuadrature> given, SpinGroup g)
{
    // A hybrid needs its a*K beside the (1-a)-scaled exchange, and the periodic route has no exact exchange: the setup and the solid
    // factory refuse it first, so reaching here is a broken invariant.
    if (xcChoice.exactExchange!=0.0)
        throw std::logic_error("MakePWXCTerm: a hybrid reached the plane-wave XC factory (there is no periodic exact exchange)");
    if (xcChoice.gga && !xcChoice.parts.empty())
        throw std::logic_error("MakePWXCTerm: an XC choice holds both a GGA and LDA parts (at most one)");
    const st_t& st=ctx.St();
    const cbs_t* bs=ctx.Basis();
    const qcMesh::MeshParams& quadratureMesh=ctx.QuadratureMesh();
    const qcMesh::MeshMaker& meshMaker=ctx.MeshMaker();
    const qcMesh::SymmetrySource& symmetry=ctx.Symmetry();
    // The functionals FIRST: their GridCutoffFactor() sets how dense the fit grid must be (the CP2K REL_CUTOFF seam).  The parts share ONE
    // Vxc fit basis, so it takes the DENSEST of them.  Default LDA: Dirac + VWN5 (a GGA's fit grid is then the default LDA's, as before).
    const std::vector<std::shared_ptr<ExFunctional>> parts=OrDefaultLDA(xcChoice.parts);
    // The FIT/GRID separation (doc/SymmetryUpgradePlan.md §6a, user 2026-08-01): WHICH fit basis
    // represents v_xc (VxcFit) and WHICH real-space grid quadratures it (quadratureMesh.cellKind) are
    // ORTHOGONAL choices.  Auto = the historical pairing (Delta on Becke, PlaneWave on the raster).
    // The route ANNOUNCES itself (user pin: the console always says which XC route is in play --
    // this is the one selection site).
    const bool becke = quadratureMesh.cellKind==qcMesh::UnitCellKind::Becke;
    const VxcFit fit = route.fit;
    // ★★★ AUTO NOW READS THE GRID ALONE.  The rule used to be `becke || polarized`, and the `polarized`
    // half was a CONFLATION of two orthogonal things (user, 2026-08-28: *"polarization and XC grids ... in
    // my mind they have nothing to do with each other ... the user should be able to select any XC grid,
    // and pol and unpol systems, with no if statements in the code blocking that"*).  It was there only
    // because PairDensitySampler::RhoPol threw; that route is spin-native as of the same day, so the
    // coupling has nothing left to stand on.
    //
    // ⚠ WHAT THE COUPLING COST, measured before it was removed: it forced EVERY polarized run onto the Φ
    // table whatever its grid, so a polarized run could never take the collocation route -- the one CP2K
    // uses, and the only VARIATIONAL one (H_xc = dE_xc/dD to machine precision, gate
    // GPW.RawXCConsistencyFD).  On MnO with the Becke mesh vetoed that meant 1805 s CPU and 4.5 GB of Φ
    // tables over 571787 uniform points, against 584 s and 491 MB with Becke.  It also meant CP2K_COMPAT=1
    // could not reach CP2K's own XC algorithm, which is the whole point of the switch.
    //
    // Delta remains available on EITHER grid -- it is the general route, and the only one on a Becke mesh
    // (no G-space raster).  What is gone is the run PROPERTY steering the grid decision.
    const bool delta = fit==VxcFit::Delta || (fit==VxcFit::Auto && becke);
    // A STATED fit that is neither δ nor PlaneWave (Auxiliary) is not resolved here: it reaches the fit-basis factory
    // as stated, which refuses it (a pin-30 gap).  Until 2026-10-31 the `delta ? Delta : PlaneWave` below turned it
    // into the plane-wave route SILENTLY -- found by the Vxc product-space UT (UTHamiltonian VxcProductSpace).
    const VxcFit resolved = fit==VxcFit::Auxiliary ? fit : (delta ? VxcFit::Delta : VxcFit::PlaneWave);
    // A PlaneWave fit ON a Becke grid (I3, V-XC-ONE-TERM step 4, lane S 2026-11-14): the ball's Fourier series of rho evaluated AT the
    // Becke points, rho_P(r_g) = sum_G rho~(G) e^{iG.r_g} (rho~ linear in D), E = sum_g w_g e(rho_P(r_g)), and H = the exact adjoint:
    // v~(G) = (1/Omega) sum_g w_g v_g e^{-iG.r_g} contracted with <ij|G> -- ONE functional, H = dE/dD (the projected strategy on a point
    // set, \c ProjectedDensitySampler).  The quadrature is built for it as for the delta route.  What rho_P IS splits on the orbital
    // basis: a ball holding every orbital pair (plane-wave orbitals) gives rho_P = rho[D], either value of xc.rho; any other (GPW)
    // gives P rho, so it serves xc.rho fit, and xc.rho exact is REFUSED there by name (user ruling 2026-11-14, option (ii)) -- XC of
    // rho[D] on Becke points IS the delta cell, and a plane-wave-fitted v of rho[D] would break H = dE/dD.
    const bool ballOnBecke = resolved==VxcFit::PlaneWave && becke;
    // The user's mesh knobs (WHICH POINTS) + the functional's fit-grid density; the REPRESENTATION travels as its own argument.
    const qcMesh::MeshParams xc=XCQuadratureParams(quadratureMesh, parts);

    // ONE factory call and ONE ask for XC terms, whatever the combination (2026-08-22).  The fit basis
    // comes back CARRYING its quadrature -- delta functions on a Becke or uniform cell mesh, or plane
    // waves on their raster -- and the sampler factory decides everything downstream of that: which assembly
    // strategy the basis can support, and that the exchange/correlation pair shares one.  None of that is
    // this factory's business: it states the MODEL (which functionals, polarized or not) and nothing else.
    // TWO CONCEPTS, TWO LINES (user, 2026-10-05): the INTEGRATION GRID and the Vxc FIT BASIS are different things even where they
    // coincide numerically (a delta fit on the quadrature's own points), so the quadrature line never says "fit".
    std::cout<<"[nonlinear mesh] "
             <<(becke ? "periodic BECKE atom-centred mesh (details on the [Becke grid] line)"
                      : delta ? "uniform cell mesh" : "uniform real-space raster of the density's {G} ball (details on the [uniform grid] line)")
             <<std::endl;
    std::cout<<"[Vxc fit] "
             <<(delta ? "delta functions on the XC quadrature's points (the trivial fit: v_xc sampled at each point)"
                      : "plane waves on the {G} ball")
             <<std::endl;
    // The ROUTE states the nonlinear mesh's kind one level into the caller's context (the facade's "hamiltonian"); the quadrature
    // factory reopens the same "nonlinearMesh" scope and its mesh builder adds the mesh's own fields beside it (a fit basis
    // announces its own grid separately, in its term, as vxcFitGrid).  Relative, never a root-anchored key (user ruling 2026-11-02).
    {
        qchem::report::Scope here("nonlinearMesh");   // V-NONLINEAR-MESH ruling 3(a): was "xcQuadrature", a clean cut
        qchem::report::Set("kind", becke ? "Becke" : delta ? "DeltaUniform" : "PlaneWave");
    }
    // ONE factory call still makes every representation decision.  On the δ route the run's XC QUADRATURE (mesh + atomic
    // partition + orbit fold + Shubnikov tags) is built FIRST, by the point's mesh maker under the run's symmetry source
    // (V-MESH-FACTORY §4.1), and goes IN to the factory -- it is constitutive of a δ basis -- and then down to the terms.  The
    // Hamiltonian does not read it, does not know what is in it, and pays for no mesh on the raster route.
    BasisSet::FitQuadrature quadrature;
    const auto& orbitals=BasisSet::RequireDFT(bs, "MakePWXCTerm");
    std::shared_ptr<const BasisSet::cFIT_SF_ABS> XFitBasis;
    {
        // EXCLUSIVE of "setup: becke mesh build", which happens inside here and has its own bucket -- so
        // this one reads as the fit basis's OWN construction over an already-built mesh.
        qchem::report::Timed timed("setup: Vxc fit basis (mesh build is its child)");
        const bool buildsQuadrature = resolved==VxcFit::Delta || ballOnBecke || resolved==VxcFit::Auxiliary;
        if (buildsQuadrature!=BuildsXCQuadrature(quadratureMesh, fit))
            throw std::logic_error("MakePWXCTerm: BuildsXCQuadrature disagrees with the route's own resolution -- update the one or the other");
        if (buildsQuadrature && given)
            quadrature=HandedInQuadrature(*given, xc, meshMaker, symmetry);   // built ONCE elsewhere, checked against this call's inputs
        else if (buildsQuadrature)
        {
            qchem::report::Timed timed("setup: XC quadrature build (mesh + fold are its children)");
            quadrature=BuildMeshQuadrature(meshMaker, symmetry, xc);
        }
        // The periodic A1 fit (V-XC-ONE-TERM step 6) is not a fit basis this factory can return (it is REAL; the complex lineage's fit
        // factory returns a complex fit, and a real one there would change a tier-1 hub): XFitBasis is then the delta basis on the XC points,
        // through which its strategy samples rho[D], and the A1 set comes from the caller and is held by the strategy.
        const VxcFit asFitBasis = resolved==VxcFit::Auxiliary ? VxcFit::Delta : resolved;
        XFitBasis=BuildTermFit<BasisSet::cFIT_SF_ABS>("Vxc_DFT", "Vxc fit", [&]{return orbitals.CreateVxcFitBasisSet(st.get(), asFitBasis, {.quad=&quadrature, .raster={.cover=xc.relCutoff}, .phiTables=route.phiTables});});
    }
    // THE RHO AXIS ON THE PLANE-WAVE FIT (the solid door's, since step 4).  A ball that holds every orbital pair has P rho = rho[D]: both
    // values of xc.rho are one cell.  Any other ball (GPW) splits them, and a cell with no realization is REFUSED (invalid_argument: the
    // caller did not ask \c qchem.XCRhoPolicy first), never run as the other value of the axis.
    const auto xcPoints=quadrature.GetMesh();   // the XC point set, held past the moves below (null on the ball's own raster: its group is the fit's)
    BasisSet::FoldPlan folds=FoldPlanOf(*bs);   // the irrep blocks the XC sampler may walk together (D-KFOLDABLE-CAST)
    std::shared_ptr<const ChargeDensity::DensitySampler> a1Sampler;   // the periodic A1 cells' strategy, else empty (the factory decides)
    if (resolved==VxcFit::Auxiliary)
    {
        // THE PERIODIC A1 SET (V-XC-ONE-TERM step 6, controller 2026-11-15): the molecular A1 Vxc set (A1_exch, Z <= 54) on the cell's sites,
        // lattice-summed at Gamma -- a REAL Gamma GPW block over it (\a vxcAux) supplies the analytic lattice-summed overlap and the
        // image-summed point values.  The CALLER builds it (the facade, which links the Gaussian factories this library does not).
        if (!vxcAux)
            throw std::invalid_argument("Ham_PW_DFT: the periodic A1 Vxc fit needs its real Gamma set (the A1_exch set on the cell's sites), "
                                        "which the caller builds and hands in");
        const auto& a1=vxcAux;
        if (route.rho==XCρ::Fit)
            throw std::invalid_argument("Ham_PW_DFT: xc.rho fit on the periodic A1 Vxc fit -- the A1 set is incomplete, so P rho is not rho[D], and "
                                        "XC must see rho[D] (doc/Pins.md pin 28; the rho axis retired 2026-11-15)");
        std::cout<<"[Vxc fit] the periodic A1 Gaussian set ("<<a1.set->GetNumFunctions()<<" functions, lattice-summed at Gamma), "
                 <<"v(rho[D]) fitted for H"<<std::endl;
        a1Sampler=ChargeDensity::MakeAuxiliaryFitSampler(orbitals, XFitBasis, std::move(quadrature), a1, route.xcSource, xc.sampling, folds);
    }
    else if (resolved==VxcFit::PlaneWave)
    {
        const auto* ball=dynamic_cast<const BasisSet::G_OrbitalPairBall*>(XFitBasis.get());   // abstract -> abstract
        const bool exactP = ball && ball->HoldsEveryOrbitalPair();
        if (!exactP && becke && route.rho==XCρ::Exact)
            throw std::invalid_argument("Ham_PW_DFT: the plane-wave Vxc fit on a Becke mesh at xc.rho exact over Gaussian (GPW) orbitals -- no "
                "ball holds a Gaussian pair product, so XC of rho[D] at the Becke points is the delta cell (state xc.fit Delta), or state a "
                "uniform XC mesh");
        if (!exactP && route.rho==XCρ::Fit)
            throw std::invalid_argument("Ham_PW_DFT: xc.rho fit on the plane-wave Vxc fit over Gaussian (GPW) orbitals -- no ball holds a Gaussian "
                "pair product, so P rho is not rho[D], and XC must see rho[D] (doc/Pins.md pin 28; the rho axis retired 2026-11-15)");
    }
    // SPIN-NATIVE (tier 4b) exchange must be channel-native: a spin-tagged SlaterExchange does NOT halve
    // rho, because it is fed rho_sigma per channel.  Correlation's two-channel face serves both cases.
    // EXCLUSIVE of "setup: XC-mesh Phi tables" (built inside, own bucket) -- so this reads as the term assembly around them.
    qchem::report::Timed timed("setup: XC term assembly (Phi tables are its child)");
    // The sampler is made HERE (not inside the term) so the built objects answer the admission (pin 30, Group face step 3b).  It is the
    // Hamiltonian's nonlinear mesh (V-NONLINEAR-MESH): the record carries it, and Add holds it before its one client, the XC term.
    cTerm t;
    if (xcChoice.gga)
    {   // GGA stage 3: the δ fit's density-gradient strategy and the GGA term on it; the raster GGA (lane S 2026-12-09): the uniform XC
        // raster's pair strategy with its spectral gradient.
        if (resolved!=VxcFit::Delta && resolved!=VxcFit::PlaneWave)
            throw std::invalid_argument("Ham_PW_DFT: a GGA samples the density gradient on the delta Vxc fit or the uniform XC raster only -- "
                                        "the setup should have refused this fit (policy GGARoute)");
        const bool rasterGGA = resolved==VxcFit::PlaneWave;
        const auto sites = rasterGGA ? meshMaker.MakeSitePartition(xc, symmetry) : nullptr;   // a raster's voxels carry no site blocks (as the LDA)
        auto gsampler=ChargeDensity::MakeDensityGradientSampler(orbitals, XFitBasis, std::move(quadrature), route.xcSource, folds, sites);
        RequireForcedWithinG(*gsampler, xcPoints.get(), *st);
        if (sites) ReportMeshClients(false, "Vxc_DFT_GGA", "sitePartition", sites->Describe());
        else       ReportMeshClients(false, "Vxc_DFT_GGA");
        t=cTerm::Of(new tVxc_DFT_GGA<dcmplx>(xcChoice.gga, gsampler, g));
        t.mesh=std::move(gsampler);
        return t;
    }
    // THE SITE PARTITION (controller ruling 2026-11-28): a raster's voxels carry no site blocks, so the raster strategies answer the
    // integrated site moments through the structure's own partition, the one the Becke mesh at these parameters builds in.
    const bool noSiteBlocks = !xcPoints || xcPoints->NSites()==0;   // a raster, or a uniform mesh under the delta fit
    const auto sites = noSiteBlocks ? meshMaker.MakeSitePartition(xc, symmetry) : nullptr;
    std::shared_ptr<const ChargeDensity::DensitySampler> sampler=a1Sampler ? a1Sampler
                                                                : ChargeDensity::MakeDensitySampler(orbitals, XFitBasis, std::move(quadrature), route.xcSource, sites,
                                                                                                    xc.sampling, folds);
    RequireForcedWithinG(*sampler, xcPoints.get(), *st);
    if (sites) ReportMeshClients(false, "Vxc_DFT", "sitePartition", sites->Describe());
    else       ReportMeshClients(false, "Vxc_DFT");
    t=cTerm::Of(new cVxc_DFT(std::make_shared<CompositeExFunctional>(parts), sampler, g));
    t.mesh=std::move(sampler);
    return t;
}

cTerm MakePWIonIonTerm(const PWTermContext& ctx, const Pseudopotential::LocalPotential& loc)
{
    // The Ewald sum is a real lattice computation, not a term ctor -- priced on its own so the "term ctors" residue beside it cannot be
    // blamed for it (or excused by it).
    qchem::report::Timed timed("setup: IonIon Ewald lattice sum");
    return cTerm::Of(new IonIon<dcmplx>(ctx.St(), loc.ZionFn()));   // ion-ion Ewald: Zion from the PP, not itsZ
}

} //namespace
