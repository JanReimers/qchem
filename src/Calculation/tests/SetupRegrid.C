// File: Calculation/tests/SetupRegrid.C  SolidSetup::Regridded: the one door a running calculation's grid edits (rasters, density ball,
// resolved flag) go through (OOD-SOLID-Cleanup row "Setup edits by copy-and-patch move onto SetupEdit", lane A 2026-12-02).
#include <gtest/gtest.h>
#include <memory>
#include <stdexcept>
#include <string>
import qchem.SolidCalculation;
import qchem.Lattice_3D;
import qchem.UnitCell;
import qchem.Materials;
import qchem.BasisSet.Gaussian.Point.Factory;   // BasisSetData
import qchem.Types;

using namespace qchem;

namespace
{
std::shared_ptr<const SolidSetup> SiSetup(double densityEcut=0.0)
{
    const auto si=Materials::Get("Si_diamond");
    RunOptions o; o.Nelec=8; o.species={{"Si",4}}; o.label="regrid Si"; o.accuracy.eps=1e-4; o.solid.densityEcut=densityEcut;
    return SolidSetup::Resolve(Lattice_3D(*si.cell, ivec3_t(1,1,1)), GaussianBasisRecipe{.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o);
}
}

//! The edit lands on a COPY: the edited fields change, the original setup and every field not in the edit stay.
TEST(SetupRegrid, AnEditLandsOnACopyAndChangesOnlyItsFields)
{
    const auto s=SiSetup();
    ASSERT_FALSE(s->rastersResolved) << "an eps target with no calibration leaves the rasters to the pilot";
    BasisSet::Gaussian::GPWTolerances t=s->opts.solid.tolerances;
    t.rasterX=12.5; t.vlocRasterX=13.0; t.xcRasterX=11.0;
    const auto r=s->Regridded({.tolerances=t, .cutoffFactor=2.0*s->opts.solid.cutoffFactor.value(), .rastersResolved=true,
                               .source=SolidSetup::RasterSource::Pilot, .why="test"});
    EXPECT_EQ(r->opts.solid.tolerances.rasterX, 12.5);
    EXPECT_EQ(r->opts.solid.tolerances.xcRasterX, 11.0);
    EXPECT_EQ(r->opts.solid.cutoffFactor.value(), 2.0*s->opts.solid.cutoffFactor.value());
    EXPECT_TRUE(r->rastersResolved);
    EXPECT_TRUE(r->rasterSource==SolidSetup::RasterSource::Pilot);
    EXPECT_FALSE(s->rastersResolved) << "the original is untouched";
    EXPECT_NE(s->opts.solid.tolerances.rasterX, 12.5);
    EXPECT_TRUE(r->quadratureMesh==s->quadratureMesh) << "the XC mesh is not a grid edit's (lane S's half)";
    EXPECT_EQ(r->Ne, s->Ne);
}

//! What no caller may ask: an empty edit, a negative demand, a non-positive ball, a ball edit over the user's STATED densityEcut.
TEST(SetupRegrid, WhatNoCallerMayAskThrows)
{
    const auto s=SiSetup();
    EXPECT_THROW(s->Regridded({.why="empty"}), std::logic_error);
    BasisSet::Gaussian::GPWTolerances t=s->opts.solid.tolerances; t.rasterX=-1.0;
    EXPECT_THROW(s->Regridded({.tolerances=t, .why="negative"}), std::logic_error);
    EXPECT_THROW(s->Regridded({.cutoffFactor=0.0, .why="zero ball"}), std::logic_error);
    const auto stated=SiSetup(/*densityEcut*/40.0);
    EXPECT_THROW(stated->Regridded({.cutoffFactor=8.0, .why="over a stated ball"}), std::logic_error);
    EXPECT_NO_THROW(stated->Regridded({.rastersResolved=true, .why="the rasters alone are fine"}));
}
