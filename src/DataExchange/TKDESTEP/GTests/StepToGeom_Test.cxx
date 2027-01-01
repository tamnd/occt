// Copyright (c) 2026 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.
//
// Alternatively, this file may be used under the terms of Open CASCADE
// commercial license or contractual agreement.

#include <GeomToStep_MakeSurface.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <NCollection_HArray1.hxx>
#include <Precision.hxx>
#include <ShapeAlgo.hxx>
#include <StepData_Factors.hxx>
#include <StepData_Logical.hxx>
#include <StepGeom_BSplineCurveWithKnots.hxx>
#include <StepGeom_BSplineCurveWithKnotsAndRationalBSplineCurve.hxx>
#include <StepGeom_CartesianPoint.hxx>
#include <StepGeom_Direction.hxx>
#include <StepGeom_Line.hxx>
#include <StepGeom_OffsetSurface.hxx>
#include <StepGeom_Surface.hxx>
#include <StepGeom_Vector.hxx>
#include <StepToGeom.hxx>
#include <gp_Lin.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Line.hxx>
#include <Geom_OffsetSurface.hxx>
#include <TCollection_HAsciiString.hxx>

#include <gtest/gtest.h>

#include <cmath>

namespace
{
static occ::handle<StepGeom_BSplineCurveWithKnots> createLinearCurve(const double theFirstKnot)
{
  const occ::handle<TCollection_HAsciiString> aName = new TCollection_HAsciiString("curve");
  occ::handle<NCollection_HArray1<occ::handle<StepGeom_CartesianPoint>>> aPoles =
    new NCollection_HArray1<occ::handle<StepGeom_CartesianPoint>>(1, 2);
  for (int aPoleIdx = 1; aPoleIdx <= 2; ++aPoleIdx)
  {
    occ::handle<StepGeom_CartesianPoint> aPoint = new StepGeom_CartesianPoint();
    aPoint->Init3D(aName, static_cast<double>(aPoleIdx), 0.0, 0.0);
    aPoles->SetValue(aPoleIdx, aPoint);
  }

  occ::handle<NCollection_HArray1<int>> aMultiplicities = new NCollection_HArray1<int>(1, 2);
  aMultiplicities->SetValue(1, 2);
  aMultiplicities->SetValue(2, 2);
  occ::handle<NCollection_HArray1<double>> aKnots = new NCollection_HArray1<double>(1, 2);
  aKnots->SetValue(1, theFirstKnot);
  aKnots->SetValue(2, 1.0);

  occ::handle<StepGeom_BSplineCurveWithKnots> aCurve = new StepGeom_BSplineCurveWithKnots();
  aCurve->Init(aName,
               1,
               aPoles,
               StepGeom_BSplineCurveForm::StepGeom_bscfUnspecified,
               StepData_Logical::StepData_LFalse,
               StepData_Logical::StepData_LFalse,
               aMultiplicities,
               aKnots,
               StepGeom_KnotType::StepGeom_ktUnspecified);
  return aCurve;
}

static occ::handle<StepGeom_BSplineCurveWithKnotsAndRationalBSplineCurve> createRationalLinearCurve(
  const double theFirstWeight,
  const double theSecondWeight)
{
  const occ::handle<StepGeom_BSplineCurveWithKnots> aCurve = createLinearCurve(0.0);
  occ::handle<NCollection_HArray1<double>> aWeights        = new NCollection_HArray1<double>(1, 2);
  aWeights->SetValue(1, theFirstWeight);
  aWeights->SetValue(2, theSecondWeight);

  occ::handle<StepGeom_BSplineCurveWithKnotsAndRationalBSplineCurve> aRationalCurve =
    new StepGeom_BSplineCurveWithKnotsAndRationalBSplineCurve();
  aRationalCurve->Init(aCurve->Name(),
                       aCurve->Degree(),
                       aCurve->ControlPointsList(),
                       aCurve->CurveForm(),
                       aCurve->ClosedCurve(),
                       aCurve->SelfIntersect(),
                       aCurve->KnotMultiplicities(),
                       aCurve->Knots(),
                       StepGeom_KnotType::StepGeom_ktUnspecified,
                       aWeights);
  return aRationalCurve;
}

// Makes a surface from a profile in the XY plane. The profile has two spans and a C0 knot between
// them. The surface is linear along Z.
static occ::handle<Geom_BSplineSurface> createTwoSpanSurface(
  const NCollection_Array1<gp_Pnt>& theProfile,
  const NCollection_Array1<double>& theWeights,
  const double                      theHeight)
{
  const int                  aNbPoles = theProfile.Length();
  const int                  aDegree  = (aNbPoles - 1) / 2;
  NCollection_Array2<gp_Pnt> aPoles(1, aNbPoles, 1, 2);
  NCollection_Array2<double> aWeights(1, aNbPoles, 1, 2);
  for (int aPoleIdx = 1; aPoleIdx <= aNbPoles; ++aPoleIdx)
  {
    aPoles(aPoleIdx, 1)   = theProfile(aPoleIdx);
    aPoles(aPoleIdx, 2)   = theProfile(aPoleIdx).Translated(gp_Vec(0.0, 0.0, theHeight));
    aWeights(aPoleIdx, 1) = theWeights(aPoleIdx);
    aWeights(aPoleIdx, 2) = theWeights(aPoleIdx);
  }

  NCollection_Array1<double> aUKnots(1, 3);
  NCollection_Array1<int>    aUMults(1, 3);
  aUKnots(1) = 0.0;
  aUKnots(2) = 0.5;
  aUKnots(3) = 1.0;
  aUMults(1) = aDegree + 1;
  aUMults(2) = aDegree;
  aUMults(3) = aDegree + 1;

  NCollection_Array1<double> aVKnots(1, 2);
  NCollection_Array1<int>    aVMults(1, 2);
  aVKnots(1) = 0.0;
  aVKnots(2) = 1.0;
  aVMults.Init(2);
  return new Geom_BSplineSurface(aPoles, aWeights, aUKnots, aVKnots, aUMults, aVMults, aDegree, 1);
}

// Writes an offset of theBasis as a STEP entity and reads it back.
static occ::handle<Geom_Surface> readOffsetSurface(const occ::handle<Geom_Surface>& theBasis,
                                                   const double                     theOffset)
{
  ShapeAlgo::Init();
  const StepData_Factors                    aFactors;
  const GeomToStep_MakeSurface              aBasisMaker(theBasis, aFactors);
  const occ::handle<StepGeom_OffsetSurface> anOffsetSurface = new StepGeom_OffsetSurface();
  anOffsetSurface->Init(new TCollection_HAsciiString("offset"),
                        aBasisMaker.Value(),
                        theOffset,
                        StepData_Logical::StepData_LFalse);
  return StepToGeom::MakeSurface(anOffsetSurface, aFactors);
}
} // namespace

TEST(StepToGeomTest, RejectsMismatchedBSplineKnotArrays)
{
  const occ::handle<TCollection_HAsciiString> aName = new TCollection_HAsciiString("curve");
  occ::handle<NCollection_HArray1<occ::handle<StepGeom_CartesianPoint>>> aPoles =
    new NCollection_HArray1<occ::handle<StepGeom_CartesianPoint>>(1, 3);
  for (int aPoleIdx = 1; aPoleIdx <= 3; ++aPoleIdx)
  {
    occ::handle<StepGeom_CartesianPoint> aPoint = new StepGeom_CartesianPoint();
    aPoint->Init3D(aName, static_cast<double>(aPoleIdx), 0.0, 0.0);
    aPoles->SetValue(aPoleIdx, aPoint);
  }

  occ::handle<NCollection_HArray1<int>> aMultiplicities = new NCollection_HArray1<int>(1, 2);
  aMultiplicities->SetValue(1, 2);
  aMultiplicities->SetValue(2, 2);
  occ::handle<NCollection_HArray1<double>> aKnots = new NCollection_HArray1<double>(1, 1);
  aKnots->SetValue(1, 0.0);

  occ::handle<StepGeom_BSplineCurveWithKnots> aCurve = new StepGeom_BSplineCurveWithKnots();
  aCurve->Init(aName,
               1,
               aPoles,
               StepGeom_BSplineCurveForm::StepGeom_bscfUnspecified,
               StepData_Logical::StepData_LFalse,
               StepData_Logical::StepData_LFalse,
               aMultiplicities,
               aKnots,
               StepGeom_KnotType::StepGeom_ktUnspecified);
  EXPECT_TRUE(StepToGeom::MakeBSplineCurve(aCurve).IsNull());
}

TEST(StepToGeomTest, RejectsMissingBSplineData)
{
  const occ::handle<StepGeom_BSplineCurveWithKnots> aCurve = new StepGeom_BSplineCurveWithKnots();
  EXPECT_TRUE(StepToGeom::MakeBSplineCurve(aCurve).IsNull());
}

TEST(StepToGeomTest, RejectsInvalidKnotValues)
{
  EXPECT_TRUE(StepToGeom::MakeBSplineCurve(createLinearCurve(Precision::Infinite())).IsNull());
  EXPECT_TRUE(StepToGeom::MakeBSplineCurve(createLinearCurve(-Precision::Infinite())).IsNull());
  EXPECT_TRUE(StepToGeom::MakeBSplineCurve(createLinearCurve(std::nan(""))).IsNull());
}

TEST(StepToGeomTest, RejectsLargeMergedKnotMultiplicities)
{
  const occ::handle<TCollection_HAsciiString> aName = new TCollection_HAsciiString("curve");
  occ::handle<NCollection_HArray1<occ::handle<StepGeom_CartesianPoint>>> aPoles =
    new NCollection_HArray1<occ::handle<StepGeom_CartesianPoint>>(1, 2);
  for (int aPoleIdx = 1; aPoleIdx <= 2; ++aPoleIdx)
  {
    occ::handle<StepGeom_CartesianPoint> aPoint = new StepGeom_CartesianPoint();
    aPoint->Init3D(aName, static_cast<double>(aPoleIdx), 0.0, 0.0);
    aPoles->SetValue(aPoleIdx, aPoint);
  }

  occ::handle<NCollection_HArray1<int>> aMultiplicities = new NCollection_HArray1<int>(1, 3);
  aMultiplicities->SetValue(1, 2000000000);
  aMultiplicities->SetValue(2, 2000000000);
  aMultiplicities->SetValue(3, 2);
  occ::handle<NCollection_HArray1<double>> aKnots = new NCollection_HArray1<double>(1, 3);
  aKnots->SetValue(1, 0.0);
  aKnots->SetValue(2, 0.0);
  aKnots->SetValue(3, 1.0);

  occ::handle<StepGeom_BSplineCurveWithKnots> aCurve = new StepGeom_BSplineCurveWithKnots();
  aCurve->Init(aName,
               1,
               aPoles,
               StepGeom_BSplineCurveForm::StepGeom_bscfUnspecified,
               StepData_Logical::StepData_LFalse,
               StepData_Logical::StepData_LFalse,
               aMultiplicities,
               aKnots,
               StepGeom_KnotType::StepGeom_ktUnspecified);
  EXPECT_TRUE(StepToGeom::MakeBSplineCurve(aCurve).IsNull());
}

TEST(StepToGeomTest, RejectsInvalidInteriorKnotMultiplicity)
{
  const occ::handle<TCollection_HAsciiString> aName = new TCollection_HAsciiString("curve");
  occ::handle<NCollection_HArray1<occ::handle<StepGeom_CartesianPoint>>> aPoles =
    new NCollection_HArray1<occ::handle<StepGeom_CartesianPoint>>(1, 4);
  for (int aPoleIdx = 1; aPoleIdx <= 4; ++aPoleIdx)
  {
    occ::handle<StepGeom_CartesianPoint> aPoint = new StepGeom_CartesianPoint();
    aPoint->Init3D(aName, static_cast<double>(aPoleIdx), 0.0, 0.0);
    aPoles->SetValue(aPoleIdx, aPoint);
  }

  occ::handle<NCollection_HArray1<int>>    aMultiplicities = new NCollection_HArray1<int>(1, 3);
  occ::handle<NCollection_HArray1<double>> aKnots          = new NCollection_HArray1<double>(1, 3);
  for (int aKnotIdx = 1; aKnotIdx <= 3; ++aKnotIdx)
  {
    aMultiplicities->SetValue(aKnotIdx, 2);
    aKnots->SetValue(aKnotIdx, static_cast<double>(aKnotIdx - 1));
  }

  occ::handle<StepGeom_BSplineCurveWithKnots> aCurve = new StepGeom_BSplineCurveWithKnots();
  aCurve->Init(aName,
               1,
               aPoles,
               StepGeom_BSplineCurveForm::StepGeom_bscfUnspecified,
               StepData_Logical::StepData_LFalse,
               StepData_Logical::StepData_LFalse,
               aMultiplicities,
               aKnots,
               StepGeom_KnotType::StepGeom_ktUnspecified);

  occ::handle<Geom_BSplineCurve> aResult;
  EXPECT_NO_THROW(aResult = StepToGeom::MakeBSplineCurve(aCurve));
  EXPECT_TRUE(aResult.IsNull());
}

TEST(StepToGeomTest, RejectsOversizedMultiplicitySum)
{
  const occ::handle<TCollection_HAsciiString> aName = new TCollection_HAsciiString("curve");
  occ::handle<NCollection_HArray1<occ::handle<StepGeom_CartesianPoint>>> aPoles =
    new NCollection_HArray1<occ::handle<StepGeom_CartesianPoint>>(1, 2);
  for (int aPoleIdx = 1; aPoleIdx <= 2; ++aPoleIdx)
  {
    occ::handle<StepGeom_CartesianPoint> aPoint = new StepGeom_CartesianPoint();
    aPoint->Init3D(aName, static_cast<double>(aPoleIdx), 0.0, 0.0);
    aPoles->SetValue(aPoleIdx, aPoint);
  }

  occ::handle<NCollection_HArray1<int>>    aMultiplicities = new NCollection_HArray1<int>(1, 5);
  occ::handle<NCollection_HArray1<double>> aKnots          = new NCollection_HArray1<double>(1, 5);
  for (int aKnotIdx = 1; aKnotIdx <= 5; ++aKnotIdx)
  {
    aMultiplicities->SetValue(aKnotIdx, 1);
    aKnots->SetValue(aKnotIdx, static_cast<double>(aKnotIdx - 1));
  }

  occ::handle<StepGeom_BSplineCurveWithKnots> aCurve = new StepGeom_BSplineCurveWithKnots();
  aCurve->Init(aName,
               1,
               aPoles,
               StepGeom_BSplineCurveForm::StepGeom_bscfUnspecified,
               StepData_Logical::StepData_LFalse,
               StepData_Logical::StepData_LFalse,
               aMultiplicities,
               aKnots,
               StepGeom_KnotType::StepGeom_ktUnspecified);
  EXPECT_TRUE(StepToGeom::MakeBSplineCurve(aCurve).IsNull());
}

TEST(StepToGeomTest, ValidatesRationalWeights)
{
  EXPECT_FALSE(StepToGeom::MakeBSplineCurve(createRationalLinearCurve(1.0, 2.0)).IsNull());
  EXPECT_TRUE(StepToGeom::MakeBSplineCurve(createRationalLinearCurve(1.0, std::nan(""))).IsNull());
  EXPECT_TRUE(StepToGeom::MakeBSplineCurve(createRationalLinearCurve(1.0, 0.0)).IsNull());
}

TEST(StepToGeomTest, ConvertsValidBSplineCurve)
{
  EXPECT_FALSE(StepToGeom::MakeBSplineCurve(createLinearCurve(0.0)).IsNull());
}

TEST(StepToGeomTest, MakeLine_SmallMagnitudeOfVector_IsAllowed)
{
  const occ::handle<TCollection_HAsciiString> aName = new TCollection_HAsciiString("curve");

  occ::handle<StepGeom_CartesianPoint> aPoint = new StepGeom_CartesianPoint();
  aPoint->Init3D(aName, 0.0, 0.0, 0.0);

  occ::handle<StepGeom_Direction> aDir = new StepGeom_Direction();
  aDir->Init3D(aName, 1.0, 0.0, 0.0);

  occ::handle<StepGeom_Vector> aVector = new StepGeom_Vector();
  // Magnitude < Precision::Confusion() should be allowed
  aVector->Init(aName, aDir, 1e-8);

  occ::handle<StepGeom_Line> aLine = new StepGeom_Line();
  aLine->Init(aName, aPoint, aVector);

  occ::handle<Geom_Line> aGeomLine = StepToGeom::MakeLine(aLine);
  ASSERT_FALSE(aGeomLine.IsNull());

  gp_Lin aLin = aGeomLine->Lin();
  EXPECT_NEAR(aLin.Direction().X(), 1.0, 1e-07);
}

//==================================================================================================

TEST(StepToGeomTest, MakeSurface_OffsetOfTwoHalfCircles_ReturnsOffsetSurface)
{
  // A full cylinder as two half circles of degree 3. The knot between them makes the basis C0, but
  // its normal is continuous.
  const double THE_RADIUS = 50.0;
  const double THE_OFFSET = 20.0;
  const gp_XY  aDirections[7] =
    {{1.0, 0.0}, {1.0, 2.0}, {-1.0, 2.0}, {-1.0, 0.0}, {-1.0, -2.0}, {1.0, -2.0}, {1.0, 0.0}};
  NCollection_Array1<gp_Pnt> aProfile(1, 7);
  NCollection_Array1<double> aWeights(1, 7);
  for (int aPoleIdx = 1; aPoleIdx <= 7; ++aPoleIdx)
  {
    const gp_XY& aDirection = aDirections[aPoleIdx - 1];
    aProfile(aPoleIdx)      = gp_Pnt(THE_RADIUS * aDirection.X(), THE_RADIUS * aDirection.Y(), 0.0);
    aWeights(aPoleIdx)      = (aPoleIdx - 1) % 3 == 0 ? 1.0 : 1.0 / 3.0;
  }
  const occ::handle<Geom_BSplineSurface> aBasis = createTwoSpanSurface(aProfile, aWeights, 30.0);
  ASSERT_EQ(aBasis->Continuity(), GeomAbs_C0);

  const occ::handle<Geom_Surface> aSurface = readOffsetSurface(aBasis, THE_OFFSET);
  ASSERT_FALSE(aSurface.IsNull());
  EXPECT_TRUE(aSurface->IsKind(STANDARD_TYPE(Geom_OffsetSurface)));
  for (int aStep = 0; aStep <= 20; ++aStep)
  {
    const gp_Pnt aPoint = aSurface->Value(aStep / 20.0, 0.5);
    EXPECT_NEAR(std::hypot(aPoint.X(), aPoint.Y()),
                THE_RADIUS + THE_OFFSET,
                Precision::Confusion());
  }
}

//==================================================================================================

TEST(StepToGeomTest, MakeSurface_OffsetOfKinkedBasis_ReturnsNull)
{
  // Two planes of different length with an angle of 0.5 rad. The offset would have a gap.
  NCollection_Array1<gp_Pnt> aProfile(1, 3);
  aProfile(1) = gp_Pnt(0.0, 0.0, 0.0);
  aProfile(2) = gp_Pnt(10.0, 0.0, 0.0);
  aProfile(3) = gp_Pnt(10.0 + 30.0 * std::cos(0.5), 30.0 * std::sin(0.5), 0.0);
  NCollection_Array1<double> aWeights(1, 3);
  aWeights.Init(1.0);
  const occ::handle<Geom_BSplineSurface> aBasis = createTwoSpanSurface(aProfile, aWeights, 30.0);
  ASSERT_EQ(aBasis->Continuity(), GeomAbs_C0);

  EXPECT_TRUE(readOffsetSurface(aBasis, 1.0).IsNull());
}
