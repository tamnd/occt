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

// Draft of a cylindrical pocket in a ring. The new conical face meets the walls of the ring in one
// curve on each nappe of the cone, and only one of them belongs to the result.

#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepGProp.hxx>
#include <BRepOffsetAPI_DraftAngle.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <GProp_GProps.hxx>
#include <GeomAbs_SurfaceType.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Ax2.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Dir.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>

#include <gtest/gtest.h>

#include <cmath>
#include <tuple>

namespace
{
constexpr double THE_PI            = 3.14159265358979323846;
constexpr double THE_HEIGHT        = 10.0;
constexpr double THE_OUTER_RADIUS  = 50.0;
constexpr double THE_POCKET_CENTER = 40.0;
constexpr double THE_POCKET_RADIUS = 20.0;
constexpr double THE_POCKET_DEPTH  = 5.0;

//=================================================================================================

double volumeOf(const TopoDS_Shape& theShape)
{
  GProp_GProps aProps;
  BRepGProp::VolumeProperties(theShape, aProps);
  return aProps.Mass();
}
} // namespace

//=================================================================================================

//! Parameters: inner radius of the ring, draft angle in degrees.
class BRepOffsetAPI_DraftAngleTest : public testing::TestWithParam<std::tuple<double, double>>
{
};

//=================================================================================================

// The pocket reaches the inner wall of the ring. Its axis lies inside the material if the inner
// radius is less than the distance of the axis, which was the failing case (issue #303).
TEST_P(BRepOffsetAPI_DraftAngleTest, PocketInRing_EqualsCutByCone)
{
  const double anInnerRadius = std::get<0>(GetParam());
  const double anAngle       = std::get<1>(GetParam()) * THE_PI / 180.0;
  const gp_Ax2 aPocketAxis(gp_Pnt(THE_POCKET_CENTER, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0));

  const TopoDS_Shape aRing =
    BRepAlgoAPI_Cut(BRepPrimAPI_MakeCylinder(THE_OUTER_RADIUS, THE_HEIGHT).Shape(),
                    BRepPrimAPI_MakeCylinder(anInnerRadius, THE_HEIGHT).Shape())
      .Shape();
  const TopoDS_Shape aPocket =
    BRepPrimAPI_MakeCylinder(aPocketAxis, THE_POCKET_RADIUS, THE_POCKET_DEPTH).Shape();
  const TopoDS_Shape aSlottedRing = BRepAlgoAPI_Cut(aRing, aPocket).Shape();

  BRepOffsetAPI_DraftAngle aDraft(aSlottedRing);
  int                      aNbFaces = 0;
  for (TopExp_Explorer anExp(aSlottedRing, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const BRepAdaptor_Surface aSurface(TopoDS::Face(anExp.Current()));
    if (aSurface.GetType() == GeomAbs_Cylinder
        && std::abs(aSurface.Cylinder().Radius() - THE_POCKET_RADIUS) < 1.0e-9)
    {
      aDraft.Add(TopoDS::Face(anExp.Current()),
                 gp_Dir(0.0, 0.0, -1.0),
                 anAngle,
                 gp_Pln(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0)));
      ASSERT_TRUE(aDraft.AddDone());
      ++aNbFaces;
    }
  }
  ASSERT_EQ(aNbFaces, 2);
  aDraft.Build();
  ASSERT_TRUE(aDraft.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aDraft.Shape()).IsValid());

  const double       aTopRadius = THE_POCKET_RADIUS - THE_POCKET_DEPTH * std::tan(anAngle);
  const TopoDS_Shape aCone =
    BRepPrimAPI_MakeCone(aPocketAxis, THE_POCKET_RADIUS, aTopRadius, THE_POCKET_DEPTH).Shape();
  const double anExpected = volumeOf(BRepAlgoAPI_Cut(aRing, aCone).Shape());
  EXPECT_NEAR(volumeOf(aDraft.Shape()), anExpected, 1.0e-4 * anExpected);
}

//=================================================================================================

INSTANTIATE_TEST_SUITE_P(RadiusAndAngle,
                         BRepOffsetAPI_DraftAngleTest,
                         testing::Combine(testing::Values(30.0, 35.0, 39.0, 40.0, 41.0, 45.0),
                                          testing::Values(5.0, 20.0, 44.0)));
