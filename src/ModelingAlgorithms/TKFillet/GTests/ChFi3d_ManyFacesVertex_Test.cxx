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

// A fillet or chamfer of one lateral edge of a pyramid ends at the apex, where all lateral faces
// meet. PerformIntersectionAtEnd() keeps the faces and edges around that vertex in arrays.

#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFilletAPI_MakeChamfer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepGProp.hxx>
#include <BRepLib.hxx>
#include <BRep_Tool.hxx>
#include <GProp_GProps.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Vertex.hxx>
#include <gp_Pnt.hxx>

#include <gtest/gtest.h>

#include <cmath>

namespace
{
constexpr double THE_PI       = 3.14159265358979323846;
constexpr double THE_HEIGHT   = 30.0;
constexpr double THE_APOTHEM  = 20.0;
constexpr double THE_DISTANCE = 0.5;

//=================================================================================================

double volumeOf(const TopoDS_Shape& theShape)
{
  GProp_GProps aProps;
  BRepGProp::VolumeProperties(theShape, aProps);
  return aProps.Mass();
}

//=================================================================================================

//! Regular pyramid with theNbSides lateral faces.
TopoDS_Solid makePyramid(const int theNbSides)
{
  const gp_Pnt anApex(0.0, 0.0, THE_HEIGHT);
  const double aRadius = THE_APOTHEM / std::cos(THE_PI / theNbSides);
  const auto   aCorner = [&](const int theIndex) {
    const double anAngle = 2.0 * THE_PI * (theIndex % theNbSides) / theNbSides;
    return gp_Pnt(aRadius * std::cos(anAngle), aRadius * std::sin(anAngle), 0.0);
  };

  BRepBuilderAPI_Sewing      aSewing;
  BRepBuilderAPI_MakePolygon aBase;
  for (int anIndex = 0; anIndex < theNbSides; ++anIndex)
  {
    aBase.Add(aCorner(anIndex));
    BRepBuilderAPI_MakePolygon aSide(aCorner(anIndex), aCorner(anIndex + 1), anApex, true);
    aSewing.Add(BRepBuilderAPI_MakeFace(aSide.Wire(), true).Face());
  }
  aBase.Close();
  aSewing.Add(BRepBuilderAPI_MakeFace(aBase.Wire(), true).Face());
  aSewing.Perform();

  TopoDS_Solid aSolid = BRepBuilderAPI_MakeSolid(TopoDS::Shell(aSewing.SewedShape())).Solid();
  BRepLib::OrientClosedSolid(aSolid);
  return aSolid;
}

//=================================================================================================

//! First edge that ends at the apex.
TopoDS_Edge findLateralEdge(const TopoDS_Shape& thePyramid)
{
  for (TopExp_Explorer anExp(thePyramid, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
    TopoDS_Vertex      aFirst, aLast;
    TopExp::Vertices(anEdge, aFirst, aLast);
    if (BRep_Tool::Pnt(aFirst).Z() > 0.5 * THE_HEIGHT
        || BRep_Tool::Pnt(aLast).Z() > 0.5 * THE_HEIGHT)
    {
      return anEdge;
    }
  }
  return TopoDS_Edge();
}
} // namespace

//=================================================================================================

class ChFi3d_ManyFacesVertexTest : public testing::TestWithParam<int>
{
};

//=================================================================================================

TEST_P(ChFi3d_ManyFacesVertexTest, Fillet_EndsAtApex_GivesValidSolid)
{
  const TopoDS_Solid aPyramid = makePyramid(GetParam());
  ASSERT_TRUE(BRepCheck_Analyzer(aPyramid).IsValid());

  BRepFilletAPI_MakeFillet aMaker(aPyramid);
  aMaker.Add(THE_DISTANCE, findLateralEdge(aPyramid));
  aMaker.Build();
  ASSERT_TRUE(aMaker.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());

  const double aRemoved = volumeOf(aPyramid) - volumeOf(aMaker.Shape());
  EXPECT_GT(aRemoved, 0.0);
  EXPECT_LT(aRemoved, 0.01 * volumeOf(aPyramid));
}

//=================================================================================================

TEST_P(ChFi3d_ManyFacesVertexTest, Chamfer_EndsAtApex_GivesValidSolid)
{
  const TopoDS_Solid aPyramid = makePyramid(GetParam());

  BRepFilletAPI_MakeChamfer aMaker(aPyramid);
  aMaker.Add(THE_DISTANCE, findLateralEdge(aPyramid));
  aMaker.Build();
  ASSERT_TRUE(aMaker.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());

  const double aRemoved = volumeOf(aPyramid) - volumeOf(aMaker.Shape());
  EXPECT_GT(aRemoved, 0.0);
  EXPECT_LT(aRemoved, 0.01 * volumeOf(aPyramid));
}

//=================================================================================================

INSTANTIATE_TEST_SUITE_P(NbSides, ChFi3d_ManyFacesVertexTest, testing::Values(8, 16, 17, 20, 32));
