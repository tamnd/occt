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

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepLib.hxx>
#include <BRepLib_FuseEdges.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_Curve.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_IndexedMap.hxx>
#include <Precision.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>

#include <gtest/gtest.h>

namespace
{
constexpr double THE_VERTEX_TOLERANCE = 1.0e-5;

//! Planar face between a B-spline arc and its chord. The arc consists of two reversed edges, the
//! last one ends before the end of the curve, by less than the tolerance of the vertex.
TopoDS_Face makeFace(const double theEndGap)
{
  NCollection_Array1<gp_Pnt> aPoles(1, 3);
  aPoles(1) = gp_Pnt(0.0, 0.0, 0.0);
  aPoles(2) = gp_Pnt(0.5, 0.5, 0.0);
  aPoles(3) = gp_Pnt(1.0, 0.0, 0.0);
  NCollection_Array1<double> aKnots(1, 2);
  aKnots(1) = 0.0;
  aKnots(2) = 1.0;
  NCollection_Array1<int> aMults(1, 2);
  aMults.Init(3);
  const occ::handle<Geom_BSplineCurve> aCurve = new Geom_BSplineCurve(aPoles, aKnots, aMults, 2);

  const TopoDS_Vertex aFirst  = BRepBuilderAPI_MakeVertex(aCurve->Value(0.0));
  const TopoDS_Vertex aMiddle = BRepBuilderAPI_MakeVertex(aCurve->Value(0.5));
  const TopoDS_Vertex aLast   = BRepBuilderAPI_MakeVertex(aCurve->Value(1.0));
  BRep_Builder().UpdateVertex(aLast, THE_VERTEX_TOLERANCE);

  const TopoDS_Edge aHalf1 = BRepBuilderAPI_MakeEdge(aCurve, aFirst, aMiddle, 0.0, 0.5);
  const TopoDS_Edge aHalf2 = BRepBuilderAPI_MakeEdge(aCurve, aMiddle, aLast, 0.5, 1.0 - theEndGap);
  const TopoDS_Edge aChord = BRepBuilderAPI_MakeEdge(aFirst, aLast);
  const TopoDS_Wire aWire  = BRepBuilderAPI_MakeWire(aChord,
                                                    TopoDS::Edge(aHalf2.Reversed()),
                                                    TopoDS::Edge(aHalf1.Reversed()));
  return BRepBuilderAPI_MakeFace(gp_Pln(), aWire, true);
}

class BRepLib_FuseEdgesTest : public ::testing::TestWithParam<double>
{
};
} // namespace

TEST_P(BRepLib_FuseEdgesTest, Shape_ReversedBSplineEdges_RangeIsInCurveDomain)
{
  TopoDS_Face aFace = makeFace(GetParam());
  // a plane has no stored pcurves by default, and only stored ones are updated by the algorithm
  for (TopExp_Explorer anExp(aFace, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    BRepLib::BuildPCurveForEdgeOnPlane(TopoDS::Edge(anExp.Current()), aFace);
  }
  ASSERT_TRUE(BRepCheck_Analyzer(aFace).IsValid());

  BRepLib_FuseEdges  aFuser(aFace);
  const TopoDS_Shape aResult = aFuser.Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(aResult).IsValid());

  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdges;
  TopExp::MapShapes(aResult, TopAbs_EDGE, anEdges);
  EXPECT_EQ(anEdges.Extent(), 2);
  for (const TopoDS_Shape& anEdge : anEdges)
  {
    double                        aFirst = 0.0, aLast = 0.0;
    const occ::handle<Geom_Curve> aCurve = BRep_Tool::Curve(TopoDS::Edge(anEdge), aFirst, aLast);
    ASSERT_FALSE(aCurve.IsNull());
    EXPECT_GE(aFirst, aCurve->FirstParameter() - Precision::PConfusion());
    EXPECT_LE(aLast, aCurve->LastParameter() + Precision::PConfusion());
  }
}

INSTANTIATE_TEST_SUITE_P(EndGap, BRepLib_FuseEdgesTest, ::testing::Values(0.0, 2.673149646e-6));
