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
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRep_Builder.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <NCollection_IndexedMap.hxx>
#include <NCollection_List.hxx>
#include <ShapeFix_SplitCommonVertex.hxx>
#include <TopExp.hxx>
#include <TopLoc_Location.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>

#include <gtest/gtest.h>

#include <vector>

namespace
{
TopoDS_Vertex makeVertex(const double theX, const double theY)
{
  return BRepBuilderAPI_MakeVertex(gp_Pnt(theX, theY, 0.0));
}

TopoDS_Wire makeWire(const std::vector<TopoDS_Vertex>& theVertices)
{
  BRepBuilderAPI_MakeWire aMaker;
  for (size_t anIter = 0; anIter < theVertices.size(); ++anIter)
  {
    aMaker.Add(
      BRepBuilderAPI_MakeEdge(theVertices[anIter], theVertices[(anIter + 1) % theVertices.size()]));
  }
  return aMaker.Wire();
}

//! Square [0, 10] x [0, 10] with triangular holes, each of them has the vertex (5, 0) of the outer
//! wire as its own vertex.
TopoDS_Face makeFaceWithTouchingHoles(const int theNbHoles)
{
  const TopoDS_Vertex     aCommon = makeVertex(5.0, 0.0);
  BRepBuilderAPI_MakeFace aMaker(gp_Pln(),
                                 makeWire({aCommon,
                                           makeVertex(10.0, 0.0),
                                           makeVertex(10.0, 10.0),
                                           makeVertex(0.0, 10.0),
                                           makeVertex(0.0, 0.0)}));
  for (int aHole = 0; aHole < theNbHoles; ++aHole)
  {
    const double aX = 2.0 + 3.0 * aHole;
    aMaker.Add(
      TopoDS::Wire(makeWire({aCommon, makeVertex(aX + 1.0, 4.0), makeVertex(aX, 4.0)}).Reversed()));
  }
  return aMaker.Face();
}

int nbSubShapes(const TopoDS_Shape& theShape, const TopAbs_ShapeEnum theType)
{
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aMap;
  TopExp::MapShapes(theShape, theType, aMap);
  return aMap.Extent();
}

//! Number of (face, vertex) pairs with a vertex in more than one wire of the face.
int nbCommonVertices(const TopoDS_Shape& theShape)
{
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces;
  TopExp::MapShapes(theShape, TopAbs_FACE, aFaces);
  int aNbCommon = 0;
  for (const TopoDS_Shape& aFace : aFaces)
  {
    NCollection_IndexedDataMap<TopoDS_Shape,
                               NCollection_List<TopoDS_Shape>,
                               TopTools_ShapeMapHasher>
      aVertexWires;
    TopExp::MapShapesAndUniqueAncestors(aFace, TopAbs_VERTEX, TopAbs_WIRE, aVertexWires);
    for (int anIter = 1; anIter <= aVertexWires.Extent(); ++anIter)
    {
      aNbCommon += aVertexWires(anIter).Extent() > 1 ? 1 : 0;
    }
  }
  return aNbCommon;
}

TopoDS_Shape split(const TopoDS_Shape& theShape)
{
  ShapeFix_SplitCommonVertex aFixer;
  aFixer.Init(theShape);
  aFixer.Perform();
  return aFixer.Shape();
}
} // namespace

// The wires of a single face are independent, so each of them gets its own vertex. Validity is not
// checked here: BRepCheck requires a common vertex where two wires of a face touch.
TEST(ShapeFix_SplitCommonVertexTest, Perform_SingleFace_SplitsVertex)
{
  const TopoDS_Face aFace = makeFaceWithTouchingHoles(1);
  ASSERT_TRUE(BRepCheck_Analyzer(aFace).IsValid());
  ASSERT_EQ(nbSubShapes(aFace, TopAbs_VERTEX), 7);

  const TopoDS_Shape aResult = split(aFace);
  EXPECT_EQ(nbSubShapes(aResult, TopAbs_VERTEX), 8);
  EXPECT_EQ(nbCommonVertices(aResult), 0);
}

// All three wires must be separated, not only the first one from the others.
TEST(ShapeFix_SplitCommonVertexTest, Perform_ThreeWiresInOneVertex_SplitsAllWires)
{
  const TopoDS_Face aFace = makeFaceWithTouchingHoles(2);
  ASSERT_TRUE(BRepCheck_Analyzer(aFace).IsValid());
  ASSERT_EQ(nbSubShapes(aFace, TopAbs_VERTEX), 9);

  const TopoDS_Shape aResult = split(aFace);
  EXPECT_EQ(nbSubShapes(aResult, TopAbs_VERTEX), 11);
  EXPECT_EQ(nbCommonVertices(aResult), 0);
}

// The wires of the prism bases are connected at the vertex through the side faces: a new vertex in
// one of the wires opens the wires of these faces.
TEST(ShapeFix_SplitCommonVertexTest, Perform_ClosedSolid_StaysValid)
{
  const TopoDS_Shape aSolid =
    BRepPrimAPI_MakePrism(makeFaceWithTouchingHoles(1), gp_Vec(0.0, 0.0, 1.0)).Shape();
  ASSERT_TRUE(BRepCheck_Analyzer(aSolid).IsValid());
  ASSERT_EQ(nbSubShapes(aSolid, TopAbs_VERTEX), 14);

  const TopoDS_Shape aResult = split(aSolid);
  EXPECT_TRUE(BRepCheck_Analyzer(aResult).IsValid());
  EXPECT_EQ(nbSubShapes(aResult, TopAbs_VERTEX), 14);
  EXPECT_EQ(nbSubShapes(aResult, TopAbs_EDGE), nbSubShapes(aSolid, TopAbs_EDGE));
}

// Two located instances of one face are processed in the same way as the face itself.
TEST(ShapeFix_SplitCommonVertexTest, Perform_LocatedInstances_SplitsVertexInEach)
{
  const TopoDS_Face aFace = makeFaceWithTouchingHoles(1);
  gp_Trsf           aTrsf;
  aTrsf.SetTranslation(gp_Vec(0.0, 0.0, 20.0));
  BRep_Builder    aBuilder;
  TopoDS_Compound aCompound;
  aBuilder.MakeCompound(aCompound);
  aBuilder.Add(aCompound, aFace);
  aBuilder.Add(aCompound, aFace.Moved(TopLoc_Location(aTrsf)));

  const TopoDS_Shape aResult = split(aCompound);
  EXPECT_EQ(nbSubShapes(aResult, TopAbs_VERTEX), 16);
  EXPECT_EQ(nbCommonVertices(aResult), 0);
}
