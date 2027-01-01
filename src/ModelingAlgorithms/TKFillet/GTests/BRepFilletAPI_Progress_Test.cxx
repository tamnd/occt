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

// A user break stops BRepFilletAPI_MakeFillet and BRepFilletAPI_MakeChamfer.

#include <BRepFilletAPI_MakeChamfer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <GProp_GProps.hxx>
#include <Message_ProgressIndicator.hxx>
#include <Message_ProgressScope.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopExp.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Shape.hxx>

#include <gtest/gtest.h>

namespace
{
//! Asks for a break from the poll number theBreakAt on; 0 means never.
class BreakAtPoll : public Message_ProgressIndicator
{
public:
  explicit BreakAtPoll(const int theBreakAt)
      : myBreakAt(theBreakAt)
  {
  }

  bool UserBreak() override
  {
    ++myNbPolls;
    return myBreakAt > 0 && myNbPolls >= myBreakAt;
  }

  int NbPolls() const { return myNbPolls; }

protected:
  void Show(const Message_ProgressScope&, const bool) override {}

private:
  int myBreakAt;
  int myNbPolls = 0;
};

//=================================================================================================

double volumeOf(const TopoDS_Shape& theShape)
{
  GProp_GProps aProps;
  BRepGProp::VolumeProperties(theShape, aProps);
  return aProps.Mass();
}

//=================================================================================================

template <class Maker>
void addAllEdges(Maker& theMaker, const TopoDS_Shape& theShape)
{
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdges;
  TopExp::MapShapes(theShape, TopAbs_EDGE, anEdges);
  for (int anIndex = 1; anIndex <= anEdges.Extent(); ++anIndex)
  {
    theMaker.Add(1.0, TopoDS::Edge(anEdges(anIndex)));
  }
}

//=================================================================================================

//! Breaks the build of all edges of a box at every poll in turn. Each break must leave the maker
//! not done, and the same maker must give the full result when it is built again.
template <class Maker>
void checkBreakAtEveryPoll()
{
  const TopoDS_Shape aBox = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();

  Maker aReference(aBox);
  addAllEdges(aReference, aBox);
  const occ::handle<BreakAtPoll> aCounter = new BreakAtPoll(0);
  aReference.Build(aCounter->Start());
  ASSERT_TRUE(aReference.IsDone());
  const double aVolume  = volumeOf(aReference.Shape());
  const int    aNbPolls = aCounter->NbPolls();
  // 12 edges, 8 vertices and the reconstruction
  EXPECT_GE(aNbPolls, 21);

  for (int aBreakAt = 1; aBreakAt <= aNbPolls; ++aBreakAt)
  {
    SCOPED_TRACE(aBreakAt);
    Maker aMaker(aBox);
    addAllEdges(aMaker, aBox);
    const occ::handle<BreakAtPoll> aBreak = new BreakAtPoll(aBreakAt);
    aMaker.Build(aBreak->Start());
    EXPECT_FALSE(aMaker.IsDone());

    aMaker.Build();
    ASSERT_TRUE(aMaker.IsDone());
    EXPECT_NEAR(volumeOf(aMaker.Shape()), aVolume, 1.0e-9 * aVolume);
  }
}
} // namespace

//=================================================================================================

TEST(BRepFilletAPI_ProgressTest, MakeFillet_UserBreak_IsNotDoneAndCanBeBuiltAgain)
{
  checkBreakAtEveryPoll<BRepFilletAPI_MakeFillet>();
}

//=================================================================================================

TEST(BRepFilletAPI_ProgressTest, MakeChamfer_UserBreak_IsNotDoneAndCanBeBuiltAgain)
{
  checkBreakAtEveryPoll<BRepFilletAPI_MakeChamfer>();
}

//=================================================================================================

TEST(BRepFilletAPI_ProgressTest, MakeFillet_BreakAfterSuccess_IsNotDone)
{
  const TopoDS_Shape       aBox = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  BRepFilletAPI_MakeFillet aMaker(aBox);
  addAllEdges(aMaker, aBox);
  aMaker.Build();
  ASSERT_TRUE(aMaker.IsDone());

  const occ::handle<BreakAtPoll> aBreak = new BreakAtPoll(1);
  aMaker.Build(aBreak->Start());
  EXPECT_FALSE(aMaker.IsDone());
}
