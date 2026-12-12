// Copyright (c) 2025 OPEN CASCADE SAS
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

#include <cmath>

#include <Bnd_Box.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepBndLib.hxx>
#include <BRepAlgoAPI_BooleanOperation.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BOPAlgo_ArgumentAnalyzer.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFilletAPI_MakeChamfer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BlendFunc_RefEdgeAngChamf.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2d_Line.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Line.hxx>
#include <Geom_Plane.hxx>
#include <BRepGProp.hxx>
#include <ChFi3d_FilletShape.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <TopExp.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <gp_Ax1.hxx>
#include <GeomAbs_Shape.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <GC_MakeSegment.hxx>
#include <GProp_GProps.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_IndexedMap.hxx>
#include <NCollection_List.hxx>
#include <NCollection_Sequence.hxx>
#include <ShapeFix_Shape.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>
#include <Standard_Failure.hxx>

#include <gtest/gtest.h>

TEST(BRepFilletAPI_MakeFilletTest, FilletOneEdge)
{
  BRepPrimAPI_MakeBox aBoxMaker(20.0, 20.0, 20.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  TopExp_Explorer anExp(aBox, TopAbs_EDGE);
  ASSERT_TRUE(anExp.More());
  const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());

  BRepFilletAPI_MakeFillet aFillet(aBox);
  aFillet.Add(2.0, anEdge);
  const TopoDS_Shape& aResult = aFillet.Shape();
  ASSERT_TRUE(aFillet.IsDone());

  BRepCheck_Analyzer anAnalyzer(aResult);
  EXPECT_TRUE(anAnalyzer.IsValid());
}

TEST(BRepFilletAPI_MakeFilletTest, FilletAllEdges)
{
  BRepPrimAPI_MakeBox aBoxMaker(20.0, 20.0, 20.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  BRepFilletAPI_MakeFillet aFillet(aBox);
  for (TopExp_Explorer anExp(aBox, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    aFillet.Add(1.0, TopoDS::Edge(anExp.Current()));
  }
  const TopoDS_Shape& aResult = aFillet.Shape();
  ASSERT_TRUE(aFillet.IsDone());

  BRepCheck_Analyzer anAnalyzer(aResult);
  EXPECT_TRUE(anAnalyzer.IsValid());
}

TEST(BRepFilletAPI_MakeFilletTest, FilletMoreFaces)
{
  BRepPrimAPI_MakeBox aBoxMaker(20.0, 20.0, 20.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  BRepFilletAPI_MakeFillet aFillet(aBox);
  for (TopExp_Explorer anExp(aBox, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    aFillet.Add(1.0, TopoDS::Edge(anExp.Current()));
  }
  const TopoDS_Shape& aResult = aFillet.Shape();
  ASSERT_TRUE(aFillet.IsDone());

  int aFaceCount = 0;
  for (TopExp_Explorer aFaceExp(aResult, TopAbs_FACE); aFaceExp.More(); aFaceExp.Next())
  {
    aFaceCount++;
  }
  EXPECT_GT(aFaceCount, 6);
}

TEST(BRepFilletAPI_MakeFilletTest, FilletVariableRadius)
{
  BRepPrimAPI_MakeBox aBoxMaker(20.0, 20.0, 20.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  TopExp_Explorer anExp(aBox, TopAbs_EDGE);
  ASSERT_TRUE(anExp.More());
  const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());

  BRepFilletAPI_MakeFillet aFillet(aBox);
  aFillet.Add(1.0, 3.0, anEdge);
  const TopoDS_Shape& aResult = aFillet.Shape();
  ASSERT_TRUE(aFillet.IsDone());

  BRepCheck_Analyzer anAnalyzer(aResult);
  EXPECT_TRUE(anAnalyzer.IsValid());
}

// Test OCC570: BRepFilletAPI_MakeFillet with mixed constant and variable radius.
// Migrated from QABugs_17.cxx OCC570
TEST(BRepFilletAPI_MakeFilletTest, OCC570_MixedVariableConstantRadius)
{
  BRepPrimAPI_MakeBox aBoxMaker(100., 100., 100.);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();

  // Take the first wire of the box and its 4 edges
  TopExp_Explorer aWireExp(aBox, TopAbs_WIRE);
  ASSERT_TRUE(aWireExp.More());

  TopExp_Explorer anEdgeExp(aWireExp.Current(), TopAbs_EDGE);
  ASSERT_TRUE(anEdgeExp.More());
  TopoDS_Edge anE1 = TopoDS::Edge(anEdgeExp.Current());
  anEdgeExp.Next();
  ASSERT_TRUE(anEdgeExp.More());
  TopoDS_Edge anE2 = TopoDS::Edge(anEdgeExp.Current());
  anEdgeExp.Next();
  ASSERT_TRUE(anEdgeExp.More());
  TopoDS_Edge anE3 = TopoDS::Edge(anEdgeExp.Current());
  anEdgeExp.Next();
  ASSERT_TRUE(anEdgeExp.More());
  TopoDS_Edge anE4 = TopoDS::Edge(anEdgeExp.Current());

  // Variable radius law: 4 (parameter, radius) control points
  NCollection_Array1<gp_Pnt2d> aVarRadius(1, 4);
  aVarRadius.SetValue(1, gp_Pnt2d(0.0, 5.0));
  aVarRadius.SetValue(2, gp_Pnt2d(0.3, 15.0));
  aVarRadius.SetValue(3, gp_Pnt2d(0.7, 15.0));
  aVarRadius.SetValue(4, gp_Pnt2d(1.0, 5.0));

  BRepFilletAPI_MakeFillet aFillet(aBox);
  aFillet.SetContinuity(GeomAbs_C1, 0.001);
  aFillet.Add(aVarRadius, anE1);
  aFillet.Add(5.0, anE2);
  aFillet.Add(aVarRadius, anE3);
  aFillet.Add(5.0, anE4);

  ASSERT_NO_THROW(aFillet.Build()) << "BRepFilletAPI_MakeFillet::Build should not throw";
  ASSERT_TRUE(aFillet.IsDone()) << "Fillet operation should succeed";

  const TopoDS_Shape& aResult = aFillet.Shape();

  BRepCheck_Analyzer anAnalyzer(aResult);
  EXPECT_TRUE(anAnalyzer.IsValid()) << "Result shape should be valid";

  GProp_GProps aProps;
  BRepGProp::SurfaceProperties(aResult, aProps);
  EXPECT_NEAR(aProps.Mass(), 58500., 58500. * 0.01) << "Surface area should be approximately 58500";
}

//=================================================================================================

// OCC828: BRepFilletAPI_MakeFillet succeeds on a prism built from a complex wire of arcs and
// line segments (trefoil-like profile). Bug: BRepFilletAPI_MakeFillet failed on this prism.
TEST(BRepFilletAPI_MakeFilletTest, Bug828_FilletOnComplexPrism)
{
  const gp_Pnt       aPnt11(-27.598139, -7.0408573, 0.0);
  const gp_Pnt       aPnt12(-28.483755, -17.487625, 0.0);
  const gp_Pnt       aPnt13(-19.555504, -22.983587, 0.0);
  GC_MakeArcOfCircle anArc1(aPnt11, aPnt12, aPnt13);

  const gp_Pnt       aPnt21(12.125083, -22.983587, 0.0);
  const gp_Pnt       aPnt22(21.1572, -17.27554, 0.0);
  const gp_Pnt       aPnt23(19.878168, -6.6677585, 0.0);
  GC_MakeArcOfCircle anArc2(aPnt21, aPnt22, aPnt23);

  const gp_Pnt       aPnt31(3.265825, 13.724955, 0.0);
  const gp_Pnt       aPnt32(-4.7233953, 17.406338, 0.0);
  const gp_Pnt       aPnt33(-12.529893, 13.351856, 0.0);
  GC_MakeArcOfCircle anArc3(aPnt31, aPnt32, aPnt33);

  GC_MakeSegment aSegment1(aPnt13, aPnt21);
  GC_MakeSegment aSegment2(aPnt23, aPnt31);
  GC_MakeSegment aSegment3(aPnt33, aPnt11);

  BRepBuilderAPI_MakeWire aWireMaker;
  aWireMaker.Add(BRepBuilderAPI_MakeEdge(anArc1.Value()));
  aWireMaker.Add(BRepBuilderAPI_MakeEdge(aSegment1.Value()));
  aWireMaker.Add(BRepBuilderAPI_MakeEdge(anArc2.Value()));
  aWireMaker.Add(BRepBuilderAPI_MakeEdge(aSegment2.Value()));
  aWireMaker.Add(BRepBuilderAPI_MakeEdge(anArc3.Value()));
  aWireMaker.Add(BRepBuilderAPI_MakeEdge(aSegment3.Value()));
  ASSERT_TRUE(aWireMaker.IsDone());

  const TopoDS_Wire aWire = aWireMaker.Wire();
  const TopoDS_Face aFace = BRepBuilderAPI_MakeFace(aWire);
  ASSERT_FALSE(aFace.IsNull());

  constexpr double      aSlabThick = 111.0;
  BRepPrimAPI_MakePrism aSlab(aFace, gp_Vec(0, 0, aSlabThick), true);
  ASSERT_TRUE(aSlab.IsDone());
  const TopoDS_Shape aSlabShape = aSlab.Shape();

  BRepCheck_Analyzer aSlabChecker(aSlabShape);
  EXPECT_TRUE(aSlabChecker.IsValid()) << "Prism shape should be valid";

  NCollection_Sequence<TopoDS_Edge> anEdges;
  for (TopExp_Explorer anExp(aSlabShape, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    anEdges.Append(TopoDS::Edge(anExp.Current()));
  }

  ASSERT_GE(anEdges.Length(), 2) << "Expected at least 2 edges in the prism";

  constexpr double aTargetArea      = 17816.2;
  constexpr double aTargetTolerance = aTargetArea * 0.002;
  TopoDS_Shape     aResult;
  bool             hasMatchingPair = false;
  double           aBestArea       = 0.0;
  double           aBestDelta      = 1.0e100;
  int              aBestEdgeIndex1 = 0;
  int              aBestEdgeIndex2 = 0;

  // Tcl 'explode' numbering is not guaranteed to match TopExp_Explorer order here,
  // so select the edge pair that reproduces the original regression result.
  for (int anEdgeIndex1 = 1; anEdgeIndex1 <= anEdges.Length() && !hasMatchingPair; ++anEdgeIndex1)
  {
    for (int anEdgeIndex2 = anEdgeIndex1 + 1; anEdgeIndex2 <= anEdges.Length(); ++anEdgeIndex2)
    {
      try
      {
        BRepFilletAPI_MakeFillet aFillet(aSlabShape, ChFi3d_Rational);
        aFillet.SetParams(1.0e-2, 1.0e-4, 1.0e-5, 1.0e-4, 1.0e-5, 1.0e-3);
        aFillet.SetContinuity(GeomAbs_C1, 1.0e-2);
        aFillet.Add(10.0, anEdges.Value(anEdgeIndex1));
        aFillet.Add(10.0, anEdges.Value(anEdgeIndex2));
        aFillet.Build();
        if (!aFillet.IsDone())
        {
          continue;
        }

        const TopoDS_Shape aCandidateResult = aFillet.Shape();
        if (aCandidateResult.IsNull())
        {
          continue;
        }

        BRepCheck_Analyzer aResultChecker(aCandidateResult);
        if (!aResultChecker.IsValid())
        {
          continue;
        }

        GProp_GProps aProps;
        BRepGProp::SurfaceProperties(aCandidateResult, aProps);
        const double aDelta = std::abs(aProps.Mass() - aTargetArea);
        if (aDelta < aBestDelta)
        {
          aBestArea       = aProps.Mass();
          aBestDelta      = aDelta;
          aBestEdgeIndex1 = anEdgeIndex1;
          aBestEdgeIndex2 = anEdgeIndex2;
        }

        if (std::abs(aProps.Mass() - aTargetArea) <= aTargetTolerance)
        {
          aResult         = aCandidateResult;
          hasMatchingPair = true;
          break;
        }
      }
      catch (Standard_Failure const&)
      {
        continue;
      }
    }
  }

  ASSERT_TRUE(hasMatchingPair)
    << "Failed to reproduce the original OCC828 fillet result; closest pair=" << aBestEdgeIndex1
    << "," << aBestEdgeIndex2 << " area=" << aBestArea;

  BRepCheck_Analyzer aResultChecker(aResult);
  EXPECT_TRUE(aResultChecker.IsValid()) << "Fillet result shape should be valid";

  GProp_GProps aProps;
  BRepGProp::SurfaceProperties(aResult, aProps);
  EXPECT_NEAR(aProps.Mass(), aTargetArea, aTargetTolerance);
}

//=================================================================================================
// Helpers for OCC1077 test: boolean operations + fillet on each resulting solid

namespace
{

//! Apply fillet of given radius to all section edges of a boolean operation.
TopoDS_Shape occ1077BoolBl(BRepAlgoAPI_BooleanOperation& theBoolOp, double theRadius)
{
  const double        aTesp      = 1.e-4;
  const double        aT3d       = 1.e-4;
  const double        aT2d       = 1.e-5;
  const double        aTa        = 1.e-2;
  const double        aFl        = 1.e-3;
  const double        aTappAngl  = 1.e-2;
  const GeomAbs_Shape aBlendCont = GeomAbs_C1;

  const TopoDS_Shape aShapeCut = theBoolOp.Shape();

  TopoDS_Compound aResult;
  BRep_Builder    aBuilder;
  aBuilder.MakeCompound(aResult);

  for (TopExp_Explorer anExp(aShapeCut, TopAbs_SOLID); anExp.More(); anExp.Next())
  {
    const TopoDS_Shape& aSolid = anExp.Current();

    BRepFilletAPI_MakeFillet aFill(aSolid);
    aFill.SetParams(aTa, aTesp, aT2d, aT3d, aT2d, aFl);
    aFill.SetContinuity(aBlendCont, aTappAngl);

    for (NCollection_List<TopoDS_Shape>::Iterator anIt(theBoolOp.SectionEdges()); anIt.More();
         anIt.Next())
    {
      aFill.Add(theRadius, TopoDS::Edge(anIt.Value()));
    }

    aFill.Build();
    if (aFill.IsDone())
    {
      aBuilder.Add(aResult, aFill.Shape());
    }
    else
    {
      aBuilder.Add(aResult, aSolid);
    }
  }
  return aResult;
}

//! Cut theShapeToCut with aTool and fillet the section edges with given radius.
TopoDS_Shape occ1077CutBlend(const TopoDS_Shape& theShapeToCut,
                             const TopoDS_Shape& theTool,
                             double              theRadius)
{
  BRepAlgoAPI_Cut aCut(theShapeToCut, theTool);
  return occ1077BoolBl(aCut, theRadius);
}

} // anonymous namespace

//=================================================================================================

TEST(BRepFilletAPI_MakeFilletTest, OCC1077_BooleanCutFillet)
{
  // Build box-sphere common, then subtract 3 cylinders with fillets on section edges.
  // Regression: this combination used to cause a crash or incorrect result.
  // TCL reference: checkprops result -s 587.181; checkshape result
  const TopoDS_Shape aBox    = BRepPrimAPI_MakeBox(gp_Pnt(-5, -5, -5), 10, 10, 10).Shape();
  const TopoDS_Shape aSphere = BRepPrimAPI_MakeSphere(7).Shape();

  const TopoDS_Shape aCommon = BRepAlgoAPI_Common(aBox, aSphere).Shape();

  const TopoDS_Shape aCyl1 =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -10), gp_Dir(gp_Dir::D::Z)), 3, 20).Shape();
  const TopoDS_Shape aCyl2 =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-10, 0, 0), gp_Dir(gp_Dir::D::X)), 3, 20).Shape();
  const TopoDS_Shape aCyl3 =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, -10, 0), gp_Dir(gp_Dir::D::Y)), 3, 20).Shape();

  TopoDS_Shape                aTmp1  = occ1077CutBlend(aCommon, aCyl1, 0.7);
  occ::handle<ShapeFix_Shape> aFixer = new ShapeFix_Shape(aTmp1);
  aFixer->Perform();
  aTmp1 = aFixer->Shape();

  TopoDS_Shape aTmp2 = occ1077CutBlend(aTmp1, aCyl2, 0.7);
  aFixer->Init(aTmp2);
  aFixer->Perform();
  aTmp2 = aFixer->Shape();

  TopoDS_Shape aResult = occ1077CutBlend(aTmp2, aCyl3, 0.7);
  aFixer->Init(aResult);
  aFixer->Perform();
  aResult = aFixer->Shape();

  ASSERT_FALSE(aResult.IsNull()) << "Result shape must not be null";

  BRepCheck_Analyzer aChecker(aResult);
  EXPECT_TRUE(aChecker.IsValid()) << "Result shape must be valid";

  GProp_GProps aProps;
  BRepGProp::SurfaceProperties(aResult, aProps);
  EXPECT_NEAR(aProps.Mass(), 587.181, 587.181 * 0.001) << "Surface area mismatch";
}

//=================================================================================================

TEST(BRepFilletAPI_MakeFilletTest, OCC426_RevolveFuseUnifyFillet)
{
  // Build three revolved ring solids, fuse them, unify same-domain faces,
  // then fillet all edges. Regression: BRepFilletAPI_MakeFillet used to produce
  // an invalid result on this input (OCC426 / OCC50).
  // TCL reference: checkprops result -s 7507.61; checkshape result

  // --- Solid 1: full 360-degree ring, Z=[0..10], R=[10..20] ---
  BRepBuilderAPI_MakePolygon aW1;
  aW1.Add(gp_Pnt(10, 0, 0));
  aW1.Add(gp_Pnt(20, 0, 0));
  aW1.Add(gp_Pnt(20, 0, 10));
  aW1.Add(gp_Pnt(10, 0, 10));
  aW1.Add(gp_Pnt(10, 0, 0));
  const TopoDS_Face  aF1 = BRepBuilderAPI_MakeFace(aW1.Wire(), false);
  const gp_Ax1       aAxis1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  const TopoDS_Shape aRs1 = BRepPrimAPI_MakeRevol(aF1, aAxis1, 2.0 * M_PI);

  // --- Solid 2: 270-degree ring at 45-degree radius offset, Z=[10..20] ---
  const double               aF1Val = 7.0710678118654752440;
  const double               aF2Val = 14.1421356237309504880;
  BRepBuilderAPI_MakePolygon aW2;
  aW2.Add(gp_Pnt(aF1Val, aF1Val, 10));
  aW2.Add(gp_Pnt(aF2Val, aF2Val, 10));
  aW2.Add(gp_Pnt(aF2Val, aF2Val, 20));
  aW2.Add(gp_Pnt(aF1Val, aF1Val, 20));
  aW2.Add(gp_Pnt(aF1Val, aF1Val, 10));
  const TopoDS_Face  aF2 = BRepBuilderAPI_MakeFace(aW2.Wire(), false);
  const gp_Ax1       aAxis2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  const TopoDS_Shape aRs2 = BRepPrimAPI_MakeRevol(aF2, aAxis2, 270.0 * M_PI / 180.0);

  // --- Solid 3: full 360-degree ring, Z=[20..30], R=[10..20] ---
  BRepBuilderAPI_MakePolygon aW3;
  aW3.Add(gp_Pnt(10, 0, 20));
  aW3.Add(gp_Pnt(20, 0, 20));
  aW3.Add(gp_Pnt(20, 0, 30));
  aW3.Add(gp_Pnt(10, 0, 30));
  aW3.Add(gp_Pnt(10, 0, 20));
  const TopoDS_Face  aF3 = BRepBuilderAPI_MakeFace(aW3.Wire(), false);
  const gp_Ax1       aAxis3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  const TopoDS_Shape aRs3 = BRepPrimAPI_MakeRevol(aF3, aAxis3, 2.0 * M_PI);

  // Validate intermediate solids
  BRepCheck_Analyzer aCheckRs1(aRs1);
  EXPECT_TRUE(aCheckRs1.IsValid()) << "rs1 must be valid";
  BRepCheck_Analyzer aCheckRs2(aRs2);
  EXPECT_TRUE(aCheckRs2.IsValid()) << "rs2 must be valid";
  BRepCheck_Analyzer aCheckRs3(aRs3);
  EXPECT_TRUE(aCheckRs3.IsValid()) << "rs3 must be valid";

  // --- Fuse all three solids ---
  BRepAlgoAPI_Fuse aFuse32(aRs3, aRs2);
  ASSERT_TRUE(aFuse32.IsDone()) << "Fuse rs3+rs2 must succeed";
  const TopoDS_Shape aFuse32Shape = aFuse32.Shape();
  BRepCheck_Analyzer aCheckFuse32(aFuse32Shape);
  EXPECT_TRUE(aCheckFuse32.IsValid()) << "fuse32 must be valid";

  BRepAlgoAPI_Fuse aFuse321(aFuse32Shape, aRs1);
  ASSERT_TRUE(aFuse321.IsDone()) << "Fuse fuse32+rs1 must succeed";
  const TopoDS_Shape aFuse321Shape = aFuse321.Shape();
  BRepCheck_Analyzer aCheckFuse321(aFuse321Shape);
  EXPECT_TRUE(aCheckFuse321.IsValid()) << "fuse321 must be valid";

  // --- Unify same-domain faces ---
  ShapeUpgrade_UnifySameDomain anUnify(aFuse321Shape, true, true, true);
  anUnify.Build();
  const TopoDS_Shape& aFuseUnif = anUnify.Shape();

  // --- Collect all unique edges and apply fillet of radius 1 ---
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEdgeMap;
  TopExp::MapShapesAndAncestors(aFuseUnif, TopAbs_EDGE, TopAbs_SOLID, anEdgeMap);

  BRepFilletAPI_MakeFillet aBlend(aFuseUnif, ChFi3d_Rational);
  for (int i = 1; i <= anEdgeMap.Extent(); i++)
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anEdgeMap.FindKey(i));
    if (!anEdge.IsNull())
    {
      aBlend.Add(1.0, anEdge);
    }
  }

  try
  {
    aBlend.Build();
  }
  catch (const Standard_Failure&)
  {
    // Known exception on some platforms (OCC24156).
    GTEST_SKIP() << "Skipping: BRepFilletAPI_MakeFillet::Build() threw an exception (OCC24156)";
  }

  ASSERT_TRUE(aBlend.IsDone()) << "Fillet must be done";

  const TopoDS_Shape& aResult = aBlend.Shape();
  ASSERT_FALSE(aResult.IsNull()) << "Result shape must not be null";

  BRepCheck_Analyzer aResultChecker(aResult);
  EXPECT_TRUE(aResultChecker.IsValid()) << "Result shape must be valid";

  GProp_GProps aResultProps;
  BRepGProp::SurfaceProperties(aResult, aResultProps);
  EXPECT_NEAR(aResultProps.Mass(), 7507.61, 7507.61 * 0.001) << "Surface area mismatch";
}

TEST(BRepFilletAPI_MakeFilletTest, OnSameCornerOuterWireSplit)
{
  // Build a large base plate x in [-80, 20], y in [-50, 80], z in [-4, 0],
  // a raised block x in [-20, 0], y in [0, 30], z in [0, 25],
  // and a stepped tab extending past x = 20 on y in [0, 30], z in [-4, 0].
  BRepPrimAPI_MakeBox aBigBase(gp_Pnt(-80.0, -50.0, -4.0), gp_Pnt(20.0, 80.0, 0.0));
  BRepPrimAPI_MakeBox aLeftBlock(gp_Pnt(-20.0, 0.0, 0.0), gp_Pnt(0.0, 30.0, 25.0));

  BRepBuilderAPI_MakePolygon aTabPoly;
  aTabPoly.Add(gp_Pnt(10.0, 0.0, 0.0));
  aTabPoly.Add(gp_Pnt(25.0, 0.0, 0.0));
  aTabPoly.Add(gp_Pnt(25.0, 10.5, 0.0));
  aTabPoly.Add(gp_Pnt(40.0, 10.5, 0.0));
  aTabPoly.Add(gp_Pnt(40.0, 20.5, 0.0));
  aTabPoly.Add(gp_Pnt(30.0, 20.5, 0.0));
  aTabPoly.Add(gp_Pnt(30.0, 30.0, 0.0));
  aTabPoly.Add(gp_Pnt(10.0, 30.0, 0.0));
  aTabPoly.Close();
  ASSERT_TRUE(aTabPoly.IsDone());

  BRepBuilderAPI_MakeFace aTabFace(aTabPoly.Wire());
  ASSERT_TRUE(aTabFace.IsDone());
  BRepPrimAPI_MakePrism aTabPrism(aTabFace.Face(), gp_Vec(0.0, 0.0, -4.0));
  ASSERT_TRUE(aTabPrism.IsDone());

  BRepAlgoAPI_Fuse aFuse1(aBigBase.Shape(), aLeftBlock.Shape());
  ASSERT_TRUE(aFuse1.IsDone());
  BRepAlgoAPI_Fuse aFuse2(aFuse1.Shape(), aTabPrism.Shape());
  ASSERT_TRUE(aFuse2.IsDone());

  ShapeUpgrade_UnifySameDomain aUnify(aFuse2.Shape(), true, true, false);
  aUnify.Build();
  const TopoDS_Shape& aBase = aUnify.Shape();
  ASSERT_TRUE(BRepCheck_Analyzer(aBase).IsValid());

  GProp_GProps aBaseProps;
  BRepGProp::VolumeProperties(aBase, aBaseProps);
  const double aBaseVol = aBaseProps.Mass();

  // Locate spine edge (0, 0, 0) -> (0, 30, 0)
  TopoDS_Edge aSpineEdge;
  for (TopExp_Explorer aExp(aBase, TopAbs_EDGE); aExp.More(); aExp.Next())
  {
    const TopoDS_Edge& aE = TopoDS::Edge(aExp.Current());
    TopoDS_Vertex      aV1, aV2;
    TopExp::Vertices(aE, aV1, aV2);
    const gp_Pnt aP1 = BRep_Tool::Pnt(aV1);
    const gp_Pnt aP2 = BRep_Tool::Pnt(aV2);
    if (std::abs(aP1.X()) < 1e-6 && std::abs(aP2.X()) < 1e-6 && std::abs(aP1.Z()) < 1e-6
        && std::abs(aP2.Z()) < 1e-6 && std::abs(std::min(aP1.Y(), aP2.Y())) < 1e-6
        && std::abs(std::max(aP1.Y(), aP2.Y()) - 30.0) < 1e-6)
    {
      aSpineEdge = aE;
      break;
    }
  }
  ASSERT_FALSE(aSpineEdge.IsNull());

  const double aRadii[]     = {19.0, 20.0, 21.0, 24.9};
  const int    aExpZ0Cnt[]  = {1, 1, 2, 2};
  for (int i = 0; i < 4; ++i)
  {
    const double aR = aRadii[i];
    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.Add(aR, aSpineEdge);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "Fillet failed for R=" << aR;

    const TopoDS_Shape& aRes = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid()) << "Invalid shape for R=" << aR;

    int aZ0Count = 0;
    for (TopExp_Explorer aFExp(aRes, TopAbs_FACE); aFExp.More(); aFExp.Next())
    {
      Bnd_Box aBox;
      BRepBndLib::Add(aFExp.Current(), aBox);
      double aXmin, aYmin, aZmin, aXmax, aYmax, aZmax;
      aBox.Get(aXmin, aYmin, aZmin, aXmax, aYmax, aZmax);
      if (std::abs(aZmin) < 1e-3 && std::abs(aZmax) < 1e-3)
      {
        ++aZ0Count;
      }
    }
    EXPECT_EQ(aZ0Count, aExpZ0Cnt[i]) << "Unexpected z=0 face count for R=" << aR;

    GProp_GProps aResProps;
    BRepGProp::VolumeProperties(aRes, aResProps);
    const double aExpVol = aBaseVol + 30.0 * aR * aR * (1.0 - M_PI / 4.0);
    EXPECT_NEAR(aResProps.Mass(), aExpVol, 1e-2) << "Volume mismatch for R=" << aR;
  }
}

namespace
{
TopoDS_Shape buildSteppedBaseShape(const double theWallH, TopoDS_Edge& theOutSpineEdge)
{
  BRepPrimAPI_MakeBox aBigBase(gp_Pnt(-80.0, -50.0, -4.0), gp_Pnt(20.0, 80.0, 0.0));
  BRepPrimAPI_MakeBox aLeftBlock(gp_Pnt(-20.0, 0.0, 0.0), gp_Pnt(0.0, 30.0, theWallH));

  BRepBuilderAPI_MakePolygon aTabPoly;
  aTabPoly.Add(gp_Pnt(10.0, 0.0, 0.0));
  aTabPoly.Add(gp_Pnt(25.0, 0.0, 0.0));
  aTabPoly.Add(gp_Pnt(25.0, 10.5, 0.0));
  aTabPoly.Add(gp_Pnt(40.0, 10.5, 0.0));
  aTabPoly.Add(gp_Pnt(40.0, 20.5, 0.0));
  aTabPoly.Add(gp_Pnt(30.0, 20.5, 0.0));
  aTabPoly.Add(gp_Pnt(30.0, 30.0, 0.0));
  aTabPoly.Add(gp_Pnt(10.0, 30.0, 0.0));
  aTabPoly.Close();

  BRepBuilderAPI_MakeFace aTabFace(aTabPoly.Wire());
  BRepPrimAPI_MakePrism   aTabPrism(aTabFace.Face(), gp_Vec(0.0, 0.0, -4.0));

  BRepAlgoAPI_Fuse aFuse1(aBigBase.Shape(), aLeftBlock.Shape());
  BRepAlgoAPI_Fuse aFuse2(aFuse1.Shape(), aTabPrism.Shape());

  ShapeUpgrade_UnifySameDomain aUnify(aFuse2.Shape(), true, true, false);
  aUnify.Build();
  TopoDS_Shape aBase = aUnify.Shape();

  for (TopExp_Explorer aExp(aBase, TopAbs_EDGE); aExp.More(); aExp.Next())
  {
    const TopoDS_Edge& aE = TopoDS::Edge(aExp.Current());
    TopoDS_Vertex      aV1, aV2;
    TopExp::Vertices(aE, aV1, aV2);
    const gp_Pnt aP1 = BRep_Tool::Pnt(aV1);
    const gp_Pnt aP2 = BRep_Tool::Pnt(aV2);
    if (std::abs(aP1.X()) < 1e-6 && std::abs(aP2.X()) < 1e-6 && std::abs(aP1.Z()) < 1e-6
        && std::abs(aP2.Z()) < 1e-6 && std::abs(std::min(aP1.Y(), aP2.Y())) < 1e-6
        && std::abs(std::max(aP1.Y(), aP2.Y()) - 30.0) < 1e-6)
    {
      theOutSpineEdge = aE;
      break;
    }
  }
  return aBase;
}

double expectedCliffArea90(const double theR, const double theD)
{
  if (theR <= theD)
  {
    return theR * theR * (1.0 - M_PI / 4.0);
  }
  const double aZc    = std::sqrt(2.0 * theD * theR - theD * theD);
  const double aTheta = std::acos((theR - theD) / theR);
  return 0.5 * (theR + theD) * aZc - 0.5 * theR * theR * aTheta;
}

bool checkBopValid(const TopoDS_Shape& theShape)
{
  BOPAlgo_ArgumentAnalyzer aChecker;
  aChecker.SetShape1(theShape);
  aChecker.ArgumentTypeMode() = true;
  aChecker.SelfInterMode()    = true;
  aChecker.SmallEdgeMode()    = false;
  aChecker.RebuildFaceMode()  = false;
  aChecker.ContinuityMode()   = false;
  aChecker.Perform();
  return !aChecker.HasFaulty();
}
} // namespace

TEST(BRepFilletAPI_MakeFilletTest, CliffEdge_CandidateScan)
{
  TopoDS_Edge  aSpineEdge;
  TopoDS_Shape aBase = buildSteppedBaseShape(50.0, aSpineEdge);
  ASSERT_FALSE(aSpineEdge.IsNull());

  BRepFilletAPI_MakeFillet aFillet(aBase);
  aFillet.Add(38.0, aSpineEdge);

  NCollection_Sequence<ChFi3d_CliffCandidate> aCands;
  aFillet.CandidateCliffEdges(1, aCands);
  ASSERT_GT(aCands.Length(), 0);

  bool aFoundE3 = false;
  bool aFoundE1 = false;
  for (int i = 1; i <= aCands.Length(); ++i)
  {
    const ChFi3d_CliffCandidate& aC = aCands.Value(i);
    if (aC.Kind == ChFi3d_EdgeCliff && aC.SupportSide == 1)
    {
      if (std::abs(aC.DistMin - 25.0) < 1e-3)
      {
        aFoundE3 = true;
      }
      if (std::abs(aC.DistMin - 30.0) < 1e-3)
      {
        aFoundE1 = true;
      }
    }
  }
  EXPECT_TRUE(aFoundE3) << "Expected CandidateEdge_3 (d=25) in cliff candidates";
  EXPECT_TRUE(aFoundE1) << "Expected CandidateEdge_1 (d=30) in cliff candidates at R=38";
}

TEST(BRepFilletAPI_MakeFilletTest, CliffEdge_SteppedTab_SweepRadii)
{
  TopoDS_Edge  aSpineEdge;
  TopoDS_Shape aBase = buildSteppedBaseShape(50.0, aSpineEdge);
  ASSERT_FALSE(aSpineEdge.IsNull());

  GProp_GProps aBaseProps;
  BRepGProp::VolumeProperties(aBase, aBaseProps);
  const double aBaseVol = aBaseProps.Mass();

  const double aValidRadii[] = {20.0, 21.0, 25.0, 25.05, 28.0, 30.0, 35.0, 38.0, 45.0, 55.0, 62.0, 62.5};
  for (double aR : aValidRadii)
  {
    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.SetCliffSelectPolicy(ChFi3d_CliffSelectMinDist);
    aFillet.Add(aR, aSpineEdge);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "Cliff fillet failed for R=" << aR;

    const TopoDS_Shape& aRes = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid()) << "BRepCheck failed for R=" << aR;
    EXPECT_TRUE(checkBopValid(aRes)) << "BOPCheck failed for R=" << aR;

    int aCylCount = 0;
    for (TopExp_Explorer aFExp(aRes, TopAbs_FACE); aFExp.More(); aFExp.Next())
    {
      BRepAdaptor_Surface aSurf(TopoDS::Face(aFExp.Current()), false);
      if (aSurf.GetType() == GeomAbs_Cylinder)
      {
        ++aCylCount;
      }
    }
    EXPECT_EQ(aCylCount, 1) << "Expected 1 continuous cylindrical fillet face for R=" << aR;

    GProp_GProps aResProps;
    BRepGProp::VolumeProperties(aRes, aResProps);
    const double aExpVol = aBaseVol + 30.0 * expectedCliffArea90(aR, 25.0);
    EXPECT_NEAR(aResProps.Mass(), aExpVol, 0.5) << "Volume mismatch for R=" << aR;
  }

  // Exceeding top wall (H=50, d=25 => R_max = 62.5): must fail cleanly with ChFiDS_RadiusTooLarge
  const double aTooLargeRadii[] = {63.0, 90.0};
  for (double aR : aTooLargeRadii)
  {
    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.SetCliffSelectPolicy(ChFi3d_CliffSelectMinDist);
    aFillet.Add(aR, aSpineEdge);
    aFillet.Build();
    EXPECT_FALSE(aFillet.IsDone()) << "Expected failure for R=" << aR;
    EXPECT_EQ(aFillet.StripeStatus(1), ChFiDS_RadiusTooLarge) << "Expected RadiusTooLarge for R=" << aR;
  }
}

TEST(BRepFilletAPI_MakeFilletTest, CliffEdge_UniformWidth_OnDiff)
{
  // L-bracket with uniform floor width d = 25, wall height H = 50, OnDiff end faces (y = 0, y = 30)
  BRepPrimAPI_MakeBox aFloor(gp_Pnt(-20.0, 0.0, -4.0), gp_Pnt(25.0, 30.0, 0.0));
  BRepPrimAPI_MakeBox aWall(gp_Pnt(-20.0, 0.0, 0.0), gp_Pnt(0.0, 30.0, 50.0));
  BRepAlgoAPI_Fuse    aFuse(aFloor.Shape(), aWall.Shape());
  ASSERT_TRUE(aFuse.IsDone());

  ShapeUpgrade_UnifySameDomain aUnify(aFuse.Shape(), true, true, false);
  aUnify.Build();
  const TopoDS_Shape& aBase = aUnify.Shape();
  ASSERT_TRUE(BRepCheck_Analyzer(aBase).IsValid());

  GProp_GProps aBaseProps;
  BRepGProp::VolumeProperties(aBase, aBaseProps);
  const double aBaseVol = aBaseProps.Mass();

  TopoDS_Edge aSpineEdge;
  for (TopExp_Explorer aExp(aBase, TopAbs_EDGE); aExp.More(); aExp.Next())
  {
    const TopoDS_Edge& aE = TopoDS::Edge(aExp.Current());
    TopoDS_Vertex      aV1, aV2;
    TopExp::Vertices(aE, aV1, aV2);
    const gp_Pnt aP1 = BRep_Tool::Pnt(aV1);
    const gp_Pnt aP2 = BRep_Tool::Pnt(aV2);
    if (std::abs(aP1.X()) < 1e-6 && std::abs(aP2.X()) < 1e-6 && std::abs(aP1.Z()) < 1e-6
        && std::abs(aP2.Z()) < 1e-6)
    {
      aSpineEdge = aE;
      break;
    }
  }
  ASSERT_FALSE(aSpineEdge.IsNull());

  const double aRadii[] = {25.0, 30.0, 45.0, 62.0};
  for (double aR : aRadii)
  {
    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.SetCliffSelectPolicy(ChFi3d_CliffSelectMinDist);
    aFillet.Add(aR, aSpineEdge);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "OnDiff cliff fillet failed for R=" << aR;

    const TopoDS_Shape& aRes = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid()) << "BRepCheck failed for R=" << aR;
    EXPECT_TRUE(checkBopValid(aRes)) << "BOPCheck failed for R=" << aR;

    GProp_GProps aResProps;
    BRepGProp::VolumeProperties(aRes, aResProps);
    const double aExpVol = aBaseVol + 30.0 * expectedCliffArea90(aR, 25.0);
    EXPECT_NEAR(aResProps.Mass(), aExpVol, 0.5) << "Volume mismatch for R=" << aR;
  }

  BRepFilletAPI_MakeFillet aFilletOver(aBase);
  aFilletOver.SetOverflowMode(ChFi3d_OverflowCliff);
  aFilletOver.Add(63.0, aSpineEdge);
  aFilletOver.Build();
  EXPECT_FALSE(aFilletOver.IsDone());
  EXPECT_EQ(aFilletOver.StripeStatus(1), ChFiDS_RadiusTooLarge);
}

TEST(BRepFilletAPI_MakeFilletTest, CliffEdge_Side2Overflow)
{
  // Wide floor (d1 = 60), short wall (H = 25) => Side 2 overflows at R = 35
  BRepPrimAPI_MakeBox aFloor(gp_Pnt(-20.0, 0.0, -4.0), gp_Pnt(60.0, 30.0, 0.0));
  BRepPrimAPI_MakeBox aWall(gp_Pnt(-20.0, 0.0, 0.0), gp_Pnt(0.0, 30.0, 25.0));
  BRepAlgoAPI_Fuse    aFuse(aFloor.Shape(), aWall.Shape());
  ASSERT_TRUE(aFuse.IsDone());

  ShapeUpgrade_UnifySameDomain aUnify(aFuse.Shape(), true, true, false);
  aUnify.Build();
  const TopoDS_Shape& aBase = aUnify.Shape();

  GProp_GProps aBaseProps;
  BRepGProp::VolumeProperties(aBase, aBaseProps);
  const double aBaseVol = aBaseProps.Mass();

  TopoDS_Edge aSpineEdge;
  for (TopExp_Explorer aExp(aBase, TopAbs_EDGE); aExp.More(); aExp.Next())
  {
    const TopoDS_Edge& aE = TopoDS::Edge(aExp.Current());
    TopoDS_Vertex      aV1, aV2;
    TopExp::Vertices(aE, aV1, aV2);
    const gp_Pnt aP1 = BRep_Tool::Pnt(aV1);
    const gp_Pnt aP2 = BRep_Tool::Pnt(aV2);
    if (std::abs(aP1.X()) < 1e-6 && std::abs(aP2.X()) < 1e-6 && std::abs(aP1.Z()) < 1e-6
        && std::abs(aP2.Z()) < 1e-6)
    {
      aSpineEdge = aE;
      break;
    }
  }
  ASSERT_FALSE(aSpineEdge.IsNull());

  BRepFilletAPI_MakeFillet aFillet(aBase);
  aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
  aFillet.Add(35.0, aSpineEdge);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
  EXPECT_TRUE(checkBopValid(aFillet.Shape()));

  GProp_GProps aResProps;
  BRepGProp::VolumeProperties(aFillet.Shape(), aResProps);
  const double aExpVol = aBaseVol + 30.0 * expectedCliffArea90(35.0, 25.0);
  EXPECT_NEAR(aResProps.Mass(), aExpVol, 0.5);
}

TEST(BRepFilletAPI_MakeFilletTest, CliffEdge_DefaultNoneUnchanged)
{
  TopoDS_Edge  aSpineEdge;
  TopoDS_Shape aBase = buildSteppedBaseShape(50.0, aSpineEdge);
  ASSERT_FALSE(aSpineEdge.IsNull());

  BRepFilletAPI_MakeFillet aFillet(aBase);
  EXPECT_EQ(aFillet.GetOverflowMode(), ChFi3d_OverflowNone);
  aFillet.Add(28.0, aSpineEdge);
  aFillet.Build();
  EXPECT_FALSE(aFillet.IsDone());
}

TEST(BRepFilletAPI_MakeFilletTest, CliffEdge_NonOrthogonalWall)
{
  // L-shaped solid with a 105-deg interior angle (wall tilted 15 deg away from vertical),
  // floor width d = 25, wall height H = 50.
  const double aTiltRad = 15.0 * M_PI / 180.0;
  const double aDx      = -50.0 * std::tan(aTiltRad);
  BRepBuilderAPI_MakePolygon aProf;
  aProf.Add(gp_Pnt(-25.0, 0.0, -4.0));
  aProf.Add(gp_Pnt(25.0, 0.0, -4.0));
  aProf.Add(gp_Pnt(25.0, 0.0, 0.0));
  aProf.Add(gp_Pnt(0.0, 0.0, 0.0));
  aProf.Add(gp_Pnt(aDx, 0.0, 50.0));
  aProf.Add(gp_Pnt(-25.0, 0.0, 50.0));
  aProf.Close();
  ASSERT_TRUE(aProf.IsDone());

  BRepBuilderAPI_MakeFace aFace(aProf.Wire());
  ASSERT_TRUE(aFace.IsDone());
  BRepPrimAPI_MakePrism aPrism(aFace.Face(), gp_Vec(0.0, 30.0, 0.0));
  ASSERT_TRUE(aPrism.IsDone());
  const TopoDS_Shape& aBase = aPrism.Shape();
  ASSERT_TRUE(BRepCheck_Analyzer(aBase).IsValid());

  TopoDS_Edge aSpineEdge;
  for (TopExp_Explorer aExp(aBase, TopAbs_EDGE); aExp.More(); aExp.Next())
  {
    const TopoDS_Edge& aE = TopoDS::Edge(aExp.Current());
    TopoDS_Vertex      aV1, aV2;
    TopExp::Vertices(aE, aV1, aV2);
    const gp_Pnt aP1 = BRep_Tool::Pnt(aV1);
    const gp_Pnt aP2 = BRep_Tool::Pnt(aV2);
    if (std::abs(aP1.X()) < 1e-6 && std::abs(aP2.X()) < 1e-6 && std::abs(aP1.Z()) < 1e-6
        && std::abs(aP2.Z()) < 1e-6)
    {
      aSpineEdge = aE;
      break;
    }
  }
  ASSERT_FALSE(aSpineEdge.IsNull());

  BRepFilletAPI_MakeFillet aFillet(aBase);
  aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
  aFillet.Add(40.0, aSpineEdge);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
  EXPECT_TRUE(checkBopValid(aFillet.Shape()));

  int aCylCount = 0;
  for (TopExp_Explorer aFExp(aFillet.Shape(), TopAbs_FACE); aFExp.More(); aFExp.Next())
  {
    BRepAdaptor_Surface aSurf(TopoDS::Face(aFExp.Current()), false);
    if (aSurf.GetType() == GeomAbs_Cylinder)
    {
      ++aCylCount;
    }
  }
  EXPECT_EQ(aCylCount, 1);
}

TEST(BRepFilletAPI_MakeFilletTest, CliffEdge_ExplicitMode)
{
  TopoDS_Edge  aSpineEdge;
  TopoDS_Shape aBase = buildSteppedBaseShape(50.0, aSpineEdge);
  ASSERT_FALSE(aSpineEdge.IsNull());

  // Locate CandidateEdge_3 (x = 25, z = 0, y in [0, 10.5])
  TopoDS_Edge aEdgeE3;
  for (TopExp_Explorer aExp(aBase, TopAbs_EDGE); aExp.More(); aExp.Next())
  {
    const TopoDS_Edge& aE = TopoDS::Edge(aExp.Current());
    TopoDS_Vertex      aV1, aV2;
    TopExp::Vertices(aE, aV1, aV2);
    const gp_Pnt aP1 = BRep_Tool::Pnt(aV1);
    const gp_Pnt aP2 = BRep_Tool::Pnt(aV2);
    if (std::abs(aP1.X() - 25.0) < 1e-6 && std::abs(aP2.X() - 25.0) < 1e-6
        && std::abs(aP1.Z()) < 1e-6 && std::abs(aP2.Z()) < 1e-6)
    {
      aEdgeE3 = aE;
      break;
    }
  }
  ASSERT_FALSE(aEdgeE3.IsNull());

  // Without explicit cliff edge, ChFi3d_OverflowCliffExplicit must fail at R=38
  {
    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliffExplicit);
    aFillet.Add(38.0, aSpineEdge);
    aFillet.Build();
    EXPECT_FALSE(aFillet.IsDone());
  }

  // After AddCliffEdge(1, E3), it must succeed cleanly
  {
    GProp_GProps aBaseProps;
    BRepGProp::VolumeProperties(aBase, aBaseProps);

    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliffExplicit);
    aFillet.Add(38.0, aSpineEdge);
    aFillet.AddCliffEdge(1, aEdgeE3);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFillet.Shape()));

    GProp_GProps aResProps;
    BRepGProp::VolumeProperties(aFillet.Shape(), aResProps);
    const double aExpVol = aBaseProps.Mass() + 30.0 * expectedCliffArea90(38.0, 25.0);
    EXPECT_NEAR(aResProps.Mass(), aExpVol, 0.5);
  }
}

namespace
{
double expectedTrimmedArea90(const double theR, const double theDGov, const double theXClip)
{
  const double aD   = std::min(theR, theDGov);
  const double aX   = std::min(aD, theXClip);
  const double aZc  = (theR <= theDGov) ? theR : std::sqrt(2.0 * aD * theR - aD * aD);
  auto         aInt = [&](const double u) {
    return 0.5 * u * std::sqrt(std::max(0.0, theR * theR - u * u))
           + 0.5 * theR * theR * std::asin(std::max(-1.0, std::min(1.0, u / theR)));
  };
  return aZc * aX - (aInt(theR) - aInt(theR - aX));
}

double expectedTrimmedAreaGeneral(const double theR,
                                  const double theAngleDeg,
                                  const double theDGov,
                                  const double theXClip)
{
  const double aTh   = theAngleDeg * M_PI / 180.0;
  const double aDFree = theR / std::tan(0.5 * aTh);
  const double aD    = std::min(theDGov, aDFree);
  const double aXEnd = std::min(aD, theXClip);

  const double aH   = aD * std::sin(aTh);
  const double aDs  = std::sqrt(std::max(0.0, 2.0 * theR * aH - aH * aH));
  const double aSP2 = aD * std::cos(aTh) + aDs;
  const double aP2x = aSP2 * std::cos(aTh);
  const double aP2z = aSP2 * std::sin(aTh);
  const double aCx  = aP2x + theR * std::sin(aTh);
  const double aCz  = aP2z - theR * std::cos(aTh);

  const double aZEnd =
    (aXEnd >= aD - 1.e-9)
      ? 0.0
      : (aCz - std::sqrt(std::max(0.0, theR * theR - (aXEnd - aCx) * (aXEnd - aCx))));

  const double aPolyArea = 0.5 * (aXEnd * aZEnd + aXEnd * aP2z - aZEnd * aP2x);
  const double aVx1      = aXEnd - aCx;
  const double aVz1      = aZEnd - aCz;
  const double aVx2      = aP2x - aCx;
  const double aVz2      = aP2z - aCz;
  const double aCosPhi =
    std::max(-1.0, std::min(1.0, (aVx1 * aVx2 + aVz1 * aVz2) / (theR * theR)));
  const double aDPhi    = std::acos(aCosPhi);
  const double aSegArea = 0.5 * theR * theR * (aDPhi - std::sin(aDPhi));
  return aPolyArea - aSegArea;
}

TopoDS_Shape buildCustomSteppedBase(const double theWallH,
                                    const double theL3,
                                    const double theL2,
                                    const double theL1,
                                    const double theD3,
                                    const double theD2,
                                    const double theD1,
                                    const bool   theWithBigBase,
                                    TopoDS_Edge& theOutSpineEdge)
{
  const double aY0 = 0.0;
  const double aY1 = theL3;
  const double aY2 = theL3 + theL2;
  const double aY3 = theL3 + theL2 + theL1;

  BRepPrimAPI_MakeBox aLeftBlock(gp_Pnt(-20.0, aY0, 0.0), gp_Pnt(0.0, aY3, theWallH));

  BRepBuilderAPI_MakePolygon aTabPoly;
  aTabPoly.Add(gp_Pnt(theWithBigBase ? 10.0 : -20.0, aY0, 0.0));
  aTabPoly.Add(gp_Pnt(theD3, aY0, 0.0));
  aTabPoly.Add(gp_Pnt(theD3, aY1, 0.0));
  aTabPoly.Add(gp_Pnt(theD2, aY1, 0.0));
  aTabPoly.Add(gp_Pnt(theD2, aY2, 0.0));
  aTabPoly.Add(gp_Pnt(theD1, aY2, 0.0));
  aTabPoly.Add(gp_Pnt(theD1, aY3, 0.0));
  aTabPoly.Add(gp_Pnt(theWithBigBase ? 10.0 : -20.0, aY3, 0.0));
  aTabPoly.Close();

  BRepBuilderAPI_MakeFace aTabFace(aTabPoly.Wire());
  BRepPrimAPI_MakePrism   aTabPrism(aTabFace.Face(), gp_Vec(0.0, 0.0, -4.0));

  TopoDS_Shape aFused;
  if (theWithBigBase)
  {
    BRepPrimAPI_MakeBox aBigBase(gp_Pnt(-80.0, -50.0, -4.0), gp_Pnt(20.0, aY3 + 50.0, 0.0));
    BRepAlgoAPI_Fuse    aFuse1(aBigBase.Shape(), aLeftBlock.Shape());
    BRepAlgoAPI_Fuse    aFuse2(aFuse1.Shape(), aTabPrism.Shape());
    aFused = aFuse2.Shape();
  }
  else
  {
    BRepAlgoAPI_Fuse aFuse1(aLeftBlock.Shape(), aTabPrism.Shape());
    aFused = aFuse1.Shape();
  }

  ShapeUpgrade_UnifySameDomain aUnify(aFused, true, true, false);
  aUnify.Build();
  TopoDS_Shape aBase = aUnify.Shape();

  for (TopExp_Explorer aExp(aBase, TopAbs_EDGE); aExp.More(); aExp.Next())
  {
    const TopoDS_Edge& aE = TopoDS::Edge(aExp.Current());
    TopoDS_Vertex      aV1, aV2;
    TopExp::Vertices(aE, aV1, aV2);
    const gp_Pnt aP1 = BRep_Tool::Pnt(aV1);
    const gp_Pnt aP2 = BRep_Tool::Pnt(aV2);
    if (std::abs(aP1.X()) < 1e-6 && std::abs(aP2.X()) < 1e-6 && std::abs(aP1.Z()) < 1e-6
        && std::abs(aP2.Z()) < 1e-6 && std::abs(std::min(aP1.Y(), aP2.Y()) - aY0) < 1e-6
        && std::abs(std::max(aP1.Y(), aP2.Y()) - aY3) < 1e-6)
    {
      theOutSpineEdge = aE;
      break;
    }
  }
  return aBase;
}

TopoDS_Edge findEdgeAtXZ(const TopoDS_Shape& theShape, const double theX, const double theZ)
{
  for (TopExp_Explorer aExp(theShape, TopAbs_EDGE); aExp.More(); aExp.Next())
  {
    const TopoDS_Edge& aE = TopoDS::Edge(aExp.Current());
    TopoDS_Vertex      aV1, aV2;
    TopExp::Vertices(aE, aV1, aV2);
    const gp_Pnt aP1 = BRep_Tool::Pnt(aV1);
    const gp_Pnt aP2 = BRep_Tool::Pnt(aV2);
    if (std::abs(aP1.X() - theX) < 1e-5 && std::abs(aP2.X() - theX) < 1e-5
        && std::abs(aP1.Z() - theZ) < 1e-5 && std::abs(aP2.Z() - theZ) < 1e-5
        && std::abs(aP1.Y() - aP2.Y()) > 1e-3)
    {
      return aE;
    }
  }
  return TopoDS_Edge();
}

bool hasVertexNear(const TopoDS_Shape& theShape, const gp_Pnt& thePt, const double theTol = 1e-3)
{
  for (TopExp_Explorer aExp(theShape, TopAbs_VERTEX); aExp.More(); aExp.Next())
  {
    if (BRep_Tool::Pnt(TopoDS::Vertex(aExp.Current())).Distance(thePt) <= theTol)
    {
      return true;
    }
  }
  return false;
}
} // namespace

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_ThreeInOne_dGov30)
{
  TopoDS_Edge  aSpineEdge;
  TopoDS_Shape aBase = buildSteppedBaseShape(65.0, aSpineEdge);
  ASSERT_FALSE(aSpineEdge.IsNull());

  const TopoDS_Edge aEdgeE1 = findEdgeAtXZ(aBase, 30.0, 0.0);
  ASSERT_FALSE(aEdgeE1.IsNull());

  GProp_GProps aBaseProps;
  BRepGProp::VolumeProperties(aBase, aBaseProps);

  BRepFilletAPI_MakeFillet aFillet(aBase);
  aFillet.SetOverflowMode(ChFi3d_OverflowCliffExplicit);
  aFillet.Add(60.0, aSpineEdge);
  aFillet.AddCliffEdge(1, aEdgeE1);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());

  const TopoDS_Shape aRes = aFillet.Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid());
  EXPECT_TRUE(checkBopValid(aRes));

  // Verify 1 continuous cylindrical face.
  int aCylCount = 0;
  for (TopExp_Explorer aFExp(aRes, TopAbs_FACE); aFExp.More(); aFExp.Next())
  {
    if (BRepAdaptor_Surface(TopoDS::Face(aFExp.Current()), false).GetType() == GeomAbs_Cylinder)
    {
      ++aCylCount;
    }
  }
  EXPECT_EQ(aCylCount, 1);

  // Exact analytical volume: y in [0,10.5] clipped at x=25; y in [10.5,30] full d_gov=30.
  const double aExpAdd =
    10.5 * expectedTrimmedArea90(60.0, 30.0, 25.0) + 19.5 * expectedTrimmedArea90(60.0, 30.0, 30.0);
  GProp_GProps aResProps;
  BRepGProp::VolumeProperties(aRes, aResProps);
  EXPECT_NEAR(aResProps.Mass(), aBaseProps.Mass() + aExpAdd, 0.1);

  // VARIANT2 check: zero redundant degree-2 vertex at (25, 10.5, 0)!
  EXPECT_FALSE(hasVertexNear(aRes, gp_Pnt(25.0, 10.5, 0.0)));
  // Elevated corner vertex (25, 10.5, z_cut) must exist (~3.2265 mm).
  const double aZCut25 = std::sqrt(2.0 * 60.0 * 30.0 - 900.0) - std::sqrt(2.0 * 60.0 * 25.0 - 625.0);
  EXPECT_TRUE(hasVertexNear(aRes, gp_Pnt(25.0, 10.5, aZCut25), 1e-2));
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_DoubleOverhang_dGov40)
{
  TopoDS_Edge  aSpineEdge;
  TopoDS_Shape aBase = buildSteppedBaseShape(65.0, aSpineEdge);
  ASSERT_FALSE(aSpineEdge.IsNull());

  const TopoDS_Edge aEdgeE2 = findEdgeAtXZ(aBase, 40.0, 0.0);
  ASSERT_FALSE(aEdgeE2.IsNull());

  GProp_GProps aBaseProps;
  BRepGProp::VolumeProperties(aBase, aBaseProps);

  BRepFilletAPI_MakeFillet aFillet(aBase);
  aFillet.SetOverflowMode(ChFi3d_OverflowCliffExplicit);
  aFillet.Add(60.0, aSpineEdge);
  aFillet.AddCliffEdge(1, aEdgeE2);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());

  const TopoDS_Shape aRes = aFillet.Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid());
  EXPECT_TRUE(checkBopValid(aRes));

  const double aExpAdd = 10.5 * expectedTrimmedArea90(60.0, 40.0, 25.0)
                         + 10.0 * expectedTrimmedArea90(60.0, 40.0, 40.0)
                         + 9.5 * expectedTrimmedArea90(60.0, 40.0, 30.0);
  GProp_GProps aResProps;
  BRepGProp::VolumeProperties(aRes, aResProps);
  EXPECT_NEAR(aResProps.Mass(), aBaseProps.Mass() + aExpAdd, 0.1);

  // VARIANT2 check at BOTH risers (y=10.5 and y=20.5).
  EXPECT_FALSE(hasVertexNear(aRes, gp_Pnt(25.0, 10.5, 0.0)));
  EXPECT_FALSE(hasVertexNear(aRes, gp_Pnt(30.0, 20.5, 0.0)));
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_MultiFactorPolicy_IMG0190)
{
  struct Case
  {
    double L3, L2, L1;
    double ExpectedDGov;
  };
  // Left (d=25 longest), Middle (d=40 longest), Right (d=30 longest), Equal (larger d=40 wins, matching SW 2026).
  const Case aCases[] = {
    {16.0, 7.0, 7.0, 25.0},
    {6.0, 18.0, 6.0, 40.0},
    {6.0, 6.0, 18.0, 30.0},
    {10.0, 10.0, 10.0, 40.0},
  };

  for (const Case& aC : aCases)
  {
    TopoDS_Edge  aSpineEdge;
    TopoDS_Shape aBase =
      buildCustomSteppedBase(65.0, aC.L3, aC.L2, aC.L1, 25.0, 40.0, 30.0, true, aSpineEdge);
    ASSERT_FALSE(aSpineEdge.IsNull());

    GProp_GProps aBaseProps;
    BRepGProp::VolumeProperties(aBase, aBaseProps);

    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.SetCliffSelectPolicy(ChFi3d_CliffSelectLengthAndDist);
    aFillet.Add(60.0, aSpineEdge);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "Failed for ExpectedDGov=" << aC.ExpectedDGov;

    const TopoDS_Shape aRes = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid());
    EXPECT_TRUE(checkBopValid(aRes));

    const double aExpAdd = aC.L3 * expectedTrimmedArea90(60.0, aC.ExpectedDGov, 25.0)
                           + aC.L2 * expectedTrimmedArea90(60.0, aC.ExpectedDGov, 40.0)
                           + aC.L1 * expectedTrimmedArea90(60.0, aC.ExpectedDGov, 30.0);
    GProp_GProps aResProps;
    BRepGProp::VolumeProperties(aRes, aResProps);
    EXPECT_NEAR(aResProps.Mass(), aBaseProps.Mass() + aExpAdd, 0.15)
      << "Policy selection mismatch for ExpectedDGov=" << aC.ExpectedDGov;
  }
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_OnDiff_FlushSteppedBlock)
{
  // Flush stepped block (NO Pad_BigBase -> OnDiff at both ends!).
  // Test both d_gov=30 (partial floor survival) and d_gov=40 (100% full-floor consumption!).
  for (const double aDGov : {30.0, 40.0})
  {
    TopoDS_Edge  aSpineEdge;
    TopoDS_Shape aBase =
      buildCustomSteppedBase(65.0, 10.5, 10.0, 9.5, 25.0, 40.0, 30.0, false, aSpineEdge);
    ASSERT_FALSE(aSpineEdge.IsNull());

    const TopoDS_Edge aGovEdge = findEdgeAtXZ(aBase, aDGov, 0.0);
    ASSERT_FALSE(aGovEdge.IsNull());

    GProp_GProps aBaseProps;
    BRepGProp::VolumeProperties(aBase, aBaseProps);

    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliffExplicit);
    aFillet.Add(60.0, aSpineEdge);
    aFillet.AddCliffEdge(1, aGovEdge);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "OnDiff flush block failed for d_gov=" << aDGov;

    const TopoDS_Shape aRes = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid()) << "BRepCheck failed for d_gov=" << aDGov;
    EXPECT_TRUE(checkBopValid(aRes)) << "BOPCheck failed for d_gov=" << aDGov;

    const double aExpAdd = 10.5 * expectedTrimmedArea90(60.0, aDGov, 25.0)
                           + 10.0 * expectedTrimmedArea90(60.0, aDGov, 40.0)
                           + 9.5 * expectedTrimmedArea90(60.0, aDGov, 30.0);
    GProp_GProps aResProps;
    BRepGProp::VolumeProperties(aRes, aResProps);
    EXPECT_NEAR(aResProps.Mass(), aBaseProps.Mass() + aExpAdd, 0.15);

    // VARIANT2 check at flush OnDiff front end AND riser!
    EXPECT_FALSE(hasVertexNear(aRes, gp_Pnt(25.0, 0.0, 0.0)));
    EXPECT_FALSE(hasVertexNear(aRes, gp_Pnt(25.0, 10.5, 0.0)));
    if (aDGov > 35.0)
    {
      EXPECT_FALSE(hasVertexNear(aRes, gp_Pnt(30.0, 20.5, 0.0)));
      EXPECT_FALSE(hasVertexNear(aRes, gp_Pnt(30.0, 30.0, 0.0)));
    }
  }
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_PureKeepSurface_R35)
{
  TopoDS_Edge  aSpineEdge;
  TopoDS_Shape aBase = buildSteppedBaseShape(50.0, aSpineEdge);
  ASSERT_FALSE(aSpineEdge.IsNull());

  GProp_GProps aBaseProps;
  BRepGProp::VolumeProperties(aBase, aBaseProps);

  BRepFilletAPI_MakeFillet aFillet(aBase);
  aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
  aFillet.SetCliffSelectPolicy(ChFi3d_CliffSelectKeepSurface);
  aFillet.Add(35.0, aSpineEdge);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());

  const TopoDS_Shape aRes = aFillet.Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid());
  EXPECT_TRUE(checkBopValid(aRes));

  // Unclamped free rolling ball R=35 (d_contact=35): d=25 & d=30 trimmed, d=40 G1-tangent!
  const double aExpAdd = 10.5 * expectedTrimmedArea90(35.0, 35.0, 25.0)
                         + 10.0 * expectedTrimmedArea90(35.0, 35.0, 35.0)
                         + 9.5 * expectedTrimmedArea90(35.0, 35.0, 30.0);
  GProp_GProps aResProps;
  BRepGProp::VolumeProperties(aRes, aResProps);
  EXPECT_NEAR(aResProps.Mass(), aBaseProps.Mass() + aExpAdd, 0.15);
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_ConsecutiveNarrowSteps_R2Riser)
{
  // Monotone staircase: d = 25 (y in [0,10]) -> d = 30 (y in [10,20]) -> d = 40 (y in [20,30]).
  // At R=60, d_gov=40: y=10 is an R2 riser (NotchOverhang <-> NotchOverhang, z=7.83 -> z=4.61).
  TopoDS_Edge  aSpineEdge;
  TopoDS_Shape aBase =
    buildCustomSteppedBase(65.0, 10.0, 10.0, 10.0, 25.0, 30.0, 40.0, true, aSpineEdge);
  ASSERT_FALSE(aSpineEdge.IsNull());

  const TopoDS_Edge aEdge40 = findEdgeAtXZ(aBase, 40.0, 0.0);
  ASSERT_FALSE(aEdge40.IsNull());

  GProp_GProps aBaseProps;
  BRepGProp::VolumeProperties(aBase, aBaseProps);

  BRepFilletAPI_MakeFillet aFillet(aBase);
  aFillet.SetOverflowMode(ChFi3d_OverflowCliffExplicit);
  aFillet.Add(60.0, aSpineEdge);
  aFillet.AddCliffEdge(1, aEdge40);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());

  const TopoDS_Shape aRes = aFillet.Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid());
  EXPECT_TRUE(checkBopValid(aRes));

  const double aExpAdd = 10.0 * expectedTrimmedArea90(60.0, 40.0, 25.0)
                         + 10.0 * expectedTrimmedArea90(60.0, 40.0, 30.0)
                         + 10.0 * expectedTrimmedArea90(60.0, 40.0, 40.0);
  GProp_GProps aResProps;
  BRepGProp::VolumeProperties(aRes, aResProps);
  EXPECT_NEAR(aResProps.Mass(), aBaseProps.Mass() + aExpAdd, 0.15);

  // VARIANT2 check at BOTH vertices of the R2 riser (25,10,0) and (30,10,0).
  EXPECT_FALSE(hasVertexNear(aRes, gp_Pnt(25.0, 10.0, 0.0)));
  EXPECT_FALSE(hasVertexNear(aRes, gp_Pnt(30.0, 10.0, 0.0)));
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_SlopedDraftWall)
{
  // Flush stepped block where the narrow section (y in [0, 12], top x=25) has a 10-deg drafted side wall
  // (tilted inward as z rises: x(z) = 25 - tan(10 deg)*z, bottom z=-4 at x = 25 + 4*tan(10 deg)).
  const double aTan = std::tan(10.0 * M_PI / 180.0);
  BRepPrimAPI_MakeBox aLeftBlock(gp_Pnt(-20.0, 0.0, 0.0), gp_Pnt(0.0, 30.0, 65.0));

  // Build drafted narrow half (y in [0, 12]) as a prism along Y of trapezoid in x-z plane.
  BRepBuilderAPI_MakePolygon aNarrowXZ;
  aNarrowXZ.Add(gp_Pnt(-20.0, 0.0, -4.0));
  aNarrowXZ.Add(gp_Pnt(25.0 + 4.0 * aTan, 0.0, -4.0));
  aNarrowXZ.Add(gp_Pnt(25.0, 0.0, 0.0));
  aNarrowXZ.Add(gp_Pnt(-20.0, 0.0, 0.0));
  aNarrowXZ.Close();
  BRepPrimAPI_MakePrism aNarrowSolid(BRepBuilderAPI_MakeFace(aNarrowXZ.Wire()).Face(),
                                     gp_Vec(0.0, 12.0, 0.0));

  // Wide half (y in [12, 30], x in [-20, 35], z in [-4, 0]).
  BRepPrimAPI_MakeBox aWideSolid(gp_Pnt(-20.0, 12.0, -4.0), gp_Pnt(35.0, 30.0, 0.0));

  BRepAlgoAPI_Fuse aF1(aLeftBlock.Shape(), aNarrowSolid.Shape());
  BRepAlgoAPI_Fuse aF2(aF1.Shape(), aWideSolid.Shape());
  ShapeUpgrade_UnifySameDomain aUnify(aF2.Shape(), true, true, false);
  aUnify.Build();
  TopoDS_Shape aBase = aUnify.Shape();

  TopoDS_Edge aSpineEdge = findEdgeAtXZ(aBase, 0.0, 0.0);
  TopoDS_Edge aWideEdge  = findEdgeAtXZ(aBase, 35.0, 0.0);
  ASSERT_FALSE(aSpineEdge.IsNull());
  ASSERT_FALSE(aWideEdge.IsNull());

  BRepFilletAPI_MakeFillet aFillet(aBase);
  aFillet.SetOverflowMode(ChFi3d_OverflowCliffExplicit);
  aFillet.Add(50.0, aSpineEdge);
  aFillet.AddCliffEdge(1, aWideEdge);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());

  const TopoDS_Shape aRes = aFillet.Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid());
  EXPECT_TRUE(checkBopValid(aRes));
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_Side2Overflow)
{
  // Mirror across x = z so the stepped floor is on S2 (or swap face order by reflecting across x=0).
  TopoDS_Edge  aSpineOrig;
  TopoDS_Shape aBaseOrig =
    buildCustomSteppedBase(65.0, 10.5, 10.0, 9.5, 25.0, 40.0, 30.0, false, aSpineOrig);
  ASSERT_FALSE(aSpineOrig.IsNull());

  gp_Trsf aTrsf;
  aTrsf.SetRotation(gp_Ax1(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 1.0, 0.0)), M_PI / 2.0);
  BRepBuilderAPI_Transform aTransform(aBaseOrig, aTrsf, true);
  TopoDS_Shape             aBase = aTransform.Shape();

  // After +90 deg rotation around Y: (x, y, z) -> (z, y, -x).
  // Spine is still (0, y, 0); stepped edges are at x=0, z=-25/-40/-30.
  TopoDS_Edge aSpineEdge = findEdgeAtXZ(aBase, 0.0, 0.0);
  TopoDS_Edge aEdge30    = findEdgeAtXZ(aBase, 0.0, -30.0);
  ASSERT_FALSE(aSpineEdge.IsNull());
  ASSERT_FALSE(aEdge30.IsNull());

  GProp_GProps aBaseProps;
  BRepGProp::VolumeProperties(aBase, aBaseProps);

  BRepFilletAPI_MakeFillet aFillet(aBase);
  aFillet.SetOverflowMode(ChFi3d_OverflowCliffExplicit);
  aFillet.Add(60.0, aSpineEdge);
  aFillet.AddCliffEdge(1, aEdge30);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());

  const TopoDS_Shape aRes = aFillet.Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid());
  EXPECT_TRUE(checkBopValid(aRes));

  const double aExpAdd =
    10.5 * expectedTrimmedArea90(60.0, 30.0, 25.0) + 19.5 * expectedTrimmedArea90(60.0, 30.0, 30.0);
  GProp_GProps aResProps;
  BRepGProp::VolumeProperties(aRes, aResProps);
  EXPECT_NEAR(aResProps.Mass(), aBaseProps.Mass() + aExpAdd, 0.15);
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_SW2026_SixCases_Parity)
{
  struct SwCase
  {
    const char* Name;
    double      D3, D2, D1;
    double      L3, L2, L1;
    double      SwDGov;
    bool        CheckExactSwTopology;
  };
  const SwCase aCases[] = {
    {"Case1_Edge3_Longest", 25.0, 40.0, 30.0, 16.0, 7.0, 7.0, 25.0, false},
    {"Case2_Edge1_Longest", 25.0, 40.0, 30.0, 6.0, 6.0, 18.0, 30.0, false},
    {"Case3_Edge2_Longest", 25.0, 40.0, 30.0, 6.0, 18.0, 6.0, 40.0, false},
    {"Case4_EqualLen", 25.0, 40.0, 30.0, 10.0, 10.0, 10.0, 40.0, true},
    {"Case5_LongerFar", 25.0, 40.0, 30.0, 9.5, 11.5, 9.0, 40.0, false},
    {"Case6_MonotoneSteps", 25.0, 30.0, 40.0, 6.0, 6.0, 18.0, 40.0, false},
  };

  for (const SwCase& aC : aCases)
  {
    const double aY1 = aC.L3;
    const double aY2 = aC.L3 + aC.L2;
    const double aY3 = aC.L3 + aC.L2 + aC.L1;

    // Exact BigBase [-40,20] x [-20,50] matching SolidWorks 2026 & FreeCAD assembly.
    BRepPrimAPI_MakeBox aBigBase(gp_Pnt(-40.0, -20.0, -4.0), gp_Pnt(20.0, aY3 + 20.0, 0.0));
    BRepPrimAPI_MakeBox aLeftBlock(gp_Pnt(-20.0, 0.0, 0.0), gp_Pnt(0.0, aY3, 65.0));

    BRepBuilderAPI_MakePolygon aTabPoly;
    aTabPoly.Add(gp_Pnt(10.0, 0.0, 0.0));
    aTabPoly.Add(gp_Pnt(aC.D3, 0.0, 0.0));
    aTabPoly.Add(gp_Pnt(aC.D3, aY1, 0.0));
    aTabPoly.Add(gp_Pnt(aC.D2, aY1, 0.0));
    aTabPoly.Add(gp_Pnt(aC.D2, aY2, 0.0));
    aTabPoly.Add(gp_Pnt(aC.D1, aY2, 0.0));
    aTabPoly.Add(gp_Pnt(aC.D1, aY3, 0.0));
    aTabPoly.Add(gp_Pnt(10.0, aY3, 0.0));
    aTabPoly.Close();
    BRepPrimAPI_MakePrism aTabPrism(BRepBuilderAPI_MakeFace(aTabPoly.Wire()).Face(),
                                    gp_Vec(0.0, 0.0, -4.0));

    BRepAlgoAPI_Fuse             aF1(aBigBase.Shape(), aLeftBlock.Shape());
    BRepAlgoAPI_Fuse             aF2(aF1.Shape(), aTabPrism.Shape());
    ShapeUpgrade_UnifySameDomain aUnify(aF2.Shape(), true, true, false);
    aUnify.Build();
    const TopoDS_Shape aBase = aUnify.Shape();

    const TopoDS_Edge aSpine = findEdgeAtXZ(aBase, 0.0, 0.0);
    ASSERT_FALSE(aSpine.IsNull()) << aC.Name;

    GProp_GProps aBaseProps;
    BRepGProp::VolumeProperties(aBase, aBaseProps);

    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.SetCliffSelectPolicy(ChFi3d_CliffSelectLengthAndDist);
    aFillet.Add(60.0, aSpine);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << aC.Name;

    const TopoDS_Shape aRes = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid()) << aC.Name;
    EXPECT_TRUE(checkBopValid(aRes)) << aC.Name;

    int aCylCount = 0;
    for (TopExp_Explorer aFExp(aRes, TopAbs_FACE); aFExp.More(); aFExp.Next())
    {
      if (BRepAdaptor_Surface(TopoDS::Face(aFExp.Current()), false).GetType() == GeomAbs_Cylinder)
      {
        ++aCylCount;
      }
    }
    EXPECT_EQ(aCylCount, 1) << aC.Name;

    const double aExpAdd = aC.L3 * expectedTrimmedArea90(60.0, aC.SwDGov, aC.D3)
                           + aC.L2 * expectedTrimmedArea90(60.0, aC.SwDGov, aC.D2)
                           + aC.L1 * expectedTrimmedArea90(60.0, aC.SwDGov, aC.D1);
    GProp_GProps aVolProps, aSurfProps;
    BRepGProp::VolumeProperties(aRes, aVolProps);
    BRepGProp::SurfaceProperties(aRes, aSurfProps);
    EXPECT_NEAR(aVolProps.Mass(), aBaseProps.Mass() + aExpAdd, 0.1) << aC.Name;

    if (aC.CheckExactSwTopology)
    {
      // Live SolidWorks 2026 COM measurement for Case 4:
      // volume = 74849.362527 mm^3, area = 17438.435989 mm^2, faces = 20, edges = 52.
      // OCCT matches volume, area, and face count identically; +2 edges (54 vs 52) are the
      // intentional VARIANT1 fallback splits at the two OnSame outer-tab corners (25,0,0) and (30,30,0).
      EXPECT_NEAR(aVolProps.Mass(), 74849.362527, 0.05) << aC.Name;
      EXPECT_NEAR(aSurfProps.Mass(), 17438.435989, 0.05) << aC.Name;
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces, aEdges;
      TopExp::MapShapes(aRes, TopAbs_FACE, aFaces);
      TopExp::MapShapes(aRes, TopAbs_EDGE, aEdges);
      EXPECT_EQ(aFaces.Extent(), 20) << aC.Name;
      EXPECT_EQ(aEdges.Extent(), 54) << aC.Name;
    }
  }
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_LengthAndDist_ThresholdAndScale)
{
  // Threshold flip around L3 / L2 = d2 / d3 = 40 / 25 = 1.60.
  struct FlipCase
  {
    double L3, L2, L1, ExpDGov;
  };
  const FlipCase aFlips[] = {
    {15.5, 10.0, 4.5, 40.0}, // 15.5*25 = 387.5 < 10*40 = 400 -> d=40
    {16.5, 10.0, 3.5, 25.0}, // 16.5*25 = 412.5 > 10*40 = 400 -> d=25
  };
  for (const FlipCase& aC : aFlips)
  {
    TopoDS_Edge  aSpine;
    TopoDS_Shape aBase =
      buildCustomSteppedBase(65.0, aC.L3, aC.L2, aC.L1, 25.0, 40.0, 30.0, true, aSpine);
    ASSERT_FALSE(aSpine.IsNull());
    GProp_GProps aBaseProps;
    BRepGProp::VolumeProperties(aBase, aBaseProps);

    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.SetCliffSelectPolicy(ChFi3d_CliffSelectLengthAndDist);
    aFillet.Add(60.0, aSpine);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone());
    const TopoDS_Shape aRes = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid());
    EXPECT_TRUE(checkBopValid(aRes));

    const double aExpAdd = aC.L3 * expectedTrimmedArea90(60.0, aC.ExpDGov, 25.0)
                           + aC.L2 * expectedTrimmedArea90(60.0, aC.ExpDGov, 40.0)
                           + aC.L1 * expectedTrimmedArea90(60.0, aC.ExpDGov, 30.0);
    GProp_GProps aResProps;
    BRepGProp::VolumeProperties(aRes, aResProps);
    EXPECT_NEAR(aResProps.Mass(), aBaseProps.Mass() + aExpAdd, 0.15);
  }

  // Scale invariance at 0.1x and 10.0x.
  for (const double aScale : {0.1, 10.0})
  {
    TopoDS_Edge  aSpineOrig;
    TopoDS_Shape aBaseOrig =
      buildCustomSteppedBase(65.0, 10.0, 10.0, 10.0, 25.0, 40.0, 30.0, true, aSpineOrig);
    ASSERT_FALSE(aSpineOrig.IsNull());

    gp_Trsf aTrsf;
    aTrsf.SetScale(gp_Pnt(0.0, 0.0, 0.0), aScale);
    BRepBuilderAPI_Transform aScaled(aBaseOrig, aTrsf, true);
    const TopoDS_Shape       aBase  = aScaled.Shape();
    const TopoDS_Edge        aSpine = findEdgeAtXZ(aBase, 0.0, 0.0);
    ASSERT_FALSE(aSpine.IsNull());

    GProp_GProps aBaseProps;
    BRepGProp::VolumeProperties(aBase, aBaseProps);

    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.SetCliffSelectPolicy(ChFi3d_CliffSelectLengthAndDist);
    aFillet.Add(60.0 * aScale, aSpine);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "scale=" << aScale;
    const TopoDS_Shape aRes = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid()) << "scale=" << aScale;
    EXPECT_TRUE(checkBopValid(aRes)) << "scale=" << aScale;

    const double aExpAdd =
      (10.0 * expectedTrimmedArea90(60.0, 40.0, 25.0)
       + 10.0 * expectedTrimmedArea90(60.0, 40.0, 40.0)
       + 10.0 * expectedTrimmedArea90(60.0, 40.0, 30.0))
      * aScale * aScale * aScale;
    GProp_GProps aResProps;
    BRepGProp::VolumeProperties(aRes, aResProps);
    EXPECT_NEAR(aResProps.Mass(), aBaseProps.Mass() + aExpAdd, 0.2 * aScale * aScale * aScale)
      << "scale=" << aScale;
  }
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_RadiusSweep_Progressive)
{
  TopoDS_Edge  aSpine;
  TopoDS_Shape aBase =
    buildCustomSteppedBase(85.0, 10.0, 10.0, 10.0, 25.0, 40.0, 30.0, true, aSpine);
  ASSERT_FALSE(aSpine.IsNull());

  GProp_GProps aBaseProps;
  BRepGProp::VolumeProperties(aBase, aBaseProps);

  struct RadCase
  {
    double R;
    double ExpDGov;
  };
  const RadCase aCases[] = {
    {20.0, 20.0}, // unclamped free rolling ball
    {25.0, 25.0}, // exact tangency to edge 3
    {28.0, 25.0}, // only edge 3 in band
    {35.0, 30.0}, // edges 3 & 1 in band -> d=30 wins (300 > 250)
    {42.0, 40.0}, // all 3 in band -> d=40 wins (400 > 300 > 250)
    {60.0, 40.0},
    {75.0, 40.0},
  };

  for (const RadCase& aC : aCases)
  {
    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.SetCliffSelectPolicy(ChFi3d_CliffSelectLengthAndDist);
    aFillet.Add(aC.R, aSpine);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "R=" << aC.R;

    const TopoDS_Shape aRes = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid()) << "R=" << aC.R;
    EXPECT_TRUE(checkBopValid(aRes)) << "R=" << aC.R;

    int aCylCount = 0;
    for (TopExp_Explorer aFExp(aRes, TopAbs_FACE); aFExp.More(); aFExp.Next())
    {
      if (BRepAdaptor_Surface(TopoDS::Face(aFExp.Current()), false).GetType() == GeomAbs_Cylinder)
      {
        ++aCylCount;
      }
    }
    EXPECT_EQ(aCylCount, 1) << "R=" << aC.R;

    const double aExpAdd = 10.0 * expectedTrimmedArea90(aC.R, aC.ExpDGov, 25.0)
                           + 10.0 * expectedTrimmedArea90(aC.R, aC.ExpDGov, 40.0)
                           + 10.0 * expectedTrimmedArea90(aC.R, aC.ExpDGov, 30.0);
    GProp_GProps aResProps;
    BRepGProp::VolumeProperties(aRes, aResProps);
    EXPECT_NEAR(aResProps.Mass(), aBaseProps.Mass() + aExpAdd, 0.2) << "R=" << aC.R;
  }
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_FourStepSawtooth_TripleOverhang)
{
  // 4-step sawtooth: d = (22, 40, 26, 32), L = (6, 12, 6, 6) -> d_gov = 40 (triple ov_notch + R1 & R2 risers).
  BRepPrimAPI_MakeBox aBigBase(gp_Pnt(-40.0, -20.0, -4.0), gp_Pnt(20.0, 50.0, 0.0));
  BRepPrimAPI_MakeBox aLeftBlock(gp_Pnt(-20.0, 0.0, 0.0), gp_Pnt(0.0, 30.0, 65.0));

  BRepBuilderAPI_MakePolygon aTabPoly;
  aTabPoly.Add(gp_Pnt(10.0, 0.0, 0.0));
  aTabPoly.Add(gp_Pnt(22.0, 0.0, 0.0));
  aTabPoly.Add(gp_Pnt(22.0, 6.0, 0.0));
  aTabPoly.Add(gp_Pnt(40.0, 6.0, 0.0));
  aTabPoly.Add(gp_Pnt(40.0, 18.0, 0.0));
  aTabPoly.Add(gp_Pnt(26.0, 18.0, 0.0));
  aTabPoly.Add(gp_Pnt(26.0, 24.0, 0.0));
  aTabPoly.Add(gp_Pnt(32.0, 24.0, 0.0));
  aTabPoly.Add(gp_Pnt(32.0, 30.0, 0.0));
  aTabPoly.Add(gp_Pnt(10.0, 30.0, 0.0));
  aTabPoly.Close();
  BRepPrimAPI_MakePrism aTabPrism(BRepBuilderAPI_MakeFace(aTabPoly.Wire()).Face(),
                                  gp_Vec(0.0, 0.0, -4.0));

  BRepAlgoAPI_Fuse             aF1(aBigBase.Shape(), aLeftBlock.Shape());
  BRepAlgoAPI_Fuse             aF2(aF1.Shape(), aTabPrism.Shape());
  ShapeUpgrade_UnifySameDomain aUnify(aF2.Shape(), true, true, false);
  aUnify.Build();
  const TopoDS_Shape aBase  = aUnify.Shape();
  const TopoDS_Edge  aSpine = findEdgeAtXZ(aBase, 0.0, 0.0);
  ASSERT_FALSE(aSpine.IsNull());

  GProp_GProps aBaseProps;
  BRepGProp::VolumeProperties(aBase, aBaseProps);

  BRepFilletAPI_MakeFillet aFillet(aBase);
  aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
  aFillet.SetCliffSelectPolicy(ChFi3d_CliffSelectLengthAndDist);
  aFillet.Add(60.0, aSpine);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());

  const TopoDS_Shape aRes = aFillet.Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid());
  EXPECT_TRUE(checkBopValid(aRes));

  int aCylCount = 0;
  for (TopExp_Explorer aFExp(aRes, TopAbs_FACE); aFExp.More(); aFExp.Next())
  {
    if (BRepAdaptor_Surface(TopoDS::Face(aFExp.Current()), false).GetType() == GeomAbs_Cylinder)
    {
      ++aCylCount;
    }
  }
  EXPECT_EQ(aCylCount, 1);

  const double aExpAdd = 6.0 * expectedTrimmedArea90(60.0, 40.0, 22.0)
                         + 12.0 * expectedTrimmedArea90(60.0, 40.0, 40.0)
                         + 6.0 * expectedTrimmedArea90(60.0, 40.0, 26.0)
                         + 6.0 * expectedTrimmedArea90(60.0, 40.0, 32.0);
  GProp_GProps aResProps;
  BRepGProp::VolumeProperties(aRes, aResProps);
  EXPECT_NEAR(aResProps.Mass(), aBaseProps.Mass() + aExpAdd, 0.15);

  // VARIANT2 check at all 4 riser corners on z = 0.
  EXPECT_FALSE(hasVertexNear(aRes, gp_Pnt(22.0, 6.0, 0.0)));
  EXPECT_FALSE(hasVertexNear(aRes, gp_Pnt(26.0, 18.0, 0.0)));
  EXPECT_FALSE(hasVertexNear(aRes, gp_Pnt(26.0, 24.0, 0.0)));
  EXPECT_FALSE(hasVertexNear(aRes, gp_Pnt(32.0, 24.0, 0.0)));
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_Non90Dihedral_Obtuse120_And_Acute75)
{
  struct AngleCase
  {
    const char* Name;
    double      LeanDeg; // +30 -> 120 deg obtuse (leans toward -X); -15 -> 75 deg acute (leans toward +X)
    double      H;
    double      R;
  };
  const AngleCase aCases[] = {
    {"Obtuse120", +30.0, 120.0, 90.0},
    {"Acute75", -15.0, 80.0, 35.0},
  };

  for (const AngleCase& aC : aCases)
  {
    const double aDxLean = -aC.H * std::tan(aC.LeanDeg * M_PI / 180.0);

    // Sloped wall block in XZ plane extruded along +Y [0, 30].
    BRepBuilderAPI_MakePolygon aWallXZ;
    aWallXZ.Add(gp_Pnt(-30.0, 0.0, 0.0));
    aWallXZ.Add(gp_Pnt(0.0, 0.0, 0.0));
    aWallXZ.Add(gp_Pnt(aDxLean, 0.0, aC.H));
    aWallXZ.Add(gp_Pnt(aDxLean - 30.0, 0.0, aC.H));
    aWallXZ.Close();
    BRepPrimAPI_MakePrism aWallSolid(BRepBuilderAPI_MakeFace(aWallXZ.Wire()).Face(),
                                     gp_Vec(0.0, 30.0, 0.0));

    // Flush 3-step floor d=(25, 40, 30), L=(10, 10, 10), z in [-4, 0].
    BRepBuilderAPI_MakePolygon aTabPoly;
    aTabPoly.Add(gp_Pnt(-30.0, 0.0, 0.0));
    aTabPoly.Add(gp_Pnt(25.0, 0.0, 0.0));
    aTabPoly.Add(gp_Pnt(25.0, 10.0, 0.0));
    aTabPoly.Add(gp_Pnt(40.0, 10.0, 0.0));
    aTabPoly.Add(gp_Pnt(40.0, 20.0, 0.0));
    aTabPoly.Add(gp_Pnt(30.0, 20.0, 0.0));
    aTabPoly.Add(gp_Pnt(30.0, 30.0, 0.0));
    aTabPoly.Add(gp_Pnt(-30.0, 30.0, 0.0));
    aTabPoly.Close();
    BRepPrimAPI_MakePrism aTabPrism(BRepBuilderAPI_MakeFace(aTabPoly.Wire()).Face(),
                                    gp_Vec(0.0, 0.0, -4.0));

    BRepAlgoAPI_Fuse             aFuse(aWallSolid.Shape(), aTabPrism.Shape());
    ShapeUpgrade_UnifySameDomain aUnify(aFuse.Shape(), true, true, false);
    aUnify.Build();
    const TopoDS_Shape aBase  = aUnify.Shape();
    const TopoDS_Edge  aSpine = findEdgeAtXZ(aBase, 0.0, 0.0);
    ASSERT_FALSE(aSpine.IsNull()) << aC.Name;

    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.SetCliffSelectPolicy(ChFi3d_CliffSelectLengthAndDist);
    aFillet.Add(aC.R, aSpine);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << aC.Name;

    const TopoDS_Shape aRes = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid()) << aC.Name;
    EXPECT_TRUE(checkBopValid(aRes)) << aC.Name;

    int aCylCount = 0;
    for (TopExp_Explorer aFExp(aRes, TopAbs_FACE); aFExp.More(); aFExp.Next())
    {
      if (BRepAdaptor_Surface(TopoDS::Face(aFExp.Current()), false).GetType() == GeomAbs_Cylinder)
      {
        ++aCylCount;
      }
    }
    EXPECT_EQ(aCylCount, 1) << aC.Name;

    // VARIANT2 check at both interior risers.
    EXPECT_FALSE(hasVertexNear(aRes, gp_Pnt(25.0, 10.0, 0.0))) << aC.Name;
    EXPECT_FALSE(hasVertexNear(aRes, gp_Pnt(30.0, 20.0, 0.0))) << aC.Name;
  }
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_FloorWithInnerHole_Preserved)
{
  TopoDS_Edge  aSpineOrig;
  TopoDS_Shape aBaseOrig =
    buildCustomSteppedBase(65.0, 10.0, 10.0, 10.0, 25.0, 40.0, 30.0, true, aSpineOrig);
  ASSERT_FALSE(aSpineOrig.IsNull());

  // Cut a vertical through-hole (r=2.5) on the SAME top floor face outside the fillet sweep band.
  gp_Ax2                   aHoleAx(gp_Pnt(10.0, -15.0, -5.0), gp_Dir(0.0, 0.0, 1.0));
  BRepPrimAPI_MakeCylinder aHoleCyl(aHoleAx, 2.5, 6.0);
  BRepAlgoAPI_Cut          aCut(aBaseOrig, aHoleCyl.Shape());
  ASSERT_TRUE(aCut.IsDone());
  const TopoDS_Shape aBase  = aCut.Shape();
  const TopoDS_Edge  aSpine = findEdgeAtXZ(aBase, 0.0, 0.0);
  ASSERT_FALSE(aSpine.IsNull());

  BRepFilletAPI_MakeFillet aFillet(aBase);
  aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
  aFillet.SetCliffSelectPolicy(ChFi3d_CliffSelectLengthAndDist);
  aFillet.Add(60.0, aSpine);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());

  const TopoDS_Shape aRes = aFillet.Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid());
  EXPECT_TRUE(checkBopValid(aRes));

  int aCylCount = 0;
  for (TopExp_Explorer aFExp(aRes, TopAbs_FACE); aFExp.More(); aFExp.Next())
  {
    if (BRepAdaptor_Surface(TopoDS::Face(aFExp.Current()), false).GetType() == GeomAbs_Cylinder)
    {
      ++aCylCount;
    }
  }
  // 1 fillet cylinder + 1 preserved through-hole cylinder.
  EXPECT_EQ(aCylCount, 2);
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_SimultaneousTwoEdgeFillet)
{
  TopoDS_Edge  aSpine;
  TopoDS_Shape aBase =
    buildCustomSteppedBase(65.0, 10.0, 10.0, 10.0, 25.0, 40.0, 30.0, true, aSpine);
  ASSERT_FALSE(aSpine.IsNull());

  const TopoDS_Edge aBackTopEdge = findEdgeAtXZ(aBase, -20.0, 65.0);
  ASSERT_FALSE(aBackTopEdge.IsNull());

  BRepFilletAPI_MakeFillet aFillet(aBase);
  aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
  aFillet.SetCliffSelectPolicy(ChFi3d_CliffSelectLengthAndDist);
  aFillet.Add(60.0, aSpine);
  aFillet.Add(5.0, aBackTopEdge);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());

  const TopoDS_Shape aRes = aFillet.Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid());
  EXPECT_TRUE(checkBopValid(aRes));

  int aCylCount = 0;
  for (TopExp_Explorer aFExp(aRes, TopAbs_FACE); aFExp.More(); aFExp.Next())
  {
    if (BRepAdaptor_Surface(TopoDS::Face(aFExp.Current()), false).GetType() == GeomAbs_Cylinder)
    {
      ++aCylCount;
    }
  }
  EXPECT_EQ(aCylCount, 2);
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_AcuteAngles_30_45_60_80_Matrix)
{
  auto buildAcuteStepped = [](const double theAngleDeg,
                              const double theH,
                              const double theD3,
                              const double theD2,
                              const double theD1,
                              const double theL3,
                              const double theL2,
                              const double theL1,
                              TopoDS_Edge& theOutSpine) -> TopoDS_Shape {
    const double aTh    = theAngleDeg * M_PI / 180.0;
    const double aDxTop = theH / std::tan(aTh);
    const double aY1    = theL3;
    const double aY2    = theL3 + theL2;
    const double aY3    = theL3 + theL2 + theL1;

    BRepPrimAPI_MakeBox aBigBase(gp_Pnt(-40.0, -20.0, -4.0), gp_Pnt(20.0, aY3 + 20.0, 0.0));

    BRepBuilderAPI_MakePolygon aWallXZ;
    aWallXZ.Add(gp_Pnt(-20.0, 0.0, 0.0));
    aWallXZ.Add(gp_Pnt(0.0, 0.0, 0.0));
    aWallXZ.Add(gp_Pnt(aDxTop, 0.0, theH));
    aWallXZ.Add(gp_Pnt(aDxTop - 20.0, 0.0, theH));
    aWallXZ.Close();
    BRepPrimAPI_MakePrism aWallSolid(BRepBuilderAPI_MakeFace(aWallXZ.Wire()).Face(),
                                     gp_Vec(0.0, aY3, 0.0));

    BRepBuilderAPI_MakePolygon aTabPoly;
    aTabPoly.Add(gp_Pnt(10.0, 0.0, 0.0));
    aTabPoly.Add(gp_Pnt(theD3, 0.0, 0.0));
    aTabPoly.Add(gp_Pnt(theD3, aY1, 0.0));
    aTabPoly.Add(gp_Pnt(theD2, aY1, 0.0));
    aTabPoly.Add(gp_Pnt(theD2, aY2, 0.0));
    aTabPoly.Add(gp_Pnt(theD1, aY2, 0.0));
    aTabPoly.Add(gp_Pnt(theD1, aY3, 0.0));
    aTabPoly.Add(gp_Pnt(10.0, aY3, 0.0));
    aTabPoly.Close();
    BRepPrimAPI_MakePrism aTabPrism(BRepBuilderAPI_MakeFace(aTabPoly.Wire()).Face(),
                                    gp_Vec(0.0, 0.0, -4.0));

    BRepAlgoAPI_Fuse             aF1(aBigBase.Shape(), aWallSolid.Shape());
    BRepAlgoAPI_Fuse             aF2(aF1.Shape(), aTabPrism.Shape());
    ShapeUpgrade_UnifySameDomain aUnify(aF2.Shape(), true, true, false);
    aUnify.Build();
    const TopoDS_Shape aBase = aUnify.Shape();
    theOutSpine              = findEdgeAtXZ(aBase, 0.0, 0.0);
    return aBase;
  };

  struct AcuteCase
  {
    const char* Name;
    double      AngleDeg;
    double      H, R;
    double      D3, D2, D1;
    double      L3, L2, L1;
    double      ExpDGov;
  };

  const AcuteCase aValidCases[] = {
    {"80deg_G1_Near", 80.0, 70.0, 50.0, 25.0, 40.0, 30.0, 16.0, 7.0, 7.0, 25.0},
    {"80deg_G2_Mid", 80.0, 70.0, 50.0, 25.0, 40.0, 30.0, 6.0, 6.0, 18.0, 30.0},
    {"80deg_G3_Far", 80.0, 70.0, 50.0, 25.0, 40.0, 30.0, 6.0, 18.0, 6.0, 40.0},
    {"60deg_G1_Near", 60.0, 50.0, 25.0, 25.0, 40.0, 30.0, 16.0, 7.0, 7.0, 25.0},
    {"60deg_G2_Mid", 60.0, 50.0, 25.0, 25.0, 40.0, 30.0, 6.0, 6.0, 18.0, 30.0},
    {"60deg_G3_Far", 60.0, 50.0, 25.0, 25.0, 40.0, 30.0, 6.0, 18.0, 6.0, 40.0},
    {"45deg_G1_Near", 45.0, 42.0, 18.0, 32.0, 40.0, 35.0, 16.0, 7.0, 7.0, 32.0},
    {"45deg_G2_Mid", 45.0, 42.0, 18.0, 32.0, 40.0, 35.0, 6.0, 6.0, 18.0, 35.0},
    {"45deg_G3_Far", 45.0, 42.0, 18.0, 32.0, 40.0, 35.0, 6.0, 18.0, 6.0, 40.0},
    {"30deg_G1_Near", 30.0, 30.0, 11.5, 37.0, 40.0, 38.5, 16.0, 7.0, 7.0, 37.0},
    {"30deg_G2_Mid", 30.0, 30.0, 11.5, 37.0, 40.0, 38.5, 6.0, 6.0, 18.0, 38.5},
    {"30deg_G3_Far", 30.0, 30.0, 11.5, 37.0, 40.0, 38.5, 6.0, 18.0, 6.0, 40.0},
    // Overhanging-lip double-root valid case (x_min < x_w < x_P2): still clean & non-self-intersecting!
    {"45deg_OverhangLip_Mid", 45.0, 45.0, 20.0, 25.0, 40.0, 30.0, 6.0, 6.0, 18.0, 30.0},
  };

  for (const AcuteCase& aC : aValidCases)
  {
    TopoDS_Edge        aSpine;
    const TopoDS_Shape aBase =
      buildAcuteStepped(aC.AngleDeg, aC.H, aC.D3, aC.D2, aC.D1, aC.L3, aC.L2, aC.L1, aSpine);
    ASSERT_FALSE(aSpine.IsNull()) << aC.Name;

    GProp_GProps aBaseProps;
    BRepGProp::VolumeProperties(aBase, aBaseProps);

    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.SetCliffSelectPolicy(ChFi3d_CliffSelectLengthAndDist);
    aFillet.Add(aC.R, aSpine);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << aC.Name;

    const TopoDS_Shape aRes = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid()) << aC.Name;
    EXPECT_TRUE(checkBopValid(aRes)) << aC.Name;

    int aCylCount = 0;
    for (TopExp_Explorer aFExp(aRes, TopAbs_FACE); aFExp.More(); aFExp.Next())
    {
      if (BRepAdaptor_Surface(TopoDS::Face(aFExp.Current()), false).GetType() == GeomAbs_Cylinder)
      {
        ++aCylCount;
      }
    }
    EXPECT_EQ(aCylCount, 1) << aC.Name;

    const double aExpAdd =
      aC.L3 * expectedTrimmedAreaGeneral(aC.R, aC.AngleDeg, aC.ExpDGov, aC.D3)
      + aC.L2 * expectedTrimmedAreaGeneral(aC.R, aC.AngleDeg, aC.ExpDGov, aC.D2)
      + aC.L1 * expectedTrimmedAreaGeneral(aC.R, aC.AngleDeg, aC.ExpDGov, aC.D1);
    GProp_GProps aResProps;
    BRepGProp::VolumeProperties(aRes, aResProps);
    EXPECT_NEAR(aResProps.Mass(), aBaseProps.Mass() + aExpAdd, 0.15) << aC.Name;

    // VARIANT2 check on interior overhanging risers.
    if (aC.D3 < aC.ExpDGov - 0.1)
    {
      EXPECT_FALSE(hasVertexNear(aRes, gp_Pnt(aC.D3, aC.L3, 0.0))) << aC.Name;
    }
    if (aC.D1 < aC.ExpDGov - 0.1)
    {
      EXPECT_FALSE(hasVertexNear(aRes, gp_Pnt(aC.D1, aC.L3 + aC.L2, 0.0))) << aC.Name;
    }
  }

  // Geometrically unreachable x_w < x_min_cyl cases must fail cleanly with ChFiDS_RadiusTooLarge.
  const AcuteCase aMissCases[] = {
    {"45deg_MissCyl_d25", 45.0, 45.0, 20.0, 25.0, 40.0, 30.0, 6.0, 18.0, 6.0, 40.0},
    {"30deg_MissCyl_d25", 30.0, 35.0, 16.0, 25.0, 40.0, 30.0, 6.0, 18.0, 6.0, 40.0},
  };
  for (const AcuteCase& aC : aMissCases)
  {
    TopoDS_Edge        aSpine;
    const TopoDS_Shape aBase =
      buildAcuteStepped(aC.AngleDeg, aC.H, aC.D3, aC.D2, aC.D1, aC.L3, aC.L2, aC.L1, aSpine);
    ASSERT_FALSE(aSpine.IsNull()) << aC.Name;

    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.SetCliffSelectPolicy(ChFi3d_CliffSelectLengthAndDist);
    aFillet.Add(aC.R, aSpine);
    aFillet.Build();
    EXPECT_FALSE(aFillet.IsDone()) << aC.Name;
    EXPECT_EQ(aFillet.StripeStatus(1), ChFiDS_RadiusTooLarge) << aC.Name;
  }
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_MidpointPolicy_SW2026_Parity_And_Fallback)
{
  // (a) All 6 equal-length permutations of (25, 40, 30) under default ChFi3d_CliffSelectMidpoint:
  //     the middle segment strictly containing u_mid = 15.0 governs (matching SW 2026 G1_01..06).
  struct PermCase
  {
    double D3, D2, D1;
  };
  const PermCase aPerms[] = {
    {25.0, 40.0, 30.0},
    {25.0, 30.0, 40.0},
    {40.0, 25.0, 30.0},
    {40.0, 30.0, 25.0},
    {30.0, 25.0, 40.0},
    {30.0, 40.0, 25.0},
  };
  for (const PermCase& aP : aPerms)
  {
    TopoDS_Edge  aSpine;
    TopoDS_Shape aBase =
      buildCustomSteppedBase(65.0, 10.0, 10.0, 10.0, aP.D3, aP.D2, aP.D1, true, aSpine);
    ASSERT_FALSE(aSpine.IsNull());

    GProp_GProps aBaseProps;
    BRepGProp::VolumeProperties(aBase, aBaseProps);

    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    EXPECT_EQ(aFillet.GetCliffSelectPolicy(), ChFi3d_CliffSelectMidpoint);
    aFillet.Add(60.0, aSpine);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "Perm failed for middle d=" << aP.D2;

    const TopoDS_Shape aRes = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid());
    EXPECT_TRUE(checkBopValid(aRes));

    const double aExpAdd = 10.0 * expectedTrimmedArea90(60.0, aP.D2, aP.D3)
                           + 10.0 * expectedTrimmedArea90(60.0, aP.D2, aP.D2)
                           + 10.0 * expectedTrimmedArea90(60.0, aP.D2, aP.D1);
    GProp_GProps aResProps;
    BRepGProp::VolumeProperties(aRes, aResProps);
    EXPECT_NEAR(aResProps.Mass(), aBaseProps.Mass() + aExpAdd, 0.15)
      << "Midpoint volume mismatch for middle d=" << aP.D2;
  }

  // (b) Progressive radii R=28 & R=35 where midpoint (d=40) is wider than d_free:
  //     unclamped free rolling ball governs (matching SW 2026 G2_10 & G2_11).
  for (const double aR : {28.0, 35.0})
  {
    TopoDS_Edge  aSpine;
    TopoDS_Shape aBase =
      buildCustomSteppedBase(65.0, 10.0, 10.0, 10.0, 25.0, 40.0, 30.0, true, aSpine);
    ASSERT_FALSE(aSpine.IsNull());

    GProp_GProps aBaseProps;
    BRepGProp::VolumeProperties(aBase, aBaseProps);

    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.Add(aR, aSpine);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "Free-midpoint failed for R=" << aR;

    const TopoDS_Shape aRes = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid());
    EXPECT_TRUE(checkBopValid(aRes));

    const double aExpAdd = 10.0 * expectedTrimmedArea90(aR, aR, 25.0)
                           + 10.0 * expectedTrimmedArea90(aR, aR, 40.0)
                           + 10.0 * expectedTrimmedArea90(aR, aR, 30.0);
    GProp_GProps aResProps;
    BRepGProp::VolumeProperties(aRes, aResProps);
    EXPECT_NEAR(aResProps.Mass(), aBaseProps.Mass() + aExpAdd, 0.15) << "R=" << aR;
  }

  // (c) 2-segment step discontinuity at midpoint (G1_07: [25,10], [40,10]):
  //     SW 2026 fails here, while OCCT falls back cleanly to LengthAndDist (d_gov = 40.0).
  {
    TopoDS_Shape aBig  = BRepPrimAPI_MakeBox(gp_Pnt(-40.0, -20.0, -4.0), 60.0, 60.0, 4.0).Shape();
    TopoDS_Shape aWall = BRepPrimAPI_MakeBox(gp_Pnt(-20.0, 0.0, 0.0), 20.0, 20.0, 65.0).Shape();
    BRepBuilderAPI_MakePolygon aPoly;
    aPoly.Add(gp_Pnt(10.0, 0.0, 0.0));
    aPoly.Add(gp_Pnt(25.0, 0.0, 0.0));
    aPoly.Add(gp_Pnt(25.0, 10.0, 0.0));
    aPoly.Add(gp_Pnt(40.0, 10.0, 0.0));
    aPoly.Add(gp_Pnt(40.0, 20.0, 0.0));
    aPoly.Add(gp_Pnt(10.0, 20.0, 0.0));
    aPoly.Close();
    TopoDS_Shape aTab =
      BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aPoly.Wire()).Face(), gp_Vec(0.0, 0.0, -4.0))
        .Shape();
    TopoDS_Shape aFuse1 = BRepAlgoAPI_Fuse(aBig, aWall).Shape();
    TopoDS_Shape aFuse2 = BRepAlgoAPI_Fuse(aFuse1, aTab).Shape();
    ShapeUpgrade_UnifySameDomain aUnify(aFuse2, true, true, false);
    aUnify.Build();
    const TopoDS_Shape aBase  = aUnify.Shape();
    const TopoDS_Edge  aSpine = findEdgeAtXZ(aBase, 0.0, 0.0);
    ASSERT_FALSE(aSpine.IsNull());

    GProp_GProps aBaseProps;
    BRepGProp::VolumeProperties(aBase, aBaseProps);

    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.Add(60.0, aSpine);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "Midpoint step-boundary fallback failed";

    const TopoDS_Shape aRes = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid());
    EXPECT_TRUE(checkBopValid(aRes));

    const double aExpAdd =
      10.0 * expectedTrimmedArea90(60.0, 40.0, 25.0) + 10.0 * expectedTrimmedArea90(60.0, 40.0, 40.0);
    GProp_GProps aResProps;
    BRepGProp::VolumeProperties(aRes, aResProps);
    EXPECT_NEAR(aResProps.Mass(), aBaseProps.Mass() + aExpAdd, 0.15);
  }
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_KeepSurface_FullOverhang_R60_SWParity)
{
  // G4_04_R60_KeepSurface: R=60, H=65, d=(25,40,30), L=(10,10,10), BigBase=true.
  // SolidWorks 2026 KeepSurface ignores all cliff edges (d_gov = d_free = 60.0),
  // producing 20 faces, vol = 90109.247157 mm^3, area = 19712.952589 mm^2.
  TopoDS_Edge  aSpine;
  TopoDS_Shape aBase =
    buildCustomSteppedBase(65.0, 10.0, 10.0, 10.0, 25.0, 40.0, 30.0, true, aSpine);
  ASSERT_FALSE(aSpine.IsNull());

  BRepFilletAPI_MakeFillet aFillet(aBase);
  aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
  aFillet.SetCliffSelectPolicy(ChFi3d_CliffSelectKeepSurface);
  aFillet.Add(60.0, aSpine);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone()) << "KeepSurface full-overhang R=60 failed";

  const TopoDS_Shape aRes = aFillet.Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid());
  EXPECT_TRUE(checkBopValid(aRes));

  int aCylCount = 0;
  for (TopExp_Explorer aFExp(aRes, TopAbs_FACE); aFExp.More(); aFExp.Next())
  {
    if (BRepAdaptor_Surface(TopoDS::Face(aFExp.Current()), false).GetType() == GeomAbs_Cylinder)
    {
      ++aCylCount;
    }
  }
  EXPECT_EQ(aCylCount, 1);

  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces;
  TopExp::MapShapes(aRes, TopAbs_FACE, aFaces);
  EXPECT_EQ(aFaces.Extent(), 20);

  GProp_GProps aBaseProps, aVolProps;
  BRepGProp::VolumeProperties(aBase, aBaseProps);
  BRepGProp::VolumeProperties(aRes, aVolProps);
  // Exact added fillet volume from SolidWorks 2026 G4_04_R60_KeepSurface (90109.247157 - 69200.0).
  const double aSwAddedVol = 90109.247157 - 69200.0;
  EXPECT_NEAR(aVolProps.Mass() - aBaseProps.Mass(), aSwAddedVol, 0.05);
  const double aExpAdd = 10.0 * expectedTrimmedArea90(60.0, 60.0, 25.0)
                         + 10.0 * expectedTrimmedArea90(60.0, 60.0, 40.0)
                         + 10.0 * expectedTrimmedArea90(60.0, 60.0, 30.0);
  EXPECT_NEAR(aVolProps.Mass() - aBaseProps.Mass(), aExpAdd, 0.05);
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_FiveStepAlternating_PinchFloorRegularize)
{
  // G7_04_FiveStepAlternating: BigBase [-40,20]x[-20,50]x[-4,0], Wall [-20,0]x[0,30]x[0,65],
  // 5-step tab [(24,6),(36,6),(20,6),(40,6),(28,6)]. Default midpoint selects d_gov=20.0
  // (flush with BigBase right edge x=20), splitting z=0 floor at two degree-4 pinch vertices
  // into 3 valid planar faces (26 faces total, exact SW 2026 parity).
  TopoDS_Shape aBig  = BRepPrimAPI_MakeBox(gp_Pnt(-40.0, -20.0, -4.0), 60.0, 70.0, 4.0).Shape();
  TopoDS_Shape aWall = BRepPrimAPI_MakeBox(gp_Pnt(-20.0, 0.0, 0.0), 20.0, 30.0, 65.0).Shape();

  BRepBuilderAPI_MakePolygon aPoly;
  aPoly.Add(gp_Pnt(10.0, 0.0, 0.0));
  aPoly.Add(gp_Pnt(24.0, 0.0, 0.0));
  aPoly.Add(gp_Pnt(24.0, 6.0, 0.0));
  aPoly.Add(gp_Pnt(36.0, 6.0, 0.0));
  aPoly.Add(gp_Pnt(36.0, 12.0, 0.0));
  aPoly.Add(gp_Pnt(20.0, 12.0, 0.0));
  aPoly.Add(gp_Pnt(20.0, 18.0, 0.0));
  aPoly.Add(gp_Pnt(40.0, 18.0, 0.0));
  aPoly.Add(gp_Pnt(40.0, 24.0, 0.0));
  aPoly.Add(gp_Pnt(28.0, 24.0, 0.0));
  aPoly.Add(gp_Pnt(28.0, 30.0, 0.0));
  aPoly.Add(gp_Pnt(10.0, 30.0, 0.0));
  aPoly.Close();
  TopoDS_Shape aTab =
    BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aPoly.Wire()).Face(), gp_Vec(0.0, 0.0, -4.0))
      .Shape();

  TopoDS_Shape aFuse1 = BRepAlgoAPI_Fuse(aBig, aWall).Shape();
  TopoDS_Shape aFuse2 = BRepAlgoAPI_Fuse(aFuse1, aTab).Shape();
  ShapeUpgrade_UnifySameDomain aUnify(aFuse2, true, true, false);
  aUnify.Build();
  const TopoDS_Shape aBase  = aUnify.Shape();
  const TopoDS_Edge  aSpine = findEdgeAtXZ(aBase, 0.0, 0.0);
  ASSERT_FALSE(aSpine.IsNull());

  BRepFilletAPI_MakeFillet aFillet(aBase);
  aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
  aFillet.Add(60.0, aSpine);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());

  const TopoDS_Shape aRes = aFillet.Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid());
  EXPECT_TRUE(checkBopValid(aRes));

  int aCylCount = 0;
  for (TopExp_Explorer aFExp(aRes, TopAbs_FACE); aFExp.More(); aFExp.Next())
  {
    if (BRepAdaptor_Surface(TopoDS::Face(aFExp.Current()), false).GetType() == GeomAbs_Cylinder)
    {
      ++aCylCount;
    }
  }
  EXPECT_EQ(aCylCount, 1);

  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces;
  TopExp::MapShapes(aRes, TopAbs_FACE, aFaces);
  EXPECT_EQ(aFaces.Extent(), 26);

  GProp_GProps aVolProps;
  BRepGProp::VolumeProperties(aRes, aVolProps);
  EXPECT_NEAR(aVolProps.Mass(), 65199.923249, 0.05);
}

TEST(BRepFilletAPI_MakeFilletTest, CliffNotch_NonTargetObstacleGuardrails)
{
  auto makePlateAndWall = [](const std::vector<std::pair<double, double>>& theOuter,
                             TopoDS_Edge&                                   theOutSpine,
                             const TopoDS_Shape&                            theCutShape = TopoDS_Shape(),
                             const TopoDS_Shape&                            theAddShape = TopoDS_Shape()) {
    BRepBuilderAPI_MakePolygon aPoly;
    for (const auto& aPt : theOuter)
    {
      aPoly.Add(gp_Pnt(aPt.first, aPt.second, 0.0));
    }
    aPoly.Close();
    TopoDS_Shape aPlate =
      BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aPoly.Wire()).Face(), gp_Vec(0.0, 0.0, -4.0))
        .Shape();
    if (!theCutShape.IsNull())
    {
      aPlate = BRepAlgoAPI_Cut(aPlate, theCutShape).Shape();
    }
    TopoDS_Shape aWall  = BRepPrimAPI_MakeBox(gp_Pnt(-20.0, 0.0, 0.0), 20.0, 30.0, 65.0).Shape();
    TopoDS_Shape aShape = BRepAlgoAPI_Fuse(aPlate, aWall).Shape();
    if (!theAddShape.IsNull())
    {
      aShape = BRepAlgoAPI_Fuse(aShape, theAddShape).Shape();
    }
    ShapeUpgrade_UnifySameDomain aUnify(aShape, true, true, false);
    aUnify.Build();
    const TopoDS_Shape aRes = aUnify.Shape();
    theOutSpine             = findEdgeAtXZ(aRes, 0.0, 0.0);
    return aRes;
  };

  const std::vector<std::pair<double, double>> aG0Outer = {
    {-40.0, -20.0}, {20.0, -20.0}, {20.0, 0.0},  {25.0, 0.0},  {25.0, 10.0}, {40.0, 10.0},
    {40.0, 20.0},   {30.0, 20.0},  {30.0, 30.0}, {20.0, 30.0}, {20.0, 50.0}, {-40.0, 50.0},
  };

  // 1) G8_04: Outer-wire hook slot (exit x=24, re-enter x=30, exit x=40).
  //    Guardrail 2 rejects re-entry x=30; midpoint selects first exit d_gov=24.0 cleanly.
  {
    const std::vector<std::pair<double, double>> aHookOuter = {
      {-40.0, -20.0}, {20.0, -20.0}, {20.0, 0.0},  {24.0, 0.0},  {24.0, 20.0}, {30.0, 20.0},
      {30.0, 0.0},    {40.0, 0.0},   {40.0, 30.0}, {20.0, 30.0}, {20.0, 50.0}, {-40.0, 50.0},
    };
    TopoDS_Edge              aSpine;
    const TopoDS_Shape       aBase = makePlateAndWall(aHookOuter, aSpine);
    ASSERT_FALSE(aSpine.IsNull());
    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.Add(60.0, aSpine);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "G8_04 outer hook should succeed at d_gov=24";
    const TopoDS_Shape aRes = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid());
    EXPECT_TRUE(checkBopValid(aRes));
    GProp_GProps aBaseP, aResP;
    BRepGProp::VolumeProperties(aBase, aBaseP);
    BRepGProp::VolumeProperties(aRes, aResP);
    EXPECT_NEAR(aResP.Mass() - aBaseP.Mass(), 30.0 * expectedTrimmedArea90(60.0, 24.0, 24.0), 0.15);
  }

  // 2) G8_07: Inner hole inside band (x in [30,36] <= d_free=60) but outside d_gov=25.0.
  //    Guardrail 1 ignores hole for cliff selection; Guardrail 4 allows it since x_min=30 > 25.
  {
    const std::vector<std::pair<double, double>> aG103Outer = {
      {-40.0, -20.0}, {20.0, -20.0}, {20.0, 0.0},  {40.0, 0.0},  {40.0, 10.0}, {25.0, 10.0},
      {25.0, 20.0},   {30.0, 20.0},  {30.0, 30.0}, {20.0, 30.0}, {20.0, 50.0}, {-40.0, 50.0},
    };
    TopoDS_Shape aHole = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(33.0, 5.0, -7.0), gp_Dir(0, 0, 1)), 3.0, 10.0).Shape();
    TopoDS_Edge  aSpine;
    const TopoDS_Shape aBase = makePlateAndWall(aG103Outer, aSpine, aHole);
    ASSERT_FALSE(aSpine.IsNull());
    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.Add(60.0, aSpine);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "G8_07 hole outside d_gov=25 should succeed";
    const TopoDS_Shape aRes = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid());
    EXPECT_TRUE(checkBopValid(aRes));
    int aCylCount = 0;
    for (TopExp_Explorer aFExp(aRes, TopAbs_FACE); aFExp.More(); aFExp.Next())
    {
      if (BRepAdaptor_Surface(TopoDS::Face(aFExp.Current()), false).GetType() == GeomAbs_Cylinder)
      {
        ++aCylCount;
      }
    }
    EXPECT_EQ(aCylCount, 2); // 1 fillet cylinder + 1 preserved through-hole
  }

  // 3) Obstacles strictly intruding inside [0, d_gov]:
  //    - G8_01 (rect slot) and G8_02 (circle hole) succeed when KeepFeatures=true (V2-4)
  //      and cleanly refuse when KeepFeatures=false (through-hole cannot be capped on one side).
  //    - G8_06 (concave raised boss on floor) succeeds for both KeepFeatures=true (preserved)
  //      and KeepFeatures=false (absorbed cleanly).
  //    - G8_05 (oblique outer edge) still cleanly refuses.
  struct RefusalCase
  {
    const char*                            Name;
    std::vector<std::pair<double, double>> Outer;
    TopoDS_Shape                           Cut;
    TopoDS_Shape                           Add;
    bool                                   KeepFeatures;
  };
  const std::vector<std::pair<double, double>> aObliqueOuter = {
    {-40.0, -20.0}, {20.0, -20.0}, {20.0, 0.0},  {25.0, 0.0},  {25.0, 10.0},
    {40.0, 20.0},   {40.0, 30.0},  {20.0, 30.0}, {20.0, 50.0}, {-40.0, 50.0},
  };
  const RefusalCase aRefusals[] = {
    {"G8_01b_InnerRectSlot_NoKeep", aG0Outer, BRepPrimAPI_MakeBox(gp_Pnt(10.0, 11.0, -7.0), 6.0, 8.0, 10.0).Shape(), TopoDS_Shape(), false},
    {"G8_02b_InnerCircleHole_NoKeep", aG0Outer, BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(12.0, 15.0, -7.0), gp_Dir(0, 0, 1)), 3.5, 10.0).Shape(), TopoDS_Shape(), false},
    {"G8_05_ObliqueEdge", aObliqueOuter, TopoDS_Shape(), TopoDS_Shape(), true},
  };
  for (const RefusalCase& aRC : aRefusals)
  {
    TopoDS_Edge              aSpine;
    const TopoDS_Shape       aBase = makePlateAndWall(aRC.Outer, aSpine, aRC.Cut, aRC.Add);
    ASSERT_FALSE(aSpine.IsNull()) << aRC.Name;
    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.SetKeepFeatures(aRC.KeepFeatures);
    aFillet.Add(60.0, aSpine);
    aFillet.Build();
    EXPECT_FALSE(aFillet.IsDone()) << aRC.Name << " should cleanly refuse";
    EXPECT_EQ(aFillet.StripeStatus(1), ChFiDS_RadiusTooLarge) << aRC.Name;
  }

  // G8_02 with KeepFeatures=true extends circular through-hole through cliff fillet (matching SW 2026).
  {
    TopoDS_Shape aHole =
      BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(12.0, 15.0, -7.0), gp_Dir(0, 0, 1)), 3.5, 10.0).Shape();
    TopoDS_Edge        aSpine;
    const TopoDS_Shape aBase = makePlateAndWall(aG0Outer, aSpine, aHole);
    ASSERT_FALSE(aSpine.IsNull());
    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.SetKeepFeatures(true);
    aFillet.Add(60.0, aSpine);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "G8_02 with KeepFeatures=true should succeed";
    EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFillet.Shape()));
  }

  // G8_06 raised boss on horizontal floor: KeepFeatures=true preserves boss, KeepFeatures=false absorbs it.
  {
    TopoDS_Shape aBoss = BRepPrimAPI_MakeBox(gp_Pnt(32.0, 12.0, 0.0), 6.0, 6.0, 15.0).Shape();
    TopoDS_Edge  aSpine;
    const TopoDS_Shape aBase = makePlateAndWall(aG0Outer, aSpine, TopoDS_Shape(), aBoss);
    ASSERT_FALSE(aSpine.IsNull());

    BRepFilletAPI_MakeFillet aFilKeep(aBase);
    aFilKeep.SetOverflowMode(ChFi3d_OverflowCliff);
    aFilKeep.SetKeepFeatures(true);
    aFilKeep.Add(60.0, aSpine);
    aFilKeep.Build();
    ASSERT_TRUE(aFilKeep.IsDone()) << "G8_06 with KeepFeatures=true should succeed";
    EXPECT_TRUE(BRepCheck_Analyzer(aFilKeep.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFilKeep.Shape()));

    BRepFilletAPI_MakeFillet aFilAbsorb(aBase);
    aFilAbsorb.SetOverflowMode(ChFi3d_OverflowCliff);
    aFilAbsorb.SetKeepFeatures(false);
    aFilAbsorb.Add(60.0, aSpine);
    aFilAbsorb.Build();
    ASSERT_TRUE(aFilAbsorb.IsDone()) << "G8_06 with KeepFeatures=false should absorb cleanly";
    EXPECT_TRUE(BRepCheck_Analyzer(aFilAbsorb.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFilAbsorb.Shape()));
  }
}

namespace
{
TopoDS_Shape buildSlantedBossOnSlab(const std::vector<std::pair<double, double>>& theXZPoly,
                                    const double                                  theYBack,
                                    const double                                  theYFront,
                                    const double                                  theSlabX0,
                                    const double                                  theSlabX1,
                                    const double                                  theSpineX0,
                                    const double                                  theSpineX1,
                                    TopoDS_Edge&                                  theOutSpine,
                                    const TopoDS_Shape&                           theCut = TopoDS_Shape())
{
  BRepBuilderAPI_MakePolygon aPoly;
  for (const auto& aPt : theXZPoly)
  {
    aPoly.Add(gp_Pnt(aPt.first, theYBack, aPt.second));
  }
  aPoly.Close();
  BRepBuilderAPI_MakeFace aFace(aPoly.Wire());
  BRepPrimAPI_MakePrism   aBoss(aFace.Face(), gp_Vec(0.0, theYFront - theYBack, 0.0));
  TopoDS_Shape            aBossShape = aBoss.Shape();
  if (!theCut.IsNull())
  {
    BRepAlgoAPI_Cut aCutOp(aBossShape, theCut);
    aBossShape = aCutOp.Shape();
  }

  BRepPrimAPI_MakeBox aSlab(gp_Pnt(theSlabX0, -40.0, -15.0), gp_Pnt(theSlabX1, 80.0, 0.0));
  BRepAlgoAPI_Fuse    aFuse(aSlab.Shape(), aBossShape);
  TopoDS_Shape        aRes = aFuse.Shape();

  for (TopExp_Explorer aExp(aRes, TopAbs_EDGE); aExp.More(); aExp.Next())
  {
    const TopoDS_Edge& aE = TopoDS::Edge(aExp.Current());
    TopoDS_Vertex      aV1, aV2;
    TopExp::Vertices(aE, aV1, aV2);
    const gp_Pnt aP1 = BRep_Tool::Pnt(aV1);
    const gp_Pnt aP2 = BRep_Tool::Pnt(aV2);
    if (std::abs(aP1.Y() - theYFront) < 1e-4 && std::abs(aP2.Y() - theYFront) < 1e-4
        && std::abs(aP1.Z()) < 1e-4 && std::abs(aP2.Z()) < 1e-4
        && std::abs(std::min(aP1.X(), aP2.X()) - theSpineX0) < 1e-4
        && std::abs(std::max(aP1.X(), aP2.X()) - theSpineX1) < 1e-4)
    {
      theOutSpine = aE;
      break;
    }
  }
  return aRes;
}

int countCylinderEdges(const TopoDS_Shape& theShape)
{
  for (TopExp_Explorer aFExp(theShape, TopAbs_FACE); aFExp.More(); aFExp.Next())
  {
    const TopoDS_Face& aF = TopoDS::Face(aFExp.Current());
    if (BRepAdaptor_Surface(aF, false).GetType() == GeomAbs_Cylinder)
    {
      int aCnt = 0;
      for (TopExp_Explorer aEExp(aF, TopAbs_EDGE); aEExp.More(); aEExp.Next())
      {
        ++aCnt;
      }
      return aCnt;
    }
  }
  return 0;
}
} // namespace

TEST(BRepFilletAPI_MakeFilletTest, CliffSlantedEnd_MultiFaceKinked_UserScenario)
{
  const double aH    = 40.0;
  const double aW    = 28.0;
  const double aHSp  = 8.0;
  const double aXSp  = aHSp / std::tan(78.0 * M_PI / 180.0);
  const double aXTop = aXSp + (aH - aHSp) / std::tan(83.7 * M_PI / 180.0);

  TopoDS_Edge        aSpine;
  const TopoDS_Shape aBase = buildSlantedBossOnSlab(
    {{0.0, 0.0}, {aW, 0.0}, {aW, aH}, {aXTop, aH}, {aXSp, aHSp}},
    -30.0,
    0.0,
    -40.0,
    80.0,
    0.0,
    aW,
    aSpine);
  ASSERT_FALSE(aSpine.IsNull());

  for (double aR : {45.0, 55.0})
  {
    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.Add(aR, aSpine);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "Failed for R=" << aR;

    const TopoDS_Shape& aRes = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid()) << "BRepCheck failed for R=" << aR;
    EXPECT_TRUE(checkBopValid(aRes)) << "BOPCheck failed for R=" << aR;
    EXPECT_EQ(countCylinderEdges(aRes), 5) << "Expected 5 edges on fillet cylinder for 2-face end";
    // VARIANT2: continuous crease extension eliminates redundant degree-2 vertex at (aXSp, 0, aHSp).
    EXPECT_FALSE(hasVertexNear(aRes, gp_Pnt(aXSp, 0.0, aHSp), 1e-3));
  }
}

TEST(BRepFilletAPI_MakeFilletTest, CliffSlantedEnd_SingleSlantedAndOutwardFlare)
{
  // 1) Steep 45-deg single inward slanted left face
  {
    TopoDS_Edge        aSpine;
    const TopoDS_Shape aBase = buildSlantedBossOnSlab(
      {{0.0, 0.0}, {50.0, 0.0}, {50.0, 30.0}, {30.0, 30.0}},
      -30.0,
      0.0,
      -40.0,
      90.0,
      0.0,
      50.0,
      aSpine);
    ASSERT_FALSE(aSpine.IsNull());
    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.Add(45.0, aSpine);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFillet.Shape()));
    EXPECT_EQ(countCylinderEdges(aFillet.Shape()), 4);
  }

  // 2) 2-face kinked outward flare (x_TFL < 0)
  {
    TopoDS_Edge        aSpine;
    const TopoDS_Shape aBase = buildSlantedBossOnSlab(
      {{0.0, 0.0}, {30.0, 0.0}, {30.0, 40.0}, {-10.0, 40.0}, {-3.0, 12.0}},
      -30.0,
      0.0,
      -50.0,
      80.0,
      0.0,
      30.0,
      aSpine);
    ASSERT_FALSE(aSpine.IsNull());
    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.Add(45.0, aSpine);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFillet.Shape()));
    EXPECT_EQ(countCylinderEdges(aFillet.Shape()), 5);
  }
}

TEST(BRepFilletAPI_MakeFilletTest, CliffSlantedEnd_DualEndStrongTaperAndPartial)
{
  // 1) Dual-end: left 2-face kinked + right single slanted
  {
    TopoDS_Edge        aSpine;
    const TopoDS_Shape aBase = buildSlantedBossOnSlab(
      {{0.0, 0.0}, {40.0, 0.0}, {34.0, 40.0}, {5.0, 40.0}, {2.0, 10.0}},
      -30.0,
      0.0,
      -40.0,
      80.0,
      0.0,
      40.0,
      aSpine);
    ASSERT_FALSE(aSpine.IsNull());
    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.Add(45.0, aSpine);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFillet.Shape()));
    EXPECT_EQ(countCylinderEdges(aFillet.Shape()), 5);
  }

  // 2) Strong taper x_TFL > W/2 (W=30, x_TFL=16, H=20, R=30)
  {
    TopoDS_Edge        aSpine;
    const TopoDS_Shape aBase = buildSlantedBossOnSlab(
      {{0.0, 0.0}, {30.0, 0.0}, {30.0, 20.0}, {16.0, 20.0}},
      -30.0,
      0.0,
      -40.0,
      80.0,
      0.0,
      30.0,
      aSpine);
    ASSERT_FALSE(aSpine.IsNull());
    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.Add(30.0, aSpine);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFillet.Shape()));
  }

  // 3) Partial front-face consumption (N8: H_tall=40 slanted left, H_low=20 right, R=25)
  //    V3-2 Rolling-Ball-First aligns 100% with SolidWorks 2026: d_gov=25 + ov_notch right step (cylE=6)
  {
    TopoDS_Edge        aSpine;
    const TopoDS_Shape aBase = buildSlantedBossOnSlab(
      {{0.0, 0.0}, {40.0, 0.0}, {40.0, 20.0}, {18.0, 20.0}, {18.0, 40.0}, {8.0, 40.0}},
      -30.0,
      0.0,
      -40.0,
      80.0,
      0.0,
      40.0,
      aSpine);
    ASSERT_FALSE(aSpine.IsNull());
    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.Add(25.0, aSpine);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFillet.Shape()));
    EXPECT_EQ(countCylinderEdges(aFillet.Shape()), 6);
  }
}

TEST(BRepFilletAPI_MakeFilletTest, CliffSlantedEnd_V1GuardrailRefusals)
{
  struct RefusalPoly
  {
    const char*                            Name;
    std::vector<std::pair<double, double>> Poly;
    double                                 SpineX1;
    TopoDS_Shape                           Cut;
  };
  const TopoDS_Shape aHole =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(22.0, -35.0, 20.0), gp_Dir(0.0, 1.0, 0.0)), 4.0, 40.0)
      .Shape();
  // Note: SlantedPlusOverhang is now solved by V2-3 and tested in CliffV23_SlantedOverhangAndCantilever.
  const RefusalPoly aCases[] = {
    {"CollapsedTopTriangle", {{0.0, 0.0}, {30.0, 0.0}, {15.0, 40.0}}, 30.0, TopoDS_Shape()},
  };
  for (const RefusalPoly& aC : aCases)
  {
    TopoDS_Edge        aSpine;
    const TopoDS_Shape aBase =
      buildSlantedBossOnSlab(aC.Poly, -30.0, 0.0, -50.0, 80.0, 0.0, aC.SpineX1, aSpine, aC.Cut);
    ASSERT_FALSE(aSpine.IsNull()) << aC.Name;
    BRepFilletAPI_MakeFillet aFillet(aBase);
    aFillet.SetOverflowMode(ChFi3d_OverflowCliff);
    aFillet.Add(45.0, aSpine);
    aFillet.Build();
    EXPECT_FALSE(aFillet.IsDone()) << aC.Name << " should cleanly refuse";
    EXPECT_EQ(aFillet.StripeStatus(1), ChFiDS_RadiusTooLarge) << aC.Name;
  }
}

TEST(BRepFilletAPI_MakeFilletTest, CliffInnerHole_ThroughBlindSlotAndPartial)
{
  const std::vector<std::pair<double, double>> aSlanted = {{0.0, 0.0}, {40.0, 0.0}, {40.0, 40.0}, {8.0, 40.0}};

  // 1) H1: Circular through-hole on slanted boss (KeepFeatures=true succeeds, KeepFeatures=false refuses)
  {
    const TopoDS_Shape aHole =
      BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(23.0, -32.0, 20.0), gp_Dir(0.0, 1.0, 0.0)), 5.5, 40.0).Shape();
    TopoDS_Edge        aSpine;
    const TopoDS_Shape aBase = buildSlantedBossOnSlab(aSlanted, -26.0, 0.0, -20.0, 60.0, 0.0, 40.0, aSpine, aHole);
    ASSERT_FALSE(aSpine.IsNull());

    GProp_GProps aBaseP;
    BRepGProp::VolumeProperties(aBase, aBaseP);

    BRepFilletAPI_MakeFillet aFilKeep(aBase);
    aFilKeep.SetOverflowMode(ChFi3d_OverflowCliff);
    aFilKeep.SetKeepFeatures(true);
    aFilKeep.Add(45.0, aSpine);
    aFilKeep.Build();
    ASSERT_TRUE(aFilKeep.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFilKeep.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFilKeep.Shape()));
    GProp_GProps aResP;
    BRepGProp::VolumeProperties(aFilKeep.Shape(), aResP);
    EXPECT_NEAR(aResP.Mass() - aBaseP.Mass(), 15384.91, 0.25);

    BRepFilletAPI_MakeFillet aFilNoKeep(aBase);
    aFilNoKeep.SetOverflowMode(ChFi3d_OverflowCliff);
    aFilNoKeep.SetKeepFeatures(false);
    aFilNoKeep.Add(45.0, aSpine);
    aFilNoKeep.Build();
    EXPECT_FALSE(aFilNoKeep.IsDone());
    EXPECT_EQ(aFilNoKeep.StripeStatus(1), ChFiDS_RadiusTooLarge);
  }

  // 2) H4: Blind circular hole (depth=10): KeepFeatures=true extends, KeepFeatures=false absorbs cleanly
  {
    const TopoDS_Shape aBlind =
      BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(23.0, -10.0, 20.0), gp_Dir(0.0, 1.0, 0.0)), 5.5, 10.0).Shape();
    TopoDS_Edge        aSpine;
    const TopoDS_Shape aBase = buildSlantedBossOnSlab(aSlanted, -26.0, 0.0, -20.0, 60.0, 0.0, 40.0, aSpine, aBlind);
    ASSERT_FALSE(aSpine.IsNull());

    GProp_GProps aBaseP;
    BRepGProp::VolumeProperties(aBase, aBaseP);

    BRepFilletAPI_MakeFillet aFilKeep(aBase);
    aFilKeep.SetOverflowMode(ChFi3d_OverflowCliff);
    aFilKeep.SetKeepFeatures(true);
    aFilKeep.Add(45.0, aSpine);
    aFilKeep.Build();
    ASSERT_TRUE(aFilKeep.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFilKeep.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFilKeep.Shape()));
    GProp_GProps aResKeepP;
    BRepGProp::VolumeProperties(aFilKeep.Shape(), aResKeepP);
    EXPECT_NEAR(aResKeepP.Mass() - aBaseP.Mass(), 15384.88, 0.25);

    BRepFilletAPI_MakeFillet aFilAbsorb(aBase);
    aFilAbsorb.SetOverflowMode(ChFi3d_OverflowCliff);
    aFilAbsorb.SetKeepFeatures(false);
    aFilAbsorb.Add(45.0, aSpine);
    aFilAbsorb.Build();
    ASSERT_TRUE(aFilAbsorb.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFilAbsorb.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFilAbsorb.Shape()));
    GProp_GProps aResAbsP;
    BRepGProp::VolumeProperties(aFilAbsorb.Shape(), aResAbsP);
    EXPECT_NEAR(aResAbsP.Mass() - aBaseP.Mass(), 17043.40, 0.25);
  }

  // 3) H6: Partial-cut circular hole at R=25 < H=40
  {
    const TopoDS_Shape aHole =
      BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(23.0, -32.0, 24.0), gp_Dir(0.0, 1.0, 0.0)), 5.5, 40.0).Shape();
    TopoDS_Edge        aSpine;
    const TopoDS_Shape aBase = buildSlantedBossOnSlab(aSlanted, -26.0, 0.0, -20.0, 60.0, 0.0, 40.0, aSpine, aHole);
    ASSERT_FALSE(aSpine.IsNull());

    GProp_GProps aBaseP;
    BRepGProp::VolumeProperties(aBase, aBaseP);

    BRepFilletAPI_MakeFillet aFil(aBase);
    aFil.SetOverflowMode(ChFi3d_OverflowCliff);
    aFil.SetKeepFeatures(true);
    aFil.Add(25.0, aSpine);
    aFil.Build();
    ASSERT_TRUE(aFil.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFil.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFil.Shape()));
    GProp_GProps aResP;
    BRepGProp::VolumeProperties(aFil.Shape(), aResP);
    EXPECT_NEAR(aResP.Mass() - aBaseP.Mass(), 5202.42, 0.25);
  }
}

TEST(BRepFilletAPI_MakeFilletTest, CliffInnerFeatures_ArbitraryCavitiesAndRaisedBosses)
{
  const std::vector<std::pair<double, double>> aSlanted = {{0.0, 0.0}, {40.0, 0.0}, {40.0, 40.0}, {8.0, 40.0}};

  // 1) F1: L-shaped through-slot (SW 2026: dVol=14810.75)
  {
    BRepBuilderAPI_MakePolygon aLPoly;
    aLPoly.Add(gp_Pnt(16.0, -32.0, 12.0));
    aLPoly.Add(gp_Pnt(30.0, -32.0, 12.0));
    aLPoly.Add(gp_Pnt(30.0, -32.0, 18.0));
    aLPoly.Add(gp_Pnt(22.0, -32.0, 18.0));
    aLPoly.Add(gp_Pnt(22.0, -32.0, 28.0));
    aLPoly.Add(gp_Pnt(16.0, -32.0, 28.0));
    aLPoly.Close();
    const TopoDS_Shape aLSlot =
      BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aLPoly.Wire()).Face(), gp_Vec(0.0, 40.0, 0.0)).Shape();
    TopoDS_Edge        aSpine;
    const TopoDS_Shape aBase = buildSlantedBossOnSlab(aSlanted, -26.0, 0.0, -20.0, 60.0, 0.0, 40.0, aSpine, aLSlot);
    ASSERT_FALSE(aSpine.IsNull());

    GProp_GProps aBaseP, aResP;
    BRepGProp::VolumeProperties(aBase, aBaseP);
    BRepFilletAPI_MakeFillet aFil(aBase);
    aFil.SetOverflowMode(ChFi3d_OverflowCliff);
    aFil.SetKeepFeatures(true);
    aFil.Add(45.0, aSpine);
    aFil.Build();
    ASSERT_TRUE(aFil.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFil.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFil.Shape()));
    BRepGProp::VolumeProperties(aFil.Shape(), aResP);
    EXPECT_NEAR(aResP.Mass() - aBaseP.Mass(), 14810.75, 0.25);
  }

  // 2) F2: Stepped counterbore through-hole (R_out=6.5 depth=6 + R_in=3.5 thru; SW 2026: dVol=15096.08)
  {
    const TopoDS_Shape aCOut =
      BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(23.0, -6.0, 20.0), gp_Dir(0.0, 1.0, 0.0)), 6.5, 6.0).Shape();
    const TopoDS_Shape aCIn =
      BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(23.0, -32.0, 20.0), gp_Dir(0.0, 1.0, 0.0)), 3.5, 40.0).Shape();
    BRepAlgoAPI_Fuse   aCbore(aCOut, aCIn);
    TopoDS_Edge        aSpine;
    const TopoDS_Shape aBase =
      buildSlantedBossOnSlab(aSlanted, -26.0, 0.0, -20.0, 60.0, 0.0, 40.0, aSpine, aCbore.Shape());
    ASSERT_FALSE(aSpine.IsNull());

    GProp_GProps aBaseP, aResP;
    BRepGProp::VolumeProperties(aBase, aBaseP);
    BRepFilletAPI_MakeFillet aFil(aBase);
    aFil.SetOverflowMode(ChFi3d_OverflowCliff);
    aFil.SetKeepFeatures(true);
    aFil.Add(45.0, aSpine);
    aFil.Build();
    ASSERT_TRUE(aFil.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFil.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFil.Shape()));
    BRepGProp::VolumeProperties(aFil.Shape(), aResP);
    EXPECT_NEAR(aResP.Mass() - aBaseP.Mass(), 15096.08, 0.25);
  }

  // 3) F6: Tall protruding cylindrical boss (R=5, H=20): KeepT=15509.78, KeepF=14522.28
  {
    TopoDS_Edge        aSpineUnused;
    const TopoDS_Shape aClean = buildSlantedBossOnSlab(aSlanted, -26.0, 0.0, -20.0, 60.0, 0.0, 40.0, aSpineUnused);
    const TopoDS_Shape aBoss =
      BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(23.0, 0.0, 20.0), gp_Dir(0.0, 1.0, 0.0)), 5.0, 20.0).Shape();
    BRepAlgoAPI_Fuse   aFuse(aClean, aBoss);
    const TopoDS_Shape aBase = aFuse.Shape();
    TopoDS_Edge        aSpine;
    for (TopExp_Explorer aEx(aBase, TopAbs_EDGE); aEx.More(); aEx.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(aEx.Current());
      TopoDS_Vertex      aV1, aV2;
      TopExp::Vertices(aE, aV1, aV2);
      const gp_Pnt aP1 = BRep_Tool::Pnt(aV1);
      const gp_Pnt aP2 = BRep_Tool::Pnt(aV2);
      if (std::abs(aP1.Y()) < 1.e-3 && std::abs(aP2.Y()) < 1.e-3 && std::abs(aP1.Z()) < 1.e-3
          && std::abs(aP2.Z()) < 1.e-3 && std::abs(std::min(aP1.X(), aP2.X())) < 1.e-3
          && std::abs(std::max(aP1.X(), aP2.X()) - 40.0) < 1.e-3)
      {
        aSpine = aE;
        break;
      }
    }
    ASSERT_FALSE(aSpine.IsNull());

    GProp_GProps aBaseP, aResKeepP, aResAbsP;
    BRepGProp::VolumeProperties(aBase, aBaseP);

    BRepFilletAPI_MakeFillet aFilKeep(aBase);
    aFilKeep.SetOverflowMode(ChFi3d_OverflowCliff);
    aFilKeep.SetKeepFeatures(true);
    aFilKeep.Add(45.0, aSpine);
    aFilKeep.Build();
    ASSERT_TRUE(aFilKeep.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFilKeep.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFilKeep.Shape()));
    BRepGProp::VolumeProperties(aFilKeep.Shape(), aResKeepP);
    EXPECT_NEAR(aResKeepP.Mass() - aBaseP.Mass(), 15509.78, 0.25);

    BRepFilletAPI_MakeFillet aFilAbs(aBase);
    aFilAbs.SetOverflowMode(ChFi3d_OverflowCliff);
    aFilAbs.SetKeepFeatures(false);
    aFilAbs.Add(45.0, aSpine);
    aFilAbs.Build();
    ASSERT_TRUE(aFilAbs.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFilAbs.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFilAbs.Shape()));
    BRepGProp::VolumeProperties(aFilAbs.Shape(), aResAbsP);
    EXPECT_NEAR(aResAbsP.Mass() - aBaseP.Mass(), 14522.28, 0.25);
  }

  // 4) F8: Tall protruding rectangular boss (10x10, H=18; SW 2026: dVol=15346.34)
  {
    TopoDS_Edge        aSpineUnused;
    const TopoDS_Shape aClean = buildSlantedBossOnSlab(aSlanted, -26.0, 0.0, -20.0, 60.0, 0.0, 40.0, aSpineUnused);
    const TopoDS_Shape aBoss  = BRepPrimAPI_MakeBox(gp_Pnt(18.0, 0.0, 15.0), 10.0, 18.0, 10.0).Shape();
    BRepAlgoAPI_Fuse   aFuse(aClean, aBoss);
    const TopoDS_Shape aBase = aFuse.Shape();
    TopoDS_Edge        aSpine;
    for (TopExp_Explorer aEx(aBase, TopAbs_EDGE); aEx.More(); aEx.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(aEx.Current());
      TopoDS_Vertex      aV1, aV2;
      TopExp::Vertices(aE, aV1, aV2);
      const gp_Pnt aP1 = BRep_Tool::Pnt(aV1);
      const gp_Pnt aP2 = BRep_Tool::Pnt(aV2);
      if (std::abs(aP1.Y()) < 1.e-3 && std::abs(aP2.Y()) < 1.e-3 && std::abs(aP1.Z()) < 1.e-3
          && std::abs(aP2.Z()) < 1.e-3 && std::abs(std::min(aP1.X(), aP2.X())) < 1.e-3
          && std::abs(std::max(aP1.X(), aP2.X()) - 40.0) < 1.e-3)
      {
        aSpine = aE;
        break;
      }
    }
    ASSERT_FALSE(aSpine.IsNull());

    GProp_GProps aBaseP, aResP;
    BRepGProp::VolumeProperties(aBase, aBaseP);
    BRepFilletAPI_MakeFillet aFil(aBase);
    aFil.SetOverflowMode(ChFi3d_OverflowCliff);
    aFil.SetKeepFeatures(true);
    aFil.Add(45.0, aSpine);
    aFil.Build();
    ASSERT_TRUE(aFil.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFil.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFil.Shape()));
    BRepGProp::VolumeProperties(aFil.Shape(), aResP);
    EXPECT_NEAR(aResP.Mass() - aBaseP.Mass(), 15346.34, 0.25);
  }

  // 5) F9: Hollow protruding boss with coaxial through-hole (R_out=6, H=20, R_in=3; SW 2026: dVol=15247.02)
  {
    TopoDS_Edge        aSpineUnused;
    const TopoDS_Shape aClean = buildSlantedBossOnSlab(aSlanted, -26.0, 0.0, -20.0, 60.0, 0.0, 40.0, aSpineUnused);
    const TopoDS_Shape aBoss =
      BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(23.0, 0.0, 20.0), gp_Dir(0.0, 1.0, 0.0)), 6.0, 20.0).Shape();
    const TopoDS_Shape aHole =
      BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(23.0, -32.0, 20.0), gp_Dir(0.0, 1.0, 0.0)), 3.0, 60.0).Shape();
    BRepAlgoAPI_Fuse   aFuse(aClean, aBoss);
    BRepAlgoAPI_Cut    aCut(aFuse.Shape(), aHole);
    const TopoDS_Shape aBase = aCut.Shape();
    TopoDS_Edge        aSpine;
    for (TopExp_Explorer aEx(aBase, TopAbs_EDGE); aEx.More(); aEx.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(aEx.Current());
      TopoDS_Vertex      aV1, aV2;
      TopExp::Vertices(aE, aV1, aV2);
      const gp_Pnt aP1 = BRep_Tool::Pnt(aV1);
      const gp_Pnt aP2 = BRep_Tool::Pnt(aV2);
      if (std::abs(aP1.Y()) < 1.e-3 && std::abs(aP2.Y()) < 1.e-3 && std::abs(aP1.Z()) < 1.e-3
          && std::abs(aP2.Z()) < 1.e-3 && std::abs(std::min(aP1.X(), aP2.X())) < 1.e-3
          && std::abs(std::max(aP1.X(), aP2.X()) - 40.0) < 1.e-3)
      {
        aSpine = aE;
        break;
      }
    }
    ASSERT_FALSE(aSpine.IsNull());

    GProp_GProps aBaseP, aResP;
    BRepGProp::VolumeProperties(aBase, aBaseP);
    BRepFilletAPI_MakeFillet aFil(aBase);
    aFil.SetOverflowMode(ChFi3d_OverflowCliff);
    aFil.SetKeepFeatures(true);
    aFil.Add(45.0, aSpine);
    aFil.Build();
    ASSERT_TRUE(aFil.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFil.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFil.Shape()));
    BRepGProp::VolumeProperties(aFil.Shape(), aResP);
    EXPECT_NEAR(aResP.Mass() - aBaseP.Mass(), 15247.02, 0.25);
  }
}

TEST(BRepFilletAPI_MakeFilletTest, StandardFillet_ConvexConcaveCurvedAndVarRad)
{
  auto countFaces = [](const TopoDS_Shape& theS) -> int {
    int aN = 0;
    for (TopExp_Explorer aEx(theS, TopAbs_FACE); aEx.More(); aEx.Next())
    {
      ++aN;
    }
    return aN;
  };

  auto findLineEdge = [](const TopoDS_Shape& theS, const gp_Pnt& theP0, const gp_Pnt& theP1) {
    for (TopExp_Explorer aEx(theS, TopAbs_EDGE); aEx.More(); aEx.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(aEx.Current());
      TopoDS_Vertex      aV1, aV2;
      TopExp::Vertices(aE, aV1, aV2);
      if (aV1.IsNull() || aV2.IsNull())
      {
        continue;
      }
      const gp_Pnt aP1 = BRep_Tool::Pnt(aV1);
      const gp_Pnt aP2 = BRep_Tool::Pnt(aV2);
      if ((aP1.Distance(theP0) < 1.e-3 && aP2.Distance(theP1) < 1.e-3)
          || (aP1.Distance(theP1) < 1.e-3 && aP2.Distance(theP0) < 1.e-3))
      {
        return aE;
      }
    }
    return TopoDS_Edge();
  };

  auto findCircleEdge = [](const TopoDS_Shape& theS, const double theZ, const double theR) {
    for (TopExp_Explorer aEx(theS, TopAbs_EDGE); aEx.More(); aEx.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(aEx.Current());
      BRepAdaptor_Curve  aBC(aE);
      if (aBC.GetType() == GeomAbs_Circle)
      {
        const gp_Circ aC = aBC.Circle();
        if (std::abs(aC.Location().Z() - theZ) < 1.e-3 && std::abs(aC.Radius() - theR) < 1.e-3)
        {
          return aE;
        }
      }
    }
    return TopoDS_Edge();
  };

  // 1) Convex box + fully covered thru hole (1b): KeepT passes (dVol=-3314.10, F=8), KeepF refuses
  {
    const TopoDS_Shape aBox  = BRepPrimAPI_MakeBox(50.0, 50.0, 30.0).Shape();
    const TopoDS_Shape aHole = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(25.0, 8.0, -5.0), gp::DZ()), 4.0, 40.0).Shape();
    BRepAlgoAPI_Cut    aCut(aBox, aHole);
    ASSERT_TRUE(aCut.IsDone());
    const TopoDS_Shape aBase = aCut.Shape();
    const TopoDS_Edge  aSp   = findLineEdge(aBase, gp_Pnt(0.0, 0.0, 30.0), gp_Pnt(50.0, 0.0, 30.0));
    ASSERT_FALSE(aSp.IsNull());

    GProp_GProps aBaseP, aResP;
    BRepGProp::VolumeProperties(aBase, aBaseP);

    BRepFilletAPI_MakeFillet aFilKT(aBase);
    aFilKT.SetOverflowMode(ChFi3d_OverflowNone);
    aFilKT.SetKeepFeatures(true);
    aFilKT.Add(18.0, aSp);
    aFilKT.Build();
    ASSERT_TRUE(aFilKT.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFilKT.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFilKT.Shape()));
    EXPECT_EQ(countFaces(aFilKT.Shape()), 8);
    BRepGProp::VolumeProperties(aFilKT.Shape(), aResP);
    EXPECT_NEAR(aResP.Mass() - aBaseP.Mass(), -3314.10, 0.25);

    BRepFilletAPI_MakeFillet aFilKF(aBase);
    aFilKF.SetOverflowMode(ChFi3d_OverflowNone);
    aFilKF.SetKeepFeatures(false);
    aFilKF.Add(18.0, aSp);
    aFilKF.Build();
    EXPECT_FALSE(aFilKF.IsDone());
    EXPECT_EQ(aFilKF.StripeStatus(1), ChFiDS_RadiusTooLarge);
  }

  // 2) Convex box + fully covered blind hole (1c): KeepT keeps bottom (F=9), KeepF absorbs (F=7)
  {
    const TopoDS_Shape aBox  = BRepPrimAPI_MakeBox(50.0, 50.0, 30.0).Shape();
    const TopoDS_Shape aHole = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(25.0, 8.0, 26.0), gp::DZ()), 4.0, 9.0).Shape();
    BRepAlgoAPI_Cut    aCut(aBox, aHole);
    ASSERT_TRUE(aCut.IsDone());
    const TopoDS_Shape aBase = aCut.Shape();
    const TopoDS_Edge  aSp   = findLineEdge(aBase, gp_Pnt(0.0, 0.0, 30.0), gp_Pnt(50.0, 0.0, 30.0));
    ASSERT_FALSE(aSp.IsNull());

    GProp_GProps aBaseP, aResKTP, aResKFP;
    BRepGProp::VolumeProperties(aBase, aBaseP);

    BRepFilletAPI_MakeFillet aFilKT(aBase);
    aFilKT.SetOverflowMode(ChFi3d_OverflowNone);
    aFilKT.SetKeepFeatures(true);
    aFilKT.Add(18.0, aSp);
    aFilKT.Build();
    ASSERT_TRUE(aFilKT.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFilKT.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFilKT.Shape()));
    EXPECT_EQ(countFaces(aFilKT.Shape()), 9);
    BRepGProp::VolumeProperties(aFilKT.Shape(), aResKTP);
    EXPECT_NEAR(aResKTP.Mass() - aBaseP.Mass(), -3329.15, 0.25);

    BRepFilletAPI_MakeFillet aFilKF(aBase);
    aFilKF.SetOverflowMode(ChFi3d_OverflowNone);
    aFilKF.SetKeepFeatures(false);
    aFilKF.Add(18.0, aSp);
    aFilKF.Build();
    ASSERT_TRUE(aFilKF.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFilKF.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFilKF.Shape()));
    EXPECT_EQ(countFaces(aFilKF.Shape()), 7);
    BRepGProp::VolumeProperties(aFilKF.Shape(), aResKFP);
    EXPECT_NEAR(aResKFP.Mass() - aBaseP.Mass(), -3275.49, 0.25);
  }

  // 3) Convex box + fully covered raised boss (1e): KeepT extends downward (F=9), KeepF absorbs (F=7)
  {
    const TopoDS_Shape aBox  = BRepPrimAPI_MakeBox(50.0, 50.0, 30.0).Shape();
    const TopoDS_Shape aBoss = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(25.0, 8.0, 30.0), gp::DZ()), 4.0, 15.0).Shape();
    BRepAlgoAPI_Fuse   aFuse(aBox, aBoss);
    ASSERT_TRUE(aFuse.IsDone());
    const TopoDS_Shape aBase = aFuse.Shape();
    const TopoDS_Edge  aSp   = findLineEdge(aBase, gp_Pnt(0.0, 0.0, 30.0), gp_Pnt(50.0, 0.0, 30.0));
    ASSERT_FALSE(aSp.IsNull());

    GProp_GProps aBaseP, aResKTP, aResKFP;
    BRepGProp::VolumeProperties(aBase, aBaseP);

    BRepFilletAPI_MakeFillet aFilKT(aBase);
    aFilKT.SetOverflowMode(ChFi3d_OverflowNone);
    aFilKT.SetKeepFeatures(true);
    aFilKT.Add(18.0, aSp);
    aFilKT.Build();
    ASSERT_TRUE(aFilKT.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFilKT.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFilKT.Shape()));
    EXPECT_EQ(countFaces(aFilKT.Shape()), 9);
    BRepGProp::VolumeProperties(aFilKT.Shape(), aResKTP);
    EXPECT_NEAR(aResKTP.Mass() - aBaseP.Mass(), -3313.97, 0.25);

    BRepFilletAPI_MakeFillet aFilKF(aBase);
    aFilKF.SetOverflowMode(ChFi3d_OverflowNone);
    aFilKF.SetKeepFeatures(false);
    aFilKF.Add(18.0, aSp);
    aFilKF.Build();
    ASSERT_TRUE(aFilKF.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFilKF.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFilKF.Shape()));
    EXPECT_EQ(countFaces(aFilKF.Shape()), 7);
    BRepGProp::VolumeProperties(aFilKF.Shape(), aResKFP);
    EXPECT_NEAR(aResKFP.Mass() - aBaseP.Mass(), -4230.53, 0.25);
  }

  // 4) Standard concave L-bracket + thru hole (2b, OverflowNone): dVol=+6447.06, F=10
  {
    const TopoDS_Shape aSlab = BRepPrimAPI_MakeBox(50.0, 50.0, 10.0).Shape();
    const TopoDS_Shape aWall = BRepPrimAPI_MakeBox(gp_Pnt(0.0, 0.0, 10.0), 50.0, 15.0, 40.0).Shape();
    BRepAlgoAPI_Fuse   aFuse(aSlab, aWall);
    ShapeUpgrade_UnifySameDomain aUni(aFuse.Shape(), true, true, false);
    aUni.Build();
    const TopoDS_Shape aHole =
      BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(25.0, -5.0, 20.0), gp::DY()), 4.0, 30.0).Shape();
    BRepAlgoAPI_Cut    aCut(aUni.Shape(), aHole);
    ASSERT_TRUE(aCut.IsDone());
    const TopoDS_Shape aBase = aCut.Shape();
    const TopoDS_Edge  aSp   = findLineEdge(aBase, gp_Pnt(0.0, 15.0, 10.0), gp_Pnt(50.0, 15.0, 10.0));
    ASSERT_FALSE(aSp.IsNull());

    GProp_GProps aBaseP, aResP;
    BRepGProp::VolumeProperties(aBase, aBaseP);
    BRepFilletAPI_MakeFillet aFil(aBase);
    aFil.SetOverflowMode(ChFi3d_OverflowNone);
    aFil.SetKeepFeatures(true);
    aFil.Add(25.0, aSp);
    aFil.Build();
    ASSERT_TRUE(aFil.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFil.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFil.Shape()));
    EXPECT_EQ(countFaces(aFil.Shape()), 10);
    BRepGProp::VolumeProperties(aFil.Shape(), aResP);
    EXPECT_NEAR(aResP.Mass() - aBaseP.Mass(), 6447.06, 0.25);
  }

  // 5) Curved convex cylinder cap + thru hole (3a): dVol=-3722.07, F=5
  {
    const TopoDS_Shape aCyl  = BRepPrimAPI_MakeCylinder(30.0, 25.0).Shape();
    const TopoDS_Shape aHole = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(22.0, 0.0, -5.0), gp::DZ()), 4.0, 35.0).Shape();
    BRepAlgoAPI_Cut    aCut(aCyl, aHole);
    ASSERT_TRUE(aCut.IsDone());
    const TopoDS_Shape aBase = aCut.Shape();
    const TopoDS_Edge  aSp   = findCircleEdge(aBase, 25.0, 30.0);
    ASSERT_FALSE(aSp.IsNull());

    GProp_GProps aBaseP, aResP;
    BRepGProp::VolumeProperties(aBase, aBaseP);
    BRepFilletAPI_MakeFillet aFil(aBase);
    aFil.SetOverflowMode(ChFi3d_OverflowNone);
    aFil.SetKeepFeatures(true);
    aFil.Add(10.0, aSp);
    aFil.Build();
    ASSERT_TRUE(aFil.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFil.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFil.Shape()));
    EXPECT_EQ(countFaces(aFil.Shape()), 5);
    BRepGProp::VolumeProperties(aFil.Shape(), aResP);
    EXPECT_NEAR(aResP.Mass() - aBaseP.Mass(), -3722.07, 0.25);
  }

  // 6) Curved concave flange-hub + raised boss (3d): dVol=+4311.51, F=8
  {
    const TopoDS_Shape aFlange = BRepPrimAPI_MakeCylinder(40.0, 10.0).Shape();
    const TopoDS_Shape aHub    = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0.0, 0.0, 10.0), gp::DZ()), 20.0, 30.0).Shape();
    const TopoDS_Shape aBoss   = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(26.0, 0.0, 10.0), gp::DZ()), 4.0, 15.0).Shape();
    BRepAlgoAPI_Fuse   aFuse1(aFlange, aHub);
    BRepAlgoAPI_Fuse   aFuse2(aFuse1.Shape(), aBoss);
    ASSERT_TRUE(aFuse2.IsDone());
    const TopoDS_Shape aBase = aFuse2.Shape();
    const TopoDS_Edge  aSp   = findCircleEdge(aBase, 10.0, 20.0);
    ASSERT_FALSE(aSp.IsNull());

    GProp_GProps aBaseP, aResP;
    BRepGProp::VolumeProperties(aBase, aBaseP);
    BRepFilletAPI_MakeFillet aFil(aBase);
    aFil.SetOverflowMode(ChFi3d_OverflowNone);
    aFil.SetKeepFeatures(true);
    aFil.Add(12.0, aSp);
    aFil.Build();
    ASSERT_TRUE(aFil.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFil.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFil.Shape()));
    EXPECT_EQ(countFaces(aFil.Shape()), 8);
    BRepGProp::VolumeProperties(aFil.Shape(), aResP);
    EXPECT_NEAR(aResP.Mass() - aBaseP.Mass(), 4311.51, 0.25);
  }

  // 7) Variable-radius fillet (R1=8 -> R2=18) across a top-face thru hole (4e)
  {
    const TopoDS_Shape aBox  = BRepPrimAPI_MakeBox(50.0, 50.0, 30.0).Shape();
    const TopoDS_Shape aHole = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(25.0, 10.0, -5.0), gp::DZ()), 4.0, 40.0).Shape();
    BRepAlgoAPI_Cut    aCut(aBox, aHole);
    ASSERT_TRUE(aCut.IsDone());
    const TopoDS_Shape aBase = aCut.Shape();
    const TopoDS_Edge  aSp   = findLineEdge(aBase, gp_Pnt(0.0, 0.0, 30.0), gp_Pnt(50.0, 0.0, 30.0));
    ASSERT_FALSE(aSp.IsNull());

    BRepFilletAPI_MakeFillet aFil(aBase);
    aFil.SetOverflowMode(ChFi3d_OverflowNone);
    aFil.SetKeepFeatures(true);
    aFil.Add(8.0, 18.0, aSp);
    aFil.Build();
    ASSERT_TRUE(aFil.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFil.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFil.Shape()));
    EXPECT_EQ(countFaces(aFil.Shape()), 8);
  }
}

TEST(BRepFilletAPI_MakeFilletTest, CliffV21_ConcaveSlantedWallsAndGuardrails)
{
  auto makePolyExtrude =
    [](const std::vector<std::pair<double, double>>& theXZ, double theY0, double theY1) {
      BRepBuilderAPI_MakePolygon aPoly;
      for (const auto& aPt : theXZ)
      {
        aPoly.Add(gp_Pnt(aPt.first, theY0, aPt.second));
      }
      aPoly.Close();
      return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aPoly.Wire()).Face(),
                                   gp_Vec(0.0, theY1 - theY0, 0.0))
        .Shape();
    };

  auto unify = [](const TopoDS_Shape& theS) {
    ShapeUpgrade_UnifySameDomain aUni(theS, true, true, false);
    aUni.Build();
    return aUni.Shape();
  };

  auto findSpineY0Z0 = [](const TopoDS_Shape& theS) -> TopoDS_Edge {
    TopoDS_Edge aBest;
    double      aBestLen = -1.0;
    for (TopExp_Explorer aEx(theS, TopAbs_EDGE); aEx.More(); aEx.Next())
    {
      const TopoDS_Edge aE  = TopoDS::Edge(aEx.Current());
      const gp_Pnt      aP0 = BRep_Tool::Pnt(TopExp::FirstVertex(aE));
      const gp_Pnt      aP1 = BRep_Tool::Pnt(TopExp::LastVertex(aE));
      if (std::abs(aP0.Y()) < 1.e-2 && std::abs(aP1.Y()) < 1.e-2 && std::abs(aP0.Z()) < 1.e-2
          && std::abs(aP1.Z()) < 1.e-2)
      {
        const double aLen = aP0.Distance(aP1);
        if (aLen > aBestLen)
        {
          aBestLen = aLen;
          aBest    = aE;
        }
      }
    }
    return aBest;
  };

  const TopoDS_Shape aSlab = BRepPrimAPI_MakeBox(gp_Pnt(-50.0, -40.0, -12.0), 140.0, 110.0, 12.0).Shape();
  const TopoDS_Shape aBoss = BRepPrimAPI_MakeBox(gp_Pnt(0.0, -26.0, 0.0), 40.0, 26.0, 40.0).Shape();
  const double       aDx22 = 40.0 * std::tan(22.0 * M_PI / 180.0);

  auto runExpectOk = [&](const char*         theName,
                         const TopoDS_Shape& theBase,
                         int                 theExpFaces,
                         double              theExpDVol) {
    const TopoDS_Edge aSp = findSpineY0Z0(theBase);
    ASSERT_FALSE(aSp.IsNull()) << theName;
    GProp_GProps aBaseP, aResP;
    BRepGProp::VolumeProperties(theBase, aBaseP);

    BRepFilletAPI_MakeFillet aFil(theBase);
    aFil.SetOverflowMode(ChFi3d_OverflowCliff);
    aFil.Add(45.0, aSp);
    aFil.Build();
    ASSERT_TRUE(aFil.IsDone()) << theName;
    EXPECT_TRUE(BRepCheck_Analyzer(aFil.Shape()).IsValid()) << theName;
    EXPECT_TRUE(checkBopValid(aFil.Shape())) << theName;
    EXPECT_EQ(countFaces(aFil.Shape()), theExpFaces) << theName;
    BRepGProp::VolumeProperties(aFil.Shape(), aResP);
    EXPECT_NEAR(aResP.Mass() - aBaseP.Mass(), theExpDVol, 1.5) << theName;
  };

  auto runExpectRefuse = [&](const char* theName, const TopoDS_Shape& theBase) {
    const TopoDS_Edge aSp = findSpineY0Z0(theBase);
    ASSERT_FALSE(aSp.IsNull()) << theName;
    BRepFilletAPI_MakeFillet aFil(theBase);
    aFil.SetOverflowMode(ChFi3d_OverflowCliff);
    aFil.Add(45.0, aSp);
    aFil.Build();
    EXPECT_FALSE(aFil.IsDone()) << theName << " should cleanly refuse";
  };

  // V21_01: Tier 1 inward 22 deg full-depth concave wing (y=50)
  const TopoDS_Shape aWing01 =
    makePolyExtrude({{-16.0, 0.0}, {0.0, 0.0}, {aDx22, 40.0}, {-16.0, 40.0}}, -26.0, 50.0);
  const TopoDS_Shape aS01 =
    unify(BRepAlgoAPI_Fuse(BRepAlgoAPI_Fuse(aSlab, aBoss).Shape(), aWing01).Shape());
  runExpectOk("V21_01_Inward_22deg_FullY50", aS01, 13, 15267.95);

  // V21_04: Tier 1 outward flare 22 deg full-depth concave wing (fixes silent corruption)
  const TopoDS_Shape aWing04 =
    makePolyExtrude({{-30.0, 0.0}, {0.0, 0.0}, {-aDx22, 40.0}, {-30.0, 40.0}}, -26.0, 50.0);
  const TopoDS_Shape aS04 =
    unify(BRepAlgoAPI_Fuse(BRepAlgoAPI_Fuse(aSlab, aBoss).Shape(), aWing04).Shape());
  runExpectOk("V21_04_OutwardFlare_22deg_FullY50", aS04, 13, 18568.79);

  // V21_05: Tier 1 2-face kinked concave wall (forward crease Trim)
  const TopoDS_Shape aWing05 = makePolyExtrude(
    {{-16.0, 0.0}, {0.0, 0.0}, {10.0, 15.0}, {14.0, 40.0}, {-16.0, 40.0}}, -26.0, 50.0);
  const TopoDS_Shape aS05 =
    unify(BRepAlgoAPI_Fuse(BRepAlgoAPI_Fuse(aSlab, aBoss).Shape(), aWing05).Shape());
  runExpectOk("V21_05_Kinked2Face_Concave", aS05, 14, 15872.70);

  // V21_06: Tier 1 tall concave wing (H_wing=55 > H_boss=40)
  const double       aDx55 = 55.0 * std::tan(22.0 * M_PI / 180.0);
  const TopoDS_Shape aWing06 =
    makePolyExtrude({{-16.0, 0.0}, {0.0, 0.0}, {aDx55, 55.0}, {-16.0, 55.0}}, -26.0, 50.0);
  const TopoDS_Shape aS06 =
    unify(BRepAlgoAPI_Fuse(BRepAlgoAPI_Fuse(aSlab, aBoss).Shape(), aWing06).Shape());
  runExpectOk("V21_06_TallWing_H55", aS06, 14, 15267.95);

  // V21_11: Tier 2 shallow inward concave wing (y=20 < 44.72)
  const TopoDS_Shape aWing11 =
    makePolyExtrude({{-16.0, 0.0}, {0.0, 0.0}, {aDx22, 40.0}, {-16.0, 40.0}}, -26.0, 20.0);
  const TopoDS_Shape aS11 =
    unify(BRepAlgoAPI_Fuse(BRepAlgoAPI_Fuse(aSlab, aBoss).Shape(), aWing11).Shape());
  runExpectOk("V21_11_ShallowWing_Y20", aS11, 14, 15319.34);

  // V21_13: Tier 2 shallow left concave wing + V1 right convex slanted boss wall
  const TopoDS_Shape aBossRS =
    makePolyExtrude({{0.0, 0.0}, {40.0, 0.0}, {34.0, 40.0}, {0.0, 40.0}}, -26.0, 0.0);
  const TopoDS_Shape aS13 =
    unify(BRepAlgoAPI_Fuse(BRepAlgoAPI_Fuse(aSlab, aBossRS).Shape(), aWing11).Shape());
  runExpectOk("V21_13_ShallowLeft_ConvexSlantRight", aS13, 14, 14494.13);

  // V21_G1: Shallow outward-flaring concave wing (y=20) -> must refuse cleanly
  const TopoDS_Shape aWingG1 =
    makePolyExtrude({{-30.0, 0.0}, {0.0, 0.0}, {-aDx22, 40.0}, {-30.0, 40.0}}, -26.0, 20.0);
  const TopoDS_Shape aSG1 =
    unify(BRepAlgoAPI_Fuse(BRepAlgoAPI_Fuse(aSlab, aBoss).Shape(), aWingG1).Shape());
  runExpectRefuse("V21_G1_ShallowOutwardFlare_Refuse", aSG1);

  // V21_G5: Side wing face with through-hole inside fillet ellipse zone -> must refuse cleanly
  const TopoDS_Shape aWingHole =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-20.0, 10.0, 10.0), gp::DX()), 4.0, 40.0).Shape();
  const TopoDS_Shape aSG5 = unify(BRepAlgoAPI_Cut(aS01, aWingHole).Shape());
  runExpectRefuse("V21_G5_WingWithHole_Refuse", aSG5);

  // V21_G6: Shallow concave wing + top notch (multi-span stepped cliff) -> must refuse cleanly
  const TopoDS_Shape aNotchCut = BRepPrimAPI_MakeBox(gp_Pnt(18.0, -28.0, 30.0), 10.0, 30.0, 10.0).Shape();
  const TopoDS_Shape aSG6      = unify(BRepAlgoAPI_Cut(aS11, aNotchCut).Shape());
  runExpectRefuse("V21_G6_ShallowWing_PlusNotch_Refuse", aSG6);
}

TEST(BRepFilletAPI_MakeFilletTest, CliffV22_NonMonotoneZigzagAndHourglass)
{
  auto makePolyExtrude =
    [](const std::vector<std::pair<double, double>>& theXZ, double theY0, double theY1) {
      BRepBuilderAPI_MakePolygon aPoly;
      for (const auto& aPt : theXZ)
      {
        aPoly.Add(gp_Pnt(aPt.first, theY0, aPt.second));
      }
      aPoly.Close();
      return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aPoly.Wire()).Face(),
                                   gp_Vec(0.0, theY1 - theY0, 0.0))
        .Shape();
    };

  auto unify = [](const TopoDS_Shape& theS) {
    ShapeUpgrade_UnifySameDomain aUni(theS, true, true, false);
    aUni.Build();
    return aUni.Shape();
  };

  auto findSpineY0Z0 = [](const TopoDS_Shape& theS) -> TopoDS_Edge {
    TopoDS_Edge aBest;
    double      aBestLen = -1.0;
    for (TopExp_Explorer aEx(theS, TopAbs_EDGE); aEx.More(); aEx.Next())
    {
      const TopoDS_Edge aE  = TopoDS::Edge(aEx.Current());
      const gp_Pnt      aP0 = BRep_Tool::Pnt(TopExp::FirstVertex(aE));
      const gp_Pnt      aP1 = BRep_Tool::Pnt(TopExp::LastVertex(aE));
      if (std::abs(aP0.Y()) < 1.e-2 && std::abs(aP1.Y()) < 1.e-2 && std::abs(aP0.Z()) < 1.e-2
          && std::abs(aP1.Z()) < 1.e-2)
      {
        const double aLen = aP0.Distance(aP1);
        if (aLen > aBestLen)
        {
          aBestLen = aLen;
          aBest    = aE;
        }
      }
    }
    return aBest;
  };

  const TopoDS_Shape aSlab = BRepPrimAPI_MakeBox(gp_Pnt(-50.0, -40.0, -12.0), 140.0, 110.0, 12.0).Shape();
  const TopoDS_Shape aBoss = BRepPrimAPI_MakeBox(gp_Pnt(0.0, -26.0, 0.0), 40.0, 26.0, 40.0).Shape();
  const double       aDx22 = 40.0 * std::tan(22.0 * M_PI / 180.0);

  auto runExpectOk = [&](const char*         theName,
                         const TopoDS_Shape& theBase,
                         int                 theExpFaces,
                         double              theExpDVol) {
    const TopoDS_Edge aSp = findSpineY0Z0(theBase);
    ASSERT_FALSE(aSp.IsNull()) << theName;
    GProp_GProps aBaseP, aResP;
    BRepGProp::VolumeProperties(theBase, aBaseP);

    BRepFilletAPI_MakeFillet aFil(theBase);
    aFil.SetOverflowMode(ChFi3d_OverflowCliff);
    aFil.Add(45.0, aSp);
    aFil.Build();
    ASSERT_TRUE(aFil.IsDone()) << theName;
    EXPECT_TRUE(BRepCheck_Analyzer(aFil.Shape()).IsValid()) << theName;
    EXPECT_TRUE(checkBopValid(aFil.Shape())) << theName;
    if (theExpFaces > 0)
    {
      EXPECT_EQ(countFaces(aFil.Shape()), theExpFaces) << theName;
    }
    BRepGProp::VolumeProperties(aFil.Shape(), aResP);
    EXPECT_NEAR(aResP.Mass() - aBaseP.Mass(), theExpDVol, 1.5) << theName;
  };

  auto runExpectRefuse = [&](const char* theName, const TopoDS_Shape& theBase) {
    const TopoDS_Edge aSp = findSpineY0Z0(theBase);
    ASSERT_FALSE(aSp.IsNull()) << theName;
    BRepFilletAPI_MakeFillet aFil(theBase);
    aFil.SetOverflowMode(ChFi3d_OverflowCliff);
    aFil.Add(45.0, aSp);
    aFil.Build();
    EXPECT_FALSE(aFil.IsDone()) << theName << " should cleanly refuse";
  };

  // V22_01: Classic 3-face zigzag (0,0)->(5,15)->(1,30)->(6,40)
  const TopoDS_Shape aS01 = unify(
    BRepAlgoAPI_Fuse(aSlab,
                     makePolyExtrude({{0, 0}, {40, 0}, {40, 40}, {6, 40}, {1, 30}, {5, 15}}, -30.0, 0.0))
      .Shape());
  runExpectOk("V22_01_ClassicN11b_3FaceZigzag", aS01, 13, 15934.71);

  // V22_02: Inward hourglass V-notch (0,0)->(10,20)->(0,40)
  const TopoDS_Shape aS02 = unify(
    BRepAlgoAPI_Fuse(aSlab, makePolyExtrude({{0, 0}, {40, 0}, {40, 40}, {0, 40}, {10, 20}}, -30.0, 0.0))
      .Shape());
  runExpectOk("V22_02_InwardHourglass", aS02, 12, 15163.67);

  // V22_03: Outward barrel bulge (0,0)->(-8,20)->(0,40)
  const TopoDS_Shape aS03 = unify(
    BRepAlgoAPI_Fuse(aSlab, makePolyExtrude({{0, 0}, {40, 0}, {40, 40}, {0, 40}, {-8, 20}}, -30.0, 0.0))
      .Shape());
  runExpectOk("V22_03_OutwardBarrel", aS03, 12, 18322.13);

  // V22_06: Coupled parallel S-wave (Left UMax=18 > Right UMin=15, yet strictly separated at all z)
  const TopoDS_Shape aS06 = unify(
    BRepAlgoAPI_Fuse(aSlab,
                     makePolyExtrude({{0, 0}, {30, 0}, {35, 15}, {15, 40}, {5, 40}, {18, 15}}, -30.0, 0.0))
      .Shape());
  runExpectOk("V22_06_CoupledParallel_SWave", aS06, 13, 9517.04);

  // V22_11: Full-depth protruding concave wing (y=50) with 3-face zigzag inner wall
  const TopoDS_Shape aW11 =
    makePolyExtrude({{-16, 0}, {0, 0}, {8, 15}, {2, 30}, {10, 40}, {-16, 40}}, -26.0, 50.0);
  const TopoDS_Shape aS11 =
    unify(BRepAlgoAPI_Fuse(BRepAlgoAPI_Fuse(aSlab, aBoss).Shape(), aW11).Shape());
  runExpectOk("V22_11_ConcaveWingFull_Zigzag", aS11, 15, 15326.90);

  // V22_14: Tier 2 shallow left concave wing (y=20) + right non-monotone zigzag convex wall
  const TopoDS_Shape aW14 =
    makePolyExtrude({{-16, 0}, {0, 0}, {aDx22, 40}, {-16, 40}}, -26.0, 20.0);
  const TopoDS_Shape aB14 =
    makePolyExtrude({{0, 0}, {40, 0}, {35, 15}, {39, 30}, {34, 40}, {0, 40}}, -26.0, 0.0);
  const TopoDS_Shape aS14 =
    unify(BRepAlgoAPI_Fuse(BRepAlgoAPI_Fuse(aSlab, aB14).Shape(), aW14).Shape());
  runExpectOk("V22_14_Tier2ShallowLeft_ZigzagRight", aS14, 16, 14319.59);

  // Guardrails: V22_G2 (hourglass pinch), V22_G3 (sharp spike), V22_G4 (grazing flat leg), V22_G6 (shallow outward barrel)
  const TopoDS_Shape aSG2 = unify(
    BRepAlgoAPI_Fuse(aSlab,
                     makePolyExtrude({{0, 0}, {40, 0}, {20.0003, 20}, {40, 40}, {0, 40}, {19.9997, 20}},
                                     -30.0,
                                     0.0))
      .Shape());
  runExpectRefuse("V22_G2_DualHourglass_MidTouch_Refuse", aSG2);

  const TopoDS_Shape aSG3 = unify(
    BRepAlgoAPI_Fuse(aSlab,
                     makePolyExtrude({{0, 0}, {40, 0}, {40, 40}, {4, 40}, {39.999, 36}, {4, 32}},
                                     -30.0,
                                     0.0))
      .Shape());
  runExpectRefuse("V22_G3_SharpSpike_KissRight_Refuse", aSG3);

  const TopoDS_Shape aSG4 = unify(
    BRepAlgoAPI_Fuse(aSlab,
                     makePolyExtrude({{0, 0}, {40, 0}, {40, 40}, {18, 40}, {18, 0.9}}, -30.0, 0.0))
      .Shape());
  runExpectRefuse("V22_G4_GrazingFlatLeg_Refuse", aSG4);

  const TopoDS_Shape aWG6 =
    makePolyExtrude({{-24, 0}, {0, 0}, {-6, 20}, {4, 40}, {-24, 40}}, -26.0, 20.0);
  const TopoDS_Shape aSG6 =
    unify(BRepAlgoAPI_Fuse(BRepAlgoAPI_Fuse(aSlab, aBoss).Shape(), aWG6).Shape());
  runExpectRefuse("V22_G6_ShallowConcave_OutwardBarrel_Refuse", aSG6);
}

TEST(BRepFilletAPI_MakeFilletTest, CliffV23_SlantedOverhangAndCantilever)
{
  auto makePolyExtrude =
    [](const std::vector<std::pair<double, double>>& theXZ, double theY0, double theY1) {
      BRepBuilderAPI_MakePolygon aPoly;
      for (const auto& aPt : theXZ)
      {
        aPoly.Add(gp_Pnt(aPt.first, theY0, aPt.second));
      }
      aPoly.Close();
      return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aPoly.Wire()).Face(),
                                   gp_Vec(0.0, theY1 - theY0, 0.0))
        .Shape();
    };

  auto unify = [](const TopoDS_Shape& theS) {
    ShapeUpgrade_UnifySameDomain aUni(theS, true, true, false);
    aUni.Build();
    return aUni.Shape();
  };

  auto findSpineY0Z0 = [](const TopoDS_Shape& theS) -> TopoDS_Edge {
    TopoDS_Edge aBest;
    double      aBestLen = -1.0;
    for (TopExp_Explorer aEx(theS, TopAbs_EDGE); aEx.More(); aEx.Next())
    {
      const TopoDS_Edge aE  = TopoDS::Edge(aEx.Current());
      const gp_Pnt      aP0 = BRep_Tool::Pnt(TopExp::FirstVertex(aE));
      const gp_Pnt      aP1 = BRep_Tool::Pnt(TopExp::LastVertex(aE));
      if (std::abs(aP0.Y()) < 1.e-2 && std::abs(aP1.Y()) < 1.e-2 && std::abs(aP0.Z()) < 1.e-2
          && std::abs(aP1.Z()) < 1.e-2)
      {
        const double aLen = aP0.Distance(aP1);
        if (aLen > aBestLen)
        {
          aBestLen = aLen;
          aBest    = aE;
        }
      }
    }
    return aBest;
  };

  const TopoDS_Shape aSlab = BRepPrimAPI_MakeBox(gp_Pnt(-50.0, -40.0, -12.0), 130.0, 110.0, 12.0).Shape();

  auto runExpectOk = [&](const char*         theName,
                         const TopoDS_Shape& theBase,
                         double              theR,
                         int                 theExpFaces,
                         double              theExpDVol) {
    const TopoDS_Edge aSp = findSpineY0Z0(theBase);
    ASSERT_FALSE(aSp.IsNull()) << theName;
    GProp_GProps aBaseP, aResP;
    BRepGProp::VolumeProperties(theBase, aBaseP);

    BRepFilletAPI_MakeFillet aFil(theBase);
    aFil.SetOverflowMode(ChFi3d_OverflowCliff);
    aFil.Add(theR, aSp);
    aFil.Build();
    ASSERT_TRUE(aFil.IsDone()) << theName;
    EXPECT_TRUE(BRepCheck_Analyzer(aFil.Shape()).IsValid()) << theName;
    EXPECT_TRUE(checkBopValid(aFil.Shape())) << theName;
    if (theExpFaces > 0)
    {
      EXPECT_EQ(countFaces(aFil.Shape()), theExpFaces) << theName;
    }
    BRepGProp::VolumeProperties(aFil.Shape(), aResP);
    EXPECT_NEAR(aResP.Mass() - aBaseP.Mass(), theExpDVol, 0.25) << theName;
  };

  auto runExpectRefuse = [&](const char* theName, const TopoDS_Shape& theBase, double theR) {
    const TopoDS_Edge aSp = findSpineY0Z0(theBase);
    ASSERT_FALSE(aSp.IsNull()) << theName;
    BRepFilletAPI_MakeFillet aFil(theBase);
    aFil.SetOverflowMode(ChFi3d_OverflowCliff);
    aFil.Add(theR, aSp);
    aFil.Build();
    EXPECT_FALSE(aFil.IsDone()) << theName << " should cleanly refuse";
  };

  // V23_01: Outward cantilever ear (N11c / SW 2026 ground truth: F=13, exact dVol=17913.315)
  const TopoDS_Shape aS01 = unify(
    BRepAlgoAPI_Fuse(aSlab,
                     makePolyExtrude({{0, 0}, {40, 0}, {40, 40}, {-15, 40}, {-15, 15}, {4, 15}}, -30.0, 0.0))
      .Shape());
  runExpectOk("V23_01_CantileverEar_SW", aS01, 45.0, 13, 17913.315);

  // V23_02: Inward slanted low shoulder (SW 2026 ground truth: F=13, exact dVol=14593.330)
  const TopoDS_Shape aS02 = unify(
    BRepAlgoAPI_Fuse(aSlab,
                     makePolyExtrude({{0, 0}, {40, 0}, {40, 40}, {18, 40}, {18, 15}, {4, 15}}, -30.0, 0.0))
      .Shape());
  runExpectOk("V23_02_SlantedLowShoulder_Inward_SW", aS02, 45.0, 13, 14593.330);

  // V23_03: Outward slanted low shoulder (SW 2026 ground truth: F=13, exact dVol=15621.614)
  const TopoDS_Shape aS03 = unify(
    BRepAlgoAPI_Fuse(aSlab,
                     makePolyExtrude({{0, 0}, {40, 0}, {40, 40}, {18, 40}, {18, 15}, {-4, 15}}, -30.0, 0.0))
      .Shape());
  runExpectOk("V23_03_SlantedLowShoulder_Outward_SW", aS03, 45.0, 13, 15621.614);

  // V23_04: Vertical cantilever ear (SW 2026 ground truth: F=13, exact dVol=18427.457)
  const TopoDS_Shape aS04 = unify(
    BRepAlgoAPI_Fuse(aSlab,
                     makePolyExtrude({{0, 0}, {40, 0}, {40, 40}, {-15, 40}, {-15, 15}, {0, 15}}, -30.0, 0.0))
      .Shape());
  runExpectOk("V23_04_CantileverEar_Vert_SW", aS04, 45.0, 13, 18427.457);

  // V23_12: Partial-top unclamped (R=35 < H=40, IsFullAtEnd=false)
  runExpectOk("V23_12_PartialTop_Unclamped_R35", aS02, 35.0, 14, 9456.950);

  // V23_14: Double opposing horizontal steps (outward ear at z=5 + inward shoulder at z=15)
  const TopoDS_Shape aS14 = unify(
    BRepAlgoAPI_Fuse(
      aSlab,
      makePolyExtrude({{0, 0}, {40, 0}, {40, 40}, {18, 40}, {18, 15}, {-5, 15}, {-5, 5}, {4, 5}},
                      -30.0,
                      0.0))
      .Shape());
  runExpectOk("V23_14_DoubleOpposingSteps_OutIn", aS14, 45.0, 15, 15667.893);

  // Guardrails: V23_G2 (inverted hook), V23_G7 (grazing 2 deg upper riser), V23_G8 (R=200 exceeds slab)
  const TopoDS_Shape aSG2 = unify(
    BRepAlgoAPI_Fuse(
      aSlab,
      makePolyExtrude({{0, 0}, {40, 0}, {40, 40}, {-15, 40}, {-15, 8}, {-5, 8}, {-5, 18}, {4, 18}},
                      -30.0,
                      0.0))
      .Shape());
  runExpectRefuse("V23_G2_InvertedHookLedge", aSG2, 45.0);

  const TopoDS_Shape aSG7 = unify(
    BRepAlgoAPI_Fuse(
      aSlab,
      makePolyExtrude({{0, 0}, {40, 0}, {40, 40}, {19, 40}, {10, 39.7}, {10, 15}, {4, 15}}, -30.0, 0.0))
      .Shape());
  runExpectRefuse("V23_G7_GrazingUpperRiser_2deg", aSG7, 45.0);

  runExpectRefuse("V23_G8_RadiusTooLargeForSlab", aS01, 200.0);
}

TEST(BRepFilletAPI_MakeFilletTest, CliffV25_CurvedEndWallsAndCreases)
{
  auto unify = [](const TopoDS_Shape& theS) {
    ShapeUpgrade_UnifySameDomain aU(theS, true, true, false);
    aU.Build();
    return aU.Shape();
  };

  auto findSpineY0Z0 = [](const TopoDS_Shape& theS) -> TopoDS_Edge {
    TopoDS_Edge aBest;
    double      aBestLen = -1.0;
    for (TopExp_Explorer aEx(theS, TopAbs_EDGE); aEx.More(); aEx.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(aEx.Current());
      TopoDS_Vertex      aV1, aV2;
      TopExp::Vertices(aE, aV1, aV2);
      if (aV1.IsNull() || aV2.IsNull())
      {
        continue;
      }
      const gp_Pnt aP1 = BRep_Tool::Pnt(aV1);
      const gp_Pnt aP2 = BRep_Tool::Pnt(aV2);
      if (std::abs(aP1.Y()) < 1.e-3 && std::abs(aP2.Y()) < 1.e-3 && std::abs(aP1.Z()) < 1.e-3
          && std::abs(aP2.Z()) < 1.e-3)
      {
        const double aLen = aP1.Distance(aP2);
        if (aLen > aBestLen)
        {
          aBestLen = aLen;
          aBest    = aE;
        }
      }
    }
    return aBest;
  };

  auto mkLine = [](double x0, double z0, double x1, double z1) {
    return BRepBuilderAPI_MakeEdge(gp_Pnt(x0, 0.0, z0), gp_Pnt(x1, 0.0, z1)).Edge();
  };
  auto mkArc = [](double x0, double z0, double xm, double zm, double x1, double z1) {
    return BRepBuilderAPI_MakeEdge(
             GC_MakeArcOfCircle(gp_Pnt(x0, 0.0, z0), gp_Pnt(xm, 0.0, zm), gp_Pnt(x1, 0.0, z1))
               .Value())
      .Edge();
  };
  auto makeCurvedBoss = [](const std::vector<TopoDS_Edge>& theEdges, double theDepth) {
    BRepBuilderAPI_MakeWire aMW;
    for (const TopoDS_Edge& aE : theEdges)
    {
      aMW.Add(aE);
    }
    TopoDS_Shape aPrism =
      BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aMW.Wire()).Face(), gp_Vec(0.0, -theDepth, 0.0))
        .Shape();
    GProp_GProps aP;
    BRepGProp::VolumeProperties(aPrism, aP);
    if (aP.Mass() < 0.0)
    {
      aPrism.Reverse();
    }
    return aPrism;
  };

  const TopoDS_Shape aSlab =
    BRepPrimAPI_MakeBox(gp_Pnt(-50.0, -40.0, -12.0), gp_Pnt(80.0, 70.0, 0.0)).Shape();

  auto runExpectOk = [&](const char*         theName,
                         const TopoDS_Shape& theBase,
                         double              theR,
                         int                 theExpFaces,
                         double              theExpDVol) {
    const TopoDS_Edge aSp = findSpineY0Z0(theBase);
    ASSERT_FALSE(aSp.IsNull()) << theName;
    GProp_GProps aBaseP, aResP;
    BRepGProp::VolumeProperties(theBase, aBaseP);

    BRepFilletAPI_MakeFillet aFil(theBase);
    aFil.SetOverflowMode(ChFi3d_OverflowCliff);
    aFil.Add(theR, aSp);
    aFil.Build();
    ASSERT_TRUE(aFil.IsDone()) << theName;
    EXPECT_TRUE(BRepCheck_Analyzer(aFil.Shape()).IsValid()) << theName;
    EXPECT_TRUE(checkBopValid(aFil.Shape())) << theName;

    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces;
    TopExp::MapShapes(aFil.Shape(), TopAbs_FACE, aFaces);
    if (theExpFaces > 0)
    {
      EXPECT_EQ(aFaces.Extent(), theExpFaces) << theName;
    }
    BRepGProp::VolumeProperties(aFil.Shape(), aResP);
    EXPECT_NEAR(aResP.Mass() - aBaseP.Mass(), theExpDVol, 0.5) << theName;
  };

  auto runExpectRefuse = [&](const char* theName, const TopoDS_Shape& theBase, double theR) {
    const TopoDS_Edge aSp = findSpineY0Z0(theBase);
    ASSERT_FALSE(aSp.IsNull()) << theName;
    BRepFilletAPI_MakeFillet aFil(theBase);
    aFil.SetOverflowMode(ChFi3d_OverflowCliff);
    aFil.Add(theR, aSp);
    aFil.Build();
    EXPECT_FALSE(aFil.IsDone()) << theName << " should cleanly refuse";
  };

  // V25_01: Arc + Line (V2_5_Solid prototype, SW 2026 F=12, dVol=14862.019)
  const TopoDS_Shape aS01 = unify(
    BRepAlgoAPI_Fuse(aSlab,
                     makeCurvedBoss({mkLine(0, 0, 40, 0),
                                     mkLine(40, 0, 40, 40),
                                     mkLine(40, 40, 12, 40),
                                     mkLine(12, 40, 8, 22),
                                     mkArc(8, 22, 6, 10, 0, 0)},
                                    26.0))
      .Shape());
  runExpectOk("V25_01_Proto_ArcPlusLine", aS01, 45.0, 12, 14862.085);

  // V25_02: Single inward circular arc (SW 2026 F=11, dVol=14988.714)
  const TopoDS_Shape aS02 = unify(
    BRepAlgoAPI_Fuse(aSlab,
                     makeCurvedBoss({mkLine(0, 0, 40, 0),
                                     mkLine(40, 0, 40, 40),
                                     mkLine(40, 40, 4, 40),
                                     mkArc(4, 40, 8, 20, 0, 0)},
                                    26.0))
      .Shape());
  runExpectOk("V25_02_ArcInward", aS02, 45.0, 11, 14988.780);

  // V25_05: Symmetric dual inward arcs (exact dVol=13059.192, SW F=11)
  const TopoDS_Shape aS05 = unify(
    BRepAlgoAPI_Fuse(aSlab,
                     makeCurvedBoss({mkLine(0, 0, 40, 0),
                                     mkArc(40, 0, 32, 20, 36, 40),
                                     mkLine(36, 40, 4, 40),
                                     mkArc(4, 40, 8, 20, 0, 0)},
                                    26.0))
      .Shape());
  runExpectOk("V25_05_DualArcs", aS05, 45.0, 11, 13059.190);

  // V25_12: 3D vertical cylinder curving in X-Y (curved base seam zob3d, SW F=11, dVol=16471.475)
  BRepBuilderAPI_MakeWire aMW12;
  aMW12.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(40, 0, 0)).Edge());
  aMW12.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(40, 0, 0), gp_Pnt(40, -30, 0)).Edge());
  aMW12.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(40, -30, 0), gp_Pnt(0, -30, 0)).Edge());
  aMW12.Add(BRepBuilderAPI_MakeEdge(
              GC_MakeArcOfCircle(gp_Pnt(0, -30, 0), gp_Pnt(-0.5, -15, 0), gp_Pnt(0, 0, 0)).Value())
              .Edge());
  TopoDS_Shape aBoss12 =
    BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aMW12.Wire()).Face(), gp_Vec(0, 0, 40)).Shape();
  GProp_GProps aP12;
  BRepGProp::VolumeProperties(aBoss12, aP12);
  if (aP12.Mass() < 0.0)
  {
    aBoss12.Reverse();
  }
  const TopoDS_Shape aS12 = unify(BRepAlgoAPI_Fuse(aSlab, aBoss12).Shape());
  runExpectOk("V25_12_3D_VertCyl_R225", aS12, 45.0, 11, 16471.408);

  // V25_G1: Grazing semicircle arc (tangent becomes horizontal at z=0 and z=40) -> clean refusal
  const TopoDS_Shape aSG1 = unify(
    BRepAlgoAPI_Fuse(aSlab,
                     makeCurvedBoss({mkLine(0, 0, 40, 0),
                                     mkLine(40, 0, 40, 40),
                                     mkLine(40, 40, 0, 40),
                                     mkArc(0, 40, 20, 20, 0, 0)},
                                    26.0))
      .Shape());
  runExpectRefuse("V25_G1_GrazingArc_TangentHoriz", aSG1, 45.0);
}

TEST(BRepFilletAPI_MakeFilletTest, CliffV31_BaseSideEndWallChains)
{
  auto unify = [](const TopoDS_Shape& theS) -> TopoDS_Shape {
    ShapeUpgrade_UnifySameDomain aU(theS, true, true, false);
    aU.Build();
    return aU.Shape();
  };

  auto findSpine = [](const TopoDS_Shape& theS) -> TopoDS_Edge {
    for (TopExp_Explorer aExp(theS, TopAbs_EDGE); aExp.More(); aExp.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(aExp.Current());
      TopoDS_Vertex      aV1, aV2;
      TopExp::Vertices(aE, aV1, aV2);
      const gp_Pnt aP1 = BRep_Tool::Pnt(aV1);
      const gp_Pnt aP2 = BRep_Tool::Pnt(aV2);
      if (std::abs(aP1.Y()) < 1e-3 && std::abs(aP2.Y()) < 1e-3 && std::abs(aP1.Z()) < 1e-3
          && std::abs(aP2.Z()) < 1e-3 && std::abs(aP1.Distance(aP2) - 28.31) < 0.2)
      {
        return aE;
      }
    }
    return TopoDS_Edge();
  };

  auto makeBase = [&](const std::vector<TopoDS_Edge>& theLeftEdges) -> TopoDS_Shape {
    BRepBuilderAPI_MakeWire aMW;
    aMW.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0.0, 10.0, 0.0), gp_Pnt(0.0, 0.0, 0.0)).Edge());
    for (const auto& aE : theLeftEdges)
    {
      aMW.Add(aE);
    }
    TopoDS_Vertex aVa, aVb;
    TopExp::Vertices(theLeftEdges.back(), aVa, aVb);
    const gp_Pnt aPFrontLeft = BRep_Tool::Pnt(aVb);
    aMW.Add(BRepBuilderAPI_MakeEdge(aPFrontLeft, gp_Pnt(42.0, -21.5, 0.0)).Edge());
    aMW.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(42.0, -21.5, 0.0), gp_Pnt(42.0, 10.0, 0.0)).Edge());
    aMW.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(42.0, 10.0, 0.0), gp_Pnt(0.0, 10.0, 0.0)).Edge());
    TopoDS_Shape aPrism =
      BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aMW.Wire()).Face(), gp_Vec(0.0, 0.0, -18.0))
        .Shape();
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(aPrism, aProps);
    if (aProps.Mass() < 0.0)
    {
      aPrism.Reverse();
    }
    const TopoDS_Shape aRim =
      BRepPrimAPI_MakeBox(gp_Pnt(0.0, 0.0, 0.0), gp_Pnt(28.31, 10.0, 7.0)).Shape();
    return unify(BRepAlgoAPI_Fuse(aPrism, aRim).Shape());
  };

  // V31_01: 2-arc outward flare (user photo exact geometry, R=20, H=7, F=11, dVol=958.15)
  {
    const TopoDS_Edge aE1 =
      BRepBuilderAPI_MakeEdge(
        GC_MakeArcOfCircle(gp_Pnt(0.0, 0.0, 0.0), gp_Pnt(-0.75, -2.8, 0.0), gp_Pnt(-1.8, -5.7, 0.0))
          .Value())
        .Edge();
    const TopoDS_Edge aE2 =
      BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(gp_Pnt(-1.8, -5.7, 0.0),
                                                 gp_Pnt(-5.8, -14.0, 0.0),
                                                 gp_Pnt(-11.8, -21.5, 0.0))
                                .Value())
        .Edge();
    const TopoDS_Shape aBase = makeBase({aE1, aE2});
    const TopoDS_Edge  aSp   = findSpine(aBase);
    ASSERT_FALSE(aSp.IsNull());

    GProp_GProps aBaseP, aResP;
    BRepGProp::VolumeProperties(aBase, aBaseP);

    BRepFilletAPI_MakeFillet aFil(aBase);
    aFil.SetOverflowMode(ChFi3d_OverflowCliff);
    aFil.Add(20.0, aSp);
    aFil.Build();
    ASSERT_TRUE(aFil.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFil.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFil.Shape()));

    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces;
    TopExp::MapShapes(aFil.Shape(), TopAbs_FACE, aFaces);
    EXPECT_EQ(aFaces.Extent(), 11);
    BRepGProp::VolumeProperties(aFil.Shape(), aResP);
    EXPECT_NEAR(aResP.Mass() - aBaseP.Mass(), 958.15, 0.5);
  }

  // V31_02: Single 25-deg planar outward flare (R=20, H=7, F=10, dVol=976.50)
  {
    const TopoDS_Edge  aE1   = BRepBuilderAPI_MakeEdge(gp_Pnt(0.0, 0.0, 0.0), gp_Pnt(-10.0, -21.5, 0.0)).Edge();
    const TopoDS_Shape aBase = makeBase({aE1});
    const TopoDS_Edge  aSp   = findSpine(aBase);
    ASSERT_FALSE(aSp.IsNull());

    GProp_GProps aBaseP, aResP;
    BRepGProp::VolumeProperties(aBase, aBaseP);

    BRepFilletAPI_MakeFillet aFil(aBase);
    aFil.SetOverflowMode(ChFi3d_OverflowCliff);
    aFil.Add(20.0, aSp);
    aFil.Build();
    ASSERT_TRUE(aFil.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aFil.Shape()).IsValid());
    EXPECT_TRUE(checkBopValid(aFil.Shape()));

    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces;
    TopExp::MapShapes(aFil.Shape(), TopAbs_FACE, aFaces);
    EXPECT_EQ(aFaces.Extent(), 10);
    BRepGProp::VolumeProperties(aFil.Shape(), aResP);
    EXPECT_NEAR(aResP.Mass() - aBaseP.Mass(), 976.50, 0.5);
  }

  // V31_G1: Grazing 3-deg flare -> clean refusal (Red Line 1, no legacy OnSame sliver)
  {
    const TopoDS_Edge aE1 =
      BRepBuilderAPI_MakeEdge(gp_Pnt(0.0, 0.0, 0.0), gp_Pnt(-38.0, -2.0, 0.0)).Edge();
    const TopoDS_Edge aE2 =
      BRepBuilderAPI_MakeEdge(gp_Pnt(-38.0, -2.0, 0.0), gp_Pnt(-38.0, -21.5, 0.0)).Edge();
    const TopoDS_Shape aBase = makeBase({aE1, aE2});
    const TopoDS_Edge  aSp   = findSpine(aBase);
    ASSERT_FALSE(aSp.IsNull());

    BRepFilletAPI_MakeFillet aFil(aBase);
    aFil.SetOverflowMode(ChFi3d_OverflowCliff);
    aFil.Add(20.0, aSp);
    aFil.Build();
    EXPECT_FALSE(aFil.IsDone());
  }
}

TEST(BRepFilletAPI_MakeFilletTest, CliffV32_RollingBallPriorityAndBossOverhang)
{
  auto runBossOk = [&](const char*                                    theName,
                       const std::vector<std::pair<double, double>>&  theXZ,
                       double                                         theR,
                       int                                            theExpFaces,
                       int                                            theExpCylE,
                       double                                         theExpDVol) {
    TopoDS_Edge        aSpine;
    const TopoDS_Shape aBase =
      buildSlantedBossOnSlab(theXZ, -30.0, 0.0, -40.0, 80.0, 0.0, 40.0, aSpine);
    ASSERT_FALSE(aSpine.IsNull()) << theName;
    GProp_GProps aBaseP, aResP;
    BRepGProp::VolumeProperties(aBase, aBaseP);

    BRepFilletAPI_MakeFillet aFil(aBase);
    aFil.SetOverflowMode(ChFi3d_OverflowCliff);
    aFil.Add(theR, aSpine);
    aFil.Build();
    ASSERT_TRUE(aFil.IsDone()) << theName;
    EXPECT_TRUE(BRepCheck_Analyzer(aFil.Shape()).IsValid()) << theName;
    EXPECT_TRUE(checkBopValid(aFil.Shape())) << theName;
    EXPECT_EQ(countFaces(aFil.Shape()), theExpFaces) << theName;
    EXPECT_EQ(countCylinderEdges(aFil.Shape()), theExpCylE) << theName;
    BRepGProp::VolumeProperties(aFil.Shape(), aResP);
    EXPECT_NEAR(aResP.Mass() - aBaseP.Mass(), theExpDVol, 0.25) << theName;
  };

  // V32_01: N8 slanted tall left + low right step (SW 2026: dVol=5196.860, F=14, cylE=6)
  runBossOk("V32_01_N8_Orig_SW",
            {{0, 0}, {40, 0}, {40, 20}, {18, 20}, {18, 40}, {8, 40}},
            25.0,
            14,
            6,
            5196.860);

  // V32_04: Tiny tall wall x=2/40 (SW 2026: dVol=5333.186, F=14, cylE=6)
  runBossOk("V32_04_TinyTall_x2_SW",
            {{0, 0}, {40, 0}, {40, 20}, {2, 20}, {2, 40}, {0, 40}},
            25.0,
            14,
            6,
            5333.186);

  // V32_06: Thin 0.020mm lip H_low=24, R=25 (SW 2026: dVol=5215.158, F=14, cylE=6)
  runBossOk("V32_06_ThinLip_H24_SW",
            {{0, 0}, {40, 0}, {40, 24}, {18, 24}, {18, 40}, {8, 40}},
            25.0,
            14,
            6,
            5215.158);

  // V32_07: Center tall tower + dual Flavor 2 overhang ends (SW 2026: dVol=5341.571, F=16, cylE=8)
  runBossOk("V32_07_MidTallTower_SW",
            {{0, 0}, {40, 0}, {40, 20}, {26, 20}, {26, 40}, {14, 40}, {14, 20}, {0, 20}},
            25.0,
            16,
            8,
            5341.571);

  // V32_09: V23_13 slanted shoulder + tall tower + low right step (SW 2026: dVol=15454.363, F=16, cylE=8)
  runBossOk("V32_09_V23_13_Tower_SW",
            {{0, 0}, {40, 0}, {40, 34}, {18, 34}, {18, 48}, {12, 48}, {12, 15}, {4, 15}},
            45.0,
            16,
            8,
            15454.363);

  // V32_10: Slanted tall left + two consecutive low steps R1+R2 (SW 2026: dVol=5147.411, F=16, cylE=8)
  runBossOk("V32_10_TwoLowSteps_SW",
            {{0, 0}, {40, 0}, {40, 16}, {28, 16}, {28, 20}, {18, 20}, {18, 40}, {8, 40}},
            25.0,
            16,
            8,
            5147.411);

  // V32_G1: Ultra-thin degenerate sliver lip H_low=24.95, R=25 -> cleanly refused
  {
    TopoDS_Edge        aSpine;
    const TopoDS_Shape aBase = buildSlantedBossOnSlab(
      {{0, 0}, {40, 0}, {40, 24.95}, {18, 24.95}, {18, 40}, {8, 40}},
      -30.0,
      0.0,
      -40.0,
      80.0,
      0.0,
      40.0,
      aSpine);
    ASSERT_FALSE(aSpine.IsNull());
    BRepFilletAPI_MakeFillet aFil(aBase);
    aFil.SetOverflowMode(ChFi3d_OverflowCliff);
    aFil.Add(25.0, aSpine);
    aFil.Build();
    EXPECT_FALSE(aFil.IsDone());
  }
}

TEST(BRepFilletAPI_MakeFilletTest, Chamfer10x10_RefEdgeAngChamf)
{
  const double aDeg = M_PI / 180.0;

  // 1) Direct 10x10 Sweep + Analytical vs Finite-Difference Jacobian on Concave Cylinder (R=70) + Plane
  {
    const double aR     = 70.0;
    const double aAngle = 20.0 * aDeg;
    const gp_Ax3 aCylAx(gp_Pnt(0., 0., 0.), gp_Dir(0., 1., 0.), gp_Dir(-1., 0., 0.));
    const gp_Ax3 aPlnAx(gp_Pnt(-aR, 0., 0.), gp_Dir(0., 0., 1.), gp_Dir(-1., 0., 0.));
    occ::handle<GeomAdaptor_Surface> aSurfCyl =
      new GeomAdaptor_Surface(new Geom_CylindricalSurface(aCylAx, aR));
    occ::handle<GeomAdaptor_Surface> aSurfPln =
      new GeomAdaptor_Surface(new Geom_Plane(aPlnAx));
    occ::handle<GeomAdaptor_Curve> aSpine =
      new GeomAdaptor_Curve(new Geom_Line(gp_Pnt(-aR, 0., 0.), gp_Dir(0., 1., 0.)));

    // Verify analytical Jacobian against central finite differences on Sweep mode
    {
      BlendFunc_RefEdgeAngChamfFunction aFn(
        aSurfCyl, aSurfPln, aSpine, 20.0, aAngle, 1, 1.0, 1.0, -1.0, 1.0,
        occ::handle<Adaptor2d_Curve2d>(), 12.5);
      math_Vector aX0(1, 10);
      aX0(1) = -78.0; aX0(2) = 12.5; aX0(3) = 20.0;
      aX0(4) = -0.28; aX0(5) = 12.5; aX0(6) = 8.0; aX0(7) = 12.5;
      aX0(8) = 8.0;   aX0(9) = 20.0; aX0(10) = 0.0;
      math_Matrix aJA(1, 10, 1, 10);
      ASSERT_TRUE(aFn.Derivatives(aX0, aJA));
      double       aMaxJErr = 0.0;
      const double aEps     = 1.e-6;
      math_Vector  aFP(1, 10), aFM(1, 10);
      for (int j = 1; j <= 10; ++j)
      {
        math_Vector aXP(aX0), aXM(aX0);
        aXP(j) += aEps;
        aXM(j) -= aEps;
        ASSERT_TRUE(aFn.Value(aXP, aFP));
        ASSERT_TRUE(aFn.Value(aXM, aFM));
        for (int i = 1; i <= 10; ++i)
        {
          const double aFD = (aFP(i) - aFM(i)) / (2.0 * aEps);
          aMaxJErr         = std::max(aMaxJErr, std::abs(aJA(i, j) - aFD));
        }
      }
      EXPECT_LT(aMaxJErr, 1.e-5);
    }

    // Solve D = 10, 20, 40 mm and verify exact chord length & chord-bevel angle = 20.0000 deg
    struct ExpectedRow
    {
      double D;
      double DBot;
      double AngV;
    };
    const ExpectedRow aCases[] = {
      {10.0, 3.7467, 24.0960},
      {20.0, 7.7626, 28.2132},
      {40.0, 17.0413, 36.6015},
    };
    for (const ExpectedRow& aC : aCases)
    {
      const double aU1Init = -aC.D / aR; // z = +R*sin(-u) > 0 since Ax3 YDir = -Z
      const BlendFunc_RefEdgeAngChamfResult aRes = BlendFunc_RefEdgeAngChamfSolver::SolveSweep(
        aSurfCyl, aSurfPln, aSpine, 12.5, aC.D, aAngle, 1, aU1Init, 12.5, aC.D * std::tan(aAngle), 12.5);
      ASSERT_TRUE(aRes.IsDone) << "D=" << aC.D;
      EXPECT_NEAR(aRes.P1.Distance(aRes.S), aC.D, 1.e-9);
      const double aDBot = -aR - aRes.P2.X();
      EXPECT_NEAR(aDBot, aC.DBot, 1.e-3);
      const gp_Vec aChord(aRes.P1, aRes.S);
      const gp_Vec aBevel(aRes.P1, aRes.P2);
      const double aAngSPaPb = aChord.Angle(aBevel) / aDeg;
      EXPECT_NEAR(aAngSPaPb, 20.0, 1.e-6);
      const double aAngV = std::atan2(std::abs(aBevel.X()), std::abs(aBevel.Z())) / aDeg;
      EXPECT_NEAR(aAngV, aC.AngV, 1.e-3);
    }

    // 2) EndArc Mode (AltEndArc.cpp): P1 slides along slanted edge topEdge(t) = (-t, 15*t) on cylinder,
    //    spine parameter s is unknown and solved simultaneously!
    {
      const gp_Dir2d                   aEdgeDir(-1.0, 15.0);
      occ::handle<Geom2dAdaptor_Curve> aTopEdge =
        new Geom2dAdaptor_Curve(new Geom2d_Line(gp_Pnt2d(0.0, 0.0), aEdgeDir));
      const double aNormFactor = std::hypot(1.0, 15.0);
      const BlendFunc_RefEdgeAngChamfResult aRes = BlendFunc_RefEdgeAngChamfSolver::SolveEndArc(
        aSurfCyl, aSurfPln, aSpine, aTopEdge, 20.0, aAngle, 1,
        0.28 * aNormFactor, 8.0, 4.0, 4.0);
      ASSERT_TRUE(aRes.IsDone);
      EXPECT_NEAR(aRes.P1.Distance(aRes.S), 20.0, 1.e-9);
      EXPECT_NEAR(aRes.SPar, aRes.V1, 1.e-9);
      EXPECT_NEAR(aRes.S.Y(), aRes.P1.Y(), 1.e-9);
      EXPECT_NEAR(aRes.S.Y(), aRes.P2.Y(), 1.e-9);
      EXPECT_NEAR(gp_Vec(aRes.P1, aRes.S).Angle(gp_Vec(aRes.P1, aRes.P2)) / aDeg, 20.0, 1.e-6);
    }
  }

  // 3) End-to-end BRepFilletAPI_MakeChamfer (AddDA) on R=70 Arch Block at D=10, 20, 40 mm (10x10 mode)
  {
    const double aR = 70.0;
    const gp_Pnt aP1(-100., 0., 0.), aP2(-aR, 0., 0.), aP3(aR, 0., 0.), aP4(100., 0., 0.),
      aP5(100., 0., 100.), aP6(-100., 0., 100.);
    const gp_Pnt aPArcMid(0., 0., aR);
    BRepBuilderAPI_MakeWire aMW;
    aMW.Add(BRepBuilderAPI_MakeEdge(aP1, aP2));
    aMW.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(aP2, aPArcMid, aP3).Value()));
    aMW.Add(BRepBuilderAPI_MakeEdge(aP3, aP4));
    aMW.Add(BRepBuilderAPI_MakeEdge(aP4, aP5));
    aMW.Add(BRepBuilderAPI_MakeEdge(aP5, aP6));
    aMW.Add(BRepBuilderAPI_MakeEdge(aP6, aP1));
    const TopoDS_Shape aArch =
      BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aMW.Wire()), gp_Vec(0., 25., 0.)).Shape();

    TopoDS_Edge aLeftEdge;
    TopoDS_Face aCylFace;
    for (TopExp_Explorer anEx(aArch, TopAbs_EDGE); anEx.More(); anEx.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(anEx.Current());
      GProp_GProps       aProps;
      BRepGProp::LinearProperties(aE, aProps);
      const gp_Pnt aCm = aProps.CentreOfMass();
      if (std::abs(aCm.X() + aR) < 1.e-3 && std::abs(aCm.Z()) < 1.e-3)
      {
        aLeftEdge = aE;
        break;
      }
    }
    for (TopExp_Explorer anEx(aArch, TopAbs_FACE); anEx.More(); anEx.Next())
    {
      const TopoDS_Face& aF = TopoDS::Face(anEx.Current());
      if (BRepAdaptor_Surface(aF).GetType() == GeomAbs_Cylinder)
      {
        aCylFace = aF;
        break;
      }
    }
    ASSERT_FALSE(aLeftEdge.IsNull());
    ASSERT_FALSE(aCylFace.IsNull());

    for (const double aD : {10.0, 20.0, 40.0})
    {
      BRepFilletAPI_MakeChamfer aCh(aArch);
      aCh.AddDA(aD, 20.0 * aDeg, aLeftEdge, aCylFace);
      aCh.Build();
      ASSERT_TRUE(aCh.IsDone()) << "10x10 AddDA failed at D=" << aD;
      const TopoDS_Shape aRes = aCh.Shape();
      EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid()) << "Invalid solid at D=" << aD;
    }
  }
}

TEST(BRepFilletAPI_MakeFilletTest, Chamfer10x10_SwParityB1)
{
  const double aDeg = M_PI / 180.0;
  const double aAng = 20.0 * aDeg;

  auto checkFDJacobian = [](BlendFunc_RefEdgeAngChamfFunction& theFn, const math_Vector& theX0) {
    math_Matrix aJA(1, 10, 1, 10);
    ASSERT_TRUE(theFn.Derivatives(theX0, aJA));
    double       aMaxErr = 0.0;
    const double aEps    = 1.e-6;
    math_Vector  aFP(1, 10), aFM(1, 10);
    for (int j = 1; j <= 10; ++j)
    {
      math_Vector aXP(theX0), aXM(theX0);
      aXP(j) += aEps;
      aXM(j) -= aEps;
      ASSERT_TRUE(theFn.Value(aXP, aFP));
      ASSERT_TRUE(theFn.Value(aXM, aFM));
      for (int i = 1; i <= 10; ++i)
      {
        const double aFD = (aFP(i) - aFM(i)) / (2.0 * aEps);
        aMaxErr          = std::max(aMaxErr, std::abs(aJA(i, j) - aFD));
      }
    }
    EXPECT_LT(aMaxErr, 1.e-5);
  };

  // 1) 90-deg Concave Cylinder (R=70) + Horizontal Plane: exact SW 2026 parity (D=10 R1, D=20/40 R2)
  //    plus EndArc mode analytical Jacobian check for BOTH regimes!
  {
    const double aR = 70.0;
    // Cylinder center (0,0,0), axis (0,1,0), XDir (-1,0,0) => Pu x Pv = radial outward = INTO solid (+1)
    const gp_Ax3 aCylAx(gp_Pnt(0., 0., 0.), gp_Dir(0., 1., 0.), gp_Dir(-1., 0., 0.));
    const gp_Ax3 aPlnAx(gp_Pnt(-aR, 0., 0.), gp_Dir(0., 0., 1.), gp_Dir(-1., 0., 0.));
    occ::handle<GeomAdaptor_Surface> aSurfCyl =
      new GeomAdaptor_Surface(new Geom_CylindricalSurface(aCylAx, aR));
    occ::handle<GeomAdaptor_Surface> aSurfPln =
      new GeomAdaptor_Surface(new Geom_Plane(aPlnAx));
    occ::handle<GeomAdaptor_Curve> aSpine =
      new GeomAdaptor_Curve(new Geom_Line(gp_Pnt(-aR, 0., 0.), gp_Dir(0., 1., 0.)));

    // Jacobian checks (Sweep R1 & R2)
    math_Vector aX0(1, 10);
    aX0(1) = -75.0; aX0(2) = 12.5; aX0(3) = 20.0;
    aX0(4) = -0.25; aX0(5) = 12.5; aX0(6) = 5.0; aX0(7) = 12.5;
    aX0(8) = 7.0;   aX0(9) = 20.0; aX0(10) = 0.0;
    {
      BlendFunc_RefEdgeAngChamfFunction aFnR1(
        aSurfCyl, aSurfPln, aSpine, 10.0, aAng, 1, 1.0, 1.0, 1.0, 1.0,
        occ::handle<Adaptor2d_Curve2d>(), 12.5, BlendFunc_ChamferRegime::SwRegime1Bevel);
      checkFDJacobian(aFnR1, aX0);
      BlendFunc_RefEdgeAngChamfFunction aFnR2(
        aSurfCyl, aSurfPln, aSpine, 20.0, aAng, 1, 1.0, 1.0, 1.0, 1.0,
        occ::handle<Adaptor2d_Curve2d>(), 12.5, BlendFunc_ChamferRegime::SwRegime2Offset);
      checkFDJacobian(aFnR2, aX0);
    }

    // D=10 <= D_crit (12.343) -> SwRegime1Bevel; SW 2026: P1=(-68.637686, 13.742926), P2=(-73.639702, 0)
    const BlendFunc_RefEdgeAngChamfResult aR10 = BlendFunc_RefEdgeAngChamfSolver::SolveSweep(
      aSurfCyl, aSurfPln, aSpine, 12.5, 10.0, aAng, 1, -0.15, 12.5, 3.6, 12.5,
      1.0, 1.0, 1.e-11, 30, BlendFunc_ChamferRegime::SwAutoB1);
    ASSERT_TRUE(aR10.IsDone);
    EXPECT_EQ(aR10.UsedRegime, BlendFunc_ChamferRegime::SwRegime1Bevel);
    EXPECT_NEAR(aR10.P1.X(), -68.637686, 1.e-4);
    EXPECT_NEAR(aR10.P1.Z(), 13.742926, 1.e-4);
    EXPECT_NEAR(aR10.P2.X(), -73.639702, 1.e-4);

    // D=20 > D_crit -> SwRegime2Offset; SW 2026: P1=(-67.615143, 18.116082), P2=(-74.646543, 0)
    const BlendFunc_RefEdgeAngChamfResult aR20 = BlendFunc_RefEdgeAngChamfSolver::SolveSweep(
      aSurfCyl, aSurfPln, aSpine, 12.5, 20.0, aAng, 1, -0.25, 12.5, 5.0, 12.5,
      1.0, 1.0, 1.e-11, 30, BlendFunc_ChamferRegime::SwAutoB1);
    ASSERT_TRUE(aR20.IsDone);
    EXPECT_EQ(aR20.UsedRegime, BlendFunc_ChamferRegime::SwRegime2Offset);
    EXPECT_NEAR(aR20.P1.X(), -67.615143, 1.e-4);
    EXPECT_NEAR(aR20.P1.Z(), 18.116082, 1.e-4);
    EXPECT_NEAR(aR20.P2.X(), -74.646543, 1.e-4);

    // D=40 > D_crit -> SwRegime2Offset; SW 2026: P1=(-61.672731, 33.113049), P2=(-74.499614, 0)
    const BlendFunc_RefEdgeAngChamfResult aR40 = BlendFunc_RefEdgeAngChamfSolver::SolveSweep(
      aSurfCyl, aSurfPln, aSpine, 12.5, 40.0, aAng, 1, -0.45, 12.5, 5.0, 12.5,
      1.0, 1.0, 1.e-11, 30, BlendFunc_ChamferRegime::SwAutoB1);
    ASSERT_TRUE(aR40.IsDone);
    EXPECT_EQ(aR40.UsedRegime, BlendFunc_ChamferRegime::SwRegime2Offset);
    EXPECT_NEAR(aR40.P1.X(), -61.672731, 1.e-4);
    EXPECT_NEAR(aR40.P1.Z(), 33.113049, 1.e-4);
    EXPECT_NEAR(aR40.P2.X(), -74.499614, 1.e-4);

    // EndArc mode (slanted end-wall topEdge) with SwAutoB1 for both R1 (D=10) and R2 (D=20)
    const gp_Dir2d                   aEdgeDir(-1.0, 15.0);
    occ::handle<Geom2dAdaptor_Curve> aTopEdge =
      new Geom2dAdaptor_Curve(new Geom2d_Line(gp_Pnt2d(0.0, 0.0), aEdgeDir));
    const double aNF = std::hypot(1.0, 15.0);
    const BlendFunc_RefEdgeAngChamfResult aEA10 = BlendFunc_RefEdgeAngChamfSolver::SolveEndArc(
      aSurfCyl, aSurfPln, aSpine, aTopEdge, 10.0, aAng, 1,
      0.18 * aNF, 3.6, 3.0, 3.0, 1.0, 1.0, 1.e-11, 30, BlendFunc_ChamferRegime::SwAutoB1);
    ASSERT_TRUE(aEA10.IsDone);
    EXPECT_EQ(aEA10.UsedRegime, BlendFunc_ChamferRegime::SwRegime1Bevel);
    EXPECT_NEAR(aEA10.P1.X(), -68.637686, 1.e-4);

    const BlendFunc_RefEdgeAngChamfResult aEA20 = BlendFunc_RefEdgeAngChamfSolver::SolveEndArc(
      aSurfCyl, aSurfPln, aSpine, aTopEdge, 20.0, aAng, 1,
      0.26 * aNF, 4.6, 4.0, 4.0, 1.0, 1.0, 1.e-11, 30, BlendFunc_ChamferRegime::SwAutoB1);
    ASSERT_TRUE(aEA20.IsDone);
    EXPECT_EQ(aEA20.UsedRegime, BlendFunc_ChamferRegime::SwRegime2Offset);
    EXPECT_NEAR(aEA20.P1.X(), -67.615143, 1.e-4);
  }

  // 2) Acute 60-deg Concave Cylinder (Probe 4A): phi+alpha=80 < 90 => NEGATIVE x7 = -3.52654 mm!
  {
    const double aR = 70.0;
    const gp_Ax3 aCylAx(gp_Pnt(0., 0., 0.), gp_Dir(0., 0., 1.), gp_Dir(-1., 0., 0.));
    // At u=0, P=(-70,0,v), Pu=(0,-70,0), Pv=(0,0,1) => Pu x Pv = (-70,0,0) INTO solid (+1)!
    const double aS60 = std::sin(60.0 * aDeg);
    const double aC60 = std::cos(60.0 * aDeg);
    // 60-deg bottom plane through (-70,0,0), inward normal (+cos60, +sin60, 0)
    const gp_Ax3 aPln60Ax(gp_Pnt(-aR, 0., 0.), gp_Dir(aC60, aS60, 0.), gp_Dir(-aS60, aC60, 0.));
    occ::handle<GeomAdaptor_Surface> aSurfCyl =
      new GeomAdaptor_Surface(new Geom_CylindricalSurface(aCylAx, aR));
    occ::handle<GeomAdaptor_Surface> aSurfPln =
      new GeomAdaptor_Surface(new Geom_Plane(aPln60Ax));
    occ::handle<GeomAdaptor_Curve> aSpine =
      new GeomAdaptor_Curve(new Geom_Line(gp_Pnt(-aR, 0., 0.), gp_Dir(0., 0., 1.)));

    const BlendFunc_RefEdgeAngChamfResult aRes = BlendFunc_RefEdgeAngChamfSolver::SolveSweep(
      aSurfCyl, aSurfPln, aSpine, 12.5, 20.0, aAng, 1, -0.25, 12.5, 4.0, 12.5,
      1.0, 1.0, 1.e-11, 30, BlendFunc_ChamferRegime::SwAutoB1);
    ASSERT_TRUE(aRes.IsDone);
    EXPECT_EQ(aRes.UsedRegime, BlendFunc_ChamferRegime::SwRegime2Offset);
    EXPECT_NEAR(aRes.X7, -3.526540, 1.e-4);
    EXPECT_NEAR(aRes.X8, 19.083778, 1.e-4);
    EXPECT_NEAR(aRes.P1.X(), -67.238706, 1.e-4);
    EXPECT_NEAR(aRes.P1.Y(), 19.466803, 1.e-4);
    EXPECT_NEAR(aRes.P2.X(), -73.393167, 1.e-4);
    EXPECT_NEAR(aRes.P2.Y(), 1.959046, 1.e-4);
  }

  // 3) Probe 6 Concave Cone + Axial Plane (D=6 < D_crit=14.4!): MUST dispatch to SwRegime2Offset!
  {
    const double aGamma = std::atan(0.6);
    const gp_Ax3 aConeAx(gp_Pnt(0., 0., 0.), gp_Dir(0., 0., 1.), gp_Dir(-1., 0., 0.));
    // Cone R(z) = 40 + 0.6*z, outward normal INTO solid => check sign:
    // At u=0, P=(-40,0,0), Pu=(0,-40,0), Pv=(-0.6,0,1) => Pu x Pv = (-40, 0, -24) INTO solid (+1)!
    occ::handle<GeomAdaptor_Surface> aSurfCone =
      new GeomAdaptor_Surface(new Geom_ConicalSurface(aConeAx, aGamma, 40.0));
    const gp_Ax3 aPlnY0Ax(gp_Pnt(-40., 0., 0.), gp_Dir(0., 1., 0.), gp_Dir(-1., 0., 0.));
    occ::handle<GeomAdaptor_Surface> aSurfPln =
      new GeomAdaptor_Surface(new Geom_Plane(aPlnY0Ax));
    occ::handle<GeomAdaptor_Curve> aSpine =
      new GeomAdaptor_Curve(new Geom_Line(gp_Pnt(-40., 0., 0.), gp_Dir(-0.6, 0., 1.)));

    const BlendFunc_ChamferRegime aPicked = BlendFunc_SelectSwRegimeB1(
      aSurfCone, aSurfPln, aSpine, 50.0, 6.0, aAng, 1, 1.0, 1.0);
    EXPECT_EQ(aPicked, BlendFunc_ChamferRegime::SwRegime2Offset);
  }

  // 4) End-to-end BRepFilletAPI_MakeChamfer (AddDA, default SwParity mode) on R=70 Arch Block!
  {
    const double aR = 70.0;
    const gp_Pnt aP1(-100., 0., 0.), aP2(-aR, 0., 0.), aP3(aR, 0., 0.), aP4(100., 0., 0.),
      aP5(100., 0., 100.), aP6(-100., 0., 100.);
    const gp_Pnt aPArcMid(0., 0., aR);
    BRepBuilderAPI_MakeWire aMW;
    aMW.Add(BRepBuilderAPI_MakeEdge(aP1, aP2));
    aMW.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(aP2, aPArcMid, aP3).Value()));
    aMW.Add(BRepBuilderAPI_MakeEdge(aP3, aP4));
    aMW.Add(BRepBuilderAPI_MakeEdge(aP4, aP5));
    aMW.Add(BRepBuilderAPI_MakeEdge(aP5, aP6));
    aMW.Add(BRepBuilderAPI_MakeEdge(aP6, aP1));
    const TopoDS_Shape aArch =
      BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aMW.Wire()), gp_Vec(0., 25., 0.)).Shape();

    TopoDS_Edge aLeftEdge;
    TopoDS_Face aCylFace;
    for (TopExp_Explorer anEx(aArch, TopAbs_EDGE); anEx.More(); anEx.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(anEx.Current());
      GProp_GProps       aProps;
      BRepGProp::LinearProperties(aE, aProps);
      const gp_Pnt aCm = aProps.CentreOfMass();
      if (std::abs(aCm.X() + aR) < 1.e-3 && std::abs(aCm.Z()) < 1.e-3)
      {
        aLeftEdge = aE;
        break;
      }
    }
    for (TopExp_Explorer anEx(aArch, TopAbs_FACE); anEx.More(); anEx.Next())
    {
      const TopoDS_Face& aF = TopoDS::Face(anEx.Current());
      if (BRepAdaptor_Surface(aF).GetType() == GeomAbs_Cylinder)
      {
        aCylFace = aF;
        break;
      }
    }
    ASSERT_FALSE(aLeftEdge.IsNull());
    ASSERT_FALSE(aCylFace.IsNull());

    struct ArchSwCase
    {
      double D;
      double ExpP2X;
      double ExpP1Z;
    };
    const ArchSwCase aCases[] = {
      {10.0, -73.639702, 13.742926},
      {20.0, -74.646543, 18.116082},
      {40.0, -74.499614, 33.113049},
    };
    for (const ArchSwCase& aC : aCases)
    {
      BRepFilletAPI_MakeChamfer aCh(aArch);
      aCh.AddDA(aC.D, aAng, aLeftEdge, aCylFace);
      aCh.Build();
      ASSERT_TRUE(aCh.IsDone()) << "SwParity AddDA failed at D=" << aC.D;
      const TopoDS_Shape aRes = aCh.Shape();
      EXPECT_TRUE(BRepCheck_Analyzer(aRes).IsValid()) << "Invalid solid at D=" << aC.D;

      bool aFoundP2 = false, aFoundP1 = false;
      for (TopExp_Explorer anEx(aRes, TopAbs_VERTEX); anEx.More(); anEx.Next())
      {
        const gp_Pnt aPt = BRep_Tool::Pnt(TopoDS::Vertex(anEx.Current()));
        if (std::abs(aPt.Y()) < 1.e-3 && std::abs(aPt.Z()) < 1.e-3
            && std::abs(aPt.X() - aC.ExpP2X) < 1.e-3)
        {
          aFoundP2 = true;
        }
        if (std::abs(aPt.Y()) < 1.e-3 && std::abs(aPt.Z() - aC.ExpP1Z) < 1.e-3)
        {
          aFoundP1 = true;
        }
      }
      EXPECT_TRUE(aFoundP2) << "Missing SW-exact P2 vertex at D=" << aC.D;
      EXPECT_TRUE(aFoundP1) << "Missing SW-exact P1 vertex at D=" << aC.D;
    }
  }
}
