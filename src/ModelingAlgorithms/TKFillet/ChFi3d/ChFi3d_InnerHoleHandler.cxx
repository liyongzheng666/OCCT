// Copyright (c) 2026 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in
// distribution for complete text of the license and disclaimer of any warranty.

#include <ChFi3d_InnerHoleHandler.hxx>

#include <Bnd_Box.hxx>
#include <BOPAlgo_BOP.hxx>
#include <BOPAlgo_RemoveFeatures.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepGProp.hxx>
#include <BRepGProp_Face.hxx>
#include <BRepLib.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepTools.hxx>
#include <BRepTools_History.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRepTopAdaptor_FClass2d.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <ChFi3d.hxx>
#include <ChFi3d_Builder.hxx>
#include <ChFi3d_CliffEdgeFinder.hxx>
#include <ChFi3d_FilBuilder.hxx>
#include <ChFiDS_FilSpine.hxx>
#include <ChFiDS_Spine.hxx>
#include <ChFiDS_Stripe.hxx>
#include <ElCLib.hxx>
#include <ElSLib.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <GProp_GProps.hxx>
#include <Geom2d_Curve.hxx>
#include <GeomLib_IsPlanarSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <IntAna_QuadQuadGeo.hxx>
#include <IntCurvesFace_ShapeIntersector.hxx>
#include <NCollection_DataMap.hxx>
#include <NCollection_IndexedMap.hxx>
#include <NCollection_List.hxx>
#include <NCollection_Map.hxx>
#include <Precision.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <Standard_ErrorHandler.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopOpeBRepBuild_HBuilder.hxx>
#include <TopOpeBRepDS_HDataStructure.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Dir.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>

#include <algorithm>
#include <cmath>
#include <queue>
#include <vector>

namespace
{

constexpr int THE_MAX_FEATURE_FACES = 64;

enum FeatureRole
{
  Role_Cavity = 0,
  Role_Protrusion
};

enum CavityToolMode
{
  ToolMode_Unsupported = 0,
  ToolMode_SimpleCyl,
  ToolMode_SimpleCone,
  ToolMode_SimplePrism,
  ToolMode_GeneralPrismExt,
  ToolMode_GeneralDraftedPlanarExt,
  ToolMode_GeneralNormalFallback
};

struct NestedHoleSpec
{
  TopoDS_Face         WallFace;
  gp_Dir              DirExt;
  gp_Pnt              AxisOrigin;
  double              Radius = 0.0;
  double              TMin   = 0.0;
  double              TMax   = 0.0;
  bool                IsCyl  = false;
  std::vector<gp_Pnt> SamplePts;
};

struct InnerFeatureInfo
{
  TopoDS_Face                 SupportFace;
  gp_Pln                      SupportPlane;
  gp_Dir                      SupportOutNormal;
  TopoDS_Wire                 Wire;
  FeatureRole                 Role               = Role_Cavity;
  CavityToolMode              ToolMode           = ToolMode_Unsupported;
  bool                        IsSupported        = false;
  bool                        IsThrough          = false;
  bool                        IsBlind            = false;
  bool                        HasDrillTipCone    = false;
  bool                        IsFullyCovered     = false;
  bool                        IsPartiallyCovered = false;
  bool                        TouchesConcave     = false;
  bool                        TouchesConvex      = false;
  gp_Dir                      DirExt;       //!< Extension direction pointing OUT of SupportFace (+NOut side)
  gp_Pnt                      AxisOrigin;   //!< Origin for axial coordinate t along DirExt
  double                      TSupRef  = 0.0; //!< t of SupportFace intersection along DirExt
  double                      TMin     = 0.0; //!< Deepest t inside solid (< TSupRef)
  double                      TMax     = 0.0; //!< Front-most t on SupportFace (~ TSupRef)
  double                      Radius   = 0.0; //!< Cylinder radius or cone ref radius
  double                      ConeTan  = 0.0; //!< dr/dt along DirExt for conical wall
  gp_Cone                     DrillCone;
  double                      DrillTipMin = 0.0;
  std::vector<TopoDS_Face>    WallFaces;
  std::vector<TopoDS_Face>    RemoveFaces;
  std::vector<gp_Pnt>         SamplePointsOnSup;
  std::vector<TopoDS_Wire>    BackExitWires;
  std::vector<gp_Pln>         BackExitPlanes;
  std::vector<NestedHoleSpec> NestedHoles;
};

//! Extracts a gp_Pln if <theFace> is planar (either analytical GeomAbs_Plane or
//! a planar BSpline/Bezier/ruled face such as lofted drafted walls).
bool tryExtractPlane(const TopoDS_Face& theFace, gp_Pln& thePlane)
{
  BRepAdaptor_Surface aS(theFace, false);
  if (aS.GetType() == GeomAbs_Plane)
  {
    thePlane = aS.Plane();
    return true;
  }
  const occ::handle<Geom_Surface> aSurf = BRep_Tool::Surface(theFace);
  if (aSurf.IsNull())
  {
    return false;
  }
  GeomLib_IsPlanarSurface aCheck(aSurf, 1.e-4);
  if (aCheck.IsPlanar())
  {
    thePlane = aCheck.Plan();
    return true;
  }
  return false;
}

//! Computes outward solid normal of a planar face.
gp_Dir computePlanarSolidNormal(const gp_Pln& thePln, const TopoDS_Face& theFace)
{
  const gp_Ax3& aPos = thePln.Position();
  gp_Dir        aN   = aPos.XDirection().Crossed(aPos.YDirection());
  if (theFace.Orientation() == TopAbs_REVERSED)
  {
    aN.Reverse();
  }
  return aN;
}

//! Computes outward solid normal of a general face at the midpoint of <theEdge>.
bool computeFaceSolidNormalAtEdgeMid(const TopoDS_Edge& theEdge,
                                     const TopoDS_Face& theFace,
                                     gp_Dir&            theNormal)
{
  TopoDS_Face aFaceFwd = theFace;
  aFaceFwd.Orientation(TopAbs_FORWARD);

  TopoDS_Edge aEdgeInFace;
  for (TopExp_Explorer aEx(aFaceFwd, TopAbs_EDGE); aEx.More(); aEx.Next())
  {
    if (aEx.Current().IsSame(theEdge))
    {
      aEdgeInFace = TopoDS::Edge(aEx.Current());
      break;
    }
  }
  if (aEdgeInFace.IsNull())
  {
    return false;
  }

  double                    aF = 0.0, aL = 0.0;
  occ::handle<Geom2d_Curve> aPC = BRep_Tool::CurveOnSurface(aEdgeInFace, aFaceFwd, aF, aL);
  if (aPC.IsNull())
  {
    return false;
  }

  const gp_Pnt2d aP2d = aPC->Value(0.5 * (aF + aL));
  gp_Pnt         aP;
  gp_Vec         aV;
  BRepGProp_Face aGProp(theFace);
  aGProp.Normal(aP2d.X(), aP2d.Y(), aP, aV);
  if (aV.SquareMagnitude() < Precision::SquareConfusion())
  {
    return false;
  }
  theNormal = gp_Dir(aV);
  return true;
}

//! Computes an inward tangent vector on <theFace> at the midpoint of <theEdge>,
//! pointing from <theEdge> into the trimmed interior of <theFace>.
bool computeInwardVecOnFace(const TopoDS_Edge& theEdge,
                            const TopoDS_Face& theFace,
                            gp_Vec&            theInwardVec)
{
  TopoDS_Face aFaceFwd = theFace;
  aFaceFwd.Orientation(TopAbs_FORWARD);

  TopoDS_Edge aEdgeInFace;
  for (TopExp_Explorer aEx(aFaceFwd, TopAbs_EDGE); aEx.More(); aEx.Next())
  {
    if (aEx.Current().IsSame(theEdge))
    {
      aEdgeInFace = TopoDS::Edge(aEx.Current());
      break;
    }
  }
  if (aEdgeInFace.IsNull())
  {
    return false;
  }

  double                    aF = 0.0, aL = 0.0;
  occ::handle<Geom2d_Curve> aPC = BRep_Tool::CurveOnSurface(aEdgeInFace, aFaceFwd, aF, aL);
  if (aPC.IsNull())
  {
    return false;
  }

  const double aMid = 0.5 * (aF + aL);
  gp_Pnt2d     aP2d;
  gp_Vec2d     aV2d;
  aPC->D1(aMid, aP2d, aV2d);
  if (aV2d.SquareMagnitude() < Precision::SquarePConfusion())
  {
    return false;
  }
  if (aEdgeInFace.Orientation() == TopAbs_REVERSED)
  {
    aV2d.Reverse();
  }

  gp_Vec2d aLeft2d(-aV2d.Y(), aV2d.X());
  aLeft2d.Normalize();

  BRepAdaptor_Surface aSurf(aFaceFwd, false);
  const double        aEpsU = std::max(1.e-4, 10.0 * aSurf.UResolution(Precision::Confusion()));
  const double        aEpsV = std::max(1.e-4, 10.0 * aSurf.VResolution(Precision::Confusion()));
  const double        aStep = std::min(aEpsU, aEpsV);

  gp_Pnt2d                aProbe(aP2d.X() + aStep * aLeft2d.X(), aP2d.Y() + aStep * aLeft2d.Y());
  BRepTopAdaptor_FClass2d aClassifier(aFaceFwd, Precision::PConfusion());
  if (aClassifier.Perform(aProbe) == TopAbs_OUT)
  {
    gp_Pnt2d aProbeOpp(aP2d.X() - aStep * aLeft2d.X(), aP2d.Y() - aStep * aLeft2d.Y());
    if (aClassifier.Perform(aProbeOpp) == TopAbs_IN)
    {
      aLeft2d.Reverse();
    }
  }

  gp_Pnt aP0;
  gp_Vec aD1U, aD1V;
  aSurf.D1(aP2d.X(), aP2d.Y(), aP0, aD1U, aD1V);
  theInwardVec = aLeft2d.X() * aD1U + aLeft2d.Y() * aD1V;
  if (theInwardVec.SquareMagnitude() < Precision::SquareConfusion())
  {
    return false;
  }
  theInwardVec.Normalize();
  return true;
}

//! Estimates the fillet reach distance d_reach on side s (0 or 1) using outer-wire
//! cliff candidates only (ignoring inner wires), matching Stage 2 selection policy.
double estimateSideReach(const ChFi3d_CliffPlan&        theCandPlan,
                         const int                      theSide1Based,
                         const double                   theDFree,
                         const double                   theFirstPar,
                         const double                   theSpineLen,
                         const ChFi3d_OverflowMode      theMode,
                         const ChFi3d_CliffSelectPolicy thePolicy,
                         const TopoDS_Face&             theFs,
                         const gp_Pln&                  thePlSup,
                         const gp_Pnt&                  thePv,
                         const gp_Dir&                  theAxis,
                         const gp_Dir&                  theVt,
                         const double                   theTol3d)
{
  const double aTol = std::max(10.0 * theTol3d, 1.e-4);

  std::vector<int> aEligible;
  bool             aAnyExplicit = false;
  for (int i = 1; i <= theCandPlan.Candidates.Length(); ++i)
  {
    const ChFi3d_CliffCandidate& aC = theCandPlan.Candidates.Value(i);
    if (aC.SupportSide != theSide1Based || aC.Kind != ChFi3d_EdgeCliff)
    {
      continue;
    }
    if (theMode == ChFi3d_OverflowCliffExplicit && !aC.IsExplicit)
    {
      continue;
    }
    if (!aC.IsExplicit && aC.DistMin > theDFree + aTol)
    {
      continue;
    }
    if (aC.DistMin <= aTol)
    {
      continue;
    }
    if (aC.IsExplicit)
    {
      aAnyExplicit = true;
    }
    aEligible.push_back(i);
  }

  if (aEligible.empty())
  {
    return theDFree;
  }

  if (aAnyExplicit)
  {
    std::vector<int> aOnlyExp;
    for (int idx : aEligible)
    {
      if (theCandPlan.Candidates.Value(idx).IsExplicit)
      {
        aOnlyExp.push_back(idx);
      }
    }
    aEligible.swap(aOnlyExp);
  }

  if (!aAnyExplicit && thePolicy == ChFi3d_CliffSelectKeepSurface)
  {
    return theDFree;
  }

  if (!aAnyExplicit && thePolicy == ChFi3d_CliffSelectMidpoint)
  {
    const double aUMid   = 0.5 * theSpineLen;
    const double aMidTol = std::max(10.0 * aTol, 1.e-3);

    // V3-2 Step 0 mirror: Rolling-Ball-First free segment check (identical to Stage 2).
    {
      std::vector<double> aBreaks = {0.0, theSpineLen};
      for (int idx : aEligible)
      {
        const ChFi3d_CliffCandidate& aC = theCandPlan.Candidates.Value(idx);
        if (aC.DistMin < theDFree - aTol)
        {
          aBreaks.push_back(std::max(0.0, std::min(theSpineLen, aC.UFirst - theFirstPar)));
          aBreaks.push_back(std::max(0.0, std::min(theSpineLen, aC.ULast - theFirstPar)));
        }
      }
      std::sort(aBreaks.begin(), aBreaks.end());
      std::vector<double> aUniqBreaks;
      for (double aB : aBreaks)
      {
        if (aUniqBreaks.empty() || aB - aUniqBreaks.back() > aMidTol)
        {
          aUniqBreaks.push_back(aB);
        }
      }

      TopoDS_Face aFsFreeFwd = theFs;
      aFsFreeFwd.Orientation(TopAbs_FORWARD);
      BRepTopAdaptor_FClass2d aFreeClass(aFsFreeFwd, std::max(theTol3d, 1.e-5));
      const double            aDProbe = std::max(aTol, theDFree - aTol);

      for (size_t bi = 0; bi + 1 < aUniqBreaks.size(); ++bi)
      {
        const double aT0 = aUniqBreaks[bi];
        const double aT1 = aUniqBreaks[bi + 1];
        if (aT1 - aT0 <= aMidTol)
        {
          continue;
        }
        const double aTMid            = 0.5 * (aT0 + aT1);
        bool         aCoveredByNarrow = false;
        for (int idx : aEligible)
        {
          const ChFi3d_CliffCandidate& aC = theCandPlan.Candidates.Value(idx);
          if (aC.DistMin < theDFree - aTol && (aC.UFirst - theFirstPar) <= aTMid + aMidTol
              && (aC.ULast - theFirstPar) >= aTMid - aMidTol)
          {
            aCoveredByNarrow = true;
            break;
          }
        }
        if (aCoveredByNarrow)
        {
          continue;
        }
        int    aInCount = 0;
        double aInMinU  = RealLast();
        double aInMaxU  = RealFirst();
        for (int p = 1; p <= 7; ++p)
        {
          const double aUp   = aT0 + (aT1 - aT0) * (static_cast<double>(p) / 8.0);
          const gp_Pnt aPPrb = thePv.Translated(aUp * gp_Vec(theAxis) + aDProbe * gp_Vec(theVt));
          double       aUf = 0.0, aVf = 0.0;
          ElSLib::PlaneParameters(thePlSup.Position(), aPPrb, aUf, aVf);
          if (aFreeClass.Perform(gp_Pnt2d(aUf, aVf)) == TopAbs_IN)
          {
            ++aInCount;
            aInMinU = std::min(aInMinU, aUp);
            aInMaxU = std::max(aInMaxU, aUp);
          }
        }
        if (aInCount >= 2 && (aInMaxU - aInMinU) > aMidTol)
        {
          return theDFree;
        }
      }
    }

    int          aMidIdx     = 0;
    double       aMidDist    = RealLast();
    bool         aTouchesMid = false;
    for (int idx : aEligible)
    {
      const ChFi3d_CliffCandidate& aC  = theCandPlan.Candidates.Value(idx);
      const double                 aU0 = aC.UFirst - theFirstPar;
      const double                 aU1 = aC.ULast - theFirstPar;
      if (aU0 < aUMid - aMidTol && aU1 > aUMid + aMidTol)
      {
        if (aC.DistMin < aMidDist - aTol)
        {
          aMidDist = aC.DistMin;
          aMidIdx  = idx;
        }
      }
      else if (std::abs(aU0 - aUMid) <= aMidTol || std::abs(aU1 - aUMid) <= aMidTol)
      {
        aTouchesMid = true;
      }
    }
    if (aMidIdx > 0)
    {
      return aMidDist;
    }
    if (!aTouchesMid)
    {
      TopoDS_Face aFsFwd = theFs;
      aFsFwd.Orientation(TopAbs_FORWARD);
      const gp_Pnt aPMidFree =
        thePv.Translated(aUMid * gp_Vec(theAxis) + std::max(aTol, theDFree - aTol) * gp_Vec(theVt));
      double aUm = 0.0, aVm = 0.0;
      ElSLib::PlaneParameters(thePlSup.Position(), aPMidFree, aUm, aVm);
      BRepTopAdaptor_FClass2d aMidClass(aFsFwd, std::max(theTol3d, 1.e-5));
      if (aMidClass.Perform(gp_Pnt2d(aUm, aVm)) != TopAbs_OUT)
      {
        return theDFree;
      }
    }
  }

  int    aBestIdx   = aEligible.front();
  double aBestScore = -1.0;
  double aBestDist  = RealLast();
  double aBestLen   = -1.0;
  for (int idx : aEligible)
  {
    const ChFi3d_CliffCandidate& aC      = theCandPlan.Candidates.Value(idx);
    const double                 aLen    = std::max(0.0, aC.ULast - aC.UFirst);
    bool                         aBetter = false;
    if (thePolicy == ChFi3d_CliffSelectMinDist)
    {
      if (aC.DistMin < aBestDist - aTol
          || (std::abs(aC.DistMin - aBestDist) <= aTol && aLen > aBestLen))
      {
        aBetter = true;
      }
    }
    else if (thePolicy == ChFi3d_CliffSelectMaxLength)
    {
      if (aLen > aBestLen + aTol
          || (std::abs(aLen - aBestLen) <= aTol && aC.DistMin < aBestDist))
      {
        aBetter = true;
      }
    }
    else
    {
      const double aEffD   = std::min(aC.DistMin, theDFree);
      const double aScore  = aLen * aEffD;
      const double aTieTol = 1.e-6 * std::max(1.0, std::max(aScore, aBestScore));
      if (aScore > aBestScore + aTieTol
          || (std::abs(aScore - aBestScore) <= aTieTol && aC.DistMin > aBestDist))
      {
        aBetter    = true;
        aBestScore = aScore;
      }
    }
    if (aBetter)
    {
      aBestIdx  = idx;
      aBestDist = aC.DistMin;
      aBestLen  = aLen;
    }
  }
  return theCandPlan.Candidates.Value(aBestIdx).DistMin;
}

//! Computes axial [tMin, tMax] of a set of faces along (theOrigin, theDir).
void computeAxialBounds(const std::vector<TopoDS_Face>& theFaces,
                        const gp_Pnt&                   theOrigin,
                        const gp_Dir&                   theDir,
                        double&                         theTMin,
                        double&                         theTMax)
{
  theTMin = RealLast();
  theTMax = RealFirst();
  for (const TopoDS_Face& aF : theFaces)
  {
    for (TopExp_Explorer aEx(aF, TopAbs_EDGE); aEx.More(); aEx.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(aEx.Current());
      if (BRep_Tool::Degenerated(aE))
      {
        continue;
      }
      BRepAdaptor_Curve aBC(aE);
      const double      aEf = aBC.FirstParameter();
      const double      aEl = aBC.LastParameter();
      if (aEl - aEf <= Precision::PConfusion())
      {
        continue;
      }
      for (int k = 0; k <= 4; ++k)
      {
        const gp_Pnt aPt = aBC.Value(aEf + (aEl - aEf) * (0.25 * k));
        const double aT  = gp_Vec(theOrigin, aPt).Dot(gp_Vec(theDir));
        theTMin          = std::min(theTMin, aT);
        theTMax          = std::max(theTMax, aT);
      }
    }
    // Also sample surface interior for curved faces (e.g., hemispherical bottoms)
    BRepAdaptor_Surface aS(aF, false);
    if (aS.GetType() != GeomAbs_Plane && aS.GetType() != GeomAbs_Cylinder
        && aS.GetType() != GeomAbs_Cone)
    {
      double aU1 = 0.0, aU2 = 0.0, aV1 = 0.0, aV2 = 0.0;
      BRepTools::UVBounds(aF, aU1, aU2, aV1, aV2);
      if (aU2 > aU1 && aV2 > aV1 && std::isfinite(aU1) && std::isfinite(aU2) && std::isfinite(aV1)
          && std::isfinite(aV2))
      {
        for (int iu = 1; iu <= 3; ++iu)
        {
          for (int iv = 1; iv <= 3; ++iv)
          {
            const gp_Pnt aPt = aS.Value(aU1 + (aU2 - aU1) * (0.25 * iu),
                                        aV1 + (aV2 - aV1) * (0.25 * iv));
            const double aT  = gp_Vec(theOrigin, aPt).Dot(gp_Vec(theDir));
            theTMin          = std::min(theTMin, aT);
            theTMax          = std::max(theTMax, aT);
          }
        }
      }
    }
  }
}

//! Checks whether every non-degenerate, non-seam edge of <theFace> is contained in <theEdgeMap>.
bool allEdgesInMap(const TopoDS_Face&                                          theFace,
                   const NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>& theEdgeMap)
{
  int aCount = 0;
  for (TopExp_Explorer aEx(theFace, TopAbs_EDGE); aEx.More(); aEx.Next())
  {
    const TopoDS_Edge& aE = TopoDS::Edge(aEx.Current());
    if (BRep_Tool::Degenerated(aE) || BRep_Tool::IsClosed(aE, theFace))
    {
      continue;
    }
    ++aCount;
    if (!theEdgeMap.Contains(aE))
    {
      return false;
    }
  }
  return aCount > 0;
}

//! Checks if a face's surface is a linear extrusion along <theDir> (or finds its extrusion direction).
bool isRuledOrExtrusionAlong(const TopoDS_Face& theFace,
                             const bool         theCheckFixedDir,
                             gp_Dir&            theDir)
{
  BRepAdaptor_Surface aS(theFace, false);
  const GeomAbs_SurfaceType aST = aS.GetType();
  if (aST == GeomAbs_Plane)
  {
    if (!theCheckFixedDir)
    {
      return false;
    }
    return std::abs(aS.Plane().Axis().Direction().Dot(theDir)) <= 1.e-3;
  }
  if (aST == GeomAbs_Cylinder)
  {
    const gp_Dir aAx = aS.Cylinder().Axis().Direction();
    if (!theCheckFixedDir)
    {
      theDir = aAx;
      return true;
    }
    return aAx.IsParallel(theDir, 1.e-3);
  }
  if (aST == GeomAbs_SurfaceOfExtrusion)
  {
    const gp_Dir aAx = aS.Direction();
    if (!theCheckFixedDir)
    {
      theDir = aAx;
      return true;
    }
    return aAx.IsParallel(theDir, 1.e-3);
  }
  if (aST == GeomAbs_BSplineSurface || aST == GeomAbs_BezierSurface)
  {
    double aU1 = 0.0, aU2 = 0.0, aV1 = 0.0, aV2 = 0.0;
    BRepTools::UVBounds(theFace, aU1, aU2, aV1, aV2);
    if (!(aU2 > aU1 && aV2 > aV1 && std::isfinite(aU1) && std::isfinite(aU2) && std::isfinite(aV1)
          && std::isfinite(aV2)))
    {
      return false;
    }

    auto checkParamDir = [&](const bool theUseU, gp_Dir& theOutDir) -> bool {
      bool   aHasRef = theCheckFixedDir;
      gp_Dir aRef    = theDir;
      for (int iu = 1; iu <= 3; ++iu)
      {
        for (int iv = 1; iv <= 3; ++iv)
        {
          const double aU = aU1 + (aU2 - aU1) * (0.25 * iu);
          const double aV = aV1 + (aV2 - aV1) * (0.25 * iv);
          gp_Pnt       aP;
          gp_Vec       aDU, aDV;
          aS.D1(aU, aV, aP, aDU, aDV);
          const gp_Vec& aD = theUseU ? aDU : aDV;
          if (aD.SquareMagnitude() < Precision::SquareConfusion())
          {
            return false;
          }
          const gp_Dir aDD(aD);
          if (!aHasRef)
          {
            aRef    = aDD;
            aHasRef = true;
          }
          else if (!aDD.IsParallel(aRef, 1.e-3))
          {
            return false;
          }
        }
      }
      if (aHasRef)
      {
        theOutDir = aRef;
        return true;
      }
      return false;
    };

    gp_Dir aFoundDir;
    if (checkParamDir(true, aFoundDir) || checkParamDir(false, aFoundDir))
    {
      if (!theCheckFixedDir)
      {
        theDir = aFoundDir;
      }
      return true;
    }
  }
  return false;
}

//! Tries to infer a common prism extrusion direction for a set of wall faces.
bool inferPrismDirection(const std::vector<TopoDS_Face>& theWallFaces,
                         const gp_Dir&                   theSupOutNormal,
                         gp_Dir&                         theOutDir)
{
  gp_Dir aDir    = theSupOutNormal;
  bool   aHasDir = false;

  // 1) Try Cylinder / SurfaceOfExtrusion / ruled BSpline directly
  for (const TopoDS_Face& aWF : theWallFaces)
  {
    gp_Dir aCand;
    if (isRuledOrExtrusionAlong(aWF, false, aCand))
    {
      aDir    = aCand;
      aHasDir = true;
      break;
    }
  }

  // 2) Try intersection of two non-parallel planar walls
  if (!aHasDir)
  {
    gp_Dir aFirstN;
    bool   aHasFirst = false;
    for (const TopoDS_Face& aWF : theWallFaces)
    {
      BRepAdaptor_Surface aS(aWF, false);
      if (aS.GetType() == GeomAbs_Plane)
      {
        const gp_Dir aN = aS.Plane().Axis().Direction();
        if (!aHasFirst)
        {
          aFirstN   = aN;
          aHasFirst = true;
        }
        else if (!aN.IsParallel(aFirstN, 1.e-3))
        {
          aDir    = aFirstN.Crossed(aN);
          aHasDir = true;
          break;
        }
      }
    }
  }

  if (aDir.Dot(theSupOutNormal) < 0.0)
  {
    aDir.Reverse();
  }
  if (aDir.Dot(theSupOutNormal) <= 0.25)
  {
    return false;
  }

  for (const TopoDS_Face& aWF : theWallFaces)
  {
    gp_Dir aTmp = aDir;
    if (!isRuledOrExtrusionAlong(aWF, true, aTmp))
    {
      return false;
    }
  }
  theOutDir = aDir;
  return true;
}

//! Finds the wire of <theFace> containing <theEdge>.
TopoDS_Wire findWireContainingEdge(const TopoDS_Face& theFace, const TopoDS_Edge& theEdge)
{
  for (TopExp_Explorer aExW(theFace, TopAbs_WIRE); aExW.More(); aExW.Next())
  {
    const TopoDS_Wire& aW = TopoDS::Wire(aExW.Current());
    for (TopExp_Explorer aExE(aW, TopAbs_EDGE); aExE.More(); aExE.Next())
    {
      if (aExE.Current().IsSame(theEdge))
      {
        return aW;
      }
    }
  }
  return TopoDS_Wire();
}

//! Checks if <theFace> shares any non-degenerate edge with <theTargetFace> outside <theExcludedEdges>.
bool faceTouchesFaceOutsideEdges(
  const TopoDS_Face&                                            theFace,
  const TopoDS_Face&                                            theTargetFace,
  const NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>& theExcludedEdges,
  const ChFiDS_Map&                                             theEFMap)
{
  for (TopExp_Explorer aEx(theFace, TopAbs_EDGE); aEx.More(); aEx.Next())
  {
    const TopoDS_Edge& aE = TopoDS::Edge(aEx.Current());
    if (BRep_Tool::Degenerated(aE) || theExcludedEdges.Contains(aE) || !theEFMap.Contains(aE))
    {
      continue;
    }
    for (NCollection_List<TopoDS_Shape>::Iterator aIt(theEFMap(aE)); aIt.More(); aIt.Next())
    {
      if (aIt.Value().IsSame(theTargetFace))
      {
        return true;
      }
    }
  }
  return false;
}

//! Collects sample points and immediate wall faces adjacent to <theFeat.Wire>.
bool collectWireSamplesAndWalls(const ChFiDS_Map&                                       theEFMap,
                                InnerFeatureInfo&                                       theFeat,
                                NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>& theWireEdgeMap,
                                gp_Pnt&                                                 theWireCenter)
{
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aWallFaceMap;
  gp_XYZ                                                 aCentroid(0.0, 0.0, 0.0);
  int                                                    aNbSamplePts = 0;

  for (TopExp_Explorer aEx(theFeat.Wire, TopAbs_EDGE); aEx.More(); aEx.Next())
  {
    const TopoDS_Edge& aE = TopoDS::Edge(aEx.Current());
    if (BRep_Tool::Degenerated(aE))
    {
      continue;
    }
    theWireEdgeMap.Add(aE);
    BRepAdaptor_Curve aBC(aE);
    const double      aEf = aBC.FirstParameter();
    const double      aEl = aBC.LastParameter();
    if (aEl - aEf > Precision::PConfusion())
    {
      const int aNSamp = (aBC.GetType() == GeomAbs_Line) ? 4 : 16;
      for (int k = 0; k < aNSamp; ++k)
      {
        const gp_Pnt aPt =
          aBC.Value(aEf + (aEl - aEf) * (static_cast<double>(k) / static_cast<double>(aNSamp)));
        theFeat.SamplePointsOnSup.push_back(aPt);
        aCentroid += aPt.XYZ();
        ++aNbSamplePts;
      }
    }

    if (!theEFMap.Contains(aE))
    {
      return false;
    }
    TopoDS_Face aFAdj;
    for (NCollection_List<TopoDS_Shape>::Iterator aIt(theEFMap(aE)); aIt.More(); aIt.Next())
    {
      const TopoDS_Face& aCand = TopoDS::Face(aIt.Value());
      if (!aCand.IsSame(theFeat.SupportFace))
      {
        aFAdj = aCand;
        break;
      }
    }
    if (aFAdj.IsNull())
    {
      return false;
    }
    if (aWallFaceMap.Add(aFAdj))
    {
      theFeat.WallFaces.push_back(aFAdj);
    }
  }

  if (theFeat.WallFaces.empty() || aNbSamplePts == 0)
  {
    return false;
  }
  theWireCenter = gp_Pnt(aCentroid / static_cast<double>(aNbSamplePts));
  theFeat.SamplePointsOnSup.push_back(theWireCenter);
  return true;
}

//! Discovers all faces belonging to a raised protrusion (boss/pad/tower, including
//! filleted tops and nested through-holes passing through the boss into the base).
void analyzeProtrusion(const ChFiDS_Map&                                             theEFMap,
                       const NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>& theSpineEdgeMap,
                       const double                                                  theTol,
                       InnerFeatureInfo&                                             theFeat)
{
  theFeat.IsSupported = false;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aWireEdgeMap;
  gp_Pnt                                                 aWireCenter;
  if (!collectWireSamplesAndWalls(theEFMap, theFeat, aWireEdgeMap, aWireCenter))
  {
    return;
  }

  const gp_Pnt aPlnOrig = theFeat.SupportPlane.Location();
  const gp_Dir aNOut    = theFeat.SupportOutNormal;
  const double aHalfTol = std::max(theTol, 1.e-3);

  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aVisited;
  aVisited.Add(theFeat.SupportFace);

  std::queue<TopoDS_Face> aQueue;
  for (const TopoDS_Face& aWF : theFeat.WallFaces)
  {
    double aFMin = 0.0, aFMax = 0.0;
    computeAxialBounds({aWF}, aPlnOrig, aNOut, aFMin, aFMax);
    if (aFMin < -aHalfTol)
    {
      return; // Wall itself crosses behind SupportPlane
    }
    if (aVisited.Add(aWF))
    {
      theFeat.RemoveFaces.push_back(aWF);
      aQueue.push(aWF);
    }
  }

  while (!aQueue.empty())
  {
    const TopoDS_Face aCurr = aQueue.front();
    aQueue.pop();

    for (TopExp_Explorer aEx(aCurr, TopAbs_EDGE); aEx.More(); aEx.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(aEx.Current());
      if (BRep_Tool::Degenerated(aE) || aWireEdgeMap.Contains(aE)
          || BRep_Tool::IsClosed(aE, aCurr) || !theEFMap.Contains(aE))
      {
        continue;
      }
      if (theSpineEdgeMap.Contains(aE))
      {
        return; // Protrusion touches spine edge -> unsafe
      }

      for (NCollection_List<TopoDS_Shape>::Iterator aIt(theEFMap(aE)); aIt.More(); aIt.Next())
      {
        const TopoDS_Face& aNext = TopoDS::Face(aIt.Value());
        if (aVisited.Contains(aNext))
        {
          continue;
        }

        double aNMin = 0.0, aNMax = 0.0;
        computeAxialBounds({aNext}, aPlnOrig, aNOut, aNMin, aNMax);

        if (aNMin >= -aHalfTol)
        {
          // Stays strictly on the +NOut side -> belongs to protrusion
          if (faceTouchesFaceOutsideEdges(aNext, theFeat.SupportFace, aWireEdgeMap, theEFMap))
          {
            return; // Protrusion bridges back to SupportFace elsewhere
          }
          aVisited.Add(aNext);
          theFeat.RemoveFaces.push_back(aNext);
          if (static_cast<int>(theFeat.RemoveFaces.size()) > THE_MAX_FEATURE_FACES)
          {
            return;
          }
          aQueue.push(aNext);
        }
        else if (aNMax > aHalfTol)
        {
          // Crosses SupportPlane from +NOut into -NOut: nested through-hole inside boss!
          BRepAdaptor_Surface aNS(aNext, false);
          if (aNS.GetType() != GeomAbs_Cylinder)
          {
            return; // Currently only cylindrical nested through-holes are re-cut
          }
          aVisited.Add(aNext);
          theFeat.RemoveFaces.push_back(aNext);
          if (static_cast<int>(theFeat.RemoveFaces.size()) > THE_MAX_FEATURE_FACES)
          {
            return;
          }

          const gp_Cylinder aCyl  = aNS.Cylinder();
          gp_Dir            aAxD  = aCyl.Axis().Direction();
          if (aAxD.Dot(aNOut) < 0.0)
          {
            aAxD.Reverse();
          }
          NestedHoleSpec aSpec;
          aSpec.WallFace   = aNext;
          aSpec.DirExt     = aAxD;
          aSpec.AxisOrigin = aCyl.Location();
          aSpec.Radius     = aCyl.Radius();
          aSpec.IsCyl      = true;
          computeAxialBounds({aNext}, aSpec.AxisOrigin, aSpec.DirExt, aSpec.TMin, aSpec.TMax);
          aSpec.SamplePts.push_back(
            aSpec.AxisOrigin.Translated(0.5 * (aSpec.TMin + aSpec.TMax) * gp_Vec(aSpec.DirExt)));
          theFeat.NestedHoles.push_back(aSpec);
          // Do NOT push aNext to aQueue so BFS does not leak onto exterior back face
        }
      }
    }
  }

  // Classify protrusion wall geometry so convex fillets can extend the boss downward cleanly.
  theFeat.ToolMode   = ToolMode_GeneralNormalFallback;
  theFeat.DirExt     = aNOut;
  theFeat.AxisOrigin = aWireCenter;
  theFeat.TSupRef    = 0.0;

  bool aClassified = false;
  if (theFeat.WallFaces.size() == 1)
  {
    BRepAdaptor_Surface       aSurf(theFeat.WallFaces[0], false);
    const GeomAbs_SurfaceType aSType = aSurf.GetType();
    if (aSType == GeomAbs_Cylinder || aSType == GeomAbs_Cone)
    {
      gp_Dir aAxisDir;
      gp_Pnt aAxisLoc;
      double aRad     = 0.0;
      double aConeTan = 0.0;
      if (aSType == GeomAbs_Cylinder)
      {
        const gp_Cylinder aCyl = aSurf.Cylinder();
        aAxisDir               = aCyl.Axis().Direction();
        aAxisLoc               = aCyl.Location();
        aRad                   = aCyl.Radius();
      }
      else
      {
        const gp_Cone aCone = aSurf.Cone();
        aAxisDir            = aCone.Axis().Direction();
        aAxisLoc            = aCone.Location();
        aRad                = aCone.RefRadius();
        aConeTan            = std::tan(aCone.SemiAngle());
      }
      if (aAxisDir.Dot(aNOut) < 0.0)
      {
        aAxisDir.Reverse();
        aConeTan = -aConeTan;
      }
      if (aAxisDir.Dot(aNOut) > 0.25)
      {
        theFeat.ToolMode   = (aSType == GeomAbs_Cylinder) ? ToolMode_SimpleCyl : ToolMode_SimpleCone;
        theFeat.DirExt     = aAxisDir;
        theFeat.AxisOrigin = aAxisLoc;
        theFeat.Radius     = aRad;
        theFeat.ConeTan    = aConeTan;
        theFeat.TSupRef    = gp_Vec(aAxisLoc, aWireCenter).Dot(gp_Vec(aAxisDir));
        aClassified        = true;
      }
    }
  }

  if (!aClassified)
  {
    bool aAllPlanar = (theFeat.WallFaces.size() >= 3);
    bool aAnyDraft  = false;
    if (aAllPlanar)
    {
      for (const TopoDS_Face& aWF : theFeat.WallFaces)
      {
        gp_Pln aWPln;
        if (!tryExtractPlane(aWF, aWPln))
        {
          aAllPlanar = false;
          break;
        }
        const double aDot = std::abs(aWPln.Axis().Direction().Dot(aNOut));
        if (aDot > 1.e-3 && aDot < 0.999)
        {
          aAnyDraft = true;
        }
      }
    }
    gp_Dir aPrismDir;
    if (aAllPlanar && aAnyDraft)
    {
      theFeat.ToolMode   = ToolMode_GeneralDraftedPlanarExt;
      theFeat.DirExt     = aNOut;
      theFeat.AxisOrigin = aWireCenter;
      theFeat.TSupRef    = 0.0;
    }
    else if (inferPrismDirection(theFeat.WallFaces, aNOut, aPrismDir))
    {
      theFeat.ToolMode   = ToolMode_SimplePrism;
      theFeat.DirExt     = aPrismDir;
      theFeat.AxisOrigin = aWireCenter;
      theFeat.TSupRef    = 0.0;
    }
  }

  computeAxialBounds(theFeat.RemoveFaces,
                     theFeat.AxisOrigin,
                     theFeat.DirExt,
                     theFeat.TMin,
                     theFeat.TMax);
  theFeat.IsSupported = !theFeat.RemoveFaces.empty();
}

//! Analyzes an intruding convex inner wire on a planar support face to classify
//! its cavity (simple cyl/cone/prism OR arbitrary stepped/drafted/curved-bottom cavity).
void analyzeCavity(const ChFiDS_Map&                                             theEFMap,
                   const NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>& theSpineEdgeMap,
                   InnerFeatureInfo&                                             theFeat)
{
  theFeat.IsSupported = false;
  theFeat.ToolMode    = ToolMode_Unsupported;

  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aWireEdgeMap;
  gp_Pnt                                                 aWireCenter;
  if (!collectWireSamplesAndWalls(theEFMap, theFeat, aWireEdgeMap, aWireCenter))
  {
    return;
  }

  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aWallFaceMap;
  for (const TopoDS_Face& aWF : theFeat.WallFaces)
  {
    aWallFaceMap.Add(aWF);
  }

  // Collect immediate back boundary edges of wall faces and adjacent faces across them.
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aBackEdgeMap;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aOtherFaceMap;
  std::vector<TopoDS_Face>                               aOtherFaces;
  for (const TopoDS_Face& aWF : theFeat.WallFaces)
  {
    for (TopExp_Explorer aEx(aWF, TopAbs_EDGE); aEx.More(); aEx.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(aEx.Current());
      if (BRep_Tool::Degenerated(aE) || aWireEdgeMap.Contains(aE)
          || BRep_Tool::IsClosed(aE, aWF) || !theEFMap.Contains(aE))
      {
        continue;
      }
      for (NCollection_List<TopoDS_Shape>::Iterator aIt(theEFMap(aE)); aIt.More(); aIt.Next())
      {
        const TopoDS_Face& aCand = TopoDS::Face(aIt.Value());
        if (!aWallFaceMap.Contains(aCand) && !aCand.IsSame(theFeat.SupportFace))
        {
          aBackEdgeMap.Add(aE);
          if (aOtherFaceMap.Add(aCand))
          {
            aOtherFaces.push_back(aCand);
          }
        }
      }
    }
  }

  if (aOtherFaces.empty())
  {
    return;
  }

  // ---------------------------------------------------------------------------
  // Fast Path 1: Single cylindrical or conical hole wall (flat bottom, drill cone, or through)
  // ---------------------------------------------------------------------------
  if (theFeat.WallFaces.size() == 1)
  {
    BRepAdaptor_Surface       aSurf(theFeat.WallFaces[0], false);
    const GeomAbs_SurfaceType aSType = aSurf.GetType();
    if (aSType == GeomAbs_Cylinder || aSType == GeomAbs_Cone)
    {
      gp_Dir aAxisDir;
      gp_Pnt aAxisLoc;
      if (aSType == GeomAbs_Cylinder)
      {
        const gp_Cylinder aCyl = aSurf.Cylinder();
        aAxisDir               = aCyl.Axis().Direction();
        aAxisLoc               = aCyl.Location();
        theFeat.ToolMode       = ToolMode_SimpleCyl;
        theFeat.Radius         = aCyl.Radius();
      }
      else
      {
        const gp_Cone aCone = aSurf.Cone();
        aAxisDir            = aCone.Axis().Direction();
        aAxisLoc            = aCone.Location();
        theFeat.ToolMode    = ToolMode_SimpleCone;
        theFeat.Radius      = aCone.RefRadius();
        theFeat.ConeTan     = std::tan(aCone.SemiAngle());
      }

      if (aAxisDir.Dot(theFeat.SupportOutNormal) < 0.0)
      {
        aAxisDir.Reverse();
        theFeat.ConeTan = -theFeat.ConeTan;
      }
      if (aAxisDir.Dot(theFeat.SupportOutNormal) > 0.25)
      {
        theFeat.DirExt     = aAxisDir;
        theFeat.AxisOrigin = aAxisLoc;
        computeAxialBounds(theFeat.WallFaces, aAxisLoc, aAxisDir, theFeat.TMin, theFeat.TMax);
        theFeat.TSupRef = theFeat.TMax;

        if (aOtherFaces.size() == 1 && allEdgesInMap(aOtherFaces[0], aBackEdgeMap))
        {
          BRepAdaptor_Surface aBotSurf(aOtherFaces[0], false);
          if (aBotSurf.GetType() == GeomAbs_Plane
              && std::abs(aBotSurf.Plane().Axis().Direction().Dot(aAxisDir)) > 0.999)
          {
            theFeat.IsBlind     = true;
            theFeat.IsSupported = true;
            theFeat.RemoveFaces = {theFeat.WallFaces[0], aOtherFaces[0]};
            return;
          }
          if (aBotSurf.GetType() == GeomAbs_Cone && theFeat.ToolMode == ToolMode_SimpleCyl
              && aBotSurf.Cone().Axis().Direction().IsParallel(aAxisDir, 1.e-3))
          {
            theFeat.IsBlind         = true;
            theFeat.HasDrillTipCone = true;
            theFeat.DrillCone       = aBotSurf.Cone();
            double aConeTMin = 0.0, aConeTMax = 0.0;
            computeAxialBounds({aOtherFaces[0]}, aAxisLoc, aAxisDir, aConeTMin, aConeTMax);
            theFeat.DrillTipMin = aConeTMin;
            theFeat.IsSupported = true;
            theFeat.RemoveFaces = {theFeat.WallFaces[0], aOtherFaces[0]};
            return;
          }
          // Otherwise fall through to General Cavity BFS (e.g., hemispherical bottom!)
        }
        else
        {
          // Check if all other faces are exterior faces (not exclusively bounded by back edges
          // AND not a counterbore annular step entered via its outer wire).
          bool aAllExterior = true;
          for (const TopoDS_Face& aOF : aOtherFaces)
          {
            if (allEdgesInMap(aOF, aBackEdgeMap))
            {
              aAllExterior = false;
              break;
            }
            // If aOF is planar and entered via its outer wire (e.g., counterbore step), NOT exterior!
            BRepAdaptor_Surface aOS(aOF, false);
            if (aOS.GetType() == GeomAbs_Plane)
            {
              const TopoDS_Wire aOuter = BRepTools::OuterWire(aOF);
              for (TopExp_Explorer aExE(aOuter, TopAbs_EDGE); aExE.More(); aExE.Next())
              {
                if (aBackEdgeMap.Contains(aExE.Current()))
                {
                  aAllExterior = false;
                  break;
                }
              }
            }
            if (!aAllExterior)
            {
              break;
            }
          }
          if (aAllExterior)
          {
            theFeat.IsThrough   = true;
            theFeat.IsSupported = true;
            theFeat.RemoveFaces = theFeat.WallFaces;
            return;
          }
        }
      }
      theFeat.ToolMode = ToolMode_Unsupported;
    }
  }

  // ---------------------------------------------------------------------------
  // Fast Path 2: Simple Prismatic Cavity (L-slot, rect, obround, extruded/BSpline hole)
  // ---------------------------------------------------------------------------
  gp_Dir aPrismDir;
  if (inferPrismDirection(theFeat.WallFaces, theFeat.SupportOutNormal, aPrismDir))
  {
    if (aOtherFaces.size() == 1 && allEdgesInMap(aOtherFaces[0], aBackEdgeMap))
    {
      BRepAdaptor_Surface aBotSurf(aOtherFaces[0], false);
      if (aBotSurf.GetType() == GeomAbs_Plane
          && std::abs(aBotSurf.Plane().Axis().Direction().Dot(aPrismDir)) > 0.999)
      {
        theFeat.ToolMode    = ToolMode_SimplePrism;
        theFeat.DirExt      = aPrismDir;
        theFeat.AxisOrigin  = aWireCenter;
        computeAxialBounds(theFeat.WallFaces, aWireCenter, aPrismDir, theFeat.TMin, theFeat.TMax);
        theFeat.TSupRef     = 0.0;
        theFeat.IsBlind     = true;
        theFeat.IsSupported = true;
        theFeat.RemoveFaces = theFeat.WallFaces;
        theFeat.RemoveFaces.push_back(aOtherFaces[0]);
        return;
      }
    }
    else
    {
      bool aAllExterior = true;
      for (const TopoDS_Face& aOF : aOtherFaces)
      {
        if (allEdgesInMap(aOF, aBackEdgeMap))
        {
          aAllExterior = false;
          break;
        }
        BRepAdaptor_Surface aOS(aOF, false);
        if (aOS.GetType() == GeomAbs_Plane)
        {
          const TopoDS_Wire aOuter = BRepTools::OuterWire(aOF);
          for (TopExp_Explorer aExE(aOuter, TopAbs_EDGE); aExE.More(); aExE.Next())
          {
            if (aBackEdgeMap.Contains(aExE.Current()))
            {
              aAllExterior = false;
              break;
            }
          }
        }
        if (!aAllExterior)
        {
          break;
        }
      }
      if (aAllExterior)
      {
        theFeat.ToolMode    = ToolMode_SimplePrism;
        theFeat.DirExt      = aPrismDir;
        theFeat.AxisOrigin  = aWireCenter;
        computeAxialBounds(theFeat.WallFaces, aWireCenter, aPrismDir, theFeat.TMin, theFeat.TMax);
        theFeat.TSupRef     = 0.0;
        theFeat.IsThrough   = true;
        theFeat.IsSupported = true;
        theFeat.RemoveFaces = theFeat.WallFaces;
        return;
      }
    }
  }

  // ---------------------------------------------------------------------------
  // General Path: BFS Cavity Discovery (stepped counterbore, drafted pocket,
  // hemispherical / filleted bottom, freeform blind/through cavities)
  // ---------------------------------------------------------------------------
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aVisited;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSeenBackWires;
  aVisited.Add(theFeat.SupportFace);

  std::queue<TopoDS_Face> aQueue;
  theFeat.RemoveFaces.clear();
  for (const TopoDS_Face& aWF : theFeat.WallFaces)
  {
    if (aVisited.Add(aWF))
    {
      theFeat.RemoveFaces.push_back(aWF);
      aQueue.push(aWF);
    }
  }

  while (!aQueue.empty())
  {
    const TopoDS_Face aCurr = aQueue.front();
    aQueue.pop();

    for (TopExp_Explorer aEx(aCurr, TopAbs_EDGE); aEx.More(); aEx.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(aEx.Current());
      if (BRep_Tool::Degenerated(aE) || aWireEdgeMap.Contains(aE)
          || BRep_Tool::IsClosed(aE, aCurr) || !theEFMap.Contains(aE))
      {
        continue;
      }
      if (theSpineEdgeMap.Contains(aE))
      {
        return; // Cavity touches spine edge -> unsafe
      }

      for (NCollection_List<TopoDS_Shape>::Iterator aIt(theEFMap(aE)); aIt.More(); aIt.Next())
      {
        const TopoDS_Face& aNext = TopoDS::Face(aIt.Value());
        if (aVisited.Contains(aNext))
        {
          continue;
        }

        // Determine whether aNext is an exterior exit face or an interior cavity face
        bool                aIsExterior = false;
        BRepAdaptor_Surface aNS(aNext, false);
        if (aNS.GetType() == GeomAbs_Plane)
        {
          const TopoDS_Wire aWInNext   = findWireContainingEdge(aNext, aE);
          const TopoDS_Wire aNextOuter = BRepTools::OuterWire(aNext);
          if (!aWInNext.IsNull() && !aWInNext.IsSame(aNextOuter))
          {
            // Entered via an inner wire of a planar face: check if convex exit
            const gp_Dir aNNext = computePlanarSolidNormal(aNS.Plane(), aNext);
            gp_Vec       aVInCurr;
            if (computeInwardVecOnFace(aE, aCurr, aVInCurr)
                && aVInCurr.Dot(gp_Vec(aNNext)) < -1.e-3)
            {
              aIsExterior = true;
              if (aSeenBackWires.Add(aWInNext))
              {
                theFeat.BackExitWires.push_back(aWInNext);
                theFeat.BackExitPlanes.push_back(aNS.Plane());
              }
            }
          }
        }
        if (!aIsExterior
            && faceTouchesFaceOutsideEdges(aNext, theFeat.SupportFace, aWireEdgeMap, theEFMap))
        {
          aIsExterior = true;
        }

        if (aIsExterior)
        {
          theFeat.IsThrough = true;
          continue;
        }

        aVisited.Add(aNext);
        theFeat.RemoveFaces.push_back(aNext);
        if (static_cast<int>(theFeat.RemoveFaces.size()) > THE_MAX_FEATURE_FACES)
        {
          return;
        }
        aQueue.push(aNext);
      }
    }
  }

  if (theFeat.RemoveFaces.empty())
  {
    return;
  }
  theFeat.IsBlind = !theFeat.IsThrough;

  // Choose general tool construction mode:
  // 1) All immediate walls are planar (including lofted flat BSpline walls) and at least one is drafted
  bool aAllPlanar = (theFeat.WallFaces.size() >= 3);
  bool aAnyDraft  = false;
  if (aAllPlanar)
  {
    for (const TopoDS_Face& aWF : theFeat.WallFaces)
    {
      gp_Pln aWPln;
      if (!tryExtractPlane(aWF, aWPln))
      {
        aAllPlanar = false;
        break;
      }
      const double aDot = std::abs(aWPln.Axis().Direction().Dot(theFeat.SupportOutNormal));
      if (aDot > 1.e-3 && aDot < 0.999)
      {
        aAnyDraft = true;
      }
    }
  }

  gp_Dir aGenDir = theFeat.SupportOutNormal;
  if (aAllPlanar && aAnyDraft)
  {
    theFeat.ToolMode = ToolMode_GeneralDraftedPlanarExt;
    aGenDir          = theFeat.SupportOutNormal;
  }
  else if (inferPrismDirection(theFeat.WallFaces, theFeat.SupportOutNormal, aGenDir))
  {
    theFeat.ToolMode = ToolMode_GeneralPrismExt;
  }
  else
  {
    theFeat.ToolMode = ToolMode_GeneralNormalFallback;
    aGenDir          = theFeat.SupportOutNormal;
  }

  theFeat.DirExt     = aGenDir;
  theFeat.AxisOrigin = aWireCenter;
  computeAxialBounds(theFeat.RemoveFaces, aWireCenter, aGenDir, theFeat.TMin, theFeat.TMax);
  theFeat.TSupRef     = 0.0;
  theFeat.IsSupported = true;
}

//! Maps an original edge from <theOrigShape> to its corresponding edge in <theCleanShape>.
TopoDS_Edge mapEdgeToClean(const TopoDS_Edge&                                          theOrigEdge,
                           const occ::handle<BRepTools_History>&                       theHist,
                           const NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>& theCleanMap,
                           const TopoDS_Shape&                                         theCleanShape)
{
  if (!theHist.IsNull())
  {
    const NCollection_List<TopoDS_Shape>& aMods = theHist->Modified(theOrigEdge);
    if (aMods.Extent() == 1 && aMods.First().ShapeType() == TopAbs_EDGE)
    {
      return TopoDS::Edge(aMods.First());
    }
  }
  if (theCleanMap.Contains(theOrigEdge))
  {
    return theOrigEdge;
  }

  // Geometric fallback: circle center/axis/radius for closed/circular edges,
  // and endpoints + curve midpoint for general edges.
  BRepAdaptor_Curve aOrigBC(theOrigEdge);
  if (aOrigBC.GetType() == GeomAbs_Circle)
  {
    const gp_Circ aOrigCirc = aOrigBC.Circle();
    const gp_Pnt  aOrigLoc  = aOrigCirc.Location();
    const gp_Dir  aOrigAxis = aOrigCirc.Axis().Direction();
    const double  aOrigRad  = aOrigCirc.Radius();
    const double  aOrigSpan = aOrigBC.LastParameter() - aOrigBC.FirstParameter();
    const bool    aOrigFull = (aOrigSpan >= 2.0 * M_PI - 1.e-3);
    const gp_Pnt  aOrigMid =
      aOrigBC.Value(0.5 * (aOrigBC.FirstParameter() + aOrigBC.LastParameter()));
    for (TopExp_Explorer aEx(theCleanShape, TopAbs_EDGE); aEx.More(); aEx.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(aEx.Current());
      if (BRep_Tool::Degenerated(aE))
      {
        continue;
      }
      BRepAdaptor_Curve aBC(aE);
      if (aBC.GetType() != GeomAbs_Circle)
      {
        continue;
      }
      const gp_Circ aCirc = aBC.Circle();
      if (aOrigLoc.Distance(aCirc.Location()) < 1.e-4
          && aOrigAxis.IsParallel(aCirc.Axis().Direction(), 1.e-3)
          && std::abs(aOrigRad - aCirc.Radius()) < 1.e-4)
      {
        if (aOrigFull)
        {
          if (aBC.LastParameter() - aBC.FirstParameter() >= 2.0 * M_PI - 1.e-3)
          {
            return aE;
          }
        }
        else
        {
          const gp_Pnt aMid = aBC.Value(0.5 * (aBC.FirstParameter() + aBC.LastParameter()));
          if (aOrigMid.Distance(aMid) < 1.e-4)
          {
            return aE;
          }
        }
      }
    }
  }

  TopoDS_Vertex aVa, aVb;
  TopExp::Vertices(theOrigEdge, aVa, aVb);
  if (aVa.IsNull() || aVb.IsNull())
  {
    return TopoDS_Edge();
  }
  const gp_Pnt aPa      = BRep_Tool::Pnt(aVa);
  const gp_Pnt aPb      = BRep_Tool::Pnt(aVb);
  const gp_Pnt aOrigMid = aOrigBC.Value(0.5 * (aOrigBC.FirstParameter() + aOrigBC.LastParameter()));
  for (TopExp_Explorer aEx(theCleanShape, TopAbs_EDGE); aEx.More(); aEx.Next())
  {
    const TopoDS_Edge& aE = TopoDS::Edge(aEx.Current());
    if (BRep_Tool::Degenerated(aE))
    {
      continue;
    }
    TopoDS_Vertex aVc, aVd;
    TopExp::Vertices(aE, aVc, aVd);
    if (aVc.IsNull() || aVd.IsNull())
    {
      continue;
    }
    const gp_Pnt aPc = BRep_Tool::Pnt(aVc);
    const gp_Pnt aPd = BRep_Tool::Pnt(aVd);
    if ((aPa.Distance(aPc) < 1.e-4 && aPb.Distance(aPd) < 1.e-4)
        || (aPa.Distance(aPd) < 1.e-4 && aPb.Distance(aPc) < 1.e-4))
    {
      BRepAdaptor_Curve aBC(aE);
      const gp_Pnt      aMid = aBC.Value(0.5 * (aBC.FirstParameter() + aBC.LastParameter()));
      if (aOrigMid.Distance(aMid) < 1.e-4)
      {
        return aE;
      }
    }
  }
  return TopoDS_Edge();
}

//! Builds a positively oriented planar TopoDS_Face bounded by <theWire> on <thePlane>.
TopoDS_Face makeOrientedWireFace(const gp_Pln& thePlane, const TopoDS_Wire& theWire)
{
  std::vector<gp_Pnt2d> aPts;
  TopoDS_Face           aDummyPln = BRepBuilderAPI_MakeFace(thePlane).Face();
  for (BRepTools_WireExplorer aWEx(theWire, aDummyPln); aWEx.More(); aWEx.Next())
  {
    const TopoDS_Edge& aE = aWEx.Current();
    if (BRep_Tool::Degenerated(aE))
    {
      continue;
    }
    BRepAdaptor_Curve aBC(aE);
    const double      aEf   = aBC.FirstParameter();
    const double      aEl   = aBC.LastParameter();
    const bool        aRev  = (aE.Orientation() == TopAbs_REVERSED);
    constexpr int     aNSub = 8;
    for (int k = 0; k < aNSub; ++k)
    {
      const double aFrac = static_cast<double>(k) / aNSub;
      const double aPar  = aRev ? (aEl - aFrac * (aEl - aEf)) : (aEf + aFrac * (aEl - aEf));
      const gp_Pnt aP3d  = aBC.Value(aPar);
      double       aU = 0.0, aV = 0.0;
      ElSLib::PlaneParameters(thePlane.Position(), aP3d, aU, aV);
      aPts.push_back(gp_Pnt2d(aU, aV));
    }
  }

  double    aArea2 = 0.0;
  const int aN     = static_cast<int>(aPts.size());
  for (int i = 0; i < aN; ++i)
  {
    const gp_Pnt2d& aP0 = aPts[i];
    const gp_Pnt2d& aP1 = aPts[(i + 1) % aN];
    aArea2 += aP0.X() * aP1.Y() - aP1.X() * aP0.Y();
  }

  TopoDS_Wire aUseW = theWire;
  if (aArea2 < 0.0)
  {
    aUseW.Reverse();
  }
  BRepBuilderAPI_MakeFace aMF(thePlane, aUseW, true);
  if (aMF.IsDone())
  {
    return aMF.Face();
  }
  aUseW.Reverse();
  BRepBuilderAPI_MakeFace aMF2(thePlane, aUseW, true);
  return aMF2.IsDone() ? aMF2.Face() : TopoDS_Face();
}

//! Builds an exact analytical drafted planar frustum extending the drafted walls of <theFeat>
//! from <theDtBot> to <theDtTop> along +SupportOutNormal, without linking TKOffset.
TopoDS_Shape buildDraftedPlanarFrustum(const InnerFeatureInfo& theFeat,
                                       const ChFiDS_Map&       theEFMap,
                                       const double            theDtBot,
                                       const double            theDtTop)
{
  if (theDtTop - theDtBot <= Precision::Confusion())
  {
    return TopoDS_Shape();
  }

  // Walk the entrance wire in order, collecting (startVertexPnt, wallPlane) for each edge.
  struct EdgeWall
  {
    gp_Pnt StartPnt;
    gp_Pln WallPln;
  };
  std::vector<EdgeWall> aRawWalls;

  TopoDS_Face aDummyPln = BRepBuilderAPI_MakeFace(theFeat.SupportPlane).Face();
  for (BRepTools_WireExplorer aWEx(theFeat.Wire, aDummyPln); aWEx.More(); aWEx.Next())
  {
    const TopoDS_Edge& aE = aWEx.Current();
    if (BRep_Tool::Degenerated(aE) || !theEFMap.Contains(aE))
    {
      continue;
    }
    TopoDS_Face aWallF;
    for (NCollection_List<TopoDS_Shape>::Iterator aIt(theEFMap(aE)); aIt.More(); aIt.Next())
    {
      if (!aIt.Value().IsSame(theFeat.SupportFace))
      {
        aWallF = TopoDS::Face(aIt.Value());
        break;
      }
    }
    if (aWallF.IsNull())
    {
      return TopoDS_Shape();
    }
    gp_Pln aWallPln;
    if (!tryExtractPlane(aWallF, aWallPln))
    {
      return TopoDS_Shape();
    }

    TopoDS_Vertex aVFirst, aVLast;
    TopExp::Vertices(aE, aVFirst, aVLast, true);
    if (aVFirst.IsNull())
    {
      return TopoDS_Shape();
    }
    aRawWalls.push_back({BRep_Tool::Pnt(aVFirst), aWallPln});
  }

  // Merge consecutive collinear edges that lie on the same wall plane
  std::vector<EdgeWall> aWalls;
  for (const EdgeWall& aEW : aRawWalls)
  {
    if (!aWalls.empty()
        && aWalls.back().WallPln.Axis().Direction().IsParallel(aEW.WallPln.Axis().Direction(),
                                                               1.e-3))
    {
      continue;
    }
    aWalls.push_back(aEW);
  }
  if (aWalls.size() >= 2
      && aWalls.front().WallPln.Axis().Direction().IsParallel(
        aWalls.back().WallPln.Axis().Direction(),
        1.e-3))
  {
    aWalls.pop_back();
  }

  const int aN = static_cast<int>(aWalls.size());
  if (aN < 3)
  {
    return TopoDS_Shape();
  }

  // Compute corner rays L_i = Wall_{i-1} ∩ Wall_i passing through aWalls[i].StartPnt
  const gp_Vec        aNOutVec(theFeat.SupportOutNormal);
  std::vector<gp_Pnt> aBotPts(aN);
  std::vector<gp_Pnt> aTopPts(aN);

  for (int i = 0; i < aN; ++i)
  {
    const int    aPrev = (i + aN - 1) % aN;
    const gp_Vec aN0(aWalls[aPrev].WallPln.Axis().Direction());
    const gp_Vec aN1(aWalls[i].WallPln.Axis().Direction());
    gp_Vec       aRay = aN0.Crossed(aN1);
    const double aLen = aRay.Magnitude();
    if (aLen < 1.e-6)
    {
      return TopoDS_Shape();
    }
    aRay /= aLen;
    double aDot = aRay.Dot(aNOutVec);
    if (aDot < 0.0)
    {
      aRay.Reverse();
      aDot = -aDot;
    }
    if (aDot < 0.1)
    {
      return TopoDS_Shape();
    }
    const gp_Pnt& aP0 = aWalls[i].StartPnt;
    aBotPts[i]        = aP0.Translated((theDtBot / aDot) * aRay);
    aTopPts[i]        = aP0.Translated((theDtTop / aDot) * aRay);
  }

  // Verify top polygon has non-zero area and same orientation as bottom polygon
  auto signedArea2 = [&](const std::vector<gp_Pnt>& thePts) -> double {
    double aA = 0.0;
    for (int i = 0; i < aN; ++i)
    {
      double aU0 = 0.0, aV0 = 0.0, aU1 = 0.0, aV1 = 0.0;
      ElSLib::PlaneParameters(theFeat.SupportPlane.Position(), thePts[i], aU0, aV0);
      ElSLib::PlaneParameters(theFeat.SupportPlane.Position(), thePts[(i + 1) % aN], aU1, aV1);
      aA += aU0 * aV1 - aU1 * aV0;
    }
    return aA;
  };
  const double aAreaBot = signedArea2(aBotPts);
  const double aAreaTop = signedArea2(aTopPts);
  if (std::abs(aAreaBot) < 1.e-4 || std::abs(aAreaTop) < 1.e-4 || aAreaBot * aAreaTop <= 0.0)
  {
    return TopoDS_Shape();
  }

  // Assemble closed frustum solid from bottom, top, and N planar quad side faces
  BRepBuilderAPI_Sewing aSew(1.e-4);

  BRepBuilderAPI_MakePolygon aPolyBot;
  BRepBuilderAPI_MakePolygon aPolyTop;
  for (int i = 0; i < aN; ++i)
  {
    aPolyBot.Add(aBotPts[i]);
    aPolyTop.Add(aTopPts[i]);
  }
  aPolyBot.Close();
  aPolyTop.Close();
  if (!aPolyBot.IsDone() || !aPolyTop.IsDone())
  {
    return TopoDS_Shape();
  }
  BRepBuilderAPI_MakeFace aFBot(aPolyBot.Wire(), true);
  BRepBuilderAPI_MakeFace aFTop(aPolyTop.Wire(), true);
  if (!aFBot.IsDone() || !aFTop.IsDone())
  {
    return TopoDS_Shape();
  }
  aSew.Add(aFBot.Face());
  aSew.Add(aFTop.Face());

  for (int i = 0; i < aN; ++i)
  {
    const int                  aNext = (i + 1) % aN;
    BRepBuilderAPI_MakePolygon aSidePoly(aBotPts[i], aBotPts[aNext], aTopPts[aNext], aTopPts[i], true);
    if (!aSidePoly.IsDone())
    {
      return TopoDS_Shape();
    }
    BRepBuilderAPI_MakeFace aFSide(aSidePoly.Wire(), true);
    if (!aFSide.IsDone())
    {
      return TopoDS_Shape();
    }
    aSew.Add(aFSide.Face());
  }

  aSew.Perform();
  const TopoDS_Shape aSewed = aSew.SewedShape();
  if (aSewed.IsNull() || aSewed.ShapeType() != TopAbs_SHELL)
  {
    return TopoDS_Shape();
  }
  BRepBuilderAPI_MakeSolid aMS(TopoDS::Shell(aSewed));
  if (!aMS.IsDone())
  {
    return TopoDS_Shape();
  }
  TopoDS_Solid aSolid = aMS.Solid();
  BRepLib::OrientClosedSolid(aSolid);
  return BRepCheck_Analyzer(aSolid).IsValid() ? TopoDS_Shape(aSolid) : TopoDS_Shape();
}

//! Helper: fuses a base solid with one or more extension solids.
TopoDS_Shape fuseShapes(const TopoDS_Shape&              theBase,
                        const std::vector<TopoDS_Shape>& theTools)
{
  if (theTools.empty())
  {
    return theBase;
  }
  BOPAlgo_BOP aFuse;
  aFuse.SetOperation(BOPAlgo_FUSE);
  aFuse.AddArgument(theBase);
  for (const TopoDS_Shape& aT : theTools)
  {
    if (!aT.IsNull())
    {
      aFuse.AddTool(aT);
    }
  }
  aFuse.SetRunParallel(false);
  aFuse.Perform();
  if (aFuse.HasErrors() || aFuse.Shape().IsNull())
  {
    return TopoDS_Shape();
  }
  return aFuse.Shape();
}

//! Computes collision-free front and back tool axial bounds [theTBackTool, theTFrontTool].
void computeCollisionFreeToolBounds(
  const InnerFeatureInfo&                                       theFeat,
  const TopoDS_Shape&                                           theFilletShape,
  const TopoDS_Compound&                                        theNewFilletFaces,
  const NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>& theNewFaceMap,
  double&                                                       theTBackTool,
  double&                                                       theTFrontTool,
  double&                                                       theBackMargin)
{
  double aTFilMax = theFeat.TSupRef;
  bool   aHitFil  = false;
  const bool aConvexOnly = (!theFeat.TouchesConcave && theFeat.TouchesConvex);

  if (!aConvexOnly)
  {
    IntCurvesFace_ShapeIntersector aFilInter;
    aFilInter.Load(theNewFilletFaces, Precision::Confusion());
    for (const gp_Pnt& aP : theFeat.SamplePointsOnSup)
    {
      aFilInter.Perform(gp_Lin(aP, theFeat.DirExt), -1.e-3, 1.e6);
      if (aFilInter.IsDone())
      {
        for (int k = 1; k <= aFilInter.NbPnt(); ++k)
        {
          const double aT =
            gp_Vec(theFeat.AxisOrigin, aFilInter.Pnt(k)).Dot(gp_Vec(theFeat.DirExt));
          if (aT > aTFilMax)
          {
            aTFilMax = aT;
            aHitFil  = true;
          }
        }
      }
    }
    if (!aHitFil)
    {
      Bnd_Box aBox;
      BRepBndLib::Add(theNewFilletFaces, aBox);
      if (!aBox.IsVoid())
      {
        double aX1, aY1, aZ1, aX2, aY2, aZ2;
        aBox.Get(aX1, aY1, aZ1, aX2, aY2, aZ2);
        const double aXs[2] = {aX1, aX2};
        const double aYs[2] = {aY1, aY2};
        const double aZs[2] = {aZ1, aZ2};
        for (double aX : aXs)
          for (double aY : aYs)
            for (double aZ : aZs)
            {
              const double aT =
                gp_Vec(theFeat.AxisOrigin, gp_Pnt(aX, aY, aZ)).Dot(gp_Vec(theFeat.DirExt));
              aTFilMax = std::max(aTFilMax, aT);
            }
      }
    }
  }

  double                         aTFrontObstacle = RealLast();
  double                         aTBackObstacle  = RealFirst();
  IntCurvesFace_ShapeIntersector aSolidInter;
  aSolidInter.Load(theFilletShape, Precision::Confusion());
  for (const gp_Pnt& aP : theFeat.SamplePointsOnSup)
  {
    if (!aConvexOnly)
    {
      aSolidInter.Perform(gp_Lin(aP, theFeat.DirExt), 1.e-3, 1.e6);
      if (aSolidInter.IsDone())
      {
        for (int k = 1; k <= aSolidInter.NbPnt(); ++k)
        {
          if (theNewFaceMap.Contains(aSolidInter.Face(k)))
          {
            continue;
          }
          const double aT =
            gp_Vec(theFeat.AxisOrigin, aSolidInter.Pnt(k)).Dot(gp_Vec(theFeat.DirExt));
          if (aT > aTFilMax + 1.e-2)
          {
            aTFrontObstacle = std::min(aTFrontObstacle, aT);
          }
        }
      }
    }
    if (theFeat.IsThrough)
    {
      aSolidInter.Perform(gp_Lin(aP, theFeat.DirExt.Reversed()), 1.e-3, 1.e6);
      if (aSolidInter.IsDone())
      {
        for (int k = 1; k <= aSolidInter.NbPnt(); ++k)
        {
          const double aT =
            gp_Vec(theFeat.AxisOrigin, aSolidInter.Pnt(k)).Dot(gp_Vec(theFeat.DirExt));
          if (aT < theFeat.TMin - 1.e-2)
          {
            aTBackObstacle = std::max(aTBackObstacle, aT);
          }
        }
      }
    }
  }

  if (aConvexOnly)
  {
    // Convex fillet drops below SupportFace; only a tiny air overlap above SupportFace is needed.
    theTFrontTool = theFeat.TSupRef + 0.5;
  }
  else
  {
    double aFrontMargin = 3.0;
    if (aTFrontObstacle < RealLast() * 0.5)
    {
      aFrontMargin = std::min(aFrontMargin, 0.5 * (aTFrontObstacle - aTFilMax));
    }
    aFrontMargin  = std::max(aFrontMargin, 0.2);
    theTFrontTool = aTFilMax + aFrontMargin;
  }

  theBackMargin = 0.0;
  theTBackTool  = theFeat.TMin;
  if (theFeat.IsThrough)
  {
    double aBackMargin = 3.0;
    if (aTBackObstacle > RealFirst() * 0.5)
    {
      aBackMargin = std::min(aBackMargin, 0.5 * (theFeat.TMin - aTBackObstacle));
    }
    aBackMargin   = std::max(aBackMargin, 0.2);
    theBackMargin = aBackMargin;
    theTBackTool  = theFeat.TMin - aBackMargin;
  }
}

//! Builds the collision-free extended cavity solid tool for BOPAlgo_CUT.
TopoDS_Shape buildCavityCutTool(
  const InnerFeatureInfo&                                       theFeat,
  const TopoDS_Shape&                                           theCavOrigSolid,
  const ChFiDS_Map&                                             theEFMap,
  const TopoDS_Shape&                                           theFilletShape,
  const TopoDS_Compound&                                        theNewFilletFaces,
  const NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>& theNewFaceMap)
{
  double aTBackTool  = 0.0;
  double aTFrontTool = 0.0;
  double aBackMargin = 0.0;
  computeCollisionFreeToolBounds(theFeat,
                                 theFilletShape,
                                 theNewFilletFaces,
                                 theNewFaceMap,
                                 aTBackTool,
                                 aTFrontTool,
                                 aBackMargin);

  const double aLength = aTFrontTool - aTBackTool;
  if (aLength <= Precision::Confusion())
  {
    return TopoDS_Shape();
  }

  if (theFeat.ToolMode == ToolMode_SimpleCyl)
  {
    const gp_Pnt aBaseP = theFeat.AxisOrigin.Translated(aTBackTool * gp_Vec(theFeat.DirExt));
    gp_Ax2       aCylAx(aBaseP, theFeat.DirExt);
    if (theFeat.TouchesConvex && theFeat.IsBlind)
    {
      // Place cylinder seam edge at the point of deepest convex fillet drop so a partial
      // remaining blind hole wall is not split by the periodic seam edge.
      double                         aMinFilT = RealLast();
      gp_Pnt                         aDeepPt;
      bool                           aFoundDeep = false;
      IntCurvesFace_ShapeIntersector aDeepInter;
      aDeepInter.Load(theNewFilletFaces, Precision::Confusion());
      for (const gp_Pnt& aP : theFeat.SamplePointsOnSup)
      {
        aDeepInter.Perform(gp_Lin(aP, theFeat.DirExt.Reversed()), -1.e-3, 1.e6);
        if (aDeepInter.IsDone())
        {
          for (int k = 1; k <= aDeepInter.NbPnt(); ++k)
          {
            const double aT =
              gp_Vec(theFeat.AxisOrigin, aDeepInter.Pnt(k)).Dot(gp_Vec(theFeat.DirExt));
            if (aT < aMinFilT)
            {
              aMinFilT   = aT;
              aDeepPt    = aP;
              aFoundDeep = true;
            }
          }
        }
      }
      if (aFoundDeep)
      {
        gp_Vec aRadV(theFeat.AxisOrigin, aDeepPt);
        aRadV -= aRadV.Dot(gp_Vec(theFeat.DirExt)) * gp_Vec(theFeat.DirExt);
        if (aRadV.SquareMagnitude() > Precision::SquareConfusion())
        {
          aCylAx = gp_Ax2(aBaseP, theFeat.DirExt, gp_Dir(aRadV));
        }
      }
    }
    TopoDS_Shape aCyl =
      BRepPrimAPI_MakeCylinder(aCylAx, theFeat.Radius, aLength).Shape();
    if (theFeat.HasDrillTipCone)
    {
      const double aTipH = theFeat.TMin - theFeat.DrillTipMin;
      if (aTipH > Precision::Confusion())
      {
        const gp_Pnt aTipP =
          theFeat.AxisOrigin.Translated(theFeat.DrillTipMin * gp_Vec(theFeat.DirExt));
        TopoDS_Shape aTip =
          BRepPrimAPI_MakeCone(gp_Ax2(aTipP, theFeat.DirExt), 0.0, theFeat.Radius, aTipH).Shape();
        TopoDS_Shape aFused = fuseShapes(aCyl, {aTip});
        if (!aFused.IsNull())
        {
          aCyl = aFused;
        }
      }
    }
    return aCyl;
  }

  if (theFeat.ToolMode == ToolMode_SimpleCone)
  {
    double aTB = aTBackTool;
    double aTF = aTFrontTool;
    double aRB = theFeat.Radius + aTB * theFeat.ConeTan;
    double aRF = theFeat.Radius + aTF * theFeat.ConeTan;
    if (aRB < 0.0)
    {
      if (std::abs(theFeat.ConeTan) > Precision::Confusion())
      {
        aTB = -theFeat.Radius / theFeat.ConeTan;
      }
      aRB = 0.0;
    }
    if (aRF < 0.0)
    {
      if (std::abs(theFeat.ConeTan) > Precision::Confusion())
      {
        aTF = -theFeat.Radius / theFeat.ConeTan;
      }
      aRF = 0.0;
    }
    if (aTF - aTB <= Precision::Confusion()
        || (aRB <= Precision::Confusion() && aRF <= Precision::Confusion()))
    {
      return TopoDS_Shape();
    }
    const gp_Pnt aBaseP = theFeat.AxisOrigin.Translated(aTB * gp_Vec(theFeat.DirExt));
    return BRepPrimAPI_MakeCone(gp_Ax2(aBaseP, theFeat.DirExt), aRB, aRF, aTF - aTB).Shape();
  }

  if (theFeat.ToolMode == ToolMode_SimplePrism)
  {
    TopoDS_Face aFw = makeOrientedWireFace(theFeat.SupportPlane, theFeat.Wire);
    if (aFw.IsNull())
    {
      return TopoDS_Shape();
    }
    gp_Trsf aTrsf;
    aTrsf.SetTranslation((aTBackTool - theFeat.TSupRef) * gp_Vec(theFeat.DirExt));
    TopoDS_Shape aFwShifted = BRepBuilderAPI_Transform(aFw, aTrsf, true).Shape();
    return BRepPrimAPI_MakePrism(aFwShifted, aLength * gp_Vec(theFeat.DirExt), true).Shape();
  }

  // General modes require the exact original cavity solid extracted via CUT(aCleanShape, myShape)
  if (theCavOrigSolid.IsNull())
  {
    return TopoDS_Shape();
  }

  const double aCavDepth = std::max(0.5, theFeat.TSupRef - theFeat.TMin);
  const double aOverlap  = std::min(0.5, 0.2 * aCavDepth);
  std::vector<TopoDS_Shape> aExtTools;

  if (theFeat.ToolMode == ToolMode_GeneralDraftedPlanarExt)
  {
    TopoDS_Shape aFrustum =
      buildDraftedPlanarFrustum(theFeat, theEFMap, -aOverlap, aTFrontTool - theFeat.TSupRef);
    if (aFrustum.IsNull())
    {
      // Fallback to normal prism extension if frustum pinches
      TopoDS_Face aFw = makeOrientedWireFace(theFeat.SupportPlane, theFeat.Wire);
      if (aFw.IsNull())
      {
        return TopoDS_Shape();
      }
      gp_Trsf aTrsf;
      aTrsf.SetTranslation(-aOverlap * gp_Vec(theFeat.DirExt));
      TopoDS_Shape aFwShifted = BRepBuilderAPI_Transform(aFw, aTrsf, true).Shape();
      aFrustum =
        BRepPrimAPI_MakePrism(aFwShifted,
                              (aTFrontTool - theFeat.TSupRef + aOverlap) * gp_Vec(theFeat.DirExt),
                              true)
          .Shape();
    }
    aExtTools.push_back(aFrustum);
  }
  else
  {
    // ToolMode_GeneralPrismExt or ToolMode_GeneralNormalFallback
    TopoDS_Face aFw = makeOrientedWireFace(theFeat.SupportPlane, theFeat.Wire);
    if (aFw.IsNull())
    {
      return TopoDS_Shape();
    }
    gp_Trsf aTrsf;
    aTrsf.SetTranslation(-aOverlap * gp_Vec(theFeat.DirExt));
    TopoDS_Shape aFwShifted = BRepBuilderAPI_Transform(aFw, aTrsf, true).Shape();
    TopoDS_Shape aFrontExt =
      BRepPrimAPI_MakePrism(aFwShifted,
                            (aTFrontTool - theFeat.TSupRef + aOverlap) * gp_Vec(theFeat.DirExt),
                            true)
        .Shape();
    aExtTools.push_back(aFrontExt);
  }

  // Back exit extensions for general through-cavities (e.g., stepped counterbore)
  if (theFeat.IsThrough && aBackMargin > Precision::Confusion())
  {
    const size_t aNbExit = std::min(theFeat.BackExitWires.size(), theFeat.BackExitPlanes.size());
    for (size_t idx = 0; idx < aNbExit; ++idx)
    {
      TopoDS_Face aBw =
        makeOrientedWireFace(theFeat.BackExitPlanes[idx], theFeat.BackExitWires[idx]);
      if (aBw.IsNull())
      {
        continue;
      }
      gp_Trsf aTrsf;
      aTrsf.SetTranslation(aOverlap * gp_Vec(theFeat.DirExt));
      TopoDS_Shape aBwShifted = BRepBuilderAPI_Transform(aBw, aTrsf, true).Shape();
      TopoDS_Shape aBackExt =
        BRepPrimAPI_MakePrism(aBwShifted, -(aBackMargin + aOverlap) * gp_Vec(theFeat.DirExt), true)
          .Shape();
      aExtTools.push_back(aBackExt);
    }
  }

  TopoDS_Shape aFusedTool = fuseShapes(theCavOrigSolid, aExtTools);
  if (aFusedTool.IsNull())
  {
    return TopoDS_Shape();
  }
  // Unify coplanar / coaxial faces on the cut tool itself (never on the final solid)
  // so internal overlap seams do not split cavity walls in the final result.
  try
  {
    ShapeUpgrade_UnifySameDomain aUni(aFusedTool, true, true, false);
    aUni.Build();
    if (!aUni.Shape().IsNull() && BRepCheck_Analyzer(aUni.Shape()).IsValid())
    {
      return aUni.Shape();
    }
  }
  catch (const Standard_Failure&)
  {
  }
  return aFusedTool;
}

//! Extends a protrusion solid downward along -DirExt past a dropped convex fillet surface,
//! clamped safely above any opposite bottom/back solid face.
TopoDS_Shape buildConvexProtrusionSolid(
  const InnerFeatureInfo&                                       theFeat,
  const TopoDS_Shape&                                           theBossOrigSolid,
  const ChFiDS_Map&                                             theEFMap,
  const TopoDS_Shape&                                           theFilletShape,
  const TopoDS_Compound&                                        theNewFilletFaces,
  const NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>& theNewFaceMap)
{
  if (theBossOrigSolid.IsNull())
  {
    return TopoDS_Shape();
  }

  // 1) Raycast along -DirExt against new fillet faces to find deepest convex drop aTFilMin.
  double                         aTFilMin = theFeat.TSupRef;
  bool                           aHitFil  = false;
  IntCurvesFace_ShapeIntersector aFilInter;
  aFilInter.Load(theNewFilletFaces, Precision::Confusion());
  for (const gp_Pnt& aP : theFeat.SamplePointsOnSup)
  {
    aFilInter.Perform(gp_Lin(aP, theFeat.DirExt.Reversed()), -1.e-3, 1.e6);
    if (aFilInter.IsDone())
    {
      for (int k = 1; k <= aFilInter.NbPnt(); ++k)
      {
        const double aT =
          gp_Vec(theFeat.AxisOrigin, aFilInter.Pnt(k)).Dot(gp_Vec(theFeat.DirExt));
        if (aT < aTFilMin)
        {
          aTFilMin = aT;
          aHitFil  = true;
        }
      }
    }
  }
  if (!aHitFil || (theFeat.TSupRef - aTFilMin) <= Precision::Confusion())
  {
    return theBossOrigSolid;
  }

  // 2) Raycast along -DirExt against non-fillet faces of theFilletShape to clamp above bottom wall.
  double                         aTBackObstacle = RealFirst();
  IntCurvesFace_ShapeIntersector aSolidInter;
  aSolidInter.Load(theFilletShape, Precision::Confusion());
  for (const gp_Pnt& aP : theFeat.SamplePointsOnSup)
  {
    aSolidInter.Perform(gp_Lin(aP, theFeat.DirExt.Reversed()), 1.e-3, 1.e6);
    if (aSolidInter.IsDone())
    {
      for (int k = 1; k <= aSolidInter.NbPnt(); ++k)
      {
        if (theNewFaceMap.Contains(aSolidInter.Face(k)))
        {
          continue;
        }
        const double aT =
          gp_Vec(theFeat.AxisOrigin, aSolidInter.Pnt(k)).Dot(gp_Vec(theFeat.DirExt));
        if (aT < aTFilMin - 1.e-2)
        {
          aTBackObstacle = std::max(aTBackObstacle, aT);
        }
      }
    }
  }

  double aDownMargin = 3.0;
  if (aTBackObstacle > RealFirst() * 0.5)
  {
    const double aGap = aTFilMin - aTBackObstacle;
    aDownMargin       = std::min(aDownMargin, 0.5 * aGap);
    aDownMargin       = std::max(aDownMargin, std::min(0.2, 0.5 * aGap));
  }
  else
  {
    aDownMargin = std::max(aDownMargin, 0.2);
  }
  const double aTDownTool  = aTFilMin - aDownMargin;
  const double aBossHeight = std::max(0.5, theFeat.TMax - theFeat.TSupRef);
  const double aOverlap    = std::min(0.5, 0.2 * aBossHeight);
  const double aTTopTool   = theFeat.TSupRef + aOverlap;
  const double aExtLen     = aTTopTool - aTDownTool;
  if (aExtLen <= Precision::Confusion())
  {
    return theBossOrigSolid;
  }

  // 3) Build downward extension solid using the classified wall geometry.
  TopoDS_Shape aDownExt;
  if (theFeat.ToolMode == ToolMode_SimpleCyl)
  {
    const gp_Pnt aBaseP = theFeat.AxisOrigin.Translated(aTDownTool * gp_Vec(theFeat.DirExt));
    aDownExt =
      BRepPrimAPI_MakeCylinder(gp_Ax2(aBaseP, theFeat.DirExt), theFeat.Radius, aExtLen).Shape();
  }
  else if (theFeat.ToolMode == ToolMode_SimpleCone)
  {
    double aTB = aTDownTool;
    double aTF = aTTopTool;
    double aRB = theFeat.Radius + aTB * theFeat.ConeTan;
    double aRF = theFeat.Radius + aTF * theFeat.ConeTan;
    if (aRB < 0.0)
    {
      if (std::abs(theFeat.ConeTan) > Precision::Confusion())
      {
        aTB = -theFeat.Radius / theFeat.ConeTan;
      }
      aRB = 0.0;
    }
    if (aRF < 0.0)
    {
      if (std::abs(theFeat.ConeTan) > Precision::Confusion())
      {
        aTF = -theFeat.Radius / theFeat.ConeTan;
      }
      aRF = 0.0;
    }
    if (aTF - aTB > Precision::Confusion()
        && (aRB > Precision::Confusion() || aRF > Precision::Confusion()))
    {
      const gp_Pnt aBaseP = theFeat.AxisOrigin.Translated(aTB * gp_Vec(theFeat.DirExt));
      aDownExt = BRepPrimAPI_MakeCone(gp_Ax2(aBaseP, theFeat.DirExt), aRB, aRF, aTF - aTB).Shape();
    }
  }
  else if (theFeat.ToolMode == ToolMode_GeneralDraftedPlanarExt)
  {
    aDownExt =
      buildDraftedPlanarFrustum(theFeat, theEFMap, aTDownTool - theFeat.TSupRef, aOverlap);
  }

  if (aDownExt.IsNull())
  {
    // ToolMode_SimplePrism, ToolMode_GeneralNormalFallback, or frustum pinch fallback
    TopoDS_Face aFw = makeOrientedWireFace(theFeat.SupportPlane, theFeat.Wire);
    if (aFw.IsNull())
    {
      return TopoDS_Shape();
    }
    gp_Trsf aTrsf;
    aTrsf.SetTranslation((aTDownTool - theFeat.TSupRef) * gp_Vec(theFeat.DirExt));
    TopoDS_Shape aFwShifted = BRepBuilderAPI_Transform(aFw, aTrsf, true).Shape();
    aDownExt = BRepPrimAPI_MakePrism(aFwShifted, aExtLen * gp_Vec(theFeat.DirExt), true).Shape();
  }

  TopoDS_Shape aFusedBoss = fuseShapes(theBossOrigSolid, {aDownExt});
  if (aFusedBoss.IsNull())
  {
    return TopoDS_Shape();
  }
  // Unify coplanar / coaxial faces on the boss tool itself (never on the final solid)
  // so internal overlap seams at SupportPlane do not split boss walls in the final result.
  try
  {
    ShapeUpgrade_UnifySameDomain aUni(aFusedBoss, true, true, false);
    aUni.Build();
    if (!aUni.Shape().IsNull() && BRepCheck_Analyzer(aUni.Shape()).IsValid())
    {
      return aUni.Shape();
    }
  }
  catch (const Standard_Failure&)
  {
  }
  return aFusedBoss;
}

//! Matches solid components from a compound/solid shape to a feature by minimum distance to
//! the feature's sample points on SupportFace.
TopoDS_Shape matchSolidComponent(const std::vector<TopoDS_Solid>& theSolids,
                                 const std::vector<gp_Pnt>&       theSamplePts)
{
  if (theSolids.empty() || theSamplePts.empty())
  {
    return TopoDS_Shape();
  }
  if (theSolids.size() == 1)
  {
    return theSolids[0];
  }

  // Build a probe vertex at a representative sample point (prefer wire point, not centroid,
  // since a hollow boss has empty space at its centroid!)
  std::vector<TopoDS_Vertex> aProbes;
  const size_t               aStep = std::max<size_t>(1, theSamplePts.size() / 4);
  for (size_t i = 0; i < theSamplePts.size(); i += aStep)
  {
    aProbes.push_back(BRepBuilderAPI_MakeVertex(theSamplePts[i]).Vertex());
  }

  int    aBestIdx  = -1;
  double aBestDist = RealLast();
  for (int idx = 0; idx < static_cast<int>(theSolids.size()); ++idx)
  {
    double aMinD = RealLast();
    for (const TopoDS_Vertex& aV : aProbes)
    {
      BRepExtrema_DistShapeShape aDist(aV, theSolids[idx]);
      if (aDist.IsDone())
      {
        aMinD = std::min(aMinD, aDist.Value());
        if (aMinD < 1.e-4)
        {
          break;
        }
      }
    }
    if (aMinD < aBestDist)
    {
      aBestDist = aMinD;
      aBestIdx  = idx;
    }
  }
  if (aBestIdx >= 0 && aBestDist < 1.e-1)
  {
    return theSolids[aBestIdx];
  }
  return TopoDS_Shape();
}

//! Collects all TopAbs_SOLID components from a shape.
std::vector<TopoDS_Solid> collectSolids(const TopoDS_Shape& theShape)
{
  std::vector<TopoDS_Solid> aRes;
  if (theShape.IsNull())
  {
    return aRes;
  }
  for (TopExp_Explorer aEx(theShape, TopAbs_SOLID); aEx.More(); aEx.Next())
  {
    aRes.push_back(TopoDS::Solid(aEx.Current()));
  }
  return aRes;
}

//! Builds a BRepTools_History capturing aSubBuilder's transformation from aCleanShape -> aFilletShape.
occ::handle<BRepTools_History> buildSubFilletHistory(const TopoDS_Shape& theCleanShape,
                                                     ChFi3d_FilBuilder&  theSub)
{
  occ::handle<BRepTools_History> aHist = new BRepTools_History();
  const TopoDS_Shape             aRes  = theSub.Shape();
  if (aRes.IsNull() || theSub.Builder().IsNull())
  {
    return aHist;
  }

  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aResMap;
  TopExp::MapShapes(aRes, aResMap);

  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aCleanMap;
  TopExp::MapShapes(theCleanShape, aCleanMap);

  const occ::handle<TopOpeBRepBuild_HBuilder> aHB = theSub.Builder();
  for (int i = 1; i <= aCleanMap.Extent(); ++i)
  {
    const TopoDS_Shape& aS = aCleanMap(i);
    if (!BRepTools_History::IsSupportedType(aS))
    {
      continue;
    }

    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aModSet;
    bool                                                   aHasMod = false;
    const TopAbs_State aStates[3] = {TopAbs_OUT, TopAbs_IN, TopAbs_ON};
    for (TopAbs_State aSt : aStates)
    {
      if (aHB->IsSplit(aS, aSt))
      {
        for (NCollection_List<TopoDS_Shape>::Iterator aIt(aHB->Splits(aS, aSt)); aIt.More();
             aIt.Next())
        {
          if (BRepTools_History::IsSupportedType(aIt.Value()) && aModSet.Add(aIt.Value()))
          {
            aHist->AddModified(aS, aIt.Value());
            aHasMod = true;
          }
        }
      }
    }

    if (!aHasMod && !aResMap.Contains(aS))
    {
      aHist->Remove(aS);
    }

    if (aS.ShapeType() == TopAbs_EDGE || aS.ShapeType() == TopAbs_VERTEX)
    {
      const NCollection_List<TopoDS_Shape>& aGen = theSub.Generated(aS);
      for (NCollection_List<TopoDS_Shape>::Iterator aIt(aGen); aIt.More(); aIt.Next())
      {
        if (BRepTools_History::IsSupportedType(aIt.Value()) && !aModSet.Contains(aIt.Value()))
        {
          aHist->AddGenerated(aS, aIt.Value());
        }
      }
    }
  }
  return aHist;
}

} // namespace

//=================================================================================================

bool ChFi3d_InnerHoleHandler::TryComputeWithInnerHoles(ChFi3d_Builder& theBuilder)
{
  ChFi3d_FilBuilder* aFilBuilder = dynamic_cast<ChFi3d_FilBuilder*>(&theBuilder);
  if (aFilBuilder == nullptr)
  {
    return false;
  }

  // Must contain at least one solid.
  TopExp_Explorer aExpSol(theBuilder.myShape, TopAbs_SOLID);
  if (!aExpSol.More())
  {
    return false;
  }

  // Collect all spine edges and vertices across all contours so inner wires
  // containing a spine edge (e.g. boss-on-big-base) are never mistaken for features.
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSpineEdgeMap;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSpineVtxMap;
  for (NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator aIt(theBuilder.myListStripe);
       aIt.More();
       aIt.Next())
  {
    const occ::handle<ChFiDS_Spine>& aSp = aIt.Value()->Spine();
    if (aSp.IsNull())
    {
      continue;
    }
    for (int ie = 1; ie <= aSp->NbEdges(); ++ie)
    {
      const TopoDS_Edge& aE = aSp->Edges(ie);
      aSpineEdgeMap.Add(aE);
      for (TopExp_Explorer aEv(aE, TopAbs_VERTEX); aEv.More(); aEv.Next())
      {
        aSpineVtxMap.Add(aEv.Current());
      }
    }
  }

  // Scan planar support faces of all spine edges (concave & convex, straight & curved,
  // standard & cliff-edge) for intruding inner features (cavities and raised protrusions).
  std::vector<InnerFeatureInfo>                                  aFeatures;
  std::vector<std::vector<gp_Pnt>>                               aFeatCovPts;
  std::vector<std::vector<bool>>                                 aFeatPtCovered;
  NCollection_DataMap<TopoDS_Shape, int, TopTools_ShapeMapHasher> aWireToIdx;
  const double aTol = std::max(10.0 * theBuilder.tolapp3d, 1.e-3);

  for (NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator aIt(theBuilder.myListStripe);
       aIt.More();
       aIt.Next())
  {
    occ::handle<ChFiDS_FilSpine> aFsp = occ::down_cast<ChFiDS_FilSpine>(aIt.Value()->Spine());
    if (aFsp.IsNull())
    {
      continue;
    }
    aFsp->Load();

    TopAbs_Orientation aRefOr1 = TopAbs_FORWARD, aRefOr2 = TopAbs_FORWARD;
    int                aRefChoix = 0;
    theBuilder.StripeOrientations(aFsp, aRefOr1, aRefOr2, aRefChoix);

    for (int ie = 1; ie <= aFsp->NbEdges(); ++ie)
    {
      occ::handle<BRepAdaptor_Surface> aHS1, aHS2;
      theBuilder.ConexFaces(aFsp, ie, aHS1, aHS2);
      if (aHS1.IsNull() || aHS2.IsNull())
      {
        continue;
      }

      const bool aIsPln[2] = {aHS1->GetType() == GeomAbs_Plane, aHS2->GetType() == GeomAbs_Plane};
      if (!aIsPln[0] && !aIsPln[1])
      {
        continue;
      }

      const TopoDS_Face aFaces[2] = {aHS1->Face(), aHS2->Face()};

      // O(1) fast-path gate: skip spine edge if no planar support face has > 1 wire.
      bool aHasInnerOnPln[2] = {false, false};
      for (int s = 0; s < 2; ++s)
      {
        if (!aIsPln[s])
        {
          continue;
        }
        int aNW = 0;
        for (TopExp_Explorer aExW(aFaces[s], TopAbs_WIRE); aExW.More(); aExW.Next())
        {
          if (++aNW > 1)
          {
            aHasInnerOnPln[s] = true;
            break;
          }
        }
      }
      if (!aHasInnerOnPln[0] && !aHasInnerOnPln[1])
      {
        continue;
      }

      const double aRad = aFsp->IsConstant(ie) ? aFsp->Radius(ie) : aFsp->MaxRadFromSeqAndLaws();
      if (aRad <= theBuilder.tolapp3d)
      {
        continue;
      }

      const double aFirstPar = aFsp->FirstParameter(ie);
      const double aLastPar  = aFsp->LastParameter(ie);
      const double aSpineLen = aLastPar - aFirstPar;
      if (aSpineLen <= theBuilder.tolapp3d)
      {
        continue;
      }

      const TopoDS_Edge        aSpE         = aFsp->Edges(ie);
      const BRepAdaptor_Curve& aSpineCurve  = aFsp->CurrentElementarySpine(ie);
      const bool               aIsLineSpine = (aSpineCurve.GetType() == GeomAbs_Line);

      gp_Dir aAxis(1.0, 0.0, 0.0);
      gp_Pnt aPv(0.0, 0.0, 0.0);
      if (aIsLineSpine)
      {
        gp_Pnt aPStart;
        gp_Vec aVStart;
        aFsp->D1(aFirstPar, aPStart, aVStart);
        if (aVStart.SquareMagnitude() < Precision::SquareConfusion())
        {
          continue;
        }
        aAxis = gp_Dir(aVStart);
        aPv   = aPStart;
        if (aIsPln[0] && aIsPln[1])
        {
          IntAna_QuadQuadGeo aLInt(aHS1->Plane(),
                                   aHS2->Plane(),
                                   Precision::Angular(),
                                   Precision::Confusion());
          if (aLInt.IsDone() && aLInt.NbSolutions() >= 1)
          {
            aPv = ElCLib::Value(ElCLib::Parameter(aLInt.Line(1), aPStart), aLInt.Line(1));
          }
        }
      }

      bool             aCandPlanComputed = false;
      ChFi3d_CliffPlan aCandPlan;

      for (int s = 0; s < 2; ++s)
      {
        if (!aHasInnerOnPln[s])
        {
          continue;
        }

        const TopoDS_Face& aFs     = aFaces[s];
        const TopoDS_Face& aOtherF = aFaces[1 - s];
        const gp_Pln       aPlS    = (s == 0) ? aHS1->Plane() : aHS2->Plane();
        const gp_Dir       aNs     = computePlanarSolidNormal(aPlS, aFs);

        // Determine concavity vs convexity at spine edge midpoint.
        gp_Vec aVInOther;
        if (!computeInwardVecOnFace(aSpE, aOtherF, aVInOther))
        {
          continue;
        }
        const double aDotConc = aVInOther.Dot(gp_Vec(aNs));
        if (std::abs(aDotConc) <= 1.e-3)
        {
          continue; // Tangent edge
        }
        const bool aIsConcave = (aDotConc > 1.e-3);

        // Compute outward solid normal of the adjacent face to obtain local dihedral angle.
        gp_Dir aNOther;
        if (aIsPln[1 - s])
        {
          const gp_Pln aPlOther = (s == 0) ? aHS2->Plane() : aHS1->Plane();
          aNOther               = computePlanarSolidNormal(aPlOther, aOtherF);
        }
        else if (!computeFaceSolidNormalAtEdgeMid(aSpE, aOtherF, aNOther))
        {
          continue;
        }

        const double aAng = aNs.Angle(aNOther);
        if (aAng <= Precision::Angular() || aAng >= M_PI - Precision::Angular())
        {
          continue;
        }
        const double aDFree = aRad * std::tan(0.5 * aAng);

        gp_Dir aVtS(1.0, 0.0, 0.0);
        if (aIsLineSpine)
        {
          gp_Vec aVInS;
          if (!computeInwardVecOnFace(aSpE, aFs, aVInS))
          {
            continue;
          }
          aVtS = aAxis.Crossed(aNs);
          if (aVtS.Dot(aVInS) < 0.0)
          {
            aVtS.Reverse();
          }
        }

        const TopoDS_Wire aOuterWire = BRepTools::OuterWire(aFs);
        const bool        aUseCliff =
          aIsConcave && aIsPln[0] && aIsPln[1] && aIsLineSpine
          && (theBuilder.myOverflowMode != ChFi3d_OverflowNone);

        double aDReach    = aDFree;
        double aUMinBound = 0.0;
        double aUMaxBound = aSpineLen;

        if (aUseCliff)
        {
          if (!aCandPlanComputed)
          {
            TopAbs_Orientation aOr1 = aFaces[0].Orientation();
            TopAbs_Orientation aOr2 = aFaces[1].Orientation();
            ChFi3d::NextSide(aOr1, aOr2, aRefOr1, aRefOr2, aRefChoix);
            ChFi3d_CliffEdgeFinder::FindCandidates(aFsp,
                                                   ie,
                                                   aHS1,
                                                   aHS2,
                                                   aOr1,
                                                   aOr2,
                                                   aRad,
                                                   theBuilder.myOverflowMode,
                                                   theBuilder.myEFMap,
                                                   theBuilder.tolapp3d,
                                                   aCandPlan);
            aCandPlanComputed = true;
          }

          double aOuterUMin = 0.0, aOuterUMax = aSpineLen;
          double aOuterDMax = 0.0;
          for (TopExp_Explorer aExOE(aOuterWire, TopAbs_EDGE); aExOE.More(); aExOE.Next())
          {
            const TopoDS_Edge& aOE = TopoDS::Edge(aExOE.Current());
            if (BRep_Tool::Degenerated(aOE))
            {
              continue;
            }
            BRepAdaptor_Curve aBC(aOE);
            const double      aEf = aBC.FirstParameter();
            const double      aEl = aBC.LastParameter();
            if (aEl - aEf <= Precision::PConfusion())
            {
              continue;
            }
            for (int k = 0; k <= 4; ++k)
            {
              const gp_Pnt aPt = aBC.Value(aEf + (aEl - aEf) * (0.25 * k));
              const gp_Vec aRel(aPv, aPt);
              const double aU = aRel.Dot(gp_Vec(aAxis));
              const double aD = aRel.Dot(gp_Vec(aVtS));
              aOuterUMin      = std::min(aOuterUMin, aU);
              aOuterUMax      = std::max(aOuterUMax, aU);
              aOuterDMax      = std::max(aOuterDMax, aD);
            }
          }

          aDReach = std::min(aOuterDMax,
                             estimateSideReach(aCandPlan,
                                               s + 1,
                                               aDFree,
                                               aFirstPar,
                                               aSpineLen,
                                               theBuilder.myOverflowMode,
                                               theBuilder.cliffSelectPolicy(),
                                               aFs,
                                               aPlS,
                                               aPv,
                                               aAxis,
                                               aVtS,
                                               theBuilder.tolapp3d));
          aUMinBound = aOuterUMin;
          aUMaxBound = aOuterUMax;
        }

        // Helper to test wire sample points against this spine edge and mark coverage.
        auto evalEdgeIntrusion = [&](const std::vector<gp_Pnt>& thePts,
                                     std::vector<bool>&         theCovFlags) -> bool {
          if (thePts.empty())
          {
            return false;
          }
          if (aIsLineSpine)
          {
            double aWUMin = RealLast(), aWUMax = RealFirst();
            double aWDMin = RealLast();
            for (const gp_Pnt& aPt : thePts)
            {
              const gp_Vec aRel(aPv, aPt);
              const double aU = aRel.Dot(gp_Vec(aAxis));
              const double aD = aRel.Dot(gp_Vec(aVtS));
              aWUMin          = std::min(aWUMin, aU);
              aWUMax          = std::max(aWUMax, aU);
              aWDMin          = std::min(aWDMin, aD);
            }
            if (aWDMin >= aDReach - aTol || aWUMax <= aUMinBound + aTol
                || aWUMin >= aUMaxBound - aTol)
            {
              return false;
            }
            for (size_t pi = 0; pi < thePts.size(); ++pi)
            {
              const gp_Vec aRel(aPv, thePts[pi]);
              const double aU = aRel.Dot(gp_Vec(aAxis));
              const double aD = aRel.Dot(gp_Vec(aVtS));
              if (aD <= aDReach + aTol && aU >= aUMinBound - aTol && aU <= aUMaxBound + aTol)
              {
                theCovFlags[pi] = true;
              }
            }
            return true;
          }
          else
          {
            double              aDistMin = RealLast();
            std::vector<double> aDists(thePts.size(), RealLast());
            for (size_t pi = 0; pi < thePts.size(); ++pi)
            {
              BRepExtrema_DistShapeShape aDist(BRepBuilderAPI_MakeVertex(thePts[pi]).Vertex(),
                                               aSpE);
              if (aDist.IsDone())
              {
                aDists[pi] = aDist.Value();
                aDistMin   = std::min(aDistMin, aDists[pi]);
              }
            }
            if (aDistMin >= aDReach - aTol)
            {
              return false;
            }
            for (size_t pi = 0; pi < thePts.size(); ++pi)
            {
              if (aDists[pi] <= aDReach + aTol)
              {
                theCovFlags[pi] = true;
              }
            }
            return true;
          }
        };

        for (TopExp_Explorer aExW(aFs, TopAbs_WIRE); aExW.More(); aExW.Next())
        {
          const TopoDS_Wire& aW = TopoDS::Wire(aExW.Current());
          if (aW.IsSame(aOuterWire))
          {
            continue;
          }

          // If this wire was already registered by another spine edge, aggregate flags & coverage.
          if (aWireToIdx.IsBound(aW))
          {
            const int aIdx = aWireToIdx.Find(aW);
            if (evalEdgeIntrusion(aFeatCovPts[aIdx], aFeatPtCovered[aIdx]))
            {
              aFeatures[aIdx].TouchesConcave |= aIsConcave;
              aFeatures[aIdx].TouchesConvex |= !aIsConcave;
            }
            continue;
          }

          // Skip inner wire touching any spine edge/vertex (e.g., boss footprint on big base).
          bool aTouchesSpine = false;
          for (TopExp_Explorer aExE(aW, TopAbs_EDGE); aExE.More(); aExE.Next())
          {
            if (aSpineEdgeMap.Contains(aExE.Current()))
            {
              aTouchesSpine = true;
              break;
            }
          }
          if (!aTouchesSpine)
          {
            for (TopExp_Explorer aExV(aW, TopAbs_VERTEX); aExV.More(); aExV.Next())
            {
              if (aSpineVtxMap.Contains(aExV.Current()))
              {
                aTouchesSpine = true;
                break;
              }
            }
          }
          if (aTouchesSpine)
          {
            continue;
          }

          // Sample wire points and classify convexity vs concavity of wire edges.
          std::vector<gp_Pnt> aWirePts;
          bool                aAllConvex  = true;
          bool                aAllConcave = true;
          int                 aNbEdges    = 0;

          for (TopExp_Explorer aExE(aW, TopAbs_EDGE); aExE.More(); aExE.Next())
          {
            const TopoDS_Edge& aE = TopoDS::Edge(aExE.Current());
            if (BRep_Tool::Degenerated(aE))
            {
              continue;
            }
            ++aNbEdges;
            BRepAdaptor_Curve aBC(aE);
            const double      aEf = aBC.FirstParameter();
            const double      aEl = aBC.LastParameter();
            if (aEl - aEf > Precision::PConfusion())
            {
              const int aNSamp = (aBC.GetType() == GeomAbs_Line) ? 8 : 16;
              for (int k = 0; k < aNSamp; ++k)
              {
                aWirePts.push_back(
                  aBC.Value(aEf + (aEl - aEf) * (static_cast<double>(k) / aNSamp)));
              }
            }

            if (!theBuilder.myEFMap.Contains(aE))
            {
              aAllConvex  = false;
              aAllConcave = false;
              break;
            }
            TopoDS_Face aFAdj;
            for (NCollection_List<TopoDS_Shape>::Iterator aItF(theBuilder.myEFMap(aE));
                 aItF.More();
                 aItF.Next())
            {
              const TopoDS_Face& aCand = TopoDS::Face(aItF.Value());
              if (!aCand.IsSame(aFs))
              {
                aFAdj = aCand;
                break;
              }
            }
            gp_Vec aVInAdj;
            if (aFAdj.IsNull() || ChFi3d::IsTangentFaces(aE, aFs, aFAdj)
                || !computeInwardVecOnFace(aE, aFAdj, aVInAdj))
            {
              aAllConvex  = false;
              aAllConcave = false;
              break;
            }
            const double aDot = aVInAdj.Dot(gp_Vec(aNs));
            if (aDot >= -1.e-3)
            {
              aAllConvex = false;
            }
            if (aDot <= 1.e-3)
            {
              aAllConcave = false;
            }
          }

          if (aNbEdges == 0 || (!aAllConvex && !aAllConcave) || aWirePts.empty())
          {
            continue;
          }

          std::vector<bool> aCovFlags(aWirePts.size(), false);
          if (!evalEdgeIntrusion(aWirePts, aCovFlags))
          {
            continue; // Strictly outside fillet footprint
          }

          InnerFeatureInfo aInfo;
          aInfo.SupportFace      = aFs;
          aInfo.SupportPlane     = aPlS;
          aInfo.SupportOutNormal = aNs;
          aInfo.Wire             = aW;
          aInfo.Role             = aAllConvex ? Role_Cavity : Role_Protrusion;
          aInfo.TouchesConcave   = aIsConcave;
          aInfo.TouchesConvex    = !aIsConcave;
          if (aInfo.Role == Role_Cavity)
          {
            analyzeCavity(theBuilder.myEFMap, aSpineEdgeMap, aInfo);
          }
          else
          {
            analyzeProtrusion(theBuilder.myEFMap, aSpineEdgeMap, aTol, aInfo);
          }
          const int aNewIdx = static_cast<int>(aFeatures.size());
          aWireToIdx.Bind(aW, aNewIdx);
          aFeatures.push_back(aInfo);
          aFeatCovPts.push_back(std::move(aWirePts));
          aFeatPtCovered.push_back(std::move(aCovFlags));
        }
      }
    }
  }

  // Finalize aggregated multi-edge coverage flags for each detected feature.
  for (size_t idx = 0; idx < aFeatures.size(); ++idx)
  {
    bool aAllCov = !aFeatPtCovered[idx].empty();
    for (bool aC : aFeatPtCovered[idx])
    {
      if (!aC)
      {
        aAllCov = false;
        break;
      }
    }
    aFeatures[idx].IsFullyCovered     = aAllCov;
    aFeatures[idx].IsPartiallyCovered = !aAllCov;
  }

  if (aFeatures.empty())
  {
    return false;
  }

  auto failCleanly = [&]() -> bool {
    theBuilder.done      = false;
    theBuilder.hasresult = false;
    theBuilder.badstripes.Clear();
    for (NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator aIt(theBuilder.myListStripe);
         aIt.More();
         aIt.Next())
    {
      if (!aIt.Value()->Spine().IsNull())
      {
        aIt.Value()->Spine()->SetErrorStatus(ChFiDS_RadiusTooLarge);
      }
      theBuilder.badstripes.Append(aIt.Value());
    }
    return true;
  };

  // Validate support & KeepFeatures refusal rules (aligned with SolidWorks 2026).
  const bool aKeepFeatures = theBuilder.keepFeatures();
  bool       aNeedBossCut  = false;
  bool       aNeedCavCut   = false;
  for (const InnerFeatureInfo& aF : aFeatures)
  {
    if (!aF.IsSupported)
    {
      return failCleanly();
    }
    if (aF.Role == Role_Cavity)
    {
      if (!aKeepFeatures && aF.IsFullyCovered && aF.IsThrough)
      {
        return failCleanly();
      }
      const bool aWillKeep = aKeepFeatures || !aF.IsFullyCovered || !aF.IsBlind;
      if (aWillKeep
          && (aF.ToolMode == ToolMode_GeneralPrismExt
              || aF.ToolMode == ToolMode_GeneralDraftedPlanarExt
              || aF.ToolMode == ToolMode_GeneralNormalFallback))
      {
        aNeedCavCut = true;
      }
    }
    else
    {
      if (!aKeepFeatures && aF.IsFullyCovered && !aF.NestedHoles.empty())
      {
        return failCleanly();
      }
      const bool aWillKeep = aKeepFeatures || !aF.IsFullyCovered;
      if (aWillKeep)
      {
        aNeedBossCut = true;
      }
    }
  }

  try
  {
    OCC_CATCH_SIGNALS

    // Step A: Local feature removal via BOPAlgo_RemoveFeatures
    NCollection_List<TopoDS_Shape>                         aRemoveList;
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aRemoveSet;
    for (const InnerFeatureInfo& aF : aFeatures)
    {
      for (const TopoDS_Face& aFace : aF.RemoveFaces)
      {
        if (aRemoveSet.Add(aFace))
        {
          aRemoveList.Append(aFace);
        }
      }
    }

    BOPAlgo_RemoveFeatures aRF;
    aRF.SetShape(theBuilder.myShape);
    aRF.AddFacesToRemove(aRemoveList);
    aRF.SetRunParallel(false);
    aRF.SetToFillHistory(true);
    aRF.Perform();
    if (aRF.HasErrors() || aRF.HasWarnings() || aRF.Shape().IsNull())
    {
      return failCleanly();
    }

    const TopoDS_Shape             aCleanShape = aRF.Shape();
    occ::handle<BRepTools_History> aHistRem    = aRF.History();

    // Step A2: Universal set-theoretic extraction of original protrusions and general cavities
    std::vector<TopoDS_Solid> aBossSolids;
    if (aNeedBossCut)
    {
      BOPAlgo_BOP aBossCut;
      aBossCut.SetOperation(BOPAlgo_CUT);
      aBossCut.AddArgument(theBuilder.myShape);
      aBossCut.AddTool(aCleanShape);
      aBossCut.SetRunParallel(false);
      aBossCut.Perform();
      if (aBossCut.HasErrors() || aBossCut.Shape().IsNull())
      {
        return failCleanly();
      }
      aBossSolids = collectSolids(aBossCut.Shape());
    }

    std::vector<TopoDS_Solid> aCavOrigSolids;
    if (aNeedCavCut)
    {
      BOPAlgo_BOP aCavCut;
      aCavCut.SetOperation(BOPAlgo_CUT);
      aCavCut.AddArgument(aCleanShape);
      aCavCut.AddTool(theBuilder.myShape);
      aCavCut.SetRunParallel(false);
      aCavCut.Perform();
      if (aCavCut.HasErrors() || aCavCut.Shape().IsNull())
      {
        return failCleanly();
      }
      aCavOrigSolids = collectSolids(aCavCut.Shape());
    }

    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aCleanEdgeMap;
    TopExp::MapShapes(aCleanShape, aCleanEdgeMap);

    // Step B: Run native ChFi3d_FilBuilder on the clean defeatured solid
    ChFi3d_FilBuilder aSub(aCleanShape, aFilBuilder->GetFilletShape(), theBuilder.angular);
    aSub.SetParams(theBuilder.tolappangle,
                   theBuilder.tolesp,
                   theBuilder.tol2d,
                   theBuilder.tolapp3d,
                   theBuilder.tolapp2d,
                   theBuilder.fleche);
    aSub.SetContinuity(theBuilder.myConti, theBuilder.angular);
    aSub.SetOverflowMode(aFilBuilder->GetOverflowMode());
    aSub.SetCliffSelectPolicy(aFilBuilder->GetCliffSelectPolicy());
    aSub.SetKeepFeatures(false);
    aSub.setInInnerHolePass(true);

    for (NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator aIt(theBuilder.myListStripe);
         aIt.More();
         aIt.Next())
    {
      occ::handle<ChFiDS_FilSpine> aFsp = occ::down_cast<ChFiDS_FilSpine>(aIt.Value()->Spine());
      if (aFsp.IsNull() || aFsp->NbEdges() < 1)
      {
        return failCleanly();
      }
      const TopoDS_Edge aFirstClean =
        mapEdgeToClean(aFsp->Edges(1), aHistRem, aCleanEdgeMap, aCleanShape);
      if (aFirstClean.IsNull())
      {
        return failCleanly();
      }

      if (aFsp->IsConstant())
      {
        aSub.Add(aFsp->Radius(), aFirstClean);
      }
      else
      {
        aSub.Add(aFirstClean);
        const int aIC = aSub.Contains(aFirstClean);
        if (aIC <= 0)
        {
          return failCleanly();
        }
        occ::handle<ChFiDS_FilSpine> aSubSp = occ::down_cast<ChFiDS_FilSpine>(aSub.Value(aIC));
        if (!aSubSp.IsNull() && !aFsp->ParAndRad().IsEmpty())
        {
          aFsp->Load();
          aSubSp->Load();
          const double aOrigFirst = aFsp->FirstParameter();
          const double aOrigLast  = aFsp->LastParameter();
          const double aOrigLen   = aOrigLast - aOrigFirst;
          const double aSubFirst  = aSubSp->FirstParameter();
          const double aSubLast   = aSubSp->LastParameter();
          const double aSubLen    = aSubLast - aSubFirst;
          const gp_Pnt aOrigP0    = aFsp->Value(aOrigFirst);
          const gp_Pnt aSubP0     = aSubSp->Value(aSubFirst);
          const gp_Pnt aSubP1     = aSubSp->Value(aSubLast);
          const bool   aReversed  = (aOrigP0.Distance(aSubP1) < aOrigP0.Distance(aSubP0));
          const NCollection_Sequence<gp_XY>& aSeq = aFsp->ParAndRad();
          for (int k = 1; k <= aSeq.Length(); ++k)
          {
            const gp_XY& aPR = aSeq.Value(k);
            double       aFrac =
              (aOrigLen > Precision::PConfusion()) ? ((aPR.X() - aOrigFirst) / aOrigLen) : 0.0;
            aFrac = std::max(0.0, std::min(1.0, aFrac));
            if (aReversed)
            {
              aFrac = 1.0 - aFrac;
            }
            const double aWSub = aSubFirst + aFrac * aSubLen;
            aSub.SetRadius(gp_XY(aWSub, aPR.Y()), aIC, 0);
          }
        }
        else if (!aFsp->Laws().IsEmpty())
        {
          aSub.SetRadius(aFsp->Laws().First(), aIC, 1);
        }
        else
        {
          for (int ie = 1; ie <= aFsp->NbEdges(); ++ie)
          {
            const TopoDS_Edge aEc =
              mapEdgeToClean(aFsp->Edges(ie), aHistRem, aCleanEdgeMap, aCleanShape);
            if (aEc.IsNull())
            {
              return failCleanly();
            }
            if (aFsp->IsConstant(ie))
            {
              aSub.SetRadius(aFsp->Radius(ie), aIC, aEc);
            }
            else
            {
              aSub.SetRadius(aFsp->MaxRadFromSeqAndLaws(), aIC, aEc);
            }
          }
        }
      }

      const int aIC = aSub.Contains(aFirstClean);
      if (aIC > 0)
      {
        const NCollection_List<TopoDS_Edge>& aExpCliffs = aFsp->CliffEdges();
        for (NCollection_List<TopoDS_Edge>::Iterator aItC(aExpCliffs); aItC.More(); aItC.Next())
        {
          const TopoDS_Edge aCEc =
            mapEdgeToClean(aItC.Value(), aHistRem, aCleanEdgeMap, aCleanShape);
          if (!aCEc.IsNull())
          {
            aSub.AddCliffEdge(aIC, aCEc);
          }
        }
      }
    }

    aSub.Compute();
    if (!aSub.IsDone())
    {
      theBuilder.done      = false;
      theBuilder.hasresult = false;
      theBuilder.badstripes.Clear();
      int aIdx = 1;
      for (NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator aIt(theBuilder.myListStripe);
           aIt.More();
           aIt.Next(), ++aIdx)
      {
        const ChFiDS_ErrorStatus aSt =
          (aIdx <= aSub.NbElements()) ? aSub.StripeStatus(aIdx) : ChFiDS_Error;
        if (!aIt.Value()->Spine().IsNull())
        {
          aIt.Value()->Spine()->SetErrorStatus(aSt == ChFiDS_Ok ? ChFiDS_Error : aSt);
        }
        theBuilder.badstripes.Append(aIt.Value());
      }
      return true;
    }

    const TopoDS_Shape aFilletShape = aSub.Shape();

    // Collect new fillet faces for collision-free tool length calculation
    TopoDS_Compound                                        aNewFilletComp;
    BRep_Builder                                           aBB;
    aBB.MakeCompound(aNewFilletComp);
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aNewFaceMap;
    if (!aSub.Builder().IsNull() && !aSub.Builder()->DataStructure().IsNull())
    {
      const int aNbSurf = aSub.Builder()->DataStructure()->NbSurfaces();
      for (int is = 1; is <= aNbSurf; ++is)
      {
        for (NCollection_List<TopoDS_Shape>::Iterator aItF(aSub.Builder()->NewFaces(is));
             aItF.More();
             aItF.Next())
        {
          if (aNewFaceMap.Add(aItF.Value()))
          {
            aBB.Add(aNewFilletComp, aItF.Value());
          }
        }
      }
    }
    else
    {
      // Sub-builder took a post-history path (e.g., V2-1 Tier 2 shallow-wing cliff wedge).
      // Collect newly generated fillet faces (faces in aFilletShape not present in aCleanShape).
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aCleanFaceSet;
      TopExp::MapShapes(aCleanShape, TopAbs_FACE, aCleanFaceSet);
      for (TopExp_Explorer aExF(aFilletShape, TopAbs_FACE); aExF.More(); aExF.Next())
      {
        const TopoDS_Face& aF = TopoDS::Face(aExF.Current());
        if (!aCleanFaceSet.Contains(aF)
            && BRepAdaptor_Surface(aF, false).GetType() == GeomAbs_Cylinder)
        {
          if (aNewFaceMap.Add(aF))
          {
            aBB.Add(aNewFilletComp, aF);
          }
        }
      }
    }

    // Step C1: Re-attach kept raised protrusions via BOPAlgo_FUSE
    NCollection_List<TopoDS_Shape> aFuseTools;
    for (const InnerFeatureInfo& aF : aFeatures)
    {
      if (aF.Role != Role_Protrusion)
      {
        continue;
      }
      if (!aKeepFeatures && aF.IsFullyCovered)
      {
        continue; // Cleanly absorbed/removed (matches SW KeepFeatures=False)
      }
      TopoDS_Shape aBossSol = matchSolidComponent(aBossSolids, aF.SamplePointsOnSup);
      if (aBossSol.IsNull())
      {
        return failCleanly();
      }
      if (aF.TouchesConvex)
      {
        aBossSol = buildConvexProtrusionSolid(aF,
                                              aBossSol,
                                              theBuilder.myEFMap,
                                              aFilletShape,
                                              aNewFilletComp,
                                              aNewFaceMap);
        if (aBossSol.IsNull())
        {
          return failCleanly();
        }
      }
      aFuseTools.Append(aBossSol);
    }

    TopoDS_Shape                   aPostFuseShape = aFilletShape;
    occ::handle<BRepTools_History> aHistFuse;
    if (!aFuseTools.IsEmpty())
    {
      BOPAlgo_BOP aFuse;
      aFuse.SetOperation(BOPAlgo_FUSE);
      aFuse.AddArgument(aFilletShape);
      for (NCollection_List<TopoDS_Shape>::Iterator aItT(aFuseTools); aItT.More(); aItT.Next())
      {
        aFuse.AddTool(aItT.Value());
      }
      aFuse.SetRunParallel(false);
      aFuse.SetToFillHistory(true);
      aFuse.Perform();
      if (aFuse.HasErrors() || aFuse.Shape().IsNull()
          || !BRepCheck_Analyzer(aFuse.Shape()).IsValid())
      {
        return failCleanly();
      }
      aPostFuseShape = aFuse.Shape();
      aHistFuse      = aFuse.History();
    }

    // Step C2: Build and subtract extended cavity tools & nested protrusion through-holes
    NCollection_List<TopoDS_Shape> aCutTools;
    for (const InnerFeatureInfo& aF : aFeatures)
    {
      if (aF.Role == Role_Cavity)
      {
        if (!aKeepFeatures && aF.IsFullyCovered && aF.IsBlind)
        {
          continue; // Cleanly absorbed into fillet (matches SW KeepFeatures=False)
        }
        TopoDS_Shape aCavOrig;
        if (aF.ToolMode == ToolMode_GeneralPrismExt
            || aF.ToolMode == ToolMode_GeneralDraftedPlanarExt
            || aF.ToolMode == ToolMode_GeneralNormalFallback)
        {
          aCavOrig = matchSolidComponent(aCavOrigSolids, aF.SamplePointsOnSup);
        }
        TopoDS_Shape aTool = buildCavityCutTool(aF,
                                                aCavOrig,
                                                theBuilder.myEFMap,
                                                aPostFuseShape,
                                                aNewFilletComp,
                                                aNewFaceMap);
        if (aTool.IsNull())
        {
          return failCleanly();
        }
        aCutTools.Append(aTool);
      }
      else
      {
        // Re-cut any nested through-holes passing through a kept protrusion
        if (!aKeepFeatures && aF.IsFullyCovered)
        {
          continue;
        }
        for (const NestedHoleSpec& aNH : aF.NestedHoles)
        {
          if (!aNH.IsCyl)
          {
            return failCleanly();
          }
          const double aBackT  = aNH.TMin - 3.0;
          const double aFrontT = aNH.TMax + 3.0;
          const double aLen    = aFrontT - aBackT;
          if (aLen <= Precision::Confusion())
          {
            return failCleanly();
          }
          const gp_Pnt aBaseP = aNH.AxisOrigin.Translated(aBackT * gp_Vec(aNH.DirExt));
          TopoDS_Shape aCyl =
            BRepPrimAPI_MakeCylinder(gp_Ax2(aBaseP, aNH.DirExt), aNH.Radius, aLen).Shape();
          aCutTools.Append(aCyl);
        }
      }
    }

    TopoDS_Shape                   aFinalShape = aPostFuseShape;
    occ::handle<BRepTools_History> aHistCut;
    if (!aCutTools.IsEmpty())
    {
      BOPAlgo_BOP aCut;
      aCut.SetOperation(BOPAlgo_CUT);
      aCut.AddArgument(aPostFuseShape);
      for (NCollection_List<TopoDS_Shape>::Iterator aItT(aCutTools); aItT.More(); aItT.Next())
      {
        aCut.AddTool(aItT.Value());
      }
      aCut.SetRunParallel(false);
      aCut.SetToFillHistory(true);
      aCut.Perform();
      if (aCut.HasErrors() || aCut.Shape().IsNull()
          || !BRepCheck_Analyzer(aCut.Shape()).IsValid())
      {
        return failCleanly();
      }
      aFinalShape = aCut.Shape();
      aHistCut    = aCut.History();
    }

    // Step D: Compose full BRepTools_History chain
    occ::handle<BRepTools_History> aTotalHist = new BRepTools_History();
    if (!aHistRem.IsNull())
    {
      aTotalHist->Merge(aHistRem);
    }
    occ::handle<BRepTools_History> aHistSub =
      !aSub.postHistory().IsNull() ? aSub.postHistory() : buildSubFilletHistory(aCleanShape, aSub);
    if (!aHistSub.IsNull())
    {
      aTotalHist->Merge(aHistSub);
    }
    if (!aHistFuse.IsNull())
    {
      aTotalHist->Merge(aHistFuse);
    }
    if (!aHistCut.IsNull())
    {
      aTotalHist->Merge(aHistCut);
    }

    theBuilder.myDS          = aSub.myDS;
    theBuilder.myCoup        = aSub.myCoup;
    theBuilder.myShapeResult = aFinalShape;
    theBuilder.done          = true;
    theBuilder.hasresult     = false;
    theBuilder.badstripes.Clear();
    theBuilder.badvertices.Clear();
    theBuilder.setPostHistory(aTotalHist);
    return true;
  }
  catch (const Standard_Failure&)
  {
    return failCleanly();
  }
}

//=================================================================================================

bool ChFi3d_InnerHoleHandler::TryComputeShallowConcaveCliff(ChFi3d_Builder& theBuilder)
{
  ChFi3d_FilBuilder* aFilBuilder = dynamic_cast<ChFi3d_FilBuilder*>(&theBuilder);
  if (aFilBuilder == nullptr || theBuilder.myOverflowMode == ChFi3d_OverflowNone)
  {
    return false;
  }

  TopExp_Explorer aExpSol(theBuilder.myShape, TopAbs_SOLID);
  if (!aExpSol.More())
  {
    return false;
  }

  struct ShallowEdgePlan
  {
    occ::handle<ChFiDS_Stripe> Stripe;
    int                        EdgeIdx = 0;
    TopoDS_Edge                Edge;
    ChFi3d_CliffPlan           Plan;
  };
  std::vector<ShallowEdgePlan> aTier2Edges;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aTier2EdgeSet;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aTier2VtxSet;
  bool                                                   aAnyNonConstOrOverhang = false;

  for (NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator aIt(theBuilder.myListStripe);
       aIt.More();
       aIt.Next())
  {
    occ::handle<ChFiDS_FilSpine> aFsp = occ::down_cast<ChFiDS_FilSpine>(aIt.Value()->Spine());
    if (aFsp.IsNull())
    {
      continue;
    }
    aFsp->Load();

    TopAbs_Orientation aRefOr1 = TopAbs_FORWARD, aRefOr2 = TopAbs_FORWARD;
    int                aRefChoix = 0;
    theBuilder.StripeOrientations(aFsp, aRefOr1, aRefOr2, aRefChoix);

    for (int ie = 1; ie <= aFsp->NbEdges(); ++ie)
    {
      occ::handle<BRepAdaptor_Surface> aHS1, aHS2;
      theBuilder.ConexFaces(aFsp, ie, aHS1, aHS2);
      if (aHS1.IsNull() || aHS2.IsNull() || aHS1->GetType() != GeomAbs_Plane
          || aHS2->GetType() != GeomAbs_Plane)
      {
        continue;
      }
      if (aFsp->CurrentElementarySpine(ie).GetType() != GeomAbs_Line)
      {
        continue;
      }

      const TopoDS_Edge aSpE = aFsp->Edges(ie);
      const gp_Pln      aPl2 = aHS2->Plane();
      const gp_Dir      aN2  = computePlanarSolidNormal(aPl2, aHS2->Face());
      gp_Vec            aVIn1;
      if (!computeInwardVecOnFace(aSpE, aHS1->Face(), aVIn1) || aVIn1.Dot(gp_Vec(aN2)) <= 1.e-3)
      {
        continue; // Only concave edges can have cliff-edge overflow
      }

      const double aRad = aFsp->IsConstant(ie) ? aFsp->Radius(ie) : aFsp->MaxRadFromSeqAndLaws();
      if (aRad <= theBuilder.tolapp3d)
      {
        continue;
      }

      TopAbs_Orientation aOr1 = aHS1->Face().Orientation();
      TopAbs_Orientation aOr2 = aHS2->Face().Orientation();
      ChFi3d::NextSide(aOr1, aOr2, aRefOr1, aRefOr2, aRefChoix);

      ChFi3d_CliffPlan aPlan;
      if (!ChFi3d_CliffEdgeFinder::BuildPlan(aFsp,
                                             ie,
                                             aHS1,
                                             aHS2,
                                             aOr1,
                                             aOr2,
                                             aRad,
                                             theBuilder.myOverflowMode,
                                             theBuilder.myEFMap,
                                             theBuilder.tolapp3d,
                                             aPlan,
                                             theBuilder.cliffSelectPolicy()))
      {
        continue;
      }
      if (!aPlan.IsActive || aPlan.IsRadiusTooLarge || !aPlan.NeedsShallowWedge)
      {
        continue;
      }

      if (!aFsp->IsConstant(ie) || aPlan.HasOverhang || aPlan.Spans.Length() != 1)
      {
        aAnyNonConstOrOverhang = true;
      }
      aTier2Edges.push_back({aIt.Value(), ie, aSpE, aPlan});
      aTier2EdgeSet.Add(aSpE);
      for (TopExp_Explorer aExV(aSpE, TopAbs_VERTEX); aExV.More(); aExV.Next())
      {
        aTier2VtxSet.Add(aExV.Current());
      }
    }
  }

  if (aTier2Edges.empty())
  {
    return false;
  }

  auto failCleanly = [&]() -> bool {
    theBuilder.done      = false;
    theBuilder.hasresult = false;
    theBuilder.badstripes.Clear();
    for (NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator aIt(theBuilder.myListStripe);
         aIt.More();
         aIt.Next())
    {
      if (!aIt.Value()->Spine().IsNull())
      {
        aIt.Value()->Spine()->SetErrorStatus(ChFiDS_RadiusTooLarge);
      }
      theBuilder.badstripes.Append(aIt.Value());
    }
    return true;
  };

  if (aAnyNonConstOrOverhang)
  {
    return failCleanly();
  }

  // Constraint 11: Forbid any other filleted edge sharing a vertex with a Tier-2 shallow-wing edge.
  std::vector<occ::handle<ChFiDS_Stripe>> aOtherStripes;
  for (NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator aIt(theBuilder.myListStripe);
       aIt.More();
       aIt.Next())
  {
    const occ::handle<ChFiDS_Spine>& aSp = aIt.Value()->Spine();
    if (aSp.IsNull())
    {
      continue;
    }
    bool aStripeHasTier2 = false;
    for (int ie = 1; ie <= aSp->NbEdges(); ++ie)
    {
      const TopoDS_Edge& aE = aSp->Edges(ie);
      if (aTier2EdgeSet.Contains(aE))
      {
        aStripeHasTier2 = true;
        continue;
      }
      for (TopExp_Explorer aExV(aE, TopAbs_VERTEX); aExV.More(); aExV.Next())
      {
        if (aTier2VtxSet.Contains(aExV.Current()))
        {
          return failCleanly(); // Shared vertex with another filleted edge -> unsafe
        }
      }
    }
    if (aStripeHasTier2 && aSp->NbEdges() > 1)
    {
      return failCleanly();
    }
    if (!aStripeHasTier2)
    {
      aOtherStripes.push_back(aIt.Value());
    }
  }

  try
  {
    OCC_CATCH_SIGNALS

    auto computeVol = [](const TopoDS_Shape& theS) -> double {
      GProp_GProps aProps;
      BRepGProp::VolumeProperties(theS, aProps);
      return aProps.Mass();
    };
    auto countSolids = [](const TopoDS_Shape& theS) -> int {
      int aCnt = 0;
      for (TopExp_Explorer aEx(theS, TopAbs_SOLID); aEx.More(); aEx.Next())
      {
        ++aCnt;
      }
      return aCnt;
    };

    const double aOrigVol    = computeVol(theBuilder.myShape);
    const int    aOrigSolids = countSolids(theBuilder.myShape);

    NCollection_List<TopoDS_Shape> aWedges;
    double                         aTotalWedgeVol = 0.0;

    for (const ShallowEdgePlan& aItem : aTier2Edges)
    {
      const ChFi3d_CliffPlan& aP = aItem.Plan;
      const double            aR = aP.CylRadius;
      if (aR <= Precision::Confusion() || aP.SpineLen <= Precision::Confusion())
      {
        return failCleanly();
      }

      // Compute axial span [aUStart, aUEnd] along aP.CylAxis (extending only if an opposite CONVEX
      // end-wall flares outward, which will then be clipped cleanly by its convex half-space).
      double aUStart = 0.0;
      double aUEnd   = aP.SpineLen;
      if (aP.EndChainFirst.IsValid && !aP.EndChainFirst.HasConcaveSeg)
      {
        aUStart = std::min(aUStart, std::min(aP.EndChainFirst.UMin, aP.OppUFirst));
      }
      if (aP.EndChainLast.IsValid && !aP.EndChainLast.HasConcaveSeg)
      {
        aUEnd = std::max(aUEnd, std::max(aP.EndChainLast.UMax, aP.OppULast));
      }
      const double aSpanLen = aUEnd - aUStart;
      if (aSpanLen <= Precision::Confusion())
      {
        return failCleanly();
      }

      const gp_Vec aShiftStart = aUStart * gp_Vec(aP.CylAxis);
      const gp_Pnt aPCorn      = aP.SpinePStart.Translated(aShiftStart);
      const gp_Pnt aPP1        = aP.CylP1.Translated(aShiftStart);
      const gp_Pnt aPP2        = aP.CylP2.Translated(aShiftStart);
      const gp_Pnt aPCen       = aP.CylCenter.Translated(aShiftStart);

      const gp_Vec aV1(aPCen, aPP1);
      const gp_Vec aV2(aPCen, aPP2);
      gp_Vec       aVMid = aV1 + aV2;
      if (aVMid.SquareMagnitude() <= Precision::SquareConfusion())
      {
        return failCleanly();
      }
      aVMid.Normalize();
      const gp_Pnt aPMidArc = aPCen.Translated(aR * aVMid);

      GC_MakeArcOfCircle aMakeArc(aPP1, aPMidArc, aPP2);
      if (!aMakeArc.IsDone())
      {
        return failCleanly();
      }
      TopoDS_Edge aE1   = BRepBuilderAPI_MakeEdge(aPCorn, aPP1).Edge();
      TopoDS_Edge aEArc = BRepBuilderAPI_MakeEdge(aMakeArc.Value()).Edge();
      TopoDS_Edge aE2   = BRepBuilderAPI_MakeEdge(aPP2, aPCorn).Edge();
      BRepBuilderAPI_MakeWire aMW(aE1, aEArc, aE2);
      if (!aMW.IsDone())
      {
        return failCleanly();
      }
      BRepBuilderAPI_MakeFace aMF(aMW.Wire(), true);
      if (!aMF.IsDone())
      {
        return failCleanly();
      }
      TopoDS_Shape aWedge =
        BRepPrimAPI_MakePrism(aMF.Face(), aSpanLen * gp_Vec(aP.CylAxis), true).Shape();
      if (aWedge.IsNull())
      {
        return failCleanly();
      }

      // Constraint 11 + V2-2: Exact clipping of W_fillet by any opposite-end CONVEX slanted/multi-face chain.
      const gp_Pln aPlSupF  = BRepAdaptor_Surface(aP.SupportFace, false).Plane();
      const gp_Dir aNFrontF = computePlanarSolidNormal(aPlSupF, aP.SupportFace);
      const gp_Pnt aCliffPt = (aP.CliffSide == 1) ? aP.CylP1 : aP.CylP2;
      const gp_Vec aVToClf(aP.SpinePStart, aCliffPt);
      if (aVToClf.SquareMagnitude() <= Precision::SquareConfusion())
      {
        return failCleanly();
      }
      const gp_Dir aVtSupF(aVToClf);

      auto clipByConvexChain = [&](const ChFi3d_EndBoundaryChain& theCh,
                                   const bool                     theIsFirst) -> bool {
        if (!theCh.IsValid || theCh.HasConcaveSeg
            || (!theCh.IsSlanted && !theCh.HasCurvedSeg && theCh.Segments.Length() < 2))
        {
          return true;
        }
        Bnd_Box aBox;
        BRepBndLib::Add(aWedge, aBox);
        double aX1, aY1, aZ1, aX2, aY2, aZ2;
        aBox.Get(aX1, aY1, aZ1, aX2, aY2, aZ2);
        const double aBig =
          4.0 * std::max({aX2 - aX1, aY2 - aY1, aZ2 - aZ1, aR, aSpanLen, 10.0});

        const int aNSeg = theCh.Segments.Length();
        if (aNSeg >= 2 || theCh.HasCurvedSeg)
        {
          bool aAllExtruded = true;
          bool aAllPlanar   = true;
          for (int k = 1; k <= aNSeg; ++k)
          {
            const ChFi3d_EndBoundarySeg& aSeg = theCh.Segments.Value(k);
            if (aSeg.AdjFace.IsNull())
            {
              return false;
            }
            if (!aSeg.IsPlanarAdj)
            {
              aAllPlanar = false;
              if (!aSeg.IsPerpToSupport)
              {
                aAllExtruded = false;
              }
            }
            else
            {
              const gp_Pln aPlW = BRepAdaptor_Surface(aSeg.AdjFace, false).Plane();
              if (std::abs(aPlW.Axis().Direction().Dot(aNFrontF)) >= 1.e-4)
              {
                aAllExtruded = false;
              }
            }
          }

          if (aAllExtruded)
          {
            // Exact single-solid 2D exterior profile prism extruded along aNFrontF.
            // Handles arbitrary planar kinks (V2-2) AND curved extruded walls (V2-5)!
            const double aUOut = theIsFirst ? (std::min(theCh.UMin, aUStart) - aBig)
                                            : (std::max(theCh.UMax, aUEnd) + aBig);
            const gp_Vec aShiftVec = -0.25 * aBig * gp_Vec(aNFrontF);
            auto ptFront = [&](const double theU, const double theD) -> gp_Pnt {
              return aP.SpinePStart.Translated(theU * gp_Vec(aP.CylAxis) + theD * gp_Vec(aVtSupF)
                                               + aShiftVec);
            };
            const ChFi3d_EndBoundarySeg& aFirstSeg = theCh.Segments.Value(1);
            const ChFi3d_EndBoundarySeg& aLastSeg  = theCh.Segments.Value(aNSeg);

            TopoDS_Wire aExclWire;
            if (!theCh.HasCurvedSeg)
            {
              BRepBuilderAPI_MakePolygon aExclPoly;
              aExclPoly.Add(ptFront(aUOut, -0.25 * aBig));
              aExclPoly.Add(ptFront(aFirstSeg.U0, -0.25 * aBig));
              aExclPoly.Add(ptFront(aFirstSeg.U0, aFirstSeg.D0));
              for (int k = 1; k <= aNSeg; ++k)
              {
                const ChFi3d_EndBoundarySeg& aSeg = theCh.Segments.Value(k);
                aExclPoly.Add(ptFront(aSeg.U1, aSeg.D1));
              }
              aExclPoly.Add(ptFront(aLastSeg.U1, aLastSeg.D1 + 0.25 * aBig));
              aExclPoly.Add(ptFront(aUOut, aLastSeg.D1 + 0.25 * aBig));
              aExclPoly.Close();
              if (!aExclPoly.IsDone())
              {
                return false;
              }
              aExclWire = aExclPoly.Wire();
            }
            else
            {
              gp_Trsf aShiftTrsf;
              aShiftTrsf.SetTranslation(aShiftVec);
              std::vector<TopoDS_Edge> aChainEdges;
              for (int k = 1; k <= aNSeg; ++k)
              {
                const ChFi3d_EndBoundarySeg& aSeg = theCh.Segments.Value(k);
                const gp_Pnt aP0 = ptFront(aSeg.U0, aSeg.D0);
                const gp_Pnt aP1 = ptFront(aSeg.U1, aSeg.D1);
                if (aSeg.IsLine)
                {
                  BRepBuilderAPI_MakeEdge aME(aP0, aP1);
                  if (!aME.IsDone())
                  {
                    return false;
                  }
                  aChainEdges.push_back(aME.Edge());
                }
                else
                {
                  TopLoc_Location    aLoc;
                  double             aCF = 0.0, aCL = 0.0;
                  Handle(Geom_Curve) aC3d = BRep_Tool::Curve(aSeg.Edge, aLoc, aCF, aCL);
                  if (aC3d.IsNull())
                  {
                    return false;
                  }
                  if (!aLoc.IsIdentity())
                  {
                    aC3d = Handle(Geom_Curve)::DownCast(aC3d->Transformed(aLoc.Transformation()));
                  }
                  auto findParamAtD = [&](const double theTargetD) -> double {
                    const double aD0 =
                      gp_Vec(aP.SpinePStart, aC3d->Value(aCF)).Dot(gp_Vec(aVtSupF));
                    const double aD1 =
                      gp_Vec(aP.SpinePStart, aC3d->Value(aCL)).Dot(gp_Vec(aVtSupF));
                    if (std::abs(aD0 - theTargetD) <= 1.e-6)
                    {
                      return aCF;
                    }
                    if (std::abs(aD1 - theTargetD) <= 1.e-6)
                    {
                      return aCL;
                    }
                    double     aT0  = aCF;
                    double     aT1  = aCL;
                    const bool aInc = (aD1 >= aD0);
                    for (int aIt = 0; aIt < 50; ++aIt)
                    {
                      const double aTm = 0.5 * (aT0 + aT1);
                      const double aDm =
                        gp_Vec(aP.SpinePStart, aC3d->Value(aTm)).Dot(gp_Vec(aVtSupF));
                      if ((aDm < theTargetD) == aInc)
                      {
                        aT0 = aTm;
                      }
                      else
                      {
                        aT1 = aTm;
                      }
                    }
                    return 0.5 * (aT0 + aT1);
                  };
                  const double aTa = findParamAtD(aSeg.D0);
                  const double aTb = findParamAtD(aSeg.D1);
                  const double aLo = std::max(aCF, std::min(aTa, aTb));
                  const double aHi = std::min(aCL, std::max(aTa, aTb));
                  if (aHi <= aLo + 1.e-12)
                  {
                    return false;
                  }
                  BRepBuilderAPI_MakeEdge aME(aC3d, aLo, aHi);
                  if (!aME.IsDone())
                  {
                    return false;
                  }
                  TopoDS_Edge aShiftedE =
                    TopoDS::Edge(BRepBuilderAPI_Transform(aME.Edge(), aShiftTrsf, true).Shape());
                  TopoDS_Vertex aVF, aVL;
                  TopExp::Vertices(aShiftedE, aVF, aVL, true);
                  const gp_Pnt aPF = BRep_Tool::Pnt(aVF);
                  const gp_Pnt aPL = BRep_Tool::Pnt(aVL);
                  if (aPF.SquareDistance(aP1) + aPL.SquareDistance(aP0)
                      < aPF.SquareDistance(aP0) + aPL.SquareDistance(aP1))
                  {
                    aShiftedE.Reverse();
                  }
                  aChainEdges.push_back(aShiftedE);
                }
              }
              if (aChainEdges.empty())
              {
                return false;
              }
              TopoDS_Vertex aVF0, aVL0, aVFn, aVLn;
              TopExp::Vertices(aChainEdges.front(), aVF0, aVL0, true);
              TopExp::Vertices(aChainEdges.back(), aVFn, aVLn, true);
              const gp_Pnt aChainStart = BRep_Tool::Pnt(aVF0);
              const gp_Pnt aChainEnd   = BRep_Tool::Pnt(aVLn);
              const gp_Pnt aP0Bot      = aChainStart.Translated((-0.25 * aBig - aFirstSeg.D0) * gp_Vec(aVtSupF));
              const gp_Pnt aPOutBot    = ptFront(aUOut, -0.25 * aBig);
              const gp_Pnt aPLastTop   = aChainEnd.Translated(0.25 * aBig * gp_Vec(aVtSupF));
              const gp_Pnt aPOutTop    = ptFront(aUOut, aLastSeg.D1 + 0.25 * aBig);

              BRepBuilderAPI_MakeWire aMW;
              aMW.Add(BRepBuilderAPI_MakeEdge(aPOutBot, aP0Bot).Edge());
              aMW.Add(BRepBuilderAPI_MakeEdge(aP0Bot, aChainStart).Edge());
              for (const TopoDS_Edge& aCE : aChainEdges)
              {
                aMW.Add(aCE);
              }
              aMW.Add(BRepBuilderAPI_MakeEdge(aChainEnd, aPLastTop).Edge());
              aMW.Add(BRepBuilderAPI_MakeEdge(aPLastTop, aPOutTop).Edge());
              aMW.Add(BRepBuilderAPI_MakeEdge(aPOutTop, aPOutBot).Edge());
              if (!aMW.IsDone())
              {
                return false;
              }
              aExclWire = aMW.Wire();
            }

            BRepBuilderAPI_MakeFace aFExcl(aExclWire, true);
            if (!aFExcl.IsDone())
            {
              return false;
            }
            TopoDS_Shape aExclPrism =
              BRepPrimAPI_MakePrism(aFExcl.Face(), 1.5 * aBig * gp_Vec(aNFrontF), true).Shape();
            BOPAlgo_BOP aCutW;
            aCutW.SetOperation(BOPAlgo_CUT);
            aCutW.AddArgument(aWedge);
            aCutW.AddTool(aExclPrism);
            aCutW.SetRunParallel(false);
            aCutW.Perform();
            if (aCutW.HasErrors() || aCutW.Shape().IsNull())
            {
              return false;
            }
            aWedge = aCutW.Shape();
            return true;
          }

          if (!aAllPlanar)
          {
            return false; // Non-extruded curved opposite wall cannot use planar half-spaces
          }

          // 3D Y-skewed multi-face opposite chain: allow half-space intersection ONLY if strictly convex.
          std::vector<gp_Pnt> aChainPts;
          aChainPts.push_back(aP.SpinePStart.Translated(theCh.Segments.Value(1).U0 * gp_Vec(aP.CylAxis)
                                                        + theCh.Segments.Value(1).D0 * gp_Vec(aVtSupF)));
          for (int k = 1; k <= aNSeg; ++k)
          {
            const ChFi3d_EndBoundarySeg& aSeg = theCh.Segments.Value(k);
            aChainPts.push_back(
              aP.SpinePStart.Translated(aSeg.U1 * gp_Vec(aP.CylAxis) + aSeg.D1 * gp_Vec(aVtSupF)));
          }
          for (int k = 1; k <= aNSeg; ++k)
          {
            const ChFi3d_EndBoundarySeg& aSeg = theCh.Segments.Value(k);
            const gp_Pln                 aPlW = BRepAdaptor_Surface(aSeg.AdjFace, false).Plane();
            const gp_Dir                 aNO  = computePlanarSolidNormal(aPlW, aSeg.AdjFace);
            for (const gp_Pnt& aPt : aChainPts)
            {
              if (gp_Vec(aPlW.Location(), aPt).Dot(gp_Vec(aNO)) > 1.e-3)
              {
                return false; // Non-convex 3D Y-skewed multi-face opposite wall: cleanly refuse
              }
            }
          }
        }

        for (int k = 1; k <= aNSeg; ++k)
        {
          const ChFi3d_EndBoundarySeg& aSeg = theCh.Segments.Value(k);
          if (!aSeg.IsPlanarAdj || aSeg.AdjFace.IsNull())
          {
            continue;
          }
          const gp_Pln aPlW = BRepAdaptor_Surface(aSeg.AdjFace, false).Plane();
          const gp_Dir aNO  = computePlanarSolidNormal(aPlW, aSeg.AdjFace);
          const gp_Ax3 aAx(aPlW.Location(), aNO);
          const gp_Vec aVx(aAx.XDirection());
          const gp_Vec aVy(aAx.YDirection());
          const gp_Pnt aOrig = aPlW.Location();
          BRepBuilderAPI_MakePolygon aPoly(aOrig.Translated(-aBig * aVx - aBig * aVy),
                                           aOrig.Translated(aBig * aVx - aBig * aVy),
                                           aOrig.Translated(aBig * aVx + aBig * aVy),
                                           aOrig.Translated(-aBig * aVx + aBig * aVy),
                                           true);
          if (!aPoly.IsDone())
          {
            return false;
          }
          BRepBuilderAPI_MakeFace aFClip(aPoly.Wire(), true);
          if (!aFClip.IsDone())
          {
            return false;
          }
          TopoDS_Shape aHalfSpace =
            BRepPrimAPI_MakePrism(aFClip.Face(), aBig * gp_Vec(aNO), true).Shape();
          BOPAlgo_BOP aCutW;
          aCutW.SetOperation(BOPAlgo_CUT);
          aCutW.AddArgument(aWedge);
          aCutW.AddTool(aHalfSpace);
          aCutW.SetRunParallel(false);
          aCutW.Perform();
          if (aCutW.HasErrors() || aCutW.Shape().IsNull())
          {
            return false;
          }
          aWedge = aCutW.Shape();
        }
        return true;
      };

      if (!clipByConvexChain(aP.EndChainFirst, true) || !clipByConvexChain(aP.EndChainLast, false))
      {
        return failCleanly();
      }
      if (!BRepCheck_Analyzer(aWedge).IsValid())
      {
        return failCleanly();
      }
      aTotalWedgeVol += computeVol(aWedge);
      aWedges.Append(aWedge);
    }

    // Fuse all shallow-wing cliff wedges with myShape
    BOPAlgo_BOP aFuse;
    aFuse.SetOperation(BOPAlgo_FUSE);
    aFuse.AddArgument(theBuilder.myShape);
    for (NCollection_List<TopoDS_Shape>::Iterator aItW(aWedges); aItW.More(); aItW.Next())
    {
      aFuse.AddTool(aItW.Value());
    }
    aFuse.SetRunParallel(false);
    aFuse.SetToFillHistory(true);
    aFuse.Perform();

    // Constraint 12: Strict post-fuse topological & geometric verification
    if (aFuse.HasErrors() || aFuse.Shape().IsNull()
        || !BRepCheck_Analyzer(aFuse.Shape()).IsValid())
    {
      return failCleanly();
    }
    TopoDS_Shape aFusedShape = aFuse.Shape();
    const double aDeltaVol   = computeVol(aFusedShape) - aOrigVol;
    if (countSolids(aFusedShape) != aOrigSolids || aDeltaVol <= Precision::Confusion()
        || aDeltaVol > aTotalWedgeVol + 1.0)
    {
      return failCleanly();
    }

    occ::handle<BRepTools_History> aTotalHist = new BRepTools_History();
    if (!aFuse.History().IsNull())
    {
      aTotalHist->Merge(aFuse.History());
    }

    // Unify coplanar adjacent cap/support faces (e.g., right wedge cap + boss right face)
    // so Tier 2 produces the same minimal clean face topology as Tier 1.
    ShapeUpgrade_UnifySameDomain aUni(aFusedShape, true, true, false);
    aUni.Build();
    if (!aUni.Shape().IsNull() && BRepCheck_Analyzer(aUni.Shape()).IsValid()
        && countSolids(aUni.Shape()) == aOrigSolids)
    {
      aFusedShape = aUni.Shape();
      if (!aUni.History().IsNull())
      {
        aTotalHist->Merge(aUni.History());
      }
    }

    TopoDS_Shape aFinalShape = aFusedShape;

    // If there were disjoint non-Tier-2 stripes in the same MakeFillet call, run them cleanly
    if (!aOtherStripes.empty())
    {
      NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aFusedEdgeMap;
      TopExp::MapShapes(aFusedShape, aFusedEdgeMap);

      ChFi3d_FilBuilder aSub(aFusedShape, aFilBuilder->GetFilletShape(), theBuilder.angular);
      aSub.SetParams(theBuilder.tolappangle,
                     theBuilder.tolesp,
                     theBuilder.tol2d,
                     theBuilder.tolapp3d,
                     theBuilder.tolapp2d,
                     theBuilder.fleche);
      aSub.SetContinuity(theBuilder.myConti, theBuilder.angular);
      aSub.SetOverflowMode(aFilBuilder->GetOverflowMode());
      aSub.SetCliffSelectPolicy(aFilBuilder->GetCliffSelectPolicy());
      aSub.SetKeepFeatures(theBuilder.keepFeatures());
      aSub.setInShallowCliffPass(true);

      for (const occ::handle<ChFiDS_Stripe>& aSt : aOtherStripes)
      {
        occ::handle<ChFiDS_FilSpine> aFsp = occ::down_cast<ChFiDS_FilSpine>(aSt->Spine());
        if (aFsp.IsNull() || aFsp->NbEdges() < 1)
        {
          return failCleanly();
        }
        const TopoDS_Edge aFirstM =
          mapEdgeToClean(aFsp->Edges(1), aFuse.History(), aFusedEdgeMap, aFusedShape);
        if (aFirstM.IsNull())
        {
          return failCleanly();
        }
        if (aFsp->IsConstant())
        {
          aSub.Add(aFsp->Radius(), aFirstM);
        }
        else
        {
          aSub.Add(aFirstM);
          const int aIC = aSub.Contains(aFirstM);
          if (aIC <= 0)
          {
            return failCleanly();
          }
          const NCollection_Sequence<gp_XY>& aPR = aFsp->ParAndRad();
          for (int ip = 1; ip <= aPR.Length(); ++ip)
          {
            aSub.SetRadius(aPR.Value(ip), aIC, 0);
          }
        }
      }
      aSub.Compute();
      if (!aSub.IsDone() || aSub.Shape().IsNull() || !BRepCheck_Analyzer(aSub.Shape()).IsValid())
      {
        return failCleanly();
      }
      aFinalShape = aSub.Shape();
      occ::handle<BRepTools_History> aHistSub =
        !aSub.postHistory().IsNull() ? aSub.postHistory() : buildSubFilletHistory(aFusedShape, aSub);
      if (!aHistSub.IsNull())
      {
        aTotalHist->Merge(aHistSub);
      }
    }

    theBuilder.myShapeResult = aFinalShape;
    theBuilder.done          = true;
    theBuilder.hasresult     = false;
    theBuilder.badstripes.Clear();
    theBuilder.badvertices.Clear();
    theBuilder.setPostHistory(aTotalHist);
    return true;
  }
  catch (const Standard_Failure&)
  {
    return failCleanly();
  }
}
