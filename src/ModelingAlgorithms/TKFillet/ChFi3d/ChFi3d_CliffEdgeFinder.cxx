// Copyright (c) 2026 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in
// distribution for complete text of the license and disclaimer of any warranty.

#include <ChFi3d_CliffEdgeFinder.hxx>

#include <BRepAdaptor_Curve.hxx>
#include <BRepLProp_SLProps.hxx>
#include <BRepTools.hxx>
#include <BRepTopAdaptor_FClass2d.hxx>
#include <BRep_Tool.hxx>
#include <ChFi3d.hxx>
#include <ChFi3d_Builder_0.hxx>
#include <ElCLib.hxx>
#include <ElSLib.hxx>
#include <Extrema_ExtPC.hxx>
#include <Geom2d_Curve.hxx>
#include <IntAna_QuadQuadGeo.hxx>
#include <NCollection_Map.hxx>
#include <Precision.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>

#include <algorithm>
#include <cmath>
#include <vector>

namespace
{
constexpr double THE_STEP_SIN_THRESHOLD    = 0.25881904510252074; // sin(15 deg)

bool isExplicitEdge(const NCollection_List<TopoDS_Edge>& theList, const TopoDS_Edge& theEdge)
{
  for (NCollection_List<TopoDS_Edge>::Iterator anIt(theList); anIt.More(); anIt.Next())
  {
    if (anIt.Value().IsSame(theEdge))
    {
      return true;
    }
  }
  return false;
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

  // On a FORWARD face in OCCT, left of the oriented edge in UV space is face interior.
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

} // namespace

//=================================================================================================

bool ChFi3d_CliffEdgeFinder::FindCandidates(const occ::handle<ChFiDS_Spine>&        theSpine,
                                            const int                               theIEdge,
                                            const occ::handle<BRepAdaptor_Surface>& theHS1,
                                            const occ::handle<BRepAdaptor_Surface>& theHS2,
                                            const TopAbs_Orientation                theOr1,
                                            const TopAbs_Orientation                theOr2,
                                            const double                            theRadius,
                                            const ChFi3d_OverflowMode /*theMode*/,
                                            const ChFiDS_Map& theEFMap,
                                            const double      theTol3d,
                                            ChFi3d_CliffPlan& thePlan)
{
  thePlan = ChFi3d_CliffPlan();
  if (theSpine.IsNull() || theHS1.IsNull() || theHS2.IsNull() || theRadius <= theTol3d)
  {
    return false;
  }
  if (theHS1->GetType() != GeomAbs_Plane || theHS2->GetType() != GeomAbs_Plane)
  {
    return false;
  }

  const BRepAdaptor_Curve& aSpineCurve = theSpine->CurrentElementarySpine(theIEdge);
  if (aSpineCurve.GetType() != GeomAbs_Line)
  {
    return false;
  }

  const gp_Pln aPl1 = theHS1->Plane();
  const gp_Pln aPl2 = theHS2->Plane();

  gp_Dir aD1 = aPl1.Position().XDirection().Crossed(aPl1.Position().YDirection());
  if (theOr1 == TopAbs_REVERSED)
  {
    aD1.Reverse();
  }
  gp_Dir aD2 = aPl2.Position().XDirection().Crossed(aPl2.Position().YDirection());
  if (theOr2 == TopAbs_REVERSED)
  {
    aD2.Reverse();
  }

  const double aAng = aD1.Angle(aD2);
  if (aAng <= Precision::Angular() || aAng >= M_PI - Precision::Angular())
  {
    return false;
  }

  IntAna_QuadQuadGeo aLInt(aPl1, aPl2, Precision::Angular(), Precision::Confusion());
  if (!aLInt.IsDone() || aLInt.NbSolutions() < 1)
  {
    return false;
  }

  const double aFirstPar = theSpine->FirstParameter(theIEdge);
  const double aLastPar  = theSpine->LastParameter(theIEdge);
  const double aSpineLen = aLastPar - aFirstPar;
  if (aSpineLen <= theTol3d)
  {
    return false;
  }

  gp_Pnt aPStart;
  gp_Vec aVStart;
  theSpine->D1(aFirstPar, aPStart, aVStart);
  if (aVStart.SquareMagnitude() < Precision::SquareConfusion())
  {
    return false;
  }
  const gp_Dir aAxis(aVStart);
  const gp_Pnt aPv = ElCLib::Value(ElCLib::Parameter(aLInt.Line(1), aPStart), aLInt.Line(1));

  gp_Dir aVecTransl1 = aAxis.Crossed(aD1);
  if (aVecTransl1.Dot(aD2) < 0.0)
  {
    aVecTransl1.Reverse();
  }
  gp_Dir aVecTransl2 = aAxis.Crossed(aD2);
  if (aVecTransl2.Dot(aD1) < 0.0)
  {
    aVecTransl2.Reverse();
  }

  const double aDFree   = theRadius * std::tan(0.5 * aAng);
  const double aBandTol = std::max(10.0 * theTol3d, 1.e-3);
  const double aParTol  = std::max(10.0 * theTol3d, 1.e-2);

  const TopoDS_Vertex aVFirst = theSpine->FirstVertex();
  const TopoDS_Vertex aVLast  = theSpine->LastVertex();

  const NCollection_List<TopoDS_Edge>& aExpEdges  = theSpine->CliffEdges();
  const TopoDS_Face                    aFaces[2]  = {theHS1->Face(), theHS2->Face()};
  const gp_Pln                         aPlanes[2] = {aPl1, aPl2};
  const gp_Dir                         aTrans[2]  = {aVecTransl1, aVecTransl2};

  for (int aSide = 0; aSide < 2; ++aSide)
  {
    const TopoDS_Face& aFs      = aFaces[aSide];
    const gp_Dir       aNsolidS = computePlanarSolidNormal(aPlanes[aSide], aFs);
    const gp_Dir&      aVt      = aTrans[aSide];

    // Guardrail 1: Identify outer-wire edges of aFs so inner holes/slots/bosses never
    // compete as automatic cliff edges (while remaining recorded as EdgeNotch for Stage 3).
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aOuterEdges;
    const TopoDS_Wire                                      aOuterWire = BRepTools::OuterWire(aFs);
    for (TopExp_Explorer aExOW(aOuterWire, TopAbs_EDGE); aExOW.More(); aExOW.Next())
    {
      aOuterEdges.Add(aExOW.Current());
    }

    for (TopExp_Explorer aEx(aFs, TopAbs_EDGE); aEx.More(); aEx.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(aEx.Current());
      if (BRep_Tool::Degenerated(aE) || theSpine->Index(aE) != 0)
      {
        continue;
      }

      const bool aIsExplicit = isExplicitEdge(aExpEdges, aE);

      BRepAdaptor_Curve aBC(aE);
      const double      aEf = aBC.FirstParameter();
      const double      aEl = aBC.LastParameter();
      if (aEl - aEf <= Precision::PConfusion())
      {
        continue;
      }

      constexpr int aNbSamples = 9;
      double        aUMin = RealLast(), aUMax = RealFirst();
      double        aDMin = RealLast(), aDMax = RealFirst();
      double        aMaxKappa = 0.0;

      for (int k = 0; k < aNbSamples; ++k)
      {
        const double aT = aEf + (aEl - aEf) * (static_cast<double>(k) / (aNbSamples - 1));
        gp_Pnt       aPt;
        gp_Vec       aTg;
        aBC.D1(aT, aPt, aTg);
        const gp_Vec aRel(aPv, aPt);
        const double aU = aRel.Dot(gp_Vec(aAxis));
        const double aD = aRel.Dot(gp_Vec(aVt));
        aUMin           = std::min(aUMin, aU);
        aUMax           = std::max(aUMax, aU);
        aDMin           = std::min(aDMin, aD);
        aDMax           = std::max(aDMax, aD);
        if (aTg.SquareMagnitude() > Precision::SquareConfusion())
        {
          aMaxKappa = std::max(aMaxKappa, std::abs(gp_Dir(aTg).Dot(aAxis)));
        }
      }

      // Check overlap with spine interval and positive fillet side.
      if (!aIsExplicit)
      {
        if (aUMax < -aBandTol || aUMin > aSpineLen + aBandTol)
        {
          continue;
        }
        if (aDMax <= aBandTol || aDMin > aDFree + aBandTol)
        {
          continue;
        }
      }

      // Find outer adjacent face across aE.
      TopoDS_Face aFOuter;
      if (theEFMap.Contains(aE))
      {
        for (NCollection_List<TopoDS_Shape>::Iterator aItF(theEFMap(aE)); aItF.More(); aItF.Next())
        {
          const TopoDS_Face& aCandF = TopoDS::Face(aItF.Value());
          if (!aCandF.IsSame(aFs))
          {
            aFOuter = aCandF;
            break;
          }
        }
      }

      ChFi3d_CliffEdgeKind aKind = ChFi3d_EdgeCliff;
      if (!aFOuter.IsNull() && ChFi3d::IsTangentFaces(aE, aFs, aFOuter))
      {
        aKind = ChFi3d_EdgeSmooth;
      }
      else if (aMaxKappa <= THE_STEP_SIN_THRESHOLD)
      {
        TopoDS_Vertex aVa, aVb;
        TopExp::Vertices(aE, aVa, aVb);
        if ((!aVFirst.IsNull() && (aVa.IsSame(aVFirst) || aVb.IsSame(aVFirst)))
            || (!aVLast.IsNull() && (aVa.IsSame(aVLast) || aVb.IsSame(aVLast))))
        {
          aKind = ChFi3d_EdgeBoundaryEnd;
        }
        else
        {
          aKind = ChFi3d_EdgeStep;
        }
      }
      else
      {
        // Exclude longitudinal edges that lie strictly outside [0, aSpineLen] and only kiss an endpoint.
        const double aOverlapLen = std::min(aSpineLen, aUMax) - std::max(0.0, aUMin);
        if (!aIsExplicit && aOverlapLen <= aBandTol)
        {
          continue;
        }
        // Longitudinal/oblique sharp edge: distinguish valid outer exit cliff vs non-target obstacle.
        if (!aIsExplicit && !aOuterEdges.Contains(aE))
        {
          // Guardrail 1: Inner-wire edge (through-hole, slot, or raised boss root).
          aKind = ChFi3d_EdgeNotch;
        }
        else if (!aFOuter.IsNull())
        {
          gp_Vec aVIntoOuter;
          if (computeInwardVecOnFace(aE, aFOuter, aVIntoOuter))
          {
            // Convex solid edge: outer face folds into solid interior (dot < 0) => Cliff.
            // Concave solid edge: outer face protrudes outside solid (dot > 0) => Notch.
            if (aVIntoOuter.Dot(gp_Vec(aNsolidS)) > 1.e-3)
            {
              aKind = ChFi3d_EdgeNotch;
            }
          }
        }

        if (!aIsExplicit && aKind == ChFi3d_EdgeCliff)
        {
          // Guardrail 2: Ray exit-direction check on aFs (floor interior must lie on spine side).
          gp_Vec aVIntoSup;
          if (computeInwardVecOnFace(aE, aFs, aVIntoSup) && aVIntoSup.Dot(gp_Vec(aVt)) >= -1.e-3)
          {
            aKind = ChFi3d_EdgeNotch;
          }
        }

        if (!aIsExplicit && aKind == ChFi3d_EdgeCliff)
        {
          // Guardrail 3: Automatic analytical cliff edge must be a spine-parallel line (d = const).
          if (aBC.GetType() != GeomAbs_Line || (aDMax - aDMin) > aParTol)
          {
            aKind = ChFi3d_EdgeNotch;
          }
        }
      }

      ChFi3d_CliffCandidate aCand;
      aCand.Edge        = aE;
      aCand.SupportSide = aSide + 1;
      aCand.SupportFace = aFs;
      aCand.OuterFace   = aFOuter;
      aCand.UFirst      = std::max(0.0, aUMin) + aFirstPar;
      aCand.ULast       = std::min(aSpineLen, aUMax) + aFirstPar;
      aCand.RawUFirst   = aUMin + aFirstPar;
      aCand.RawULast    = aUMax + aFirstPar;
      aCand.DistMin     = aDMin;
      aCand.DistMax     = aDMax;
      aCand.Kind        = aKind;
      aCand.IsExplicit  = aIsExplicit;
      thePlan.Candidates.Append(aCand);
    }
  }

  return true;
}

//=================================================================================================

bool ChFi3d_CliffEdgeFinder::BuildPlan(const occ::handle<ChFiDS_Spine>&        theSpine,
                                       const int                               theIEdge,
                                       const occ::handle<BRepAdaptor_Surface>& theHS1,
                                       const occ::handle<BRepAdaptor_Surface>& theHS2,
                                       const TopAbs_Orientation                theOr1,
                                       const TopAbs_Orientation                theOr2,
                                       const double                            theRadius,
                                       const ChFi3d_OverflowMode               theMode,
                                       const ChFiDS_Map&                       theEFMap,
                                       const double                            theTol3d,
                                       ChFi3d_CliffPlan&                       thePlan,
                                       const ChFi3d_CliffSelectPolicy          thePolicy)
{
  if (!FindCandidates(theSpine,
                      theIEdge,
                      theHS1,
                      theHS2,
                      theOr1,
                      theOr2,
                      theRadius,
                      theMode,
                      theEFMap,
                      theTol3d,
                      thePlan))
  {
    return false;
  }

  thePlan.Policy = thePolicy;

  const gp_Pln aPl1 = theHS1->Plane();
  const gp_Pln aPl2 = theHS2->Plane();

  gp_Dir aD1 = aPl1.Position().XDirection().Crossed(aPl1.Position().YDirection());
  if (theOr1 == TopAbs_REVERSED)
  {
    aD1.Reverse();
  }
  gp_Dir aD2 = aPl2.Position().XDirection().Crossed(aPl2.Position().YDirection());
  if (theOr2 == TopAbs_REVERSED)
  {
    aD2.Reverse();
  }

  const double       aAng   = aD1.Angle(aD2);
  const double       aDFree = theRadius * std::tan(0.5 * aAng);
  const double       aTol   = std::max(10.0 * theTol3d, 1.e-4);
  IntAna_QuadQuadGeo aLInt(aPl1, aPl2, Precision::Angular(), Precision::Confusion());
  const double       aFirstPar = theSpine->FirstParameter(theIEdge);
  const double       aLastPar  = theSpine->LastParameter(theIEdge);
  const double       aSpineLen = aLastPar - aFirstPar;

  gp_Pnt aPStart;
  gp_Vec aVStart;
  theSpine->D1(aFirstPar, aPStart, aVStart);
  const gp_Dir aAxis(aVStart);
  const gp_Pnt aPv = ElCLib::Value(ElCLib::Parameter(aLInt.Line(1), aPStart), aLInt.Line(1));

  gp_Dir aVecTransl1 = aAxis.Crossed(aD1);
  if (aVecTransl1.Dot(aD2) < 0.0)
  {
    aVecTransl1.Reverse();
  }
  gp_Dir aVecTransl2 = aAxis.Crossed(aD2);
  if (aVecTransl2.Dot(aD1) < 0.0)
  {
    aVecTransl2.Reverse();
  }

  // Stage 2: Decoupled governing-edge selection per side.
  int    aGovIdx[2]     = {0, 0};
  double aGovDist[2]    = {RealLast(), RealLast()};
  bool   aGovHasExp[2]  = {false, false};
  bool   aIsClamped[2]  = {true, true};

  for (int s = 0; s < 2; ++s)
  {
    std::vector<int> aEligible;
    bool             aAnyExplicit = false;

    for (int i = 1; i <= thePlan.Candidates.Length(); ++i)
    {
      const ChFi3d_CliffCandidate& aC = thePlan.Candidates.Value(i);
      if (aC.SupportSide != s + 1 || aC.Kind != ChFi3d_EdgeCliff)
      {
        continue;
      }
      if (theMode == ChFi3d_OverflowCliffExplicit && !aC.IsExplicit)
      {
        continue;
      }
      if (!aC.IsExplicit && aC.DistMin > aDFree + aTol)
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
      continue;
    }

    // If any explicit cliff edge was specified on this side, filter to explicit edges only.
    if (aAnyExplicit)
    {
      aGovHasExp[s] = true;
      std::vector<int> aOnlyExp;
      for (int idx : aEligible)
      {
        if (thePlan.Candidates.Value(idx).IsExplicit)
        {
          aOnlyExp.push_back(idx);
        }
      }
      aEligible.swap(aOnlyExp);
    }

    // Selection policies: MinDist (default) and MaxLength.
    int    aBestIdx  = aEligible.front();
    double aBestDist = RealLast();
    double aBestLen  = -1.0;

    for (int idx : aEligible)
    {
      const ChFi3d_CliffCandidate& aC   = thePlan.Candidates.Value(idx);
      const double                 aLen = std::max(0.0, aC.ULast - aC.UFirst);
      bool                         aBetter = false;

      if (thePolicy == ChFi3d_CliffSelectMinDist)
      {
        if (aC.DistMin < aBestDist - aTol
            || (std::abs(aC.DistMin - aBestDist) <= aTol && aLen > aBestLen))
        {
          aBetter = true;
        }
      }
      else // ChFi3d_CliffSelectMaxLength
      {
        if (aLen > aBestLen + aTol
            || (std::abs(aLen - aBestLen) <= aTol && aC.DistMin < aBestDist))
        {
          aBetter = true;
        }
      }

      if (aBetter)
      {
        aBestIdx  = idx;
        aBestDist = aC.DistMin;
        aBestLen  = aLen;
      }
    }

    aIsClamped[s] = true;
    aGovIdx[s]    = aBestIdx;
    aGovDist[s]   = thePlan.Candidates.Value(aBestIdx).DistMin;
  }

  const bool aHas1 = (aGovIdx[0] > 0);
  const bool aHas2 = (aGovIdx[1] > 0);
  if (!aHas1 && !aHas2)
  {
    thePlan.IsActive = false;
    return true;
  }

  // Helper: evaluate if clamping/contacting side `s` (0 or 1) keeps opposite contact inside opposite face.
  const TopoDS_Face aFaces[2]   = {theHS1->Face(), theHS2->Face()};
  const gp_Pln      aPlanes[2]  = {aPl1, aPl2};
  const gp_Dir      aNormals[2] = {aD1, aD2};
  const gp_Dir      aTrans[2]   = {aVecTransl1, aVecTransl2};

  auto checkSideClamping = [&](const int theSide, gp_Pnt& theOutRefPt) -> bool {
    const double aDContact = aGovDist[theSide];
    const int    aOpp      = 1 - theSide;
    theOutRefPt            = aPv.Translated(aDContact * gp_Vec(aTrans[theSide]));

    double aU, aV;
    ElSLib::PlaneParameters(aPlanes[aOpp].Position(), theOutRefPt, aU, aV);
    const gp_Pnt aQ     = ElSLib::PlaneValue(aU, aV, aPlanes[aOpp].Position());
    const double aDPerp = gp_Vec(aQ, theOutRefPt).Dot(gp_Vec(aNormals[aOpp]));
    if (aDPerp <= theTol3d || aDPerp >= 2.0 * theRadius - theTol3d)
    {
      return false;
    }

    const double aDeltaS = std::sqrt(2.0 * aDPerp * theRadius - aDPerp * aDPerp);
    const gp_Pnt aPOpp0  = aQ.Translated(aDeltaS * gp_Vec(aTrans[aOpp]));

    TopoDS_Face aFOppFwd = aFaces[aOpp];
    aFOppFwd.Orientation(TopAbs_FORWARD);
    const double            aClassTol = std::max(theTol3d, 1.e-5);
    BRepTopAdaptor_FClass2d aClassifier(aFOppFwd, aClassTol);

    constexpr int aNbCheck = 9;
    for (int k = 0; k < aNbCheck; ++k)
    {
      const double aT = aSpineLen * (static_cast<double>(k) / (aNbCheck - 1));
      const gp_Pnt aP = aPOpp0.Translated(aT * gp_Vec(aAxis));
      ElSLib::PlaneParameters(aPlanes[aOpp].Position(), aP, aU, aV);
      const TopAbs_State aSt = aClassifier.Perform(gp_Pnt2d(aU, aV));
      if (aSt == TopAbs_OUT)
      {
        return false;
      }
    }
    return true;
  };

  gp_Pnt     aRefPt[2];
  const bool aFits1 = aHas1 ? checkSideClamping(0, aRefPt[0]) : false;
  const bool aFits2 = aHas2 ? checkSideClamping(1, aRefPt[1]) : false;

  thePlan.IsActive = true;
  int aChosen      = -1;
  if (aFits1 && !aFits2)
  {
    aChosen = 0;
  }
  else if (!aFits1 && aFits2)
  {
    aChosen = 1;
  }
  else if (aFits1 && aFits2)
  {
    if (aGovHasExp[0] != aGovHasExp[1])
    {
      aChosen = aGovHasExp[0] ? 0 : 1;
    }
    else
    {
      aChosen = (aGovDist[0] <= aGovDist[1]) ? 0 : 1;
    }
  }

  if (aChosen < 0)
  {
    thePlan.IsRadiusTooLarge = true;
    return true;
  }

  const ChFi3d_CliffCandidate& aWin = thePlan.Candidates.Value(aGovIdx[aChosen]);
  thePlan.IsRadiusTooLarge          = false;
  thePlan.IsClamped                 = aIsClamped[aChosen];
  thePlan.CliffSide                 = aChosen + 1;
  thePlan.GoverningDist             = aGovDist[aChosen];
  thePlan.CliffRefPoint             = aRefPt[aChosen];
  thePlan.GoverningEdge             = aWin.Edge;
  thePlan.SupportFace               = aWin.SupportFace;
  thePlan.OuterFace                 = aWin.OuterFace;

  return true;
}
