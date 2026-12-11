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
#include <BRepBndLib.hxx>
#include <BRepLProp_SLProps.hxx>
#include <BRepTools.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRepTopAdaptor_FClass2d.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <ChFi3d.hxx>
#include <ChFi3d_Builder_0.hxx>
#include <ElCLib.hxx>
#include <ElSLib.hxx>
#include <Extrema_ExtPC.hxx>
#include <Extrema_ExtPS.hxx>
#include <Geom2d_Curve.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Line.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_Surface.hxx>
#include <IntAna_IntConicQuad.hxx>
#include <IntAna_QuadQuadGeo.hxx>
#include <IntAna_Quadric.hxx>
#include <IntCurveSurface_HInter.hxx>
#include <IntCurveSurface_IntersectionPoint.hxx>
#include <NCollection_Map.hxx>
#include <Precision.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Cylinder.hxx>

#include <algorithm>
#include <cmath>
#include <vector>

namespace
{
constexpr double THE_STEP_SIN_THRESHOLD    = 0.25881904510252074; // sin(15 deg)
constexpr double THE_GRAZING_SIN_THRESHOLD = 0.08715574274765817; // sin(5 deg)

//! V2-5: Returns true if the surface type is supported for curved end-wall processing.
bool isSupportedCurvedSurface(const GeomAbs_SurfaceType theType)
{
  switch (theType)
  {
    case GeomAbs_Plane:
    case GeomAbs_Cylinder:
    case GeomAbs_Cone:
    case GeomAbs_Sphere:
    case GeomAbs_Torus:
    case GeomAbs_SurfaceOfExtrusion:
    case GeomAbs_SurfaceOfRevolution:
    case GeomAbs_BSplineSurface:
    case GeomAbs_BezierSurface:
      return true;
    default:
      return false;
  }
}

//! V2-5: Extracts the unbounded underlying Geom_Surface of a face (unwrapping RectangularTrimmedSurface).
occ::handle<Geom_Surface> unwrapBaseSurface(const TopoDS_Face& theFace)
{
  TopLoc_Location           aLoc;
  occ::handle<Geom_Surface> aS = BRep_Tool::Surface(theFace, aLoc);
  if (aS.IsNull())
  {
    return aS;
  }
  occ::handle<Geom_RectangularTrimmedSurface> aTrim =
    occ::down_cast<Geom_RectangularTrimmedSurface>(aS);
  if (!aTrim.IsNull())
  {
    aS = aTrim->BasisSurface();
  }
  if (!aLoc.IsIdentity())
  {
    aS = occ::down_cast<Geom_Surface>(aS->Transformed(aLoc.Transformation()));
  }
  return aS;
}

//! V2-5: Evaluates exact unit surface normal on <theFace> at 3D point <thePt>.
bool evalSurfaceNormalAt(const TopoDS_Face& theFace, const gp_Pnt& thePt, gp_Dir& theOutNorm)
{
  if (theFace.IsNull())
  {
    return false;
  }
  BRepAdaptor_Surface aBas(theFace, false);
  if (aBas.GetType() == GeomAbs_Plane)
  {
    theOutNorm = aBas.Plane().Axis().Direction();
    return true;
  }
  occ::handle<Geom_Surface> aSurf = unwrapBaseSurface(theFace);
  if (aSurf.IsNull())
  {
    return false;
  }
  double aU1, aU2, aV1, aV2;
  aSurf->Bounds(aU1, aU2, aV1, aV2);
  double aFU1, aFU2, aFV1, aFV2;
  BRepTools::UVBounds(theFace, aFU1, aFU2, aFV1, aFV2);
  const double aUMarg = std::max(1.0, 2.0 * (aFU2 - aFU1));
  const double aVMarg = std::max(1.0, 2.0 * (aFV2 - aFV1));
  if (Precision::IsInfinite(aU1))
    aU1 = aFU1 - aUMarg;
  if (Precision::IsInfinite(aU2))
    aU2 = aFU2 + aUMarg;
  if (Precision::IsInfinite(aV1))
    aV1 = aFV1 - aVMarg;
  if (Precision::IsInfinite(aV2))
    aV2 = aFV2 + aVMarg;

  GeomAdaptor_Surface aGas(aSurf, aU1, aU2, aV1, aV2);
  Extrema_ExtPS       aExt(thePt, aGas, Precision::PConfusion(), Precision::PConfusion());
  if (!aExt.IsDone() || aExt.NbExt() < 1)
  {
    return false;
  }
  int    aBest  = 1;
  double aMinSq = aExt.SquareDistance(1);
  for (int i = 2; i <= aExt.NbExt(); ++i)
  {
    if (aExt.SquareDistance(i) < aMinSq)
    {
      aMinSq = aExt.SquareDistance(i);
      aBest  = i;
    }
  }
  double aU = 0.0, aV = 0.0;
  aExt.Point(aBest).Parameter(aU, aV);
  gp_Pnt aP;
  gp_Vec aD1U, aD1V;
  aSurf->D1(aU, aV, aP, aD1U, aD1V);
  const gp_Vec aN = aD1U.Crossed(aD1V);
  if (aN.SquareMagnitude() <= Precision::SquareConfusion())
  {
    return false;
  }
  theOutNorm = gp_Dir(aN);
  return true;
}

//! V2-5: Evaluates exact u(d) along a strictly d-monotone edge via 50-step bisection.
bool evalCurveUAtD(const TopoDS_Edge& theEdge,
                   const gp_Pnt&      thePv,
                   const gp_Dir&      theAxis,
                   const gp_Dir&      theVt,
                   const double       theD,
                   double&            theOutU,
                   gp_Pnt&            theOutP,
                   double*            theOutParam = nullptr)
{
  BRepAdaptor_Curve aBC(theEdge);
  const double      aT0 = aBC.FirstParameter();
  const double      aT1 = aBC.LastParameter();
  const gp_Pnt      aP0 = aBC.Value(aT0);
  const gp_Pnt      aP1 = aBC.Value(aT1);
  const double      aD0 = gp_Vec(thePv, aP0).Dot(gp_Vec(theVt));
  const double      aD1 = gp_Vec(thePv, aP1).Dot(gp_Vec(theVt));
  double            aLo = (aD0 <= aD1) ? aT0 : aT1;
  double            aHi = (aD0 <= aD1) ? aT1 : aT0;
  const double      aDLo = std::min(aD0, aD1);
  const double      aDHi = std::max(aD0, aD1);
  if (theD <= aDLo)
  {
    theOutP = aBC.Value(aLo);
    theOutU = gp_Vec(thePv, theOutP).Dot(gp_Vec(theAxis));
    if (theOutParam != nullptr)
    {
      *theOutParam = aLo;
    }
    return true;
  }
  if (theD >= aDHi)
  {
    theOutP = aBC.Value(aHi);
    theOutU = gp_Vec(thePv, theOutP).Dot(gp_Vec(theAxis));
    if (theOutParam != nullptr)
    {
      *theOutParam = aHi;
    }
    return true;
  }
  double aMid = 0.5 * (aLo + aHi);
  for (int it = 0; it < 50; ++it)
  {
    aMid            = 0.5 * (aLo + aHi);
    const gp_Pnt aP = aBC.Value(aMid);
    const double aD = gp_Vec(thePv, aP).Dot(gp_Vec(theVt));
    if (aD < theD)
    {
      aLo = aMid;
    }
    else
    {
      aHi = aMid;
    }
  }
  theOutP = aBC.Value(aMid);
  theOutU = gp_Vec(thePv, theOutP).Dot(gp_Vec(theAxis));
  if (theOutParam != nullptr)
  {
    *theOutParam = aMid;
  }
  return true;
}

//! V2-5: Intersects a 3D line with a planar or curved face's underlying surface,
//! returning the closest hit to <theRefPt> (aligned to <theFace>'s UV chart) and verifying non-grazing.
bool intersectLineWithFaceSurface(const gp_Lin&      theLin,
                                  const TopoDS_Face& theFace,
                                  const gp_Pnt&      theRefPt,
                                  const double       theHintPar,
                                  const double       theSpan,
                                  gp_Pnt&            theOutPt,
                                  double&            theOutPar,
                                  double&            theOutU,
                                  double&            theOutV,
                                  gp_Dir&            theOutNorm)
{
  if (theFace.IsNull())
  {
    return false;
  }
  BRepAdaptor_Surface aBas(theFace, false);
  if (aBas.GetType() == GeomAbs_Plane)
  {
    const gp_Pln aPl = aBas.Plane();
    const gp_Dir aN  = aPl.Axis().Direction();
    if (std::abs(aN.Dot(theLin.Direction())) <= THE_GRAZING_SIN_THRESHOLD)
    {
      return false;
    }
    IntAna_IntConicQuad aInt(theLin, aPl, Precision::Angular(), Precision::Confusion());
    if (!aInt.IsDone() || aInt.IsParallel() || aInt.NbPoints() < 1)
    {
      return false;
    }
    theOutPt   = aInt.Point(1);
    theOutPar  = aInt.ParamOnConic(1);
    theOutNorm = aN;
    ElSLib::PlaneParameters(aPl.Position(), theOutPt, theOutU, theOutV);
    return true;
  }

  occ::handle<Geom_Surface> aSurf = unwrapBaseSurface(theFace);
  if (aSurf.IsNull())
  {
    return false;
  }

  double aU1, aU2, aV1, aV2;
  aSurf->Bounds(aU1, aU2, aV1, aV2);
  double aFU1, aFU2, aFV1, aFV2;
  BRepTools::UVBounds(theFace, aFU1, aFU2, aFV1, aFV2);
  const double aSpanS = std::max(theSpan, 50.0);
  if (Precision::IsInfinite(aU1))
    aU1 = aFU1 - 4.0 * aSpanS;
  if (Precision::IsInfinite(aU2))
    aU2 = aFU2 + 4.0 * aSpanS;
  if (Precision::IsInfinite(aV1))
    aV1 = aFV1 - 4.0 * aSpanS;
  if (Precision::IsInfinite(aV2))
    aV2 = aFV2 + 4.0 * aSpanS;

  occ::handle<GeomAdaptor_Curve> aHCurv =
    new GeomAdaptor_Curve(new Geom_Line(theLin), theHintPar - 2.0 * aSpanS, theHintPar + 2.0 * aSpanS);
  occ::handle<GeomAdaptor_Surface> aHSurf = new GeomAdaptor_Surface(aSurf, aU1, aU2, aV1, aV2);
  IntCurveSurface_HInter           aInter;
  aInter.Perform(aHCurv, aHSurf);
  if (!aInter.IsDone() || aInter.NbPoints() < 1)
  {
    return false;
  }

  bool   aFound    = false;
  double aBestDist = RealLast();
  for (int i = 1; i <= aInter.NbPoints(); ++i)
  {
    const IntCurveSurface_IntersectionPoint& aIP = aInter.Point(i);
    const gp_Pnt                             aP  = aIP.Pnt();
    const double                             aW  = aIP.W();
    double                                   aU  = aIP.U();
    double                                   aV  = aIP.V();
    gp_Pnt                                   aPs;
    gp_Vec                                   aD1U, aD1V;
    aSurf->D1(aU, aV, aPs, aD1U, aD1V);
    const gp_Vec aN = aD1U.Crossed(aD1V);
    if (aN.SquareMagnitude() <= Precision::SquareConfusion())
    {
      continue;
    }
    const gp_Dir aDirN(aN);
    if (std::abs(aDirN.Dot(theLin.Direction())) <= THE_GRAZING_SIN_THRESHOLD)
    {
      continue;
    }
    const double aD = aP.SquareDistance(theRefPt);
    if (aD < aBestDist)
    {
      aBestDist = aD;
      aFound    = true;
      theOutPt  = aP;
      theOutPar = aW;
      // Align periodic UV to theFace's chart
      if (aSurf->IsUPeriodic())
      {
        const double aPer  = aSurf->UPeriod();
        const double aUMid = 0.5 * (aFU1 + aFU2);
        aU += std::round((aUMid - aU) / aPer) * aPer;
      }
      if (aSurf->IsVPeriodic())
      {
        const double aPer  = aSurf->VPeriod();
        const double aVMid = 0.5 * (aFV1 + aFV2);
        aV += std::round((aVMid - aV) / aPer) * aPer;
      }
      theOutU    = aU;
      theOutV    = aV;
      theOutNorm = aDirN;
    }
  }
  return aFound;
}

//! V2-5: Intersects a linear or curved internal crease edge <theESplit> with the fillet cylinder
//! starting from <theVk> in the forward (+N_front) direction, returning best cylinder angle u_cyl.
bool intersectCreaseEdgeWithCyl(const TopoDS_Edge&   theESplit,
                                const TopoDS_Vertex& theVk,
                                const gp_Dir&        theNFrontOut,
                                const bool           theExpForward,
                                const gp_Cylinder&   theFilCyl,
                                const gp_Ax3&        theCylAx3,
                                const double         theRadius,
                                const double         theCylAng,
                                const double         theSpanTol,
                                double&              theOutBestU,
                                bool&                theOutFoundPastEdge)
{
  theOutFoundPastEdge = false;
  const gp_Pnt      aPVk = BRep_Tool::Pnt(theVk);
  BRepAdaptor_Curve aBcSp(theESplit);

  if (aBcSp.GetType() == GeomAbs_Line)
  {
    TopoDS_Vertex aVa, aVb;
    TopExp::Vertices(theESplit, aVa, aVb);
    const TopoDS_Vertex aVOther  = theVk.IsSame(aVa) ? aVb : aVa;
    const gp_Pnt        aPOther  = BRep_Tool::Pnt(aVOther);
    const gp_Vec        aVEdge(aPVk, aPOther);
    const double        aEdgeLen = aVEdge.Magnitude();
    if (aEdgeLen <= theSpanTol)
    {
      return false;
    }
    const double aDotFwd = aVEdge.Dot(gp_Vec(theNFrontOut));
    if (theExpForward && aDotFwd <= 1.e-3)
    {
      return false;
    }
    if (!theExpForward && aDotFwd >= -1.e-3)
    {
      return false;
    }
    const gp_Dir        aDirRay = theExpForward ? gp_Dir(aVEdge) : gp_Dir(-aVEdge);
    IntAna_IntConicQuad aIntSp(gp_Lin(aPVk, aDirRay), IntAna_Quadric(theFilCyl));
    if (!aIntSp.IsDone() || aIntSp.IsInQuadric() || aIntSp.NbPoints() < 1)
    {
      return false;
    }
    bool   aFound = false;
    double aBestT = RealLast();
    for (int r = 1; r <= aIntSp.NbPoints(); ++r)
    {
      const double aT = aIntSp.ParamOnConic(r);
      if (aT <= theSpanTol)
      {
        continue;
      }
      double aUc = 0.0, aVc = 0.0;
      ElSLib::CylinderParameters(theCylAx3, theRadius, aIntSp.Point(r), aUc, aVc);
      while (aUc < -M_PI)
        aUc += 2.0 * M_PI;
      while (aUc >= M_PI)
        aUc -= 2.0 * M_PI;
      if (aUc <= Precision::Angular() || aUc >= theCylAng - Precision::Angular())
      {
        continue;
      }
      if (theExpForward && aT >= aEdgeLen - theSpanTol)
      {
        theOutFoundPastEdge = true;
        continue;
      }
      if (aT < aBestT)
      {
        aFound      = true;
        aBestT      = aT;
        theOutBestU = aUc;
      }
    }
    return aFound;
  }

  // Curved crease: Circle / Ellipse / Parabola / Hyperbola / bounded concave BSplineCurve.
  const GeomAbs_CurveType aCType = aBcSp.GetType();
  const bool              aIsAnalytic =
    (aCType == GeomAbs_Circle || aCType == GeomAbs_Ellipse || aCType == GeomAbs_Parabola
     || aCType == GeomAbs_Hyperbola);
  if (!aIsAnalytic && !theExpForward)
  {
    return false; // Cannot safely extrapolate arbitrary non-analytic convex crease
  }

  double                  aCf = 0.0, aCl = 0.0;
  TopLoc_Location         aLoc;
  occ::handle<Geom_Curve> aGeomC = BRep_Tool::Curve(theESplit, aLoc, aCf, aCl);
  if (aGeomC.IsNull())
  {
    return false;
  }
  if (!aLoc.IsIdentity())
  {
    aGeomC = occ::down_cast<Geom_Curve>(aGeomC->Transformed(aLoc.Transformation()));
  }
  const double aParVk   = (aGeomC->Value(aCf).SquareDistance(aPVk) <= aGeomC->Value(aCl).SquareDistance(aPVk))
                            ? aCf
                            : aCl;
  const double aEdgeSign = (std::abs(aParVk - aCf) < std::abs(aParVk - aCl)) ? 1.0 : -1.0;
  gp_Pnt       aPtTmp;
  gp_Vec       aTgAtVk;
  aGeomC->D1(aParVk, aPtTmp, aTgAtVk);
  if (aTgAtVk.SquareMagnitude() <= Precision::SquareConfusion())
  {
    return false;
  }
  const double aDotIntoEdge = (aEdgeSign * aTgAtVk).Dot(gp_Vec(theNFrontOut));
  if (theExpForward && aDotIntoEdge <= 1.e-3)
  {
    return false;
  }
  if (!theExpForward && aDotIntoEdge >= -1.e-3)
  {
    return false;
  }

  // Direction of parameter travel going into +N_front:
  const double aWalkSign = theExpForward ? aEdgeSign : -aEdgeSign;
  double       aRangeF = aCf, aRangeL = aCl;
  if (!theExpForward)
  {
    const double aStep = aGeomC->IsPeriodic() ? aGeomC->Period() : (4.0 * std::max(theRadius, aCl - aCf));
    aRangeF            = (aWalkSign > 0.0) ? aParVk : (aParVk - aStep);
    aRangeL            = (aWalkSign > 0.0) ? (aParVk + aStep) : aParVk;
  }

  occ::handle<GeomAdaptor_Curve>   aHC = new GeomAdaptor_Curve(aGeomC, aRangeF, aRangeL);
  occ::handle<GeomAdaptor_Surface> aHS =
    new GeomAdaptor_Surface(new Geom_CylindricalSurface(theFilCyl));
  IntCurveSurface_HInter aInter;
  aInter.Perform(aHC, aHS);
  if (!aInter.IsDone() || aInter.NbPoints() < 1)
  {
    return false;
  }

  bool   aFound   = false;
  double aBestDel = RealLast();
  const double aEdgeParamSpan = std::abs(aCl - aCf);
  for (int r = 1; r <= aInter.NbPoints(); ++r)
  {
    const double aW   = aInter.Point(r).W();
    const double aDel = aWalkSign * (aW - aParVk);
    if (aDel <= Precision::PConfusion())
    {
      continue;
    }
    const gp_Pnt aPr = aInter.Point(r).Pnt();
    if (aPr.Distance(aPVk) <= theSpanTol)
    {
      continue;
    }
    double aUc = 0.0, aVc = 0.0;
    ElSLib::CylinderParameters(theCylAx3, theRadius, aPr, aUc, aVc);
    while (aUc < -M_PI)
      aUc += 2.0 * M_PI;
    while (aUc >= M_PI)
      aUc -= 2.0 * M_PI;
    if (aUc <= Precision::Angular() || aUc >= theCylAng - Precision::Angular())
    {
      continue;
    }
    if (theExpForward && aDel >= aEdgeParamSpan - Precision::PConfusion())
    {
      theOutFoundPastEdge = true;
      continue;
    }
    if (aDel < aBestDel)
    {
      aFound      = true;
      aBestDel    = aDel;
      theOutBestU = aUc;
    }
  }
  return aFound;
}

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

//! Finds the vertex of <theEdge> whose projection onto line (thePv, theAxis) is closest to theVTarget.
TopoDS_Vertex findVertexAtV(const TopoDS_Edge& theEdge,
                            const gp_Pnt&      thePv,
                            const gp_Dir&      theAxis,
                            const double       theVTarget,
                            const double       theTol)
{
  if (theEdge.IsNull())
  {
    return TopoDS_Vertex();
  }
  TopoDS_Vertex aVa, aVb;
  TopExp::Vertices(theEdge, aVa, aVb);
  TopoDS_Vertex aBest;
  double        aBestDist = RealLast();
  for (const TopoDS_Vertex& aV : {aVa, aVb})
  {
    if (aV.IsNull())
    {
      continue;
    }
    const double aU = gp_Vec(thePv, BRep_Tool::Pnt(aV)).Dot(gp_Vec(theAxis));
    const double aD = std::abs(aU - theVTarget);
    if (aD < aBestDist && aD <= theTol)
    {
      aBestDist = aD;
      aBest     = aV;
    }
  }
  return aBest;
}

//! Traces an ordered outer-wire end-boundary chain on <theFs> starting at spine extremity
//! <theVStart> and moving away from <theSpineEdge> in strictly increasing distance d along <theVt>.
ChFi3d_EndBoundaryChain traceEndChain(const TopoDS_Wire& theOuterWire,
                                      const TopoDS_Face& theFs,
                                      const TopoDS_Edge& theSpineEdge,
                                      const TopoDS_Vertex& theVStart,
                                      const TopoDS_Vertex& theVStop,
                                      const gp_Pnt&      thePv,
                                      const gp_Dir&      theAxis,
                                      const gp_Dir&      theVt,
                                      const gp_Dir&      theNsolidS,
                                      const gp_Pln&      thePlSup,
                                      const ChFiDS_Map&  theEFMap,
                                      const double       theMaxSearchD,
                                      const bool         theIsFirst,
                                      const double       theParTol,
                                      const double       theBandTol,
                                      const double       theTol3d,
                                      const bool         theAllowInwardStep = false)
{
  ChFi3d_EndBoundaryChain aChain;
  if (theOuterWire.IsNull() || theVStart.IsNull() || theSpineEdge.IsNull())
  {
    return aChain;
  }

  TopoDS_Face aFsFwd = theFs;
  aFsFwd.Orientation(TopAbs_FORWARD);

  std::vector<TopoDS_Edge>   aEdges;
  std::vector<TopoDS_Vertex> aStartVtxs;
  for (BRepTools_WireExplorer aWEx(theOuterWire, aFsFwd); aWEx.More(); aWEx.Next())
  {
    const TopoDS_Edge& aE = aWEx.Current();
    if (BRep_Tool::Degenerated(aE))
    {
      continue;
    }
    aEdges.push_back(aE);
    aStartVtxs.push_back(aWEx.CurrentVertex());
  }

  const int aM = static_cast<int>(aEdges.size());
  if (aM < 3)
  {
    return aChain;
  }

  int aSpineIdx = -1;
  for (int i = 0; i < aM; ++i)
  {
    if (aEdges[i].IsSame(theSpineEdge))
    {
      aSpineIdx = i;
      break;
    }
  }
  if (aSpineIdx < 0)
  {
    // Spine edge is on an inner wire (e.g., boss on large base plate): not an outer-wire end chain.
    return aChain;
  }

  TopoDS_Vertex aVs1, aVs2;
  TopExp::Vertices(aEdges[aSpineIdx], aVs1, aVs2);
  const TopoDS_Vertex aSpineWireStart = aStartVtxs[aSpineIdx];
  const TopoDS_Vertex aSpineWireEnd   = aSpineWireStart.IsSame(aVs1) ? aVs2 : aVs1;

  int aDir = 0;
  if (aSpineWireStart.IsSame(theVStart))
  {
    aDir = -1;
  }
  else if (aSpineWireEnd.IsSame(theVStart))
  {
    aDir = +1;
  }
  else
  {
    return aChain;
  }

  const double aSignU = theIsFirst ? 1.0 : -1.0;
  TopoDS_Vertex aCurV = theVStart;
  double        aUMin = gp_Vec(thePv, BRep_Tool::Pnt(theVStart)).Dot(gp_Vec(theAxis));
  double        aUMax = aUMin;

  for (int aStep = 1; aStep < aM; ++aStep)
  {
    const int          aIdx = (aSpineIdx + aStep * aDir + aM * 4) % aM;
    const TopoDS_Edge& aE   = aEdges[aIdx];

    TopoDS_Vertex aVa, aVb;
    TopExp::Vertices(aE, aVa, aVb);
    TopoDS_Vertex aNextV;
    if (aCurV.IsSame(aVa))
    {
      aNextV = aVb;
    }
    else if (aCurV.IsSame(aVb))
    {
      aNextV = aVa;
    }
    else
    {
      break;
    }

    if (!theVStop.IsNull() && aNextV.IsSame(theVStop))
    {
      break;
    }

    const gp_Pnt aP0 = BRep_Tool::Pnt(aCurV);
    const gp_Pnt aP1 = BRep_Tool::Pnt(aNextV);
    const double aU0 = gp_Vec(thePv, aP0).Dot(gp_Vec(theAxis));
    const double aD0 = gp_Vec(thePv, aP0).Dot(gp_Vec(theVt));
    const double aU1 = gp_Vec(thePv, aP1).Dot(gp_Vec(theAxis));
    const double aD1 = gp_Vec(thePv, aP1).Dot(gp_Vec(theVt));

    BRepAdaptor_Curve aBC(aE);
    const double      aEf = aBC.FirstParameter();
    const double      aEl = aBC.LastParameter();
    if (aEl - aEf <= Precision::PConfusion())
    {
      break;
    }
    const double aWalkSign =
      (aBC.Value(aEf).SquareDistance(aP0) <= aBC.Value(aEl).SquareDistance(aP0)) ? 1.0 : -1.0;

    const int aNbSamples = (aBC.GetType() == GeomAbs_Line) ? 9 : 17;
    double    aDMin = RealLast(), aDMax = RealFirst();
    double    aSegUMin = std::min(aU0, aU1), aSegUMax = std::max(aU0, aU1);
    double    aMaxKappa  = 0.0;
    double    aMinSlopeD = RealLast();
    for (int j = 0; j < aNbSamples; ++j)
    {
      const double aT = aEf + (aEl - aEf) * (static_cast<double>(j) / (aNbSamples - 1));
      gp_Pnt       aPt;
      gp_Vec       aTg;
      aBC.D1(aT, aPt, aTg);
      const gp_Vec aRel(thePv, aPt);
      const double aU = aRel.Dot(gp_Vec(theAxis));
      const double aD = aRel.Dot(gp_Vec(theVt));
      aDMin           = std::min(aDMin, aD);
      aDMax           = std::max(aDMax, aD);
      aSegUMin        = std::min(aSegUMin, aU);
      aSegUMax        = std::max(aSegUMax, aU);
      if (aTg.SquareMagnitude() > Precision::SquareConfusion())
      {
        const gp_Dir aDirTg(aTg);
        aMaxKappa  = std::max(aMaxKappa, std::abs(aDirTg.Dot(theAxis)));
        aMinSlopeD = std::min(aMinSlopeD, aWalkSign * aDirTg.Dot(theVt));
      }
    }

    // V2-3: Handle spine-parallel horizontal step edges (outward cantilever ledges in Pass 1 & 2,
    // inward low shoulders in Pass 2 when theAllowInwardStep == true).
    const bool aIsHorizCand =
      (aBC.GetType() == GeomAbs_Line && (aDMax - aDMin) <= theParTol && aDMin > theBandTol);
    bool aIsHorizStep = false;
    if (aIsHorizCand)
    {
      if (aChain.Segments.IsEmpty() || aChain.Segments.Last().IsHorizontalStep
          || aDMax >= theMaxSearchD - theParTol)
      {
        break;
      }
      aIsHorizStep = true;
    }
    else if (aD1 <= aD0 + theParTol || aMinSlopeD <= 1.e-3)
    {
      // Require strict upward climb in d for non-horizontal segments.
      break;
    }

    // Locate outer adjacent face preserving original solid orientation from theEFMap.
    TopoDS_Face aFOuter;
    if (theEFMap.Contains(aE))
    {
      for (NCollection_List<TopoDS_Shape>::Iterator aItF(theEFMap(aE)); aItF.More(); aItF.Next())
      {
        const TopoDS_Face& aCandF = TopoDS::Face(aItF.Value());
        if (!aCandF.IsSame(theFs))
        {
          aFOuter = aCandF;
          break;
        }
      }
    }
    if (!aFOuter.IsNull() && ChFi3d::IsTangentFaces(aE, theFs, aFOuter))
    {
      break;
    }

    gp_Vec aVIntoSup;
    if (!computeInwardVecOnFace(aE, theFs, aVIntoSup))
    {
      break;
    }

    // Convexity classification: record both convex receding walls and concave protruding walls
    // (V2-1 relaxes the old 15 deg hard break; boundedness & grazing constraints are enforced in BuildPlan).
    bool aIsConvex = true;
    if (!aFOuter.IsNull())
    {
      gp_Vec aVIntoOuter;
      if (computeInwardVecOnFace(aE, aFOuter, aVIntoOuter))
      {
        aIsConvex = (aVIntoOuter.Dot(gp_Vec(theNsolidS)) < -1.e-3);
      }
    }

    if (aIsHorizStep)
    {
      // Horizontal step must have a planar, convex receding, spine-parallel adjacent wall face.
      if (aFOuter.IsNull() || !aIsConvex
          || BRepAdaptor_Surface(aFOuter, false).GetType() != GeomAbs_Plane)
      {
        break;
      }
      const gp_Pln aPlAdjH = BRepAdaptor_Surface(aFOuter, false).Plane();
      if (std::abs(aPlAdjH.Axis().Direction().Dot(theAxis)) > 1.e-4)
      {
        break;
      }
      const double aDotVt         = aVIntoSup.Dot(gp_Vec(theVt));
      const double aDuSigned      = aSignU * (aU1 - aU0);
      const bool   aIsOutwardLedge = (aDotVt > 1.e-3 && aDuSigned < -theParTol);
      const bool   aIsInwardLedge  = (theAllowInwardStep && aDotVt < -1.e-3 && aDuSigned > theParTol);
      if (!aIsOutwardLedge && !aIsInwardLedge)
      {
        break;
      }
    }
    else
    {
      // End-boundary analogue of Guardrail 2: interior of support face must lie on +u (First) or -u (Last).
      if (aVIntoSup.Dot(aSignU * gp_Vec(theAxis)) <= 1.e-3)
      {
        break;
      }
    }

    ChFi3d_EndBoundarySeg aSeg;
    aSeg.Edge             = aE;
    aSeg.AdjFace          = aFOuter;
    aSeg.StartVtx         = aCurV;
    aSeg.EndVtx           = aNextV;
    aSeg.U0               = aU0;
    aSeg.D0               = aD0;
    aSeg.U1               = aU1;
    aSeg.D1               = aD1;
    aSeg.IsLine           = (aBC.GetType() == GeomAbs_Line);
    aSeg.IsConvex         = aIsConvex;
    aSeg.IsHorizontalStep = aIsHorizStep;
    aSeg.SegUMin          = aSegUMin;
    aSeg.SegUMax          = aSegUMax;
    aSeg.IsPlanarAdj = (!aFOuter.IsNull() && BRepAdaptor_Surface(aFOuter, false).GetType() == GeomAbs_Plane);
    if (aSeg.IsPlanarAdj)
    {
      const gp_Pln aPlAdj  = BRepAdaptor_Surface(aFOuter, false).Plane();
      aSeg.IsPerpToSupport = (std::abs(aPlAdj.Axis().Direction().Dot(thePlSup.Axis().Direction())) <= 1.e-4);
    }
    else if (!aFOuter.IsNull())
    {
      // V2-5: Check whether curved AdjFace is extruded perpendicular to support face F_front.
      bool aAllPerp = true;
      for (int j = 0; j < 5; ++j)
      {
        const double aT = aEf + (aEl - aEf) * (static_cast<double>(j) / 4.0);
        gp_Dir       aNLocal;
        if (!evalSurfaceNormalAt(aFOuter, aBC.Value(aT), aNLocal)
            || std::abs(aNLocal.Dot(thePlSup.Axis().Direction())) > 1.e-4)
        {
          aAllPerp = false;
          break;
        }
      }
      aSeg.IsPerpToSupport = aAllPerp;
    }
    if (!aChain.Segments.IsEmpty())
    {
      const ChFi3d_EndBoundarySeg& aPrev = aChain.Segments.Last();
      aSeg.SameFaceWithPrev              = (!aFOuter.IsNull() && !aPrev.AdjFace.IsNull()
                               && aFOuter.IsSame(aPrev.AdjFace));
      if (aSeg.SameFaceWithPrev)
      {
        aSeg.IsCoplanarWithPrev = true;
      }
      else if (aSeg.IsPlanarAdj && aPrev.IsPlanarAdj)
      {
        const gp_Pln aPlPrev = BRepAdaptor_Surface(aPrev.AdjFace, false).Plane();
        const gp_Pln aPlCurr = BRepAdaptor_Surface(aFOuter, false).Plane();
        aSeg.IsCoplanarWithPrev =
          (std::abs(aPlPrev.Axis().Direction().Dot(aPlCurr.Axis().Direction())) > 1.0 - 1.e-5
           && aPlPrev.Distance(aP1) <= std::max(theParTol, 10.0 * theTol3d));
      }
    }

    aChain.Segments.Append(aSeg);
    aUMin = std::min(aUMin, aSegUMin);
    aUMax = std::max(aUMax, aSegUMax);
    aCurV = aNextV;

    if (aD1 >= theMaxSearchD + theBandTol)
    {
      break;
    }
  }

  aChain.IsValid = !aChain.Segments.IsEmpty();
  aChain.UMin    = aUMin;
  aChain.UMax    = aUMax;
  return aChain;
}

//! Clips a raw end-boundary chain to distance <theDContact> and computes summary flags.
ChFi3d_EndBoundaryChain clipEndChainToDist(const ChFi3d_EndBoundaryChain& theRaw,
                                           const double                   theDContact,
                                           const double                   theSpineEndU,
                                           const bool                     theIsFirst,
                                           const double                   theSpanTol,
                                           const gp_Pnt&                  thePv,
                                           const gp_Dir&                  theAxis,
                                           const gp_Dir&                  theVt)
{
  ChFi3d_EndBoundaryChain aOut;
  if (!theRaw.IsValid || theRaw.Segments.IsEmpty())
  {
    return aOut;
  }

  aOut.IsValid = true;
  for (int i = 1; i <= theRaw.Segments.Length(); ++i)
  {
    ChFi3d_EndBoundarySeg aSeg = theRaw.Segments.Value(i);
    if (aSeg.D1 <= theDContact - theSpanTol)
    {
      aOut.Segments.Append(aSeg);
      continue;
    }
    if (aSeg.D0 < theDContact + theSpanTol && aSeg.D1 >= theDContact - theSpanTol)
    {
      if (std::abs(aSeg.D1 - theDContact) <= theSpanTol)
      {
        aOut.Segments.Append(aSeg);
        aOut.UAtContact     = aSeg.U1;
        aOut.ReachDist      = aSeg.D1;
        aOut.TopVtx         = aSeg.EndVtx;
        aOut.IsFullAtEnd    = !aSeg.EndVtx.IsNull();
        aOut.ReachesContact = true;
        aOut.ContactSegIdx  = aOut.Segments.Length();
      }
      else
      {
        double aUCross = aSeg.U1;
        if (aSeg.IsLine)
        {
          const double aFrac = (theDContact - aSeg.D0) / (aSeg.D1 - aSeg.D0);
          aUCross            = aSeg.U0 + aFrac * (aSeg.U1 - aSeg.U0);
          aSeg.SegUMin       = std::min(aSeg.U0, aUCross);
          aSeg.SegUMax       = std::max(aSeg.U0, aUCross);
        }
        else
        {
          // V2-5: Exact bisection on strictly d-monotone curved edge + sub-arc SegUMin/SegUMax.
          gp_Pnt aPCross;
          double aTCross = 0.0;
          evalCurveUAtD(aSeg.Edge, thePv, theAxis, theVt, theDContact, aUCross, aPCross, &aTCross);
          BRepAdaptor_Curve aBC(aSeg.Edge);
          const gp_Pnt      aPStart = BRep_Tool::Pnt(aSeg.StartVtx);
          const double      aTStart =
            (aBC.Value(aBC.FirstParameter()).SquareDistance(aPStart)
             <= aBC.Value(aBC.LastParameter()).SquareDistance(aPStart))
              ? aBC.FirstParameter()
              : aBC.LastParameter();
          double aSubMin = std::min(aSeg.U0, aUCross);
          double aSubMax = std::max(aSeg.U0, aUCross);
          for (int s = 1; s < 16; ++s)
          {
            const double aTs = aTStart + (aTCross - aTStart) * (static_cast<double>(s) / 16.0);
            const double aUs = gp_Vec(thePv, aBC.Value(aTs)).Dot(gp_Vec(theAxis));
            aSubMin          = std::min(aSubMin, aUs);
            aSubMax          = std::max(aSubMax, aUs);
          }
          aSeg.SegUMin = aSubMin;
          aSeg.SegUMax = aSubMax;
        }
        aSeg.U1             = aUCross;
        aSeg.D1             = theDContact;
        aOut.Segments.Append(aSeg);
        aOut.UAtContact     = aUCross;
        aOut.ReachDist      = theDContact;
        aOut.TopVtx         = TopoDS_Vertex();
        aOut.IsFullAtEnd    = false;
        aOut.ReachesContact = true;
        aOut.ContactSegIdx  = aOut.Segments.Length();
      }
      break;
    }
    break;
  }

  if (aOut.Segments.IsEmpty())
  {
    aOut.IsValid = false;
    return aOut;
  }

  if (!aOut.ReachesContact)
  {
    const ChFi3d_EndBoundarySeg& aLast = aOut.Segments.Last();
    aOut.ReachDist                     = aLast.D1;
    aOut.UAtContact                    = aLast.U1;
    aOut.TopVtx                        = aLast.EndVtx;
    aOut.IsFullAtEnd                   = false;
    aOut.ContactSegIdx                 = aOut.Segments.Length();
  }

  double aUMin         = theSpineEndU;
  double aUMax         = theSpineEndU;
  bool   aHasPosDu     = false;
  bool   aHasNegDu     = false;
  bool   aAnyConvex    = false;
  bool   aAnyConcave   = false;
  bool   aAnyCurved    = false;
  aOut.IsSlanted       = false;
  aOut.IsCoplanarChain = true;

  for (int i = 1; i <= aOut.Segments.Length(); ++i)
  {
    const ChFi3d_EndBoundarySeg& aS = aOut.Segments.Value(i);
    aUMin = std::min(aUMin, std::min(aS.SegUMin, std::min(aS.U0, aS.U1)));
    aUMax = std::max(aUMax, std::max(aS.SegUMax, std::max(aS.U0, aS.U1)));
    if (aS.IsConvex)
    {
      aAnyConvex = true;
    }
    else
    {
      aAnyConcave = true;
    }
    if (!aS.IsLine || !aS.IsPlanarAdj)
    {
      aAnyCurved     = true;
      aOut.IsSlanted = true;
    }
    if (std::abs(aS.SegUMin - theSpineEndU) > theSpanTol
        || std::abs(aS.SegUMax - theSpineEndU) > theSpanTol
        || std::abs(aS.U0 - theSpineEndU) > theSpanTol
        || std::abs(aS.U1 - theSpineEndU) > theSpanTol)
    {
      aOut.IsSlanted = true;
    }
    const double aDu = aS.U1 - aS.U0;
    if (aDu > theSpanTol)
    {
      aHasPosDu = true;
    }
    else if (aDu < -theSpanTol)
    {
      aHasNegDu = true;
    }
    if (i >= 2 && !aS.IsCoplanarWithPrev)
    {
      aOut.IsCoplanarChain = false;
    }
  }

  aOut.UMin              = aUMin;
  aOut.UMax              = aUMax;
  aOut.IsMonotoneU       = !(aHasPosDu && aHasNegDu);
  aOut.HasConcaveSeg     = aAnyConcave;
  aOut.HasMixedConvexity = (aAnyConvex && aAnyConcave);
  aOut.HasCurvedSeg      = aAnyCurved;
  aOut.FitsInWallBounds  = true;
  aOut.IsInwardTaper     = theIsFirst ? (aOut.UAtContact > theSpanTol)
                                      : (aOut.UAtContact < theSpineEndU - theSpanTol);
  aOut.IsOutwardFlare    = theIsFirst ? (aUMin < -theSpanTol) : (aUMax > theSpineEndU + theSpanTol);
  return aOut;
}

//! Resolves ordered start/end vertices of elementary spine edge <theIEdge> along <theAxis>.
void getElementarySpineVertices(const occ::handle<ChFiDS_Spine>& theSpine,
                                const int                        theIEdge,
                                const gp_Pnt&                    thePStart,
                                const gp_Dir&                    theAxis,
                                TopoDS_Vertex&                   theVStart,
                                TopoDS_Vertex&                   theVEnd)
{
  const TopoDS_Edge aSpE = theSpine->Edges(theIEdge);
  TopoDS_Vertex     aVa, aVb;
  TopExp::Vertices(aSpE, aVa, aVb);
  const double aUa = gp_Vec(thePStart, BRep_Tool::Pnt(aVa)).Dot(gp_Vec(theAxis));
  const double aUb = gp_Vec(thePStart, BRep_Tool::Pnt(aVb)).Dot(gp_Vec(theAxis));
  if (aUa <= aUb)
  {
    theVStart = aVa;
    theVEnd   = aVb;
  }
  else
  {
    theVStart = aVb;
    theVEnd   = aVa;
  }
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

  const TopoDS_Vertex                  aVFirst    = theSpine->FirstVertex();
  const TopoDS_Vertex                  aVLast     = theSpine->LastVertex();
  const TopoDS_Edge                    aSpineEdge = theSpine->Edges(theIEdge);
  TopoDS_Vertex                        aVEdgeStart, aVEdgeEnd;
  getElementarySpineVertices(theSpine, theIEdge, aPStart, aAxis, aVEdgeStart, aVEdgeEnd);
  const bool aAtSpineFirst =
    !theSpine->IsPeriodic() && theIEdge == 1 && !aVFirst.IsNull() && aVEdgeStart.IsSame(aVFirst);
  const bool aAtSpineLast = !theSpine->IsPeriodic() && theIEdge == theSpine->NbEdges()
                            && !aVLast.IsNull() && aVEdgeEnd.IsSame(aVLast);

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

    // Expand max search distance if explicit cliff edges on aFs lie beyond aDFree.
    double aMaxSearchD = aDFree;
    if (!aExpEdges.IsEmpty())
    {
      for (TopExp_Explorer aExExp(aFs, TopAbs_EDGE); aExExp.More(); aExExp.Next())
      {
        const TopoDS_Edge& aEe = TopoDS::Edge(aExExp.Current());
        if (!BRep_Tool::Degenerated(aEe) && isExplicitEdge(aExpEdges, aEe))
        {
          TopoDS_Vertex aVe1, aVe2;
          TopExp::Vertices(aEe, aVe1, aVe2);
          if (!aVe1.IsNull())
          {
            aMaxSearchD = std::max(aMaxSearchD, gp_Vec(aPv, BRep_Tool::Pnt(aVe1)).Dot(gp_Vec(aVt)));
          }
          if (!aVe2.IsNull())
          {
            aMaxSearchD = std::max(aMaxSearchD, gp_Vec(aPv, BRep_Tool::Pnt(aVe2)).Dot(gp_Vec(aVt)));
          }
        }
      }
    }

    // Trace ordered outer-wire end-boundary chains (returns invalid immediately if spine is on inner wire).
    const ChFi3d_EndBoundaryChain aEndFirst =
      aAtSpineFirst ? traceEndChain(aOuterWire,
                                    aFs,
                                    aSpineEdge,
                                    aVFirst,
                                    aVLast,
                                    aPv,
                                    aAxis,
                                    aVt,
                                    aNsolidS,
                                    aPlanes[aSide],
                                    theEFMap,
                                    aMaxSearchD,
                                    true,
                                    aParTol,
                                    aBandTol,
                                    theTol3d)
                    : ChFi3d_EndBoundaryChain();
    const ChFi3d_EndBoundaryChain aEndLast =
      aAtSpineLast ? traceEndChain(aOuterWire,
                                   aFs,
                                   aSpineEdge,
                                   aVLast,
                                   aVFirst,
                                   aPv,
                                   aAxis,
                                   aVt,
                                   aNsolidS,
                                   aPlanes[aSide],
                                   theEFMap,
                                   aMaxSearchD,
                                   false,
                                   aParTol,
                                   aBandTol,
                                   theTol3d)
                   : ChFi3d_EndBoundaryChain();

    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aEndChainEdges;
    if (aEndFirst.IsValid)
    {
      for (int i = 1; i <= aEndFirst.Segments.Length(); ++i)
      {
        aEndChainEdges.Add(aEndFirst.Segments.Value(i).Edge);
      }
    }
    if (aEndLast.IsValid)
    {
      for (int i = 1; i <= aEndLast.Segments.Length(); ++i)
      {
        aEndChainEdges.Add(aEndLast.Segments.Value(i).Edge);
      }
    }

    const double aScanUMin = std::min(0.0, aEndFirst.IsValid ? aEndFirst.UMin : 0.0);
    const double aScanUMax = std::max(aSpineLen, aEndLast.IsValid ? aEndLast.UMax : aSpineLen);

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

      // Check overlap with expanded spine interval and positive fillet side.
      if (!aIsExplicit)
      {
        if (aUMax < aScanUMin - aBandTol || aUMin > aScanUMax + aBandTol)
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
      else if (!aIsExplicit && aEndChainEdges.Contains(aE))
      {
        aKind = ChFi3d_EdgeBoundaryEnd;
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
        // Exclude longitudinal edges that lie strictly outside [aScanUMin, aScanUMax] and only kiss an endpoint.
        const double aOverlapLen = std::min(aScanUMax, aUMax) - std::max(aScanUMin, aUMin);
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

    // Pure KeepSurface mode (when not forced by Explicit): always keep the unclamped
    // free rolling ball d_free and trim overhanging walls via ov_notch extension
    // (aligned with SolidWorks KeepSurface on G4_02 and G4_04).
    if (!aAnyExplicit && thePolicy == ChFi3d_CliffSelectKeepSurface)
    {
      aIsClamped[s] = false;
      aGovDist[s]   = aDFree;
      aGovIdx[s]    = aEligible.front();
      continue;
    }

    // Spine-midpoint seeding with V3-2 Rolling-Ball-First priority (aligned with SolidWorks 2026):
    //  0) V3-2: If the unclamped free rolling-ball contact line (u, d_free) has a genuine interior
    //     segment on the support face (outside all narrower in-band cliff edges), preserve the G1
    //     free rolling ball d_free and let Stage 3 ov_notch trim any narrower low steps.
    //  1) Otherwise, strictly inside an in-band cliff segment -> clamp to that segment (smallest DistMin if nested).
    //  2) Strictly outside all in-band cliff segments -> unclamped free rolling ball d_free if inside face.
    //  3) Midpoint sits directly on a step discontinuity -> fall through to LengthAndDist fallback below.
    if (!aAnyExplicit && thePolicy == ChFi3d_CliffSelectMidpoint)
    {
      const double aUMid   = 0.5 * aSpineLen;
      const double aMidTol = std::max(10.0 * aTol, 1.e-3);

      // Step 0 (V3-2): Scan elementary spine sub-intervals partitioned by narrower cliff endpoints
      // for any non-degenerate interior free rolling-ball contact segment at d = d_free.
      {
        std::vector<double> aBreaks = {0.0, aSpineLen};
        for (int idx : aEligible)
        {
          const ChFi3d_CliffCandidate& aC = thePlan.Candidates.Value(idx);
          if (aC.DistMin < aDFree - aTol)
          {
            const double aU0 = std::max(0.0, std::min(aSpineLen, aC.UFirst - aFirstPar));
            const double aU1 = std::max(0.0, std::min(aSpineLen, aC.ULast - aFirstPar));
            aBreaks.push_back(aU0);
            aBreaks.push_back(aU1);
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

        TopoDS_Face aFsFreeFwd = (s == 0) ? theHS1->Face() : theHS2->Face();
        aFsFreeFwd.Orientation(TopAbs_FORWARD);
        const gp_Pln&           aPlFree = (s == 0) ? aPl1 : aPl2;
        const gp_Dir&           aVtFree = (s == 0) ? aVecTransl1 : aVecTransl2;
        BRepTopAdaptor_FClass2d aFreeClass(aFsFreeFwd, std::max(theTol3d, 1.e-5));
        const double            aDProbe = std::max(aTol, aDFree - aTol);

        bool aHasFreeSeg = false;
        for (size_t bi = 0; bi + 1 < aUniqBreaks.size() && !aHasFreeSeg; ++bi)
        {
          const double aT0 = aUniqBreaks[bi];
          const double aT1 = aUniqBreaks[bi + 1];
          if (aT1 - aT0 <= aMidTol)
          {
            continue;
          }
          const double aTMid = 0.5 * (aT0 + aT1);
          bool         aCoveredByNarrow = false;
          for (int idx : aEligible)
          {
            const ChFi3d_CliffCandidate& aC = thePlan.Candidates.Value(idx);
            if (aC.DistMin < aDFree - aTol && (aC.UFirst - aFirstPar) <= aTMid + aMidTol
                && (aC.ULast - aFirstPar) >= aTMid - aMidTol)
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
            const gp_Pnt aPPrb = aPv.Translated(aUp * gp_Vec(aAxis) + aDProbe * gp_Vec(aVtFree));
            double       aUf = 0.0, aVf = 0.0;
            ElSLib::PlaneParameters(aPlFree.Position(), aPPrb, aUf, aVf);
            if (aFreeClass.Perform(gp_Pnt2d(aUf, aVf)) == TopAbs_IN)
            {
              ++aInCount;
              aInMinU = std::min(aInMinU, aUp);
              aInMaxU = std::max(aInMaxU, aUp);
            }
          }
          if (aInCount >= 2 && (aInMaxU - aInMinU) > aMidTol)
          {
            aHasFreeSeg = true;
          }
        }

        if (aHasFreeSeg)
        {
          aIsClamped[s] = false;
          aGovDist[s]   = aDFree;
          aGovIdx[s]    = aEligible.front();
          continue;
        }
      }

      int          aMidIdx     = 0;
      double       aMidDist    = RealLast();
      bool         aTouchesMid = false;

      for (int idx : aEligible)
      {
        const ChFi3d_CliffCandidate& aC  = thePlan.Candidates.Value(idx);
        const double                 aU0 = aC.UFirst - aFirstPar;
        const double                 aU1 = aC.ULast - aFirstPar;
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
        aIsClamped[s] = true;
        aGovIdx[s]    = aMidIdx;
        aGovDist[s]   = aMidDist;
        continue;
      }
      if (!aTouchesMid)
      {
        // Only choose unclamped free rolling ball if (u_mid, d_free) truly lies inside support face
        // (avoids false unclamped selection when strong inward taper makes x_TFL > W/2).
        TopoDS_Face aFsMidFwd = (s == 0) ? theHS1->Face() : theHS2->Face();
        aFsMidFwd.Orientation(TopAbs_FORWARD);
        const gp_Pln& aPlMid = (s == 0) ? aPl1 : aPl2;
        const gp_Dir& aVtMid = (s == 0) ? aVecTransl1 : aVecTransl2;
        const gp_Pnt  aPMidFree =
          aPv.Translated(aUMid * gp_Vec(aAxis) + std::max(aTol, aDFree - aTol) * gp_Vec(aVtMid));
        double aUm = 0.0, aVm = 0.0;
        ElSLib::PlaneParameters(aPlMid.Position(), aPMidFree, aUm, aVm);
        BRepTopAdaptor_FClass2d aMidClass(aFsMidFwd, std::max(theTol3d, 1.e-5));
        if (aMidClass.Perform(gp_Pnt2d(aUm, aVm)) != TopAbs_OUT)
        {
          aIsClamped[s] = false;
          aGovDist[s]   = aDFree;
          aGovIdx[s]    = aEligible.front();
          continue;
        }
      }
    }

    // Standard selection policies: MinDist, MaxLength, LengthAndDist (swept overflow area).
    int    aBestIdx   = aEligible.front();
    double aBestScore = -1.0;
    double aBestDist  = RealLast();
    double aBestLen   = -1.0;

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
      else if (thePolicy == ChFi3d_CliffSelectMaxLength)
      {
        if (aLen > aBestLen + aTol
            || (std::abs(aLen - aBestLen) <= aTol && aC.DistMin < aBestDist))
        {
          aBetter = true;
        }
      }
      else // ChFi3d_CliffSelectLengthAndDist (retained fillet footprint area L * min(d, d_free))
      {
        const double aEffD   = std::min(aC.DistMin, aDFree);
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

  // Trace raw outer-wire end chains for both sides so checkSideClamping and Stage 3 share them.
  const TopoDS_Vertex aVFirstBp    = theSpine->FirstVertex();
  const TopoDS_Vertex aVLastBp     = theSpine->LastVertex();
  const TopoDS_Edge   aSpineEdgeBp = theSpine->Edges(theIEdge);
  TopoDS_Vertex       aVEdgeStartBp, aVEdgeEndBp;
  getElementarySpineVertices(theSpine, theIEdge, aPStart, aAxis, aVEdgeStartBp, aVEdgeEndBp);
  const bool aAtFirstBp =
    !theSpine->IsPeriodic() && theIEdge == 1 && !aVFirstBp.IsNull() && aVEdgeStartBp.IsSame(aVFirstBp);
  const bool aAtLastBp = !theSpine->IsPeriodic() && theIEdge == theSpine->NbEdges()
                         && !aVLastBp.IsNull() && aVEdgeEndBp.IsSame(aVLastBp);
  const double aBandTolBp = std::max(10.0 * theTol3d, 1.e-3);
  const double aParTolBp  = std::max(10.0 * theTol3d, 1.e-2);

  ChFi3d_EndBoundaryChain aRawEndFirst[2];
  ChFi3d_EndBoundaryChain aRawEndLast[2];
  for (int s = 0; s < 2; ++s)
  {
    const TopoDS_Wire aOW      = BRepTools::OuterWire(aFaces[s]);
    const gp_Dir      aNsolidS = computePlanarSolidNormal(aPlanes[s], aFaces[s]);
    const double      aMaxD    = std::max(aDFree, (aGovIdx[s] > 0) ? aGovDist[s] : aDFree);
    if (aAtFirstBp)
    {
      aRawEndFirst[s] = traceEndChain(aOW,
                                      aFaces[s],
                                      aSpineEdgeBp,
                                      aVFirstBp,
                                      aVLastBp,
                                      aPv,
                                      aAxis,
                                      aTrans[s],
                                      aNsolidS,
                                      aPlanes[s],
                                      theEFMap,
                                      aMaxD,
                                      true,
                                      aParTolBp,
                                      aBandTolBp,
                                      theTol3d);
    }
    if (aAtLastBp)
    {
      aRawEndLast[s] = traceEndChain(aOW,
                                     aFaces[s],
                                     aSpineEdgeBp,
                                     aVLastBp,
                                     aVFirstBp,
                                     aPv,
                                     aAxis,
                                     aTrans[s],
                                     aNsolidS,
                                     aPlanes[s],
                                     theEFMap,
                                     aMaxD,
                                     false,
                                     aParTolBp,
                                     aBandTolBp,
                                     theTol3d);
    }
  }

  auto checkSideClamping = [&](const int                theSide,
                               gp_Pnt&                  theOutRefPt,
                               double&                  theOppU0,
                               double&                  theOppU1,
                               bool&                    theOutHasOppFirst,
                               bool&                    theOutHasOppLast,
                               ChFi3d_EndBoundaryChain& theOutOppFirst,
                               ChFi3d_EndBoundaryChain& theOutOppLast) -> bool {
    theOutHasOppFirst = false;
    theOutHasOppLast  = false;
    theOutOppFirst    = ChFi3d_EndBoundaryChain();
    theOutOppLast     = ChFi3d_EndBoundaryChain();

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

    theOppU0 = 0.0;
    theOppU1 = aSpineLen;
    if (aRawEndFirst[theSide].IsValid && !aRawEndFirst[theSide].Segments.IsEmpty())
    {
      const ChFi3d_EndBoundarySeg& aSeg0 = aRawEndFirst[theSide].Segments.Value(1);
      if (aSeg0.IsPlanarAdj && !aSeg0.IsPerpToSupport)
      {
        const gp_Pln aPlEnd = BRepAdaptor_Surface(aSeg0.AdjFace, false).Plane();
        if (std::abs(aPlEnd.Axis().Direction().Dot(aAxis)) <= THE_GRAZING_SIN_THRESHOLD)
        {
          return false; // Constraint 3: grazing end-wall plane
        }
        IntAna_IntConicQuad aInt(gp_Lin(aPOpp0, aAxis), aPlEnd, Precision::Angular(), Precision::Confusion());
        if (aInt.IsDone() && !aInt.IsParallel() && aInt.NbPoints() >= 1)
        {
          theOppU0 = aInt.ParamOnConic(1);
        }
      }
      else if (!aSeg0.IsPlanarAdj && !aSeg0.IsPerpToSupport && !aSeg0.AdjFace.IsNull())
      {
        // V2-5: 3D curved end-wall (e.g. vertical cylinder curving in X-Y) intersecting opposite rail.
        gp_Pnt aHitP;
        double aHitPar = 0.0, aUs = 0.0, aVs = 0.0;
        gp_Dir aHitN;
        if (!intersectLineWithFaceSurface(gp_Lin(aPOpp0, aAxis),
                                          aSeg0.AdjFace,
                                          aPOpp0,
                                          0.0,
                                          std::max(aSpineLen, theRadius),
                                          aHitP,
                                          aHitPar,
                                          aUs,
                                          aVs,
                                          aHitN))
        {
          return false; // V25_G3: curved end-wall terminates before opposite tangent rail
        }
        theOppU0 = aHitPar;
      }
    }
    if (aRawEndLast[theSide].IsValid && !aRawEndLast[theSide].Segments.IsEmpty())
    {
      const ChFi3d_EndBoundarySeg& aSeg0 = aRawEndLast[theSide].Segments.Value(1);
      if (aSeg0.IsPlanarAdj && !aSeg0.IsPerpToSupport)
      {
        const gp_Pln aPlEnd = BRepAdaptor_Surface(aSeg0.AdjFace, false).Plane();
        if (std::abs(aPlEnd.Axis().Direction().Dot(aAxis)) <= THE_GRAZING_SIN_THRESHOLD)
        {
          return false; // Constraint 3: grazing end-wall plane
        }
        IntAna_IntConicQuad aInt(gp_Lin(aPOpp0, aAxis), aPlEnd, Precision::Angular(), Precision::Confusion());
        if (aInt.IsDone() && !aInt.IsParallel() && aInt.NbPoints() >= 1)
        {
          theOppU1 = aInt.ParamOnConic(1);
        }
      }
      else if (!aSeg0.IsPlanarAdj && !aSeg0.IsPerpToSupport && !aSeg0.AdjFace.IsNull())
      {
        gp_Pnt aHitP;
        double aHitPar = aSpineLen, aUs = 0.0, aVs = 0.0;
        gp_Dir aHitN;
        if (!intersectLineWithFaceSurface(gp_Lin(aPOpp0, aAxis),
                                          aSeg0.AdjFace,
                                          aPOpp0.Translated(aSpineLen * gp_Vec(aAxis)),
                                          aSpineLen,
                                          std::max(aSpineLen, theRadius),
                                          aHitP,
                                          aHitPar,
                                          aUs,
                                          aVs,
                                          aHitN))
        {
          return false;
        }
        theOppU1 = aHitPar;
      }
    }

    // V3-1: Detect & validate OppSideEndChain (base side-wall extension up to fillet cylinder).
    TopoDS_Face aFOppFwd = aFaces[aOpp];
    aFOppFwd.Orientation(TopAbs_FORWARD);
    const double            aClassTol = std::max(theTol3d, 1.e-5);
    BRepTopAdaptor_FClass2d aClassifier(aFOppFwd, aClassTol);

    auto evalOppSideEndChain = [&](const bool                     theIsFirst,
                                   const ChFi3d_EndBoundaryChain& theCliffRaw,
                                   bool&                          theOutActive,
                                   ChFi3d_EndBoundaryChain&       theOutChain,
                                   double&                        theInOutOppU) -> bool {
      theOutActive = false;
      const bool aAtEnd = theIsFirst ? aAtFirstBp : aAtLastBp;
      if (!aAtEnd || !theCliffRaw.IsValid || theCliffRaw.Segments.Length() != 1)
      {
        return true;
      }
      const ChFi3d_EndBoundarySeg& aCliffSeg = theCliffRaw.Segments.Value(1);
      if (!aCliffSeg.IsLine || !aCliffSeg.IsPlanarAdj || !aCliffSeg.IsPerpToSupport
          || aCliffSeg.AdjFace.IsNull() || std::abs(aCliffSeg.U1 - aCliffSeg.U0) > aTol)
      {
        return true;
      }
      const TopoDS_Face& aFEndCliff = aCliffSeg.AdjFace;

      const TopoDS_Wire   aOWOpp     = BRepTools::OuterWire(aFaces[aOpp]);
      const gp_Dir        aNsolidOpp = computePlanarSolidNormal(aPlanes[aOpp], aFaces[aOpp]);
      const TopoDS_Vertex aVStart    = theIsFirst ? aVFirstBp : aVLastBp;
      const TopoDS_Vertex aVStop     = theIsFirst ? aVLastBp : aVFirstBp;
      const double        aSpineEndU = theIsFirst ? 0.0 : aSpineLen;

      const ChFi3d_EndBoundaryChain aOppRaw = traceEndChain(aOWOpp,
                                                            aFaces[aOpp],
                                                            aSpineEdgeBp,
                                                            aVStart,
                                                            aVStop,
                                                            aPv,
                                                            aAxis,
                                                            aTrans[aOpp],
                                                            aNsolidOpp,
                                                            aPlanes[aOpp],
                                                            theEFMap,
                                                            aDeltaS + 1.0,
                                                            theIsFirst,
                                                            aParTolBp,
                                                            aBandTolBp,
                                                            theTol3d,
                                                            false);
      if (!aOppRaw.IsValid || aOppRaw.Segments.IsEmpty())
      {
        return true;
      }

      const ChFi3d_EndBoundaryChain aOppClip =
        clipEndChainToDist(aOppRaw, aDeltaS, aSpineEndU, theIsFirst, aTol, aPv, aAxis, aTrans[aOpp]);
      if (!aOppClip.IsValid || aOppClip.Segments.IsEmpty())
      {
        return true;
      }

      const bool aOppChainDetected =
        (aOppClip.Segments.Length() >= 2 || !aOppClip.Segments.Value(1).AdjFace.IsSame(aFEndCliff));
      if (!aOppChainDetected)
      {
        return true;
      }

      // Once OppSideEndChain is detected, failing ANY of the 5 red-line guardrails MUST refuse
      // cleanly (return false) — NEVER fall back to legacy OnSame!

      // Red Line 4: Chain must reach aDeltaS without hitting the front/outer base edge early.
      if (!aOppClip.ReachesContact)
      {
        return false;
      }

      // Red Line 2: Outward extension along spine axis <= min(1.5 * aDeltaS, 2.0 * R).
      const double aMaxOutExt = std::min(1.5 * aDeltaS, 2.0 * theRadius);
      const double aOutExt =
        theIsFirst ? std::max(0.0, -aOppClip.UMin) : std::max(0.0, aOppClip.UMax - aSpineLen);
      if (aOutExt > aMaxOutExt + aTol)
      {
        return false;
      }

      // Red Line 3 (vertical extruded convex side wall) & Red Line 1 (grazing angle > 15 deg).
      for (int k = 1; k <= aOppClip.Segments.Length(); ++k)
      {
        const ChFi3d_EndBoundarySeg& aS = aOppClip.Segments.Value(k);
        if (aS.AdjFace.IsNull() || aS.IsHorizontalStep || !aS.IsConvex || !aS.IsPerpToSupport)
        {
          return false;
        }
        BRepAdaptor_Surface aBasS(aS.AdjFace, false);
        if (!isSupportedCurvedSurface(aBasS.GetType()))
        {
          return false;
        }
        if (aS.IsLine && aS.IsPlanarAdj)
        {
          if (std::abs(aBasS.Plane().Axis().Direction().Dot(aAxis)) <= THE_STEP_SIN_THRESHOLD)
          {
            return false; // Red Line 1: grazing planar side wall <= 15 deg
          }
        }
        else
        {
          constexpr int aNGraze = 9;
          for (int g = 0; g < aNGraze; ++g)
          {
            const double aDg = aS.D0 + (aS.D1 - aS.D0) * (static_cast<double>(g) / (aNGraze - 1));
            double       aUg = 0.0;
            gp_Pnt       aPg;
            if (!evalCurveUAtD(aS.Edge, aPv, aAxis, aTrans[aOpp], aDg, aUg, aPg))
            {
              return false;
            }
            gp_Dir aNg;
            if (!evalSurfaceNormalAt(aS.AdjFace, aPg, aNg)
                || std::abs(aNg.Dot(aAxis)) <= THE_STEP_SIN_THRESHOLD)
            {
              return false; // Red Line 1: grazing curved side wall <= 15 deg
            }
          }
        }
      }

      // Red Line 5: Spatial clearance in extension zone (5x5 base interior + 3D obstacle check).
      if (aOutExt > aTol)
      {
        // 5a. Base-face interior check on the outward flare triangle between chain and spine end.
        constexpr int aNGrid = 5;
        for (int j = 1; j < aNGrid; ++j)
        {
          const double aDj = aDeltaS * (static_cast<double>(j) / aNGrid);
          double       aUj = aSpineEndU;
          for (int k = 1; k <= aOppClip.Segments.Length(); ++k)
          {
            const ChFi3d_EndBoundarySeg& aS = aOppClip.Segments.Value(k);
            if (aDj >= aS.D0 - aTol && aDj <= aS.D1 + aTol)
            {
              gp_Pnt aPj;
              if (evalCurveUAtD(aS.Edge, aPv, aAxis, aTrans[aOpp], aDj, aUj, aPj))
              {
                break;
              }
            }
          }
          const bool aFlaredAtD = theIsFirst ? (aUj < -aTol) : (aUj > aSpineLen + aTol);
          if (aFlaredAtD)
          {
            for (int i = 1; i < aNGrid; ++i)
            {
              const double aFrac = static_cast<double>(i) / aNGrid;
              const double aUi   = aUj + (aSpineEndU - aUj) * aFrac;
              const gp_Pnt aPij =
                aQ.Translated(aUi * gp_Vec(aAxis) + aDj * gp_Vec(aTrans[aOpp]));
              double aU2 = 0.0, aV2 = 0.0;
              ElSLib::PlaneParameters(aPlanes[aOpp].Position(), aPij, aU2, aV2);
              if (aClassifier.Perform(gp_Pnt2d(aU2, aV2)) == TopAbs_OUT)
              {
                return false;
              }
            }
          }
        }

        // 5b. 3D obstacle check against all unrelated faces in theEFMap within extension prism.
        const double aClearTol = std::min(0.1, 0.05 * aDPerp);
        const double aExtU0    = theIsFirst ? aOppClip.UMin : aSpineLen;
        const double aExtU1    = theIsFirst ? 0.0 : aOppClip.UMax;
        Bnd_Box      aExtBox;
        for (int iu = 0; iu < 2; ++iu)
        {
          const double aUu = (iu == 0) ? (aExtU0 + aClearTol) : (aExtU1 - aClearTol);
          for (int is = 0; is < 2; ++is)
          {
            const double aSs = (is == 0) ? aClearTol : (aDeltaS - aClearTol);
            for (int ih = 0; ih < 2; ++ih)
            {
              const double aHh = (ih == 0) ? aClearTol : (aDPerp - aClearTol);
              aExtBox.Add(aQ.Translated(aUu * gp_Vec(aAxis) + aSs * gp_Vec(aTrans[aOpp])
                                        + aHh * gp_Vec(aNormals[aOpp])));
            }
          }
        }

        NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSkipFaces;
        aSkipFaces.Add(aFaces[0]);
        aSkipFaces.Add(aFaces[1]);
        aSkipFaces.Add(aFEndCliff);
        for (int k = 1; k <= aOppClip.Segments.Length(); ++k)
        {
          aSkipFaces.Add(aOppClip.Segments.Value(k).AdjFace);
        }

        NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSeenFaces;
        std::vector<TopoDS_Face>                             aFaceQueue;
        auto pushFace = [&](const TopoDS_Face& theF) {
          if (!theF.IsNull() && aSeenFaces.Add(theF))
          {
            aFaceQueue.push_back(theF);
          }
        };
        pushFace(aFaces[0]);
        pushFace(aFaces[1]);
        pushFace(aFEndCliff);
        for (int k = 1; k <= aOppClip.Segments.Length(); ++k)
        {
          pushFace(aOppClip.Segments.Value(k).AdjFace);
        }

        for (size_t qIdx = 0; qIdx < aFaceQueue.size(); ++qIdx)
        {
          const TopoDS_Face aCurF = aFaceQueue[qIdx];
          for (TopExp_Explorer aExE(aCurF, TopAbs_EDGE); aExE.More(); aExE.Next())
          {
            const TopoDS_Edge& aEc = TopoDS::Edge(aExE.Current());
            if (!theEFMap.Contains(aEc))
            {
              continue;
            }
            for (NCollection_List<TopoDS_Shape>::Iterator aItF(theEFMap(aEc)); aItF.More(); aItF.Next())
            {
              pushFace(TopoDS::Face(aItF.Value()));
            }
          }
          if (aSkipFaces.Contains(aCurF))
          {
            continue;
          }
          Bnd_Box aFBox;
          BRepBndLib::Add(aCurF, aFBox);
          if (aFBox.IsVoid() || aFBox.IsOut(aExtBox))
          {
            continue;
          }
          // Confirm actual face point lies strictly inside the local (u, s, h) extension prism.
          TopoDS_Face aCandFwd = aCurF;
          aCandFwd.Orientation(TopAbs_FORWARD);
          double aFU1 = 0.0, aFU2 = 0.0, aFV1 = 0.0, aFV2 = 0.0;
          BRepTools::UVBounds(aCandFwd, aFU1, aFU2, aFV1, aFV2);
          BRepAdaptor_Surface     aBasC(aCandFwd, false);
          BRepTopAdaptor_FClass2d aClsC(aCandFwd, aClassTol);
          for (int ku = 0; ku < 5; ++ku)
          {
            const double aUc = aFU1 + (aFU2 - aFU1) * (static_cast<double>(ku) / 4.0);
            for (int kv = 0; kv < 5; ++kv)
            {
              const double aVc = aFV1 + (aFV2 - aFV1) * (static_cast<double>(kv) / 4.0);
              if (aClsC.Perform(gp_Pnt2d(aUc, aVc)) == TopAbs_OUT)
              {
                continue;
              }
              const gp_Pnt aPc = aBasC.Value(aUc, aVc);
              const gp_Vec aRel(aQ, aPc);
              const double aPu = aRel.Dot(gp_Vec(aAxis));
              const double aPs = aRel.Dot(gp_Vec(aTrans[aOpp]));
              const double aPh = aRel.Dot(gp_Vec(aNormals[aOpp]));
              if (aPu > aExtU0 + aClearTol && aPu < aExtU1 - aClearTol
                  && aPs > aClearTol && aPs < aDeltaS - aClearTol
                  && aPh > aClearTol && aPh < aDPerp - aClearTol)
              {
                return false; // Red Line 5: 3D obstacle intrudes into extension zone
              }
            }
          }
        }
      }

      theOutActive = true;
      theOutChain  = aOppClip;
      theInOutOppU = aOppClip.UAtContact;
      return true;
    };

    if (!evalOppSideEndChain(true, aRawEndFirst[theSide], theOutHasOppFirst, theOutOppFirst, theOppU0)
        || !evalOppSideEndChain(false, aRawEndLast[theSide], theOutHasOppLast, theOutOppLast, theOppU1))
    {
      return false;
    }

    if (theOppU0 >= theOppU1 - aTol)
    {
      return false; // Constraint 4: bottom tangent line collision
    }

    constexpr int aNbCheck = 9;
    for (int k = 0; k < aNbCheck; ++k)
    {
      const double aT = theOppU0 + (theOppU1 - theOppU0) * (static_cast<double>(k) / (aNbCheck - 1));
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

  gp_Pnt                  aRefPt[2];
  double                  aOppU0Arr[2]        = {0.0, 0.0};
  double                  aOppU1Arr[2]        = {aSpineLen, aSpineLen};
  bool                    aHasOppFirstArr[2]  = {false, false};
  bool                    aHasOppLastArr[2]   = {false, false};
  ChFi3d_EndBoundaryChain aOppFirstArr[2];
  ChFi3d_EndBoundaryChain aOppLastArr[2];
  const bool              aFits1 = aHas1
                                     ? checkSideClamping(0,
                                                         aRefPt[0],
                                                         aOppU0Arr[0],
                                                         aOppU1Arr[0],
                                                         aHasOppFirstArr[0],
                                                         aHasOppLastArr[0],
                                                         aOppFirstArr[0],
                                                         aOppLastArr[0])
                                     : false;
  const bool              aFits2 = aHas2
                                     ? checkSideClamping(1,
                                                         aRefPt[1],
                                                         aOppU0Arr[1],
                                                         aOppU1Arr[1],
                                                         aHasOppFirstArr[1],
                                                         aHasOppLastArr[1],
                                                         aOppFirstArr[1],
                                                         aOppLastArr[1])
                                     : false;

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

  // Stage 3: Build ordered Spans and Risers along the spine for ov_notch overhang trimming.
  // Compute exact cylinder frame matching ChFi3d_MakeCliffKPart (u = 0 on S1, u = aCylAng on S2).
  gp_Pnt aP1, aP2, aCenter;
  if (thePlan.CliffSide == 1)
  {
    aP1 = thePlan.CliffRefPoint;
    double aU, aV;
    ElSLib::PlaneParameters(aPl2.Position(), aP1, aU, aV);
    const gp_Pnt aQ      = ElSLib::PlaneValue(aU, aV, aPl2.Position());
    const double aDPerp  = gp_Vec(aQ, aP1).Dot(gp_Vec(aD2));
    const double aDeltaS = std::sqrt(2.0 * aDPerp * theRadius - aDPerp * aDPerp);
    aP2                  = aQ.Translated(aDeltaS * gp_Vec(aVecTransl2));
    aCenter              = aP2.Translated(theRadius * gp_Vec(aD2));
  }
  else
  {
    aP2 = thePlan.CliffRefPoint;
    double aU, aV;
    ElSLib::PlaneParameters(aPl1.Position(), aP2, aU, aV);
    const gp_Pnt aQ      = ElSLib::PlaneValue(aU, aV, aPl1.Position());
    const double aDPerp  = gp_Vec(aQ, aP2).Dot(gp_Vec(aD1));
    const double aDeltaS = std::sqrt(2.0 * aDPerp * theRadius - aDPerp * aDPerp);
    aP1                  = aQ.Translated(aDeltaS * gp_Vec(aVecTransl1));
    aCenter              = aP1.Translated(theRadius * gp_Vec(aD1));
  }

  const gp_Vec aVto1(aCenter, aP1);
  const gp_Vec aVto2(aCenter, aP2);
  const double aCylAng = aVto1.Angle(aVto2);
  const gp_Dir aCylX(aVto1);
  gp_Ax3       aCylAx3(aCenter, aAxis, aCylX);
  if (aCylAx3.YDirection().Dot(gp_Dir(aVto2)) < 0.0)
  {
    aCylAx3.YReverse();
  }
  const gp_Dir aCylY       = aCylAx3.YDirection();
  const double aUCliffBase = (thePlan.CliffSide == 1) ? 0.0 : aCylAng;
  const gp_Dir aDSup       = (thePlan.CliffSide == 1) ? aD1 : aD2;
  const gp_Pln aPlSup      = (thePlan.CliffSide == 1) ? aPl1 : aPl2;
  const double aDContact   = thePlan.GoverningDist;
  const double aSpanTol    = std::max(10.0 * theTol3d, 1.e-3);

  thePlan.OppUFirst         = aOppU0Arr[aChosen];
  thePlan.OppULast          = aOppU1Arr[aChosen];
  thePlan.CylCenter         = aCenter;
  thePlan.CylAxis           = aAxis;
  thePlan.CylP1             = aP1;
  thePlan.CylP2             = aP2;
  thePlan.CylRadius         = theRadius;
  thePlan.SpineLen          = aSpineLen;
  thePlan.SpinePStart       = aPv;
  thePlan.OppFace           = aFaces[1 - aChosen];
  thePlan.NeedsShallowWedge = false;

  // Clip outer-wire end chains on CliffSide to aDContact (Option B: active cliff-rail domain).
  thePlan.EndChainFirst =
    clipEndChainToDist(aRawEndFirst[aChosen], aDContact, 0.0, true, aSpanTol, aPv, aAxis, aTrans[aChosen]);
  thePlan.EndChainLast = clipEndChainToDist(aRawEndLast[aChosen],
                                            aDContact,
                                            aSpineLen,
                                            false,
                                            aSpanTol,
                                            aPv,
                                            aAxis,
                                            aTrans[aChosen]);

  // V2-3 Pass 2: If a slanted or multi-segment end chain stopped early at an inward low shoulder
  // below aDContact, re-trace with theAllowInwardStep = true so the horizontal ledge + upper riser
  // become part of the unified multi-face end chain (leaves straight vertical low shoulders in G0-G7/N8 untouched).
  {
    const TopoDS_Wire aOWChosen      = BRepTools::OuterWire(aFaces[aChosen]);
    const gp_Dir      aNsolidChosen  = computePlanarSolidNormal(aPlanes[aChosen], aFaces[aChosen]);
    if (aAtFirstBp && thePlan.EndChainFirst.IsValid && !thePlan.EndChainFirst.ReachesContact
        && (thePlan.EndChainFirst.IsSlanted || thePlan.EndChainFirst.Segments.Length() >= 2))
    {
      const ChFi3d_EndBoundaryChain aRaw2 = traceEndChain(aOWChosen,
                                                          aFaces[aChosen],
                                                          aSpineEdgeBp,
                                                          aVFirstBp,
                                                          aVLastBp,
                                                          aPv,
                                                          aAxis,
                                                          aTrans[aChosen],
                                                          aNsolidChosen,
                                                          aPlanes[aChosen],
                                                          theEFMap,
                                                          aDContact,
                                                          true,
                                                          aParTolBp,
                                                          aBandTolBp,
                                                          theTol3d,
                                                          true);
      const ChFi3d_EndBoundaryChain aClip2 =
        clipEndChainToDist(aRaw2, aDContact, 0.0, true, aSpanTol, aPv, aAxis, aTrans[aChosen]);
      if (aClip2.IsValid && aClip2.ReachesContact)
      {
        thePlan.EndChainFirst = aClip2;
      }
    }
    if (aAtLastBp && thePlan.EndChainLast.IsValid && !thePlan.EndChainLast.ReachesContact
        && (thePlan.EndChainLast.IsSlanted || thePlan.EndChainLast.Segments.Length() >= 2))
    {
      const ChFi3d_EndBoundaryChain aRaw2 = traceEndChain(aOWChosen,
                                                          aFaces[aChosen],
                                                          aSpineEdgeBp,
                                                          aVLastBp,
                                                          aVFirstBp,
                                                          aPv,
                                                          aAxis,
                                                          aTrans[aChosen],
                                                          aNsolidChosen,
                                                          aPlanes[aChosen],
                                                          theEFMap,
                                                          aDContact,
                                                          false,
                                                          aParTolBp,
                                                          aBandTolBp,
                                                          theTol3d,
                                                          true);
      const ChFi3d_EndBoundaryChain aClip2 =
        clipEndChainToDist(aRaw2, aDContact, aSpineLen, false, aSpanTol, aPv, aAxis, aTrans[aChosen]);
      if (aClip2.IsValid && aClip2.ReachesContact)
      {
        thePlan.EndChainLast = aClip2;
      }
    }
  }

  thePlan.EndChainFirst.OppUAtEnd = thePlan.OppUFirst;
  thePlan.EndChainLast.OppUAtEnd  = thePlan.OppULast;
  thePlan.HasOppSideChainFirst    = aHasOppFirstArr[aChosen];
  thePlan.HasOppSideChainLast     = aHasOppLastArr[aChosen];
  if (thePlan.HasOppSideChainFirst)
  {
    thePlan.OppChainFirst           = aOppFirstArr[aChosen];
    thePlan.OppChainFirst.OppUAtEnd = thePlan.OppUFirst;
  }
  if (thePlan.HasOppSideChainLast)
  {
    thePlan.OppChainLast           = aOppLastArr[aChosen];
    thePlan.OppChainLast.OppUAtEnd = thePlan.OppULast;
  }

  // Record all horizontal step edges absorbed by EndChainFirst / EndChainLast so Guardrail 4
  // and aRawSpans do not double-process or misclassify them as interior notches/overhangs.
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aAbsorbedStepEdges;
  auto collectAbsorbedSteps = [&](const ChFi3d_EndBoundaryChain& theCh) {
    if (!theCh.IsValid)
    {
      return;
    }
    for (int k = 1; k <= theCh.Segments.Length(); ++k)
    {
      if (theCh.Segments.Value(k).IsHorizontalStep)
      {
        aAbsorbedStepEdges.Add(theCh.Segments.Value(k).Edge);
      }
    }
  };
  collectAbsorbedSteps(thePlan.EndChainFirst);
  collectAbsorbedSteps(thePlan.EndChainLast);

  thePlan.CliffUFirst =
    thePlan.EndChainFirst.IsValid ? thePlan.EndChainFirst.UAtContact : 0.0;
  thePlan.CliffULast =
    thePlan.EndChainLast.IsValid ? thePlan.EndChainLast.UAtContact : aSpineLen;
  thePlan.HasEndTaper =
    (thePlan.CliffUFirst > aSpanTol || thePlan.CliffULast < aSpineLen - aSpanTol);
  thePlan.HasEndFlare =
    (thePlan.CliffUFirst < -aSpanTol || thePlan.CliffULast > aSpineLen + aSpanTol);
  const bool aFirstNeedsCustom =
    thePlan.EndChainFirst.IsValid
    && (thePlan.EndChainFirst.IsSlanted || thePlan.EndChainFirst.HasCurvedSeg
        || thePlan.EndChainFirst.Segments.Length() >= 2);
  const bool aLastNeedsCustom =
    thePlan.EndChainLast.IsValid
    && (thePlan.EndChainLast.IsSlanted || thePlan.EndChainLast.HasCurvedSeg
        || thePlan.EndChainLast.Segments.Length() >= 2);
  thePlan.HasSlantedEnd = (aFirstNeedsCustom || aLastNeedsCustom
                           || thePlan.HasOppSideChainFirst || thePlan.HasOppSideChainLast);

  // Guardrail 4: Reject if any non-cliff obstacle on the support face (inner hole/slot,
  // raised boss, re-entry hook wall, or oblique/curved outer wall) intrudes strictly
  // inside the swept fillet footprint [aEnvMin, aEnvMax] x [0, aDContact].
  const double aEnvMin = std::min(
    0.0,
    std::min(thePlan.OppUFirst, thePlan.EndChainFirst.IsValid ? thePlan.EndChainFirst.UMin : 0.0));
  const double aEnvMax = std::max(
    aSpineLen,
    std::max(thePlan.OppULast, thePlan.EndChainLast.IsValid ? thePlan.EndChainLast.UMax : aSpineLen));
  for (int i = 1; i <= thePlan.Candidates.Length(); ++i)
  {
    const ChFi3d_CliffCandidate& aC = thePlan.Candidates.Value(i);
    if (aC.SupportSide != thePlan.CliffSide || aC.Kind != ChFi3d_EdgeNotch)
    {
      continue;
    }
    if (aAbsorbedStepEdges.Contains(aC.Edge))
    {
      continue;
    }
    const double aV0 = std::max(aEnvMin, aC.RawUFirst - aFirstPar);
    const double aV1 = std::min(aEnvMax, aC.RawULast - aFirstPar);
    if (aV1 - aV0 > aSpanTol && aC.DistMin < aDContact - aSpanTol)
    {
      thePlan.IsRadiusTooLarge = true;
      return true;
    }
  }

  // Guardrail 5 (v1 + V2-1 + V2-2 + V2-3 hardened scope gates for slanted/multi-face end chains).
  if (thePlan.CliffUFirst >= thePlan.CliffULast - aSpanTol
      || thePlan.OppUFirst >= thePlan.OppULast - aSpanTol)
  {
    thePlan.IsRadiusTooLarge = true;
    return true;
  }

  const double      aUOppBase   = (thePlan.CliffSide == 1) ? aCylAng : 0.0;
  const gp_Pnt      aPOppRef    = (thePlan.CliffSide == 1) ? aP2 : aP1;
  const gp_Dir      aNFrontOut  = aNormals[aChosen];
  const gp_Dir      aVtSupDir   = aTrans[aChosen];
  const gp_Dir      aVtOppDir   = aTrans[1 - aChosen];
  const double      aMaxOppDist = gp_Vec(aPv, aPOppRef).Dot(gp_Vec(aVtOppDir));
  const gp_Cylinder aFilCyl(aCylAx3, theRadius);
  const double      aSignCyl    = (thePlan.CliffSide == 2) ? 1.0 : -1.0;

  auto checkEndChainV1 = [&](ChFi3d_EndBoundaryChain& theCh, const bool theActive) -> bool {
    if (!theActive)
    {
      return true;
    }
    if (theCh.HasMixedConvexity)
    {
      return false; // V2-1/V2-2 guardrail: forbid mixed convex/concave segments on same end chain
    }
    if (theCh.IsSlanted && !theCh.ReachesContact)
    {
      return false; // V2-3 guardrail: unabsorbable overhang/ledge (concave, oblique, curved, or dead-end)
    }
    for (int k = 1; k <= theCh.Segments.Length(); ++k)
    {
      ChFi3d_EndBoundarySeg& aS = theCh.Segments.ChangeValue(k);
      if (aS.AdjFace.IsNull())
      {
        return false;
      }
      BRepAdaptor_Surface aBasS(aS.AdjFace, false);
      if (aS.IsHorizontalStep)
      {
        // V2-3: Horizontal step wall must be linear, planar, convex receding, spine-parallel & hit cylinder in (0, aCylAng).
        if (!aS.IsLine || !aS.IsPlanarAdj || !aS.IsConvex)
        {
          return false;
        }
        const gp_Pln aPlS = aBasS.Plane();
        const gp_Dir aNS  = aPlS.Axis().Direction();
        if (std::abs(aNS.Dot(aAxis)) > 1.e-4)
        {
          return false;
        }
        const double aA    = theRadius * aNS.Dot(aCylX);
        const double aB    = theRadius * aNS.Dot(aCylY);
        const double aCval = gp_Vec(aCenter, aPlS.Location()).Dot(gp_Vec(aNS));
        const double aM    = std::hypot(aA, aB);
        if (aM <= Precision::Confusion() || std::abs(aCval) > aM + aSpanTol)
        {
          return false;
        }
        const double aRatio    = std::max(-1.0, std::min(1.0, aCval / aM));
        const double aPhi      = std::atan2(aB, aA);
        const double aDelta    = std::acos(aRatio);
        const double aRoots[2] = {aPhi + aDelta, aPhi - aDelta};
        bool         aFoundU   = false;
        double       aBestU    = 0.0;
        double       aBestDist = RealLast();
        for (double aR : aRoots)
        {
          while (aR < 0.0)
          {
            aR += 2.0 * M_PI;
          }
          while (aR >= 2.0 * M_PI)
          {
            aR -= 2.0 * M_PI;
          }
          if (aR <= Precision::Angular() || aR >= aCylAng - Precision::Angular())
          {
            continue;
          }
          const gp_Pnt aPt = aCenter.Translated(theRadius * std::cos(aR) * gp_Vec(aCylX)
                                                + theRadius * std::sin(aR) * gp_Vec(aCylY));
          double       aUs = 0.0, aVs = 0.0;
          ElSLib::PlaneParameters(aPlSup.Position(), aPt, aUs, aVs);
          const gp_Pnt aPtOnSup = ElSLib::PlaneValue(aUs, aVs, aPlSup.Position());
          const double aHeight  = gp_Vec(aPtOnSup, aPt).Dot(gp_Vec(aDSup));
          if (aHeight <= aSpanTol)
          {
            continue;
          }
          const double aDistU = std::abs(aR - aUCliffBase);
          if (aDistU < aBestDist)
          {
            aFoundU   = true;
            aBestDist = aDistU;
            aBestU    = aR;
          }
        }
        if (!aFoundU)
        {
          return false;
        }
        aS.UWallStep = aBestU;
      }
      else if (aS.IsLine && aS.IsPlanarAdj)
      {
        // Constraint 3: reject grazing planar end-wall nearly parallel to spine axis
        const gp_Pln aPlS = aBasS.Plane();
        if (std::abs(aPlS.Axis().Direction().Dot(aAxis)) <= THE_GRAZING_SIN_THRESHOLD)
        {
          return false;
        }
      }
      else
      {
        // V2-5: Curved edge or non-planar end wall — check supported surface type & 9-point grazing guard.
        if (!isSupportedCurvedSurface(aBasS.GetType()))
        {
          return false;
        }
        constexpr int aNGraze = 9;
        for (int g = 0; g < aNGraze; ++g)
        {
          const double aDg = aS.D0 + (aS.D1 - aS.D0) * (static_cast<double>(g) / (aNGraze - 1));
          double       aUg = 0.0;
          gp_Pnt       aPg;
          if (!evalCurveUAtD(aS.Edge, aPv, aAxis, aVtSupDir, aDg, aUg, aPg))
          {
            return false;
          }
          gp_Dir aNg;
          if (!evalSurfaceNormalAt(aS.AdjFace, aPg, aNg)
              || std::abs(aNg.Dot(aAxis)) <= THE_GRAZING_SIN_THRESHOLD)
          {
            return false; // V25_G1: grazing curved wall tangent <= 5 deg
          }
        }
      }
    }
    return true;
  };
  if (!checkEndChainV1(thePlan.EndChainFirst, aFirstNeedsCustom)
      || !checkEndChainV1(thePlan.EndChainLast, aLastNeedsCustom))
  {
    thePlan.IsRadiusTooLarge = true;
    return true;
  }

  // V2-2: Unified crease-cylinder joint evaluator & strict u_cyl monotonicity guard
  // (catches 3D Y-skewed crease crossings / bow-tie wires on both convex and concave multi-face chains).
  auto computeEndChainJoints = [&](const ChFi3d_EndBoundaryChain& theCh,
                                   const bool                     theActive,
                                   std::vector<double>&           theUJoints,
                                   bool&                          theShallowBreakout) -> bool {
    theUJoints.clear();
    theShallowBreakout = false;
    if (!theActive || !theCh.IsValid || theCh.Segments.IsEmpty())
    {
      return true;
    }
    const int aN = theCh.Segments.Length();
    theUJoints.assign(aN + 1, 0.0);
    theUJoints[0]  = aUOppBase;
    theUJoints[aN] = aUCliffBase;
    if (aN < 2)
    {
      return true;
    }

    for (int k = 1; k < aN; ++k)
    {
      const ChFi3d_EndBoundarySeg& aSegLow  = theCh.Segments.Value(k);
      const ChFi3d_EndBoundarySeg& aSegHigh = theCh.Segments.Value(k + 1);
      if (aSegHigh.SameFaceWithPrev)
      {
        // Coplanar split: find cylinder angle u whose d_sup matches aSegLow.D1
        double aBestU = 0.5 * (theUJoints[k - 1] + aUCliffBase);
        double aLo    = std::min(aUOppBase, aUCliffBase);
        double aHi    = std::max(aUOppBase, aUCliffBase);
        for (int it = 0; it < 32; ++it)
        {
          const double aMid = 0.5 * (aLo + aHi);
          const gp_Pnt aPm  = aCenter.Translated(theRadius * std::cos(aMid) * gp_Vec(aCylX)
                                                 + theRadius * std::sin(aMid) * gp_Vec(aCylY));
          const double aDm  = gp_Vec(aPv, aPm).Dot(gp_Vec(aVtSupDir));
          const bool   aInc = (thePlan.CliffSide == 2);
          if ((aInc && aDm < aSegLow.D1) || (!aInc && aDm > aSegLow.D1))
          {
            aLo = aMid;
          }
          else
          {
            aHi = aMid;
          }
          aBestU = aMid;
        }
        theUJoints[k] = aBestU;
        continue;
      }

      const TopoDS_Vertex& aVk  = aSegLow.EndVtx;
      const gp_Pnt         aPVk = BRep_Tool::Pnt(aVk);
      const bool           aExpForward = !aSegLow.IsConvex;
      TopoDS_Edge          aESplit;
      TopoDS_Edge          aESplitFallback;
      for (TopExp_Explorer aExE(aSegLow.AdjFace, TopAbs_EDGE); aExE.More(); aExE.Next())
      {
        const TopoDS_Edge& aEc = TopoDS::Edge(aExE.Current());
        if (BRep_Tool::Degenerated(aEc) || aEc.IsSame(aSegLow.Edge) || aEc.IsSame(aSegHigh.Edge)
            || !theEFMap.Contains(aEc))
        {
          continue;
        }
        TopoDS_Vertex aVa, aVb;
        TopExp::Vertices(aEc, aVa, aVb);
        if (!aVk.IsSame(aVa) && !aVk.IsSame(aVb))
        {
          continue;
        }
        bool aSharesHigh = false;
        for (NCollection_List<TopoDS_Shape>::Iterator aItF(theEFMap(aEc)); aItF.More(); aItF.Next())
        {
          if (aItF.Value().IsSame(aSegHigh.AdjFace))
          {
            aSharesHigh = true;
            break;
          }
        }
        if (!aSharesHigh)
        {
          continue;
        }
        if (aESplitFallback.IsNull())
        {
          aESplitFallback = aEc;
        }
        const TopoDS_Vertex aVOther = aVk.IsSame(aVa) ? aVb : aVa;
        const double        aDotFwd = gp_Vec(aPVk, BRep_Tool::Pnt(aVOther)).Dot(gp_Vec(aNFrontOut));
        if ((aExpForward && aDotFwd > 1.e-3) || (!aExpForward && aDotFwd < -1.e-3))
        {
          aESplit = aEc;
          break;
        }
      }
      if (aESplit.IsNull())
      {
        aESplit = aESplitFallback;
      }
      if (aESplit.IsNull())
      {
        return false;
      }
      double aBestU         = 0.0;
      bool   aFoundPastEdge = false;
      if (!intersectCreaseEdgeWithCyl(aESplit,
                                      aVk,
                                      aNFrontOut,
                                      aExpForward,
                                      aFilCyl,
                                      aCylAx3,
                                      theRadius,
                                      aCylAng,
                                      aSpanTol,
                                      aBestU,
                                      aFoundPastEdge))
      {
        if (aExpForward && aFoundPastEdge)
        {
          theShallowBreakout = true;
          theUJoints.clear();
          return true;
        }
        return false;
      }
      theUJoints[k] = aBestU;
    }

    // Strict u_cyl monotonicity across all joints P[0..N] (prevents bow-tie self-intersection).
    // V2-3 horizontal step segments lie on a constant-u generator (u[k+1] == u[k] == UWallStep).
    for (int k = 0; k < aN; ++k)
    {
      const ChFi3d_EndBoundarySeg& aSegK = theCh.Segments.Value(k + 1);
      if (aSegK.IsHorizontalStep)
      {
        if (std::abs(theUJoints[k + 1] - theUJoints[k]) > 1.e-3)
        {
          return false;
        }
      }
      else if (aSignCyl * (theUJoints[k + 1] - theUJoints[k]) <= 1.e-3)
      {
        return false;
      }
    }
    return true;
  };

  std::vector<double> aUJointsFirst, aUJointsLast;
  bool                aShallowBreakFirst = false, aShallowBreakLast = false;
  if (!computeEndChainJoints(thePlan.EndChainFirst,
                             aFirstNeedsCustom,
                             aUJointsFirst,
                             aShallowBreakFirst)
      || !computeEndChainJoints(thePlan.EndChainLast,
                                aLastNeedsCustom,
                                aUJointsLast,
                                aShallowBreakLast))
  {
    thePlan.IsRadiusTooLarge = true;
    return true;
  }

  // Constraint 4 (V2-2/V2-3 upgraded: exact per-kink F_front & per-joint + 17-sample cylinder non-collision)
  {
    auto evalChainUAtD = [&](const ChFi3d_EndBoundaryChain& theCh,
                             const bool                     theActive,
                             const bool                     theIsFirst,
                             const double                   theFallbackU,
                             const double                   theD) -> double {
      if (!theActive || !theCh.IsValid || theCh.Segments.IsEmpty())
      {
        return theFallbackU;
      }
      bool   aMatched = false;
      double aBestU   = theFallbackU;
      for (int k = 1; k <= theCh.Segments.Length(); ++k)
      {
        const ChFi3d_EndBoundarySeg& aS = theCh.Segments.Value(k);
        if (theD >= aS.D0 - aSpanTol && theD <= aS.D1 + aSpanTol)
        {
          double aUVal = aS.U1;
          if (aS.IsHorizontalStep || std::abs(aS.D1 - aS.D0) <= aSpanTol)
          {
            aUVal = theIsFirst ? std::max(aS.U0, aS.U1) : std::min(aS.U0, aS.U1);
          }
          else if (aS.IsLine)
          {
            const double aFrac = std::max(0.0, std::min(1.0, (theD - aS.D0) / (aS.D1 - aS.D0)));
            aUVal              = aS.U0 + aFrac * (aS.U1 - aS.U0);
          }
          else
          {
            gp_Pnt aPtDummy;
            evalCurveUAtD(aS.Edge, aPv, aAxis, aVtSupDir, theD, aUVal, aPtDummy);
          }
          if (!aMatched)
          {
            aBestU   = aUVal;
            aMatched = true;
          }
          else
          {
            aBestU = theIsFirst ? std::max(aBestU, aUVal) : std::min(aBestU, aUVal);
          }
        }
      }
      if (aMatched)
      {
        return aBestU;
      }
      return (theD <= theCh.Segments.First().D0) ? theCh.Segments.First().U0
                                                 : theCh.Segments.Last().U1;
    };

    if (aFirstNeedsCustom || aLastNeedsCustom)
    {
      std::vector<double> aCheckDs = {0.0, aDContact};
      if (aFirstNeedsCustom && thePlan.EndChainFirst.IsValid)
      {
        for (int k = 1; k <= thePlan.EndChainFirst.Segments.Length(); ++k)
        {
          aCheckDs.push_back(thePlan.EndChainFirst.Segments.Value(k).D0);
          aCheckDs.push_back(thePlan.EndChainFirst.Segments.Value(k).D1);
        }
      }
      if (aLastNeedsCustom && thePlan.EndChainLast.IsValid)
      {
        for (int k = 1; k <= thePlan.EndChainLast.Segments.Length(); ++k)
        {
          aCheckDs.push_back(thePlan.EndChainLast.Segments.Value(k).D0);
          aCheckDs.push_back(thePlan.EndChainLast.Segments.Value(k).D1);
        }
      }
      if ((aFirstNeedsCustom && thePlan.EndChainFirst.HasCurvedSeg)
          || (aLastNeedsCustom && thePlan.EndChainLast.HasCurvedSeg))
      {
        // V2-5: Add 9 interior height samples to catch curved mid-height bulges touching each other.
        for (int m = 1; m <= 9; ++m)
        {
          aCheckDs.push_back(aDContact * (static_cast<double>(m) / 10.0));
        }
      }
      for (const double aDVal : aCheckDs)
      {
        const double aUL = evalChainUAtD(thePlan.EndChainFirst, aFirstNeedsCustom, true, 0.0, aDVal);
        const double aUR =
          evalChainUAtD(thePlan.EndChainLast, aLastNeedsCustom, false, aSpineLen, aDVal);
        if (aUL >= aUR - aSpanTol)
        {
          thePlan.IsRadiusTooLarge = true;
          return true;
        }
      }
    }

    auto evalChainVAtU = [&](const ChFi3d_EndBoundaryChain& theCh,
                             const std::vector<double>&     theJoints,
                             const bool                     theActive,
                             const bool                     theIsFirst,
                             const double                   theFallbackV,
                             const double                   theUCyl,
                             double&                        theOutV) -> bool {
      if (!theActive || !theCh.IsValid || theCh.Segments.IsEmpty())
      {
        theOutV = theFallbackV;
        return true;
      }
      auto evalSegV = [&](const int theIdx, double& theV) -> bool {
        const ChFi3d_EndBoundarySeg& aSeg = theCh.Segments.Value(theIdx);
        if (aSeg.IsPlanarAdj)
        {
          const gp_Pln aPlk   = BRepAdaptor_Surface(aSeg.AdjFace, false).Plane();
          const gp_Dir aNk    = aPlk.Axis().Direction();
          const double aDenom = gp_Vec(aAxis).Dot(gp_Vec(aNk));
          if (std::abs(aDenom) <= THE_GRAZING_SIN_THRESHOLD)
          {
            return false;
          }
          const double aCk = gp_Vec(aCenter, aPlk.Location()).Dot(gp_Vec(aNk));
          const double aNum =
            aCk
            - theRadius
                * (std::cos(theUCyl) * gp_Vec(aCylX).Dot(gp_Vec(aNk))
                   + std::sin(theUCyl) * gp_Vec(aCylY).Dot(gp_Vec(aNk)));
          theV = aNum / aDenom;
          return true;
        }
        // V2-5: Intersect constant-u_cyl cylinder generator line with curved AdjFace.
        const gp_Pnt aGenOrg = aCenter.Translated(theRadius * std::cos(theUCyl) * gp_Vec(aCylX)
                                                  + theRadius * std::sin(theUCyl) * gp_Vec(aCylY));
        const double aDSupPt = gp_Vec(aPv, aGenOrg).Dot(gp_Vec(aVtSupDir));
        double       aHintV  = theFallbackV;
        gp_Pnt       aDummyP;
        if (aDSupPt >= aSeg.D0 - aSpanTol && aDSupPt <= aSeg.D1 + aSpanTol)
        {
          evalCurveUAtD(aSeg.Edge, aPv, aAxis, aVtSupDir, aDSupPt, aHintV, aDummyP);
        }
        else
        {
          aHintV = 0.5 * (aSeg.U0 + aSeg.U1);
        }
        gp_Pnt aHitP;
        double aUs = 0.0, aVs = 0.0;
        gp_Dir aHitN;
        if (!intersectLineWithFaceSurface(gp_Lin(aGenOrg, aAxis),
                                          aSeg.AdjFace,
                                          aGenOrg.Translated(aHintV * gp_Vec(aAxis)),
                                          aHintV,
                                          std::max(aSpineLen, theRadius),
                                          aHitP,
                                          theV,
                                          aUs,
                                          aVs,
                                          aHitN))
        {
          return false;
        }
        return true;
      };

      bool   aMatched = false;
      double aBestV   = theFallbackV;
      if (static_cast<int>(theJoints.size()) == theCh.Segments.Length() + 1)
      {
        for (int k = 1; k <= theCh.Segments.Length(); ++k)
        {
          if (theCh.Segments.Value(k).IsHorizontalStep)
          {
            continue; // Skip constant-u horizontal step (aAxis . aNk == 0)
          }
          const double aU0 = std::min(theJoints[k - 1], theJoints[k]);
          const double aU1 = std::max(theJoints[k - 1], theJoints[k]);
          if (theUCyl >= aU0 - 1.e-6 && theUCyl <= aU1 + 1.e-6)
          {
            double aVk = 0.0;
            if (!evalSegV(k, aVk))
            {
              return false;
            }
            if (!aMatched)
            {
              aBestV   = aVk;
              aMatched = true;
            }
            else
            {
              aBestV = theIsFirst ? std::max(aBestV, aVk) : std::min(aBestV, aVk);
            }
          }
        }
      }
      else
      {
        const gp_Pnt aPt0    = aCenter.Translated(theRadius * std::cos(theUCyl) * gp_Vec(aCylX)
                                                  + theRadius * std::sin(theUCyl) * gp_Vec(aCylY));
        const double aDSupPt = gp_Vec(aPv, aPt0).Dot(gp_Vec(aVtSupDir));
        int          aUseIdx = 1;
        for (int k = 1; k <= theCh.Segments.Length(); ++k)
        {
          const ChFi3d_EndBoundarySeg& aS = theCh.Segments.Value(k);
          if (aS.IsHorizontalStep)
          {
            continue;
          }
          if (aDSupPt >= aS.D0 - aSpanTol && aDSupPt <= aS.D1 + aSpanTol)
          {
            aUseIdx = k;
            break;
          }
          if (aDSupPt > aS.D1)
          {
            aUseIdx = k;
          }
        }
        if (!evalSegV(aUseIdx, aBestV))
        {
          return false;
        }
        aMatched = true;
      }
      if (!aMatched)
      {
        return false;
      }
      theOutV = aBestV;
      return true;
    };

    if (aFirstNeedsCustom || aLastNeedsCustom)
    {
      std::vector<double> aCheckUs;
      constexpr int       aNbMidCheck = 17;
      for (int m = 0; m < aNbMidCheck; ++m)
      {
        aCheckUs.push_back(aCylAng * (static_cast<double>(m) / (aNbMidCheck - 1)));
      }
      for (const double aUj : aUJointsFirst)
      {
        aCheckUs.push_back(aUj);
      }
      for (const double aUj : aUJointsLast)
      {
        aCheckUs.push_back(aUj);
      }
      for (const double aUm : aCheckUs)
      {
        double aVL = 0.0, aVR = aSpineLen;
        if (!evalChainVAtU(thePlan.EndChainFirst,
                           aUJointsFirst,
                           aFirstNeedsCustom,
                           true,
                           0.0,
                           aUm,
                           aVL)
            || !evalChainVAtU(thePlan.EndChainLast,
                              aUJointsLast,
                              aLastNeedsCustom,
                              false,
                              aSpineLen,
                              aUm,
                              aVR)
            || aVL >= aVR - aSpanTol)
        {
          thePlan.IsRadiusTooLarge = true;
          return true;
        }
      }
    }
  }

  // Stage 2 (Constraints 6-9): Evaluate finite-domain boundedness & side-wall hole safety
  // for any concave protruding slanted end-wall chain.

  auto evaluateConcaveWallBounds = [&](ChFi3d_EndBoundaryChain& theCh,
                                       bool&                    theSideWallHoleConflict) {
    theCh.FitsInWallBounds  = true;
    theSideWallHoleConflict = false;
    if (!theCh.IsValid || !theCh.HasConcaveSeg || theCh.Segments.IsEmpty())
    {
      return;
    }

    const int aN = theCh.Segments.Length();

    // Constraint 9b: Check if any concave side-wall face F_k contains an inner wire (hole/boss)
    // intruding into the fillet wedge cross-section (forbids BOTH Tier 1 and Tier 2).
    for (int k = 1; k <= aN; ++k)
    {
      const TopoDS_Face& aFk = theCh.Segments.Value(k).AdjFace;
      int                aNW = 0;
      for (TopExp_Explorer aExW(aFk, TopAbs_WIRE); aExW.More(); aExW.Next())
      {
        ++aNW;
      }
      if (aNW > 1)
      {
        const TopoDS_Wire aOuterW = BRepTools::OuterWire(aFk);
        for (TopExp_Explorer aExW(aFk, TopAbs_WIRE); aExW.More(); aExW.Next())
        {
          const TopoDS_Wire& aW = TopoDS::Wire(aExW.Current());
          if (aW.IsSame(aOuterW))
          {
            continue;
          }
          for (TopExp_Explorer aExE(aW, TopAbs_EDGE); aExE.More(); aExE.Next())
          {
            const TopoDS_Edge& aEw = TopoDS::Edge(aExE.Current());
            if (BRep_Tool::Degenerated(aEw))
            {
              continue;
            }
            BRepAdaptor_Curve aBCw(aEw);
            const double      aEfw = aBCw.FirstParameter();
            const double      aElw = aBCw.LastParameter();
            if (aElw - aEfw <= Precision::PConfusion())
            {
              continue;
            }
            for (int s = 0; s <= 8; ++s)
            {
              const gp_Pnt aPw    = aBCw.Value(aEfw + (aElw - aEfw) * (static_cast<double>(s) / 8.0));
              const double aDSupW = gp_Vec(aPv, aPw).Dot(gp_Vec(aVtSupDir));
              const double aDOppW = gp_Vec(aPv, aPw).Dot(gp_Vec(aVtOppDir));
              if (aDSupW >= -aSpanTol && aDSupW <= aDContact + aSpanTol && aDOppW >= -aSpanTol
                  && aDOppW <= aMaxOppDist + aSpanTol)
              {
                const double aRDist = gp_Lin(aCenter, aAxis).Distance(aPw);
                if (aRDist >= theRadius - aSpanTol)
                {
                  theSideWallHoleConflict = true;
                  theCh.FitsInWallBounds  = false;
                  return;
                }
              }
            }
          }
        }
      }
    }

    // Constraint 6: Tier 1 & Tier 2 require uniform convexity across all segments in the end chain.
    if (theCh.HasMixedConvexity)
    {
      theSideWallHoleConflict = true;
      theCh.FitsInWallBounds  = false;
      return;
    }

    // Constraint 7: P[0] = aOppLin intersect F_0 must lie strictly on bounded ArcOppBase.
    const ChFi3d_EndBoundarySeg& aSeg0 = theCh.Segments.Value(1);
    const TopoDS_Face&           aF0   = aSeg0.AdjFace;
    const TopoDS_Vertex&         aV0   = aSeg0.StartVtx;
    gp_Pnt                       aPBaseEnd;
    double                       aBasePar = 0.0, aBaseU = 0.0, aBaseV = 0.0;
    gp_Dir                       aBaseN;
    if (!intersectLineWithFaceSurface(gp_Lin(aPOppRef, aAxis),
                                      aF0,
                                      aPOppRef.Translated(theCh.OppUAtEnd * gp_Vec(aAxis)),
                                      theCh.OppUAtEnd,
                                      std::max(aSpineLen, theRadius),
                                      aPBaseEnd,
                                      aBasePar,
                                      aBaseU,
                                      aBaseV,
                                      aBaseN))
    {
      theCh.FitsInWallBounds = false;
      return;
    }

    TopoDS_Edge aArcOppBase;
    for (TopExp_Explorer aExE(thePlan.OppFace, TopAbs_EDGE); aExE.More(); aExE.Next())
    {
      const TopoDS_Edge& aEc = TopoDS::Edge(aExE.Current());
      if (BRep_Tool::Degenerated(aEc) || aEc.IsSame(aSeg0.Edge) || !theEFMap.Contains(aEc))
      {
        continue;
      }
      TopoDS_Vertex aVa, aVb;
      TopExp::Vertices(aEc, aVa, aVb);
      if (!aV0.IsSame(aVa) && !aV0.IsSame(aVb))
      {
        continue;
      }
      for (NCollection_List<TopoDS_Shape>::Iterator aItF(theEFMap(aEc)); aItF.More(); aItF.Next())
      {
        if (aItF.Value().IsSame(aF0))
        {
          aArcOppBase = aEc;
          break;
        }
      }
      if (!aArcOppBase.IsNull())
      {
        break;
      }
    }
    if (aArcOppBase.IsNull())
    {
      theCh.FitsInWallBounds = false;
      return;
    }
    {
      BRepAdaptor_Curve aBcArc(aArcOppBase);
      Extrema_ExtPC     aExt(aPBaseEnd, aBcArc);
      double            aMinDist = RealLast();
      if (aExt.IsDone())
      {
        for (int e = 1; e <= aExt.NbExt(); ++e)
        {
          aMinDist = std::min(aMinDist, std::sqrt(aExt.SquareDistance(e)));
        }
      }
      // Also check endpoint distances
      TopoDS_Vertex aVa, aVb;
      TopExp::Vertices(aArcOppBase, aVa, aVb);
      if (!aVa.IsNull())
      {
        aMinDist = std::min(aMinDist, aPBaseEnd.Distance(BRep_Tool::Pnt(aVa)));
      }
      if (!aVb.IsNull())
      {
        aMinDist = std::min(aMinDist, aPBaseEnd.Distance(BRep_Tool::Pnt(aVb)));
      }
      if (aMinDist > aSpanTol)
      {
        theCh.FitsInWallBounds = false;
        return;
      }
    }

    // Constraint 8: For multi-face concave chains, each internal crease must intersect
    // the fillet cylinder strictly inside (0, L_edge) along the forward (+N_front) direction.
    std::vector<double> aUJoints(aN + 1, 0.0);
    aUJoints[0]  = aUOppBase;
    aUJoints[aN] = aUCliffBase;
    for (int k = 1; k < aN; ++k)
    {
      const ChFi3d_EndBoundarySeg& aSegLow  = theCh.Segments.Value(k);
      const ChFi3d_EndBoundarySeg& aSegHigh = theCh.Segments.Value(k + 1);
      if (aSegHigh.SameFaceWithPrev)
      {
        continue;
      }
      const TopoDS_Vertex& aVk = aSegLow.EndVtx;
      TopoDS_Edge          aESplit;
      for (TopExp_Explorer aExE(aSegLow.AdjFace, TopAbs_EDGE); aExE.More(); aExE.Next())
      {
        const TopoDS_Edge& aEc = TopoDS::Edge(aExE.Current());
        if (BRep_Tool::Degenerated(aEc) || aEc.IsSame(aSegLow.Edge) || aEc.IsSame(aSegHigh.Edge)
            || !theEFMap.Contains(aEc))
        {
          continue;
        }
        TopoDS_Vertex aVa, aVb;
        TopExp::Vertices(aEc, aVa, aVb);
        if (!aVk.IsSame(aVa) && !aVk.IsSame(aVb))
        {
          continue;
        }
        for (NCollection_List<TopoDS_Shape>::Iterator aItF(theEFMap(aEc)); aItF.More(); aItF.Next())
        {
          if (aItF.Value().IsSame(aSegHigh.AdjFace))
          {
            aESplit = aEc;
            break;
          }
        }
        if (!aESplit.IsNull())
        {
          break;
        }
      }
      if (aESplit.IsNull())
      {
        theCh.FitsInWallBounds = false;
        return;
      }
      double aBestU = 0.0;
      bool   aPastE = false;
      if (!intersectCreaseEdgeWithCyl(aESplit,
                                      aVk,
                                      aNFrontOut,
                                      true,
                                      aFilCyl,
                                      aCylAx3,
                                      theRadius,
                                      aCylAng,
                                      aSpanTol,
                                      aBestU,
                                      aPastE))
      {
        theCh.FitsInWallBounds = false;
        return;
      }
      aUJoints[k] = aBestU;
    }

    // Verify strict u_cyl monotonicity on concave multi-face chains as well.
    for (int k = 0; k < aN; ++k)
    {
      if (aSignCyl * (aUJoints[k + 1] - aUJoints[k]) <= 1.e-3)
      {
        theSideWallHoleConflict = true;
        theCh.FitsInWallBounds  = false;
        return;
      }
    }

    // Constraint 9a: 17-point end-cap curve classification strictly inside each F_k (planar & curved).
    const double aClassTol = std::max(theTol3d, 1.e-5);
    for (int k = 0; k < aN; ++k)
    {
      const ChFi3d_EndBoundarySeg& aSegK = theCh.Segments.Value(k + 1);
      TopoDS_Face                  aFkFwd = aSegK.AdjFace;
      aFkFwd.Orientation(TopAbs_FORWARD);
      BRepTopAdaptor_FClass2d aFkClass(aFkFwd, aClassTol);
      const double            aU0k   = aUJoints[k];
      const double            aU1k   = aUJoints[k + 1];
      constexpr int           aNSamp = 17;
      if (aSegK.IsPlanarAdj)
      {
        const gp_Pln aPlk   = BRepAdaptor_Surface(aFkFwd, false).Plane();
        const gp_Dir aNk    = aPlk.Axis().Direction();
        const double aDenom = gp_Vec(aAxis).Dot(gp_Vec(aNk));
        const double aCk    = gp_Vec(aCenter, aPlk.Location()).Dot(gp_Vec(aNk));
        for (int s = 1; s < aNSamp - 1; ++s)
        {
          const double aUk = aU0k + (aU1k - aU0k) * (static_cast<double>(s) / (aNSamp - 1));
          const double aVk =
            (aCk
             - theRadius
                 * (std::cos(aUk) * gp_Vec(aCylX).Dot(gp_Vec(aNk))
                    + std::sin(aUk) * gp_Vec(aCylY).Dot(gp_Vec(aNk))))
            / aDenom;
          const gp_Pnt aPk = aCenter.Translated(theRadius * std::cos(aUk) * gp_Vec(aCylX)
                                                + theRadius * std::sin(aUk) * gp_Vec(aCylY)
                                                + aVk * gp_Vec(aAxis));
          double       aUf = 0.0, aVf = 0.0;
          ElSLib::PlaneParameters(aPlk.Position(), aPk, aUf, aVf);
          if (aFkClass.Perform(gp_Pnt2d(aUf, aVf)) != TopAbs_IN)
          {
            theCh.FitsInWallBounds = false;
            return;
          }
        }
      }
      else
      {
        for (int s = 1; s < aNSamp - 1; ++s)
        {
          const double aUk = aU0k + (aU1k - aU0k) * (static_cast<double>(s) / (aNSamp - 1));
          const gp_Pnt aGenOrg =
            aCenter.Translated(theRadius * std::cos(aUk) * gp_Vec(aCylX)
                               + theRadius * std::sin(aUk) * gp_Vec(aCylY));
          const double aDSupPt = gp_Vec(aPv, aGenOrg).Dot(gp_Vec(aVtSupDir));
          double       aHintV  = 0.5 * (aSegK.U0 + aSegK.U1);
          gp_Pnt       aDummyP;
          if (aDSupPt >= aSegK.D0 - aSpanTol && aDSupPt <= aSegK.D1 + aSpanTol)
          {
            evalCurveUAtD(aSegK.Edge, aPv, aAxis, aVtSupDir, aDSupPt, aHintV, aDummyP);
          }
          gp_Pnt aPk;
          double aVk = 0.0, aUf = 0.0, aVf = 0.0;
          gp_Dir aNk;
          if (!intersectLineWithFaceSurface(gp_Lin(aGenOrg, aAxis),
                                            aFkFwd,
                                            aGenOrg.Translated(aHintV * gp_Vec(aAxis)),
                                            aHintV,
                                            std::max(aSpineLen, theRadius),
                                            aPk,
                                            aVk,
                                            aUf,
                                            aVf,
                                            aNk)
              || aFkClass.Perform(gp_Pnt2d(aUf, aVf)) != TopAbs_IN)
          {
            theCh.FitsInWallBounds = false;
            return;
          }
        }
      }
    }
  };

  bool aSideHoleFirst = false;
  bool aSideHoleLast  = false;
  evaluateConcaveWallBounds(thePlan.EndChainFirst, aSideHoleFirst);
  evaluateConcaveWallBounds(thePlan.EndChainLast, aSideHoleLast);
  if (aSideHoleFirst || aSideHoleLast)
  {
    thePlan.IsRadiusTooLarge = true;
    return true;
  }

  const bool aFirstShallow =
    thePlan.EndChainFirst.IsValid && thePlan.EndChainFirst.HasConcaveSeg
    && !thePlan.EndChainFirst.FitsInWallBounds;
  const bool aLastShallow =
    thePlan.EndChainLast.IsValid && thePlan.EndChainLast.HasConcaveSeg
    && !thePlan.EndChainLast.FitsInWallBounds;
  if (aFirstShallow || aLastShallow)
  {
    // Constraint 10: forbid outward-flaring shallow concave wings (would jut out or corrupt).
    if ((aFirstShallow && thePlan.EndChainFirst.IsOutwardFlare)
        || (aLastShallow && thePlan.EndChainLast.IsOutwardFlare))
    {
      thePlan.IsRadiusTooLarge = true;
      return true;
    }
    thePlan.NeedsShallowWedge = true;
  }

  std::vector<ChFi3d_CliffSpan> aRawSpans;
  for (int i = 1; i <= thePlan.Candidates.Length(); ++i)
  {
    const ChFi3d_CliffCandidate& aC = thePlan.Candidates.Value(i);
    if (aC.SupportSide != thePlan.CliffSide || aC.Kind != ChFi3d_EdgeCliff)
    {
      continue;
    }
    if (aAbsorbedStepEdges.Contains(aC.Edge))
    {
      continue;
    }
    if (aC.DistMin > aDContact + aSpanTol || aC.DistMin <= aSpanTol)
    {
      continue;
    }
    const double aRawV0 = aC.RawUFirst - aFirstPar;
    const double aRawV1 = aC.RawULast - aFirstPar;
    // V3-2 Guardrail G1: Forbid a slanted/curved custom end wall from slicing strictly inside
    // an unabsorbed overhang low-step span (would collide with the vertical riser/shelf).
    if (aC.DistMin < aDContact - aSpanTol
        && ((aFirstNeedsCustom && thePlan.CliffUFirst > aRawV0 + aSpanTol)
            || (aLastNeedsCustom && thePlan.CliffULast < aRawV1 - aSpanTol)))
    {
      thePlan.IsRadiusTooLarge = true;
      return true;
    }
    const double aV0 = std::max(thePlan.CliffUFirst, aRawV0);
    const double aV1 = std::min(thePlan.CliffULast, aRawV1);
    if (aV1 - aV0 <= aSpanTol)
    {
      continue;
    }

    if (aC.DistMin < aDContact - aSpanTol)
    {
      // Overhanging narrow wall: must be planar and parallel to spine (vertical or drafted).
      if (aC.OuterFace.IsNull())
      {
        thePlan.IsRadiusTooLarge = true;
        return true;
      }
      BRepAdaptor_Surface aWallSurf(aC.OuterFace, false);
      if (aWallSurf.GetType() != GeomAbs_Plane)
      {
        thePlan.IsRadiusTooLarge = true;
        return true;
      }
      const gp_Pln aPlWall = aWallSurf.Plane();
      const gp_Dir aNWall  = aPlWall.Axis().Direction();
      if (std::abs(aNWall.Dot(aAxis)) > 1.e-4)
      {
        thePlan.IsRadiusTooLarge = true;
        return true;
      }

      // Solve A cos(u) + B sin(u) = C on cylinder cross-section.
      const double aA = theRadius * aNWall.Dot(aCylX);
      const double aB = theRadius * aNWall.Dot(aCylY);
      const double aCval = gp_Vec(aCenter, aPlWall.Location()).Dot(gp_Vec(aNWall));
      const double aM = std::hypot(aA, aB);
      if (aM <= Precision::Confusion() || std::abs(aCval) > aM + aSpanTol)
      {
        thePlan.IsRadiusTooLarge = true;
        return true;
      }
      const double aRatio = std::max(-1.0, std::min(1.0, aCval / aM));
      const double aPhi   = std::atan2(aB, aA);
      const double aDelta = std::acos(aRatio);
      const double aRoots[2] = {aPhi + aDelta, aPhi - aDelta};

      bool   aFoundRoot = false;
      double aBestU     = 0.0;
      double aBestDistU = RealLast();
      gp_Pnt aBestPt;

      for (double aR : aRoots)
      {
        while (aR < 0.0)
        {
          aR += 2.0 * M_PI;
        }
        while (aR >= 2.0 * M_PI)
        {
          aR -= 2.0 * M_PI;
        }
        if (aR <= Precision::Angular() || aR >= aCylAng - Precision::Angular())
        {
          continue;
        }
        const gp_Pnt aPt = aCenter.Translated(theRadius * std::cos(aR) * gp_Vec(aCylX)
                                              + theRadius * std::sin(aR) * gp_Vec(aCylY));
        double       aUs, aVs;
        ElSLib::PlaneParameters(aPlSup.Position(), aPt, aUs, aVs);
        const gp_Pnt aPtOnSup = ElSLib::PlaneValue(aUs, aVs, aPlSup.Position());
        const double aHeight  = gp_Vec(aPtOnSup, aPt).Dot(gp_Vec(aDSup));
        if (aHeight <= aSpanTol)
        {
          continue;
        }
        const double aDistFromCliff = std::abs(aR - aUCliffBase);
        if (aDistFromCliff < aBestDistU)
        {
          aFoundRoot = true;
          aBestDistU = aDistFromCliff;
          aBestU     = aR;
          aBestPt    = aPt;
        }
      }

      if (!aFoundRoot)
      {
        thePlan.IsRadiusTooLarge = true;
        return true;
      }

      ChFi3d_CliffSpan aSp;
      aSp.Kind           = ChFi3d_SpanNotchOverhang;
      aSp.V0             = aV0;
      aSp.V1             = aV1;
      aSp.LocalDist      = aC.DistMin;
      aSp.UWall          = aBestU;
      aSp.WallLineOrigin = aBestPt;
      aSp.WallEdge       = aC.Edge;
      aSp.WallFace       = aC.OuterFace;
      aRawSpans.push_back(aSp);
    }
    else
    {
      ChFi3d_CliffSpan aSp;
      aSp.Kind           = ChFi3d_SpanCliffExact;
      aSp.V0             = aV0;
      aSp.V1             = aV1;
      aSp.LocalDist      = aC.DistMin;
      aSp.UWall          = aUCliffBase;
      aSp.WallLineOrigin = thePlan.CliffRefPoint;
      aSp.WallEdge       = aC.Edge;
      aSp.WallFace       = aC.OuterFace;
      aRawSpans.push_back(aSp);
    }
  }

  std::sort(aRawSpans.begin(),
            aRawSpans.end(),
            [](const ChFi3d_CliffSpan& a, const ChFi3d_CliffSpan& b) { return a.V0 < b.V0; });

  // Build complete ordered partition of active cliff rail [CliffUFirst, CliffULast],
  // filling verified interior gaps with SpanFloorInterior.
  TopoDS_Face aFSupFwd = aFaces[thePlan.CliffSide - 1];
  aFSupFwd.Orientation(TopAbs_FORWARD);
  const gp_Dir&           aVtSup = aTrans[thePlan.CliffSide - 1];
  BRepTopAdaptor_FClass2d aSupClass(aFSupFwd, std::max(theTol3d, 1.e-5));
  auto isInteriorFloorGap = [&](const double theV0, const double theV1) -> bool {
    const double aVMid = 0.5 * (theV0 + theV1);
    const gp_Pnt aPMid = aPv.Translated(aVMid * gp_Vec(aAxis) + aDContact * gp_Vec(aVtSup));
    double       aUs = 0.0, aVs = 0.0;
    ElSLib::PlaneParameters(aPlSup.Position(), aPMid, aUs, aVs);
    return aSupClass.Perform(gp_Pnt2d(aUs, aVs)) != TopAbs_OUT;
  };

  double aCurV = thePlan.CliffUFirst;
  for (const ChFi3d_CliffSpan& aSp : aRawSpans)
  {
    if (aSp.V0 > aCurV + aSpanTol)
    {
      if (!isInteriorFloorGap(aCurV, aSp.V0))
      {
        thePlan.IsRadiusTooLarge = true;
        return true;
      }
      ChFi3d_CliffSpan aGap;
      aGap.Kind           = ChFi3d_SpanFloorInterior;
      aGap.V0             = aCurV;
      aGap.V1             = aSp.V0;
      aGap.LocalDist      = aDContact;
      aGap.UWall          = aUCliffBase;
      aGap.WallLineOrigin = thePlan.CliffRefPoint;
      thePlan.Spans.Append(aGap);
    }
    thePlan.Spans.Append(aSp);
    aCurV = std::max(aCurV, aSp.V1);
  }
  if (thePlan.CliffULast > aCurV + aSpanTol)
  {
    if (!isInteriorFloorGap(aCurV, thePlan.CliffULast))
    {
      thePlan.IsRadiusTooLarge = true;
      return true;
    }
    ChFi3d_CliffSpan aGap;
    aGap.Kind           = ChFi3d_SpanFloorInterior;
    aGap.V0             = aCurV;
    aGap.V1             = thePlan.CliffULast;
    aGap.LocalDist      = aDContact;
    aGap.UWall          = aUCliffBase;
    aGap.WallLineOrigin = thePlan.CliffRefPoint;
    thePlan.Spans.Append(aGap);
  }

  // v1 gate: reject total-consumption support face containing inner wire(s) (holes).
  if (thePlan.HasSlantedEnd)
  {
    bool aAnyFloorSurvives = false;
    for (int k = 1; k <= thePlan.Spans.Length(); ++k)
    {
      if (thePlan.Spans.Value(k).Kind == ChFi3d_SpanFloorInterior)
      {
        aAnyFloorSurvives = true;
        break;
      }
    }
    if (!aAnyFloorSurvives)
    {
      int aNbWires = 0;
      for (TopExp_Explorer aExW(aFSupFwd, TopAbs_WIRE); aExW.More(); aExW.Next())
      {
        ++aNbWires;
      }
      if (aNbWires > 1)
      {
        thePlan.IsRadiusTooLarge = true;
        return true;
      }
    }
  }

  thePlan.HasOverhang = false;
  for (int k = 1; k <= thePlan.Spans.Length(); ++k)
  {
    if (thePlan.Spans.Value(k).Kind == ChFi3d_SpanNotchOverhang)
    {
      thePlan.HasOverhang = true;
      break;
    }
  }
  // Constraint 11: Shallow concave wing + overhang/stepped notch on same spine is forbidden.
  if (thePlan.NeedsShallowWedge && (thePlan.HasOverhang || thePlan.Spans.Length() != 1))
  {
    thePlan.IsRadiusTooLarge = true;
    return true;
  }

  // V3-2 Guardrail G2/G3: An overhang extremity span (PerformOverhangEndCorner Flavor 1/2)
  // must not simultaneously carry a V3-1 base side-wall extension chain, nor a concave/curved/multi-seg
  // end wall on the overhang extremity itself.
  if (thePlan.HasOverhang && !thePlan.Spans.IsEmpty())
  {
    if (thePlan.Spans.First().Kind == ChFi3d_SpanNotchOverhang)
    {
      if (thePlan.HasOppSideChainFirst
          || (thePlan.EndChainFirst.IsValid
              && (thePlan.EndChainFirst.HasConcaveSeg || thePlan.EndChainFirst.HasCurvedSeg
                  || thePlan.EndChainFirst.Segments.Length() != 1)))
      {
        thePlan.IsRadiusTooLarge = true;
        return true;
      }
    }
    if (thePlan.Spans.Last().Kind == ChFi3d_SpanNotchOverhang)
    {
      if (thePlan.HasOppSideChainLast
          || (thePlan.EndChainLast.IsValid
              && (thePlan.EndChainLast.HasConcaveSeg || thePlan.EndChainLast.HasCurvedSeg
                  || thePlan.EndChainLast.Segments.Length() != 1)))
      {
        thePlan.IsRadiusTooLarge = true;
        return true;
      }
    }
  }

  // Discover transverse step risers between adjacent spans when any span overhangs.
  if (thePlan.HasOverhang)
  {
    const TopoDS_Face& aFSup = aFaces[thePlan.CliffSide - 1];
    for (int k = 1; k < thePlan.Spans.Length(); ++k)
    {
      const ChFi3d_CliffSpan& aLeft  = thePlan.Spans.Value(k);
      const ChFi3d_CliffSpan& aRight = thePlan.Spans.Value(k + 1);

      ChFi3d_RiserTransition aRiser;
      aRiser.SpanIdxLeft  = k;
      aRiser.SpanIdxRight = k + 1;
      aRiser.VStep        = aLeft.V1;

      if (aLeft.Kind != ChFi3d_SpanNotchOverhang && aRight.Kind != ChFi3d_SpanNotchOverhang)
      {
        aRiser.IsActive = false;
        thePlan.Risers.Append(aRiser);
        continue;
      }

      aRiser.IsActive = true;
      const double aVtxTol = std::max(20.0 * theTol3d, 1.e-2);
      if (aLeft.Kind == ChFi3d_SpanNotchOverhang)
      {
        aRiser.CornerVtxLeft = findVertexAtV(aLeft.WallEdge, aPv, aAxis, aRiser.VStep, aVtxTol);
      }
      if (aRight.Kind == ChFi3d_SpanNotchOverhang)
      {
        aRiser.CornerVtxRight = findVertexAtV(aRight.WallEdge, aPv, aAxis, aRiser.VStep, aVtxTol);
      }

      const TopoDS_Vertex aAnchorV =
        !aRiser.CornerVtxLeft.IsNull() ? aRiser.CornerVtxLeft : aRiser.CornerVtxRight;
      if (aAnchorV.IsNull())
      {
        thePlan.IsRadiusTooLarge = true;
        return true;
      }

      // Locate transverse step edge on aFSup incident to aAnchorV.
      for (TopExp_Explorer aEx(aFSup, TopAbs_EDGE); aEx.More(); aEx.Next())
      {
        const TopoDS_Edge& aE = TopoDS::Edge(aEx.Current());
        if (BRep_Tool::Degenerated(aE)
            || (!aLeft.WallEdge.IsNull() && aE.IsSame(aLeft.WallEdge))
            || (!aRight.WallEdge.IsNull() && aE.IsSame(aRight.WallEdge)))
        {
          continue;
        }
        TopoDS_Vertex aVa, aVb;
        TopExp::Vertices(aE, aVa, aVb);
        if (!aAnchorV.IsSame(aVa) && !aAnchorV.IsSame(aVb))
        {
          continue;
        }
        // Check transverse to spine
        BRepAdaptor_Curve aBC(aE);
        gp_Pnt            aPm;
        gp_Vec            aTm;
        aBC.D1(0.5 * (aBC.FirstParameter() + aBC.LastParameter()), aPm, aTm);
        if (aTm.SquareMagnitude() > Precision::SquareConfusion()
            && std::abs(gp_Dir(aTm).Dot(aAxis)) <= THE_STEP_SIN_THRESHOLD)
        {
          aRiser.StepEdge = aE;
          break;
        }
      }

      if (aRiser.StepEdge.IsNull() || !theEFMap.Contains(aRiser.StepEdge))
      {
        thePlan.IsRadiusTooLarge = true;
        return true;
      }
      for (NCollection_List<TopoDS_Shape>::Iterator aItF(theEFMap(aRiser.StepEdge)); aItF.More();
           aItF.Next())
      {
        const TopoDS_Face& aCandF = TopoDS::Face(aItF.Value());
        if (!aCandF.IsSame(aFSup))
        {
          aRiser.RiserFace = aCandF;
          break;
        }
      }
      if (aRiser.RiserFace.IsNull()
          || BRepAdaptor_Surface(aRiser.RiserFace, false).GetType() != GeomAbs_Plane)
      {
        thePlan.IsRadiusTooLarge = true;
        return true;
      }

      thePlan.Risers.Append(aRiser);
    }
  }

  return true;
}
