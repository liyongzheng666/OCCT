// Created on: 1993-12-16
// Created by: Isabelle GRIGNON
// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2014 OPEN CASCADE SAS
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

//  modified by ofv - Thu Feb 26 11:18:16 2004 OCC5246
//  Modified by skv - Fri Oct 24 14:24:47 2003 OCC4077
//  Modified by skv - Mon Jun 16 15:50:44 2003 OCC615

#include <ChFi3d_Builder_0.hxx>

#include <AppParCurves_MultiBSpCurve.hxx>
#include <Approx_SameParameter.hxx>
#include <BRepLib.hxx>
#include <BRepTools.hxx>
#include <BRepTopAdaptor_HVertex.hxx>
#include <BRepTopAdaptor_TopolTool.hxx>
#include <BRep_Builder.hxx>
#include <ChFi3d.hxx>
#include <ChFiDS_FilSpine.hxx>
#include <ElCLib.hxx>
#include <ElSLib.hxx>
#include <Extrema_ExtPC.hxx>
#include <Extrema_LocateExtCC.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <algorithm>
#include <vector>
#include <GCPnts_AbscissaPoint.hxx>
#include <Geom2dInt_GInter.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Ellipse.hxx>
#include <Geom2d_Hyperbola.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_Parabola.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <GeomAbs_Shape.hxx>
#include <GeomAPI_PointsToBSpline.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomConvert.hxx>
#include <GeomConvert_CompCurveToBSplineCurve.hxx>
#include <GeomFill_SimpleBound.hxx>
#include <GeomInt_IntSS.hxx>
#include <GeomInt_WLApprox.hxx>
#include <GeomLib.hxx>
#include <GeomLProp_CLProps.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Line.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <IntAna_QuadQuadGeo.hxx>
#include <IntCurveSurface_HInter.hxx>
#include <IntCurveSurface_IntersectionPoint.hxx>
#include <IntPatch_WLine.hxx>
#include <IntSurf_LineOn2S.hxx>
#include <IntWalk_PWalking.hxx>
#include <Law_Composite.hxx>
#include <Precision.hxx>
#include <LocalAnalysis_CurveContinuity.hxx>
#include <ProjLib_ProjectedCurve.hxx>
#include <Standard_NotImplemented.hxx>
#include <gp_Pnt.hxx>
#include <NCollection_Array1.hxx>
#include <gp_XYZ.hxx>
#include <TopAbs.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopOpeBRepDS_InterferenceIterator.hxx>
#include <TopOpeBRepDS_SolidSurfaceInterference.hxx>
#include <TopOpeBRepDS_Surface.hxx>
#include <cstdlib>
#include <string>

#ifdef OCCT_DEBUG
extern bool   ChFi3d_GetcontextFORCEBLEND();
extern bool   ChFi3d_GettraceDRAWINT();
extern bool   ChFi3d_GettraceDRAWENLARGE();
extern bool   ChFi3d_GettraceDRAWSPINE();
extern double t_sameparam, t_batten;
extern void   ChFi3d_SettraceDRAWINT(const bool b);
extern void   ChFi3d_SettraceDRAWSPINE(const bool b);
#endif

//=================================================================================================

double ChFi3d_InPeriod(const double U, const double UFirst, const double ULast, const double Eps)
{
  const double period = ULast - UFirst;
  double       u      = U;
  while (Eps < (UFirst - u))
  {
    u += period;
  }
  while (Eps > (ULast - u))
  {
    u -= period;
  }
  if (u < UFirst)
  {
    u = UFirst;
  }
  return u;
}

namespace
{
const occ::handle<Geom_Surface>& ChFi3d_BaseSurface(const GeomAdaptor_Surface& theSurface)
{
  return theSurface.Surface();
}

const occ::handle<Geom_Surface>& ChFi3d_BaseSurface(const BRepAdaptor_Surface& theSurface)
{
  return theSurface.GeomSurfaceOriginal();
}

void ChFi3d_ApplyBounds(GeomAdaptor_Surface&             theSurface,
                        const occ::handle<Geom_Surface>& theGeomSurface,
                        const double                     theUFirst,
                        const double                     theULast,
                        const double                     theVFirst,
                        const double                     theVLast)
{
  theSurface.Load(theGeomSurface,
                  theUFirst,
                  theULast,
                  theVFirst,
                  theVLast,
                  theSurface.ToleranceU(),
                  theSurface.ToleranceV());
}

void ChFi3d_ApplyBounds(BRepAdaptor_Surface&             theSurface,
                        const occ::handle<Geom_Surface>& theGeomSurface,
                        const double                     theUFirst,
                        const double                     theULast,
                        const double                     theVFirst,
                        const double                     theVLast)
{
  theSurface.Load(theGeomSurface,
                  theUFirst,
                  theULast,
                  theVFirst,
                  theVLast,
                  theSurface.Trsf(),
                  theSurface.ToleranceU(),
                  theSurface.ToleranceV());
}

template <class SurfaceAdaptor>
void ChFi3d_BoundSrfImpl(SurfaceAdaptor& theSurface,
                         const double    theUmin,
                         const double    theUmax,
                         const double    theVmin,
                         const double    theVmax,
                         const bool      theCheckNaturalBounds)
{
  double                                      aUmin    = theUmin;
  double                                      aUmax    = theUmax;
  double                                      aVmin    = theVmin;
  double                                      aVmax    = theVmax;
  occ::handle<Geom_Surface>                   aSurface = ChFi3d_BaseSurface(theSurface);
  occ::handle<Geom_RectangularTrimmedSurface> aTrimmedSurface =
    occ::down_cast<Geom_RectangularTrimmedSurface>(aSurface);
  if (!aTrimmedSurface.IsNull())
  {
    aSurface = aTrimmedSurface->BasisSurface();
  }

  double aU1, aU2, aV1, aV2;
  aSurface->Bounds(aU1, aU2, aV1, aV2);

  double aPeriodU = 0.0;
  double aPeriodV = 0.0;
  if (aSurface->IsUPeriodic())
  {
    aPeriodU = aSurface->UPeriod();
  }
  if (aSurface->IsVPeriodic())
  {
    aPeriodV = aSurface->VPeriod();
  }

  double       aStepU   = aUmax - aUmin;
  double       aStepV   = aVmax - aVmin;
  const double aScaleU  = theSurface.UResolution(1.0);
  const double aScaleV  = theSurface.VResolution(1.0);
  const double aStep3dU = aStepU / aScaleU;
  const double aStep3dV = aStepV / aScaleV;

  if (aStep3dU > aStep3dV)
  {
    aStepV = aStep3dU * aScaleV;
  }
  if (aStep3dV > aStep3dU)
  {
    aStepU = aStep3dV * aScaleU;
  }

  if (aPeriodU > 0.0)
  {
    aStepU = 0.1 * (aPeriodU - (aUmax - aUmin));
  }
  if (aPeriodV > 0.0)
  {
    aStepV = 0.1 * (aPeriodV - (aVmax - aVmin));
  }

  double aUU1 = aUmin - aStepU;
  double aUU2 = aUmax + aStepU;
  double aVV1 = aVmin - aStepV;
  double aVV2 = aVmax + aStepV;
  if (theCheckNaturalBounds)
  {
    if (!theSurface.IsUPeriodic())
    {
      aUU1 = std::max(aUU1, aU1);
      aUU2 = std::min(aUU2, aU2);
    }
    if (!theSurface.IsVPeriodic())
    {
      aVV1 = std::max(aVV1, aV1);
      aVV2 = std::min(aVV2, aV2);
    }
  }

  ChFi3d_ApplyBounds(theSurface, aSurface, aUU1, aUU2, aVV1, aVV2);
}
} // namespace

//=======================================================================
// function : Box
// purpose  : Calculation of min/max uv of the fillet to intersect.
//=======================================================================
void ChFi3d_Boite(const gp_Pnt2d& p1,
                  const gp_Pnt2d& p2,
                  double&         mu,
                  double&         Mu,
                  double&         mv,
                  double&         Mv)
{
  mu = std::min(p1.X(), p2.X());
  Mu = std::max(p1.X(), p2.X());
  mv = std::min(p1.Y(), p2.Y());
  Mv = std::max(p1.Y(), p2.Y());
}

//=======================================================================
// function : Box
// purpose  : Calculation of min/max uv of the fillet to intersect.
//=======================================================================
void ChFi3d_Boite(const gp_Pnt2d& p1,
                  const gp_Pnt2d& p2,
                  const gp_Pnt2d& p3,
                  const gp_Pnt2d& p4,
                  double&         Du,
                  double&         Dv,
                  double&         mu,
                  double&         Mu,
                  double&         mv,
                  double&         Mv)
{
  double a, b;
  a  = std::min(p1.X(), p2.X());
  b  = std::min(p3.X(), p4.X());
  mu = std::min(a, b);
  a  = std::max(p1.X(), p2.X());
  b  = std::max(p3.X(), p4.X());
  Mu = std::max(a, b);
  a  = std::min(p1.Y(), p2.Y());
  b  = std::min(p3.Y(), p4.Y());
  mv = std::min(a, b);
  a  = std::max(p1.Y(), p2.Y());
  b  = std::max(p3.Y(), p4.Y());
  Mv = std::max(a, b);
  Du = Mu - mu;
  Dv = Mv - mv;
}

//=================================================================================================

static occ::handle<Adaptor3d_Surface> Geometry(TopOpeBRepDS_DataStructure& DStr, const int ind)
{
  if (ind == 0)
  {
    return occ::handle<Adaptor3d_Surface>();
  }
  if (ind > 0)
  {
    TopoDS_Face F = TopoDS::Face(DStr.Shape(ind));
    if (F.IsNull())
    {
      return occ::handle<Adaptor3d_Surface>();
    }
    occ::handle<BRepAdaptor_Surface> HS = new BRepAdaptor_Surface();
    HS->Initialize(F, false);
    return HS;
  }
  else
  {
    occ::handle<Geom_Surface> S = DStr.Surface(-ind).Surface();
    if (S.IsNull())
    {
      return occ::handle<Adaptor3d_Surface>();
    }
    return new GeomAdaptor_Surface(S);
  }
}

//=================================================================================================

void ChFi3d_SetPointTolerance(TopOpeBRepDS_DataStructure& DStr, const Bnd_Box& box, const int IP)
{
  double a, b, c, d, e, f, vtol;
  box.Get(a, b, c, d, e, f);
  d -= a;
  e -= b;
  f -= c;
  d *= d;
  e *= e;
  f *= f;
  vtol = sqrt(d + e + f) * 1.5; // on prend un petit rab.
  DStr.ChangePoint(IP).Tolerance(vtol);
}

//=================================================================================================

void ChFi3d_EnlargeBox(const occ::handle<Geom_Curve>& C,
                       const double                   wd,
                       const double                   wf,
                       Bnd_Box&                       box1,
                       Bnd_Box&                       box2)
{
  box1.Add(C->Value(wd));
  box2.Add(C->Value(wf));
}

//=================================================================================================

void ChFi3d_EnlargeBox(const occ::handle<Adaptor3d_Surface>& S,
                       const occ::handle<Geom2d_Curve>&      PC,
                       const double                          wd,
                       const double                          wf,
                       Bnd_Box&                              box1,
                       Bnd_Box&                              box2)
{
  double u, v;
  PC->Value(wd).Coord(u, v);
  box1.Add(S->Value(u, v));
  PC->Value(wf).Coord(u, v);
  box2.Add(S->Value(u, v));
}

//=================================================================================================

void ChFi3d_EnlargeBox(const TopoDS_Edge&                    E,
                       const NCollection_List<TopoDS_Shape>& LF,
                       const double                          w,
                       Bnd_Box&                              box)

{
  BRepAdaptor_Curve BC(E);
  box.Add(BC.Value(w));
  NCollection_List<TopoDS_Shape>::Iterator It;
  for (It.Initialize(LF); It.More(); It.Next())
  {
    TopoDS_Face F = TopoDS::Face(It.Value());
    if (!F.IsNull())
    {
      BC.Initialize(E, F);
      box.Add(BC.Value(w));
    }
  }
}

//=================================================================================================

void ChFi3d_EnlargeBox(TopOpeBRepDS_DataStructure&         DStr,
                       const occ::handle<ChFiDS_Stripe>&   st,
                       const occ::handle<ChFiDS_SurfData>& sd,
                       Bnd_Box&                            b1,
                       Bnd_Box&                            b2,
                       const bool                          isfirst)
{
  double                    u, v;
  const ChFiDS_CommonPoint& cp1 = sd->Vertex(isfirst, 1);
  const ChFiDS_CommonPoint& cp2 = sd->Vertex(isfirst, 2);
  b1.Add(cp1.Point());
  b2.Add(cp2.Point());
  const ChFiDS_FaceInterference&   fi1  = sd->InterferenceOnS1();
  const ChFiDS_FaceInterference&   fi2  = sd->InterferenceOnS2();
  const occ::handle<Geom_Surface>& S    = DStr.Surface(sd->Surf()).Surface();
  const occ::handle<Geom2d_Curve>& pcs1 = fi1.PCurveOnSurf();
  const occ::handle<Geom2d_Curve>& pcs2 = fi2.PCurveOnSurf();
  const occ::handle<Geom_Curve>&   c3d1 = DStr.Curve(fi1.LineIndex()).Curve();
  const occ::handle<Geom_Curve>&   c3d2 = DStr.Curve(fi2.LineIndex()).Curve();
  occ::handle<Adaptor3d_Surface>   F1   = Geometry(DStr, sd->IndexOfS1());
  occ::handle<Adaptor3d_Surface>   F2   = Geometry(DStr, sd->IndexOfS2());
  double                           p1   = fi1.Parameter(isfirst);
  if (!c3d1.IsNull())
  {
    b1.Add(c3d1->Value(p1));
  }
  if (!pcs1.IsNull())
  {
    pcs1->Value(p1).Coord(u, v);
    b1.Add(S->Value(u, v));
  }
  if (!F1.IsNull())
  {
    const occ::handle<Geom2d_Curve>& pcf1 = fi1.PCurveOnFace();
    if (!pcf1.IsNull())
    {
      pcf1->Value(p1).Coord(u, v);
      b1.Add(F1->Value(u, v));
    }
  }
  double p2 = fi2.Parameter(isfirst);
  if (!c3d2.IsNull())
  {
    b2.Add(c3d2->Value(p2));
  }
  if (!pcs2.IsNull())
  {
    pcs2->Value(p2).Coord(u, v);
    b2.Add(S->Value(u, v));
  }
  if (!F2.IsNull())
  {
    const occ::handle<Geom2d_Curve>& pcf2 = fi2.PCurveOnFace();
    if (!pcf2.IsNull())
    {
      pcf2->Value(p2).Coord(u, v);
      b2.Add(F2->Value(u, v));
    }
  }
  if (!st.IsNull())
  {
    const occ::handle<Geom_Curve>&   c3d = DStr.Curve(st->Curve(isfirst)).Curve();
    const occ::handle<Geom2d_Curve>& c2d = st->PCurve(isfirst);
    if (st->Orientation(isfirst) == TopAbs_FORWARD)
    {
      st->Parameters(isfirst, p1, p2);
    }
    else
    {
      st->Parameters(isfirst, p2, p1);
    }
    if (!c3d.IsNull())
    {
      b1.Add(c3d->Value(p1));
      b2.Add(c3d->Value(p2));
    }
    if (!c2d.IsNull())
    {
      c2d->Value(p1).Coord(u, v);
      b1.Add(S->Value(u, v));
      c2d->Value(p2).Coord(u, v);
      b2.Add(S->Value(u, v));
    }
  }
}

//=================================================================================================

void ChFi3d_conexfaces(const TopoDS_Edge& E,
                       TopoDS_Face&       F1,
                       TopoDS_Face&       F2,
                       const ChFiDS_Map&  EFMap)
{
  NCollection_List<TopoDS_Shape>::Iterator It;
  F1.Nullify();
  F2.Nullify();
  for (It.Initialize(EFMap(E)); It.More(); It.Next())
  {
    if (F1.IsNull())
    {
      F1 = TopoDS::Face(It.Value());
    }
    else
    {
      F2 = TopoDS::Face(It.Value());
      if (!F2.IsSame(F1) || BRep_Tool::IsClosed(E, F1))
      {
        break;
      }
      else
      {
        F2.Nullify();
      }
    }
  }
}

//=======================================================================
// function : EdgeState
// purpose  : check concavities for the tops with 3 edges.
//=======================================================================
ChFiDS_State ChFi3d_EdgeState(TopoDS_Edge* E, const ChFiDS_Map& EFMap)
{
  ChFiDS_State sst;
  int          i, j;
  // TopoDS_Face F[3];
  TopoDS_Face F1, F2, F3, F4, F5, F6;
  ChFi3d_conexfaces(E[0], F1, F2, EFMap);
  ChFi3d_conexfaces(E[1], F3, F4, EFMap);
  ChFi3d_conexfaces(E[2], F5, F6, EFMap);

  /*
  if(F1.IsSame(F2)) {
    F[0] = F[1] = F1;
    if(F1.IsSame(F3)) F[2] = F4;
    else F[2] = F3;
  }
  else if(F3.IsSame(F4)) {
    F[0] = F[2] = F3;
    if(F3.IsSame(F1)) F[1] = F2;
    else F[1] = F1;
  }
  else if(F5.IsSame(F6)) {
    F[1] = F[2] = F5;
    if(F5.IsSame(F1)) F[0] = F2;
    else F[0] = F1;
  }
  else{
    if(F1.IsSame(F3) || F1.IsSame(F4)) F[0] = F1;
    else F[0] = F2;
    if(F3.IsSame(F[0])) F[2] = F4;
    else F[2] = F3;
    if(F5.IsSame(F[2])) F[1] = F6;
    else F[1] = F5;

  }
  */

  // if(F[0].IsNull() || F[1].IsNull() || F[2].IsNull()) sst = ChFiDS_FreeBoundary;
  if (F2.IsNull() || F4.IsNull() || F6.IsNull())
  {
    sst = ChFiDS_FreeBoundary;
  }
  else
  {
    TopAbs_Orientation o01, o02, o11, o12, o21, o22;
    /*
    i=ChFi3d::ConcaveSide(F[0],F[1],E[0],o01,o02);
    i=ChFi3d::ConcaveSide(F[0],F[2],E[1],o11,o12);
    j=ChFi3d::ConcaveSide(F[1],F[2],E[2],o21,o22);
    */
    i = ChFi3d::ConcaveSide(F1, F2, E[0], o01, o02);
    i = ChFi3d::ConcaveSide(F3, F4, E[1], o11, o12);
    j = ChFi3d::ConcaveSide(F5, F6, E[2], o21, o22);

    if (o01 == o11 && o02 == o21 && o12 == o22)
    {
      sst = ChFiDS_AllSame;
    }
    else if (o12 == o22 || i == 10 || j == 10)
    {
      sst = ChFiDS_OnDiff;
    }
    else
    {
      sst = ChFiDS_OnSame;
    }
  }
  return sst;
}

//=======================================================================
// function : evalconti
// purpose  : Method very fast to code regularities CN. It is necessary to
//           refine the processing.
//=======================================================================
GeomAbs_Shape ChFi3d_evalconti(const TopoDS_Edge& /*E*/,
                               const TopoDS_Face& F1,
                               const TopoDS_Face& F2)
{
  GeomAbs_Shape cont = GeomAbs_G1;
  if (!F1.IsSame(F2))
  {
    return cont;
  }
  TopoDS_Face F = F1;
  F.Orientation(TopAbs_FORWARD);
  BRepAdaptor_Surface S(F, false);
  GeomAbs_SurfaceType typ = S.GetType();
  if (typ != GeomAbs_Cone && typ != GeomAbs_Sphere && typ != GeomAbs_Torus)
  {
    return cont;
  }
  return GeomAbs_CN;
}

// modified by NIZNHY-PKV Wed Dec 15 11:22:35 2010f
//=================================================================================================

bool ChFi3d_KParticular(const occ::handle<ChFiDS_Spine>& Spine,
                        const int                        IE,
                        const BRepAdaptor_Surface&       S1,
                        const BRepAdaptor_Surface&       S2)
{
  bool bRet;
  //
  bRet = true;
  //
  occ::handle<ChFiDS_FilSpine> fs = occ::down_cast<ChFiDS_FilSpine>(Spine);
  if (!fs.IsNull() && !fs->IsConstant(IE))
  {
    return !bRet;
  }
  //
  bool                bIsPlane1, bIsPlane2;
  double              aPA;
  GeomAbs_CurveType   aCT;
  GeomAbs_SurfaceType aST1, aST2;
  //
  aST1      = S1.GetType();
  aST2      = S2.GetType();
  bIsPlane1 = (aST1 == GeomAbs_Plane);
  bIsPlane2 = (aST2 == GeomAbs_Plane);
  if (!(bIsPlane1 || bIsPlane2))
  {
    return !bRet;
  }
  //
  const BRepAdaptor_Surface& aS1 = (bIsPlane1) ? S1 : S2;
  const BRepAdaptor_Surface& aS2 = (bIsPlane1) ? S2 : S1;
  aST1                           = aS1.GetType();
  aST2                           = aS2.GetType();
  //
  if (aST2 != GeomAbs_Plane && aST2 != GeomAbs_Cylinder && aST2 != GeomAbs_Cone)
  {
    return !bRet;
  }
  //
  const BRepAdaptor_Curve& bc = Spine->CurrentElementarySpine(IE);
  aCT                         = bc.GetType();
  if (aCT != GeomAbs_Line && aCT != GeomAbs_Circle)
  {
    return !bRet;
  }
  //
  aPA = Precision::Angular();
  //
  if (aST2 == GeomAbs_Plane)
  {
    if (aCT == GeomAbs_Line)
    {
      return bRet;
    }
  }
  else if (aST2 == GeomAbs_Cylinder)
  {
    const gp_Dir aD1 = aS1.Plane().Axis().Direction();
    const gp_Dir aD2 = aS2.Cylinder().Axis().Direction();
    //
    if (aCT == GeomAbs_Line && aD1.IsNormal(aD2, aPA))
    {
      return bRet;
    }
    else if (aCT == GeomAbs_Circle && aD1.IsParallel(aD2, aPA))
    {
      return bRet;
    }
  }
  else if (aST2 == GeomAbs_Cone)
  {
    const gp_Dir aD1 = aS1.Plane().Axis().Direction();
    const gp_Dir aD2 = aS2.Cone().Axis().Direction();
    if (aCT == GeomAbs_Circle && aD1.IsParallel(aD2, aPA))
    {
      return bRet;
    }
  }
  return !bRet;
}

// modified by NIZNHY-PKV Wed Dec 15 11:22:43 2010t
//=======================================================================
// function : BoundFac
// purpose  : Resize the limits of surface adjacent to the given box
//            Useful for intersections with known extremities.
//=======================================================================
void ChFi3d_BoundFac(BRepAdaptor_Surface& S,
                     const double         uumin,
                     const double         uumax,
                     const double         vvmin,
                     const double         vvmax,
                     const bool           checknaturalbounds)
{
  ChFi3d_BoundSrfImpl(S, uumin, uumax, vvmin, vvmax, checknaturalbounds);
}

//=======================================================================
// function : ChFi3d_BoundSrf
// purpose  : Resize the limits of surface adjacent to the given box
//           Useful for intersections with known extremities.
//=======================================================================
void ChFi3d_BoundSrf(GeomAdaptor_Surface& S,
                     const double         uumin,
                     const double         uumax,
                     const double         vvmin,
                     const double         vvmax,
                     const bool           checknaturalbounds)
{
  ChFi3d_BoundSrfImpl(S, uumin, uumax, vvmin, vvmax, checknaturalbounds);
}

//=================================================================================================

bool ChFi3d_InterPlaneEdge(const occ::handle<Adaptor3d_Surface>& Plan,
                           const occ::handle<Adaptor3d_Curve>&   C,
                           double&                               W,
                           const bool                            Sens,
                           const double                          tolc)
{
  IntCurveSurface_HInter Intersection;
  int                    isol = 0, nbp, iip;
  double                 uf = C->FirstParameter(), ul = C->LastParameter();
  double                 CW;

  Intersection.Perform(C, Plan);

  if (Intersection.IsDone())
  {
    nbp = Intersection.NbPoints();
    for (iip = 1; iip <= nbp; iip++)
    {
      CW = Intersection.Point(iip).W();
      if (C->IsPeriodic())
      {
        CW = ElCLib::InPeriod(CW, uf - tolc, uf - tolc + C->Period());
      }
      if (uf - tolc <= CW && ul + tolc >= CW)
      {
        if (isol == 0)
        {
          isol = iip;
          W    = CW;
        }
        else
        {
          if (Sens && CW < W)
          {
            W    = CW;
            isol = iip;
          }
          else if (!Sens && CW > W)
          {
            W    = CW;
            isol = iip;
          }
        }
      }
    }
  }
  if (isol == 0)
  {
    return false;
  }
  return true;
}

//=================================================================================================

void ChFi3d_ExtrSpineCarac(const TopOpeBRepDS_DataStructure& DStr,
                           const occ::handle<ChFiDS_Stripe>& cd,
                           const int                         i,
                           const double                      p,
                           const int                         jf,
                           const int                         sens,
                           gp_Pnt&                           P,
                           gp_Vec&                           V,
                           double& R) // check if it is necessary to add D1,D2 and DR
{
  // Attention for approximated surfaces it is assumed that e
  // the parameters of the pcurve are the same as of
  // elspine used for its construction.
  const occ::handle<Geom_Surface>& fffil =
    DStr.Surface(cd->SetOfSurfData()->Value(i)->Surf()).Surface();
  gp_Pnt2d            pp = cd->SetOfSurfData()->Value(i)->Interference(jf).PCurveOnSurf()->Value(p);
  GeomAdaptor_Surface gs(fffil);
  P = fffil->Value(pp.X(), pp.Y());
  gp_Pnt Pbid;
  gp_Vec Vbid;
  switch (gs.GetType())
  {
    case GeomAbs_Cylinder: {
      gp_Cylinder cyl = gs.Cylinder();
      R               = cyl.Radius();
      ElSLib::D1(pp.X(), pp.Y(), cyl, Pbid, Vbid, V);
    }
    break;
    case GeomAbs_Torus: {
      gp_Torus tor = gs.Torus();
      R            = tor.MinorRadius();
      ElSLib::D1(pp.X(), pp.Y(), tor, Pbid, V, Vbid);
    }
    break;
    default: {
      int                              nbelspine;
      const occ::handle<ChFiDS_Spine>& sp  = cd->Spine();
      occ::handle<ChFiDS_FilSpine>     fsp = occ::down_cast<ChFiDS_FilSpine>(sp);
      nbelspine                            = sp->NbEdges();
      occ::handle<ChFiDS_ElSpine> hels;
      if (nbelspine == 1)
      {
        hels = sp->ElSpine(1);
      }
      else
      {
        hels = sp->ElSpine(p);
      }
      if (fsp->IsConstant())
      {
        R = fsp->Radius();
      }
      else
      {
        R = fsp->Law(hels)->Value(p);
      }
      hels->D1(p, Pbid, V);
    }
    break;
  }
  V.Normalize();
  if (sens == 1)
  {
    V.Reverse();
  }
}

//=======================================================================
// function : ChFi3d_CircularSpine
// purpose  : Calculate a circular guideline for the corner created from
//           tangent points and vectors calculated at the extremities
//           of guidelines of start and end fillets.
//=======================================================================
occ::handle<Geom_Circle> ChFi3d_CircularSpine(double&       WFirst,
                                              double&       WLast,
                                              const gp_Pnt& Pdeb,
                                              const gp_Vec& Vdeb,
                                              const gp_Pnt& Pfin,
                                              const gp_Vec& Vfin,
                                              const double  rad)
{
  gp_Circ            ccc;
  gp_Pln             Pl1(Pdeb, gp_Dir(Vdeb)), Pl2(Pfin, gp_Dir(Vfin));
  IntAna_QuadQuadGeo LInt(Pl1, Pl2, Precision::Angular(), Precision::Confusion());
  gp_Lin             li;
  if (LInt.IsDone())
  {
    li            = LInt.Line(1);
    gp_Pnt cendeb = ElCLib::Value(ElCLib::Parameter(li, Pdeb), li);
    gp_Pnt cenfin = ElCLib::Value(ElCLib::Parameter(li, Pfin), li);
    gp_Vec vvdeb(cendeb, Pdeb);
    gp_Vec vvfin(cenfin, Pfin);
    gp_Dir dddeb(vvdeb);
    gp_Dir ddfin(vvfin);
    if (Vdeb.Crossed(vvdeb).Dot(Vfin.Crossed(vvfin)) > 0.)
    {
      return occ::handle<Geom_Circle>();
    }
    gp_Ax2 circax2(cendeb, dddeb ^ ddfin, dddeb);
    ccc.SetPosition(circax2);
    ccc.SetRadius(rad);
    WFirst = 0.;
    WLast  = dddeb.Angle(ddfin);
    return new Geom_Circle(ccc);
  }

  return occ::handle<Geom_Circle>();
}

//=======================================================================
// function : ChFi3d_Spine
// purpose  : Calculates the poles of the guideline for the corner from
//           tangent points and vectors calculated at the extremities of
//           guidelines of start and end fillets.
//=======================================================================
occ::handle<Geom_BezierCurve> ChFi3d_Spine(const gp_Pnt& pd,
                                           gp_Vec&       vd,
                                           const gp_Pnt& pf,
                                           gp_Vec&       vf,
                                           const double  R)
{
  NCollection_Array1<gp_Pnt> pol(1, 4);
  const double               fac = 0.5 * tan((M_PI - vd.Angle(vf)) * 0.5);
  pol(1)                         = pd;
  vd.Multiply(fac * R);
  pol(2).SetCoord(pd.X() + vd.X(), pd.Y() + vd.Y(), pd.Z() + vd.Z());
  pol(4) = pf;
  vf.Multiply(fac * R);
  pol(3).SetCoord(pf.X() + vf.X(), pf.Y() + vf.Y(), pf.Z() + vf.Z());
  return new Geom_BezierCurve(pol);
}

//=======================================================================
// function : IsInFront
// purpose  : Checks if surfdata i1 and i2 are face to face
//=======================================================================
bool ChFi3d_IsInFront(TopOpeBRepDS_DataStructure&       DStr,
                      const occ::handle<ChFiDS_Stripe>& cd1,
                      const occ::handle<ChFiDS_Stripe>& cd2,
                      const int                         i1,
                      const int                         i2,
                      const int                         sens1,
                      const int                         sens2,
                      double&                           p1,
                      double&                           p2,
                      TopoDS_Face&                      face,
                      bool&                             sameside,
                      int&                              jf1,
                      int&                              jf2,
                      bool&                             visavis,
                      const TopoDS_Vertex&              Vtx,
                      const bool                        Check2dDistance,
                      const bool                        enlarge)
{
  bool                                isf1 = (sens1 == 1), isf2 = (sens2 == 1);
  const occ::handle<ChFiDS_SurfData>& fd1 = cd1->SetOfSurfData()->Value(i1);
  const occ::handle<ChFiDS_SurfData>& fd2 = cd2->SetOfSurfData()->Value(i2);

  TopAbs_Orientation Or, OrSave1, OrSave2, OrFace1, OrFace2;
  visavis        = false;
  double      u1 = 0., u2 = 0.;
  bool        ss = false, ok = false;
  int         j1 = 0, j2 = 0;
  TopoDS_Face ff;
  if (fd1->IndexOfS1() == fd2->IndexOfS1())
  {
    jf1  = 1;
    jf2  = 1;
    face = TopoDS::Face(DStr.Shape(fd1->Index(jf1)));
    if (face.IsNull())
    {
      throw Standard_NullObject("ChFi3d_IsInFront : Trying to check orientation of NULL face");
    }
    OrSave1 = cd1->Orientation(jf1);
    Or = OrFace1               = face.Orientation();
    OrSave2                    = cd2->Orientation(jf2);
    const TopoDS_Shape& shape2 = DStr.Shape(fd2->Index(jf2));
    if (shape2.IsNull())
    {
      throw Standard_NullObject("ChFi3d_IsInFront : Trying to check orientation of NULL shape");
    }
    OrFace2  = shape2.Orientation();
    visavis  = true;
    sameside = ChFi3d::SameSide(Or, OrSave1, OrSave2, OrFace1, OrFace2);
    // The parameters of the other side are not used for orientation. This would raise problems
    int      kf1 = jf1, kf2 = jf2;
    double   pref1 = fd1->Interference(kf1).Parameter(isf1);
    double   pref2 = fd2->Interference(kf2).Parameter(isf2);
    gp_Pnt2d P2d;
    if (Check2dDistance)
    {
      P2d = BRep_Tool::Parameters(Vtx, face);
    }
    if (ChFi3d_IntTraces(fd1,
                         pref1,
                         p1,
                         jf1,
                         sens1,
                         fd2,
                         pref2,
                         p2,
                         jf2,
                         sens2,
                         P2d,
                         Check2dDistance,
                         enlarge))
    {
      u1 = p1;
      u2 = p2;
      ss = sameside;
      j1 = jf1;
      j2 = jf2;
      ff = face;
      ok = true;
    }
  }
  if (fd1->IndexOfS2() == fd2->IndexOfS1())
  {
    jf1  = 2;
    jf2  = 1;
    face = TopoDS::Face(DStr.Shape(fd1->Index(jf1)));
    if (face.IsNull())
    {
      throw Standard_NullObject("ChFi3d_IsInFront : Trying to check orientation of NULL face");
    }
    OrSave1 = cd1->Orientation(jf1);
    Or = OrFace1               = face.Orientation();
    OrSave2                    = cd2->Orientation(jf2);
    const TopoDS_Shape& shape2 = DStr.Shape(fd2->Index(jf2));
    if (shape2.IsNull())
    {
      throw Standard_NullObject("ChFi3d_IsInFront : Trying to check orientation of NULL shape");
    }
    OrFace2  = shape2.Orientation();
    visavis  = true;
    sameside = ChFi3d::SameSide(Or, OrSave1, OrSave2, OrFace1, OrFace2);
    // The parameters of the other side are not used for orientation. This would raise problems
    int      kf1 = jf1, kf2 = jf2;
    double   pref1 = fd1->Interference(kf1).Parameter(isf1);
    double   pref2 = fd2->Interference(kf2).Parameter(isf2);
    gp_Pnt2d P2d;
    if (Check2dDistance)
    {
      P2d = BRep_Tool::Parameters(Vtx, face);
    }
    if (ChFi3d_IntTraces(fd1,
                         pref1,
                         p1,
                         jf1,
                         sens1,
                         fd2,
                         pref2,
                         p2,
                         jf2,
                         sens2,
                         P2d,
                         Check2dDistance,
                         enlarge))
    {
      bool restore =
        ok && ((j1 == jf1 && sens1 * (p1 - u1) > 0.) || (j2 == jf2 && sens2 * (p2 - u2) > 0.));
      ok = true;
      if (restore)
      {
        p1       = u1;
        p2       = u2;
        sameside = ss;
        jf1      = j1;
        jf2      = j2;
        face     = ff;
      }
      else
      {
        u1 = p1;
        u2 = p2;
        ss = sameside;
        j1 = jf1;
        j2 = jf2;
        ff = face;
      }
    }
    // the re-initialization is added in case p1,... take wrong values
    else if (ok)
    {
      p1       = u1;
      p2       = u2;
      sameside = ss;
      jf1      = j1;
      jf2      = j2;
      face     = ff;
    }
  }
  if (fd1->IndexOfS1() == fd2->IndexOfS2())
  {
    jf1  = 1;
    jf2  = 2;
    face = TopoDS::Face(DStr.Shape(fd1->Index(jf1)));
    if (face.IsNull())
    {
      throw Standard_NullObject("ChFi3d_IsInFront : Trying to check orientation of NULL face");
    }
    OrSave1 = cd1->Orientation(jf1);
    Or = OrFace1               = face.Orientation();
    OrSave2                    = cd2->Orientation(jf2);
    const TopoDS_Shape& shape2 = DStr.Shape(fd2->Index(jf2));
    if (shape2.IsNull())
    {
      throw Standard_NullObject("ChFi3d_IsInFront : Trying to check orientation of NULL shape");
    }
    OrFace2  = shape2.Orientation();
    visavis  = true;
    sameside = ChFi3d::SameSide(Or, OrSave1, OrSave2, OrFace1, OrFace2);
    // The parameters of the other side are not used for orientation.
    int      kf1 = jf1, kf2 = jf2;
    double   pref1 = fd1->Interference(kf1).Parameter(isf1);
    double   pref2 = fd2->Interference(kf2).Parameter(isf2);
    gp_Pnt2d P2d;
    if (Check2dDistance)
    {
      P2d = BRep_Tool::Parameters(Vtx, face);
    }
    if (ChFi3d_IntTraces(fd1,
                         pref1,
                         p1,
                         jf1,
                         sens1,
                         fd2,
                         pref2,
                         p2,
                         jf2,
                         sens2,
                         P2d,
                         Check2dDistance,
                         enlarge))
    {
      bool restore =
        ok && ((j1 == jf1 && sens1 * (p1 - u1) > 0.) || (j2 == jf2 && sens2 * (p2 - u2) > 0.));
      ok = true;
      if (restore)
      {
        p1       = u1;
        p2       = u2;
        sameside = ss;
        jf1      = j1;
        jf2      = j2;
        face     = ff;
      }
      else
      {
        u1 = p1;
        u2 = p2;
        ss = sameside;
        j1 = jf1;
        j2 = jf2;
        ff = face;
      }
    }
    // the re-initialization is added in case p1,... take wrong values
    else if (ok)
    {
      p1       = u1;
      p2       = u2;
      sameside = ss;
      jf1      = j1;
      jf2      = j2;
      face     = ff;
    }
  }
  if (fd1->IndexOfS2() == fd2->IndexOfS2())
  {
    jf1  = 2;
    jf2  = 2;
    face = TopoDS::Face(DStr.Shape(fd1->Index(jf1)));
    if (face.IsNull())
    {
      throw Standard_NullObject("ChFi3d_IsInFront : Trying to check orientation of NULL face");
    }
    OrSave1 = cd1->Orientation(jf1);
    Or = OrFace1               = face.Orientation();
    OrSave2                    = cd2->Orientation(jf2);
    const TopoDS_Shape& shape2 = DStr.Shape(fd2->Index(jf2));
    if (shape2.IsNull())
    {
      throw Standard_NullObject("ChFi3d_IsInFront : Trying to check orientation of NULL shape");
    }
    OrFace2  = shape2.Orientation();
    visavis  = true;
    sameside = ChFi3d::SameSide(Or, OrSave1, OrSave2, OrFace1, OrFace2);
    // The parameters of the other side are not used for orientation.
    int      kf1 = jf1, kf2 = jf2;
    double   pref1 = fd1->Interference(kf1).Parameter(isf1);
    double   pref2 = fd2->Interference(kf2).Parameter(isf2);
    gp_Pnt2d P2d;
    if (Check2dDistance)
    {
      P2d = BRep_Tool::Parameters(Vtx, face);
    }
    if (ChFi3d_IntTraces(fd1,
                         pref1,
                         p1,
                         jf1,
                         sens1,
                         fd2,
                         pref2,
                         p2,
                         jf2,
                         sens2,
                         P2d,
                         Check2dDistance,
                         enlarge))
    {
      bool restore =
        ok && ((j1 == jf1 && sens1 * (p1 - u1) > 0.) || (j2 == jf2 && sens2 * (p2 - u2) > 0.));
      ok = true;
      if (restore)
      {
        p1       = u1;
        p2       = u2;
        sameside = ss;
        jf1      = j1;
        jf2      = j2;
        face     = ff;
      }
      else
      {
        u1 = p1;
        u2 = p2;
        ss = sameside;
        j1 = jf1;
        j2 = jf2;
        ff = face;
      }
    }
    // the re-initialization is added in case p1,... take wrong values
    else if (ok)
    {
      p1       = u1;
      p2       = u2;
      sameside = ss;
      jf1      = j1;
      jf2      = j2;
      face     = ff;
    }
  }
  return ok;
}

//=================================================================================================

static double recadre(const double p,
                      const double ref,
                      const int    sens,
                      const double first,
                      const double last)
{
  const double pp = p + (sens > 0 ? (first - last) : (last - first));
  return ((std::abs(pp - ref) < std::abs(p - ref)) ? pp : p);
}

//=================================================================================================

bool ChFi3d_IntTraces(const occ::handle<ChFiDS_SurfData>& fd1,
                      const double                        pref1,
                      double&                             p1,
                      const int                           jf1,
                      const int                           sens1,
                      const occ::handle<ChFiDS_SurfData>& fd2,
                      const double                        pref2,
                      double&                             p2,
                      const int                           jf2,
                      const int                           sens2,
                      const gp_Pnt2d&                     RefP2d,
                      const bool                          Check2dDistance,
                      const bool                          enlarge)
{
  Geom2dAdaptor_Curve C1;
  Geom2dAdaptor_Curve C2;
  // pcurves are enlarged to be sure that there is intersection
  // additionally all periodic curves are taken and points on
  // them are filtered using a specific criterion.

  double first, last, delta = 0.;
  first = fd1->Interference(jf1).FirstParameter();
  last  = fd1->Interference(jf1).LastParameter();
  if ((last - first) < Precision::PConfusion())
  {
    return false;
  }
  if (enlarge)
  {
    delta = std::min(0.1, 0.05 * (last - first));
  }
  occ::handle<Geom2d_Curve> pcf1 = fd1->Interference(jf1).PCurveOnFace();
  if (pcf1.IsNull())
  {
    return false;
  }
  bool isper1 = pcf1->IsPeriodic();
  if (isper1)
  {
    occ::handle<Geom2d_TrimmedCurve> tr1 = occ::down_cast<Geom2d_TrimmedCurve>(pcf1);
    if (!tr1.IsNull())
    {
      pcf1 = tr1->BasisCurve();
    }
    C1.Load(pcf1);
  }
  else
  {
    C1.Load(pcf1, first - delta, last + delta);
  }
  double first1 = pcf1->FirstParameter(), last1 = pcf1->LastParameter();

  first = fd2->Interference(jf2).FirstParameter();
  last  = fd2->Interference(jf2).LastParameter();
  if ((last - first) < Precision::PConfusion())
  {
    return false;
  }
  if (enlarge)
  {
    delta = std::min(0.1, 0.05 * (last - first));
  }
  occ::handle<Geom2d_Curve> pcf2 = fd2->Interference(jf2).PCurveOnFace();
  if (pcf2.IsNull())
  {
    return false;
  }
  bool isper2 = pcf2->IsPeriodic();
  if (isper2)
  {
    occ::handle<Geom2d_TrimmedCurve> tr2 = occ::down_cast<Geom2d_TrimmedCurve>(pcf2);
    if (!tr2.IsNull())
    {
      pcf2 = tr2->BasisCurve();
    }
    C2.Load(pcf2);
  }
  else
  {
    C2.Load(fd2->Interference(jf2).PCurveOnFace(), first - delta, last + delta);
  }
  double first2 = pcf2->FirstParameter(), last2 = pcf2->LastParameter();

  IntRes2d_IntersectionPoint int2d;
  Geom2dInt_GInter           Intersection;
  int                        nbpt, nbseg;
  gp_Pnt2d                   p2d;
  if (fd1->Interference(jf1).PCurveOnFace() == fd2->Interference(jf2).PCurveOnFace())
  {
    Intersection.Perform(C1, Precision::PIntersection(), Precision::PIntersection());
  }
  else
  {
    Intersection.Perform(C1, C2, Precision::PIntersection(), Precision::PIntersection());
  }
  if (Intersection.IsDone())
  {
    if (!Intersection.IsEmpty())
    {
      nbseg = Intersection.NbSegments();
      if (nbseg > 0)
      {
      }
      nbpt = Intersection.NbPoints();
      if (nbpt >= 1)
      {
        // The criteria sets to filter the found points in a strict way
        // are missing. Two different criterions chosen somewhat randomly
        // are used :
        // - periodic curves : closest to the border.
        // - non-periodic curves : the closest to the left of 2 curves
        //                             modulo sens1 and sens2
        int2d = Intersection.Point(1);
        p2d   = int2d.Value();
        p1    = int2d.ParamOnFirst();
        p2    = int2d.ParamOnSecond();
        if (isper1)
        {
          p1 = recadre(p1, pref1, sens1, first1, last1);
        }
        if (isper2)
        {
          p2 = recadre(p2, pref2, sens2, first2, last2);
        }
        for (int i = 2; i <= nbpt; i++)
        {
          int2d = Intersection.Point(i);
          if (isper1)
          {
            double pp1 = int2d.ParamOnFirst();
            pp1        = recadre(pp1, pref1, sens1, first1, last1);
            if ((std::abs(pp1 - pref1) < std::abs(p1 - pref1)))
            {
              p1  = pp1;
              p2  = int2d.ParamOnSecond();
              p2d = int2d.Value();
            }
            //  Modified by skv - Mon Jun 16 15:51:21 2003 OCC615 Begin
            else if (Check2dDistance && RefP2d.Distance(int2d.Value()) < RefP2d.Distance(p2d))
            {
              double pp2 = int2d.ParamOnSecond();

              if (isper2)
              {
                pp2 = recadre(pp2, pref2, sens2, first2, last2);
              }

              p1  = pp1;
              p2  = pp2;
              p2d = int2d.Value();
            }
            //  Modified by skv - Mon Jun 16 15:51:22 2003 OCC615 End
          }
          else if (isper2)
          {
            double pp2 = int2d.ParamOnSecond();
            pp2        = recadre(pp2, pref2, sens2, first2, last2);
            if ((std::abs(pp2 - pref2) < std::abs(p2 - pref2)))
            {
              p2  = pp2;
              p1  = int2d.ParamOnFirst();
              p2d = int2d.Value();
            }
            //  Modified by skv - Mon Jun 16 15:51:21 2003 OCC615 Begin
            else if (Check2dDistance && RefP2d.Distance(int2d.Value()) < RefP2d.Distance(p2d))
            {
              double pp1 = int2d.ParamOnFirst();

              if (isper1)
              {
                pp1 = recadre(pp1, pref1, sens1, first1, last1);
              }

              p1  = pp1;
              p2  = pp2;
              p2d = int2d.Value();
            }
            //  Modified by skv - Mon Jun 16 15:51:22 2003 OCC615 End
          }
          else if (((int2d.ParamOnFirst() - p1) * sens1 < 0.)
                   && ((int2d.ParamOnSecond() - p2) * sens2 < 0.))
          {
            p1  = int2d.ParamOnFirst();
            p2  = int2d.ParamOnSecond();
            p2d = int2d.Value();
          }
          else if ((std::abs(int2d.ParamOnFirst() - pref1) < std::abs(p1 - pref1))
                   && (std::abs(int2d.ParamOnSecond() - pref2) < std::abs(p2 - pref2)))
          {
            p1  = int2d.ParamOnFirst();
            p2  = int2d.ParamOnSecond();
            p2d = int2d.Value();
          }
          else if (Check2dDistance && RefP2d.Distance(int2d.Value()) < RefP2d.Distance(p2d))
          {
            p1  = int2d.ParamOnFirst();
            p2  = int2d.ParamOnSecond();
            p2d = int2d.Value();
          }
        }
        return true;
      }
      return false;
    }
    else
    {
      return false;
    }
  }
  else
  {
    return false;
  }
}

//=================================================================================================

void ChFi3d_Coefficient(const gp_Vec& V3d,
                        const gp_Vec& D1u,
                        const gp_Vec& D1v,
                        double&       DU,
                        double&       DV)
{
  const double AA    = D1u.SquareMagnitude();
  const double BB    = D1u.Dot(D1v);
  const double CC    = D1v.SquareMagnitude();
  const double DD    = D1u.Dot(V3d);
  const double EE    = D1v.Dot(V3d);
  const double Delta = AA * CC - BB * BB;
  DU                 = (DD * CC - EE * BB) / Delta;
  DV                 = (AA * EE - BB * DD) / Delta;
}

//=======================================================================
// function : ReparamPcurv
// purpose  : Dans le cas ou la pcurve est une BSpline on verifie
//           ses parametres et on la reparametre eventuellement.
//=======================================================================
void ChFi3d_ReparamPcurv(const double Uf, const double Ul, occ::handle<Geom2d_Curve>& Pcurv)
{
  if (Pcurv.IsNull())
  {
    return;
  }
  double                           upcf  = Pcurv->FirstParameter();
  double                           upcl  = Pcurv->LastParameter();
  occ::handle<Geom2d_Curve>        basis = Pcurv;
  occ::handle<Geom2d_TrimmedCurve> trpc  = occ::down_cast<Geom2d_TrimmedCurve>(Pcurv);
  if (!trpc.IsNull())
  {
    basis = trpc->BasisCurve();
  }
  occ::handle<Geom2d_BSplineCurve> pc = occ::down_cast<Geom2d_BSplineCurve>(basis);
  if (pc.IsNull())
  {
    return;
  }
  if (std::abs(upcf - pc->FirstParameter()) > Precision::PConfusion()
      || std::abs(upcl - pc->LastParameter()) > Precision::PConfusion())
  {
    pc->Segment(upcf, upcl);
  }
  if (std::abs(Uf - pc->FirstParameter()) > Precision::PConfusion()
      || std::abs(Ul - pc->LastParameter()) > Precision::PConfusion())
  {
    const NCollection_Array1<gp_Pnt2d>& pol = pc->Poles();
    NCollection_Array1<double>          kn(pc->Knots());
    const NCollection_Array1<int>&      mu  = pc->Multiplicities();
    int                                 deg = pc->Degree();
    BSplCLib::Reparametrize(Uf, Ul, kn);
    pc = new Geom2d_BSplineCurve(pol, kn, mu, deg);
  }
  Pcurv = pc;
}

//=======================================================================
// function : ProjectPCurv
// purpose  : Calculation of the pcurve corresponding to a line of intersection
//           3d. Should be called only in analytic cases.
//=======================================================================
void ChFi3d_ProjectPCurv(const occ::handle<Adaptor3d_Curve>&   HCg,
                         const occ::handle<Adaptor3d_Surface>& HSg,
                         occ::handle<Geom2d_Curve>&            Pcurv,
                         const double                          tol,
                         double&                               tolreached)
{
  if (HSg->GetType() != GeomAbs_BezierSurface && HSg->GetType() != GeomAbs_BSplineSurface)
  {

    ProjLib_ProjectedCurve Projc(HSg, HCg, tol);
    tolreached = Projc.GetTolerance();
    switch (Projc.GetType())
    {
      case GeomAbs_Line: {
        Pcurv = new Geom2d_Line(Projc.Line());
      }
      break;
      case GeomAbs_Circle: {
        Pcurv = new Geom2d_Circle(Projc.Circle());
      }
      break;
      case GeomAbs_Ellipse: {
        Pcurv = new Geom2d_Ellipse(Projc.Ellipse());
      }
      break;
      case GeomAbs_Hyperbola: {
        Pcurv = new Geom2d_Hyperbola(Projc.Hyperbola());
      }
      break;
      case GeomAbs_Parabola: {
        Pcurv = new Geom2d_Parabola(Projc.Parabola());
      }
      break;
      case GeomAbs_BezierCurve: {
        Pcurv = Projc.Bezier();
      }
      break;
      case GeomAbs_BSplineCurve: {
        Pcurv = Projc.BSpline();
      }
      break;
      default:
        throw Standard_NotImplemented("echec approximation de la pcurve ");
    }
  }
}

//=======================================================================
// function : CheckSameParameter
// purpose  : Controls a posteriori that sameparameter worked well
//=======================================================================
bool ChFi3d_CheckSameParameter(const occ::handle<Adaptor3d_Curve>&   C3d,
                               occ::handle<Geom2d_Curve>&            Pcurv,
                               const occ::handle<Adaptor3d_Surface>& S,
                               const double                          tol3d,
                               double&                               tolreached)
{
  tolreached  = 0.;
  double f    = C3d->FirstParameter();
  double l    = C3d->LastParameter();
  int    nbp  = 45;
  double step = 1. / (nbp - 1);
  for (int i = 0; i < nbp; i++)
  {
    double t, u, v;
    t = step * i;
    t = (1 - t) * f + t * l;
    Pcurv->Value(t).Coord(u, v);
    gp_Pnt pS  = S->Value(u, v);
    gp_Pnt pC  = C3d->Value(t);
    double d2  = pS.SquareDistance(pC);
    tolreached = std::max(tolreached, d2);
  }
  tolreached = sqrt(tolreached);
  if (tolreached > tol3d)
  {
    tolreached *= 2.;
    return false;
  }
  tolreached *= 2.;
  tolreached = std::max(tolreached, Precision::Confusion());
  return true;
}

//=======================================================================
// function : SameParameter
// purpose  : Encapsulation of Sameparameter
//=======================================================================
bool ChFi3d_SameParameter(const occ::handle<Adaptor3d_Curve>&   C3d,
                          occ::handle<Geom2d_Curve>&            Pcurv,
                          const occ::handle<Adaptor3d_Surface>& S,
                          const double                          tol3d,
                          double&                               tolreached)
{
  if (ChFi3d_CheckSameParameter(C3d, Pcurv, S, tol3d, tolreached))
  {
    return true;
  }
  Approx_SameParameter sp(C3d, Pcurv, S, tol3d);
  if (sp.IsDone() && !sp.IsSameParameter())
  {
    Pcurv = sp.Curve2d();
  }
  else if (!sp.IsDone() && !sp.IsSameParameter())
  {
    return false;
  }
  tolreached = sp.TolReached();
  return true;
}

//=======================================================================
// function : SameParameter
// purpose  : Encapsulation de Sameparameter
//=======================================================================
bool ChFi3d_SameParameter(const occ::handle<Geom_Curve>&   C3d,
                          occ::handle<Geom2d_Curve>&       Pcurv,
                          const occ::handle<Geom_Surface>& S,
                          const double                     Pardeb,
                          const double                     Parfin,
                          const double                     tol3d,
                          double&                          tolreached)
{
  /*szv:static*/ occ::handle<GeomAdaptor_Surface> hs(new GeomAdaptor_Surface(S));
  /*szv:static*/ occ::handle<GeomAdaptor_Curve>   hc(new GeomAdaptor_Curve(C3d, Pardeb, Parfin));
  return ChFi3d_SameParameter(hc, Pcurv, hs, tol3d, tolreached);
}

//=======================================================================
// function : ComputePCurv
// purpose  : Calculates a straight line in form of BSpline
//           to guarantee the same range and parameters as of the
//           reference 3D curve.
//=======================================================================
void ChFi3d_ComputePCurv(const occ::handle<Adaptor3d_Curve>&   C3d,
                         const gp_Pnt2d&                       UV1,
                         const gp_Pnt2d&                       UV2,
                         occ::handle<Geom2d_Curve>&            Pcurv,
                         const occ::handle<Adaptor3d_Surface>& S,
                         const double                          Pardeb,
                         const double                          Parfin,
                         const double                          tol3d,
                         double&                               tolreached,
                         const bool                            reverse)
{
  ChFi3d_ComputePCurv(UV1, UV2, Pcurv, Pardeb, Parfin, reverse);
  ChFi3d_SameParameter(C3d, Pcurv, S, tol3d, tolreached);
}

//=======================================================================
// function : ComputePCurv
// purpose  : Calculates a straight line in form of BSpline
//           to guarantee the same range and parameters as of the
//           reference 3D curve.
//=======================================================================
void ChFi3d_ComputePCurv(const occ::handle<Geom_Curve>&   C3d,
                         const gp_Pnt2d&                  UV1,
                         const gp_Pnt2d&                  UV2,
                         occ::handle<Geom2d_Curve>&       Pcurv,
                         const occ::handle<Geom_Surface>& S,
                         const double                     Pardeb,
                         const double                     Parfin,
                         const double                     tol3d,
                         double&                          tolreached,
                         const bool                       reverse)
{
  occ::handle<Adaptor3d_Surface> hs(new GeomAdaptor_Surface(S));
  occ::handle<Adaptor3d_Curve>   hc(new GeomAdaptor_Curve(C3d, Pardeb, Parfin));
  ChFi3d_ComputePCurv(hc, UV1, UV2, Pcurv, hs, Pardeb, Parfin, tol3d, tolreached, reverse);
}

//=======================================================================
// function : ComputePCurv
// purpose  : Calculates a straight line in form of BSpline
//           to guarantee the same range.
//=======================================================================
void ChFi3d_ComputePCurv(const gp_Pnt2d&            UV1,
                         const gp_Pnt2d&            UV2,
                         occ::handle<Geom2d_Curve>& Pcurv,
                         const double               Pardeb,
                         const double               Parfin,
                         const bool                 reverse)
{
  const double tol = Precision::PConfusion();
  gp_Pnt2d     p1, p2;
  if (!reverse)
  {
    p1 = UV1;
    p2 = UV2;
  }
  else
  {
    p1 = UV2;
    p2 = UV1;
  }

  if (std::abs(p1.X() - p2.X()) <= tol && std::abs((p2.Y() - p1.Y()) - (Parfin - Pardeb)) <= tol)
  {
    gp_Pnt2d ppp(p1.X(), p1.Y() - Pardeb);
    Pcurv = new Geom2d_Line(ppp, gp::DY2d());
  }
  else if (std::abs(p1.X() - p2.X()) <= tol
           && std::abs((p1.Y() - p2.Y()) - (Parfin - Pardeb)) <= tol)
  {
    gp_Pnt2d ppp(p1.X(), p1.Y() + Pardeb);
    Pcurv = new Geom2d_Line(ppp, gp::DY2d().Reversed());
  }
  else if (std::abs(p1.Y() - p2.Y()) <= tol
           && std::abs((p2.X() - p1.X()) - (Parfin - Pardeb)) <= tol)
  {
    gp_Pnt2d ppp(p1.X() - Pardeb, p1.Y());
    Pcurv = new Geom2d_Line(ppp, gp::DX2d());
  }
  else if (std::abs(p1.Y() - p2.Y()) <= tol
           && std::abs((p1.X() - p2.X()) - (Parfin - Pardeb)) <= tol)
  {
    gp_Pnt2d ppp(p1.X() + Pardeb, p1.Y());
    Pcurv = new Geom2d_Line(ppp, gp::DX2d().Reversed());
  }
  else
  {
    NCollection_Array1<gp_Pnt2d> p(1, 2);
    NCollection_Array1<double>   k(1, 2);
    NCollection_Array1<int>      m(1, 2);
    m.Init(2);
    k(1)  = Pardeb;
    k(2)  = Parfin;
    p(1)  = p1;
    p(2)  = p2;
    Pcurv = new Geom2d_BSplineCurve(p, k, m, 1);
  }
  Pcurv = new Geom2d_TrimmedCurve(Pcurv, Pardeb, Parfin);
}

//=================================================================================================

occ::handle<GeomFill_Boundary> ChFi3d_mkbound(const occ::handle<Adaptor3d_Surface>& Fac,
                                              occ::handle<Geom2d_Curve>&            curv,
                                              const int                             sens1,
                                              const gp_Pnt2d&                       pfac1,
                                              const gp_Vec2d&                       vfac1,
                                              const int                             sens2,
                                              const gp_Pnt2d&                       pfac2,
                                              const gp_Vec2d&                       vfac2,
                                              const double                          t3d,
                                              const double                          ta)
{
  gp_Dir2d v1(vfac1);
  if (sens1 == 1)
  {
    v1.Reverse();
  }
  gp_Dir2d v2(vfac2);
  if (sens2 == 1)
  {
    v2.Reverse();
  }
  curv = ChFi3d_BuildPCurve(Fac, pfac1, v1, pfac2, v2, false);
  return ChFi3d_mkbound(Fac, curv, t3d, ta);
}

//=================================================================================================

occ::handle<GeomFill_Boundary> ChFi3d_mkbound(const occ::handle<Adaptor3d_Surface>& Surf,
                                              occ::handle<Geom2d_Curve>&            curv,
                                              const int                             sens1,
                                              const gp_Pnt2d&                       p1,
                                              gp_Vec&                               v1,
                                              const int                             sens2,
                                              const gp_Pnt2d&                       p2,
                                              gp_Vec&                               v2,
                                              const double                          t3d,
                                              const double                          ta)
{
  if (sens1 == 1)
  {
    v1.Reverse();
  }
  if (sens2 == 1)
  {
    v2.Reverse();
  }
  curv = ChFi3d_BuildPCurve(Surf, p1, v1, p2, v2);
  return ChFi3d_mkbound(Surf, curv, t3d, ta);
}

//=================================================================================================

occ::handle<GeomFill_Boundary> ChFi3d_mkbound(const occ::handle<Geom_Surface>& s,
                                              const gp_Pnt2d&                  p1,
                                              const gp_Pnt2d&                  p2,
                                              const double                     t3d,
                                              const double                     ta,
                                              const bool                       isfreeboundary)
{
  occ::handle<Adaptor3d_Surface> HS = new GeomAdaptor_Surface(s);
  return ChFi3d_mkbound(HS, p1, p2, t3d, ta, isfreeboundary);
}

//=================================================================================================

occ::handle<GeomFill_Boundary> ChFi3d_mkbound(const occ::handle<Adaptor3d_Surface>& HS,
                                              const gp_Pnt2d&                       p1,
                                              const gp_Pnt2d&                       p2,
                                              const double                          t3d,
                                              const double                          ta,
                                              const bool                            isfreeboundary)
{
  NCollection_Array1<gp_Pnt2d> pol(1, 2);
  pol(1)                         = p1;
  pol(2)                         = p2;
  occ::handle<Geom2d_Curve> curv = new Geom2d_BezierCurve(pol);
  return ChFi3d_mkbound(HS, curv, t3d, ta, isfreeboundary);
}

//=================================================================================================

occ::handle<GeomFill_Boundary> ChFi3d_mkbound(const occ::handle<Adaptor3d_Surface>& HS,
                                              const occ::handle<Geom2d_Curve>&      curv,
                                              const double                          t3d,
                                              const double                          ta,
                                              const bool                            isfreeboundary)
{
  occ::handle<Geom2dAdaptor_Curve> HC = new Geom2dAdaptor_Curve(curv);
  Adaptor3d_CurveOnSurface         COnS(HC, HS);
  if (isfreeboundary)
  {
    occ::handle<Adaptor3d_CurveOnSurface> HCOnS = new Adaptor3d_CurveOnSurface(COnS);
    return new GeomFill_SimpleBound(HCOnS, t3d, ta);
  }
  return new GeomFill_BoundWithSurf(COnS, t3d, ta);
}

//=================================================================================================

occ::handle<GeomFill_Boundary> ChFi3d_mkbound(const occ::handle<Adaptor3d_Surface>& Fac,
                                              occ::handle<Geom2d_Curve>&            curv,
                                              const gp_Pnt2d&                       p1,
                                              const gp_Pnt2d&                       p2,
                                              const double                          t3d,
                                              const double                          ta,
                                              const bool                            isfreeboundary)
{
  NCollection_Array1<gp_Pnt2d> pol(1, 2);
  pol(1) = p1;
  pol(2) = p2;
  curv   = new Geom2d_BezierCurve(pol);
  return ChFi3d_mkbound(Fac, curv, t3d, ta, isfreeboundary);
}

//=================================================================================================

occ::handle<Geom2d_Curve> ChFi3d_BuildPCurve(const gp_Pnt2d& p1,
                                             gp_Dir2d&       d1,
                                             const gp_Pnt2d& p2,
                                             gp_Dir2d&       d2,
                                             const bool      redresse)
{
  gp_Vec2d vref(p1, p2);
  gp_Dir2d dref(vref);
  double   mref = vref.Magnitude();
  if (redresse)
  {
    if (d1.Dot(dref) < 0.)
    {
      d1.Reverse();
    }
    if (d2.Dot(dref) > 0.)
    {
      d2.Reverse();
    }
  }
  // On fait une cubique a la mords moi le noeud
  NCollection_Array1<gp_Pnt2d> pol(1, 4);
  pol(1)         = p1;
  pol(4)         = p2;
  double Lambda1 = std::max(std::abs(d2.Dot(d1)), std::abs(dref.Dot(d1)));
  Lambda1        = std::max(0.5 * mref * Lambda1, 1.e-5);
  pol(2)         = gp_Pnt2d(p1.XY() + Lambda1 * d1.XY());
  double Lambda2 = std::max(std::abs(d1.Dot(d2)), std::abs(dref.Dot(d2)));
  Lambda2        = std::max(0.5 * mref * Lambda2, 1.e-5);
  pol(3)         = gp_Pnt2d(p2.XY() + Lambda2 * d2.XY());
  return new Geom2d_BezierCurve(pol);
}

//=================================================================================================

occ::handle<Geom2d_Curve> ChFi3d_BuildPCurve(const occ::handle<Adaptor3d_Surface>& Surf,
                                             const gp_Pnt2d&                       p1,
                                             const gp_Vec2d&                       v1,
                                             const gp_Pnt2d&                       p2,
                                             const gp_Vec2d&                       v2,
                                             const bool                            redresse)
{
  gp_Pnt2d     pp1 = p1, pp2 = p2;
  gp_Vec2d     vv1 = v1, vv2 = v2;
  const double ures    = Surf->UResolution(1.);
  const double vres    = Surf->VResolution(1.);
  const double invures = 1. / ures;
  const double invvres = 1. / vres;
  pp1.SetX(invures * pp1.X());
  pp1.SetY(invvres * pp1.Y());
  pp2.SetX(invures * pp2.X());
  pp2.SetY(invvres * pp2.Y());
  vv1.SetX(invures * vv1.X());
  vv1.SetY(invvres * vv1.Y());
  vv2.SetX(invures * vv2.X());
  vv2.SetY(invvres * vv2.Y());
  gp_Dir2d                        d1(vv1), d2(vv2);
  occ::handle<Geom2d_Curve>       g2dc = ChFi3d_BuildPCurve(pp1, d1, pp2, d2, redresse);
  occ::handle<Geom2d_BezierCurve> pc   = occ::down_cast<Geom2d_BezierCurve>(g2dc);
  const int                       nbp  = pc->NbPoles();
  for (int ip = 1; ip <= nbp; ip++)
  {
    gp_Pnt2d pol = pc->Pole(ip);
    pol.SetX(ures * pol.X());
    pol.SetY(vres * pol.Y());
    pc->SetPole(ip, pol);
  }
  return pc;
}

//=================================================================================================

occ::handle<Geom2d_Curve> ChFi3d_BuildPCurve(const occ::handle<Adaptor3d_Surface>& Surf,
                                             const gp_Pnt2d&                       p1,
                                             const gp_Vec&                         v1,
                                             const gp_Pnt2d&                       p2,
                                             const gp_Vec&                         v2,
                                             const bool                            redresse)
{
  gp_Vec D1u, D1v;
  gp_Pnt PP1, PP2;
  double DU, DV;
  Surf->D1(p1.X(), p1.Y(), PP1, D1u, D1v);
  ChFi3d_Coefficient(v1, D1u, D1v, DU, DV);
  gp_Vec2d vv1(DU, DV);
  Surf->D1(p2.X(), p2.Y(), PP2, D1u, D1v);
  ChFi3d_Coefficient(v2, D1u, D1v, DU, DV);
  gp_Vec2d vv2(DU, DV);
  gp_Vec   Vref(PP1, PP2);
  if (redresse)
  {
    if (Vref.Dot(v1) < 0.)
    {
      vv1.Reverse();
    }
    if (Vref.Dot(v2) > 0.)
    {
      vv2.Reverse();
    }
  }
  return ChFi3d_BuildPCurve(Surf, p1, vv1, p2, vv2, false);
}
//=======================================================================
// function : ComputeArete
// purpose  :
// to fill with s.d. a fillet with pcurves constructed as follows
// firstpoint on S1 -------------edge:curve3d/pcurves--->lastpoint on S1
//  |                                                              |
//  |                                                              |
//  |                                                              |
// edge:curve 3d/pcurves           fillet                         edge
//  |         attention it is necessary to test orientation of the fillet before|
//  |         determining the transitions pcurves/fillet           |
//  |                                                              |
//  \/                                                             \/
// firstpoint sur S2 -------------edge:courbe3d/pcurves--->lastpoint sur S2
//
//=======================================================================
void ChFi3d_ComputeArete(const ChFiDS_CommonPoint&        P1,
                         const gp_Pnt2d&                  UV1,
                         const ChFiDS_CommonPoint&        P2,
                         const gp_Pnt2d&                  UV2,
                         const occ::handle<Geom_Surface>& Surf,
                         occ::handle<Geom_Curve>&         C3d,
                         occ::handle<Geom2d_Curve>&       Pcurv,
                         double&                          Pardeb,
                         double&                          Parfin,
                         const double                     tol3d,
                         const double                     tol2d,
                         double&                          tolreached,
                         const int                        IFlag)
// IFlag=0 pcurve et courbe 3d
// IFlag>0 pcurve (parametrage impose si IFlag=2)
{
  /*szv:static*/ occ::handle<GeomAdaptor_Surface> hs(new GeomAdaptor_Surface());
  /*szv:static*/ occ::handle<GeomAdaptor_Curve>   hc(new GeomAdaptor_Curve());

  tolreached = tol3d;

  if (std::abs(UV1.X() - UV2.X()) <= tol2d)
  {
    if (IFlag == 0)
    {
      Pardeb = UV1.Y();
      Parfin = UV2.Y();
      C3d    = Surf->UIso(UV1.X());
      if (Pardeb > Parfin)
      {
        Pardeb = C3d->ReversedParameter(Pardeb);
        Parfin = C3d->ReversedParameter(Parfin);
        C3d->Reverse();
      }
      occ::handle<Geom_TrimmedCurve> tc = occ::down_cast<Geom_TrimmedCurve>(C3d);
      if (!tc.IsNull())
      {
        C3d = tc->BasisCurve();
        if (C3d->IsPeriodic())
        {
          ElCLib::AdjustPeriodic(C3d->FirstParameter(),
                                 C3d->LastParameter(),
                                 tol2d,
                                 Pardeb,
                                 Parfin);
        }
      }
    }
    if (IFlag != 1)
    {
      hs->Load(Surf);
      hc->Load(C3d, Pardeb, Parfin);
      const occ::handle<Adaptor3d_Curve>& aHCurve = hc; // to avoid ambiguity
      ChFi3d_ComputePCurv(aHCurve, UV1, UV2, Pcurv, hs, Pardeb, Parfin, tol3d, tolreached, false);
    }
    else
    {
      Pcurv = new Geom2d_Line(UV1, gp_Vec2d(UV1, UV2));
    }
  }
  else if (std::abs(UV1.Y() - UV2.Y()) <= tol2d)
  {
    // iso v
    if (IFlag == 0)
    {
      Pardeb = UV1.X();
      Parfin = UV2.X();
      C3d    = Surf->VIso(UV1.Y());
      if (Pardeb > Parfin)
      {
        Pardeb = C3d->ReversedParameter(Pardeb);
        Parfin = C3d->ReversedParameter(Parfin);
        C3d->Reverse();
      }
      occ::handle<Geom_TrimmedCurve> tc = occ::down_cast<Geom_TrimmedCurve>(C3d);
      if (!tc.IsNull())
      {
        C3d = tc->BasisCurve();
        if (C3d->IsPeriodic())
        {
          ElCLib::AdjustPeriodic(C3d->FirstParameter(),
                                 C3d->LastParameter(),
                                 tol2d,
                                 Pardeb,
                                 Parfin);
        }
      }
    }
    if (IFlag != 1)
    {
      hs->Load(Surf);
      hc->Load(C3d, Pardeb, Parfin);
      const occ::handle<Adaptor3d_Curve>& aHCurve = hc; // to avoid ambiguity
      ChFi3d_ComputePCurv(aHCurve, UV1, UV2, Pcurv, hs, Pardeb, Parfin, tol3d, tolreached, false);
    }
    else
    {
      Pcurv = new Geom2d_Line(UV1, gp_Vec2d(UV1, UV2));
    }
  }
  else if (IFlag == 0)
  {

    if (P1.IsVertex() || P2.IsVertex() || !P1.IsOnArc() || !P2.IsOnArc())
    {
      // A straight line is constructed to avoid
      // arc and tangent.
      NCollection_Array1<gp_Pnt2d> qoles(1, 2);
      qoles(1) = UV1;
      qoles(2) = UV2;
      Pcurv    = new Geom2d_BezierCurve(qoles);
    }
    else
    {
      BRepAdaptor_Curve C1(P1.Arc());
      gp_Pnt            Pp;
      gp_Vec            Vv1;
      C1.D1(P1.ParameterOnArc(), Pp, Vv1);
      C1.Initialize(P2.Arc());
      gp_Vec Vv2;
      C1.D1(P2.ParameterOnArc(), Pp, Vv2);
      hs->Load(Surf);
      Pcurv = ChFi3d_BuildPCurve(hs, UV1, Vv1, UV2, Vv2, true);
      // There are some cases when PCurve constructed in this way
      // leaves the surface, in particular if it results from an
      // extension. A posteriori checking is required and if
      // the curve leaves the surface it is replaced by straight line UV1 UV2
      // non regarding the tangency with neighboring arcs!
      Bnd_Box2d bs;
      double    umin, umax, vmin, vmax;
      Surf->Bounds(umin, umax, vmin, vmax);
      bs.Update(umin, vmin, umax, vmax);
      bs.SetGap(Precision::PConfusion());
      bool aIN = true;
      for (int ii = 1; ii <= 4 && aIN; ii++)
      {
        if (bs.IsOut(occ::down_cast<Geom2d_BezierCurve>(Pcurv)->Pole(ii)))
        {
          aIN = false;
          NCollection_Array1<gp_Pnt2d> qoles(1, 2);
          qoles(1) = UV1;
          qoles(2) = UV2;
          Pcurv    = new Geom2d_BezierCurve(qoles);
        }
      }
    }
    Geom2dAdaptor_Curve              AC(Pcurv);
    occ::handle<Geom2dAdaptor_Curve> AHC = new Geom2dAdaptor_Curve(AC);
    GeomAdaptor_Surface              AS(Surf);
    occ::handle<GeomAdaptor_Surface> AHS = new GeomAdaptor_Surface(AS);
    Adaptor3d_CurveOnSurface         Cs(AHC, AHS);
    Pardeb = Cs.FirstParameter();
    Parfin = Cs.LastParameter();
    double avtol;
    GeomLib::BuildCurve3d(tol3d, Cs, Pardeb, Parfin, C3d, tolreached, avtol);
  }
  else
  {
    hs->Load(Surf);
    hc->Load(C3d, Pardeb, Parfin);
    ChFi3d_ProjectPCurv(hc, hs, Pcurv, tol3d, tolreached);
    gp_Pnt2d p2d = Pcurv->Value(Pardeb);
    if (!UV1.IsEqual(p2d, Precision::PConfusion()))
    {
      gp_Vec2d v2d(p2d, UV1);
      Pcurv->Translate(v2d);
    }
  }
}

//=================================================================================================

occ::handle<TopOpeBRepDS_SurfaceCurveInterference> ChFi3d_FilCurveInDS(
  const int                        Icurv,
  const int                        Isurf,
  const occ::handle<Geom2d_Curve>& Pcurv,
  const TopAbs_Orientation         Et)
{
  occ::handle<TopOpeBRepDS_SurfaceCurveInterference> SC1;
  SC1 = new TopOpeBRepDS_SurfaceCurveInterference(TopOpeBRepDS_Transition(Et),
                                                  TopOpeBRepDS_SURFACE,
                                                  Isurf,
                                                  TopOpeBRepDS_CURVE,
                                                  Icurv,
                                                  Pcurv);
  return SC1;
}

//=================================================================================================

TopAbs_Orientation ChFi3d_TrsfTrans(const IntSurf_TypeTrans T1)
{
  switch (T1)
  {
    case IntSurf_In:
      return TopAbs_FORWARD;
    case IntSurf_Out:
      return TopAbs_REVERSED;
    default:
      break;
  }
  return TopAbs_INTERNAL;
}

//=======================================================================
// function : FilCommonPoint
// purpose  : Loading of the common point
//           management of the case when it happens on already existing vertex.
//=======================================================================
Standard_EXPORT void ChFi3d_FilCommonPoint(const BRepBlend_Extremity& SP,
                                           const IntSurf_TypeTrans    TransLine,
                                           const bool                 Start,
                                           ChFiDS_CommonPoint&        CP,
                                           const double               Tol)
{
  //  BRep_Tool Outil;
  double Dist, maxtol = std::max(Tol, CP.Tolerance());

  CP.SetPoint(SP.Value()); // One starts with the point and the vector
  if (SP.HasTangent())
  {
    if (Start)
    {
      CP.SetVector(SP.Tangent().Reversed()); // The tangent is oriented to the exit
    }
    else
    {
      CP.SetVector(SP.Tangent());
    }
  }

  CP.SetParameter(SP.ParameterOnGuide()); // and the parameter of the spine

  if (SP.IsVertex())
  { // the Vertex is loaded if required
    // (inside of a face)
    TopoDS_Vertex V = occ::down_cast<BRepTopAdaptor_HVertex>(SP.Vertex())->Vertex();

    CP.SetVertex(V);
    Dist = (SP.Value()).Distance(BRep_Tool::Pnt(V));
    //// modified by jgv, 18.09.02 for OCC571 ////
    // maxtol += Dist;
    maxtol = std::max(Dist, maxtol);
    //////////////////////////////////////////////
    CP.SetPoint(BRep_Tool::Pnt(V));

    // the sequence of arcs the information is known by thee vertex (ancestor)
    // in this case the transitions are not computed, it is done by this program
  }

  if (SP.NbPointOnRst() != 0)
  { //  An arc, and/or a vertex is loaded

    const BRepBlend_PointOnRst&      PR   = SP.PointOnRst(1);
    occ::handle<BRepAdaptor_Curve2d> Harc = occ::down_cast<BRepAdaptor_Curve2d>(PR.Arc());
    if (!Harc.IsNull())
    {

      double      DistF, DistL, LeParamAmoi;
      int         Index_min;
      TopoDS_Edge E = Harc->Edge();

      TopoDS_Vertex V[2];
      TopExp::Vertices(E, V[0], V[1]);

      DistF = (SP.Value()).Distance(BRep_Tool::Pnt(V[0]));
      DistL = (SP.Value()).Distance(BRep_Tool::Pnt(V[1]));
      if (DistF < DistL)
      {
        Index_min = 0;
        Dist      = DistF;
      }
      else
      {
        Index_min = 1;
        Dist      = DistL;
      }

      if (Dist <= maxtol + BRep_Tool::Tolerance(V[Index_min]))
      {
        // a preexisting vertex has been met
        CP.SetVertex(V[Index_min]); // the old vertex is loaded
        CP.SetPoint(BRep_Tool::Pnt(V[Index_min]));
        maxtol = std::max(BRep_Tool::Tolerance(V[Index_min]), maxtol);
        //// modified by jgv, 18.09.02 for OCC571 ////
        // maxtol += Dist;
        maxtol = std::max(Dist, maxtol);
        //////////////////////////////////////////////
        LeParamAmoi = BRep_Tool::Parameter(V[Index_min], E);
      }
      else
      { // Creation of an arc only
        maxtol      = std::max(BRep_Tool::Tolerance(E), maxtol);
        maxtol      = std::max(SP.Tolerance(), maxtol);
        LeParamAmoi = PR.ParameterOnArc();
      }

      // Definition of the arc
      TopAbs_Orientation Tr;
      TopAbs_Orientation Or = E.Orientation();
      if (Start)
      {
        Tr = TopAbs::Reverse(TopAbs::Compose(ChFi3d_TrsfTrans(TransLine), Or));
      }
      else
      {
        Tr = TopAbs::Compose(ChFi3d_TrsfTrans(TransLine), Or);
      }
      CP.SetArc(maxtol, E, LeParamAmoi, Tr);
    }
  }
  CP.SetTolerance(maxtol); // Finally, the tolerance.
}

//=================================================================================================

int ChFi3d_SolidIndex(const occ::handle<ChFiDS_Spine>& sp,
                      TopOpeBRepDS_DataStructure&      DStr,
                      ChFiDS_Map&                      MapESo,
                      ChFiDS_Map&                      MapESh)
{
  if (sp.IsNull() || sp->NbEdges() == 0)
  {
    throw Standard_Failure("SolidIndex : Spine incomplete");
  }
  TopoDS_Shape edref = sp->Edges(1);
  TopoDS_Shape shellousolid;
  if (!MapESo(edref).IsEmpty())
  {
    shellousolid = MapESo(edref).First();
  }
  else
  {
    shellousolid = MapESh(edref).First();
  }
  const int solidindex = DStr.AddShape(shellousolid);
  return solidindex;
}

//=================================================================================================

int ChFi3d_IndexPointInDS(const ChFiDS_CommonPoint& P1, TopOpeBRepDS_DataStructure& DStr)
{
  if (P1.IsVertex())
  {
    // --------------------------------->  !*!*!*
    // Attention : it is necessary ti implement a mechanism
    // controlling tolerance.
    BRep_Builder B;
    B.UpdateVertex(P1.Vertex(), P1.Point(), P1.Tolerance());
    return DStr.AddShape(P1.Vertex());
  }
  return DStr.AddPoint(TopOpeBRepDS_Point(P1.Point(), P1.Tolerance()));
}

//=================================================================================================

occ::handle<TopOpeBRepDS_CurvePointInterference> ChFi3d_FilPointInDS(const TopAbs_Orientation Et,
                                                                     const int                Ic,
                                                                     const int                Ip,
                                                                     const double             Par,
                                                                     const bool IsVertex)
{
  occ::handle<TopOpeBRepDS_CurvePointInterference> CP1;
  if (IsVertex)
  {
    CP1 = new TopOpeBRepDS_CurvePointInterference(TopOpeBRepDS_Transition(Et),
                                                  TopOpeBRepDS_CURVE,
                                                  Ic,
                                                  TopOpeBRepDS_VERTEX,
                                                  Ip,
                                                  Par);
  }
  else
  {
    CP1 = new TopOpeBRepDS_CurvePointInterference(TopOpeBRepDS_Transition(Et),
                                                  TopOpeBRepDS_CURVE,
                                                  Ic,
                                                  TopOpeBRepDS_POINT,
                                                  Ip,
                                                  Par);
  }
  return CP1;
}

//=================================================================================================

occ::handle<TopOpeBRepDS_CurvePointInterference> ChFi3d_FilVertexInDS(const TopAbs_Orientation Et,
                                                                      const int                Ic,
                                                                      const int                Ip,
                                                                      const double             Par)
{

  occ::handle<TopOpeBRepDS_CurvePointInterference> CP1 =
    new TopOpeBRepDS_CurvePointInterference(TopOpeBRepDS_Transition(Et),
                                            TopOpeBRepDS_CURVE,
                                            Ic,
                                            TopOpeBRepDS_VERTEX,
                                            Ip,
                                            Par);
  return CP1;
}

//=======================================================================
// function : Orientation
// purpose  : returns the orientation of the interference (the first found
//           in the list).
//=======================================================================

static bool ChFi3d_Orientation(const NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& LI,
                               const int           igros,
                               const int           ipetit,
                               TopAbs_Orientation& Or,
                               const bool          isvertex = false,
                               const bool          aprendre = false)
{
  // In case, when it is necessary to insert a point/vertex, it should be
  // known if this is a point or a vertex, because their index can be the same.
  TopOpeBRepDS_Kind typepetit;
  if (isvertex)
  {
    typepetit = TopOpeBRepDS_VERTEX;
  }
  else
  {
    typepetit = TopOpeBRepDS_POINT;
  }
  NCollection_List<occ::handle<TopOpeBRepDS_Interference>>::Iterator itLI(LI);
  for (; itLI.More(); itLI.Next())
  {
    const occ::handle<TopOpeBRepDS_Interference>& cur = itLI.Value();
    TopOpeBRepDS_Kind                             GK;
    TopOpeBRepDS_Kind                             SK;
    int                                           S;
    int                                           G;
    cur->GKGSKS(GK, G, SK, S);
    if (aprendre)
    {
      if (S == igros && G == ipetit && GK == typepetit)
      {
        Or = cur->Transition().Orientation(TopAbs_IN);
        return true;
      }
    }
    else
    {
      if (S == igros && G == ipetit)
      {
        Or = cur->Transition().Orientation(TopAbs_IN);
        return true;
      }
    }
  }
  return false;
}

//=======================================================================
// function : Contains
// purpose  : Check if the interference does not already exist.
//====================================================================

static bool ChFi3d_Contains(const NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& LI,
                            const int                                                       igros,
                            const int                                                       ipetit,
                            const bool isvertex = false,
                            const bool aprendre = false)
{
  TopAbs_Orientation bidOr;
  return ChFi3d_Orientation(LI, igros, ipetit, bidOr, isvertex, aprendre);
}

//=================================================================================================

static void QueryAddVertexInEdge(NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& LI,
                                 const int                                                 IC,
                                 const int                                                 IV,
                                 const double                                              par,
                                 const TopAbs_Orientation                                  Or)
{
  NCollection_List<occ::handle<TopOpeBRepDS_Interference>>::Iterator it(LI);
  for (; it.More(); it.Next())
  {
    const occ::handle<TopOpeBRepDS_Interference>&    cur = it.Value();
    occ::handle<TopOpeBRepDS_CurvePointInterference> cpi(
      occ::down_cast<TopOpeBRepDS_CurvePointInterference>(cur));
    if (!cpi.IsNull())
    {
      int                newIV  = cpi->Geometry();
      TopOpeBRepDS_Kind  kv     = cpi->GeometryType();
      TopAbs_Orientation newOr  = cpi->Transition().Orientation(TopAbs_IN);
      double             newpar = cpi->Parameter();
      if (IV == newIV && kv == TopOpeBRepDS_VERTEX && Or == newOr
          && std::abs(par - newpar) < 1.e-10)
      {
        return;
      }
    }
  }
  occ::handle<TopOpeBRepDS_CurvePointInterference> interf = ChFi3d_FilVertexInDS(Or, IC, IV, par);
  LI.Append(interf);
}

//=================================================================================================

static void CutEdge(const TopoDS_Vertex&                V,
                    const occ::handle<ChFiDS_SurfData>& SD,
                    TopOpeBRepDS_DataStructure&         DStr,
                    const bool,
                    const int ons)
{
  if (!SD->IsOnCurve(ons))
  {
    return;
  }
  int                                                       IC = SD->IndexOfC(ons);
  int                                                       IV = DStr.AddShape(V);
  NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& LI = DStr.ChangeShapeInterferences(IC);
  TopoDS_Edge                                               E  = TopoDS::Edge(DStr.Shape(IC));
  E.Orientation(TopAbs_FORWARD);
  TopExp_Explorer ex;

  // process them checking that it has not been done already.
  for (ex.Init(E, TopAbs_VERTEX); ex.More(); ex.Next())
  {
    const TopoDS_Vertex& vv = TopoDS::Vertex(ex.Current());
    if (vv.IsSame(V))
    {
      TopAbs_Orientation Or  = TopAbs::Reverse(vv.Orientation());
      double             par = BRep_Tool::Parameter(vv, E);
      QueryAddVertexInEdge(LI, IC, IV, par, Or);
    }
  }
}

//=======================================================================
// function : findIndexPoint
// purpose  : returns in <ipon> index of point bounding a courve interfering
//           with <Fd> and coinciding with last common point on <OnS> face
//=======================================================================
static bool findIndexPoint(const TopOpeBRepDS_DataStructure&   DStr,
                           const occ::handle<ChFiDS_SurfData>& Fd,
                           const int                           OnS,
                           int&                                ipoin)
{
  ipoin    = 0;
  gp_Pnt P = Fd->Vertex(false, OnS).Point();

  NCollection_List<occ::handle<TopOpeBRepDS_Interference>>::Iterator SCIIt, CPIIt;

  SCIIt.Initialize(DStr.SurfaceInterferences(Fd->Surf()));
  for (; SCIIt.More(); SCIIt.Next())
  {
    occ::handle<TopOpeBRepDS_SurfaceCurveInterference> SCI =
      occ::down_cast<TopOpeBRepDS_SurfaceCurveInterference>(SCIIt.Value());
    if (SCI.IsNull())
    {
      continue;
    }
    CPIIt.Initialize(DStr.CurveInterferences(SCI->Geometry()));
    for (; CPIIt.More(); CPIIt.Next())
    {
      occ::handle<TopOpeBRepDS_CurvePointInterference> CPI =
        occ::down_cast<TopOpeBRepDS_CurvePointInterference>(CPIIt.Value());
      if (CPI.IsNull())
      {
        continue;
      }
      int                iPoint = CPI->Geometry();
      TopOpeBRepDS_Point tp     = DStr.Point(iPoint);
      if (P.IsEqual(tp.Point(), tp.Tolerance()))
      {
        ipoin = iPoint;
        return true;
      }
    }
  }
  return false;
}

//=================================================================================================

static bool ChFi3d_FilCliffSideInDS(TopOpeBRepDS_DataStructure&    theDStr,
                                    const ChFiDS_Map&              theEFMap,
                                    const int                      theIsurf,
                                    const int                      theIshape,
                                    const ChFiDS_FaceInterference& theFi,
                                    const TopAbs_Orientation       theTrafil,
                                    const int                      theIpoinStart,
                                    const bool                     theIsVtxStart,
                                    const int                      theIpoinEnd,
                                    const bool                     theIsVtxEnd,
                                    const double                   theTol3d)
{
  const int aIcFil = theFi.LineIndex();
  if (aIcFil == 0 || theIshape <= 0)
  {
    return false;
  }
  const occ::handle<Geom_Curve>& aC3d = theDStr.Curve(aIcFil).Curve();
  if (aC3d.IsNull())
  {
    return false;
  }

  const double aPStart = theFi.FirstParameter();
  const double aPEnd   = theFi.LastParameter();
  const double aPMin   = std::min(aPStart, aPEnd);
  const double aPMax   = std::max(aPStart, aPEnd);
  if (aPMax - aPMin <= 10.0 * theTol3d)
  {
    return false;
  }

  const TopoDS_Face aFSup = TopoDS::Face(theDStr.Shape(theIshape));
  GeomAdaptor_Curve aC3dAd(aC3d, aPMin, aPMax);

  struct CliffOverlapSeg
  {
    double        T0 = 0.0;
    double        T1 = 0.0;
    TopoDS_Edge   Edge;
    TopoDS_Face   AdjFace;
    TopoDS_Vertex V0;
    TopoDS_Vertex V1;
    bool          IsOverlap = false;
  };

  auto projectPtOnC3d = [&](const gp_Pnt& thePt, double& theU, double& theDist) -> bool {
    Extrema_ExtPC aExt(thePt, aC3dAd);
    if (!aExt.IsDone() || aExt.NbExt() == 0)
    {
      return false;
    }
    int    aBest  = 0;
    double aMinSq = RealLast();
    for (int k = 1; k <= aExt.NbExt(); ++k)
    {
      if (aExt.SquareDistance(k) < aMinSq)
      {
        aMinSq = aExt.SquareDistance(k);
        aBest  = k;
      }
    }
    if (aBest == 0)
    {
      return false;
    }
    theU    = aExt.Point(aBest).Parameter();
    theDist = std::sqrt(aMinSq);
    return true;
  };

  auto projectPtOnEdge = [&](const gp_Pnt& thePt, const TopoDS_Edge& theE, double& theU, double& theDist) -> bool {
    BRepAdaptor_Curve aBC(theE);
    Extrema_ExtPC     aExt(thePt, aBC);
    if (!aExt.IsDone() || aExt.NbExt() == 0)
    {
      return false;
    }
    int    aBest  = 0;
    double aMinSq = RealLast();
    for (int k = 1; k <= aExt.NbExt(); ++k)
    {
      if (aExt.SquareDistance(k) < aMinSq)
      {
        aMinSq = aExt.SquareDistance(k);
        aBest  = k;
      }
    }
    if (aBest == 0)
    {
      return false;
    }
    theU    = aExt.Point(aBest).Parameter();
    theDist = std::sqrt(aMinSq);
    return true;
  };

  std::vector<CliffOverlapSeg> aOverlaps;
  for (TopExp_Explorer aExE(aFSup, TopAbs_EDGE); aExE.More(); aExE.Next())
  {
    const TopoDS_Edge aEFwd = TopoDS::Edge(aExE.Current().Oriented(TopAbs_FORWARD));
    if (BRep_Tool::Degenerated(aEFwd))
    {
      continue;
    }
    TopoDS_Vertex aVf, aVl;
    TopExp::Vertices(aEFwd, aVf, aVl);
    if (aVf.IsNull() || aVl.IsNull())
    {
      continue;
    }

    const double aTolE = std::max(10.0 * theTol3d, BRep_Tool::Tolerance(aEFwd));
    double       aUf = 0.0, aDf = 0.0, aUl = 0.0, aDl = 0.0;
    if (!projectPtOnC3d(BRep_Tool::Pnt(aVf), aUf, aDf)
        || !projectPtOnC3d(BRep_Tool::Pnt(aVl), aUl, aDl))
    {
      continue;
    }
    if (aDf > std::max(aTolE, BRep_Tool::Tolerance(aVf))
        || aDl > std::max(aTolE, BRep_Tool::Tolerance(aVl)))
    {
      continue;
    }

    const double aTa = std::max(aPMin, std::min(aUf, aUl));
    const double aTb = std::min(aPMax, std::max(aUf, aUl));
    if (aTb - aTa <= 10.0 * theTol3d)
    {
      continue;
    }

    // Verify midpoint collinearity on aEFwd
    const gp_Pnt aPMid = aC3d->Value(0.5 * (aTa + aTb));
    double       aUmid = 0.0, aDmid = 0.0;
    if (!projectPtOnEdge(aPMid, aEFwd, aUmid, aDmid) || aDmid > aTolE)
    {
      continue;
    }

    // Find outer adjacent face across aEFwd
    TopoDS_Face aFAdj;
    if (theEFMap.Contains(aEFwd))
    {
      for (NCollection_List<TopoDS_Shape>::Iterator aIt(theEFMap(aEFwd)); aIt.More(); aIt.Next())
      {
        const TopoDS_Face& aCand = TopoDS::Face(aIt.Value());
        if (!aCand.IsSame(aFSup))
        {
          aFAdj = aCand;
          break;
        }
      }
    }
    if (aFAdj.IsNull())
    {
      continue;
    }

    CliffOverlapSeg aSeg;
    aSeg.T0        = aTa;
    aSeg.T1        = aTb;
    aSeg.Edge      = aEFwd;
    aSeg.AdjFace   = aFAdj;
    aSeg.IsOverlap = true;
    if (std::abs(aTa - aUf) <= 10.0 * theTol3d)
    {
      aSeg.V0 = aVf;
    }
    else if (std::abs(aTa - aUl) <= 10.0 * theTol3d)
    {
      aSeg.V0 = aVl;
    }
    if (std::abs(aTb - aUf) <= 10.0 * theTol3d)
    {
      aSeg.V1 = aVf;
    }
    else if (std::abs(aTb - aUl) <= 10.0 * theTol3d)
    {
      aSeg.V1 = aVl;
    }
    aOverlaps.push_back(aSeg);
  }

  if (aOverlaps.empty())
  {
    return false;
  }

  std::sort(aOverlaps.begin(),
            aOverlaps.end(),
            [](const CliffOverlapSeg& a, const CliffOverlapSeg& b) { return a.T0 < b.T0; });

  // Build full ordered partition of [aPMin, aPMax]
  std::vector<CliffOverlapSeg> aParts;
  double                       aCur = aPMin;
  TopoDS_Vertex                aCurV;
  for (const CliffOverlapSeg& aOv : aOverlaps)
  {
    if (aOv.T0 > aCur + 10.0 * theTol3d)
    {
      CliffOverlapSeg aInt;
      aInt.T0        = aCur;
      aInt.T1        = aOv.T0;
      aInt.V0        = aCurV;
      aInt.V1        = aOv.V0;
      aInt.IsOverlap = false;
      aParts.push_back(aInt);
    }
    aParts.push_back(aOv);
    aCur  = aOv.T1;
    aCurV = aOv.V1;
  }
  if (aPMax > aCur + 10.0 * theTol3d)
  {
    CliffOverlapSeg aInt;
    aInt.T0        = aCur;
    aInt.T1        = aPMax;
    aInt.V0        = aCurV;
    aInt.IsOverlap = false;
    aParts.push_back(aInt);
  }

  const double aBaseTolC = theDStr.Curve(aIcFil).Tolerance();
  const bool   aFlipped  = (aPStart > aPEnd);

  auto resolveEndPoint = [&](const double         theT,
                             const TopoDS_Vertex& theV,
                             int&                 theIPt,
                             bool&                theIsVtx) {
    if (std::abs(theT - aPStart) <= 10.0 * theTol3d)
    {
      theIPt   = theIpoinStart;
      theIsVtx = theIsVtxStart;
    }
    else if (std::abs(theT - aPEnd) <= 10.0 * theTol3d)
    {
      theIPt   = theIpoinEnd;
      theIsVtx = theIsVtxEnd;
    }
    else if (!theV.IsNull())
    {
      theIPt   = theDStr.AddShape(theV);
      theIsVtx = true;
    }
    else
    {
      TopOpeBRepDS_Point aPt(aC3d->Value(theT), theTol3d);
      theIPt   = theDStr.AddPoint(aPt);
      theIsVtx = false;
    }
  };

  for (const CliffOverlapSeg& aSeg : aParts)
  {
    occ::handle<Geom_TrimmedCurve> aSubC3d = new Geom_TrimmedCurve(aC3d, aSeg.T0, aSeg.T1);
    const int aIsub = theDStr.AddCurve(TopOpeBRepDS_Curve(aSubC3d, aBaseTolC));

    occ::handle<Geom2d_Curve> aSubPCSurf =
      new Geom2d_TrimmedCurve(theFi.PCurveOnSurf(), aSeg.T0, aSeg.T1);
    theDStr.ChangeSurfaceInterferences(theIsurf).Append(
      ChFi3d_FilCurveInDS(aIsub, theIsurf, aSubPCSurf, theTrafil));

    int  aIPt0 = 0, aIPt1 = 0;
    bool aIsV0 = false, aIsV1 = false;
    resolveEndPoint(aSeg.T0, aSeg.V0, aIPt0, aIsV0);
    resolveEndPoint(aSeg.T1, aSeg.V1, aIPt1, aIsV1);

    theDStr.ChangeCurveInterferences(aIsub).Append(
      ChFi3d_FilPointInDS(aFlipped ? TopAbs_REVERSED : TopAbs_FORWARD, aIsub, aIPt0, aSeg.T0, aIsV0));
    theDStr.ChangeCurveInterferences(aIsub).Append(
      ChFi3d_FilPointInDS(aFlipped ? TopAbs_FORWARD : TopAbs_REVERSED, aIsub, aIPt1, aSeg.T1, aIsV1));

    if (!aSeg.IsOverlap)
    {
      occ::handle<Geom2d_Curve> aSubPCFace =
        new Geom2d_TrimmedCurve(theFi.PCurveOnFace(), aSeg.T0, aSeg.T1);
      theDStr.ChangeShapeInterferences(theIshape).Append(
        ChFi3d_FilCurveInDS(aIsub, theIshape, aSubPCFace, theFi.Transition()));
    }
    else
    {
      TopoDS_Face aFAdjFwd = aSeg.AdjFace;
      aFAdjFwd.Orientation(TopAbs_FORWARD);

      TopAbs_Orientation aOriInAdj = TopAbs_FORWARD;
      for (TopExp_Explorer aExA(aFAdjFwd, TopAbs_EDGE); aExA.More(); aExA.Next())
      {
        if (aSeg.Edge.IsSame(aExA.Current()))
        {
          aOriInAdj = aExA.Current().Orientation();
          break;
        }
      }

      double                    aEf = 0.0, aEl = 0.0;
      occ::handle<Geom2d_Curve> aHcAdj =
        BRep_Tool::CurveOnSurface(aSeg.Edge, aFAdjFwd, aEf, aEl);
      if (!aHcAdj.IsNull())
      {
        double aUe0 = aEf, aDe0 = 0.0, aUe1 = aEl, aDe1 = 0.0;
        projectPtOnEdge(aSubC3d->Value(aSeg.T0), aSeg.Edge, aUe0, aDe0);
        projectPtOnEdge(aSubC3d->Value(aSeg.T1), aSeg.Edge, aUe1, aDe1);

        occ::handle<Geom2d_Curve> aSubPCAdj;
        double                    aTolAdj = theTol3d;
        ChFi3d_ComputePCurv(aSubC3d,
                            aHcAdj->Value(aUe0),
                            aHcAdj->Value(aUe1),
                            aSubPCAdj,
                            BRep_Tool::Surface(aFAdjFwd),
                            aSeg.T0,
                            aSeg.T1,
                            theTol3d,
                            aTolAdj);
        theDStr.ChangeCurve(aIsub).Tolerance(
          std::max(theDStr.Curve(aIsub).Tolerance(), aTolAdj));

        const gp_Vec      aDc = aSubC3d->DN(0.5 * (aSeg.T0 + aSeg.T1), 1);
        BRepAdaptor_Curve aBe(aSeg.Edge);
        const gp_Vec      aDe = aBe.DN(0.5 * (aUe0 + aUe1), 1);
        const TopAbs_Orientation aEtAdj =
          (aDc.Dot(aDe) > 0.0) ? aOriInAdj : TopAbs::Reverse(aOriInAdj);

        const int aIAdj = theDStr.AddShape(aFAdjFwd);
        theDStr.ChangeShapeInterferences(aIAdj).Append(
          ChFi3d_FilCurveInDS(aIsub, aIAdj, aSubPCAdj, aEtAdj));

        // Cut the overlapped portion out of aSeg.Edge in DStr.
        const int aIEb = theDStr.AddShape(aSeg.Edge);
        NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& aLI =
          theDStr.ChangeShapeInterferences(aIEb);
        for (TopExp_Explorer aExV(aSeg.Edge, TopAbs_VERTEX); aExV.More(); aExV.Next())
        {
          const TopoDS_Vertex& aVv   = TopoDS::Vertex(aExV.Current());
          const gp_Pnt         aPv   = BRep_Tool::Pnt(aVv);
          const double         aTv   = std::max(10.0 * theTol3d, BRep_Tool::Tolerance(aVv));
          if (aPv.Distance(aSubC3d->Value(aSeg.T0)) <= aTv
              || aPv.Distance(aSubC3d->Value(aSeg.T1)) <= aTv)
          {
            const TopAbs_Orientation aOrCut = TopAbs::Reverse(aVv.Orientation());
            const double             aParV  = BRep_Tool::Parameter(aVv, aSeg.Edge);
            QueryAddVertexInEdge(aLI, aIEb, theDStr.AddShape(aVv), aParV, aOrCut);
          }
        }
        // If either endpoint falls strictly inside aSeg.Edge, add interior cut point.
        if (aUe0 > aEf + Precision::PConfusion() && aUe0 < aEl - Precision::PConfusion())
        {
          const TopAbs_Orientation aOrCut = (aUe1 > aUe0) ? TopAbs_REVERSED : TopAbs_FORWARD;
          aLI.Append(ChFi3d_FilPointInDS(aOrCut, aIEb, aIPt0, aUe0, aIsV0));
        }
        if (aUe1 > aEf + Precision::PConfusion() && aUe1 < aEl - Precision::PConfusion())
        {
          const TopAbs_Orientation aOrCut = (aUe0 < aUe1) ? TopAbs_FORWARD : TopAbs_REVERSED;
          aLI.Append(ChFi3d_FilPointInDS(aOrCut, aIEb, aIPt1, aUe1, aIsV1));
        }
      }
    }
  }

  return true;
}

//=================================================================================================
// Phase 2: Multi-span staircase & upward side-wall/step-riser extension trimming (ov_notch)
//=================================================================================================

static bool ChFi3d_FilCliffNotchSideInDS(TopOpeBRepDS_DataStructure&    theDStr,
                                         NCollection_List<ChFiDS_Regul>& theRegList,
                                         const ChFiDS_Map&              theEFMap,
                                         const int                      theIsurf,
                                         const int                      theIshape,
                                         const ChFiDS_FaceInterference& theFi,
                                         const TopAbs_Orientation       theTrafil,
                                         const int                      theIpoinStart,
                                         const bool                     theIsVtxStart,
                                         const int                      theIpoinEnd,
                                         const bool                     theIsVtxEnd,
                                         const ChFi3d_CliffPlan&        thePlan,
                                         const double                   theTol3d,
                                         const double                   theTol2d)
{
  if (thePlan.Spans.IsEmpty() || theIshape <= 0)
  {
    return false;
  }

  occ::handle<Geom_CylindricalSurface> aCylSurf =
    occ::down_cast<Geom_CylindricalSurface>(theDStr.Surface(theIsurf).Surface());
  if (aCylSurf.IsNull())
  {
    return false;
  }

  const gp_Ax3   aCylAx3  = aCylSurf->Position();
  const gp_Pnt   aCylCtr  = aCylAx3.Location();
  const gp_Dir   aAxisCyl = aCylAx3.Direction();
  const gp_Dir   aCylX    = aCylAx3.XDirection();
  const gp_Dir   aCylY    = aCylAx3.YDirection();
  const double   aRadius  = aCylSurf->Radius();
  const double   aBaseTol = std::max(theTol3d, 1.e-5);
  const int      aNbSpans = thePlan.Spans.Length();

  // Micro-helpers for exact analytic curves & DStr edge operations.
  auto makeLine2dOnPlane = [](const gp_Pnt& theP0, const gp_Dir& theDir, const gp_Pln& thePln) {
    double aU0 = 0.0, aV0 = 0.0;
    ElSLib::PlaneParameters(thePln.Position(), theP0, aU0, aV0);
    const gp_Dir2d aD2d(theDir.Dot(thePln.Position().XDirection()),
                        theDir.Dot(thePln.Position().YDirection()));
    return occ::handle<Geom2d_Curve>(new Geom2d_Line(gp_Pnt2d(aU0, aV0), aD2d));
  };

  auto makeCircle2dOnPlane = [](const gp_Pnt& theCtr,
                                const gp_Dir& theXDir,
                                const gp_Dir& theYDir,
                                const double  theR,
                                const gp_Pln& thePln) {
    double aUc = 0.0, aVc = 0.0;
    ElSLib::PlaneParameters(thePln.Position(), theCtr, aUc, aVc);
    const gp_Dir2d aX2d(theXDir.Dot(thePln.Position().XDirection()),
                        theXDir.Dot(thePln.Position().YDirection()));
    const gp_Dir2d aY2d(theYDir.Dot(thePln.Position().XDirection()),
                        theYDir.Dot(thePln.Position().YDirection()));
    const gp_Ax22d aAx22d(gp_Pnt2d(aUc, aVc), aX2d, aY2d);
    return occ::handle<Geom2d_Curve>(new Geom2d_Circle(aAx22d, theR));
  };

  auto findOriInFaceFwd = [](const TopoDS_Edge& theE, const TopoDS_Face& theFFwd) {
    for (TopExp_Explorer aEx(theFFwd, TopAbs_EDGE); aEx.More(); aEx.Next())
    {
      if (theE.IsSame(aEx.Current()))
      {
        return aEx.Current().Orientation();
      }
    }
    return TopAbs_FORWARD;
  };

  auto killEdgeCompletelyInDS = [&](const TopoDS_Edge& theEFwd) {
    const int aIE = theDStr.AddShape(theEFwd);
    NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& aLI =
      theDStr.ChangeShapeInterferences(aIE);
    for (TopExp_Explorer aExV(theEFwd, TopAbs_VERTEX); aExV.More(); aExV.Next())
    {
      const TopoDS_Vertex& aVv   = TopoDS::Vertex(aExV.Current());
      const int            aIVv  = theDStr.AddShape(aVv);
      const double         aParV = BRep_Tool::Parameter(aVv, theEFwd);
      QueryAddVertexInEdge(aLI, aIE, aIVv, aParV, TopAbs::Reverse(aVv.Orientation()));
    }
  };

  auto projectPtOnEdge = [&](const gp_Pnt&      thePt,
                             const TopoDS_Edge& theE,
                             double&            theU,
                             double&            theDist) -> bool {
    BRepAdaptor_Curve aBC(theE);
    Extrema_ExtPC     aExt(thePt, aBC);
    if (!aExt.IsDone() || aExt.NbExt() == 0)
    {
      return false;
    }
    int    aBest  = 0;
    double aMinSq = RealLast();
    for (int k = 1; k <= aExt.NbExt(); ++k)
    {
      if (aExt.SquareDistance(k) < aMinSq)
      {
        aMinSq = aExt.SquareDistance(k);
        aBest  = k;
      }
    }
    if (aBest == 0)
    {
      return false;
    }
    theU    = aExt.Point(aBest).Parameter();
    theDist = std::sqrt(aMinSq);
    return true;
  };

  auto cutEdgeSpanInDS = [&](const TopoDS_Edge& theEFwd,
                             const gp_Pnt&      theP0,
                             const gp_Pnt&      theP1,
                             const int          theIP0,
                             const bool         theIsV0,
                             const int          theIP1,
                             const bool         theIsV1) {
    const int aIE = theDStr.AddShape(theEFwd);
    NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& aLI =
      theDStr.ChangeShapeInterferences(aIE);
    BRepAdaptor_Curve aBC(theEFwd);
    const double      aEf = aBC.FirstParameter();
    const double      aEl = aBC.LastParameter();
    double            aU0 = aEf, aD0 = 0.0, aU1 = aEl, aD1 = 0.0;
    projectPtOnEdge(theP0, theEFwd, aU0, aD0);
    projectPtOnEdge(theP1, theEFwd, aU1, aD1);

    for (TopExp_Explorer aExV(theEFwd, TopAbs_VERTEX); aExV.More(); aExV.Next())
    {
      const TopoDS_Vertex& aVv   = TopoDS::Vertex(aExV.Current());
      const gp_Pnt         aPv   = BRep_Tool::Pnt(aVv);
      const double         aTv   = std::max(10.0 * theTol3d, BRep_Tool::Tolerance(aVv));
      if (aPv.Distance(theP0) <= aTv || aPv.Distance(theP1) <= aTv)
      {
        const double aParV = BRep_Tool::Parameter(aVv, theEFwd);
        QueryAddVertexInEdge(aLI, aIE, theDStr.AddShape(aVv), aParV, TopAbs::Reverse(aVv.Orientation()));
      }
    }
    if (aU0 > aEf + Precision::PConfusion() && aU0 < aEl - Precision::PConfusion())
    {
      const TopAbs_Orientation aOrCut = (aU1 > aU0) ? TopAbs_REVERSED : TopAbs_FORWARD;
      aLI.Append(ChFi3d_FilPointInDS(aOrCut, aIE, theIP0, aU0, theIsV0));
    }
    if (aU1 > aEf + Precision::PConfusion() && aU1 < aEl - Precision::PConfusion())
    {
      const TopAbs_Orientation aOrCut = (aU0 < aU1) ? TopAbs_FORWARD : TopAbs_REVERSED;
      aLI.Append(ChFi3d_FilPointInDS(aOrCut, aIE, theIP1, aU1, theIsV1));
    }
  };

  // Emit vertical corner extension between FWallFwd and FRiserFwd (VARIANT2 when eligible, else VARIANT1).
  auto emitVerticalCornerExtension = [&](const TopoDS_Face&   theFWallFwd,
                                         const TopoDS_Face&   theFRiserFwd,
                                         const TopoDS_Vertex& theVCorner,
                                         const int            theIPTop,
                                         const gp_Pnt&        thePTop,
                                         const TopoDS_Edge&   theEWallTop,
                                         const TopoDS_Edge&   theEStep) {
    TopoDS_Edge   aEVertOrigFwd;
    TopoDS_Vertex aVBot;
    for (TopExp_Explorer aExW(theFWallFwd, TopAbs_EDGE); aExW.More(); aExW.Next())
    {
      const TopoDS_Edge& aEw = TopoDS::Edge(aExW.Current());
      if (aEw.IsSame(theEWallTop) || aEw.IsSame(theEStep) || BRep_Tool::Degenerated(aEw))
      {
        continue;
      }
      TopoDS_Vertex aVw1, aVw2;
      TopExp::Vertices(aEw, aVw1, aVw2);
      if (!theVCorner.IsSame(aVw1) && !theVCorner.IsSame(aVw2))
      {
        continue;
      }
      bool aInRiser = false;
      for (TopExp_Explorer aExR(theFRiserFwd, TopAbs_EDGE); aExR.More(); aExR.Next())
      {
        if (aEw.IsSame(aExR.Current()))
        {
          aInRiser = true;
          break;
        }
      }
      if (aInRiser)
      {
        aEVertOrigFwd = TopoDS::Edge(aEw.Oriented(TopAbs_FORWARD));
        aVBot         = theVCorner.IsSame(aVw1) ? aVw2 : aVw1;
        break;
      }
    }
    if (aEVertOrigFwd.IsNull() || aVBot.IsNull())
    {
      return;
    }

    const gp_Pnt             aPCorner = BRep_Tool::Pnt(theVCorner);
    const gp_Dir             aDirUp   = gp_Dir(gp_Vec(aPCorner, thePTop));
    const TopAbs_Orientation aOriW    = findOriInFaceFwd(aEVertOrigFwd, theFWallFwd);
    const TopAbs_Orientation aOriR    = findOriInFaceFwd(aEVertOrigFwd, theFRiserFwd);
    BRepAdaptor_Curve        aBcV(aEVertOrigFwd);
    const gp_Vec             aDeV =
      aBcV.DN(0.5 * (aBcV.FirstParameter() + aBcV.LastParameter()), 1);

    bool aUseVariant2 = false;
    if (aBcV.GetType() == GeomAbs_Line && aDeV.SquareMagnitude() > Precision::SquareConfusion()
        && std::abs(gp_Dir(aDeV).Dot(aDirUp)) > 1.0 - 1.e-5)
    {
      int  aNbAdj = 0;
      bool aHasW = false, aHasR = false;
      if (theEFMap.Contains(aEVertOrigFwd))
      {
        for (NCollection_List<TopoDS_Shape>::Iterator aItF(theEFMap(aEVertOrigFwd)); aItF.More();
             aItF.Next())
        {
          ++aNbAdj;
          if (aItF.Value().IsSame(theFWallFwd))
          {
            aHasW = true;
          }
          if (aItF.Value().IsSame(theFRiserFwd))
          {
            aHasR = true;
          }
        }
      }
      aUseVariant2 = (aNbAdj == 2 && aHasW && aHasR);
    }

    const TopoDS_Vertex aVStart = aUseVariant2 ? aVBot : theVCorner;
    const gp_Pnt        aPStart = BRep_Tool::Pnt(aVStart);
    const double        aLVert  = aPStart.Distance(thePTop);
    const gp_Dir        aDirV   = gp_Dir(gp_Vec(aPStart, thePTop));
    if (aUseVariant2)
    {
      killEdgeCompletelyInDS(aEVertOrigFwd);
    }

    occ::handle<Geom_Curve>        aVertLin  = new Geom_Line(aPStart, aDirV);
    occ::handle<Geom_TrimmedCurve> aVertTrim = new Geom_TrimmedCurve(aVertLin, 0.0, aLVert);
    const int                      aIVert    = theDStr.AddCurve(TopOpeBRepDS_Curve(aVertTrim, aBaseTol));

    const gp_Pln aPlWall  = BRepAdaptor_Surface(theFWallFwd, false).Plane();
    const gp_Pln aPlRiser = BRepAdaptor_Surface(theFRiserFwd, false).Plane();
    occ::handle<Geom2d_Curve> aPCWall =
      new Geom2d_TrimmedCurve(makeLine2dOnPlane(aPStart, aDirV, aPlWall), 0.0, aLVert);
    occ::handle<Geom2d_Curve> aPCRiser =
      new Geom2d_TrimmedCurve(makeLine2dOnPlane(aPStart, aDirV, aPlRiser), 0.0, aLVert);

    const bool               aSameDir = (gp_Vec(aDirV).Dot(aDeV) > 0.0);
    const TopAbs_Orientation aEtW     = aSameDir ? aOriW : TopAbs::Reverse(aOriW);
    const TopAbs_Orientation aEtR     = aSameDir ? aOriR : TopAbs::Reverse(aOriR);

    const int aIWall  = theDStr.AddShape(theFWallFwd);
    const int aIRiser = theDStr.AddShape(theFRiserFwd);
    theDStr.ChangeShapeInterferences(aIWall).Append(ChFi3d_FilCurveInDS(aIVert, aIWall, aPCWall, aEtW));
    theDStr.ChangeShapeInterferences(aIRiser).Append(ChFi3d_FilCurveInDS(aIVert, aIRiser, aPCRiser, aEtR));
    theDStr.ChangeCurveInterferences(aIVert).Append(
      ChFi3d_FilVertexInDS(TopAbs_FORWARD, aIVert, theDStr.AddShape(aVStart), 0.0));
    theDStr.ChangeCurveInterferences(aIVert).Append(
      ChFi3d_FilPointInDS(TopAbs_REVERSED, aIVert, theIPTop, aLVert, false));
  };

  struct SpanEndInfo
  {
    int    PtIdx  = 0;
    bool   IsVtx  = false;
    double VParam = 0.0;
  };
  std::vector<SpanEndInfo> aStartPt(aNbSpans + 1);
  std::vector<SpanEndInfo> aEndPt(aNbSpans + 1);

  aStartPt[1] = {theIpoinStart,
                 theIsVtxStart,
                 thePlan.Spans.Value(1).EndHandledByCorner ? thePlan.Spans.Value(1).EndVParam
                                                           : thePlan.Spans.Value(1).V0};
  aEndPt[aNbSpans] = {theIpoinEnd,
                      theIsVtxEnd,
                      thePlan.Spans.Value(aNbSpans).EndHandledByCorner
                        ? thePlan.Spans.Value(aNbSpans).EndVParam
                        : thePlan.Spans.Value(aNbSpans).V1};

  // Phase A: Resolve inter-span junctions & emit active step risers (Cases R0, R1, R2).
  for (int k = 1; k < aNbSpans; ++k)
  {
    const ChFi3d_CliffSpan&       aLeft  = thePlan.Spans.Value(k);
    const ChFi3d_CliffSpan&       aRight = thePlan.Spans.Value(k + 1);
    const ChFi3d_RiserTransition& aRiser = thePlan.Risers.Value(k);
    const double                  aVStep = aRiser.VStep;

    if (!aRiser.IsActive)
    {
      // Case R0: neither side overhangs (FloorInterior <-> CliffExact).
      const gp_Pnt aPJunc = aCylSurf->Value(aLeft.UWall, aVStep);
      int          aIP    = 0;
      bool         aIsV   = false;
      for (const TopoDS_Edge& aWe : {aLeft.WallEdge, aRight.WallEdge})
      {
        if (aWe.IsNull() || aIsV)
        {
          continue;
        }
        TopoDS_Vertex aVa, aVb;
        TopExp::Vertices(aWe, aVa, aVb);
        const double aTv = std::max(10.0 * theTol3d, BRep_Tool::Tolerance(aVa));
        if (BRep_Tool::Pnt(aVa).Distance(aPJunc) <= aTv)
        {
          aIP  = theDStr.AddShape(aVa);
          aIsV = true;
        }
        else if (BRep_Tool::Pnt(aVb).Distance(aPJunc) <= std::max(10.0 * theTol3d, BRep_Tool::Tolerance(aVb)))
        {
          aIP  = theDStr.AddShape(aVb);
          aIsV = true;
        }
      }
      if (!aIsV)
      {
        aIP = theDStr.AddPoint(TopOpeBRepDS_Point(aPJunc, aBaseTol));
      }
      aEndPt[k]       = {aIP, aIsV, aVStep};
      aStartPt[k + 1] = {aIP, aIsV, aVStep};
      continue;
    }

    // Active riser (Case R1 or R2): emit C_riser arc + vertical extension(s) + step edge cut/kill.
    TopoDS_Face aFRiserFwd = aRiser.RiserFace;
    aFRiserFwd.Orientation(TopAbs_FORWARD);
    const gp_Pln      aPlRiser = BRepAdaptor_Surface(aFRiserFwd, false).Plane();
    const TopoDS_Edge aEStepFwd = TopoDS::Edge(aRiser.StepEdge.Oriented(TopAbs_FORWARD));

    const double aULeft  = aLeft.UWall;
    const double aURight = aRight.UWall;
    const double aUMin   = std::min(aULeft, aURight);
    const double aUMax   = std::max(aULeft, aURight);
    const gp_Pnt aPLeft  = aCylSurf->Value(aULeft, aVStep);
    const gp_Pnt aPRight = aCylSurf->Value(aURight, aVStep);

    const bool aLeftOver  = (aLeft.Kind == ChFi3d_SpanNotchOverhang);
    const bool aRightOver = (aRight.Kind == ChFi3d_SpanNotchOverhang);

    int  aIPLeft = 0, aIPRight = 0;
    bool aIsVLeft = false, aIsVRight = false;

    if (aLeftOver && aRightOver)
    {
      // Case R2: Overhang <-> Overhang (both endpoints elevated above z = 0).
      aIPLeft  = theDStr.AddPoint(TopOpeBRepDS_Point(aPLeft, aBaseTol));
      aIPRight = theDStr.AddPoint(TopOpeBRepDS_Point(aPRight, aBaseTol));
      killEdgeCompletelyInDS(aEStepFwd);

      TopoDS_Face aFWallL = aLeft.WallFace;
      aFWallL.Orientation(TopAbs_FORWARD);
      TopoDS_Face aFWallR = aRight.WallFace;
      aFWallR.Orientation(TopAbs_FORWARD);
      emitVerticalCornerExtension(aFWallL,
                                  aFRiserFwd,
                                  aRiser.CornerVtxLeft,
                                  aIPLeft,
                                  aPLeft,
                                  aLeft.WallEdge,
                                  aEStepFwd);
      emitVerticalCornerExtension(aFWallR,
                                  aFRiserFwd,
                                  aRiser.CornerVtxRight,
                                  aIPRight,
                                  aPRight,
                                  aRight.WallEdge,
                                  aEStepFwd);
    }
    else
    {
      // Case R1: One side NotchOverhang, other side FloorInterior or CliffExact.
      const TopoDS_Vertex aVNarrow = aLeftOver ? aRiser.CornerVtxLeft : aRiser.CornerVtxRight;
      const gp_Pnt&       aPNarrow = aLeftOver ? aPLeft : aPRight;
      const gp_Pnt&       aPWide   = aLeftOver ? aPRight : aPLeft;
      const int           aIPNarrow = theDStr.AddPoint(TopOpeBRepDS_Point(aPNarrow, aBaseTol));

      // Check if aPWide matches the other existing vertex of aEStepFwd.
      TopoDS_Vertex aVStep1, aVStep2;
      TopExp::Vertices(aEStepFwd, aVStep1, aVStep2);
      const TopoDS_Vertex aVWideEnd = aVNarrow.IsSame(aVStep1) ? aVStep2 : aVStep1;
      const double        aTolWide  = std::max(10.0 * theTol3d, BRep_Tool::Tolerance(aVWideEnd));

      int  aIPWide  = 0;
      bool aIsVWide = false;
      if (BRep_Tool::Pnt(aVWideEnd).Distance(aPWide) <= aTolWide)
      {
        aIPWide  = theDStr.AddShape(aVWideEnd);
        aIsVWide = true;
        killEdgeCompletelyInDS(aEStepFwd);
      }
      else
      {
        aIPWide  = theDStr.AddPoint(TopOpeBRepDS_Point(aPWide, aBaseTol));
        aIsVWide = false;
        // Split aEStepFwd: remove [aVNarrow .. aPWide], keep [aPWide .. aVWideEnd].
        const int aIEs = theDStr.AddShape(aEStepFwd);
        NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& aLI =
          theDStr.ChangeShapeInterferences(aIEs);
        double aParNarrow = BRep_Tool::Parameter(aVNarrow, aEStepFwd);
        for (TopExp_Explorer aExV(aEStepFwd, TopAbs_VERTEX); aExV.More(); aExV.Next())
        {
          if (aVNarrow.IsSame(aExV.Current()))
          {
            QueryAddVertexInEdge(aLI,
                                 aIEs,
                                 theDStr.AddShape(aVNarrow),
                                 aParNarrow,
                                 TopAbs::Reverse(aExV.Current().Orientation()));
            break;
          }
        }
        double aParWide = 0.0, aDWide = 0.0;
        projectPtOnEdge(aPWide, aEStepFwd, aParWide, aDWide);
        const TopAbs_Orientation aOrCut =
          (aParNarrow < aParWide) ? TopAbs_FORWARD : TopAbs_REVERSED;
        aLI.Append(ChFi3d_FilPointInDS(aOrCut, aIEs, aIPWide, aParWide, false));
      }

      TopoDS_Face aFWallN = aLeftOver ? aLeft.WallFace : aRight.WallFace;
      aFWallN.Orientation(TopAbs_FORWARD);
      emitVerticalCornerExtension(aFWallN,
                                  aFRiserFwd,
                                  aVNarrow,
                                  aIPNarrow,
                                  aPNarrow,
                                  aLeftOver ? aLeft.WallEdge : aRight.WallEdge,
                                  aEStepFwd);

      if (aLeftOver)
      {
        aIPLeft   = aIPNarrow;
        aIsVLeft  = false;
        aIPRight  = aIPWide;
        aIsVRight = aIsVWide;
      }
      else
      {
        aIPLeft   = aIPWide;
        aIsVLeft  = aIsVWide;
        aIPRight  = aIPNarrow;
        aIsVRight = false;
      }
    }

    // Build C_riser intersection curve on Isurf and F_riser (exact circle for perpendicular riser).
    const gp_Dir aNRiser = aPlRiser.Axis().Direction();
    occ::handle<Geom_Curve>   aCRiser3d;
    occ::handle<Geom2d_Curve> aPCRiserSurf;
    occ::handle<Geom2d_Curve> aPCRiserFace;
    double                    aRiserFirst = aUMin;
    double                    aRiserLast  = aUMax;
    double                    aRiserTol   = aBaseTol;

    if (std::abs(aNRiser.Dot(aAxisCyl)) > 1.0 - 1.e-5)
    {
      const gp_Pnt aStepCtr = aCylCtr.Translated(aVStep * gp_Vec(aAxisCyl));
      gp_Ax2       aCircAx2(aStepCtr, aAxisCyl, aCylX);
      if (aCircAx2.YDirection().Dot(aCylY) < 0.0)
      {
        aCircAx2 = gp_Ax2(aStepCtr, aAxisCyl.Reversed(), aCylX);
      }
      occ::handle<Geom_Circle> aCirc = new Geom_Circle(aCircAx2, aRadius);
      aCRiser3d                      = new Geom_TrimmedCurve(aCirc, aUMin, aUMax);
      aPCRiserSurf =
        new Geom2d_TrimmedCurve(new Geom2d_Line(gp_Pnt2d(0.0, aVStep), gp::DX2d()), aUMin, aUMax);
      aPCRiserFace =
        new Geom2d_TrimmedCurve(makeCircle2dOnPlane(aStepCtr, aCylX, aCylY, aRadius, aPlRiser),
                                aUMin,
                                aUMax);
    }
    else
    {
      occ::handle<GeomAdaptor_Surface> aHGs = new GeomAdaptor_Surface(aCylSurf);
      occ::handle<BRepAdaptor_Surface> aHBr = new BRepAdaptor_Surface(aFRiserFwd, false);
      const gp_Pnt                     aPA  = aCylSurf->Value(aUMin, aVStep);
      const gp_Pnt                     aPB  = aCylSurf->Value(aUMax, aVStep);
      double                           aUa = 0.0, aVa = 0.0, aUb = 0.0, aVb = 0.0;
      ElSLib::PlaneParameters(aPlRiser.Position(), aPA, aUa, aVa);
      ElSLib::PlaneParameters(aPlRiser.Position(), aPB, aUb, aVb);
      NCollection_Array1<double> aPdeb(1, 4), aPfin(1, 4);
      aPdeb(1) = aUMin;
      aPdeb(2) = aVStep;
      aPdeb(3) = aUa;
      aPdeb(4) = aVa;
      aPfin(1) = aUMax;
      aPfin(2) = aVStep;
      aPfin(3) = aUb;
      aPfin(4) = aVb;
      if (!ChFi3d_ComputeCurves(aHGs,
                                aHBr,
                                aPdeb,
                                aPfin,
                                aCRiser3d,
                                aPCRiserSurf,
                                aPCRiserFace,
                                theTol3d,
                                theTol2d,
                                aRiserTol))
      {
        return false;
      }
      aRiserFirst = aCRiser3d->FirstParameter();
      aRiserLast  = aCRiser3d->LastParameter();
    }

    const int aICriser = theDStr.AddCurve(TopOpeBRepDS_Curve(aCRiser3d, aRiserTol));

    // Orientation on Isurf: +u goes from aUMin to aUMax.
    const TopAbs_Orientation aEtSurf =
      (aURight > aULeft) ? theTrafil : TopAbs::Reverse(theTrafil);
    theDStr.ChangeSurfaceInterferences(theIsurf).Append(
      ChFi3d_FilCurveInDS(aICriser, theIsurf, aPCRiserSurf, aEtSurf));

    // Orientation on F_riser_fwd: inherit loop traversal direction from E_step_fwd.
    const TopAbs_Orientation aOriStepInRiser = findOriInFaceFwd(aEStepFwd, aFRiserFwd);
    TopoDS_Vertex            aVs1, aVs2;
    TopExp::Vertices(aEStepFwd, aVs1, aVs2);
    gp_Vec aDirStepLoop(BRep_Tool::Pnt(aVs1), BRep_Tool::Pnt(aVs2));
    if (aOriStepInRiser == TopAbs_REVERSED)
    {
      aDirStepLoop.Reverse();
    }
    const gp_Vec             aChordArc(aCRiser3d->Value(aRiserFirst), aCRiser3d->Value(aRiserLast));
    const TopAbs_Orientation aEtRiser =
      (aChordArc.Dot(aDirStepLoop) > 0.0) ? TopAbs_FORWARD : TopAbs_REVERSED;
    const int aIRiser = theDStr.AddShape(aFRiserFwd);
    theDStr.ChangeShapeInterferences(aIRiser).Append(
      ChFi3d_FilCurveInDS(aICriser, aIRiser, aPCRiserFace, aEtRiser));

    // Curve point interferences on C_riser (aRiserFirst = aUMin point, aRiserLast = aUMax point).
    const int  aIPMin  = (aULeft <= aURight) ? aIPLeft : aIPRight;
    const bool aIsVMin = (aULeft <= aURight) ? aIsVLeft : aIsVRight;
    const int  aIPMax  = (aULeft <= aURight) ? aIPRight : aIPLeft;
    const bool aIsVMax = (aULeft <= aURight) ? aIsVRight : aIsVLeft;
    theDStr.ChangeCurveInterferences(aICriser).Append(
      ChFi3d_FilPointInDS(TopAbs_FORWARD, aICriser, aIPMin, aRiserFirst, aIsVMin));
    theDStr.ChangeCurveInterferences(aICriser).Append(
      ChFi3d_FilPointInDS(TopAbs_REVERSED, aICriser, aIPMax, aRiserLast, aIsVMax));

    aEndPt[k]       = {aIPLeft, aIsVLeft, aVStep};
    aStartPt[k + 1] = {aIPRight, aIsVRight, aVStep};
  }

  // Phase B: Emit all longitudinal spans on Isurf and their target faces (F_wall or F_sup).
  for (int k = 1; k <= aNbSpans; ++k)
  {
    const ChFi3d_CliffSpan& aSp = thePlan.Spans.Value(k);
    const double            aV0 = aStartPt[k].VParam;
    const double            aV1 = aEndPt[k].VParam;
    if (aV1 - aV0 <= 10.0 * theTol3d)
    {
      continue;
    }

    occ::handle<Geom_Line>         aLin3d  = new Geom_Line(aSp.WallLineOrigin, aAxisCyl);
    occ::handle<Geom_TrimmedCurve> aSubC3d = new Geom_TrimmedCurve(aLin3d, aV0, aV1);
    const int                      aIsub   = theDStr.AddCurve(TopOpeBRepDS_Curve(aSubC3d, aBaseTol));

    occ::handle<Geom2d_Curve> aSubPCSurf =
      new Geom2d_TrimmedCurve(new Geom2d_Line(gp_Pnt2d(aSp.UWall, 0.0), gp::DY2d()), aV0, aV1);
    theDStr.ChangeSurfaceInterferences(theIsurf).Append(
      ChFi3d_FilCurveInDS(aIsub, theIsurf, aSubPCSurf, theTrafil));

    theDStr.ChangeCurveInterferences(aIsub).Append(
      ChFi3d_FilPointInDS(TopAbs_FORWARD, aIsub, aStartPt[k].PtIdx, aV0, aStartPt[k].IsVtx));
    theDStr.ChangeCurveInterferences(aIsub).Append(
      ChFi3d_FilPointInDS(TopAbs_REVERSED, aIsub, aEndPt[k].PtIdx, aV1, aEndPt[k].IsVtx));

    if (aSp.Kind == ChFi3d_SpanFloorInterior)
    {
      occ::handle<Geom2d_Curve> aSubPCFace =
        new Geom2d_TrimmedCurve(theFi.PCurveOnFace(), aV0, aV1);
      theDStr.ChangeShapeInterferences(theIshape).Append(
        ChFi3d_FilCurveInDS(aIsub, theIshape, aSubPCFace, theFi.Transition()));
      if (!thePlan.IsClamped)
      {
        ChFiDS_Regul aReg;
        aReg.SetCurve(aIsub);
        aReg.SetS1(theIsurf, false);
        aReg.SetS2(theIshape, true);
        theRegList.Append(aReg);
      }
    }
    else
    {
      // SpanNotchOverhang or SpanCliffExact: attach to F_wall_fwd and cut/kill original WallEdge.
      TopoDS_Face aFWallFwd = aSp.WallFace;
      aFWallFwd.Orientation(TopAbs_FORWARD);
      const gp_Pln aPlWall = BRepAdaptor_Surface(aFWallFwd, false).Plane();
      occ::handle<Geom2d_Curve> aSubPCWall =
        new Geom2d_TrimmedCurve(makeLine2dOnPlane(aSp.WallLineOrigin, aAxisCyl, aPlWall), aV0, aV1);

      const TopoDS_Edge        aEWallFwd = TopoDS::Edge(aSp.WallEdge.Oriented(TopAbs_FORWARD));
      const TopAbs_Orientation aOriInW   = findOriInFaceFwd(aEWallFwd, aFWallFwd);
      BRepAdaptor_Curve        aBcW(aEWallFwd);
      const gp_Vec             aDeW = aBcW.DN(0.5 * (aBcW.FirstParameter() + aBcW.LastParameter()), 1);
      const TopAbs_Orientation aEtWall =
        (gp_Vec(aAxisCyl).Dot(aDeW) > 0.0) ? aOriInW : TopAbs::Reverse(aOriInW);

      const int aIWall = theDStr.AddShape(aFWallFwd);
      theDStr.ChangeShapeInterferences(aIWall).Append(
        ChFi3d_FilCurveInDS(aIsub, aIWall, aSubPCWall, aEtWall));

      if (aSp.Kind == ChFi3d_SpanNotchOverhang)
      {
        killEdgeCompletelyInDS(aEWallFwd);
      }
      else
      {
        cutEdgeSpanInDS(aEWallFwd,
                        aSubC3d->Value(aV0),
                        aSubC3d->Value(aV1),
                        aStartPt[k].PtIdx,
                        aStartPt[k].IsVtx,
                        aEndPt[k].PtIdx,
                        aEndPt[k].IsVtx);
      }
    }
  }

  return true;
}

//=================================================================================================

void ChFi3d_FilDS(const int                                         SolidIndex,
                  const occ::handle<ChFiDS_Stripe>&                 CorDat,
                  TopOpeBRepDS_DataStructure&                       DStr,
                  NCollection_List<ChFiDS_Regul>&                   reglist,
                  const ChFiDS_Map&                                 theEFMap,
                  const double                                      tol3d,
                  const double                                      tol2d,
                  const NCollection_DataMap<int, ChFi3d_CliffPlan>* theCliffPlans)
{
  //  BRep_Tool Outil;
  TopExp_Explorer           ex;
  occ::handle<ChFiDS_Spine> spine  = CorDat->Spine();
  bool                      Closed = false;
  bool Degene = false, isVertex1 = false, isVertex2 = false, Singulier_en_Bout = false;
  if (!spine.IsNull())
  {
    Closed = spine->IsPeriodic();
  }
  const NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& SeqFil =
    CorDat->SetOfSurfData()->Sequence();
  int                Ipoin1  = CorDat->IndexFirstPointOnS1();
  int                Ipoin2  = CorDat->IndexFirstPointOnS2();
  int                NumEdge = 1;
  TopoDS_Vertex      BoutdeVtx;
  int                Icurv = 0;
  int                Iarc1 = 0, Iarc2 = 0;
  TopAbs_Orientation trafil1 = TopAbs_FORWARD, trafil2 = TopAbs_FORWARD;
  int                IcFil1, IcFil2, Isurf, Ishape1, Ishape2;
  double             Pardeb = 0., Parfin = 0.;
  TopAbs_Orientation ET1;
  occ::handle<TopOpeBRepDS_CurvePointInterference>   Interfp1, Interfp2;
  occ::handle<TopOpeBRepDS_SurfaceCurveInterference> Interfc1, Interfc2;
  occ::handle<TopOpeBRepDS_SurfaceCurveInterference> Interfc3, Interfc4;
  occ::handle<TopOpeBRepDS_CurvePointInterference>   Interfp3, Interfp4;
  occ::handle<TopOpeBRepDS_CurvePointInterference>   Interfp5, Interfp6;
  TopoDS_Face                                        F;
  occ::handle<Geom2d_Curve>                          PCurv;
  TopOpeBRepDS_Curve                                 Crv;

  NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& SolidInterfs =
    DStr.ChangeShapeInterferences(SolidIndex);

  ChFiDS_Regul regcout;   // for closed and tangent CD
  ChFiDS_Regul regfilfil; // for connections Surf/Surf

  ChFiDS_CommonPoint V3;
  ChFiDS_CommonPoint V4;

  // Nullify degenerated ChFi/Faces interferences, eap occ293
  int j;
  if (SeqFil.Length() > 1)
  {
    for (j = 1; j <= SeqFil.Length(); j++)
    {
      occ::handle<ChFiDS_SurfData> Fd = SeqFil(j);
      int                          onS;
      for (onS = 1; onS <= 2; onS++)
      {
        const ChFiDS_FaceInterference& Fi = Fd->Interference(onS);
        IcFil1                            = Fi.LineIndex();
        if (!IcFil1)
        {
          continue;
        }
        double FiLen = std::abs(Fi.FirstParameter() - Fi.LastParameter());
        if (FiLen > Precision::PConfusion())
        {
          continue;
        }
        TopOpeBRepDS_Curve& cc = DStr.ChangeCurve(IcFil1);
        cc.ChangeCurve().Nullify();

        // care of CommonPoint, eap occ354
        if (j != 1 && j != SeqFil.Length())
        {
          continue;
        }
        bool                isfirst = (j == 1);
        int                 i       = isfirst ? j + 1 : j - 1;
        ChFiDS_CommonPoint& CP1     = SeqFil(i)->ChangeVertex(isfirst, onS);
        if (Fd->Vertex(isfirst, onS).IsOnArc() && CP1.IsOnArc())
        {
          ChFiDS_CommonPoint& CP2 = Fd->ChangeVertex(!isfirst, onS);
          CP1.Reset();
          CP1.SetPoint(CP2.Point());
          CP2.Reset();
          CP2.SetPoint(CP1.Point());
        }
      }
    }
  }

  for (j = 1; j <= SeqFil.Length(); j++)
  {

    const occ::handle<ChFiDS_SurfData>& Fd = SeqFil(j);
    Isurf                                  = Fd->Surf();
    Ishape1                                = Fd->IndexOfS1();
    Ishape2                                = Fd->IndexOfS2();

    // eap, Apr 29 2002, occ 293
    // now IsInDS() returns nb of surfaces at end being in DS;
    // vars showing which end is in DS
    bool isInDS1 = false, isInDS2 = false;
    if (j <= CorDat->IsInDS(true))
    {
      isInDS1 = true;
      isInDS2 = (j + 1 <= CorDat->IsInDS(true));
    }
    if (SeqFil.Length() - j < CorDat->IsInDS(false))
    {
      isInDS2 = true;
      isInDS1 = isInDS1 || SeqFil.Length() - j + 1 < CorDat->IsInDS(false);
    }

    // creation of SolidSurfaceInterference

    occ::handle<TopOpeBRepDS_SolidSurfaceInterference> SSI =
      new TopOpeBRepDS_SolidSurfaceInterference(TopOpeBRepDS_Transition(Fd->Orientation()),
                                                TopOpeBRepDS_SOLID,
                                                SolidIndex,
                                                TopOpeBRepDS_SURFACE,
                                                Isurf);

    SolidInterfs.Append(SSI);

    const ChFiDS_FaceInterference& Fi1 = Fd->InterferenceOnS1();
    const ChFiDS_FaceInterference& Fi2 = Fd->InterferenceOnS2();
    const ChFiDS_CommonPoint&      V1  = Fd->VertexFirstOnS1();
    const ChFiDS_CommonPoint&      V2  = Fd->VertexFirstOnS2();

    // Processing to manage double interferences
    if (j > 1)
    {
      if (V1.IsOnArc() && V3.IsOnArc() && V1.Arc().IsSame(V3.Arc()))
      {
        // Iarc1 is initialized
        // Iarc1 = DStr.AddShape(V1.Arc());
        if (ChFi3d_Contains(DStr.ShapeInterferences(Iarc1), Iarc1, Ipoin1)
            && (V1.TransitionOnArc() != V3.TransitionOnArc()))
        {
          Interfp1 = ChFi3d_FilPointInDS(V1.TransitionOnArc(), Iarc1, Ipoin1, V1.ParameterOnArc());
          DStr.ChangeShapeInterferences(V1.Arc()).Append(Interfp1);
        }
      }

      if (V2.IsOnArc() && V4.IsOnArc() && V2.Arc().IsSame(V4.Arc()))
      {
        // Iarc2 is initialized
        // Iarc2 = DStr.AddShape(V2.Arc());
        if (ChFi3d_Contains(DStr.ShapeInterferences(Iarc2), Iarc2, Ipoin2)
            && (V2.TransitionOnArc() != V4.TransitionOnArc()))
        {
          Interfp2 = ChFi3d_FilPointInDS(V2.TransitionOnArc(), Iarc2, Ipoin2, V2.ParameterOnArc());
          DStr.ChangeShapeInterferences(V2.Arc()).Append(Interfp2);
        }
      }
    }

    V3 = Fd->VertexLastOnS1();
    V4 = Fd->VertexLastOnS2();

    if (Ishape1 != 0)
    {
      if (Ishape1 > 0)
      {
        trafil1 = DStr.Shape(Ishape1).Orientation();
      }
      else
      {
        ChFi3d_Orientation(SolidInterfs, SolidIndex, -Ishape1, trafil1);
      }
      trafil1 = TopAbs::Compose(trafil1, Fd->Orientation());
      trafil1 = TopAbs::Compose(TopAbs::Reverse(Fi1.Transition()), trafil1);
      trafil2 = TopAbs::Reverse(trafil1);
    }
    else
    {
      if (Ishape2 > 0)
      {
        trafil2 = DStr.Shape(Ishape2).Orientation();
      }
      else
      {
        ChFi3d_Orientation(SolidInterfs, SolidIndex, -Ishape2, trafil2);
      }
      trafil2 = TopAbs::Compose(trafil2, Fd->Orientation());
      trafil2 = TopAbs::Compose(TopAbs::Reverse(Fi2.Transition()), trafil2);
      trafil1 = TopAbs::Reverse(trafil2);
    }

    ET1 = TopAbs::Reverse(trafil1);

    // A small paragraph to process contacts of edges, which touch
    // a vertex of the obstacle.
    if (V1.IsVertex() && Fd->IsOnCurve1())
    {
      const TopoDS_Vertex& vv1 = V1.Vertex();
      CutEdge(vv1, Fd, DStr, true, 1);
    }
    if (V2.IsVertex() && Fd->IsOnCurve2())
    {
      const TopoDS_Vertex& vv2 = V2.Vertex();
      CutEdge(vv2, Fd, DStr, true, 2);
    }
    if (V3.IsVertex() && Fd->IsOnCurve1())
    {
      const TopoDS_Vertex& vv3 = V3.Vertex();
      CutEdge(vv3, Fd, DStr, false, 1);
    }
    if (V4.IsVertex() && Fd->IsOnCurve2())
    {
      const TopoDS_Vertex& vv4 = V4.Vertex();
      CutEdge(vv4, Fd, DStr, false, 2);
    }

    if (j == 1)
    {
      isVertex1         = V1.IsVertex();
      isVertex2         = V2.IsVertex();
      Singulier_en_Bout = (V1.Point().IsEqual(V2.Point(), 0));

      if (Singulier_en_Bout)
      {
        // Queue de Billard
        if ((!V1.IsVertex()) || (!V2.IsVertex()))
        {
        }
        else
        {
          isVertex1 = isVertex2 = true; // caution...
          // The edge is removed from spine starting on this vertex.
          TopoDS_Edge Arcspine = spine->Edges(1);
          BoutdeVtx            = V1.Vertex();
          int IArcspine        = DStr.AddShape(Arcspine);
          int IVtx             = CorDat->IndexFirstPointOnS1();

          TopAbs_Orientation OVtx = TopAbs_FORWARD;

          for (ex.Init(Arcspine.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); ex.More(); ex.Next())
          {
            if (BoutdeVtx.IsSame(ex.Current()))
            {
              OVtx = ex.Current().Orientation();
              break;
            }
          }
          OVtx          = TopAbs::Reverse(OVtx);
          double parVtx = BRep_Tool::Parameter(BoutdeVtx, Arcspine);
          occ::handle<TopOpeBRepDS_CurvePointInterference> interfv =
            ChFi3d_FilVertexInDS(OVtx, IArcspine, IVtx, parVtx);
          DStr.ChangeShapeInterferences(IArcspine).Append(interfv);
        }
      }
      else
      {
        if (V1.IsOnArc())
        {
          Iarc1 = DStr.AddShape(V1.Arc());
          if (!ChFi3d_Contains(DStr.ShapeInterferences(Iarc1), Iarc1, Ipoin1, isVertex1, true))
          {
            Interfp1 = ChFi3d_FilPointInDS(V1.TransitionOnArc(),
                                           Iarc1,
                                           Ipoin1,
                                           V1.ParameterOnArc(),
                                           isVertex1);
            DStr.ChangeShapeInterferences(V1.Arc()).Append(Interfp1);
          }
        }

        if (V2.IsOnArc())
        {
          Iarc2 = DStr.AddShape(V2.Arc());
          if (!ChFi3d_Contains(DStr.ShapeInterferences(Iarc2), Iarc2, Ipoin2, isVertex2, true))
          {
            Interfp2 = ChFi3d_FilPointInDS(V2.TransitionOnArc(),
                                           Iarc2,
                                           Ipoin2,
                                           V2.ParameterOnArc(),
                                           isVertex2);
            DStr.ChangeShapeInterferences(V2.Arc()).Append(Interfp2);
          }
        }
      }

      if (!isInDS1)
      {
        ET1   = TopAbs::Compose(ET1, CorDat->FirstPCurveOrientation());
        Icurv = CorDat->FirstCurve();
        if (Closed && !Singulier_en_Bout)
        {
          regcout.SetCurve(Icurv);
          regcout.SetS1(Isurf, false);
        }
        PCurv = CorDat->FirstPCurve();
        CorDat->FirstParameters(Pardeb, Parfin);

        NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& Li =
          DStr.ChangeCurveInterferences(Icurv);
        if (Li.IsEmpty())
        {
          if (CorDat->FirstPCurveOrientation() == TopAbs_REVERSED)
          {
            Interfp1 = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv, Ipoin1, Parfin, isVertex1);
            Interfp2 = ChFi3d_FilPointInDS(TopAbs_FORWARD, Icurv, Ipoin2, Pardeb, isVertex2);
          }
          else
          {
            Interfp1 = ChFi3d_FilPointInDS(TopAbs_FORWARD, Icurv, Ipoin1, Pardeb, isVertex1);
            Interfp2 = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv, Ipoin2, Parfin, isVertex2);
          }
          Li.Append(Interfp1);
          Li.Append(Interfp2);
        }
        Interfc1 = ChFi3d_FilCurveInDS(Icurv, Isurf, PCurv, ET1);
        DStr.ChangeSurfaceInterferences(Isurf).Append(Interfc1);
        if (Ipoin1 == Ipoin2)
        {
          TopOpeBRepDS_Curve& TCurv = DStr.ChangeCurve(Icurv);
          TCurv.ChangeCurve().Nullify();
          occ::handle<TopOpeBRepDS_Interference> bidinterf;
          TCurv.SetSCI(Interfc1, bidinterf);
        }
      }
    } // End of the Initial Processing (j==1)
    else
    {
      // ---- Interference between Fillets ------

      if (!isInDS1)
      { // eap, Apr 29 2002, occ 293

        if (Degene && isVertex1)
        {
          // The edge is removed from the spine starting on this vertex.
          NumEdge++; // The previous edge of the vertex has already been found.
          TopoDS_Edge        Arcspine  = spine->Edges(NumEdge);
          int                IArcspine = DStr.AddShape(Arcspine);
          int                IVtx      = DStr.AddShape(BoutdeVtx);
          TopAbs_Orientation OVtx      = TopAbs_FORWARD;
          for (ex.Init(Arcspine.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); ex.More(); ex.Next())
          {
            if (BoutdeVtx.IsSame(ex.Current()))
            {
              OVtx = ex.Current().Orientation();
              break;
            }
          }
          OVtx          = TopAbs::Reverse(OVtx);
          double parVtx = BRep_Tool::Parameter(BoutdeVtx, Arcspine);
          occ::handle<TopOpeBRepDS_CurvePointInterference> interfv =
            ChFi3d_FilVertexInDS(OVtx, IArcspine, IVtx, parVtx);
          DStr.ChangeShapeInterferences(IArcspine).Append(interfv);
        } // End of the removal

        gp_Pnt2d UV1 =
          Fd->InterferenceOnS1().PCurveOnSurf()->Value(Fd->InterferenceOnS1().FirstParameter());
        gp_Pnt2d UV2 =
          Fd->InterferenceOnS2().PCurveOnSurf()->Value(Fd->InterferenceOnS2().FirstParameter());
        TopOpeBRepDS_Curve& TCurv = DStr.ChangeCurve(Icurv);
        if (Degene)
        {
          // pcurve is associated via SCI to TopOpeBRepDSCurve.
          ChFi3d_ComputePCurv(UV1, UV2, PCurv, Pardeb, Parfin);
          Interfc1 = ChFi3d_FilCurveInDS(Icurv, Isurf, PCurv, ET1);
          DStr.ChangeSurfaceInterferences(Isurf).Append(Interfc1);
          TCurv.ChangeCurve().Nullify();
          occ::handle<TopOpeBRepDS_Interference> bidinterf;
          TCurv.SetSCI(Interfc1, bidinterf);
        }
        else
        {
          regfilfil.SetS2(Isurf, false);
          reglist.Append(regfilfil);
          double tolreached;
          ChFi3d_ComputePCurv(TCurv.ChangeCurve(),
                              UV1,
                              UV2,
                              PCurv,
                              DStr.Surface(Fd->Surf()).Surface(),
                              Pardeb,
                              Parfin,
                              tol3d,
                              tolreached);
          TCurv.Tolerance(std::max(TCurv.Tolerance(), tolreached));
          Interfc1 = ChFi3d_FilCurveInDS(Icurv, Isurf, PCurv, ET1);
          DStr.ChangeSurfaceInterferences(Isurf).Append(Interfc1);
        }
      }
    } // End of Interference between fillets

    // ---- Interference Fillets / Faces
    IcFil1 = Fi1.LineIndex();

    if (IcFil1 != 0)
    {
      // Indice and type of the point at End
      int  ipoin;
      bool isVertex = Fd->VertexLastOnS1().IsVertex();
      if (j == SeqFil.Length())
      {
        ipoin = CorDat->IndexLastPointOnS1();
      }
      else if (j == (SeqFil.Length() - 1) && /*Closed &&*/
               (DStr.Curve(SeqFil.Last()->InterferenceOnS1().LineIndex()).Curve().IsNull()))
      {
        if (Closed)
        {
          ipoin    = CorDat->IndexFirstPointOnS1();
          isVertex = SeqFil(1)->VertexFirstOnS1().IsVertex();
        }
        else
        {
          ipoin    = CorDat->IndexLastPointOnS1();
          isVertex = SeqFil.Last()->VertexLastOnS1().IsVertex();
        }
      }
      else if (DStr.Curve(IcFil1).Curve().IsNull())
      { // Rotation !!
        ipoin    = Ipoin1;
        isVertex = isVertex1;
      }
      else if (((j == 1) || (j == SeqFil.Length() - 1))
               && ((Fd->VertexLastOnS1().Point().IsEqual(SeqFil(1)->VertexFirstOnS1().Point(),
                                                         1.e-7))
                   || (Fd->VertexLastOnS1().Point().IsEqual(
                     SeqFil(SeqFil.Length())->VertexLastOnS1().Point(),
                     1.e-7))))
      {
        // Case of SurfData cut in "Triangular" way.
        ipoin = CorDat->IndexLastPointOnS1();

        // eap, Apr 29 2002, occ 293
      }
      else if (isInDS2 && findIndexPoint(DStr, Fd, 1, ipoin))
      {
      }
      else
      {
        ipoin = ChFi3d_IndexPointInDS(Fd->VertexLastOnS1(), DStr);
      }

      Ishape1 = Fd->IndexOfS1();
      bool aHandledCliff1 = false;
      if (theCliffPlans != nullptr && theCliffPlans->IsBound(Isurf) && Ishape1 > 0)
      {
        const ChFi3d_CliffPlan& aPlan = theCliffPlans->Find(Isurf);
        if (aPlan.HasOverhang && aPlan.CliffSide == 1)
        {
          aHandledCliff1 = ChFi3d_FilCliffNotchSideInDS(DStr,
                                                        reglist,
                                                        theEFMap,
                                                        Isurf,
                                                        Ishape1,
                                                        Fi1,
                                                        trafil1,
                                                        Ipoin1,
                                                        isVertex1,
                                                        ipoin,
                                                        isVertex,
                                                        aPlan,
                                                        tol3d,
                                                        tol2d);
        }
      }
      const bool aIsCliffPlan1 = (theCliffPlans != nullptr && theCliffPlans->IsBound(Isurf));
      if (!aHandledCliff1)
      {
        aHandledCliff1 = (aIsCliffPlan1 || Fd->IsCliff1() || Fd->IsCliff2()) && Ishape1 > 0
                         && ChFi3d_FilCliffSideInDS(DStr,
                                                    theEFMap,
                                                    Isurf,
                                                    Ishape1,
                                                    Fi1,
                                                    trafil1,
                                                    Ipoin1,
                                                    isVertex1,
                                                    ipoin,
                                                    isVertex,
                                                    tol3d);
      }

      if (!aHandledCliff1)
      {
        Interfc3 = ChFi3d_FilCurveInDS(IcFil1, Isurf, Fi1.PCurveOnSurf(), trafil1);
        DStr.ChangeSurfaceInterferences(Isurf).Append(Interfc3);
        // Case of degenerated edge : pcurve is associated via SCI
        // to TopOpeBRepDSCurve.
        TopOpeBRepDS_Curve& cc = DStr.ChangeCurve(IcFil1);
        if (cc.Curve().IsNull())
        {
          occ::handle<TopOpeBRepDS_Interference> bidinterf;
          cc.SetSCI(Interfc3, bidinterf);
        }
        else
        {
          ChFiDS_Regul regon1;
          regon1.SetCurve(IcFil1);
          regon1.SetS1(Isurf, false);
          if (Ishape1 < 0)
          {
            Ishape1 = -Ishape1;
            regon1.SetS2(Ishape1, false);
            Interfc1 = ChFi3d_FilCurveInDS(IcFil1, Ishape1, Fi1.PCurveOnFace(), Fi1.Transition());
            DStr.ChangeSurfaceInterferences(Ishape1).Append(Interfc1);
          }
          else if (Ishape1 > 0)
          {
            regon1.SetS2(Ishape1, true);
            Interfc1 = ChFi3d_FilCurveInDS(IcFil1, Ishape1, Fi1.PCurveOnFace(), Fi1.Transition());
            DStr.ChangeShapeInterferences(Ishape1).Append(Interfc1);
          }
          if (!Fd->IsCliff1())
          {
            reglist.Append(regon1);
          }
        }

        NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& Li =
          DStr.ChangeCurveInterferences(IcFil1);

        if (!ChFi3d_Contains(Li, IcFil1, Ipoin1))
        {
          Interfp1 =
            ChFi3d_FilPointInDS(TopAbs_FORWARD, IcFil1, Ipoin1, Fi1.FirstParameter(), isVertex1);
          DStr.ChangeCurveInterferences(IcFil1).Append(Interfp1);
        }
        if (ipoin == Ipoin1 || !ChFi3d_Contains(Li, IcFil1, ipoin))
        {
          Interfp3 =
            ChFi3d_FilPointInDS(TopAbs_REVERSED, IcFil1, ipoin, Fi1.LastParameter(), isVertex);
          DStr.ChangeCurveInterferences(IcFil1).Append(Interfp3);
        }
      }
      Ipoin1    = ipoin;
      isVertex1 = isVertex;
    }

    IcFil2 = Fi2.LineIndex();
    if (IcFil2 != 0)
    {
      // Indice and type of the point in End
      int  ipoin;
      bool isVertex = Fd->VertexLastOnS2().IsVertex();
      if (j == SeqFil.Length())
      {
        ipoin = CorDat->IndexLastPointOnS2();
      }
      else if (j == (SeqFil.Length() - 1) && /*Closed &&*/
               (DStr.Curve(SeqFil.Last()->InterferenceOnS2().LineIndex()).Curve().IsNull()))
      {
        if (Closed)
        {
          ipoin    = CorDat->IndexFirstPointOnS2();
          isVertex = SeqFil(1)->VertexFirstOnS2().IsVertex();
        }
        else
        {
          ipoin    = CorDat->IndexLastPointOnS2();
          isVertex = SeqFil.Last()->VertexLastOnS2().IsVertex();
        }
      }
      else if (DStr.Curve(IcFil2).Curve().IsNull())
      { // Rotation !!
        ipoin    = Ipoin2;
        isVertex = isVertex2;
      }
      else if (Fd->VertexLastOnS2().Point().IsEqual(Fd->VertexLastOnS1().Point(), 0))
      { // Pinch !!
        ipoin    = Ipoin1;
        isVertex = isVertex1;
      }
      else if (((j == 1) || (j == SeqFil.Length() - 1))
               && ((Fd->VertexLastOnS2().Point().IsEqual(SeqFil(1)->VertexFirstOnS2().Point(),
                                                         1.e-7))
                   || (Fd->VertexLastOnS2().Point().IsEqual(
                     SeqFil(SeqFil.Length())->VertexLastOnS2().Point(),
                     1.e-7))))
      {
        // Case of SurfData cut in "Triangular" way.
        ipoin = CorDat->IndexLastPointOnS2();

        // eap, Apr 29 2002, occ 293
      }
      else if (isInDS2 && findIndexPoint(DStr, Fd, 2, ipoin))
      {
      }
      else
      {
        ipoin = ChFi3d_IndexPointInDS(Fd->VertexLastOnS2(), DStr);
      }

      Ishape2 = Fd->IndexOfS2();
      bool aHandledCliff2 = false;
      if (theCliffPlans != nullptr && theCliffPlans->IsBound(Isurf) && Ishape2 > 0)
      {
        const ChFi3d_CliffPlan& aPlan = theCliffPlans->Find(Isurf);
        if (aPlan.HasOverhang && aPlan.CliffSide == 2)
        {
          aHandledCliff2 = ChFi3d_FilCliffNotchSideInDS(DStr,
                                                        reglist,
                                                        theEFMap,
                                                        Isurf,
                                                        Ishape2,
                                                        Fi2,
                                                        trafil2,
                                                        Ipoin2,
                                                        isVertex2,
                                                        ipoin,
                                                        isVertex,
                                                        aPlan,
                                                        tol3d,
                                                        tol2d);
        }
      }
      const bool aIsCliffPlan2 = (theCliffPlans != nullptr && theCliffPlans->IsBound(Isurf));
      if (!aHandledCliff2)
      {
        aHandledCliff2 = (aIsCliffPlan2 || Fd->IsCliff1() || Fd->IsCliff2()) && Ishape2 > 0
                         && ChFi3d_FilCliffSideInDS(DStr,
                                                    theEFMap,
                                                    Isurf,
                                                    Ishape2,
                                                    Fi2,
                                                    trafil2,
                                                    Ipoin2,
                                                    isVertex2,
                                                    ipoin,
                                                    isVertex,
                                                    tol3d);
      }

      if (!aHandledCliff2)
      {
        Interfc4 = ChFi3d_FilCurveInDS(IcFil2, Isurf, Fi2.PCurveOnSurf(), trafil2);
        DStr.ChangeSurfaceInterferences(Isurf).Append(Interfc4);
        // Case of degenerated edge : pcurve is associated via SCI
        // to TopOpeBRepDSCurve.
        TopOpeBRepDS_Curve& cc = DStr.ChangeCurve(IcFil2);
        if (cc.Curve().IsNull())
        {
          occ::handle<TopOpeBRepDS_Interference> bidinterf;
          cc.SetSCI(Interfc4, bidinterf);
        }
        else
        {
          ChFiDS_Regul regon2;
          regon2.SetCurve(IcFil2);
          regon2.SetS1(Isurf, false);
          if (Ishape2 < 0)
          {
            Ishape2 = -Ishape2;
            regon2.SetS2(Ishape2, false);
            Interfc2 = ChFi3d_FilCurveInDS(IcFil2, Ishape2, Fi2.PCurveOnFace(), Fi2.Transition());
            DStr.ChangeSurfaceInterferences(Ishape2).Append(Interfc2);
          }
          else if (Ishape2 > 0)
          {
            regon2.SetS2(Ishape2, true);
            Interfc2 = ChFi3d_FilCurveInDS(IcFil2, Ishape2, Fi2.PCurveOnFace(), Fi2.Transition());
            DStr.ChangeShapeInterferences(Ishape2).Append(Interfc2);
          }
          if (!Fd->IsCliff2())
          {
            reglist.Append(regon2);
          }
        }

        NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& Li =
          DStr.ChangeCurveInterferences(IcFil2);

        if (!ChFi3d_Contains(Li, IcFil2, Ipoin2))
        {
          Interfp2 =
            ChFi3d_FilPointInDS(TopAbs_FORWARD, IcFil2, Ipoin2, Fi2.FirstParameter(), isVertex2);
          DStr.ChangeCurveInterferences(IcFil2).Append(Interfp2);
        }
        if (ipoin == Ipoin2 || !ChFi3d_Contains(Li, IcFil2, ipoin))
        {
          Interfp4 =
            ChFi3d_FilPointInDS(TopAbs_REVERSED, IcFil2, ipoin, Fi2.LastParameter(), isVertex);
          DStr.ChangeCurveInterferences(IcFil2).Append(Interfp4);
        }
      }
      Ipoin2    = ipoin;
      isVertex2 = isVertex;
    }

    ET1 = trafil1;
    if (j == SeqFil.Length())
    {
      if (!isInDS2)
      {
        Icurv = CorDat->LastCurve();
        if (Closed && !Singulier_en_Bout && (Ipoin1 != Ipoin2))
        {
          regcout.SetS2(Isurf, false);
          reglist.Append(regcout);
        }
        PCurv = CorDat->LastPCurve();
        ET1   = TopAbs::Compose(ET1, CorDat->LastPCurveOrientation());
        CorDat->LastParameters(Pardeb, Parfin);
        NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& Li =
          DStr.ChangeCurveInterferences(Icurv);
        if (Li.IsEmpty())
        {
          if (CorDat->LastPCurveOrientation() == TopAbs_REVERSED)
          {
            Interfp5 = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv, Ipoin1, Parfin, isVertex1);
            Interfp6 = ChFi3d_FilPointInDS(TopAbs_FORWARD, Icurv, Ipoin2, Pardeb, isVertex2);
          }
          else
          {
            Interfp5 = ChFi3d_FilPointInDS(TopAbs_FORWARD, Icurv, Ipoin1, Pardeb, isVertex1);
            Interfp6 = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv, Ipoin2, Parfin, isVertex2);
          }
          Li.Append(Interfp5);
          Li.Append(Interfp6);
        }
        Interfc1 = ChFi3d_FilCurveInDS(Icurv, Isurf, PCurv, ET1);
        DStr.ChangeSurfaceInterferences(Isurf).Append(Interfc1);
        if (Ipoin1 == Ipoin2)
        {
          TopOpeBRepDS_Curve& TCurv = DStr.ChangeCurve(Icurv);
          TCurv.ChangeCurve().Nullify();
          occ::handle<TopOpeBRepDS_Interference> bidinterf;
          TCurv.SetSCI(Interfc1, bidinterf);
          //         bidinterf = TCurv.GetSCI1();
          //	  TCurv.SetSCI(bidinterf, Interfc1);
        }
      }
    }
    else
    {
      //      Degene = (Fd->VertexLastOnS1().Point().IsEqual(
      //                Fd->VertexLastOnS2().Point(), 0) );

      // eap, Apr 29 2002, occ 293
      if (!isInDS2)
      {

        occ::handle<Geom_Curve> C3d;
        double                  tolreached;
        ChFi3d_ComputeArete(
          Fd->VertexLastOnS1(),
          Fd->InterferenceOnS1().PCurveOnSurf()->Value(Fd->InterferenceOnS1().LastParameter()),
          Fd->VertexLastOnS2(),
          Fd->InterferenceOnS2().PCurveOnSurf()->Value(Fd->InterferenceOnS2().LastParameter()),
          DStr.Surface(Fd->Surf()).Surface(),
          C3d,
          PCurv,
          Pardeb,
          Parfin,
          tol3d,
          tol2d,
          tolreached,
          0);
        Crv   = TopOpeBRepDS_Curve(C3d, tolreached);
        Icurv = DStr.AddCurve(Crv);
        regfilfil.SetCurve(Icurv);
        regfilfil.SetS1(Isurf, false);
        Interfp5 = ChFi3d_FilPointInDS(TopAbs_FORWARD, Icurv, Ipoin1, Pardeb, isVertex1);
        DStr.ChangeCurveInterferences(Icurv).Append(Interfp5);
        Interfp6 = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv, Ipoin2, Parfin, isVertex2);
        DStr.ChangeCurveInterferences(Icurv).Append(Interfp6);
        Interfc1 = ChFi3d_FilCurveInDS(Icurv, Isurf, PCurv, ET1);
        DStr.ChangeSurfaceInterferences(Isurf).Append(Interfc1);
      }
    }

    Degene = V3.Point().IsEqual(V4.Point(), 0);

    // Processing of degenerated case
    if (Degene)
    {
      // Queue de Billard
      bool Vertex = (V3.IsVertex()) && (V4.IsVertex());
      if (!Vertex)
      {
      }
      else
      {
        // The edge of the spine starting on this vertex is removed.
        bool               Trouve = false;
        TopoDS_Edge        Arcspine;
        TopAbs_Orientation OVtx = TopAbs_FORWARD;
        BoutdeVtx               = V3.Vertex();

        while (NumEdge <= spine->NbEdges() && !Trouve)
        {
          Arcspine = spine->Edges(NumEdge);
          for (ex.Init(Arcspine.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); ex.More() && (!Trouve);
               ex.Next())
          {
            if (BoutdeVtx.IsSame(ex.Current()))
            {
              OVtx = ex.Current().Orientation();
              if (Closed && (NumEdge == 1))
              {
                Trouve = (spine->NbEdges() == 1);
              }
              else
              {
                Trouve = true;
              }
            }
          }
          if (!Trouve)
          {
            NumEdge++; // Go to the next edge
          }
        }
        int IArcspine = DStr.AddShape(Arcspine);
        int IVtx;
        if (j == SeqFil.Length())
        {
          IVtx = CorDat->IndexLastPointOnS1();
        }
        else
        {
          IVtx = DStr.AddShape(BoutdeVtx);
        }
        OVtx          = TopAbs::Reverse(OVtx);
        double parVtx = BRep_Tool::Parameter(BoutdeVtx, Arcspine);
        occ::handle<TopOpeBRepDS_CurvePointInterference> interfv =
          ChFi3d_FilVertexInDS(OVtx, IArcspine, IVtx, parVtx);
        DStr.ChangeShapeInterferences(IArcspine).Append(interfv);
      }
    } // end of degenerated case
    else if (!Closed || j != SeqFil.Length())
    {
      // Processing of interference Point / Edges
      if (V3.IsOnArc())
      {
        if (!(V3.IsVertex() && Fd->IsOnCurve1()))
        {
          Iarc1 = DStr.AddShape(V3.Arc());
          if (!ChFi3d_Contains(DStr.ShapeInterferences(Iarc1), Iarc1, Ipoin1, V3.IsVertex(), true))
          {
            occ::handle<TopOpeBRepDS_CurvePointInterference> Interfpp =
              ChFi3d_FilPointInDS(V3.TransitionOnArc(),
                                  Iarc1,
                                  Ipoin1,
                                  V3.ParameterOnArc(),
                                  V3.IsVertex());
            DStr.ChangeShapeInterferences(V3.Arc()).Append(Interfpp);
          }
        }
      }

      if (V4.IsOnArc())
      {
        if (!(V4.IsVertex() && Fd->IsOnCurve2()))
        {
          Iarc2 = DStr.AddShape(V4.Arc());
          if (!ChFi3d_Contains(DStr.ShapeInterferences(Iarc2), Iarc2, Ipoin2, V4.IsVertex(), true))
          {
            occ::handle<TopOpeBRepDS_CurvePointInterference> Intfpp =
              ChFi3d_FilPointInDS(V4.TransitionOnArc(),
                                  Iarc2,
                                  Ipoin2,
                                  V4.ParameterOnArc(),
                                  V4.IsVertex());
            DStr.ChangeShapeInterferences(V4.Arc()).Append(Intfpp);
          }
        }
      }
    }
  }
}

//=======================================================================
// function : StripeEdgeInter
// purpose  : This function examines two stripes for an intersection
//           between curves of interference with faces. If the intersection
//           exists, it will cause bad result, so it's better to quit.
// remark   : If someone somewhen computes the interference between stripes,
//           this function will become useless.
// author   : akm, 06/02/02. Against bug OCC119.
//=======================================================================
void ChFi3d_StripeEdgeInter(const occ::handle<ChFiDS_Stripe>& theStripe1,
                            const occ::handle<ChFiDS_Stripe>& theStripe2,
                            TopOpeBRepDS_DataStructure&       DStr,
                            const double                      tol2d)
{
  // Do not check the stripeshaving common corner points
  for (int iSur1 = 1; iSur1 <= 2; iSur1++)
  {
    for (int iSur2 = 1; iSur2 <= 2; iSur2++)
    {
      if (theStripe1->IndexPoint(false, iSur1) == theStripe2->IndexPoint(false, iSur2)
          || theStripe1->IndexPoint(false, iSur1) == theStripe2->IndexPoint(true, iSur2)
          || theStripe1->IndexPoint(true, iSur1) == theStripe2->IndexPoint(false, iSur2)
          || theStripe1->IndexPoint(true, iSur1) == theStripe2->IndexPoint(true, iSur2))
      {
        return;
      }
    }
  }

  occ::handle<NCollection_HSequence<occ::handle<ChFiDS_SurfData>>> aSurDat1 =
    theStripe1->SetOfSurfData();
  occ::handle<NCollection_HSequence<occ::handle<ChFiDS_SurfData>>> aSurDat2 =
    theStripe2->SetOfSurfData();

  Geom2dInt_GInter anIntersector;
  int              iPart1, iPart2;
  int              Ishape11, Ishape12, Ishape21, Ishape22;
  // Loop on parts of the first stripe
  for (iPart1 = 1; iPart1 <= aSurDat1->Length(); iPart1++)
  {
    occ::handle<ChFiDS_SurfData> aDat1 = aSurDat1->Value(iPart1);
    Ishape11                           = aDat1->IndexOfS1();
    Ishape12                           = aDat1->IndexOfS2();
    // Loop on parts of the second stripe
    for (iPart2 = 1; iPart2 <= aSurDat2->Length(); iPart2++)
    {
      occ::handle<ChFiDS_SurfData> aDat2 = aSurDat2->Value(iPart2);
      Ishape21                           = aDat2->IndexOfS1();
      Ishape22                           = aDat2->IndexOfS2();

      // Find those FaceInterferences able to intersect
      ChFiDS_FaceInterference aFI1, aFI2;
      if (Ishape11 == Ishape21)
      {
        aFI1 = aDat1->InterferenceOnS1();
        aFI2 = aDat2->InterferenceOnS1();
      }
      else if (Ishape11 == Ishape22)
      {
        aFI1 = aDat1->InterferenceOnS1();
        aFI2 = aDat2->InterferenceOnS2();
      }
      else if (Ishape12 == Ishape21)
      {
        aFI1 = aDat1->InterferenceOnS2();
        aFI2 = aDat2->InterferenceOnS1();
      }
      else if (Ishape12 == Ishape22)
      {
        aFI1 = aDat1->InterferenceOnS2();
        aFI2 = aDat2->InterferenceOnS2();
      }
      else
      {
        // No common faces
        continue;
      }

      if (IsEqual(aFI1.FirstParameter(), aFI1.LastParameter())
          || IsEqual(aFI2.FirstParameter(), aFI2.LastParameter()) || aFI1.PCurveOnFace().IsNull()
          || aFI2.PCurveOnFace().IsNull())
      {
        // Do not waste time on degenerates
        continue;
      }
      // Examine for intersections
      Geom2dAdaptor_Curve aPCurve1(aFI1.PCurveOnFace(),
                                   aFI1.FirstParameter(),
                                   aFI1.LastParameter());
      Geom2dAdaptor_Curve aPCurve2(aFI2.PCurveOnFace(),
                                   aFI2.FirstParameter(),
                                   aFI2.LastParameter());
      anIntersector.Perform(aPCurve1, aPCurve2, tol2d, Precision::PConfusion());
      if (anIntersector.NbSegments() > 0 || anIntersector.NbPoints() > 0)
      {
        if (const char* aOutDir = std::getenv("OCCT_DEBUG_SSI_OUT"))
        {
          occ::handle<Geom_Surface> S1 = DStr.Surface(aDat1->Surf()).Surface();
          occ::handle<Geom_Surface> S2 = DStr.Surface(aDat2->Surf()).Surface();
          TopoDS_Face               F1, F2;
          BRep_Builder              aB;
          aB.MakeFace(F1, S1, Precision::Confusion());
          aB.MakeFace(F2, S2, Precision::Confusion());
          BRepTools::Write(F1, (std::string(aOutDir) + "/blend1.brep").c_str());
          BRepTools::Write(F2, (std::string(aOutDir) + "/blend2.brep").c_str());
        }
        throw StdFail_NotDone("StripeEdgeInter : fillets have too big radiuses");
      }
    }
  }
}

//=================================================================================================

int ChFi3d_IndexOfSurfData(const TopoDS_Vertex& V1, const occ::handle<ChFiDS_Stripe>& CD, int& sens)
{
  occ::handle<ChFiDS_Spine> spine = CD->Spine();
  int                       Index = 0;
  sens                            = 1;
  TopoDS_Vertex      Vref;
  const TopoDS_Edge& E = spine->Edges(1);
  if (E.Orientation() == TopAbs_REVERSED)
  {
    Vref = TopExp::LastVertex(E);
  }
  else
  {
    Vref = TopExp::FirstVertex(E);
  }
  if (Vref.IsSame(V1))
  {
    Index = 1;
  }
  else
  {
    const TopoDS_Edge& E1 = spine->Edges(spine->NbEdges());
    if (E1.Orientation() == TopAbs_REVERSED)
    {
      Vref = TopExp::FirstVertex(E1);
    }
    else
    {
      Vref = TopExp::LastVertex(E1);
    }
    sens = -1;
    if (CD->SetOfSurfData().IsNull())
    {
      return 0;
    }
    else if (Vref.IsSame(V1))
    {
      Index = CD->SetOfSurfData()->Length();
    }
    else
    {
      throw Standard_ConstructionError("ChFi3d_IndexOfSurfData() - wrong construction parameters");
    }
  }
  return Index;
}

//=================================================================================================

TopoDS_Edge ChFi3d_EdgeFromV1(const TopoDS_Vertex&              V1,
                              const occ::handle<ChFiDS_Stripe>& CD,
                              int&                              sens)
{
  occ::handle<ChFiDS_Spine> spine = CD->Spine();
  sens                            = 1;
  TopoDS_Vertex      Vref;
  const TopoDS_Edge& E = spine->Edges(1);
  if (E.Orientation() == TopAbs_REVERSED)
  {
    Vref = TopExp::LastVertex(E);
  }
  else
  {
    Vref = TopExp::FirstVertex(E);
  }
  if (Vref.IsSame(V1))
  {
    return E;
  }
  else
  {
    const TopoDS_Edge& E1 = spine->Edges(spine->NbEdges());
    if (E1.Orientation() == TopAbs_REVERSED)
    {
      Vref = TopExp::FirstVertex(E1);
    }
    else
    {
      Vref = TopExp::LastVertex(E1);
    }
    sens = -1;
    if (Vref.IsSame(V1))
    {
      return E1;
    }
    else
    {
      throw Standard_ConstructionError("ChFi3d_IndexOfSurfData() - wrong construction parameters");
    }
  }
}

//=================================================================================================

double ChFi3d_ConvTol2dToTol3d(const occ::handle<Adaptor3d_Surface>& S, const double tol2d)
{
  double ures     = S->UResolution(1.e-7);
  double vres     = S->VResolution(1.e-7);
  double uresto3d = 1.e-7 * tol2d / ures;
  double vresto3d = 1.e-7 * tol2d / vres;
  return std::max(uresto3d, vresto3d);
}

//=======================================================================
// function : EvalTolReached
// purpose  : The function above is too hard because
//           parametrization of surfaces is not homogeneous.
//=======================================================================

double ChFi3d_EvalTolReached(const occ::handle<Adaptor3d_Surface>& S1,
                             const occ::handle<Geom2d_Curve>&      pc1,
                             const occ::handle<Adaptor3d_Surface>& S2,
                             const occ::handle<Geom2d_Curve>&      pc2,
                             const occ::handle<Geom_Curve>&        C)
{
  double distmax = 0.;

  double f    = C->FirstParameter();
  double l    = C->LastParameter();
  int    nbp  = 45;
  double step = 1. / (nbp - 1);
  for (int i = 0; i < nbp; i++)
  {
    double t, u, v;
    t = step * i;
    t = (1 - t) * f + t * l;
    pc1->Value(t).Coord(u, v);
    gp_Pnt pS1 = S1->Value(u, v);
    pc2->Value(t).Coord(u, v);
    gp_Pnt pS2 = S2->Value(u, v);
    gp_Pnt pC  = C->Value(t);
    double d   = pS1.SquareDistance(pC);
    if (d > distmax)
    {
      distmax = d;
    }
    d = pS2.SquareDistance(pC);
    if (d > distmax)
    {
      distmax = d;
    }
    d = pS1.SquareDistance(pS2);
    if (d > distmax)
    {
      distmax = d;
    }
  }
  distmax = 1.5 * sqrt(distmax);
  distmax = std::max(distmax, Precision::Confusion());
  return distmax;
}

//=================================================================================================

occ::handle<Geom_Surface> trsfsurf(const occ::handle<Adaptor3d_Surface>& HS,
                                   occ::handle<Adaptor3d_TopolTool>& /*dom*/)
{
  // Pour l utilisation des domaines voir avec BUBUCH!!
  occ::handle<Geom_Surface>        res;
  occ::handle<BRepAdaptor_Surface> hbs = occ::down_cast<BRepAdaptor_Surface>(HS);
  occ::handle<GeomAdaptor_Surface> hgs = occ::down_cast<GeomAdaptor_Surface>(HS);
  if (!hbs.IsNull())
  {
    res = hbs->GeomSurfaceTransformed();
  }
  else if (!hgs.IsNull())
  {
    res = hgs->Surface();
  }
  occ::handle<Geom_RectangularTrimmedSurface> tr =
    occ::down_cast<Geom_RectangularTrimmedSurface>(res);
  if (!tr.IsNull())
  {
    res = tr->BasisSurface();
  }

  double U1 = HS->FirstUParameter(), U2 = HS->LastUParameter();
  double V1 = HS->FirstVParameter(), V2 = HS->LastVParameter();
  if (!res.IsNull())
  {
    // Protection against Construction Errors
    double u1, u2, v1, v2;
    res->Bounds(u1, u2, v1, v2);
    if (!res->IsUPeriodic())
    {
      if (U1 < u1)
      {
        U1 = u1;
      }
      if (U2 > u2)
      {
        U2 = u2;
      }
    }
    if (!res->IsVPeriodic())
    {
      if (V1 < v1)
      {
        V1 = v1;
      }
      if (V2 > v2)
      {
        V2 = v2;
      }
    }
    res = new Geom_RectangularTrimmedSurface(res, U1, U2, V1, V2);
  }
  //  occ::handle<GeomAdaptor_Surface> temp = new GeomAdaptor_Surface(res,U1,U2,V1,V2);
  //  dom = new Adaptor3d_TopolTool(temp);
  return res;
}

//=======================================================================
// function : CurveCleaner
// purpose  : Makes a BSpline as much continued as possible
//           at a given tolerance
//=======================================================================
static void CurveCleaner(occ::handle<Geom_BSplineCurve>& BS, const double Tol, const int MultMin)

{
  double    tol = Tol;
  int       Mult, ii;
  const int NbK = BS->NbKnots();

  for (Mult = BS->Degree(); Mult > MultMin; Mult--)
  {
    tol *= 0.5; // Progressive reduction
    for (ii = NbK; ii > 1; ii--)
    {
      if (BS->Multiplicity(ii) == Mult)
      {
        BS->RemoveKnot(ii, Mult - 1, tol);
      }
    }
  }
}

//=======================================================================
// function : ComputeCurves
// purpose  : Calculates intersection between two HSurfaces.
//           It is necessary to know the extremities of intersection and
//           the surfaces should be processed at input
//           to fit as good as possible (neither too close nor too far)
//           the points of beginning and end of the intersection.
//           The analytic intersections are processed separately.
//           <wholeCurv> means that the resulting curve is restricted by
//           boundaries of input surfaces (eap 30 May occ354)
//=======================================================================
bool ChFi3d_ComputeCurves(const occ::handle<Adaptor3d_Surface>& S1,
                          const occ::handle<Adaptor3d_Surface>& S2,
                          const NCollection_Array1<double>&     Pardeb,
                          const NCollection_Array1<double>&     Parfin,
                          occ::handle<Geom_Curve>&              C3d,
                          occ::handle<Geom2d_Curve>&            Pc1,
                          occ::handle<Geom2d_Curve>&            Pc2,
                          const double                          tol3d,
                          const double                          tol2d,
                          double&                               tolreached,
                          const bool                            wholeCurv)
{
  gp_Pnt pdeb1 = S1->Value(Pardeb(1), Pardeb(2));
  gp_Pnt pfin1 = S1->Value(Parfin(1), Parfin(2));
  gp_Pnt pdeb2 = S2->Value(Pardeb(3), Pardeb(4));
  gp_Pnt pfin2 = S2->Value(Parfin(3), Parfin(4));

  double distrefdeb = pdeb1.Distance(pdeb2); // checks the worthiness
  double distreffin = pfin1.Distance(pfin2); // of input data
  if (distrefdeb < tol3d)
  {
    distrefdeb = tol3d;
  }
  if (distreffin < tol3d)
  {
    distreffin = tol3d;
  }

  gp_Pnt pdeb, pfin;
  pdeb.SetXYZ(0.5 * (pdeb1.XYZ() + pdeb2.XYZ()));
  pfin.SetXYZ(0.5 * (pfin1.XYZ() + pfin2.XYZ()));

  double distref = 0.005 * pdeb.Distance(pfin);
  if (distref < distrefdeb)
  {
    distref = distrefdeb;
  }
  if (distref < distreffin)
  {
    distref = distreffin;
  }

  // Some analytic cases are processed separately.
  // To reorientate the result of the analythic intersection,
  // it is stated that the beginning of the tangent should be
  // in the direction of the start/end line.
  gp_Vec Vint, Vref(pdeb, pfin);
  gp_Pnt Pbid;
  double Udeb = 0., Ufin = 0.;
  double tolr1, tolr2;
  tolr1 = tolr2 = tolreached = tol3d;
  if ((S1->GetType() == GeomAbs_Cylinder && S2->GetType() == GeomAbs_Plane)
      || (S1->GetType() == GeomAbs_Plane && S2->GetType() == GeomAbs_Cylinder))
  {
    gp_Pln      pl;
    gp_Cylinder cyl;
    if (S1->GetType() == GeomAbs_Plane)
    {
      pl  = S1->Plane();
      cyl = S2->Cylinder();
    }
    else
    {
      pl  = S2->Plane();
      cyl = S1->Cylinder();
    }
    IntAna_QuadQuadGeo ImpKK(pl, cyl, Precision::Angular(), tol3d);
    bool               isIntDone = ImpKK.IsDone();

    if (ImpKK.TypeInter() == IntAna_Ellipse)
    {
      const gp_Elips anEl    = ImpKK.Ellipse(1);
      const double   aMajorR = anEl.MajorRadius();
      const double   aMinorR = anEl.MinorRadius();
      isIntDone              = (aMajorR < 100000.0 * aMinorR);
    }

    if (isIntDone)
    {
      bool c1line = false;
      switch (ImpKK.TypeInter())
      {
        case IntAna_Line: {
          c1line       = true;
          int    nbsol = ImpKK.NbSolutions();
          gp_Lin C1;
          for (int ilin = 1; ilin <= nbsol; ilin++)
          {
            C1           = ImpKK.Line(ilin);
            Udeb         = ElCLib::Parameter(C1, pdeb);
            gp_Pnt ptest = ElCLib::Value(Udeb, C1);
            if (ptest.Distance(pdeb) < tol3d)
            {
              break;
            }
          }
          Ufin = ElCLib::Parameter(C1, pfin);
          C3d  = new Geom_Line(C1);
          ElCLib::D1(Udeb, C1, Pbid, Vint);
        }
        break;
        case IntAna_Circle: {
          gp_Circ C1 = ImpKK.Circle(1);
          C3d        = new Geom_Circle(C1);
          Udeb       = ElCLib::Parameter(C1, pdeb);
          Ufin       = ElCLib::Parameter(C1, pfin);
          ElCLib::D1(Udeb, C1, Pbid, Vint);
        }
        break;
        case IntAna_Ellipse: {
          gp_Elips C1 = ImpKK.Ellipse(1);
          C3d         = new Geom_Ellipse(C1);
          Udeb        = ElCLib::Parameter(C1, pdeb);
          Ufin        = ElCLib::Parameter(C1, pfin);
          ElCLib::D1(Udeb, C1, Pbid, Vint);
        }
        break;
        default:
          break;
      }
      if (Vint.Dot(Vref) < 0)
      {
        C3d->Reverse();
        if (c1line)
        {
          Udeb = -Udeb;
          Ufin = -Ufin;
        }
        else
        {
          Udeb = 2 * M_PI - Udeb;
          Ufin = 2 * M_PI - Ufin;
        }
      }
      if (!c1line)
      {
        ElCLib::AdjustPeriodic(0., 2 * M_PI, Precision::Angular(), Udeb, Ufin);
      }
      occ::handle<GeomAdaptor_Curve> HC = new GeomAdaptor_Curve();
      HC->Load(C3d, Udeb, Ufin);
      ChFi3d_ProjectPCurv(HC, S1, Pc1, tol3d, tolr1);
      if (S1->GetType() == GeomAbs_Cylinder)
      {
        double x, y;
        Pc1->Value(Udeb).Coord(x, y);
        x = Pardeb(1) - x;
        y = Pardeb(2) - y;
        if (std::abs(x) >= tol2d || std::abs(y) >= tol2d)
        {
          Pc1->Translate(gp_Vec2d(x, y));
        }
      }
      ChFi3d_ProjectPCurv(HC, S2, Pc2, tol3d, tolr2);
      if (S2->GetType() == GeomAbs_Cylinder)
      {
        double x, y;
        Pc2->Value(Udeb).Coord(x, y);
        x = Pardeb(3) - x;
        y = Pardeb(4) - y;
        if (std::abs(x) >= tol2d || std::abs(y) >= tol2d)
        {
          Pc2->Translate(gp_Vec2d(x, y));
        }
      }
      C3d        = new Geom_TrimmedCurve(C3d, Udeb, Ufin);
      tolreached = 1.5 * std::max(tolr1, tolr2);
      tolreached = std::min(tolreached, ChFi3d_EvalTolReached(S1, Pc1, S2, Pc2, C3d));
      return true;
    }
  }
  else if (S1->GetType() == GeomAbs_Plane && S2->GetType() == GeomAbs_Plane)
  {
    IntAna_QuadQuadGeo LInt(S1->Plane(), S2->Plane(), Precision::Angular(), tol3d);
    if (LInt.IsDone())
    {
      gp_Lin L = LInt.Line(1);
      C3d      = new Geom_Line(L);
      Udeb     = ElCLib::Parameter(L, pdeb);
      Ufin     = ElCLib::Parameter(L, pfin);
      ElCLib::D1(Udeb, L, Pbid, Vint);
      if (Vint.Dot(Vref) < 0)
      {
        C3d->Reverse();
        Udeb = -Udeb;
        Ufin = -Ufin;
      }
      occ::handle<GeomAdaptor_Curve> HC = new GeomAdaptor_Curve();
      HC->Load(C3d, Udeb, Ufin);
      ChFi3d_ProjectPCurv(HC, S1, Pc1, tol3d, tolr1);
      ChFi3d_ProjectPCurv(HC, S2, Pc2, tol3d, tolr2);
      C3d = new Geom_TrimmedCurve(C3d, Udeb, Ufin);
      return true;
    }
  }
  else
  {
    // here GeomInt is approached.
    occ::handle<Adaptor3d_TopolTool> dom1, dom2;
    occ::handle<Geom_Surface>        gs1 = trsfsurf(S1, dom1);
    occ::handle<Geom_Surface>        gs2 = trsfsurf(S2, dom2);
    int                              nbl;
    if (!gs1.IsNull() && !gs2.IsNull())
    {
      GeomInt_IntSS inter;
      //  Modified by skv - Fri Oct 24 14:24:47 2003 OCC4077 Begin
      //       double tolap = 1.e-7;//car l approx de la wline est faite dans [0,1]
      // Set the lowest tolerance which is used in new boolean operations.
      double tolap = 2.e-7;
      //  Modified by skv - Fri Oct 24 14:24:48 2003 OCC4077 End
      inter.Perform(gs1, gs2, tolap, true, true, true);
      if (inter.IsDone())
      {
        nbl = inter.NbLines();
#if defined(IRIX) || defined(__sgi)
        if (nbl == 0)
        {

          //  solution of adjustment for SGI
          //  if the intersection of gs1 with gs2 does not work
          //  then the intersection of gs2 with gs1 is attempted.

          inter.Perform(gs2, gs1, tolap, 1, 1, 1);
          //          inter.Perform(gs2,dom2,gs1,dom1,tolap,1,1,1);
          if (!inter.IsDone())
            return false;
          nbl = inter.NbLines();

          //  if GeomInt does not make the intersection the solution of adjustment
          //  is not attempted
          if (nbl == 0)
            return false;
        }
#endif
        GeomAPI_ProjectPointOnCurve proj;
        for (int ilin = 1; ilin <= nbl; ilin++)
        {
          if (inter.HasLineOnS1(ilin) && inter.HasLineOnS2(ilin))
          {
            C3d = inter.Line(ilin);
            Pc1 = inter.LineOnS1(ilin);
            Pc2 = inter.LineOnS2(ilin);
            gp_Pnt ptestdeb, ptestfin;
            double Uf = 0., Ul = 0.;
            if (wholeCurv)
            {
              Uf       = C3d->FirstParameter();
              Ul       = C3d->LastParameter();
              ptestdeb = C3d->Value(Uf);
              ptestfin = C3d->Value(Ul);
            }
            else
            {
              // find end parameters
              bool failedF, failedL;
              failedF = failedL = false;
              proj.Init(pdeb1, C3d);
              if (proj.NbPoints() == 0 && distrefdeb > Precision::Confusion())
              {
                proj.Perform(pdeb2);
              }
              if (proj.NbPoints() == 0)
              {
                failedF = true;
              }
              else
              {
                Uf = proj.LowerDistanceParameter();
              }
              proj.Perform(pfin1);
              if (proj.NbPoints() == 0 && distreffin > Precision::Confusion())
              {
                proj.Perform(pfin2);
              }
              if (proj.NbPoints() == 0)
              {
                failedL = true;
              }
              else
              {
                Ul = proj.LowerDistanceParameter();
              }

              if (failedF && failedL)
              {
                Uf = C3d->FirstParameter();
                Ul = C3d->LastParameter();
              }
              else if (failedF || failedL)
              {
                // select right end parameter
                double Uok = failedF ? Ul : Uf;
                double U1 = C3d->FirstParameter(), U2 = C3d->LastParameter();
                Uok = std::abs(Uok - U1) > std::abs(Uok - U2) ? U1 : U2;
                if (failedF)
                {
                  Uf = Uok;
                }
                else
                {
                  Ul = Uok;
                }
              }
              else
              { // both projected, but where?
                if (std::abs(Uf - Ul) < Precision::PConfusion())
                {
                  continue;
                }
              }
              ptestdeb = C3d->Value(Uf);
              ptestfin = C3d->Value(Ul);
              if (C3d->IsPeriodic() && !(failedF && failedL))
              {
                // assure the same order of ends, otherwise TrimmedCurve will take
                // the other part of C3d
                gp_Pnt Ptmp;
                gp_Vec DirOld, DirNew(ptestdeb, ptestfin);
                C3d->D1(Uf, Ptmp, DirOld);
                if (DirOld * DirNew < 0)
                {
                  double Utmp = Uf;
                  Uf          = Ul;
                  Ul          = Utmp;
                  Ptmp        = ptestdeb;
                  ptestdeb    = ptestfin;
                  ptestfin    = Ptmp;
                }
              }
            }
            C3d = new Geom_TrimmedCurve(C3d, Uf, Ul);
            Pc1 = new Geom2d_TrimmedCurve(Pc1, Uf, Ul);
            Pc2 = new Geom2d_TrimmedCurve(Pc2, Uf, Ul);
            // is it necessary to invert ?
            double DistDebToDeb = ptestdeb.Distance(pdeb);
            double DistDebToFin = ptestdeb.Distance(pfin);
            double DistFinToFin = ptestfin.Distance(pfin);
            double DistFinToDeb = ptestfin.Distance(pdeb);

            if (DistDebToDeb > DistDebToFin && DistFinToFin > DistFinToDeb)
            {
              C3d->Reverse();
              Pc1->Reverse();
              Pc2->Reverse();
              ptestdeb     = C3d->Value(C3d->FirstParameter());
              ptestfin     = C3d->Value(C3d->LastParameter());
              DistDebToDeb = ptestdeb.Distance(pdeb);
              DistFinToFin = ptestfin.Distance(pfin);
            }
            if (DistDebToDeb < distref && DistFinToFin < distref)
            {
              Uf = C3d->FirstParameter();
              Ul = C3d->LastParameter();
              ChFi3d_ReparamPcurv(Uf, Ul, Pc1);
              ChFi3d_ReparamPcurv(Uf, Ul, Pc2);
              double x, y;
              Pc1->Value(Uf).Coord(x, y);
              x = Pardeb(1) - x;
              y = Pardeb(2) - y;
              if (std::abs(x) > tol2d || std::abs(y) > tol2d)
              {
                Pc1->Translate(gp_Vec2d(x, y));
              }
              Pc2->Value(Uf).Coord(x, y);
              x = Pardeb(3) - x;
              y = Pardeb(4) - y;
              if (std::abs(x) > tol2d || std::abs(y) > tol2d)
              {
                Pc2->Translate(gp_Vec2d(x, y));
              }
              tolreached = ChFi3d_EvalTolReached(S1, Pc1, S2, Pc2, C3d);
              return true;
            }
          }
        }
      }
    }
  }

  // At this stage :
  // classic intersections have failed, the path is approached in vain.

  double Step = 0.1;
  for (;;)
  {
    // Attention the parameters of arrow for the path and
    // the tolerance for the approximation can't be taken as those of the
    // Builder, so they are reestimated as much as possible.
    double           fleche = 1.e-3 * pdeb.Distance(pfin);
    double           tolap  = 1.e-7;
    IntWalk_PWalking IntKK(S1, S2, tol3d, tol3d, fleche, Step);

    // The extremities of the intersection (Pardeb,Parfin) are known,
    // one tries to find the start point at the
    // middle to avoid obstacles on the path.
    bool                       depok = false;
    IntSurf_PntOn2S            pintdep;
    NCollection_Array1<double> depart(1, 4);
    for (int ipdep = 2; ipdep <= 7 && !depok; ipdep++)
    {
      double alpha        = 0.1 * ipdep;
      double unmoinsalpha = 1. - alpha;
      depart(1)           = alpha * Pardeb(1) + unmoinsalpha * Parfin(1);
      depart(2)           = alpha * Pardeb(2) + unmoinsalpha * Parfin(2);
      depart(3)           = alpha * Pardeb(3) + unmoinsalpha * Parfin(3);
      depart(4)           = alpha * Pardeb(4) + unmoinsalpha * Parfin(4);
      depok               = IntKK.PerformFirstPoint(depart, pintdep);
    }
    if (!depok)
    {
      return false;
    }
    pintdep.Parameters(depart(1), depart(2), depart(3), depart(4));
    IntKK.Perform(depart);
    if (!IntKK.IsDone())
    {
      return false;
    }
    if (IntKK.NbPoints() <= 30)
    {
      Step *= 0.5;
      if (Step <= 0.0001)
      {
        return false;
      }
    }
    else
    {
      // At this stage there is a presentable LineOn2S, it is truncated
      // between the points closest to known  extremites
      // in fact there is a WLine and the approximation is launched.
      // Then the result is corrected to get proper start and end points.
      const occ::handle<IntSurf_LineOn2S>& L2S = IntKK.Line();

      gp_Pnt codeb1 = S1->Value(Pardeb(1), Pardeb(2));
      gp_Pnt codeb2 = S2->Value(Pardeb(3), Pardeb(4));
      double tol1   = std::max(codeb1.Distance(codeb2), tol3d);
      bool   bondeb = (tol1 == tol3d);
      gp_Pnt pntd(0.5 * (codeb1.Coord() + codeb2.Coord()));

      gp_Pnt cofin1 = S1->Value(Parfin(1), Parfin(2));
      gp_Pnt cofin2 = S2->Value(Parfin(3), Parfin(4));
      double tol2   = std::max(cofin1.Distance(cofin2), tol3d);
      bool   bonfin = (tol2 == tol3d);
      gp_Pnt pntf(0.5 * (cofin1.Coord() + cofin2.Coord()));

      int    nbp  = L2S->NbPoints(), i;
      double ddeb = Precision::Infinite();
      double dfin = Precision::Infinite();
      double dd;
      int    indd = 0, indf = 0;
      for (i = 1; i <= nbp; i++)
      {
        dd = L2S->Value(i).Value().Distance(pntd);
        if (dd <= ddeb)
        {
          ddeb = dd;
          indd = i;
        }
        dd = L2S->Value(i).Value().Distance(pntf);
        if (dd < dfin)
        {
          dfin = dd;
          indf = i;
        }
      }
      if (indd > indf)
      {
        L2S->Reverse();
        indd = nbp - indd + 1;
        indf = nbp - indf + 1;
      }
      for (i = 1; i < indd; i++)
      {
        L2S->RemovePoint(1);
        nbp--;
        indf--;
      }
      for (i = indf + 1; i <= nbp; i++)
      {
        L2S->RemovePoint(indf + 1);
      }
      nbp = indf;
      if (nbp == 1)
      {
        return false;
      }
      // The extremities are inserted in the line if the extremity points on it
      // are too far and if pardeb and parfin are good.
      if (ddeb >= tol3d && bondeb)
      {
        IntSurf_PntOn2S p1 = L2S->Value(1);
        IntSurf_PntOn2S p2 = L2S->Value(2);

        gp_Vec v1(pntd, p1.Value());
        gp_Vec v2(p1.Value(), p2.Value());
        gp_Vec v3(pntd, p2.Value());
        p1.SetValue(pntd, Pardeb(1), Pardeb(2), Pardeb(3), Pardeb(4));
        if (v1.Dot(v3) < 0)
        {
          if (v3.Magnitude() < 0.2 * v2.Magnitude())
          {
            L2S->RemovePoint(1);
            nbp--;
          }
          L2S->Value(1, p1);
        }
        else if (v1.Magnitude() > 0.2 * v2.Magnitude())
        {
          L2S->InsertBefore(1, p1);
          nbp++;
        }
        else
        {
          L2S->Value(1, p1);
        }
        ddeb = 0.;
      }
      if (dfin >= tol3d && bonfin)
      {
        IntSurf_PntOn2S p1 = L2S->Value(nbp);
        IntSurf_PntOn2S p2 = L2S->Value(nbp - 1);
        gp_Vec          v1(pntf, p1.Value());
        gp_Vec          v2(p1.Value(), p2.Value());
        gp_Vec          v3(pntf, p2.Value());
        p1.SetValue(pntf, Parfin(1), Parfin(2), Parfin(3), Parfin(4));
        if (v1.Dot(v3) < 0)
        {
          if (v3.Magnitude() < 0.2 * v2.Magnitude())
          {
            L2S->RemovePoint(nbp);
            nbp--;
          }
          L2S->Value(nbp, p1);
        }
        else if (v1.Magnitude() > 0.2 * v2.Magnitude())
        {
          L2S->Add(p1);
          nbp++;
        }
        else
        {
          L2S->Value(nbp, p1);
        }
        dfin = 0.;
      }
      //
      occ::handle<IntPatch_WLine> WL = new IntPatch_WLine(L2S, false);

#ifdef OCCT_DEBUG
      // WL->Dump(0);
#endif

      GeomInt_WLApprox approx;
      approx.SetParameters(tolap, tol2d, 4, 8, 0, 30, true);
      // manage here the approximations that are not useful on planes!
      approx.Perform(S1, S2, WL, true, true, true, 1, nbp);
      if (!approx.IsDone())
      {
        return false;
      }
      //      tolreached = approx.TolReached3d();
      //      double tolr2d = approx.TolReached2d();
      //      tolreached = std::max(tolreached,ChFi3d_ConvTol2dToTol3d(S1,tolr2d));
      //      tolreached = std::max(tolreached,ChFi3d_ConvTol2dToTol3d(S2,tolr2d));
      const AppParCurves_MultiBSpCurve& mbs   = approx.Value(1);
      int                               nbpol = mbs.NbPoles();
      NCollection_Array1<gp_Pnt>        pol3d(1, nbpol);
      mbs.Curve(1, pol3d);
      NCollection_Array1<gp_Pnt2d> pol2d1(1, nbpol);
      mbs.Curve(2, pol2d1);
      NCollection_Array1<gp_Pnt2d> pol2d2(1, nbpol);
      mbs.Curve(3, pol2d2);
      // The extremities of the intersection are reset on known points.
      if (ddeb >= tol1)
      {
        pol3d(1) = pntd;
        pol2d1(1).SetCoord(Pardeb(1), Pardeb(2));
        pol2d2(1).SetCoord(Pardeb(3), Pardeb(4));
        //	tolreached = std::max(tolreached,ddeb);
      }

      if (dfin >= tol2)
      {
        pol3d(nbpol) = pntf;
        pol2d1(nbpol).SetCoord(Parfin(1), Parfin(2));
        pol2d2(nbpol).SetCoord(Parfin(3), Parfin(4));
        //	tolreached = std::max(tolreached,dfin);
      }
      const NCollection_Array1<double>& knots = mbs.Knots();
      const NCollection_Array1<int>&    mults = mbs.Multiplicities();
      int                               deg   = mbs.Degree();
      C3d                                     = new Geom_BSplineCurve(pol3d, knots, mults, deg);
      Pc1                                     = new Geom2d_BSplineCurve(pol2d1, knots, mults, deg);
      Pc2                                     = new Geom2d_BSplineCurve(pol2d2, knots, mults, deg);
      tolreached                              = ChFi3d_EvalTolReached(S1, Pc1, S2, Pc2, C3d);
      tolreached                              = std::max(tolreached, ddeb);
      tolreached                              = std::max(tolreached, dfin);
      return true;
    }
  }
}

//=======================================================================
// function : IntCS
// purpose  : Fast calculation of the intersection curve surface.
//
//=======================================================================

bool ChFi3d_IntCS(const occ::handle<Adaptor3d_Surface>& S,
                  const occ::handle<Adaptor3d_Curve>&   C,
                  gp_Pnt2d&                             p2dS,
                  double&                               wc)
{
  IntCurveSurface_HInter Intersection;

  double                            uf = C->FirstParameter(), ul = C->LastParameter();
  double                            u1 = S->FirstUParameter(), u2 = S->LastUParameter();
  double                            v1 = S->FirstVParameter(), v2 = S->LastVParameter();
  IntCurveSurface_IntersectionPoint pint;
  Intersection.Perform(C, S);
  bool   keepfirst = (wc < -1.e100), keeplast = (wc > 1.e100);
  double temp = 0.;
  if (keepfirst)
  {
    temp = 1.e100;
  }
  if (keeplast)
  {
    temp = -1.e100;
  }
  double dist = 2.e100;
  if (Intersection.IsDone())
  {
    int nbp = Intersection.NbPoints(), i, isol = 0;
    for (i = 1; i <= nbp; i++)
    {
      pint      = Intersection.Point(i);
      double up = pint.U();
      double vp = pint.V();
      if (S->IsUPeriodic())
      {
        up = ChFi3d_InPeriod(up, u1, u1 + S->UPeriod(), 1.e-8);
      }
      if (S->IsVPeriodic())
      {
        vp = ChFi3d_InPeriod(vp, v1, v1 + S->VPeriod(), 1.e-8);
      }
      if (uf <= pint.W() && ul >= pint.W() && u1 <= up && u2 >= up && v1 <= vp && v2 >= vp)
      {
        if (keepfirst && pint.W() < temp)
        {
          temp = pint.W();
          isol = i;
        }
        else if (keeplast && pint.W() > temp)
        {
          temp = pint.W();
          isol = i;
        }
        else if (std::abs(pint.W() - wc) < dist)
        {
          dist = std::abs(pint.W() - wc);
          isol = i;
        }
      }
    }
    if (isol == 0)
    {
      return false;
    }
    pint      = Intersection.Point(isol);
    double up = pint.U();
    double vp = pint.V();
    if (S->IsUPeriodic())
    {
      up = ChFi3d_InPeriod(up, u1, u1 + S->UPeriod(), 1.e-8);
    }
    if (S->IsVPeriodic())
    {
      vp = ChFi3d_InPeriod(vp, v1, v1 + S->VPeriod(), 1.e-8);
    }
    p2dS.SetCoord(up, vp);
    wc = pint.W();
    return true;
  }
  return false;
}

//=======================================================================
// function : ComputesIntPC
// purpose  : Intersection of two PCurves of type FaceInterference
//           the parameters of the pcurves at the solution point are
//           UInt1,UInt2
//=======================================================================

void ChFi3d_ComputesIntPC(const ChFiDS_FaceInterference&          Fi1,
                          const ChFiDS_FaceInterference&          Fi2,
                          const occ::handle<GeomAdaptor_Surface>& HS1,
                          const occ::handle<GeomAdaptor_Surface>& HS2,
                          double&                                 UInt1,
                          double&                                 UInt2)
{
  gp_Pnt bid;
  ChFi3d_ComputesIntPC(Fi1, Fi2, HS1, HS2, UInt1, UInt2, bid);
}

//=================================================================================================

void ChFi3d_ComputesIntPC(const ChFiDS_FaceInterference&          Fi1,
                          const ChFiDS_FaceInterference&          Fi2,
                          const occ::handle<GeomAdaptor_Surface>& HS1,
                          const occ::handle<GeomAdaptor_Surface>& HS2,
                          double&                                 UInt1,
                          double&                                 UInt2,
                          gp_Pnt&                                 P)
{
  // Only one intersection to be carried out, however, the effort
  // is taken to check the extremities by an extrema c3d/c3d
  // created on pcurveonsurf of fillets.

  double x, y, distref2;
  Fi1.PCurveOnSurf()->Value(UInt1).Coord(x, y);
  gp_Pnt p3d1 = HS1->Value(x, y);
  Fi2.PCurveOnSurf()->Value(UInt2).Coord(x, y);
  gp_Pnt p3d2 = HS2->Value(x, y);
  distref2    = p3d1.SquareDistance(p3d2);
  P.SetXYZ(0.5 * (p3d1.XYZ() + p3d2.XYZ()));
  // recalculation of the extremums
  double delt1 = std::min(0.1, 0.05 * (Fi1.LastParameter() - Fi1.FirstParameter()));
  occ::handle<Geom2dAdaptor_Curve> hc2d1 =
    new Geom2dAdaptor_Curve(Fi1.PCurveOnSurf(), UInt1 - delt1, UInt1 + delt1);
  Adaptor3d_CurveOnSurface cons1(hc2d1, HS1);
  double delt2 = std::min(0.1, 0.05 * (Fi2.LastParameter() - Fi2.FirstParameter()));
  occ::handle<Geom2dAdaptor_Curve> hc2d2 =
    new Geom2dAdaptor_Curve(Fi2.PCurveOnSurf(), UInt2 - delt2, UInt2 + delt2);
  Adaptor3d_CurveOnSurface cons2(hc2d2, HS2);
  Extrema_LocateExtCC      ext(cons1, cons2, UInt1, UInt2);
  if (ext.IsDone())
  {
    double dist2 = ext.SquareDistance();
    if (dist2 < distref2)
    {
      Extrema_POnCurv ponc1, ponc2;
      ext.Point(ponc1, ponc2);
      UInt1       = ponc1.Parameter();
      UInt2       = ponc2.Parameter();
      gp_Pnt Pnt1 = ponc1.Value();
      gp_Pnt Pnt2 = ponc2.Value();
      P.SetXYZ(0.5 * (Pnt1.XYZ() + Pnt2.XYZ()));
    }
  }
}

//=======================================================================
// function : BoundSurf
// purpose  : computes a GeomAdaptor_Surface from the surface of the
//           SurfData Fd1 and trims it to allow the intersection computation

//=======================================================================
occ::handle<GeomAdaptor_Surface> ChFi3d_BoundSurf(TopOpeBRepDS_DataStructure&         DStr,
                                                  const occ::handle<ChFiDS_SurfData>& Fd1,
                                                  const int&                          IFaCo1,
                                                  const int&                          IFaArc1)
{
  // rmq : as in fact 2 interferences of Fd1 serve only to set limits
  //       indexes IFaCo1 and IFaArc1 are not useful.
  //       They are preserver here as an option in case it will be necessary to set
  //       more restrictive limits (with intersection points as additional argument).

  occ::handle<GeomAdaptor_Surface> HS1 = new GeomAdaptor_Surface();
  GeomAdaptor_Surface&             S1  = *HS1;
  S1.Load(DStr.Surface(Fd1->Surf()).Surface());

  if ((IFaCo1 == 0) || (IFaArc1 == 0))
  {
    return HS1;
  }

  const ChFiDS_FaceInterference& FiCo1  = Fd1->Interference(IFaCo1);
  const ChFiDS_FaceInterference& FiArc1 = Fd1->Interference(IFaArc1);

  double   Du, Dv, mu, Mu, mv, Mv;
  gp_Pnt2d UVf1, UVf2, UVl1, UVl2;

  UVf1 = FiCo1.PCurveOnSurf()->Value(FiCo1.FirstParameter());
  UVl1 = FiCo1.PCurveOnSurf()->Value(FiCo1.LastParameter());
  UVf2 = FiArc1.PCurveOnSurf()->Value(FiArc1.FirstParameter());
  UVl2 = FiArc1.PCurveOnSurf()->Value(FiArc1.LastParameter());
  ChFi3d_Boite(UVf1, UVf2, UVl1, UVl2, Du, Dv, mu, Mu, mv, Mv);
  GeomAbs_SurfaceType styp = S1.GetType();
  if (styp == GeomAbs_Cylinder)
  {
    Dv = std::max(0.5 * Dv, 4. * S1.Cylinder().Radius());
    Du = 0.;
    S1.Load(DStr.Surface(Fd1->Surf()).Surface(), mu, Mu, mv - Dv, Mv + Dv);
  }
  // In the case of a torus or cone, it is not necessary that the bounds create a surface with
  // period more than 2PI.
  else if (styp == GeomAbs_Torus || styp == GeomAbs_Cone)
  {
    Du = std::min(M_PI - 0.5 * Du, 0.1 * Du);
    Dv = 0.;
    S1.Load(DStr.Surface(Fd1->Surf()).Surface(), mu - Du, Mu + Du, mv, Mv);
  }
  else if (styp == GeomAbs_Plane)
  {
    Du = std::max(0.5 * Du, 4. * Dv);
    Dv = 0.;
    S1.Load(DStr.Surface(Fd1->Surf()).Surface(), mu - Du, Mu + Du, mv, Mv);
  }
  return HS1;
}

//=================================================================================================

int ChFi3d_SearchPivot(int* s, double u[3][3], const double t)
{
  //           This function finds as pivot a cd the sections which of
  //           do not cross on the opposite face.
  //         - probably there will be cases asymmetric to the point that
  //           none of tree fillets will match! To be SEEN.
  //         - in case when several fillets match the
  //           first one taken is not inevitably the best
  //           it should be refined by comparing the parameters on
  //           guide lines and (/or) radiuses.

  bool bondeb, bonfin;
  for (int i = 0; i <= 2; i++)
  {
    if (s[(i + 1) % 3] == 1)
    {
      bondeb = (u[(i + 1) % 3][i] - u[(i + 1) % 3][(i + 2) % 3] >= -t);
    }
    else
    {
      bondeb = (u[(i + 1) % 3][i] - u[(i + 1) % 3][(i + 2) % 3] <= t);
    }
    if (s[(i + 2) % 3] == 1)
    {
      bonfin = (u[(i + 2) % 3][i] - u[(i + 2) % 3][(i + 1) % 3] >= -t);
    }
    else
    {
      bonfin = (u[(i + 2) % 3][i] - u[(i + 2) % 3][(i + 1) % 3] <= t);
    }
    if (bondeb && bonfin)
    {
      return i;
    }
  }
  return -1;
}

//=================================================================================================

bool ChFi3d_SearchFD(TopOpeBRepDS_DataStructure&       DStr,
                     const occ::handle<ChFiDS_Stripe>& cd1,
                     const occ::handle<ChFiDS_Stripe>& cd2,
                     const int                         sens1,
                     const int                         sens2,
                     int&                              i1,
                     int&                              i2,
                     double&                           p1,
                     double&                           p2,
                     const int                         ind1,
                     const int                         ind2,
                     TopoDS_Face&                      face,
                     bool&                             sameside,
                     int&                              jf1,
                     int&                              jf2)
{
  bool          found = false;
  int           id1 = ind1, id2 = ind2;
  int           if1 = ind1, if2 = ind2;
  int           l1 = cd1->SetOfSurfData()->Length();
  int           l2 = cd2->SetOfSurfData()->Length();
  int           i;
  bool          fini1 = false, fini2 = false;
  bool          visavis, visavisok   = false;
  TopoDS_Vertex Vtx;
  while (!found)
  {
    for (i = id1; (i * sens1) <= (if1 * sens1) && !found && !fini2; i = i + sens1)
    {
      if (ChFi3d_IsInFront(DStr,
                           cd1,
                           cd2,
                           i,
                           if2,
                           sens1,
                           sens2,
                           p1,
                           p2,
                           face,
                           sameside,
                           jf1,
                           jf2,
                           visavis,
                           Vtx,
                           false,
                           false))
      {
        i1    = i;
        i2    = if2;
        found = true;
      }
      else if (visavis && !visavisok)
      {
        visavisok = true;
        i1        = i;
        i2        = if2;
      }
    }
    if (!fini1)
    {
      if1 = if1 + sens1;
      if (if1 < 1 || if1 > l1)
      {
        if1   = if1 - sens1;
        fini1 = true;
      }
    }

    for (i = id2; (i * sens2) <= (if2 * sens2) && !found && !fini1; i = i + sens2)
    {
      if (ChFi3d_IsInFront(DStr,
                           cd1,
                           cd2,
                           if1,
                           i,
                           sens1,
                           sens2,
                           p1,
                           p2,
                           face,
                           sameside,
                           jf1,
                           jf2,
                           visavis,
                           Vtx,
                           false,
                           false))
      {
        i1    = if1;
        i2    = i;
        found = true;
      }
      else if (visavis && !visavisok)
      {
        visavisok = true;
        i1        = if1;
        i2        = i;
      }
    }
    if (!fini2)
    {
      if2 = if2 + sens2;
      if (if2 < 1 || if2 > l2)
      {
        if2   = if2 - sens2;
        fini2 = true;
      }
    }
    if (fini1 && fini2)
    {
      break;
    }
  }
  return found;
}

//=======================================================================
// function : Parameters
// purpose  : compute the parameters <u> and <v> of the 3d point <p3d>
//           on the surface <S> if it's an analytic surface
//=======================================================================

void ChFi3d_Parameters(const occ::handle<Geom_Surface>& S, const gp_Pnt& p3d, double& u, double& v)
{
  GeomAdaptor_Surface gas(S);
  switch (gas.GetType())
  {
    case GeomAbs_Plane:
      ElSLib::Parameters(gas.Plane(), p3d, u, v);
      break;
    case GeomAbs_Cylinder:
      ElSLib::Parameters(gas.Cylinder(), p3d, u, v);
      break;
    case GeomAbs_Cone:
      ElSLib::Parameters(gas.Cone(), p3d, u, v);
      break;
    case GeomAbs_Sphere:
      ElSLib::Parameters(gas.Sphere(), p3d, u, v);
      break;
    case GeomAbs_Torus:
      ElSLib::Parameters(gas.Torus(), p3d, u, v);
      break;
    case GeomAbs_BezierSurface:
    case GeomAbs_BSplineSurface:
    default: {
      GeomAPI_ProjectPointOnSurf tool(p3d, S);
      if (tool.NbPoints() != 1)
      {
        throw StdFail_NotDone("ChFi3d_Parameters() - no projection results");
      }
      else
      {
        tool.Parameters(1, u, v);
      }
    }
  }
}

//=======================================================================
// function : TrimCurve
// purpose  : trims the curve <gc> between the points <FirstP> and
//           <LastP>. The trimmed curve is <gtc>
//=======================================================================

void ChFi3d_TrimCurve(const occ::handle<Geom_Curve>&  gc,
                      const gp_Pnt&                   FirstP,
                      const gp_Pnt&                   LastP,
                      occ::handle<Geom_TrimmedCurve>& gtc)
{
  double            uf = 0., ul = 0.;
  GeomAdaptor_Curve gac(gc);
  switch (gac.GetType())
  {
    case GeomAbs_Line: {
      uf = ElCLib::Parameter(gac.Line(), FirstP);
      ul = ElCLib::Parameter(gac.Line(), LastP);
    }
    break;
    case GeomAbs_Circle: {
      uf = ElCLib::Parameter(gac.Circle(), FirstP);
      ul = ElCLib::Parameter(gac.Circle(), LastP);
    }
    break;
    case GeomAbs_Ellipse: {
      uf = ElCLib::Parameter(gac.Ellipse(), FirstP);
      ul = ElCLib::Parameter(gac.Ellipse(), LastP);
    }
    break;
    case GeomAbs_Hyperbola: {
      uf = ElCLib::Parameter(gac.Hyperbola(), FirstP);
      ul = ElCLib::Parameter(gac.Hyperbola(), LastP);
    }
    break;
    case GeomAbs_Parabola: {
      uf = ElCLib::Parameter(gac.Parabola(), FirstP);
      ul = ElCLib::Parameter(gac.Parabola(), LastP);
    }
    break;
    default: {
      GeomAPI_ProjectPointOnCurve tool(FirstP, gc);
      if (tool.NbPoints() != 1)
      {
        throw StdFail_NotDone("ChFi3d_TrimCurve() - no projection results for the first point");
      }
      else
      {
        uf = tool.Parameter(1);
      }
      tool.Init(LastP, gc);
      if (tool.NbPoints() != 1)
      {
        throw StdFail_NotDone("ChFi3d_TrimCurve() - no projection results for the second point");
      }
      else
      {
        ul = tool.Parameter(1);
      }
    }
  }
  gtc = new Geom_TrimmedCurve(gc, uf, ul);
}

//=================================================================================================

static bool GoodExt(const occ::handle<Geom_Curve>& C,
                    const gp_Vec&                  V,
                    const double                   f,
                    const double                   l,
                    const double                   a)
{
  for (int i = 0; i < 6; i++)
  {
    gp_Pnt       d0;
    gp_Vec       d1;
    const double t = i * 0.2;
    C->D1(((1 - t) * f + t * l), d0, d1);
    const double ang    = d1.Angle(V);
    const double angref = a * t + 0.002;
    if (ang > angref)
    {
      return false;
    }
  }
  return true;
}

//=================================================================================================

static bool ChFi3d_IsG2Closed(const occ::handle<Geom_Curve>& theCurve, const double theTolerance)
{
  LocalAnalysis_CurveContinuity aContinuity(theCurve,
                                            theCurve->FirstParameter(),
                                            theCurve,
                                            theCurve->LastParameter(),
                                            GeomAbs_G2,
                                            gp::Resolution(),
                                            std::max(theTolerance, Precision::Confusion()));
  return aContinuity.IsDone() && aContinuity.IsG2();
}

//=================================================================================================

Standard_EXPORT void ChFi3d_PerformElSpine(occ::handle<ChFiDS_ElSpine>& HES,
                                           occ::handle<ChFiDS_Spine>&   Spine,
                                           const GeomAbs_Shape          continuity,
                                           const double                 tol,
                                           const bool                   IsOffset)
{

  bool                           periodic, Bof, checkdeb, cepadur, bIsSmooth;
  int                            IEdge, IF, IL, nbed, iToApproxByC2;
  double                         WF, WL, Wrefdeb, Wreffin, nwf, nwl, period, pared = 0., tolpared;
  double                         First, Last, epsV, urefdeb, tolrac;
  GeomAbs_Shape                  aContinuity;
  gp_Pnt                         PDeb, PFin, Bout;
  gp_Vec                         VrefDeb, VrefFin;
  occ::handle<Geom_Curve>        Cv;
  occ::handle<Geom_BoundedCurve> TC;
  occ::handle<Geom_BSplineCurve> BS, BSpline;
  TopoDS_Edge                    E, Eold;
  TopoDS_Vertex                  V;
  //
  ChFiDS_ElSpine& ES = *HES;
  WF                 = ES.FirstParameter();
  WL                 = ES.LastParameter();
  Wrefdeb            = WF;
  Wreffin            = WL;
  nwf                = WF;
  nwl                = WL;
  nbed               = Spine->NbEdges();
  periodic           = Spine->IsPeriodic();
  if (periodic)
  {
    period = Spine->Period();
    nwf    = ElCLib::InPeriod(WF, -tol, period - tol);
    IF     = Spine->Index(nwf, true);
    nwl    = ElCLib::InPeriod(WL, tol, period + tol);
    IL     = Spine->Index(nwl, false);
    if (nwl < nwf + tol)
    {
      IL += nbed;
    }
  }
  else
  {
    IF      = Spine->Index(WF, true);
    IL      = Spine->Index(WL, false);
    Wrefdeb = std::max(Spine->FirstParameter(IF), WF);
    Wreffin = std::min(Spine->LastParameter(IL), WL);
  }
  //
  Spine->D1(WF, PDeb, VrefDeb);
  Spine->D1(WL, PFin, VrefFin);
  VrefDeb.Normalize();
  VrefFin.Normalize();
  //
  NCollection_Array1<gp_Pnt> ExtrapPole(1, 5);
  NCollection_Array1<gp_Pnt> ExtraCoeffs(1, 5);
  NCollection_Array1<gp_XYZ> Cont(1, 5);
  // Attention on segmente eventuellement la premiere et la
  // derniere arete.
  // Traitment de la premiere arete
  cepadur                      = false;
  E                            = (IsOffset) ? Spine->OffsetEdges(IF) : Spine->Edges(IF);
  Bof                          = BRepLib::BuildCurve3d(E);
  const BRepAdaptor_Curve& edc = Spine->CurrentElementarySpine(IF);
  tolpared                     = edc.Resolution(tol);
  Cv                           = BRep_Tool::Curve(E, First, Last);
  // Add vertex with tangent
  if (ES.IsPeriodic())
  {
    double ParForElSpine = (E.Orientation() == TopAbs_FORWARD) ? First : Last;
    gp_Pnt PntForElSpine;
    gp_Vec DirForElSpine;
    Cv->D1(ParForElSpine, PntForElSpine, DirForElSpine);
    ES.AddVertexWithTangent(gp_Ax1(PntForElSpine, DirForElSpine));
  }
  /////////////////////////
  urefdeb  = Spine->FirstParameter(IF);
  checkdeb = (nwf > urefdeb);
  if (checkdeb)
  {
    Spine->Parameter(IF, nwf, pared, false);
  }
  //
  if (E.Orientation() == TopAbs_REVERSED)
  {
    double sov = First;
    First      = Cv->ReversedParameter(Last);
    Last       = Cv->ReversedParameter(sov);
    if (checkdeb)
    {
      pared = Cv->ReversedParameter(pared);
    }
    else
    {
      pared = First;
    }
    if (First < pared)
    {
      First = pared;
    }
    if (IL == IF)
    {
      double ureffin  = Spine->LastParameter(IL);
      bool   checkfin = (nwl < ureffin);
      if (checkfin)
      {
        Spine->Parameter(IL, nwl, pared, false);
        pared = Cv->ReversedParameter(pared);
      }
      else
      {
        pared = Last;
      }
      if (pared < Last)
      {
        Last = pared;
      }
    }
    Cv = Cv->Reversed();
  } // if(E.Orientation() == TopAbs_REVERSED)
  else
  { // #1
    if (!checkdeb)
    {
      pared = First;
    }
    if (First < pared)
    {
      First = pared;
    }
    if (IL == IF)
    {
      double ureffin  = Spine->LastParameter(IL);
      bool   checkfin = (nwl < ureffin);
      if (checkfin)
      {
        Spine->Parameter(IL, nwl, pared, false);
      }
      else
      {
        pared = Last;
      }
      if (pared < Last)
      {
        Last = pared;
      }
    }
  } // else {//#1
  //
  if (std::abs(Last - First) < tolpared)
  {
    cepadur = true;
  }
  //
  // Petite veru pour les cas ou un KPart a bouffe l arete
  // sans parvenir a terminer. On tire une droite.
  if (cepadur)
  {
    occ::handle<Geom_Line> L;
    gp_Pnt                 ptemp;
    gp_Vec                 vtemp;
    if (WL < Spine->FirstParameter(1) + tol)
    {
      ES.LastPointAndTgt(ptemp, vtemp);
      gp_Dir d(vtemp);
      gp_Pnt olin;
      olin.ChangeCoord().SetLinearForm(-WL, d.XYZ(), PFin.XYZ());
      L = new Geom_Line(olin, d);
      ES.SetCurve(L);
    }
    else if (WF > Spine->LastParameter(nbed) - tol)
    {
      ES.FirstPointAndTgt(ptemp, vtemp);
      gp_Dir d(vtemp);
      gp_Pnt olin;
      olin.ChangeCoord().SetLinearForm(-WF, d.XYZ(), PDeb.XYZ());
      L = new Geom_Line(olin, d);
      ES.SetCurve(L);
    }
    return; // =>
  }
  //
  TC = new (Geom_TrimmedCurve)(Cv, First, Last);
  BS = GeomConvert::CurveToBSplineCurve(TC);
  CurveCleaner(BS, std::abs(WL - WF) * 1.e-4, 0);
  //
  // Smoothing of the curve
  iToApproxByC2 = 0;
  aContinuity   = TC->Continuity();
  bIsSmooth     = ChFi3d_IsSmooth(TC);
  if (aContinuity < GeomAbs_C2 && !bIsSmooth)
  {
    ++iToApproxByC2;
    BS = ChFi3d_ApproxByC2(TC);
    TC = BS;
  }
  //
  //  Concatenation des aretes suivantes
  GeomConvert_CompCurveToBSplineCurve Concat(TC, Convert_QuasiAngular);
  //
  Eold = E;
  for (IEdge = IF + 1; IEdge <= IL; ++IEdge)
  {
    int iloc = IEdge;
    if (periodic)
    {
      iloc = (IEdge - 1) % nbed + 1;
    }
    //
    E = (IsOffset) ? Spine->OffsetEdges(iloc) : Spine->Edges(iloc);
    if (BRep_Tool::Degenerated(E))
    {
      continue;
    }
    //
    epsV = tol;
    Bof  = TopExp::CommonVertex(Eold, E, V);
    if (Bof)
    {
      epsV = BRep_Tool::Tolerance(V);
    }
    //
    Bof = BRepLib::BuildCurve3d(E);
    if (!Bof)
    {
      throw Standard_ConstructionError("PerformElSpine : BuildCurve3d error");
    }
    //
    Cv = BRep_Tool::Curve(E, First, Last);
    // Add vertex with tangent
    double ParForElSpine = (E.Orientation() == TopAbs_FORWARD) ? First : Last;
    gp_Pnt PntForElSpine;
    gp_Vec DirForElSpine;
    Cv->D1(ParForElSpine, PntForElSpine, DirForElSpine);
    ES.AddVertexWithTangent(gp_Ax1(PntForElSpine, DirForElSpine));
    /////////////////////////
    if (IEdge == IL)
    {
      double ureffin  = Spine->LastParameter(iloc);
      bool   checkfin = (nwl < ureffin);
      if (checkfin)
      {
        Spine->Parameter(iloc, nwl, pared, false);
      }
      else
      {
        pared = Last;
      }
      if (E.Orientation() == TopAbs_REVERSED)
      {
        double sov = First;
        First      = Cv->ReversedParameter(Last);
        Last       = Cv->ReversedParameter(sov);
        if (checkfin)
        {
          pared = Cv->ReversedParameter(pared);
        }
        else
        {
          pared = Last;
        }
        Cv = Cv->Reversed();
      }
      if (pared < Last)
      {
        Last = pared;
      }
    }
    //
    TC = new (Geom_TrimmedCurve)(Cv, First, Last);
    BS = GeomConvert::CurveToBSplineCurve(TC);
    CurveCleaner(BS, std::abs(WL - WF) * 1.e-4, 0);
    //
    // Smoothing of the curve
    aContinuity = TC->Continuity();
    bIsSmooth   = ChFi3d_IsSmooth(TC);
    if (aContinuity < GeomAbs_C2 && !bIsSmooth)
    {
      ++iToApproxByC2;
      BS = ChFi3d_ApproxByC2(TC);
      TC = BS;
    }
    //
    tolrac = std::min(tol, epsV);
    Bof    = Concat.Add(TC, 2. * tolrac, true);
    // si l'ajout ne s'est pas bien passe on essai d'augmenter la tolerance
    if (!Bof)
    {
      Bof = Concat.Add(TC, 2. * epsV, true);
    }
    if (!Bof)
    {
      Bof = Concat.Add(TC, 200. * epsV, true);
      if (!Bof)
      {
        throw Standard_ConstructionError("PerformElSpine: spine merged error");
      }
    }
    Eold = E;
  } // for (IEdge=IF+1; IEdge<=IL; ++IEdge) {
  //
  // On a la portion d elspine calculee sans prolongements sur la partie
  // valide des aretes du chemin.
  BSpline = Concat.BSplineCurve();
  // There is a reparametrisation to maximally connect the abscissas of edges.
  NCollection_Array1<double> BSNoeuds(BSpline->Knots());
  BSplCLib::Reparametrize(Wrefdeb, Wreffin, BSNoeuds);
  BSpline->SetKnots(BSNoeuds);
  //
  // Traitement des Extremites
  int                            caredeb, carefin;
  double                         LocalWL, LocalWF, Angle;
  GeomAdaptor_Curve              gacurve;
  occ::handle<Geom_BSplineCurve> newc;
  //
  caredeb = 0;
  carefin = 0;
  Angle   = M_PI * 0.75;
  LocalWL = WL;
  LocalWF = WF;
  if (!ES.IsPeriodic() && !PDeb.IsEqual(BSpline->Pole(1), tol))
  {
    // Prolongement C3 au debut
    // afin d'eviter des pts d'inflexions dans la partie utile de la
    // spine le prolongement se fait jusqu'a un point eloigne.
    if (BSpline->IsRational())
    {
      caredeb = 1;
    }
    //
    double rabdist = Wrefdeb - WF;
    Bout           = PDeb.Translated(-20 * rabdist * VrefDeb);
    bool goodext   = false;
    for (int icont = 3; icont >= 1 && !goodext; icont--)
    {
      occ::handle<Geom_BoundedCurve> anExtCurve = BSpline;
      GeomLib::ExtendCurveToPoint(anExtCurve, Bout, icont, false);
      newc = occ::down_cast<Geom_BSplineCurve>(anExtCurve);
      gacurve.Load(newc);
      GCPnts_AbscissaPoint GCP(gacurve, -rabdist, Wrefdeb, WF);
      if (GCP.IsDone())
      {
        WF      = GCP.Parameter();
        goodext = GoodExt(newc, VrefDeb, Wrefdeb, WF, Angle);
      }
    }
    if (caredeb)
    {
      caredeb = newc->NbKnots() - BSpline->NbKnots();
    }
    BSpline = newc;
    LocalWF = BSpline->FirstParameter();
  }
  //
  if (!ES.IsPeriodic() && !PFin.IsEqual(BSpline->Pole(BSpline->NbPoles()), tol))
  {
    // Prolongement C3 en fin
    if (BSpline->IsRational())
    {
      carefin = 1;
    }
    double rabdist = WL - Wreffin;
    Bout           = PFin.Translated(20 * rabdist * VrefFin);
    bool goodext   = false;
    for (int icont = 3; icont >= 1 && !goodext; icont--)
    {
      occ::handle<Geom_BoundedCurve> anExtCurve = BSpline;
      GeomLib::ExtendCurveToPoint(anExtCurve, Bout, icont, true);
      newc = occ::down_cast<Geom_BSplineCurve>(anExtCurve);
      gacurve.Load(newc);
      GCPnts_AbscissaPoint GCP(gacurve, rabdist, Wreffin, WL);
      if (GCP.IsDone())
      {
        WL      = GCP.Parameter();
        goodext = GoodExt(newc, VrefFin, Wreffin, WL, Angle);
      }
    }
    if (carefin)
    {
      carefin = newc->NbKnots() - BSpline->NbKnots();
    }
    BSpline = newc;
    LocalWL = BSpline->LastParameter();
  }
  //
  // Reparametrisation et segmentation sur le domaine de la Spine.
  if (std::abs(BSpline->FirstParameter() - WF) < tol)
  {
    WF = BSpline->FirstParameter();
  }
  if (std::abs(BSpline->LastParameter() - WL) < tol)
  {
    WL = BSpline->LastParameter();
  }
  //
  if ((LocalWF < WF) || (LocalWL > WL))
  { // pour eviter des pb avec segment!
    BSpline->Segment(WF, WL);
    ES.FirstParameter(WF);
    ES.LastParameter(WL);
  }
  //
  if (BSpline->IsRational())
  {
    occ::handle<Geom_BSplineCurve> C1;
    C1 = occ::down_cast<Geom_BSplineCurve>(BSpline->Copy());
    GeomConvert::C0BSplineToC1BSplineCurve(C1, tol, 0.1);
    // Il faut s'assurer que l'origine n'a pas bouge (cts21158)
    if (C1->FirstParameter() == BSpline->FirstParameter())
    {
      BSpline = C1;
    }
    else
    {
      // std::cout << "Attention : Echec de C0BSplineToC1 !" << std::endl;
    }
  }
  //
  int fk, lk, MultMax, ii;
  // Deformation eventuelle pour rendre la spine C2.
  // ou C3 pour des approx C2
  if ((caredeb || carefin) && BSpline->Degree() < 8)
  {
    BSpline->IncreaseDegree(8);
  }
  //
  fk = 2;
  lk = BSpline->NbKnots() - 1;
  if (BSpline->IsPeriodic())
  {
    fk = 1;
  }
  if (caredeb)
  {
    fk += caredeb;
  }
  if (carefin)
  {
    lk -= carefin;
  }
  //
  if (continuity == GeomAbs_C3)
  {
    if (BSpline->Degree() < 7)
    {
      BSpline->IncreaseDegree(7);
    }
    MultMax = BSpline->Degree() - 3;
  }
  else
  {
    if (BSpline->Degree() < 5)
    {
      BSpline->IncreaseDegree(5);
    }
    MultMax = BSpline->Degree() - 2;
  }
  // correction C2 or C3 (if possible)
  CurveCleaner(BSpline, std::abs(WL - WF) * 1.e-4, 1);
  CurveCleaner(BSpline, std::abs(WL - WF) * 1.e-2, MultMax);
  int MultMin = std::max(BSpline->Degree() - 4, 1);
  for (ii = fk; ii <= lk; ii++)
  {
    if (BSpline->Multiplicity(ii) > MultMax)
    {
      Bof = BSpline->RemoveKnot(ii, MultMax, std::abs(WL - WF) / 10);
    }
    // See C4
    if (BSpline->Multiplicity(ii) > MultMin)
    {
      Bof = BSpline->RemoveKnot(ii, MultMin, std::abs(WL - WF) * 1.e-4);
    }
  }
  // elspine periodic => BSpline Periodic
  if (ES.IsPeriodic())
  {
    if (!BSpline->IsPeriodic())
    {
      const int  aFirstMultiplicity  = BSpline->Multiplicity(BSpline->FirstUKnotIndex());
      const int  aLastMultiplicity   = BSpline->Multiplicity(BSpline->LastUKnotIndex());
      const bool shouldSmoothClosure = std::max(aFirstMultiplicity, aLastMultiplicity) > MultMax
                                       && (iToApproxByC2 != 0 || !ChFi3d_IsG2Closed(BSpline, tol));
      BSpline->SetPeriodic();
      if (shouldSmoothClosure)
      {
        BSpline->RemoveKnot(1, MultMax, std::abs(WL - WF) / 10);
      }
    }
  }
  else
  {
    // Otherwise is it necessary to move the poles to adapt
    // them to new tangents ?
    bool   adjust = false;
    gp_Pnt P1, P2;
    gp_Vec V1, V2;
    BSpline->D1(WF, P1, V1);
    V1.Normalize();
    ES.FirstPointAndTgt(PDeb, VrefDeb);
    double scaldeb = VrefDeb.Dot(V1);
    double disdeb  = PDeb.Distance(P1);
    if ((std::abs(WF - LocalWF) < 1.e-12) && ((scaldeb <= 0.9999999) || disdeb >= tol))
    {
      // Yes if there was no extension and the tangent is not the good one.
      adjust = true;
    }
    BSpline->D1(WL, P2, V2);
    V2.Normalize();
    ES.LastPointAndTgt(PFin, VrefFin);
    double scalfin = VrefFin.Dot(V2);
    double disfin  = PFin.Distance(P2);
    if ((std::abs(WL - LocalWL) < 1.e-12) && ((scalfin <= 0.9999999) || disfin >= tol))
    {
      // the same at the end
      adjust = true;
    }
    if (adjust)
    {
      occ::handle<Geom_BoundedCurve> anExtCurve = BSpline;
      GeomLib::AdjustExtremity(anExtCurve, PDeb, PFin, VrefDeb, VrefFin);
      BSpline = occ::down_cast<Geom_BSplineCurve>(anExtCurve);
    }
  }

  // Le Resultat
  ES.SetCurve(BSpline);

  // Temporary
  // gp_Pnt ptgui;
  // gp_Vec d1gui;
  //( HES->Curve() ).D1(HES->FirstParameter(),ptgui,d1gui);
}

//=======================================================================
// function : cherche_face1
// purpose  : find face F different from F1 in the map.
// The map contains two faces adjacent to an edge
//=======================================================================
void ChFi3d_cherche_face1(const NCollection_List<TopoDS_Shape>& map,
                          const TopoDS_Face&                    F1,
                          TopoDS_Face&                          F)
{
  TopoDS_Face                              Fcur;
  bool                                     trouve = false;
  NCollection_List<TopoDS_Shape>::Iterator It;
  for (It.Initialize(map); It.More() && !trouve; It.Next())
  {
    Fcur = TopoDS::Face(It.Value());
    if (!Fcur.IsSame(F1))
    {
      F      = Fcur;
      trouve = true;
    }
  }
  if (F.IsNull())
  {
    throw Standard_ConstructionError("Failed to find face");
  }
}

//=======================================================================
// function : cherche_element
// purpose  : find edge E of F1 other than E1 and containing vertex V
// Vtx is the other vertex of E
//=======================================================================
void ChFi3d_cherche_element(const TopoDS_Vertex& V,
                            const TopoDS_Edge&   E1,
                            const TopoDS_Face&   F1,
                            TopoDS_Edge&         E,
                            TopoDS_Vertex&       Vtx)
{
  int                                                           ie;
  TopoDS_Vertex                                                 V1, V2;
  bool                                                          trouve = false;
  TopoDS_Edge                                                   Ecur;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapE;
  TopExp::MapShapes(F1, TopAbs_EDGE, MapE);
  for (ie = 1; ie <= MapE.Extent() && !trouve; ie++)
  {
    Ecur = TopoDS::Edge(MapE(ie));
    if (!Ecur.IsSame(E1))
    {
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapV;
      TopExp::MapShapes(Ecur, TopAbs_VERTEX, MapV);
      if (MapV.Extent() == 2)
      {
        V1 = TopoDS::Vertex(MapV(1));
        V2 = TopoDS::Vertex(MapV(2));
        if (V1.IsSame(V))
        {
          Vtx    = V2;
          E      = Ecur;
          trouve = true;
        }
        else if (V2.IsSame(V))
        {
          Vtx    = V1;
          E      = Ecur;
          trouve = true;
        }
      }
    }
  }
  if (E.IsNull())
  {
    throw Standard_ConstructionError("Failed to find element");
  }
}

//=======================================================================
// function : cherche_edge
// purpose  : find edge E of F1 other than the list of edges E1 and
//           containing vertex V  Vtx is the other vertex of E.
//=======================================================================
void ChFi3d_cherche_edge(const TopoDS_Vertex&                    V,
                         const NCollection_Array1<TopoDS_Shape>& E1,
                         const TopoDS_Face&                      F1,
                         TopoDS_Edge&                            E,
                         TopoDS_Vertex&                          Vtx)
{
  int                                                           ie, i;
  TopoDS_Vertex                                                 V1, V2;
  bool                                                          trouve = false;
  TopoDS_Edge                                                   Ecur;
  bool                                                          same;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapE;
  TopExp::MapShapes(F1, TopAbs_EDGE, MapE);
  for (ie = 1; ie <= MapE.Extent() && !trouve; ie++)
  {
    Ecur = TopoDS::Edge(MapE(ie));
    same = false;
    for (i = E1.Lower(); i <= E1.Upper(); i++)
    {
      if (Ecur.IsSame(E1.Value(i)))
      {
        same = true;
      }
    }
    if (!same)
    {
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapV;
      TopExp::MapShapes(Ecur, TopAbs_VERTEX, MapV);
      if (MapV.Extent() == 2)
      {
        V1 = TopoDS::Vertex(MapV(1));
        V2 = TopoDS::Vertex(MapV(2));
        if (V1.IsSame(V))
        {
          Vtx    = V2;
          E      = Ecur;
          trouve = true;
        }
        else if (V2.IsSame(V))
        {
          Vtx    = V1;
          E      = Ecur;
          trouve = true;
        }
      }
    }
  }
  if (E.IsNull())
  {
    throw Standard_ConstructionError("Failed to find edge");
  }
}

//=======================================================================
// function : nbface
// purpose  : calculates the number of faces common to a vertex
//
//=======================================================================
int ChFi3d_nbface(const NCollection_List<TopoDS_Shape>& mapVF)
{
  int                                      nface = 0;
  NCollection_List<TopoDS_Shape>::Iterator ItF, JtF;
  int                                      fj = 0;
  for (ItF.Initialize(mapVF); ItF.More(); ItF.Next())
  {
    fj++;
    int                 kf  = 1;
    const TopoDS_Shape& cur = ItF.Value();
    for (JtF.Initialize(mapVF); JtF.More() && (kf < fj); JtF.Next(), kf++)
    {
      if (cur.IsSame(JtF.Value()))
      {
        break;
      }
    }
    if (kf == fj)
    {
      nface++;
    }
  }
  return nface;
}

//=======================================================================
// function : edge_common_faces
// purpose  :  determines two faces sharing an edge.
//            F1 = F2 if there is an edge to parce
//=======================================================================
void ChFi3d_edge_common_faces(const NCollection_List<TopoDS_Shape>& mapEF,
                              TopoDS_Face&                          F1,
                              TopoDS_Face&                          F2)
{
  NCollection_List<TopoDS_Shape>::Iterator It;
  TopoDS_Face                              F;
  bool                                     trouve;
  It.Initialize(mapEF);
  F1     = TopoDS::Face(It.Value());
  trouve = false;
  for (It.Initialize(mapEF); It.More() && !trouve; It.Next())
  {
    F = TopoDS::Face(It.Value());
    if (!F.IsSame(F1))
    {
      F2     = F;
      trouve = true;
    }
  }
  if (!trouve)
  {
    F2 = F1;
  }
}

/***********************************************************/
// gives the angle between edges E1 and E2.
// Vtx is the vertex common to the edges
/************************************************************/
double ChFi3d_AngleEdge(const TopoDS_Vertex& Vtx, const TopoDS_Edge& E1, const TopoDS_Edge& E2)
{
  double            angle;
  BRepAdaptor_Curve BCurv1(E1);
  BRepAdaptor_Curve BCurv2(E2);
  double            parE1, parE2;
  gp_Vec            dir1, dir2;
  gp_Pnt            P1, P2;
  parE1 = BRep_Tool::Parameter(Vtx, E1);
  parE2 = BRep_Tool::Parameter(Vtx, E2);
  BCurv1.D1(parE1, P1, dir1);
  BCurv2.D1(parE2, P2, dir2);
  if (!Vtx.IsSame(TopExp::FirstVertex(E1)))
  {
    dir1.Reverse();
  }
  if (!Vtx.IsSame(TopExp::FirstVertex(E2)))
  {
    dir2.Reverse();
  }
  angle = std::abs(dir1.Angle(dir2));
  return angle;
}

//==================================================================
// ChercheBordsLibres
// determines if vertex V1 has edges on free borders
// edgelibre1 and edgelibre2.
// It is supposed that a top can have only 2 edges on free borders
//===================================================================
void ChFi3d_ChercheBordsLibres(const ChFiDS_Map&    myVEMap,
                               const TopoDS_Vertex& V1,
                               bool&                bordlibre,
                               TopoDS_Edge&         edgelibre1,
                               TopoDS_Edge&         edgelibre2)
{
  bordlibre = false;
  NCollection_List<TopoDS_Shape>::Iterator ItE, ItE1;
  int                                      nboccur;
  for (ItE.Initialize(myVEMap(V1)); ItE.More() && !bordlibre; ItE.Next())
  {
    nboccur                = 0;
    const TopoDS_Edge& cur = TopoDS::Edge(ItE.Value());
    if (!BRep_Tool::Degenerated(cur))
    {
      for (ItE1.Initialize(myVEMap(V1)); ItE1.More(); ItE1.Next())
      {
        const TopoDS_Edge& cur1 = TopoDS::Edge(ItE1.Value());
        if (cur1.IsSame(cur))
        {
          nboccur++;
        }
      }
    }
    if (nboccur == 1)
    {
      edgelibre1 = cur;
      bordlibre  = true;
    }
  }
  if (bordlibre)
  {
    bordlibre = false;
    for (ItE.Initialize(myVEMap(V1)); ItE.More() && !bordlibre; ItE.Next())
    {
      nboccur                = 0;
      const TopoDS_Edge& cur = TopoDS::Edge(ItE.Value());
      if (!BRep_Tool::Degenerated(cur) && !cur.IsSame(edgelibre1))
      {
        for (ItE1.Initialize(myVEMap(V1)); ItE1.More(); ItE1.Next())
        {
          const TopoDS_Edge& cur1 = TopoDS::Edge(ItE1.Value());
          if (cur1.IsSame(cur))
          {
            nboccur++;
          }
        }
      }
      if (nboccur == 1)
      {
        edgelibre2 = cur;
        bordlibre  = true;
      }
    }
  }
}

//=======================================================================
// function : NbNotDegeneratedEdges
// purpose  : calculate the number of non-degenerated edges of Map VEMap(Vtx)
// Attention the edges of junctions are taken into account twice
//=======================================================================
int ChFi3d_NbNotDegeneratedEdges(const TopoDS_Vertex& Vtx, const ChFiDS_Map& VEMap)
{
  NCollection_List<TopoDS_Shape>::Iterator ItE;
  int                                      nba = VEMap(Vtx).Extent();
  for (ItE.Initialize(VEMap(Vtx)); ItE.More(); ItE.Next())
  {
    const TopoDS_Edge& cur = TopoDS::Edge(ItE.Value());
    if (BRep_Tool::Degenerated(cur))
    {
      nba--;
    }
  }
  return nba;
}

//=======================================================================
// function : NbSharpEdges
// purpose  : calculate the number of sharp edges of Map VEMap(Vtx)
// Attention the edges of junctions are taken into account twice
//=======================================================================
int ChFi3d_NbSharpEdges(const TopoDS_Vertex& Vtx, const ChFiDS_Map& VEMap, const ChFiDS_Map& EFMap)
{
  NCollection_List<TopoDS_Shape>::Iterator ItE;
  int                                      nba = VEMap(Vtx).Extent();
  for (ItE.Initialize(VEMap(Vtx)); ItE.More(); ItE.Next())
  {
    const TopoDS_Edge& cur = TopoDS::Edge(ItE.Value());
    if (BRep_Tool::Degenerated(cur))
    {
      nba--;
    }
    else
    {
      TopoDS_Face F1, F2;
      ChFi3d_conexfaces(cur, F1, F2, EFMap);
      if (!F2.IsNull() && ChFi3d::IsTangentFaces(cur, F1, F2, GeomAbs_G2))
      {
        nba--;
      }
    }
  }
  return nba;
}

//=======================================================================
// function : NumberOfEdges
// purpose  : calculate the number of edges arriving to the top Vtx
// degenerated edges are not taken into account.
//=======================================================================
int ChFi3d_NumberOfEdges(const TopoDS_Vertex& Vtx, const ChFiDS_Map& VEMap)
{
  int         nba;
  bool        bordlibre;
  TopoDS_Edge edgelibre1, edgelibre2;
  nba = ChFi3d_NbNotDegeneratedEdges(Vtx, VEMap);
  ChFi3d_ChercheBordsLibres(VEMap, Vtx, bordlibre, edgelibre1, edgelibre2);
  if (bordlibre)
  {
    nba = (nba - 2) / 2 + 2;
  }
  else
  {
    nba = nba / 2;
  }
  return nba;
}

//=======================================================================
// function : NumberOfSharpEdges
// purpose  : calculate the number of edges arriving to the top Vtx
// degenerated edges are not taken into account.
//=======================================================================
int ChFi3d_NumberOfSharpEdges(const TopoDS_Vertex& Vtx,
                              const ChFiDS_Map&    VEMap,
                              const ChFiDS_Map&    EFmap)
{
  int         nba;
  bool        bordlibre;
  TopoDS_Edge edgelibre1, edgelibre2;
  nba = ChFi3d_NbSharpEdges(Vtx, VEMap, EFmap);
  ChFi3d_ChercheBordsLibres(VEMap, Vtx, bordlibre, edgelibre1, edgelibre2);
  if (bordlibre)
  {
    nba = (nba - 2) / 2 + 2;
  }
  else
  {
    nba = nba / 2;
  }
  return nba;
}

//=====================================================
// function cherche_vertex
// finds common vertex between two edges
//=====================================================

void ChFi3d_cherche_vertex(const TopoDS_Edge& E1,
                           const TopoDS_Edge& E2,
                           TopoDS_Vertex&     vertex,
                           bool&              trouve)
{
  int           i, j;
  TopoDS_Vertex Vcur1, Vcur2;
  trouve = false;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapV1, MapV2;
  TopExp::MapShapes(E1, TopAbs_VERTEX, MapV1);
  TopExp::MapShapes(E2, TopAbs_VERTEX, MapV2);
  for (i = 1; i <= MapV1.Extent() && !trouve; i++)
  {
    TopoDS_Shape alocalshape = TopoDS_Shape(MapV1(i));
    Vcur1                    = TopoDS::Vertex(alocalshape);
    //    Vcur1=TopoDS::Vertex(TopoDS_Shape (MapV1(i)));
    for (j = 1; j <= MapV2.Extent() && !trouve; j++)
    {
      TopoDS_Shape aLocalShape = TopoDS_Shape(MapV2(j));
      Vcur2                    = TopoDS::Vertex(aLocalShape);
      //      Vcur2=TopoDS::Vertex(TopoDS_Shape (MapV2(j)));
      if (Vcur2.IsSame(Vcur1))
      {
        vertex = Vcur1;
        trouve = true;
      }
    }
  }
}

//=======================================================================
// function : ChFi3d_Couture
// purpose  : determine si F a une arete de couture
//=======================================================================
void ChFi3d_Couture(const TopoDS_Face& F, bool& couture, TopoDS_Edge& edgecouture)
{
  TopoDS_Edge Ecur;
  couture = false;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapE1;
  TopExp::MapShapes(F, TopAbs_EDGE, MapE1);
  TopLoc_Location           Loc;
  occ::handle<Geom_Surface> Surf = BRep_Tool::Surface(F, Loc);
  for (int i = 1; i <= MapE1.Extent() && !couture; i++)
  {
    TopoDS_Shape aLocalShape = TopoDS_Shape(MapE1(i));
    Ecur                     = TopoDS::Edge(aLocalShape);
    //      Ecur=TopoDS::Edge(TopoDS_Shape (MapE1(i)));
    if (BRep_Tool::IsClosed(Ecur, Surf, Loc))
    {
      couture     = true;
      edgecouture = Ecur;
    }
  }
}

//=================================================================================================

void ChFi3d_CoutureOnVertex(const TopoDS_Face&   F,
                            const TopoDS_Vertex& V,
                            bool&                couture,
                            TopoDS_Edge&         edgecouture)
{
  TopoDS_Edge Ecur;
  couture = false;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapE1;
  TopExp::MapShapes(F, TopAbs_EDGE, MapE1);
  TopLoc_Location           Loc;
  occ::handle<Geom_Surface> Surf = BRep_Tool::Surface(F, Loc);
  for (int i = 1; i <= MapE1.Extent(); i++)
  {
    TopoDS_Shape aLocalShape = TopoDS_Shape(MapE1(i));
    Ecur                     = TopoDS::Edge(aLocalShape);
    //      Ecur=TopoDS::Edge(TopoDS_Shape (MapE1(i)));
    if (BRep_Tool::IsClosed(Ecur, Surf, Loc))
    {
      TopoDS_Vertex Vf, Vl;
      TopExp::Vertices(Ecur, Vf, Vl);
      if (Vf.IsSame(V) || Vl.IsSame(V))
      {
        couture     = true;
        edgecouture = Ecur;
        break;
      }
    }
  }
}

//=================================================================================================

bool ChFi3d_IsPseudoSeam(const TopoDS_Edge& E, const TopoDS_Face& F)
{
  if (!BRep_Tool::IsClosed(E, F))
  {
    return false;
  }

  bool          NeighborSeamFound = false;
  TopoDS_Vertex Vf, Vl, V1, V2;
  TopExp::Vertices(E, Vf, Vl);
  TopExp_Explorer Explo(F, TopAbs_EDGE);
  for (; Explo.More(); Explo.Next())
  {
    TopoDS_Edge Ecur = TopoDS::Edge(Explo.Current());
    if (!Ecur.IsSame(E))
    {
      TopExp::Vertices(Ecur, V1, V2);
      if ((V1.IsSame(Vf) || V1.IsSame(Vl) || V2.IsSame(Vf) || V2.IsSame(Vl))
          && BRepTools::IsReallyClosed(Ecur, F))
      {
        NeighborSeamFound = true;
        break;
      }
    }
  }
  return NeighborSeamFound;
}

//=================================================================================================

occ::handle<Geom_BSplineCurve> ChFi3d_ApproxByC2(const occ::handle<Geom_Curve>& C)
{
  double First = C->FirstParameter(), Last = C->LastParameter();
  int    NbPoints = 101;

  NCollection_Array1<gp_Pnt> Points(1, NbPoints);
  double                     delta = (Last - First) / (NbPoints - 1);
  for (int i = 1; i <= NbPoints - 1; i++)
  {
    Points(i) = C->Value(First + (i - 1) * delta);
  }
  Points(NbPoints) = C->Value(Last);

  GeomAPI_PointsToBSpline        Approx(Points, Approx_ChordLength, 3, 8, GeomAbs_C2, 1.000001e-3);
  occ::handle<Geom_BSplineCurve> BS = Approx.Curve();
  return BS;
}

//=================================================================================================

bool ChFi3d_IsSmooth(const occ::handle<Geom_Curve>& C)
{
  GeomAdaptor_Curve GAC(C);

  int                        ii;
  int                        intrv, nbintv = GAC.NbIntervals(GeomAbs_CN);
  NCollection_Array1<double> TI(1, nbintv + 1);
  GAC.Intervals(TI, GeomAbs_CN);
  double            Resolution = gp::Resolution(), Curvature;
  GeomLProp_CLProps LProp(C, 2, Resolution);
  gp_Pnt            P1, P2;
  int               Discretisation = 30;

  gp_Vec PrevVec;
  bool   prevVecFound = false;
  int    intrvFound   = 0;
  for (intrv = 1; intrv <= nbintv; intrv++)
  {
    double t    = TI(intrv);
    double step = (TI(intrv + 1) - t) / Discretisation;
    for (ii = 1; ii <= Discretisation; ii++)
    {
      LProp.SetParameter(t);
      if (!LProp.IsTangentDefined())
      {
        return false;
      }
      Curvature = std::abs(LProp.Curvature());
      if (Curvature > Resolution)
      {
        C->D0(t, P1);
        LProp.CentreOfCurvature(P2);
        PrevVec      = gp_Vec(P1, P2);
        prevVecFound = true;
        break;
      }
      t += step;
    }
    if (prevVecFound)
    {
      intrvFound = intrv;
      break;
    }
  }

  if (!prevVecFound)
  {
    return true;
  }

  // for (intrv = 1; intrv <= nbintv; intrv++) {
  for (intrv = intrvFound; intrv <= nbintv; intrv++)
  {
    double t    = TI(intrv);
    double step = (TI(intrv + 1) - t) / Discretisation;
    for (ii = 1; ii <= Discretisation; ii++)
    {
      LProp.SetParameter(t);
      if (!LProp.IsTangentDefined())
      {
        return false;
      }
      Curvature = std::abs(LProp.Curvature());
      if (Curvature > Resolution)
      {
        C->D0(t, P1);
        LProp.CentreOfCurvature(P2);
        gp_Vec Vec(P1, P2);
        double Angle = PrevVec.Angle(Vec);
        if (Angle > M_PI / 3.)
        {
          return false;
        }
        double Ratio = Vec.Magnitude() / PrevVec.Magnitude();
        if (Ratio < 1.)
        {
          Ratio = 1. / Ratio;
        }
        if (Ratio > 2. && (intrv != nbintv || ii != Discretisation))
        {
          return false;
        }
        PrevVec = Vec;
      }
      t += step;
    }
  }

  return true;
}
