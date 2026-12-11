// Created on: 1994-03-09
// Created by: Isabelle GRIGNON
// Copyright (c) 1994-1999 Matra Datavision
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

//  Modified by skv - Mon Jun  7 18:38:57 2004 OCC5898
//  Modified by skv - Thu Aug 21 11:55:58 2008 OCC20222

#include <Adaptor2d_Curve2d.hxx>
#include <Blend_FuncInv.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAlgo_NormalProjection.hxx>
#include <BRepBlend_Line.hxx>
#include <BRepExtrema_ExtCC.hxx>
#include <BRepLib_MakeEdge.hxx>
#include <BRepTools.hxx>
#include <BRepTopAdaptor_TopolTool.hxx>
#include <ChFi3d.hxx>
#include <ChFi3d_Builder.hxx>
#include <ChFi3d_Builder_0.hxx>
#include <ChFiDS_CommonPoint.hxx>
#include <ChFiDS_FaceInterference.hxx>
#include <ChFiDS_SurfData.hxx>
#include <NCollection_Sequence.hxx>
#include <NCollection_HSequence.hxx>
#include <ChFiDS_Stripe.hxx>
#include <NCollection_List.hxx>
#include <ChFiDS_Map.hxx>
#include <ChFiDS_Spine.hxx>
#include <ElCLib.hxx>
#include <ElSLib.hxx>
#include <Extrema_ExtCC.hxx>
#include <Extrema_ExtPC.hxx>
#include <Extrema_ExtPS.hxx>
#include <Extrema_LocateExtCC.hxx>
#include <Extrema_POnCurv.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2dInt_GInter.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_BoundedCurve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Curve.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Line.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_Surface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <GeomAbs_Shape.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <GeomInt_IntSS.hxx>
#include <GeomLib.hxx>
#include <GeomProjLib.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec2d.hxx>
#include <IntAna_IntConicQuad.hxx>
#include <IntAna_Quadric.hxx>
#include <IntCurveSurface_HInter.hxx>
#include <IntCurveSurface_IntersectionPoint.hxx>
#include <IntRes2d_IntersectionPoint.hxx>
#include <Precision.hxx>
#include <Standard_ConstructionError.hxx>
#include <Standard_Failure.hxx>
#include <Standard_NotImplemented.hxx>
#include <vector>
#include <StdFail_NotDone.hxx>
#include <NCollection_Array1.hxx>
#include <TopAbs.hxx>
#include <TopAbs_Orientation.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopOpeBRepBuild_HBuilder.hxx>
#include <TopOpeBRepDS_Curve.hxx>
#include <TopOpeBRepDS_CurvePointInterference.hxx>
#include <TopOpeBRepDS_DataStructure.hxx>
#include <TopOpeBRepDS_HDataStructure.hxx>
#include <TopOpeBRepDS_Kind.hxx>
#include <TopOpeBRepDS_Interference.hxx>
#include <TopOpeBRepDS_Point.hxx>
#include <TopOpeBRepDS_SolidSurfaceInterference.hxx>
#include <TopOpeBRepDS_Surface.hxx>
#include <TopOpeBRepDS_SurfaceCurveInterference.hxx>
#include <TopOpeBRepDS_Transition.hxx>

#ifdef OCCT_DEBUG
//  Modified by Sergey KHROMOV - Thu Apr 11 12:23:40 2002 Begin
// The method
// ChFi3d_Builder::PerformMoreSurfdata(const int Index)
// is totally rewroted.
//  Modified by Sergey KHROMOV - Thu Apr 11 12:23:40 2002 End

extern double t_same, t_inter, t_sameinter;
extern void   ChFi3d_InitChron(OSD_Chronometer& ch);
extern void   ChFi3d_ResultChron(OSD_Chronometer& ch, double& time);
#endif
#include <Geom2dAPI_ProjectPointOnCurve.hxx>
#include <math_FunctionSample.hxx>
#include <IntRes2d_IntersectionSegment.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_BoundedSurface.hxx>

static double recadre(const double p,
                      const double ref,
                      const bool   isfirst,
                      const double first,
                      const double last)
{
  double pp = p;
  if (isfirst)
  {
    pp -= (last - first);
  }
  else
  {
    pp += (last - first);
  }
  if (std::abs(pp - ref) < std::abs(p - ref))
  {
    return pp;
  }
  return p;
}

//=======================================================================
// function : Update
// purpose  : Calculate the intersection of the face at the end of
//           the tangency line to update CommonPoint and its
//           parameter in FaceInterference.
//=======================================================================

static bool Update(const occ::handle<Adaptor3d_Surface>& fb,
                   const occ::handle<Adaptor2d_Curve2d>& pcfb,
                   const occ::handle<Adaptor3d_Surface>& surf,
                   ChFiDS_FaceInterference&              fi,
                   ChFiDS_CommonPoint&                   cp,
                   gp_Pnt2d&                             p2dbout,
                   const bool                            isfirst,
                   double&                               pared,
                   double&                               wop,
                   const double                          tol)
{
  Adaptor3d_CurveOnSurface         c1(pcfb, fb);
  occ::handle<Geom2d_Curve>        pc  = fi.PCurveOnSurf();
  occ::handle<Geom2dAdaptor_Curve> hpc = new Geom2dAdaptor_Curve(pc);
  Adaptor3d_CurveOnSurface         c2(hpc, surf);
  Extrema_LocateExtCC              ext(c1, c2, pared, wop);
  if (ext.IsDone())
  {
    double dist2 = ext.SquareDistance();
    if (dist2 < tol * tol)
    {
      Extrema_POnCurv ponc1, ponc2;
      ext.Point(ponc1, ponc2);
      double parfb = ponc1.Parameter();
      p2dbout      = pcfb->Value(parfb);
      pared        = ponc1.Parameter();
      wop          = ponc2.Parameter();
      fi.SetParameter(wop, isfirst);
      cp.Reset();
      cp.SetPoint(ponc1.Value());
      return true;
    }
  }
  return false;
}

//=======================================================================
// function : Update
// purpose  : Intersect surface <fb> and 3d curve <ct>
//           Update <isfirst> parameter of FaceInterference <fi> and point of
//           CommonPoint <cp>. Return new intersection parameters in <wop>
//           and <p2dbout>
//=======================================================================

static bool Update(const occ::handle<Adaptor3d_Surface>& fb,
                   const occ::handle<Adaptor3d_Curve>&   ct,
                   ChFiDS_FaceInterference&              fi,
                   ChFiDS_CommonPoint&                   cp,
                   gp_Pnt2d&                             p2dbout,
                   const bool                            isfirst,
                   double&                               wop)
{
  IntCurveSurface_HInter Intersection;
  // check if in KPart the limits of the tangency line
  // are already in place at this stage.
  // Modif lvt : the periodic cases are reframed, espercially if nothing was found.
  double w, uf = ct->FirstParameter(), ul = ct->LastParameter();

  double wbis = 0.;

  bool isperiodic = ct->IsPeriodic(), recadrebis = false;
  Intersection.Perform(ct, fb);
  if (Intersection.IsDone())
  {
    int    nbp = Intersection.NbPoints(), i, isol = 0, isolbis = 0;
    double dist    = Precision::Infinite();
    double distbis = Precision::Infinite();
    const double aWTol = Precision::PConfusion();
    for (i = 1; i <= nbp; i++)
    {
      w = Intersection.Point(i).W();
      if (isperiodic)
      {
        w = recadre(w, wop, isfirst, uf, ul);
      }
      if (uf - aWTol <= w && ul + aWTol >= w && std::abs(w - wop) < dist)
      {
        isol = i;
        dist = std::abs(w - wop);
      }
    }
    if (isperiodic)
    {
      for (i = 1; i <= nbp; i++)
      {
        w = Intersection.Point(i).W();
        if (uf <= w && ul >= w && std::abs(w - wop) < distbis
            && (std::abs(w - ul) <= 0.01 || std::abs(w - uf) <= 0.01))
        {
          isolbis    = i;
          wbis       = recadre(w, wop, isfirst, uf, ul);
          distbis    = std::abs(wbis - wop);
          recadrebis = true;
        }
      }
    }
    if (isol == 0 && isolbis == 0)
    {
      return false;
    }
    if (!recadrebis)
    {
      IntCurveSurface_IntersectionPoint pint = Intersection.Point(isol);
      p2dbout.SetCoord(pint.U(), pint.V());
      w = pint.W();
      if (isperiodic)
      {
        w = ElCLib::InPeriod(w, uf, ul);
      }
    }
    else
    {
      if (dist > distbis)
      {
        IntCurveSurface_IntersectionPoint pint = Intersection.Point(isolbis);
        p2dbout.SetCoord(pint.U(), pint.V());
        w = wbis;
      }
      else
      {
        IntCurveSurface_IntersectionPoint pint = Intersection.Point(isol);
        p2dbout.SetCoord(pint.U(), pint.V());
        w = pint.W();
        w = ElCLib::InPeriod(w, uf, ul);
      }
    }
    if (!isperiodic)
    {
      w = std::max(uf, std::min(ul, w));
    }
    fi.SetParameter(w, isfirst);
    cp.Reset();
    cp.SetPoint(ct->Value(w));
    wop = w;
    return true;
  }
  return false;
}

//=======================================================================
// function : IntersUpdateOnSame
// purpose  : Intersect  curve <c3dFI> of ChFi-<Fop> interference with extended
//           surface <HBs> of <Fprol> . Return intersection parameters in
//           <FprolUV>, <c3dU> and updating <FIop> and <CPop>
//           <HGs> is a surface of ChFi
//           <Fop> is a face having 2 edges at corner with OnSame state
//           <Fprol> is a face non-adjacent to spine edge
//           <Vtx> is a corner vertex
//=======================================================================

static bool IntersUpdateOnSame(occ::handle<GeomAdaptor_Surface>& HGs,
                               occ::handle<BRepAdaptor_Surface>& HBs,
                               const occ::handle<Geom_Curve>&    c3dFI,
                               const TopoDS_Face&                Fop,
                               const TopoDS_Face&                Fprol,
                               const TopoDS_Edge&                Eprol,
                               const TopoDS_Vertex&              Vtx,
                               const bool                        isFirst,
                               const double                      Tol,
                               ChFiDS_FaceInterference&          FIop,
                               ChFiDS_CommonPoint&               CPop,
                               gp_Pnt2d&                         FprolUV,
                               double&                           c3dU)
{
  // add more or less restrictive criterions to
  // decide if the intersection is done with the face at
  // extended end or if the end is sharp.
  double                         uf = FIop.FirstParameter();
  double                         ul = FIop.LastParameter();
  occ::handle<GeomAdaptor_Curve> Hc3df;
  if (c3dFI->IsPeriodic())
  {
    Hc3df = new GeomAdaptor_Curve(c3dFI);
  }
  else
  {
    const double aMargin = std::max(Tol, Precision::PConfusion());
    const double aUfExt  = std::max(c3dFI->FirstParameter(), uf - aMargin);
    const double aUlExt  = std::min(c3dFI->LastParameter(), ul + aMargin);
    Hc3df                = new GeomAdaptor_Curve(c3dFI, aUfExt, aUlExt);
  }

  if (Update(HBs, Hc3df, FIop, CPop, FprolUV, isFirst, c3dU))
  {
    return true;
  }

  if (!ChFi3d::IsTangentFaces(Eprol, Fprol, Fop))
  {
    return false;
  }

  occ::handle<Geom2d_Curve> gpcprol = BRep_Tool::CurveOnSurface(Eprol, Fprol, uf, ul);
  if (gpcprol.IsNull())
  {
    throw Standard_ConstructionError("Failed to get p-curve of edge");
  }
  occ::handle<Geom2dAdaptor_Curve> pcprol  = new Geom2dAdaptor_Curve(gpcprol);
  double                           partemp = BRep_Tool::Parameter(Vtx, Eprol);

  return Update(HBs, pcprol, HGs, FIop, CPop, FprolUV, isFirst, partemp, c3dU, Tol);
}

//=======================================================================
// function : Update
// purpose  : Calculate the extrema curveonsurf/curveonsurf to prefer
//           the values concerning the trace on surf and the pcurve on the
//           face at end.
//=======================================================================

static bool Update(const occ::handle<Adaptor3d_Surface>& face,
                   const occ::handle<Adaptor2d_Curve2d>& edonface,
                   const occ::handle<Adaptor3d_Surface>& surf,
                   ChFiDS_FaceInterference&              fi,
                   ChFiDS_CommonPoint&                   cp,
                   const bool                            isfirst)
{
  if (!cp.IsOnArc())
  {
    return false;
  }
  Adaptor3d_CurveOnSurface  c1(edonface, face);
  double                    pared      = cp.ParameterOnArc();
  double                    parltg     = fi.Parameter(isfirst);
  occ::handle<Geom2d_Curve> pc         = fi.PCurveOnSurf();
  double                    f          = fi.FirstParameter();
  double                    l          = fi.LastParameter();
  double                    delta      = 0.1 * (l - f);
  f                                    = std::max(f - delta, pc->FirstParameter());
  l                                    = std::min(l + delta, pc->LastParameter());
  occ::handle<Geom2dAdaptor_Curve> hpc = new Geom2dAdaptor_Curve(pc, f, l);
  Adaptor3d_CurveOnSurface         c2(hpc, surf);

  Extrema_LocateExtCC ext(c1, c2, pared, parltg);
  if (ext.IsDone())
  {
    Extrema_POnCurv ponc1, ponc2;
    ext.Point(ponc1, ponc2);
    pared  = ponc1.Parameter();
    parltg = ponc2.Parameter();
    if ((parltg > f) && (parltg < l))
    {
      ////modified by jgv, 10.05.2012 for the bug 23139, 25657////
      occ::handle<Geom2d_Curve> PConF = fi.PCurveOnFace();
      if (!PConF.IsNull())
      {
        occ::handle<Geom2d_TrimmedCurve> aTrCurve = occ::down_cast<Geom2d_TrimmedCurve>(PConF);
        if (!aTrCurve.IsNull())
        {
          PConF = aTrCurve->BasisCurve();
        }
        if (!PConF->IsPeriodic())
        {
          if (isfirst)
          {
            double fpar = PConF->FirstParameter();
            if (parltg < fpar)
            {
              parltg = fpar;
            }
          }
          else
          {
            double lpar = PConF->LastParameter();
            if (parltg > lpar)
            {
              parltg = lpar;
            }
          }
        }
      }
      /////////////////////////////////////////////////////
      fi.SetParameter(parltg, isfirst);
      cp.SetArc(cp.Tolerance(), cp.Arc(), pared, cp.TransitionOnArc());
      return true;
    }
  }
  return false;
}

//=================================================================================================

static void ChFi3d_ExtendSurface(occ::handle<Geom_Surface>& S, int& prol)
{
  if (prol)
  {
    return;
  }

  prol = (S->IsKind(STANDARD_TYPE(Geom_BSplineSurface))  ? 1
          : S->IsKind(STANDARD_TYPE(Geom_BezierSurface)) ? 2
                                                         : 0);
  if (!prol)
  {
    return;
  }

  double length, umin, umax, vmin, vmax;
  gp_Pnt P1, P2;
  S->Bounds(umin, umax, vmin, vmax);
  S->D0(umin, vmin, P1);
  S->D0(umax, vmax, P2);
  length = P1.Distance(P2);

  occ::handle<Geom_BoundedSurface> aBS = occ::down_cast<Geom_BoundedSurface>(S);
  GeomLib::ExtendSurfByLength(aBS, length, 1, false, true);
  GeomLib::ExtendSurfByLength(aBS, length, 1, true, true);
  GeomLib::ExtendSurfByLength(aBS, length, 1, false, false);
  GeomLib::ExtendSurfByLength(aBS, length, 1, true, false);
  S = aBS;
}

//=======================================================================
// function : ComputeCurve2d
// purpose  : calculate the 2d of the curve Ct on face Face
//=======================================================================

static void ComputeCurve2d(const occ::handle<Geom_Curve>& Ct,
                           TopoDS_Face&                   Face,
                           occ::handle<Geom2d_Curve>&     C2d)
{
  TopoDS_Edge                                                   E1;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapE1;
  BRepLib_MakeEdge                                              Bedge(Ct);
  TopoDS_Edge                                                   edg = Bedge.Edge();
  BRepAlgo_NormalProjection                                     OrtProj;
  OrtProj.Init(Face);
  OrtProj.Add(edg);
  OrtProj.SetParams(1.e-6, 1.e-6, GeomAbs_C1, 14, 16);
  OrtProj.SetLimit(false);
  OrtProj.Compute3d(false);
  OrtProj.Build();
  double up1, up2;
  if (OrtProj.IsDone())
  {
    TopExp::MapShapes(OrtProj.Projection(), TopAbs_EDGE, MapE1);
    if (MapE1.Extent() != 0)
    {
      TopoDS_Shape aLocalShape = TopoDS_Shape(MapE1(1));
      E1                       = TopoDS::Edge(aLocalShape);
      //      E1=TopoDS::Edge( TopoDS_Shape (MapE1(1)));
      C2d = BRep_Tool::CurveOnSurface(E1, Face, up1, up2);
    }
  }
}

//=================================================================================================

static void ChFi3d_Recale(const BRepAdaptor_Surface& Bs,
                          gp_Pnt2d&                  p1,
                          gp_Pnt2d&                  p2,
                          const bool                 refon1)
{
  occ::handle<Geom_Surface>                   surf = Bs.GeomSurfaceOriginal();
  occ::handle<Geom_RectangularTrimmedSurface> ts =
    occ::down_cast<Geom_RectangularTrimmedSurface>(surf);
  if (!ts.IsNull())
  {
    surf = ts->BasisSurface();
  }
  if (surf->IsUPeriodic())
  {
    double u1 = p1.X(), u2 = p2.X();
    double uper = surf->UPeriod();
    if (fabs(u2 - u1) > 0.5 * uper)
    {
      if (u2 < u1 && refon1)
      {
        u2 += uper;
      }
      else if (u2 < u1 && !refon1)
      {
        u1 -= uper;
      }
      else if (u1 < u2 && refon1)
      {
        u2 -= uper;
      }
      else if (u1 < u2 && !refon1)
      {
        u1 += uper;
      }
    }
    p1.SetX(u1);
    p2.SetX(u2);
  }
  if (surf->IsVPeriodic())
  {
    double v1 = p1.Y(), v2 = p2.Y();
    double vper = surf->VPeriod();
    if (fabs(v2 - v1) > 0.5 * vper)
    {
      if (v2 < v1 && refon1)
      {
        v2 += vper;
      }
      else if (v2 < v1 && !refon1)
      {
        v1 -= vper;
      }
      else if (v1 < v2 && refon1)
      {
        v2 -= vper;
      }
      else if (v1 < v2 && !refon1)
      {
        v1 += vper;
      }
    }
    p1.SetY(v1);
    p2.SetY(v2);
  }
}

//=======================================================================
// function : ChFi3d_SelectStripe
// purpose  : find stripe with ChFiDS_OnSame state if <thePrepareOnSame> is True
//=======================================================================

bool ChFi3d_SelectStripe(NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator& It,
                         const TopoDS_Vertex&                                    Vtx,
                         const bool                                              thePrepareOnSame)
{
  if (!thePrepareOnSame)
  {
    return true;
  }

  for (; It.More(); It.Next())
  {
    int                        sens   = 0;
    occ::handle<ChFiDS_Stripe> stripe = It.Value();
    ChFi3d_IndexOfSurfData(Vtx, stripe, sens);
    ChFiDS_State stat;
    if (sens == 1)
    {
      stat = stripe->Spine()->FirstStatus();
    }
    else
    {
      stat = stripe->Spine()->LastStatus();
    }
    if (stat == ChFiDS_OnSame)
    {
      return true;
    }
  }

  return false;
}

//=======================================================================
// function : PerformOverhangEndCorner
// purpose  : Handles a spine extremity corner where the governing cliff/
//            notch cylinder overhangs a narrower end wall face (F_wall).
//=======================================================================

bool ChFi3d_Builder::PerformOverhangEndCorner(const int                         theIndex,
                                              const occ::handle<ChFiDS_Stripe>& theStripe,
                                              occ::handle<ChFiDS_SurfData>&     theFd,
                                              const bool                        theIsFirst,
                                              ChFi3d_CliffPlan&                 thePlan,
                                              const bool                        thePrepareOnSame)
{
  if (thePlan.Spans.IsEmpty())
  {
    return false;
  }
  const int aEndSpanIdx = theIsFirst ? 1 : thePlan.Spans.Length();
  if (thePlan.Spans.Value(aEndSpanIdx).Kind != ChFi3d_SpanNotchOverhang)
  {
    return false;
  }
  if (thePrepareOnSame)
  {
    return true;
  }

  TopOpeBRepDS_DataStructure&    DStr  = myDS->ChangeDS();
  const TopoDS_Vertex&           Vtx   = myVDataMap.FindKey(theIndex);
  const occ::handle<ChFiDS_Spine> spine = theStripe->Spine();
  ChFi3d_CliffSpan&              aEndSpan = thePlan.Spans.ChangeValue(aEndSpanIdx);

  const int aCliffSide = thePlan.CliffSide;
  const int aOppSide   = 3 - aCliffSide;

  ChFiDS_CommonPoint& CPOpp   = theFd->ChangeVertex(theIsFirst, aOppSide);
  ChFiDS_CommonPoint& CPCliff = theFd->ChangeVertex(theIsFirst, aCliffSide);
  if (!CPOpp.IsOnArc())
  {
    // V3-2 Flavor 2: Boss-side overhang end where OppSide (F_base) is an extended OnSame slab
    // (CPOpp lies strictly in the interior of F_base, while Fv is the boss end wall on CliffSide).
    const ChFiDS_State aStatF2 = theIsFirst ? spine->FirstStatus() : spine->LastStatus();
    if (aStatF2 != ChFiDS_OnSame)
    {
      return false;
    }
    const ChFi3d_EndBoundaryChain& aEndCh =
      theIsFirst ? thePlan.EndChainFirst : thePlan.EndChainLast;
    if (!aEndCh.IsValid || aEndCh.Segments.Length() != 1)
    {
      return false;
    }
    const ChFi3d_EndBoundarySeg& aEndSeg = aEndCh.Segments.Value(1);
    if (aEndSeg.AdjFace.IsNull() || !aEndSeg.IsLine || !aEndSeg.IsPlanarAdj || !aEndSeg.IsConvex)
    {
      return false;
    }

    const TopoDS_Face aFvOrig = aEndSeg.AdjFace;
    TopoDS_Face       Fv      = aFvOrig;
    Fv.Orientation(TopAbs_FORWARD);
    TopoDS_Face Fad = TopoDS::Face(DStr.Shape(theFd->Index(aOppSide)));
    Fad.Orientation(TopAbs_FORWARD);
    TopoDS_Face Fop = TopoDS::Face(DStr.Shape(theFd->Index(aCliffSide)));
    Fop.Orientation(TopAbs_FORWARD);

    BRepAdaptor_Surface aFvSurfAd(Fv, false);
    if (aFvSurfAd.GetType() != GeomAbs_Plane)
    {
      return false;
    }
    const gp_Pln aPlFv  = aFvSurfAd.Plane();
    const gp_Pln aPlOpp = BRepAdaptor_Surface(Fad, false).Plane();

    const int                            aIsurf   = theFd->Surf();
    occ::handle<Geom_CylindricalSurface> aCylSurf =
      occ::down_cast<Geom_CylindricalSurface>(DStr.Surface(aIsurf).Surface());
    if (aCylSurf.IsNull())
    {
      return false;
    }
    const gp_Dir aAxisCyl = aCylSurf->Axis().Direction();

    // Intersect overhang wall line C_wall and opposite tangent line C_opp with end plane Fv.
    const gp_Lin        aWallLin(aEndSpan.WallLineOrigin, aAxisCyl);
    IntAna_IntConicQuad aIntWallFv(aWallLin, aPlFv, Precision::Angular(), Precision::Confusion());
    if (!aIntWallFv.IsDone() || aIntWallFv.IsParallel() || aIntWallFv.NbPoints() < 1)
    {
      return false;
    }
    const gp_Pnt aPEnd = aIntWallFv.Point(1);
    const double aVEnd = aIntWallFv.ParamOnConic(1);

    const ChFiDS_FaceInterference& aFiOpp    = theFd->Interference(aOppSide);
    const double                   aUOppCyl  = aFiOpp.PCurveOnSurf()->Value(0.0).X();
    const gp_Pnt                   aPOppOrg  = aCylSurf->Value(aUOppCyl, 0.0);
    const gp_Lin                   aOppLin(aPOppOrg, aAxisCyl);
    IntAna_IntConicQuad            aIntOppFv(aOppLin, aPlFv, Precision::Angular(), Precision::Confusion());
    if (!aIntOppFv.IsDone() || aIntOppFv.IsParallel() || aIntOppFv.NbPoints() < 1)
    {
      return false;
    }
    const gp_Pnt aPOppEnd = aIntOppFv.Point(1);
    const double aVOppEnd = aIntOppFv.ParamOnConic(1);

    // Locate base seam edge ArcOppBase = edge shared by Fv and Fad incident to Vtx.
    const TopoDS_Edge aArcspine  = theIsFirst ? spine->Edges(1) : spine->Edges(spine->NbEdges());
    const TopoDS_Edge aEFloorEnd = TopoDS::Edge(aEndSeg.Edge.Oriented(TopAbs_FORWARD));
    TopoDS_Edge       aArcOppBase;
    for (NCollection_List<TopoDS_Shape>::Iterator aItE(myVEMap(Vtx)); aItE.More(); aItE.Next())
    {
      const TopoDS_Edge& aEc = TopoDS::Edge(aItE.Value());
      if (aEc.IsSame(aArcspine) || aEc.IsSame(aEFloorEnd) || BRep_Tool::Degenerated(aEc)
          || !myEFMap.Contains(aEc))
      {
        continue;
      }
      bool aHasFv = false, aHasOpp = false;
      for (NCollection_List<TopoDS_Shape>::Iterator aItF(myEFMap(aEc)); aItF.More(); aItF.Next())
      {
        if (aItF.Value().IsSame(Fv))
        {
          aHasFv = true;
        }
        if (aItF.Value().IsSame(Fad))
        {
          aHasOpp = true;
        }
      }
      if (aHasFv && aHasOpp)
      {
        aArcOppBase = aEc;
        break;
      }
    }
    if (aArcOppBase.IsNull() || BRepAdaptor_Curve(aArcOppBase).GetType() != GeomAbs_Line)
    {
      return false;
    }

    // Locate corner vertex aVWallEnd on aEndSpan.WallEdge lying on Fv and edge shared by Fv & F_wall.
    TopoDS_Vertex aVa, aVb;
    TopExp::Vertices(aEndSpan.WallEdge, aVa, aVb);
    const TopoDS_Vertex aVWallEnd =
      (aPlFv.Distance(BRep_Tool::Pnt(aVa)) <= aPlFv.Distance(BRep_Tool::Pnt(aVb))) ? aVa : aVb;
    const gp_Pnt aPWallEnd = BRep_Tool::Pnt(aVWallEnd);

    TopoDS_Face aFWallFwd = aEndSpan.WallFace;
    aFWallFwd.Orientation(TopAbs_FORWARD);
    const gp_Pln aPlWall = BRepAdaptor_Surface(aFWallFwd, false).Plane();

    TopoDS_Edge   aEVertOrigFwd;
    TopoDS_Vertex aVBot;
    for (TopExp_Explorer aExW(aFWallFwd, TopAbs_EDGE); aExW.More(); aExW.Next())
    {
      const TopoDS_Edge& aEw = TopoDS::Edge(aExW.Current());
      if (aEw.IsSame(aEndSpan.WallEdge) || BRep_Tool::Degenerated(aEw))
      {
        continue;
      }
      TopoDS_Vertex aVw1, aVw2;
      TopExp::Vertices(aEw, aVw1, aVw2);
      if (!aVWallEnd.IsSame(aVw1) && !aVWallEnd.IsSame(aVw2))
      {
        continue;
      }
      bool aInFv = false;
      for (TopExp_Explorer aExV(Fv, TopAbs_EDGE); aExV.More(); aExV.Next())
      {
        if (aEw.IsSame(aExV.Current()))
        {
          aInFv = true;
          break;
        }
      }
      if (aInFv)
      {
        aEVertOrigFwd = TopoDS::Edge(aEw.Oriented(TopAbs_FORWARD));
        aVBot         = aVWallEnd.IsSame(aVw1) ? aVw2 : aVw1;
        break;
      }
    }
    if (aEVertOrigFwd.IsNull() || aVBot.IsNull())
    {
      return false;
    }

    // Update opp interference bound on cylinder to exact Fv hit.
    theFd->ChangeInterference(aOppSide).SetParameter(aVOppEnd, theIsFirst);

    // Compute shortened end-cap arc Cc = S_fillet intersect Fv running strictly Side 1 -> Side 2.
    const ChFiDS_FaceInterference& aFi1     = theFd->InterferenceOnS1();
    const ChFiDS_FaceInterference& aFi2     = theFd->InterferenceOnS2();
    const double                   aU1Cyl   = aFi1.PCurveOnSurf()->Value(0.0).X();
    const double                   aU2Cyl   = aFi2.PCurveOnSurf()->Value(0.0).X();
    const double                   aUMinCyl = std::min(aU1Cyl, aU2Cyl);
    const double                   aUMaxCyl = std::max(aU1Cyl, aU2Cyl);
    const double                   aVMinAll =
      std::min(std::min(aFi1.FirstParameter(), aFi2.FirstParameter()), std::min(aVEnd, aVOppEnd));
    const double aVMaxAll =
      std::max(std::max(aFi1.LastParameter(), aFi2.LastParameter()), std::max(aVEnd, aVOppEnd));
    const double aVMarg = std::max(0.5 * (aVMaxAll - aVMinAll), 4.0 * aCylSurf->Radius());
    occ::handle<GeomAdaptor_Surface> HGs =
      new GeomAdaptor_Surface(aCylSurf,
                              aUMinCyl - 0.1,
                              aUMaxCyl + 0.1,
                              aVMinAll - aVMarg,
                              aVMaxAll + aVMarg);
    occ::handle<BRepAdaptor_Surface> HBs = new BRepAdaptor_Surface(Fv, false);

    double aUfOpp = 0.0, aVfOpp = 0.0, aUfClf = 0.0, aVfClf = 0.0;
    ElSLib::PlaneParameters(aPlFv.Position(), aPOppEnd, aUfOpp, aVfOpp);
    ElSLib::PlaneParameters(aPlFv.Position(), aPEnd, aUfClf, aVfClf);
    const gp_Pnt2d aPfacOpp(aUfOpp, aVfOpp);
    const gp_Pnt2d aPfacCliff(aUfClf, aVfClf);
    const gp_Pnt2d aPfilOpp(aUOppCyl, aVOppEnd);
    const gp_Pnt2d aPfilCliff(aEndSpan.UWall, aVEnd);

    const gp_Pnt2d aPfil1 = (aCliffSide == 1) ? aPfilCliff : aPfilOpp;
    const gp_Pnt2d aPfac1 = (aCliffSide == 1) ? aPfacCliff : aPfacOpp;
    const gp_Pnt2d aPfil2 = (aCliffSide == 1) ? aPfilOpp : aPfilCliff;
    const gp_Pnt2d aPfac2 = (aCliffSide == 1) ? aPfacOpp : aPfacCliff;

    NCollection_Array1<double> Pardeb(1, 4), Parfin(1, 4);
    Pardeb(1) = aPfil1.X();
    Pardeb(2) = aPfil1.Y();
    Pardeb(3) = aPfac1.X();
    Pardeb(4) = aPfac1.Y();
    Parfin(1) = aPfil2.X();
    Parfin(2) = aPfil2.Y();
    Parfin(3) = aPfac2.X();
    Parfin(4) = aPfac2.Y();

    double uu1 = 0.0, uu2 = 0.0, vv1 = 0.0, vv2 = 0.0;
    ChFi3d_Boite(aPfac1, aPfac2, uu1, uu2, vv1, vv2);
    ChFi3d_BoundFac(*HBs, uu1, uu2, vv1, vv2);

    occ::handle<Geom_Curve>   aCc;
    occ::handle<Geom2d_Curve> aPs, aPc;
    double                    aTolReached = tolapp3d;
    if (!ChFi3d_ComputeCurves(HGs, HBs, Pardeb, Parfin, aCc, aPs, aPc, tolapp3d, tol2d, aTolReached))
    {
      throw Standard_Failure("PerformOverhangEndCorner : failed computing Flavor 2 end arc");
    }

    // Register P_end and P_oppEnd in DStr & on theStripe.
    const double aTolEnd = std::max(tolapp3d, aTolReached);
    const int    aIPend  = DStr.AddPoint(TopOpeBRepDS_Point(aPEnd, aTolEnd));
    const int    aIPOpp  = DStr.AddPoint(TopOpeBRepDS_Point(aPOppEnd, aTolEnd));

    CPCliff.Reset();
    CPCliff.SetPoint(aPEnd);
    CPCliff.SetTolerance(aTolEnd);
    CPOpp.Reset();
    CPOpp.SetPoint(aPOppEnd);
    CPOpp.SetTolerance(aTolEnd);
    theStripe->SetIndexPoint(aIPend, theIsFirst, aCliffSide);
    theStripe->SetIndexPoint(aIPOpp, theIsFirst, aOppSide);

    aEndSpan.EndHandledByCorner = true;
    aEndSpan.EndVParam          = aVEnd;
    aEndSpan.EndDSPointIdx      = aIPend;

    // Directly inject aCc onto Isurf and Fv using PerformCliffMultiFaceEndCorner's proven orientation protocol.
    const int aIshape1 = theFd->IndexOfS1();
    if (aIshape1 <= 0)
    {
      return false;
    }
    TopAbs_Orientation aTrafil1 = DStr.Shape(aIshape1).Orientation();
    aTrafil1                    = TopAbs::Compose(aTrafil1, theFd->Orientation());
    aTrafil1 = TopAbs::Compose(TopAbs::Reverse(theFd->InterferenceOnS1().Transition()), aTrafil1);
    const TopAbs_Orientation aOrSurf = theIsFirst ? TopAbs::Reverse(aTrafil1) : aTrafil1;
    const TopAbs_Orientation aOrOnFv =
      (aFvOrig.Orientation() == theFd->Orientation()) ? TopAbs::Reverse(aOrSurf) : aOrSurf;

    const int aIC     = DStr.AddCurve(TopOpeBRepDS_Curve(aCc, aTolReached));
    const int aIP1    = (aCliffSide == 1) ? aIPend : aIPOpp;
    const int aIP2    = (aCliffSide == 1) ? aIPOpp : aIPend;
    DStr.ChangeCurveInterferences(aIC).Append(
      ChFi3d_FilPointInDS(TopAbs_FORWARD, aIC, aIP1, aCc->FirstParameter(), false));
    DStr.ChangeCurveInterferences(aIC).Append(
      ChFi3d_FilPointInDS(TopAbs_REVERSED, aIC, aIP2, aCc->LastParameter(), false));
    DStr.ChangeSurfaceInterferences(aIsurf).Append(
      ChFi3d_FilCurveInDS(aIC, aIsurf, aPs, aOrSurf));
    const int aIShapeFv = DStr.AddShape(aFvOrig);
    DStr.ChangeShapeInterferences(aIShapeFv).Append(
      ChFi3d_FilCurveInDS(aIC, aIShapeFv, aPc, aOrOnFv));
    theStripe->InDS(theIsFirst);

    auto makeLine2dOnPlaneF2 = [](const gp_Pnt& theP0, const gp_Dir& theDir, const gp_Pln& thePln) {
      double aU0 = 0.0, aV0 = 0.0;
      ElSLib::PlaneParameters(thePln.Position(), theP0, aU0, aV0);
      const gp_Dir2d aD2d(theDir.Dot(thePln.Position().XDirection()),
                          theDir.Dot(thePln.Position().YDirection()));
      return occ::handle<Geom2d_Curve>(new Geom2d_Line(gp_Pnt2d(aU0, aV0), aD2d));
    };
    auto findOriInFaceFwdF2 = [](const TopoDS_Edge& theE, const TopoDS_Face& theFFwd) {
      for (TopExp_Explorer aEx(theFFwd, TopAbs_EDGE); aEx.More(); aEx.Next())
      {
        if (theE.IsSame(aEx.Current()))
        {
          return aEx.Current().Orientation();
        }
      }
      return TopAbs_FORWARD;
    };
    auto killEdgeInDSF2 = [&](const TopoDS_Edge& theEFwd) {
      const int aIE = DStr.AddShape(theEFwd);
      NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& aLI =
        DStr.ChangeShapeInterferences(aIE);
      for (TopExp_Explorer aExV(theEFwd, TopAbs_VERTEX); aExV.More(); aExV.Next())
      {
        const TopoDS_Vertex& aVv   = TopoDS::Vertex(aExV.Current());
        const int            aIVv  = DStr.AddShape(aVv);
        const double         aParV = BRep_Tool::Parameter(aVv, theEFwd);
        bool                 aHas  = false;
        for (NCollection_List<occ::handle<TopOpeBRepDS_Interference>>::Iterator aIt(aLI); aIt.More();
             aIt.Next())
        {
          if (aIt.Value()->GeometryType() == TopOpeBRepDS_VERTEX && aIt.Value()->Geometry() == aIVv)
          {
            aHas = true;
            break;
          }
        }
        if (!aHas)
        {
          aLI.Append(ChFi3d_FilVertexInDS(TopAbs::Reverse(aVv.Orientation()), aIE, aIVv, aParV));
        }
      }
    };

    // Kill spine extremity at Vtx and kill cliff-side end edge aEFloorEnd.
    {
      const int          aISp = DStr.AddShape(aArcspine);
      const int          aIV  = DStr.AddShape(Vtx);
      TopAbs_Orientation aOV  = TopAbs_FORWARD;
      for (TopExp_Explorer aExV(aArcspine.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); aExV.More();
           aExV.Next())
      {
        if (Vtx.IsSame(aExV.Current()))
        {
          aOV = aExV.Current().Orientation();
          break;
        }
      }
      NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& aLI =
        DStr.ChangeShapeInterferences(aISp);
      bool aHas = false;
      for (NCollection_List<occ::handle<TopOpeBRepDS_Interference>>::Iterator aIt(aLI); aIt.More();
           aIt.Next())
      {
        if (aIt.Value()->GeometryType() == TopOpeBRepDS_VERTEX && aIt.Value()->Geometry() == aIV)
        {
          aHas = true;
          break;
        }
      }
      if (!aHas)
      {
        aLI.Append(ChFi3d_FilVertexInDS(TopAbs::Reverse(aOV),
                                        aISp,
                                        aIV,
                                        BRep_Tool::Parameter(Vtx, aArcspine)));
      }
    }
    killEdgeInDSF2(aEFloorEnd);

    // Emit base seam zob3d (Vtx -> aPOppEnd) on Fv and Fad (F_base).
    {
      const TopAbs_Orientation aOArcFv  = findOriInFaceFwdF2(aArcOppBase, Fv);
      const TopAbs_Orientation aOArcOpp = findOriInFaceFwdF2(aArcOppBase, Fad);
      TopAbs_Orientation       aOVtx    = TopAbs_FORWARD;
      for (TopExp_Explorer aExV(aArcOppBase.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); aExV.More();
           aExV.Next())
      {
        if (Vtx.IsSame(aExV.Current()))
        {
          aOVtx = aExV.Current().Orientation();
          break;
        }
      }
      const gp_Pnt                   aPVtx   = BRep_Tool::Pnt(Vtx);
      const double                   aLZob   = aPVtx.Distance(aPOppEnd);
      const gp_Dir                   aDirZob = gp_Dir(gp_Vec(aPVtx, aPOppEnd));
      occ::handle<Geom_TrimmedCurve> aZobC3d =
        new Geom_TrimmedCurve(new Geom_Line(aPVtx, aDirZob), 0.0, aLZob);
      occ::handle<Geom2d_Curve> aZob2dFv =
        new Geom2d_TrimmedCurve(makeLine2dOnPlaneF2(aPVtx, aDirZob, aPlFv), 0.0, aLZob);
      occ::handle<Geom2d_Curve> aZob2dOpp =
        new Geom2d_TrimmedCurve(makeLine2dOnPlaneF2(aPVtx, aDirZob, aPlOpp), 0.0, aLZob);

      const TopAbs_Orientation aEtFvZ  = TopAbs::Reverse(TopAbs::Compose(aOVtx, aOArcFv));
      const TopAbs_Orientation aEtOppZ = TopAbs::Reverse(TopAbs::Compose(aOVtx, aOArcOpp));
      const int                aIOpp   = DStr.AddShape(Fad);
      const int                aIVtx   = DStr.AddShape(Vtx);
      const int                aIzob   = DStr.AddCurve(TopOpeBRepDS_Curve(aZobC3d, aTolEnd));
      DStr.ChangeShapeInterferences(aIShapeFv).Append(
        ChFi3d_FilCurveInDS(aIzob, aIShapeFv, aZob2dFv, aEtFvZ));
      DStr.ChangeShapeInterferences(aIOpp).Append(
        ChFi3d_FilCurveInDS(aIzob, aIOpp, aZob2dOpp, aEtOppZ));
      DStr.ChangeCurveInterferences(aIzob).Append(
        ChFi3d_FilVertexInDS(TopAbs_FORWARD, aIzob, aIVtx, 0.0));
      DStr.ChangeCurveInterferences(aIzob).Append(
        ChFi3d_FilPointInDS(TopAbs_REVERSED, aIzob, aIPOpp, aLZob, false));
    }

    // Emit corner extension between Fv and F_wall (VARIANT2 when eligible, else VARIANT1).
    {
      const gp_Dir             aDirUp         = gp_Dir(gp_Vec(aPWallEnd, aPEnd));
      const TopAbs_Orientation aOriVertInFv   = findOriInFaceFwdF2(aEVertOrigFwd, Fv);
      const TopAbs_Orientation aOriVertInWall = findOriInFaceFwdF2(aEVertOrigFwd, aFWallFwd);
      BRepAdaptor_Curve        aBcVert(aEVertOrigFwd);
      const gp_Vec             aDeVert =
        aBcVert.DN(0.5 * (aBcVert.FirstParameter() + aBcVert.LastParameter()), 1);

      bool aUseVariant2 = false;
      if (aBcVert.GetType() == GeomAbs_Line && aDeVert.SquareMagnitude() > Precision::SquareConfusion()
          && std::abs(gp_Dir(aDeVert).Dot(aDirUp)) > 1.0 - 1.e-5)
      {
        int  aNbAdj = 0;
        bool aHasFv = false, aHasWall = false;
        for (NCollection_List<TopoDS_Shape>::Iterator aItF(myEFMap(aEVertOrigFwd)); aItF.More();
             aItF.Next())
        {
          ++aNbAdj;
          if (aItF.Value().IsSame(Fv))
          {
            aHasFv = true;
          }
          if (aItF.Value().IsSame(aFWallFwd))
          {
            aHasWall = true;
          }
        }
        bool aNoExtraEdges = true;
        for (NCollection_List<TopoDS_Shape>::Iterator aItE(myVEMap(aVWallEnd)); aItE.More();
             aItE.Next())
        {
          const TopoDS_Shape& aEs = aItE.Value();
          if (!aEs.IsSame(aEVertOrigFwd) && !aEs.IsSame(aEndSpan.WallEdge)
              && !aEs.IsSame(aEFloorEnd))
          {
            aNoExtraEdges = false;
            break;
          }
        }
        aUseVariant2 = (aNbAdj == 2 && aHasFv && aHasWall && aNoExtraEdges);
      }

      const TopoDS_Vertex aVStart = aUseVariant2 ? aVBot : aVWallEnd;
      const gp_Pnt        aPStart = BRep_Tool::Pnt(aVStart);
      const double        aLVert  = aPStart.Distance(aPEnd);
      const gp_Dir        aDirV   = gp_Dir(gp_Vec(aPStart, aPEnd));
      if (aUseVariant2)
      {
        killEdgeInDSF2(aEVertOrigFwd);
      }

      occ::handle<Geom_TrimmedCurve> aVertTrim =
        new Geom_TrimmedCurve(new Geom_Line(aPStart, aDirV), 0.0, aLVert);
      const int aIVert = DStr.AddCurve(TopOpeBRepDS_Curve(aVertTrim, aTolEnd));

      occ::handle<Geom2d_Curve> aVert2dV =
        new Geom2d_TrimmedCurve(makeLine2dOnPlaneF2(aPStart, aDirV, aPlFv), 0.0, aLVert);
      occ::handle<Geom2d_Curve> aVert2dWall =
        new Geom2d_TrimmedCurve(makeLine2dOnPlaneF2(aPStart, aDirV, aPlWall), 0.0, aLVert);

      const bool               aSameDir    = (gp_Vec(aDirV).Dot(aDeVert) > 0.0);
      const TopAbs_Orientation aEtVertFv   = aSameDir ? aOriVertInFv : TopAbs::Reverse(aOriVertInFv);
      const TopAbs_Orientation aEtVertWall = aSameDir ? aOriVertInWall : TopAbs::Reverse(aOriVertInWall);

      const int aIWall = DStr.AddShape(aFWallFwd);
      DStr.ChangeShapeInterferences(aIShapeFv).Append(
        ChFi3d_FilCurveInDS(aIVert, aIShapeFv, aVert2dV, aEtVertFv));
      DStr.ChangeShapeInterferences(aIWall).Append(
        ChFi3d_FilCurveInDS(aIVert, aIWall, aVert2dWall, aEtVertWall));
      DStr.ChangeCurveInterferences(aIVert).Append(
        ChFi3d_FilVertexInDS(TopAbs_FORWARD, aIVert, DStr.AddShape(aVStart), 0.0));
      DStr.ChangeCurveInterferences(aIVert).Append(
        ChFi3d_FilPointInDS(TopAbs_REVERSED, aIVert, aIPend, aLVert, false));
    }

    return true;
  }

  const TopoDS_Edge Arcpiv = CPOpp.Arc();
  TopoDS_Face       Fad    = TopoDS::Face(DStr.Shape(theFd->Index(aOppSide)));
  TopoDS_Face       Fop    = TopoDS::Face(DStr.Shape(theFd->Index(aCliffSide)));
  TopoDS_Face       Fv;
  for (NCollection_List<TopoDS_Shape>::Iterator It(myEFMap(Arcpiv)); It.More(); It.Next())
  {
    if (!Fad.IsSame(It.Value()))
    {
      Fv = TopoDS::Face(It.Value());
      break;
    }
  }
  if (Fv.IsNull())
  {
    return false;
  }

  Fv.Orientation(TopAbs_FORWARD);
  Fad.Orientation(TopAbs_FORWARD);
  Fop.Orientation(TopAbs_FORWARD);

  BRepAdaptor_Surface aFvSurfAd(Fv, false);
  if (aFvSurfAd.GetType() != GeomAbs_Plane)
  {
    return false;
  }
  const gp_Pln aPlFv = aFvSurfAd.Plane();

  occ::handle<Geom_CylindricalSurface> aCylSurf =
    occ::down_cast<Geom_CylindricalSurface>(DStr.Surface(theFd->Surf()).Surface());
  if (aCylSurf.IsNull())
  {
    return false;
  }
  const gp_Dir aAxisCyl = aCylSurf->Axis().Direction();

  // Intersect elevated wall seam line C_wall with end face plane Fv.
  const gp_Lin        aWallLin(aEndSpan.WallLineOrigin, aAxisCyl);
  IntAna_IntConicQuad aIntWallFv(aWallLin, aPlFv, Precision::Angular(), Precision::Confusion());
  if (!aIntWallFv.IsDone() || aIntWallFv.IsParallel() || aIntWallFv.NbPoints() < 1)
  {
    return false;
  }
  const gp_Pnt aPEnd = aIntWallFv.Point(1);
  const double aVEnd = aIntWallFv.ParamOnConic(1);

  occ::handle<BRepAdaptor_Surface> HBs = new BRepAdaptor_Surface(Fv, false);
  occ::handle<BRepAdaptor_Surface> HBop = new BRepAdaptor_Surface(Fop);
  occ::handle<GeomAdaptor_Surface> HGs =
    new GeomAdaptor_Surface(DStr.Surface(theFd->Surf()).Surface());

  // Update CPOpp on Arcpiv / Fv
  {
    occ::handle<BRepAdaptor_Curve2d> pced = new BRepAdaptor_Curve2d();
    pced->Initialize(CPOpp.Arc(), Fv);
    ChFiDS_FaceInterference& aFiOpp = theFd->ChangeInterference(aOppSide);
    if ((aFiOpp.LastParameter() - aFiOpp.FirstParameter()) > 10.0 * tolesp)
    {
      Update(HBs, pced, HGs, aFiOpp, CPOpp, theIsFirst);
    }
  }

  // Compute shortened end-cap arc Cc = S_fillet intersect Fv from Side 1 to Side 2.
  HGs = ChFi3d_BoundSurf(DStr, theFd, 1, 2);
  double                    aUbid = 0.0, aVbid = 0.0;
  occ::handle<Geom2d_Curve> aHcOpp = BRep_Tool::CurveOnSurface(CPOpp.Arc(), Fv, aUbid, aVbid);
  if (aHcOpp.IsNull())
  {
    return false;
  }
  const gp_Pnt2d aPfacOpp = aHcOpp->Value(CPOpp.ParameterOnArc());
  double         aUfv = 0.0, aVfv = 0.0;
  ElSLib::PlaneParameters(aPlFv.Position(), aPEnd, aUfv, aVfv);
  const gp_Pnt2d aPfacCliff(aUfv, aVfv);

  const ChFiDS_FaceInterference& aFiOpp = theFd->Interference(aOppSide);
  const gp_Pnt2d aPfilOpp =
    aFiOpp.PCurveOnSurf()->Value(aFiOpp.Parameter(theIsFirst));
  const gp_Pnt2d aPfilCliff(aEndSpan.UWall, aVEnd);

  const gp_Pnt2d aPfil1 = (aCliffSide == 1) ? aPfilCliff : aPfilOpp;
  const gp_Pnt2d aPfac1 = (aCliffSide == 1) ? aPfacCliff : aPfacOpp;
  const gp_Pnt2d aPfil2 = (aCliffSide == 1) ? aPfilOpp : aPfilCliff;
  const gp_Pnt2d aPfac2 = (aCliffSide == 1) ? aPfacOpp : aPfacCliff;

  NCollection_Array1<double> Pardeb(1, 4), Parfin(1, 4);
  Pardeb(1) = aPfil1.X();
  Pardeb(2) = aPfil1.Y();
  Pardeb(3) = aPfac1.X();
  Pardeb(4) = aPfac1.Y();
  Parfin(1) = aPfil2.X();
  Parfin(2) = aPfil2.Y();
  Parfin(3) = aPfac2.X();
  Parfin(4) = aPfac2.Y();

  double uu1 = 0.0, uu2 = 0.0, vv1 = 0.0, vv2 = 0.0;
  ChFi3d_Boite(aPfac1, aPfac2, uu1, uu2, vv1, vv2);
  ChFi3d_BoundFac(*HBs, uu1, uu2, vv1, vv2);

  occ::handle<Geom_Curve>   Cc;
  occ::handle<Geom2d_Curve> Ps, Pc;
  double                    tolreached = tolapp3d;
  if (!ChFi3d_ComputeCurves(HGs, HBs, Pardeb, Parfin, Cc, Ps, Pc, tolapp3d, tol2d, tolreached))
  {
    throw Standard_Failure("PerformOverhangEndCorner : failed computing end arc");
  }
  const double aUdeb = Cc->FirstParameter();
  const double aUfin = Cc->LastParameter();

  // Register P_end and CPOpp in DStr and on theStripe.
  const double aTolEnd = std::max(tolapp3d, tolreached);
  const int    aIPend  = DStr.AddPoint(TopOpeBRepDS_Point(aPEnd, aTolEnd));
  CPCliff.Reset();
  CPCliff.SetPoint(aPEnd);
  CPCliff.SetTolerance(aTolEnd);
  theStripe->SetIndexPoint(aIPend, theIsFirst, aCliffSide);
  theStripe->SetIndexPoint(ChFi3d_IndexPointInDS(CPOpp, DStr), theIsFirst, aOppSide);

  aEndSpan.EndHandledByCorner = true;
  aEndSpan.EndVParam          = aVEnd;
  aEndSpan.EndDSPointIdx      = aIPend;

  // Register Cc on Fv and store on theStripe for ChFi3d_FilDS -> Isurf.
  const int          aIShapeFv = DStr.AddShape(Fv);
  TopAbs_Orientation aEtCc     = TopAbs_FORWARD;
  for (TopExp_Explorer aEx(Fv, TopAbs_EDGE); aEx.More(); aEx.Next())
  {
    if (aEx.Current().IsSame(Arcpiv))
    {
      if (aOppSide == 1)
      {
        aEtCc = TopAbs::Reverse(TopAbs::Compose(aEx.Current().Orientation(), CPOpp.TransitionOnArc()));
      }
      else
      {
        aEtCc = TopAbs::Compose(aEx.Current().Orientation(), CPOpp.TransitionOnArc());
      }
      break;
    }
  }
  const int aICurve = DStr.AddCurve(TopOpeBRepDS_Curve(Cc, tolreached));
  DStr.ChangeShapeInterferences(aIShapeFv).Append(
    ChFi3d_FilCurveInDS(aICurve, aIShapeFv, Pc, aEtCc));
  theStripe->ChangePCurve(theIsFirst) = Ps;
  theStripe->SetCurve(aICurve, theIsFirst);
  theStripe->SetParameters(theIsFirst, aUdeb, aUfin);

  // Locate corner vertex aVWallEnd on aEndSpan.WallEdge lying on Fv.
  TopoDS_Vertex aVa, aVb, aVWallEnd;
  TopExp::Vertices(aEndSpan.WallEdge, aVa, aVb);
  const double aDa = aPlFv.Distance(BRep_Tool::Pnt(aVa));
  const double aDb = aPlFv.Distance(BRep_Tool::Pnt(aVb));
  aVWallEnd        = (aDa <= aDb) ? aVa : aVb;
  const gp_Pnt aPWallEnd = BRep_Tool::Pnt(aVWallEnd);

  TopoDS_Face aFWallFwd = aEndSpan.WallFace;
  aFWallFwd.Orientation(TopAbs_FORWARD);
  const gp_Pln aPlWall = BRepAdaptor_Surface(aFWallFwd, false).Plane();

  // Helpers for analytic line on plane & edge killing in DStr.
  auto makeLine2dOnPlane = [](const gp_Pnt& theP0, const gp_Dir& theDir, const gp_Pln& thePln) {
    double aU0 = 0.0, aV0 = 0.0;
    ElSLib::PlaneParameters(thePln.Position(), theP0, aU0, aV0);
    const gp_Dir2d aD2d(theDir.Dot(thePln.Position().XDirection()),
                        theDir.Dot(thePln.Position().YDirection()));
    return occ::handle<Geom2d_Curve>(new Geom2d_Line(gp_Pnt2d(aU0, aV0), aD2d));
  };

  auto killEdgeInDS = [&](const TopoDS_Edge& theEFwd) {
    const int aIE = DStr.AddShape(theEFwd);
    NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& aLI =
      DStr.ChangeShapeInterferences(aIE);
    for (TopExp_Explorer aExV(theEFwd, TopAbs_VERTEX); aExV.More(); aExV.Next())
    {
      const TopoDS_Vertex& aVv   = TopoDS::Vertex(aExV.Current());
      const int            aIVv  = DStr.AddShape(aVv);
      const double         aParV = BRep_Tool::Parameter(aVv, theEFwd);
      bool                 aHas  = false;
      for (NCollection_List<occ::handle<TopOpeBRepDS_Interference>>::Iterator aIt(aLI); aIt.More();
           aIt.Next())
      {
        if (aIt.Value()->GeometryType() == TopOpeBRepDS_VERTEX && aIt.Value()->Geometry() == aIVv)
        {
          aHas = true;
          break;
        }
      }
      if (!aHas)
      {
        aLI.Append(ChFi3d_FilVertexInDS(TopAbs::Reverse(aVv.Orientation()), aIE, aIVv, aParV));
      }
    }
  };

  auto killSpineAtVtx = [&](const TopoDS_Edge& theSpineEdge) {
    const int          aISp = DStr.AddShape(theSpineEdge);
    const int          aIV  = DStr.AddShape(Vtx);
    TopAbs_Orientation aOV  = TopAbs_FORWARD;
    for (TopExp_Explorer aExV(theSpineEdge.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); aExV.More();
         aExV.Next())
    {
      if (Vtx.IsSame(aExV.Current()))
      {
        aOV = aExV.Current().Orientation();
        break;
      }
    }
    NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& aLI =
      DStr.ChangeShapeInterferences(aISp);
    bool aHas = false;
    for (NCollection_List<occ::handle<TopOpeBRepDS_Interference>>::Iterator aIt(aLI); aIt.More();
         aIt.Next())
    {
      if (aIt.Value()->GeometryType() == TopOpeBRepDS_VERTEX && aIt.Value()->Geometry() == aIV)
      {
        aHas = true;
        break;
      }
    }
    if (!aHas)
    {
      aLI.Append(ChFi3d_FilVertexInDS(TopAbs::Reverse(aOV),
                                      aISp,
                                      aIV,
                                      BRep_Tool::Parameter(Vtx, theSpineEdge)));
    }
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

  const TopoDS_Edge  Arcspine = theIsFirst ? spine->Edges(1) : spine->Edges(spine->NbEdges());
  const ChFiDS_State aStat    = theIsFirst ? spine->FirstStatus() : spine->LastStatus();
  const bool         aOnSame  = (aStat == ChFiDS_OnSame);

  // Always kill Arcspine at Vtx (handles both OnSame and OnDiff full-floor deletion cleanly).
  killSpineAtVtx(Arcspine);

  if (aOnSame)
  {
    // Find Arcprol (edge of Fv & Fop incident to Vtx, != Arcpiv).
    TopoDS_Edge        Arcprol;
    TopAbs_Orientation OArcprolv = TopAbs_FORWARD, OArcprolop = TopAbs_FORWARD;
    for (NCollection_List<TopoDS_Shape>::Iterator It(myVEMap(Vtx)); It.More() && Arcprol.IsNull();
         It.Next())
    {
      if (!Arcpiv.IsSame(It.Value()))
      {
        for (TopExp_Explorer aEx(Fv, TopAbs_EDGE); aEx.More(); aEx.Next())
        {
          if (It.Value().IsSame(aEx.Current()))
          {
            Arcprol   = TopoDS::Edge(It.Value());
            OArcprolv = aEx.Current().Orientation();
            break;
          }
        }
      }
    }
    if (Arcprol.IsNull())
    {
      return false;
    }
    OArcprolop = findOriInFaceFwd(Arcprol, Fop);

    TopAbs_Orientation OVtx = TopAbs_FORWARD;
    for (TopExp_Explorer aEx(Arcprol.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); aEx.More();
         aEx.Next())
    {
      if (Vtx.IsSame(aEx.Current()))
      {
        OVtx = aEx.Current().Orientation();
        break;
      }
    }

    // Build analytic zob3d from Vtx to aPWallEnd.
    const gp_Pnt aPVtx   = BRep_Tool::Pnt(Vtx);
    const double aLZob   = aPVtx.Distance(aPWallEnd);
    const gp_Dir aDirZob = gp_Dir(gp_Vec(aPVtx, aPWallEnd));
    occ::handle<Geom_Curve> aZobLine = new Geom_Line(aPVtx, aDirZob);
    const gp_Pln aPlOp               = BRepAdaptor_Surface(Fop, false).Plane();
    occ::handle<Geom2d_Curve> aZob2dV  = makeLine2dOnPlane(aPVtx, aDirZob, aPlFv);
    occ::handle<Geom2d_Curve> aZob2dOp = makeLine2dOnPlane(aPVtx, aDirZob, aPlOp);

    const TopAbs_Orientation aEtV  = TopAbs::Reverse(TopAbs::Compose(OVtx, OArcprolv));
    const TopAbs_Orientation aEtOp = TopAbs::Reverse(TopAbs::Compose(OVtx, OArcprolop));
    const int                aIop  = DStr.AddShape(Fop);
    const int                aIVtx = DStr.AddShape(Vtx);
    const int                aIVWE = DStr.AddShape(aVWallEnd);

    // Check if zob3d overlaps an outer boundary edge of Fop ending at aVWallEnd (e.g. (20,0,0)->(25,0,0)).
    bool               aHasOuterOv = false;
    TopoDS_Edge        aOutEdgeFwd;
    TopoDS_Vertex      aVsplit;
    double             aUsplit = 0.0;
    TopoDS_Face        aFadjFwd;
    TopAbs_Orientation aOriEoutInAdj = TopAbs_FORWARD;

    for (TopExp_Explorer aExOp(Fop, TopAbs_EDGE); aExOp.More() && !aHasOuterOv; aExOp.Next())
    {
      const TopoDS_Edge aCandFwd = TopoDS::Edge(aExOp.Current().Oriented(TopAbs_FORWARD));
      if (aCandFwd.IsSame(Arcprol) || aCandFwd.IsSame(aEndSpan.WallEdge)
          || BRep_Tool::Degenerated(aCandFwd))
      {
        continue;
      }
      TopoDS_Vertex aVc1, aVc2;
      TopExp::Vertices(aCandFwd, aVc1, aVc2);
      if (!aVWallEnd.IsSame(aVc1) && !aVWallEnd.IsSame(aVc2))
      {
        continue;
      }
      TopoDS_Vertex aVother = aVWallEnd.IsSame(aVc1) ? aVc2 : aVc1;
      const gp_Pnt  aPother = BRep_Tool::Pnt(aVother);
      const double  aUother = gp_Vec(aPVtx, aPother).Dot(gp_Vec(aDirZob));
      if (aUother <= 10.0 * tolapp3d || aUother >= aLZob - 10.0 * tolapp3d)
      {
        continue;
      }
      const gp_Pnt aProj = aPVtx.Translated(aUother * gp_Vec(aDirZob));
      const double aTolV = std::max(10.0 * tolapp3d, BRep_Tool::Tolerance(aVother));
      if (aPother.Distance(aProj) > aTolV)
      {
        continue;
      }
      TopoDS_Face aFadj;
      for (NCollection_List<TopoDS_Shape>::Iterator aItA(myEFMap(aCandFwd)); aItA.More();
           aItA.Next())
      {
        const TopoDS_Face& aCf = TopoDS::Face(aItA.Value());
        if (!aCf.IsSame(Fop) && !aCf.IsSame(Fv) && !aCf.IsSame(Fad))
        {
          aFadj = aCf;
          break;
        }
      }
      if (aFadj.IsNull())
      {
        continue;
      }
      aFadjFwd = aFadj;
      aFadjFwd.Orientation(TopAbs_FORWARD);
      aOutEdgeFwd   = aCandFwd;
      aVsplit       = aVother;
      aUsplit       = aUother;
      aOriEoutInAdj = findOriInFaceFwd(aCandFwd, aFadjFwd);
      aHasOuterOv   = true;
    }

    if (aHasOuterOv)
    {
      occ::handle<Geom_TrimmedCurve> aCurvIn = new Geom_TrimmedCurve(aZobLine, 0.0, aUsplit);
      occ::handle<Geom_TrimmedCurve> aCurvOv = new Geom_TrimmedCurve(aZobLine, aUsplit, aLZob);
      const int aIcurvIn = DStr.AddCurve(TopOpeBRepDS_Curve(aCurvIn, tolapp3d));
      const int aIcurvOv = DStr.AddCurve(TopOpeBRepDS_Curve(aCurvOv, tolapp3d));

      DStr.ChangeShapeInterferences(aIShapeFv).Append(
        ChFi3d_FilCurveInDS(aIcurvIn, aIShapeFv, new Geom2d_TrimmedCurve(aZob2dV, 0.0, aUsplit), aEtV));
      DStr.ChangeShapeInterferences(aIShapeFv).Append(
        ChFi3d_FilCurveInDS(aIcurvOv, aIShapeFv, new Geom2d_TrimmedCurve(aZob2dV, aUsplit, aLZob), aEtV));
      DStr.ChangeShapeInterferences(aIop).Append(
        ChFi3d_FilCurveInDS(aIcurvIn, aIop, new Geom2d_TrimmedCurve(aZob2dOp, 0.0, aUsplit), aEtOp));

      const gp_Pln              aPlAdj   = BRepAdaptor_Surface(aFadjFwd, false).Plane();
      occ::handle<Geom2d_Curve> aC2dAdj  = new Geom2d_TrimmedCurve(makeLine2dOnPlane(aPVtx, aDirZob, aPlAdj), aUsplit, aLZob);
      BRepAdaptor_Curve         aBaEout(aOutEdgeFwd);
      const gp_Vec              aDeout   = aBaEout.DN(0.5 * (aBaEout.FirstParameter() + aBaEout.LastParameter()), 1);
      const TopAbs_Orientation  aEtAdj   = (gp_Vec(aDirZob).Dot(aDeout) > 0.0) ? aOriEoutInAdj : TopAbs::Reverse(aOriEoutInAdj);
      const int                 aIadj    = DStr.AddShape(aFadjFwd);
      DStr.ChangeShapeInterferences(aIadj).Append(ChFi3d_FilCurveInDS(aIcurvOv, aIadj, aC2dAdj, aEtAdj));

      const int aIVsplit = DStr.AddShape(aVsplit);
      DStr.ChangeCurveInterferences(aIcurvIn).Append(ChFi3d_FilVertexInDS(TopAbs_FORWARD, aIcurvIn, aIVtx, 0.0));
      DStr.ChangeCurveInterferences(aIcurvIn).Append(ChFi3d_FilVertexInDS(TopAbs_REVERSED, aIcurvIn, aIVsplit, aUsplit));
      DStr.ChangeCurveInterferences(aIcurvOv).Append(ChFi3d_FilVertexInDS(TopAbs_FORWARD, aIcurvOv, aIVsplit, aUsplit));
      DStr.ChangeCurveInterferences(aIcurvOv).Append(ChFi3d_FilVertexInDS(TopAbs_REVERSED, aIcurvOv, aIVWE, aLZob));

      killEdgeInDS(aOutEdgeFwd);
    }
    else
    {
      occ::handle<Geom_TrimmedCurve> aCurvFull = new Geom_TrimmedCurve(aZobLine, 0.0, aLZob);
      const int                      aIzob     = DStr.AddCurve(TopOpeBRepDS_Curve(aCurvFull, tolapp3d));
      DStr.ChangeShapeInterferences(aIShapeFv).Append(
        ChFi3d_FilCurveInDS(aIzob, aIShapeFv, new Geom2d_TrimmedCurve(aZob2dV, 0.0, aLZob), aEtV));
      DStr.ChangeShapeInterferences(aIop).Append(
        ChFi3d_FilCurveInDS(aIzob, aIop, new Geom2d_TrimmedCurve(aZob2dOp, 0.0, aLZob), aEtOp));
      DStr.ChangeCurveInterferences(aIzob).Append(ChFi3d_FilVertexInDS(TopAbs_FORWARD, aIzob, aIVtx, 0.0));
      DStr.ChangeCurveInterferences(aIzob).Append(ChFi3d_FilVertexInDS(TopAbs_REVERSED, aIzob, aIVWE, aLZob));
    }

    // Emit upward vertical seam E_cap_wall: aVWallEnd -> aPEnd on Fv (aEtV) and F_wall.
    const double aLCap   = aPWallEnd.Distance(aPEnd);
    const gp_Dir aDirUp  = gp_Dir(gp_Vec(aPWallEnd, aPEnd));
    occ::handle<Geom_Curve>        aCapLin  = new Geom_Line(aPWallEnd, aDirUp);
    occ::handle<Geom_TrimmedCurve> aCapTrim = new Geom_TrimmedCurve(aCapLin, 0.0, aLCap);
    const int                      aICap    = DStr.AddCurve(TopOpeBRepDS_Curve(aCapTrim, aTolEnd));

    occ::handle<Geom2d_Curve> aCap2dV =
      new Geom2d_TrimmedCurve(makeLine2dOnPlane(aPWallEnd, aDirUp, aPlFv), 0.0, aLCap);
    occ::handle<Geom2d_Curve> aCap2dWall =
      new Geom2d_TrimmedCurve(makeLine2dOnPlane(aPWallEnd, aDirUp, aPlWall), 0.0, aLCap);

    // Inherit orientation on F_wall from its existing vertical edge incident to aVWallEnd.
    TopAbs_Orientation aEtCapWall = TopAbs_FORWARD;
    for (TopExp_Explorer aExW(aFWallFwd, TopAbs_EDGE); aExW.More(); aExW.Next())
    {
      const TopoDS_Edge& aEw = TopoDS::Edge(aExW.Current());
      if (aEw.IsSame(aEndSpan.WallEdge) || BRep_Tool::Degenerated(aEw))
      {
        continue;
      }
      TopoDS_Vertex aVw1, aVw2;
      TopExp::Vertices(aEw, aVw1, aVw2);
      if (aVWallEnd.IsSame(aVw1) || aVWallEnd.IsSame(aVw2))
      {
        const TopoDS_Edge aEwFwd = TopoDS::Edge(aEw.Oriented(TopAbs_FORWARD));
        BRepAdaptor_Curve aBcW(aEwFwd);
        const gp_Vec      aDw = aBcW.DN(0.5 * (aBcW.FirstParameter() + aBcW.LastParameter()), 1);
        aEtCapWall =
          (gp_Vec(aDirUp).Dot(aDw) > 0.0) ? aEw.Orientation() : TopAbs::Reverse(aEw.Orientation());
        break;
      }
    }

    const int aIWall = DStr.AddShape(aFWallFwd);
    DStr.ChangeShapeInterferences(aIShapeFv).Append(
      ChFi3d_FilCurveInDS(aICap, aIShapeFv, aCap2dV, aEtV));
    DStr.ChangeShapeInterferences(aIWall).Append(
      ChFi3d_FilCurveInDS(aICap, aIWall, aCap2dWall, aEtCapWall));
    DStr.ChangeCurveInterferences(aICap).Append(
      ChFi3d_FilVertexInDS(TopAbs_FORWARD, aICap, aIVWE, 0.0));
    DStr.ChangeCurveInterferences(aICap).Append(
      ChFi3d_FilPointInDS(TopAbs_REVERSED, aICap, aIPend, aLCap, false));
  }
  else
  {
    // OnDiff flush end wall: kill floor end edge E_floor_end, then extend vertical edge (VARIANT2 if eligible).
    TopoDS_Edge aEFloorEnd;
    for (TopExp_Explorer aExF(Fop, TopAbs_EDGE); aExF.More(); aExF.Next())
    {
      const TopoDS_Edge& aEf = TopoDS::Edge(aExF.Current());
      if (aEf.IsSame(Arcspine) || aEf.IsSame(aEndSpan.WallEdge) || BRep_Tool::Degenerated(aEf))
      {
        continue;
      }
      TopoDS_Vertex aVe1, aVe2;
      TopExp::Vertices(aEf, aVe1, aVe2);
      if ((Vtx.IsSame(aVe1) && aVWallEnd.IsSame(aVe2))
          || (Vtx.IsSame(aVe2) && aVWallEnd.IsSame(aVe1)))
      {
        aEFloorEnd = TopoDS::Edge(aEf.Oriented(TopAbs_FORWARD));
        break;
      }
    }
    if (!aEFloorEnd.IsNull())
    {
      killEdgeInDS(aEFloorEnd);
    }

    // Find original vertical edge shared by Fv and aFWallFwd incident to aVWallEnd.
    TopoDS_Edge   aEVertOrigFwd;
    TopoDS_Vertex aVBot;
    for (TopExp_Explorer aExW(aFWallFwd, TopAbs_EDGE); aExW.More(); aExW.Next())
    {
      const TopoDS_Edge& aEw = TopoDS::Edge(aExW.Current());
      if (aEw.IsSame(aEndSpan.WallEdge) || BRep_Tool::Degenerated(aEw))
      {
        continue;
      }
      TopoDS_Vertex aVw1, aVw2;
      TopExp::Vertices(aEw, aVw1, aVw2);
      if (!aVWallEnd.IsSame(aVw1) && !aVWallEnd.IsSame(aVw2))
      {
        continue;
      }
      // Verify it belongs to Fv too
      bool aInFv = false;
      for (TopExp_Explorer aExV(Fv, TopAbs_EDGE); aExV.More(); aExV.Next())
      {
        if (aEw.IsSame(aExV.Current()))
        {
          aInFv = true;
          break;
        }
      }
      if (aInFv)
      {
        aEVertOrigFwd = TopoDS::Edge(aEw.Oriented(TopAbs_FORWARD));
        aVBot         = aVWallEnd.IsSame(aVw1) ? aVw2 : aVw1;
        break;
      }
    }
    if (aEVertOrigFwd.IsNull() || aVBot.IsNull())
    {
      return false;
    }

    const gp_Dir             aDirUp         = gp_Dir(gp_Vec(aPWallEnd, aPEnd));
    const TopAbs_Orientation aOriVertInFv   = findOriInFaceFwd(aEVertOrigFwd, Fv);
    const TopAbs_Orientation aOriVertInWall = findOriInFaceFwd(aEVertOrigFwd, aFWallFwd);
    BRepAdaptor_Curve        aBcVert(aEVertOrigFwd);
    const gp_Vec             aDeVert =
      aBcVert.DN(0.5 * (aBcVert.FirstParameter() + aBcVert.LastParameter()), 1);

    // Check VARIANT2 eligibility (3 conditions).
    bool aUseVariant2 = false;
    if (aBcVert.GetType() == GeomAbs_Line && aDeVert.SquareMagnitude() > Precision::SquareConfusion()
        && std::abs(gp_Dir(aDeVert).Dot(aDirUp)) > 1.0 - 1.e-5)
    {
      int  aNbAdj = 0;
      bool aHasFv = false, aHasWall = false;
      for (NCollection_List<TopoDS_Shape>::Iterator aItF(myEFMap(aEVertOrigFwd)); aItF.More();
           aItF.Next())
      {
        ++aNbAdj;
        if (aItF.Value().IsSame(Fv))
        {
          aHasFv = true;
        }
        if (aItF.Value().IsSame(aFWallFwd))
        {
          aHasWall = true;
        }
      }
      bool aNoExtraEdges = true;
      for (NCollection_List<TopoDS_Shape>::Iterator aItE(myVEMap(aVWallEnd)); aItE.More();
           aItE.Next())
      {
        const TopoDS_Shape& aEs = aItE.Value();
        if (!aEs.IsSame(aEVertOrigFwd) && !aEs.IsSame(aEndSpan.WallEdge)
            && (aEFloorEnd.IsNull() || !aEs.IsSame(aEFloorEnd)))
        {
          aNoExtraEdges = false;
          break;
        }
      }
      aUseVariant2 = (aNbAdj == 2 && aHasFv && aHasWall && aNoExtraEdges);
    }

    const TopoDS_Vertex aVStart = aUseVariant2 ? aVBot : aVWallEnd;
    const gp_Pnt        aPStart = BRep_Tool::Pnt(aVStart);
    const double        aLVert  = aPStart.Distance(aPEnd);
    const gp_Dir        aDirV   = gp_Dir(gp_Vec(aPStart, aPEnd));
    if (aUseVariant2)
    {
      killEdgeInDS(aEVertOrigFwd);
    }

    occ::handle<Geom_Curve>        aVertLin  = new Geom_Line(aPStart, aDirV);
    occ::handle<Geom_TrimmedCurve> aVertTrim = new Geom_TrimmedCurve(aVertLin, 0.0, aLVert);
    const int                      aIVert    = DStr.AddCurve(TopOpeBRepDS_Curve(aVertTrim, aTolEnd));

    occ::handle<Geom2d_Curve> aVert2dV =
      new Geom2d_TrimmedCurve(makeLine2dOnPlane(aPStart, aDirV, aPlFv), 0.0, aLVert);
    occ::handle<Geom2d_Curve> aVert2dWall =
      new Geom2d_TrimmedCurve(makeLine2dOnPlane(aPStart, aDirV, aPlWall), 0.0, aLVert);

    const bool               aSameDir    = (gp_Vec(aDirV).Dot(aDeVert) > 0.0);
    const TopAbs_Orientation aEtVertFv   = aSameDir ? aOriVertInFv : TopAbs::Reverse(aOriVertInFv);
    const TopAbs_Orientation aEtVertWall = aSameDir ? aOriVertInWall : TopAbs::Reverse(aOriVertInWall);

    const int aIWall = DStr.AddShape(aFWallFwd);
    DStr.ChangeShapeInterferences(aIShapeFv).Append(
      ChFi3d_FilCurveInDS(aIVert, aIShapeFv, aVert2dV, aEtVertFv));
    DStr.ChangeShapeInterferences(aIWall).Append(
      ChFi3d_FilCurveInDS(aIVert, aIWall, aVert2dWall, aEtVertWall));
    DStr.ChangeCurveInterferences(aIVert).Append(
      ChFi3d_FilVertexInDS(TopAbs_FORWARD, aIVert, DStr.AddShape(aVStart), 0.0));
    DStr.ChangeCurveInterferences(aIVert).Append(
      ChFi3d_FilPointInDS(TopAbs_REVERSED, aIVert, aIPend, aLVert, false));
  }

  // Tighten CPOpp tolerance only (never inject bogus (d_contact, 0, 0) into P_end box).
  if (!CPOpp.IsVertex())
  {
    Bnd_Box aBoxOpp;
    aBoxOpp.Add(CPOpp.Point());
    if (CPOpp.IsOnArc())
    {
      ChFi3d_EnlargeBox(CPOpp.Arc(), myEFMap(CPOpp.Arc()), CPOpp.ParameterOnArc(), aBoxOpp);
    }
    ChFi3d_SetPointTolerance(DStr, aBoxOpp, theStripe->IndexPoint(theIsFirst, aOppSide));
  }

  return true;
}

//=======================================================================
// function : PerformCliffMultiFaceEndCorner
// purpose  : Native TopOpeBRepDS multi-face end-corner surgery (Route A)
//            for cliff-edge fillets whose end boundary is slanted (inward
//            taper or outward flare) and/or multi-segment (coplanar split
//            or non-coplanar kinked planar end walls). Supports full or
//            partial consumption of the cliff support face and VARIANT2
//            continuous crease extension (with VARIANT1 fallback).
//=======================================================================

bool ChFi3d_Builder::PerformCliffMultiFaceEndCorner(const int                         theIndex,
                                                    const occ::handle<ChFiDS_Stripe>& theStripe,
                                                    occ::handle<ChFiDS_SurfData>&     theFd,
                                                    const bool                        theIsFirst,
                                                    ChFi3d_CliffPlan&                 thePlan,
                                                    const bool                        thePrepareOnSame)
{
  const bool aUseOppChain =
    theIsFirst ? thePlan.HasOppSideChainFirst : thePlan.HasOppSideChainLast;
  const ChFi3d_EndBoundaryChain& aChain =
    aUseOppChain ? (theIsFirst ? thePlan.OppChainFirst : thePlan.OppChainLast)
                 : (theIsFirst ? thePlan.EndChainFirst : thePlan.EndChainLast);
  const int aN = aChain.Segments.Length();
  if (!aUseOppChain && (!aChain.IsValid || aN < 1 || (!aChain.IsSlanted && aN < 2)))
  {
    return false;
  }
  if (aUseOppChain && (!aChain.IsValid || aN < 1))
  {
    return false;
  }
  if (thePrepareOnSame)
  {
    return true;
  }

  if (!aChain.ReachesContact)
  {
    throw Standard_Failure("PerformCliffMultiFaceEndCorner : unsupported end chain");
  }
  for (int k = 1; k <= aN; ++k)
  {
    const ChFi3d_EndBoundarySeg& aSeg = aChain.Segments.Value(k);
    if (aSeg.AdjFace.IsNull())
    {
      throw Standard_Failure("PerformCliffMultiFaceEndCorner : null end wall face");
    }
  }

  TopOpeBRepDS_DataStructure&     DStr  = myDS->ChangeDS();
  const TopoDS_Vertex&            Vtx   = myVDataMap.FindKey(theIndex);
  const occ::handle<ChFiDS_Spine> spine = theStripe->Spine();

  const int aCliffSide = thePlan.CliffSide;
  const int aOppSide   = 3 - aCliffSide;
  const int aIsurf     = theFd->Surf();

  occ::handle<Geom_CylindricalSurface> aCylSurf =
    occ::down_cast<Geom_CylindricalSurface>(DStr.Surface(aIsurf).Surface());
  if (aCylSurf.IsNull())
  {
    throw Standard_Failure("PerformCliffMultiFaceEndCorner : non-cylindrical cliff surface");
  }

  const int aIshape1 = theFd->IndexOfS1();
  if (aIshape1 <= 0)
  {
    throw Standard_Failure("PerformCliffMultiFaceEndCorner : invalid S1 shape index");
  }
  TopAbs_Orientation aTrafil1 = DStr.Shape(aIshape1).Orientation();
  aTrafil1                    = TopAbs::Compose(aTrafil1, theFd->Orientation());
  aTrafil1                    = TopAbs::Compose(TopAbs::Reverse(theFd->InterferenceOnS1().Transition()), aTrafil1);
  // Orientation on Isurf for end-cap curves running strictly S1 -> S2:
  const TopAbs_Orientation aOrSurf = theIsFirst ? TopAbs::Reverse(aTrafil1) : aTrafil1;

  const ChFiDS_FaceInterference& aFi1 = theFd->InterferenceOnS1();
  const ChFiDS_FaceInterference& aFi2 = theFd->InterferenceOnS2();
  const double                   aU1Cyl   = aFi1.PCurveOnSurf()->Value(0.0).X();
  const double                   aU2Cyl   = aFi2.PCurveOnSurf()->Value(0.0).X();
  const double                   aUMinCyl = std::min(aU1Cyl, aU2Cyl);
  const double                   aUMaxCyl = std::max(aU1Cyl, aU2Cyl);
  const double                   aUCliff  = (aCliffSide == 1) ? aU1Cyl : aU2Cyl;
  const double                   aUOpp    = (aOppSide == 1) ? aU1Cyl : aU2Cyl;

  ChFiDS_CommonPoint& CPCliff = theFd->ChangeVertex(theIsFirst, aCliffSide);
  ChFiDS_CommonPoint& CPOpp   = theFd->ChangeVertex(theIsFirst, aOppSide);

  TopoDS_Face aFOpp = TopoDS::Face(DStr.Shape(theFd->Index(aOppSide)));
  TopoDS_Face aFOppFwd = aFOpp;
  aFOppFwd.Orientation(TopAbs_FORWARD);

  const TopoDS_Edge  Arcspine = theIsFirst ? spine->Edges(1) : spine->Edges(spine->NbEdges());
  const ChFiDS_State aStat    = theIsFirst ? spine->FirstStatus() : spine->LastStatus();
  const bool         aOnSame  = (aStat == ChFiDS_OnSame);

  // Local helpers matching PerformOverhangEndCorner idioms.
  auto makeLine2dOnPlane = [](const gp_Pnt& theP0, const gp_Dir& theDir, const gp_Pln& thePln) {
    double aU0 = 0.0, aV0 = 0.0;
    ElSLib::PlaneParameters(thePln.Position(), theP0, aU0, aV0);
    const gp_Dir2d aD2d(theDir.Dot(thePln.Position().XDirection()),
                        theDir.Dot(thePln.Position().YDirection()));
    return occ::handle<Geom2d_Curve>(new Geom2d_Line(gp_Pnt2d(aU0, aV0), aD2d));
  };

  auto killEdgeInDS = [&](const TopoDS_Edge& theEFwd) {
    const int aIE = DStr.AddShape(theEFwd);
    NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& aLI =
      DStr.ChangeShapeInterferences(aIE);
    for (TopExp_Explorer aExV(theEFwd, TopAbs_VERTEX); aExV.More(); aExV.Next())
    {
      const TopoDS_Vertex& aVv   = TopoDS::Vertex(aExV.Current());
      const int            aIVv  = DStr.AddShape(aVv);
      const double         aParV = BRep_Tool::Parameter(aVv, theEFwd);
      bool                 aHas  = false;
      for (NCollection_List<occ::handle<TopOpeBRepDS_Interference>>::Iterator aIt(aLI); aIt.More();
           aIt.Next())
      {
        if (aIt.Value()->GeometryType() == TopOpeBRepDS_VERTEX && aIt.Value()->Geometry() == aIVv)
        {
          aHas = true;
          break;
        }
      }
      if (!aHas)
      {
        aLI.Append(ChFi3d_FilVertexInDS(TopAbs::Reverse(aVv.Orientation()), aIE, aIVv, aParV));
      }
    }
  };

  auto killSpineAtVtx = [&](const TopoDS_Edge& theSpineEdge) {
    const int          aISp = DStr.AddShape(theSpineEdge);
    const int          aIV  = DStr.AddShape(Vtx);
    TopAbs_Orientation aOV  = TopAbs_FORWARD;
    for (TopExp_Explorer aExV(theSpineEdge.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); aExV.More();
         aExV.Next())
    {
      if (Vtx.IsSame(aExV.Current()))
      {
        aOV = aExV.Current().Orientation();
        break;
      }
    }
    NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& aLI =
      DStr.ChangeShapeInterferences(aISp);
    bool aHas = false;
    for (NCollection_List<occ::handle<TopOpeBRepDS_Interference>>::Iterator aIt(aLI); aIt.More();
         aIt.Next())
    {
      if (aIt.Value()->GeometryType() == TopOpeBRepDS_VERTEX && aIt.Value()->Geometry() == aIV)
      {
        aHas = true;
        break;
      }
    }
    if (!aHas)
    {
      aLI.Append(ChFi3d_FilVertexInDS(TopAbs::Reverse(aOV),
                                      aISp,
                                      aIV,
                                      BRep_Tool::Parameter(Vtx, theSpineEdge)));
    }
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

  // V2-5: General curved-surface helpers (unwrap base surface, UV projection with periodic chart alignment,
  // and 2D PCurve projection onto planar or curved faces).
  auto unwrapFaceSurface = [](const TopoDS_Face& theFace) -> occ::handle<Geom_Surface> {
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
  };

  auto alignUVToFaceChart = [&](const TopoDS_Face&               theFace,
                                const occ::handle<Geom_Surface>& theSurf,
                                double&                          theU,
                                double&                          theV) {
    double aFU1 = 0.0, aFU2 = 0.0, aFV1 = 0.0, aFV2 = 0.0;
    BRepTools::UVBounds(theFace, aFU1, aFU2, aFV1, aFV2);
    if (theSurf->IsUPeriodic())
    {
      const double aPer = theSurf->UPeriod();
      theU += std::round((0.5 * (aFU1 + aFU2) - theU) / aPer) * aPer;
    }
    if (theSurf->IsVPeriodic())
    {
      const double aPer = theSurf->VPeriod();
      theV += std::round((0.5 * (aFV1 + aFV2) - theV) / aPer) * aPer;
    }
  };

  auto projectPointOnFaceUV = [&](const gp_Pnt&      thePt,
                                  const TopoDS_Face& theFace,
                                  gp_Pnt2d&          theOutUV) -> bool {
    BRepAdaptor_Surface aBas(theFace, false);
    if (aBas.GetType() == GeomAbs_Plane)
    {
      double aU = 0.0, aV = 0.0;
      ElSLib::PlaneParameters(aBas.Plane().Position(), thePt, aU, aV);
      theOutUV.SetCoord(aU, aV);
      return true;
    }
    occ::handle<Geom_Surface> aSurf = unwrapFaceSurface(theFace);
    if (aSurf.IsNull())
    {
      return false;
    }
    double aU1, aU2, aV1, aV2;
    aSurf->Bounds(aU1, aU2, aV1, aV2);
    double aFU1, aFU2, aFV1, aFV2;
    BRepTools::UVBounds(theFace, aFU1, aFU2, aFV1, aFV2);
    const double aSpan = std::max(4.0 * aCylSurf->Radius(), 100.0);
    if (Precision::IsInfinite(aU1))
      aU1 = aFU1 - aSpan;
    if (Precision::IsInfinite(aU2))
      aU2 = aFU2 + aSpan;
    if (Precision::IsInfinite(aV1))
      aV1 = aFV1 - aSpan;
    if (Precision::IsInfinite(aV2))
      aV2 = aFV2 + aSpan;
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
    alignUVToFaceChart(theFace, aSurf, aU, aV);
    theOutUV.SetCoord(aU, aV);
    return true;
  };

  auto alignPCurveToFaceChart = [&](const occ::handle<Geom2d_Curve>& thePc,
                                    const TopoDS_Face&               theFace,
                                    const gp_Pnt2d&                  theRefUV) {
    if (thePc.IsNull())
    {
      return;
    }
    occ::handle<Geom_Surface> aSurf = unwrapFaceSurface(theFace);
    if (aSurf.IsNull())
    {
      return;
    }
    const gp_Pnt2d aMid = thePc->Value(0.5 * (thePc->FirstParameter() + thePc->LastParameter()));
    double         aShiftU = 0.0, aShiftV = 0.0;
    if (aSurf->IsUPeriodic())
    {
      const double aPer = aSurf->UPeriod();
      aShiftU           = std::round((theRefUV.X() - aMid.X()) / aPer) * aPer;
    }
    if (aSurf->IsVPeriodic())
    {
      const double aPer = aSurf->VPeriod();
      aShiftV           = std::round((theRefUV.Y() - aMid.Y()) / aPer) * aPer;
    }
    if (std::abs(aShiftU) > Precision::PConfusion() || std::abs(aShiftV) > Precision::PConfusion())
    {
      thePc->Translate(gp_Vec2d(aShiftU, aShiftV));
    }
  };

  auto make2dCurveOnFace = [&](const occ::handle<Geom_Curve>& theC3d,
                               const TopoDS_Face&             theFace,
                               const gp_Pnt2d&                theRefUV) -> occ::handle<Geom2d_Curve> {
    BRepAdaptor_Surface aBas(theFace, false);
    if (aBas.GetType() == GeomAbs_Plane)
    {
      occ::handle<Geom_TrimmedCurve> aTc = occ::down_cast<Geom_TrimmedCurve>(theC3d);
      occ::handle<Geom_Line>         aLn =
        occ::down_cast<Geom_Line>(aTc.IsNull() ? theC3d : aTc->BasisCurve());
      if (!aLn.IsNull())
      {
        const double aF = theC3d->FirstParameter();
        const double aL = theC3d->LastParameter();
        return new Geom2d_TrimmedCurve(
          makeLine2dOnPlane(theC3d->Value(aF), aLn->Lin().Direction(), aBas.Plane()),
          0.0,
          aL - aF);
      }
    }
    occ::handle<Geom_Surface> aSurf = unwrapFaceSurface(theFace);
    occ::handle<Geom2d_Curve> aPc   = GeomProjLib::Curve2d(theC3d, aSurf);
    if (!aPc.IsNull())
    {
      alignPCurveToFaceChart(aPc, theFace, theRefUV);
    }
    return aPc;
  };

  // V3-1: Base side-wall extension (OppSideEndChain — "顶到绿色面").
  if (aUseOppChain)
  {
    const ChFi3d_EndBoundaryChain& aCliffEnd =
      theIsFirst ? thePlan.EndChainFirst : thePlan.EndChainLast;
    if (!aCliffEnd.IsValid || aCliffEnd.Segments.Length() != 1)
    {
      throw Standard_Failure("PerformCliffMultiFaceEndCorner : invalid cliff end for OppSideChain");
    }
    const ChFi3d_EndBoundarySeg& aCliffSeg = aCliffEnd.Segments.Value(1);
    const TopoDS_Face&           aFLeft    = aCliffSeg.AdjFace;
    const TopoDS_Edge&           aETop     = aCliffSeg.Edge;

    const gp_Pln aPlOpp = BRepAdaptor_Surface(aFOpp, false).Plane();
    gp_Dir       aNOppOut =
      aPlOpp.Position().XDirection().Crossed(aPlOpp.Position().YDirection());
    if (aFOpp.Orientation() == TopAbs_REVERSED)
    {
      aNOppOut.Reverse();
    }

    std::vector<gp_Pnt>        aPts(aN + 1);
    std::vector<gp_Pnt2d>      aUVCyl(aN + 1);
    std::vector<int>           aIPs(aN + 1, 0);
    std::vector<bool>          aIsVtx(aN + 1, false);
    std::vector<TopoDS_Edge>   aSplitEdges(aN);
    std::vector<TopoDS_Vertex> aSplitBackV(aN);
    std::vector<gp_Dir>        aSplitDirs(aN);

    // 1a. P[0] on OppSide tangent line intersecting B_M.AdjFace (planar or curved).
    const ChFi3d_EndBoundarySeg& aSegBM = aChain.Segments.Value(aN);
    const TopoDS_Face&           aFBM   = aSegBM.AdjFace;
    occ::handle<Geom_Line>       aOppLin =
      occ::down_cast<Geom_Line>(DStr.Curve(theFd->Interference(aOppSide).LineIndex()).Curve());
    if (aOppLin.IsNull())
    {
      throw Standard_Failure("PerformCliffMultiFaceEndCorner : non-linear opp interference (V3-1)");
    }

    gp_Pnt aPBaseEnd;
    double aVOppEnd = 0.0;
    {
      BRepAdaptor_Surface aBasBM(aFBM, false);
      if (aBasBM.GetType() == GeomAbs_Plane)
      {
        IntAna_IntConicQuad aIntBase(aOppLin->Lin(),
                                     aBasBM.Plane(),
                                     Precision::Angular(),
                                     Precision::Confusion());
        if (!aIntBase.IsDone() || aIntBase.IsParallel() || aIntBase.NbPoints() < 1)
        {
          throw Standard_Failure("PerformCliffMultiFaceEndCorner : opp line missed B_M (V3-1)");
        }
        aPBaseEnd = aIntBase.Point(1);
        aVOppEnd  = aIntBase.ParamOnConic(1);
      }
      else
      {
        occ::handle<Geom_Surface> aSurfBM = unwrapFaceSurface(aFBM);
        double                    aU1, aU2, aV1, aV2;
        aSurfBM->Bounds(aU1, aU2, aV1, aV2);
        double aFU1, aFU2, aFV1, aFV2;
        BRepTools::UVBounds(aFBM, aFU1, aFU2, aFV1, aFV2);
        const double aSpan = std::max(4.0 * aCylSurf->Radius(), 100.0);
        if (Precision::IsInfinite(aU1))
          aU1 = aFU1 - aSpan;
        if (Precision::IsInfinite(aU2))
          aU2 = aFU2 + aSpan;
        if (Precision::IsInfinite(aV1))
          aV1 = aFV1 - aSpan;
        if (Precision::IsInfinite(aV2))
          aV2 = aFV2 + aSpan;
        occ::handle<GeomAdaptor_Curve> aHLine =
          new GeomAdaptor_Curve(aOppLin, aChain.OppUAtEnd - aSpan, aChain.OppUAtEnd + aSpan);
        occ::handle<GeomAdaptor_Surface> aHSBM =
          new GeomAdaptor_Surface(aSurfBM, aU1, aU2, aV1, aV2);
        IntCurveSurface_HInter aInterBM;
        aInterBM.Perform(aHLine, aHSBM);
        if (!aInterBM.IsDone() || aInterBM.NbPoints() < 1)
        {
          throw Standard_Failure("PerformCliffMultiFaceEndCorner : opp line missed curved B_M (V3-1)");
        }
        int    aBestI   = 1;
        double aBestDel = std::abs(aInterBM.Point(1).W() - aChain.OppUAtEnd);
        for (int i = 2; i <= aInterBM.NbPoints(); ++i)
        {
          const double aDel = std::abs(aInterBM.Point(i).W() - aChain.OppUAtEnd);
          if (aDel < aBestDel)
          {
            aBestDel = aDel;
            aBestI   = i;
          }
        }
        aPBaseEnd = aInterBM.Point(aBestI).Pnt();
        aVOppEnd  = aInterBM.Point(aBestI).W();
      }
    }
    theFd->ChangeInterference(aOppSide).SetParameter(aVOppEnd, theIsFirst);

    aPts[0]   = aPBaseEnd;
    aUVCyl[0] = gp_Pnt2d(aUOpp, aVOppEnd);

    // Trim or kill B_M.Edge at P[0].
    const TopoDS_Edge aBmFwd = TopoDS::Edge(aSegBM.Edge.Oriented(TopAbs_FORWARD));
    if (aChain.IsFullAtEnd && !aChain.TopVtx.IsNull())
    {
      killEdgeInDS(aBmFwd);
      aIPs[0]   = DStr.AddShape(aChain.TopVtx);
      aIsVtx[0] = true;
      aPts[0]   = BRep_Tool::Pnt(aChain.TopVtx);
      CPOpp.Reset();
      CPOpp.SetVertex(aChain.TopVtx);
      CPOpp.SetPoint(aPts[0]);
      CPOpp.SetTolerance(std::max(tolapp3d, BRep_Tool::Tolerance(aChain.TopVtx)));
    }
    else
    {
      BRepAdaptor_Curve aBcBm(aBmFwd);
      Extrema_ExtPC     aExtBm(aPBaseEnd, aBcBm);
      if (!aExtBm.IsDone() || aExtBm.NbExt() == 0)
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : failed projecting P[0] on B_M");
      }
      int    aBestI = 1;
      double aMinSq = aExtBm.SquareDistance(1);
      for (int e = 2; e <= aExtBm.NbExt(); ++e)
      {
        if (aExtBm.SquareDistance(e) < aMinSq)
        {
          aMinSq = aExtBm.SquareDistance(e);
          aBestI = e;
        }
      }
      const double aParP0 = aExtBm.Point(aBestI).Parameter();
      aIPs[0]             = DStr.AddPoint(TopOpeBRepDS_Point(aPBaseEnd, tolapp3d));
      aIsVtx[0]           = false;
      CPOpp.Reset();
      CPOpp.SetPoint(aPBaseEnd);
      CPOpp.SetTolerance(tolapp3d);

      TopAbs_Orientation aOStart = TopAbs_FORWARD;
      for (TopExp_Explorer aExV(aBmFwd, TopAbs_VERTEX); aExV.More(); aExV.Next())
      {
        if (aSegBM.StartVtx.IsSame(aExV.Current()))
        {
          aOStart = aExV.Current().Orientation();
          break;
        }
      }
      const int aIBm = DStr.AddShape(aBmFwd);
      DStr.ChangeShapeInterferences(aIBm).Append(
        ChFi3d_FilVertexInDS(TopAbs::Reverse(aOStart),
                             aIBm,
                             DStr.AddShape(aSegBM.StartVtx),
                             BRep_Tool::Parameter(aSegBM.StartVtx, aBmFwd)));
      DStr.ChangeShapeInterferences(aIBm).Append(
        ChFi3d_FilPointInDS(aOStart, aIBm, aIPs[0], aParP0, false));
    }
    theStripe->SetIndexPoint(aIPs[0], theIsFirst, aOppSide);

    // 1b. Intermediate vertical crease points P[1..M-1] walking backwards B_M -> B_1.
    for (int k = 1; k < aN; ++k)
    {
      const ChFi3d_EndBoundarySeg& aSegLow  = aChain.Segments.Value(aN - k);
      const ChFi3d_EndBoundarySeg& aSegHigh = aChain.Segments.Value(aN - k + 1);
      const TopoDS_Vertex&         aVk      = aSegLow.EndVtx;
      const gp_Pnt                 aPVk     = BRep_Tool::Pnt(aVk);

      TopoDS_Edge aESplit;
      TopoDS_Edge aESplitFallback;
      for (NCollection_List<TopoDS_Shape>::Iterator aItE(myVEMap(aVk)); aItE.More(); aItE.Next())
      {
        const TopoDS_Edge& aEc = TopoDS::Edge(aItE.Value());
        if (aEc.IsSame(aSegLow.Edge) || aEc.IsSame(aSegHigh.Edge) || BRep_Tool::Degenerated(aEc))
        {
          continue;
        }
        bool aHasLow = false, aHasHigh = false;
        if (myEFMap.Contains(aEc))
        {
          for (NCollection_List<TopoDS_Shape>::Iterator aItF(myEFMap(aEc)); aItF.More(); aItF.Next())
          {
            if (aItF.Value().IsSame(aSegLow.AdjFace))
            {
              aHasLow = true;
            }
            if (aItF.Value().IsSame(aSegHigh.AdjFace))
            {
              aHasHigh = true;
            }
          }
        }
        if (aHasLow && aHasHigh)
        {
          if (aESplitFallback.IsNull())
          {
            aESplitFallback = aEc;
          }
          TopoDS_Vertex aVaC, aVbC;
          TopExp::Vertices(aEc, aVaC, aVbC);
          const TopoDS_Vertex aVOth = aVk.IsSame(aVaC) ? aVbC : aVaC;
          if (gp_Vec(aPVk, BRep_Tool::Pnt(aVOth)).Dot(gp_Vec(aNOppOut)) < -1.e-3)
          {
            aESplit = aEc;
            break;
          }
        }
      }
      if (aESplit.IsNull())
      {
        aESplit = aESplitFallback;
      }
      if (aESplit.IsNull())
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : V3-1 vertical crease not found");
      }

      BRepAdaptor_Curve aBcSp(aESplit);
      if (aBcSp.GetType() != GeomAbs_Line)
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : V3-1 non-linear vertical crease");
      }
      TopoDS_Vertex aVa, aVb;
      TopExp::Vertices(aESplit, aVa, aVb);
      const TopoDS_Vertex aVBot   = aVk.IsSame(aVa) ? aVb : aVa;
      const gp_Pnt        aPBot   = BRep_Tool::Pnt(aVBot);
      const gp_Vec        aVUp(aPBot, aPVk);
      if (aVUp.Magnitude() <= Precision::Confusion())
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : V3-1 degenerate vertical crease");
      }
      const gp_Dir aDirUp(aVUp);

      IntAna_IntConicQuad aIntSp(gp_Lin(aPVk, aDirUp), IntAna_Quadric(aCylSurf->Cylinder()));
      if (!aIntSp.IsDone() || aIntSp.IsInQuadric() || aIntSp.NbPoints() < 1)
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : V3-1 crease missed cylinder");
      }

      bool   aFound  = false;
      double aBestT  = RealLast();
      gp_Pnt aBestP;
      double aBestUc = 0.0, aBestVc = 0.0;
      for (int r = 1; r <= aIntSp.NbPoints(); ++r)
      {
        const double aT = aIntSp.ParamOnConic(r);
        if (aT <= tolapp3d)
        {
          continue;
        }
        const gp_Pnt aPr = aIntSp.Point(r);
        double       aUc = 0.0, aVc = 0.0;
        ElSLib::CylinderParameters(aCylSurf->Position(), aCylSurf->Radius(), aPr, aUc, aVc);
        while (aUc < aUMinCyl - M_PI)
        {
          aUc += 2.0 * M_PI;
        }
        while (aUc >= aUMinCyl + M_PI)
        {
          aUc -= 2.0 * M_PI;
        }
        if (aUc > aUMinCyl + Precision::Angular() && aUc < aUMaxCyl - Precision::Angular()
            && aT < aBestT)
        {
          aFound  = true;
          aBestT  = aT;
          aBestP  = aPr;
          aBestUc = aUc;
          aBestVc = aVc;
        }
      }
      if (!aFound)
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : V3-1 no valid crease-cylinder hit");
      }

      aSplitEdges[k] = aESplit;
      aSplitBackV[k] = aVBot;
      aSplitDirs[k]  = aDirUp;
      aPts[k]        = aBestP;
      aUVCyl[k]      = gp_Pnt2d(aBestUc, aBestVc);
      aIPs[k]        = DStr.AddPoint(TopOpeBRepDS_Point(aBestP, tolapp3d));
      aIsVtx[k]      = false;
    }

    // 1c. P[M] on CliffSide at aCliffEnd.UAtContact.
    occ::handle<Geom_Line> aCliffLin =
      occ::down_cast<Geom_Line>(DStr.Curve(theFd->Interference(aCliffSide).LineIndex()).Curve());
    if (aCliffLin.IsNull())
    {
      throw Standard_Failure("PerformCliffMultiFaceEndCorner : non-linear cliff interference (V3-1)");
    }
    const gp_Pnt aPTop =
      aCliffEnd.IsFullAtEnd ? BRep_Tool::Pnt(aCliffEnd.TopVtx) : aCliffLin->Value(aCliffEnd.UAtContact);
    theFd->ChangeInterference(aCliffSide).SetParameter(aCliffEnd.UAtContact, theIsFirst);

    aPts[aN]   = aPTop;
    aUVCyl[aN] = gp_Pnt2d(aUCliff, aCliffEnd.UAtContact);
    if (aCliffEnd.IsFullAtEnd && !aCliffEnd.TopVtx.IsNull())
    {
      aIPs[aN]   = DStr.AddShape(aCliffEnd.TopVtx);
      aIsVtx[aN] = true;
      CPCliff.Reset();
      CPCliff.SetVertex(aCliffEnd.TopVtx);
      CPCliff.SetPoint(aPTop);
      CPCliff.SetTolerance(std::max(tolapp3d, BRep_Tool::Tolerance(aCliffEnd.TopVtx)));
    }
    else
    {
      aIPs[aN]   = DStr.AddPoint(TopOpeBRepDS_Point(aPTop, tolapp3d));
      aIsVtx[aN] = false;
      CPCliff.Reset();
      CPCliff.SetPoint(aPTop);
      CPCliff.SetTolerance(tolapp3d);
    }
    theStripe->SetIndexPoint(aIPs[aN], theIsFirst, aCliffSide);

    // Verify strict u_cyl monotonicity across P[0..M].
    const double aSignCyl = (aCliffSide == 2) ? 1.0 : -1.0;
    for (int k = 0; k < aN; ++k)
    {
      if (aSignCyl * (aUVCyl[k + 1].X() - aUVCyl[k].X()) <= 1.e-4)
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : V3-1 non-monotone u_cyl");
      }
    }

    // 2. Bounded cylinder adaptor covering all end-cap points.
    double aVMinAll = std::min(aFi1.FirstParameter(), aFi2.FirstParameter());
    double aVMaxAll = std::max(aFi1.LastParameter(), aFi2.LastParameter());
    for (int k = 0; k <= aN; ++k)
    {
      aVMinAll = std::min(aVMinAll, aUVCyl[k].Y());
      aVMaxAll = std::max(aVMaxAll, aUVCyl[k].Y());
    }
    const double aVMarg = std::max(0.5 * (aVMaxAll - aVMinAll), 4.0 * aCylSurf->Radius());
    occ::handle<GeomAdaptor_Surface> HGs =
      new GeomAdaptor_Surface(aCylSurf,
                              aUMinCyl - 0.1,
                              aUMaxCyl + 0.1,
                              aVMinAll - aVMarg,
                              aVMaxAll + aVMarg);

    // 3. Compute & inject all M end-cap curves onto Isurf and B_{M-k}.AdjFace (S1 -> S2).
    for (int k = 0; k < aN; ++k)
    {
      const ChFi3d_EndBoundarySeg& aSegK = aChain.Segments.Value(aN - k);
      const TopoDS_Face&           aFk   = aSegK.AdjFace;

      const int aIdxS = (aCliffSide == 2) ? k : (k + 1);
      const int aIdxE = (aCliffSide == 2) ? (k + 1) : k;

      gp_Pnt2d aPfac1, aPfac2;
      if (!projectPointOnFaceUV(aPts[aIdxS], aFk, aPfac1)
          || !projectPointOnFaceUV(aPts[aIdxE], aFk, aPfac2))
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : V3-1 failed projecting onto B_k");
      }
      if (!aSegK.IsPlanarAdj)
      {
        double                    aEf = 0.0, aEl = 0.0;
        occ::handle<Geom2d_Curve> aEdgePc = BRep_Tool::CurveOnSurface(aSegK.Edge, aFk, aEf, aEl);
        occ::handle<Geom_Surface> aSurfK  = unwrapFaceSurface(aFk);
        if (!aEdgePc.IsNull() && !aSurfK.IsNull())
        {
          const gp_Pnt2d aEdgeMid = aEdgePc->Value(0.5 * (aEf + aEl));
          if (aSurfK->IsUPeriodic())
          {
            const double aPer = aSurfK->UPeriod();
            aPfac1.SetX(aPfac1.X() + std::round((aEdgeMid.X() - aPfac1.X()) / aPer) * aPer);
            aPfac2.SetX(aPfac2.X() + std::round((aEdgeMid.X() - aPfac2.X()) / aPer) * aPer);
          }
          if (aSurfK->IsVPeriodic())
          {
            const double aPer = aSurfK->VPeriod();
            aPfac1.SetY(aPfac1.Y() + std::round((aEdgeMid.Y() - aPfac1.Y()) / aPer) * aPer);
            aPfac2.SetY(aPfac2.Y() + std::round((aEdgeMid.Y() - aPfac2.Y()) / aPer) * aPer);
          }
        }
      }

      NCollection_Array1<double> aPardeb(1, 4), aParfin(1, 4);
      aPardeb(1) = aUVCyl[aIdxS].X();
      aPardeb(2) = aUVCyl[aIdxS].Y();
      aPardeb(3) = aPfac1.X();
      aPardeb(4) = aPfac1.Y();
      aParfin(1) = aUVCyl[aIdxE].X();
      aParfin(2) = aUVCyl[aIdxE].Y();
      aParfin(3) = aPfac2.X();
      aParfin(4) = aPfac2.Y();

      occ::handle<BRepAdaptor_Surface> HBs = new BRepAdaptor_Surface(aFk, false);
      double                           uu1 = 0.0, uu2 = 0.0, vv1 = 0.0, vv2 = 0.0;
      ChFi3d_Boite(aPfac1, aPfac2, uu1, uu2, vv1, vv2);
      double aFU1 = 0.0, aFU2 = 0.0, aFV1 = 0.0, aFV2 = 0.0;
      BRepTools::UVBounds(aFk, aFU1, aFU2, aFV1, aFV2);
      uu1 = std::min(uu1, aFU1);
      uu2 = std::max(uu2, aFU2);
      vv1 = std::min(vv1, aFV1);
      vv2 = std::max(vv2, aFV2);
      ChFi3d_BoundFac(*HBs, uu1, uu2, vv1, vv2);

      occ::handle<Geom_Curve>   aCc;
      occ::handle<Geom2d_Curve> aPs, aPc;
      double                    aTolReached = tolapp3d;
      if (!ChFi3d_ComputeCurves(HGs, HBs, aPardeb, aParfin, aCc, aPs, aPc, tolapp3d, tol2d, aTolReached))
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : V3-1 failed computing end-cap curve");
      }
      if (!aSegK.IsPlanarAdj)
      {
        const gp_Pnt2d aMidRef(0.5 * (aPfac1.X() + aPfac2.X()), 0.5 * (aPfac1.Y() + aPfac2.Y()));
        alignPCurveToFaceChart(aPc, aFk, aMidRef);
      }

      if (!aIsVtx[aIdxS])
      {
        TopOpeBRepDS_Point& aTp = DStr.ChangePoint(aIPs[aIdxS]);
        aTp.Tolerance(std::max(aTp.Tolerance(), aTolReached));
      }
      if (!aIsVtx[aIdxE])
      {
        TopOpeBRepDS_Point& aTp = DStr.ChangePoint(aIPs[aIdxE]);
        aTp.Tolerance(std::max(aTp.Tolerance(), aTolReached));
      }

      const int aIC = DStr.AddCurve(TopOpeBRepDS_Curve(aCc, aTolReached));
      DStr.ChangeCurveInterferences(aIC).Append(
        ChFi3d_FilPointInDS(TopAbs_FORWARD, aIC, aIPs[aIdxS], aCc->FirstParameter(), aIsVtx[aIdxS]));
      DStr.ChangeCurveInterferences(aIC).Append(
        ChFi3d_FilPointInDS(TopAbs_REVERSED, aIC, aIPs[aIdxE], aCc->LastParameter(), aIsVtx[aIdxE]));

      DStr.ChangeSurfaceInterferences(aIsurf).Append(
        ChFi3d_FilCurveInDS(aIC, aIsurf, aPs, aOrSurf));

      const TopAbs_Orientation aOrOnFace =
        (aFk.Orientation() == theFd->Orientation()) ? TopAbs::Reverse(aOrSurf) : aOrSurf;
      const int aIFk = DStr.AddShape(aFk);
      DStr.ChangeShapeInterferences(aIFk).Append(
        ChFi3d_FilCurveInDS(aIC, aIFk, aPc, aOrOnFace));
    }
    theStripe->InDS(theIsFirst);

    // 4. Kill spine extremity, kill/trim E_top on F_front, and kill B_1..B_{M-1} base edges.
    killSpineAtVtx(Arcspine);
    {
      const TopoDS_Edge aETopFwd = TopoDS::Edge(aETop.Oriented(TopAbs_FORWARD));
      if (aCliffEnd.IsFullAtEnd)
      {
        killEdgeInDS(aETopFwd);
      }
      else
      {
        BRepAdaptor_Curve aBcTop(aETopFwd);
        Extrema_ExtPC     aExtTop(aPTop, aBcTop);
        if (!aExtTop.IsDone() || aExtTop.NbExt() == 0)
        {
          throw Standard_Failure("PerformCliffMultiFaceEndCorner : V3-1 failed projecting PTop");
        }
        int    aBestI = 1;
        double aMinSq = aExtTop.SquareDistance(1);
        for (int e = 2; e <= aExtTop.NbExt(); ++e)
        {
          if (aExtTop.SquareDistance(e) < aMinSq)
          {
            aMinSq = aExtTop.SquareDistance(e);
            aBestI = e;
          }
        }
        const double       aParTop = aExtTop.Point(aBestI).Parameter();
        TopAbs_Orientation aOStart = TopAbs_FORWARD;
        for (TopExp_Explorer aExV(aETopFwd, TopAbs_VERTEX); aExV.More(); aExV.Next())
        {
          if (aCliffSeg.StartVtx.IsSame(aExV.Current()))
          {
            aOStart = aExV.Current().Orientation();
            break;
          }
        }
        const int aITopE = DStr.AddShape(aETopFwd);
        DStr.ChangeShapeInterferences(aITopE).Append(
          ChFi3d_FilVertexInDS(TopAbs::Reverse(aOStart),
                               aITopE,
                               DStr.AddShape(aCliffSeg.StartVtx),
                               BRep_Tool::Parameter(aCliffSeg.StartVtx, aETopFwd)));
        DStr.ChangeShapeInterferences(aITopE).Append(
          ChFi3d_FilPointInDS(aOStart, aITopE, aIPs[aN], aParTop, false));
      }
    }
    for (int j = 1; j < aN; ++j)
    {
      killEdgeInDS(TopoDS::Edge(aChain.Segments.Value(j).Edge.Oriented(TopAbs_FORWARD)));
    }

    // 5a. Extend internal vertical creases B_{M-k} cap B_{M-k+1} upward to P[k] (VARIANT2/1).
    for (int k = 1; k < aN; ++k)
    {
      const ChFi3d_EndBoundarySeg& aSegLow  = aChain.Segments.Value(aN - k);
      const ChFi3d_EndBoundarySeg& aSegHigh = aChain.Segments.Value(aN - k + 1);
      if (aSegHigh.SameFaceWithPrev || aSplitEdges[k].IsNull())
      {
        continue;
      }

      const TopoDS_Edge   aESpFwd = TopoDS::Edge(aSplitEdges[k].Oriented(TopAbs_FORWARD));
      const TopoDS_Vertex aVk     = aSegLow.EndVtx;
      const TopoDS_Vertex aVBot   = aSplitBackV[k];

      TopoDS_Face aFLowFwd  = aSegLow.AdjFace;
      TopoDS_Face aFHighFwd = aSegHigh.AdjFace;
      aFLowFwd.Orientation(TopAbs_FORWARD);
      aFHighFwd.Orientation(TopAbs_FORWARD);

      const TopAbs_Orientation aOriInLow  = findOriInFaceFwd(aESpFwd, aFLowFwd);
      const TopAbs_Orientation aOriInHigh = findOriInFaceFwd(aESpFwd, aFHighFwd);
      BRepAdaptor_Curve        aBcSp(aESpFwd);
      const gp_Vec             aDeSp =
        aBcSp.DN(0.5 * (aBcSp.FirstParameter() + aBcSp.LastParameter()), 1);

      bool aUseVariant2 = false;
      if (aBcSp.GetType() == GeomAbs_Line && aDeSp.SquareMagnitude() > Precision::SquareConfusion()
          && std::abs(gp_Dir(aDeSp).Dot(aSplitDirs[k])) > 1.0 - 1.e-5)
      {
        int  aNbAdj = 0;
        bool aHasLow = false, aHasHigh = false;
        for (NCollection_List<TopoDS_Shape>::Iterator aItF(myEFMap(aESpFwd)); aItF.More();
             aItF.Next())
        {
          ++aNbAdj;
          if (aItF.Value().IsSame(aFLowFwd))
            aHasLow = true;
          if (aItF.Value().IsSame(aFHighFwd))
            aHasHigh = true;
        }
        bool aNoExtraEdges = true;
        for (NCollection_List<TopoDS_Shape>::Iterator aItE(myVEMap(aVk)); aItE.More(); aItE.Next())
        {
          const TopoDS_Shape& aEs = aItE.Value();
          if (!aEs.IsSame(aESpFwd) && !aEs.IsSame(aSegLow.Edge) && !aEs.IsSame(aSegHigh.Edge))
          {
            aNoExtraEdges = false;
            break;
          }
        }
        aUseVariant2 = (aNbAdj == 2 && aHasLow && aHasHigh && aNoExtraEdges);
      }

      const TopoDS_Vertex aVStart = aUseVariant2 ? aVBot : aVk;
      const gp_Pnt        aPStart = BRep_Tool::Pnt(aVStart);
      const double        aLSplit = aPStart.Distance(aPts[k]);
      const gp_Dir        aDirSp(gp_Vec(aPStart, aPts[k]));
      if (aUseVariant2)
      {
        killEdgeInDS(aESpFwd);
      }
      occ::handle<Geom_Curve> aSpTrim =
        new Geom_TrimmedCurve(new Geom_Line(aPStart, aDirSp), 0.0, aLSplit);
      const int aISpC = DStr.AddCurve(TopOpeBRepDS_Curve(aSpTrim, tolapp3d));

      gp_Pnt2d aRefLow, aRefHigh;
      projectPointOnFaceUV(aPts[k], aFLowFwd, aRefLow);
      projectPointOnFaceUV(aPts[k], aFHighFwd, aRefHigh);
      occ::handle<Geom2d_Curve> aSp2dLow  = make2dCurveOnFace(aSpTrim, aFLowFwd, aRefLow);
      occ::handle<Geom2d_Curve> aSp2dHigh = make2dCurveOnFace(aSpTrim, aFHighFwd, aRefHigh);
      if (aSp2dLow.IsNull() || aSp2dHigh.IsNull())
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : V3-1 failed crease 2d curve");
      }

      const bool               aSameDir = (gp_Vec(aDirSp).Dot(aDeSp) > 0.0);
      const TopAbs_Orientation aEtLow   = aSameDir ? aOriInLow : TopAbs::Reverse(aOriInLow);
      const TopAbs_Orientation aEtHigh  = aSameDir ? aOriInHigh : TopAbs::Reverse(aOriInHigh);
      const int                aILowF   = DStr.AddShape(aFLowFwd);
      const int                aIHighF  = DStr.AddShape(aFHighFwd);

      DStr.ChangeShapeInterferences(aILowF).Append(
        ChFi3d_FilCurveInDS(aISpC, aILowF, aSp2dLow, aEtLow));
      DStr.ChangeShapeInterferences(aIHighF).Append(
        ChFi3d_FilCurveInDS(aISpC, aIHighF, aSp2dHigh, aEtHigh));
      DStr.ChangeCurveInterferences(aISpC).Append(
        ChFi3d_FilVertexInDS(TopAbs_FORWARD, aISpC, DStr.AddShape(aVStart), 0.0));
      DStr.ChangeCurveInterferences(aISpC).Append(
        ChFi3d_FilPointInDS(TopAbs_REVERSED, aISpC, aIPs[k], aLSplit, false));
    }

    // 5b. Extend handoff vertical crease F_left cap B_1 at Vtx up to P[M] when !B_1.IsSame(F_left).
    const ChFi3d_EndBoundarySeg& aSegB1 = aChain.Segments.Value(1);
    if (!aSegB1.AdjFace.IsSame(aFLeft))
    {
      TopoDS_Edge aEVert0;
      for (NCollection_List<TopoDS_Shape>::Iterator aItE(myVEMap(Vtx)); aItE.More(); aItE.Next())
      {
        const TopoDS_Edge& aEc = TopoDS::Edge(aItE.Value());
        if (aEc.IsSame(Arcspine) || aEc.IsSame(aETop) || aEc.IsSame(aSegB1.Edge)
            || BRep_Tool::Degenerated(aEc))
        {
          continue;
        }
        bool aHasLeft = false, aHasB1 = false;
        if (myEFMap.Contains(aEc))
        {
          for (NCollection_List<TopoDS_Shape>::Iterator aItF(myEFMap(aEc)); aItF.More(); aItF.Next())
          {
            if (aItF.Value().IsSame(aFLeft))
              aHasLeft = true;
            if (aItF.Value().IsSame(aSegB1.AdjFace))
              aHasB1 = true;
          }
        }
        if (aHasLeft && aHasB1)
        {
          aEVert0 = aEc;
          break;
        }
      }
      if (aEVert0.IsNull())
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : V3-1 handoff crease not found");
      }

      const TopoDS_Edge aEV0Fwd = TopoDS::Edge(aEVert0.Oriented(TopAbs_FORWARD));
      TopoDS_Vertex     aVa0, aVb0;
      TopExp::Vertices(aEV0Fwd, aVa0, aVb0);
      const TopoDS_Vertex aVBot0 = Vtx.IsSame(aVa0) ? aVb0 : aVa0;

      TopoDS_Face aFLeftFwd = aFLeft;
      TopoDS_Face aFB1Fwd   = aSegB1.AdjFace;
      aFLeftFwd.Orientation(TopAbs_FORWARD);
      aFB1Fwd.Orientation(TopAbs_FORWARD);

      const TopAbs_Orientation aOriInLeft = findOriInFaceFwd(aEV0Fwd, aFLeftFwd);
      const TopAbs_Orientation aOriInB1   = findOriInFaceFwd(aEV0Fwd, aFB1Fwd);
      BRepAdaptor_Curve        aBcV0(aEV0Fwd);
      const gp_Vec             aDeV0 =
        aBcV0.DN(0.5 * (aBcV0.FirstParameter() + aBcV0.LastParameter()), 1);
      const gp_Dir aDirUp0(gp_Vec(BRep_Tool::Pnt(Vtx), aPTop));

      bool aUseVariant2 = false;
      if (aBcV0.GetType() == GeomAbs_Line && aDeV0.SquareMagnitude() > Precision::SquareConfusion()
          && std::abs(gp_Dir(aDeV0).Dot(aDirUp0)) > 1.0 - 1.e-5)
      {
        int  aNbAdj = 0;
        bool aHasLeft = false, aHasB1 = false;
        for (NCollection_List<TopoDS_Shape>::Iterator aItF(myEFMap(aEV0Fwd)); aItF.More();
             aItF.Next())
        {
          ++aNbAdj;
          if (aItF.Value().IsSame(aFLeftFwd))
            aHasLeft = true;
          if (aItF.Value().IsSame(aFB1Fwd))
            aHasB1 = true;
        }
        bool aNoExtraEdges = true;
        for (NCollection_List<TopoDS_Shape>::Iterator aItE(myVEMap(Vtx)); aItE.More(); aItE.Next())
        {
          const TopoDS_Shape& aEs = aItE.Value();
          if (!aEs.IsSame(aEV0Fwd) && !aEs.IsSame(Arcspine) && !aEs.IsSame(aETop)
              && !aEs.IsSame(aSegB1.Edge))
          {
            aNoExtraEdges = false;
            break;
          }
        }
        aUseVariant2 = (aNbAdj == 2 && aHasLeft && aHasB1 && aNoExtraEdges);
      }

      const TopoDS_Vertex aVStart = aUseVariant2 ? aVBot0 : Vtx;
      const gp_Pnt        aPStart = BRep_Tool::Pnt(aVStart);
      const double        aLSplit = aPStart.Distance(aPTop);
      const gp_Dir        aDirSp(gp_Vec(aPStart, aPTop));
      if (aUseVariant2)
      {
        killEdgeInDS(aEV0Fwd);
      }
      occ::handle<Geom_Curve> aSpTrim =
        new Geom_TrimmedCurve(new Geom_Line(aPStart, aDirSp), 0.0, aLSplit);
      const int aISpC = DStr.AddCurve(TopOpeBRepDS_Curve(aSpTrim, tolapp3d));

      gp_Pnt2d aRefLeft, aRefB1;
      projectPointOnFaceUV(aPTop, aFLeftFwd, aRefLeft);
      projectPointOnFaceUV(aPTop, aFB1Fwd, aRefB1);
      occ::handle<Geom2d_Curve> aSp2dLeft = make2dCurveOnFace(aSpTrim, aFLeftFwd, aRefLeft);
      occ::handle<Geom2d_Curve> aSp2dB1   = make2dCurveOnFace(aSpTrim, aFB1Fwd, aRefB1);
      if (aSp2dLeft.IsNull() || aSp2dB1.IsNull())
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : V3-1 failed handoff 2d curve");
      }

      const bool               aSameDir = (gp_Vec(aDirSp).Dot(aDeV0) > 0.0);
      const TopAbs_Orientation aEtLeft  = aSameDir ? aOriInLeft : TopAbs::Reverse(aOriInLeft);
      const TopAbs_Orientation aEtB1    = aSameDir ? aOriInB1 : TopAbs::Reverse(aOriInB1);
      const int                aILeftF  = DStr.AddShape(aFLeftFwd);
      const int                aIB1F    = DStr.AddShape(aFB1Fwd);

      DStr.ChangeShapeInterferences(aILeftF).Append(
        ChFi3d_FilCurveInDS(aISpC, aILeftF, aSp2dLeft, aEtLeft));
      DStr.ChangeShapeInterferences(aIB1F).Append(
        ChFi3d_FilCurveInDS(aISpC, aIB1F, aSp2dB1, aEtB1));
      DStr.ChangeCurveInterferences(aISpC).Append(
        ChFi3d_FilVertexInDS(TopAbs_FORWARD, aISpC, DStr.AddShape(aVStart), 0.0));
      DStr.ChangeCurveInterferences(aISpC).Append(
        ChFi3d_FilPointInDS(TopAbs_REVERSED, aISpC, aIPs[aN], aLSplit, aIsVtx[aN]));
    }

    return true;
  }

  // 1. Build ordered chain of N+1 boundary points P[0..N] from bottom (OppSide) to top (CliffSide).
  std::vector<gp_Pnt>                  aPts(aN + 1);
  std::vector<gp_Pnt2d>                aUVCyl(aN + 1);
  std::vector<int>                     aIPs(aN + 1, 0);
  std::vector<bool>                    aIsVtx(aN + 1, false);
  std::vector<TopoDS_Edge>             aSplitEdges(aN);          // indices 1..N-1
  std::vector<TopoDS_Vertex>           aSplitBackV(aN);          // indices 1..N-1
  std::vector<gp_Dir>                  aSplitDirs(aN);           // indices 1..N-1
  std::vector<bool>                    aIsConcaveCrease(aN, false); // indices 1..N-1
  std::vector<occ::handle<Geom_Curve>> aSplitCurves(aN);         // V2-5: trimmed curved crease (Vtx->P[k])

  const TopoDS_Face aFSupCliff  = TopoDS::Face(DStr.Shape(theFd->Index(aCliffSide)));
  const gp_Pln      aPlSupCliff = BRepAdaptor_Surface(aFSupCliff, false).Plane();
  gp_Dir            aNSupOut =
    aPlSupCliff.Position().XDirection().Crossed(aPlSupCliff.Position().YDirection());
  if (aFSupCliff.Orientation() == TopAbs_REVERSED)
  {
    aNSupOut.Reverse();
  }

  // 1a. P[0] on OppSide tangent line intersecting F_0 (planar or curved).
  const TopoDS_Face&     aF0 = aChain.Segments.Value(1).AdjFace;
  occ::handle<Geom_Line> aOppLin =
    occ::down_cast<Geom_Line>(DStr.Curve(theFd->Interference(aOppSide).LineIndex()).Curve());
  if (aOppLin.IsNull())
  {
    throw Standard_Failure("PerformCliffMultiFaceEndCorner : non-linear opp interference");
  }
  gp_Pnt aPBaseEnd;
  double aVOppEnd = 0.0;
  {
    BRepAdaptor_Surface aBas0(aF0, false);
    if (aBas0.GetType() == GeomAbs_Plane)
    {
      IntAna_IntConicQuad aIntBase(aOppLin->Lin(),
                                   aBas0.Plane(),
                                   Precision::Angular(),
                                   Precision::Confusion());
      if (!aIntBase.IsDone() || aIntBase.IsParallel() || aIntBase.NbPoints() < 1)
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : opp line missed F_0");
      }
      aPBaseEnd = aIntBase.Point(1);
      aVOppEnd  = aIntBase.ParamOnConic(1);
    }
    else
    {
      occ::handle<Geom_Surface> aSurf0 = unwrapFaceSurface(aF0);
      double                    aU1, aU2, aV1, aV2;
      aSurf0->Bounds(aU1, aU2, aV1, aV2);
      double aFU1, aFU2, aFV1, aFV2;
      BRepTools::UVBounds(aF0, aFU1, aFU2, aFV1, aFV2);
      const double aSpan = std::max(4.0 * aCylSurf->Radius(), 100.0);
      if (Precision::IsInfinite(aU1))
        aU1 = aFU1 - aSpan;
      if (Precision::IsInfinite(aU2))
        aU2 = aFU2 + aSpan;
      if (Precision::IsInfinite(aV1))
        aV1 = aFV1 - aSpan;
      if (Precision::IsInfinite(aV2))
        aV2 = aFV2 + aSpan;
      occ::handle<GeomAdaptor_Curve> aHLine =
        new GeomAdaptor_Curve(aOppLin, aChain.OppUAtEnd - aSpan, aChain.OppUAtEnd + aSpan);
      occ::handle<GeomAdaptor_Surface> aHS0 = new GeomAdaptor_Surface(aSurf0, aU1, aU2, aV1, aV2);
      IntCurveSurface_HInter           aInter0;
      aInter0.Perform(aHLine, aHS0);
      if (!aInter0.IsDone() || aInter0.NbPoints() < 1)
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : opp line missed curved F_0");
      }
      int    aBestI   = 1;
      double aBestDel = std::abs(aInter0.Point(1).W() - aChain.OppUAtEnd);
      for (int i = 2; i <= aInter0.NbPoints(); ++i)
      {
        const double aDel = std::abs(aInter0.Point(i).W() - aChain.OppUAtEnd);
        if (aDel < aBestDel)
        {
          aBestDel = aDel;
          aBestI   = i;
        }
      }
      aPBaseEnd = aInter0.Point(aBestI).Pnt();
      aVOppEnd  = aInter0.Point(aBestI).W();
    }
  }
  theFd->ChangeInterference(aOppSide).SetParameter(aVOppEnd, theIsFirst);

  aPts[0]   = aPBaseEnd;
  aUVCyl[0] = gp_Pnt2d(aUOpp, aVOppEnd);

  // Locate ArcOppBase = edge shared by F_0 and F_opp incident to Vtx (Arcprol in OnSame, Arcpiv in OnDiff).
  TopoDS_Edge aArcOppBase;
  for (NCollection_List<TopoDS_Shape>::Iterator aItE(myVEMap(Vtx)); aItE.More(); aItE.Next())
  {
    const TopoDS_Edge& aEc = TopoDS::Edge(aItE.Value());
    if (aEc.IsSame(Arcspine) || aEc.IsSame(aChain.Segments.Value(1).Edge) || BRep_Tool::Degenerated(aEc))
    {
      continue;
    }
    bool aHasF0 = false, aHasOpp = false;
    if (myEFMap.Contains(aEc))
    {
      for (NCollection_List<TopoDS_Shape>::Iterator aItF(myEFMap(aEc)); aItF.More(); aItF.Next())
      {
        if (aItF.Value().IsSame(aF0))
        {
          aHasF0 = true;
        }
        if (aItF.Value().IsSame(aFOpp))
        {
          aHasOpp = true;
        }
      }
    }
    if (aHasF0 && aHasOpp)
    {
      aArcOppBase = aEc;
      break;
    }
  }
  if (aArcOppBase.IsNull())
  {
    throw Standard_Failure("PerformCliffMultiFaceEndCorner : base-end seam edge not found");
  }

  if (!aOnSame)
  {
    // OnDiff: trim Arcpiv (aArcOppBase) between Vtx and aPBaseEnd.
    const TopoDS_Edge aArcFwd = TopoDS::Edge(aArcOppBase.Oriented(TopAbs_FORWARD));
    TopoDS_Vertex     aVa, aVb;
    TopExp::Vertices(aArcFwd, aVa, aVb);
    const TopoDS_Vertex aVOther = Vtx.IsSame(aVa) ? aVb : aVa;
    const double        aMatchTol = std::max(10.0 * tolapp3d, BRep_Tool::Tolerance(aVOther));
    if (!aVOther.IsNull() && aPBaseEnd.Distance(BRep_Tool::Pnt(aVOther)) <= aMatchTol)
    {
      killEdgeInDS(aArcFwd);
      aIPs[0]   = DStr.AddShape(aVOther);
      aIsVtx[0] = true;
      aPts[0]   = BRep_Tool::Pnt(aVOther);
      CPOpp.Reset();
      CPOpp.SetVertex(aVOther);
      CPOpp.SetPoint(aPts[0]);
      CPOpp.SetTolerance(std::max(tolapp3d, BRep_Tool::Tolerance(aVOther)));
    }
    else
    {
      BRepAdaptor_Curve aBcArc(aArcFwd);
      Extrema_ExtPC     aExtArc(aPBaseEnd, aBcArc);
      if (!aExtArc.IsDone() || aExtArc.NbExt() == 0)
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : failed projecting PBaseEnd on Arcpiv");
      }
      int    aBestI = 1;
      double aMinSq = aExtArc.SquareDistance(1);
      for (int e = 2; e <= aExtArc.NbExt(); ++e)
      {
        if (aExtArc.SquareDistance(e) < aMinSq)
        {
          aMinSq = aExtArc.SquareDistance(e);
          aBestI = e;
        }
      }
      const double aParArc = aExtArc.Point(aBestI).Parameter();
      aIPs[0]              = DStr.AddPoint(TopOpeBRepDS_Point(aPBaseEnd, tolapp3d));
      aIsVtx[0]            = false;
      CPOpp.Reset();
      CPOpp.SetPoint(aPBaseEnd);
      CPOpp.SetTolerance(tolapp3d);

      TopAbs_Orientation aOVtx = TopAbs_FORWARD;
      for (TopExp_Explorer aExV(aArcFwd, TopAbs_VERTEX); aExV.More(); aExV.Next())
      {
        if (Vtx.IsSame(aExV.Current()))
        {
          aOVtx = aExV.Current().Orientation();
          break;
        }
      }
      const int aIArc = DStr.AddShape(aArcFwd);
      DStr.ChangeShapeInterferences(aIArc).Append(
        ChFi3d_FilVertexInDS(TopAbs::Reverse(aOVtx),
                             aIArc,
                             DStr.AddShape(Vtx),
                             BRep_Tool::Parameter(Vtx, aArcFwd)));
      DStr.ChangeShapeInterferences(aIArc).Append(
        ChFi3d_FilPointInDS(aOVtx, aIArc, aIPs[0], aParArc, false));
    }
  }
  else
  {
    aIPs[0]   = DStr.AddPoint(TopOpeBRepDS_Point(aPBaseEnd, tolapp3d));
    aIsVtx[0] = false;
    CPOpp.Reset();
    CPOpp.SetPoint(aPBaseEnd);
    CPOpp.SetTolerance(tolapp3d);
  }
  theStripe->SetIndexPoint(aIPs[0], theIsFirst, aOppSide);

  // 1b. Intermediate crease points P[1 .. N-1] (works identically for coplanar split & non-coplanar kink!).
  for (int k = 1; k < aN; ++k)
  {
    const ChFi3d_EndBoundarySeg& aSegLow  = aChain.Segments.Value(k);
    const ChFi3d_EndBoundarySeg& aSegHigh = aChain.Segments.Value(k + 1);
    const TopoDS_Vertex&         aVk      = aSegLow.EndVtx;
    const gp_Pnt                 aPVk     = BRep_Tool::Pnt(aVk);

    const bool  aExpForward = !aSegLow.IsConvex;
    TopoDS_Edge aESplit;
    TopoDS_Edge aESplitFallback;
    for (NCollection_List<TopoDS_Shape>::Iterator aItE(myVEMap(aVk)); aItE.More(); aItE.Next())
    {
      const TopoDS_Edge& aEc = TopoDS::Edge(aItE.Value());
      if (aEc.IsSame(aSegLow.Edge) || aEc.IsSame(aSegHigh.Edge) || BRep_Tool::Degenerated(aEc))
      {
        continue;
      }
      bool aHasLow = false, aHasHigh = false;
      if (myEFMap.Contains(aEc))
      {
        for (NCollection_List<TopoDS_Shape>::Iterator aItF(myEFMap(aEc)); aItF.More(); aItF.Next())
        {
          if (aItF.Value().IsSame(aSegLow.AdjFace))
          {
            aHasLow = true;
          }
          if (aItF.Value().IsSame(aSegHigh.AdjFace))
          {
            aHasHigh = true;
          }
        }
      }
      if (aHasLow && aHasHigh)
      {
        if (aESplitFallback.IsNull())
        {
          aESplitFallback = aEc;
        }
        TopoDS_Vertex aVaC, aVbC;
        TopExp::Vertices(aEc, aVaC, aVbC);
        const TopoDS_Vertex aVOth   = aVk.IsSame(aVaC) ? aVbC : aVaC;
        const double        aDotFwd = gp_Vec(aPVk, BRep_Tool::Pnt(aVOth)).Dot(gp_Vec(aNSupOut));
        if ((aExpForward && aDotFwd > 1.e-3) || (!aExpForward && aDotFwd < -1.e-3))
        {
          aESplit = aEc;
          break;
        }
      }
    }
    if (aESplit.IsNull())
    {
      aESplit = aESplitFallback;
    }
    if (aESplit.IsNull())
    {
      throw Standard_Failure("PerformCliffMultiFaceEndCorner : internal crease edge not found");
    }

    BRepAdaptor_Curve aBcSp(aESplit);
    TopoDS_Vertex     aVa, aVb;
    TopExp::Vertices(aESplit, aVa, aVb);
    const TopoDS_Vertex aVBack = aVk.IsSame(aVa) ? aVb : aVa;

    bool   aFound         = false;
    bool   aForwardCrease = false;
    gp_Dir aDirExt(1.0, 0.0, 0.0);
    gp_Pnt aBestP;
    double aBestUc = 0.0, aBestVc = 0.0;

    if (aBcSp.GetType() == GeomAbs_Line)
    {
      const gp_Pnt aPBack = BRep_Tool::Pnt(aVBack);
      const gp_Vec aVFromVk(aPVk, aPBack);
      const double aEdgeLen = aVFromVk.Magnitude();
      if (aEdgeLen <= Precision::Confusion())
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : degenerate crease edge");
      }
      aForwardCrease = (aVFromVk.Dot(gp_Vec(aNSupOut)) > 1.e-3);
      aDirExt        = aForwardCrease ? gp_Dir(aVFromVk) : gp_Dir(gp_Vec(aPBack, aPVk));

      IntAna_IntConicQuad aIntSp(gp_Lin(aPVk, aDirExt), IntAna_Quadric(aCylSurf->Cylinder()));
      if (!aIntSp.IsDone() || aIntSp.IsInQuadric() || aIntSp.NbPoints() < 1)
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : crease missed fillet cylinder");
      }

      double aBestT = RealLast();
      for (int r = 1; r <= aIntSp.NbPoints(); ++r)
      {
        const double aT = aIntSp.ParamOnConic(r);
        if (aT <= tolapp3d)
        {
          continue;
        }
        if (aForwardCrease && aT >= aEdgeLen - tolapp3d)
        {
          continue;
        }
        const gp_Pnt aPr = aIntSp.Point(r);
        double       aUc = 0.0, aVc = 0.0;
        ElSLib::CylinderParameters(aCylSurf->Position(), aCylSurf->Radius(), aPr, aUc, aVc);
        while (aUc < aUMinCyl - M_PI)
        {
          aUc += 2.0 * M_PI;
        }
        while (aUc >= aUMinCyl + M_PI)
        {
          aUc -= 2.0 * M_PI;
        }
        if (aUc > aUMinCyl + Precision::Angular() && aUc < aUMaxCyl - Precision::Angular()
            && aT < aBestT)
        {
          aFound  = true;
          aBestT  = aT;
          aBestP  = aPr;
          aBestUc = aUc;
          aBestVc = aVc;
        }
      }
    }
    else
    {
      // V2-5: Curved internal crease edge intersected with fillet cylinder.
      double                  aCf = 0.0, aCl = 0.0;
      TopLoc_Location         aLoc;
      occ::handle<Geom_Curve> aGeomC = BRep_Tool::Curve(aESplit, aLoc, aCf, aCl);
      if (aGeomC.IsNull())
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : null curved crease");
      }
      if (!aLoc.IsIdentity())
      {
        aGeomC = occ::down_cast<Geom_Curve>(aGeomC->Transformed(aLoc.Transformation()));
      }
      const double aParVk =
        (aGeomC->Value(aCf).SquareDistance(aPVk) <= aGeomC->Value(aCl).SquareDistance(aPVk)) ? aCf
                                                                                             : aCl;
      const double aEdgeSign = (std::abs(aParVk - aCf) < std::abs(aParVk - aCl)) ? 1.0 : -1.0;
      gp_Pnt       aPtTmp;
      gp_Vec       aTgAtVk;
      aGeomC->D1(aParVk, aPtTmp, aTgAtVk);
      if (aTgAtVk.SquareMagnitude() <= Precision::SquareConfusion())
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : degenerate curved crease tangent");
      }
      aForwardCrease        = ((aEdgeSign * aTgAtVk).Dot(gp_Vec(aNSupOut)) > 1.e-3);
      const double aWalkSgn = aForwardCrease ? aEdgeSign : -aEdgeSign;
      aDirExt               = gp_Dir(aWalkSgn * aTgAtVk);

      double aRangeF = aCf, aRangeL = aCl;
      if (!aForwardCrease)
      {
        const double aStep =
          aGeomC->IsPeriodic() ? aGeomC->Period() : (4.0 * std::max(aCylSurf->Radius(), aCl - aCf));
        aRangeF = (aWalkSgn > 0.0) ? aParVk : (aParVk - aStep);
        aRangeL = (aWalkSgn > 0.0) ? (aParVk + aStep) : aParVk;
      }
      occ::handle<GeomAdaptor_Curve>   aHC = new GeomAdaptor_Curve(aGeomC, aRangeF, aRangeL);
      occ::handle<GeomAdaptor_Surface> aHS = new GeomAdaptor_Surface(aCylSurf);
      IntCurveSurface_HInter           aInter;
      aInter.Perform(aHC, aHS);
      if (!aInter.IsDone() || aInter.NbPoints() < 1)
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : curved crease missed fillet cylinder");
      }
      double       aBestDel       = RealLast();
      double       aBestW         = aParVk;
      const double aEdgeParamSpan = std::abs(aCl - aCf);
      for (int r = 1; r <= aInter.NbPoints(); ++r)
      {
        const double aW   = aInter.Point(r).W();
        const double aDel = aWalkSgn * (aW - aParVk);
        if (aDel <= Precision::PConfusion())
        {
          continue;
        }
        if (aForwardCrease && aDel >= aEdgeParamSpan - Precision::PConfusion())
        {
          continue;
        }
        const gp_Pnt aPr = aInter.Point(r).Pnt();
        if (aPr.Distance(aPVk) <= tolapp3d)
        {
          continue;
        }
        double aUc = 0.0, aVc = 0.0;
        ElSLib::CylinderParameters(aCylSurf->Position(), aCylSurf->Radius(), aPr, aUc, aVc);
        while (aUc < aUMinCyl - M_PI)
          aUc += 2.0 * M_PI;
        while (aUc >= aUMinCyl + M_PI)
          aUc -= 2.0 * M_PI;
        if (aUc > aUMinCyl + Precision::Angular() && aUc < aUMaxCyl - Precision::Angular()
            && aDel < aBestDel)
        {
          aFound   = true;
          aBestDel = aDel;
          aBestW   = aW;
          aBestP   = aPr;
          aBestUc  = aUc;
          aBestVc  = aVc;
        }
      }
      if (aFound && !aForwardCrease)
      {
        if (aWalkSgn > 0.0)
        {
          aSplitCurves[k] = new Geom_TrimmedCurve(aGeomC, aParVk, aBestW);
        }
        else
        {
          occ::handle<Geom_Curve> aRev = aGeomC->Reversed();
          aSplitCurves[k] = new Geom_TrimmedCurve(aRev,
                                                  aGeomC->ReversedParameter(aParVk),
                                                  aGeomC->ReversedParameter(aBestW));
        }
      }
    }
    if (!aFound)
    {
      throw Standard_Failure("PerformCliffMultiFaceEndCorner : no valid forward crease intersection");
    }

    aSplitEdges[k]      = aESplit;
    aSplitBackV[k]      = aVBack;
    aSplitDirs[k]       = aDirExt;
    aIsConcaveCrease[k] = aForwardCrease;
    aPts[k]             = aBestP;
    aUVCyl[k]           = gp_Pnt2d(aBestUc, aBestVc);
    aIPs[k]             = DStr.AddPoint(TopOpeBRepDS_Point(aBestP, tolapp3d));
    aIsVtx[k]           = false;
  }

  // 1c. P[N] on CliffSide at aChain.UAtContact.
  occ::handle<Geom_Line> aCliffLin =
    occ::down_cast<Geom_Line>(DStr.Curve(theFd->Interference(aCliffSide).LineIndex()).Curve());
  if (aCliffLin.IsNull())
  {
    throw Standard_Failure("PerformCliffMultiFaceEndCorner : non-linear cliff interference");
  }
  const gp_Pnt aPTop =
    aChain.IsFullAtEnd ? BRep_Tool::Pnt(aChain.TopVtx) : aCliffLin->Value(aChain.UAtContact);
  theFd->ChangeInterference(aCliffSide).SetParameter(aChain.UAtContact, theIsFirst);

  aPts[aN]   = aPTop;
  aUVCyl[aN] = gp_Pnt2d(aUCliff, aChain.UAtContact);
  if (aChain.IsFullAtEnd)
  {
    aIPs[aN]   = DStr.AddShape(aChain.TopVtx);
    aIsVtx[aN] = true;
    CPCliff.Reset();
    CPCliff.SetVertex(aChain.TopVtx);
    CPCliff.SetPoint(aPTop);
    CPCliff.SetTolerance(std::max(tolapp3d, BRep_Tool::Tolerance(aChain.TopVtx)));
  }
  else
  {
    aIPs[aN]   = DStr.AddPoint(TopOpeBRepDS_Point(aPTop, tolapp3d));
    aIsVtx[aN] = false;
    CPCliff.Reset();
    CPCliff.SetPoint(aPTop);
    CPCliff.SetTolerance(tolapp3d);
  }
  theStripe->SetIndexPoint(aIPs[aN], theIsFirst, aCliffSide);

  // Verify strict u_cyl monotonicity across P[0..N] to prevent bow-tie / self-intersecting wires.
  // V2-3 horizontal step segments lie on a constant-u generator (du == 0, non-zero dv).
  const double aSignCyl = (aCliffSide == 2) ? 1.0 : -1.0;
  for (int k = 0; k < aN; ++k)
  {
    const ChFi3d_EndBoundarySeg& aSegK = aChain.Segments.Value(k + 1);
    if (aSegK.IsHorizontalStep)
    {
      if (std::abs(aUVCyl[k + 1].X() - aUVCyl[k].X()) > 1.e-3
          || std::abs(aUVCyl[k + 1].Y() - aUVCyl[k].Y()) <= tolapp3d)
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : invalid horizontal step generator");
      }
    }
    else if (aSignCyl * (aUVCyl[k + 1].X() - aUVCyl[k].X()) <= 1.e-4)
    {
      throw Standard_Failure("PerformCliffMultiFaceEndCorner : non-monotone u_cyl crease order");
    }
  }

  // 2. Build bounded cylinder adaptor covering all end-cap points (supports outward flare & drafted ends).
  double aVMinAll = std::min(aFi1.FirstParameter(), aFi2.FirstParameter());
  double aVMaxAll = std::max(aFi1.LastParameter(), aFi2.LastParameter());
  for (int k = 0; k <= aN; ++k)
  {
    aVMinAll = std::min(aVMinAll, aUVCyl[k].Y());
    aVMaxAll = std::max(aVMaxAll, aUVCyl[k].Y());
  }
  const double aVMarg = std::max(0.5 * (aVMaxAll - aVMinAll), 4.0 * aCylSurf->Radius());
  occ::handle<GeomAdaptor_Surface> HGs =
    new GeomAdaptor_Surface(aCylSurf,
                            aUMinCyl - 0.1,
                            aUMaxCyl + 0.1,
                            aVMinAll - aVMarg,
                            aVMaxAll + aVMarg);

  // 3. Compute & inject all N end-cap curves directly onto Isurf and F_k (strictly oriented S1 -> S2).
  for (int k = 0; k < aN; ++k)
  {
    const ChFi3d_EndBoundarySeg& aSegK = aChain.Segments.Value(k + 1);
    const TopoDS_Face&           aFk   = aSegK.AdjFace; // preserves original solid orientation

    const int aIdxS = (aCliffSide == 2) ? k : (k + 1);
    const int aIdxE = (aCliffSide == 2) ? (k + 1) : k;

    gp_Pnt2d aPfac1, aPfac2;
    if (!projectPointOnFaceUV(aPts[aIdxS], aFk, aPfac1)
        || !projectPointOnFaceUV(aPts[aIdxE], aFk, aPfac2))
    {
      throw Standard_Failure("PerformCliffMultiFaceEndCorner : failed projecting endpoints onto F_k");
    }
    if (!aSegK.IsPlanarAdj)
    {
      // Align both endpoints to aSegK.Edge's actual UV chart on aFk so cylinders spanning > pi never flip period.
      double                    aEf = 0.0, aEl = 0.0;
      occ::handle<Geom2d_Curve> aEdgePc = BRep_Tool::CurveOnSurface(aSegK.Edge, aFk, aEf, aEl);
      occ::handle<Geom_Surface> aSurfK  = unwrapFaceSurface(aFk);
      if (!aEdgePc.IsNull() && !aSurfK.IsNull())
      {
        const gp_Pnt2d aEdgeMid = aEdgePc->Value(0.5 * (aEf + aEl));
        if (aSurfK->IsUPeriodic())
        {
          const double aPer = aSurfK->UPeriod();
          aPfac1.SetX(aPfac1.X() + std::round((aEdgeMid.X() - aPfac1.X()) / aPer) * aPer);
          aPfac2.SetX(aPfac2.X() + std::round((aEdgeMid.X() - aPfac2.X()) / aPer) * aPer);
        }
        if (aSurfK->IsVPeriodic())
        {
          const double aPer = aSurfK->VPeriod();
          aPfac1.SetY(aPfac1.Y() + std::round((aEdgeMid.Y() - aPfac1.Y()) / aPer) * aPer);
          aPfac2.SetY(aPfac2.Y() + std::round((aEdgeMid.Y() - aPfac2.Y()) / aPer) * aPer);
        }
      }
    }

    occ::handle<Geom_Curve>   aCc;
    occ::handle<Geom2d_Curve> aPs, aPc;
    double                    aTolReached = tolapp3d;

    if (aSegK.IsHorizontalStep)
    {
      // V2-3: Exact analytic constant-u cylinder generator on spine-parallel step plane F_k.
      const gp_Vec aV3d(aPts[aIdxS], aPts[aIdxE]);
      const double aLen3d = aV3d.Magnitude();
      if (aLen3d <= Precision::Confusion())
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : degenerate horizontal step segment");
      }
      aCc = new Geom_TrimmedCurve(new Geom_Line(aPts[aIdxS], gp_Dir(aV3d)), 0.0, aLen3d);

      const gp_Pnt2d aUVs(aUVCyl[aIdxS].X(), aUVCyl[aIdxS].Y());
      const gp_Pnt2d aUVe(aUVCyl[aIdxS].X(), aUVCyl[aIdxE].Y());
      const gp_Vec2d aV2s(aUVs, aUVe);
      if (aV2s.Magnitude() <= Precision::PConfusion())
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : degenerate horizontal step 2d cyl");
      }
      aPs = new Geom2d_TrimmedCurve(new Geom2d_Line(aUVs, gp_Dir2d(aV2s)), 0.0, aV2s.Magnitude());

      const gp_Vec2d aV2c(aPfac1, aPfac2);
      if (aV2c.Magnitude() <= Precision::PConfusion())
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : degenerate horizontal step 2d plane");
      }
      aPc = new Geom2d_TrimmedCurve(new Geom2d_Line(aPfac1, gp_Dir2d(aV2c)), 0.0, aV2c.Magnitude());
    }
    else
    {
      NCollection_Array1<double> aPardeb(1, 4), aParfin(1, 4);
      aPardeb(1) = aUVCyl[aIdxS].X();
      aPardeb(2) = aUVCyl[aIdxS].Y();
      aPardeb(3) = aPfac1.X();
      aPardeb(4) = aPfac1.Y();
      aParfin(1) = aUVCyl[aIdxE].X();
      aParfin(2) = aUVCyl[aIdxE].Y();
      aParfin(3) = aPfac2.X();
      aParfin(4) = aPfac2.Y();

      occ::handle<BRepAdaptor_Surface> HBs = new BRepAdaptor_Surface(aFk, false);
      double                           uu1 = 0.0, uu2 = 0.0, vv1 = 0.0, vv2 = 0.0;
      ChFi3d_Boite(aPfac1, aPfac2, uu1, uu2, vv1, vv2);
      if (!aSegK.IsPlanarAdj)
      {
        // V2-5: Expand UV box with face's U/V chart bounds so bulging arcs/splines are never clipped.
        double aFU1 = 0.0, aFU2 = 0.0, aFV1 = 0.0, aFV2 = 0.0;
        BRepTools::UVBounds(aFk, aFU1, aFU2, aFV1, aFV2);
        uu1 = std::min(uu1, aFU1);
        uu2 = std::max(uu2, aFU2);
        vv1 = std::min(vv1, aFV1);
        vv2 = std::max(vv2, aFV2);
      }
      ChFi3d_BoundFac(*HBs, uu1, uu2, vv1, vv2);

      if (!ChFi3d_ComputeCurves(HGs, HBs, aPardeb, aParfin, aCc, aPs, aPc, tolapp3d, tol2d, aTolReached))
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : failed computing end-cap curve");
      }
      if (!aSegK.IsPlanarAdj)
      {
        const gp_Pnt2d aMidRef(0.5 * (aPfac1.X() + aPfac2.X()), 0.5 * (aPfac1.Y() + aPfac2.Y()));
        alignPCurveToFaceChart(aPc, aFk, aMidRef);
      }
    }

    if (!aIsVtx[aIdxS])
    {
      TopOpeBRepDS_Point& aTp = DStr.ChangePoint(aIPs[aIdxS]);
      aTp.Tolerance(std::max(aTp.Tolerance(), aTolReached));
    }
    if (!aIsVtx[aIdxE])
    {
      TopOpeBRepDS_Point& aTp = DStr.ChangePoint(aIPs[aIdxE]);
      aTp.Tolerance(std::max(aTp.Tolerance(), aTolReached));
    }

    const int aIC = DStr.AddCurve(TopOpeBRepDS_Curve(aCc, aTolReached));
    DStr.ChangeCurveInterferences(aIC).Append(
      ChFi3d_FilPointInDS(TopAbs_FORWARD, aIC, aIPs[aIdxS], aCc->FirstParameter(), aIsVtx[aIdxS]));
    DStr.ChangeCurveInterferences(aIC).Append(
      ChFi3d_FilPointInDS(TopAbs_REVERSED, aIC, aIPs[aIdxE], aCc->LastParameter(), aIsVtx[aIdxE]));

    DStr.ChangeSurfaceInterferences(aIsurf).Append(
      ChFi3d_FilCurveInDS(aIC, aIsurf, aPs, aOrSurf));

    const TopAbs_Orientation aOrOnFace =
      (aFk.Orientation() == theFd->Orientation()) ? TopAbs::Reverse(aOrSurf) : aOrSurf;
    const int aIFk = DStr.AddShape(aFk);
    DStr.ChangeShapeInterferences(aIFk).Append(
      ChFi3d_FilCurveInDS(aIC, aIFk, aPc, aOrOnFace));
  }
  theStripe->InDS(theIsFirst);

  // 4. Kill spine extremity and kill/cut cliff-support-face end boundary edges.
  killSpineAtVtx(Arcspine);
  for (int k = 1; k < aN; ++k)
  {
    killEdgeInDS(TopoDS::Edge(aChain.Segments.Value(k).Edge.Oriented(TopAbs_FORWARD)));
  }
  {
    const ChFi3d_EndBoundarySeg& aTopSeg = aChain.Segments.Value(aN);
    const TopoDS_Edge            aTopEFwd = TopoDS::Edge(aTopSeg.Edge.Oriented(TopAbs_FORWARD));
    if (aChain.IsFullAtEnd)
    {
      killEdgeInDS(aTopEFwd);
    }
    else
    {
      // Partial consumption: cut [StartVtx .. P[N]], keeping surviving [P[N] .. EndVtx].
      BRepAdaptor_Curve aBcTop(aTopEFwd);
      Extrema_ExtPC     aExtTop(aPTop, aBcTop);
      if (!aExtTop.IsDone() || aExtTop.NbExt() == 0)
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : failed projecting PTop on top end edge");
      }
      int    aBestI = 1;
      double aMinSq = aExtTop.SquareDistance(1);
      for (int e = 2; e <= aExtTop.NbExt(); ++e)
      {
        if (aExtTop.SquareDistance(e) < aMinSq)
        {
          aMinSq = aExtTop.SquareDistance(e);
          aBestI = e;
        }
      }
      const double       aParTop = aExtTop.Point(aBestI).Parameter();
      TopAbs_Orientation aOStart = TopAbs_FORWARD;
      for (TopExp_Explorer aExV(aTopEFwd, TopAbs_VERTEX); aExV.More(); aExV.Next())
      {
        if (aTopSeg.StartVtx.IsSame(aExV.Current()))
        {
          aOStart = aExV.Current().Orientation();
          break;
        }
      }
      const int aITopE = DStr.AddShape(aTopEFwd);
      DStr.ChangeShapeInterferences(aITopE).Append(
        ChFi3d_FilVertexInDS(TopAbs::Reverse(aOStart),
                             aITopE,
                             DStr.AddShape(aTopSeg.StartVtx),
                             BRep_Tool::Parameter(aTopSeg.StartVtx, aTopEFwd)));
      DStr.ChangeShapeInterferences(aITopE).Append(
        ChFi3d_FilPointInDS(aOStart, aITopE, aIPs[aN], aParTop, false));
    }
  }

  // 5. Extend each internal crease edge E_split[k] (k = 1..N-1) — VARIANT2 with VARIANT1 fallback.
  for (int k = 1; k < aN; ++k)
  {
    const ChFi3d_EndBoundarySeg& aSegLow  = aChain.Segments.Value(k);
    const ChFi3d_EndBoundarySeg& aSegHigh = aChain.Segments.Value(k + 1);
    if (aSegHigh.SameFaceWithPrev || aSplitEdges[k].IsNull())
    {
      continue;
    }

    const TopoDS_Edge   aESpFwd = TopoDS::Edge(aSplitEdges[k].Oriented(TopAbs_FORWARD));
    const TopoDS_Vertex aVk     = aSegLow.EndVtx;
    const TopoDS_Vertex aVBack  = aSplitBackV[k];

    // V2-1 concave forward crease: trim [aVk .. P[k]], keeping exposed [P[k] .. aVBack].
    if (aIsConcaveCrease[k])
    {
      BRepAdaptor_Curve aBcSpTrim(aESpFwd);
      Extrema_ExtPC     aExtSp(aPts[k], aBcSpTrim);
      if (!aExtSp.IsDone() || aExtSp.NbExt() == 0)
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : failed projecting Pk on concave crease");
      }
      int    aBestI = 1;
      double aMinSq = aExtSp.SquareDistance(1);
      for (int e = 2; e <= aExtSp.NbExt(); ++e)
      {
        if (aExtSp.SquareDistance(e) < aMinSq)
        {
          aMinSq = aExtSp.SquareDistance(e);
          aBestI = e;
        }
      }
      const double       aParPk = aExtSp.Point(aBestI).Parameter();
      TopAbs_Orientation aOVk   = TopAbs_FORWARD;
      for (TopExp_Explorer aExV(aESpFwd, TopAbs_VERTEX); aExV.More(); aExV.Next())
      {
        if (aVk.IsSame(aExV.Current()))
        {
          aOVk = aExV.Current().Orientation();
          break;
        }
      }
      const int aIESp = DStr.AddShape(aESpFwd);
      DStr.ChangeShapeInterferences(aIESp).Append(
        ChFi3d_FilVertexInDS(TopAbs::Reverse(aOVk),
                             aIESp,
                             DStr.AddShape(aVk),
                             BRep_Tool::Parameter(aVk, aESpFwd)));
      DStr.ChangeShapeInterferences(aIESp).Append(
        ChFi3d_FilPointInDS(aOVk, aIESp, aIPs[k], aParPk, false));
      continue;
    }

    TopoDS_Face aFLowFwd  = aSegLow.AdjFace;
    TopoDS_Face aFHighFwd = aSegHigh.AdjFace;
    aFLowFwd.Orientation(TopAbs_FORWARD);
    aFHighFwd.Orientation(TopAbs_FORWARD);

    const TopAbs_Orientation aOriInLow  = findOriInFaceFwd(aESpFwd, aFLowFwd);
    const TopAbs_Orientation aOriInHigh = findOriInFaceFwd(aESpFwd, aFHighFwd);
    BRepAdaptor_Curve        aBcSp(aESpFwd);
    const double             aParSpMid = 0.5 * (aBcSp.FirstParameter() + aBcSp.LastParameter());
    const gp_Vec             aDeSp     = aBcSp.DN(aParSpMid, 1);

    // Check 4 VARIANT2 eligibility conditions (straight creases only; curved creases use VARIANT1).
    bool aUseVariant2 = false;
    if (aBcSp.GetType() == GeomAbs_Line && aDeSp.SquareMagnitude() > Precision::SquareConfusion()
        && std::abs(gp_Dir(aDeSp).Dot(aSplitDirs[k])) > 1.0 - 1.e-5)
    {
      int  aNbAdj = 0;
      bool aHasLow = false, aHasHigh = false;
      for (NCollection_List<TopoDS_Shape>::Iterator aItF(myEFMap(aESpFwd)); aItF.More(); aItF.Next())
      {
        ++aNbAdj;
        if (aItF.Value().IsSame(aFLowFwd))
        {
          aHasLow = true;
        }
        if (aItF.Value().IsSame(aFHighFwd))
        {
          aHasHigh = true;
        }
      }
      bool aNoExtraEdges = true;
      for (NCollection_List<TopoDS_Shape>::Iterator aItE(myVEMap(aVk)); aItE.More(); aItE.Next())
      {
        const TopoDS_Shape& aEs = aItE.Value();
        if (!aEs.IsSame(aESpFwd) && !aEs.IsSame(aSegLow.Edge) && !aEs.IsSame(aSegHigh.Edge))
        {
          aNoExtraEdges = false;
          break;
        }
      }
      aUseVariant2 = (aNbAdj == 2 && aHasLow && aHasHigh && aNoExtraEdges);
    }

    const TopoDS_Vertex     aVStart = aUseVariant2 ? aVBack : aVk;
    const gp_Pnt            aPStart = BRep_Tool::Pnt(aVStart);
    occ::handle<Geom_Curve> aSpTrim;
    double                  aSpF = 0.0, aSpL = 0.0;
    gp_Vec                  aSpTgStart;
    if (!aSplitCurves[k].IsNull())
    {
      // V2-5: Curved crease extension (VARIANT1 from aVk -> aPts[k])
      aSpTrim = aSplitCurves[k];
      aSpF    = aSpTrim->FirstParameter();
      aSpL    = aSpTrim->LastParameter();
      gp_Pnt aTmpP;
      aSpTrim->D1(aSpF, aTmpP, aSpTgStart);
    }
    else
    {
      const double aLSplit = aPStart.Distance(aPts[k]);
      const gp_Dir aDirSp(gp_Vec(aPStart, aPts[k]));
      if (aUseVariant2)
      {
        killEdgeInDS(aESpFwd);
      }
      aSpTrim    = new Geom_TrimmedCurve(new Geom_Line(aPStart, aDirSp), 0.0, aLSplit);
      aSpF       = 0.0;
      aSpL       = aLSplit;
      aSpTgStart = gp_Vec(aDirSp);
    }
    const int aISpC = DStr.AddCurve(TopOpeBRepDS_Curve(aSpTrim, tolapp3d));

    gp_Pnt2d aRefLow, aRefHigh;
    projectPointOnFaceUV(aPts[k], aFLowFwd, aRefLow);
    projectPointOnFaceUV(aPts[k], aFHighFwd, aRefHigh);
    occ::handle<Geom2d_Curve> aSp2dLow  = make2dCurveOnFace(aSpTrim, aFLowFwd, aRefLow);
    occ::handle<Geom2d_Curve> aSp2dHigh = make2dCurveOnFace(aSpTrim, aFHighFwd, aRefHigh);
    if (aSp2dLow.IsNull() || aSp2dHigh.IsNull())
    {
      throw Standard_Failure("PerformCliffMultiFaceEndCorner : failed projecting crease 2d curve");
    }

    // Compare tangent direction of aSpTrim at aVk with aESpFwd at aVk
    const double aParVkOnSp =
      (aBcSp.Value(aBcSp.FirstParameter()).SquareDistance(BRep_Tool::Pnt(aVk))
       <= aBcSp.Value(aBcSp.LastParameter()).SquareDistance(BRep_Tool::Pnt(aVk)))
        ? aBcSp.FirstParameter()
        : aBcSp.LastParameter();
    const gp_Vec             aDeAtVk   = aBcSp.DN(aParVkOnSp, 1);
    const bool               aSameDir  = (aSpTgStart.Dot(aDeAtVk) > 0.0);
    const TopAbs_Orientation aEtLow    = aSameDir ? aOriInLow : TopAbs::Reverse(aOriInLow);
    const TopAbs_Orientation aEtHigh   = aSameDir ? aOriInHigh : TopAbs::Reverse(aOriInHigh);
    const int                aILowF    = DStr.AddShape(aFLowFwd);
    const int                aIHighF   = DStr.AddShape(aFHighFwd);

    DStr.ChangeShapeInterferences(aILowF).Append(
      ChFi3d_FilCurveInDS(aISpC, aILowF, aSp2dLow, aEtLow));
    DStr.ChangeShapeInterferences(aIHighF).Append(
      ChFi3d_FilCurveInDS(aISpC, aIHighF, aSp2dHigh, aEtHigh));
    DStr.ChangeCurveInterferences(aISpC).Append(
      ChFi3d_FilVertexInDS(TopAbs_FORWARD, aISpC, DStr.AddShape(aVStart), aSpF));
    DStr.ChangeCurveInterferences(aISpC).Append(
      ChFi3d_FilPointInDS(TopAbs_REVERSED, aISpC, aIPs[k], aSpL, false));
  }

  // 6. Emit base seam zob3d (F_0 intersect F_opp) for OnSame (with outer-edge overlap split).
  if (aOnSame)
  {
    TopoDS_Face aF0Fwd = aF0;
    aF0Fwd.Orientation(TopAbs_FORWARD);

    const TopAbs_Orientation aOArcF0  = findOriInFaceFwd(aArcOppBase, aF0Fwd);
    const TopAbs_Orientation aOArcOpp = findOriInFaceFwd(aArcOppBase, aFOppFwd);
    TopAbs_Orientation       aOVtx    = TopAbs_FORWARD;
    for (TopExp_Explorer aExV(aArcOppBase.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); aExV.More();
         aExV.Next())
    {
      if (Vtx.IsSame(aExV.Current()))
      {
        aOVtx = aExV.Current().Orientation();
        break;
      }
    }

    const gp_Pnt            aPVtx = BRep_Tool::Pnt(Vtx);
    BRepAdaptor_Curve       aBcArcBase(aArcOppBase);
    occ::handle<Geom_Curve> aCurvFull;
    double                  aZobF = 0.0, aZobL = 0.0;
    if (aBcArcBase.GetType() == GeomAbs_Line)
    {
      const double aLZob   = aPVtx.Distance(aPts[0]);
      const gp_Dir aDirZob = gp_Dir(gp_Vec(aPVtx, aPts[0]));
      aCurvFull            = new Geom_TrimmedCurve(new Geom_Line(aPVtx, aDirZob), 0.0, aLZob);
      aZobF                = 0.0;
      aZobL                = aLZob;
    }
    else
    {
      // V2-5: Curved base seam (e.g. vertical cylinder X-Y circular arc on F_base).
      double                  aAf = 0.0, aAl = 0.0;
      TopLoc_Location         aLocA;
      occ::handle<Geom_Curve> aBaseC = BRep_Tool::Curve(aArcOppBase, aLocA, aAf, aAl);
      if (aBaseC.IsNull())
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : null curved base seam");
      }
      if (!aLocA.IsIdentity())
      {
        aBaseC = occ::down_cast<Geom_Curve>(aBaseC->Transformed(aLocA.Transformation()));
      }
      const double aParVtx =
        (aBaseC->Value(aAf).SquareDistance(aPVtx) <= aBaseC->Value(aAl).SquareDistance(aPVtx)) ? aAf
                                                                                               : aAl;
      // Forward outgoing extension leaves aArcOppBase past Vtx
      const double aWalkSgn = (std::abs(aParVtx - aAl) < std::abs(aParVtx - aAf)) ? 1.0 : -1.0;
      double       aParP0   = aParVtx;
      if (aBcArcBase.GetType() == GeomAbs_Circle)
      {
        aParP0 = ElCLib::Parameter(aBcArcBase.Circle(), aPts[0]);
      }
      else if (aBcArcBase.GetType() == GeomAbs_Ellipse)
      {
        aParP0 = ElCLib::Parameter(aBcArcBase.Ellipse(), aPts[0]);
      }
      else
      {
        throw Standard_Failure("PerformCliffMultiFaceEndCorner : unsupported curved base seam type");
      }
      const double aPer = aBaseC->Period();
      if (aWalkSgn > 0.0)
      {
        while (aParP0 <= aParVtx + Precision::PConfusion())
        {
          aParP0 += aPer;
        }
        while (aParP0 > aParVtx + aPer)
        {
          aParP0 -= aPer;
        }
        aCurvFull = new Geom_TrimmedCurve(aBaseC, aParVtx, aParP0);
      }
      else
      {
        while (aParP0 >= aParVtx - Precision::PConfusion())
        {
          aParP0 -= aPer;
        }
        while (aParP0 < aParVtx - aPer)
        {
          aParP0 += aPer;
        }
        occ::handle<Geom_Curve> aRevC = aBaseC->Reversed();
        aCurvFull                     = new Geom_TrimmedCurve(aRevC,
                                          aBaseC->ReversedParameter(aParVtx),
                                          aBaseC->ReversedParameter(aParP0));
      }
      aZobF = aCurvFull->FirstParameter();
      aZobL = aCurvFull->LastParameter();
    }

    gp_Pnt2d aRefF0, aRefOpp;
    projectPointOnFaceUV(aPts[0], aF0Fwd, aRefF0);
    projectPointOnFaceUV(aPts[0], aFOppFwd, aRefOpp);
    occ::handle<Geom2d_Curve> aZob2dF0  = make2dCurveOnFace(aCurvFull, aF0Fwd, aRefF0);
    occ::handle<Geom2d_Curve> aZob2dOpp = make2dCurveOnFace(aCurvFull, aFOppFwd, aRefOpp);
    if (aZob2dF0.IsNull() || aZob2dOpp.IsNull())
    {
      throw Standard_Failure("PerformCliffMultiFaceEndCorner : failed projecting base seam 2d curve");
    }

    const TopAbs_Orientation aEtF0  = TopAbs::Reverse(TopAbs::Compose(aOVtx, aOArcF0));
    const TopAbs_Orientation aEtOpp = TopAbs::Reverse(TopAbs::Compose(aOVtx, aOArcOpp));
    const int                aIF0   = DStr.AddShape(aF0Fwd);
    const int                aIOpp  = DStr.AddShape(aFOppFwd);
    const int                aIVtx  = DStr.AddShape(Vtx);

    const int aIzob = DStr.AddCurve(TopOpeBRepDS_Curve(aCurvFull, tolapp3d));
    DStr.ChangeShapeInterferences(aIF0).Append(ChFi3d_FilCurveInDS(aIzob, aIF0, aZob2dF0, aEtF0));
    DStr.ChangeShapeInterferences(aIOpp).Append(ChFi3d_FilCurveInDS(aIzob, aIOpp, aZob2dOpp, aEtOpp));
    DStr.ChangeCurveInterferences(aIzob).Append(
      ChFi3d_FilVertexInDS(TopAbs_FORWARD, aIzob, aIVtx, aZobF));
    DStr.ChangeCurveInterferences(aIzob).Append(
      ChFi3d_FilPointInDS(TopAbs_REVERSED, aIzob, aIPs[0], aZobL, aIsVtx[0]));
  }

  return true;
}
// purpose  : Calculate a corner with three edges and a fillet.
//           3 separate case: (22/07/94 only 1st is implemented)
//
//           - same concavity on three edges, intersection with the
//             face at end,
//           - concavity of 2 outgoing edges is opposite to the one of the fillet,
//             if the face at end is ready for that, the same in  case 1 on extended face,
//             otherwise a small cap is done with GeomFill,
//           - only one outgoing edge has concavity opposed to the edge of the
//             fillet and the third edge, the top of the corner is reread
//             in the empty of the fillet and closed, either by extending the face
//             at end if it is plane and orthogonal to the
//             guiding edge, or by a cap of type GeomFill.
//
//           <thePrepareOnSame> means that only needed thing is redefinition
//           of intersection pameter of OnSame-Stripe with <Arcprol>
//           (eap, Arp 9 2002, occ266)
//=======================================================================

void ChFi3d_Builder::PerformOneCorner(const int Index, const bool thePrepareOnSame)
{
  TopOpeBRepDS_DataStructure& DStr = myDS->ChangeDS();

#ifdef OCCT_DEBUG
  OSD_Chronometer ch; // init perf for PerformSetOfKPart
#endif
  // the top,
  const TopoDS_Vertex& Vtx = myVDataMap.FindKey(Index);
  // The fillet is returned,
  NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator StrIt;
  StrIt.Initialize(myVDataMap(Index));
  if (!ChFi3d_SelectStripe(StrIt, Vtx, thePrepareOnSame))
  {
    return;
  }
  occ::handle<ChFiDS_Stripe>                          stripe = StrIt.Value();
  const occ::handle<ChFiDS_Spine>                     spine  = stripe->Spine();
  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& SeqFil =
    stripe->ChangeSetOfSurfData()->ChangeSequence();
  // SurfData and its CommonPoints,
  int sens = 0;

  // Choose proper SurfData
  int  num     = ChFi3d_IndexOfSurfData(Vtx, stripe, sens);
  bool isfirst = (sens == 1);
  if (isfirst)
  {
    for (; num < SeqFil.Length()
           && ((SeqFil.Value(num)->IndexOfS1() == 0) || (SeqFil.Value(num)->IndexOfS2() == 0));)
    {
      SeqFil.Remove(num); // The surplus is removed
    }
  }
  else
  {
    for (; num > 1
           && ((SeqFil.Value(num)->IndexOfS1() == 0) || (SeqFil.Value(num)->IndexOfS2() == 0));)
    {
      SeqFil.Remove(num); // The surplus is removed
      num--;
    }
  }

  occ::handle<ChFiDS_SurfData>& Fd  = SeqFil.ChangeValue(num);
  if (cliffPlans().IsBound(Fd->Surf()))
  {
    ChFi3d_CliffPlan& aCliffPlan = cliffPlans().ChangeFind(Fd->Surf());
    if (aCliffPlan.HasOverhang
        && PerformOverhangEndCorner(Index, stripe, Fd, isfirst, aCliffPlan, thePrepareOnSame))
    {
      return;
    }
    if (aCliffPlan.HasSlantedEnd
        && PerformCliffMultiFaceEndCorner(Index, stripe, Fd, isfirst, aCliffPlan, thePrepareOnSame))
    {
      return;
    }
  }
  ChFiDS_CommonPoint&           CV1 = Fd->ChangeVertex(isfirst, 1);
  ChFiDS_CommonPoint&           CV2 = Fd->ChangeVertex(isfirst, 2);
  // To evaluate the new points.
  Bnd_Box box1, box2;

  // The cases of cap and intersection are processed separately.
  // ----------------------------------------------------------
  ChFiDS_State stat;
  if (isfirst)
  {
    stat = spine->FirstStatus();
  }
  else
  {
    stat = spine->LastStatus();
  }
  bool        onsame = (stat == ChFiDS_OnSame);
  TopoDS_Face Fv, Fad, Fop;
  TopoDS_Edge Arcpiv, Arcprol, Arcspine;
  if (isfirst)
  {
    Arcspine = spine->Edges(1);
  }
  else
  {
    Arcspine = spine->Edges(spine->NbEdges());
  }
  TopAbs_Orientation               OArcprolv = TopAbs_FORWARD, OArcprolop = TopAbs_FORWARD;
  int                              ICurve;
  occ::handle<BRepAdaptor_Surface> HBs  = new BRepAdaptor_Surface();
  occ::handle<BRepAdaptor_Surface> HBad = new BRepAdaptor_Surface();
  occ::handle<BRepAdaptor_Surface> HBop = new BRepAdaptor_Surface();
  BRepAdaptor_Surface&             Bs   = *HBs;
  BRepAdaptor_Surface&             Bad  = *HBad;
  BRepAdaptor_Surface&             Bop  = *HBop;
  occ::handle<Geom_Curve>          Cc;
  occ::handle<Geom2d_Curve>        Pc, Ps;
  double                           Ubid, Vbid; //,mu,Mu,mv,Mv;
  double                           Udeb = 0., Ufin = 0.;
  //  gp_Pnt2d UVf1,UVl1,UVf2,UVl2;
  //  double Du,Dv,Step;
  bool inters  = true;
  int  IFadArc = 1, IFopArc = 2;
  Fop = TopoDS::Face(DStr.Shape(Fd->Index(IFopArc)));
  TopExp_Explorer ex;

#ifdef OCCT_DEBUG
  ChFi3d_InitChron(ch); // init perf condition  if (onsame)
#endif

  if (onsame)
  {
    if (!CV1.IsOnArc() && !CV2.IsOnArc())
    {
      throw Standard_ConstructionError("Corner OnSame : no point on arc");
    }
    else if (CV1.IsOnArc() && CV2.IsOnArc())
    {
      bool sur1 = false, sur2 = false;
      for (ex.Init(CV1.Arc(), TopAbs_VERTEX); ex.More(); ex.Next())
      {
        if (Vtx.IsSame(ex.Current()))
        {
          sur1 = true;
          break;
        }
      }
      for (ex.Init(CV2.Arc(), TopAbs_VERTEX); ex.More(); ex.Next())
      {
        if (Vtx.IsSame(ex.Current()))
        {
          sur2 = true;
          break;
        }
      }
      if (sur1 && sur2)
      {
        TopoDS_Edge E[3];
        E[0] = CV1.Arc();
        E[1] = CV2.Arc();
        E[2] = Arcspine;
        if (ChFi3d_EdgeState(E, myEFMap) != ChFiDS_OnDiff)
        {
          IFadArc = 2;
        }
      }
      else if (sur2)
      {
        IFadArc = 2;
      }
    }
    else if (CV2.IsOnArc())
    {
      IFadArc = 2;
    }
    IFopArc = 3 - IFadArc;

    Arcpiv = Fd->Vertex(isfirst, IFadArc).Arc();
    Fad    = TopoDS::Face(DStr.Shape(Fd->Index(IFadArc)));
    Fop    = TopoDS::Face(DStr.Shape(Fd->Index(IFopArc)));
    NCollection_List<TopoDS_Shape>::Iterator It;
    // The face at end is returned without check of its unicity.
    for (It.Initialize(myEFMap(Arcpiv)); It.More(); It.Next())
    {
      if (!Fad.IsSame(It.Value()))
      {
        Fv = TopoDS::Face(It.Value());
        break;
      }
    }

    // Does the face at bout contain the Vertex ?
    bool isinface = false;
    for (ex.Init(Fv, TopAbs_VERTEX); ex.More(); ex.Next())
    {
      if (ex.Current().IsSame(Vtx))
      {
        isinface = true;
        break;
      }
    }
    if (!isinface && Fd->Vertex(isfirst, 3 - IFadArc).IsOnArc())
    {
      IFadArc = 3 - IFadArc;
      IFopArc = 3 - IFopArc;
      Arcpiv  = Fd->Vertex(isfirst, IFadArc).Arc();
      Fad     = TopoDS::Face(DStr.Shape(Fd->Index(IFadArc)));
      Fop     = TopoDS::Face(DStr.Shape(Fd->Index(IFopArc)));
      // NCollection_List<TopoDS_Shape>::Iterator It;
      // The face at end is returned without check of its unicity.
      for (It.Initialize(myEFMap(Arcpiv)); It.More(); It.Next())
      {
        if (!Fad.IsSame(It.Value()))
        {
          Fv = TopoDS::Face(It.Value());
          break;
        }
      }
    }

    if (Fv.IsNull())
    {
      throw StdFail_NotDone("OneCorner : face at end not found");
    }

    Fv.Orientation(TopAbs_FORWARD);
    Fad.Orientation(TopAbs_FORWARD);
    Fop.Orientation(TopAbs_FORWARD);

    // The edge that will be extended is returned.
    for (It.Initialize(myVEMap(Vtx)); It.More() && Arcprol.IsNull(); It.Next())
    {
      if (!Arcpiv.IsSame(It.Value()))
      {
        for (ex.Init(Fv, TopAbs_EDGE); ex.More(); ex.Next())
        {
          if (It.Value().IsSame(ex.Current()))
          {
            Arcprol   = TopoDS::Edge(It.Value());
            OArcprolv = ex.Current().Orientation();
            break;
          }
        }
      }
    }
    if (Arcprol.IsNull()) /*throw StdFail_NotDone("OneCorner : edge a prolonger non trouve");*/
    {
      PerformIntersectionAtEnd(Index);
      return;
    }
    for (ex.Init(Fop, TopAbs_EDGE); ex.More(); ex.Next())
    {
      if (Arcprol.IsSame(ex.Current()))
      {
        OArcprolop = ex.Current().Orientation();
        break;
      }
    }
    TopoDS_Face               FFv;
    double                    tol;
    int                       prol = 0;
    BRep_Builder              BRE;
    occ::handle<Geom_Surface> Sface;
    Sface = BRep_Tool::Surface(Fv);
    ChFi3d_ExtendSurface(Sface, prol);
    tol = BRep_Tool::Tolerance(Fv);
    BRE.MakeFace(FFv, Sface, tol);
    if (prol)
    {
      Bs.Initialize(FFv, false);
      DStr.SetNewSurface(Fv, Sface);
    }
    else
    {
      Bs.Initialize(Fv, false);
    }
    Bad.Initialize(Fad);
    Bop.Initialize(Fop);
  }
  // in case of OnSame it is necessary to modify the CommonPoint
  // in the empty and its parameter in the FaceInterference.
  // They are both returned in non const references. Attention the modifications are done behind
  // de CV1,CV2,Fi1,Fi2.
  ChFiDS_CommonPoint&      CPopArc = Fd->ChangeVertex(isfirst, IFopArc);
  ChFiDS_FaceInterference& FiopArc = Fd->ChangeInterference(IFopArc);
  ChFiDS_CommonPoint&      CPadArc = Fd->ChangeVertex(isfirst, IFadArc);
  ChFiDS_FaceInterference& FiadArc = Fd->ChangeInterference(IFadArc);
  // the parameter of the vertex in the air is initialiced with the value of
  // its opposite (point on arc).
  double                           wop = Fd->ChangeInterference(IFadArc).Parameter(isfirst);
  occ::handle<Geom_Curve>          c3df;
  occ::handle<GeomAdaptor_Surface> HGs =
    new GeomAdaptor_Surface(DStr.Surface(Fd->Surf()).Surface());
  gp_Pnt2d p2dbout;

  if (onsame)
  {

    ChFiDS_CommonPoint saveCPopArc = CPopArc;
    c3df                           = DStr.Curve(FiopArc.LineIndex()).Curve();

    inters = IntersUpdateOnSame(HGs,
                                HBs,
                                c3df,
                                Fop,
                                Fv,
                                Arcprol,
                                Vtx,
                                isfirst,
                                10 * tolapp3d, // in
                                FiopArc,
                                CPopArc,
                                p2dbout,
                                wop); // out

    occ::handle<BRepAdaptor_Curve2d> pced = new BRepAdaptor_Curve2d();
    pced->Initialize(CPadArc.Arc(), Fv);
    // in the case of degenerated Fi, parameter difference can be even negative (eap, occ293)
    if ((FiadArc.LastParameter() - FiadArc.FirstParameter()) > 10 * tolesp)
    {
      Update(HBs, pced, HGs, FiadArc, CPadArc, isfirst);
    }

    if (thePrepareOnSame)
    {
      // saveCPopArc.SetParameter(wop);
      saveCPopArc.SetPoint(CPopArc.Point());
      CPopArc = saveCPopArc;
      return;
    }

    if (inters && saveCPopArc.IsOnArc() && !saveCPopArc.Arc().IsSame(Arcprol))
    {
      const TopoDS_Edge& aSavedArc = saveCPopArc.Arc();
      TopoDS_Vertex      aVa, aVb;
      TopExp::Vertices(aSavedArc, aVa, aVb);
      if (!aVa.IsSame(Vtx) && !aVb.IsSame(Vtx))
      {
        const double aMatchTol = std::max(10.0 * tolapp3d, saveCPopArc.Tolerance());
        if (saveCPopArc.IsVertex())
        {
          const TopoDS_Vertex& aSavedVtx = saveCPopArc.Vertex();
          if (CPopArc.Point().Distance(BRep_Tool::Pnt(aSavedVtx))
              <= std::max(aMatchTol, BRep_Tool::Tolerance(aSavedVtx)))
          {
            CPopArc.SetVertex(aSavedVtx);
            CPopArc.SetPoint(BRep_Tool::Pnt(aSavedVtx));
          }
        }
        else if (CPopArc.Point().Distance(saveCPopArc.Point()) <= aMatchTol)
        {
          CPopArc.SetArc(saveCPopArc.Tolerance(),
                         aSavedArc,
                         saveCPopArc.ParameterOnArc(),
                         saveCPopArc.TransitionOnArc());
        }
        else
        {
          BRepAdaptor_Curve aSavedCurve(aSavedArc);
          Extrema_ExtPC     aExtPC(CPopArc.Point(), aSavedCurve);
          if (aExtPC.IsDone() && aExtPC.NbExt() > 0)
          {
            int    aBestIdx  = 0;
            double aBestSqD  = RealLast();
            for (int aEi = 1; aEi <= aExtPC.NbExt(); ++aEi)
            {
              if (aExtPC.SquareDistance(aEi) < aBestSqD)
              {
                aBestSqD = aExtPC.SquareDistance(aEi);
                aBestIdx = aEi;
              }
            }
            if (aBestIdx > 0 && aBestSqD <= aMatchTol * aMatchTol)
            {
              const double aUArc  = aExtPC.Point(aBestIdx).Parameter();
              const double aFirst = aSavedCurve.FirstParameter();
              const double aLast  = aSavedCurve.LastParameter();
              if (aUArc > aFirst + Precision::PConfusion()
                  && aUArc < aLast - Precision::PConfusion())
              {
                CPopArc.SetArc(std::max(saveCPopArc.Tolerance(), std::sqrt(aBestSqD)),
                               aSavedArc,
                               aUArc,
                               saveCPopArc.TransitionOnArc());
              }
            }
          }
        }
      }
    }
  }
  else
  {
    inters = FindFace(Vtx, CV1, CV2, Fv, Fop);
    if (!inters)
    {
      PerformIntersectionAtEnd(Index);
      return;
    }
    Bs.Initialize(Fv);
    occ::handle<BRepAdaptor_Curve2d> pced = new BRepAdaptor_Curve2d();
    pced->Initialize(CV1.Arc(), Fv);
    Update(HBs, pced, HGs, Fd->ChangeInterferenceOnS1(), CV1, isfirst);
    pced->Initialize(CV2.Arc(), Fv);
    Update(HBs, pced, HGs, Fd->ChangeInterferenceOnS2(), CV2, isfirst);
  }

#ifdef OCCT_DEBUG
  ChFi3d_ResultChron(ch, t_same); // result perf condition if (same)
  ChFi3d_InitChron(ch);           // init perf condition if (inters)
#endif

  TopoDS_Edge                    edgecouture;
  bool                           couture, intcouture = false;
  double                         tolreached = tolapp3d;
  double                         par1 = 0., par2 = 0.;
  int                            indpt = 0, Icurv1 = 0, Icurv2 = 0;
  occ::handle<Geom_TrimmedCurve> curv1, curv2;
  occ::handle<Geom2d_Curve>      c2d1, c2d2;

  int Isurf = Fd->Surf();

  if (inters)
  {
    HGs                                = ChFi3d_BoundSurf(DStr, Fd, 1, 2);
    const ChFiDS_FaceInterference& Fi1 = Fd->InterferenceOnS1();
    const ChFiDS_FaceInterference& Fi2 = Fd->InterferenceOnS2();
    NCollection_Array1<double>     Pardeb(1, 4), Parfin(1, 4);
    gp_Pnt2d                       pfil1, pfac1, pfil2, pfac2;
    occ::handle<Geom2d_Curve>      Hc1, Hc2;
    if (onsame && IFopArc == 1)
    {
      pfac1 = p2dbout;
    }
    else
    {
      Hc1 = BRep_Tool::CurveOnSurface(CV1.Arc(), Fv, Ubid, Ubid);
      if (Hc1.IsNull())
      {
        throw Standard_ConstructionError("Failed to get p-curve of edge");
      }
      pfac1 = Hc1->Value(CV1.ParameterOnArc());
    }
    if (onsame && IFopArc == 2)
    {
      pfac2 = p2dbout;
    }
    else
    {
      Hc2 = BRep_Tool::CurveOnSurface(CV2.Arc(), Fv, Ubid, Ubid);
      if (Hc2.IsNull())
      {
        throw Standard_ConstructionError("Failed to get p-curve of edge");
      }
      pfac2 = Hc2->Value(CV2.ParameterOnArc());
    }
    if (Fi1.LineIndex() != 0)
    {
      pfil1 = Fi1.PCurveOnSurf()->Value(Fi1.Parameter(isfirst));
    }
    else
    {
      pfil1 = Fi1.PCurveOnSurf()->Value(Fi1.Parameter(!isfirst));
    }
    if (Fi2.LineIndex() != 0)
    {
      pfil2 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(isfirst));
    }
    else
    {
      pfil2 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(!isfirst));
    }
    if (onsame)
    {
      ChFi3d_Recale(Bs, pfac1, pfac2, (IFadArc == 1));
    }

    Pardeb(1) = pfil1.X();
    Pardeb(2) = pfil1.Y();
    Pardeb(3) = pfac1.X();
    Pardeb(4) = pfac1.Y();
    Parfin(1) = pfil2.X();
    Parfin(2) = pfil2.Y();
    Parfin(3) = pfac2.X();
    Parfin(4) = pfac2.Y();

    double uu1, uu2, vv1, vv2;
    ChFi3d_Boite(pfac1, pfac2, uu1, uu2, vv1, vv2);
    ChFi3d_BoundFac(Bs, uu1, uu2, vv1, vv2);

    if (!ChFi3d_ComputeCurves(HGs, HBs, Pardeb, Parfin, Cc, Ps, Pc, tolapp3d, tol2d, tolreached))
    {
      throw Standard_Failure("OneCorner : echec calcul intersection");
    }

    Udeb = Cc->FirstParameter();
    Ufin = Cc->LastParameter();

    //  determine if the curve has an intersection with edge of sewing

    ChFi3d_Couture(Fv, couture, edgecouture);

    if (couture && !BRep_Tool::Degenerated(edgecouture))
    {

      // double Ubid,Vbid;
      occ::handle<Geom_Curve>        C     = BRep_Tool::Curve(edgecouture, Ubid, Vbid);
      occ::handle<Geom_TrimmedCurve> Ctrim = new Geom_TrimmedCurve(C, Ubid, Vbid);
      GeomAdaptor_Curve              cur1(Ctrim->BasisCurve());
      GeomAdaptor_Curve              cur2(Cc);
      Extrema_ExtCC                  extCC(cur1, cur2);
      if (extCC.IsDone() && extCC.NbExt() != 0)
      {
        int    imin     = 0;
        double distmin2 = RealLast();
        for (int i = 1; i <= extCC.NbExt(); i++)
        {
          if (extCC.SquareDistance(i) < distmin2)
          {
            distmin2 = extCC.SquareDistance(i);
            imin     = i;
          }
        }
        if (distmin2 <= Precision::SquareConfusion())
        {
          Extrema_POnCurv ponc1, ponc2;
          extCC.Points(imin, ponc1, ponc2);
          par1       = ponc1.Parameter();
          par2       = ponc2.Parameter();
          double Tol = 1.e-4;
          if (std::abs(par2 - Udeb) > Tol && std::abs(Ufin - par2) > Tol)
          {
            gp_Pnt             P1 = ponc1.Value();
            TopOpeBRepDS_Point tpoint(P1, Tol);
            indpt      = DStr.AddPoint(tpoint);
            intcouture = true;
            curv1      = new Geom_TrimmedCurve(Cc, Udeb, par2);
            curv2      = new Geom_TrimmedCurve(Cc, par2, Ufin);
            TopOpeBRepDS_Curve tcurv1(curv1, tolreached);
            TopOpeBRepDS_Curve tcurv2(curv2, tolreached);
            Icurv1 = DStr.AddCurve(tcurv1);
            Icurv2 = DStr.AddCurve(tcurv2);
          }
        }
      }
    }
  }
  else
  { // (!inters)
    throw Standard_NotImplemented("OneCorner : bouchon non ecrit");
  }
  int                IShape = DStr.AddShape(Fv);
  TopAbs_Orientation Et     = TopAbs_FORWARD;
  if (IFadArc == 1)
  {
    TopExp_Explorer Exp;
    for (Exp.Init(Fv.Oriented(TopAbs_FORWARD), TopAbs_EDGE); Exp.More(); Exp.Next())
    {
      if (Exp.Current().IsSame(CV1.Arc()))
      {
        Et = TopAbs::Reverse(TopAbs::Compose(Exp.Current().Orientation(), CV1.TransitionOnArc()));
        break;
      }
    }
  }
  else
  {
    TopExp_Explorer Exp;
    for (Exp.Init(Fv.Oriented(TopAbs_FORWARD), TopAbs_EDGE); Exp.More(); Exp.Next())
    {
      if (Exp.Current().IsSame(CV2.Arc()))
      {
        Et = TopAbs::Compose(Exp.Current().Orientation(), CV2.TransitionOnArc());
        break;
      }
    }

    //
  }

#ifdef OCCT_DEBUG
  ChFi3d_ResultChron(ch, t_inter); // result perf condition if (inter)
  ChFi3d_InitChron(ch);            // init perf condition  if (onsame && inters)
#endif

  stripe->SetIndexPoint(ChFi3d_IndexPointInDS(CV1, DStr), isfirst, 1);
  stripe->SetIndexPoint(ChFi3d_IndexPointInDS(CV2, DStr), isfirst, 2);

  if (!intcouture)
  {
    // there is no intersection with the sewing edge
    // the curve Cc is stored in the stripe
    // the storage in the DS is not done by FILDS.

    TopOpeBRepDS_Curve Tc(Cc, tolreached);
    ICurve = DStr.AddCurve(Tc);
    occ::handle<TopOpeBRepDS_SurfaceCurveInterference> Interfc =
      ChFi3d_FilCurveInDS(ICurve, IShape, Pc, Et);

    // 31/01/02 akm vvv : (OCC119) Prevent the builder from creating
    //                    intersecting fillets - they are bad.
    Geom2dInt_GInter    anIntersector;
    Geom2dAdaptor_Curve aCorkPCurve(Pc, Udeb, Ufin);

    // Take all the interferences with faces from all the stripes
    // and look if their pcurves intersect our cork pcurve.
    // Unfortunately, by this moment they do not exist in DStr.
    NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator aStrIt(myListStripe);
    for (; aStrIt.More(); aStrIt.Next())
    {
      occ::handle<ChFiDS_Stripe> aCheckStripe = aStrIt.Value();
      occ::handle<NCollection_HSequence<occ::handle<ChFiDS_SurfData>>> aSeqData =
        aCheckStripe->SetOfSurfData();
      // Loop on parts of the stripe
      int iPart;
      for (iPart = 1; iPart <= aSeqData->Length(); iPart++)
      {
        occ::handle<ChFiDS_SurfData> aData = aSeqData->Value(iPart);
        Geom2dAdaptor_Curve          anOtherPCurve;
        if (IShape == aData->IndexOfS1())
        {
          const occ::handle<Geom2d_Curve>& aPCurve = aData->InterferenceOnS1().PCurveOnFace();
          if (aPCurve.IsNull())
          {
            continue;
          }

          anOtherPCurve.Load(aPCurve,
                             aData->InterferenceOnS1().FirstParameter(),
                             aData->InterferenceOnS1().LastParameter());
        }
        else if (IShape == aData->IndexOfS2())
        {
          const occ::handle<Geom2d_Curve>& aPCurve = aData->InterferenceOnS2().PCurveOnFace();
          if (aPCurve.IsNull())
          {
            continue;
          }

          anOtherPCurve.Load(aPCurve,
                             aData->InterferenceOnS2().FirstParameter(),
                             aData->InterferenceOnS2().LastParameter());
        }
        else
        {
          // Normal case - no common surface
          continue;
        }
        if (IsEqual(anOtherPCurve.LastParameter(), anOtherPCurve.FirstParameter()))
        {
          // Degenerates
          continue;
        }
        anIntersector.Perform(aCorkPCurve, anOtherPCurve, tol2d, Precision::PConfusion());
        if (anIntersector.NbSegments() > 0 || anIntersector.NbPoints() > 0)
        {
          throw StdFail_NotDone("OneCorner : fillets have too big radiuses");
        }
      }
    }
    NCollection_List<occ::handle<TopOpeBRepDS_Interference>>::Iterator anIter(
      DStr.ChangeShapeInterferences(IShape));
    for (; anIter.More(); anIter.Next())
    {
      occ::handle<TopOpeBRepDS_SurfaceCurveInterference> anOtherIntrf =
        occ::down_cast<TopOpeBRepDS_SurfaceCurveInterference>(anIter.Value());
      // We need only interferences between cork face and curves
      // of intersection with another fillet surfaces
      if (anOtherIntrf.IsNull())
      {
        continue;
      }
      // Look if there is an intersection between pcurves
      occ::handle<Geom_TrimmedCurve> anOtherCur =
        occ::down_cast<Geom_TrimmedCurve>(DStr.Curve(anOtherIntrf->Geometry()).Curve());
      if (anOtherCur.IsNull())
      {
        continue;
      }
      Geom2dAdaptor_Curve anOtherPCurve(anOtherIntrf->PCurve(),
                                        anOtherCur->FirstParameter(),
                                        anOtherCur->LastParameter());
      anIntersector.Perform(aCorkPCurve, anOtherPCurve, tol2d, Precision::PConfusion());
      if (anIntersector.NbSegments() > 0 || anIntersector.NbPoints() > 0)
      {
        throw StdFail_NotDone("OneCorner : fillets have too big radiuses");
      }
    }
    // 31/01/02 akm ^^^
    DStr.ChangeShapeInterferences(IShape).Append(Interfc);
    //// modified by jgv, 26.03.02 for OCC32 ////
    ChFiDS_CommonPoint CV[2];
    CV[0] = CV1;
    CV[1] = CV2;
    for (int i = 0; i < 2; i++)
    {
      if (CV[i].IsOnArc() && ChFi3d_IsPseudoSeam(CV[i].Arc(), Fv))
      {
        gp_Pnt2d                  pfac1, PcF, PcL;
        gp_Vec2d                  DerPc, DerHc;
        double                    first, last, prm1, prm2;
        bool                      onfirst, FirstToPar;
        occ::handle<Geom2d_Curve> Hc = BRep_Tool::CurveOnSurface(CV[i].Arc(), Fv, first, last);
        if (Hc.IsNull())
        {
          throw Standard_ConstructionError("Failed to get p-curve of edge");
        }
        pfac1   = Hc->Value(CV[i].ParameterOnArc());
        PcF     = Pc->Value(Udeb);
        PcL     = Pc->Value(Ufin);
        onfirst = pfac1.Distance(PcF) < pfac1.Distance(PcL);
        if (onfirst)
        {
          Pc->D1(Udeb, PcF, DerPc);
        }
        else
        {
          Pc->D1(Ufin, PcL, DerPc);
          DerPc.Reverse();
        }
        Hc->D1(CV[i].ParameterOnArc(), pfac1, DerHc);
        if (DerHc.Dot(DerPc) > 0.)
        {
          prm1       = CV[i].ParameterOnArc();
          prm2       = last;
          FirstToPar = false;
        }
        else
        {
          prm1       = first;
          prm2       = CV[i].ParameterOnArc();
          FirstToPar = true;
        }
        occ::handle<Geom_Curve> Ct = BRep_Tool::Curve(CV[i].Arc(), first, last);
        Ct                         = new Geom_TrimmedCurve(Ct, prm1, prm2);
        double                                           toled = BRep_Tool::Tolerance(CV[i].Arc());
        TopOpeBRepDS_Curve                               tcurv(Ct, toled);
        occ::handle<TopOpeBRepDS_CurvePointInterference> Interfp1, Interfp2;
        int                                              indcurv;
        indcurv       = DStr.AddCurve(tcurv);
        int indpoint  = (isfirst) ? stripe->IndexFirstPointOnS1() : stripe->IndexLastPointOnS1();
        int indvertex = DStr.AddShape(Vtx);
        if (FirstToPar)
        {
          Interfp1 = ChFi3d_FilPointInDS(TopAbs_FORWARD, indcurv, indvertex, prm1, true);
          Interfp2 = ChFi3d_FilPointInDS(TopAbs_REVERSED, indcurv, indpoint, prm2, false);
        }
        else
        {
          Interfp1 = ChFi3d_FilPointInDS(TopAbs_FORWARD, indcurv, indpoint, prm1, false);
          Interfp2 = ChFi3d_FilPointInDS(TopAbs_REVERSED, indcurv, indvertex, prm2, true);
        }
        DStr.ChangeCurveInterferences(indcurv).Append(Interfp1);
        DStr.ChangeCurveInterferences(indcurv).Append(Interfp2);
        int indface = DStr.AddShape(Fv);
        Interfc     = ChFi3d_FilCurveInDS(indcurv, indface, Hc, CV[i].Arc().Orientation());
        DStr.ChangeShapeInterferences(indface).Append(Interfc);
        TopoDS_Edge aLocalEdge = CV[i].Arc();
        aLocalEdge.Reverse();
        occ::handle<Geom2d_Curve> HcR = BRep_Tool::CurveOnSurface(aLocalEdge, Fv, first, last);
        if (HcR.IsNull())
        {
          throw Standard_ConstructionError("Failed to get p-curve of edge");
        }
        Interfc = ChFi3d_FilCurveInDS(indcurv, indface, HcR, aLocalEdge.Orientation());
        DStr.ChangeShapeInterferences(indface).Append(Interfc);
        // modify degenerated edge
        bool            DegenExist = false;
        TopoDS_Edge     Edeg;
        TopExp_Explorer Explo(Fv, TopAbs_EDGE);
        for (; Explo.More(); Explo.Next())
        {
          const TopoDS_Edge& Ecur = TopoDS::Edge(Explo.Current());
          if (BRep_Tool::Degenerated(Ecur))
          {
            TopoDS_Vertex Vf, Vl;
            TopExp::Vertices(Ecur, Vf, Vl);
            if (Vf.IsSame(Vtx) || Vl.IsSame(Vtx))
            {
              DegenExist = true;
              Edeg       = Ecur;
              break;
            }
          }
        }
        if (DegenExist)
        {
          double                    fd, ld;
          occ::handle<Geom2d_Curve> Cd = BRep_Tool::CurveOnSurface(Edeg, Fv, fd, ld);
          if (Cd.IsNull())
          {
            throw Standard_ConstructionError("Failed to get p-curve of edge");
          }
          occ::handle<Geom2d_TrimmedCurve> tCd = occ::down_cast<Geom2d_TrimmedCurve>(Cd);
          if (!tCd.IsNull())
          {
            Cd = tCd->BasisCurve();
          }
          gp_Pnt2d                      P2d = (FirstToPar) ? Hc->Value(first) : Hc->Value(last);
          Geom2dAPI_ProjectPointOnCurve Projector(P2d, Cd);
          double                        par  = Projector.LowerDistanceParameter();
          int                           Ideg = DStr.AddShape(Edeg);
          // clang-format off
          TopAbs_Orientation ori = (par < fd)? TopAbs_FORWARD : TopAbs_REVERSED; //if par<fd => par>ld
          // clang-format on
          Interfp1 = ChFi3d_FilPointInDS(ori, Ideg, indvertex, par, true);
          DStr.ChangeShapeInterferences(Ideg).Append(Interfp1);
        }
      }
    }
    /////////////////////////////////////////////
    stripe->ChangePCurve(isfirst) = Ps;
    stripe->SetCurve(ICurve, isfirst);
    stripe->SetParameters(isfirst, Udeb, Ufin);
  }
  else
  {
    // curves curv1 are curv2 stored in the DS
    // these curves will not be reconstructed by FILDS as
    // one places stripe->InDS(isfirst);

    // interferences of curv1 and curv2 on Fv
    ComputeCurve2d(curv1, Fv, c2d1);
    occ::handle<TopOpeBRepDS_SurfaceCurveInterference> InterFv;
    InterFv = ChFi3d_FilCurveInDS(Icurv1, IShape, c2d1, Et);
    DStr.ChangeShapeInterferences(IShape).Append(InterFv);
    ComputeCurve2d(curv2, Fv, c2d2);
    InterFv = ChFi3d_FilCurveInDS(Icurv2, IShape, c2d2, Et);
    DStr.ChangeShapeInterferences(IShape).Append(InterFv);
    // interferences of curv1 and curv2 on Isurf
    if (Fd->Orientation() == Fv.Orientation())
    {
      Et = TopAbs::Reverse(Et);
    }
    c2d1    = new Geom2d_TrimmedCurve(Ps, Udeb, par2);
    InterFv = ChFi3d_FilCurveInDS(Icurv1, Isurf, c2d1, Et);
    DStr.ChangeSurfaceInterferences(Isurf).Append(InterFv);
    c2d2    = new Geom2d_TrimmedCurve(Ps, par2, Ufin);
    InterFv = ChFi3d_FilCurveInDS(Icurv2, Isurf, c2d2, Et);
    DStr.ChangeSurfaceInterferences(Isurf).Append(InterFv);

    // limitation of the sewing edge
    int                                              Iarc = DStr.AddShape(edgecouture);
    occ::handle<TopOpeBRepDS_CurvePointInterference> Interfedge;
    TopAbs_Orientation                               ori;
    TopoDS_Vertex                                    Vdeb, Vfin;
    Vdeb = TopExp::FirstVertex(edgecouture);
    Vfin = TopExp::LastVertex(edgecouture);
    double pard, parf;
    pard = BRep_Tool::Parameter(Vdeb, edgecouture);
    parf = BRep_Tool::Parameter(Vfin, edgecouture);
    if (std::abs(par1 - pard) < std::abs(parf - par1))
    {
      ori = TopAbs_FORWARD;
    }
    else
    {
      ori = TopAbs_REVERSED;
    }
    Interfedge = ChFi3d_FilPointInDS(ori, Iarc, indpt, par1);
    DStr.ChangeShapeInterferences(Iarc).Append(Interfedge);

    // creation of CurveInterferences from Icurv1 and Icurv2
    stripe->InDS(isfirst);
    int                                              ind1 = stripe->IndexPoint(isfirst, 1);
    int                                              ind2 = stripe->IndexPoint(isfirst, 2);
    occ::handle<TopOpeBRepDS_CurvePointInterference> interfprol =
      ChFi3d_FilPointInDS(TopAbs_FORWARD, Icurv1, ind1, Udeb);
    DStr.ChangeCurveInterferences(Icurv1).Append(interfprol);
    interfprol = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv1, indpt, par2);
    DStr.ChangeCurveInterferences(Icurv1).Append(interfprol);
    interfprol = ChFi3d_FilPointInDS(TopAbs_FORWARD, Icurv2, indpt, par2);
    DStr.ChangeCurveInterferences(Icurv2).Append(interfprol);
    interfprol = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv2, ind2, Ufin);
    DStr.ChangeCurveInterferences(Icurv2).Append(interfprol);
  }

  ChFi3d_EnlargeBox(HBs, Pc, Udeb, Ufin, box1, box2);

  if (onsame && inters)
  {
// VARIANT 1:
// A small missing end of curve is added for the extension
// of the face at end and the limitation of the opposing face.

//   VARIANT 2 : extend Arcprol, not create new small edge
//   To do: modify for intcouture
#define VARIANT1

    // First of all the points are cut with the edge of the spine.
    int                IArcspine = DStr.AddShape(Arcspine);
    int                IVtx      = DStr.AddShape(Vtx);
    TopAbs_Orientation OVtx      = TopAbs_FORWARD;
    for (ex.Init(Arcspine.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); ex.More(); ex.Next())
    {
      if (Vtx.IsSame(ex.Current()))
      {
        OVtx = ex.Current().Orientation();
        break;
      }
    }
    OVtx                                                    = TopAbs::Reverse(OVtx);
    double                                           parVtx = BRep_Tool::Parameter(Vtx, Arcspine);
    occ::handle<TopOpeBRepDS_CurvePointInterference> interfv =
      ChFi3d_FilVertexInDS(OVtx, IArcspine, IVtx, parVtx);
    DStr.ChangeShapeInterferences(IArcspine).Append(interfv);

    // Now the missing curves are constructed.
    TopoDS_Vertex V2;
    for (ex.Init(Arcprol.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); ex.More(); ex.Next())
    {
      if (Vtx.IsSame(ex.Current()))
      {
        OVtx = ex.Current().Orientation();
      }
      else
      {
        V2 = TopoDS::Vertex(ex.Current());
      }
    }

    occ::handle<Geom2d_Curve> Hc;
#ifdef VARIANT1
    parVtx = BRep_Tool::Parameter(Vtx, Arcprol);
#else
    parVtx = BRep_Tool::Parameter(V2, Arcprol);
#endif
    const ChFiDS_FaceInterference& Fiop = Fd->Interference(IFopArc);
    gp_Pnt2d                       pop1, pop2, pv1, pv2;
    Hc = BRep_Tool::CurveOnSurface(Arcprol, Fop, Ubid, Ubid);
    if (Hc.IsNull())
    {
      throw Standard_ConstructionError("Failed to get p-curve of edge");
    }
    pop1 = Hc->Value(parVtx);
    pop2 = Fiop.PCurveOnFace()->Value(Fiop.Parameter(isfirst));
    Hc   = BRep_Tool::CurveOnSurface(Arcprol, Fv, Ubid, Ubid);
    if (Hc.IsNull())
    {
      throw Standard_ConstructionError("Failed to get p-curve of edge");
    }
    pv1 = Hc->Value(parVtx);
    pv2 = p2dbout;
    ChFi3d_Recale(Bs, pv1, pv2, true);
    NCollection_Array1<double> Pardeb(1, 4), Parfin(1, 4);
    Pardeb(1) = pop1.X();
    Pardeb(2) = pop1.Y();
    Pardeb(3) = pv1.X();
    Pardeb(4) = pv1.Y();
    Parfin(1) = pop2.X();
    Parfin(2) = pop2.Y();
    Parfin(3) = pv2.X();
    Parfin(4) = pv2.Y();
    double uu1, uu2, vv1, vv2;
    ChFi3d_Boite(pv1, pv2, uu1, uu2, vv1, vv2);
    ChFi3d_BoundFac(Bs, uu1, uu2, vv1, vv2);
    ChFi3d_Boite(pop1, pop2, uu1, uu2, vv1, vv2);
    ChFi3d_BoundFac(Bop, uu1, uu2, vv1, vv2);

    occ::handle<Geom_Curve>   zob3d;
    occ::handle<Geom2d_Curve> zob2dop, zob2dv;
    // double tolreached;
    if (!ChFi3d_ComputeCurves(HBop,
                              HBs,
                              Pardeb,
                              Parfin,
                              zob3d,
                              zob2dop,
                              zob2dv,
                              tolapp3d,
                              tol2d,
                              tolreached))
    {
      throw Standard_Failure("OneCorner : echec calcul intersection");
    }

    Udeb = zob3d->FirstParameter();
    Ufin = zob3d->LastParameter();

    // it is determined if Fop has an edge of sewing
    // it is determined if the curve has an intersection with the edge of sewing

    // TopoDS_Edge edgecouture;
    // bool couture;
    ChFi3d_Couture(Fop, couture, edgecouture);

    if (couture && !BRep_Tool::Degenerated(edgecouture))
    {
      BRepLib_MakeEdge  Bedge(zob3d);
      TopoDS_Edge       edg = Bedge.Edge();
      BRepExtrema_ExtCC extCC(edgecouture, edg);
      if (extCC.IsDone() && extCC.NbExt() != 0)
      {
        for (int i = 1; i <= extCC.NbExt() && !intcouture; i++)
        {
          if (extCC.SquareDistance(i) <= 1.e-8)
          {
            par1                  = extCC.ParameterOnE1(i);
            par2                  = extCC.ParameterOnE2(i);
            gp_Pnt             P1 = extCC.PointOnE1(i);
            TopOpeBRepDS_Point tpoint(P1, 1.e-4);
            indpt      = DStr.AddPoint(tpoint);
            intcouture = true;
            curv1      = new Geom_TrimmedCurve(zob3d, Udeb, par2);
            curv2      = new Geom_TrimmedCurve(zob3d, par2, Ufin);
            TopOpeBRepDS_Curve tcurv1(curv1, tolreached);
            TopOpeBRepDS_Curve tcurv2(curv2, tolreached);
            Icurv1 = DStr.AddCurve(tcurv1);
            Icurv2 = DStr.AddCurve(tcurv2);
          }
        }
      }
    }

    bool                             aHasOuterOverlap = false;
    bool                             aFullEdgeOverlap = false;
    double                           aUendOnOutEdge   = 0.0;
    TopoDS_Vertex                    aVsplit;
    double                           aUsplit = 0.0;
    TopoDS_Edge                      aOutEdge;
    TopoDS_Edge                      aOutEdgeFwd;
    TopoDS_Face                      aFadjFwd;
    occ::handle<Geom2d_Curve>        aHcAdj;
    TopAbs_Orientation               aOriEoutInAdj = TopAbs_FORWARD;

    if (!intcouture && ((CPopArc.IsOnArc() && !CPopArc.Arc().IsSame(Arcprol)) || CPopArc.IsVertex()))
    {
      GeomAdaptor_Curve aZobAdaptor(zob3d, Udeb, Ufin);
      auto              aFindInteriorSplit = [&](const TopoDS_Vertex& theV, double& theU) -> bool {
        if (theV.IsNull())
        {
          return false;
        }
        const gp_Pnt aPt   = BRep_Tool::Pnt(theV);
        const double aTolV = std::max(10.0 * tolapp3d, BRep_Tool::Tolerance(theV));
        Extrema_ExtPC aExt(aPt, aZobAdaptor);
        if (!aExt.IsDone() || aExt.NbExt() == 0)
        {
          return false;
        }
        int    aBest  = 0;
        double aMinSq = RealLast();
        for (int aK = 1; aK <= aExt.NbExt(); ++aK)
        {
          if (aExt.SquareDistance(aK) < aMinSq)
          {
            aMinSq = aExt.SquareDistance(aK);
            aBest  = aK;
          }
        }
        if (aBest == 0 || aMinSq > aTolV * aTolV)
        {
          return false;
        }
        const double aU = aExt.Point(aBest).Parameter();
        if (aU > Udeb + 10.0 * tolapp3d && aU < Ufin - 10.0 * tolapp3d)
        {
          theU = aU;
          return true;
        }
        return false;
      };

      auto aTryOuterOverlapEdge = [&](const TopoDS_Edge& theCandEdge,
                                      const bool         theIsFullEdge,
                                      const double       theEndParamOnEdge) -> bool {
        if (theCandEdge.IsNull() || theCandEdge.IsSame(Arcprol) || BRep_Tool::Degenerated(theCandEdge))
        {
          return false;
        }
        TopoDS_Edge   aCandFwd = TopoDS::Edge(theCandEdge.Oriented(TopAbs_FORWARD));
        TopoDS_Vertex aVf, aVl;
        TopExp::Vertices(aCandFwd, aVf, aVl);

        double     aUfSplit = 0.0, aUlSplit = 0.0;
        const bool aHitVf = aFindInteriorSplit(aVf, aUfSplit);
        const bool aHitVl = aFindInteriorSplit(aVl, aUlSplit);
        if (aHitVf == aHitVl)
        {
          return false;
        }

        TopoDS_Vertex aCandVsplit = aHitVf ? aVf : aVl;
        const double  aCandUsplit = aHitVf ? aUfSplit : aUlSplit;

        BRepAdaptor_Curve aOutCurve(aCandFwd);
        const gp_Pnt      aPmid = zob3d->Value(0.5 * (aCandUsplit + Ufin));
        Extrema_ExtPC     aExtMid(aPmid, aOutCurve);
        const double      aTolE = std::max(10.0 * tolapp3d, BRep_Tool::Tolerance(aCandFwd));
        if (!aExtMid.IsDone() || aExtMid.NbExt() == 0)
        {
          return false;
        }
        int    aBest  = 0;
        double aMinSq = RealLast();
        for (int aK = 1; aK <= aExtMid.NbExt(); ++aK)
        {
          if (aExtMid.SquareDistance(aK) < aMinSq)
          {
            aMinSq = aExtMid.SquareDistance(aK);
            aBest  = aK;
          }
        }
        if (aBest == 0 || aMinSq > aTolE * aTolE)
        {
          return false;
        }
        const double aUmid    = aExtMid.Point(aBest).Parameter();
        const double aUsplitE = BRep_Tool::Parameter(aCandVsplit, aCandFwd);
        const double aLo      = std::min(aUsplitE, theEndParamOnEdge);
        const double aHi      = std::max(aUsplitE, theEndParamOnEdge);
        if (aUmid < aLo - Precision::PConfusion() || aUmid > aHi + Precision::PConfusion())
        {
          return false;
        }

        TopoDS_Face aFadj;
        for (NCollection_List<TopoDS_Shape>::Iterator aItAdj(myEFMap(aCandFwd)); aItAdj.More();
             aItAdj.Next())
        {
          const TopoDS_Face& aCand = TopoDS::Face(aItAdj.Value());
          if (!aCand.IsSame(Fop) && !aCand.IsSame(Fv) && !aCand.IsSame(Fad))
          {
            aFadj = aCand;
            break;
          }
        }
        if (aFadj.IsNull())
        {
          return false;
        }

        TopoDS_Face aCandFadjFwd = aFadj;
        aCandFadjFwd.Orientation(TopAbs_FORWARD);
        double                    aEf = 0.0, aEl = 0.0;
        occ::handle<Geom2d_Curve> aCandHcAdj =
          BRep_Tool::CurveOnSurface(aCandFwd, aCandFadjFwd, aEf, aEl);
        if (aCandHcAdj.IsNull())
        {
          return false;
        }

        TopAbs_Orientation aCandOri = TopAbs_FORWARD;
        bool               aFoundE  = false;
        for (TopExp_Explorer aExAdj(aCandFadjFwd, TopAbs_EDGE); aExAdj.More(); aExAdj.Next())
        {
          if (aCandFwd.IsSame(aExAdj.Current()))
          {
            aCandOri = aExAdj.Current().Orientation();
            aFoundE  = true;
            break;
          }
        }
        if (!aFoundE)
        {
          return false;
        }

        aOutEdge         = theCandEdge;
        aOutEdgeFwd      = aCandFwd;
        aVsplit          = aCandVsplit;
        aUsplit          = aCandUsplit;
        aFadjFwd         = aCandFadjFwd;
        aHcAdj           = aCandHcAdj;
        aOriEoutInAdj    = aCandOri;
        aUendOnOutEdge   = theEndParamOnEdge;
        aFullEdgeOverlap = theIsFullEdge;
        if (!theIsFullEdge)
        {
          const TopAbs_Orientation aExpectedTrans =
            aVsplit.IsSame(aVf) ? TopAbs_FORWARD : TopAbs_REVERSED;
          CPopArc.SetArc(CPopArc.Tolerance(),
                         aOutEdge,
                         theEndParamOnEdge,
                         aExpectedTrans);
        }
        return true;
      };

      if (!CPopArc.IsVertex() && CPopArc.IsOnArc())
      {
        aHasOuterOverlap = aTryOuterOverlapEdge(CPopArc.Arc(), false, CPopArc.ParameterOnArc());
      }
      else if (CPopArc.IsVertex())
      {
        const TopoDS_Vertex& aEndVtx = CPopArc.Vertex();
        for (TopExp_Explorer aExOp(Fop, TopAbs_EDGE); aExOp.More() && !aHasOuterOverlap; aExOp.Next())
        {
          const TopoDS_Edge& aCandE = TopoDS::Edge(aExOp.Current());
          TopoDS_Vertex      aVa, aVb;
          TopExp::Vertices(aCandE, aVa, aVb);
          if (aEndVtx.IsSame(aVa) || aEndVtx.IsSame(aVb))
          {
            const TopoDS_Edge aCandFwd = TopoDS::Edge(aCandE.Oriented(TopAbs_FORWARD));
            const double      aParEnd  = BRep_Tool::Parameter(aEndVtx, aCandFwd);
            aHasOuterOverlap           = aTryOuterOverlapEdge(aCandE, true, aParEnd);
          }
        }
      }
    }

    if (intcouture)
    {

      // interference of curv1 and curv2 on Ishape
      Et = TopAbs::Reverse(TopAbs::Compose(OVtx, OArcprolv));
      ComputeCurve2d(curv1, Fop, c2d1);
      occ::handle<TopOpeBRepDS_SurfaceCurveInterference> InterFv =
        ChFi3d_FilCurveInDS(Icurv1, IShape, /*zob2dv*/ c2d1, Et);
      DStr.ChangeShapeInterferences(IShape).Append(InterFv);
      ComputeCurve2d(curv2, Fop, c2d2);
      InterFv = ChFi3d_FilCurveInDS(Icurv2, IShape, /*zob2dv*/ c2d2, Et);
      DStr.ChangeShapeInterferences(IShape).Append(InterFv);

      // limitation of the sewing edge
      int                                              Iarc = DStr.AddShape(edgecouture);
      occ::handle<TopOpeBRepDS_CurvePointInterference> Interfedge;
      TopAbs_Orientation                               ori;
      TopoDS_Vertex                                    Vdeb, Vfin;
      Vdeb = TopExp::FirstVertex(edgecouture);
      Vfin = TopExp::LastVertex(edgecouture);
      double pard, parf;
      pard = BRep_Tool::Parameter(Vdeb, edgecouture);
      parf = BRep_Tool::Parameter(Vfin, edgecouture);
      if (std::abs(par1 - pard) < std::abs(parf - par1))
      {
        ori = TopAbs_REVERSED;
      }
      else
      {
        ori = TopAbs_FORWARD;
      }
      Interfedge = ChFi3d_FilPointInDS(ori, Iarc, indpt, par1);
      DStr.ChangeShapeInterferences(Iarc).Append(Interfedge);

      //  interference of curv1 and curv2 on Iop
      int Iop = DStr.AddShape(Fop);
      Et      = TopAbs::Reverse(TopAbs::Compose(OVtx, OArcprolop));
      occ::handle<TopOpeBRepDS_SurfaceCurveInterference> Interfop;
      ComputeCurve2d(curv1, Fop, c2d1);
      Interfop = ChFi3d_FilCurveInDS(Icurv1, Iop, c2d1, Et);
      DStr.ChangeShapeInterferences(Iop).Append(Interfop);
      ComputeCurve2d(curv2, Fop, c2d2);
      Interfop = ChFi3d_FilCurveInDS(Icurv2, Iop, c2d2, Et);
      DStr.ChangeShapeInterferences(Iop).Append(Interfop);
      occ::handle<TopOpeBRepDS_CurvePointInterference> interfprol =
        ChFi3d_FilVertexInDS(TopAbs_FORWARD, Icurv1, IVtx, Udeb);
      DStr.ChangeCurveInterferences(Icurv1).Append(interfprol);
      interfprol = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv1, indpt, par2);
      DStr.ChangeCurveInterferences(Icurv1).Append(interfprol);
      int icc    = stripe->IndexPoint(isfirst, IFopArc);
      interfprol = ChFi3d_FilPointInDS(TopAbs_FORWARD, Icurv2, indpt, par2);
      DStr.ChangeCurveInterferences(Icurv2).Append(interfprol);
      interfprol = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv2, icc, Ufin);
      DStr.ChangeCurveInterferences(Icurv2).Append(interfprol);
    }
    else if (aHasOuterOverlap)
    {
      occ::handle<Geom_TrimmedCurve> aCurvIn = new Geom_TrimmedCurve(zob3d, Udeb, aUsplit);
      occ::handle<Geom_TrimmedCurve> aCurvOv = new Geom_TrimmedCurve(zob3d, aUsplit, Ufin);
      const int aIcurvIn = DStr.AddCurve(TopOpeBRepDS_Curve(aCurvIn, tolreached));
      const int aIcurvOv = DStr.AddCurve(TopOpeBRepDS_Curve(aCurvOv, tolreached));

      occ::handle<Geom2d_Curve> aC2dInV  = new Geom2d_TrimmedCurve(zob2dv, Udeb, aUsplit);
      occ::handle<Geom2d_Curve> aC2dOvV  = new Geom2d_TrimmedCurve(zob2dv, aUsplit, Ufin);
      occ::handle<Geom2d_Curve> aC2dInOp = new Geom2d_TrimmedCurve(zob2dop, Udeb, aUsplit);

      const double              aUsplitE = BRep_Tool::Parameter(aVsplit, aOutEdgeFwd);
      const gp_Pnt2d            aUVsplit = aHcAdj->Value(aUsplitE);
      const gp_Pnt2d            aUVend   = aHcAdj->Value(aUendOnOutEdge);
      occ::handle<Geom2d_Curve> aC2dOvAdj;
      double                    aTolAdj = tolapp3d;
      ChFi3d_ComputePCurv(aCurvOv,
                          aUVsplit,
                          aUVend,
                          aC2dOvAdj,
                          BRep_Tool::Surface(aFadjFwd),
                          aUsplit,
                          Ufin,
                          tolapp3d,
                          aTolAdj);
      DStr.ChangeCurve(aIcurvOv).Tolerance(std::max(DStr.Curve(aIcurvOv).Tolerance(), aTolAdj));

      const gp_Vec      aDzob = aCurvOv->DN(0.5 * (aUsplit + Ufin), 1);
      BRepAdaptor_Curve aBaEout(aOutEdgeFwd);
      const gp_Vec      aDeout = aBaEout.DN(0.5 * (aUsplitE + aUendOnOutEdge), 1);
      const TopAbs_Orientation aEtAdj =
        (aDzob.Dot(aDeout) > 0.0) ? aOriEoutInAdj : TopAbs::Reverse(aOriEoutInAdj);

      // Interference on Fv: both interior and overlapping segments
      const TopAbs_Orientation aEtV = TopAbs::Reverse(TopAbs::Compose(OVtx, OArcprolv));
      DStr.ChangeShapeInterferences(IShape).Append(
        ChFi3d_FilCurveInDS(aIcurvIn, IShape, aC2dInV, aEtV));
      DStr.ChangeShapeInterferences(IShape).Append(
        ChFi3d_FilCurveInDS(aIcurvOv, IShape, aC2dOvV, aEtV));

      // Interference on Fop: interior segment only
      const int                aIop  = DStr.AddShape(Fop);
      const TopAbs_Orientation aEtOp = TopAbs::Reverse(TopAbs::Compose(OVtx, OArcprolop));
      DStr.ChangeShapeInterferences(aIop).Append(
        ChFi3d_FilCurveInDS(aIcurvIn, aIop, aC2dInOp, aEtOp));

      // Interference on adjacent face: overlapping segment only
      const int aIadj = DStr.AddShape(aFadjFwd);
      DStr.ChangeShapeInterferences(aIadj).Append(
        ChFi3d_FilCurveInDS(aIcurvOv, aIadj, aC2dOvAdj, aEtAdj));

      // Curve point interferences
      const int aIVsplit = DStr.AddShape(aVsplit);
      const int aIcc     = stripe->IndexPoint(isfirst, IFopArc);
      DStr.ChangeCurveInterferences(aIcurvIn).Append(
        ChFi3d_FilVertexInDS(TopAbs_FORWARD, aIcurvIn, IVtx, Udeb));
      DStr.ChangeCurveInterferences(aIcurvIn).Append(
        ChFi3d_FilVertexInDS(TopAbs_REVERSED, aIcurvIn, aIVsplit, aUsplit));
      DStr.ChangeCurveInterferences(aIcurvOv).Append(
        ChFi3d_FilVertexInDS(TopAbs_FORWARD, aIcurvOv, aIVsplit, aUsplit));
      DStr.ChangeCurveInterferences(aIcurvOv).Append(
        ChFi3d_FilPointInDS(TopAbs_REVERSED, aIcurvOv, aIcc, Ufin, CPopArc.IsVertex()));

      if (aFullEdgeOverlap)
      {
        const int aIOutE = DStr.AddShape(aOutEdgeFwd);
        NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& aLIOut =
          DStr.ChangeShapeInterferences(aIOutE);
        for (TopExp_Explorer aExOv(aOutEdgeFwd, TopAbs_VERTEX); aExOv.More(); aExOv.Next())
        {
          const TopoDS_Vertex& aVv   = TopoDS::Vertex(aExOv.Current());
          const int            aIVv  = DStr.AddShape(aVv);
          const double         aParV = BRep_Tool::Parameter(aVv, aOutEdgeFwd);
          bool aAlreadyIn = false;
          for (NCollection_List<occ::handle<TopOpeBRepDS_Interference>>::Iterator aItLi(aLIOut);
               aItLi.More();
               aItLi.Next())
          {
            if (aItLi.Value()->GeometryType() == TopOpeBRepDS_VERTEX
                && aItLi.Value()->Geometry() == aIVv)
            {
              aAlreadyIn = true;
              break;
            }
          }
          if (!aAlreadyIn)
          {
            aLIOut.Append(
              ChFi3d_FilVertexInDS(TopAbs::Reverse(aVv.Orientation()), aIOutE, aIVv, aParV));
          }
        }
      }

      if (IFopArc == 1)
      {
        box1.Add(zob3d->Value(Ufin));
      }
      else
      {
        box2.Add(zob3d->Value(Ufin));
      }
    }
    else
    {
      TopOpeBRepDS_Curve Zob(zob3d, tolreached);
      int                IZob = DStr.AddCurve(Zob);
      Et = TopAbs::Reverse(TopAbs::Compose(OVtx, OArcprolv));
      occ::handle<TopOpeBRepDS_SurfaceCurveInterference> InterFv =
        ChFi3d_FilCurveInDS(IZob, IShape, zob2dv, Et);
      DStr.ChangeShapeInterferences(IShape).Append(InterFv);
      Et = TopAbs::Reverse(TopAbs::Compose(OVtx, OArcprolop));
      int                                                Iop = DStr.AddShape(Fop);
      occ::handle<TopOpeBRepDS_SurfaceCurveInterference> Interfop =
        ChFi3d_FilCurveInDS(IZob, Iop, zob2dop, Et);
      DStr.ChangeShapeInterferences(Iop).Append(Interfop);
      occ::handle<TopOpeBRepDS_CurvePointInterference> interfprol;
#ifdef VARIANT1
      interfprol = ChFi3d_FilVertexInDS(TopAbs_FORWARD, IZob, IVtx, Udeb);
#else
      {
        int IV2    = DStr.AddShape(V2); // VARIANT 2
        interfprol = ChFi3d_FilVertexInDS(TopAbs_FORWARD, IZob, IV2, Udeb);
      }
#endif
      DStr.ChangeCurveInterferences(IZob).Append(interfprol);
      int icc    = stripe->IndexPoint(isfirst, IFopArc);
      interfprol = ChFi3d_FilPointInDS(TopAbs_REVERSED, IZob, icc, Ufin, CPopArc.IsVertex());
      DStr.ChangeCurveInterferences(IZob).Append(interfprol);
#ifdef VARIANT1
      {
        if (IFopArc == 1)
        {
          box1.Add(zob3d->Value(Ufin));
        }
        else
        {
          box2.Add(zob3d->Value(Ufin));
        }
      }
#else
      {
        // cut off existing Arcprol
        int iArcprol = DStr.AddShape(Arcprol);
        interfprol   = ChFi3d_FilPointInDS(OVtx, iArcprol, icc, Udeb);
        DStr.ChangeShapeInterferences(Arcprol).Append(interfprol);
      }
#endif
    }
  }
  ChFi3d_EnlargeBox(DStr, stripe, Fd, box1, box2, isfirst);
  if (CV1.IsOnArc())
  {
    ChFi3d_EnlargeBox(CV1.Arc(), myEFMap(CV1.Arc()), CV1.ParameterOnArc(), box1);
  }
  if (CV2.IsOnArc())
  {
    ChFi3d_EnlargeBox(CV2.Arc(), myEFMap(CV2.Arc()), CV2.ParameterOnArc(), box2);
  }
  if (!CV1.IsVertex())
  {
    ChFi3d_SetPointTolerance(DStr, box1, stripe->IndexPoint(isfirst, 1));
  }
  if (!CV2.IsVertex())
  {
    ChFi3d_SetPointTolerance(DStr, box2, stripe->IndexPoint(isfirst, 2));
  }

#ifdef OCCT_DEBUG
  ChFi3d_ResultChron(ch, t_sameinter); // result perf condition if (same &&inter)
#endif
}

//=======================================================================
// function : cherche_face
// purpose  : find face F belonging to the map, different from faces
//           F1  F2 F3 and containing edge E
//=======================================================================

static void cherche_face(const NCollection_List<TopoDS_Shape>& map,
                         const TopoDS_Edge&                    E,
                         const TopoDS_Face&                    F1,
                         const TopoDS_Face&                    F2,
                         const TopoDS_Face&                    F3,
                         TopoDS_Face&                          F)
{
  TopoDS_Face                              Fcur;
  bool                                     trouve = false;
  NCollection_List<TopoDS_Shape>::Iterator It;
  int                                      ie;
  for (It.Initialize(map); It.More() && !trouve; It.Next())
  {
    Fcur = TopoDS::Face(It.Value());
    if (!Fcur.IsSame(F1) && !Fcur.IsSame(F2) && !Fcur.IsSame(F3))
    {
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapE;
      TopExp::MapShapes(Fcur, TopAbs_EDGE, MapE);
      for (ie = 1; ie <= MapE.Extent() && !trouve; ie++)
      {
        TopoDS_Shape aLocalShape = TopoDS_Shape(MapE(ie));
        if (E.IsSame(TopoDS::Edge(aLocalShape)))
        //            if (E.IsSame(TopoDS::Edge(TopoDS_Shape (MapE(ie)))))
        {
          F      = Fcur;
          trouve = true;
        }
      }
    }
  }
  if (F.IsNull())
  {
    throw Standard_ConstructionError("Failed to find face.");
  }
}

//=======================================================================
// function : cherche_edge1
// purpose  : find common edge between faces F1 and F2
//=======================================================================

static void cherche_edge1(const TopoDS_Face& F1, const TopoDS_Face& F2, TopoDS_Edge& Edge)
{
  int                                                           i, j;
  TopoDS_Edge                                                   Ecur1, Ecur2;
  bool                                                          trouve = false;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapE1, MapE2;
  TopExp::MapShapes(F1, TopAbs_EDGE, MapE1);
  TopExp::MapShapes(F2, TopAbs_EDGE, MapE2);
  for (i = 1; i <= MapE1.Extent() && !trouve; i++)
  {
    TopoDS_Shape aLocalShape = TopoDS_Shape(MapE1(i));
    Ecur1                    = TopoDS::Edge(aLocalShape);
    //	Ecur1=TopoDS::Edge(TopoDS_Shape (MapE1(i)));
    for (j = 1; j <= MapE2.Extent() && !trouve; j++)
    {
      aLocalShape = TopoDS_Shape(MapE2(j));
      Ecur2       = TopoDS::Edge(aLocalShape);
      //	      Ecur2=TopoDS::Edge(TopoDS_Shape (MapE2(j)));
      if (Ecur2.IsSame(Ecur1))
      {
        Edge   = Ecur1;
        trouve = true;
      }
    }
  }
  if (Edge.IsNull())
  {
    throw Standard_ConstructionError("Failed to find edge.");
  }
}

//=======================================================================
// function : containV
// purpose  : return true if vertex V belongs to F1
//=======================================================================

static bool containV(const TopoDS_Face& F1, const TopoDS_Vertex& V)
{
  int                                                           i;
  TopoDS_Vertex                                                 Vcur;
  bool                                                          trouve  = false;
  bool                                                          contain = false;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapV;
  TopExp::MapShapes(F1, TopAbs_VERTEX, MapV);
  for (i = 1; i <= MapV.Extent() && !trouve; i++)
  {
    TopoDS_Shape aLocalShape = TopoDS_Shape(MapV(i));
    Vcur                     = TopoDS::Vertex(aLocalShape);
    //	Vcur=TopoDS::Vertex(TopoDS_Shape (MapV(i)));
    if (Vcur.IsSame(V))
    {
      contain = true;
      trouve  = true;
    }
  }
  return contain;
}

//=======================================================================
// function : containE
// purpose  : return true if edge E belongs to F1
//=======================================================================

static bool containE(const TopoDS_Face& F1, const TopoDS_Edge& E)
{
  int                                                           i;
  TopoDS_Edge                                                   Ecur;
  bool                                                          trouve  = false;
  bool                                                          contain = false;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapE;
  TopExp::MapShapes(F1, TopAbs_EDGE, MapE);
  for (i = 1; i <= MapE.Extent() && !trouve; i++)
  {
    TopoDS_Shape aLocalShape = TopoDS_Shape(MapE(i));
    Ecur                     = TopoDS::Edge(aLocalShape);
    //	Ecur=TopoDS::Edge(TopoDS_Shape (MapE(i)));
    if (Ecur.IsSame(E))
    {
      contain = true;
      trouve  = true;
    }
  }
  return contain;
}

//=======================================================================
// function : IsShrink
// purpose  : check if U (if <isU>==True) or V of points of <PC> is within
//           <tol> from <Param>, check points between <Pf> and <Pl>
//=======================================================================

static bool IsShrink(const Geom2dAdaptor_Curve& PC,
                     const double               Pf,
                     const double               Pl,
                     const double               Param,
                     const bool                 isU,
                     const double               tol)
{
  switch (PC.GetType())
  {
    case GeomAbs_Line: {
      gp_Pnt2d P1 = PC.Value(Pf);
      gp_Pnt2d P2 = PC.Value(Pl);
      return std::abs(P1.Coord(isU ? 1 : 2) - Param) <= tol
             && std::abs(P2.Coord(isU ? 1 : 2) - Param) <= tol;
    }
    case GeomAbs_BezierCurve:
    case GeomAbs_BSplineCurve: {
      math_FunctionSample aSample(Pf, Pl, 10);
      int                 i;
      for (i = 1; i <= aSample.NbPoints(); i++)
      {
        gp_Pnt2d P = PC.Value(aSample.GetParameter(i));
        if (std::abs(P.Coord(isU ? 1 : 2) - Param) > tol)
        {
          return false;
        }
      }
      return true;
    }
    default:;
  }
  return false;
}

//=================================================================================================

void ChFi3d_Builder::PerformIntersectionAtEnd(const int Index)
{

  // intersection at end of fillet with at least two faces
  // process the following cases:
  // - top has n (n>3) adjacent edges
  // - top has 3 edges and fillet on one of edges touches
  //   more than one face

#ifdef OCCT_DEBUG
  OSD_Chronometer ch; // init perf
#endif

  TopOpeBRepDS_DataStructure&                            DStr = myDS->ChangeDS();
  const int                                              nn   = 15;
  NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator It;
  It.Initialize(myVDataMap(Index));
  occ::handle<ChFiDS_Stripe>                          stripe = It.Value();
  const occ::handle<ChFiDS_Spine>                     spine  = stripe->Spine();
  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& SeqFil =
    stripe->ChangeSetOfSurfData()->ChangeSequence();
  const TopoDS_Vertex& Vtx     = myVDataMap.FindKey(Index);
  int                  sens    = 0, num, num1;
  bool                 couture = false, isfirst;
  // int sense;
  TopoDS_Edge edgelibre1, edgelibre2, EdgeSpine;
  bool        bordlibre;
  // determine the number of faces and edges
  NCollection_Array1<TopoDS_Shape>         tabedg(0, nn);
  TopoDS_Face                              F1, F2;
  int                                      nface = ChFi3d_nbface(myVFMap(Vtx));
  NCollection_List<TopoDS_Shape>::Iterator ItF;
  int                                      nbarete;
  nbarete = ChFi3d_NbNotDegeneratedEdges(Vtx, myVEMap);
  ChFi3d_ChercheBordsLibres(myVEMap, Vtx, bordlibre, edgelibre1, edgelibre2);
  if (bordlibre)
  {
    nbarete = (nbarete - 2) / 2 + 2;
  }
  else
  {
    nbarete = nbarete / 2;
  }
  // it is determined if there is an edge of sewing and it face

  TopoDS_Face facecouture;
  TopoDS_Edge edgecouture;

  bool trouve = false;
  for (ItF.Initialize(myVFMap(Vtx)); ItF.More() && !couture; ItF.Next())
  {
    TopoDS_Face fcur = TopoDS::Face(ItF.Value());
    ChFi3d_CoutureOnVertex(fcur, Vtx, couture, edgecouture);
    if (couture)
    {
      facecouture = fcur;
    }
  }
  // it is determined if one of edges adjacent to the fillet is regular
  bool          reg1, reg2;
  TopoDS_Edge   Ecur, Eadj1, Eadj2;
  TopoDS_Face   Fga, Fdr;
  TopoDS_Vertex Vbid1;
  int           nbsurf, nbedge;
  reg1    = false;
  reg2    = false;
  nbsurf  = SeqFil.Length();
  nbedge  = spine->NbEdges();
  num     = ChFi3d_IndexOfSurfData(Vtx, stripe, sens);
  isfirst = (sens == 1);
  ChFiDS_State state;
  if (isfirst)
  {
    EdgeSpine = spine->Edges(1);
    num1      = num + 1;
    state     = spine->FirstStatus();
  }
  else
  {
    EdgeSpine = spine->Edges(nbedge);
    num1      = num - 1;
    state     = spine->LastStatus();
  }
  if (nbsurf != nbedge && nbsurf != 1)
  {
    ChFi3d_edge_common_faces(myEFMap(EdgeSpine), F1, F2);
    if (F1.IsSame(facecouture))
    {
      Eadj1 = edgecouture;
    }
    else
    {
      ChFi3d_cherche_element(Vtx, EdgeSpine, F1, Eadj1, Vbid1);
    }
    ChFi3d_edge_common_faces(myEFMap(Eadj1), Fga, Fdr);
    //  Modified by Sergey KHROMOV - Fri Dec 21 17:57:32 2001 Begin
    //  reg1=BRep_Tool::Continuity(Eadj1,Fga,Fdr)!=GeomAbs_C0;
    reg1 = ChFi3d::IsTangentFaces(Eadj1, Fga, Fdr);
    //  Modified by Sergey KHROMOV - Fri Dec 21 17:57:33 2001 End
    if (F2.IsSame(facecouture))
    {
      Eadj2 = edgecouture;
    }
    else
    {
      ChFi3d_cherche_element(Vtx, EdgeSpine, F2, Eadj2, Vbid1);
    }
    ChFi3d_edge_common_faces(myEFMap(Eadj2), Fga, Fdr);
    //  Modified by Sergey KHROMOV - Fri Dec 21 17:58:22 2001 Begin
    //  reg2=BRep_Tool::Continuity(Eadj2,Fga,Fdr)!=GeomAbs_C0;
    reg2 = ChFi3d::IsTangentFaces(Eadj2, Fga, Fdr);
    //  Modified by Sergey KHROMOV - Fri Dec 21 17:58:24 2001 End

    // two faces common to the edge are found
    if (reg1 || reg2)
    {
      bool               compoint1 = false;
      bool               compoint2 = false;
      ChFiDS_CommonPoint cp1, cp2;
      cp1 = SeqFil(num1)->ChangeVertex(isfirst, 1);
      cp2 = SeqFil(num1)->ChangeVertex(isfirst, 2);
      if (cp1.IsOnArc())
      {
        if (cp1.Arc().IsSame(Eadj1) || cp1.Arc().IsSame(Eadj2))
        {
          compoint1 = true;
        }
      }
      if (cp2.IsOnArc())
      {
        if (cp2.Arc().IsSame(Eadj1) || cp2.Arc().IsSame(Eadj2))
        {
          compoint2 = true;
        }
      }
      if (compoint1 && compoint2)
      {
        SeqFil.Remove(num);
        num = ChFi3d_IndexOfSurfData(Vtx, stripe, sens);
        if (isfirst)
        {
          num1 = num + 1;
        }
        else
        {
          num1 = num - 1;
        }
        reg1 = false;
        reg2 = false;
      }
    }
  }
  // there is only one face at end if FindFace is true and if the face
  // is not the face with sewing edge
  TopoDS_Face                  face;
  occ::handle<ChFiDS_SurfData> Fd        = SeqFil.ChangeValue(num);
  ChFiDS_CommonPoint&          CV1       = Fd->ChangeVertex(isfirst, 1);
  ChFiDS_CommonPoint&          CV2       = Fd->ChangeVertex(isfirst, 2);
  bool                         onecorner = false;
  if (FindFace(Vtx, CV1, CV2, face))
  {
    if (!couture)
    {
      onecorner = true;
    }
    else if (!face.IsSame(facecouture))
    {
      onecorner = true;
    }
  }
  if (onecorner)
  {
    if (ChFi3d_Builder::MoreSurfdata(Index))
    {
      ChFi3d_Builder::PerformMoreSurfdata(Index);
      return;
    }
  }
  if (!onecorner && (reg1 || reg2) && !couture && state != ChFiDS_OnSame)
  {
    PerformMoreThreeCorner(Index, 1);
    return;
  }
  occ::handle<GeomAdaptor_Surface> HGs = ChFi3d_BoundSurf(DStr, Fd, 1, 2);
  ChFiDS_FaceInterference          Fi1 = Fd->InterferenceOnS1();
  ChFiDS_FaceInterference          Fi2 = Fd->InterferenceOnS2();
  GeomAdaptor_Surface&             Gs  = *HGs;
  occ::handle<BRepAdaptor_Surface> HBs = new BRepAdaptor_Surface();
  BRepAdaptor_Surface&             Bs  = *HBs;
  occ::handle<Geom_Curve>          Cc;
  occ::handle<Geom2d_Curve>        Pc, Ps;
  double                           Ubid, Vbid;
  TopAbs_Orientation               orsurfdata;
  orsurfdata                             = Fd->Orientation();
  int                          IsurfPrev = 0, Isurf = Fd->Surf();
  occ::handle<ChFiDS_SurfData> SDprev;
  if (num1 > 0 && num1 <= SeqFil.Length())
  {
    SDprev    = SeqFil(num1);
    IsurfPrev = SDprev->Surf();
  }
  // calculate the orientation of curves at end

  double             tolpt = 1.e-4;
  double             tolreached;
  TopAbs_Orientation orcourbe, orface, orien;

  stripe->SetIndexPoint(ChFi3d_IndexPointInDS(CV1, DStr), isfirst, 1);
  stripe->SetIndexPoint(ChFi3d_IndexPointInDS(CV2, DStr), isfirst, 2);

  //  gp_Pnt p3d;
  //  gp_Pnt2d p2d;
  double             dist;
  int                Ishape1 = Fd->IndexOfS1();
  TopAbs_Orientation trafil1 = TopAbs_FORWARD;
  if (Ishape1 != 0)
  {
    if (Ishape1 > 0)
    {
      trafil1 = DStr.Shape(Ishape1).Orientation();
    }
#ifdef OCCT_DEBUG
    else
    {
      std::cout << "erreur" << std::endl;
    }
#endif
    trafil1 = TopAbs::Compose(trafil1, Fd->Orientation());

    trafil1 = TopAbs::Compose(TopAbs::Reverse(Fi1.Transition()), trafil1);
  }
#ifdef OCCT_DEBUG
  else
    std::cout << "erreur" << std::endl;
#endif
  // eap, Apr 22 2002, occ 293
  //   Fi1.PCurveOnFace()->D0(Fi1.LastParameter(),p2d);
  //   const occ::handle<Geom_Surface> Stemp =
  //     BRep_Tool::Surface(TopoDS::Face(DStr.Shape(Ishape1)));
  //   Stemp ->D0(p2d.X(),p2d.Y(),p3d);
  //   dist=p3d.Distance(CV1.Point());
  //   if (dist<tolpt) orcourbe=trafil1;
  //   else            orcourbe=TopAbs::Reverse(trafil1);
  if (!isfirst)
  {
    orcourbe = trafil1;
  }
  else
  {
    orcourbe = TopAbs::Reverse(trafil1);
  }

  // eap, Apr 22 2002, occ 293
  // variables to show OnSame situation
  bool isOnSame1, isOnSame2;
  // In OnSame situation, the case of degenerated FaceInterference curve
  // is probable when a corner cuts the ChFi3d earlier built on OnSame edge.
  // In such a case, chamfer face can partially shrink to a line and we need
  // to cut off that shrinked part
  // If <isOnSame1>, FaceInterference with F2 can be degenerated
  bool checkShrink, isShrink, isUShrink;
  isShrink = isUShrink = isOnSame1 = isOnSame2 = false;
  double   checkShrParam = 0., prevSDParam = 0.;
  gp_Pnt2d midP2d;
  int      midIpoint = 0;

  // find Fi1,Fi2 lengths used to extend ChFi surface
  // and by the way define necessity to check shrink
  gp_Pnt2d P2d1 = Fi1.PCurveOnSurf()->Value(Fi1.Parameter(isfirst));
  gp_Pnt2d P2d2 = Fi1.PCurveOnSurf()->Value(Fi1.Parameter(!isfirst));
  gp_Pnt   aP1, aP2;
  HGs->D0(P2d1.X(), P2d1.Y(), aP1);
  HGs->D0(P2d2.X(), P2d2.Y(), aP2);
  double Fi1Length = aP1.Distance(aP2);
  //  double eps = Precision::Confusion();
  checkShrink = (Fi1Length <= Precision::Confusion());

  gp_Pnt2d P2d3 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(isfirst));
  gp_Pnt2d P2d4 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(!isfirst));
  HGs->D0(P2d3.X(), P2d3.Y(), aP1);
  HGs->D0(P2d4.X(), P2d4.Y(), aP2);
  double Fi2Length = aP1.Distance(aP2);
  checkShrink      = checkShrink || (Fi2Length <= Precision::Confusion());

  if (checkShrink)
  {
    if (std::abs(P2d2.Y() - P2d4.Y()) <= Precision::PConfusion())
    {
      isUShrink     = false;
      checkShrParam = P2d2.Y();
    }
    else if (std::abs(P2d2.X() - P2d4.X()) <= Precision::PConfusion())
    {
      isUShrink     = true;
      checkShrParam = P2d2.X();
    }
    else
    {
      checkShrink = false;
    }
  }

  /***********************************************************************/
  //  find faces intersecting with the fillet and edges limiting intersections
  //  nbface is the nb of faces intersected, Face[i] contains the faces
  //  to intersect (i=0.. nbface-1). Edge[i] contains edges limiting
  //  the intersections (i=0 ..nbface)
  /**********************************************************************/

  int                                      nb = 1, nbface;
  TopoDS_Edge                              E1, E2, Edge[nn], E, Ei, edgesau;
  TopoDS_Face                              facesau;
  bool                                     oneintersection1 = false;
  bool                                     oneintersection2 = false;
  TopoDS_Face                              Face[nn], F, F3;
  TopoDS_Vertex                            V1, V2, V, Vfin;
  bool                                     findonf1 = false, findonf2 = false;
  NCollection_List<TopoDS_Shape>::Iterator It3;
  F1 = TopoDS::Face(DStr.Shape(Fd->IndexOfS1()));
  F2 = TopoDS::Face(DStr.Shape(Fd->IndexOfS2()));
  F3 = F1;
  if (couture || bordlibre)
  {
    nface = nface + 1;
  }
  if (nface == 3)
  {
    nbface = 2;
  }
  else
  {
    nbface = nface - 2;
  }
  if (!CV1.IsOnArc() || !CV2.IsOnArc())
  {
    PerformMoreThreeCorner(Index, 1);
    return;
  }

  Edge[0]      = CV1.Arc();
  Edge[nbface] = CV2.Arc();
  tabedg.SetValue(0, Edge[0]);
  tabedg.SetValue(nbface, Edge[nbface]);
  // processing of a fillet arriving on a vertex
  // edge contained in CV.Arc is not inevitably good
  // the edge concerned by the intersection is found

  double dist1, dist2;
  if (CV1.IsVertex())
  {
    trouve               = false;
    /*TopoDS_Vertex */ V = CV1.Vertex();
    for (It3.Initialize(myVEMap(V)); It3.More() && !trouve; It3.Next())
    {
      E = TopoDS::Edge(It3.Value());
      if (!E.IsSame(Edge[0]) && (containE(F1, E)))
      {
        trouve = true;
      }
    }
    TopoDS_Vertex Vt, V3, V4;
    V1 = TopExp::FirstVertex(Edge[0]);
    V2 = TopExp::LastVertex(Edge[0]);
    if (V.IsSame(V1))
    {
      Vt = V2;
    }
    else
    {
      Vt = V1;
    }
    dist1 = (BRep_Tool::Pnt(Vt)).Distance(BRep_Tool::Pnt(Vtx));
    V3    = TopExp::FirstVertex(E);
    V4    = TopExp::LastVertex(E);
    if (V.IsSame(V3))
    {
      Vt = V4;
    }
    else
    {
      Vt = V3;
    }
    dist2 = (BRep_Tool::Pnt(Vt)).Distance(BRep_Tool::Pnt(Vtx));
    if (dist2 < dist1)
    {
      Edge[0] = E;
      TopAbs_Orientation ori;
      if (V2.IsSame(V3) || V1.IsSame(V4))
      {
        ori = CV1.TransitionOnArc();
      }
      else
      {
        ori = TopAbs::Reverse(CV1.TransitionOnArc());
      }
      double par = BRep_Tool::Parameter(V, Edge[0]);
      double tol = CV1.Tolerance();
      CV1.SetArc(tol, Edge[0], par, ori);
    }
  }

  if (CV2.IsVertex())
  {
    trouve              = false;
    /*TopoDS_Vertex*/ V = CV2.Vertex();
    for (It3.Initialize(myVEMap(V)); It3.More() && !trouve; It3.Next())
    {
      E = TopoDS::Edge(It3.Value());
      if (!E.IsSame(Edge[2]) && (containE(F2, E)))
      {
        trouve = true;
      }
    }
    TopoDS_Vertex Vt, V3, V4;
    V1 = TopExp::FirstVertex(Edge[2]);
    V2 = TopExp::LastVertex(Edge[2]);
    if (V.IsSame(V1))
    {
      Vt = V2;
    }
    else
    {
      Vt = V1;
    }
    dist1 = (BRep_Tool::Pnt(Vt)).Distance(BRep_Tool::Pnt(Vtx));
    V3    = TopExp::FirstVertex(E);
    V4    = TopExp::LastVertex(E);
    if (V.IsSame(V3))
    {
      Vt = V4;
    }
    else
    {
      Vt = V3;
    }
    dist2 = (BRep_Tool::Pnt(Vt)).Distance(BRep_Tool::Pnt(Vtx));
    if (dist2 < dist1)
    {
      Edge[2] = E;
      TopAbs_Orientation ori;
      if (V2.IsSame(V3) || V1.IsSame(V4))
      {
        ori = CV2.TransitionOnArc();
      }
      else
      {
        ori = TopAbs::Reverse(CV2.TransitionOnArc());
      }
      double par = BRep_Tool::Parameter(V, Edge[2]);
      double tol = CV2.Tolerance();
      CV2.SetArc(tol, Edge[2], par, ori);
    }
  }
  if (!onecorner)
  {
    // If there is a regular edge, the faces adjacent to it
    // are not in Fd->IndexOfS1 or Fd->IndexOfS2

    //     TopoDS_Face Find1 ,Find2;
    //     if (isfirst)
    //       edge=stripe->Spine()->Edges(1);
    //     else  edge=stripe->Spine()->Edges(stripe->Spine()->NbEdges());
    //     It3.Initialize(myEFMap(edge));
    //     Find1=TopoDS::Face(It3.Value());
    //     trouve=false;
    //     for (It3.Initialize(myEFMap(edge));It3.More()&&!trouve;It3.Next()) {
    //       F=TopoDS::Face (It3.Value());
    //       if (!F.IsSame(Find1)) {
    // 	Find2=F;trouve=true;
    //       }
    //     }

    // if nface =3 there is a top with 3 edges and a fillet
    // and their common points are on different faces
    // otherwise there is a case when a top has more than 3 edges

    if (nface == 3)
    {
      if (CV1.IsVertex())
      {
        findonf1 = true;
      }
      if (CV2.IsVertex())
      {
        findonf2 = true;
      }
      if (!findonf1)
      {
        NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapV;
        TopExp::MapShapes(Edge[0], TopAbs_VERTEX, MapV);
        if (MapV.Extent() == 2)
        {
          if (!MapV(1).IsSame(Vtx) && !MapV(2).IsSame(Vtx))
          {
            findonf1 = true;
          }
        }
      }
      if (!findonf2)
      {
        NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapV;
        TopExp::MapShapes(Edge[2], TopAbs_VERTEX, MapV);
        if (MapV.Extent() == 2)
        {
          if (!MapV(1).IsSame(Vtx) && !MapV(2).IsSame(Vtx))
          {
            findonf2 = true;
          }
        }
      }

      // detect and process OnSame situatuation
      if (state == ChFiDS_OnSame)
      {
        TopoDS_Edge threeE[3];
        ChFi3d_cherche_element(Vtx, EdgeSpine, F1, threeE[0], V2);
        ChFi3d_cherche_element(Vtx, EdgeSpine, F2, threeE[1], V2);
        threeE[2] = EdgeSpine;
        if (ChFi3d_EdgeState(threeE, myEFMap) == ChFiDS_OnSame)
        {
          isOnSame1 = true;
          nb        = 1;
          Edge[0]   = threeE[0];
          ChFi3d_cherche_face1(myEFMap(Edge[0]), F1, Face[0]);
          if (findonf2)
          {
            findonf1 = true; // not to look for Face[0] again
          }
          else
          {
            Edge[1] = CV2.Arc();
          }
        }
        else
        {
          isOnSame2 = true;
        }
      }

      // findonf1 findonf2 show if F1 and/or F2 are adjacent
      // to many faces at end
      // the faces at end and intersected edges are found

      if (findonf1 && !isOnSame1)
      {
        if (CV1.TransitionOnArc() == TopAbs_FORWARD)
        {
          V1 = TopExp::FirstVertex(CV1.Arc());
        }
        else
        {
          V1 = TopExp::LastVertex(CV1.Arc());
        }
        ChFi3d_cherche_face1(myEFMap(CV1.Arc()), F1, Face[0]);
        nb = 1;
        Ei = Edge[0];
        while (!V1.IsSame(Vtx))
        {
          ChFi3d_cherche_element(V1, Ei, F1, E, V2);
          V1 = V2;
          Ei = E;
          ChFi3d_cherche_face1(myEFMap(E), F1, Face[nb]);
          cherche_edge1(Face[nb - 1], Face[nb], Edge[nb]);
          nb++;
          if (nb >= nn)
          {
            throw Standard_Failure("IntersectionAtEnd : the max number of faces reached");
          }
        }
        if (!findonf2)
        {
          Edge[nb] = CV2.Arc();
        }
      }
      if (findonf2 && !isOnSame2)
      {
        if (!findonf1)
        {
          nb = 1;
        }
        V1 = Vtx;
        if (CV2.TransitionOnArc() == TopAbs_FORWARD)
        {
          Vfin = TopExp::LastVertex(CV2.Arc());
        }
        else
        {
          Vfin = TopExp::FirstVertex(CV2.Arc());
        }
        if (!findonf1)
        {
          ChFi3d_cherche_face1(myEFMap(CV1.Arc()), F1, Face[nb - 1]);
        }
        ChFi3d_cherche_element(V1, EdgeSpine, F2, E, V2);
        Ei = E;
        V1 = V2;
        while (!V1.IsSame(Vfin))
        {
          ChFi3d_cherche_element(V1, Ei, F2, E, V2);
          Ei = E;
          V1 = V2;
          ChFi3d_cherche_face1(myEFMap(E), F2, Face[nb]);
          cherche_edge1(Face[nb - 1], Face[nb], Edge[nb]);
          nb++;
          if (nb >= nn)
          {
            throw Standard_Failure("IntersectionAtEnd : the max number of faces reached");
          }
        }
        Edge[nb] = CV2.Arc();
      }
      if (isOnSame2)
      {
        cherche_edge1(Face[nb - 1], F2, Edge[nb]);
        Face[nb] = F2;
      }

      nbface = nb;
    }

    else
    {

      //  this is the case when a top has more than three edges
      //  the faces and edges concerned are found
      bool /*trouve,*/ possible1, possible2;
      trouve = possible1 = possible2 = false;
      TopExp_Explorer ex;
      nb = 0;
      for (ex.Init(CV1.Arc(), TopAbs_VERTEX); ex.More(); ex.Next())
      {
        if (Vtx.IsSame(ex.Current()))
        {
          possible1 = true;
        }
      }
      for (ex.Init(CV2.Arc(), TopAbs_VERTEX); ex.More(); ex.Next())
      {
        if (Vtx.IsSame(ex.Current()))
        {
          possible2 = true;
        }
      }
      if ((possible1 && possible2) || (!possible1 && !possible2) || (nbarete > 4))
      {
        while (!trouve)
        {
          nb++;
          if (nb >= nn)
          {
            throw Standard_Failure("IntersectionAtEnd : the max number of faces reached");
          }
          if (nb != 1)
          {
            F3 = Face[nb - 2];
          }
          Face[nb - 1] = F3;
          if (CV1.Arc().IsSame(edgelibre1))
          {
            cherche_face(myVFMap(Vtx), edgelibre2, F1, F2, F3, Face[nb - 1]);
          }
          else if (CV1.Arc().IsSame(edgelibre2))
          {
            cherche_face(myVFMap(Vtx), edgelibre1, F1, F2, F3, Face[nb - 1]);
          }
          else
          {
            cherche_face(myVFMap(Vtx), Edge[nb - 1], F1, F2, F3, Face[nb - 1]);
          }
          ChFi3d_cherche_edge(Vtx, tabedg, Face[nb - 1], Edge[nb], V);
          tabedg.SetValue(nb, Edge[nb]);
          if (Edge[nb].IsSame(CV2.Arc()))
          {
            trouve = true;
          }
        }
        nbface = nb;
      }
      else
      {
        IntersectMoreCorner(Index);
        return;
      }
      if (nbarete == 4)
      {
        // if two consecutive edges are G1 there is only one face of intersection
        double        ang1 = 0.0;
        TopoDS_Vertex Vcom;
        trouve = false;
        ChFi3d_cherche_vertex(Edge[0], Edge[1], Vcom, trouve);
        if (Vcom.IsSame(Vtx))
        {
          ang1 = ChFi3d_AngleEdge(Vtx, Edge[0], Edge[1]);
        }
        if (std::abs(ang1 - M_PI) < 0.01)
        {
          oneintersection1 = true;
          facesau          = Face[0];
          edgesau          = Edge[1];
          Face[0]          = Face[1];
          Edge[1]          = Edge[2];
          nbface           = 1;
        }

        if (!oneintersection1)
        {
          trouve = false;
          ChFi3d_cherche_vertex(Edge[1], Edge[2], Vcom, trouve);
          if (Vcom.IsSame(Vtx))
          {
            ang1 = ChFi3d_AngleEdge(Vtx, Edge[1], Edge[2]);
          }
          if (std::abs(ang1 - M_PI) < 0.01)
          {
            oneintersection2 = true;
            facesau          = Face[1];
            edgesau          = Edge[1];
            Edge[1]          = Edge[2];
            nbface           = 1;
          }
        }
      }
      else if (nbarete == 5)
      {
        // pro15368
        //  Modified by Sergey KHROMOV - Fri Dec 21 18:07:43 2001 End
        bool isTangent0 = ChFi3d::IsTangentFaces(Edge[0], F1, Face[0]);
        bool isTangent1 = ChFi3d::IsTangentFaces(Edge[1], Face[0], Face[1]);
        bool isTangent2 = ChFi3d::IsTangentFaces(Edge[2], Face[1], Face[2]);
        if ((isTangent0 || isTangent2) && isTangent1)
        {
          //         GeomAbs_Shape cont0,cont1,cont2;
          //         cont0=BRep_Tool::Continuity(Edge[0],F1,Face[0]);
          //         cont1=BRep_Tool::Continuity(Edge[1],Face[0],Face[1]);
          //         cont2=BRep_Tool::Continuity(Edge[2],Face[1],Face[2]);
          //         if ((cont0!=GeomAbs_C0 || cont2!=GeomAbs_C0) && cont1!=GeomAbs_C0) {
          //  Modified by Sergey KHROMOV - Fri Dec 21 18:07:49 2001 Begin
          facesau          = Face[0];
          edgesau          = Edge[0];
          nbface           = 1;
          Edge[1]          = Edge[3];
          Face[0]          = Face[2];
          oneintersection1 = true;
        }
      }
    }
  }
  else
  {
    nbface  = 1;
    Face[0] = face;
    Edge[1] = Edge[2];
  }

  NCollection_Array1<double> Pardeb(1, 4), Parfin(1, 4);
  gp_Pnt2d                   pfil1, pfac1, pfil2, pfac2, pint, pfildeb;
  occ::handle<Geom2d_Curve>  Hc1, Hc2;
  IntCurveSurface_HInter     inters;
  int                        proledge[nn], prolface[nn + 1]; // last prolface[nn] is for Fd
  int                        shrink[nn];
  TopoDS_Face                faceprol[nn];
  int                        indcurve[nn], indpoint2 = 0, indpoint1 = 0;
  occ::handle<TopOpeBRepDS_CurvePointInterference>   Interfp1, Interfp2, Interfedge[nn];
  occ::handle<TopOpeBRepDS_SurfaceCurveInterference> Interfc, InterfPC[nn], InterfPS[nn];
  double                                             u2, v2, p1, p2, paredge1;
  double                                             paredge2 = 0., tolex = 1.e-4;
  bool                                               extend = false;
  occ::handle<Geom_Surface>                          Sfacemoins1, Sface;
  /***************************************************************************/
  // calculate intersection of the fillet and each face
  // and storage in the DS
  /***************************************************************************/
  for (nb = 1; nb <= nbface; nb++)
  {
    prolface[nb - 1] = 0;
    proledge[nb - 1] = 0;
    shrink[nb - 1]   = 0;
  }
  proledge[nbface] = 0;
  prolface[nn]     = 0;
  if (oneintersection1 || oneintersection2)
  {
    faceprol[1] = facesau;
  }
  if (!isOnSame1 && !isOnSame2)
  {
    checkShrink = false;
  }
  // in OnSame situation we need intersect Fd with Edge[0] or Edge[nbface] as well
  if (isOnSame1)
  {
    nb = 0;
  }
  else
  {
    nb = 1;
  }
  bool intersOnSameFailed = false;

  for (; nb <= nbface; nb++)
  {
    extend = false;
    E2     = Edge[nb];
    if (!nb)
    {
      F = F1;
    }
    else
    {
      F = Face[nb - 1];
      if (!prolface[nb - 1])
      {
        faceprol[nb - 1] = F;
      }
    }

    if (F.IsNull())
    {
      throw Standard_NullObject("IntersectionAtEnd : Trying to intersect with NULL face");
    }

    Sfacemoins1 = BRep_Tool::Surface(F);
    occ::handle<Geom_Curve>   cint;
    occ::handle<Geom2d_Curve> C2dint1, C2dint2, cface, cfacemoins1;

    ///////////////////////////////////////////////////////
    // determine intersections of edges and the fillet
    // to find limitations of intersections face - fillet
    ///////////////////////////////////////////////////////

    if (nb == 1)
    {
      Hc1 = BRep_Tool::CurveOnSurface(Edge[0], Face[0], Ubid, Ubid);
      if (isOnSame1)
      {
        // update interference param on Fi1 and point of CV1
        if (prolface[0])
        {
          Bs.Initialize(faceprol[0], false);
        }
        else
        {
          Bs.Initialize(Face[0], false);
        }
        const occ::handle<Geom_Curve>& c3df = DStr.Curve(Fi1.LineIndex()).Curve();
        double                         Ufi  = Fi2.Parameter(isfirst);
        ChFiDS_FaceInterference&       Fi   = Fd->ChangeInterferenceOnS1();
        if (!IntersUpdateOnSame(HGs,
                                HBs,
                                c3df,
                                F1,
                                Face[0],
                                Edge[0],
                                Vtx,
                                isfirst,
                                10 * tolapp3d, // in
                                Fi,
                                CV1,
                                pfac1,
                                Ufi))
        { // out
          throw Standard_Failure("IntersectionAtEnd: pb intersection Face - Fi");
        }
        Fi1 = Fi;
        if (intersOnSameFailed)
        { // probable at fillet building
          // look for paredge2
          Geom2dAPI_ProjectPointOnCurve proj;
          if (C2dint2.IsNull())
          {
            proj.Init(pfac1, Hc1);
          }
          else
          {
            proj.Init(pfac1, C2dint2);
          }
          paredge2 = proj.LowerDistanceParameter();
        }
        // update stripe point
        TopOpeBRepDS_Point tpoint(CV1.Point(), tolapp3d);
        indpoint1 = DStr.AddPoint(tpoint);
        stripe->SetIndexPoint(indpoint1, isfirst, 1);
        // reset arc of CV1
        TopoDS_Vertex vert1, vert2;
        TopExp::Vertices(Edge[0], vert1, vert2);
        TopAbs_Orientation arcOri = Vtx.IsSame(vert1) ? TopAbs_FORWARD : TopAbs_REVERSED;
        CV1.SetArc(tolapp3d, Edge[0], paredge2, arcOri);
      }
      else
      {
        if (Hc1.IsNull())
        {
          // curve 2d not found. Sfacemoins1 is extended and projection is done there
          // CV1.Point ()
          ChFi3d_ExtendSurface(Sfacemoins1, prolface[0]);
          if (prolface[0])
          {
            extend = true;
            BRep_Builder BRE;
            double       tol = BRep_Tool::Tolerance(F);
            BRE.MakeFace(faceprol[0], Sfacemoins1, F.Location(), tol);
            if (!isOnSame1)
            {
              GeomAdaptor_Surface Asurf;
              Asurf.Load(Sfacemoins1);
              Extrema_ExtPS ext(CV1.Point(), Asurf, tol, tol, Extrema_ExtFlag_MIN);
              double        uc1, vc1;
              if (ext.IsDone())
              {
                ext.Point(1).Parameter(uc1, vc1);
                pfac1.SetX(uc1);
                pfac1.SetY(vc1);
              }
            }
          }
        }
        else
        {
          pfac1 = Hc1->Value(CV1.ParameterOnArc());
        }
      }
      paredge1 = CV1.ParameterOnArc();
      if (Fi1.LineIndex() != 0)
      {
        pfil1 = Fi1.PCurveOnSurf()->Value(Fi1.Parameter(isfirst));
      }
      else
      {
        pfil1 = Fi1.PCurveOnSurf()->Value(Fi1.Parameter(!isfirst));
      }
      pfildeb = pfil1;
    }
    else
    {
      pfil1    = pfil2;
      paredge1 = paredge2;
      pfac1    = pint;
    }

    if (nb != nbface || isOnSame2)
    {
      int nbp;

      occ::handle<Geom_Curve> C;
      C                                    = BRep_Tool::Curve(E2, Ubid, Vbid);
      occ::handle<Geom_TrimmedCurve> Ctrim = new Geom_TrimmedCurve(C, Ubid, Vbid);
      double                         Utrim, Vtrim;
      Utrim = Ctrim->BasisCurve()->FirstParameter();
      Vtrim = Ctrim->BasisCurve()->LastParameter();
      if (Ctrim->IsPeriodic())
      {
        if (Ubid > Ctrim->Period())
        {
          Ubid = (Utrim + Vtrim) / 2;
          Vbid = Vtrim;
        }
        else
        {
          Ubid = Utrim;
          Vbid = (Utrim + Vtrim) / 2;
        }
      }
      else
      {
        Ubid = Utrim;
        Vbid = Vtrim;
      }
      occ::handle<GeomAdaptor_Curve> HC  = new GeomAdaptor_Curve(C, Ubid, Vbid);
      GeomAdaptor_Curve&             Cad = *HC;
      inters.Perform(HC, HGs);
      if (!prolface[nn] && (!inters.IsDone() || (inters.NbPoints() == 0)))
      {
        // extend surface of conge
        occ::handle<Geom_BoundedSurface> S1 =
          occ::down_cast<Geom_BoundedSurface>(DStr.Surface(Fd->Surf()).Surface());
        if (!S1.IsNull())
        {
          double length = 0.5 * std::max(Fi1Length, Fi2Length);
          GeomLib::ExtendSurfByLength(S1, length, 1, false, !isfirst);
          prolface[nn] = 1;
          if (!stripe->IsInDS(!isfirst))
          {
            Gs.Load(S1);
            inters.Perform(HC, HGs);
            if (inters.IsDone() && inters.NbPoints() != 0)
            {
              Fd->ChangeSurf(
                DStr.AddSurface(TopOpeBRepDS_Surface(S1, DStr.ChangeSurface(Isurf).Tolerance())));
              // update history
              if (myEVIMap.IsBound(EdgeSpine))
              {
                NCollection_List<int>::Iterator itl(myEVIMap.ChangeFind(EdgeSpine));
                for (; itl.More(); itl.Next())
                {
                  if (itl.Value() == Isurf)
                  {
                    myEVIMap.ChangeFind(EdgeSpine).Remove(itl);
                    break;
                  }
                }
                myEVIMap.ChangeFind(EdgeSpine).Append(Fd->Surf());
              }
              else
              {
                NCollection_List<int> IndexList;
                IndexList.Append(Fd->Surf());
                myEVIMap.Bind(EdgeSpine, IndexList);
              }
              ////////////////
              Isurf = Fd->Surf();
            }
          }
        }
      }
      if (!inters.IsDone() || (inters.NbPoints() == 0))
      {
        occ::handle<Geom_BSplineCurve> cd  = occ::down_cast<Geom_BSplineCurve>(C);
        occ::handle<Geom_BezierCurve>  cd1 = occ::down_cast<Geom_BezierCurve>(C);
        if (!cd.IsNull() || !cd1.IsNull())
        {
          BRep_Builder BRE;
          Sface = BRep_Tool::Surface(Face[nb]);
          ChFi3d_ExtendSurface(Sface, prolface[nb]);
          double tol = BRep_Tool::Tolerance(F);
          BRE.MakeFace(faceprol[nb], Sface, Face[nb].Location(), tol);
          if (nb && !prolface[nb - 1])
          {
            ChFi3d_ExtendSurface(Sfacemoins1, prolface[nb - 1]);
            if (prolface[nb - 1])
            {
              tol = BRep_Tool::Tolerance(F);
              BRE.MakeFace(faceprol[nb - 1], Sfacemoins1, F.Location(), tol);
            }
          }
          else
          {
            int prol = 0;
            ChFi3d_ExtendSurface(Sfacemoins1, prol);
          }
          GeomInt_IntSS InterSS(Sfacemoins1, Sface, 1.e-7, true, true, true);
          if (InterSS.IsDone())
          {
            trouve = false;
            for (int i = 1; i <= InterSS.NbLines() && !trouve; i++)
            {
              extend  = true;
              cint    = InterSS.Line(i);
              C2dint1 = InterSS.LineOnS1(i);
              C2dint2 = InterSS.LineOnS2(i);
              Cad.Load(cint);
              inters.Perform(HC, HGs);
              trouve = inters.IsDone() && inters.NbPoints() != 0;
              // eap occ293, eval tolex on finally trimmed curves
              //               occ::handle<GeomAdaptor_Surface> H1=new
              //               GeomAdaptor_Surface(Sfacemoins1); occ::handle<GeomAdaptor_Surface>
              //               H2=new GeomAdaptor_Surface(Sface);
              //              tolex=ChFi3d_EvalTolReached(H1,C2dint1,H2,C2dint2,cint);
              tolex = InterSS.TolReached3d();
            }
          }
        }
      }
      if (inters.IsDone())
      {
        nbp = inters.NbPoints();
        if (nbp == 0)
        {
          if (nb == 0 || nb == nbface)
          {
            intersOnSameFailed = true;
          }
          else
          {
            PerformMoreThreeCorner(Index, 1);
            return;
          }
        }
        else
        {
          gp_Pnt P       = BRep_Tool::Pnt(Vtx);
          double distmin = P.Distance(inters.Point(1).Pnt());
          nbp            = 1;
          for (int i = 2; i <= inters.NbPoints(); i++)
          {
            dist = P.Distance(inters.Point(i).Pnt());
            if (dist < distmin)
            {
              distmin = dist;
              nbp     = i;
            }
          }
          gp_Pnt2d pt2d(inters.Point(nbp).U(), inters.Point(nbp).V());
          pfil2    = pt2d;
          paredge2 = inters.Point(nbp).W();
          if (!extend)
          {
            cfacemoins1 = BRep_Tool::CurveOnSurface(E2, F, u2, v2);
            if (cfacemoins1.IsNull())
            {
              throw Standard_ConstructionError("Failed to get p-curve of edge");
            }
            cface = BRep_Tool::CurveOnSurface(E2, Face[nb], u2, v2);
            if (cface.IsNull())
            {
              throw Standard_ConstructionError("Failed to get p-curve of edge");
            }
            cfacemoins1->D0(paredge2, pfac2);
            cface->D0(paredge2, pint);
          }
          else if (C2dint1.IsNull() || C2dint2.IsNull())
          {
            throw Standard_ConstructionError("Failed to get p-curve of edge");
          }
          else
          {
            C2dint1->D0(paredge2, pfac2);
            C2dint2->D0(paredge2, pint);
          }
        }
      }
      else
      {
        throw Standard_Failure("IntersectionAtEnd: pb intersection Face cb");
      }
    }
    else
    {
      Hc2 = BRep_Tool::CurveOnSurface(E2, Face[nbface - 1], Ubid, Ubid);
      if (Hc2.IsNull())
      {
        // curve 2d is not found,  Sfacemoins1 is extended CV2.Point() is projected there

        ChFi3d_ExtendSurface(Sfacemoins1, prolface[0]);
        if (prolface[0])
        {
          BRep_Builder BRE;
          extend     = true;
          double tol = BRep_Tool::Tolerance(F);
          BRE.MakeFace(faceprol[nb - 1], Sfacemoins1, F.Location(), tol);
          GeomAdaptor_Surface Asurf;
          Asurf.Load(Sfacemoins1);
          Extrema_ExtPS ext(CV2.Point(), Asurf, tol, tol, Extrema_ExtFlag_MIN);
          double        uc2, vc2;
          if (ext.IsDone())
          {
            ext.Point(1).Parameter(uc2, vc2);
            pfac2.SetX(uc2);
            pfac2.SetY(vc2);
          }
        }
      }
      else
      {
        pfac2 = Hc2->Value(CV2.ParameterOnArc());
      }
      paredge2 = CV2.ParameterOnArc();
      if (Fi2.LineIndex() != 0)
      {
        pfil2 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(isfirst));
      }
      else
      {
        pfil2 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(!isfirst));
      }
    }
    if (!nb)
    {
      continue; // found paredge1 on Edge[0] in OnSame situation on F1
    }

    if (nb == nbface && isOnSame2)
    {
      // update interference param on Fi2 and point of CV2
      if (prolface[nb - 1])
      {
        Bs.Initialize(faceprol[nb - 1]);
      }
      else
      {
        Bs.Initialize(Face[nb - 1]);
      }
      const occ::handle<Geom_Curve>& c3df = DStr.Curve(Fi2.LineIndex()).Curve();
      double                         Ufi  = Fi1.Parameter(isfirst);
      ChFiDS_FaceInterference&       Fi   = Fd->ChangeInterferenceOnS2();
      if (!IntersUpdateOnSame(HGs,
                              HBs,
                              c3df,
                              F2,
                              F,
                              Edge[nb],
                              Vtx,
                              isfirst,
                              10 * tolapp3d, // in
                              Fi,
                              CV2,
                              pfac2,
                              Ufi))
      { // out
        throw Standard_Failure("IntersectionAtEnd: pb intersection Face - Fi");
      }
      Fi2 = Fi;
      if (intersOnSameFailed)
      { // probable at fillet building
        // look for paredge2
        Geom2dAPI_ProjectPointOnCurve proj;
        if (extend)
        {
          proj.Init(pfac2, C2dint2);
        }
        else
        {
          proj.Init(pfac2, BRep_Tool::CurveOnSurface(E2, Face[nbface - 1], Ubid, Ubid));
        }
        paredge2 = proj.LowerDistanceParameter();
      }
      // update stripe point
      TopOpeBRepDS_Point tpoint(CV2.Point(), tolapp3d);
      indpoint2 = DStr.AddPoint(tpoint);
      stripe->SetIndexPoint(indpoint2, isfirst, 2);
      // reset arc of CV2
      TopoDS_Vertex vert1, vert2;
      TopExp::Vertices(Edge[nbface], vert1, vert2);
      TopAbs_Orientation arcOri = Vtx.IsSame(vert1) ? TopAbs_FORWARD : TopAbs_REVERSED;
      CV2.SetArc(tolapp3d, Edge[nbface], paredge2, arcOri);
    }

    if (prolface[nb - 1])
    {
      Bs.Initialize(faceprol[nb - 1]);
    }
    else
    {
      Bs.Initialize(Face[nb - 1]);
    }

    // offset of parameters if they are not in the same period

    // commented by eap 30 May 2002 occ354
    // the following code may cause trimming a wrong part of periodic surface

    //     double  deb,xx1,xx2;
    //     bool  moins2pi,moins2pi1,moins2pi2;
    //     if (DStr.Surface(Fd->Surf()).Surface()->IsUPeriodic()) {
    //       deb=pfildeb.X();
    //       xx1=pfil1.X();
    //       xx2=pfil2.X();
    //       moins2pi=std::abs(deb)< std::abs(std::abs(deb)-2*M_PI);
    //       moins2pi1=std::abs(xx1)< std::abs(std::abs(xx1)-2*M_PI);
    //       moins2pi2=std::abs(xx2)< std::abs(std::abs(xx2)-2*M_PI);
    //       if (moins2pi1!=moins2pi2) {
    //         if  (moins2pi) {
    //           if (!moins2pi1) xx1=xx1-2*M_PI;
    //           if (!moins2pi2) xx2=xx2-2*M_PI;
    //         }
    //         else {
    //           if (moins2pi1) xx1=xx1+2*M_PI;
    //           if (moins2pi2) xx2=xx2+2*M_PI;
    //         }
    //       }
    //       pfil1.SetX(xx1);
    //       pfil2.SetX(xx2);
    //     }
    //     if (couture || Sfacemoins1->IsUPeriodic()) {

    //       double ufmin,ufmax,vfmin,vfmax;
    //       BRepTools::UVBounds(Face[nb-1],ufmin,ufmax,vfmin,vfmax);
    //       deb=ufmin;
    //       xx1=pfac1.X();
    //       xx2=pfac2.X();
    //       moins2pi=std::abs(deb)< std::abs(std::abs(deb)-2*M_PI);
    //       moins2pi1=std::abs(xx1)< std::abs(std::abs(xx1)-2*M_PI);
    //       moins2pi2=std::abs(xx2)< std::abs(std::abs(xx2)-2*M_PI);
    //       if (moins2pi1!=moins2pi2) {
    //         if  (moins2pi) {
    //           if (!moins2pi1) xx1=xx1-2*M_PI;
    //           if (!moins2pi2) xx2=xx2-2*M_PI;
    //         }
    //         else {
    //           if (moins2pi1) xx1=xx1+2*M_PI;
    //           if (moins2pi2) xx2=xx2+2*M_PI;
    //         }
    //       }
    //       pfac1.SetX(xx1);
    //       pfac2.SetX(xx2);
    //     }

    Pardeb(1) = pfil1.X();
    Pardeb(2) = pfil1.Y();
    Pardeb(3) = pfac1.X();
    Pardeb(4) = pfac1.Y();
    Parfin(1) = pfil2.X();
    Parfin(2) = pfil2.Y();
    Parfin(3) = pfac2.X();
    Parfin(4) = pfac2.Y();

    double uu1, uu2, vv1, vv2;
    ChFi3d_Boite(pfac1, pfac2, uu1, uu2, vv1, vv2);
    ChFi3d_BoundFac(Bs, uu1, uu2, vv1, vv2);

    //////////////////////////////////////////////////////////////////////
    // calculate intersections face - fillet
    //////////////////////////////////////////////////////////////////////

    if (!ChFi3d_ComputeCurves(HGs,
                              HBs,
                              Pardeb,
                              Parfin,
                              Cc,
                              Ps,
                              Pc,
                              tolapp3d,
                              tol2d,
                              tolreached,
                              nbface == 1))
    {
      PerformMoreThreeCorner(Index, 1);
      return;
    }
    // storage of information in the data structure

    // evaluate tolerances
    p1 = Cc->FirstParameter();
    p2 = Cc->LastParameter();
    double   to1, to2;
    gp_Pnt2d p2d1, p2d2;
    gp_Pnt   P1, P2, P3, P4, P5, P6, P7, P8;
    HGs->D0(Pardeb(1), Pardeb(2), P1);
    HGs->D0(Parfin(1), Parfin(2), P2);
    HBs->D0(Pardeb(3), Pardeb(4), P3);
    HBs->D0(Parfin(3), Parfin(4), P4);
    Pc->D0(p1, p2d1);
    Pc->D0(p2, p2d2);
    HBs->D0(p2d1.X(), p2d1.Y(), P7);
    HBs->D0(p2d2.X(), p2d2.Y(), P8);
    Ps->D0(p1, p2d1);
    Ps->D0(p2, p2d2);
    HGs->D0(p2d1.X(), p2d1.Y(), P5);
    HGs->D0(p2d2.X(), p2d2.Y(), P6);
    to1 = std::max(P1.Distance(P5) + P3.Distance(P7), tolreached);
    to2 = std::max(P2.Distance(P6) + P4.Distance(P8), tolreached);

    //////////////////////////////////////////////////////////////////////
    // storage in the DS of the intersection curve
    //////////////////////////////////////////////////////////////////////

    bool Isvtx1 = false;
    bool Isvtx2 = false;
    int  indice;

    if (nb == 1)
    {
      indpoint1 = stripe->IndexPoint(isfirst, 1);
      if (!CV1.IsVertex())
      {
        TopOpeBRepDS_Point& tpt = DStr.ChangePoint(indpoint1);
        tpt.Tolerance(std::max(tpt.Tolerance(), to1));
      }
      else
      {
        Isvtx1 = true;
      }
    }
    if (nb == nbface)
    {
      indpoint2 = stripe->IndexPoint(isfirst, 2);
      if (!CV2.IsVertex())
      {
        TopOpeBRepDS_Point& tpt = DStr.ChangePoint(indpoint2);
        tpt.Tolerance(std::max(tpt.Tolerance(), to2));
      }
      else
      {
        Isvtx2 = true;
      }
    }
    else
    {
      gp_Pnt             point = Cc->Value(Cc->LastParameter());
      TopOpeBRepDS_Point tpoint(point, to2);
      indpoint2 = DStr.AddPoint(tpoint);
    }

    if (nb != 1)
    {
      TopOpeBRepDS_Point& tpt = DStr.ChangePoint(indpoint1);
      tpt.Tolerance(std::max(tpt.Tolerance(), to1));
    }
    TopOpeBRepDS_Curve tcurv3d(Cc, tolreached);
    indcurve[nb - 1] = DStr.AddCurve(tcurv3d);

    Interfp1 = ChFi3d_FilPointInDS(TopAbs_FORWARD,
                                   indcurve[nb - 1],
                                   indpoint1,
                                   Cc->FirstParameter(),
                                   Isvtx1);

    Interfp2 = ChFi3d_FilPointInDS(TopAbs_REVERSED,
                                   indcurve[nb - 1],
                                   indpoint2,
                                   Cc->LastParameter(),
                                   Isvtx2);

    DStr.ChangeCurveInterferences(indcurve[nb - 1]).Append(Interfp1);
    DStr.ChangeCurveInterferences(indcurve[nb - 1]).Append(Interfp2);

    //////////////////////////////////////////////////////////////////////
    // storage for the face
    //////////////////////////////////////////////////////////////////////

    TopAbs_Orientation ori = TopAbs_FORWARD;
    orface                 = Face[nb - 1].Orientation();
    if (orface == orsurfdata)
    {
      orien = TopAbs::Reverse(orcourbe);
    }
    else
    {
      orien = orcourbe;
    }
    // limitation of edges of faces
    if (nb == 1)
    {
      int Iarc1 = DStr.AddShape(Edge[0]);
      Interfedge[0] =
        ChFi3d_FilPointInDS(CV1.TransitionOnArc(), Iarc1, indpoint1, paredge1, Isvtx1);
      // DStr.ChangeShapeInterferences(Edge[0]).Append(Interfp1);
    }
    if (nb == nbface)
    {
      int Iarc2 = DStr.AddShape(Edge[nb]);
      Interfedge[nb] =
        ChFi3d_FilPointInDS(CV2.TransitionOnArc(), Iarc2, indpoint2, paredge2, Isvtx2);
      // DStr.ChangeShapeInterferences(Edge[nb]).Append(Interfp2);
    }

    if (nb != nbface || oneintersection1 || oneintersection2)
    {
      if (nface == 3)
      {
        V1 = TopExp::FirstVertex(Edge[nb]);
        V2 = TopExp::LastVertex(Edge[nb]);
        if (containV(F1, V1) || containV(F2, V1))
        {
          ori = TopAbs_FORWARD;
        }
        else if (containV(F1, V2) || containV(F2, V2))
        {
          ori = TopAbs_REVERSED;
        }
        else
        {
          throw Standard_Failure("IntersectionAtEnd : pb orientation");
        }

        if (containV(F1, V1) && containV(F1, V2))
        {
          dist1 = (BRep_Tool::Pnt(V1)).Distance(BRep_Tool::Pnt(Vtx));
          dist2 = (BRep_Tool::Pnt(V2)).Distance(BRep_Tool::Pnt(Vtx));
          if (dist1 < dist2)
          {
            ori = TopAbs_FORWARD;
          }
          else
          {
            ori = TopAbs_REVERSED;
          }
        }
        if (containV(F2, V1) && containV(F2, V2))
        {
          dist1 = (BRep_Tool::Pnt(V1)).Distance(BRep_Tool::Pnt(Vtx));
          dist2 = (BRep_Tool::Pnt(V2)).Distance(BRep_Tool::Pnt(Vtx));
          if (dist1 < dist2)
          {
            ori = TopAbs_FORWARD;
          }
          else
          {
            ori = TopAbs_REVERSED;
          }
        }
      }
      else
      {
        if (TopExp::FirstVertex(Edge[nb]).IsSame(Vtx))
        {
          ori = TopAbs_FORWARD;
        }
        else
        {
          ori = TopAbs_REVERSED;
        }
      }
      if (!extend && !(oneintersection1 || oneintersection2))
      {
        int Iarc2      = DStr.AddShape(Edge[nb]);
        Interfedge[nb] = ChFi3d_FilPointInDS(ori, Iarc2, indpoint2, paredge2);
        //  DStr.ChangeShapeInterferences(Edge[nb]).Append(Interfp2);
      }
      else
      {
        if (!(oneintersection1 || oneintersection2))
        {
          proledge[nb] = true;
        }
        int    indp1, indp2, ind;
        gp_Pnt pext;
        double ubid, vbid;
        pext = BRep_Tool::Pnt(Vtx);
        GeomAdaptor_Curve       cad;
        occ::handle<Geom_Curve> csau;
        if (!(oneintersection1 || oneintersection2))
        {
          cad.Load(cint);
          csau = cint;
        }
        else
        {
          csau                              = BRep_Tool::Curve(edgesau, ubid, vbid);
          occ::handle<Geom_BoundedCurve> C1 = occ::down_cast<Geom_BoundedCurve>(csau);
          if (oneintersection1 && extend)
          {
            if (!C1.IsNull())
            {
              gp_Pnt Pl;
              Pl = C1->Value(C1->LastParameter());
              // bool sens;
              sens = Pl.Distance(pext) < tolpt;
              GeomLib::ExtendCurveToPoint(C1, CV1.Point(), 1, sens != 0);
              csau = C1;
            }
          }
          else if (oneintersection2 && extend)
          {
            if (!C1.IsNull())
            {
              gp_Pnt Pl;
              Pl = C1->Value(C1->LastParameter());
              // bool sens;
              sens = Pl.Distance(pext) < tolpt;
              GeomLib::ExtendCurveToPoint(C1, CV2.Point(), 1, sens != 0);
              csau = C1;
            }
          }
          cad.Load(csau);
        }
        Extrema_ExtPC ext(pext, cad, tolpt);
        double        par1, par2, par, ParVtx;
        bool          vtx1 = false;
        bool          vtx2 = false;
        par1               = ext.Point(1).Parameter();
        ParVtx             = par1;
        if (oneintersection1 || oneintersection2)
        {
          if (oneintersection2)
          {
            pext = CV2.Point();
            ind  = indpoint2;
          }
          else
          {
            pext = CV1.Point();
            ind  = indpoint1;
          }
          Extrema_ExtPC ext2(pext, cad, tolpt);
          par2 = ext2.Point(1).Parameter();
        }
        else
        {
          par2 = paredge2;
          ind  = indpoint2;
        }
        if (par1 > par2)
        {
          indp1 = ind;
          indp2 = DStr.AddShape(Vtx);
          vtx2  = true;
          par   = par1;
          par1  = par2;
          par2  = par;
        }
        else
        {
          indp1 = DStr.AddShape(Vtx);
          indp2 = ind;
          vtx1  = true;
        }
        occ::handle<Geom_Curve> Ct = new Geom_TrimmedCurve(csau, par1, par2);
        TopAbs_Orientation      orient;
        Cc->D0(Cc->FirstParameter(), P1);
        Cc->D0(Cc->LastParameter(), P2);
        Ct->D0(Ct->FirstParameter(), P3);
        Ct->D0(Ct->LastParameter(), P4);
        if (P2.Distance(P3) < tolpt || P1.Distance(P4) < tolpt)
        {
          orient = orien;
        }
        else
        {
          orient = TopAbs::Reverse(orien);
        }
        if (oneintersection1 || oneintersection2)
        {
          indice = DStr.AddShape(Face[0]);
          if (extend)
          {
            DStr.SetNewSurface(Face[0], Sfacemoins1);
            ComputeCurve2d(Ct, faceprol[0], C2dint1);
          }
          else
          {
            TopoDS_Edge aLocalEdge = edgesau;
            if (edgesau.Orientation() != orient)
            {
              aLocalEdge.Reverse();
            }
            C2dint1 = BRep_Tool::CurveOnSurface(aLocalEdge, Face[0], ubid, vbid);
          }
        }
        else
        {
          indice = DStr.AddShape(Face[nb - 1]);
          DStr.SetNewSurface(Face[nb - 1], Sfacemoins1);
        }
        //// for periodic 3d curves ////
        if (cad.IsPeriodic() && !C2dint1.IsNull())
        {
          gp_Pnt2d                      P2d = BRep_Tool::Parameters(Vtx, Face[0]);
          Geom2dAPI_ProjectPointOnCurve Projector(P2d, C2dint1);
          par          = Projector.LowerDistanceParameter();
          double shift = par - ParVtx;
          if (std::abs(shift) > Precision::Confusion())
          {
            par1 += shift;
            par2 += shift;
          }
        }
        ////////////////////////////////

        Ct = new Geom_TrimmedCurve(csau, par1, par2);
        if (oneintersection1 || oneintersection2)
        {
          tolex = 10 * BRep_Tool::Tolerance(edgesau);
        }
        if (extend)
        {
          occ::handle<GeomAdaptor_Surface> H1, H2;
          H1 = new GeomAdaptor_Surface(Sfacemoins1);
          if (Sface.IsNull())
          {
            tolex = std::max(tolex, ChFi3d_EvalTolReached(H1, C2dint1, H1, C2dint1, Ct));
          }
          else
          {
            H2    = new GeomAdaptor_Surface(Sface);
            tolex = std::max(tolex, ChFi3d_EvalTolReached(H1, C2dint1, H2, C2dint2, Ct));
          }
        }
        TopOpeBRepDS_Curve tcurv(Ct, tolex);
        int                indcurv;
        indcurv  = DStr.AddCurve(tcurv);
        Interfp1 = ChFi3d_FilPointInDS(TopAbs_FORWARD, indcurv, indp1, par1, vtx1);
        Interfp2 = ChFi3d_FilPointInDS(TopAbs_REVERSED, indcurv, indp2, par2, vtx2);
        DStr.ChangeCurveInterferences(indcurv).Append(Interfp1);
        DStr.ChangeCurveInterferences(indcurv).Append(Interfp2);

        Interfc = ChFi3d_FilCurveInDS(indcurv, indice, C2dint1, orient);
        DStr.ChangeShapeInterferences(indice).Append(Interfc);
        if (oneintersection1 || oneintersection2)
        {
          indice = DStr.AddShape(facesau);
          if (facesau.Orientation() == Face[0].Orientation())
          {
            orient = TopAbs::Reverse(orient);
          }
          if (extend)
          {
            ComputeCurve2d(Ct, faceprol[1], C2dint2);
          }
          else
          {
            TopoDS_Edge aLocalEdge = edgesau;
            if (edgesau.Orientation() != orient)
            {
              aLocalEdge.Reverse();
            }
            C2dint2 = BRep_Tool::CurveOnSurface(aLocalEdge, facesau, ubid, vbid);
            // Reverse for case of edgesau on closed surface (Face[0] is equal to facesau)
          }
        }
        else
        {
          indice = DStr.AddShape(Face[nb]);
          DStr.SetNewSurface(Face[nb], Sface);
          if (Face[nb].Orientation() == Face[nb - 1].Orientation())
          {
            orient = TopAbs::Reverse(orient);
          }
        }
        if (!bordlibre)
        {
          Interfc = ChFi3d_FilCurveInDS(indcurv, indice, C2dint2, orient);
          DStr.ChangeShapeInterferences(indice).Append(Interfc);
        }
      }
    }

    if (checkShrink
        && IsShrink(Ps, p1, p2, checkShrParam, isUShrink, Precision::Parametric(tolreached)))
    {
      shrink[nb - 1] = 1;
      // store section face-chamf curve for previous SurfData
      // Suppose Fd and SDprev are parametrized similarly
      if (!isShrink)
      { // first time
        const ChFiDS_FaceInterference& Fi = SDprev->InterferenceOnS1();
        gp_Pnt2d                       UV = Fi.PCurveOnSurf()->Value(Fi.Parameter(isfirst));
        prevSDParam                       = isUShrink ? UV.X() : UV.Y();
      }
      gp_Pnt2d UV1 = p2d1, UV2 = p2d2;
      UV1.SetCoord(isUShrink ? 1 : 2, prevSDParam);
      UV2.SetCoord(isUShrink ? 1 : 2, prevSDParam);
      double aTolreached;
      ChFi3d_ComputePCurv(Cc,
                          UV1,
                          UV2,
                          Ps,
                          DStr.Surface(SDprev->Surf()).Surface(),
                          p1,
                          p2,
                          tolapp3d,
                          aTolreached);
      TopOpeBRepDS_Curve& TCurv = DStr.ChangeCurve(indcurve[nb - 1]);
      TCurv.Tolerance(std::max(TCurv.Tolerance(), aTolreached));

      InterfPS[nb - 1] = ChFi3d_FilCurveInDS(indcurve[nb - 1], IsurfPrev, Ps, orcourbe);
      DStr.ChangeSurfaceInterferences(IsurfPrev).Append(InterfPS[nb - 1]);

      if (isOnSame2)
      {
        midP2d    = p2d2;
        midIpoint = indpoint2;
      }
      else if (!isShrink)
      {
        midP2d    = p2d1;
        midIpoint = indpoint1;
      }
      isShrink = true;
    } // end if shrink

    indice           = DStr.AddShape(Face[nb - 1]);
    InterfPC[nb - 1] = ChFi3d_FilCurveInDS(indcurve[nb - 1], indice, Pc, orien);
    if (!shrink[nb - 1])
    {
      InterfPS[nb - 1] = ChFi3d_FilCurveInDS(indcurve[nb - 1], Isurf, Ps, orcourbe);
    }
    indpoint1 = indpoint2;

  } // end loop on faces being intersected with ChFi

  if (isOnSame1)
  {
    CV1.Reset();
  }
  if (isOnSame2)
  {
    CV2.Reset();
  }

  for (nb = 1; nb <= nbface; nb++)
  {
    int indice = DStr.AddShape(Face[nb - 1]);
    DStr.ChangeShapeInterferences(indice).Append(InterfPC[nb - 1]);
    if (!shrink[nb - 1])
    {
      DStr.ChangeSurfaceInterferences(Isurf).Append(InterfPS[nb - 1]);
    }
    if (!proledge[nb - 1])
    {
      DStr.ChangeShapeInterferences(Edge[nb - 1]).Append(Interfedge[nb - 1]);
    }
  }
  DStr.ChangeShapeInterferences(Edge[nbface]).Append(Interfedge[nbface]);

  if (!isShrink)
  {
    stripe->InDS(isfirst);
  }
  else
  {
    // compute curves for !<isfirst> end of <Fd> and <isfirst> end of previous <SurfData>

    // for Fd
    // Bnd_Box box;
    gp_Pnt2d UV, UV1 = midP2d, UV2 = midP2d;
    if (isOnSame1)
    {
      UV = UV2 = Fi1.PCurveOnSurf()->Value(Fi1.Parameter(!isfirst));
    }
    else
    {
      UV = UV1 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(!isfirst));
    }
    double                    aTolreached;
    occ::handle<Geom_Curve>   C3d;
    occ::handle<Geom_Surface> aSurf = DStr.Surface(Fd->Surf()).Surface();
    // box.Add(aSurf->Value(UV.X(), UV.Y()));

    ChFi3d_ComputeArete(CV1,
                        UV1,
                        CV2,
                        UV2,
                        aSurf, // in
                        C3d,
                        Ps,
                        p1,
                        p2,
                        tolapp3d,
                        tol2d,
                        aTolreached,
                        0); // out except tolers

    indpoint1 = indpoint2 = midIpoint;
    gp_Pnt point;
    if (isOnSame1)
    {
      point = C3d->Value(p2);
      TopOpeBRepDS_Point tpoint(point, aTolreached);
      indpoint2 = DStr.AddPoint(tpoint);
      UV        = Ps->Value(p2);
    }
    else
    {
      point = C3d->Value(p1);
      TopOpeBRepDS_Point tpoint(point, aTolreached);
      indpoint1 = DStr.AddPoint(tpoint);
      UV        = Ps->Value(p1);
    }
    // box.Add(point);
    // box.Add(aSurf->Value(UV.X(), UV.Y()));

    TopOpeBRepDS_Curve Crv   = TopOpeBRepDS_Curve(C3d, aTolreached);
    int                Icurv = DStr.AddCurve(Crv);
    Interfp1                 = ChFi3d_FilPointInDS(TopAbs_FORWARD, Icurv, indpoint1, p1, false);
    Interfp2                 = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv, indpoint2, p2, false);
    Interfc                  = ChFi3d_FilCurveInDS(Icurv, Isurf, Ps, orcourbe);
    DStr.ChangeCurveInterferences(Icurv).Append(Interfp1);
    DStr.ChangeCurveInterferences(Icurv).Append(Interfp2);
    DStr.ChangeSurfaceInterferences(Isurf).Append(Interfc);

    // for SDprev
    aSurf = DStr.Surface(SDprev->Surf()).Surface();
    UV1.SetCoord(isUShrink ? 1 : 2, prevSDParam);
    UV2.SetCoord(isUShrink ? 1 : 2, prevSDParam);

    ChFi3d_ComputePCurv(C3d, UV1, UV2, Pc, aSurf, p1, p2, tolapp3d, aTolreached);

    Crv.Tolerance(std::max(Crv.Tolerance(), aTolreached));
    Interfc = ChFi3d_FilCurveInDS(Icurv, IsurfPrev, Pc, TopAbs::Reverse(orcourbe));
    DStr.ChangeSurfaceInterferences(IsurfPrev).Append(Interfc);

    // UV = isOnSame1 ? UV2 : UV1;
    // box.Add(aSurf->Value(UV.X(), UV.Y()));
    // UV = Ps->Value(isOnSame1 ? p2 : p1);
    // box.Add(aSurf->Value(UV.X(), UV.Y()));
    // ChFi3d_SetPointTolerance(DStr,box, isOnSame1 ? indpoint2 : indpoint1);

    // to process properly this case in ChFi3d_FilDS()
    stripe->InDS(isfirst, 2);
    Fd->ChangeInterference(isOnSame1 ? 2 : 1).SetLineIndex(0);
    ChFiDS_CommonPoint& CPprev1 = SDprev->ChangeVertex(isfirst, isOnSame1 ? 2 : 1);
    ChFiDS_CommonPoint& CPlast1 = Fd->ChangeVertex(isfirst, isOnSame1 ? 2 : 1);
    ChFiDS_CommonPoint& CPlast2 = Fd->ChangeVertex(!isfirst, isOnSame1 ? 2 : 1);
    if (CPprev1.IsOnArc())
    {
      CPlast1 = CPprev1;
      CPprev1.Reset();
      CPprev1.SetPoint(CPlast1.Point());
      CPlast2.Reset();
      CPlast2.SetPoint(CPlast1.Point());
    }

    // in shrink case, self intersection is possible at <midIpoint>,
    // eval its tolerance intersecting Ps and Pcurve at end.
    // Find end curves closest to shrinked part
    for (nb = 0; nb < nbface; nb++)
    {
      if (isOnSame1 ? shrink[nb + 1] : !shrink[nb])
      {
        break;
      }
    }
    occ::handle<Geom_Curve>   Cend  = DStr.Curve(indcurve[nb]).Curve();
    occ::handle<Geom2d_Curve> PCend = InterfPS[nb]->PCurve();
    // point near which self intersection may occur
    TopOpeBRepDS_Point& Pds   = DStr.ChangePoint(midIpoint);
    const gp_Pnt&       Pvert = Pds.Point();
    double              tol   = Pds.Tolerance();

    Geom2dAdaptor_Curve PC1(Ps), PC2(PCend);
    Geom2dInt_GInter    Intersector(PC1, PC2, Precision::PConfusion(), Precision::PConfusion());
    if (!Intersector.IsDone())
    {
      return;
    }
    for (nb = 1; nb <= Intersector.NbPoints(); nb++)
    {
      const IntRes2d_IntersectionPoint& ip   = Intersector.Point(nb);
      gp_Pnt                            Pint = C3d->Value(ip.ParamOnFirst());
      tol                                    = std::max(tol, Pvert.Distance(Pint));
      Pint                                   = Cend->Value(ip.ParamOnSecond());
      tol                                    = std::max(tol, Pvert.Distance(Pint));
    }
    for (nb = 1; nb <= Intersector.NbSegments(); nb++)
    {
      const IntRes2d_IntersectionSegment& is = Intersector.Segment(nb);
      if (is.HasFirstPoint())
      {
        const IntRes2d_IntersectionPoint& ip   = is.FirstPoint();
        gp_Pnt                            Pint = C3d->Value(ip.ParamOnFirst());
        tol                                    = std::max(tol, Pvert.Distance(Pint));
        Pint                                   = Cend->Value(ip.ParamOnSecond());
        tol                                    = std::max(tol, Pvert.Distance(Pint));
      }
      if (is.HasLastPoint())
      {
        const IntRes2d_IntersectionPoint& ip   = is.LastPoint();
        gp_Pnt                            Pint = C3d->Value(ip.ParamOnFirst());
        tol                                    = std::max(tol, Pvert.Distance(Pint));
        Pint                                   = Cend->Value(ip.ParamOnSecond());
        tol                                    = std::max(tol, Pvert.Distance(Pint));
      }
    }
    Pds.Tolerance(tol);
  }
}

//  Modified by Sergey KHROMOV - Thu Apr 11 12:23:40 2002 Begin

//=======================================================================
// function : PerformMoreSurfdata
// purpose  :  determine intersections at end on several surfdata
//=======================================================================
void ChFi3d_Builder::PerformMoreSurfdata(const int Index)
{
  TopOpeBRepDS_DataStructure&                         DStr       = myDS->ChangeDS();
  const NCollection_List<occ::handle<ChFiDS_Stripe>>& aLOfStripe = myVDataMap(Index);
  occ::handle<ChFiDS_Stripe>                          aStripe;
  occ::handle<ChFiDS_Spine>                           aSpine;
  double                                              aTol3d = 1.e-4;

  if (aLOfStripe.IsEmpty())
  {
    return;
  }

  aStripe = aLOfStripe.First();
  aSpine  = aStripe->Spine();

  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& aSeqSurfData =
    aStripe->ChangeSetOfSurfData()->ChangeSequence();
  const TopoDS_Vertex&         aVtx    = myVDataMap.FindKey(Index);
  int                          aSens   = 0;
  int                          anInd   = ChFi3d_IndexOfSurfData(aVtx, aStripe, aSens);
  bool                         isFirst = (aSens == 1);
  int                          anIndPrev;
  occ::handle<ChFiDS_SurfData> aSurfData;
  ChFiDS_CommonPoint           aCP1;
  ChFiDS_CommonPoint           aCP2;

  aSurfData = aSeqSurfData.Value(anInd);

  aCP1 = aSurfData->Vertex(isFirst, 1);
  aCP2 = aSurfData->Vertex(isFirst, 2);

  occ::handle<Geom_Surface> aSurfPrev;
  occ::handle<Geom_Surface> aSurf;
  TopoDS_Face               aFace;
  TopoDS_Face               aNeighborFace;

  FindFace(aVtx, aCP1, aCP2, aFace);
  aSurfPrev = BRep_Tool::Surface(aFace);

  if (aSens == 1)
  {
    anIndPrev = anInd + 1;
  }
  else
  {
    anIndPrev = anInd - 1;
  }

  TopoDS_Edge                              anArc1;
  TopoDS_Edge                              anArc2;
  NCollection_List<TopoDS_Shape>::Iterator anIter(myVEMap(aVtx));
  bool                                     isFound = false;

  for (; anIter.More() && !isFound; anIter.Next())
  {
    anArc1 = TopoDS::Edge(anIter.Value());

    if (containE(aFace, anArc1))
    {
      isFound = true;
    }
  }

  isFound = false;
  anIter.Initialize(myVEMap(aVtx));

  for (; anIter.More() && !isFound; anIter.Next())
  {
    anArc2 = TopoDS::Edge(anIter.Value());

    if (containE(aFace, anArc2) && !anArc2.IsSame(anArc1))
    {
      isFound = true;
    }
  }

  // determination of common points aCP1onArc, aCP2onArc and aCP2NotonArc
  // aCP1onArc    is the point on arc of index anInd
  // aCP2onArc    is the point on arc of index anIndPrev
  // aCP2NotonArc is the point of index anIndPrev which is not on arc.

  bool               is1stCP1OnArc;
  bool               is2ndCP1OnArc;
  ChFiDS_CommonPoint aCP1onArc;
  ChFiDS_CommonPoint aCP2onArc;
  ChFiDS_CommonPoint aCP2NotonArc;

  aSurfData = aSeqSurfData.Value(anIndPrev);
  aCP1      = aSurfData->Vertex(isFirst, 1);
  aCP2      = aSurfData->Vertex(isFirst, 2);

  if (aCP1.IsOnArc() && (aCP1.Arc().IsSame(anArc1) || aCP1.Arc().IsSame(anArc2)))
  {
    aCP2onArc     = aCP1;
    aCP2NotonArc  = aCP2;
    is2ndCP1OnArc = true;
  }
  else if (aCP2.IsOnArc() && (aCP2.Arc().IsSame(anArc1) || aCP2.Arc().IsSame(anArc2)))
  {
    aCP2onArc     = aCP2;
    aCP2NotonArc  = aCP1;
    is2ndCP1OnArc = false;
  }
  else
  {
    return;
  }

  aSurfData = aSeqSurfData.Value(anInd);
  aCP1      = aSurfData->Vertex(isFirst, 1);
  aCP2      = aSurfData->Vertex(isFirst, 2);

  if (aCP1.Point().Distance(aCP2onArc.Point()) <= aTol3d)
  {
    aCP1onArc     = aCP2;
    is1stCP1OnArc = false;
  }
  else
  {
    aCP1onArc     = aCP1;
    is1stCP1OnArc = true;
  }

  if (!aCP1onArc.IsOnArc())
  {
    return;
  }

  // determination of neighbor surface
  int indSurface;
  if (is1stCP1OnArc)
  {
    indSurface = myListStripe.First()->SetOfSurfData()->Value(anInd)->IndexOfS1();
  }
  else
  {
    indSurface = myListStripe.First()->SetOfSurfData()->Value(anInd)->IndexOfS2();
  }

  aNeighborFace = TopoDS::Face(myDS->Shape(indSurface));

  // calculation of intersections
  occ::handle<Geom_Curve>   aCracc;
  occ::handle<Geom2d_Curve> aPCurv1;
  double                    aParf;
  double                    aParl;
  double                    aTolReached;

  aSurfData = aSeqSurfData.Value(anInd);

  if (isFirst)
  {
    ChFi3d_ComputeArete(aSurfData->VertexLastOnS1(),
                        aSurfData->InterferenceOnS1().PCurveOnSurf()->Value(
                          aSurfData->InterferenceOnS1().LastParameter()),
                        aSurfData->VertexLastOnS2(),
                        aSurfData->InterferenceOnS2().PCurveOnSurf()->Value(
                          aSurfData->InterferenceOnS2().LastParameter()),
                        DStr.Surface(aSurfData->Surf()).Surface(),
                        aCracc,
                        aPCurv1,
                        aParf,
                        aParl,
                        aTol3d,
                        tol2d,
                        aTolReached,
                        0);
  }
  else
  {
    ChFi3d_ComputeArete(aSurfData->VertexFirstOnS1(),
                        aSurfData->InterferenceOnS1().PCurveOnSurf()->Value(
                          aSurfData->InterferenceOnS1().FirstParameter()),
                        aSurfData->VertexFirstOnS2(),
                        aSurfData->InterferenceOnS2().PCurveOnSurf()->Value(
                          aSurfData->InterferenceOnS2().FirstParameter()),
                        DStr.Surface(aSurfData->Surf()).Surface(),
                        aCracc,
                        aPCurv1,
                        aParf,
                        aParl,
                        aTol3d,
                        tol2d,
                        aTolReached,
                        0);
  }

  // calculation of the index of the line on anInd.
  // aPClineOnSurf is the pcurve on anInd.
  // aPClineOnFace is the pcurve on face.
  ChFiDS_FaceInterference aFI;

  if (is1stCP1OnArc)
  {
    aFI = aSurfData->InterferenceOnS1();
  }
  else
  {
    aFI = aSurfData->InterferenceOnS2();
  }

  occ::handle<Geom_Curve>   aCline;
  occ::handle<Geom2d_Curve> aPClineOnSurf;
  occ::handle<Geom2d_Curve> aPClineOnFace;
  int                       indLine;

  indLine       = aFI.LineIndex();
  aCline        = DStr.Curve(aFI.LineIndex()).Curve();
  aPClineOnSurf = aFI.PCurveOnSurf();
  aPClineOnFace = aFI.PCurveOnFace();

  // intersection between the SurfData number anInd and the Face aFace.
  // Obtaining of curves aCint1, aPCint11 and aPCint12.
  aSurf = DStr.Surface(aSurfData->Surf()).Surface();

  GeomInt_IntSS                    anInterSS(aSurfPrev, aSurf, 1.e-7, true, true, true);
  occ::handle<Geom_Curve>          aCint1;
  occ::handle<Geom2d_Curve>        aPCint11;
  occ::handle<Geom2d_Curve>        aPCint12;
  occ::handle<GeomAdaptor_Surface> H1      = new GeomAdaptor_Surface(aSurfPrev);
  occ::handle<GeomAdaptor_Surface> H2      = new GeomAdaptor_Surface(aSurf);
  double                           aTolex1 = 0.;
  int                              i;
  gp_Pnt                           aPext1;
  gp_Pnt                           aPext2;
  gp_Pnt                           aPext;
  bool                             isPextFound;

  if (!anInterSS.IsDone())
  {
    return;
  }

  isFound = false;

  for (i = 1; i <= anInterSS.NbLines() && !isFound; i++)
  {
    aCint1   = anInterSS.Line(i);
    aPCint11 = anInterSS.LineOnS1(i);
    aPCint12 = anInterSS.LineOnS2(i);
    aTolex1  = ChFi3d_EvalTolReached(H1, aPCint11, H2, aPCint12, aCint1);

    aCint1->D0(aCint1->FirstParameter(), aPext1);
    aCint1->D0(aCint1->LastParameter(), aPext2);

    //  Modified by skv - Mon Jun  7 18:38:57 2004 OCC5898 Begin
    //     if (aPext1.Distance(aCP1onArc.Point()) <= aTol3d ||
    // 	aPext2.Distance(aCP1onArc.Point()))
    if (aPext1.Distance(aCP1onArc.Point()) <= aTol3d
        || aPext2.Distance(aCP1onArc.Point()) <= aTol3d)
    {
      //  Modified by skv - Mon Jun  7 18:38:58 2004 OCC5898 End
      isFound = true;
    }
  }

  if (!isFound)
  {
    return;
  }

  if (aPext1.Distance(aCP2onArc.Point()) > aTol3d && aPext1.Distance(aCP1onArc.Point()) > aTol3d)
  {
    aPext       = aPext1;
    isPextFound = true;
  }
  else if (aPext2.Distance(aCP2onArc.Point()) > aTol3d
           && aPext2.Distance(aCP1onArc.Point()) > aTol3d)
  {
    aPext       = aPext2;
    isPextFound = true;
  }
  else
  {
    isPextFound = false;
  }

  bool   isDoSecondSection = false;
  double aPar              = 0.;

  if (isPextFound)
  {
    GeomAdaptor_Curve aCad(aCracc);
    Extrema_ExtPC     anExt(aPext, aCad, aTol3d);

    if (!anExt.IsDone())
    {
      return;
    }

    isFound = false;
    for (i = 1; i <= anExt.NbExt() && !isFound; i++)
    {
      if (anExt.IsMin(i))
      {
        gp_Pnt aProjPnt = anExt.Point(i).Value();

        if (aPext.Distance(aProjPnt) <= aTol3d)
        {
          aPar              = anExt.Point(i).Parameter();
          isDoSecondSection = true;
        }
      }
    }
  }

  occ::handle<Geom_Curve> aTrCracc;
  TopAbs_Orientation      anOrSD1;
  TopAbs_Orientation      anOrSD2;
  int                     indShape;

  anOrSD1   = aSurfData->Orientation();
  aSurfData = aSeqSurfData.Value(anIndPrev);
  anOrSD2   = aSurfData->Orientation();
  aSurf     = DStr.Surface(aSurfData->Surf()).Surface();

  // The following variables will be used if isDoSecondSection is true
  occ::handle<Geom_Curve>   aCint2;
  occ::handle<Geom2d_Curve> aPCint21;
  occ::handle<Geom2d_Curve> aPCint22;
  double                    aTolex2 = 0.;

  if (isDoSecondSection)
  {
    double aPar1;

    aCracc->D0(aCracc->FirstParameter(), aPext1);

    if (aPext1.Distance(aCP2NotonArc.Point()) <= aTol3d)
    {
      aPar1 = aCracc->FirstParameter();
    }
    else
    {
      aPar1 = aCracc->LastParameter();
    }

    if (aPar1 < aPar)
    {
      aTrCracc = new Geom_TrimmedCurve(aCracc, aPar1, aPar);
    }
    else
    {
      aTrCracc = new Geom_TrimmedCurve(aCracc, aPar, aPar1);
    }

    // Second section
    GeomInt_IntSS anInterSS2(aSurfPrev, aSurf, 1.e-7, true, true, true);

    if (!anInterSS2.IsDone())
    {
      return;
    }

    H1 = new GeomAdaptor_Surface(aSurfPrev);
    H2 = new GeomAdaptor_Surface(aSurf);

    isFound = false;

    for (i = 1; i <= anInterSS2.NbLines() && !isFound; i++)
    {
      aCint2   = anInterSS2.Line(i);
      aPCint21 = anInterSS2.LineOnS1(i);
      aPCint22 = anInterSS2.LineOnS2(i);
      aTolex2  = ChFi3d_EvalTolReached(H1, aPCint21, H2, aPCint22, aCint2);

      aCint2->D0(aCint2->FirstParameter(), aPext1);
      aCint2->D0(aCint2->LastParameter(), aPext2);

      if (aPext1.Distance(aCP2onArc.Point()) <= aTol3d
          || aPext2.Distance(aCP2onArc.Point()) <= aTol3d)
      {
        isFound = true;
      }
    }

    if (!isFound)
    {
      return;
    }
  }
  else
  {
    aTrCracc = new Geom_TrimmedCurve(aCracc, aCracc->FirstParameter(), aCracc->LastParameter());
  }

  // Storage of the data structure

  // calculation of the orientation of line of surfdata number
  // anIndPrev which contains aCP2onArc

  occ::handle<Geom2d_Curve> aPCraccS = GeomProjLib::Curve2d(aTrCracc, aSurf);

  if (is2ndCP1OnArc)
  {
    aFI      = aSurfData->InterferenceOnS1();
    indShape = aSurfData->IndexOfS1();
  }
  else
  {
    aFI      = aSurfData->InterferenceOnS2();
    indShape = aSurfData->IndexOfS2();
  }

  if (indShape <= 0)
  {
    return;
  }

  TopAbs_Orientation aCurOrient;

  aCurOrient = DStr.Shape(indShape).Orientation();
  aCurOrient = TopAbs::Compose(aCurOrient, aSurfData->Orientation());
  aCurOrient = TopAbs::Compose(TopAbs::Reverse(aFI.Transition()), aCurOrient);

  // Filling the data structure
  aSurfData = aSeqSurfData.Value(anInd);

  TopOpeBRepDS_Point aPtCP1(aCP1onArc.Point(), aCP1onArc.Tolerance());
  int                indCP1onArc = DStr.AddPoint(aPtCP1);
  int                indSurf1    = aSurfData->Surf();
  int                indArc1     = DStr.AddShape(aCP1onArc.Arc());
  int                indSol      = aStripe->SolidIndex();

  occ::handle<TopOpeBRepDS_CurvePointInterference> anInterfp1;
  occ::handle<TopOpeBRepDS_CurvePointInterference> anInterfp2;

  anInterfp1 = ChFi3d_FilPointInDS(aCP1onArc.TransitionOnArc(),
                                   indArc1,
                                   indCP1onArc,
                                   aCP1onArc.ParameterOnArc());
  DStr.ChangeShapeInterferences(aCP1onArc.Arc()).Append(anInterfp1);

  NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& SolidInterfs =
    DStr.ChangeShapeInterferences(indSol);
  occ::handle<TopOpeBRepDS_SolidSurfaceInterference> SSI =
    new TopOpeBRepDS_SolidSurfaceInterference(TopOpeBRepDS_Transition(anOrSD1),
                                              TopOpeBRepDS_SOLID,
                                              indSol,
                                              TopOpeBRepDS_SURFACE,
                                              indSurf1);
  SolidInterfs.Append(SSI);

  // deletion of Surface Data.
  aSeqSurfData.Remove(anInd);

  if (!isFirst)
  {
    anInd--;
  }

  aSurfData = aSeqSurfData.Value(anInd);

  // definition of indices of common points in Data Structure

  int indCP2onArc;
  int indCP2NotonArc;

  if (is2ndCP1OnArc)
  {
    aStripe->SetIndexPoint(ChFi3d_IndexPointInDS(aCP2onArc, DStr), isFirst, 1);
    aStripe->SetIndexPoint(ChFi3d_IndexPointInDS(aCP2NotonArc, DStr), isFirst, 2);

    if (isFirst)
    {
      indCP2onArc    = aStripe->IndexFirstPointOnS1();
      indCP2NotonArc = aStripe->IndexFirstPointOnS2();
    }
    else
    {
      indCP2onArc    = aStripe->IndexLastPointOnS1();
      indCP2NotonArc = aStripe->IndexLastPointOnS2();
    }
  }
  else
  {
    aStripe->SetIndexPoint(ChFi3d_IndexPointInDS(aCP2onArc, DStr), isFirst, 2);
    aStripe->SetIndexPoint(ChFi3d_IndexPointInDS(aCP2NotonArc, DStr), isFirst, 1);

    if (isFirst)
    {
      indCP2onArc    = aStripe->IndexFirstPointOnS2();
      indCP2NotonArc = aStripe->IndexFirstPointOnS1();
    }
    else
    {
      indCP2onArc    = aStripe->IndexLastPointOnS2();
      indCP2NotonArc = aStripe->IndexLastPointOnS1();
    }
  }

  int    indPoint1;
  int    indPoint2;
  gp_Pnt aPoint1;
  gp_Pnt aPoint2;

  if (is2ndCP1OnArc)
  {
    aFI      = aSurfData->InterferenceOnS1();
    indShape = aSurfData->IndexOfS1();
  }
  else
  {
    aFI      = aSurfData->InterferenceOnS2();
    indShape = aSurfData->IndexOfS2();
  }

  gp_Pnt2d                                           aP2d;
  occ::handle<TopOpeBRepDS_SurfaceCurveInterference> anInterfc;
  TopAbs_Orientation                                 anOrSurf = aCurOrient;
  TopAbs_Orientation                                 anOrFace = aFace.Orientation();
  int                                                indaFace = DStr.AddShape(aFace);
  int                                                indPoint = indCP2onArc;
  int                                                indCurve;

  aFI.PCurveOnFace()->D0(aFI.LastParameter(), aP2d);
  occ::handle<Geom_Surface> Stemp2 = BRep_Tool::Surface(TopoDS::Face(DStr.Shape(indShape)));
  Stemp2->D0(aP2d.X(), aP2d.Y(), aPoint2);
  aFI.PCurveOnFace()->D0(aFI.FirstParameter(), aP2d);
  Stemp2->D0(aP2d.X(), aP2d.Y(), aPoint1);

  if (isDoSecondSection)
  {
    TopOpeBRepDS_Point tpoint(aPext, aTolex2);
    TopOpeBRepDS_Curve tcint2(aCint2, aTolex2);

    indPoint = DStr.AddPoint(tpoint);
    indCurve = DStr.AddCurve(tcint2);

    aCint2->D0(aCint2->FirstParameter(), aPext1);
    aCint2->D0(aCint2->LastParameter(), aPext2);

    if (aPext1.Distance(aPext) <= aTol3d)
    {
      indPoint1 = indPoint;
      indPoint2 = indCP2onArc;
    }
    else
    {
      indPoint1 = indCP2onArc;
      indPoint2 = indPoint;
    }

    // define the orientation of aCint2
    if (aPext1.Distance(aPoint2) > aTol3d && aPext2.Distance(aPoint1) > aTol3d)
    {
      anOrSurf = TopAbs::Reverse(anOrSurf);
    }

    // ---------------------------------------------------------------
    // storage of aCint2
    anInterfp1 = ChFi3d_FilPointInDS(TopAbs_FORWARD, indCurve, indPoint1, aCint2->FirstParameter());
    anInterfp2 = ChFi3d_FilPointInDS(TopAbs_REVERSED, indCurve, indPoint2, aCint2->LastParameter());
    DStr.ChangeCurveInterferences(indCurve).Append(anInterfp1);
    DStr.ChangeCurveInterferences(indCurve).Append(anInterfp2);

    // interference of aCint2 on the SurfData number anIndPrev
    anInterfc = ChFi3d_FilCurveInDS(indCurve, aSurfData->Surf(), aPCint22, anOrSurf);

    DStr.ChangeSurfaceInterferences(aSurfData->Surf()).Append(anInterfc);
    // interference of aCint2 on aFace

    if (anOrFace == anOrSD2)
    {
      anOrFace = TopAbs::Reverse(anOrSurf);
    }
    else
    {
      anOrFace = anOrSurf;
    }

    anInterfc = ChFi3d_FilCurveInDS(indCurve, indaFace, aPCint21, anOrFace);
    DStr.ChangeShapeInterferences(indaFace).Append(anInterfc);
  }

  aTrCracc->D0(aTrCracc->FirstParameter(), aPext1);
  aTrCracc->D0(aTrCracc->LastParameter(), aPext2);
  if (aPext1.Distance(aCP2NotonArc.Point()) <= aTol3d)
  {
    indPoint1 = indCP2NotonArc;
    indPoint2 = indPoint;
  }
  else
  {
    indPoint1 = indPoint;
    indPoint2 = indCP2NotonArc;
  }

  // Define the orientation of aTrCracc
  bool   isToReverse;
  gp_Pnt aP1;
  gp_Pnt aP2;
  gp_Pnt aP3;
  gp_Pnt aP4;

  if (isDoSecondSection)
  {
    aTrCracc->D0(aTrCracc->FirstParameter(), aP1);
    aTrCracc->D0(aTrCracc->LastParameter(), aP2);
    aCint2->D0(aCint2->FirstParameter(), aP3);
    aCint2->D0(aCint2->LastParameter(), aP4);
    isToReverse = (aP1.Distance(aP4) > aTol3d && aP2.Distance(aP3) > aTol3d);
  }
  else
  {
    isToReverse = (aPext1.Distance(aPoint2) > aTol3d && aPext2.Distance(aPoint1) > aTol3d);
  }

  if (isToReverse)
  {
    anOrSurf = TopAbs::Reverse(anOrSurf);
  }

  // ---------------------------------------------------------------
  // storage of aTrCracc
  TopOpeBRepDS_Curve tct2(aTrCracc, aTolReached);

  indCurve   = DStr.AddCurve(tct2);
  anInterfp1 = ChFi3d_FilPointInDS(TopAbs_FORWARD, indCurve, indPoint1, aTrCracc->FirstParameter());
  anInterfp2 = ChFi3d_FilPointInDS(TopAbs_REVERSED, indCurve, indPoint2, aTrCracc->LastParameter());
  DStr.ChangeCurveInterferences(indCurve).Append(anInterfp1);
  DStr.ChangeCurveInterferences(indCurve).Append(anInterfp2);

  // interference of aTrCracc on the SurfData number anIndPrev

  anInterfc = ChFi3d_FilCurveInDS(indCurve, aSurfData->Surf(), aPCraccS, anOrSurf);
  DStr.ChangeSurfaceInterferences(aSurfData->Surf()).Append(anInterfc);
  aStripe->InDS(isFirst);

  // interference of aTrCracc on the SurfData number anInd
  if (anOrSD1 == anOrSD2)
  {
    anOrSurf = TopAbs::Reverse(anOrSurf);
  }

  anInterfc = ChFi3d_FilCurveInDS(indCurve, indSurf1, aPCurv1, anOrSurf);
  DStr.ChangeSurfaceInterferences(indSurf1).Append(anInterfc);

  // ---------------------------------------------------------------
  // storage of aCint1

  aCint1->D0(aCint1->FirstParameter(), aPext1);
  if (aPext1.Distance(aCP1onArc.Point()) <= aTol3d)
  {
    indPoint1 = indCP1onArc;
    indPoint2 = indPoint;
  }
  else
  {
    indPoint1 = indPoint;
    indPoint2 = indCP1onArc;
  }

  //  definition of the orientation of aCint1

  aCint1->D0(aCint1->FirstParameter(), aP1);
  aCint1->D0(aCint1->LastParameter(), aP2);
  aTrCracc->D0(aTrCracc->FirstParameter(), aP3);
  aTrCracc->D0(aTrCracc->LastParameter(), aP4);

  if (aP1.Distance(aP4) > aTol3d && aP2.Distance(aP3) > aTol3d)
  {
    anOrSurf = TopAbs::Reverse(anOrSurf);
  }

  TopOpeBRepDS_Curve aTCint1(aCint1, aTolex1);
  indCurve   = DStr.AddCurve(aTCint1);
  anInterfp1 = ChFi3d_FilPointInDS(TopAbs_FORWARD, indCurve, indPoint1, aCint1->FirstParameter());
  anInterfp2 = ChFi3d_FilPointInDS(TopAbs_REVERSED, indCurve, indPoint2, aCint1->LastParameter());
  DStr.ChangeCurveInterferences(indCurve).Append(anInterfp1);
  DStr.ChangeCurveInterferences(indCurve).Append(anInterfp2);

  // interference of aCint1 on the SurfData number anInd

  anInterfc = ChFi3d_FilCurveInDS(indCurve, indSurf1, aPCint12, anOrSurf);
  DStr.ChangeSurfaceInterferences(indSurf1).Append(anInterfc);

  // interference of aCint1 on aFace

  anOrFace = aFace.Orientation();

  if (anOrFace == anOrSD1)
  {
    anOrFace = TopAbs::Reverse(anOrSurf);
  }
  else
  {
    anOrFace = anOrSurf;
  }

  anInterfc = ChFi3d_FilCurveInDS(indCurve, indaFace, aPCint11, anOrFace);
  DStr.ChangeShapeInterferences(indaFace).Append(anInterfc);
  // ---------------------------------------------------------------
  // storage of aCline passing through aCP1onArc and aCP2NotonArc

  occ::handle<Geom_Curve> aTrCline =
    new Geom_TrimmedCurve(aCline, aCline->FirstParameter(), aCline->LastParameter());
  double             aTolerance = DStr.Curve(indLine).Tolerance();
  TopOpeBRepDS_Curve aTct3(aTrCline, aTolerance);

  indCurve = DStr.AddCurve(aTct3);

  aTrCline->D0(aTrCline->FirstParameter(), aPext1);

  if (aPext1.Distance(aCP1onArc.Point()) < aTol3d)
  {
    indPoint1 = indCP1onArc;
    indPoint2 = indCP2NotonArc;
  }
  else
  {
    indPoint1 = indCP2NotonArc;
    indPoint2 = indCP1onArc;
  }
  //  definition of the orientation of aTrCline

  aTrCline->D0(aTrCline->FirstParameter(), aP1);
  aTrCline->D0(aTrCline->LastParameter(), aP2);
  aCint1->D0(aCint1->FirstParameter(), aP3);
  aCint1->D0(aCint1->LastParameter(), aP4);

  if (aP1.Distance(aP4) > aTol3d && aP2.Distance(aP3) > aTol3d)
  {
    anOrSurf = TopAbs::Reverse(anOrSurf);
  }

  anInterfp1 = ChFi3d_FilPointInDS(TopAbs_FORWARD, indCurve, indPoint1, aTrCline->FirstParameter());
  anInterfp2 = ChFi3d_FilPointInDS(TopAbs_REVERSED, indCurve, indPoint2, aTrCline->LastParameter());
  DStr.ChangeCurveInterferences(indCurve).Append(anInterfp1);
  DStr.ChangeCurveInterferences(indCurve).Append(anInterfp2);

  // interference of aTrCline on the SurfData number anInd

  anInterfc = ChFi3d_FilCurveInDS(indCurve, indSurf1, aPClineOnSurf, anOrSurf);
  DStr.ChangeSurfaceInterferences(indSurf1).Append(anInterfc);

  // interference de ctlin par rapport a Fvoisin
  indShape = DStr.AddShape(aNeighborFace);
  anOrFace = aNeighborFace.Orientation();

  if (anOrFace == anOrSD1)
  {
    anOrFace = TopAbs::Reverse(anOrSurf);
  }
  else
  {
    anOrFace = anOrSurf;
  }

  anInterfc = ChFi3d_FilCurveInDS(indCurve, indShape, aPClineOnFace, anOrFace);
  DStr.ChangeShapeInterferences(indShape).Append(anInterfc);
}

//  Modified by Sergey KHROMOV - Thu Apr 11 12:23:40 2002 End

//==============================================================
// function : FindFace
// purpose  : attention it works only if there is only one common face
//           between P1,P2,V
//===========================================================

bool ChFi3d_Builder::FindFace(const TopoDS_Vertex&      V,
                              const ChFiDS_CommonPoint& P1,
                              const ChFiDS_CommonPoint& P2,
                              TopoDS_Face&              Fv) const
{
  TopoDS_Face Favoid;
  return FindFace(V, P1, P2, Fv, Favoid);
}

bool ChFi3d_Builder::FindFace(const TopoDS_Vertex&      V,
                              const ChFiDS_CommonPoint& P1,
                              const ChFiDS_CommonPoint& P2,
                              TopoDS_Face&              Fv,
                              const TopoDS_Face&        Favoid) const
{
  if (P1.IsVertex() || P2.IsVertex())
  {
#ifdef OCCT_DEBUG
    std::cout << "change of face on vertex" << std::endl;
#endif
  }
  if (!(P1.IsOnArc() && P2.IsOnArc()))
  {
    return false;
  }
  NCollection_List<TopoDS_Shape>::Iterator It, Jt;
  bool                                     Found = false;
  for (It.Initialize(myEFMap(P1.Arc())); It.More() && !Found; It.Next())
  {
    Fv = TopoDS::Face(It.Value());
    if (!Fv.IsSame(Favoid))
    {
      for (Jt.Initialize(myEFMap(P2.Arc())); Jt.More() && !Found; Jt.Next())
      {
        if (TopoDS::Face(Jt.Value()).IsSame(Fv))
        {
          Found = true;
        }
      }
    }
  }
#ifdef OCCT_DEBUG
  bool ContainsV = false;
  if (Found)
  {
    for (It.Initialize(myVFMap(V)); It.More(); It.Next())
    {
      if (TopoDS::Face(It.Value()).IsSame(Fv))
      {
        ContainsV = true;
        break;
      }
    }
  }
  if (!ContainsV)
  {
    std::cout << "FindFace : the extremity of the spine is not in the end face" << std::endl;
  }
#else
  (void)V; // avoid compiler warning on unused variable
#endif
  return Found;
}

//=======================================================================
// function : MoreSurfdata
// purpose  : detects if the intersection at end concerns several Surfdata
//=======================================================================
bool ChFi3d_Builder::MoreSurfdata(const int Index) const
{
  // intersection at end is created on several surfdata if :
  // - the number of surfdata concerning the vertex is more than 1.
  // - and if the last but one surfdata has one of commonpoints on one of
  // two arcs, which constitute the intersections of the face at end and of the fillet

  NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator It;
  It.Initialize(myVDataMap(Index));
  occ::handle<ChFiDS_Stripe>&                         stripe = It.ChangeValue();
  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& SeqFil =
    stripe->ChangeSetOfSurfData()->ChangeSequence();
  const TopoDS_Vertex&          Vtx     = myVDataMap.FindKey(Index);
  int                           sens    = 0;
  int                           num     = ChFi3d_IndexOfSurfData(Vtx, stripe, sens);
  bool                          isfirst = (sens == 1);
  occ::handle<ChFiDS_SurfData>& Fd      = SeqFil.ChangeValue(num);
  ChFiDS_CommonPoint&           CV1     = Fd->ChangeVertex(isfirst, 1);
  ChFiDS_CommonPoint&           CV2     = Fd->ChangeVertex(isfirst, 2);

  int         num1, num2, nbsurf;
  TopoDS_Face Fv;
  bool        inters, oksurf;
  nbsurf = stripe->SetOfSurfData()->Length();
  // Fv is the face at end
  inters = FindFace(Vtx, CV1, CV2, Fv);
  if (sens == 1)
  {
    num1 = 1;
    num2 = num1 + 1;
  }
  else
  {
    num1 = nbsurf;
    num2 = num1 - 1;
  }

  oksurf = false;

  if (nbsurf != 1 && inters)
  {

    // determination of arc1 and arc2 intersection of the fillet and the face at end

    TopoDS_Edge                              arc1, arc2;
    NCollection_List<TopoDS_Shape>::Iterator ItE;
    bool                                     trouve = false;
    for (ItE.Initialize(myVEMap(Vtx)); ItE.More() && !trouve; ItE.Next())
    {
      arc1 = TopoDS::Edge(ItE.Value());
      if (containE(Fv, arc1))
      {
        trouve = true;
      }
    }
    trouve = false;
    for (ItE.Initialize(myVEMap(Vtx)); ItE.More() && !trouve; ItE.Next())
    {
      arc2 = TopoDS::Edge(ItE.Value());
      if (containE(Fv, arc2) && !arc2.IsSame(arc1))
      {
        trouve = true;
      }
    }

    occ::handle<ChFiDS_SurfData> Fd1 = SeqFil.ChangeValue(num2);
    ChFiDS_CommonPoint&          CV3 = Fd1->ChangeVertex(isfirst, 1);
    ChFiDS_CommonPoint&          CV4 = Fd1->ChangeVertex(isfirst, 2);

    if (CV3.IsOnArc())
    {
      if (CV3.Arc().IsSame(arc1))
      {
        if (CV1.Point().Distance(CV3.Point()) < 1.e-4)
        {
          oksurf = true;
        }
      }
      else if (CV3.Arc().IsSame(arc2))
      {
        if (CV2.Point().Distance(CV3.Point()) < 1.e-4)
        {
          oksurf = true;
        }
      }
    }

    if (CV4.IsOnArc())
    {
      if (CV1.Point().Distance(CV4.Point()) < 1.e-4)
      {
        oksurf = true;
      }
      else if (CV4.Arc().IsSame(arc2))
      {
        if (CV2.Point().Distance(CV4.Point()) < 1.e-4)
        {
          oksurf = true;
        }
      }
    }
  }
  return oksurf;
}

// Case of fillets on top with 4 edges, one of them is on the same geometry as the edgeof the fillet

void ChFi3d_Builder::IntersectMoreCorner(const int Index)
{
  TopOpeBRepDS_DataStructure& DStr = myDS->ChangeDS();

#ifdef OCCT_DEBUG
  OSD_Chronometer ch; // init perf pour PerformSetOfKPart
#endif
  // The fillet is returned,
  NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator StrIt;
  StrIt.Initialize(myVDataMap(Index));
  occ::handle<ChFiDS_Stripe>                          stripe = StrIt.Value();
  const occ::handle<ChFiDS_Spine>                     spine  = stripe->Spine();
  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& SeqFil =
    stripe->ChangeSetOfSurfData()->ChangeSequence();
  // the top,
  const TopoDS_Vertex& Vtx = myVDataMap.FindKey(Index);
  // the SurfData concerned and its CommonPoints,
  int sens = 0;

  // Choose the proper SurfData
  int  num     = ChFi3d_IndexOfSurfData(Vtx, stripe, sens);
  bool isfirst = (sens == 1);
  if (isfirst)
  {
    for (; num < SeqFil.Length()
           && ((SeqFil.Value(num)->IndexOfS1() == 0) || (SeqFil.Value(num)->IndexOfS2() == 0));)
    {
      SeqFil.Remove(num); // The surplus is removed
    }
  }
  else
  {
    for (; num > 1
           && ((SeqFil.Value(num)->IndexOfS1() == 0) || (SeqFil.Value(num)->IndexOfS2() == 0));)
    {
      SeqFil.Remove(num); // The surplus is removed
      num--;
    }
  }

  occ::handle<ChFiDS_SurfData>& Fd  = SeqFil.ChangeValue(num);
  ChFiDS_CommonPoint&           CV1 = Fd->ChangeVertex(isfirst, 1);
  ChFiDS_CommonPoint&           CV2 = Fd->ChangeVertex(isfirst, 2);
  // To evaluate the cloud of new points.
  Bnd_Box box1, box2;

  // The cases of cap are processed separately from intersection.
  // ----------------------------------------------------------

  TopoDS_Face Fv, Fad, Fop, Fopbis;
  TopoDS_Edge Arcpiv, Arcprol, Arcspine, Arcprolbis;
  if (isfirst)
  {
    Arcspine = spine->Edges(1);
  }
  else
  {
    Arcspine = spine->Edges(spine->NbEdges());
  }
  TopAbs_Orientation               OArcprolbis = TopAbs_FORWARD;
  TopAbs_Orientation               OArcprolv = TopAbs_FORWARD, OArcprolop = TopAbs_FORWARD;
  int                              ICurve;
  occ::handle<BRepAdaptor_Surface> HBs  = new BRepAdaptor_Surface();
  occ::handle<BRepAdaptor_Surface> HBad = new BRepAdaptor_Surface();
  occ::handle<BRepAdaptor_Surface> HBop = new BRepAdaptor_Surface();
  BRepAdaptor_Surface&             Bs   = *HBs;
  BRepAdaptor_Surface&             Bad  = *HBad;
  BRepAdaptor_Surface&             Bop  = *HBop;
  occ::handle<Geom_Curve>          Cc;
  occ::handle<Geom2d_Curve>        Pc, Ps;
  double                           Ubid, Vbid; //,mu,Mu,mv,Mv;
  double                           Udeb = 0., Ufin = 0.;
  // gp_Pnt2d UVf1,UVl1,UVf2,UVl2;
  // double Du,Dv,Step;
  bool inters  = true;
  int  IFadArc = 1, IFopArc = 2;
  Fop = TopoDS::Face(DStr.Shape(Fd->Index(IFopArc)));
  TopExp_Explorer ex;

#ifdef OCCT_DEBUG
  ChFi3d_InitChron(ch); // init perf condition
#endif
  {
    if (!CV1.IsOnArc() && !CV2.IsOnArc())
    {
      throw Standard_Failure("Corner intersmore : no point on arc");
    }
    else if (CV1.IsOnArc() && CV2.IsOnArc())
    {
      bool sur2 = false;
      for (ex.Init(CV1.Arc(), TopAbs_VERTEX); ex.More(); ex.Next())
      {
        if (Vtx.IsSame(ex.Current()))
        {
          break;
        }
      }
      for (ex.Init(CV2.Arc(), TopAbs_VERTEX); ex.More(); ex.Next())
      {
        if (Vtx.IsSame(ex.Current()))
        {
          sur2 = true;
          break;
        }
      }
      if (sur2)
      {
        IFadArc = 2;
      }
    }
    else if (CV2.IsOnArc())
    {
      IFadArc = 2;
    }
    IFopArc = 3 - IFadArc;

    Arcpiv = Fd->Vertex(isfirst, IFadArc).Arc();
    Fad    = TopoDS::Face(DStr.Shape(Fd->Index(IFadArc)));
    Fop    = TopoDS::Face(DStr.Shape(Fd->Index(IFopArc)));
    NCollection_List<TopoDS_Shape>::Iterator It;
    // The face at end is returned without control of its unicity.
    for (It.Initialize(myEFMap(Arcpiv)); It.More(); It.Next())
    {
      if (!Fad.IsSame(It.Value()))
      {
        Fv = TopoDS::Face(It.Value());
        break;
      }
    }

    // does the face at end contain the Vertex ?
    bool isinface = false;
    for (ex.Init(Fv, TopAbs_VERTEX); ex.More(); ex.Next())
    {
      if (ex.Current().IsSame(Vtx))
      {
        isinface = true;
        break;
      }
    }
    if (!isinface)
    {
      IFadArc = 3 - IFadArc;
      IFopArc = 3 - IFopArc;
      Arcpiv  = Fd->Vertex(isfirst, IFadArc).Arc();
      Fad     = TopoDS::Face(DStr.Shape(Fd->Index(IFadArc)));
      Fop     = TopoDS::Face(DStr.Shape(Fd->Index(IFopArc)));
      // NCollection_List<TopoDS_Shape>::Iterator It;
      // The face at end is returned without control of its unicity.
      for (It.Initialize(myEFMap(Arcpiv)); It.More(); It.Next())
      {
        if (!Fad.IsSame(It.Value()))
        {
          Fv = TopoDS::Face(It.Value());
          break;
        }
      }
    }

    if (Fv.IsNull())
    {
      throw StdFail_NotDone("OneCorner : face at end is not found");
    }

    Fv.Orientation(TopAbs_FORWARD);
    Fad.Orientation(TopAbs_FORWARD);

    // In the same way the edge to be extended is returned.
    for (It.Initialize(myVEMap(Vtx)); It.More() && Arcprol.IsNull(); It.Next())
    {
      if (!Arcpiv.IsSame(It.Value()))
      {
        for (ex.Init(Fv, TopAbs_EDGE); ex.More(); ex.Next())
        {
          if (It.Value().IsSame(ex.Current()))
          {
            Arcprol   = TopoDS::Edge(It.Value());
            OArcprolv = ex.Current().Orientation();
            break;
          }
        }
      }
    }

    // Guard: Arcprol may be null if the loop above found no matching edge.
    if (Arcprol.IsNull())
    {
      throw StdFail_NotDone("IntersectMoreCorner: edge to be extended is not found");
    }

    // Fopbis is the face containing the trace of fillet CP.Arc() which of does not contain Vtx.
    // Normally Fobis is either the same as Fop (cylinder), or Fobis is G1 with Fop.
    Fopbis.Orientation(TopAbs_FORWARD);

    // Fop calls the 4th face non-used for the vertex
    cherche_face(myVFMap(Vtx), Arcprol, Fad, Fv, Fv, Fopbis);
    Fop.Orientation(TopAbs_FORWARD);
    for (ex.Init(Fopbis, TopAbs_EDGE); ex.More(); ex.Next())
    {
      if (Arcprol.IsSame(ex.Current()))
      {
        OArcprolop = ex.Current().Orientation();
        break;
      }
    }
    TopoDS_Face               FFv;
    double                    tol;
    int                       prol;
    BRep_Builder              BRE;
    occ::handle<Geom_Surface> Sface;
    Sface = BRep_Tool::Surface(Fv);
    ChFi3d_ExtendSurface(Sface, prol);
    tol = BRep_Tool::Tolerance(Fv);
    BRE.MakeFace(FFv, Sface, tol);
    if (prol)
    {
      Bs.Initialize(FFv, false);
      DStr.SetNewSurface(Fv, Sface);
    }
    else
    {
      Bs.Initialize(Fv, false);
    }
    Bad.Initialize(Fad);
    Bop.Initialize(Fop);
  }
  // it is necessary to modify the CommonPoint
  // in the space and its parameter in FaceInterference.
  // So both of them are returned in references
  // non const. Attention the modifications are done behind
  // CV1,CV2,Fi1,Fi2.
  ChFiDS_CommonPoint&      CPopArc = Fd->ChangeVertex(isfirst, IFopArc);
  ChFiDS_FaceInterference& FiopArc = Fd->ChangeInterference(IFopArc);
  ChFiDS_CommonPoint&      CPadArc = Fd->ChangeVertex(isfirst, IFadArc);
  ChFiDS_FaceInterference& FiadArc = Fd->ChangeInterference(IFadArc);
  // the parameter of the vertex is initialized with the value
  // of its opposing vertex (point on arc).
  double                           wop = Fd->ChangeInterference(IFadArc).Parameter(isfirst);
  occ::handle<Geom_Curve>          c3df;
  occ::handle<GeomAdaptor_Surface> HGs =
    new GeomAdaptor_Surface(DStr.Surface(Fd->Surf()).Surface());
  gp_Pnt2d p2dbout;
  {

    // add here more or less restrictive criteria to
    // decide if the intersection with face is done at the
    // extended end or if there will be a cap on sharp end.
    c3df                              = DStr.Curve(FiopArc.LineIndex()).Curve();
    double                         uf = FiopArc.FirstParameter();
    double                         ul = FiopArc.LastParameter();
    occ::handle<GeomAdaptor_Curve> Hc3df;
    if (c3df->IsPeriodic())
    {
      Hc3df = new GeomAdaptor_Curve(c3df);
    }
    else
    {
      Hc3df = new GeomAdaptor_Curve(c3df, uf, ul);
    }
    inters = Update(HBs, Hc3df, FiopArc, CPopArc, p2dbout, isfirst, wop);
    //  Modified by Sergey KHROMOV - Fri Dec 21 18:08:27 2001 Begin
    //  if(!inters && BRep_Tool::Continuity(Arcprol,Fv,Fop) != GeomAbs_C0){
    if (!inters && ChFi3d::IsTangentFaces(Arcprol, Fv, Fop))
    {
      //  Modified by Sergey KHROMOV - Fri Dec 21 18:08:29 2001 End
      // Arcprol is an edge of tangency, ultimate adjustment by an extrema curve/curve is attempted.
      double                    ff, ll;
      occ::handle<Geom2d_Curve> gpcprol = BRep_Tool::CurveOnSurface(Arcprol, Fv, ff, ll);
      if (gpcprol.IsNull())
      {
        throw Standard_ConstructionError("Failed to get p-curve of edge");
      }
      occ::handle<Geom2dAdaptor_Curve> pcprol  = new Geom2dAdaptor_Curve(gpcprol);
      double                           partemp = BRep_Tool::Parameter(Vtx, Arcprol);
      inters =
        Update(HBs, pcprol, HGs, FiopArc, CPopArc, p2dbout, isfirst, partemp, wop, 10 * tolapp3d);
    }
    occ::handle<BRepAdaptor_Curve2d> pced = new BRepAdaptor_Curve2d();
    pced->Initialize(CPadArc.Arc(), Fv);
    Update(HBs, pced, HGs, FiadArc, CPadArc, isfirst);
  }
#ifdef OCCT_DEBUG
  ChFi3d_ResultChron(ch, t_same); // result perf condition if (same)
  ChFi3d_InitChron(ch);           // init perf condition if (inters)
#endif

  TopoDS_Edge                    edgecouture;
  bool                           couture, intcouture = false;
  double                         tolreached = tolapp3d;
  double                         par1 = 0., par2 = 0.;
  int                            indpt = 0, Icurv1 = 0, Icurv2 = 0;
  occ::handle<Geom_TrimmedCurve> curv1, curv2;
  occ::handle<Geom2d_Curve>      c2d1, c2d2;

  int Isurf = Fd->Surf();

  if (inters)
  {
    HGs                                = ChFi3d_BoundSurf(DStr, Fd, 1, 2);
    const ChFiDS_FaceInterference& Fi1 = Fd->InterferenceOnS1();
    const ChFiDS_FaceInterference& Fi2 = Fd->InterferenceOnS2();
    NCollection_Array1<double>     Pardeb(1, 4), Parfin(1, 4);
    gp_Pnt2d                       pfil1, pfac1, pfil2, pfac2;
    occ::handle<Geom2d_Curve>      Hc1, Hc2;
    if (IFopArc == 1)
    {
      pfac1 = p2dbout;
    }
    else
    {
      Hc1 = BRep_Tool::CurveOnSurface(CV1.Arc(), Fv, Ubid, Ubid);
      if (Hc1.IsNull())
      {
        throw Standard_ConstructionError("Failed to get p-curve of edge");
      }
      pfac1 = Hc1->Value(CV1.ParameterOnArc());
    }
    if (IFopArc == 2)
    {
      pfac2 = p2dbout;
    }
    else
    {
      Hc2 = BRep_Tool::CurveOnSurface(CV2.Arc(), Fv, Ubid, Ubid);
      if (Hc2.IsNull())
      {
        throw Standard_ConstructionError("Failed to get p-curve of edge");
      }
      pfac2 = Hc2->Value(CV2.ParameterOnArc());
    }
    if (Fi1.LineIndex() != 0)
    {
      pfil1 = Fi1.PCurveOnSurf()->Value(Fi1.Parameter(isfirst));
    }
    else
    {
      pfil1 = Fi1.PCurveOnSurf()->Value(Fi1.Parameter(!isfirst));
    }
    if (Fi2.LineIndex() != 0)
    {
      pfil2 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(isfirst));
    }
    else
    {
      pfil2 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(!isfirst));
    }
    ChFi3d_Recale(Bs, pfac1, pfac2, (IFadArc == 1));
    Pardeb(1) = pfil1.X();
    Pardeb(2) = pfil1.Y();
    Pardeb(3) = pfac1.X();
    Pardeb(4) = pfac1.Y();
    Parfin(1) = pfil2.X();
    Parfin(2) = pfil2.Y();
    Parfin(3) = pfac2.X();
    Parfin(4) = pfac2.Y();
    double uu1, uu2, vv1, vv2;
    ChFi3d_Boite(pfac1, pfac2, uu1, uu2, vv1, vv2);
    ChFi3d_BoundFac(Bs, uu1, uu2, vv1, vv2);

    if (!ChFi3d_ComputeCurves(HGs, HBs, Pardeb, Parfin, Cc, Ps, Pc, tolapp3d, tol2d, tolreached))
    {
      throw Standard_Failure("OneCorner : failed calculation intersection");
    }

    Udeb = Cc->FirstParameter();
    Ufin = Cc->LastParameter();

    // check if the curve has an intersection with sewing edge

    ChFi3d_Couture(Fv, couture, edgecouture);

    if (couture && !BRep_Tool::Degenerated(edgecouture))
    {

      // double Ubid,Vbid;
      occ::handle<Geom_Curve>        C     = BRep_Tool::Curve(edgecouture, Ubid, Vbid);
      occ::handle<Geom_TrimmedCurve> Ctrim = new Geom_TrimmedCurve(C, Ubid, Vbid);
      GeomAdaptor_Curve              cur1(Ctrim->BasisCurve());
      GeomAdaptor_Curve              cur2(Cc);
      Extrema_ExtCC                  extCC(cur1, cur2);
      if (extCC.IsDone() && extCC.NbExt() != 0)
      {
        int    imin     = 0;
        double dist2min = RealLast();
        for (int i = 1; i <= extCC.NbExt(); i++)
        {
          if (extCC.SquareDistance(i) < dist2min)
          {
            dist2min = extCC.SquareDistance(i);
            imin     = i;
          }
        }
        if (dist2min <= Precision::SquareConfusion())
        {
          Extrema_POnCurv ponc1, ponc2;
          extCC.Points(imin, ponc1, ponc2);
          par1       = ponc1.Parameter();
          par2       = ponc2.Parameter();
          double Tol = 1.e-4;
          if (std::abs(par2 - Udeb) > Tol && std::abs(Ufin - par2) > Tol)
          {
            gp_Pnt             P1 = ponc1.Value();
            TopOpeBRepDS_Point tpoint(P1, Tol);
            indpt      = DStr.AddPoint(tpoint);
            intcouture = true;
            curv1      = new Geom_TrimmedCurve(Cc, Udeb, par2);
            curv2      = new Geom_TrimmedCurve(Cc, par2, Ufin);
            TopOpeBRepDS_Curve tcurv1(curv1, tolreached);
            TopOpeBRepDS_Curve tcurv2(curv2, tolreached);
            Icurv1 = DStr.AddCurve(tcurv1);
            Icurv2 = DStr.AddCurve(tcurv2);
          }
        }
      }
    }
  }

  else
  {
    throw Standard_NotImplemented("OneCorner : cap not written");
  }
  int                IShape = DStr.AddShape(Fv);
  TopAbs_Orientation Et     = TopAbs_FORWARD;
  if (IFadArc == 1)
  {
    TopExp_Explorer Exp;
    for (Exp.Init(Fv.Oriented(TopAbs_FORWARD), TopAbs_EDGE); Exp.More(); Exp.Next())
    {
      if (Exp.Current().IsSame(CV1.Arc()))
      {
        Et = TopAbs::Reverse(TopAbs::Compose(Exp.Current().Orientation(), CV1.TransitionOnArc()));
        break;
      }
    }
  }
  else
  {
    TopExp_Explorer Exp;
    for (Exp.Init(Fv.Oriented(TopAbs_FORWARD), TopAbs_EDGE); Exp.More(); Exp.Next())
    {
      if (Exp.Current().IsSame(CV2.Arc()))
      {
        Et = TopAbs::Compose(Exp.Current().Orientation(), CV2.TransitionOnArc());
        break;
      }
    }

    //
  }

#ifdef OCCT_DEBUG
  ChFi3d_ResultChron(ch, t_inter); // result perf condition if (inter)
  ChFi3d_InitChron(ch);            // init perf condition  if ( inters)
#endif

  stripe->SetIndexPoint(ChFi3d_IndexPointInDS(CV1, DStr), isfirst, 1);
  stripe->SetIndexPoint(ChFi3d_IndexPointInDS(CV2, DStr), isfirst, 2);

  if (!intcouture)
  {
    // there is no intersection with edge of sewing
    // curve Cc is stored in the stripe
    // the storage in the DS is done by FILDS.

    TopOpeBRepDS_Curve Tc(Cc, tolreached);
    ICurve = DStr.AddCurve(Tc);
    occ::handle<TopOpeBRepDS_SurfaceCurveInterference> Interfc =
      ChFi3d_FilCurveInDS(ICurve, IShape, Pc, Et);
    DStr.ChangeShapeInterferences(IShape).Append(Interfc);
    stripe->ChangePCurve(isfirst) = Ps;
    stripe->SetCurve(ICurve, isfirst);
    stripe->SetParameters(isfirst, Udeb, Ufin);
  }
  else
  {
    // curves curv1 and curv2 are stored in the DS
    // these curves are not reconstructed by FILDS as
    // stripe->InDS(isfirst) is placed;

    // interferences of curv1 and curv2 on Fv
    ComputeCurve2d(curv1, Fv, c2d1);
    occ::handle<TopOpeBRepDS_SurfaceCurveInterference> InterFv;
    InterFv = ChFi3d_FilCurveInDS(Icurv1, IShape, c2d1, Et);
    DStr.ChangeShapeInterferences(IShape).Append(InterFv);
    ComputeCurve2d(curv2, Fv, c2d2);
    InterFv = ChFi3d_FilCurveInDS(Icurv2, IShape, c2d2, Et);
    DStr.ChangeShapeInterferences(IShape).Append(InterFv);
    // interferences of curv1 and curv2 on Isurf
    if (Fd->Orientation() == Fv.Orientation())
    {
      Et = TopAbs::Reverse(Et);
    }
    c2d1    = new Geom2d_TrimmedCurve(Ps, Udeb, par2);
    InterFv = ChFi3d_FilCurveInDS(Icurv1, Isurf, c2d1, Et);
    DStr.ChangeSurfaceInterferences(Isurf).Append(InterFv);
    c2d2    = new Geom2d_TrimmedCurve(Ps, par2, Ufin);
    InterFv = ChFi3d_FilCurveInDS(Icurv2, Isurf, c2d2, Et);
    DStr.ChangeSurfaceInterferences(Isurf).Append(InterFv);

    // limitation of the sewing edge
    int                                              Iarc = DStr.AddShape(edgecouture);
    occ::handle<TopOpeBRepDS_CurvePointInterference> Interfedge;
    TopAbs_Orientation                               ori;
    TopoDS_Vertex                                    Vdeb, Vfin;
    Vdeb = TopExp::FirstVertex(edgecouture);
    Vfin = TopExp::LastVertex(edgecouture);
    double pard, parf;
    pard = BRep_Tool::Parameter(Vdeb, edgecouture);
    parf = BRep_Tool::Parameter(Vfin, edgecouture);
    if (std::abs(par1 - pard) < std::abs(parf - par1))
    {
      ori = TopAbs_FORWARD;
    }
    else
    {
      ori = TopAbs_REVERSED;
    }
    Interfedge = ChFi3d_FilPointInDS(ori, Iarc, indpt, par1);
    DStr.ChangeShapeInterferences(Iarc).Append(Interfedge);

    // creation of CurveInterferences from Icurv1 and Icurv2
    stripe->InDS(isfirst);
    int                                              ind1 = stripe->IndexPoint(isfirst, 1);
    int                                              ind2 = stripe->IndexPoint(isfirst, 2);
    occ::handle<TopOpeBRepDS_CurvePointInterference> interfprol =
      ChFi3d_FilPointInDS(TopAbs_FORWARD, Icurv1, ind1, Udeb);
    DStr.ChangeCurveInterferences(Icurv1).Append(interfprol);
    interfprol = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv1, indpt, par2);
    DStr.ChangeCurveInterferences(Icurv1).Append(interfprol);
    interfprol = ChFi3d_FilPointInDS(TopAbs_FORWARD, Icurv2, indpt, par2);
    DStr.ChangeCurveInterferences(Icurv2).Append(interfprol);
    interfprol = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv2, ind2, Ufin);
    DStr.ChangeCurveInterferences(Icurv2).Append(interfprol);
  }

  ChFi3d_EnlargeBox(HBs, Pc, Udeb, Ufin, box1, box2);

  if (inters)
  {
    //

    // The small end of curve missing for the extension
    // of the face at end and the limitation of the opposing face is added.

    // Above all the points cut the points with the edge of the spine.
    int                IArcspine = DStr.AddShape(Arcspine);
    int                IVtx      = DStr.AddShape(Vtx);
    TopAbs_Orientation OVtx2     = TopAbs_FORWARD;
    TopAbs_Orientation OVtx      = TopAbs_FORWARD;
    for (ex.Init(Arcspine.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); ex.More(); ex.Next())
    {
      if (Vtx.IsSame(ex.Current()))
      {
        OVtx = ex.Current().Orientation();
        break;
      }
    }
    OVtx                                                    = TopAbs::Reverse(OVtx);
    double                                           parVtx = BRep_Tool::Parameter(Vtx, Arcspine);
    occ::handle<TopOpeBRepDS_CurvePointInterference> interfv =
      ChFi3d_FilVertexInDS(OVtx, IArcspine, IVtx, parVtx);
    DStr.ChangeShapeInterferences(IArcspine).Append(interfv);

    // Modif of lvt to find the suite of Arcprol in the other face
    {
      NCollection_List<TopoDS_Shape>::Iterator It;
      for (It.Initialize(myVEMap(Vtx)); It.More(); It.Next())
      {
        if (!(Arcprol.IsSame(It.Value()) || Arcspine.IsSame(It.Value())
              || Arcpiv.IsSame(It.Value())))
        {
          Arcprolbis = TopoDS::Edge(It.Value());
          break;
        }
      }
    }
    // end of modif

    // Guard: Arcprolbis may be null if myVEMap(Vtx) contained only
    // Arcprol, Arcspine, and Arcpiv (e.g. when topology maps carry stale
    // data from shared TShape pointers after prior operations).
    if (Arcprolbis.IsNull())
    {
      throw Standard_ConstructionError(
        "IntersectMoreCorner: continuation edge (Arcprolbis) is not found");
    }

    // Now the missing curves are constructed.
    for (ex.Init(Arcprolbis.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); ex.More(); ex.Next())
    {
      if (Vtx.IsSame(ex.Current()))
      {
        OVtx2 = ex.Current().Orientation();
        break;
      }
    }
    for (ex.Init(Arcprol.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); ex.More(); ex.Next())
    {
      if (Vtx.IsSame(ex.Current()))
      {
        OVtx = ex.Current().Orientation();
        break;
      }
    }
    // it is checked if Fop has a sewing edge

    //     TopoDS_Edge edgecouture;
    //     bool couture;
    ChFi3d_Couture(Fop, couture, edgecouture);
    occ::handle<Geom2d_Curve> Hc;
    //    parVtx = BRep_Tool::Parameter(Vtx,Arcprol);
    const ChFiDS_FaceInterference& Fiop = Fd->Interference(IFopArc);
    gp_Pnt2d                       pop1, pop2, pv1, pv2;
    // deb modif
    parVtx = BRep_Tool::Parameter(Vtx, Arcprolbis);
    //  Modified by skv - Thu Aug 21 11:55:58 2008 OCC20222 Begin
    //    if(Fop.IsSame(Fopbis)) OArcprolbis = OArcprolop;
    //    else OArcprolbis = Arcprolbis.Orientation();
    if (Fop.IsSame(Fopbis))
    {
      OArcprolbis = OArcprolop;
    }
    else
    {
      for (ex.Init(Fop, TopAbs_EDGE); ex.More(); ex.Next())
      {
        if (Arcprolbis.IsSame(ex.Current()))
        {
          OArcprolbis = ex.Current().Orientation();
          break;
        }
      }
    }
    //  Modified by skv - Thu Aug 21 11:55:58 2008 OCC20222 End
    // fin modif
    Hc = BRep_Tool::CurveOnSurface(Arcprolbis, Fop, Ubid, Ubid);
    if (Hc.IsNull())
    {
      throw Standard_ConstructionError("Failed to get p-curve of edge");
    }
    pop1 = Hc->Value(parVtx);
    pop2 = Fiop.PCurveOnFace()->Value(Fiop.Parameter(isfirst));
    Hc   = BRep_Tool::CurveOnSurface(Arcprol, Fv, Ubid, Ubid);
    if (Hc.IsNull())
    {
      throw Standard_ConstructionError("Failed to get p-curve of edge");
    }
    // modif
    parVtx = BRep_Tool::Parameter(Vtx, Arcprol);
    // fin modif
    pv1 = Hc->Value(parVtx);
    pv2 = p2dbout;
    ChFi3d_Recale(Bs, pv1, pv2, true);
    NCollection_Array1<double> Pardeb(1, 4), Parfin(1, 4);
    Pardeb(1) = pop1.X();
    Pardeb(2) = pop1.Y();
    Pardeb(3) = pv1.X();
    Pardeb(4) = pv1.Y();
    Parfin(1) = pop2.X();
    Parfin(2) = pop2.Y();
    Parfin(3) = pv2.X();
    Parfin(4) = pv2.Y();
    double uu1, uu2, vv1, vv2;
    ChFi3d_Boite(pv1, pv2, uu1, uu2, vv1, vv2);
    ChFi3d_BoundFac(Bs, uu1, uu2, vv1, vv2);
    ChFi3d_Boite(pop1, pop2, uu1, uu2, vv1, vv2);
    ChFi3d_BoundFac(Bop, uu1, uu2, vv1, vv2);

    occ::handle<Geom_Curve>   zob3d;
    occ::handle<Geom2d_Curve> zob2dop, zob2dv;
    //    double tolreached;
    if (!ChFi3d_ComputeCurves(HBop,
                              HBs,
                              Pardeb,
                              Parfin,
                              zob3d,
                              zob2dop,
                              zob2dv,
                              tolapp3d,
                              tol2d,
                              tolreached))
    {
      throw Standard_Failure("OneCorner : echec calcul intersection");
    }

    Udeb = zob3d->FirstParameter();
    Ufin = zob3d->LastParameter();
    TopOpeBRepDS_Curve Zob(zob3d, tolreached);
    int                IZob = DStr.AddCurve(Zob);

    // it is not determined if the curve has an intersection with the sewing edge

    {
      Et = TopAbs::Reverse(TopAbs::Compose(OVtx, OArcprolv));
      int                                                Iop = DStr.AddShape(Fop);
      occ::handle<TopOpeBRepDS_SurfaceCurveInterference> InterFv =
        ChFi3d_FilCurveInDS(IZob, IShape, zob2dv, Et);
      DStr.ChangeShapeInterferences(IShape).Append(InterFv);
      // OVtx = TopAbs::Reverse(OVtx);
      //  Modified by skv - Thu Aug 21 11:55:58 2008 OCC20222 Begin
      //      Et = TopAbs::Reverse(TopAbs::Compose(OVtx,OArcprolbis));
      Et = TopAbs::Reverse(TopAbs::Compose(OVtx2, OArcprolbis));
      //  Modified by skv - Thu Aug 21 11:55:58 2008 OCC20222 End
      // OVtx = TopAbs::Reverse(OVtx);
      //      Et = TopAbs::Reverse(Et);
      occ::handle<TopOpeBRepDS_SurfaceCurveInterference> Interfop =
        ChFi3d_FilCurveInDS(IZob, Iop, zob2dop, Et);
      DStr.ChangeShapeInterferences(Iop).Append(Interfop);
      occ::handle<TopOpeBRepDS_CurvePointInterference> interfprol =
        ChFi3d_FilVertexInDS(TopAbs_FORWARD, IZob, IVtx, Udeb);
      DStr.ChangeCurveInterferences(IZob).Append(interfprol);
      int icc    = stripe->IndexPoint(isfirst, IFopArc);
      interfprol = ChFi3d_FilPointInDS(TopAbs_REVERSED, IZob, icc, Ufin);
      DStr.ChangeCurveInterferences(IZob).Append(interfprol);
    }
  }
  ChFi3d_EnlargeBox(DStr, stripe, Fd, box1, box2, isfirst);
  if (CV1.IsOnArc())
  {
    ChFi3d_EnlargeBox(CV1.Arc(), myEFMap(CV1.Arc()), CV1.ParameterOnArc(), box1);
  }
  if (CV2.IsOnArc())
  {
    ChFi3d_EnlargeBox(CV2.Arc(), myEFMap(CV2.Arc()), CV2.ParameterOnArc(), box2);
  }
  if (!CV1.IsVertex())
  {
    ChFi3d_SetPointTolerance(DStr, box1, stripe->IndexPoint(isfirst, 1));
  }
  if (!CV2.IsVertex())
  {
    ChFi3d_SetPointTolerance(DStr, box2, stripe->IndexPoint(isfirst, 2));
  }

#ifdef OCCT_DEBUG
  ChFi3d_ResultChron(ch, t_sameinter); // result perf condition if (same &&inter)
#endif
}
