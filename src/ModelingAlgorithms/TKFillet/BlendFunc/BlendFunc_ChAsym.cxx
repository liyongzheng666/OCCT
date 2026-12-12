// Created on: 1998-06-02
// Created by: Philippe NOUAILLE
// Copyright (c) 1998-1999 Matra Datavision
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

#include <Blend_Point.hxx>
#include <BlendFunc.hxx>
#include <BlendFunc_ChAsym.hxx>
#include <BlendFunc_RefEdgeAngChamf.hxx>
#include <ElCLib.hxx>
#include <ElSLib.hxx>
#include <Extrema_ExtPS.hxx>
#include <Extrema_GenLocateExtPS.hxx>
#include <GeomAbs_SurfaceType.hxx>
#include <gp_Lin.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>
#include <math_Gauss.hxx>
#include <math_Matrix.hxx>
#include <math_SVD.hxx>
#include <Precision.hxx>
#include <Standard_NotImplemented.hxx>

#include <cstdlib>

namespace
{

bool useSpineTangentAngle()
{
  return BlendFunc_GetChamferAngleMode() == BlendFunc_ChamferAngleMode::SpineTangent;
}

bool useChord10x10Angle()
{
  return BlendFunc_GetChamferAngleMode() == BlendFunc_ChamferAngleMode::Chord10x10;
}

bool useSwParityAngle()
{
  return BlendFunc_GetChamferAngleMode() == BlendFunc_ChamferAngleMode::SwParity;
}

//! Evaluates unit normal N = s * unit(d1u x d1v) and its Weingarten derivatives dN/du, dN/dv.
bool evalUnitNormalD2(const gp_Vec& theDu,
                      const gp_Vec& theDv,
                      const gp_Vec& theD2u,
                      const gp_Vec& theD2v,
                      const gp_Vec& theD2uv,
                      const double  theNormSign,
                      const bool    theNeedD2,
                      gp_Vec&       theN,
                      gp_Vec&       theDNdu,
                      gp_Vec&       theDNdv)
{
  const gp_Vec aRaw  = theDu.Crossed(theDv);
  const double aNorm = aRaw.Magnitude();
  if (aNorm <= 1.e-15)
  {
    return false;
  }
  const double aInv = theNormSign / aNorm;
  theN              = aRaw * aInv;
  if (theNeedD2)
  {
    const gp_Vec aDRawDu = theD2u.Crossed(theDv) + theDu.Crossed(theD2uv);
    const gp_Vec aDRawDv = theD2uv.Crossed(theDv) + theDu.Crossed(theD2v);
    theDNdu              = (aDRawDu - theN.Dot(aDRawDu) * theN) * aInv;
    theDNdv              = (aDRawDv - theN.Dot(aDRawDv) * theN) * aInv;
  }
  else
  {
    theDNdu = gp_Vec(0., 0., 0.);
    theDNdv = gp_Vec(0., 0., 0.);
  }
  return true;
}

//! Computes exact -dF/dw (right-hand side secmember for IsSolution & Section tangents)
//! in SwParity (B1 dual-regime) mode.
bool computeSwParitySecMember(const occ::handle<Adaptor3d_Surface>& theS1,
                              const occ::handle<Adaptor3d_Surface>& theS2,
                              const occ::handle<Adaptor3d_Curve>&   theSpine,
                              const double                          theParam,
                              const double                          theDist,
                              const double                          theAngle,
                              const int                             theChoix,
                              const double                          theU1,
                              const double                          theV1,
                              const double                          theU2,
                              const double                          theV2,
                              gp_Pnt&                               thePt1,
                              gp_Vec&                               theD1u1,
                              gp_Vec&                               theD1v1,
                              gp_Pnt&                               thePt2,
                              gp_Vec&                               theD1u2,
                              gp_Vec&                               theD1v2,
                              math_Vector&                          theSecMember,
                              BlendFunc_ChamferRegime&              theRegimeOut,
                              gp_Vec&                               theNBevOut,
                              gp_Pnt&                               thePtGuiOut,
                              gp_Vec&                               theN1Out,
                              gp_Vec&                               theN2Out)
{
  gp_Vec aD1Gui;
  theSpine->D1(theParam, thePtGuiOut, aD1Gui);
  gp_Vec aNp = aD1Gui.Normalized();
  if (theChoix % 2 != 0)
  {
    aNp.Reverse();
  }

  theS1->D1(theU1, theV1, thePt1, theD1u1, theD1v1);
  theS2->D1(theU2, theV2, thePt2, theD1u2, theD1v2);

  double aS1 = 1.0, aS2 = 1.0;
  BlendFunc_GetInwardSignsFromChoix(theChoix, aS1, aS2);

  gp_Vec aDummy(0., 0., 0.);
  if (!evalUnitNormalD2(theD1u1, theD1v1, aDummy, aDummy, aDummy, aS1, false, theN1Out, aDummy, aDummy)
      || !evalUnitNormalD2(theD1u2, theD1v2, aDummy, aDummy, aDummy, aS2, false, theN2Out, aDummy, aDummy))
  {
    return false;
  }

  const gp_Vec aM     = theN1Out.Crossed(theN2Out);
  const double aNormM = aM.Magnitude();
  if (aNormM <= 1.e-15)
  {
    return false;
  }
  const double aSignM = (aM.Dot(aNp) >= 0.0) ? 1.0 : -1.0;
  const gp_Vec aMHat  = aM * (aSignM / aNormM);

  gp_Vec aN1S, aDN1SDw, aN2S, aDN2SDw;
  if (!BlendFunc_EvalSpineUnitNormal(theS1, thePtGuiOut, aD1Gui, theU1, theV1, aS1, true, aN1S, aDN1SDw)
      || !BlendFunc_EvalSpineUnitNormal(theS2, thePtGuiOut, aD1Gui, theU2, theV2, aS2, true, aN2S, aDN2SDw))
  {
    return false;
  }

  const BlendFunc_SwWedgeParams aWP =
    BlendFunc_ComputeSwWedgeParams(aN1S, aDN1SDw, aN2S, aDN2SDw, theDist, theAngle, 1);
  if (!aWP.IsValid)
  {
    return false;
  }
  theNBevOut = aWP.NBev;

  theRegimeOut = BlendFunc_SelectSwRegimeB1(theS1,
                                            theS2,
                                            theSpine,
                                            theParam,
                                            theDist,
                                            theAngle,
                                            1,
                                            aS1,
                                            aS2,
                                            theU1,
                                            theV1,
                                            theU2,
                                            theV2);

  if (theRegimeOut == BlendFunc_ChamferRegime::SwRegime2Offset)
  {
    const gp_Vec aDF24Dw = aWP.DR1Ds * theN1Out - aWP.DR2Ds * theN2Out;
    theSecMember(1)      = aD1Gui.Dot(aMHat);
    theSecMember(2)      = -aDF24Dw.X();
    theSecMember(3)      = -aDF24Dw.Y();
    theSecMember(4)      = -aDF24Dw.Z();
  }
  else
  {
    const gp_Vec aP1S(thePtGuiOut, thePt1);
    const gp_Vec aP2S(thePtGuiOut, thePt2);
    theSecMember(1) = aD1Gui.Dot(aMHat);
    theSecMember(2) = aD1Gui.Dot(aMHat);
    theSecMember(3) = aD1Gui.Dot(aWP.NBev) - aP1S.Dot(aWP.DNBevDs);
    theSecMember(4) = aD1Gui.Dot(aWP.NBev) - aP2S.Dot(aWP.DNBevDs);
  }
  return true;
}

//! Evaluates surface normal N = dS1/du x dS1/dv of S1 at the spine point ptgui
//! (and optionally its derivative dN/dw along the spine tangent d1gui).
bool evalSpineNormalOnS1(const occ::handle<Adaptor3d_Surface>& theS1,
                         const gp_Pnt&                         thePtGui,
                         const gp_Vec&                         theD1Gui,
                         const double                          theUSeed,
                         const double                          theVSeed,
                         const bool                            theNeedDeriv,
                         gp_Vec&                               theNormal,
                         gp_Vec&                               theDNormalDw,
                         double&                               theNorDu,
                         double&                               theNorDv)
{
  const GeomAbs_SurfaceType aType = theS1->GetType();
  double                    aUg   = theUSeed;
  double                    aVg   = theVSeed;
  bool                      aFound = false;

  if (aType == GeomAbs_Plane)
  {
    gp_Pnt aTmp;
    gp_Vec aDu, aDv;
    theS1->D1(theUSeed, theVSeed, aTmp, aDu, aDv);
    theNormal    = aDu.Crossed(aDv);
    theDNormalDw = gp_Vec(0., 0., 0.);
    theNorDu     = aDu.Magnitude();
    theNorDv     = aDv.Magnitude();
    return true;
  }

  switch (aType)
  {
    case GeomAbs_Cylinder:
      ElSLib::Parameters(theS1->Cylinder(), thePtGui, aUg, aVg);
      aFound = (theS1->Value(aUg, aVg).SquareDistance(thePtGui) < 1.e-6);
      break;
    case GeomAbs_Cone:
      ElSLib::Parameters(theS1->Cone(), thePtGui, aUg, aVg);
      aFound = (theS1->Value(aUg, aVg).SquareDistance(thePtGui) < 1.e-6);
      break;
    case GeomAbs_Sphere:
      ElSLib::Parameters(theS1->Sphere(), thePtGui, aUg, aVg);
      aFound = (theS1->Value(aUg, aVg).SquareDistance(thePtGui) < 1.e-6);
      break;
    case GeomAbs_Torus:
      ElSLib::Parameters(theS1->Torus(), thePtGui, aUg, aVg);
      aFound = (theS1->Value(aUg, aVg).SquareDistance(thePtGui) < 1.e-6);
      break;
    default:
      break;
  }

  if (!aFound)
  {
    const double           aTolU = theS1->UResolution(1.e-7);
    const double           aTolV = theS1->VResolution(1.e-7);
    Extrema_GenLocateExtPS aLoc(*theS1, aTolU, aTolV);
    aLoc.Perform(thePtGui, theUSeed, theVSeed);
    if (aLoc.IsDone() && aLoc.SquareDistance() < 1.e-4)
    {
      aLoc.Point().Parameter(aUg, aVg);
      aFound = true;
    }
  }

  if (!aFound)
  {
    const double aTolU = theS1->UResolution(1.e-6);
    const double aTolV = theS1->VResolution(1.e-6);
    double       aU1   = theS1->FirstUParameter();
    double       aU2   = theS1->LastUParameter();
    double       aV1   = theS1->FirstVParameter();
    double       aV2   = theS1->LastVParameter();
    if (Precision::IsInfinite(aU1) || Precision::IsInfinite(aU2))
    {
      aU1 = theUSeed - 100.;
      aU2 = theUSeed + 100.;
    }
    if (Precision::IsInfinite(aV1) || Precision::IsInfinite(aV2))
    {
      aV1 = theVSeed - 100.;
      aV2 = theVSeed + 100.;
    }
    Extrema_ExtPS anExt(thePtGui, *theS1, aU1, aU2, aV1, aV2, aTolU, aTolV);
    if (anExt.IsDone() && anExt.NbExt() > 0)
    {
      double aBestSq = RealLast();
      for (int i = 1; i <= anExt.NbExt(); ++i)
      {
        if (anExt.SquareDistance(i) < aBestSq)
        {
          aBestSq = anExt.SquareDistance(i);
          anExt.Point(i).Parameter(aUg, aVg);
        }
      }
      aFound = (aBestSq < 1.e-4);
    }
  }

  if (!aFound)
  {
    return false;
  }

  gp_Pnt aP;
  gp_Vec aDu, aDv;
  if (!theNeedDeriv)
  {
    theS1->D1(aUg, aVg, aP, aDu, aDv);
    theNormal    = aDu.Crossed(aDv);
    theDNormalDw = gp_Vec(0., 0., 0.);
  }
  else
  {
    gp_Vec aD2u, aD2v, aD2uv;
    theS1->D2(aUg, aVg, aP, aDu, aDv, aD2u, aD2v, aD2uv);
    theNormal = aDu.Crossed(aDv);

    const double aE   = aDu.SquareMagnitude();
    const double aF   = aDu.Dot(aDv);
    const double aG   = aDv.SquareMagnitude();
    const double aDet = aE * aG - aF * aF;
    if (aDet > 1.e-24)
    {
      const double aRhsU = theD1Gui.Dot(aDu);
      const double aRhsV = theD1Gui.Dot(aDv);
      const double aDuDw = (aG * aRhsU - aF * aRhsV) / aDet;
      const double aDvDw = (-aF * aRhsU + aE * aRhsV) / aDet;
      const gp_Vec aDNdu = aD2u.Crossed(aDv) + aDu.Crossed(aD2uv);
      const gp_Vec aDNdv = aD2uv.Crossed(aDv) + aDu.Crossed(aD2v);
      theDNormalDw.SetLinearForm(aDuDw, aDNdu, aDvDw, aDNdv);
    }
    else
    {
      theDNormalDw = gp_Vec(0., 0., 0.);
    }
  }
  theNorDu = aDu.Magnitude();
  theNorDv = aDv.Magnitude();
  return true;
}

} // namespace

//=================================================================================================

BlendFunc_ChAsym::BlendFunc_ChAsym(const occ::handle<Adaptor3d_Surface>& S1,
                                   const occ::handle<Adaptor3d_Surface>& S2,
                                   const occ::handle<Adaptor3d_Curve>&   C)
    : surf1(S1),
      surf2(S2),
      curv(C),
      tcurv(C),
      param(0),
      dist1(RealLast()),
      angle(RealLast()),
      tgang(RealLast()),
      FX(1, 4),
      DX(1, 4, 1, 4),
      istangent(true),
      choix(0),
      distmin(RealLast())
{
}

//=================================================================================================

int BlendFunc_ChAsym::NbEquations() const
{
  return 4;
}

//=================================================================================================

void BlendFunc_ChAsym::Set(const double Param)
{
  param = Param;
}

//=======================================================================
// function : Set
// purpose  : Segmente la courbe a sa partie utile.
//           La precision est prise arbitrairement petite !?
//=======================================================================

void BlendFunc_ChAsym::Set(const double First, const double Last)
{
  tcurv = curv->Trim(First, Last, 1.e-12);
}

//=================================================================================================

void BlendFunc_ChAsym::GetTolerance(math_Vector& Tolerance, const double Tol) const
{
  Tolerance(1) = surf1->UResolution(Tol);
  Tolerance(2) = surf1->VResolution(Tol);
  Tolerance(3) = surf2->UResolution(Tol);
  Tolerance(4) = surf2->VResolution(Tol);
}

//=================================================================================================

void BlendFunc_ChAsym::GetBounds(math_Vector& InfBound, math_Vector& SupBound) const
{
  InfBound(1) = surf1->FirstUParameter();
  InfBound(2) = surf1->FirstVParameter();
  InfBound(3) = surf2->FirstUParameter();
  InfBound(4) = surf2->FirstVParameter();
  SupBound(1) = surf1->LastUParameter();
  SupBound(2) = surf1->LastVParameter();
  SupBound(3) = surf2->LastUParameter();
  SupBound(4) = surf2->LastVParameter();

  for (int i = 1; i <= 4; i++)
  {
    if (!Precision::IsInfinite(InfBound(i)) && !Precision::IsInfinite(SupBound(i)))
    {
      const double range = (SupBound(i) - InfBound(i));
      InfBound(i) -= range;
      SupBound(i) += range;
    }
  }
}

//=================================================================================================

bool BlendFunc_ChAsym::IsSolution(const math_Vector& Sol, const double Tol)
{
  math_Vector valsol(1, 4), secmember(1, 4);
  math_Matrix gradsol(1, 4, 1, 4);

  if (useSwParityAngle())
  {
    if (!Values(Sol, valsol, gradsol))
    {
      istangent = true;
      return false;
    }

    // All 4 equations in BOTH SwRegime1Bevel and SwRegime2Offset have uniform length units!
    if (std::abs(valsol(1)) >= Tol || std::abs(valsol(2)) >= Tol || std::abs(valsol(3)) >= Tol
        || std::abs(valsol(4)) >= Tol)
    {
      istangent = true;
      return false;
    }

    gp_Vec                  d1u1, d1v1, d1u2, d1v2, aNBev, aN1, aN2;
    gp_Pnt                  aPtGui;
    BlendFunc_ChamferRegime aRegime = BlendFunc_ChamferRegime::SwRegime2Offset;
    if (!computeSwParitySecMember(surf1,
                                  surf2,
                                  tcurv,
                                  param,
                                  dist1,
                                  angle,
                                  choix,
                                  Sol(1),
                                  Sol(2),
                                  Sol(3),
                                  Sol(4),
                                  pt1,
                                  d1u1,
                                  d1v1,
                                  pt2,
                                  d1u2,
                                  d1v2,
                                  secmember,
                                  aRegime,
                                  aNBev,
                                  aPtGui,
                                  aN1,
                                  aN2))
    {
      istangent = true;
      return false;
    }

    // Near-root guard for SwRegime1Bevel (reject spurious far circle/sphere intersection)
    if (aRegime == BlendFunc_ChamferRegime::SwRegime1Bevel)
    {
      const gp_Vec aD1(aPtGui, pt1);
      const gp_Vec aD2(aPtGui, pt2);
      const gp_Vec aT1 = aD1 - aD1.Dot(aN1) * aN1;
      const gp_Vec aT2 = aD2 - aD2.Dot(aN2) * aN2;
      if (aT1.Dot(aNBev) <= 0.0 || aT2.Dot(aNBev) <= 0.0)
      {
        istangent = true;
        return false;
      }
    }

    const double maxpiv = 1.e-9;
    math_Gauss   Resol(gradsol, maxpiv);
    if (Resol.IsDone())
    {
      Resol.Solve(secmember);
      istangent = false;
    }
    else
    {
      math_SVD SingRS(gradsol);
      if (SingRS.IsDone())
      {
        math_Vector DEDT(1, 4);
        DEDT = secmember;
        SingRS.Solve(DEDT, secmember, 1.e-6);
        istangent = false;
      }
      else
      {
        istangent = true;
      }
    }

    if (!istangent)
    {
      tg1.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1);
      tg2.SetLinearForm(secmember(3), d1u2, secmember(4), d1v2);
      tg12d.SetCoord(secmember(1), secmember(2));
      tg22d.SetCoord(secmember(3), secmember(4));
    }

    distmin = std::min(distmin, pt1.Distance(pt2));
    return true;
  }

  if (useChord10x10Angle())
  {
    if (!Values(Sol, valsol, gradsol))
    {
      istangent = true;
      return false;
    }

    gp_Pnt ptgui;
    gp_Vec d1gui, d1u1, d1v1, d1u2, d1v2;
    tcurv->D1(param, ptgui, d1gui);
    gp_Vec np = d1gui.Normalized();
    if (choix % 2 != 0)
    {
      np.Reverse();
    }

    surf1->D1(Sol(1), Sol(2), pt1, d1u1, d1v1);
    surf2->D1(Sol(3), Sol(4), pt2, d1u2, d1v2);

    const gp_Vec aN1    = d1u1.Crossed(d1v1);
    const gp_Vec aN2    = d1u2.Crossed(d1v2);
    const gp_Vec aM     = aN1.Crossed(aN2);
    const double aNormM = aM.Magnitude();
    if (aNormM <= 1.e-15)
    {
      istangent = true;
      return false;
    }
    const double aSignM = (aM.Dot(np) >= 0.0) ? 1.0 : -1.0;
    const gp_Vec aMHat  = aM * (aSignM / aNormM);

    const gp_Vec aP1S(ptgui, pt1);
    const gp_Vec aC(pt1, ptgui);
    const gp_Vec aS12(pt1, pt2);
    const double aDen = aC.Dot(aS12);
    if (aDen <= 1.e-15)
    {
      istangent = true;
      return false;
    }
    const double aF4   = aMHat.Dot(aC.Crossed(aS12)) / aDen;
    const double aLRef = std::max(1.e-3, std::min(dist1, aS12.Magnitude()));
    const double aTol4 = std::max(1.e-5, 4.0 * Tol * (1.0 + tgang * tgang) / aLRef);

    if (std::abs(valsol(1)) < Tol && std::abs(valsol(2)) < Tol
        && std::abs(valsol(3)) < 2. * dist1 * Tol && std::abs(valsol(4)) < aTol4)
    {
      // Exact -dF/dw (bi-normal m_hat is independent of spine parameter w!)
      secmember(1) = d1gui.Dot(aMHat);
      secmember(2) = d1gui.Dot(aMHat);
      secmember(3) = -2. * aP1S.Dot(d1gui);
      secmember(4) = (aMHat.Dot(d1gui.Crossed(aS12)) - aF4 * d1gui.Dot(aS12)) / aDen;

      const double maxpiv = 1.e-9;
      math_Gauss   Resol(gradsol, maxpiv);
      if (Resol.IsDone())
      {
        Resol.Solve(secmember);
        istangent = false;
      }
      else
      {
        math_SVD SingRS(gradsol);
        if (SingRS.IsDone())
        {
          math_Vector DEDT(1, 4);
          DEDT = secmember;
          SingRS.Solve(DEDT, secmember, 1.e-6);
          istangent = false;
        }
        else
        {
          istangent = true;
        }
      }

      if (!istangent)
      {
        tg1.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1);
        tg2.SetLinearForm(secmember(3), d1u2, secmember(4), d1v2);
        tg12d.SetCoord(secmember(1), secmember(2));
        tg22d.SetCoord(secmember(3), secmember(4));
      }

      distmin = std::min(distmin, pt1.Distance(pt2));
      return true;
    }

    istangent = true;
    return false;
  }

  gp_Pnt ptgui;
  gp_Vec np, dnp, d1gui, d2gui, Nsurf1, dwtsurf1;
  gp_Vec d1u1, d1v1, d1u2, d1v2;
  double Normg;

  tcurv->D2(param, ptgui, d1gui, d2gui);
  Normg = d1gui.Magnitude();
  np    = d1gui.Normalized();
  dnp   = (d2gui - np.Dot(d2gui) * np) / Normg;

  if (choix % 2 != 0)
  {
    np.Reverse();
    dnp.Reverse();
    Normg = -Normg;
  }

  surf1->D1(Sol(1), Sol(2), pt1, d1u1, d1v1);
  double Nordu1 = d1u1.Magnitude(), Nordv1 = d1v1.Magnitude();
  gp_Vec aDNormalDw(0., 0., 0.);
  if (useSpineTangentAngle()
      && evalSpineNormalOnS1(surf1,
                             ptgui,
                             d1gui,
                             Sol(1),
                             Sol(2),
                             true,
                             Nsurf1,
                             aDNormalDw,
                             Nordu1,
                             Nordv1))
  {
    tsurf1   = Nsurf1.Crossed(np);
    dwtsurf1 = aDNormalDw.Crossed(np) + Nsurf1.Crossed(dnp);
  }
  else
  {
    Nsurf1   = d1u1.Crossed(d1v1);
    tsurf1   = Nsurf1.Crossed(np);
    dwtsurf1 = Nsurf1.Crossed(dnp);
  }

  surf2->D1(Sol(3), Sol(4), pt2, d1u2, d1v2);

  gp_Vec pguis1(ptgui, pt1), pguis2(ptgui, pt2);
  gp_Vec CrossVec, s1s2(pt1, pt2);
  double PScaInv = 1. / tsurf1.Dot(s1s2), F4, temp;
  double maxpiv  = 1.e-9;

  temp = 2. * (Nordu1 + Nordv1) * s1s2.Magnitude() + 2. * Nordu1 * Nordv1;

  Values(Sol, valsol, gradsol);

  if (std::abs(valsol(1)) < Tol && std::abs(valsol(2)) < Tol
      && std::abs(valsol(3)) < 2. * dist1 * Tol
      && std::abs(valsol(4)) < Tol * (1. + tgang) * std::abs(PScaInv) * temp)
  {

    secmember(1) = Normg - dnp.Dot(pguis1);
    secmember(2) = Normg - dnp.Dot(pguis2);
    secmember(3) = -2. * d1gui.Dot(pguis1);

    CrossVec = tsurf1.Crossed(s1s2);
    F4       = np.Dot(CrossVec) * PScaInv;
    temp     = dnp.Dot(CrossVec) + np.Dot(dwtsurf1.Crossed(s1s2));

    temp -= F4 * dwtsurf1.Dot(s1s2);
    secmember(4) = PScaInv * temp;

    math_Gauss Resol(gradsol, maxpiv);

    if (Resol.IsDone())
    {
      Resol.Solve(secmember);
      istangent = false;
    }
    else
    {
      math_SVD SingRS(gradsol);
      if (SingRS.IsDone())
      {
        math_Vector DEDT(1, 4);
        DEDT = secmember;
        SingRS.Solve(DEDT, secmember, 1.e-6);
        istangent = false;
      }
      else
      {
        istangent = true;
      }
    }

    if (!istangent)
    {
      tg1.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1);
      tg2.SetLinearForm(secmember(3), d1u2, secmember(4), d1v2);
      tg12d.SetCoord(secmember(1), secmember(2));
      tg22d.SetCoord(secmember(3), secmember(4));
    }

    distmin = std::min(distmin, pt1.Distance(pt2));

    return true;
  }

  istangent = true;
  return false;
}

//=================================================================================================

double BlendFunc_ChAsym::GetMinimalDistance() const
{
  return distmin;
}

//=================================================================================================

bool BlendFunc_ChAsym::ComputeValues(const math_Vector& X, const int DegF, const int DegL)
{
  if (DegF > DegL)
  {
    return false;
  }

  if (useSwParityAngle())
  {
    gp_Pnt ptgui;
    gp_Vec d1gui;
    tcurv->D1(param, ptgui, d1gui);
    nplan     = d1gui.Normalized();
    gp_Vec np = nplan;
    if (choix % 2 != 0)
    {
      np.Reverse();
    }

    gp_Vec d1u1, d1v1, d2u1, d2v1, d2uv1;
    gp_Vec d1u2, d1v2, d2u2, d2v2, d2uv2;
    const bool aNeedD2 = (DegL >= 1);
    if (!aNeedD2)
    {
      surf1->D1(X(1), X(2), pt1, d1u1, d1v1);
      surf2->D1(X(3), X(4), pt2, d1u2, d1v2);
    }
    else
    {
      surf1->D2(X(1), X(2), pt1, d1u1, d1v1, d2u1, d2v1, d2uv1);
      surf2->D2(X(3), X(4), pt2, d1u2, d1v2, d2u2, d2v2, d2uv2);
    }

    double aS1 = 1.0, aS2 = 1.0;
    BlendFunc_GetInwardSignsFromChoix(choix, aS1, aS2);

    gp_Vec aN1, aDN1du, aDN1dv, aN2, aDN2du, aDN2dv;
    if (!evalUnitNormalD2(d1u1, d1v1, d2u1, d2v1, d2uv1, aS1, aNeedD2, aN1, aDN1du, aDN1dv)
        || !evalUnitNormalD2(d1u2, d1v2, d2u2, d2v2, d2uv2, aS2, aNeedD2, aN2, aDN2du, aDN2dv))
    {
      return false;
    }

    const gp_Vec aM     = aN1.Crossed(aN2);
    const double aNormM = aM.Magnitude();
    if (aNormM <= 1.e-15)
    {
      return false;
    }
    const double aSignM = (aM.Dot(np) >= 0.0) ? 1.0 : -1.0;
    const gp_Vec aMHat  = aM * (aSignM / aNormM);

    gp_Vec aN1S, aDN1S(0., 0., 0.), aN2S, aDN2S(0., 0., 0.);
    if (!BlendFunc_EvalSpineUnitNormal(surf1, ptgui, d1gui, X(1), X(2), aS1, false, aN1S, aDN1S)
        || !BlendFunc_EvalSpineUnitNormal(surf2, ptgui, d1gui, X(3), X(4), aS2, false, aN2S, aDN2S))
    {
      return false;
    }

    const BlendFunc_SwWedgeParams aWP =
      BlendFunc_ComputeSwWedgeParams(aN1S, aDN1S, aN2S, aDN2S, dist1, angle, 1);
    if (!aWP.IsValid)
    {
      return false;
    }

    const BlendFunc_ChamferRegime aRegime = BlendFunc_SelectSwRegimeB1(surf1,
                                                                       surf2,
                                                                       curv,
                                                                       param,
                                                                       dist1,
                                                                       angle,
                                                                       1,
                                                                       aS1,
                                                                       aS2,
                                                                       X(1),
                                                                       X(2),
                                                                       X(3),
                                                                       X(4));
    tsurf1 = gp_Vec(pt1, ptgui);

    if (aRegime == BlendFunc_ChamferRegime::SwRegime2Offset)
    {
      const gp_Pnt aC1(pt1.XYZ() + aWP.R1 * aN1.XYZ());
      const gp_Pnt aC2(pt2.XYZ() + aWP.R2 * aN2.XYZ());
      const gp_Vec aC1S(ptgui, aC1);
      const gp_Vec aDiff(aC2, aC1);

      if (DegF == 0)
      {
        FX(1) = aC1S.Dot(aMHat);
        FX(2) = aDiff.X();
        FX(3) = aDiff.Y();
        FX(4) = aDiff.Z();
      }

      if (DegL == 1)
      {
        auto fillR2Col1 = [&](const int theCol, const gp_Vec& theDP1, const gp_Vec& theDN1) {
          const gp_Vec aDC1   = theDP1 + aWP.R1 * theDN1;
          const gp_Vec aDM    = theDN1.Crossed(aN2);
          const gp_Vec aDMHat = (aDM - aMHat.Dot(aDM) * aMHat) * (aSignM / aNormM);
          DX(1, theCol)       = aDC1.Dot(aMHat) + aC1S.Dot(aDMHat);
          DX(2, theCol)       = aDC1.X();
          DX(3, theCol)       = aDC1.Y();
          DX(4, theCol)       = aDC1.Z();
        };
        auto fillR2Col2 = [&](const int theCol, const gp_Vec& theDP2, const gp_Vec& theDN2) {
          const gp_Vec aDC2   = theDP2 + aWP.R2 * theDN2;
          const gp_Vec aDM    = aN1.Crossed(theDN2);
          const gp_Vec aDMHat = (aDM - aMHat.Dot(aDM) * aMHat) * (aSignM / aNormM);
          DX(1, theCol)       = aC1S.Dot(aDMHat);
          DX(2, theCol)       = -aDC2.X();
          DX(3, theCol)       = -aDC2.Y();
          DX(4, theCol)       = -aDC2.Z();
        };
        fillR2Col1(1, d1u1, aDN1du);
        fillR2Col1(2, d1v1, aDN1dv);
        fillR2Col2(3, d1u2, aDN2du);
        fillR2Col2(4, d1v2, aDN2dv);
      }
    }
    else
    {
      const gp_Vec aP1S(ptgui, pt1);
      const gp_Vec aP2S(ptgui, pt2);
      const double aTargetBev = dist1 * std::sin(angle);

      if (DegF == 0)
      {
        FX(1) = aP1S.Dot(aMHat);
        FX(2) = aP2S.Dot(aMHat);
        FX(3) = aP1S.Dot(aWP.NBev) - aTargetBev;
        FX(4) = aP2S.Dot(aWP.NBev) - aTargetBev;
      }

      if (DegL == 1)
      {
        auto fillR1Col1 = [&](const int theCol, const gp_Vec& theDP1, const gp_Vec& theDN1) {
          const gp_Vec aDM    = theDN1.Crossed(aN2);
          const gp_Vec aDMHat = (aDM - aMHat.Dot(aDM) * aMHat) * (aSignM / aNormM);
          DX(1, theCol)       = theDP1.Dot(aMHat) + aP1S.Dot(aDMHat);
          DX(2, theCol)       = aP2S.Dot(aDMHat);
          DX(3, theCol)       = theDP1.Dot(aWP.NBev);
          DX(4, theCol)       = 0.0;
        };
        auto fillR1Col2 = [&](const int theCol, const gp_Vec& theDP2, const gp_Vec& theDN2) {
          const gp_Vec aDM    = aN1.Crossed(theDN2);
          const gp_Vec aDMHat = (aDM - aMHat.Dot(aDM) * aMHat) * (aSignM / aNormM);
          DX(1, theCol)       = aP1S.Dot(aDMHat);
          DX(2, theCol)       = theDP2.Dot(aMHat) + aP2S.Dot(aDMHat);
          DX(3, theCol)       = 0.0;
          DX(4, theCol)       = theDP2.Dot(aWP.NBev);
        };
        fillR1Col1(1, d1u1, aDN1du);
        fillR1Col1(2, d1v1, aDN1dv);
        fillR1Col2(3, d1u2, aDN2du);
        fillR1Col2(4, d1v2, aDN2dv);
      }
    }
    return true;
  }

  if (useChord10x10Angle())
  {
    gp_Pnt ptgui;
    gp_Vec d1gui;
    tcurv->D1(param, ptgui, d1gui);
    nplan      = d1gui.Normalized();
    gp_Vec np  = nplan;
    if (choix % 2 != 0)
    {
      np.Reverse();
    }

    gp_Vec d1u1, d1v1, d2u1, d2v1, d2uv1;
    gp_Vec d1u2, d1v2, d2u2, d2v2, d2uv2;
    if ((DegF == 0) && (DegL == 0))
    {
      surf1->D1(X(1), X(2), pt1, d1u1, d1v1);
      surf2->D1(X(3), X(4), pt2, d1u2, d1v2);
    }
    else
    {
      surf1->D2(X(1), X(2), pt1, d1u1, d1v1, d2u1, d2v1, d2uv1);
      surf2->D2(X(3), X(4), pt2, d1u2, d1v2, d2u2, d2v2, d2uv2);
    }

    // Exact 4x4 algebraic reduction of the 10x10 3-layer system:
    //   L1 (f0..f6): bi-normal plane m_hat = +/- unit(N1 x N2), (P1-S).m_hat = 0, (P2-S).m_hat = 0
    //   L2 (f7, f8): |P1 - S|^2 = dist1^2
    //   L3 (f9)    : tan(angle) = (m_hat . ((S - P1) x (P2 - P1))) / ((S - P1) . (P2 - P1))
    const gp_Vec aN1    = d1u1.Crossed(d1v1);
    const gp_Vec aN2    = d1u2.Crossed(d1v2);
    const gp_Vec aM     = aN1.Crossed(aN2);
    const double aNormM = aM.Magnitude();
    if (aNormM <= 1.e-15)
    {
      return false;
    }
    const double aSignM = (aM.Dot(np) >= 0.0) ? 1.0 : -1.0;
    const gp_Vec aMHat  = aM * (aSignM / aNormM);

    const gp_Vec aP1S(ptgui, pt1);
    const gp_Vec aP2S(ptgui, pt2);
    const gp_Vec aC(pt1, ptgui);   // chord S - P1
    const gp_Vec aS12(pt1, pt2);   // bevel P2 - P1
    tsurf1              = aC;
    const double aDen   = aC.Dot(aS12);
    if (std::abs(aDen) <= 1.e-15)
    {
      return false;
    }
    const gp_Vec aCrossCS = aC.Crossed(aS12);
    const double aF4      = aMHat.Dot(aCrossCS) / aDen;

    if (DegF == 0)
    {
      FX(1) = aP1S.Dot(aMHat);
      FX(2) = aP2S.Dot(aMHat);
      FX(3) = dist1 * dist1 - aP1S.SquareMagnitude();
      FX(4) = tgang - aF4;
    }

    if (DegL == 1)
    {
      // Curvature (2nd fundamental form) enters ONLY here via dN1, dN2 -> dM -> dm_hat!
      const gp_Vec aDN1du = d2u1.Crossed(d1v1) + d1u1.Crossed(d2uv1);
      const gp_Vec aDN1dv = d2uv1.Crossed(d1v1) + d1u1.Crossed(d2v1);
      const gp_Vec aDN2du = d2u2.Crossed(d1v2) + d1u2.Crossed(d2uv2);
      const gp_Vec aDN2dv = d2uv2.Crossed(d1v2) + d1u2.Crossed(d2v2);

      const gp_Vec aZero(0., 0., 0.);
      auto         fillCol = [&](const int theCol, const gp_Vec& theDP1, const gp_Vec& theDP2, const gp_Vec& theDM) {
        const gp_Vec aDMHat = (theDM - aMHat.Dot(theDM) * aMHat) * (aSignM / aNormM);
        DX(1, theCol)       = theDP1.Dot(aMHat) + aP1S.Dot(aDMHat);
        DX(2, theCol)       = theDP2.Dot(aMHat) + aP2S.Dot(aDMHat);
        DX(3, theCol)       = -2.0 * aP1S.Dot(theDP1);
        const gp_Vec aDC    = -theDP1;
        const gp_Vec aDS12  = theDP2 - theDP1;
        const double aDNum  = aDMHat.Dot(aCrossCS) + aMHat.Dot(aDC.Crossed(aS12) + aC.Crossed(aDS12));
        const double aDDen  = aDC.Dot(aS12) + aC.Dot(aDS12);
        DX(4, theCol)       = (aF4 * aDDen - aDNum) / aDen;
      };

      fillCol(1, d1u1, aZero, aDN1du.Crossed(aN2));
      fillCol(2, d1v1, aZero, aDN1dv.Crossed(aN2));
      fillCol(3, aZero, d1u2, aN1.Crossed(aDN2du));
      fillCol(4, aZero, d1v2, aN1.Crossed(aDN2dv));
    }
    return true;
  }

  gp_Vec np, d1gui, d1u1, d1v1, d2u1, d2v1, d2uv1, d1u2, d1v2, Nsurf1;
  gp_Pnt ptgui;
  double PScaInv, F4;

  tcurv->D1(param, ptgui, d1gui);
  nplan = d1gui.Normalized();
  np    = nplan;

  if (choix % 2 != 0)
  {
    np.Reverse();
  }

  if ((DegF == 0) && (DegL == 0))
  {
    surf1->D1(X(1), X(2), pt1, d1u1, d1v1);
    pt2 = surf2->Value(X(3), X(4));
  }
  else
  {
    surf1->D2(X(1), X(2), pt1, d1u1, d1v1, d2u1, d2v1, d2uv1);
    surf2->D1(X(3), X(4), pt2, d1u2, d1v2);
  }

  bool   aSpineTan = false;
  gp_Vec aDummyDN(0., 0., 0.);
  double aDummyNu = 0., aDummyNv = 0.;
  if (useSpineTangentAngle()
      && evalSpineNormalOnS1(surf1,
                             ptgui,
                             d1gui,
                             X(1),
                             X(2),
                             false,
                             Nsurf1,
                             aDummyDN,
                             aDummyNu,
                             aDummyNv))
  {
    aSpineTan = true;
  }
  else
  {
    Nsurf1 = d1u1.Crossed(d1v1);
  }
  tsurf1 = Nsurf1.Crossed(np);

  gp_Vec nps1(ptgui, pt1), s1s2(pt1, pt2); //, tempVec;
  PScaInv = 1. / tsurf1.Dot(s1s2);
  F4      = np.Dot(tsurf1.Crossed(s1s2)) * PScaInv;

  if (DegF == 0)
  {
    double Dist;
    Dist = ptgui.XYZ().Dot(np.XYZ());

    FX(1) = pt1.XYZ().Dot(np.XYZ()) - Dist;
    FX(2) = pt2.XYZ().Dot(np.XYZ()) - Dist;
    FX(3) = dist1 * dist1 - nps1.SquareMagnitude();
    FX(4) = tgang - F4;
  }

  if (DegL == 1)
  {
    double temp;
    gp_Vec tempVec;
    gp_Vec d1utsurf1(0., 0., 0.), d1vtsurf1(0., 0., 0.);
    if (!aSpineTan)
    {
      d1utsurf1 = (d2u1.Crossed(d1v1) + d1u1.Crossed(d2uv1)).Crossed(np);
      d1vtsurf1 = (d2uv1.Crossed(d1v1) + d1u1.Crossed(d2v1)).Crossed(np);
    }

    DX(1, 1) = np.Dot(d1u1);
    DX(1, 2) = np.Dot(d1v1);
    DX(1, 3) = 0.;
    DX(1, 4) = 0.;

    DX(2, 1) = 0.;
    DX(2, 2) = 0.;
    DX(2, 3) = np.Dot(d1u2);
    DX(2, 4) = np.Dot(d1v2);

    tempVec  = -2. * nps1;
    DX(3, 1) = d1u1.Dot(tempVec);
    DX(3, 2) = d1v1.Dot(tempVec);
    DX(3, 3) = 0.;
    DX(3, 4) = 0.;

    temp = F4 * (d1utsurf1.Dot(s1s2) - tsurf1.Dot(d1u1));
    temp += np.Dot(tsurf1.Crossed(d1u1) - d1utsurf1.Crossed(s1s2));
    DX(4, 1) = temp * PScaInv;

    temp = F4 * (d1vtsurf1.Dot(s1s2) - tsurf1.Dot(d1v1));
    temp += np.Dot(tsurf1.Crossed(d1v1) - d1vtsurf1.Crossed(s1s2));
    DX(4, 2) = temp * PScaInv;

    temp     = F4 * tsurf1.Dot(d1u2) - np.Dot(tsurf1.Crossed(d1u2));
    DX(4, 3) = temp * PScaInv;

    temp     = F4 * tsurf1.Dot(d1v2) - np.Dot(tsurf1.Crossed(d1v2));
    DX(4, 4) = temp * PScaInv;
  }

  return true;
}

//=================================================================================================

bool BlendFunc_ChAsym::Value(const math_Vector& X, math_Vector& F)
{
  const bool Error = ComputeValues(X, 0, 0);
  F                = FX;
  return Error;
}

//=================================================================================================

bool BlendFunc_ChAsym::Derivatives(const math_Vector& X, math_Matrix& D)
{
  const bool Error = ComputeValues(X, 1, 1);
  D                = DX;
  return Error;
}

//=================================================================================================

bool BlendFunc_ChAsym::Values(const math_Vector& X, math_Vector& F, math_Matrix& D)
{
  const bool Error = ComputeValues(X, 0, 1);
  F                = FX;
  D                = DX;
  return Error;
}

//=================================================================================================

const gp_Pnt& BlendFunc_ChAsym::PointOnS1() const
{
  return pt1;
}

//=================================================================================================

const gp_Pnt& BlendFunc_ChAsym::PointOnS2() const
{
  return pt2;
}

//=================================================================================================

bool BlendFunc_ChAsym::IsTangencyPoint() const
{
  return istangent;
}

//=================================================================================================

const gp_Vec& BlendFunc_ChAsym::TangentOnS1() const
{
  if (istangent)
  {
    throw Standard_DomainError("BlendFunc_ChAsym::TangentOnS1");
  }
  return tg1;
}

//=================================================================================================

const gp_Vec2d& BlendFunc_ChAsym::Tangent2dOnS1() const
{
  if (istangent)
  {
    throw Standard_DomainError("BlendFunc_ChAsym::Tangent2dOnS1");
  }
  return tg12d;
}

//=================================================================================================

const gp_Vec& BlendFunc_ChAsym::TangentOnS2() const
{
  if (istangent)
  {
    throw Standard_DomainError("BlendFunc_ChAsym::TangentOnS2");
  }
  return tg2;
}

//=================================================================================================

const gp_Vec2d& BlendFunc_ChAsym::Tangent2dOnS2() const
{
  if (istangent)
  {
    throw Standard_DomainError("BlendFunc_ChAsym::Tangent2dOnS2");
  }
  return tg22d;
}

//=================================================================================================

bool BlendFunc_ChAsym::TwistOnS1() const
{
  if (istangent)
  {
    throw Standard_DomainError("BlendFunc_ChAsym::TwistOnS1");
  }
  return tg1.Dot(nplan) < 0.;
}

//=================================================================================================

bool BlendFunc_ChAsym::TwistOnS2() const
{
  if (istangent)
  {
    throw Standard_DomainError("BlendFunc_ChAsym::TwistOnS2");
  }
  return tg2.Dot(nplan) < 0.;
}

//=======================================================================
// function : Tangent
// purpose  : TgF,NmF et TgL,NmL les tangentes et normales respectives
//           aux surfaces S1 et S2
//=======================================================================

void BlendFunc_ChAsym::Tangent(const double U1,
                               const double V1,
                               const double U2,
                               const double V2,
                               gp_Vec&      TgF,
                               gp_Vec&      TgL,
                               gp_Vec&      NmF,
                               gp_Vec&      NmL) const
{
  gp_Pnt Pt1, Pt2, ptgui;
  gp_Vec d1u1, d1v1, d1u2, d1v2;
  gp_Vec np, d1gui;
  bool   revF = false;
  bool   revL = false;

  tcurv->D1(param, ptgui, d1gui);
  np = d1gui.Normalized();

  surf1->D1(U1, V1, Pt1, d1u1, d1v1);
  NmF = d1u1.Crossed(d1v1);

  surf2->D1(U2, V2, Pt2, d1u2, d1v2);
  NmL = d1u2.Crossed(d1v2);

  TgF = (np.Crossed(NmF)).Normalized();
  TgL = (np.Crossed(NmL)).Normalized();

  if ((choix == 2) || (choix == 5))
  {
    revF = true;
    revL = true;
  }

  if ((choix == 4) || (choix == 7))
  {
    revL = true;
  }

  if ((choix == 3) || (choix == 8))
  {
    revF = true;
  }

  if (revF)
  {
    TgF.Reverse();
  }
  if (revL)
  {
    TgL.Reverse();
  }
}

//=================================================================================================

void BlendFunc_ChAsym::Section(const double /*Param*/,
                               const double U1,
                               const double V1,
                               const double U2,
                               const double V2,
                               double&      Pdeb,
                               double&      Pfin,
                               gp_Lin&      C)
{
  const gp_Pnt Pt1 = surf1->Value(U1, V1);
  const gp_Pnt Pt2 = surf2->Value(U2, V2);
  const gp_Dir dir(gp_Vec(Pt1, Pt2));

  C.SetLocation(Pt1);
  C.SetDirection(dir);

  Pdeb = 0.;
  Pfin = ElCLib::Parameter(C, Pt2);
}

//=================================================================================================

bool BlendFunc_ChAsym::IsRational() const
{
  return false;
}

//=================================================================================================

double BlendFunc_ChAsym::GetSectionSize() const
{
  throw Standard_NotImplemented("BlendFunc_ChAsym::GetSectionSize()");
}

//=================================================================================================

void BlendFunc_ChAsym::GetMinimalWeight(NCollection_Array1<double>& Weights) const
{
  Weights.Init(1);
}

//=================================================================================================

int BlendFunc_ChAsym::NbIntervals(const GeomAbs_Shape S) const
{
  return curv->NbIntervals(BlendFunc::NextShape(S));
}

//=================================================================================================

void BlendFunc_ChAsym::Intervals(NCollection_Array1<double>& T, const GeomAbs_Shape S) const
{
  curv->Intervals(T, BlendFunc::NextShape(S));
}

//=================================================================================================

void BlendFunc_ChAsym::GetShape(int& NbPoles, int& NbKnots, int& Degree, int& NbPoles2d)
{
  NbPoles   = 2;
  NbPoles2d = 2;
  NbKnots   = 2;
  Degree    = 1;
}

//=======================================================================
// function : GetTolerance
// purpose  : Determine les Tolerances a utiliser dans les approximations.
//=======================================================================
void BlendFunc_ChAsym::GetTolerance(const double BoundTol,
                                    const double,
                                    const double,
                                    math_Vector& Tol3d,
                                    math_Vector&) const
{
  Tol3d.Init(BoundTol);
}

//=================================================================================================

void BlendFunc_ChAsym::Knots(NCollection_Array1<double>& TKnots)
{
  TKnots(1) = 0.;
  TKnots(2) = 1.;
}

//=================================================================================================

void BlendFunc_ChAsym::Mults(NCollection_Array1<int>& TMults)
{
  TMults(1) = 2;
  TMults(2) = 2;
}

//=================================================================================================

void BlendFunc_ChAsym::Section(const Blend_Point&            P,
                               NCollection_Array1<gp_Pnt>&   Poles,
                               NCollection_Array1<gp_Pnt2d>& Poles2d,
                               NCollection_Array1<double>&   Weights)
{
  double      u1, v1, u2, v2, prm = P.Parameter();
  int         low = Poles.Lower();
  int         upp = Poles.Upper();
  math_Vector X(1, 4), F(1, 4);

  P.ParametersOnS1(u1, v1);
  P.ParametersOnS2(u2, v2);
  X(1) = u1;
  X(2) = v1;
  X(3) = u2;
  X(4) = v2;
  Poles2d(Poles2d.Lower()).SetCoord(u1, v1);
  Poles2d(Poles2d.Upper()).SetCoord(u2, v2);

  Set(prm);
  Value(X, F);
  Poles(low)   = PointOnS1();
  Poles(upp)   = PointOnS2();
  Weights(low) = 1.0;
  Weights(upp) = 1.0;
}

//=================================================================================================

bool BlendFunc_ChAsym::Section(const Blend_Point&            P,
                               NCollection_Array1<gp_Pnt>&   Poles,
                               NCollection_Array1<gp_Vec>&   DPoles,
                               NCollection_Array1<gp_Pnt2d>& Poles2d,
                               NCollection_Array1<gp_Vec2d>& DPoles2d,
                               NCollection_Array1<double>&   Weights,
                               NCollection_Array1<double>&   DWeights)
{
  math_Vector Sol(1, 4), valsol(1, 4), secmember(1, 4);
  math_Matrix gradsol(1, 4, 1, 4);
  double      prm = P.Parameter();
  int         low = Poles.Lower();
  int         upp = Poles.Upper();

  P.ParametersOnS1(Sol(1), Sol(2));
  P.ParametersOnS2(Sol(3), Sol(4));
  Set(prm);

  if (useSwParityAngle())
  {
    if (!Values(Sol, valsol, gradsol))
    {
      istangent = true;
      return false;
    }

    Poles2d(Poles2d.Lower()).SetCoord(Sol(1), Sol(2));
    Poles2d(Poles2d.Upper()).SetCoord(Sol(3), Sol(4));
    Poles(low)   = PointOnS1();
    Poles(upp)   = PointOnS2();
    Weights(low) = 1.0;
    Weights(upp) = 1.0;

    gp_Vec                  d1u1, d1v1, d1u2, d1v2, aNBev, aN1, aN2;
    gp_Pnt                  aPtGui;
    BlendFunc_ChamferRegime aRegime = BlendFunc_ChamferRegime::SwRegime2Offset;
    if (!computeSwParitySecMember(surf1,
                                  surf2,
                                  tcurv,
                                  param,
                                  dist1,
                                  angle,
                                  choix,
                                  Sol(1),
                                  Sol(2),
                                  Sol(3),
                                  Sol(4),
                                  pt1,
                                  d1u1,
                                  d1v1,
                                  pt2,
                                  d1u2,
                                  d1v2,
                                  secmember,
                                  aRegime,
                                  aNBev,
                                  aPtGui,
                                  aN1,
                                  aN2))
    {
      istangent = true;
      return false;
    }

    const double maxpiv = 1.e-9;
    math_Gauss   Resol(gradsol, maxpiv);
    if (Resol.IsDone())
    {
      Resol.Solve(secmember);
      istangent = false;
    }
    else
    {
      math_SVD SingRS(gradsol);
      if (SingRS.IsDone())
      {
        math_Vector DEDT(1, 4);
        DEDT = secmember;
        SingRS.Solve(DEDT, secmember, 1.e-6);
        istangent = false;
      }
      else
      {
        istangent = true;
      }
    }

    if (!istangent)
    {
      tg1.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1);
      tg2.SetLinearForm(secmember(3), d1u2, secmember(4), d1v2);
      tg12d.SetCoord(secmember(1), secmember(2));
      tg22d.SetCoord(secmember(3), secmember(4));
      DPoles2d(Poles2d.Lower()).SetCoord(Tangent2dOnS1().X(), Tangent2dOnS1().Y());
      DPoles2d(Poles2d.Upper()).SetCoord(Tangent2dOnS2().X(), Tangent2dOnS2().Y());
      DPoles(low)   = TangentOnS1();
      DPoles(upp)   = TangentOnS2();
      DWeights(low) = 0.0;
      DWeights(upp) = 0.0;
    }
    distmin = std::min(distmin, pt1.Distance(pt2));
    return (!istangent);
  }

  if (useChord10x10Angle())
  {
    if (!Values(Sol, valsol, gradsol))
    {
      istangent = true;
      return false;
    }

    Poles2d(Poles2d.Lower()).SetCoord(Sol(1), Sol(2));
    Poles2d(Poles2d.Upper()).SetCoord(Sol(3), Sol(4));
    Poles(low)   = PointOnS1();
    Poles(upp)   = PointOnS2();
    Weights(low) = 1.0;
    Weights(upp) = 1.0;

    gp_Pnt ptgui;
    gp_Vec d1gui, d1u1, d1v1, d1u2, d1v2;
    tcurv->D1(param, ptgui, d1gui);
    gp_Vec np = d1gui.Normalized();
    if (choix % 2 != 0)
    {
      np.Reverse();
    }
    surf1->D1(Sol(1), Sol(2), pt1, d1u1, d1v1);
    surf2->D1(Sol(3), Sol(4), pt2, d1u2, d1v2);

    const gp_Vec aM     = d1u1.Crossed(d1v1).Crossed(d1u2.Crossed(d1v2));
    const double aNormM = aM.Magnitude();
    if (aNormM <= 1.e-15)
    {
      istangent = true;
      return false;
    }
    const double aSignM = (aM.Dot(np) >= 0.0) ? 1.0 : -1.0;
    const gp_Vec aMHat  = aM * (aSignM / aNormM);
    const gp_Vec aP1S(ptgui, pt1);
    const gp_Vec aC(pt1, ptgui);
    const gp_Vec aS12(pt1, pt2);
    const double aDen = aC.Dot(aS12);
    if (std::abs(aDen) <= 1.e-15)
    {
      istangent = true;
      return false;
    }
    const double aF4 = aMHat.Dot(aC.Crossed(aS12)) / aDen;

    secmember(1) = d1gui.Dot(aMHat);
    secmember(2) = d1gui.Dot(aMHat);
    secmember(3) = -2. * aP1S.Dot(d1gui);
    secmember(4) = (aMHat.Dot(d1gui.Crossed(aS12)) - aF4 * d1gui.Dot(aS12)) / aDen;

    const double maxpiv = 1.e-9;
    math_Gauss   Resol(gradsol, maxpiv);
    if (Resol.IsDone())
    {
      Resol.Solve(secmember);
      istangent = false;
    }
    else
    {
      math_SVD SingRS(gradsol);
      if (SingRS.IsDone())
      {
        math_Vector DEDT(1, 4);
        DEDT = secmember;
        SingRS.Solve(DEDT, secmember, 1.e-6);
        istangent = false;
      }
      else
      {
        istangent = true;
      }
    }

    if (!istangent)
    {
      tg1.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1);
      tg2.SetLinearForm(secmember(3), d1u2, secmember(4), d1v2);
      tg12d.SetCoord(secmember(1), secmember(2));
      tg22d.SetCoord(secmember(3), secmember(4));
      DPoles2d(Poles2d.Lower()).SetCoord(Tangent2dOnS1().X(), Tangent2dOnS1().Y());
      DPoles2d(Poles2d.Upper()).SetCoord(Tangent2dOnS2().X(), Tangent2dOnS2().Y());
      DPoles(low)   = TangentOnS1();
      DPoles(upp)   = TangentOnS2();
      DWeights(low) = 0.0;
      DWeights(upp) = 0.0;
    }
    distmin = std::min(distmin, pt1.Distance(pt2));
    return (!istangent);
  }

  Poles2d(Poles2d.Lower()).SetCoord(Sol(1), Sol(2));
  Poles2d(Poles2d.Upper()).SetCoord(Sol(3), Sol(4));
  Poles(low)   = PointOnS1();
  Poles(upp)   = PointOnS2();
  Weights(low) = 1.0;
  Weights(upp) = 1.0;

  gp_Pnt ptgui;
  gp_Vec np, dnp, d1gui, d2gui, Nsurf1, dwtsurf1;
  gp_Vec d1u1, d1v1, d1u2, d1v2;
  double Normg;

  tcurv->D2(param, ptgui, d1gui, d2gui);
  Normg = d1gui.Magnitude();
  np    = d1gui.Normalized();
  dnp   = (d2gui - np.Dot(d2gui) * np) / Normg;

  if (choix % 2 != 0)
  {
    np.Reverse();
    dnp.Reverse();
    Normg = -Normg;
  }

  surf1->D1(Sol(1), Sol(2), pt1, d1u1, d1v1);
  double Nordu1 = d1u1.Magnitude(), Nordv1 = d1v1.Magnitude();
  gp_Vec aDNormalDw(0., 0., 0.);
  if (useSpineTangentAngle()
      && evalSpineNormalOnS1(surf1,
                             ptgui,
                             d1gui,
                             Sol(1),
                             Sol(2),
                             true,
                             Nsurf1,
                             aDNormalDw,
                             Nordu1,
                             Nordv1))
  {
    tsurf1   = Nsurf1.Crossed(np);
    dwtsurf1 = aDNormalDw.Crossed(np) + Nsurf1.Crossed(dnp);
  }
  else
  {
    Nsurf1   = d1u1.Crossed(d1v1);
    tsurf1   = Nsurf1.Crossed(np);
    dwtsurf1 = Nsurf1.Crossed(dnp);
  }

  surf2->D1(Sol(3), Sol(4), pt2, d1u2, d1v2);

  gp_Vec pguis1(ptgui, pt1), pguis2(ptgui, pt2);
  gp_Vec CrossVec, s1s2(pt1, pt2);
  double PScaInv = 1. / tsurf1.Dot(s1s2), F4, temp;
  double maxpiv  = 1.e-9;

  temp = 2. * (Nordu1 + Nordv1) * s1s2.Magnitude() + 2. * Nordu1 * Nordv1;

  Values(Sol, valsol, gradsol);

  secmember(1) = Normg - dnp.Dot(pguis1);
  secmember(2) = Normg - dnp.Dot(pguis2);
  secmember(3) = -2. * d1gui.Dot(pguis1);

  CrossVec = tsurf1.Crossed(s1s2);
  F4       = np.Dot(CrossVec) * PScaInv;
  temp     = dnp.Dot(CrossVec) + np.Dot(dwtsurf1.Crossed(s1s2));
  temp -= F4 * dwtsurf1.Dot(s1s2);
  secmember(4) = PScaInv * temp;

  math_Gauss Resol(gradsol, maxpiv);

  if (Resol.IsDone())
  {
    Resol.Solve(secmember);
    istangent = false;
  }
  else
  {
    math_SVD SingRS(gradsol);
    if (SingRS.IsDone())
    {
      math_Vector DEDT(1, 4);
      DEDT = secmember;
      SingRS.Solve(DEDT, secmember, 1.e-6);
      istangent = false;
    }
    else
    {
      istangent = true;
    }
  }

  if (!istangent)
  {
    tg1.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1);
    tg2.SetLinearForm(secmember(3), d1u2, secmember(4), d1v2);
    tg12d.SetCoord(secmember(1), secmember(2));
    tg22d.SetCoord(secmember(3), secmember(4));
  }

  distmin = std::min(distmin, pt1.Distance(pt2));

  if (!istangent)
  {
    DPoles2d(Poles2d.Lower()).SetCoord(Tangent2dOnS1().X(), Tangent2dOnS1().Y());
    DPoles2d(Poles2d.Upper()).SetCoord(Tangent2dOnS2().X(), Tangent2dOnS2().Y());

    DPoles(low)   = TangentOnS1();
    DPoles(upp)   = TangentOnS2();
    DWeights(low) = 0.0;
    DWeights(upp) = 0.0;
  }

  return (!istangent);
}

//=================================================================================================

bool BlendFunc_ChAsym::Section(const Blend_Point& /*P*/,
                               NCollection_Array1<gp_Pnt>& /*Poles*/,
                               NCollection_Array1<gp_Vec>& /*DPoles*/,
                               NCollection_Array1<gp_Vec>& /*D2Poles*/,
                               NCollection_Array1<gp_Pnt2d>& /*Poles2d*/,
                               NCollection_Array1<gp_Vec2d>& /*DPoles2d*/,
                               NCollection_Array1<gp_Vec2d>& /*D2Poles2d*/,
                               NCollection_Array1<double>& /*Weights*/,
                               NCollection_Array1<double>& /*DWeights*/,
                               NCollection_Array1<double>& /*D2Weights*/)
{
  return false;
}

//=================================================================================================

void BlendFunc_ChAsym::Resolution(const int    IC2d,
                                  const double Tol,
                                  double&      TolU,
                                  double&      TolV) const
{
  if (IC2d == 1)
  {
    TolU = surf1->UResolution(Tol);
    TolV = surf1->VResolution(Tol);
  }
  else
  {
    TolU = surf2->UResolution(Tol);
    TolV = surf2->VResolution(Tol);
  }
}

//=================================================================================================

void BlendFunc_ChAsym::Set(const double Dist1, const double Angle, const int Choix)
{
  dist1 = std::abs(Dist1);
  angle = Angle;
  tgang = std::tan(Angle);
  choix = Choix;
}
