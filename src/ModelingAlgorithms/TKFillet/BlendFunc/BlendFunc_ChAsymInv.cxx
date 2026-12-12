// Created on: 1998-06-04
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

#include <Adaptor2d_Curve2d.hxx>
#include <BlendFunc.hxx>
#include <BlendFunc_ChAsymInv.hxx>
#include <BlendFunc_RefEdgeAngChamf.hxx>
#include <ElSLib.hxx>
#include <Extrema_ExtPS.hxx>
#include <Extrema_GenLocateExtPS.hxx>
#include <GeomAbs_SurfaceType.hxx>
#include <math_Matrix.hxx>
#include <Precision.hxx>

#include <cstdlib>

namespace
{

bool useSpineTangentAngleInv()
{
  return BlendFunc_GetChamferAngleMode() == BlendFunc_ChamferAngleMode::SpineTangent;
}

bool useChord10x10AngleInv()
{
  return BlendFunc_GetChamferAngleMode() == BlendFunc_ChamferAngleMode::Chord10x10;
}

bool useSwParityAngleInv()
{
  return BlendFunc_GetChamferAngleMode() == BlendFunc_ChamferAngleMode::SwParity;
}

bool evalUnitNormalD2Inv(const gp_Vec& theDu,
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

bool evalSpineNormalOnS1Inv(const occ::handle<Adaptor3d_Surface>& theS1,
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
  const GeomAbs_SurfaceType aType  = theS1->GetType();
  double                    aUg    = theUSeed;
  double                    aVg    = theVSeed;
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

BlendFunc_ChAsymInv::BlendFunc_ChAsymInv(const occ::handle<Adaptor3d_Surface>& S1,
                                         const occ::handle<Adaptor3d_Surface>& S2,
                                         const occ::handle<Adaptor3d_Curve>&   C)
    : surf1(S1),
      surf2(S2),
      dist1(RealLast()),
      angle(RealLast()),
      tgang(RealLast()),
      curv(C),
      choix(0),
      first(false),
      FX(1, 4),
      DX(1, 4, 1, 4)
{
}

//=================================================================================================

void BlendFunc_ChAsymInv::Set(const double Dist1, const double Angle, const int Choix)
{
  dist1 = std::abs(Dist1);
  angle = Angle;
  tgang = std::tan(Angle);
  choix = Choix;
}

//=================================================================================================

int BlendFunc_ChAsymInv::NbEquations() const
{
  return 4;
}

//=================================================================================================

void BlendFunc_ChAsymInv::Set(const bool OnFirst, const occ::handle<Adaptor2d_Curve2d>& C)
{
  first = OnFirst;
  csurf = C;
}

//=================================================================================================

void BlendFunc_ChAsymInv::GetTolerance(math_Vector& Tolerance, const double Tol) const
{
  Tolerance(1) = csurf->Resolution(Tol);
  Tolerance(2) = curv->Resolution(Tol);
  if (first)
  {
    Tolerance(3) = surf2->UResolution(Tol);
    Tolerance(4) = surf2->VResolution(Tol);
  }
  else
  {
    Tolerance(3) = surf1->UResolution(Tol);
    Tolerance(4) = surf1->VResolution(Tol);
  }
}

//=================================================================================================

void BlendFunc_ChAsymInv::GetBounds(math_Vector& InfBound, math_Vector& SupBound) const
{
  InfBound(1) = csurf->FirstParameter();
  InfBound(2) = curv->FirstParameter();
  SupBound(1) = csurf->LastParameter();
  SupBound(2) = curv->LastParameter();

  if (first)
  {
    InfBound(3) = surf2->FirstUParameter();
    InfBound(4) = surf2->FirstVParameter();
    SupBound(3) = surf2->LastUParameter();
    SupBound(4) = surf2->LastVParameter();
    if (!Precision::IsInfinite(InfBound(3)) && !Precision::IsInfinite(SupBound(3)))
    {
      const double range = (SupBound(3) - InfBound(3));
      InfBound(3) -= range;
      SupBound(3) += range;
    }
    if (!Precision::IsInfinite(InfBound(4)) && !Precision::IsInfinite(SupBound(4)))
    {
      const double range = (SupBound(4) - InfBound(4));
      InfBound(4) -= range;
      SupBound(4) += range;
    }
  }
  else
  {
    InfBound(3) = surf1->FirstUParameter();
    InfBound(4) = surf1->FirstVParameter();
    SupBound(3) = surf1->LastUParameter();
    SupBound(4) = surf1->LastVParameter();
    if (!Precision::IsInfinite(InfBound(3)) && !Precision::IsInfinite(SupBound(3)))
    {
      const double range = (SupBound(3) - InfBound(3));
      InfBound(3) -= range;
      SupBound(3) += range;
    }
    if (!Precision::IsInfinite(InfBound(4)) && !Precision::IsInfinite(SupBound(4)))
    {
      const double range = (SupBound(4) - InfBound(4));
      InfBound(4) -= range;
      SupBound(4) += range;
    }
  }
}

//=================================================================================================

bool BlendFunc_ChAsymInv::IsSolution(const math_Vector& Sol, const double Tol)
{
  math_Vector valsol(1, 4);
  if (useSwParityAngleInv())
  {
    if (!Value(Sol, valsol))
    {
      return false;
    }
    return std::abs(valsol(1)) < Tol && std::abs(valsol(2)) < Tol && std::abs(valsol(3)) < Tol
           && std::abs(valsol(4)) < Tol;
  }

  if (useChord10x10AngleInv())
  {
    if (!Value(Sol, valsol))
    {
      return false;
    }
    gp_Pnt   pts1, pts2, ptgui;
    gp_Vec   d1gui;
    curv->D1(Sol(2), ptgui, d1gui);
    const gp_Pnt2d pt2d(csurf->Value(Sol(1)));
    if (first)
    {
      pts1 = surf1->Value(pt2d.X(), pt2d.Y());
      pts2 = surf2->Value(Sol(3), Sol(4));
    }
    else
    {
      pts1 = surf1->Value(Sol(3), Sol(4));
      pts2 = surf2->Value(pt2d.X(), pt2d.Y());
    }
    const gp_Vec aC(pts1, ptgui);
    const gp_Vec aS12(pts1, pts2);
    if (aC.Dot(aS12) <= 1.e-15)
    {
      return false;
    }
    const double aLRef = std::max(1.e-3, std::min(dist1, aS12.Magnitude()));
    const double aTol4 = std::max(1.e-5, 4.0 * Tol * (1.0 + tgang * tgang) / aLRef);
    return std::abs(valsol(1)) < Tol && std::abs(valsol(2)) < Tol
           && std::abs(valsol(3)) < 2. * dist1 * Tol && std::abs(valsol(4)) < aTol4;
  }

  gp_Pnt      pts1, pts2, ptgui;
  gp_Vec      nplan, d1gui, Nsurf1, tsurf1;
  gp_Vec      d1u1, d1v1;

  curv->D1(Sol(2), ptgui, d1gui);
  nplan = d1gui.Normalized();

  gp_Pnt2d pt2d(csurf->Value(Sol(1)));

  double aUSeed1 = 0., aVSeed1 = 0.;
  if (first)
  {
    aUSeed1 = pt2d.X();
    aVSeed1 = pt2d.Y();
    surf1->D1(aUSeed1, aVSeed1, pts1, d1u1, d1v1);
    pts2 = surf2->Value(Sol(3), Sol(4));
  }
  else
  {
    aUSeed1 = Sol(3);
    aVSeed1 = Sol(4);
    surf1->D1(aUSeed1, aVSeed1, pts1, d1u1, d1v1);
    pts2 = surf2->Value(pt2d.X(), pt2d.Y());
  }

  double Nordu1 = d1u1.Magnitude(), Nordv1 = d1v1.Magnitude();
  gp_Vec aDummyDN(0., 0., 0.);
  if (!(useSpineTangentAngleInv()
        && evalSpineNormalOnS1Inv(surf1,
                                  ptgui,
                                  d1gui,
                                  aUSeed1,
                                  aVSeed1,
                                  false,
                                  Nsurf1,
                                  aDummyDN,
                                  Nordu1,
                                  Nordv1)))
  {
    Nsurf1 = d1u1.Crossed(d1v1);
  }
  tsurf1 = Nsurf1.Crossed(nplan);

  gp_Vec s1s2(pts1, pts2);
  double PScaInv = 1. / tsurf1.Dot(s1s2), temp; // ,F4;

  temp = 2. * (Nordu1 + Nordv1) * s1s2.Magnitude() + 2. * Nordu1 * Nordv1;

  Value(Sol, valsol);

  return std::abs(valsol(1)) < Tol && std::abs(valsol(2)) < Tol
         && std::abs(valsol(3)) < 2. * dist1 * Tol
         && std::abs(valsol(4)) < Tol * (1. + tgang) * std::abs(PScaInv) * temp;
}

//=================================================================================================

bool BlendFunc_ChAsymInv::ComputeValues(const math_Vector& X, const int DegF, const int DegL)
{
  if (DegF > DegL)
  {
    return false;
  }

  if (useSwParityAngleInv())
  {
    gp_Pnt   pts1, pts2, ptgui;
    gp_Vec   d1gui, d1u1, d1v1, d2u1, d2v1, d2uv1, d1u2, d1v2, d2u2, d2v2, d2uv2;
    gp_Pnt2d pt2d;
    gp_Vec2d v2d;

    curv->D1(X(2), ptgui, d1gui);
    gp_Vec np = d1gui.Normalized();
    if (choix % 2 != 0)
    {
      np.Reverse();
    }

    const bool aNeedD2 = (DegL >= 1);
    double     aU1 = 0., aV1 = 0., aU2 = 0., aV2 = 0.;
    if (!aNeedD2)
    {
      pt2d = csurf->Value(X(1));
      if (first)
      {
        aU1 = pt2d.X();
        aV1 = pt2d.Y();
        aU2 = X(3);
        aV2 = X(4);
      }
      else
      {
        aU1 = X(3);
        aV1 = X(4);
        aU2 = pt2d.X();
        aV2 = pt2d.Y();
      }
      surf1->D1(aU1, aV1, pts1, d1u1, d1v1);
      surf2->D1(aU2, aV2, pts2, d1u2, d1v2);
    }
    else
    {
      csurf->D1(X(1), pt2d, v2d);
      if (first)
      {
        aU1 = pt2d.X();
        aV1 = pt2d.Y();
        aU2 = X(3);
        aV2 = X(4);
      }
      else
      {
        aU1 = X(3);
        aV1 = X(4);
        aU2 = pt2d.X();
        aV2 = pt2d.Y();
      }
      surf1->D2(aU1, aV1, pts1, d1u1, d1v1, d2u1, d2v1, d2uv1);
      surf2->D2(aU2, aV2, pts2, d1u2, d1v2, d2u2, d2v2, d2uv2);
    }

    double aS1 = 1.0, aS2 = 1.0;
    BlendFunc_GetInwardSignsFromChoix(choix, aS1, aS2);

    gp_Vec aN1, aDN1du, aDN1dv, aN2, aDN2du, aDN2dv;
    if (!evalUnitNormalD2Inv(d1u1, d1v1, d2u1, d2v1, d2uv1, aS1, aNeedD2, aN1, aDN1du, aDN1dv)
        || !evalUnitNormalD2Inv(d1u2, d1v2, d2u2, d2v2, d2uv2, aS2, aNeedD2, aN2, aDN2du, aDN2dv))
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

    gp_Vec aN1S, aDN1SDw(0., 0., 0.), aN2S, aDN2SDw(0., 0., 0.);
    if (!BlendFunc_EvalSpineUnitNormal(surf1, ptgui, d1gui, aU1, aV1, aS1, aNeedD2, aN1S, aDN1SDw)
        || !BlendFunc_EvalSpineUnitNormal(surf2, ptgui, d1gui, aU2, aV2, aS2, aNeedD2, aN2S, aDN2SDw))
    {
      return false;
    }

    const BlendFunc_SwWedgeParams aWP =
      BlendFunc_ComputeSwWedgeParams(aN1S, aDN1SDw, aN2S, aDN2SDw, dist1, angle, 1);
    if (!aWP.IsValid)
    {
      return false;
    }

    const BlendFunc_ChamferRegime aRegime = BlendFunc_SelectSwRegimeB1(surf1,
                                                                       surf2,
                                                                       curv,
                                                                       X(2),
                                                                       dist1,
                                                                       angle,
                                                                       1,
                                                                       aS1,
                                                                       aS2,
                                                                       aU1,
                                                                       aV1,
                                                                       aU2,
                                                                       aV2);

    if (aRegime == BlendFunc_ChamferRegime::SwRegime2Offset)
    {
      const gp_Pnt aC1(pts1.XYZ() + aWP.R1 * aN1.XYZ());
      const gp_Pnt aC2(pts2.XYZ() + aWP.R2 * aN2.XYZ());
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

        const gp_Vec aDF24Dw = aWP.DR1Ds * aN1 - aWP.DR2Ds * aN2;
        DX(1, 2)             = -d1gui.Dot(aMHat);
        DX(2, 2)             = aDF24Dw.X();
        DX(3, 2)             = aDF24Dw.Y();
        DX(4, 2)             = aDF24Dw.Z();

        if (first)
        {
          fillR2Col1(1, v2d.X() * d1u1 + v2d.Y() * d1v1, v2d.X() * aDN1du + v2d.Y() * aDN1dv);
          fillR2Col2(3, d1u2, aDN2du);
          fillR2Col2(4, d1v2, aDN2dv);
        }
        else
        {
          fillR2Col2(1, v2d.X() * d1u2 + v2d.Y() * d1v2, v2d.X() * aDN2du + v2d.Y() * aDN2dv);
          fillR2Col1(3, d1u1, aDN1du);
          fillR2Col1(4, d1v1, aDN1dv);
        }
      }
    }
    else
    {
      const gp_Vec aP1S(ptgui, pts1);
      const gp_Vec aP2S(ptgui, pts2);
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

        DX(1, 2) = -d1gui.Dot(aMHat);
        DX(2, 2) = -d1gui.Dot(aMHat);
        DX(3, 2) = -d1gui.Dot(aWP.NBev) + aP1S.Dot(aWP.DNBevDs);
        DX(4, 2) = -d1gui.Dot(aWP.NBev) + aP2S.Dot(aWP.DNBevDs);

        if (first)
        {
          fillR1Col1(1, v2d.X() * d1u1 + v2d.Y() * d1v1, v2d.X() * aDN1du + v2d.Y() * aDN1dv);
          fillR1Col2(3, d1u2, aDN2du);
          fillR1Col2(4, d1v2, aDN2dv);
        }
        else
        {
          fillR1Col2(1, v2d.X() * d1u2 + v2d.Y() * d1v2, v2d.X() * aDN2du + v2d.Y() * aDN2dv);
          fillR1Col1(3, d1u1, aDN1du);
          fillR1Col1(4, d1v1, aDN1dv);
        }
      }
    }
    return true;
  }

  if (useChord10x10AngleInv())
  {
    gp_Pnt   pts1, pts2, ptgui;
    gp_Vec   d1gui, d1u1, d1v1, d2u1, d2v1, d2uv1, d1u2, d1v2, d2u2, d2v2, d2uv2;
    gp_Pnt2d pt2d;
    gp_Vec2d v2d;

    curv->D1(X(2), ptgui, d1gui);
    gp_Vec np = d1gui.Normalized();
    if (choix % 2 != 0)
    {
      np.Reverse();
    }

    if ((DegF == 0) && (DegL == 0))
    {
      pt2d = csurf->Value(X(1));
      if (first)
      {
        surf1->D1(pt2d.X(), pt2d.Y(), pts1, d1u1, d1v1);
        surf2->D1(X(3), X(4), pts2, d1u2, d1v2);
      }
      else
      {
        surf1->D1(X(3), X(4), pts1, d1u1, d1v1);
        surf2->D1(pt2d.X(), pt2d.Y(), pts2, d1u2, d1v2);
      }
    }
    else
    {
      csurf->D1(X(1), pt2d, v2d);
      if (first)
      {
        surf1->D2(pt2d.X(), pt2d.Y(), pts1, d1u1, d1v1, d2u1, d2v1, d2uv1);
        surf2->D2(X(3), X(4), pts2, d1u2, d1v2, d2u2, d2v2, d2uv2);
      }
      else
      {
        surf1->D2(X(3), X(4), pts1, d1u1, d1v1, d2u1, d2v1, d2uv1);
        surf2->D2(pt2d.X(), pt2d.Y(), pts2, d1u2, d1v2, d2u2, d2v2, d2uv2);
      }
    }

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

    const gp_Vec aP1S(ptgui, pts1);
    const gp_Vec aP2S(ptgui, pts2);
    const gp_Vec aC(pts1, ptgui);
    const gp_Vec aS12(pts1, pts2);
    const double aDen = aC.Dot(aS12);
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
      const gp_Vec aDN1du = d2u1.Crossed(d1v1) + d1u1.Crossed(d2uv1);
      const gp_Vec aDN1dv = d2uv1.Crossed(d1v1) + d1u1.Crossed(d2v1);
      const gp_Vec aDN2du = d2u2.Crossed(d1v2) + d1u2.Crossed(d2uv2);
      const gp_Vec aDN2dv = d2uv2.Crossed(d1v2) + d1u2.Crossed(d2v2);
      const gp_Vec aZero(0., 0., 0.);

      auto fillCol = [&](const int     theCol,
                         const gp_Vec& theDP1,
                         const gp_Vec& theDP2,
                         const gp_Vec& theDS,
                         const gp_Vec& theDM) {
        const gp_Vec aDMHat = (theDM - aMHat.Dot(theDM) * aMHat) * (aSignM / aNormM);
        DX(1, theCol)       = (theDP1 - theDS).Dot(aMHat) + aP1S.Dot(aDMHat);
        DX(2, theCol)       = (theDP2 - theDS).Dot(aMHat) + aP2S.Dot(aDMHat);
        DX(3, theCol)       = -2.0 * aP1S.Dot(theDP1 - theDS);
        const gp_Vec aDC    = theDS - theDP1;
        const gp_Vec aDS12  = theDP2 - theDP1;
        const double aDNum  = aDMHat.Dot(aCrossCS) + aMHat.Dot(aDC.Crossed(aS12) + aC.Crossed(aDS12));
        const double aDDen  = aDC.Dot(aS12) + aC.Dot(aDS12);
        DX(4, theCol)       = (aF4 * aDDen - aDNum) / aDen;
      };

      // Column 2: spine parameter w = X(2)
      fillCol(2, aZero, aZero, d1gui, aZero);

      if (first)
      {
        // Column 1: boundary curve parameter t on S1 (exact AltEndArc.cpp topEdge->eval!)
        const gp_Vec aDP1Dt = v2d.X() * d1u1 + v2d.Y() * d1v1;
        const gp_Vec aDN1Dt = v2d.X() * aDN1du + v2d.Y() * aDN1dv;
        fillCol(1, aDP1Dt, aZero, aZero, aDN1Dt.Crossed(aN2));
        fillCol(3, aZero, d1u2, aZero, aN1.Crossed(aDN2du));
        fillCol(4, aZero, d1v2, aZero, aN1.Crossed(aDN2dv));
      }
      else
      {
        // Column 1: boundary curve parameter t on S2
        const gp_Vec aDP2Dt = v2d.X() * d1u2 + v2d.Y() * d1v2;
        const gp_Vec aDN2Dt = v2d.X() * aDN2du + v2d.Y() * aDN2dv;
        fillCol(1, aZero, aDP2Dt, aZero, aN1.Crossed(aDN2Dt));
        fillCol(3, d1u1, aZero, aZero, aDN1du.Crossed(aN2));
        fillCol(4, d1v1, aZero, aZero, aDN1dv.Crossed(aN2));
      }
    }
    return true;
  }

  gp_Vec   nplan, dnplan, d1gui, d2gui, d1u1, d1v1, d2u1, d2v1, d2uv1, d1u2, d1v2;
  gp_Vec   Nsurf1, tsurf1;
  gp_Pnt   pts1, pts2, ptgui;
  double   PScaInv, F4;
  double   Normg = 0.;
  gp_Pnt2d pt2d;
  gp_Vec2d v2d;

  if ((DegF == 0) && (DegL == 0))
  {
    curv->D1(X(2), ptgui, d1gui);
    nplan = d1gui.Normalized();

    if (choix % 2 != 0)
    {
      nplan.Reverse();
    }
    pt2d = csurf->Value(X(1));

    if (first)
    {
      surf1->D1(pt2d.X(), pt2d.Y(), pts1, d1u1, d1v1);
      pts2 = surf2->Value(X(3), X(4));
    }
    else
    {
      surf1->D1(X(3), X(4), pts1, d1u1, d1v1);
      pts2 = surf2->Value(pt2d.X(), pt2d.Y());
    }
  }
  else
  {
    curv->D2(X(2), ptgui, d1gui, d2gui);
    nplan  = d1gui.Normalized();
    Normg  = d1gui.Magnitude();
    dnplan = (d2gui - nplan.Dot(d2gui) * nplan) / Normg;

    if (choix % 2 != 0)
    {
      nplan.Reverse();
      dnplan.Reverse();
      Normg = -Normg;
    }

    csurf->D1(X(1), pt2d, v2d);

    if (first)
    {
      surf1->D2(pt2d.X(), pt2d.Y(), pts1, d1u1, d1v1, d2u1, d2v1, d2uv1);
      surf2->D1(X(3), X(4), pts2, d1u2, d1v2);
    }
    else
    {
      surf1->D2(X(3), X(4), pts1, d1u1, d1v1, d2u1, d2v1, d2uv1);
      surf2->D1(pt2d.X(), pt2d.Y(), pts2, d1u2, d1v2);
    }
  }

  gp_Vec nps1(ptgui, pts1), s1s2(pts1, pts2);
  const double aUSeed1 = first ? pt2d.X() : X(3);
  const double aVSeed1 = first ? pt2d.Y() : X(4);
  gp_Vec       aDNormalDw(0., 0., 0.);
  double       aDummyNu = 0., aDummyNv = 0.;
  bool         aSpineTan = false;
  if (useSpineTangentAngleInv()
      && evalSpineNormalOnS1Inv(surf1,
                                ptgui,
                                d1gui,
                                aUSeed1,
                                aVSeed1,
                                (DegL == 1),
                                Nsurf1,
                                aDNormalDw,
                                aDummyNu,
                                aDummyNv))
  {
    aSpineTan = true;
  }
  else
  {
    Nsurf1 = d1u1.Crossed(d1v1);
  }
  tsurf1  = Nsurf1.Crossed(nplan);
  PScaInv = 1. / s1s2.Dot(tsurf1);
  F4      = nplan.Dot(tsurf1.Crossed(s1s2)) * PScaInv;

  if (DegF == 0)
  {
    double Dist;
    Dist  = ptgui.XYZ().Dot(nplan.XYZ());
    FX(1) = pts1.XYZ().Dot(nplan.XYZ()) - Dist;
    FX(2) = pts2.XYZ().Dot(nplan.XYZ()) - Dist;
    FX(3) = dist1 * dist1 - nps1.SquareMagnitude();
    FX(4) = tgang - F4;
  }

  if (DegL == 1)
  {
    gp_Vec dwtsurf1, tempVec;
    double temp;
    gp_Vec nps2(ptgui, pts2);

    if (first)
    {
      gp_Vec dw1du1, dw1dv1, dw1csurf(0., 0., 0.), dw1pts1;
      dw1pts1 = v2d.X() * d1u1 + v2d.Y() * d1v1;
      if (!aSpineTan)
      {
        dw1du1   = v2d.X() * d2u1 + v2d.Y() * d2uv1;
        dw1dv1   = v2d.X() * d2uv1 + v2d.Y() * d2v1;
        dw1csurf = (dw1du1.Crossed(d1v1) + d1u1.Crossed(dw1dv1)).Crossed(nplan);
        dwtsurf1 = Nsurf1.Crossed(dnplan);
      }
      else
      {
        dwtsurf1 = aDNormalDw.Crossed(nplan) + Nsurf1.Crossed(dnplan);
      }

      DX(1, 1) = nplan.Dot(dw1pts1);
      DX(1, 2) = dnplan.Dot(nps1) - Normg;
      DX(1, 3) = 0.;
      DX(1, 4) = 0.;

      DX(2, 1) = 0.;
      DX(2, 2) = dnplan.Dot(nps2) - Normg;
      DX(2, 3) = nplan.Dot(d1u2);
      DX(2, 4) = nplan.Dot(d1v2);

      tempVec  = 2. * nps1;
      DX(3, 1) = -dw1pts1.Dot(tempVec);
      DX(3, 2) = d1gui.Dot(tempVec);
      DX(3, 3) = 0.;
      DX(3, 4) = 0.;

      temp = F4 * (dw1csurf.Dot(s1s2) - tsurf1.Dot(dw1pts1));
      temp += nplan.Dot(tsurf1.Crossed(dw1pts1) - dw1csurf.Crossed(s1s2));
      DX(4, 1) = PScaInv * temp;

      temp = F4 * dwtsurf1.Dot(s1s2);
      if (aSpineTan)
      {
        temp -= dnplan.Dot(tsurf1.Crossed(s1s2)) + nplan.Dot(dwtsurf1.Crossed(s1s2));
      }
      else
      {
        temp -= dnplan.Dot(tempVec) + nplan.Dot(dwtsurf1.Crossed(s1s2));
      }
      DX(4, 2) = PScaInv * temp;
      temp     = F4 * tsurf1.Dot(d1u2) - nplan.Dot(tsurf1.Crossed(d1u2));
      DX(4, 3) = PScaInv * temp;

      temp     = F4 * tsurf1.Dot(d1v2) - nplan.Dot(tsurf1.Crossed(d1v2));
      DX(4, 4) = PScaInv * temp;
    }
    else
    {
      gp_Vec d1utsurf1(0., 0., 0.), d1vtsurf1(0., 0., 0.), dw2pts2;
      dw2pts2 = v2d.X() * d1u2 + v2d.Y() * d1v2;
      if (!aSpineTan)
      {
        d1utsurf1 = (d2u1.Crossed(d1v1) + d1u1.Crossed(d2uv1)).Crossed(nplan);
        d1vtsurf1 = (d2uv1.Crossed(d1v1) + d1u1.Crossed(d2v1)).Crossed(nplan);
        dwtsurf1  = Nsurf1.Crossed(dnplan);
      }
      else
      {
        dwtsurf1 = aDNormalDw.Crossed(nplan) + Nsurf1.Crossed(dnplan);
      }

      DX(1, 1) = 0.;
      DX(1, 2) = dnplan.Dot(nps1) - Normg;
      DX(1, 3) = nplan.Dot(d1u1);
      DX(1, 4) = nplan.Dot(d1v1);

      DX(2, 1) = nplan.Dot(dw2pts2);
      DX(2, 2) = dnplan.Dot(nps2) - Normg;
      DX(2, 3) = 0.;
      DX(2, 4) = 0.;

      tempVec  = 2. * nps1;
      DX(3, 1) = 0.;
      DX(3, 2) = d1gui.Dot(tempVec);

      tempVec.Reverse();
      DX(3, 3) = d1u1.Dot(tempVec);
      DX(3, 4) = d1v1.Dot(tempVec);

      temp     = F4 * tsurf1.Dot(dw2pts2) - nplan.Dot(tsurf1.Crossed(dw2pts2));
      DX(4, 1) = PScaInv * temp;

      temp = F4 * dwtsurf1.Dot(s1s2);
      if (aSpineTan)
      {
        temp -= dnplan.Dot(tsurf1.Crossed(s1s2)) + nplan.Dot(dwtsurf1.Crossed(s1s2));
      }
      else
      {
        temp -= dnplan.Dot(tempVec) + nplan.Dot(dwtsurf1.Crossed(s1s2));
      }
      DX(4, 2) = PScaInv * temp;

      temp = F4 * (d1utsurf1.Dot(s1s2) - tsurf1.Dot(d1u1));
      temp += nplan.Dot(tsurf1.Crossed(d1u1) - d1utsurf1.Crossed(s1s2));
      DX(4, 3) = PScaInv * temp;

      temp = F4 * (d1vtsurf1.Dot(s1s2) - tsurf1.Dot(d1v1));
      temp += nplan.Dot(tsurf1.Crossed(d1v1) - d1vtsurf1.Crossed(s1s2));
      DX(4, 4) = PScaInv * temp;
    }
  }

  return true;
}

//=================================================================================================

bool BlendFunc_ChAsymInv::Value(const math_Vector& X, math_Vector& F)
{
  const bool Error = ComputeValues(X, 0, 0);
  F                = FX;
  return Error;
}

//=================================================================================================

bool BlendFunc_ChAsymInv::Derivatives(const math_Vector& X, math_Matrix& D)
{
  const bool Error = ComputeValues(X, 1, 1);
  D                = DX;
  return Error;
}

//=================================================================================================

bool BlendFunc_ChAsymInv::Values(const math_Vector& X, math_Vector& F, math_Matrix& D)
{
  const bool Error = ComputeValues(X, 0, 1);
  F                = FX;
  D                = DX;
  return Error;
  /*  std::cout<<std::endl;
    std::cout<<" test ChAsymInv"<<std::endl;
    std::cout<<"calcul exact  <-->  approche"<<std::endl;

    math_Vector X1(1,4);
    math_Vector F1(1,4);
    X1 = X; X1(1) += 1.e-10;
    Value(X1,F1);
    std::cout<<"D(1,1) : "<<D(1,1)<<" "<<(F1(1) - F(1)) * 1.e10<<std::endl;
    std::cout<<"D(2,1) : "<<D(2,1)<<" "<<(F1(2) - F(2)) * 1.e10<<std::endl;
    std::cout<<"D(3,1) : "<<D(3,1)<<" "<<(F1(3) - F(3)) * 1.e10<<std::endl;
    std::cout<<"D(4,1) : "<<D(4,1)<<" "<<(F1(4) - F(4)) * 1.e10<<std::endl;
    X1 = X; X1(2) += 1.e-10;
    Value(X1,F1);
    std::cout<<"D(1,2) : "<<D(1,2)<<" "<<(F1(1) - F(1)) * 1.e10<<std::endl;
    std::cout<<"D(2,2) : "<<D(2,2)<<" "<<(F1(2) - F(2)) * 1.e10<<std::endl;
    std::cout<<"D(3,2) : "<<D(3,2)<<" "<<(F1(3) - F(3)) * 1.e10<<std::endl;
    std::cout<<"D(4,2) : "<<D(4,2)<<" "<<(F1(4) - F(4)) * 1.e10<<std::endl;
    X1 = X; X1(3) += 1.e-10;
    Value(X1,F1);
    std::cout<<"D(1,3) : "<<D(1,3)<<" "<<(F1(1) - F(1)) * 1.e10<<std::endl;
    std::cout<<"D(2,3) : "<<D(2,3)<<" "<<(F1(2) - F(2)) * 1.e10<<std::endl;
    std::cout<<"D(3,3) : "<<D(3,3)<<" "<<(F1(3) - F(3)) * 1.e10<<std::endl;
    std::cout<<"D(4,3) : "<<D(4,3)<<" "<<(F1(4) - F(4)) * 1.e10<<std::endl;
    X1 = X; X1(4) += 1.e-10;
    Value(X1,F1);
    std::cout<<"D(1,4) : "<<D(1,4)<<" "<<(F1(1) - F(1)) * 1.e10<<std::endl;
    std::cout<<"D(2,4) : "<<D(2,4)<<" "<<(F1(2) - F(2)) * 1.e10<<std::endl;
    std::cout<<"D(3,4) : "<<D(3,4)<<" "<<(F1(3) - F(3)) * 1.e10<<std::endl;
    std::cout<<"D(4,4) : "<<D(4,4)<<" "<<(F1(4) - F(4)) * 1.e10<<std::endl;*/
}
