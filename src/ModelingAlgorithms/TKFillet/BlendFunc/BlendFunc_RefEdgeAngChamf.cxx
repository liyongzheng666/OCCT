// Copyright (c) 2026 OPEN CASCADE SAS / Local Research Extension
//
// Implementation of the 10x10 Three-Layer Decoupled Reference-Edge Distance-Angle Chamfer Solver
// with SolidWorks 2026 / Parasolid Strict B1 Dual-Regime Parity Extension.

#include <BlendFunc_RefEdgeAngChamf.hxx>

#include <ElSLib.hxx>
#include <Extrema_ExtPS.hxx>
#include <Extrema_GenLocateExtPS.hxx>
#include <GeomAbs_CurveType.hxx>
#include <GeomAbs_SurfaceType.hxx>
#include <gp_Ax1.hxx>
#include <gp_Circ.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>
#include <gp_Vec2d.hxx>
#include <math_Gauss.hxx>
#include <math_SVD.hxx>
#include <Precision.hxx>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>

namespace
{

struct SurfDiffGeom
{
  gp_Pnt P;
  gp_Vec Pu, Pv;
  gp_Vec Puu, Puv, Pvv;
  gp_Vec N;    //!< Unit surface normal (with sign)
  gp_Vec DNdu; //!< Exact Weingarten derivative dn/du (2nd fundamental form)
  gp_Vec DNdv; //!< Exact Weingarten derivative dn/dv (2nd fundamental form)
};

bool evalSurface(const occ::handle<Adaptor3d_Surface>& theSurf,
                 const double                          theU,
                 const double                          theV,
                 const double                          theNormSign,
                 const bool                            theNeedD2,
                 SurfDiffGeom&                         theOut)
{
  if (!theNeedD2)
  {
    theSurf->D1(theU, theV, theOut.P, theOut.Pu, theOut.Pv);
    theOut.Puu = gp_Vec(0., 0., 0.);
    theOut.Puv = gp_Vec(0., 0., 0.);
    theOut.Pvv = gp_Vec(0., 0., 0.);
  }
  else
  {
    theSurf->D2(theU, theV, theOut.P, theOut.Pu, theOut.Pv, theOut.Puu, theOut.Pvv, theOut.Puv);
  }

  const gp_Vec aRawN  = theOut.Pu.Crossed(theOut.Pv);
  const double aNormN = aRawN.Magnitude();
  if (aNormN <= 1.e-15)
  {
    return false;
  }
  const double aInvN = theNormSign / aNormN;
  theOut.N           = aRawN * aInvN;

  if (theNeedD2)
  {
    // Since N = s * RawN / |RawN| with s in {+1,-1}, Nhat = s*N and (Nhat . dRawN)*Nhat = (N . dRawN)*N.
    const gp_Vec aDRawDu = theOut.Puu.Crossed(theOut.Pv) + theOut.Pu.Crossed(theOut.Puv);
    const gp_Vec aDRawDv = theOut.Puv.Crossed(theOut.Pv) + theOut.Pu.Crossed(theOut.Pvv);
    theOut.DNdu          = (aDRawDu - theOut.N.Dot(aDRawDu) * theOut.N) * aInvN;
    theOut.DNdv          = (aDRawDv - theOut.N.Dot(aDRawDv) * theOut.N) * aInvN;
  }
  else
  {
    theOut.DNdu = gp_Vec(0., 0., 0.);
    theOut.DNdv = gp_Vec(0., 0., 0.);
  }
  return true;
}

//! Projects a 3D point onto theSurf (fast analytic ElSLib path + Extrema fallback).
bool invertSurfaceUV(const occ::handle<Adaptor3d_Surface>& theSurf,
                     const gp_Pnt&                         thePt,
                     const double                          theUSeed,
                     const double                          theVSeed,
                     double&                               theU,
                     double&                               theV)
{
  const GeomAbs_SurfaceType aType  = theSurf->GetType();
  double                    aU     = theUSeed;
  double                    aV     = theVSeed;
  bool                      aFound = false;

  switch (aType)
  {
    case GeomAbs_Plane:
      ElSLib::Parameters(theSurf->Plane(), thePt, aU, aV);
      aFound = true;
      break;
    case GeomAbs_Cylinder:
      ElSLib::Parameters(theSurf->Cylinder(), thePt, aU, aV);
      aFound = true;
      break;
    case GeomAbs_Cone:
      ElSLib::Parameters(theSurf->Cone(), thePt, aU, aV);
      aFound = true;
      break;
    case GeomAbs_Sphere:
      ElSLib::Parameters(theSurf->Sphere(), thePt, aU, aV);
      aFound = true;
      break;
    case GeomAbs_Torus:
      ElSLib::Parameters(theSurf->Torus(), thePt, aU, aV);
      aFound = true;
      break;
    default:
      break;
  }

  if (!aFound)
  {
    const double           aTolU = theSurf->UResolution(1.e-7);
    const double           aTolV = theSurf->VResolution(1.e-7);
    Extrema_GenLocateExtPS aLoc(*theSurf, aTolU, aTolV);
    aLoc.Perform(thePt, theUSeed, theVSeed);
    if (aLoc.IsDone())
    {
      aLoc.Point().Parameter(aU, aV);
      aFound = true;
    }
  }

  if (!aFound)
  {
    const double aTolU = theSurf->UResolution(1.e-6);
    const double aTolV = theSurf->VResolution(1.e-6);
    double       aU1   = theSurf->FirstUParameter();
    double       aU2   = theSurf->LastUParameter();
    double       aV1   = theSurf->FirstVParameter();
    double       aV2   = theSurf->LastVParameter();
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
    Extrema_ExtPS anExt(thePt, *theSurf, aU1, aU2, aV1, aV2, aTolU, aTolV);
    if (anExt.IsDone() && anExt.NbExt() > 0)
    {
      double aBestSq = RealLast();
      for (int i = 1; i <= anExt.NbExt(); ++i)
      {
        if (anExt.SquareDistance(i) < aBestSq)
        {
          aBestSq = anExt.SquareDistance(i);
          anExt.Point(i).Parameter(aU, aV);
        }
      }
      aFound = true;
    }
  }

  if (aFound)
  {
    theU = aU;
    theV = aV;
  }
  return aFound;
}

//! Pulls a tangent 3D vector theTanVec back into surface (du, dv) via 1st fundamental form.
bool pullbackTangentUV(const SurfDiffGeom& theG,
                       const gp_Vec&       theTanVec,
                       double&             theDu,
                       double&             theDv)
{
  const double aE   = theG.Pu.SquareMagnitude();
  const double aF   = theG.Pu.Dot(theG.Pv);
  const double aG   = theG.Pv.SquareMagnitude();
  const double aDet = aE * aG - aF * aF;
  if (aDet <= 1.e-24)
  {
    theDu = 0.0;
    theDv = 0.0;
    return false;
  }
  const double aRhsU = theTanVec.Dot(theG.Pu);
  const double aRhsV = theTanVec.Dot(theG.Pv);
  theDu              = (aG * aRhsU - aF * aRhsV) / aDet;
  theDv              = (-aF * aRhsU + aE * aRhsV) / aDet;
  return true;
}

//! Checks whether theAxis is collinear with theRefAxis (parallel directions + origin lies on line).
bool areAxesCollinear(const gp_Ax1& theAxis, const gp_Ax1& theRefAxis)
{
  if (std::abs(theAxis.Direction().Dot(theRefAxis.Direction())) < 1.0 - 1.e-6)
  {
    return false;
  }
  const gp_Vec aDiff(theRefAxis.Location(), theAxis.Location());
  const double aPerpDist = aDiff.Crossed(gp_Vec(theRefAxis.Direction())).Magnitude();
  return aPerpDist < 1.e-4;
}

//! True iff surface is an extruded plane/cylinder parallel to a Line spine (Plane chamfer fast-path).
bool isParallelExtrusionSurface(const occ::handle<Adaptor3d_Surface>& theSurf,
                                const gp_Dir&                         theLineDir)
{
  const GeomAbs_SurfaceType aType = theSurf->GetType();
  if (aType == GeomAbs_Plane)
  {
    return std::abs(theSurf->Plane().Axis().Direction().Dot(theLineDir)) < 1.e-6;
  }
  if (aType == GeomAbs_Cylinder)
  {
    return std::abs(theSurf->Cylinder().Axis().Direction().Dot(theLineDir)) > 1.0 - 1.e-6;
  }
  // Cones (Probe 6 / Test B), spheres, tori, BSplines along a line spine cannot form a single Plane chamfer.
  return false;
}

//! True iff surface is a surface of revolution coaxial with a Circle spine (Cone chamfer fast-path).
bool isCoaxialRevolutionSurface(const occ::handle<Adaptor3d_Surface>& theSurf,
                                const gp_Ax1&                         theCircAxis)
{
  const GeomAbs_SurfaceType aType = theSurf->GetType();
  switch (aType)
  {
    case GeomAbs_Plane:
      return std::abs(theSurf->Plane().Axis().Direction().Dot(theCircAxis.Direction())) > 1.0 - 1.e-6;
    case GeomAbs_Cylinder:
      return areAxesCollinear(theSurf->Cylinder().Axis(), theCircAxis);
    case GeomAbs_Cone:
      return areAxesCollinear(theSurf->Cone().Axis(), theCircAxis);
    case GeomAbs_Torus:
      return areAxesCollinear(theSurf->Torus().Axis(), theCircAxis);
    case GeomAbs_Sphere: {
      const gp_Vec aDiff(theCircAxis.Location(), theSurf->Sphere().Location());
      return aDiff.Crossed(gp_Vec(theCircAxis.Direction())).Magnitude() < 1.e-4;
    }
    default:
      return false;
  }
}

//! Estimates initial sphere center C and offsets (x7, x8) via least-squares intersection
//! of the two normal lines L1: P1 + x7*n1 and L2: P2 + x8*n2.
void estimateCenterAndOffsets(const gp_Pnt& theP1,
                              const gp_Vec& theN1,
                              const gp_Pnt& theP2,
                              const gp_Vec& theN2,
                              gp_Pnt&       theC,
                              double&       theX7,
                              double&       theX8)
{
  const gp_Vec aDiff(theP1, theP2);
  const double aDot  = theN1.Dot(theN2);
  const double aDen  = 1.0 - aDot * aDot;
  const double aRhs1 = theN1.Dot(aDiff);
  const double aRhs2 = -theN2.Dot(aDiff);
  if (std::abs(aDen) > 1.e-12)
  {
    theX7 = (aRhs1 + aDot * aRhs2) / aDen;
    theX8 = (aDot * aRhs1 + aRhs2) / aDen;
  }
  else
  {
    theX7 = 0.0;
    theX8 = 0.0;
  }
  const gp_XYZ aC1 = theP1.XYZ() + theX7 * theN1.XYZ();
  const gp_XYZ aC2 = theP2.XYZ() + theX8 * theN2.XYZ();
  theC.SetXYZ(0.5 * (aC1 + aC2));
}

bool solveLinear10(const math_Matrix& theJ, const math_Vector& theRhs, math_Vector& theSol)
{
  math_Gauss aGauss(theJ, 1.e-12);
  if (aGauss.IsDone())
  {
    aGauss.Solve(theRhs, theSol);
    return true;
  }
  math_SVD aSVD(theJ);
  if (aSVD.IsDone())
  {
    aSVD.Solve(theRhs, theSol, 1.e-10);
    return true;
  }
  return false;
}

double vecInfNorm(const math_Vector& theV)
{
  double aMax = 0.0;
  for (int i = theV.Lower(); i <= theV.Upper(); ++i)
  {
    aMax = std::max(aMax, std::abs(theV(i)));
  }
  return aMax;
}

double vecL2Norm(const math_Vector& theV)
{
  double aSum = 0.0;
  for (int i = theV.Lower(); i <= theV.Upper(); ++i)
  {
    aSum += theV(i) * theV(i);
  }
  return std::sqrt(aSum);
}

//! Verifies that a Regime 1 intersection lies on the NEAR side of tangency (not the spurious
//! far intersection on a concave circle/sphere).
bool isRegime1NearRoot(const occ::handle<Adaptor3d_Surface>& theSurf,
                       const double                          theU,
                       const double                          theV,
                       const double                          theNormSign,
                       const gp_Pnt&                         thePtSpine,
                       const gp_Vec&                         theNBev)
{
  SurfDiffGeom aG;
  if (!evalSurface(theSurf, theU, theV, theNormSign, false, aG))
  {
    return false;
  }
  const gp_Vec aDelta(thePtSpine, aG.P);
  // Tangent projection of (P - S) onto surface tangent plane at P (points away from S along surface):
  const gp_Vec aTanAway = aDelta - aDelta.Dot(aG.N) * aG.N;
  if (aTanAway.SquareMagnitude() <= 1.e-18)
  {
    return false;
  }
  // At the near root, surface enters the bevel half-space (n_bev side) moving away from S => dot > 0.
  // At the far root past concave tangency, surface exits the bevel half-space => dot < 0.
  return aTanAway.Dot(theNBev) > 0.0;
}

} // namespace

//=================================================================================================

BlendFunc_ChamferAngleMode BlendFunc_GetChamferAngleMode()
{
  const char* aModeEnv = std::getenv("OCCT_CHAMFER_ANGLE_MODE");
  if (aModeEnv != nullptr && aModeEnv[0] != '\0')
  {
    if (std::strcmp(aModeEnv, "original") == 0 || std::strcmp(aModeEnv, "endpoint") == 0
        || std::strcmp(aModeEnv, "0") == 0)
    {
      return BlendFunc_ChamferAngleMode::Original;
    }
    if (std::strcmp(aModeEnv, "spine") == 0 || std::strcmp(aModeEnv, "1") == 0)
    {
      return BlendFunc_ChamferAngleMode::SpineTangent;
    }
    if (std::strcmp(aModeEnv, "10x10") == 0 || std::strcmp(aModeEnv, "chord") == 0
        || std::strcmp(aModeEnv, "2") == 0)
    {
      return BlendFunc_ChamferAngleMode::Chord10x10;
    }
    if (std::strcmp(aModeEnv, "sw") == 0 || std::strcmp(aModeEnv, "swparity") == 0
        || std::strcmp(aModeEnv, "parasolid") == 0 || std::strcmp(aModeEnv, "b1") == 0
        || std::strcmp(aModeEnv, "3") == 0)
    {
      return BlendFunc_ChamferAngleMode::SwParity;
    }
  }

  // Backward compatibility with previous toggle OCCT_CHAMFER_SPINE_TANGENT
  const char* aSpineEnv = std::getenv("OCCT_CHAMFER_SPINE_TANGENT");
  if (aSpineEnv != nullptr && aSpineEnv[0] != '\0')
  {
    if (aSpineEnv[0] == '0' && aSpineEnv[1] == '\0')
    {
      return BlendFunc_ChamferAngleMode::Original;
    }
    if (aSpineEnv[0] == '1' && aSpineEnv[1] == '\0')
    {
      return BlendFunc_ChamferAngleMode::SpineTangent;
    }
  }

  // Default: Strict SolidWorks 2026 / Parasolid B1 Dual-Regime Parity
  return BlendFunc_ChamferAngleMode::SwParity;
}

//=================================================================================================

void BlendFunc_GetInwardSignsFromChoix(const int theChoix,
                                       double&   theNormSign1,
                                       double&   theNormSign2)
{
  switch (theChoix)
  {
    case 1:
    case 2:
      theNormSign1 = 1.0;
      theNormSign2 = 1.0;
      break;
    case 3:
    case 4:
      theNormSign1 = -1.0;
      theNormSign2 = 1.0;
      break;
    case 5:
    case 6:
      theNormSign1 = -1.0;
      theNormSign2 = -1.0;
      break;
    case 7:
    case 8:
      theNormSign1 = 1.0;
      theNormSign2 = -1.0;
      break;
    default:
      theNormSign1 = 1.0;
      theNormSign2 = 1.0;
      break;
  }
}

//=================================================================================================

bool BlendFunc_EvalSpineUnitNormal(const occ::handle<Adaptor3d_Surface>& theSurf,
                                   const gp_Pnt&                         thePtSpine,
                                   const gp_Vec&                         theDSpine,
                                   const double                          theUSeed,
                                   const double                          theVSeed,
                                   const double                          theNormSign,
                                   const bool                            theNeedDeriv,
                                   gp_Vec&                               theUnitNormal,
                                   gp_Vec&                               theDUnitNormalDs)
{
  if (theSurf->GetType() == GeomAbs_Plane)
  {
    SurfDiffGeom aG;
    if (!evalSurface(theSurf, theUSeed, theVSeed, theNormSign, false, aG))
    {
      return false;
    }
    theUnitNormal    = aG.N;
    theDUnitNormalDs = gp_Vec(0., 0., 0.);
    return true;
  }

  double aU = theUSeed, aV = theVSeed;
  if (!invertSurfaceUV(theSurf, thePtSpine, theUSeed, theVSeed, aU, aV))
  {
    return false;
  }

  SurfDiffGeom aG;
  if (!evalSurface(theSurf, aU, aV, theNormSign, theNeedDeriv, aG))
  {
    return false;
  }
  theUnitNormal = aG.N;

  if (theNeedDeriv)
  {
    double aDu = 0., aDv = 0.;
    if (pullbackTangentUV(aG, theDSpine, aDu, aDv))
    {
      theDUnitNormalDs.SetLinearForm(aDu, aG.DNdu, aDv, aG.DNdv);
    }
    else
    {
      theDUnitNormalDs = gp_Vec(0., 0., 0.);
    }
  }
  else
  {
    theDUnitNormalDs = gp_Vec(0., 0., 0.);
  }
  return true;
}

//=================================================================================================

BlendFunc_SwWedgeParams BlendFunc_ComputeSwWedgeParams(const gp_Vec& theN1,
                                                       const gp_Vec& theDN1Ds,
                                                       const gp_Vec& theN2,
                                                       const gp_Vec& theDN2Ds,
                                                       const double  theDist,
                                                       const double  theAlphaRad,
                                                       const int     theRefFace)
{
  BlendFunc_SwWedgeParams aOut;
  const gp_Vec&           aNa  = (theRefFace == 1) ? theN1 : theN2;
  const gp_Vec&           aDNa = (theRefFace == 1) ? theDN1Ds : theDN2Ds;
  const gp_Vec&           aNb  = (theRefFace == 1) ? theN2 : theN1;
  const gp_Vec&           aDNb = (theRefFace == 1) ? theDN2Ds : theDN1Ds;

  double aCosPhi = -aNa.Dot(aNb);
  if (aCosPhi > 0.999999999999)
  {
    aCosPhi = 0.999999999999;
  }
  else if (aCosPhi < -0.999999999999)
  {
    aCosPhi = -0.999999999999;
  }
  const double aSinPhiSq = std::max(0.0, 1.0 - aCosPhi * aCosPhi);
  const double aSinPhi   = std::sqrt(aSinPhiSq);
  if (aSinPhi <= 1.e-6)
  {
    return aOut;
  }

  const double aPhi    = std::acos(aCosPhi);
  const double aDPhiDs = (aDNa.Dot(aNb) + aNa.Dot(aDNb)) / aSinPhi;

  const double aPhiPlusA = aPhi + theAlphaRad;
  const double aSinPA    = std::sin(aPhiPlusA);
  const double aCosPA    = std::cos(aPhiPlusA);
  if (aSinPA <= 1.e-6)
  {
    return aOut;
  }

  const double aSinA  = std::sin(theAlphaRad);
  const double aCosA  = std::cos(theAlphaRad);
  const double aD     = std::abs(theDist);
  const double aInvPA = 1.0 / (aSinPA * aSinPA);

  // Exact Parasolid Regime 2 signed offset distances:
  //   r_a* = -D * cot(phi + alpha)   [< 0 when phi + alpha < pi/2 !]
  //   r_b* =  D * cos(alpha) / sin(phi + alpha)
  const double aRa    = -aD * aCosPA / aSinPA;
  const double aRb    = aD * aCosA / aSinPA;
  const double aDRaDs = (aD * aInvPA) * aDPhiDs;
  const double aDRbDs = (-aD * aCosA * aCosPA * aInvPA) * aDPhiDs;

  // Exact Regime 1 virtual tangent-wedge bevel plane unit normal:
  //   n_bev = (sin(phi + alpha) * n_a + sin(alpha) * n_b) / sin(phi)
  const double aWa    = aSinPA / aSinPhi;
  const double aWb    = aSinA / aSinPhi;
  const double aDWaDs = (-aSinA / aSinPhiSq) * aDPhiDs;
  const double aDWbDs = (-aSinA * aCosPhi / aSinPhiSq) * aDPhiDs;

  aOut.IsValid = true;
  aOut.Phi     = aPhi;
  aOut.DPhiDs  = aDPhiDs;
  if (theRefFace == 1)
  {
    aOut.R1    = aRa;
    aOut.DR1Ds = aDRaDs;
    aOut.R2    = aRb;
    aOut.DR2Ds = aDRbDs;
  }
  else
  {
    aOut.R1    = aRb;
    aOut.DR1Ds = aDRbDs;
    aOut.R2    = aRa;
    aOut.DR2Ds = aDRaDs;
  }
  aOut.NBev.SetLinearForm(aWa, aNa, aWb, aNb);
  aOut.DNBevDs = aDWaDs * aNa + aWa * aDNa + aDWbDs * aNb + aWb * aDNb;
  return aOut;
}

//=================================================================================================

BlendFunc_ChamferRegime BlendFunc_SelectSwRegimeB1(const occ::handle<Adaptor3d_Surface>& theS1,
                                                   const occ::handle<Adaptor3d_Surface>& theS2,
                                                   const occ::handle<Adaptor3d_Curve>&   theSpine,
                                                   const double                          theSpinePar,
                                                   const double                          theDist,
                                                   const double                          theAlphaRad,
                                                   const int                             theRefFace,
                                                   const double                          theNormSign1,
                                                   const double                          theNormSign2,
                                                   const double                          theU1Seed,
                                                   const double                          theV1Seed,
                                                   const double                          theU2Seed,
                                                   const double                          theV2Seed)
{
  // Step 1: Check Analytic Fast-Path eligibility (Plane 4001 or Cone 4003) directly from
  // the two surfaces (S1, S2) and spine tangent dS/ds (immune to ChFiDS_ElSpine BSpline wrapping!).
  // Verified on SolidWorks 2026 Probes 1-6 and Tests A/B/C:
  // Any non-planar / non-conical chamfer (e.g. Cone+AxialPlane BSURF 4006, 3D ellipse, freeform)
  // ALWAYS uses Regime 2 (even when D < D_crit or on 100% convex cones!) to guarantee zero mid-edge steps.
  gp_Pnt aPtS;
  gp_Vec aDS;
  theSpine->D1(theSpinePar, aPtS, aDS);
  if (aDS.SquareMagnitude() <= 1.e-24)
  {
    return BlendFunc_ChamferRegime::SwRegime2Offset;
  }
  const gp_Dir aTau(aDS);

  // 1A) Analytic Plane (4001) fast-path: both surfaces are parallel extrusions (Plane/Cylinder) along aTau
  bool aAnalyticFastPath =
    isParallelExtrusionSurface(theS1, aTau) && isParallelExtrusionSurface(theS2, aTau);

  // 1B) Analytic Cone (4003) fast-path: both surfaces are coaxial surfaces of revolution around a common axis
  if (!aAnalyticFastPath)
  {
    const GeomAbs_SurfaceType aT1      = theS1->GetType();
    const GeomAbs_SurfaceType aT2      = theS2->GetType();
    bool                      aHasAxis = false;
    gp_Ax1                    aRevAxis;
    if (aT1 == GeomAbs_Cylinder)
    {
      aRevAxis = theS1->Cylinder().Axis();
      aHasAxis = true;
    }
    else if (aT1 == GeomAbs_Cone)
    {
      aRevAxis = theS1->Cone().Axis();
      aHasAxis = true;
    }
    else if (aT1 == GeomAbs_Torus)
    {
      aRevAxis = theS1->Torus().Axis();
      aHasAxis = true;
    }
    else if (aT2 == GeomAbs_Cylinder)
    {
      aRevAxis = theS2->Cylinder().Axis();
      aHasAxis = true;
    }
    else if (aT2 == GeomAbs_Cone)
    {
      aRevAxis = theS2->Cone().Axis();
      aHasAxis = true;
    }
    else if (aT2 == GeomAbs_Torus)
    {
      aRevAxis = theS2->Torus().Axis();
      aHasAxis = true;
    }
    else if (aT1 == GeomAbs_Sphere && aT2 == GeomAbs_Plane)
    {
      aRevAxis = gp_Ax1(theS1->Sphere().Location(), theS2->Plane().Axis().Direction());
      aHasAxis = true;
    }
    else if (aT2 == GeomAbs_Sphere && aT1 == GeomAbs_Plane)
    {
      aRevAxis = gp_Ax1(theS2->Sphere().Location(), theS1->Plane().Axis().Direction());
      aHasAxis = true;
    }
    else if (aT1 == GeomAbs_Sphere && aT2 == GeomAbs_Sphere)
    {
      const gp_Vec aCC(theS1->Sphere().Location(), theS2->Sphere().Location());
      if (aCC.Magnitude() > 1.e-6)
      {
        aRevAxis = gp_Ax1(theS1->Sphere().Location(), gp_Dir(aCC));
        aHasAxis = true;
      }
    }

    if (aHasAxis && std::abs(aTau.Dot(aRevAxis.Direction())) < 1.e-4
        && isCoaxialRevolutionSurface(theS1, aRevAxis)
        && isCoaxialRevolutionSurface(theS2, aRevAxis))
    {
      aAnalyticFastPath = true;
    }
  }

  if (!aAnalyticFastPath)
  {
    return BlendFunc_ChamferRegime::SwRegime2Offset;
  }

  // Step 2: Evaluate concave normal curvature kappa_conc along each face's inward section tangent
  // at spine point S(theSpinePar), and test exact tangency threshold D <= R_eff * tan(alpha / 2).
  double aU1 = theU1Seed, aV1 = theV1Seed;
  double aU2 = theU2Seed, aV2 = theV2Seed;
  if (!invertSurfaceUV(theS1, aPtS, theU1Seed, theV1Seed, aU1, aV1)
      || !invertSurfaceUV(theS2, aPtS, theU2Seed, theV2Seed, aU2, aV2))
  {
    return BlendFunc_ChamferRegime::SwRegime2Offset;
  }

  SurfDiffGeom aG1, aG2;
  if (!evalSurface(theS1, aU1, aV1, theNormSign1, true, aG1)
      || !evalSurface(theS2, aU2, aV2, theNormSign2, true, aG2))
  {
    return BlendFunc_ChamferRegime::SwRegime2Offset;
  }

  const double aCosPhi = std::max(-0.999999, std::min(0.999999, -aG1.N.Dot(aG2.N)));
  const double aSinPhi = std::sqrt(std::max(0.0, 1.0 - aCosPhi * aCosPhi));
  if (aSinPhi <= 1.e-6)
  {
    return BlendFunc_ChamferRegime::SwRegime2Offset;
  }
  const double aPhi = std::acos(aCosPhi);

  // Inward section tangents at spine S:
  //   t1 = (n2 + cos(phi)*n1) / sin(phi),  t2 = (n1 + cos(phi)*n2) / sin(phi)
  gp_Vec aT1, aT2;
  aT1.SetLinearForm(1.0 / aSinPhi, aG2.N, aCosPhi / aSinPhi, aG1.N);
  aT2.SetLinearForm(1.0 / aSinPhi, aG1.N, aCosPhi / aSinPhi, aG2.N);

  auto evalConcaveCurvature = [](const SurfDiffGeom& theG, const gp_Vec& theTan) -> double {
    double aDu = 0., aDv = 0.;
    if (!pullbackTangentUV(theG, theTan, aDu, aDv))
    {
      return 0.0;
    }
    gp_Vec aDnDsig;
    aDnDsig.SetLinearForm(aDu, theG.DNdu, aDv, theG.DNdv);
    // Positive when surface curves AWAY from inward solid normal n (i.e. concave arc, center outside solid).
    return theTan.Dot(aDnDsig);
  };

  const double aKappa1 = evalConcaveCurvature(aG1, aT1);
  const double aKappa2 = evalConcaveCurvature(aG2, aT2);

  const double aKappaRef = (theRefFace == 1) ? aKappa1 : aKappa2;
  const double aKappaOpp = (theRefFace == 1) ? aKappa2 : aKappa1;
  const double aD        = std::abs(theDist);

  // Reference face tangency guard: D <= R_eff * tan(alpha / 2)
  // Empirically verified vs SolidWorks 2026 to 0.0002 deg (switches at 31.8907->31.8909 deg
  // for R=70, D=20 Ref=Cyl and 51.0575->51.0577 deg for Ref=Plane).
  const double aTanHalfA = std::tan(0.5 * theAlphaRad);
  if (aKappaRef > 1.e-12 && aD * aKappaRef > (1.0 - 1.e-6) * aTanHalfA)
  {
    return BlendFunc_ChamferRegime::SwRegime2Offset;
  }

  // Opposite face tangency guard: d_b <= R_eff_b * tan(beta / 2), beta = pi - phi - alpha
  const double aSinPA = std::sin(aPhi + theAlphaRad);
  const double aBeta  = M_PI - aPhi - theAlphaRad;
  if (aSinPA <= 1.e-6 || aBeta <= 1.e-4)
  {
    return BlendFunc_ChamferRegime::SwRegime2Offset;
  }
  const double aDb = aD * std::sin(theAlphaRad) / aSinPA;
  if (aKappaOpp > 1.e-12 && aDb * aKappaOpp > (1.0 - 1.e-6) * std::tan(0.5 * aBeta))
  {
    return BlendFunc_ChamferRegime::SwRegime2Offset;
  }

  return BlendFunc_ChamferRegime::SwRegime1Bevel;
}

//=================================================================================================

BlendFunc_RefEdgeAngChamfFunction::BlendFunc_RefEdgeAngChamfFunction(
  const occ::handle<Adaptor3d_Surface>& theS1,
  const occ::handle<Adaptor3d_Surface>& theS2,
  const occ::handle<Adaptor3d_Curve>&   theSpine,
  const double                          theRhoF,
  const double                          theAlphaRad,
  const int                             theRefFace,
  const double                          theNormSign1,
  const double                          theNormSign2,
  const double                          theE1Sign,
  const double                          theChordSign,
  const occ::handle<Adaptor2d_Curve2d>& theTopEdge,
  const double                          theFixedSpinePar,
  const BlendFunc_ChamferRegime         theRegime)
    : myS1(theS1),
      myS2(theS2),
      mySpine(theSpine),
      myTopEdge(theTopEdge),
      myRhoF(std::abs(theRhoF)),
      myAlpha(theAlphaRad),
      myRefFace(theRefFace),
      myNormSign1(theNormSign1 >= 0. ? 1.0 : -1.0),
      myNormSign2(theNormSign2 >= 0. ? 1.0 : -1.0),
      myE1Sign(theE1Sign >= 0. ? 1.0 : -1.0),
      myChordSign(theChordSign >= 0. ? 1.0 : -1.0),
      myFixedSpinePar(theFixedSpinePar),
      myRegime(theRegime == BlendFunc_ChamferRegime::SwAutoB1
                 ? BlendFunc_ChamferRegime::SwRegime2Offset
                 : theRegime)
{
}

//=================================================================================================

int BlendFunc_RefEdgeAngChamfFunction::NbVariables() const
{
  return 10;
}

//=================================================================================================

int BlendFunc_RefEdgeAngChamfFunction::NbEquations() const
{
  return 10;
}

//=================================================================================================

bool BlendFunc_RefEdgeAngChamfFunction::Value(const math_Vector& theX, math_Vector& theF)
{
  return evaluate(theX, &theF, nullptr);
}

//=================================================================================================

bool BlendFunc_RefEdgeAngChamfFunction::Derivatives(const math_Vector& theX, math_Matrix& theD)
{
  return evaluate(theX, nullptr, &theD);
}

//=================================================================================================

bool BlendFunc_RefEdgeAngChamfFunction::Values(const math_Vector& theX,
                                               math_Vector&       theF,
                                               math_Matrix&       theD)
{
  return evaluate(theX, &theF, &theD);
}

//=================================================================================================

bool BlendFunc_RefEdgeAngChamfFunction::evaluate(const math_Vector& theX,
                                                 math_Vector*       theF,
                                                 math_Matrix*       theD) const
{
  const bool aNeedJ  = (theD != nullptr);
  const bool aEndArc = !myTopEdge.IsNull();

  const gp_Pnt aC(theX(1), theX(2), theX(3));
  double       aU1 = 0., aV1 = 0., aDu1Dt = 0., aDv1Dt = 0.;
  double       aU2 = 0., aV2 = 0., aSPar = myFixedSpinePar;

  if (aEndArc)
  {
    const double aT = theX(4);
    aU2             = theX(5);
    aV2             = theX(6);
    aSPar           = theX(7);
    if (aNeedJ)
    {
      gp_Pnt2d aP2d;
      gp_Vec2d aV2d;
      myTopEdge->D1(aT, aP2d, aV2d);
      aU1    = aP2d.X();
      aV1    = aP2d.Y();
      aDu1Dt = aV2d.X();
      aDv1Dt = aV2d.Y();
    }
    else
    {
      const gp_Pnt2d aP2d = myTopEdge->Value(aT);
      aU1                 = aP2d.X();
      aV1                 = aP2d.Y();
    }
  }
  else
  {
    aU1 = theX(4);
    aV1 = theX(5);
    aU2 = theX(6);
    aV2 = theX(7);
  }

  const double aX7    = theX(8);
  const double aX8    = theX(9);
  const double aTheta = theX(10);

  SurfDiffGeom aG1, aG2;
  if (!evalSurface(myS1, aU1, aV1, myNormSign1, aNeedJ, aG1)
      || !evalSurface(myS2, aU2, aV2, myNormSign2, aNeedJ, aG2))
  {
    return false;
  }

  gp_Pnt aS;
  gp_Vec aDSds(0., 0., 0.);
  if (aNeedJ && aEndArc)
  {
    mySpine->D1(aSPar, aS, aDSds);
  }
  else
  {
    aS = mySpine->Value(aSPar);
  }

  const gp_Vec aV0(aC, aG1.P);    // P1 - C
  const gp_Vec aV1Vec(aC, aG2.P); // P2 - C
  const gp_Vec aV2Vec(aC, aS);    // S - C
  const gp_Vec aM     = aG1.N.Crossed(aG2.N);
  const double aNormM = aM.Magnitude();
  if (aNormM <= 1.e-15)
  {
    return false;
  }

  // =========================================================================
  // SW PARITY REGIMES (SwRegime1Bevel & SwRegime2Offset):
  //   Layer 1 (f0..f6) is 100% UNCHANGED; ONLY bottom 3 rows (f7..f9) change!
  // =========================================================================
  if (myRegime == BlendFunc_ChamferRegime::SwRegime1Bevel
      || myRegime == BlendFunc_ChamferRegime::SwRegime2Offset)
  {
    gp_Vec aN1S, aDN1S(0., 0., 0.), aN2S, aDN2S(0., 0., 0.);
    const bool aNeedSpineDeriv = (aNeedJ && aEndArc);
    if (!BlendFunc_EvalSpineUnitNormal(myS1, aS, aDSds, aU1, aV1, myNormSign1, aNeedSpineDeriv, aN1S, aDN1S)
        || !BlendFunc_EvalSpineUnitNormal(myS2, aS, aDSds, aU2, aV2, myNormSign2, aNeedSpineDeriv, aN2S, aDN2S))
    {
      return false;
    }

    const BlendFunc_SwWedgeParams aWP =
      BlendFunc_ComputeSwWedgeParams(aN1S, aDN1S, aN2S, aDN2S, myRhoF, myAlpha, myRefFace);
    if (!aWP.IsValid)
    {
      return false;
    }

    const gp_Vec aP1MinusS(aS, aG1.P);
    const gp_Vec aP2MinusS(aS, aG2.P);
    const double aTargetBev = myRhoF * std::sin(myAlpha);

    if (theF != nullptr)
    {
      math_Vector& F = *theF;
      // Layer 1 (f0..f6): 100% IDENTICAL to original 10x10 solver
      F(1) = aV0.Dot(aG1.Pu);
      F(2) = aV0.Dot(aG1.Pv);
      F(3) = aV0.Dot(aG1.N) + aX7;
      F(4) = aV1Vec.Dot(aG2.Pu);
      F(5) = aV1Vec.Dot(aG2.Pv);
      F(6) = aV1Vec.Dot(aG2.N) + aX8;
      F(7) = aV2Vec.Dot(aM);

      // Modified Layer 2 + Layer 3 (f7..f9)
      if (myRegime == BlendFunc_ChamferRegime::SwRegime2Offset)
      {
        F(8)  = aX7 - aWP.R1;
        F(9)  = aX8 - aWP.R2;
        F(10) = aTheta;
      }
      else // SwRegime1Bevel
      {
        F(8)  = aP1MinusS.Dot(aWP.NBev) - aTargetBev;
        F(9)  = aP2MinusS.Dot(aWP.NBev) - aTargetBev;
        F(10) = aTheta;
      }
    }

    if (aNeedJ)
    {
      math_Matrix& J = *theD;
      J.Init(0.0);

      // L1 Columns 1..3: C = (Cx, Cy, Cz)
      auto setRowC = [&](const int theRow, const gp_Vec& theVec) {
        J(theRow, 1) = -theVec.X();
        J(theRow, 2) = -theVec.Y();
        J(theRow, 3) = -theVec.Z();
      };
      setRowC(1, aG1.Pu);
      setRowC(2, aG1.Pv);
      setRowC(3, aG1.N);
      setRowC(4, aG2.Pu);
      setRowC(5, aG2.Pv);
      setRowC(6, aG2.N);
      setRowC(7, aM);

      // L1 Columns 8, 9 (x7, x8) + dummy row 10 (theta)
      J(3, 8)   = 1.0;
      J(6, 9)   = 1.0;
      J(10, 10) = 1.0;

      // L1 surface columns
      auto fillL1Srf1Col = [&](const int     theCol,
                               const gp_Vec& theDP1,
                               const gp_Vec& theDP1u,
                               const gp_Vec& theDP1v,
                               const gp_Vec& theDN1) {
        J(1, theCol)     = theDP1.Dot(aG1.Pu) + aV0.Dot(theDP1u);
        J(2, theCol)     = theDP1.Dot(aG1.Pv) + aV0.Dot(theDP1v);
        J(3, theCol)     = theDP1.Dot(aG1.N) + aV0.Dot(theDN1);
        const gp_Vec aDM = theDN1.Crossed(aG2.N);
        J(7, theCol)     = aV2Vec.Dot(aDM);
      };

      auto fillL1Srf2Col = [&](const int     theCol,
                               const gp_Vec& theDP2,
                               const gp_Vec& theDP2u,
                               const gp_Vec& theDP2v,
                               const gp_Vec& theDN2) {
        J(4, theCol)     = theDP2.Dot(aG2.Pu) + aV1Vec.Dot(theDP2u);
        J(5, theCol)     = theDP2.Dot(aG2.Pv) + aV1Vec.Dot(theDP2v);
        J(6, theCol)     = theDP2.Dot(aG2.N) + aV1Vec.Dot(theDN2);
        const gp_Vec aDM = aG1.N.Crossed(theDN2);
        J(7, theCol)     = aV2Vec.Dot(aDM);
      };

      if (aEndArc)
      {
        const gp_Vec aDP1Dt  = aG1.Pu * aDu1Dt + aG1.Pv * aDv1Dt;
        const gp_Vec aDP1uDt = aG1.Puu * aDu1Dt + aG1.Puv * aDv1Dt;
        const gp_Vec aDP1vDt = aG1.Puv * aDu1Dt + aG1.Pvv * aDv1Dt;
        const gp_Vec aDN1Dt  = aG1.DNdu * aDu1Dt + aG1.DNdv * aDv1Dt;
        fillL1Srf1Col(4, aDP1Dt, aDP1uDt, aDP1vDt, aDN1Dt);
        fillL1Srf2Col(5, aG2.Pu, aG2.Puu, aG2.Puv, aG2.DNdu);
        fillL1Srf2Col(6, aG2.Pv, aG2.Puv, aG2.Pvv, aG2.DNdv);
        J(7, 7) = aDSds.Dot(aM);

        // Modified L2+L3 Jacobian (EndArc mode)
        if (myRegime == BlendFunc_ChamferRegime::SwRegime2Offset)
        {
          J(8, 8) = 1.0;
          J(9, 9) = 1.0;
          J(8, 7) = -aWP.DR1Ds;
          J(9, 7) = -aWP.DR2Ds;
        }
        else // SwRegime1Bevel
        {
          J(8, 4) = aDP1Dt.Dot(aWP.NBev);
          J(8, 7) = -aDSds.Dot(aWP.NBev) + aP1MinusS.Dot(aWP.DNBevDs);
          J(9, 5) = aG2.Pu.Dot(aWP.NBev);
          J(9, 6) = aG2.Pv.Dot(aWP.NBev);
          J(9, 7) = -aDSds.Dot(aWP.NBev) + aP2MinusS.Dot(aWP.DNBevDs);
        }
      }
      else
      {
        fillL1Srf1Col(4, aG1.Pu, aG1.Puu, aG1.Puv, aG1.DNdu);
        fillL1Srf1Col(5, aG1.Pv, aG1.Puv, aG1.Pvv, aG1.DNdv);
        fillL1Srf2Col(6, aG2.Pu, aG2.Puu, aG2.Puv, aG2.DNdu);
        fillL1Srf2Col(7, aG2.Pv, aG2.Puv, aG2.Pvv, aG2.DNdv);

        // Modified L2+L3 Jacobian (Interior Sweep mode)
        if (myRegime == BlendFunc_ChamferRegime::SwRegime2Offset)
        {
          J(8, 8) = 1.0;
          J(9, 9) = 1.0;
        }
        else // SwRegime1Bevel
        {
          J(8, 4) = aG1.Pu.Dot(aWP.NBev);
          J(8, 5) = aG1.Pv.Dot(aWP.NBev);
          J(9, 6) = aG2.Pu.Dot(aWP.NBev);
          J(9, 7) = aG2.Pv.Dot(aWP.NBev);
        }
      }
    }
    return true;
  }

  // =========================================================================
  // ORIGINAL Chord10x10 REGIME (refEdgeAngChamfFcn / AltEndArc.cpp)
  // =========================================================================
  const gp_Vec aMHat = aM / aNormM;

  const gp_Pnt& aPa = (myRefFace == 1) ? aG1.P : aG2.P;
  const gp_Pnt& aPb = (myRefFace == 1) ? aG2.P : aG1.P;
  const gp_Vec& aNa = (myRefFace == 1) ? aG1.N : aG2.N;

  const gp_Vec aE2 = aNa;
  const gp_Vec aE1 = aMHat.Crossed(aNa) * myE1Sign;
  const gp_Vec aW(aS, aPa);    // Pa - S
  const gp_Vec aDCh(aPa, aPb); // Pb - Pa
  const double aLCh = aDCh.Magnitude();
  if (aLCh <= 1.e-15)
  {
    return false;
  }
  const gp_Vec aCrossWD = aW.Crossed(aDCh);
  const double aDistVal = myChordSign * aCrossWD.Dot(aMHat) / aLCh;

  const double aCosT = std::cos(aTheta);
  const double aSinT = std::sin(aTheta);

  if (theF != nullptr)
  {
    math_Vector& F = *theF;
    F(1)           = aV0.Dot(aG1.Pu);
    F(2)           = aV0.Dot(aG1.Pv);
    F(3)           = aV0.Dot(aG1.N) + aX7;
    F(4)           = aV1Vec.Dot(aG2.Pu);
    F(5)           = aV1Vec.Dot(aG2.Pv);
    F(6)           = aV1Vec.Dot(aG2.N) + aX8;
    F(7)           = aV2Vec.Dot(aM);
    F(8)           = aW.Dot(aE1) - myRhoF * aCosT;
    F(9)           = aW.Dot(aE2) - myRhoF * aSinT;
    F(10)          = aDistVal - myRhoF * std::sin(myAlpha);
  }

  if (aNeedJ)
  {
    math_Matrix& J = *theD;
    J.Init(0.0);

    auto setRowC = [&](const int theRow, const gp_Vec& theVec) {
      J(theRow, 1) = -theVec.X();
      J(theRow, 2) = -theVec.Y();
      J(theRow, 3) = -theVec.Z();
    };
    setRowC(1, aG1.Pu);
    setRowC(2, aG1.Pv);
    setRowC(3, aG1.N);
    setRowC(4, aG2.Pu);
    setRowC(5, aG2.Pv);
    setRowC(6, aG2.N);
    setRowC(7, aM);

    J(3, 8)  = 1.0;
    J(6, 9)  = 1.0;
    J(8, 10) = myRhoF * aSinT;
    J(9, 10) = -myRhoF * aCosT;

    const gp_Vec aZero(0., 0., 0.);

    auto fillL2L3Col = [&](const int     theCol,
                           const gp_Vec& theDPa,
                           const gp_Vec& theDPb,
                           const gp_Vec& theDS,
                           const gp_Vec& theDNa,
                           const gp_Vec& theDM) {
      const gp_Vec aDMHat  = (theDM - aMHat.Dot(theDM) * aMHat) / aNormM;
      const gp_Vec aDE2    = theDNa;
      const gp_Vec aDE1    = (aDMHat.Crossed(aNa) + aMHat.Crossed(theDNa)) * myE1Sign;
      const gp_Vec aDW     = theDPa - theDS;
      const gp_Vec aDD     = theDPb - theDPa;
      J(8, theCol)         = aDW.Dot(aE1) + aW.Dot(aDE1);
      J(9, theCol)         = aDW.Dot(aE2) + aW.Dot(aDE2);
      const gp_Vec aDCross = aDW.Crossed(aDCh) + aW.Crossed(aDD);
      const double aDNum   = myChordSign * (aDCross.Dot(aMHat) + aCrossWD.Dot(aDMHat));
      const double aDL     = aDCh.Dot(aDD) / aLCh;
      J(10, theCol)        = (aDNum - aDistVal * aDL) / aLCh;
    };

    auto fillSrf1Col = [&](const int     theCol,
                           const gp_Vec& theDP1,
                           const gp_Vec& theDP1u,
                           const gp_Vec& theDP1v,
                           const gp_Vec& theDN1) {
      J(1, theCol)     = theDP1.Dot(aG1.Pu) + aV0.Dot(theDP1u);
      J(2, theCol)     = theDP1.Dot(aG1.Pv) + aV0.Dot(theDP1v);
      J(3, theCol)     = theDP1.Dot(aG1.N) + aV0.Dot(theDN1);
      const gp_Vec aDM = theDN1.Crossed(aG2.N);
      J(7, theCol)     = aV2Vec.Dot(aDM);
      if (myRefFace == 1)
      {
        fillL2L3Col(theCol, theDP1, aZero, aZero, theDN1, aDM);
      }
      else
      {
        fillL2L3Col(theCol, aZero, theDP1, aZero, aZero, aDM);
      }
    };

    auto fillSrf2Col = [&](const int     theCol,
                           const gp_Vec& theDP2,
                           const gp_Vec& theDP2u,
                           const gp_Vec& theDP2v,
                           const gp_Vec& theDN2) {
      J(4, theCol)     = theDP2.Dot(aG2.Pu) + aV1Vec.Dot(theDP2u);
      J(5, theCol)     = theDP2.Dot(aG2.Pv) + aV1Vec.Dot(theDP2v);
      J(6, theCol)     = theDP2.Dot(aG2.N) + aV1Vec.Dot(theDN2);
      const gp_Vec aDM = aG1.N.Crossed(theDN2);
      J(7, theCol)     = aV2Vec.Dot(aDM);
      if (myRefFace == 2)
      {
        fillL2L3Col(theCol, theDP2, aZero, aZero, theDN2, aDM);
      }
      else
      {
        fillL2L3Col(theCol, aZero, theDP2, aZero, aZero, aDM);
      }
    };

    if (aEndArc)
    {
      const gp_Vec aDP1Dt  = aG1.Pu * aDu1Dt + aG1.Pv * aDv1Dt;
      const gp_Vec aDP1uDt = aG1.Puu * aDu1Dt + aG1.Puv * aDv1Dt;
      const gp_Vec aDP1vDt = aG1.Puv * aDu1Dt + aG1.Pvv * aDv1Dt;
      const gp_Vec aDN1Dt  = aG1.DNdu * aDu1Dt + aG1.DNdv * aDv1Dt;
      fillSrf1Col(4, aDP1Dt, aDP1uDt, aDP1vDt, aDN1Dt);
      fillSrf2Col(5, aG2.Pu, aG2.Puu, aG2.Puv, aG2.DNdu);
      fillSrf2Col(6, aG2.Pv, aG2.Puv, aG2.Pvv, aG2.DNdv);
      J(7, 7) = aDSds.Dot(aM);
      fillL2L3Col(7, aZero, aZero, aDSds, aZero, aZero);
    }
    else
    {
      fillSrf1Col(4, aG1.Pu, aG1.Puu, aG1.Puv, aG1.DNdu);
      fillSrf1Col(5, aG1.Pv, aG1.Puv, aG1.Pvv, aG1.DNdv);
      fillSrf2Col(6, aG2.Pu, aG2.Puu, aG2.Puv, aG2.DNdu);
      fillSrf2Col(7, aG2.Pv, aG2.Puv, aG2.Pvv, aG2.DNdv);
    }
  }

  return true;
}

//=================================================================================================

void BlendFunc_RefEdgeAngChamfFunction::UnpackResult(
  const math_Vector&               theX,
  BlendFunc_RefEdgeAngChamfResult& theRes) const
{
  theRes.UsedRegime = myRegime;
  theRes.C.SetCoord(theX(1), theX(2), theX(3));
  if (!myTopEdge.IsNull())
  {
    theRes.T            = theX(4);
    const gp_Pnt2d aP2d = myTopEdge->Value(theRes.T);
    theRes.U1           = aP2d.X();
    theRes.V1           = aP2d.Y();
    theRes.U2           = theX(5);
    theRes.V2           = theX(6);
    theRes.SPar         = theX(7);
  }
  else
  {
    theRes.T    = 0.0;
    theRes.U1   = theX(4);
    theRes.V1   = theX(5);
    theRes.U2   = theX(6);
    theRes.V2   = theX(7);
    theRes.SPar = myFixedSpinePar;
  }
  theRes.X7    = theX(8);
  theRes.X8    = theX(9);
  theRes.Theta = theX(10);
  theRes.P1    = myS1->Value(theRes.U1, theRes.V1);
  theRes.P2    = myS2->Value(theRes.U2, theRes.V2);
  theRes.S     = mySpine->Value(theRes.SPar);
}

//=================================================================================================

BlendFunc_RefEdgeAngChamfResult BlendFunc_RefEdgeAngChamfSolver::Solve(
  BlendFunc_RefEdgeAngChamfFunction& theFunc,
  const math_Vector&                 theX0,
  const double                       theTol,
  const int                          theMaxIter)
{
  BlendFunc_RefEdgeAngChamfResult aRes;
  math_Vector                     aX(theX0);
  math_Vector                     aF(1, 10), aFN(1, 10), aRhs(1, 10), aDX(1, 10), aXN(1, 10);
  math_Matrix                     aJ(1, 10, 1, 10);

  for (int anIter = 0; anIter < theMaxIter; ++anIter)
  {
    if (!theFunc.Values(aX, aF, aJ))
    {
      break;
    }
    const double aInfNorm = vecInfNorm(aF);
    aRes.ResidualNorm     = aInfNorm;
    aRes.Iterations       = anIter;
    if (aInfNorm < theTol)
    {
      aRes.IsDone = true;
      theFunc.UnpackResult(aX, aRes);
      return aRes;
    }

    for (int i = 1; i <= 10; ++i)
    {
      aRhs(i) = -aF(i);
    }
    if (!solveLinear10(aJ, aRhs, aDX))
    {
      break;
    }

    const double aFNorm = vecL2Norm(aF);
    double       aStep  = 1.0;
    bool         aMoved = false;
    while (aStep >= 1.e-4)
    {
      for (int i = 1; i <= 10; ++i)
      {
        aXN(i) = aX(i) + aStep * aDX(i);
      }
      if (theFunc.Value(aXN, aFN))
      {
        if (vecL2Norm(aFN) < aFNorm || aStep <= 1.e-3)
        {
          aX     = aXN;
          aMoved = true;
          break;
        }
      }
      aStep *= 0.5;
    }
    if (!aMoved)
    {
      break;
    }
  }

  if (theFunc.Value(aX, aF))
  {
    aRes.ResidualNorm = vecInfNorm(aF);
    aRes.IsDone       = (aRes.ResidualNorm < theTol);
    theFunc.UnpackResult(aX, aRes);
  }
  return aRes;
}

//=================================================================================================

BlendFunc_RefEdgeAngChamfResult BlendFunc_RefEdgeAngChamfSolver::SolveSweep(
  const occ::handle<Adaptor3d_Surface>& theS1,
  const occ::handle<Adaptor3d_Surface>& theS2,
  const occ::handle<Adaptor3d_Curve>&   theSpine,
  const double                          theSpinePar,
  const double                          theRhoF,
  const double                          theAlphaRad,
  const int                             theRefFace,
  const double                          theU1Init,
  const double                          theV1Init,
  const double                          theU2Init,
  const double                          theV2Init,
  const double                          theNormSign1,
  const double                          theNormSign2,
  const double                          theTol,
  const int                             theMaxIter,
  const BlendFunc_ChamferRegime         theRegime)
{
  BlendFunc_RefEdgeAngChamfResult aFail;
  SurfDiffGeom                    aG1, aG2;
  if (!evalSurface(theS1, theU1Init, theV1Init, theNormSign1, false, aG1)
      || !evalSurface(theS2, theU2Init, theV2Init, theNormSign2, false, aG2))
  {
    return aFail;
  }

  const gp_Pnt aS     = theSpine->Value(theSpinePar);
  const gp_Vec aM     = aG1.N.Crossed(aG2.N);
  const double aNormM = aM.Magnitude();
  if (aNormM <= 1.e-15)
  {
    return aFail;
  }

  BlendFunc_ChamferRegime aTargetRegime = theRegime;
  const bool              aAllowFallback = (theRegime == BlendFunc_ChamferRegime::SwAutoB1);
  if (aAllowFallback)
  {
    aTargetRegime = BlendFunc_SelectSwRegimeB1(theS1,
                                               theS2,
                                               theSpine,
                                               theSpinePar,
                                               theRhoF,
                                               theAlphaRad,
                                               theRefFace,
                                               theNormSign1,
                                               theNormSign2,
                                               theU1Init,
                                               theV1Init,
                                               theU2Init,
                                               theV2Init);
  }

  auto buildSeed = [&](const BlendFunc_ChamferRegime theConcreteRegime,
                       double&                       theE1Sign,
                       double&                       theChSign,
                       math_Vector&                  theX0,
                       gp_Vec&                       theNBevOut) -> bool {
    const gp_Vec  aMHat = aM / aNormM;
    const gp_Pnt& aPa   = (theRefFace == 1) ? aG1.P : aG2.P;
    const gp_Pnt& aPb   = (theRefFace == 1) ? aG2.P : aG1.P;
    const gp_Vec& aNa   = (theRefFace == 1) ? aG1.N : aG2.N;

    const gp_Vec aW(aS, aPa);
    const gp_Vec aDCh(aPa, aPb);
    const gp_Vec aE1Raw = aMHat.Crossed(aNa);
    theE1Sign           = (aW.Dot(aE1Raw) >= 0.0) ? 1.0 : -1.0;
    theChSign           = (aW.Crossed(aDCh).Dot(aMHat) >= 0.0) ? 1.0 : -1.0;

    if (theConcreteRegime == BlendFunc_ChamferRegime::Chord10x10)
    {
      gp_Pnt aC0;
      double aX7 = 0., aX8 = 0.;
      estimateCenterAndOffsets(aG1.P, aG1.N, aG2.P, aG2.N, aC0, aX7, aX8);
      theX0(1)  = aC0.X();
      theX0(2)  = aC0.Y();
      theX0(3)  = aC0.Z();
      theX0(4)  = theU1Init;
      theX0(5)  = theV1Init;
      theX0(6)  = theU2Init;
      theX0(7)  = theV2Init;
      theX0(8)  = aX7;
      theX0(9)  = aX8;
      theX0(10) = 0.0;
      return true;
    }

    // For SW Regimes (R1/R2), construct exact local tangent-wedge seed from spine normals!
    gp_Vec aN1S, aDN1S, aN2S, aDN2S;
    if (!BlendFunc_EvalSpineUnitNormal(theS1, aS, gp_Vec(0., 0., 0.), theU1Init, theV1Init, theNormSign1, false, aN1S, aDN1S)
        || !BlendFunc_EvalSpineUnitNormal(theS2, aS, gp_Vec(0., 0., 0.), theU2Init, theV2Init, theNormSign2, false, aN2S, aDN2S))
    {
      return false;
    }
    const BlendFunc_SwWedgeParams aWP =
      BlendFunc_ComputeSwWedgeParams(aN1S, aDN1S, aN2S, aDN2S, theRhoF, theAlphaRad, theRefFace);
    if (!aWP.IsValid)
    {
      return false;
    }
    theNBevOut = aWP.NBev;

    const double aCosPhi = std::cos(aWP.Phi);
    const double aSinPhi = std::sin(aWP.Phi);
    gp_Vec       aT1S, aT2S;
    aT1S.SetLinearForm(1.0 / aSinPhi, aN2S, aCosPhi / aSinPhi, aN1S);
    aT2S.SetLinearForm(1.0 / aSinPhi, aN1S, aCosPhi / aSinPhi, aN2S);

    const double aD    = std::abs(theRhoF);
    const double aDb   = aD * std::sin(theAlphaRad) / std::sin(aWP.Phi + theAlphaRad);
    const double aD1   = (theRefFace == 1) ? aD : aDb;
    const double aD2   = (theRefFace == 1) ? aDb : aD;
    const gp_Pnt aP1_0(aS.XYZ() + aD1 * aT1S.XYZ());
    const gp_Pnt aP2_0(aS.XYZ() + aD2 * aT2S.XYZ());
    const gp_Pnt aC0(aP1_0.XYZ() + aWP.R1 * aN1S.XYZ());

    double aU1_0 = theU1Init, aV1_0 = theV1Init, aU2_0 = theU2Init, aV2_0 = theV2Init;
    // Project tangent-wedge seed points onto actual surfaces (fast analytic or fallback to caller seed)
    if (theS1->GetType() == GeomAbs_Plane)
    {
      ElSLib::Parameters(theS1->Plane(), aP1_0, aU1_0, aV1_0);
    }
    else if (theS1->GetType() == GeomAbs_Cylinder)
    {
      ElSLib::Parameters(theS1->Cylinder(), aP1_0, aU1_0, aV1_0);
    }
    else if (theS1->GetType() == GeomAbs_Sphere)
    {
      ElSLib::Parameters(theS1->Sphere(), aP1_0, aU1_0, aV1_0);
    }
    else if (theS1->GetType() == GeomAbs_Cone)
    {
      ElSLib::Parameters(theS1->Cone(), aP1_0, aU1_0, aV1_0);
    }
    if (theS2->GetType() == GeomAbs_Plane)
    {
      ElSLib::Parameters(theS2->Plane(), aP2_0, aU2_0, aV2_0);
    }
    else if (theS2->GetType() == GeomAbs_Cylinder)
    {
      ElSLib::Parameters(theS2->Cylinder(), aP2_0, aU2_0, aV2_0);
    }
    else if (theS2->GetType() == GeomAbs_Sphere)
    {
      ElSLib::Parameters(theS2->Sphere(), aP2_0, aU2_0, aV2_0);
    }
    else if (theS2->GetType() == GeomAbs_Cone)
    {
      ElSLib::Parameters(theS2->Cone(), aP2_0, aU2_0, aV2_0);
    }

    theX0(1)  = aC0.X();
    theX0(2)  = aC0.Y();
    theX0(3)  = aC0.Z();
    theX0(4)  = aU1_0;
    theX0(5)  = aV1_0;
    theX0(6)  = aU2_0;
    theX0(7)  = aV2_0;
    theX0(8)  = aWP.R1;
    theX0(9)  = aWP.R2;
    theX0(10) = 0.0;
    return true;
  };

  auto runConcrete = [&](const BlendFunc_ChamferRegime theConcreteRegime) {
    double      aE1Sign = 1.0, aChSign = 1.0;
    math_Vector aX0(1, 10);
    gp_Vec      aNBev(0., 0., 0.);
    if (!buildSeed(theConcreteRegime, aE1Sign, aChSign, aX0, aNBev))
    {
      return aFail;
    }
    BlendFunc_RefEdgeAngChamfFunction aFunc(theS1,
                                            theS2,
                                            theSpine,
                                            theRhoF,
                                            theAlphaRad,
                                            theRefFace,
                                            theNormSign1,
                                            theNormSign2,
                                            aE1Sign,
                                            aChSign,
                                            occ::handle<Adaptor2d_Curve2d>(),
                                            theSpinePar,
                                            theConcreteRegime);
    BlendFunc_RefEdgeAngChamfResult   aRes = Solve(aFunc, aX0, theTol, theMaxIter);
    if (aRes.IsDone && theConcreteRegime == BlendFunc_ChamferRegime::SwRegime1Bevel)
    {
      if (!isRegime1NearRoot(theS1, aRes.U1, aRes.V1, theNormSign1, aRes.S, aNBev)
          || !isRegime1NearRoot(theS2, aRes.U2, aRes.V2, theNormSign2, aRes.S, aNBev))
      {
        aRes.IsDone = false;
      }
    }
    return aRes;
  };

  BlendFunc_RefEdgeAngChamfResult aRes = runConcrete(aTargetRegime);
  if (!aRes.IsDone && aAllowFallback && aTargetRegime == BlendFunc_ChamferRegime::SwRegime1Bevel)
  {
    aRes = runConcrete(BlendFunc_ChamferRegime::SwRegime2Offset);
  }
  return aRes;
}

//=================================================================================================

BlendFunc_RefEdgeAngChamfResult BlendFunc_RefEdgeAngChamfSolver::SolveEndArc(
  const occ::handle<Adaptor3d_Surface>& theS1,
  const occ::handle<Adaptor3d_Surface>& theS2,
  const occ::handle<Adaptor3d_Curve>&   theSpine,
  const occ::handle<Adaptor2d_Curve2d>& theTopEdge,
  const double                          theRhoF,
  const double                          theAlphaRad,
  const int                             theRefFace,
  const double                          theTInit,
  const double                          theU2Init,
  const double                          theV2Init,
  const double                          theSpineInit,
  const double                          theNormSign1,
  const double                          theNormSign2,
  const double                          theTol,
  const int                             theMaxIter,
  const BlendFunc_ChamferRegime         theRegime)
{
  BlendFunc_RefEdgeAngChamfResult aFail;
  if (theTopEdge.IsNull())
  {
    return aFail;
  }
  const gp_Pnt2d aP2d = theTopEdge->Value(theTInit);
  SurfDiffGeom   aG1, aG2;
  if (!evalSurface(theS1, aP2d.X(), aP2d.Y(), theNormSign1, false, aG1)
      || !evalSurface(theS2, theU2Init, theV2Init, theNormSign2, false, aG2))
  {
    return aFail;
  }

  const gp_Pnt aS     = theSpine->Value(theSpineInit);
  const gp_Vec aM     = aG1.N.Crossed(aG2.N);
  const double aNormM = aM.Magnitude();
  if (aNormM <= 1.e-15)
  {
    return aFail;
  }
  const gp_Vec  aMHat = aM / aNormM;
  const gp_Pnt& aPa   = (theRefFace == 1) ? aG1.P : aG2.P;
  const gp_Pnt& aPb   = (theRefFace == 1) ? aG2.P : aG1.P;
  const gp_Vec& aNa   = (theRefFace == 1) ? aG1.N : aG2.N;

  const gp_Vec aW(aS, aPa);
  const gp_Vec aDCh(aPa, aPb);
  const gp_Vec aE1Raw  = aMHat.Crossed(aNa);
  const double aE1Sign = (aW.Dot(aE1Raw) >= 0.0) ? 1.0 : -1.0;
  const double aChSign = (aW.Crossed(aDCh).Dot(aMHat) >= 0.0) ? 1.0 : -1.0;

  BlendFunc_ChamferRegime aTargetRegime  = theRegime;
  const bool              aAllowFallback = (theRegime == BlendFunc_ChamferRegime::SwAutoB1);
  if (aAllowFallback)
  {
    aTargetRegime = BlendFunc_SelectSwRegimeB1(theS1,
                                               theS2,
                                               theSpine,
                                               theSpineInit,
                                               theRhoF,
                                               theAlphaRad,
                                               theRefFace,
                                               theNormSign1,
                                               theNormSign2,
                                               aP2d.X(),
                                               aP2d.Y(),
                                               theU2Init,
                                               theV2Init);
  }

  gp_Pnt aC0;
  double aX7 = 0., aX8 = 0.;
  estimateCenterAndOffsets(aG1.P, aG1.N, aG2.P, aG2.N, aC0, aX7, aX8);

  math_Vector aX0(1, 10);
  aX0(1)  = aC0.X();
  aX0(2)  = aC0.Y();
  aX0(3)  = aC0.Z();
  aX0(4)  = theTInit;
  aX0(5)  = theU2Init;
  aX0(6)  = theV2Init;
  aX0(7)  = theSpineInit;
  aX0(8)  = aX7;
  aX0(9)  = aX8;
  aX0(10) = 0.0;

  auto runConcrete = [&](const BlendFunc_ChamferRegime theConcreteRegime) {
    BlendFunc_RefEdgeAngChamfFunction aFunc(theS1,
                                            theS2,
                                            theSpine,
                                            theRhoF,
                                            theAlphaRad,
                                            theRefFace,
                                            theNormSign1,
                                            theNormSign2,
                                            aE1Sign,
                                            aChSign,
                                            theTopEdge,
                                            theSpineInit,
                                            theConcreteRegime);
    return Solve(aFunc, aX0, theTol, theMaxIter);
  };

  BlendFunc_RefEdgeAngChamfResult aRes = runConcrete(aTargetRegime);
  if (!aRes.IsDone && aAllowFallback && aTargetRegime == BlendFunc_ChamferRegime::SwRegime1Bevel)
  {
    aRes = runConcrete(BlendFunc_ChamferRegime::SwRegime2Offset);
  }
  return aRes;
}
