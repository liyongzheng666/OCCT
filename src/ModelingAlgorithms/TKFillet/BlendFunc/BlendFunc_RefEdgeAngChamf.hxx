// Copyright (c) 2026 OPEN CASCADE SAS / Local Research Extension
//
// 10x10 Three-Layer Decoupled Reference-Edge Distance-Angle Chamfer Solver
// with SolidWorks 2026 / Parasolid Strict B1 Dual-Regime Parity Extension
//
// Strictly internal ABI-safe utility inside TKFillet/BlendFunc:
//   Layer 1 (f0..f6) -- 100% UNCHANGED across ALL regimes:
//     f0..f2: P1 + x7 * n1 = C  (normal offset footpoint on S1)
//     f3..f5: P2 + x8 * n2 = C  (normal offset footpoint on S2)
//     f6    : (S(s) - C) . (n1 x n2) = 0  (bi-normal coplanarity)
//
//   Layer 2 + Layer 3 (f7..f9) -- Swappable per regime:
//     1) Chord10x10 (original refEdgeAngChamfFcn / AltEndArc.cpp):
//          |Pa - S| = D, polar angle theta, dist(S, chord Pa-Pb) = D * sin(alpha).
//     2) SwRegime1Bevel (SolidWorks Analytic Plane/Cone Fast-Path, D <= D_crit):
//          f7 = (P1 - S) . n_bev(S) - D * sin(alpha) = 0
//          f8 = (P2 - S) . n_bev(S) - D * sin(alpha) = 0
//          f9 = theta = 0  (dummy row; linear in P1, P2)
//     3) SwRegime2Offset (SolidWorks / Parasolid Universal Offset-Surface Engine):
//          f7 = x7 - r1*(phi(S)) = 0,  r_a* = -D * cot(phi + alpha)  [signed; <0 when phi+alpha < 90 deg!]
//          f8 = x8 - r2*(phi(S)) = 0,  r_b* =  D * cos(alpha) / sin(phi + alpha)
//          f9 = theta = 0  (pure linear identity in x7, x8, theta)
//     4) SwAutoB1 (Strict SolidWorks 2026 / Parasolid B1 Dispatcher):
//          - Analytic Plane (4001) / Cone (4003) capable pairs AND D <= D_crit -> SwRegime1Bevel
//          - General BSURF (4006) pairs (e.g. Cone+AxialPlane, 3D ellipse, freeform) OR D > D_crit -> SwRegime2Offset

#ifndef _BlendFunc_RefEdgeAngChamf_HeaderFile
#define _BlendFunc_RefEdgeAngChamf_HeaderFile

#include <Adaptor2d_Curve2d.hxx>
#include <Adaptor3d_Curve.hxx>
#include <Adaptor3d_Surface.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>
#include <math_FunctionSetWithDerivatives.hxx>
#include <math_Matrix.hxx>
#include <math_Vector.hxx>

//! Runtime mode selector for Distance-Angle chamfer semantics.
//! Controlled via environment variable OCCT_CHAMFER_ANGLE_MODE:
//!   "sw" / "swparity" / "parasolid" / "3" (default) : Strict SolidWorks 2026 B1 dual-regime parity
//!   "10x10" / "chord" / "2"                         : Original 10x10 chord-angle method
//!   "spine" / "1"                                   : Spine-tangent method (|Pa-S|=D, angle to t_spine)
//!   "original" / "endpoint" / "0"                   : Legacy OCCT endpoint-tangent method
//! Backward-compatible fallback via OCCT_CHAMFER_SPINE_TANGENT ("0" -> Original, "1" -> SpineTangent).
enum class BlendFunc_ChamferAngleMode
{
  Original     = 0,
  SpineTangent = 1,
  Chord10x10   = 2,
  SwParity     = 3
};

//! Solver regime inside the 10x10 (L1 untouched, L2+L3 swapped) chamfer architecture.
enum class BlendFunc_ChamferRegime
{
  Chord10x10      = 0, //!< Original 10x10 L2+L3 (end-arc chord length D + chord angle alpha)
  SwRegime1Bevel  = 1, //!< Virtual tangent-wedge bevel plane: (Pi - S).n_bev(S) = D*sin(alpha)
  SwRegime2Offset = 2, //!< Parasolid universal signed offset-surface: x_a = r_a*(phi), x_b = r_b*(phi)
  SwAutoB1        = 3  //!< Automatic SolidWorks 2026 B1 dispatch (R1 on analytic fast-path <= D_crit, else R2)
};

//! Local tangent-wedge parameters at spine point S(s), together with exact analytical s-derivatives
//! (for AltEndArc / BlendFunc_ChAsymInv / Section tangents).
struct BlendFunc_SwWedgeParams
{
  bool   IsValid  = false;
  double Phi      = 0.; //!< Interior solid dihedral angle phi(s) in (0, pi)
  double DPhiDs   = 0.; //!< d(phi)/ds
  double R1       = 0.; //!< Signed offset distance on S1 (inward normal direction)
  double DR1Ds    = 0.; //!< d(R1)/ds
  double R2       = 0.; //!< Signed offset distance on S2 (inward normal direction)
  double DR2Ds    = 0.; //!< d(R2)/ds
  gp_Vec NBev;          //!< Unit normal of virtual tangent-wedge bevel plane (pointing into solid)
  gp_Vec DNBevDs;       //!< d(NBev)/ds
};

//! Returns the active Distance-Angle chamfer mode from environment configuration.
Standard_EXPORT BlendFunc_ChamferAngleMode BlendFunc_GetChamferAngleMode();

//! Decodes OCCT's standard Choix (1..8) into raw-surface-to-wedge-inward normal signs (s1, s2).
//! Matches BlendFunc_ConstRad::Set / ChFi3d::ConcaveSide:
//!   1,2 -> (+1,+1);  3,4 -> (-1,+1);  5,6 -> (-1,-1);  7,8 -> (+1,-1).
Standard_EXPORT void BlendFunc_GetInwardSignsFromChoix(const int theChoix,
                                                       double&   theNormSign1,
                                                       double&   theNormSign2);

//! Evaluates unit inward normal n(S) (and optionally dn/ds along spine tangent dS/ds via
//! 1st fundamental form pull-back + Weingarten map) on surface theSurf at spine point thePtSpine.
Standard_EXPORT bool BlendFunc_EvalSpineUnitNormal(const occ::handle<Adaptor3d_Surface>& theSurf,
                                                   const gp_Pnt&                         thePtSpine,
                                                   const gp_Vec&                         theDSpine,
                                                   const double                          theUSeed,
                                                   const double                          theVSeed,
                                                   const double                          theNormSign,
                                                   const bool                            theNeedDeriv,
                                                   gp_Vec&                               theUnitNormal,
                                                   gp_Vec&                               theDUnitNormalDs);

//! Computes exact closed-form SolidWorks / Parasolid wedge parameters (r1*, r2*, n_bev)
//! and their s-derivatives from inward unit normals n1(S), n2(S) at spine point S.
Standard_EXPORT BlendFunc_SwWedgeParams BlendFunc_ComputeSwWedgeParams(const gp_Vec& theN1,
                                                                       const gp_Vec& theDN1Ds,
                                                                       const gp_Vec& theN2,
                                                                       const gp_Vec& theDN2Ds,
                                                                       const double  theDist,
                                                                       const double  theAlphaRad,
                                                                       const int     theRefFace = 1);

//! Strict SolidWorks 2026 / Parasolid B1 regime dispatcher:
//!   1) Checks whether (S1, S2, Spine) can form a single analytic Plane (4001) or Cone (4003) chamfer:
//!      - Parallel-ruling extrusions along a Line spine (Plane/Cylinder parallel to spine)
//!      - Coaxial surfaces of revolution along a Circle spine (Plane perp axis, Cyl/Cone/Sphere/Torus coaxial)
//!      If NOT (e.g. Cone+AxialPlane BSURF, 3D ellipse, freeform), ALWAYS returns SwRegime2Offset.
//!   2) On analytic fast-path pairs, checks concave normal-curvature tangency limit:
//!      D <= R_eff * tan(alpha / 2) on RefFace (and d_b <= R_eff_b * tan(beta / 2) on opposite face).
//!      Returns SwRegime1Bevel if strictly within limit, else SwRegime2Offset.
Standard_EXPORT BlendFunc_ChamferRegime BlendFunc_SelectSwRegimeB1(
  const occ::handle<Adaptor3d_Surface>& theS1,
  const occ::handle<Adaptor3d_Surface>& theS2,
  const occ::handle<Adaptor3d_Curve>&   theSpine,
  const double                          theSpinePar,
  const double                          theDist,
  const double                          theAlphaRad,
  const int                             theRefFace,
  const double                          theNormSign1,
  const double                          theNormSign2,
  const double                          theU1Seed = 0.0,
  const double                          theV1Seed = 0.0,
  const double                          theU2Seed = 0.0,
  const double                          theV2Seed = 0.0);

//! Result structure returned by BlendFunc_RefEdgeAngChamfSolver.
struct BlendFunc_RefEdgeAngChamfResult
{
  bool                    IsDone       = false;
  int                     Iterations   = 0;
  double                  ResidualNorm = RealLast();
  BlendFunc_ChamferRegime UsedRegime   = BlendFunc_ChamferRegime::Chord10x10;

  gp_Pnt C;          //!< Variable-radius sphere center (offset-surface intersection)
  gp_Pnt P1;         //!< Footpoint on surface S1
  gp_Pnt P2;         //!< Footpoint on surface S2
  gp_Pnt S;          //!< Spine point
  double U1    = 0.; //!< Surface S1 U parameter
  double V1    = 0.; //!< Surface S1 V parameter
  double U2    = 0.; //!< Surface S2 U parameter
  double V2    = 0.; //!< Surface S2 V parameter
  double T     = 0.; //!< Boundary edge curve parameter t (EndArc mode)
  double SPar  = 0.; //!< Spine curve parameter s
  double X7    = 0.; //!< Signed normal offset on S1: C = P1 + X7 * n1
  double X8    = 0.; //!< Signed normal offset on S2: C = P2 + X8 * n2
  double Theta = 0.; //!< End-arc polar angle in bi-normal plane [rad] (0 in SW R1/R2)
};

//! 10x10 nonlinear residual + exact analytical Jacobian (math_FunctionSetWithDerivatives).
//!
//! Two operating modes:
//!   - EndArc mode (theTopEdge != null):
//!       X(1..10) = [Cx, Cy, Cz, t, u2, v2, s, x7, x8, theta]
//!       where (u1(t), v1(t)) = theTopEdge->Value(t) lies on S1 (exact AltEndArc.cpp unknowns).
//!   - Sweep mode (theTopEdge == null, fixed spine parameter s = theFixedSpinePar):
//!       X(1..10) = [Cx, Cy, Cz, u1, v1, u2, v2, x7, x8, theta].
class BlendFunc_RefEdgeAngChamfFunction : public math_FunctionSetWithDerivatives
{
public:
  Standard_EXPORT BlendFunc_RefEdgeAngChamfFunction(
    const occ::handle<Adaptor3d_Surface>& theS1,
    const occ::handle<Adaptor3d_Surface>& theS2,
    const occ::handle<Adaptor3d_Curve>&   theSpine,
    const double                          theRhoF,
    const double                          theAlphaRad,
    const int                             theRefFace       = 1,
    const double                          theNormSign1     = 1.0,
    const double                          theNormSign2     = 1.0,
    const double                          theE1Sign        = 1.0,
    const double                          theChordSign     = 1.0,
    const occ::handle<Adaptor2d_Curve2d>& theTopEdge       = occ::handle<Adaptor2d_Curve2d>(),
    const double                          theFixedSpinePar = 0.0,
    const BlendFunc_ChamferRegime         theRegime        = BlendFunc_ChamferRegime::Chord10x10);

  Standard_EXPORT int NbVariables() const override;
  Standard_EXPORT int NbEquations() const override;

  Standard_EXPORT bool Value(const math_Vector& theX, math_Vector& theF) override;
  Standard_EXPORT bool Derivatives(const math_Vector& theX, math_Matrix& theD) override;
  Standard_EXPORT bool Values(const math_Vector& theX, math_Vector& theF, math_Matrix& theD) override;

  //! Unpacks a 10D solution vector into geometric diagnostics.
  Standard_EXPORT void UnpackResult(const math_Vector&               theX,
                                    BlendFunc_RefEdgeAngChamfResult& theRes) const;

  //! Returns the concrete active regime (never SwAutoB1 inside an instantiated function).
  BlendFunc_ChamferRegime Regime() const { return myRegime; }

private:
  bool evaluate(const math_Vector& theX,
                math_Vector*       theF,
                math_Matrix*       theD) const;

  occ::handle<Adaptor3d_Surface> myS1;
  occ::handle<Adaptor3d_Surface> myS2;
  occ::handle<Adaptor3d_Curve>   mySpine;
  occ::handle<Adaptor2d_Curve2d> myTopEdge;
  double                         myRhoF;
  double                         myAlpha;
  int                            myRefFace;
  double                         myNormSign1;
  double                         myNormSign2;
  double                         myE1Sign;
  double                         myChordSign;
  double                         myFixedSpinePar;
  BlendFunc_ChamferRegime        myRegime;
};

//! High-level damped Newton-Raphson driver for the 10x10 chamfer system.
class BlendFunc_RefEdgeAngChamfSolver
{
public:
  //! Solves the 10x10 system starting from initial guess theX0 (length 10, indices 1..10).
  //! Uses math_Gauss with math_SVD fallback and backtracking line search.
  Standard_EXPORT static BlendFunc_RefEdgeAngChamfResult Solve(
    BlendFunc_RefEdgeAngChamfFunction& theFunc,
    const math_Vector&                 theX0,
    const double                       theTol     = 1.e-11,
    const int                          theMaxIter = 30);

  //! Convenience wrapper for interior cross-section sweep at fixed spine parameter theSpinePar.
  //! Supports Chord10x10, SwRegime1Bevel, SwRegime2Offset, and SwAutoB1 (strict SW 2026 B1).
  Standard_EXPORT static BlendFunc_RefEdgeAngChamfResult SolveSweep(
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
    const double                          theNormSign1 = 1.0,
    const double                          theNormSign2 = 1.0,
    const double                          theTol       = 1.e-11,
    const int                             theMaxIter   = 30,
    const BlendFunc_ChamferRegime         theRegime    = BlendFunc_ChamferRegime::Chord10x10);

  //! Convenience wrapper for EndArc mode (AltEndArc.cpp) where P1 slides on theTopEdge(t)
  //! and spine parameter s is solved simultaneously.
  Standard_EXPORT static BlendFunc_RefEdgeAngChamfResult SolveEndArc(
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
    const double                          theNormSign1 = 1.0,
    const double                          theNormSign2 = 1.0,
    const double                          theTol       = 1.e-11,
    const int                             theMaxIter   = 30,
    const BlendFunc_ChamferRegime         theRegime    = BlendFunc_ChamferRegime::Chord10x10);
};

#endif // _BlendFunc_RefEdgeAngChamf_HeaderFile
