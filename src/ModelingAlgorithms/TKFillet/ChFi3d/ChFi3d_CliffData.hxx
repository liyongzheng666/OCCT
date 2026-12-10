// Copyright (c) 2026 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in
// distribution for complete text of the license and disclaimer of any warranty.

#ifndef _ChFi3d_CliffData_HeaderFile
#define _ChFi3d_CliffData_HeaderFile

#include <ChFi3d_OverflowMode.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <NCollection_Sequence.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Vertex.hxx>

//! Geometric classification of a boundary edge encountered in a fillet sweep band.
enum ChFi3d_CliffEdgeKind
{
  ChFi3d_EdgeSmooth = 0,  //!< G1 smooth edge between tangent faces.
  ChFi3d_EdgeCliff,       //!< Longitudinal/oblique convex cliff edge (support terminates).
  ChFi3d_EdgeStep,        //!< Transverse step edge nearly perpendicular to the spine.
  ChFi3d_EdgeNotch,       //!< Concave blocking wall edge (protrudes into fillet path).
  ChFi3d_EdgeBoundaryEnd  //!< Extremity boundary edge incident to spine start/end vertex.
};

//! Classification of a longitudinal span along the spine relative to d_contact.
enum ChFi3d_CliffSpanKind
{
  ChFi3d_SpanFloorInterior = 0, //!< Wider than d_contact: fillet cuts interior of support face.
  ChFi3d_SpanCliffExact,        //!< Matches d_contact: fillet terminates directly along cliff edge.
  ChFi3d_SpanNotchOverhang      //!< Narrower than d_contact: fillet trimmed by upward-extended wall face.
};

//! Candidate boundary edge discovered by ChFi3d_CliffEdgeFinder.
struct ChFi3d_CliffCandidate
{
  TopoDS_Edge          Edge;
  int                  SupportSide = 0; //!< 1 for S1, 2 for S2.
  TopoDS_Face          SupportFace;
  TopoDS_Face          OuterFace;
  double               UFirst     = 0.0; //!< Start projection parameter along spine edge (clamped).
  double               ULast      = 0.0; //!< End projection parameter along spine edge (clamped).
  double               RawUFirst  = 0.0; //!< Unclamped start projection parameter along spine edge.
  double               RawULast   = 0.0; //!< Unclamped end projection parameter along spine edge.
  double               DistMin    = 0.0; //!< Minimum distance along support face from spine.
  double               DistMax    = 0.0; //!< Maximum distance along support face from spine.
  ChFi3d_CliffEdgeKind Kind       = ChFi3d_EdgeCliff;
  bool                 IsExplicit = false;
};

//! One ordered longitudinal span along the spine [V0, V1] (relative to FirstParameter).
struct ChFi3d_CliffSpan
{
  ChFi3d_CliffSpanKind Kind       = ChFi3d_SpanFloorInterior;
  double               V0         = 0.0;
  double               V1         = 0.0;
  double               LocalDist  = 0.0;
  double               UWall      = 0.0; //!< Cylinder u parameter (aUCliffBase or u_wall in (0, aAng)).
  gp_Pnt               WallLineOrigin;   //!< 3D point on cylinder at (UWall, v = 0).
  TopoDS_Edge          WallEdge;
  TopoDS_Face          WallFace;

  // Runtime handoff populated by PerformOverhangEndCorner when span touches spine extremity.
  bool   EndHandledByCorner = false;
  double EndVParam          = 0.0;
  int    EndDSPointIdx      = 0;
};

//! Transverse step-riser transition between Spans(SpanIdxLeft) and Spans(SpanIdxRight).
struct ChFi3d_RiserTransition
{
  bool          IsActive     = false;
  int           SpanIdxLeft  = 0;
  int           SpanIdxRight = 0;
  double        VStep        = 0.0;
  TopoDS_Edge   StepEdge;
  TopoDS_Face   RiserFace;
  TopoDS_Vertex CornerVtxLeft;
  TopoDS_Vertex CornerVtxRight;
};

//! Governing cliff-edge clamping & ov_notch trimming plan for a spine edge.
struct ChFi3d_CliffPlan
{
  bool                                         IsActive         = false;
  bool                                         IsRadiusTooLarge = false;
  bool                                         IsClamped        = true;
  bool                                         HasOverhang      = false;
  int                                          CliffSide        = 0; //!< 1 or 2 when active.
  double                                       GoverningDist    = 0.0;
  gp_Pnt                                       CliffRefPoint;
  TopoDS_Edge                                  GoverningEdge;
  TopoDS_Face                                  SupportFace;
  TopoDS_Face                                  OuterFace;
  ChFi3d_CliffSelectPolicy                     Policy = ChFi3d_CliffSelectLengthAndDist;
  NCollection_Sequence<ChFi3d_CliffCandidate>  Candidates;
  NCollection_Sequence<ChFi3d_CliffSpan>       Spans;
  NCollection_Sequence<ChFi3d_RiserTransition> Risers;
};

#endif // _ChFi3d_CliffData_HeaderFile
