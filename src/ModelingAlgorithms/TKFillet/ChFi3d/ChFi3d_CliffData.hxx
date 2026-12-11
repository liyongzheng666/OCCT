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

//! One ordered edge segment in an outer-wire end-boundary chain (bottom -> top, increasing d).
struct ChFi3d_EndBoundarySeg
{
  TopoDS_Edge   Edge;
  TopoDS_Face   AdjFace;              //!< Adjacent end-wall face preserving original solid orientation.
  TopoDS_Vertex StartVtx;             //!< Lower-d vertex along walk from spine extremity.
  TopoDS_Vertex EndVtx;               //!< Higher-d vertex along walk.
  double        U0                 = 0.0; //!< Unclamped u of StartVtx (rel. to aPv).
  double        D0                 = 0.0; //!< Distance d of StartVtx from spine.
  double        U1                 = 0.0; //!< Unclamped u of EndVtx (rel. to aPv).
  double        D1                 = 0.0; //!< Distance d of EndVtx from spine.
  bool          IsLine             = false;
  bool          IsPlanarAdj        = false;
  bool          IsConvex           = true;
  bool          IsPerpToSupport    = true;  //!< |N_adj . N_sup| <= 1e-4 (no Y-draft skew).
  bool          IsCoplanarWithPrev = false;
  bool          SameFaceWithPrev   = false;
  bool          IsHorizontalStep   = false; //!< V2-3: spine-parallel ledge/shoulder segment (d = const, u = UWallStep).
  double        UWallStep          = 0.0;   //!< V2-3: constant cylinder angle u for IsHorizontalStep segment.
  double        SegUMin            = 0.0;   //!< V2-5: true sampled min u along curved/linear edge.
  double        SegUMax            = 0.0;   //!< V2-5: true sampled max u along curved/linear edge.
};

//! Ordered outer-wire end-boundary chain on CliffSide leaving VFirst (isFirst=true) or VLast (isFirst=false).
struct ChFi3d_EndBoundaryChain
{
  bool                                        IsValid         = false;
  bool                                        IsSlanted       = false; //!< Any active segment deviates from spine end u.
  bool                                        IsInwardTaper   = false; //!< UAtContact moves strictly inside (0, aSpineLen).
  bool                                        IsOutwardFlare  = false; //!< Any point or UAtContact extends outside [0, aSpineLen].
  bool                                        IsMonotoneU     = true;  //!< True if du never reverses sign across active segments.
  bool                                        IsCoplanarChain = true;  //!< True if all active AdjFaces share one geometric plane.
  bool                                        ReachesContact    = false; //!< True if chain reaches aDContact.
  bool                                        IsFullAtEnd       = false; //!< True when ReachesContact && !TopVtx.IsNull().
  bool                                        HasConcaveSeg     = false; //!< True if any active segment is concave (!IsConvex).
  bool                                        HasMixedConvexity = false; //!< True if active segments mix convex & concave.
  bool                                        HasCurvedSeg      = false; //!< V2-5: true if any active segment has !IsLine || !IsPlanarAdj.
  bool                                        FitsInWallBounds  = true;  //!< True if concave end-wall bounds contain full fillet end-cap.
  double                                      ReachDist       = 0.0;
  double                                      UAtContact      = 0.0;   //!< Unclamped u at ReachDist (rel. to aPv).
  double                                      UMin            = 0.0;
  double                                      UMax            = 0.0;
  double                                      OppUAtEnd       = 0.0;   //!< Opposite-face tangent rail u at end plane.
  int                                         ContactSegIdx   = 0;     //!< 1-based index of segment reaching/crossing ReachDist.
  TopoDS_Vertex                               TopVtx;                  //!< Existing vertex at (UAtContact, ReachDist), or null.
  NCollection_Sequence<ChFi3d_EndBoundarySeg> Segments;
};

//! Governing cliff-edge clamping & ov_notch trimming plan for a spine edge.
struct ChFi3d_CliffPlan
{
  bool                                         IsActive         = false;
  bool                                         IsRadiusTooLarge = false;
  bool                                         IsClamped        = true;
  bool                                         HasOverhang      = false;
  bool                                         HasSlantedEnd    = false; //!< Either end needs PerformCliffMultiFaceEndCorner.
  bool                                         HasEndTaper       = false; //!< CliffUFirst > tol or CliffULast < aSpineLen - tol.
  bool                                         HasEndFlare       = false; //!< CliffUFirst < -tol or CliffULast > aSpineLen + tol.
  bool                                         NeedsShallowWedge = false; //!< True when shallow concave end-wall routes to Tier 2 wedge fuse.
  int                                          CliffSide         = 0;     //!< 1 or 2 when active.
  double                                       GoverningDist     = 0.0;
  double                                       CliffUFirst       = 0.0;   //!< Unclamped start v of cliff rail (rel. to aFirstPar).
  double                                       CliffULast        = 0.0;   //!< Unclamped end v of cliff rail (rel. to aFirstPar).
  double                                       OppUFirst         = 0.0;   //!< Start v of opposite tangent rail (rel. to aFirstPar).
  double                                       OppULast          = 0.0;   //!< End v of opposite tangent rail (rel. to aFirstPar).
  gp_Pnt                                       CliffRefPoint;
  gp_Pnt                                       CylCenter;
  gp_Dir                                       CylAxis;
  gp_Pnt                                       CylP1;
  gp_Pnt                                       CylP2;
  double                                       CylRadius         = 0.0;
  double                                       SpineLen          = 0.0;
  gp_Pnt                                       SpinePStart;
  TopoDS_Edge                                  GoverningEdge;
  TopoDS_Face                                  SupportFace;
  TopoDS_Face                                  OppFace;
  TopoDS_Face                                  OuterFace;
  ChFi3d_CliffSelectPolicy                     Policy = ChFi3d_CliffSelectLengthAndDist;
  NCollection_Sequence<ChFi3d_CliffCandidate>  Candidates;
  NCollection_Sequence<ChFi3d_CliffSpan>       Spans;
  NCollection_Sequence<ChFi3d_RiserTransition> Risers;
  ChFi3d_EndBoundaryChain                      EndChainFirst;
  ChFi3d_EndBoundaryChain                      EndChainLast;
  bool                                         HasOppSideChainFirst = false; //!< V3-1: base side-wall chain extends upward at VFirst.
  bool                                         HasOppSideChainLast  = false; //!< V3-1: base side-wall chain extends upward at VLast.
  ChFi3d_EndBoundaryChain                      OppChainFirst;                //!< V3-1: clipped outer-wire chain on OppFace at VFirst.
  ChFi3d_EndBoundaryChain                      OppChainLast;                 //!< V3-1: clipped outer-wire chain on OppFace at VLast.
};

#endif // _ChFi3d_CliffData_HeaderFile
