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
#include <gp_Pnt.hxx>
#include <NCollection_Sequence.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>

//! Geometric classification of a boundary edge encountered in a fillet sweep band.
enum ChFi3d_CliffEdgeKind
{
  ChFi3d_EdgeSmooth = 0,  //!< G1 smooth edge between tangent faces.
  ChFi3d_EdgeCliff,       //!< Longitudinal/oblique convex cliff edge (support terminates).
  ChFi3d_EdgeStep,        //!< Transverse step edge nearly perpendicular to the spine.
  ChFi3d_EdgeNotch,       //!< Concave blocking wall edge (protrudes into fillet path).
  ChFi3d_EdgeBoundaryEnd  //!< Extremity boundary edge incident to spine start/end vertex.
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

//! Governing cliff-edge clamping plan for a spine edge.
struct ChFi3d_CliffPlan
{
  bool                                        IsActive         = false;
  bool                                        IsRadiusTooLarge = false;
  bool                                        IsClamped        = true;
  int                                         CliffSide        = 0; //!< 1 or 2 when active.
  double                                      GoverningDist    = 0.0;
  gp_Pnt                                      CliffRefPoint;
  TopoDS_Edge                                 GoverningEdge;
  TopoDS_Face                                 SupportFace;
  TopoDS_Face                                 OuterFace;
  ChFi3d_CliffSelectPolicy                    Policy = ChFi3d_CliffSelectMinDist;
  NCollection_Sequence<ChFi3d_CliffCandidate> Candidates;
};

#endif // _ChFi3d_CliffData_HeaderFile
