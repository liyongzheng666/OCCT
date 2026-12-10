// Copyright (c) 2026 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#ifndef _ChFi3d_OverflowMode_HeaderFile
#define _ChFi3d_OverflowMode_HeaderFile

//! Defines how a fillet behaves when the rolling ball exceeds the boundary
//! of one of its support faces.
enum ChFi3d_OverflowMode
{
  ChFi3d_OverflowNone = 0,     //!< Default OCCT behavior (no cliff-edge clamping).
  ChFi3d_OverflowCliff,        //!< Automatically detect candidate cliff edges and clamp to governing edge.
  ChFi3d_OverflowCliffExplicit //!< Clamp only to user-specified explicit cliff edges.
};

//! Defines how ChFi3d_CliffEdgeFinder chooses the governing cliff edge when
//! multiple candidate edges compete inside the fillet sweep band.
enum ChFi3d_CliffSelectPolicy
{
  ChFi3d_CliffSelectMinDist = 0,   //!< Closest cliff edge (min DistMin) - zero overhang.
  ChFi3d_CliffSelectMaxLength,     //!< Longest in-band cliff edge (tie-break: min DistMin).
  ChFi3d_CliffSelectLengthAndDist, //!< Multi-factor (L, d) retained fillet footprint area L * min(d, d_free) (larger d tie-break).
  ChFi3d_CliffSelectKeepSurface,   //!< Always keep unclamped free rolling ball d_free and trim overhanging walls via ov_notch (aligned with SW KeepSurface).
  ChFi3d_CliffSelectMidpoint       //!< Spine-midpoint seeding with LengthAndDist fallback on step boundaries (default, aligned with SW 2026).
};

#endif // _ChFi3d_OverflowMode_HeaderFile
