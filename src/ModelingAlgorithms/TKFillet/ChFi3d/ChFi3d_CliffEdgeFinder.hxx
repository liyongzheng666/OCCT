// Copyright (c) 2026 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in
// distribution for complete text of the license and disclaimer of any warranty.

#ifndef _ChFi3d_CliffEdgeFinder_HeaderFile
#define _ChFi3d_CliffEdgeFinder_HeaderFile

#include <BRepAdaptor_Surface.hxx>
#include <ChFi3d_CliffData.hxx>
#include <ChFi3d_OverflowMode.hxx>
#include <ChFiDS_Map.hxx>
#include <ChFiDS_Spine.hxx>
#include <Standard.hxx>
#include <TopAbs_Orientation.hxx>

//! Scans support faces of a fillet spine to identify candidate cliff edges,
//! selects a governing edge under a configurable policy, and decomposes the
//! spine into ordered spans and transverse riser transitions for ov_notch trimming.
class ChFi3d_CliffEdgeFinder
{
public:
  //! Scans both support faces of spine edge <theIEdge> and populates <thePlan.Candidates>.
  Standard_EXPORT static bool FindCandidates(const occ::handle<ChFiDS_Spine>&        theSpine,
                                             const int                               theIEdge,
                                             const occ::handle<BRepAdaptor_Surface>& theHS1,
                                             const occ::handle<BRepAdaptor_Surface>& theHS2,
                                             const TopAbs_Orientation                theOr1,
                                             const TopAbs_Orientation                theOr2,
                                             const double                            theRadius,
                                             const ChFi3d_OverflowMode               theMode,
                                             const ChFiDS_Map&                       theEFMap,
                                             const double                            theTol3d,
                                             ChFi3d_CliffPlan&                       thePlan);

  //! Runs FindCandidates, selects the governing edge under <thePolicy>, verifies
  //! opposite-face bounds, and builds ordered Spans and Risers for ov_notch trimming.
  Standard_EXPORT static bool BuildPlan(
    const occ::handle<ChFiDS_Spine>&        theSpine,
    const int                               theIEdge,
    const occ::handle<BRepAdaptor_Surface>& theHS1,
    const occ::handle<BRepAdaptor_Surface>& theHS2,
    const TopAbs_Orientation                theOr1,
    const TopAbs_Orientation                theOr2,
    const double                            theRadius,
    const ChFi3d_OverflowMode               theMode,
    const ChFiDS_Map&                       theEFMap,
    const double                            theTol3d,
    ChFi3d_CliffPlan&                       thePlan,
    const ChFi3d_CliffSelectPolicy          thePolicy = ChFi3d_CliffSelectLengthAndDist);
};

#endif // _ChFi3d_CliffEdgeFinder_HeaderFile
