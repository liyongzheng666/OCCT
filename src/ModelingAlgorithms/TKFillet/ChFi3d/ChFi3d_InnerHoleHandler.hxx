// Copyright (c) 2026 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in
// distribution for complete text of the license and disclaimer of any warranty.

#ifndef _ChFi3d_InnerHoleHandler_HeaderFile
#define _ChFi3d_InnerHoleHandler_HeaderFile

#include <Standard.hxx>

class ChFi3d_Builder;

//! Parasolid-style local feature-preservation handler for arbitrary inner cavities
//! (holes, slots, stepped counterbores, drafted pockets, freeform/curved-bottom
//! cavities) AND raised protruding bosses located on planar support faces of
//! concave fillets (both cliff-edge overflow and standard fillets).
//!
//! Workflow:
//! 1) Detect convex (cavity) and concave (protrusion) inner wires intruding into
//!    the fillet footprint.
//! 2) Locally remove their feature faces via BOPAlgo_RemoveFeatures.
//! 3) Extract exact original protrusion / cavity solids via set-theoretic CUT.
//! 4) Run the native ChFi3d_FilBuilder on the clean defeatured solid.
//! 5) Re-attach kept protrusions via BOPAlgo_BOP(BOPAlgo_FUSE) and re-cut
//!    collision-free extended cavity tools via BOPAlgo_BOP(BOPAlgo_CUT)
//!    according to KeepFeatures semantics (matching SolidWorks 2026).
//! 6) Compose a full BRepTools_History chain so downstream topological naming
//!    (Generated / Modified / IsDeleted) remains intact.
class ChFi3d_InnerHoleHandler
{
public:
  //! Attempts to handle the fillet computation when one or more concave planar
  //! support faces contain intruding inner holes/slots.
  //! Returns true if this handler took ownership of the computation (either
  //! succeeding with a valid result or cleanly refusing with ChFiDS_RadiusTooLarge).
  //! Returns false if no intruding convex inner holes were detected, letting
  //! ChFi3d_Builder::Compute() proceed along its normal fast path.
  Standard_EXPORT static bool TryComputeWithInnerHoles(ChFi3d_Builder& theBuilder);

  //! Tier 2 handler for V2-1 shallow protruding concave slanted end-walls whose
  //! cliff-edge fillet cylinder exits the front of the wing onto the base floor.
  //! Returns true if this handler took ownership (succeeded or cleanly refused).
  Standard_EXPORT static bool TryComputeShallowConcaveCliff(ChFi3d_Builder& theBuilder);
};

#endif // _ChFi3d_InnerHoleHandler_HeaderFile
