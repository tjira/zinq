/// Declares the isosurface extraction from volumetric fields.
#pragma once

#include "viewer_cube.hpp"
#include "viewer_mesh.hpp"

/// Extracts positive and negative smooth-shaded isosurface meshes from a volumetric cube field.
void buildIsosurfaceMeshes(const CubeData& cube, int field_idx, float isovalue, Mesh& out_pos, Mesh& out_neg);
