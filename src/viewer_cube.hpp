#pragma once

#include "viewer_math.hpp"
#include "viewer_trajectory.hpp"

#include <string>
#include <vector>

/// Stores minimum and maximum scalar bounds over a coarse 8x8x8 voxel macrocell for fast isosurface culling.
struct MacroCell {
    float min_val = 0.0f; float max_val = 0.0f;
};

/// Stores a single named 3D volumetric scalar field evaluated on the parent cube grid.
struct CubeField {
    std::string label; std::vector<float> values;

    mutable std::vector<MacroCell> blocks;

    mutable int block_nx = 0;
    mutable int block_ny = 0;
    mutable int block_nz = 0;
};

/// Stores parsed Gaussian cube nuclear coordinates, voxel grid geometry, and volumetric orbital or density fields.
struct CubeData {
    std::vector<Geometry::Atom> atoms;

    int nx = 0;
    int ny = 0;
    int nz = 0;

    vec3 origin = vec3(0.0f);
    vec3 step_x = vec3(0.0f);
    vec3 step_y = vec3(0.0f);
    vec3 step_z = vec3(0.0f);

    std::vector<CubeField> fields;

    /// Parses a single- or multi-MO Gaussian cube file from disk, converting Bohr coordinates to Angstroms.
    static CubeData Load(const std::string& filepath);

    /// Checks whether the cube grid or volumetric field list is uninitialized.
    bool empty() const { return nx < 2 || ny < 2 || nz < 2 || fields.empty(); }

    /// Translates the cube grid origin and nuclear coordinates by a spatial offset in Angstroms.
    void moveBy(const vec3& offset);

    /// Constructs a molecular geometry instance from the nuclear coordinates stored in the cube file.
    Geometry toGeometry() const;

    /// Samples a volumetric field value at integer grid indices clamped to grid bounds.
    float at(int field_idx, int ix, int iy, int iz) const;

    /// Computes the world-space Cartesian position in Angstroms for integer voxel grid indices.
    vec3 gridPos(int ix, int iy, int iz) const;
};
