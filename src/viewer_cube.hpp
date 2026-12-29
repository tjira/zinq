/// Declares volumetric orbital and density fields read from Gaussian cube files.
#pragma once

#include "viewer_math.hpp"
#include "viewer_trajectory.hpp"

#include <optional>
#include <string>
#include <vector>

/// Returns the 1-based highest occupied orbital of an aufbau filling, counting spin orbitals for generalized (GHF) references.
inline int homoOrbital(int nel, bool generalized) {
    return nel <= 0 ? 0 : (generalized ? nel : (nel + 1) / 2);
}

/// Stores the useful amplitude interval and automatic contour level for a sampled cube field.
struct CubeIsovalueRange {
    float minimum = 0.0f;

    float lower = 0.0f;
    float upper = 0.0f;

    float automatic = 0.0f;
};

/// Stores a single named 3D volumetric scalar field evaluated on the parent cube grid.
struct CubeField {
    std::string label; std::vector<float> values; bool electron_density = false; int mo_index = -1;

    std::optional<CubeIsovalueRange> isovalue_range;

    /// Estimates and caches contour levels from the integrated orbital probability or electron density on the grid.
    const CubeIsovalueRange& getIsovalueRange();
};

/// Stores parsed Gaussian cube nuclear coordinates, voxel grid geometry, and volumetric orbital or density fields.
struct CubeData {
    Geometry geometry;

    int nx = 0;
    int ny = 0;
    int nz = 0;

    int total_electrons = 0;

    vec3 origin = vec3(0.0f);
    vec3 step_x = vec3(0.0f);
    vec3 step_y = vec3(0.0f);
    vec3 step_z = vec3(0.0f);

    std::vector<CubeField> fields;

    /// Parses a single- or multi-MO Gaussian cube file from disk, converting Bohr coordinates to Angstroms.
    static CubeData load(const std::string& filepath);

    /// Checks whether the cube grid or volumetric field list is uninitialized.
    bool empty() const { return nx < 2 || ny < 2 || nz < 2 || fields.empty(); }

    /// Samples a volumetric field value at integer grid indices clamped to grid bounds.
    float at(int field_idx, int ix, int iy, int iz) const;

    /// Computes the world-space Cartesian position in Angstroms for integer voxel grid indices.
    vec3 gridPos(int ix, int iy, int iz) const;

    /// Returns the 0-based field index matching a 1-based MO identifier, or -1 if absent.
    int findFieldByMo(int mo_idx) const;
};
