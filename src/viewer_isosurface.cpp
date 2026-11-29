#include "viewer_isosurface.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

static constexpr int kMacroBlock = 8;

static constexpr unsigned int kInvalidIdx = std::numeric_limits<unsigned int>::max();

/// Stores reciprocal lattice vectors and handedness mapping grid index derivatives to Cartesian gradients.
struct ReciprocalBasis {
    vec3 bx = vec3(0.0f);
    vec3 by = vec3(0.0f);
    vec3 bz = vec3(0.0f);

    bool left_handed = false;

    /// Constructs reciprocal basis vectors from the cube voxel step vectors.
    static ReciprocalBasis FromCube(const CubeData& cube) {
        vec3 cyz = cross(cube.step_y, cube.step_z);
        vec3 czx = cross(cube.step_z, cube.step_x);
        vec3 cxy = cross(cube.step_x, cube.step_y);

        float det = dot(cube.step_x, cyz);

        if (std::abs(det) <= 1e-12f) return {};

        float inv = 1.0f / det;

        return { cyz * inv, czx * inv, cxy * inv, det < 0.0f };
    }
};

/// Caches lazily evaluated unnormalized negative gradients across the active pair of YZ voxel slices.
struct SliceGradCache {
    int nx = 0, ny = 0, nz = 0;

    std::vector<vec3> curr, next;

    std::vector<uint8_t> valid_curr, valid_next;

    /// Allocates two-slice gradient buffers matching the cube grid cross-section.
    SliceGradCache(int nx_in, int ny_in, int nz_in) : nx(nx_in), ny(ny_in), nz(nz_in) {
        size_t nplane = static_cast<size_t>(ny) * static_cast<size_t>(nz);

        curr.resize(nplane); next.resize(nplane);

        valid_curr.assign(nplane, 0); valid_next.assign(nplane, 0);
    }

    /// Returns the cached raw Cartesian gradient at corner (ix + dx, iy, iz), computing it on demand.
    vec3 get(const float* vals, const ReciprocalBasis& rec, int ix, int iy, int iz, int dx) {
        size_t pidx = static_cast<size_t>(iy) * static_cast<size_t>(nz) + static_cast<size_t>(iz);

        auto& gvec = (dx == 0) ? curr[pidx]       :       next[pidx];
        auto& flag = (dx == 0) ? valid_curr[pidx] : valid_next[pidx];

        if (flag) return gvec;

        int cx = ix + dx;

        int x0 = std::max(0, cx - 1), x1 = std::min(nx - 1, cx + 1);
        int y0 = std::max(0, iy - 1), y1 = std::min(ny - 1, iy + 1);
        int z0 = std::max(0, iz - 1), z1 = std::min(nz - 1, iz + 1);

        size_t sy = static_cast<size_t>(nz), sx = static_cast<size_t>(ny) * sy;

        size_t base_x = static_cast<size_t>(cx) * sx;
        size_t base_y = static_cast<size_t>(iy) * sy;

        size_t base_z = static_cast<size_t>(iz);

        size_t bx0 = static_cast<size_t>(x0) * sx + base_y + base_z;
        size_t bx1 = static_cast<size_t>(x1) * sx + base_y + base_z;
        size_t by0 = base_x + static_cast<size_t>(y0) * sy + base_z;
        size_t by1 = base_x + static_cast<size_t>(y1) * sy + base_z;

        float df_dx = (vals[bx1] - vals[bx0]) / static_cast<float>(x1 - x0);
        float df_dy = (vals[by1] - vals[by0]) / static_cast<float>(y1 - y0);

        float df_dz = (vals[base_x + base_y + z1] - vals[base_x + base_y + z0]) / static_cast<float>(z1 - z0);

        gvec = -(rec.bx * df_dx + rec.by * df_dy + rec.bz * df_dz);

        flag = 1;

        return gvec;
    }

    /// Advances the two-slice gradient cache by one X plane, resetting stale validity flags if used.
    void advance(bool touched) {
        std::swap(curr, next); std::swap(valid_curr, valid_next);

        if (touched) std::fill(valid_next.begin(), valid_next.end(), 0);
    }
};

/// Accumulates indexed smooth-shaded triangle mesh geometry and deduplicates shared cube-edge vertices.
struct LobeBuilder {
    int ny = 0, nz = 0;

    std::vector<Vertex>       vertices;
    std::vector<unsigned int>  indices;

    std::vector<unsigned int> x_edges, y_curr, y_next, z_curr, z_next;

    /// Initializes two-slice edge index caches for a YZ cross-section of size ny * nz.
    LobeBuilder(int ny_in, int nz_in) : ny(ny_in), nz(nz_in) {
        size_t nplane = static_cast<size_t>(ny) * static_cast<size_t>(nz);

        x_edges.assign(nplane, kInvalidIdx);

        y_curr.assign(nplane, kInvalidIdx); y_next.assign(nplane, kInvalidIdx);
        z_curr.assign(nplane, kInvalidIdx); z_next.assign(nplane, kInvalidIdx);
    }

    /// Returns the edge cache slot pointer corresponding to cube edge id at cell (ix, iy, iz).
    unsigned int* edgeSlot(int edge_id, int iy, int iz) {
        size_t nzs = static_cast<size_t>(nz);

        size_t i00 = static_cast<size_t>(iy)     * nzs + static_cast<size_t>(iz);
        size_t i10 = static_cast<size_t>(iy + 1) * nzs + static_cast<size_t>(iz);

        switch (edge_id) {
            case 0:  return &x_edges[i00];
            case 2:  return &x_edges[i10];

            case 3:  return &y_curr[i00];
            case 8:  return &z_curr[i00];
            case 1:  return &y_next[i00];
            case 9:  return &z_next[i00];
            case 10: return &z_next[i10];

            case 4:  return &x_edges[i00 + 1];
            case 6:  return &x_edges[i10 + 1];

            case 5:  return &y_next[i00 + 1];
            case 7:  return &y_curr[i00 + 1];

            default: return &z_curr[i10];
        }
    }

    /// Advances the two-slice edge vertex cache by one X plane, resetting stale entries when active.
    void advance(bool touched) {
        std::swap(y_curr, y_next); std::swap(z_curr, z_next);

        if (touched) {
            std::fill(x_edges.begin(), x_edges.end(), kInvalidIdx);
            std::fill(y_next.begin(),  y_next.end(),  kInvalidIdx);
            std::fill(z_next.begin(),  z_next.end(),  kInvalidIdx);
        }
    }
};

static constexpr int kCornerOff[8][3] = {
    { 0, 0, 0 }, { 1, 0, 0 }, { 1, 1, 0 }, { 0, 1, 0 },
    { 0, 0, 1 }, { 1, 0, 1 }, { 1, 1, 1 }, { 0, 1, 1 }
};

static constexpr int kEdgeCorners[12][2] = {
    { 0, 1 }, { 1, 2 }, { 2, 3 }, { 3, 0 },
    { 4, 5 }, { 5, 6 }, { 6, 7 }, { 7, 4 },
    { 0, 4 }, { 1, 5 }, { 2, 6 }, { 3, 7 }
};

static constexpr int8_t kTriTable[256][19] = {
    { -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  3, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  1,  9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  9,  3,  9,  8,  3, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  2, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  3,  1,  2, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  2,  9,  2, 10,  9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  2, 10,  3, 10,  8,  3, 10,  9,  8, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  2,  3, 11, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  2,  8, 11,  2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  1,  9,  0,  3,  1,  3,  2,  1,  3, 11,  2, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  9,  2,  9, 11,  2,  9,  8, 11, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  3, 10,  3, 11, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  1,  8, 10,  1,  8, 11, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  9,  3, 11,  9, 11, 10,  9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  8, 11,  9, 11, 10,  9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  4,  7,  8, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  4,  3,  4,  7,  3, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  9,  8,  0,  1,  9,  9,  4,  8,  4,  7,  8, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  7,  3,  1,  9,  7,  9,  4,  7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  2, 10,  4,  7,  8, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  4,  3,  4,  7,  3,  1,  2, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  2,  8,  2, 10,  8, 10,  9,  8,  9,  7,  8,  9,  4,  7, -1, -1, -1, -1 },
    {  2,  9,  3,  2, 10,  9,  9,  4,  3,  4,  7,  3, -1, -1, -1, -1, -1, -1, -1 },
    {  2,  3, 11,  3,  8, 11,  8,  7, 11,  8,  4,  7, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  4,  2,  4,  7,  2,  7, 11,  2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  8,  1,  9,  2,  9,  4,  2,  4,  7,  2,  7, 11,  2, -1, -1, -1, -1 },
    {  1,  4,  2,  1,  9,  4,  4,  7,  2,  7, 11,  2, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  8, 10,  1,  3,  8,  8, 11, 10,  8,  4, 11,  4,  7, 11, -1, -1, -1, -1 },
    {  0,  4,  1,  4, 10,  1,  4,  7, 10,  7, 11, 10, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  8,  4,  7,  9,  7, 11,  9, 11, 10,  9, -1, -1, -1, -1, -1, -1, -1 },
    {  4,  7,  9,  7, 11,  9, 11, 10,  9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  4,  9,  5, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  3,  4,  9,  5, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  1,  4,  1,  5,  4, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  5,  3,  5,  4,  3,  4,  8,  3, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1, 10,  9,  1,  2, 10, 10,  5,  9,  5,  4,  9, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  3,  1,  2,  9,  2,  5,  9,  2, 10,  5,  5,  4,  9, -1, -1, -1, -1 },
    {  0,  2,  4,  2, 10,  4, 10,  5,  4, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  2,  5,  3,  2, 10,  5,  5,  4,  3,  4,  8,  3, -1, -1, -1, -1, -1, -1, -1 },
    {  2,  3, 11,  4,  9,  5, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  2,  8, 11,  2,  4,  9,  5, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  4,  3,  5,  4,  3,  1,  5,  3, 11,  1, 11,  2,  1, -1, -1, -1, -1 },
    {  1,  5,  2,  5, 11,  2,  5,  4, 11,  4,  8, 11, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  3,  9,  3, 11,  9, 11, 10,  9, 10,  4,  9, 10,  5,  4, -1, -1, -1, -1 },
    {  0,  8,  1,  8,  9,  1,  8, 11,  9, 11, 10,  9, 10,  4,  9, 10,  5,  4, -1 },
    {  0,  3,  4,  3, 11,  4, 11,  5,  4, 11, 10,  5, -1, -1, -1, -1, -1, -1, -1 },
    {  4,  8,  5,  8, 10,  5,  8, 11, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  5,  7,  9,  7,  8,  9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  9,  3,  9,  5,  3,  5,  7,  3, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  1,  8,  1,  7,  8,  1,  5,  7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  5,  3,  5,  7,  3, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  2,  9,  2, 10,  9, 10,  8,  9, 10,  7,  8, 10,  5,  7, -1, -1, -1, -1 },
    {  0,  9,  3,  9,  1,  3,  1,  5,  3,  1,  2,  5,  2, 10,  5,  5,  7,  3, -1 },
    {  0,  2,  8,  2,  7,  8,  2, 10,  7, 10,  5,  7, -1, -1, -1, -1, -1, -1, -1 },
    {  2, 10,  3, 10,  5,  3,  5,  7,  3, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  2,  7, 11,  2,  3,  7,  3,  5,  7,  3,  9,  5,  3,  8,  9, -1, -1, -1, -1 },
    {  0,  9,  2,  9,  5,  2,  5, 11,  2,  5,  7, 11, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  8,  1,  7,  2,  1,  5,  7,  7, 11,  2, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  7,  2,  1,  5,  7,  7, 11,  2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  3,  9,  3,  8,  9,  5,  7, 10,  7, 11, 10, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  9,  1,  5,  7, 10,  7, 11, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  8,  5,  7, 10,  7, 11, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  5,  7, 10,  7, 11, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  5, 10,  6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  3,  5, 10,  6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  1,  9,  5, 10,  6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  9,  3,  9,  8,  3,  5, 10,  6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  2,  5,  2,  6,  5, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  3,  1,  2,  5,  2,  6,  5, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  6,  9,  0,  2,  6,  6,  5,  9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  2,  6,  3,  6,  8,  3,  6,  5,  8,  5,  9,  8, -1, -1, -1, -1, -1, -1, -1 },
    {  2,  3, 11,  5, 10,  6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  2,  8, 11,  2,  5, 10,  6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  9,  3,  2,  9,  3, 11,  2,  2,  1,  9,  5, 10,  6, -1, -1, -1, -1 },
    {  1,  9,  2,  9, 11,  2,  9,  8, 11,  5, 10,  6, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  3,  5,  3, 11,  5, 11,  6,  5, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0, 11,  1,  0,  8, 11, 11,  6,  1,  6,  5,  1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  5,  9,  0,  3,  5,  3,  6,  5,  3, 11,  6, -1, -1, -1, -1, -1, -1, -1 },
    {  5,  9,  6,  9, 11,  6,  9,  8, 11, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  4,  7,  8,  5, 10,  6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  4,  3,  4,  7,  3,  5, 10,  6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  1,  8,  1,  9,  8,  9,  7,  8,  9,  4,  7,  5, 10,  6, -1, -1, -1, -1 },
    {  1,  7,  3,  1,  4,  7,  1,  9,  4,  5, 10,  6, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  2,  5,  2,  6,  5,  4,  7,  8, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  4,  3,  4,  7,  3,  1,  2,  5,  2,  6,  5, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  7,  8,  0,  4,  7,  0,  2,  4,  2,  6,  4,  6,  9,  4,  6,  5,  9, -1 },
    {  2,  5,  3,  2,  6,  5,  5,  7,  3,  5,  9,  7,  9,  4,  7, -1, -1, -1, -1 },
    {  2,  3, 11,  3,  8, 11,  8,  4, 11,  4,  7, 11,  5, 10,  6, -1, -1, -1, -1 },
    {  0,  4,  2,  4,  7,  2,  7, 11,  2,  5, 10,  6, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  8,  1,  9,  2,  9,  4,  2,  4,  7,  2,  7, 11,  2,  5, 10,  6, -1 },
    {  1,  9,  2,  9,  4,  2,  4,  7,  2,  7, 11,  2,  5, 10,  6, -1, -1, -1, -1 },
    {  1,  3,  5,  3,  7,  5,  3,  4,  7,  3,  8,  4,  7, 11,  5, 11,  6,  5, -1 },
    {  0,  7,  1,  0,  4,  7,  7,  5,  1,  7, 11,  5, 11,  6,  5, -1, -1, -1, -1 },
    {  0,  3,  8,  4,  7,  9,  7,  6,  9,  7, 11,  6,  6,  5,  9, -1, -1, -1, -1 },
    {  4,  5,  9,  4,  7,  5,  7,  6,  5,  7, 11,  6, -1, -1, -1, -1, -1, -1, -1 },
    {  4,  9,  6,  9, 10,  6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  3,  4,  9,  6,  9, 10,  6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  6,  4,  0,  1,  6,  1, 10,  6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1, 10,  3, 10,  6,  3,  6,  8,  3,  6,  4,  8, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  2,  9,  2,  4,  9,  2,  6,  4, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  3,  1,  2,  9,  2,  4,  9,  2,  6,  4, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  2,  4,  2,  6,  4, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  2,  4,  3,  2,  6,  4,  4,  8,  3, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  2,  3, 11,  4,  9,  6,  9, 10,  6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  2,  8, 11,  2,  4,  9,  6,  9, 10,  6, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  2,  4,  0, 11,  2,  0,  3, 11,  2,  6,  4,  2,  1,  6,  1, 10,  6, -1 },
    {  1,  6,  2,  1, 10,  6,  6,  4,  2,  4,  8,  2,  8, 11,  2, -1, -1, -1, -1 },
    {  1,  3,  9,  3,  4,  9,  3, 11,  4, 11,  6,  4, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  4,  1,  0,  6,  4,  0, 11,  6,  0,  8, 11,  4,  9,  1, -1, -1, -1, -1 },
    {  0,  6,  4,  0,  3,  6,  3, 11,  6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  4,  8,  6,  8, 11,  6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  6,  7, 10,  7,  8, 10,  8,  9, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0, 10,  3,  0,  9, 10, 10,  6,  3,  6,  7,  3, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  7,  8,  0,  1,  7,  1,  6,  7,  1, 10,  6, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  7,  3,  1, 10,  7, 10,  6,  7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  6,  9,  1,  2,  6,  6,  7,  9,  7,  8,  9, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  7,  3,  0,  6,  7,  0,  2,  6,  0,  9,  2,  9,  1,  2, -1, -1, -1, -1 },
    {  0,  6,  8,  0,  2,  6,  6,  7,  8, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  2,  6,  3,  6,  7,  3, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  2,  8, 11,  2,  3,  8,  8,  9, 11,  9, 10, 11, 10,  7, 11, 10,  6,  7, -1 },
    {  0,  6,  2,  0,  9,  6,  9, 10,  6,  6,  7,  2,  7, 11,  2, -1, -1, -1, -1 },
    {  0,  3,  8,  1, 11,  2,  1,  6, 11,  1, 10,  6,  6,  7, 11, -1, -1, -1, -1 },
    {  1, 10,  2, 10,  6,  2,  6, 11,  2,  6,  7, 11, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  3,  9,  3,  8,  9,  6,  7, 11, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  9,  1,  6,  7, 11, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  8,  6,  7, 11, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  6,  7, 11, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  6, 11,  7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  3,  6, 11,  7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  1,  9,  6, 11,  7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  9,  3,  9,  8,  3,  6, 11,  7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  2, 10,  2, 11, 10, 11,  6, 10, 11,  7,  6, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  3,  1, 11, 10,  1,  2, 11, 11,  7, 10,  7,  6, 10, -1, -1, -1, -1 },
    {  0, 11,  9,  0,  2, 11, 11, 10,  9, 11,  7, 10,  7,  6, 10, -1, -1, -1, -1 },
    {  2,  8,  3,  2, 11,  8, 11, 10,  8, 11,  7, 10,  7,  6, 10, 10,  9,  8, -1 },
    {  2,  3,  6,  3,  7,  6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  6,  2,  0,  8,  6,  8,  7,  6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  2,  9,  0,  6,  2,  0,  7,  6,  0,  3,  7,  2,  1,  9, -1, -1, -1, -1 },
    {  1,  8,  2,  1,  9,  8,  8,  7,  2,  7,  6,  2, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  7, 10,  1,  3,  7,  7,  6, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  7,  1,  0,  8,  7,  7,  6,  1,  6, 10,  1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  7,  9,  0,  3,  7,  7,  6,  9,  6, 10,  9, -1, -1, -1, -1, -1, -1, -1 },
    {  6, 10,  7, 10,  8,  7, 10,  9,  8, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  4,  6,  8,  6, 11,  8, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  6,  3,  0,  4,  6,  6, 11,  3, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0, 11,  8,  0,  6, 11,  0,  4,  6,  0,  1,  4,  1,  9,  4, -1, -1, -1, -1 },
    {  1,  9,  3,  9,  4,  3,  4, 11,  3,  4,  6, 11, -1, -1, -1, -1, -1, -1, -1 },
    {  1, 11, 10,  1,  2, 11, 11,  8, 10,  8,  4, 10,  4,  6, 10, -1, -1, -1, -1 },
    {  0, 11,  3,  0,  2, 11,  0,  4,  2,  4,  6,  2,  6,  1,  2,  6, 10,  1, -1 },
    {  0,  2,  8,  2, 11,  8,  4,  6,  9,  6, 10,  9, -1, -1, -1, -1, -1, -1, -1 },
    {  2, 11,  3,  4,  6,  9,  6, 10,  9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  2,  4,  6,  2,  3,  4,  3,  8,  4, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  4,  2,  4,  6,  2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  8,  1,  9,  2,  9,  4,  2,  4,  6,  2, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  9,  2,  9,  4,  2,  4,  6,  2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  3, 10,  3,  6, 10,  3,  8,  6,  8,  4,  6, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  6,  1,  0,  4,  6,  6, 10,  1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  8,  4,  6,  9,  6, 10,  9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  4,  6,  9,  6, 10,  9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  4,  5,  7,  4,  9,  5,  5,  6,  7,  6, 11,  7, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  3,  4,  9,  7,  9,  6,  7,  9,  5,  6,  6, 11,  7, -1, -1, -1, -1 },
    {  0,  6,  4,  0,  1,  6,  1,  5,  6,  6, 11,  4, 11,  7,  4, -1, -1, -1, -1 },
    {  1,  5,  3,  5,  7,  3,  5, 11,  7,  5,  6, 11,  7,  4,  3,  4,  8,  3, -1 },
    {  1,  2,  9,  2, 11,  9, 11,  7,  9,  7,  4,  9,  5,  6, 10, -1, -1, -1, -1 },
    {  0,  8,  3,  1,  2,  9,  2, 11,  9, 11,  7,  9,  7,  4,  9,  5,  6, 10, -1 },
    {  0,  2,  4,  2,  7,  4,  2, 11,  7,  5,  6, 10, -1, -1, -1, -1, -1, -1, -1 },
    {  2, 11,  3, 11,  4,  3, 11,  7,  4,  4,  8,  3,  5,  6, 10, -1, -1, -1, -1 },
    {  2,  4,  6,  2,  3,  4,  3,  7,  4,  4,  9,  6,  9,  5,  6, -1, -1, -1, -1 },
    {  0,  4,  2,  0,  7,  4,  0,  8,  7,  4,  6,  2,  4,  9,  6,  9,  5,  6, -1 },
    {  0,  3,  4,  3,  7,  4,  1,  5,  2,  5,  6,  2, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  5,  2,  5,  6,  2,  4,  8,  7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  4,  9,  1,  7,  4,  1,  3,  7,  5,  6, 10, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  1,  8,  4,  1,  8,  7,  4,  4,  9,  1,  5,  6, 10, -1, -1, -1, -1 },
    {  0,  3,  4,  3,  7,  4,  5,  6, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  4,  8,  7,  5,  6, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  5,  6,  9,  6, 11,  9, 11,  8,  9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  5,  3,  0,  9,  5,  5,  6,  3,  6, 11,  3, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  5,  8,  0,  1,  5,  5,  6,  8,  6, 11,  8, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  5,  3,  5,  6,  3,  6, 11,  3, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  2,  9,  2, 11,  9, 11,  8,  9,  5,  6, 10, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  9,  3,  9,  1,  3,  1, 11,  3,  1,  2, 11,  5,  6, 10, -1, -1, -1, -1 },
    {  0,  2,  8,  2, 11,  8,  5,  6, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  2, 11,  3,  5,  6, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  2,  3,  6,  3,  8,  6,  8,  5,  6,  8,  9,  5, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  6,  2,  0,  9,  6,  9,  5,  6, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  8,  1,  5,  2,  5,  6,  2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  5,  2,  5,  6,  2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  3,  9,  3,  8,  9,  5,  6, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  9,  1,  5,  6, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  8,  5,  6, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  5,  6, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  5, 10,  7, 10, 11,  7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  3,  5, 10,  7, 10, 11,  7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  1,  9,  5, 10,  7, 10, 11,  7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  9,  3,  9,  8,  3,  5, 10,  7, 10, 11,  7, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  7,  5,  1,  2,  7,  2, 11,  7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  3,  1,  7,  5,  1,  2,  7,  2, 11,  7, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  2,  9,  2,  5,  9,  2, 11,  5, 11,  7,  5, -1, -1, -1, -1, -1, -1, -1 },
    {  2,  7,  3,  2, 11,  7,  7,  5,  3,  5,  9,  3,  9,  8,  3, -1, -1, -1, -1 },
    {  2,  3, 10,  3,  5, 10,  3,  7,  5, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  2,  8,  7,  2,  7, 10,  2,  7,  5, 10, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  9,  3,  1,  9,  3,  7,  1,  7,  5,  1,  5,  2,  1,  5, 10,  2, -1 },
    {  1,  9,  2,  9, 10,  2,  9,  8, 10,  8,  7, 10,  7,  5, 10, -1, -1, -1, -1 },
    {  1,  3,  5,  3,  7,  5, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  1,  8,  7,  1,  7,  5,  1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  9,  3,  5,  9,  3,  7,  5, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  5,  9,  7,  9,  8,  7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  4,  5,  8,  5, 10,  8, 10, 11,  8, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  4,  3,  4, 11,  3,  4,  5, 11,  5, 10, 11, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  1,  8,  1,  9,  8,  9, 10,  8,  9,  4, 10,  4,  5, 10, 10, 11,  8, -1 },
    {  1,  9,  3,  9, 11,  3,  9, 10, 11,  9,  4, 10,  4,  5, 10, -1, -1, -1, -1 },
    {  1,  2,  5,  2, 11,  5, 11,  4,  5, 11,  8,  4, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  4,  3,  4,  5,  3,  5,  1,  3,  1, 11,  3,  1,  2, 11, -1, -1, -1, -1 },
    {  0,  2,  8,  2, 11,  8,  4,  5,  9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  2, 11,  3,  4,  5,  9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  2,  5, 10,  2,  3,  5,  3,  4,  5,  3,  8,  4, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  4,  2,  4,  5,  2,  5, 10,  2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  8,  1,  9,  2,  9,  5,  2,  9,  4,  5,  5, 10,  2, -1, -1, -1, -1 },
    {  1, 10,  2,  1,  9, 10,  9,  5, 10,  9,  4,  5, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  3,  5,  3,  8,  5,  8,  4,  5, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  4,  1,  4,  5,  1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  8,  4,  5,  9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  4,  5,  9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  4,  9,  7,  9, 11,  7,  9, 10, 11, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  3,  4,  9,  7,  9, 11,  7,  9, 10, 11, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  1,  4,  1, 10,  4, 10,  7,  4, 10, 11,  7, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  8,  3,  1, 10,  8, 10, 11,  8, 11,  4,  8, 11,  7,  4, -1, -1, -1, -1 },
    {  1,  4,  9,  1,  2,  4,  2,  7,  4,  2, 11,  7, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  3,  1,  2,  9,  2, 11,  9, 11,  7,  9,  7,  4,  9, -1, -1, -1, -1 },
    {  0,  2,  4,  2, 11,  4, 11,  7,  4, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  2, 11,  3, 11,  7,  3,  7,  8,  3,  7,  4,  8, -1, -1, -1, -1, -1, -1, -1 },
    {  2,  7, 10,  2,  3,  7,  7,  4, 10,  4,  9, 10, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  8,  2,  8, 10,  2,  8,  9, 10,  8,  7,  9,  7,  4,  9, -1, -1, -1, -1 },
    {  0,  3,  4,  3,  7,  4,  1, 10,  2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1, 10,  2,  4,  8,  7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  7,  9,  1,  3,  7,  7,  4,  9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  9,  1,  0,  8,  9,  8,  4,  9,  8,  7,  4, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  4,  3,  7,  4, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  4,  8,  7, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  8,  9, 11,  9, 10, 11, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  9,  3,  9, 11,  3,  9, 10, 11, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  1,  8,  1, 10,  8, 10, 11,  8, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1, 10,  3, 10, 11,  3, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  2,  9,  2, 11,  9, 11,  8,  9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  1,  3,  0,  9,  1,  1,  2,  3,  2, 11,  3, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  2,  8,  2, 11,  8, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  2, 11,  3, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  2,  3, 10,  3,  8, 10,  8,  9, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  9,  2,  9, 10,  2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  8,  1, 10,  2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1, 10,  2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  1,  3,  9,  3,  8,  9, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  9,  1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    {  0,  3,  8, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 },
    { -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 }
};

/// Populates coarse 8x8x8 macrocell min/max bounds for a cube scalar field on first use.
static void ensureMacroCells(const CubeData& cube, int field_idx) {
    const CubeField& field = cube.fields[field_idx];

    if (!field.blocks.empty()) return;

    int cx = cube.nx - 1, cy = cube.ny - 1, cz = cube.nz - 1;

    field.block_nx = (cx + kMacroBlock - 1) / kMacroBlock;
    field.block_ny = (cy + kMacroBlock - 1) / kMacroBlock;
    field.block_nz = (cz + kMacroBlock - 1) / kMacroBlock;

    size_t total = static_cast<size_t>(field.block_nx) * static_cast<size_t>(field.block_ny) * static_cast<size_t>(field.block_nz);

    field.blocks.resize(total);

    const float* vals = field.values.data();

    size_t sy = static_cast<size_t>(cube.nz), sx = static_cast<size_t>(cube.ny) * sy;

    for (int bx = 0; bx < field.block_nx; ++bx) {
        int ix0 = bx * kMacroBlock, ix1 = std::min((bx + 1) * kMacroBlock, cx);

        for (int by = 0; by < field.block_ny; ++by) {
            int iy0 = by * kMacroBlock, iy1 = std::min((by + 1) * kMacroBlock, cy);

            for (int bz = 0; bz < field.block_nz; ++bz) {
                int iz0 = bz * kMacroBlock, iz1 = std::min((bz + 1) * kMacroBlock, cz);

                float vmin = vals[static_cast<size_t>(ix0) * sx + static_cast<size_t>(iy0) * sy + static_cast<size_t>(iz0)];

                float vmax = vmin;

                for (int ix = ix0; ix <= ix1; ++ix) for (int iy = iy0; iy <= iy1; ++iy) {
                    const float* row = vals + static_cast<size_t>(ix) * sx + static_cast<size_t>(iy) * sy;

                    for (int iz = iz0; iz <= iz1; ++iz) {
                        float v = row[iz];

                        vmin = std::min(vmin, v); vmax = std::max(vmax, v);
                    }
                }

                size_t bidx = (static_cast<size_t>(bx) * field.block_ny + by) * field.block_nz + bz;

                field.blocks[bidx] = { vmin, vmax };
            }
        }
    }
}

/// Bundles immutable cube volume data, reciprocal basis vectors, and target isovalue for extraction.
struct IsosurfaceContext {
    const CubeData&        cube;
    const float*           vals;
    const ReciprocalBasis&  rec;

    float isovalue;
};

/// Returns the shared vertex index along a crossing cube edge, interpolating position and gradient once.
static unsigned int getOrCreateEdgeVertex(LobeBuilder& lobe, SliceGradCache& grads, const IsosurfaceContext& ctx, int ix, int iy, int iz, int edge_id, const float c[8], float sign) {
    unsigned int* slot = lobe.edgeSlot(edge_id, iy, iz);

    if (*slot != kInvalidIdx) return *slot;

    int c0 = kEdgeCorners[edge_id][0], c1 = kEdgeCorners[edge_id][1];

    float va = sign * c[c0], vb = sign * c[c1]; float denom = vb - va;

    float t = (std::abs(denom) > 1e-12f) ? std::clamp((ctx.isovalue - va) / denom, 0.0f, 1.0f) : 0.5f;

    int ax = kCornerOff[c0][0], ay = iy + kCornerOff[c0][1], az = iz + kCornerOff[c0][2];
    int bx = kCornerOff[c1][0], by = iy + kCornerOff[c1][1], bz = iz + kCornerOff[c1][2];

    vec3 pa = ctx.cube.gridPos(ix + ax, ay, az), pb = ctx.cube.gridPos(ix + bx, by, bz);

    vec3 ga = sign * grads.get(ctx.vals, ctx.rec, ix, ay, az, ax);
    vec3 gb = sign * grads.get(ctx.vals, ctx.rec, ix, by, bz, bx);

    vec3 pos = pa + (pb - pa) * t, g = ga + (gb - ga) * t;

    vec3 norm = (length(g) > 1e-8f) ? normalize(g) : vec3(0.0f);

    unsigned int vidx = static_cast<unsigned int>(lobe.vertices.size());

    lobe.vertices.push_back({ pos, norm });

    *slot = vidx;

    return vidx;
}

/// Polygons one signed lobe inside a voxel cell via lookup-table Marching Cubes and repairs zero-gradient normals.
static void extractCubeLobe(LobeBuilder& lobe, SliceGradCache& grads, const IsosurfaceContext& ctx, int ix, int iy, int iz, const float corner_vals[8], float sign) {
    int mask = 0;

    if (sign > 0.0f) {
        for (int c = 0; c < 8; ++c) if (corner_vals[c] < ctx.isovalue) mask |= (1 << c);
    }

    if (sign <= 0.0f) {
        float neg_iso = -ctx.isovalue;

        for (int c = 0; c < 8; ++c) if (corner_vals[c] > neg_iso) mask |= (1 << c);
    }

    const int8_t* tris = kTriTable[mask];

    if (tris[0] == -1) return;

    unsigned int edge_v[12]; bool edge_ready[12] = {};

    for (int t = 0; tris[t] != -1; t += 3) {
        unsigned int tri_idx[3];

        for (int k = 0; k < 3; ++k) {
            int e = tris[t + k];

            if (!edge_ready[e]) {
                edge_v[e] = getOrCreateEdgeVertex(lobe, grads, ctx, ix, iy, iz, e, corner_vals, sign);

                edge_ready[e] = true;
            }

            tri_idx[k] = edge_v[e];
        }

        if (ctx.rec.left_handed) std::swap(tri_idx[1], tri_idx[2]);

        for (unsigned int idx : tri_idx) {
            if (dot(lobe.vertices[idx].normal, lobe.vertices[idx].normal) < 0.5f) {
                auto dp1 = lobe.vertices[tri_idx[1]].position - lobe.vertices[tri_idx[0]].position;
                auto dp2 = lobe.vertices[tri_idx[2]].position - lobe.vertices[tri_idx[0]].position;

                vec3 fn = cross(dp1, dp2);

                lobe.vertices[idx].normal = (length(fn) > 1e-8f) ? normalize(fn) : vec3(0.0f, 1.0f, 0.0f);
            }
        }

        lobe.indices.push_back(tri_idx[0]);
        lobe.indices.push_back(tri_idx[1]);
        lobe.indices.push_back(tri_idx[2]);
    }
}

/// Extracts positive and negative smooth-shaded isosurface meshes from a volumetric cube field.
void buildIsosurfaceMeshes(const CubeData& cube, int field_idx, float isovalue, Mesh& out_pos, Mesh& out_neg) {
    if (cube.empty() || field_idx < 0 || field_idx >= static_cast<int>(cube.fields.size()) || isovalue <= 0.0f) {
        out_pos = Mesh(); out_neg = Mesh(); return;
    }

    ensureMacroCells(cube, field_idx);

    const CubeField& field = cube.fields[field_idx];
    const float*     vals  =    field.values.data();

    ReciprocalBasis rec = ReciprocalBasis::FromCube(cube);

    IsosurfaceContext ctx = { cube, vals, rec, isovalue };

    SliceGradCache grads(cube.nx, cube.ny, cube.nz);

    LobeBuilder pos_lobe(cube.ny, cube.nz), neg_lobe(cube.ny, cube.nz);

    size_t sy = static_cast<size_t>(cube.nz), sx = static_cast<size_t>(cube.ny) * sy;

    for (int ix = 0; ix < cube.nx - 1; ++ix) {
        int bx = ix / kMacroBlock;

        bool slice_pos = false, slice_neg = false;

        for (int by = 0; by < field.block_ny; ++by) {
            int iy0 = by * kMacroBlock, iy1 = std::min((by + 1) * kMacroBlock, cube.ny - 1);

            for (int bz = 0; bz < field.block_nz; ++bz) {
                const MacroCell& mc = field.blocks[(static_cast<size_t>(bx) * field.block_ny + by) * field.block_nz + bz];

                bool do_pos = (mc.max_val >= 0 + isovalue && mc.min_val < 0 + isovalue);
                bool do_neg = (mc.min_val <= 0 - isovalue && mc.max_val > 0 - isovalue);

                if (!do_pos && !do_neg) continue;

                slice_pos |= do_pos; slice_neg |= do_neg;

                int iz0 = bz * kMacroBlock, iz1 = std::min((bz + 1) * kMacroBlock, cube.nz - 1);

                for (int iy = iy0; iy < iy1; ++iy) {
                    const float* r00 = vals + static_cast<size_t>(ix + 0) * sx + static_cast<size_t>(iy + 0) * sy;
                    const float* r10 = vals + static_cast<size_t>(ix + 1) * sx + static_cast<size_t>(iy + 0) * sy;
                    const float* r01 = vals + static_cast<size_t>(ix + 0) * sx + static_cast<size_t>(iy + 1) * sy;
                    const float* r11 = vals + static_cast<size_t>(ix + 1) * sx + static_cast<size_t>(iy + 1) * sy;

                    for (int iz = iz0; iz < iz1; ++iz) {
                        float c[8] = {
                            r00[iz + 0], r10[iz + 0], r11[iz + 0], r01[iz + 0],
                            r00[iz + 1], r10[iz + 1], r11[iz + 1], r01[iz + 1]
                        };

                        float vmin = std::min({ c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7] });
                        float vmax = std::max({ c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7] });

                        if (do_pos && vmax >= isovalue && vmin < isovalue) {
                            extractCubeLobe(pos_lobe, grads, ctx, ix, iy, iz, c, +1.0f);
                        }

                        if (do_neg && vmin <= -isovalue && vmax > -isovalue) {
                            extractCubeLobe(neg_lobe, grads, ctx, ix, iy, iz, c, -1.0f);
                        }
                    }
                }
            }
        }

        grads.advance(slice_pos || slice_neg);

        pos_lobe.advance(slice_pos);
        neg_lobe.advance(slice_neg);
    }

    out_pos = Mesh(pos_lobe.vertices, pos_lobe.indices);
    out_neg = Mesh(neg_lobe.vertices, neg_lobe.indices);
}
