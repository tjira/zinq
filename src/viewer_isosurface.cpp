#include "viewer_isosurface.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

/// Stores grid corner position, scalar value, and outward Cartesian gradient for isosurface interpolation.
struct GridSample {
    vec3 pos; float val; vec3 grad;
};

/// Stores reciprocal lattice vectors mapping grid index derivatives to Cartesian spatial gradients.
struct ReciprocalBasis {
    vec3 bx = vec3(0.0f);
    vec3 by = vec3(0.0f);
    vec3 bz = vec3(0.0f);

    /// Constructs reciprocal basis vectors from the cube voxel step vectors.
    static ReciprocalBasis FromCube(const CubeData& cube) {
        vec3 cyz = cross(cube.step_y, cube.step_z);
        vec3 czx = cross(cube.step_z, cube.step_x);
        vec3 cxy = cross(cube.step_x, cube.step_y);

        float det = dot(cube.step_x, cyz);

        if (std::abs(det) <= 1e-12f) return {};

        float inv = 1.0f / det;

        return { cyz * inv, czx * inv, cxy * inv };
    }
};

/// Evaluates the unnormalized outward Cartesian gradient at integer voxel coordinates using boundary-safe differences.
static vec3 sampleOutwardGradient(const CubeData& cube, const ReciprocalBasis& rec, int field_idx, int ix, int iy, int iz, float sign) {
    int x0 = std::max(0, ix - 1), x1 = std::min(cube.nx - 1, ix + 1);
    int y0 = std::max(0, iy - 1), y1 = std::min(cube.ny - 1, iy + 1);
    int z0 = std::max(0, iz - 1), z1 = std::min(cube.nz - 1, iz + 1);

    float df_dx = (cube.at(field_idx, x1, iy, iz) - cube.at(field_idx, x0, iy, iz)) / static_cast<float>(x1 - x0);
    float df_dy = (cube.at(field_idx, ix, y1, iz) - cube.at(field_idx, ix, y0, iz)) / static_cast<float>(y1 - y0);
    float df_dz = (cube.at(field_idx, ix, iy, z1) - cube.at(field_idx, ix, iy, z0)) / static_cast<float>(z1 - z0);

    return -sign * (rec.bx * df_dx + rec.by * df_dy + rec.bz * df_dz);
}

/// Linearly interpolates vertex position and unit normal along a tetrahedron edge crossing the isovalue.
static Vertex interpEdge(const GridSample& a, const GridSample& b, float iso) {
    float denom = b.val - a.val;

    float t = (std::abs(denom) > 1e-12f) ? std::clamp((iso - a.val) / denom, 0.0f, 1.0f) : 0.5f;

    vec3 pos  = a.pos + (b.pos - a.pos) * t, norm = normalize(a.grad + (b.grad - a.grad) * t);

    return { pos, norm };
}

/// Appends three vertices forming a counter-clockwise outward-facing triangle to the output buffer.
static void emitTri(std::vector<Vertex>& out, const Vertex& v0, const Vertex& v1, const Vertex& v2) {
    out.push_back(v0); out.push_back(v1); out.push_back(v2);
}

/// Polygons the isosurface crossing inside a single tetrahedron with intrinsic outward vertex winding.
static void extractTetrahedron(std::vector<Vertex>& out, const std::array<const GridSample*, 4>& tet, float iso) {
    const GridSample* in[4]; const GridSample* out_v[4];

    int nin = 0, nout = 0;

    for (const GridSample* s : tet) {
        if (s->val >= iso) in[nin++] = s;

        else {
            out_v[nout++] = s;
        }
    }

    if (nin == 0 || nin == 4) return;

    if (nin == 1 || nin == 3) {
        const GridSample* p  = (nin == 1) ? in[0] : out_v[0];

        const GridSample** q = (nin == 1) ? out_v : in;

        float vol = dot(q[0]->pos - p->pos, cross(q[1]->pos - p->pos, q[2]->pos - p->pos));

        if ((nin == 1 && vol < 0.0f) || (nin == 3 && vol > 0.0f)) std::swap(q[1], q[2]);

        emitTri(out, interpEdge(*p, *q[0], iso), interpEdge(*p, *q[1], iso), interpEdge(*p, *q[2], iso));

        return;
    }

    if (dot(out_v[0]->pos - in[0]->pos, cross(out_v[1]->pos - in[0]->pos, in[1]->pos - in[0]->pos)) < 0.0f) {
        std::swap(out_v[0], out_v[1]);
    }

    Vertex p00 = interpEdge(*in[0], *out_v[0], iso);
    Vertex p01 = interpEdge(*in[0], *out_v[1], iso);
    Vertex p10 = interpEdge(*in[1], *out_v[0], iso);
    Vertex p11 = interpEdge(*in[1], *out_v[1], iso);

    emitTri(out, p00, p01, p11);
    emitTri(out, p00, p11, p10);
}

/// Extracts one signed lobe mesh (sign = +1 or -1) via Kuhn marching tetrahedra.
static Mesh extractSignedSurface(const CubeData& cube, const ReciprocalBasis& rec, int field_idx, float isovalue, float sign) {
    std::vector<Vertex> verts;

    static constexpr int kTets[6][4] = {
        { 0, 1, 3, 7 }, { 0, 1, 5, 7 }, { 0, 2, 3, 7 },
        { 0, 2, 6, 7 }, { 0, 4, 5, 7 }, { 0, 4, 6, 7 }
    };

    for (int ix = 0; ix < cube.nx - 1; ++ix) for (int iy = 0; iy < cube.ny - 1; ++iy) for (int iz = 0; iz < cube.nz - 1; ++iz) {
        float vals[8], vmin = 1e30f, vmax = -1e30f;

        for (int b = 0; b < 8; ++b) {
            vals[b] = sign * cube.at(field_idx, ix + (b & 1), iy + ((b >> 1) & 1), iz + ((b >> 2) & 1));

            vmin = std::min(vmin, vals[b]); vmax = std::max(vmax, vals[b]);
        }

        if (vmax < isovalue || vmin >= isovalue) continue;

        GridSample c[8];

        for (int b = 0; b < 8; ++b) {
            int cx = ix + (b & 1), cy = iy + ((b >> 1) & 1), cz = iz + ((b >> 2) & 1);

            c[b] = { cube.gridPos(cx, cy, cz), vals[b], sampleOutwardGradient(cube, rec, field_idx, cx, cy, cz, sign) };
        }

        for (const auto& t : kTets) extractTetrahedron(verts, { &c[t[0]], &c[t[1]], &c[t[2]], &c[t[3]] }, isovalue);
    }

    return Mesh(verts);
}

/// Extracts positive and negative smooth-shaded isosurface meshes from a volumetric cube field.
void buildIsosurfaceMeshes(const CubeData& cube, int field_idx, float isovalue, Mesh& out_pos, Mesh& out_neg) {
    if (cube.empty() || field_idx < 0 || field_idx >= static_cast<int>(cube.fields.size()) || isovalue <= 0.0f) {
        out_pos = Mesh(); out_neg = Mesh(); return;
    }

    ReciprocalBasis rec = ReciprocalBasis::FromCube(cube);

    out_pos = extractSignedSurface(cube, rec, field_idx, isovalue, +1.0f);
    out_neg = extractSignedSurface(cube, rec, field_idx, isovalue, -1.0f);
}
