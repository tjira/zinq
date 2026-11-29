#include "viewer_isosurface.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

/// Stores grid corner position, scalar value, and outward finite-difference normal for isosurface interpolation.
struct GridSample {
    vec3 pos; float val; vec3 normal;
};

/// Evaluates the outward smooth gradient normal at integer voxel coordinates for a signed scalar field.
static vec3 sampleOutwardNormal(const CubeData& cube, int field_idx, int ix, int iy, int iz, float sign) {
    float dx = cube.at(field_idx, ix + 1, iy, iz) - cube.at(field_idx, ix - 1, iy, iz);
    float dy = cube.at(field_idx, ix, iy + 1, iz) - cube.at(field_idx, ix, iy - 1, iz);
    float dz = cube.at(field_idx, ix, iy, iz + 1) - cube.at(field_idx, ix, iy, iz - 1);

    return normalize(-sign * vec3(dx, dy, dz));
}

/// Linearly interpolates vertex position and unit normal along a tetrahedron edge crossing the isovalue.
static Vertex interpEdge(const GridSample& a, const GridSample& b, float iso) {
    float denom = b.val - a.val;

    float t = (std::abs(denom) > 1e-12f) ? std::clamp((iso - a.val) / denom, 0.0f, 1.0f) : 0.5f;

    vec3 pos  = a.pos + (b.pos - a.pos) * t, norm = normalize(a.normal + (b.normal - a.normal) * t);

    return { pos, norm };
}

/// Emits a triangle oriented consistently with the interpolated outward surface normal.
static void emitOrientedTri(std::vector<Vertex>& out, const Vertex& v0, Vertex v1, Vertex v2) {
    vec3 face_n = cross(v1.position - v0.position, v2.position - v0.position);

    if (dot(face_n, v0.normal + v1.normal + v2.normal) < 0.0f) std::swap(v1, v2);

    out.push_back(v0); out.push_back(v1); out.push_back(v2);
}

/// Polygons the isosurface crossing inside a single tetrahedron using Kuhn vertex classification.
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
        const GridSample* p  = (nin == 1) ? in[0]    : out_v[0];
        const GridSample** q = (nin == 1) ? out_v    :       in;

        emitOrientedTri(out, interpEdge(*p, *q[0], iso), interpEdge(*p, *q[1], iso), interpEdge(*p, *q[2], iso));

        return;
    }

    Vertex p00 = interpEdge(*in[0], *out_v[0], iso);
    Vertex p01 = interpEdge(*in[0], *out_v[1], iso);
    Vertex p10 = interpEdge(*in[1], *out_v[0], iso);
    Vertex p11 = interpEdge(*in[1], *out_v[1], iso);

    emitOrientedTri(out, p00, p01, p11);
    emitOrientedTri(out, p00, p11, p10);
}

/// Extracts one signed lobe mesh (sign = +1 or -1) via Kuhn marching tetrahedra.
static Mesh extractSignedSurface(const CubeData& cube, int field_idx, float isovalue, float sign) {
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

            c[b] = { cube.gridPos(cx, cy, cz), vals[b], sampleOutwardNormal(cube, field_idx, cx, cy, cz, sign) };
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

    out_pos = extractSignedSurface(cube, field_idx, isovalue, +1.0f);
    out_neg = extractSignedSurface(cube, field_idx, isovalue, -1.0f);
}
