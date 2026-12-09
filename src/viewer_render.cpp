/// Scene renderer: ray-cast atoms and bonds, analytic ambient occlusion, contour outlines, and order-independent orbital transparency.
#include <glad/gl.h>

#define GLFW_INCLUDE_NONE

#include "viewer_render.hpp"
#include "viewer_state.hpp"

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

/// Exact piecewise sRGB transfer between stored 8-bit colors and the linear radiance in which light is summed and blended.
static const char* const kColorGlsl = R"(
vec3 toLinear(vec3 c) {
    c = max(c, vec3(0.0)); return mix(c / 12.92, pow((c + 0.055) / 1.055, vec3(2.4)), step(0.04045, c));
}

vec3 toSrgb(vec3 c) {
    c = clamp(c, 0.0, 1.0); return mix(c * 12.92, 1.055 * pow(c, vec3(1.0 / 2.4)) - 0.055, step(0.0031308, c));
}
)";

/// Physically based lighting: GGX key light with analytic soft shadows, sky-ground environment with analytic occlusion, fog, tone mapping.
static const char* const kLightingGlsl = R"(
const float PI = 3.14159265;

uniform mat4            u_view;
uniform mat4            u_proj;
uniform vec2        u_viewport;
uniform vec3          u_camera;
uniform vec3         u_forward;
uniform float          u_ortho;
uniform vec3       u_light_dir;
uniform vec3          u_cam_up;
uniform float        u_ambient;
uniform float            u_key;
uniform float       u_specular;
uniform float      u_roughness;
uniform float u_hemi_intensity;
uniform float     u_bond_blend;
uniform float      u_fog_start;
uniform float        u_fog_end;
uniform float   u_fog_strength;
uniform vec3       u_fog_color;
uniform int        u_fog_alpha;
uniform int          u_receive;

uniform samplerBuffer         u_occluders;
uniform isamplerBuffer         u_ao_cells;
uniform isamplerBuffer         u_ao_items;
uniform vec3                  u_ao_origin;
uniform float                   u_ao_cell;
uniform ivec3                   u_ao_dims;
uniform float                 u_occlusion;
uniform float          u_occlusion_radius;

uniform isamplerBuffer  u_shadow_cells;
uniform isamplerBuffer  u_shadow_items;
uniform vec3                u_shadow_u;
uniform vec3                u_shadow_v;
uniform vec3           u_shadow_origin;
uniform float            u_shadow_cell;
uniform ivec3            u_shadow_dims;
uniform float                 u_shadow;
uniform float           u_light_radius;

vec3 toneMap(vec3 c) {
    float peak = max(max(c.r, c.g), c.b);

    if (peak <= 0.8) return c;

    float mapped = 0.8 + 0.2 * (1.0 - exp(-(peak - 0.8) / 0.2));

    return mix(c * (mapped / peak), vec3(mapped), clamp((peak - 1.0) * 0.5, 0.0, 0.5));
}

vec3 viewVector(vec3 p) {
    return u_ortho > 0.5 ? -u_forward : normalize(u_camera - p);
}

vec3 bondColor(vec3 a, vec3 b, float t) {
    float half_w = clamp(u_bond_blend * 0.5, 0.0005, 0.5);

    return mix(toLinear(a), toLinear(b), smoothstep(0.5 - half_w, 0.5 + half_w, t));
}

ivec2 cellRange(isamplerBuffer cells, vec3 q, vec3 origin, float cell, ivec3 dims) {
    ivec3 c = ivec3(floor((q - origin) / cell));

    if (any(lessThan(c, ivec3(0))) || any(greaterThanEqual(c, dims))) return ivec2(0);

    return texelFetch(cells, (c.z * dims.y + c.y) * dims.x + c.x).xy;
}

float sphereOcclusion(vec3 p, vec3 n, vec3 c, float r) {
    vec3 d = c - p; float l = max(length(d), 1e-6);

    float nl = dot(n, d) / l, h2 = max((l * l) / (r * r), 1.0 + 1e-4), k2 = 1.0 - h2 * nl * nl;

    if (k2 <= 0.001) return max(nl, 0.0) / h2;

    float occ = nl * acos(clamp(-nl * sqrt((h2 - 1.0) / (1.0 - nl * nl)), -1.0, 1.0)) - sqrt(k2 * (h2 - 1.0));

    return clamp((occ / h2 + atan(sqrt(k2 / (h2 - 1.0)))) / PI, 0.0, 1.0);
}

float capsuleOcclusion(vec3 p, vec3 n, vec3 a, vec3 b, float r) {
    vec3 ab = b - a; float len = length(ab);

    if (len < 0.25 * r) return sphereOcclusion(p, n, a + 0.5 * ab, r);

    int pieces = int(clamp(ceil(len / (1.5 * r)), 1.0, 6.0)); float weight = 2.0 * len / (float(pieces) * PI * r), visibility = 1.0;

    for (int i = 0; i < pieces; ++i) {
        visibility *= 1.0 - min(1.0, weight * sphereOcclusion(p, n, a + ab * ((float(i) + 0.5) / float(pieces)), r));
    }

    return 1.0 - visibility;
}

float ambientOcclusion(vec3 p, vec3 n, int self) {
    ivec2 range = u_occlusion > 0.0 ? cellRange(u_ao_cells, p, u_ao_origin, u_ao_cell, u_ao_dims) : ivec2(0); float visibility = 1.0;

    for (int i = 0; i < range.y; ++i) {
        int k = texelFetch(u_ao_items, range.x + i).r; if (k == self) continue;

        vec4 a = texelFetch(u_occluders, 2 * k), b = texelFetch(u_occluders, 2 * k + 1);

        vec3 ab = b.xyz - a.xyz, q = a.xyz + ab * clamp(dot(p - a.xyz, ab) / max(dot(ab, ab), 1e-8), 0.0, 1.0);

        float falloff = 1.0 - smoothstep(0.5 * u_occlusion_radius, u_occlusion_radius, length(q - p) - a.w);

        visibility *= 1.0 - capsuleOcclusion(p, n, a.xyz, b.xyz, a.w) * falloff;
    }

    return pow(visibility, u_occlusion);
}

float stadiumCoverage(vec2 a, vec2 b, float w, float radius) {
    vec2 d = b - a; float len = length(d); vec2 s = len > 1e-6 ? d / len : vec2(1.0, 0.0);

    float xa = dot(a, s), y0 = dot(a, vec2(-s.y, s.x)), lo = max(-radius, y0 - w), hi = min(radius, y0 + w), area = 0.0;

    for (int i = 0; i < 8; ++i) {
        float theta = PI * ((float(i) + 0.5) / 8.0 - 0.5), y = 0.5 * (lo + hi) + 0.5 * (hi - lo) * sin(theta);

        float disk = sqrt(max(radius * radius - y * y, 0.0)), cap = sqrt(max(w * w - (y - y0) * (y - y0), 0.0));

        area += max(0.0, min(disk, xa + len + cap) - max(-disk, xa - cap)) * cos(theta);
    }

    return hi > lo ? clamp(area * (hi - lo) / (16.0 * radius * radius), 0.0, 1.0) : 0.0;
}

float capsuleShadow(vec3 p, vec3 l, vec3 a, vec3 b, float r) {
    vec3 pa = a - p, pb = b - p; float ta = dot(pa, l), tb = dot(pb, l);

    if (max(ta, tb) <= 1e-4) return 0.0;

    if (ta < 1e-4) pa += (pb - pa) * ((1e-4 - ta) / (tb - ta));

    if (tb < 1e-4) pb += (pa - pb) * ((1e-4 - tb) / (ta - tb));

    vec3 ab = pb - pa, la = pa - dot(pa, l) * l, lab = ab - dot(ab, l) * l;

    vec3 q = pa + ab * clamp(-dot(la, lab) / max(dot(lab, lab), 1e-12), 0.0, 1.0); float d2 = dot(q, q);

    if (d2 <= r * r) return 1.0;

    vec2 ga = vec2(dot(pa, u_shadow_u), dot(pa, u_shadow_v)) / dot(pa, l), gb = vec2(dot(pb, u_shadow_u), dot(pb, u_shadow_v)) / dot(pb, l);

    return stadiumCoverage(ga, gb, r / sqrt(d2 - r * r), u_light_radius);
}

float keyShadow(vec3 p, vec3 l, int self) {
    vec3 q = vec3(dot(p, u_shadow_u), dot(p, u_shadow_v), dot(p, l)); float visibility = 1.0;

    ivec2 range = u_shadow > 0.0 ? cellRange(u_shadow_cells, vec3(q.xy, 0.0), u_shadow_origin, u_shadow_cell, u_shadow_dims) : ivec2(0);

    for (int i = 0; i < range.y && visibility > 1e-3; ++i) {
        int k = texelFetch(u_shadow_items, range.x + i).r; vec4 a = texelFetch(u_occluders, 2 * k), b = texelFetch(u_occluders, 2 * k + 1);

        if (max(dot(a.xyz, l), dot(b.xyz, l)) + a.w <= q.z) break;

        if (k == self) continue;

        visibility *= 1.0 - capsuleShadow(p, l, a.xyz, b.xyz, a.w);
    }

    return mix(1.0, visibility, u_shadow);
}

vec3 environment(float t) {
    return u_ambient * mix(vec3(1.0), mix(vec3(0.06, 0.08, 0.12), vec3(1.00, 0.99, 0.97), t), u_hemi_intensity);
}

vec2 environmentBrdf(float nv, float roughness) {
    vec4 r = roughness * vec4(-1.0, -0.0275, -0.572, 0.022) + vec4(1.0, 0.0425, 1.04, -0.04);

    float a = min(r.x * r.x, exp2(-9.28 * nv)) * r.x + r.y;

    return vec2(-1.04, 1.04) * a + r.zw;
}

float fogFactor(float view_depth) {
    return clamp((view_depth - u_fog_start) / max(u_fog_end - u_fog_start, 1e-4), 0.0, 1.0) * u_fog_strength;
}

float curvatureVariance(float view_depth, float radius, float nv) {
    float pixel = 2.0 * (view_depth * -u_proj[2][3] + u_proj[3][3]) / (u_proj[1][1] * u_viewport.y), k = pixel / radius;

    return k * k * (1.0 + 1.0 / max(nv * nv, 1e-4));
}

vec3 shade(vec3 p, vec3 n, vec3 v, vec3 base_color, float view_depth, int self, float normal_variance) {
    vec3 l = normalize(u_light_dir), up = normalize(u_cam_up), h = normalize(l + v); float nv = clamp(dot(n, v), 1e-4, 1.0);

    float a2 = min(pow(max(u_roughness, 0.032), 4.0) + min(0.31831 * normal_variance, 0.18), 1.0), a = sqrt(a2), roughness = sqrt(a);

    float nl = dot(n, l), f0 = 0.08 * u_specular;

    float ao = u_receive != 0 ? ambientOcclusion(p, n, self) : 1.0, shadow = u_receive != 0 && nl > 0.0 ? keyShadow(p, l, self) : 1.0;

    vec2 env_brdf = environmentBrdf(nv, roughness); float env_spec = f0 * env_brdf.x + env_brdf.y;

    float spec_ao = clamp(pow(nv + ao, exp2(-16.0 * a - 1.0)) - 1.0 + ao, 0.0, 1.0); vec3 r = reflect(-v, n);

    vec3 color = environment(0.5 + 0.5 * dot(n, up)) * base_color * (1.0 - env_spec) * ao;

    color += environment(smoothstep(-a - 0.05, a + 0.05, dot(r, up))) * env_spec * spec_ao;

    if (nl > 0.0) {
        float nh = max(dot(n, h), 0.0), fresnel = f0 + (1.0 - f0) * pow(1.0 - max(dot(v, h), 0.0), 5.0);

        float aw2 = a2 + 0.25 * u_light_radius * u_light_radius, denom = nh * nh * (aw2 - 1.0) + 1.0, ndf = aw2 / (PI * denom * denom);

        float vis = 0.5 / (nl * sqrt(nv * nv * (1.0 - a2) + a2) + nv * sqrt(nl * nl * (1.0 - a2) + a2));

        color += u_key * shadow * nl * (base_color * (1.0 - fresnel) + vec3(PI * ndf * vis * fresnel));
    }

    color = toneMap(color);

    return u_fog_alpha != 0 ? color : mix(color, toLinear(u_fog_color), fogFactor(view_depth));
}

float fogKeep(float view_depth) {
    return u_fog_alpha != 0 ? 1.0 - fogFactor(view_depth) : 1.0;
}
)";

/// Casts the view ray through a window position given in pixels, from the near plane, for perspective and orthographic projections.
static const char* const kRayGlsl = R"(
uniform mat4 u_inv_view_proj;

void viewRay(vec2 pixel, out vec3 ro, out vec3 rd) {
    vec2 ndc = pixel / u_viewport * 2.0 - 1.0;

    vec4 near_pos = u_inv_view_proj * vec4(ndc, -1.0, 1.0), far_pos = u_inv_view_proj * vec4(ndc, 1.0, 1.0);

    ro = near_pos.xyz / near_pos.w; rd = normalize(far_pos.xyz / far_pos.w - ro);
}
)";

/// Identifies the occluder of the drawn atom or bond instance, which must not occlude or shadow itself, or -1 for other surfaces.
static const char* const kInstanceGlsl = R"(
uniform int u_instance_base;

int selfIndex() {
    return u_instance_base < 0 ? -1 : u_instance_base + gl_InstanceID;
}
)";

/// Transforms instanced mesh vertices to clip space and forwards world position, normal, bond coordinate, and view depth.
static const char* const kMeshVertex = R"(
layout(location = 0) in vec3 i_position;
layout(location = 1) in vec3   i_normal;
layout(location = 2) in mat4    i_model;
layout(location = 6) in vec3  i_color_a;
layout(location = 7) in vec3  i_color_b;

uniform mat4 u_view;
uniform mat4 u_proj;

out vec3        v_position;
out vec3          v_normal;
flat out vec3    v_color_a;
flat out vec3    v_color_b;
out float         v_bond_t;
out float     v_view_depth;
flat out int        v_self;

void main() {
    vec4 world_pos = i_model * vec4(i_position, 1.0), view_pos = u_view * world_pos;

    v_self = selfIndex();

    v_position = world_pos.xyz; v_normal = mat3(i_model) * i_normal; v_color_a = i_color_a; v_color_b = i_color_b;

    v_bond_t = clamp(i_position.y * 0.5 + 0.5, 0.0, 1.0); v_view_depth = -view_pos.z;

    gl_Position = u_proj * view_pos;
}
)";

/// Shades mesh fragments two-sided with grazing-angle opacity, writing either blended color or weighted-blended OIT terms.
static const char* const kMeshFragment = R"(
in vec3        v_position;
in vec3          v_normal;
flat in vec3    v_color_a;
flat in vec3    v_color_b;
in float         v_bond_t;
in float     v_view_depth;
flat in int        v_self;

uniform float      u_alpha;
uniform float u_edge_alpha;
uniform float  u_oit_depth;
uniform float  u_lobe_sign;

#ifdef OIT
layout(location = 0) out vec4     o_accum;
layout(location = 1) out vec4    o_reveal;
layout(location = 2) out vec4 o_thickness;
#else
out vec4 o_color;
#endif

void main() {
    vec3 n = normalize(v_normal); if (!gl_FrontFacing) n = -n;

    vec3 v = viewVector(v_position); float variance = dot(dFdx(n), dFdx(n)) + dot(dFdy(n), dFdy(n));

    vec3 color = shade(v_position, n, v, bondColor(v_color_a, v_color_b, v_bond_t), v_view_depth, v_self, variance);

    float alpha = (u_alpha + (1.0 - u_alpha) * u_edge_alpha * pow(1.0 - min(abs(dot(n, v)), 1.0), 3.0)) * fogKeep(v_view_depth);

#ifdef OIT
    float a = min(alpha, 0.999), w = a * clamp(pow(u_oit_depth / max(v_view_depth, 1e-3), 4.0), 1e-2, 1e2);

    o_accum = vec4(color * w, w); o_reveal = vec4(-log(1.0 - a));

    float side = gl_FrontFacing ? 1.0 : -1.0, dist = u_ortho > 0.5 ? v_view_depth : length(v_position - u_camera);

    vec2 entry = vec2(-side * dist, side);

    o_thickness = u_lobe_sign > 0.0 ? vec4(entry, 0.0, 0.0) : vec4(0.0, 0.0, entry);
#else
    o_color = vec4(color * alpha, alpha);
#endif
}
)";

/// Transforms the bounding box of a sphere or cylinder instance and forwards its center, half axis, radius, and colors.
static const char* const kImpostorVertex = R"(
layout(location = 0) in vec3 i_position;
layout(location = 2) in mat4    i_model;
layout(location = 6) in vec3  i_color_a;
layout(location = 7) in vec3  i_color_b;

uniform mat4 u_view;
uniform mat4 u_proj;

out vec3       v_position;
flat out vec3    v_center;
flat out vec3      v_axis;
flat out float   v_radius;
flat out vec3   v_color_a;
flat out vec3   v_color_b;
flat out int       v_self;

void main() {
    vec4 world_pos = i_model * vec4(i_position, 1.0);

    v_self = selfIndex();

    v_position = world_pos.xyz; v_center = i_model[3].xyz; v_axis = i_model[1].xyz; v_radius = length(i_model[0].xyz);

    v_color_a = i_color_a; v_color_b = i_color_b;

    gl_Position = u_proj * u_view * world_pos;
}
)";

/// Intersects the view ray with an exact sphere or capped cylinder per sample, or per pixel with a sample-quantized edge coverage.
static const char* const kImpostorFragment = R"(
in vec3       v_position;
flat in vec3    v_center;
flat in vec3      v_axis;
flat in float   v_radius;
flat in vec3   v_color_a;
flat in vec3   v_color_b;
flat in int       v_self;

uniform float u_coverage_steps;

#ifdef SAMPLE_SHADING
out vec2 o_surface;
#else
out vec4 o_color;
#endif

float edgeCoverage(float d) {
#ifdef SAMPLE_SHADING
    return d >= 0.0 ? 1.0 : 0.0;
#else
    return clamp(d / max(fwidth(d), 1e-6) + 0.5, 0.0, 1.0);
#endif
}

bool castSphere(vec3 ro, vec3 rd, out vec3 hit, out vec3 n, out float coverage) {
    vec3 oc = ro - v_center; float b = dot(oc, rd), perp = length(oc - b * rd);

    coverage = edgeCoverage(v_radius - perp);

    hit = ro + rd * (-b - sqrt(max(v_radius * v_radius - perp * perp, 0.0))); n = normalize(hit - v_center);

    return coverage > 0.0;
}

bool castCylinder(vec3 ro, vec3 rd, out vec3 hit, out vec3 n, out float coverage, out float t_axis) {
    vec3 ba = 2.0 * v_axis, pa = v_center - v_axis, oc = ro - pa, cr = cross(rd, ba);

    float baba = dot(ba, ba), bard = dot(ba, rd), baoc = dot(ba, oc), ocrd = dot(oc, rd), crl = length(cr);

    float k2 = baba - bard * bard, k1 = baba * ocrd - baoc * bard, k0 = baba * dot(oc, oc) - baoc * baoc - v_radius * v_radius * baba;

    float dist = crl > 1e-4 * sqrt(baba) ? abs(dot(oc, cr)) / crl : length(oc - ba * (baoc / baba)), h = k1 * k1 - k2 * k0;

    coverage = edgeCoverage(v_radius - dist);

    if (k2 < 1e-6 * baba) {
        float y = bard > 0.0 ? 0.0 : baba;

        hit = ro + rd * ((y - baoc) / bard); n = ba * (bard > 0.0 ? -1.0 : 1.0) / sqrt(baba); t_axis = y / baba;

        return dist <= v_radius;
    }

    if (h >= 0.0) {
        h = sqrt(h); float t = (-k1 - h) / k2, y = baoc + t * bard;

        if (y > 0.0 && y < baba) {
            hit = ro + rd * t; n = normalize(oc + t * rd - ba * (y / baba)); t_axis = y / baba; return true;
        }

        float yc = y < 0.0 ? 0.0 : baba, tc = (yc - baoc) / bard;

        hit = ro + rd * tc; n = ba * sign(y) / sqrt(baba); t_axis = yc / baba; coverage = 1.0;

        return abs(k1 + k2 * tc) < h;
    }

    float s = (baoc - bard * ocrd) / k2, t = (bard * baoc - baba * ocrd) / k2;

    vec3 q = pa + ba * s, radial = normalize(ro + rd * t - q);

    hit = q + radial * v_radius; n = radial; t_axis = s;

    return coverage > 0.0 && s >= 0.0 && s <= 1.0;
}

void main() {
#ifdef SAMPLE_SHADING
    vec3 ro, rd; viewRay(floor(gl_FragCoord.xy) + gl_SamplePosition, ro, rd);
#else
    vec3 rd = u_ortho > 0.5 ? u_forward : normalize(v_position - u_camera), ro = v_position - rd * dot(v_position - u_camera, rd);
#endif

    vec3 hit, n; float coverage, t_axis = 0.0;

#ifdef CYLINDER
    bool found = castCylinder(ro, rd, hit, n, coverage, t_axis);
#else
    bool found = castSphere(ro, rd, hit, n, coverage);
#endif

    if (!found) discard;

    vec4 view_pos = u_view * vec4(hit, 1.0), clip = u_proj * view_pos;

    gl_FragDepth = clamp(clip.z / clip.w * 0.5 + 0.5, 0.0, 1.0);

#ifdef SAMPLE_SHADING
    o_surface = vec2(dot(hit - ro, rd), float(v_self + 1));
#else
    float variance = curvatureVariance(-view_pos.z, v_radius, dot(n, -rd));

    vec3 color = shade(hit, n, -rd, bondColor(v_color_a, v_color_b, t_axis), -view_pos.z, v_self, variance);

    o_color = vec4(color, round(coverage * u_coverage_steps) / u_coverage_steps);
#endif
}
)";

/// Lights the nearest atom or bond surface stored per sample, rebuilding its hit point, normal, and color from the instance geometry.
static const char* const kDeferredFragment = R"(
uniform sampler2DMS     u_surface;
uniform samplerBuffer u_instances;

out vec4 o_color;

#ifndef SAMPLE_SHADING
void main() {
    discard;
}
#else
void main() {
    vec2 g = texelFetch(u_surface, ivec2(gl_FragCoord.xy), gl_SampleID).xy; if (g.y == 0.0) discard;

    vec3 ro, rd; viewRay(floor(gl_FragCoord.xy) + gl_SamplePosition, ro, rd); vec3 hit = ro + rd * g.x;

    int id = int(g.y) - 1; vec4 center = texelFetch(u_instances, 4 * id), axis = texelFetch(u_instances, 4 * id + 1);

    vec3 d = hit - center.xyz, n = normalize(d); float t_axis = 0.0;

    if (axis.w > 0.5) {
        float len = length(axis.xyz), y = clamp(dot(d, axis.xyz) / (len * len), -1.0, 1.0); vec3 radial = d - axis.xyz * y;

        n = (1.0 - abs(y)) * len < center.w - length(radial) ? axis.xyz * (sign(y) / len) : normalize(radial); t_axis = 0.5 * y + 0.5;
    }

    vec3 base = bondColor(texelFetch(u_instances, 4 * id + 2).rgb, texelFetch(u_instances, 4 * id + 3).rgb, t_axis);

    float depth = -(u_view * vec4(hit, 1.0)).z, keep = fogKeep(depth);

    o_color = vec4(shade(hit, n, -rd, base, depth, id, curvatureVariance(depth, center.w, dot(n, -rd))) * keep, keep);
}
#endif
)";

/// Paints the selection halo in a flat uniform color, converted to linear for the sRGB framebuffer.
static const char* const kOutlineFragment = R"(
uniform vec3 u_outline_color;

out vec4 o_color;

void main() {
    o_color = vec4(toLinear(u_outline_color), 1.0);
}
)";

/// Emits one oversized triangle covering the viewport for full-screen post-processing passes.
static const char* const kFullscreenVertex = R"(
void main() {
    vec2 p = vec2(float((gl_VertexID << 1) & 2), float(gl_VertexID & 2));

    gl_Position = vec4(p * 2.0 - 1.0, 0.0, 1.0);
}
)";

/// Reconstructs view-space positions from the multisampled scene depth for full-screen passes.
static const char* const kDepthGlsl = R"(
uniform sampler2DMS u_depth;
uniform mat4     u_inv_proj;

vec3 viewPos(ivec2 p, int s) {
    ivec2 size = textureSize(u_depth), q = clamp(p, ivec2(0), size - 1);

    vec4 v = u_inv_proj * vec4((vec2(q) + 0.5) / vec2(size) * 2.0 - 1.0, texelFetch(u_depth, q, s).r * 2.0 - 1.0, 1.0);

    return v.xyz / v.w;
}
)";

/// Darkens anti-aliased depth-discontinuity contours, fading them with depth cueing, and covers the faded background they darken.
static const char* const kContourFragment = R"(
uniform int        u_samples;
uniform int        u_edge_px;
uniform float     u_edge_gap;
uniform float      u_outline;
uniform float    u_fog_start;
uniform float      u_fog_end;
uniform float u_fog_strength;

out vec4 o_color;

void main() {
    ivec2 p = ivec2(gl_FragCoord.xy), dx = ivec2(u_edge_px, 0), dy = ivec2(0, u_edge_px); float sum = 0.0, depth = 0.0;

    for (int s = 0; s < u_samples; ++s) {
        if (texelFetch(u_depth, p, s).r >= 1.0) continue;

        float z = viewPos(p, s).z; depth = max(depth, -z);

        float gap = max(max(z - viewPos(p + dx, s).z, z - viewPos(p - dx, s).z), max(z - viewPos(p + dy, s).z, z - viewPos(p - dy, s).z));

        sum += smoothstep(0.5, 1.0, gap / u_edge_gap);
    }

    float fog_t = clamp((depth - u_fog_start) / max(u_fog_end - u_fog_start, 1e-4), 0.0, 1.0) * u_fog_strength;

    float ink = u_outline * (1.0 - fog_t) * sum / float(u_samples);

    o_color = vec4(vec3(1.0 - ink), ink);
}
)";

/// Averages the linear samples of the sRGB scene, optionally un-premultiplying transparent exports, and encodes the result as sRGB.
static const char* const kResolveFragment = R"(
uniform sampler2DMS u_color;
uniform int       u_samples;
uniform int      u_straight;

out vec4 o_color;

void main() {
    ivec2 p = ivec2(gl_FragCoord.xy); vec4 sum = vec4(0.0);

    for (int s = 0; s < u_samples; ++s) sum += texelFetch(u_color, p, s);

    sum /= float(u_samples);

    if (u_straight != 0 && sum.a > 0.0) sum.rgb /= sum.a;

    o_color = vec4(toSrgb(sum.rgb), sum.a);
}
)";

/// Resolves weighted-blended OIT surfaces per sample over the scene with Beer-Lambert absorption, taking the mean transmission as alpha.
static const char* const kOitResolveFragment = R"(
uniform sampler2DMS     u_accum;
uniform sampler2DMS    u_reveal;
uniform sampler2DMS u_thickness;
uniform int           u_samples;
uniform float           u_ortho;
uniform vec3       u_absorb_pos;
uniform vec3       u_absorb_neg;

layout(location = 0, index = 0) out vec4  o_color;
layout(location = 0, index = 1) out vec4 o_factor;

void main() {
    ivec2 p = ivec2(gl_FragCoord.xy); vec3 color = vec3(0.0), transmit = vec3(0.0);

    for (int s = 0; s < u_samples; ++s) {
        vec4 accum = texelFetch(u_accum, p, s), th = texelFetch(u_thickness, p, s); float c = 1.0 - exp(-texelFetch(u_reveal, p, s).r);

        vec3 q = viewPos(p, s); float exit = texelFetch(u_depth, p, s).r < 1.0 ? (u_ortho > 0.5 ? -q.z : length(q)) : 0.0;

        vec3 tau = u_absorb_pos * max(th.x + th.y * exit, 0.0) + u_absorb_neg * max(th.z + th.w * exit, 0.0);

        color += accum.rgb / max(accum.a, 1e-5) * c; transmit += (1.0 - c) * exp(-tau);
    }

    vec3 factor = 1.0 - transmit / float(u_samples); o_factor = vec4(factor, 0.0);

    o_color = vec4(color / float(u_samples), dot(factor, vec3(1.0 / 3.0)));
}
)";

/// Depth gap in angstrom at which a nearer surface is fully outlined against the geometry behind it.
static constexpr float kEdgeGap = 0.5f;

/// Sphere subdivisions and cylinder sectors of the selection halos and placement preview next to exact ray-cast atoms and bonds.
static constexpr int kOverlaySubdivisions = 3, kOverlaySectors = 32;

/// Most atoms and bonds ray-cast at once, whose indices the float surface target stores exactly up to the 24-bit significand.
static constexpr size_t kMaxRayCastInstances = size_t(1) << 24;

/// Largest number of cells along one axis of an occluder grid, beyond which its cells grow to bound memory and build time.
static constexpr int kMaxGridCells = 128;

/// Stores camera-projected view depth and instance transform data for individual atom selection outlines.
struct SelectedOutline {
    float depth = 0.0f; InstanceData mask; InstanceData outline;
};

/// Selects per-sample ray casting of impostors with ARB_sample_shading or OpenGL 4.0, otherwise per-pixel alpha-to-coverage.
static std::string impostorDefines(bool cylinder) {
    const std::string kind = cylinder ? "#define CYLINDER\n" : "";

    if (GLAD_GL_ARB_sample_shading) return "#extension GL_ARB_sample_shading : require\n#define SAMPLE_SHADING\n" + kind;

    return GLAD_GL_VERSION_4_0 ? "#define SAMPLE_SHADING\n" + kind : kind;
}

/// Converts an sRGB-encoded color to linear radiance with the exact piecewise transfer curve.
static vec3 srgbToLinear(const vec3& c) {
    const auto channel = [](float x) { return x <= 0.04045f ? x / 12.92f : std::pow((x + 0.055f) / 1.055f, 2.4f); };

    return vec3(channel(c.x), channel(c.y), channel(c.z));
}

/// Returns one Cartesian component of a vector by axis index.
static float axis(const vec3& v, int k) {
    return k == 0 ? v.x : k == 1 ? v.y : v.z;
}

/// Converts an instance transform into its occluder, reading the radius from the first column and a cylinder half axis from the second.
static Occluder occluderOf(const InstanceData& inst, bool capsule) {
    const mat4& m = inst.model; const vec3 c(m.at(0, 3), m.at(1, 3), m.at(2, 3));

    const vec3 half = capsule ? vec3(m.at(0, 1), m.at(1, 1), m.at(2, 1)) : vec3(0.0f);

    return { c - half, c + half, length(vec3(m.at(0, 0), m.at(1, 0), m.at(2, 0))) };
}

/// Shortens a bond capsule to the part outside the atom spheres its ends lie in, which alone can occlude other surfaces.
static void trimBond(Occluder& bond, const std::vector<Occluder>& atoms, const std::vector<int>& near) {
    const vec3 d = bond.b - bond.a; const float len = length(d);

    if (len <= 0.0f) return;

    const vec3 u = d / len; float t0 = 0.0f, t1 = len;

    for (int k : near) {
        const vec3 m = bond.a - atoms[k].a; const float bq = dot(m, u), disc = bq * bq - dot(m, m) + atoms[k].radius * atoms[k].radius;

        if (disc <= 0.0f) continue;

        const float enter = -bq - std::sqrt(disc), exit = -bq + std::sqrt(disc);

        if (enter <= t0 && exit > t0) t0 = exit;

        if (exit >= t1 && enter < t1) t1 = enter;
    }

    if (t1 <= t0) bond.radius = -1.0f;

    else {
        bond.b = bond.a + u * t1; bond.a = bond.a + u * t0;
    }
}

/// Builds the occluders of all atoms and, when drawn, of all bonds trimmed to their parts outside the atoms they join.
static std::vector<Occluder> buildOccluders(const Geometry& geom, bool bonds) {
    std::vector<Occluder> prims; std::vector<vec3> lo, hi; OccluderGrid atoms; std::vector<int> near;

    for (const InstanceData& inst : geom.atomInstances()) {
        const Occluder atom = occluderOf(inst, false); prims.push_back(atom);

        lo.push_back(atom.a - vec3(atom.radius)); hi.push_back(atom.a + vec3(atom.radius));
    }

    if (!bonds) return prims;

    atoms.build(lo, hi, 1.0f); const std::vector<Occluder> spheres = prims;

    for (const InstanceData& inst : geom.bondInstances()) {
        Occluder bond = occluderOf(inst, true); near.clear();

        for (const vec3& end : { bond.a, bond.b }) {
            const auto [offset, count] = atoms.range(end);

            near.insert(near.end(), atoms.items.begin() + offset, atoms.items.begin() + offset + count);
        }

        trimBond(bond, spheres, near); prims.push_back(bond);
    }

    return prims;
}

/// Builds an orthonormal basis of the plane perpendicular to the key light direction, spanning the light-space shadow grid.
static void lightBasis(const vec3& l, vec3& u, vec3& v) {
    u = normalize(cross(l, std::abs(l.y) < 0.9f ? vec3(0.0f, 1.0f, 0.0f) : vec3(1.0f, 0.0f, 0.0f))); v = cross(l, u);
}

/// Bins each occluder, highest first, into the light-space columns of receivers it can shade: its extent widened by the penumbra below it.
static void buildShadowGrid(OccluderGrid& grid, const std::vector<Occluder>& occluders, const vec3& l, float slope, float floor) {
    std::vector<vec3> lo, hi; std::vector<float> top; std::vector<int> order(occluders.size()); vec3 u, v; float mean = 0.0f;

    lightBasis(l, u, v);

    for (const Occluder& o : occluders) {
        const vec3 c = o.center(); const float e = o.extent(), reach = e + (dot(c, l) + e - floor) * slope + 1e-3f;

        const vec3 q(dot(c, u), dot(c, v), 0.0f), half = o.radius > 0.0f ? vec3(reach, reach, 0.0f) : vec3(-1.0f);

        lo.push_back(q - half); hi.push_back(q + half); top.push_back(std::max(dot(o.a, l), dot(o.b, l)) + o.radius); mean += reach;
    }

    for (size_t i = 0; i < order.size(); ++i) order[i] = static_cast<int>(i);

    std::sort(order.begin(), order.end(), [&](int i, int j) { return top[i] > top[j]; });

    grid.build(lo, hi, std::max(0.5f, 0.25f * mean / std::max<float>(1.0f, static_cast<float>(occluders.size()))), order);
}

/// Uploads data into a buffer texture of the given texel format, allocating the buffer and texture on first use.
static void uploadBufferTexture(unsigned int& buffer, unsigned int& texture, unsigned int format, const void* data, size_t bytes) {
    if (!buffer) glGenBuffers(1, &buffer);

    if (!texture) glGenTextures(1, &texture);

    glBindBuffer(GL_TEXTURE_BUFFER, buffer);

    glBufferData(GL_TEXTURE_BUFFER, std::max<size_t>(bytes, 16), bytes ? data : nullptr, GL_STATIC_DRAW);

    glBindTexture(GL_TEXTURE_BUFFER, texture); glTexBuffer(GL_TEXTURE_BUFFER, format, buffer); glBindBuffer(GL_TEXTURE_BUFFER, 0);
}

/// Uploads the cell ranges and item lists of an occluder grid into a pair of integer buffer textures.
static void uploadGrid(const OccluderGrid& grid, unsigned int* buffers, unsigned int* textures) {
    uploadBufferTexture(buffers[0], textures[0], GL_RG32I, grid.cells.data(), grid.cells.size() * sizeof(int));
    uploadBufferTexture(buffers[1], textures[1], GL_R32I,  grid.items.data(), grid.items.size() * sizeof(int));
}

/// Uploads the origin, cell size, and cell counts of an occluder grid to the uniforms with the given prefix.
static void setGrid(const Shader& shader, const std::string& prefix, const OccluderGrid& grid) {
    shader.set(prefix + "_origin", grid.origin); shader.set(prefix + "_cell", grid.cell);

    shader.set(prefix + "_dims", grid.dims[0], grid.dims[1], grid.dims[2]);
}

/// Evaluates the unit direction toward the camera-relative key light.
static vec3 keyLightDirection(const ViewerState& state) {
    const OrbitCamera& cam = state.camera; const vec3 offset = state.lighting.offset;

    return normalize((-1.0f - offset.z) * cam.getForward() + offset.x * cam.getRight() + offset.y * cam.getUp());
}

/// Returns the tangent of the angular radius of the key light disk, which sets the penumbra widening per unit distance.
static float lightSlope(const LightingSettings& light) {
    return std::tan(radians(std::max(light.softness, 0.01f)));
}

/// Finds the lowest height along the light of any shadow receiver, the occluders and the shown orbital grid, that bounds all penumbrae.
static float shadowFloor(const ViewerState& state, const std::vector<Occluder>& occluders, const vec3& l) {
    float floor = std::numeric_limits<float>::max(); const CubeData& cube = state.cube;

    for (const Occluder& o : occluders) floor = std::min(floor, dot(o.center(), l) - o.extent());

    if (!state.show_orbital || cube.empty()) return floor;

    for (int k = 0; k < 8; ++k) {
        floor = std::min(floor, dot(cube.gridPos(k & 1 ? cube.nx - 1 : 0, k & 2 ? cube.ny - 1 : 0, k & 4 ? cube.nz - 1 : 0), l));
    }

    return floor;
}

/// Assembles a GLSL 3.30 core shader, or 4.00 for sample shading without its extension, from defines, shared libraries, and a body.
static std::string glsl(const std::string& defines, std::initializer_list<const char*> parts) {
    const bool core_samples = !GLAD_GL_ARB_sample_shading && defines.find("SAMPLE_SHADING") != std::string::npos;

    std::string source = (core_samples ? "#version 400 core\n" : "#version 330 core\n") + defines;

    for (const char* part : parts) source += part;

    return source;
}

/// Assembles a lit geometry fragment shader that sums light in linear radiance from the shared color and lighting libraries.
static std::string litFragment(const std::string& defines, const char* body) {
    return glsl(defines, { kColorGlsl, kLightingGlsl, kRayGlsl, body });
}

/// Allocates a multisampled texture of the given internal format with fixed sample locations.
static unsigned int createMultisampleTexture(unsigned int format, int samples, int width, int height) {
    unsigned int tex = 0; glGenTextures(1, &tex); glBindTexture(GL_TEXTURE_2D_MULTISAMPLE, tex);

    glTexImage2DMultisample(GL_TEXTURE_2D_MULTISAMPLE, samples, format, width, height, GL_TRUE);

    return tex;
}

/// Allocates a single-sample, nearest-filtered, edge-clamped 2D texture of the given format.
static unsigned int createTexture(unsigned int format, unsigned int layout, int width, int height) {
    unsigned int tex = 0; glGenTextures(1, &tex); glBindTexture(GL_TEXTURE_2D, tex);

    glTexImage2D(GL_TEXTURE_2D, 0, format, width, height, 0, layout, GL_UNSIGNED_BYTE, nullptr);

    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);

    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);

    return tex;
}

/// Creates a framebuffer from color textures and an optional depth-stencil texture and reports its completeness.
static bool buildFramebuffer(unsigned int& fbo, unsigned int target, const unsigned int* colors, int count, unsigned int depth) {
    const unsigned int buffers[3] = { GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1, GL_COLOR_ATTACHMENT2 };

    glGenFramebuffers(1, &fbo); glBindFramebuffer(GL_FRAMEBUFFER, fbo);

    for (int i = 0; i < count; ++i) glFramebufferTexture2D(GL_FRAMEBUFFER, buffers[i], target, colors[i], 0);

    if (depth) glFramebufferTexture2D(GL_FRAMEBUFFER, GL_DEPTH_STENCIL_ATTACHMENT, target, depth, 0);

    glDrawBuffers(count, buffers);

    return glCheckFramebufferStatus(GL_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE;
}

/// Deletes a framebuffer handle if allocated and zeroes it.
static void deleteFramebuffer(unsigned int& fbo) {
    if (fbo) glDeleteFramebuffers(1, &fbo);

    fbo = 0;
}

/// Deletes a texture handle if allocated and zeroes it.
static void deleteTexture(unsigned int& tex) {
    if (tex) glDeleteTextures(1, &tex);

    tex = 0;
}

/// Discards pending OpenGL errors so that a following allocation can be checked for out-of-memory failures.
static void clearErrors() {
    for (int i = 0; i < 16 && glGetError() != GL_NO_ERROR; ++i) {}
}

/// Evaluates the view-depth range of the atoms along the line of sight over which depth cueing fades toward the fog color.
static void fogRange(const ViewerState& state, float& start, float& end) {
    start = state.camera.distance * 0.8f; end = state.camera.distance * 1.4f;

    const Geometry* geom = state.trajectory.currentGeometry();

    if (!geom || geom->getAtoms().empty()) return;

    vec3 eye = state.camera.getEye(), f = state.camera.getForward();

    float min_d = std::numeric_limits<float>::max(), max_d = -std::numeric_limits<float>::max();

    for (const auto& atom : geom->getAtoms()) {
        float d = dot(atom.position - eye, f); min_d = std::min(min_d, d); max_d = std::max(max_d, d);
    }

    start = std::max(0.05f, min_d); end = std::max(start + 1.5f, max_d);
}

/// Decides whether atoms and bonds are ray-cast, which the mesh geometries and the wireframe style replace by tessellated meshes.
static bool useImpostors(const ViewerState& state) {
    return state.geometry == AtomGeometry::RayCast && state.style != ViewStyle::Wireframe;
}

/// Restores the polygon rasterization mode of the active display style after a filled pass.
static void restorePolygonMode(const ViewerState& state) {
    glPolygonMode(GL_FRONT_AND_BACK, state.style == ViewStyle::Wireframe ? GL_LINE : GL_FILL);
}

/// Bins occluder boxes in the given order, skipping empty ones, into cells of at least the given size, enlarged to bound their count.
void OccluderGrid::build(const std::vector<vec3>& lo, const std::vector<vec3>& hi, float min_cell, const std::vector<int>& order) {
    vec3 lower(std::numeric_limits<float>::max()), upper(-std::numeric_limits<float>::max());

    cells.clear(); items.clear(); dims[0] = dims[1] = dims[2] = 0;

    for (size_t i = 0; i < lo.size(); ++i) if (lo[i].x <= hi[i].x) {
        lower = vec3(std::min(lower.x, lo[i].x), std::min(lower.y, lo[i].y), std::min(lower.z, lo[i].z));
        upper = vec3(std::max(upper.x, hi[i].x), std::max(upper.y, hi[i].y), std::max(upper.z, hi[i].z));
    }

    if (lower.x > upper.x) return;

    const vec3 span = upper - lower; origin = lower; cell = std::max(min_cell, std::max({ span.x, span.y, span.z }) / (kMaxGridCells - 1));

    for (int k = 0; k < 3; ++k) dims[k] = static_cast<int>(axis(span, k) / cell) + 1;

    cells.assign(2 * static_cast<size_t>(dims[0]) * dims[1] * dims[2], 0);

    const auto index = [&](const vec3& p, int k) {
        return std::clamp(static_cast<int>(std::floor((axis(p, k) - axis(origin, k)) / cell)), 0, dims[k] - 1);
    };

    for (int pass = 0; pass < 2; ++pass) {
        for (size_t j = 0; j < lo.size(); ++j) if (const size_t i = order.empty() ? j : order[j]; lo[i].x <= hi[i].x) {
            for (int z = index(lo[i], 2); z <= index(hi[i], 2); ++z) for (int y = index(lo[i], 1); y <= index(hi[i], 1); ++y) {
                for (int x = index(lo[i], 0); x <= index(hi[i], 0); ++x) {
                    int* c = &cells[2 * ((static_cast<size_t>(z) * dims[1] + y) * dims[0] + x)];

                    if (pass == 0) ++c[1]; else items[c[0] + c[1]++] = static_cast<int>(i);
                }
            }
        }

        for (size_t c = 0; pass == 0 && c < cells.size(); c += 2) {
            cells[c] = static_cast<int>(items.size()); items.resize(items.size() + cells[c + 1]); cells[c + 1] = 0;
        }
    }
}

/// Returns the (offset, count) pair of the cell containing a point, which is empty outside the grid.
std::pair<int, int> OccluderGrid::range(const vec3& p) const {
    int c[3];

    for (int k = 0; k < 3; ++k) {
        c[k] = static_cast<int>(std::floor((axis(p, k) - axis(origin, k)) / cell));

        if (c[k] < 0 || c[k] >= dims[k]) return { 0, 0 };
    }

    const size_t i = 2 * ((static_cast<size_t>(c[2]) * dims[1] + c[1]) * dims[0] + c[0]);

    return { cells[i], cells[i + 1] };
}

/// Allocates the multisampled scene and resolve attachments, falling back to one sample if multisampling fails.
bool SceneTarget::init(int target_w, int target_h) {
    deinit();

    if (target_w <= 0 || target_h <= 0) return false;

    GLint max_samples = 1, max_color = 1, max_depth = 1;

    glGetIntegerv(GL_MAX_SAMPLES, &max_samples);

    glGetIntegerv(GL_MAX_COLOR_TEXTURE_SAMPLES, &max_color); glGetIntegerv(GL_MAX_DEPTH_TEXTURE_SAMPLES, &max_depth);

    int count = std::max(1, std::min({ 4, static_cast<int>(max_samples), static_cast<int>(max_color), static_cast<int>(max_depth) }));

    width = target_w; height = target_h;

    if (allocate(count)) return true;

    deinit(); width = target_w; height = target_h;

    if (count > 1 && allocate(1)) return true;

    deinit(); return false;
}

/// Releases all framebuffer and texture handles.
void SceneTarget::deinit() {
    releaseTransparency();

    for (unsigned int* fbo : { &scene_fbo, &surface_fbo, &color_fbo, &resolve_fbo }) deleteFramebuffer(*fbo);

    for (unsigned int* tex : { &color_ms, &depth_ms, &surface_ms, &resolve_tex }) deleteTexture(*tex);

    width = 0; height = 0; samples = 1; oit_failed = false;

    glBindFramebuffer(GL_FRAMEBUFFER, 0);
}

/// Lazily allocates the multisampled accumulation and revealage targets of weighted-blended order-independent transparency.
bool SceneTarget::ensureTransparency() {
    if (oit_fbo) return true;

    if (oit_failed || !scene_fbo) return false;

    clearErrors();

    accum_ms     = createMultisampleTexture(GL_RGBA16F, samples, width, height);
    reveal_ms    = createMultisampleTexture(GL_R16F,    samples, width, height);
    thickness_ms = createMultisampleTexture(GL_RGBA32F, samples, width, height);

    const unsigned int colors[3] = { accum_ms, reveal_ms, thickness_ms };

    bool ok = buildFramebuffer(oit_fbo, GL_TEXTURE_2D_MULTISAMPLE, colors, 3, depth_ms) && glGetError() == GL_NO_ERROR;

    if (!ok) {
        releaseTransparency(); oit_failed = true;
    }

    return ok;
}

/// Releases the order-independent transparency targets.
void SceneTarget::releaseTransparency() {
    deleteFramebuffer(oit_fbo); deleteTexture(accum_ms); deleteTexture(reveal_ms); deleteTexture(thickness_ms);
}

/// Allocates the sRGB scene color, depth, and resolve attachments with the given multisample count.
bool SceneTarget::allocate(int sample_count) {
    clearErrors(); samples = sample_count;

    color_ms    = createMultisampleTexture(GL_SRGB8_ALPHA8,     samples, width, height);
    depth_ms    = createMultisampleTexture(GL_DEPTH24_STENCIL8, samples, width, height);
    surface_ms  = createMultisampleTexture(GL_RG32F,            samples, width, height);

    resolve_tex = createTexture(GL_RGBA8, GL_RGBA, width, height);

    bool ok = buildFramebuffer(surface_fbo, GL_TEXTURE_2D_MULTISAMPLE, &surface_ms, 1, depth_ms);

    ok = ok && buildFramebuffer(scene_fbo, GL_TEXTURE_2D_MULTISAMPLE, &color_ms, 1, depth_ms);

    ok = ok && buildFramebuffer(color_fbo, GL_TEXTURE_2D_MULTISAMPLE, &color_ms, 1, 0);

    ok = ok && buildFramebuffer(resolve_fbo, GL_TEXTURE_2D, &resolve_tex, 1, 0);

    glBindFramebuffer(GL_FRAMEBUFFER, 0);

    return ok && glGetError() == GL_NO_ERROR;
}

/// Compiles all scene and post-processing shaders and builds the primitive meshes.
Renderer::Renderer(int sphere_subdivisions, int cylinder_sectors, bool smooth) :
    mesh_shader       (glsl("", { kInstanceGlsl, kMeshVertex     }), litFragment("",                     kMeshFragment    )),
    oit_shader        (glsl("", { kInstanceGlsl, kMeshVertex     }), litFragment("#define OIT\n",        kMeshFragment    )),
    sphere_shader     (glsl("", { kInstanceGlsl, kImpostorVertex }), litFragment(impostorDefines(false), kImpostorFragment)),
    cylinder_shader   (glsl("", { kInstanceGlsl, kImpostorVertex }), litFragment(impostorDefines(true),  kImpostorFragment)),
    deferred_shader   (glsl("", { kFullscreenVertex              }), litFragment(impostorDefines(false), kDeferredFragment)),

    outline_shader    (glsl("", { kInstanceGlsl, kMeshVertex }), glsl("", { kColorGlsl, kOutlineFragment    })),
    contour_shader    (glsl("", { kFullscreenVertex          }), glsl("", { kDepthGlsl, kContourFragment    })),
    resolve_shader    (glsl("", { kFullscreenVertex          }), glsl("", { kColorGlsl, kResolveFragment    })),
    oit_resolve_shader(glsl("", { kFullscreenVertex          }), glsl("", { kDepthGlsl, kOitResolveFragment })),

sample_shading(GLAD_GL_ARB_sample_shading || GLAD_GL_VERSION_4_0) {
    rebuildMeshes(sphere_subdivisions, cylinder_sectors, smooth);

    glGetIntegerv(GL_MAX_TEXTURE_BUFFER_SIZE, &max_buffer_texels);

    glGenVertexArrays(1, &empty_vao);
}

/// Releases the vertex array of full-screen passes and the occluder buffer textures.
Renderer::~Renderer() {
    if (empty_vao) glDeleteVertexArrays(1, &empty_vao);

    glDeleteBuffers(6, occ_buffers); glDeleteTextures(6, occ_textures);
}

/// Checks whether every shader compiled and linked.
bool Renderer::isValid() const {
    for (const Shader* shader : { &mesh_shader, &oit_shader, &sphere_shader, &cylinder_shader, &outline_shader }) {
        if (!shader->isValid()) return false;
    }

    if (sample_shading && !deferred_shader.isValid()) return false;

    return contour_shader.isValid() && resolve_shader.isValid() && oit_resolve_shader.isValid();
}

/// Rebuilds the tessellated meshes, finely for overlays of ray-cast atoms, and the impostor boxes, invalidating their cached instances.
void Renderer::rebuildMeshes(int sphere_subdivisions, int cylinder_sectors, bool smooth) {
    sphere = Mesh::Icosphere(impostor_mode ? kOverlaySubdivisions : sphere_subdivisions, impostor_mode || smooth);

    cylinder = Mesh::Cylinder(impostor_mode ? kOverlaySectors : cylinder_sectors, impostor_mode || smooth);

    atom_box = Mesh::Box(); bond_box = Mesh::Box();
}

/// Renders the scene with the placement preview into the window target and copies it to the default framebuffer.
void Renderer::drawWindow(const ViewerState& state) {
    const int w = state.width, h = state.height;

    if (w <= 0 || h <= 0) return;

    if ((window_target.width != w || window_target.height != h) && !window_target.init(w, h)) {
        glBindFramebuffer(GL_FRAMEBUFFER, 0); glViewport(0, 0, w, h); glClear(GL_COLOR_BUFFER_BIT); return;
    }

    drawScene(state, window_target, true, 1.0f);

    glBindFramebuffer(GL_READ_FRAMEBUFFER, window_target.resolve_fbo); glBindFramebuffer(GL_DRAW_FRAMEBUFFER, 0);

    glBlitFramebuffer(0, 0, w, h, 0, 0, w, h, GL_COLOR_BUFFER_BIT, GL_NEAREST);

    glBindFramebuffer(GL_FRAMEBUFFER, 0); glViewport(0, 0, w, h);
}

/// Renders the scene into the given target of the given size and binds its resolved color for reading.
bool Renderer::drawOffscreen(const ViewerState& state, SceneTarget& target, int width, int height) {
    if (!target.init(width, height)) return false;

    drawScene(state, target, false, state.height > 0 ? static_cast<float>(height) / static_cast<float>(state.height) : 1.0f);

    glBindFramebuffer(GL_READ_FRAMEBUFFER, target.resolve_fbo);

    return true;
}

/// Executes every scene pass in linear light: geometry, outlines, preview, transparency, selection, and the sRGB resolve.
void Renderer::drawScene(const ViewerState& state, SceneTarget& target, bool interactive, float px_scale) {
    if (useImpostors(state) != impostor_mode) {
        impostor_mode = !impostor_mode;

        rebuildMeshes(state.sphere_subdivisions, state.cylinder_sectors, state.geometry != AtomGeometry::FlatMesh);
    }

    const bool straight = state.background.transparent && !interactive; const vec3 bg = straight ? vec3(0.0f) : state.background.color;

    fade_to_alpha = straight && state.background.fog_matches;

    glBindFramebuffer(GL_FRAMEBUFFER, target.scene_fbo); glViewport(0, 0, target.width, target.height);

    glClearColor(bg.x, bg.y, bg.z, straight ? 0.0f : 1.0f); glStencilMask(0xFF);

    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT | GL_STENCIL_BUFFER_BIT); glEnable(GL_FRAMEBUFFER_SRGB);

    glDisable(GL_STENCIL_TEST); glEnable(GL_DEPTH_TEST); glEnable(GL_CULL_FACE); restorePolygonMode(state);

    updateOcclusion(state); setSceneUniforms(state, target.width, target.height);

    drawMolecule(state, target); drawOpaqueOrbitals(state);

    applyContours(state, target, px_scale);

    if (interactive) drawPlacementPreview(state);

    drawTransparentOrbitals(state, target);

    drawSelectionOutlines(state, target.width, target.height);

    glDisable(GL_FRAMEBUFFER_SRGB); glBindFramebuffer(GL_FRAMEBUFFER, target.resolve_fbo); glDisable(GL_DEPTH_TEST);

    glActiveTexture(GL_TEXTURE0); glBindTexture(GL_TEXTURE_2D_MULTISAMPLE, target.color_ms); resolve_shader.use();

    resolve_shader.set("u_color", 0); resolve_shader.set("u_samples", target.samples); resolve_shader.set("u_straight", straight ? 1 : 0);

    drawFullscreen(); glEnable(GL_DEPTH_TEST);
}

/// Uploads camera, illumination, occlusion, shadow, and fog uniforms shared by all lit shaders and binds the occluder textures.
void Renderer::setSceneUniforms(const ViewerState& state, int view_w, int view_h) const {
    const LightingSettings& light = state.lighting; const OrbitCamera& cam = state.camera; const vec3 l = keyLightDirection(state);

    float fog_start = 0.0f, fog_end = 0.0f; fogRange(state, fog_start, fog_end); vec3 su, sv; lightBasis(l, su, sv);

    const mat4 view = cam.getViewMatrix(), proj = state.getProjMatrix(view_w, view_h), inv_view_proj = inverse(proj * view);

    for (int i = 0; i < 6; ++i) {
        glActiveTexture(GL_TEXTURE2 + i); glBindTexture(GL_TEXTURE_BUFFER, occ_ready || i == 5 ? occ_textures[i] : 0);
    }

    glActiveTexture(GL_TEXTURE0);

    for (const Shader* shader : { &mesh_shader, &oit_shader, &sphere_shader, &cylinder_shader, &deferred_shader }) {
        shader->use(); shader->set("u_instances", 7);

        shader->set("u_inv_view_proj", inv_view_proj); shader->set("u_viewport", static_cast<float>(view_w), static_cast<float>(view_h));

        shader->set("u_view", view); shader->set("u_proj", proj);

        shader->set("u_camera", cam.getEye()); shader->set("u_forward", cam.getForward());

        shader->set("u_ortho", cam.projection == ProjectionMode::Orthographic ? 1.0f : 0.0f);

        shader->set("u_light_dir", l); shader->set("u_cam_up", cam.getUp()); shader->set("u_shadow_u", su); shader->set("u_shadow_v", sv);

        shader->set("u_ambient", light.ambient); shader->set("u_key", light.key); shader->set("u_hemi_intensity", light.hemi);

        shader->set("u_specular", light.specular); shader->set("u_roughness", light.roughness);

        shader->set("u_bond_blend", state.bonds.blend);

        shader->set("u_fog_start", fog_start); shader->set("u_fog_end", fog_end);

        shader->set("u_fog_strength", light.depth_cueing); shader->set("u_fog_color", state.fogColor());

        shader->set("u_fog_alpha", fade_to_alpha && shader != &sphere_shader && shader != &cylinder_shader ? 1 : 0);

        shader->set("u_alpha", 1.0f); shader->set("u_edge_alpha", 0.0f); shader->set("u_oit_depth", cam.distance);

        shader->set("u_occluders", 2); shader->set("u_ao_cells", 3); shader->set("u_ao_items", 4);

        shader->set("u_shadow_cells", 5); shader->set("u_shadow_items", 6);

        setGrid(*shader, "u_ao", ao_grid); setGrid(*shader, "u_shadow", shadow_grid);

        shader->set("u_occlusion", occ_ready ? light.occlusion : 0.0f); shader->set("u_occlusion_radius", light.occlusion_radius);

        shader->set("u_shadow", occ_ready ? light.shadow : 0.0f); shader->set("u_light_radius", lightSlope(light));

        shader->set("u_receive", 1); shader->set("u_instance_base", -1);
    }
}

/// Rebuilds and uploads the occluders and their occlusion and shadow grids whenever their geometry, reach, or light changed.
void Renderer::updateOcclusion(const ViewerState& state) {
    const Geometry* geom = state.trajectory.currentGeometry(); const RenderParams params = state.getRenderParams();

    const LightingSettings& light = state.lighting; const size_t limit = max_buffer_texels > 0 ? max_buffer_texels : INT32_MAX;

    occ_ready = false;

    if (!geom || geom->getAtoms().empty() || state.style == ViewStyle::Wireframe) return;

    geom->prepareInstances(params);

    if (occ_geom != geom || occ_revision != geom->instanceRevision() || occ_bonds != params.show_bonds) {
        occluders = buildOccluders(*geom, params.show_bonds); std::vector<float> data;

        for (const Occluder& o : occluders) data.insert(data.end(), { o.a.x, o.a.y, o.a.z, o.radius, o.b.x, o.b.y, o.b.z, 0.0f });

        uploadBufferTexture(occ_buffers[0], occ_textures[0], GL_RGBA32F, data.data(), data.size() * sizeof(float)); data.clear();

        for (const auto* list : { &geom->atomInstances(), &geom->bondInstances() }) for (const InstanceData& inst : *list) {
            const mat4& m = inst.model; const float bond = list == &geom->bondInstances() ? 1.0f : 0.0f;

            data.insert(data.end(), { m.at(0, 3), m.at(1, 3), m.at(2, 3), length(vec3(m.at(0, 0), m.at(1, 0), m.at(2, 0))) });

            data.insert(data.end(), { m.at(0, 1), m.at(1, 1), m.at(2, 1), bond, inst.color.x, inst.color.y, inst.color.z, 0.0f });

            data.insert(data.end(), { inst.color_end.x, inst.color_end.y, inst.color_end.z, 0.0f });
        }

        uploadBufferTexture(occ_buffers[5], occ_textures[5], GL_RGBA32F, data.data(), data.size() * sizeof(float));

        const size_t texels = data.size() / 4, fit = std::min(limit, 4 * kMaxRayCastInstances);

        if (instances_fit && texels > fit) {
            std::cerr << "\nINSTANCE DATA OF " << texels << " TEXELS EXCEEDS THE RAY-CASTING LIMIT OF " << fit;

            std::cerr << ", SO ATOMS AND BONDS ARE DRAWN AS MESHES" << std::endl;
        }

        instances_fit = texels <= fit;

        occ_geom = geom; occ_revision = geom->instanceRevision(); occ_bonds = params.show_bonds; occ_reach = -1.0f; shadow_softness = -1.0f;

        occ_bond_base = static_cast<int>(geom->atomInstances().size());
    }

    occ_ready = light.occlusion > 0.0f || light.shadow > 0.0f;

    if (!occ_ready) return;

    if (occ_reach != light.occlusion_radius) {
        std::vector<vec3> lo, hi; occ_reach = light.occlusion_radius;

        for (const Occluder& o : occluders) {
            const vec3 half(o.radius > 0.0f ? o.extent() + occ_reach : -1.0f);

            lo.push_back(o.center() - half); hi.push_back(o.center() + half);
        }

        ao_grid.build(lo, hi, 1.0f); uploadGrid(ao_grid, occ_buffers + 1, occ_textures + 1);
    }

    const vec3 l = keyLightDirection(state); const float floor = shadowFloor(state, occluders, l);

    if (l != shadow_light || light.softness != shadow_softness || floor != shadow_floor) {
        shadow_light = l; shadow_softness = light.softness; shadow_floor = floor;

        buildShadowGrid(shadow_grid, occluders, l, lightSlope(light), floor);

        uploadGrid(shadow_grid, occ_buffers + 3, occ_textures + 3);
    }

    const size_t texels = std::max({ 2 * occluders.size(), ao_grid.cells.size() / 2, ao_grid.items.size(), shadow_grid.cells.size() / 2,
                                     shadow_grid.items.size() });

    if (occ_fit && texels > limit) {
        std::cerr << "\nOCCLUDER DATA OF " << texels << " TEXELS EXCEEDS THE BUFFER TEXTURE LIMIT OF " << limit;

        std::cerr << ", SO SHADOWS AND AMBIENT OCCLUSION ARE DISABLED" << std::endl;
    }

    occ_fit = texels <= limit; occ_ready = occ_fit;
}

/// Draws atoms and bonds as meshes, as impostors ray-cast per sample and lit once per visible surface, or per pixel with coverage.
void Renderer::drawMolecule(const ViewerState& state, const SceneTarget& target) const {
    const Geometry* geom = state.trajectory.currentGeometry();

    if (!geom) return;

    const bool meshes = !impostor_mode || (sample_shading && !instances_fit);

    const Shader& atoms = meshes ? mesh_shader : sphere_shader, &bonds = meshes ? mesh_shader : cylinder_shader;

    for (const Shader* shader : { &atoms, &bonds }) {
        shader->use(); shader->set("u_coverage_steps", static_cast<float>(target.samples)); shader->set("u_instance_base", 0);
    }

    const auto before_bonds = [&]() {
        bonds.use(); bonds.set("u_instance_base", occ_bond_base);
    };

    if (meshes) {
        mesh_shader.use(); geom->render(sphere, cylinder, state.getRenderParams(), before_bonds);

        mesh_shader.set("u_instance_base", -1); return;
    }

    if (!sample_shading) {
        glEnable(GL_SAMPLE_ALPHA_TO_COVERAGE); glEnable(GL_SAMPLE_ALPHA_TO_ONE);

        glCullFace(GL_FRONT); sphere_shader.use(); geom->render(atom_box, bond_box, state.getRenderParams(), before_bonds);

        glCullFace(GL_BACK); glDisable(GL_SAMPLE_ALPHA_TO_ONE); glDisable(GL_SAMPLE_ALPHA_TO_COVERAGE); return;
    }

    const float empty[4] = { 0.0f, 0.0f, 0.0f, 0.0f };

    glBindFramebuffer(GL_FRAMEBUFFER, target.surface_fbo); glClearBufferfv(GL_COLOR, 0, empty);

    glEnable(GL_SAMPLE_SHADING); (GLAD_GL_ARB_sample_shading ? glMinSampleShadingARB : glMinSampleShading)(1.0f); glCullFace(GL_FRONT);

    sphere_shader.use(); geom->render(atom_box, bond_box, state.getRenderParams(), before_bonds);

    glCullFace(GL_BACK); glBindFramebuffer(GL_FRAMEBUFFER, target.scene_fbo); glDisable(GL_DEPTH_TEST);

    glActiveTexture(GL_TEXTURE0); glBindTexture(GL_TEXTURE_2D_MULTISAMPLE, target.surface_ms);

    deferred_shader.use(); deferred_shader.set("u_surface", 0); drawFullscreen();

    glDisable(GL_SAMPLE_SHADING); glEnable(GL_DEPTH_TEST); restorePolygonMode(state);
}

/// Detects contour outlines in the scene depth and multiplies them into the scene color as anti-aliased ink coverage.
void Renderer::applyContours(const ViewerState& state, SceneTarget& target, float px_scale) const {
    const LightingSettings& light = state.lighting;

    if (state.style == ViewStyle::Wireframe || light.outline <= 0.0f) return;

    const mat4 proj = state.getProjMatrix(target.width, target.height);

    float fog_start = 0.0f, fog_end = 0.0f; fogRange(state, fog_start, fog_end);

    glDisable(GL_DEPTH_TEST); glActiveTexture(GL_TEXTURE0); glBindTexture(GL_TEXTURE_2D_MULTISAMPLE, target.depth_ms);

    glBindFramebuffer(GL_FRAMEBUFFER, target.color_fbo); contour_shader.use();

    contour_shader.set("u_depth", 0); contour_shader.set("u_inv_proj", inverse(proj)); contour_shader.set("u_samples", target.samples);

    contour_shader.set("u_edge_px", std::max(1, static_cast<int>(std::lround(px_scale)))); contour_shader.set("u_edge_gap", kEdgeGap);

    contour_shader.set("u_outline", light.outline); contour_shader.set("u_fog_start", fog_start); contour_shader.set("u_fog_end", fog_end);

    contour_shader.set("u_fog_strength", light.depth_cueing);

    glEnable(GL_BLEND); glBlendFuncSeparate(GL_ZERO, GL_SRC_COLOR, GL_ONE_MINUS_DST_ALPHA, GL_ONE); drawFullscreen();

    glBindFramebuffer(GL_FRAMEBUFFER, target.scene_fbo); glDisable(GL_BLEND); glEnable(GL_DEPTH_TEST); restorePolygonMode(state);
}

/// Draws opaque orbital lobes two-sided with depth writes.
void Renderer::drawOpaqueOrbitals(const ViewerState& state) const {
    if (!state.show_orbital || state.cube.empty() || state.orbital_style.opacity < OrbitalStyle::kOpaque) return;

    const InstanceData pos_inst = { mat4(1.0f), state.orbital_style.pos_color, state.orbital_style.pos_color };
    const InstanceData neg_inst = { mat4(1.0f), state.orbital_style.neg_color, state.orbital_style.neg_color };

    glPolygonMode(GL_FRONT_AND_BACK, GL_FILL); glDisable(GL_CULL_FACE); mesh_shader.use();

    state.pos_lobe_mesh.renderInstanced(&pos_inst, 1); state.neg_lobe_mesh.renderInstanced(&neg_inst, 1);

    glEnable(GL_CULL_FACE); restorePolygonMode(state);
}

/// Accumulates translucent orbital lobes order-independently and composites them over the scene.
void Renderer::drawTransparentOrbitals(const ViewerState& state, SceneTarget& target) const {
    const OrbitalStyle& style = state.orbital_style;

    if (!state.show_orbital || state.cube.empty() || style.opacity >= OrbitalStyle::kOpaque) return;

    const InstanceData pos_inst = { mat4(1.0f), style.pos_color, style.pos_color };
    const InstanceData neg_inst = { mat4(1.0f), style.neg_color, style.neg_color };

    const bool oit = target.ensureTransparency(); const Shader& shader = oit ? oit_shader : mesh_shader;

    glBindFramebuffer(GL_FRAMEBUFFER, oit ? target.oit_fbo : target.scene_fbo);

    glPolygonMode(GL_FRONT_AND_BACK, GL_FILL); glEnable(GL_BLEND); glDepthMask(GL_FALSE);

    shader.use(); shader.set("u_alpha", style.opacity); shader.set("u_edge_alpha", style.edge_opacity);

    if (oit) {
        const float zero[4] = { 0.0f, 0.0f, 0.0f, 0.0f };

        for (int i = 0; i < 3; ++i) glClearBufferfv(GL_COLOR, i, zero);

        glDisable(GL_CULL_FACE); glBlendFunc(GL_ONE, GL_ONE);

        shader.set("u_lobe_sign", 1.0f); state.pos_lobe_mesh.renderInstanced(&pos_inst, 1);

        shader.set("u_lobe_sign", -1.0f); state.neg_lobe_mesh.renderInstanced(&neg_inst, 1);

        glBindFramebuffer(GL_FRAMEBUFFER, target.scene_fbo); glDisable(GL_DEPTH_TEST); oit_resolve_shader.use();

        const unsigned int inputs[4] = { target.accum_ms, target.reveal_ms, target.thickness_ms, target.depth_ms };

        for (int i = 0; i < 4; ++i) {
            glActiveTexture(GL_TEXTURE0 + i); glBindTexture(GL_TEXTURE_2D_MULTISAMPLE, inputs[i]);
        }

        oit_resolve_shader.set("u_accum", 0); oit_resolve_shader.set("u_reveal", 1); oit_resolve_shader.set("u_thickness", 2);

        oit_resolve_shader.set("u_depth", 3); oit_resolve_shader.set("u_samples", target.samples);

        oit_resolve_shader.set("u_inv_proj", inverse(state.getProjMatrix(target.width, target.height)));

        oit_resolve_shader.set("u_ortho", state.camera.projection == ProjectionMode::Orthographic ? 1.0f : 0.0f);

        oit_resolve_shader.set("u_absorb_pos", style.absorption * (vec3(1.0f) - srgbToLinear(style.pos_color)));

        oit_resolve_shader.set("u_absorb_neg", style.absorption * (vec3(1.0f) - srgbToLinear(style.neg_color)));

        glBlendFuncSeparate(GL_ONE, GL_ONE_MINUS_SRC1_COLOR, GL_ONE, GL_ONE_MINUS_SRC_ALPHA); drawFullscreen();

        glActiveTexture(GL_TEXTURE0); glEnable(GL_DEPTH_TEST); glEnable(GL_CULL_FACE);
    }

    else {
        glBlendFunc(GL_ONE, GL_ONE_MINUS_SRC_ALPHA);

        for (unsigned int face : { GL_FRONT, GL_BACK }) {
            glCullFace(face); state.pos_lobe_mesh.renderInstanced(&pos_inst, 1); state.neg_lobe_mesh.renderInstanced(&neg_inst, 1);
        }

        glCullFace(GL_BACK);
    }

    shader.use(); shader.set("u_alpha", 1.0f); shader.set("u_edge_alpha", 0.0f);

    glDepthMask(GL_TRUE); glDisable(GL_BLEND); restorePolygonMode(state);
}

/// Draws the atom and bond a click would place as translucent shaded geometry hidden behind nearer atoms.
void Renderer::drawPlacementPreview(const ViewerState& state) const {
    const PlacementPreview& preview = state.preview; const Geometry* geom = state.trajectory.currentGeometry();

    if (!preview.valid) return;

    std::vector<InstanceData> spheres;

    for (const auto& [symbol, position] : preview.atoms) {
        const vec3 color = preview.clash >= 0 ? vec3(1.0f, 0.35f, 0.35f) : get_atom_info(symbol).color;

        spheres.push_back({ scale(translate(mat4(1.0f), position), vec3(state.elementRenderRadius(symbol))), color, color });
    }

    glEnable(GL_BLEND); glDepthMask(GL_FALSE); glBlendFunc(GL_ONE, GL_ONE_MINUS_SRC_ALPHA);

    mesh_shader.use(); mesh_shader.set("u_alpha", 0.45f); mesh_shader.set("u_receive", 0);

    sphere.renderInstanced(spheres.data(), spheres.size());

    if (geom && preview.base >= 0 && state.getRenderParams().show_bonds) {
        const Geometry::Atom& base = geom->getAtoms()[preview.base];

        const InstanceData bond = { bondModel(base.position, preview.atoms[0].second, state.bonds.radius), base.color, spheres[0].color };

        cylinder.renderInstanced(&bond, 1);
    }

    mesh_shader.set("u_alpha", 1.0f); mesh_shader.set("u_receive", 1); glDepthMask(GL_TRUE); glDisable(GL_BLEND);
}

/// Draws highlighted outline halos around selected atoms using back-to-front stencil passes, masking each atom's own disk.
void Renderer::drawSelectionOutlines(const ViewerState& state, int view_w, int view_h) const {
    const Geometry* geom = state.trajectory.currentGeometry();

    if (state.selected_atoms.empty() || !geom) return;

    const auto& atoms = geom->getAtoms(); const vec3 eye = state.camera.getEye(), f = state.camera.getForward();

    std::vector<SelectedOutline> items;

    for (int idx : state.selected_atoms) {
        if (idx < 0 || idx >= static_cast<int>(atoms.size())) continue;

        const mat4 m = translate(mat4(1.0f), atoms[idx].position); const float r = state.getAtomRenderRadius(atoms[idx]);

        const vec3 color = state.background.selection;

        const InstanceData mask = { scale(m, vec3(r * 1.01f)), vec3(1.0f), vec3(1.0f) };

        const InstanceData outline = { scale(m, vec3(r * 1.08f)), color, color };

        items.push_back({ dot(atoms[idx].position - eye, f), mask, outline });
    }

    if (items.empty()) return;

    std::sort(items.begin(), items.end(), [](const SelectedOutline& a, const SelectedOutline& b) { return a.depth > b.depth; });

    std::vector<InstanceData> masks, outlines;

    for (const auto& item : items) {
        masks.push_back(item.mask); outlines.push_back(item.outline);
    }

    glPolygonMode(GL_FRONT_AND_BACK, GL_FILL); glEnable(GL_STENCIL_TEST); glDepthMask(GL_FALSE);

    outline_shader.use();

    outline_shader.set("u_view", state.camera.getViewMatrix()); outline_shader.set("u_proj", state.getProjMatrix(view_w, view_h));

    outline_shader.set("u_outline_color", state.background.selection);

    const size_t batch = items.size() > 64 ? items.size() : 1;

    for (size_t k = 0; k < items.size(); k += batch) {
        glStencilMask(0xFF); glClear(GL_STENCIL_BUFFER_BIT);

        glStencilFunc(GL_ALWAYS, 1, 0xFF); glStencilOp(GL_KEEP, GL_KEEP, GL_REPLACE);

        glDepthFunc(GL_ALWAYS); glColorMask(GL_FALSE, GL_FALSE, GL_FALSE, GL_FALSE);

        sphere.renderInstanced(&masks[k], batch);

        glStencilMask(0x00); glStencilFunc(GL_NOTEQUAL, 1, 0xFF); glStencilOp(GL_KEEP, GL_KEEP, GL_KEEP);

        glDepthFunc(GL_LEQUAL); glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);

        sphere.renderInstanced(&outlines[k], batch);
    }

    glDepthFunc(GL_LESS); glDepthMask(GL_TRUE); glStencilMask(0xFF); glDisable(GL_STENCIL_TEST); restorePolygonMode(state);
}

/// Draws a full-screen triangle with the currently bound shader.
void Renderer::drawFullscreen() const {
    glPolygonMode(GL_FRONT_AND_BACK, GL_FILL); glBindVertexArray(empty_vao); glDrawArrays(GL_TRIANGLES, 0, 3);
}
