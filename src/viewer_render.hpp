/// Declares the renderer of molecules and isosurfaces with its occlusion grids and offscreen targets.
#pragma once

#include "viewer_mesh.hpp"
#include "viewer_shader.hpp"

#include <cstdint>
#include <utility>
#include <vector>

struct ViewerState;

/// Capsule occluder from a to b with a radius, a sphere when both ends coincide, and a negative radius when hidden inside its atoms.
struct Occluder {
    vec3 a, b; float radius = 0.0f;

    /// Returns the midpoint of the capsule axis.
    vec3 center() const { return 0.5f * (a + b); }

    /// Returns the radius of the smallest sphere about the center that encloses the capsule.
    float extent() const { return radius + 0.5f * length(b - a); }
};

/// Regular grid whose cells list the occluders with boxes overlapping them as (offset, count) pairs into one concatenated item list.
struct OccluderGrid {
    vec3 origin = vec3(0.0f); float cell = 1.0f; int dims[3] = { 0, 0, 0 }; std::vector<int> cells, items;

    /// Bins occluder boxes in the given order, skipping empty ones, into cells of at least the given size, enlarged to bound their count.
    void build(const std::vector<vec3>& lo, const std::vector<vec3>& hi, float min_cell, const std::vector<int>& order = {});

    /// Returns the (offset, count) pair of the cell containing a point, which is empty outside the grid.
    std::pair<int, int> range(const vec3& p) const;
};

/// Multisampled sRGB scene, nearest-surface, depthless color, weighted-blended transparency, and resolved color framebuffers.
struct SceneTarget {
    unsigned int scene_fbo = 0, surface_fbo = 0, color_fbo = 0, oit_fbo = 0, resolve_fbo = 0;

    unsigned int color_ms = 0, depth_ms = 0, surface_ms = 0, accum_ms = 0, reveal_ms = 0, thickness_ms = 0, resolve_tex = 0;

    int width = 0, height = 0, samples = 1; bool oit_failed = false;

    /// Releases all framebuffer and texture handles upon destruction.
    ~SceneTarget() { deinit(); }

    /// Allocates the multisampled scene and resolve attachments, falling back to one sample if multisampling fails.
    bool init(int target_w, int target_h);

    /// Releases all framebuffer and texture handles.
    void deinit();

    /// Lazily allocates the multisampled accumulation and revealage targets of weighted-blended order-independent transparency.
    bool ensureTransparency();

    /// Releases the order-independent transparency targets.
    void releaseTransparency();

private:
    /// Allocates the sRGB scene color, depth, and resolve attachments with the given multisample count.
    bool allocate(int sample_count);
};

/// Owns the shaders, primitive meshes, and window target that turn the molecular state into shaded, occluded, and outlined pixels.
class Renderer {
public:
    /// Compiles all scene and post-processing shaders and builds the primitive meshes.
    Renderer(int sphere_subdivisions, int cylinder_sectors, bool smooth);

    /// Releases the vertex array of full-screen passes and the occluder buffer textures.
    ~Renderer();

    /// Checks whether every shader compiled and linked.
    bool isValid() const;

    /// Rebuilds the tessellated meshes, finely for overlays of ray-cast atoms, and the impostor boxes, invalidating their cached instances.
    void rebuildMeshes(int sphere_subdivisions, int cylinder_sectors, bool smooth);

    /// Renders the scene with the placement preview into the window target and copies it to the default framebuffer.
    void drawWindow(const ViewerState& state);

    /// Renders the scene into the given target of the given size and binds its resolved color for reading.
    bool drawOffscreen(const ViewerState& state, SceneTarget& target, int width, int height);

private:
    Shader mesh_shader, oit_shader, sphere_shader, cylinder_shader, deferred_shader, outline_shader, contour_shader, resolve_shader;

    Shader oit_resolve_shader;

    bool sample_shading = false; Mesh sphere, cylinder, atom_box, bond_box;

    SceneTarget window_target; unsigned int empty_vao = 0; bool impostor_mode = true; float fog_strength = 0.0f;

    std::vector<Occluder> occluders; OccluderGrid ao_grid, shadow_grid; unsigned int occ_buffers[6] = {}, occ_textures[6] = {};

    bool occ_ready = false, occ_bonds = false, occ_fit = true, instances_fit = true; int occ_bond_base = 0, max_buffer_texels = 0;

    const void* occ_geom = nullptr; uint64_t occ_revision = 0;

    float occ_reach = -1.0f, shadow_softness = -1.0f, shadow_floor = 0.0f; vec3 shadow_light = vec3(0.0f);

    /// Executes every scene pass in linear light: geometry, outlines, preview, transparency, selection, and the sRGB resolve.
    void drawScene(const ViewerState& state, SceneTarget& target, bool interactive, float px_scale);

    /// Uploads camera, illumination, occlusion, and fog uniforms shared by all geometry shaders.
    void setSceneUniforms(const ViewerState& state, int view_w, int view_h) const;

    /// Rebuilds and uploads the occluders and their occlusion and shadow grids whenever their geometry, reach, or light changed.
    void updateOcclusion(const ViewerState& state);

    /// Draws atoms and bonds as meshes, as impostors ray-cast per sample and lit once per visible surface, or per pixel with coverage.
    void drawMolecule(const ViewerState& state, const SceneTarget& target) const;

    /// Detects contour outlines in the scene depth and multiplies them into the scene color as anti-aliased ink coverage.
    void applyContours(const ViewerState& state, SceneTarget& target, float px_scale) const;

    /// Draws opaque orbital lobes two-sided with depth writes.
    void drawOpaqueOrbitals(const ViewerState& state) const;

    /// Accumulates translucent orbital lobes order-independently and composites them over the scene.
    void drawTransparentOrbitals(const ViewerState& state, SceneTarget& target) const;

    /// Draws the atom and bond a click would place as translucent shaded geometry hidden behind nearer atoms.
    void drawPlacementPreview(const ViewerState& state) const;

    /// Draws highlighted outline halos around selected atoms using back-to-front stencil passes, masking each atom's own disk.
    void drawSelectionOutlines(const ViewerState& state, int view_w, int view_h) const;

    /// Draws a full-screen triangle with the currently bound shader.
    void drawFullscreen() const;
};
