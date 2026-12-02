#pragma once

#include "viewer_build.hpp"
#include "viewer_cube.hpp"
#include "viewer_gui.hpp"
#include "viewer_isosurface.hpp"
#include "viewer_math.hpp"
#include "viewer_ptable.hpp"
#include "viewer_trajectory.hpp"

#include <GLFW/glfw3.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <ctime>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

/// Specifies the geometric rendering topology for atomic spheres and molecular bond cylinders.
enum class ViewStyle {
    BallAndStick = 0,
    SpaceFilling = 1,
    Wireframe    = 2,
    Licorice     = 3,
    Count
};

/// Specifies the geometric projection mapping for 3D viewport rendering.
enum class ProjectionMode {
    Perspective  = 0,
    Orthographic = 1
};

/// Advances a contiguous enumeration with a trailing Count enumerator by a signed step, wrapping cyclically.
template <typename E> E cycleEnum(E value, int step) {
    const int n = static_cast<int>(E::Count);

    return static_cast<E>(((static_cast<int>(value) + step) % n + n) % n);
}

/// Computes spherical coordinate camera orbits, target pans, and projection matrix transformations.
struct OrbitCamera {
    vec3 target = vec3(0.0f);

    float distance = 10.0f;

    quat orientation = quat(1.0f, 0.0f, 0.0f, 0.0f);

    float initial_distance = 10.0f;

    ProjectionMode projection = ProjectionMode::Perspective;

    float fov_deg =   45.00f;
    float z_near  =    0.05f;
    float z_far   = 2000.00f;

    bool turntable = false;

    static constexpr float kOrbitRadiansPerHeight = 5.76f;

    /// Evaluates the perspective or orthographic projection matrix for the given viewport aspect ratio.
    mat4 getProjMatrix(float aspect) const {
        if (projection == ProjectionMode::Orthographic) {
            float half_h = distance * std::tan(radians(fov_deg) * 0.5f);

            float half_w = half_h * aspect;

            return ortho(-half_w, half_w, -half_h, half_h, z_near, z_far);
        }

        return perspective(radians(fov_deg), aspect, z_near, z_far);
    }

    /// Restores camera distance, target centroid, and spatial orientation to initial defaults.
    void reset() {
        target = vec3(0.0f); distance = initial_distance; orientation = quat();
    }

    /// Aligns the camera orientation to a canonical Cartesian viewing plane (0: XY, 1: XZ, 2: YZ).
    void setViewPreset(int axis) {
        if (axis == 1) {
            orientation = quat::fromAxisAngle(vec3(1.0f, 0.0f, 0.0f), -kPi * 0.5f);
        }

        else if (axis == 2) {
            orientation = quat::fromAxisAngle(vec3(0.0f, 1.0f, 0.0f), kPi * 0.5f);
        }

        else {
            orientation = quat();
        }
    }

    /// Toggles between perspective and orthographic camera projection modes.
    void toggleProjection() {
        projection = (projection == ProjectionMode::Perspective) ? ProjectionMode::Orthographic : ProjectionMode::Perspective;
    }

    /// Evaluates the normalized backward direction vector pointing from target to camera eye.
    vec3 getBack() const {
        return orientation.rotate(vec3(0.0f, 0.0f, 1.0f));
    }

    /// Evaluates the normalized forward line-of-sight vector pointing from camera eye to target.
    vec3 getForward() const {
        return -getBack();
    }

    /// Evaluates the screen-aligned vertical unit vector spanning the camera viewing plane.
    vec3 getUp() const {
        return orientation.rotate(vec3(0.0f, 1.0f, 0.0f));
    }

    /// Evaluates the screen-aligned horizontal unit vector spanning the camera viewing plane.
    vec3 getRight() const {
        return orientation.rotate(vec3(1.0f, 0.0f, 0.0f));
    }

    /// Evaluates the Cartesian 3D eye vector from camera target centroid, radial distance, and orientation.
    vec3 getEye() const {
        return target + getBack() * distance;
    }

    /// Evaluates the rigid-body view transformation matrix gazing at the target center.
    mat4 getViewMatrix() const {
        return lookAt(getEye(), target, getUp());
    }

    /// Orbits a fixed world-space point by cursor deltas scaled to the viewport height (trackball, or turntable about world +Y).
    void orbit(float dx, float dy, const vec3& pivot, float viewport_h) {
        const float rad_per_px = kOrbitRadiansPerHeight / std::max(1.0f, viewport_h);

        const quat yaw   = quat::fromAxisAngle(vec3(0.0f, 1.0f, 0.0f), -dx * rad_per_px);
        const quat pitch = quat::fromAxisAngle(vec3(1.0f, 0.0f, 0.0f), -dy * rad_per_px);

        const quat inverse_orientation(orientation.w, -orientation.x, -orientation.y, -orientation.z);

        const vec3 offset = inverse_orientation.rotate(target - pivot);

        orientation = normalize(turntable ? yaw * orientation * pitch : orientation * (pitch * yaw));

        target = pivot + orientation.rotate(offset);
    }

    /// Rotates the camera orientation around the line-of-sight view axis by a cursor delta scaled to the viewport height.
    void roll(float d, float viewport_h) {
        const float angle = -d * kOrbitRadiansPerHeight / std::max(1.0f, viewport_h);

        orientation = normalize(orientation * quat::fromAxisAngle(vec3(0.0f, 0.0f, 1.0f), angle));
    }

    /// Returns the world-space length spanned by one screen pixel on the focal target plane.
    float worldPerPixel(float viewport_h) const {
        return 2.0f * distance * std::tan(radians(fov_deg) * 0.5f) / std::max(1.0f, viewport_h);
    }

    /// Displaces the focal target so the scene point on the target plane under the cursor follows the cursor exactly.
    void pan(float dx, float dy, float viewport_h) {
        target += (-dx * getRight() + dy * getUp()) * worldPerPixel(viewport_h);
    }

    /// Multiplies the radial orbit distance by an exponential zoom attenuation factor.
    void zoom(float dy) {
        distance *= std::pow(0.9f, dy);

        if (distance <  0.2f) distance =  0.2f;
        if (distance > z_far) distance = z_far;
    }
};

/// Records cursor Cartesian coordinates and active drag button states for viewport interaction.
struct MouseState {
    float last_x = 0.0f;
    float last_y = 0.0f;

    float press_x = 0.0f;
    float press_y = 0.0f;

    bool dragging_left   = false;
    bool dragging_right  = false;
    bool dragging_middle = false;
    bool dragging_atoms  = false;
    bool drag_moved      = false;
    bool press_valid     = false;
    bool drag_fragment   = false;
    bool drag_roll       = false;
    bool drag_pan        = false;
    bool box_selecting   = false;

    double last_click_time = -1.0;

    float last_click_x = 0.0f;
    float last_click_y = 0.0f;

    int drag_pick = -1;

    std::vector<int> drag_group;

    vec3 orbit_pivot       = vec3(0.0f);
    vec3 drag_plane_point  = vec3(0.0f);
    vec3 drag_last_hit     = vec3(0.0f);

    vec3 drag_plane_normal = vec3(0.0f, 0.0f, -1.0f);
};

/// Stores a reversible geometry frame snapshot and atom selection for undo and redo history.
struct HistorySnapshot {
    int frame_index = -1; std::vector<Geometry::Atom> atoms; std::vector<int> selected_atoms;
};

/// Phong, hemisphere, and rim illumination coefficients with depth-cueing fog and a camera-relative key-light offset.
struct LightingSettings {
    float ambient      = 0.12f;
    float diffuse      = 0.72f;
    float specular     = 0.24f;
    float shininess    = 64.0f;
    float hemi         = 0.55f;
    float rim          = 0.14f;
    float depth_cueing = 0.40f;

    vec3 offset = vec3(0.45f, 0.75f, 0.15f);
};

/// Viewport clear color, depth-cueing fog color, selection outline color, and PNG export transparency and supersampling factor.
struct BackgroundSettings {
    vec3 color   = vec3(0.075f, 0.085f, 0.110f);
    vec3 fog     = vec3(0.700f, 0.720f, 0.760f);

    vec3 outline = vec3(1.0f);

    bool fog_matches = true;

    bool  transparent      = true;
    float screenshot_scale = 2.0f;
};

/// Opacity and signed-lobe colors of the rendered orbital or density isosurfaces.
struct OrbitalStyle {
    float opacity = 0.55f;

    vec3 pos_color = vec3(0.23f, 0.53f, 1.00f);
    vec3 neg_color = vec3(1.00f, 0.30f, 0.43f);
};

/// Position of the atom a click would place in edit mode, the atom it bonds to, and the existing atom it crowds, if any.
struct PlacementPreview {
    bool valid = false; int clash = -1; int base = -1; vec3 position = vec3(0.0f);
};

/// Maintains dynamic state for camera projection, molecular trajectory playback, and GUI overlay.
struct ViewerState {
    static constexpr size_t kMaxHistory = 100;

    GLFWwindow* window = nullptr;

    int width = 1280;
    int height = 720;

    int win_width  = 1280;
    int win_height =  720;

    int windowed_x =    0;
    int windowed_y =    0;
    int windowed_w = 1280;
    int windowed_h =  720;

    bool fullscreen = false;

    std::string filename; std::string pending_screenshot_path; std::string last_error;

    OrbitCamera camera;
    MouseState   mouse;

    ViewStyle style = ViewStyle::BallAndStick;

    BondSettings               bonds;
    LightingSettings        lighting;
    BackgroundSettings    background;
    OrbitalStyle       orbital_style;

    int sphere_subdivisions =  3;
    int cylinder_sectors    = 24;

    bool smooth_shading =  true;
    bool mesh_dirty     = false;

    bool show_atom_labels     = false;
    bool show_measurements_3d =  true;

    float atom_scale = 1.0f;

    Trajectory trajectory;

    CubeData cube;

    Mesh pos_lobe_mesh;
    Mesh neg_lobe_mesh;

    bool show_orbital          =  true;
    bool orbital_mesh_dirty    = false;
    bool auto_orbital_isovalue =  true;

    int active_cube_field = 0;
    int cube_charge       = 0;

    bool cube_generalized = false;

    float automatic_orbital_isovalue = 0.00f;
    float manual_orbital_isovalue    = 0.00f;

    ViewerGui gui;

    const ViewerHost* host = nullptr;

    int   last_reported_frame =    -1;
    float last_reported_wait  =  0.0f;

    bool last_reported_pause = false;

    std::vector<int> selected_atoms;
    std::vector<int>    focus_atoms;

    std::vector<HistorySnapshot> undo_stack;
    std::vector<HistorySnapshot> redo_stack;

    bool add_mode       = false;
    bool move_connected =  true;

    std::string active_element;

    std::vector<std::string> recent_elements = { "C", "H", "N", "O" };

    char element_prefix = 0;

    PlacementPreview preview;

    /// Evaluates the perspective projection matrix using camera settings and specified viewport dimensions.
    mat4 getProjMatrix(int view_w, int view_h) const {
        float aspect = view_h > 0 ? static_cast<float>(view_w) / static_cast<float>(view_h) : 1.0f;

        return camera.getProjMatrix(aspect);
    }

    /// Evaluates the perspective projection matrix using camera settings and current viewport dimensions.
    mat4 getProjMatrix() const {
        return getProjMatrix(width, height);
    }

    /// Evaluates the combined projection and view transformation matrix for the active viewport.
    mat4 getViewProjMatrix() const {
        return getProjMatrix() * camera.getViewMatrix();
    }

    /// Evaluates the effective atom rendering scale based on visual style and user scale factor.
    float getEffectiveAtomScale() const {
        float base = (style == ViewStyle::SpaceFilling) ? 2.4f : 1.0f;

        return base * atom_scale;
    }

    /// Evaluates the fixed atom sphere radius when rendering in licorice mode, or zero otherwise.
    float getFixedAtomRadius() const {
        return (style == ViewStyle::Licorice) ? bonds.radius : 0.0f;
    }

    /// Evaluates the effective rendered radius of an atom under the active molecular display style.
    float getAtomRenderRadius(const Geometry::Atom& atom) const {
        float fixed = getFixedAtomRadius();

        return fixed > 0.0f ? fixed : atom.radius * getEffectiveAtomScale();
    }

    /// Evaluates the rendered radius of an atom of the given element under the active display style.
    float elementRenderRadius(const std::string& symbol) const {
        const float fixed = getFixedAtomRadius();

        return fixed > 0.0f ? fixed : Geometry::elementRadius(symbol) * getEffectiveAtomScale();
    }

    /// Constructs consolidated geometry and bond rendering parameters from current viewer state.
    RenderParams getRenderParams() const {
        return { getEffectiveAtomScale(), getFixedAtomRadius(), style != ViewStyle::SpaceFilling, bonds.gradient, bonds.color };
    }

    /// Extracts the file name component of a path, accepting both forward and backward slash separators.
    static std::string baseName(const std::string& path) {
        return path.substr(path.find_last_of("/\\") + 1);
    }

    /// Checks whether a file path ends with the given extension case-insensitively.
    static bool hasExtension(const std::string& path, const std::string& ext) {
        if (path.size() < ext.size()) return false;

        std::string tail = path.substr(path.size() - ext.size());

        for (char& ch : tail) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));

        return tail == ext;
    }

    /// Loads either a Gaussian cube orbital file or an XYZ structure/trajectory based on file extension.
    bool loadFile(const std::string& new_path) {
        return hasExtension(new_path, ".cube") ? loadCube(new_path) : loadTrajectory(new_path);
    }

    /// Loads a Gaussian cube file, initializing geometry if empty or mismatched and replaceable, or overlaying onto the active structure.
    bool loadCube(const std::string& cube_path, bool replace_mismatched = false) {
        CubeData loaded = CubeData::load(cube_path);

        if (loaded.empty()) return false;

        if (trajectory.empty() || (replace_mismatched && !cubeMatchesGeometry(loaded))) {
            trajectory = Trajectory::fromGeometry(std::move(loaded.geometry), bonds);

            resetViewportForTrajectory(cube_path);
        }

        else if (!cubeMatchesGeometry(loaded)) {
            last_error = "CUBE GEOMETRY IN '" + cube_path + "' DOES NOT MATCH THE OPENED MOLECULE";

            return false;
        }

        loaded.origin += trajectory.getCenterOffset();

        cube = std::move(loaded); show_orbital = true; cube_charge = 0; cube_generalized = false;

        selectHomoField();

        return true;
    }

    /// Returns the 1-based HOMO of the loaded cube from its nuclear charge, the molecular charge, and the spin orbital treatment.
    int cubeHomo() const {
        return homoOrbital(cube.total_electrons - cube_charge, cube_generalized);
    }

    /// Activates the HOMO field of the loaded cube, or the first field when the HOMO was not exported.
    void selectHomoField() {
        int homo_idx = cube.findFieldByMo(cubeHomo());

        setActiveCubeField(homo_idx >= 0 ? homo_idx : 0);
    }

    /// Clears loaded volumetric cube data and releases orbital isosurface GPU meshes.
    void clearCube() {
        cube = CubeData{}; pos_lobe_mesh = Mesh(); neg_lobe_mesh = Mesh();

        automatic_orbital_isovalue = 0.0f;

        active_cube_field = 0; cube_charge = 0; cube_generalized = false; orbital_mesh_dirty = false;
    }

    /// Rebuilds positive and negative lobe isosurface meshes for the active cube field and isovalue.
    void rebuildOrbitalMeshes() {
        if (auto_orbital_isovalue && !cube.empty()) automatic_orbital_isovalue = computeAutomaticOrbitalIsovalue();

        buildIsosurfaceMeshes(cube, active_cube_field, getOrbitalIsovalue(), pos_lobe_mesh, neg_lobe_mesh);

        orbital_mesh_dirty = false;
    }

    /// Returns the automatic contour level for the active field or the locked absolute isovalue.
    float getOrbitalIsovalue() const { return auto_orbital_isovalue ? automatic_orbital_isovalue : manual_orbital_isovalue; }

    /// Locks the contour at the supplied isovalue so it can be compared across fields.
    void setManualOrbitalIsovalue(float isovalue) {
        manual_orbital_isovalue = isovalue;

        auto_orbital_isovalue = false; orbital_mesh_dirty = true;
    }

    /// Selects the volumetric field used to build the displayed contour meshes.
    void setActiveCubeField(int index) {
        active_cube_field = index; orbital_mesh_dirty = true;
    }

    /// Refreshes the automatic contour when the atom spheres that can obscure it change size.
    void refreshAutomaticOrbitalIsovalue() {
        if (auto_orbital_isovalue && !cube.empty()) orbital_mesh_dirty = true;
    }

    /// Cycles the active volumetric cube field index by delta with wrap-around.
    void stepCubeField(int delta) {
        if (cube.empty()) return;

        int n = static_cast<int>(cube.fields.size());

        setActiveCubeField(((active_cube_field + delta) % n + n) % n);
    }

    /// Loads a new molecular trajectory from disk, recenters the viewport, and clears previous orbital grids.
    bool loadTrajectory(const std::string& new_path) {
        Trajectory new_traj = Trajectory::load(new_path, bonds);

        if (new_traj.empty()) {
            std::cerr << "NO MOLECULAR COORDINATES FOUND IN '" << new_path << "' STRUCTURE FILE" << std::endl;

            return false;
        }

        trajectory = std::move(new_traj);

        clearCube();

        resetViewportForTrajectory(new_path);

        return true;
    }

    /// Formats GLFW window title string with active frame index, playback cadence, and timing metrics.
    void updateTitle(GLFWwindow* window) {
        int cur_frame = trajectory.currentFrame();

        int total = trajectory.frameCount();
        bool paused = trajectory.isPaused();
        float wait = trajectory.getWaitMs();

        if (cur_frame == last_reported_frame && paused == last_reported_pause && wait == last_reported_wait) {
            return;
        }

        last_reported_frame = cur_frame;
        last_reported_pause =    paused;
        last_reported_wait  =      wait;

        std::string title = filename.empty() ? "Zinq Viewer" : ("Zinq Viewer - " + filename);

        if (total > 1) {
            int fps = static_cast<int>(std::round(1000.0f / wait));

            title += " [Frame " + std::to_string(cur_frame + 1) + "/" + std::to_string(total) + "] ";

            title += (paused ? "[Paused]" : "[Playing]");

            title += " [" + std::to_string(fps) + " fps]";
        }

        glfwSetWindowTitle(window, title.c_str());
    }

    /// Toggles between the dark slate preset, fogging toward the background, and the off-white preset, fogging toward a mid gray.
    void toggleBackground() {
        const bool was_dark = (background.color.x + background.color.y + background.color.z) < 1.5f; const BackgroundSettings dark;

        background.color   = was_dark ? vec3(0.94f, 0.95f, 0.97f) :   dark.color;
        background.fog     = was_dark ? vec3(0.70f, 0.72f, 0.76f) :     dark.fog;
        background.outline = was_dark ? vec3(0.10f)               : dark.outline;

        background.fog_matches = !was_dark; lighting.depth_cueing = was_dark ? 0.25f : LightingSettings{}.depth_cueing;
    }

    /// Returns the color that distant geometry fades toward, the background itself unless a separate fog color is set.
    vec3 fogColor() const {
        return background.fog_matches ? background.color : background.fog;
    }

    /// Projects a 3D Cartesian position to 2D screen viewport coordinates.
    bool projectToScreen(const vec3& pos, float& out_x, float& out_y) const {
        vec4 clip = getViewProjMatrix() * vec4(pos, 1.0f);

        if (clip.w <= 0.0f) return false;

        float inv_w = 1.0f / clip.w;
        float ndc_x = clip.x * inv_w;
        float ndc_y = clip.y * inv_w;

        if (ndc_x < -1.5f || ndc_x > 1.5f || ndc_y < -1.5f || ndc_y > 1.5f) return false;

        out_x = (ndc_x * 0.5f + 0.5f) * static_cast<float>(win_width);

        out_y = (1.0f - (ndc_y * 0.5f + 0.5f)) * static_cast<float>(win_height);

        return true;
    }

    /// Casts an unprojected ray from viewport cursor coordinates into the 3D scene.
    Ray castRay(float mouse_x, float mouse_y) const {
        mat4 inv_vp = inverse(getViewProjMatrix());

        float ndc_x = (2.0f * mouse_x) / static_cast<float>(win_width) - 1.0f;

        float ndc_y = 1.0f - (2.0f * mouse_y) / static_cast<float>(win_height);

        vec4 p_near = inv_vp * vec4(ndc_x, ndc_y, -1.0f, 1.0f);
        vec4 p_far  = inv_vp * vec4(ndc_x, ndc_y,  1.0f, 1.0f);

        vec3 world_near = p_near.w != 0.0f ? p_near.xyz() / p_near.w : p_near.xyz();
        vec3 world_far  = p_far.w  != 0.0f ? p_far.xyz()  / p_far.w  :  p_far.xyz();

        return Ray{ world_near, normalize(world_far - world_near) };
    }

    /// Finds the nearest atom intersecting an unprojected screen ray, or -1 if none intersect.
    int pickAtom(float mouse_x, float mouse_y, float* out_t = nullptr) const {
        const Geometry* geom = trajectory.currentGeometry();

        if (!geom) return -1;

        Ray ray = castRay(mouse_x, mouse_y);

        const auto& atoms = geom->getAtoms();

        int best_idx = -1; float min_dist = std::numeric_limits<float>::max();

        for (size_t i = 0; i < atoms.size(); ++i) {
            const auto& atom = atoms[i];

            float t = 0.0f; float r = getAtomRenderRadius(atom);

            if (ray.intersectSphere(atom.position, r, t) && t < min_dist) {
                min_dist = t; best_idx = static_cast<int>(i);
            }
        }

        if (out_t && best_idx >= 0) *out_t = min_dist;

        return best_idx;
    }

    /// Checks whether the atom at the specified index is currently selected.
    bool isAtomSelected(int idx) const {
        return idx >= 0 && std::find(selected_atoms.begin(), selected_atoms.end(), idx) != selected_atoms.end();
    }

    /// Toggles the selection status of the atom at the specified index.
    void toggleAtomSelection(int idx) {
        if (idx < 0) return;

        auto it = std::find(selected_atoms.begin(), selected_atoms.end(), idx);

        if (it != selected_atoms.end()) {
            selected_atoms.erase(it);
        }

        else {
            selected_atoms.push_back(idx);
        }
    }

    /// Translates a group of atoms in the active frame by a rigid Cartesian offset and updates covalent bonds.
    void moveAtomGroup(const std::vector<int>& group, const vec3& offset) {
        Geometry* geom = trajectory.currentGeometry();

        if (!geom || group.empty()) return;

        geom->moveAtoms(group, offset);

        geom->rebind(bonds);
    }

    /// Records undo history, resolves the dragged atom group (selection, or its whole fragment), and freezes the bond topology.
    void beginAtomDrag() {
        Geometry* geom = trajectory.currentGeometry();

        if (!geom) return;

        pushUndoState();

        if (!isAtomSelected(mouse.drag_pick)) selected_atoms = { mouse.drag_pick };

        mouse.drag_group = mouse.drag_fragment ? geom->getConnectedSubtree(selected_atoms, {}, bonds.tolerance) : selected_atoms;

        geom->freezeBonds(bonds);
    }

    /// Finishes an atom drag by perceiving the covalent topology of the final positions again.
    void endAtomDrag() {
        if (Geometry* geom = trajectory.currentGeometry()) {
            geom->thawBonds(); geom->rebind(bonds);
        }
    }

    /// Aborts an atom drag, restoring the positions recorded when it started without leaving a redo entry.
    void cancelAtomDrag() {
        const bool moved = mouse.drag_moved;

        mouse.dragging_atoms = false; mouse.drag_moved = false; mouse.press_valid = false;

        if (Geometry* geom = trajectory.currentGeometry()) geom->thawBonds();

        if (!moved || undo_stack.empty()) return;

        HistorySnapshot snap = std::move(undo_stack.back());

        undo_stack.pop_back(); applySnapshot(snap);
    }

    /// Pushes the dragged atoms away from (positive steps) or toward the camera, keeping the drag plane attached to them.
    void moveDragDepth(float steps) {
        if (!mouse.drag_moved) {
            mouse.drag_moved = true; beginAtomDrag();
        }

        const vec3 offset = camera.getForward() * (0.1f * steps);

        moveAtomGroup(mouse.drag_group, offset);

        mouse.drag_plane_point += offset;

        castRay(mouse.last_x, mouse.last_y).intersectPlane(mouse.drag_plane_point, mouse.drag_plane_normal, mouse.drag_last_hit);
    }

    /// Sets the element used for atom placement and moves it to the front of the recently used element list.
    void setActiveElement(const std::string& symbol) {
        active_element = symbol; element_prefix = 0;

        recent_elements.erase(std::remove(recent_elements.begin(), recent_elements.end(), symbol), recent_elements.end());

        recent_elements.insert(recent_elements.begin(), symbol);

        if (recent_elements.size() > 6) recent_elements.resize(6);
    }

    /// Interprets a typed letter as an element symbol (Shift starts a two-letter one) that also replaces the selected atoms' element.
    bool typeElementKey(char letter, bool shift) {
        char upper = static_cast<char>(std::toupper(static_cast<unsigned char>(letter)));
        char lower = static_cast<char>(std::tolower(static_cast<unsigned char>(letter)));

        if (shift) {
            element_prefix = upper; return true;
        }

        bool had_prefix = element_prefix != 0;

        std::string symbol = had_prefix ? std::string{ element_prefix, lower } : std::string(1, upper);

        element_prefix = 0;

        if (get_atom_info(symbol).z <= 0) return had_prefix;

        setActiveElement(symbol);

        if (!selected_atoms.empty()) replaceSelectedElements(symbol);

        return true;
    }

    /// Sets the Cartesian coordinates of a single atom in the active frame and updates covalent bonds.
    void setAtomPosition(int index, const vec3& position) {
        Geometry* geom = trajectory.currentGeometry();

        if (!geom || index < 0 || index >= static_cast<int>(geom->getAtoms().size())) return;

        pushUndoState();

        std::vector<Geometry::Atom> atoms = geom->getAtoms();

        atoms[index].position = position;

        geom->setAtoms(std::move(atoms)); geom->rebind(bonds);
    }

    /// Rotates a group of atoms in place around a pivot point using the supplied rotation matrix.
    static void rotateAtomGroup(std::vector<Geometry::Atom>& atoms, const std::vector<int>& group, const vec3& pivot, const mat4& rot) {
        for (int idx : group) {
            atoms[idx].position = pivot + (rot * vec4(atoms[idx].position - pivot, 0.0f)).xyz();
        }
    }

    /// Adjusts the interatomic distance between two atoms by translating the second atom (and optionally its subtree) along the bond vector.
    void setBondDistance(int idx_a, int idx_b, float target_dist) {
        Geometry* geom = trajectory.currentGeometry();

        if (!geom || target_dist <= 0.05f) return;

        const auto& cur = geom->getAtoms(); int n = static_cast<int>(cur.size());

        if (idx_a < 0 || idx_a >= n || idx_b < 0 || idx_b >= n || idx_a == idx_b) return;

        vec3 delta = cur[idx_b].position - cur[idx_a].position; float len = length(delta);

        if (len <= 1e-5f) return;

        vec3 shift = (cur[idx_a].position + (delta / len) * target_dist) - cur[idx_b].position;

        std::vector<int> group = move_connected ? geom->getConnectedSubtree({ idx_b }, { idx_a }, bonds.tolerance) : std::vector<int>{ idx_b };

        pushUndoState();

        std::vector<Geometry::Atom> atoms = cur;

        for (int idx : group) atoms[idx].position += shift;

        geom->setAtoms(std::move(atoms)); geom->rebind(bonds);
    }

    /// Adjusts the bond angle (1-2-3) in degrees by rotating the third atom (and optionally its subtree) about the vertex normal.
    void setBondAngle(int idx_a, int idx_b, int idx_c, float target_deg) {
        Geometry* geom = trajectory.currentGeometry();

        if (!geom) return;

        const auto& cur = geom->getAtoms(); int n = static_cast<int>(cur.size());

        if (idx_a < 0 || idx_a >= n || idx_b < 0 || idx_b >= n || idx_c < 0 || idx_c >= n) return;

        if (idx_a == idx_b || idx_b == idx_c || idx_a == idx_c) return;

        vec3 u = cur[idx_a].position - cur[idx_b].position;
        vec3 v = cur[idx_c].position - cur[idx_b].position;

        vec3 cr = cross(u, v);

        if (length(u) <= 1e-5f || length(v) <= 1e-5f || length(cr) <= 1e-5f) return;

        float current_rad = computeAngle(cur[idx_a].position, cur[idx_b].position, cur[idx_c].position);

        float delta_rad = radians(std::clamp(target_deg, 1.0f, 179.0f)) - current_rad;

        mat4 rot = rotate(mat4(1.0f), delta_rad, normalize(cr));

        std::vector<int> group = move_connected ? geom->getConnectedSubtree({ idx_c }, { idx_a, idx_b }, bonds.tolerance) : std::vector<int>{ idx_c };

        pushUndoState();

        std::vector<Geometry::Atom> atoms = cur;

        rotateAtomGroup(atoms, group, cur[idx_b].position, rot);

        geom->setAtoms(std::move(atoms)); geom->rebind(bonds);
    }

    /// Adjusts the dihedral angle (1-2-3-4) in degrees by rotating the fourth atom (and optionally the 3-side moiety) about the 2-3 bond axis.
    void setDihedralAngle(int idx_a, int idx_b, int idx_c, int idx_d, float target_deg) {
        Geometry* geom = trajectory.currentGeometry();

        if (!geom) return;

        const auto& cur = geom->getAtoms(); int n = static_cast<int>(cur.size());

        if (idx_a < 0 || idx_a >= n || idx_b < 0 || idx_b >= n || idx_c < 0 || idx_c >= n || idx_d < 0 || idx_d >= n) return;

        if (idx_a == idx_b || idx_a == idx_c || idx_a == idx_d || idx_b == idx_c || idx_b == idx_d || idx_c == idx_d) return;

        const auto torsion = computeDihedral(cur[idx_a].position, cur[idx_b].position, cur[idx_c].position, cur[idx_d].position);

        if (!torsion) return;

        float delta_rad = radians(target_deg) - torsion->angle;

        mat4 rot = rotate(mat4(1.0f), delta_rad, torsion->axis);

        std::vector<int> group = move_connected ? geom->getConnectedSubtree({ idx_c, idx_d }, { idx_a, idx_b }, bonds.tolerance) : std::vector<int>{ idx_d };

        pushUndoState();

        std::vector<Geometry::Atom> atoms = cur;

        rotateAtomGroup(atoms, group, cur[idx_c].position, rot);

        geom->setAtoms(std::move(atoms)); geom->rebind(bonds);
    }

    /// Adjusts the selected bond distance, angle, or dihedral by a scroll step, returning false if no 2-4 atom selection is active.
    bool adjustSelectedInternalCoord(float delta) {
        const Geometry* geom = trajectory.currentGeometry();

        size_t count = selected_atoms.size();

        if (!geom || count < 2 || count > 4) return false;

        const auto& atoms = geom->getAtoms(); int n = static_cast<int>(atoms.size());

        for (int idx : selected_atoms) if (idx < 0 || idx >= n) return false;

        if (count == 2) {
            float d = length(atoms[selected_atoms[1]].position - atoms[selected_atoms[0]].position);

            setBondDistance(selected_atoms[0], selected_atoms[1], std::max(0.10f, d + delta * 0.05f));

            return true;
        }

        if (count == 3) {
            float th = computeAngle(atoms[selected_atoms[0]].position, atoms[selected_atoms[1]].position, atoms[selected_atoms[2]].position);

            setBondAngle(selected_atoms[0], selected_atoms[1], selected_atoms[2], degrees(th) + delta * 2.0f);

            return true;
        }

        const auto torsion = computeDihedral(atoms[selected_atoms[0]].position, atoms[selected_atoms[1]].position,
                                             atoms[selected_atoms[2]].position, atoms[selected_atoms[3]].position);

        if (!torsion) return false;

        setDihedralAngle(selected_atoms[0], selected_atoms[1], selected_atoms[2], selected_atoms[3], degrees(torsion->angle) + delta * 5.0f);

        return true;
    }

    /// Translates the selected atoms by a 0.05 A step along screen-aligned axes, recording undo only on the first key press.
    void nudgeSelection(float right, float up, bool repeat) {
        if (selected_atoms.empty() || !trajectory.currentGeometry()) return;

        if (!repeat) pushUndoState();

        moveAtomGroup(selected_atoms, (camera.getRight() * right + camera.getUp() * up) * 0.05f);
    }

    /// Steps the molecular drawing style cyclically and refreshes the automatic isovalue that depends on atom sizes.
    void cycleViewStyle(int step) {
        style = cycleEnum(style, step); refreshAutomaticOrbitalIsovalue();
    }

    /// Steps the covalent bond topology cyclically and rebuilds the bond cylinders of all frames.
    void cycleBondStyle() {
        bonds.style = cycleEnum(bonds.style, 1); trajectory.rebind(bonds);
    }

    /// Checks whether any reversible geometry edits exist on the undo stack.
    bool canUndo() const { return !undo_stack.empty(); }

    /// Checks whether any undone geometry edits exist on the redo stack.
    bool canRedo() const { return !redo_stack.empty(); }

    /// Records the current geometry frame and selection onto the undo stack and clears redo history.
    void pushUndoState() {
        if (undo_stack.size() >= kMaxHistory) {
            undo_stack.erase(undo_stack.begin());
        }

        undo_stack.push_back(captureSnapshot()); redo_stack.clear();
    }

    /// Reverts the most recent geometry edit and pushes the active state onto the redo stack.
    bool undo() {
        if (undo_stack.empty()) return false;

        redo_stack.push_back(captureSnapshot());

        HistorySnapshot target = std::move(undo_stack.back());

        undo_stack.pop_back();

        applySnapshot(target);

        return true;
    }

    /// Reapplies the most recently undone geometry edit and pushes the active state onto the undo stack.
    bool redo() {
        if (redo_stack.empty()) return false;

        undo_stack.push_back(captureSnapshot());

        HistorySnapshot target = std::move(redo_stack.back());

        redo_stack.pop_back();

        applySnapshot(target);

        return true;
    }

    /// Clears all recorded undo and redo geometry history snapshots.
    void clearHistory() {
        undo_stack.clear();
        redo_stack.clear();
    }

    /// Places an atom of the active element where the placement preview under the cursor predicts, leaving the selection unchanged.
    void addAtomAtCursor(float mouse_x, float mouse_y) {
        const PlacementPreview preview = previewPlacement(mouse_x, mouse_y);

        if (!preview.valid) return;

        pushUndoState();

        Geometry* geom = trajectory.ensureCurrentGeometry();

        geom->addAtom(active_element, preview.position); geom->rebind(bonds);
    }

    /// Predicts where a click places an atom: bonded to an unselected atom along a VSEPR direction, or free on the target depth plane.
    PlacementPreview previewPlacement(float mouse_x, float mouse_y) const {
        PlacementPreview preview; const Geometry* geom = trajectory.currentGeometry();

        const int base = pickAtom(mouse_x, mouse_y); const Ray ray = castRay(mouse_x, mouse_y);

        if (active_element.empty() || (base >= 0 && isAtomSelected(base))) return preview;

        if (base >= 0) preview.position = bondedPosition(*geom, base, mouse_x, mouse_y);

        else if (!selected_atoms.empty() || !ray.intersectPlane(camera.target, camera.getForward(), preview.position)) return preview;

        preview.valid = true; preview.base = base; preview.clash = geom ? crowdedAtom(*geom, preview.position, base) : -1;

        return preview;
    }

    /// Returns the position of a new atom of the active element at the covalent bond length along the VSEPR direction nearest the cursor.
    vec3 bondedPosition(const Geometry& geom, int base, float mouse_x, float mouse_y) const {
        const Geometry::Atom& atom = geom.getAtoms()[base]; vec3 cursor; const Ray ray = castRay(mouse_x, mouse_y);

        vec3 hint = ray.intersectPlane(atom.position, camera.getForward(), cursor) ? cursor - atom.position : vec3(0.0f);

        hint = length(hint) > 1e-4f ? normalize(hint) : camera.getRight();

        const float bond_length = 0.01f * (atom.covalent + get_atom_info(active_element).covalent);

        return atom.position + newBondDirection(geom, base, hint) * bond_length;
    }

    /// Returns the unit direction of a new bond on an atom from its perceived neighbors, valence, and a hint direction.
    vec3 newBondDirection(const Geometry& geom, int base, const vec3& hint) const {
        const auto& atoms = geom.getAtoms(); const Geometry::Valence& valence = geom.perceiveValence(bonds.tolerance);

        std::vector<vec3> bonded; vec3 plane_ref(0.0f);

        for (int j : valence.neighbors[base]) {
            bonded.push_back(normalize(atoms[j].position - atoms[base].position));

            for (int k : valence.neighbors[j]) if (k != base && length(plane_ref) == 0.0f) plane_ref = atoms[k].position - atoms[j].position;
        }

        const int domains = electronDomains(atoms[base].symbol, static_cast<int>(bonded.size()), valence.order_sum[base]);

        return bondDirection(bonded, domains, hint, plane_ref);
    }

    /// Returns the first atom other than the bonding partner closer than 65 % of the covalent contact distance, or -1 if none.
    int crowdedAtom(const Geometry& geom, const vec3& position, int partner) const {
        const float covalent = get_atom_info(active_element).covalent; const auto& atoms = geom.getAtoms();

        for (int i = 0; i < static_cast<int>(atoms.size()); ++i) {
            if (i != partner && length(atoms[i].position - position) < 0.0065f * (atoms[i].covalent + covalent)) return i;
        }

        return -1;
    }

    /// Refreshes the placement preview under the cursor once per frame, cleared while dragging, box selecting, or over the GUI.
    void updatePreview() {
        const bool idle = isPlacing() && !mouse.dragging_atoms && !mouse.box_selecting && !gui.wantsCaptureMouse() && !gui.isAnyDialogOpen();

        preview = idle ? previewPlacement(mouse.last_x, mouse.last_y) : PlacementPreview{};
    }

    /// Checks whether edit mode places atoms on click, which requires a chosen element.
    bool isPlacing() const {
        return add_mode && !active_element.empty();
    }

    /// Changes the element of every selected atom in one undo step and perceives the covalent bonds of the new elements.
    void replaceSelectedElements(const std::string& symbol) {
        Geometry* geom = trajectory.currentGeometry();

        if (!geom || selected_atoms.empty()) return;

        pushUndoState();

        for (int idx : selected_atoms) geom->setElement(idx, symbol);

        geom->rebind(bonds);

        gui.notify("Changed " + std::to_string(selected_atoms.size()) + " atom(s) to " + symbol + ", undo to revert");
    }

    /// Saturates the open valences of the selected heavy atoms, or of every atom without a selection, with hydrogens along VSEPR directions.
    void addHydrogens() {
        Geometry* geom = trajectory.currentGeometry();

        if (!geom) return;

        std::vector<int> targets = selected_atoms; const int natoms = static_cast<int>(geom->getAtoms().size());

        if (targets.empty()) for (int i = 0; i < natoms; ++i) targets.push_back(i);

        const vec3 hint = normalize(camera.getRight() + camera.getUp() * 0.5f); const float covalent = get_atom_info("H").covalent;

        const Geometry::Valence valence = geom->perceiveValence(bonds.tolerance); int added = 0;

        for (int idx : targets) {
            if (idx < 0 || idx >= natoms || geom->getAtoms()[idx].symbol == "H") continue;

            const int missing = elementValence(geom->getAtoms()[idx].symbol).valence - valence.order_sum[idx];

            for (int k = 0; k < missing; ++k) {
                if (added++ == 0) pushUndoState();

                const Geometry::Atom atom = geom->getAtoms()[idx];

                geom->addAtom("H", atom.position + newBondDirection(*geom, idx, hint) * (0.01f * (atom.covalent + covalent)));
            }
        }

        if (added > 0) geom->rebind(bonds);

        gui.notify(added > 0 ? "Added " + std::to_string(added) + " hydrogen(s)" : std::string("All valences are already saturated"));
    }

    /// Removes all currently selected atoms from the active geometry frame and updates covalent bonds.
    void deleteSelectedAtoms() {
        if (selected_atoms.empty()) return;

        Geometry* geom = trajectory.currentGeometry();

        if (!geom) return;

        int natoms = static_cast<int>(geom->getAtoms().size());

        bool any_valid = std::any_of(selected_atoms.begin(), selected_atoms.end(), [natoms](int i) {
            return i >= 0 && i < natoms;
        });

        if (!any_valid) return;

        pushUndoState();

        geom->removeAtoms(selected_atoms);

        geom->rebind(bonds);

        clearSelection(); focus_atoms.clear();
    }

    /// Restores the active geometry frame to its loaded atom positions and updates covalent bonds.
    void resetGeometry() {
        Geometry* geom = trajectory.currentGeometry();

        if (!geom || !geom->canReset()) return;

        pushUndoState();

        geom->resetPositions();

        geom->rebind(bonds);

        clearSelection();
    }

    /// Clears the collection of currently selected atom indices.
    void clearSelection() {
        selected_atoms.clear();

        mouse.dragging_atoms = false;
        mouse.drag_moved     = false;
    }

    /// Selects every atom in the active geometry frame.
    void selectAllAtoms() {
        const Geometry* geom = trajectory.currentGeometry();

        if (!geom) return;

        const size_t n = geom->getAtoms().size();

        selected_atoms.resize(n);

        for (size_t i = 0; i < n; ++i) selected_atoms[i] = static_cast<int>(i);
    }

    /// Restores illumination intensities, shading parameters, and light direction offset to default presets.
    void resetLighting() {
        lighting = {};

        if (!smooth_shading) {
            smooth_shading = true; mesh_dirty = true;
        }
    }

    /// Restores representation style, atom scale, mesh tessellation, background, and screenshot defaults.
    void resetStyle() {
        style = ViewStyle::BallAndStick;

        atom_scale = 1.0f;

        background = {};

        if (sphere_subdivisions != 3 || cylinder_sectors != 24) {
            sphere_subdivisions = 3; cylinder_sectors = 24; mesh_dirty = true;
        }

        refreshAutomaticOrbitalIsovalue();
    }

    /// Restores orbital opacity, lobe colors, and automatic isovalue calculation to default presets.
    void resetOrbitalStyle() {
        auto_orbital_isovalue = true;

        orbital_style = {};

        refreshAutomaticOrbitalIsovalue();

        orbital_mesh_dirty = true;
    }

    /// Centers the camera on the active molecular centroid and adjusts orbit distance to fill the viewport.
    void fitCamera() {
        const Geometry* geom = trajectory.currentGeometry();

        if (!geom || geom->getAtoms().empty()) {
            resetCamera(); return;
        }

        camera.target = geom->getCenter(); focus_atoms.clear();

        camera.distance = std::clamp(computeFitCameraDistance(camera.target), 0.5f, camera.z_far);
    }

    /// Restores the default camera framing and releases any atom-centered orbit focus.
    void resetCamera() {
        camera.reset(); focus_atoms.clear();
    }

    /// Computes the geometric centroid of an atom index group in the active frame, returning false if any index is invalid.
    bool computeGroupCentroid(const std::vector<int>& group, vec3& centroid) const {
        const Geometry* geom = trajectory.currentGeometry();

        if (!geom || group.empty()) return false;

        const auto& atoms = geom->getAtoms(); centroid = vec3(0.0f);

        for (int idx : group) {
            if (idx < 0 || idx >= static_cast<int>(atoms.size())) return false;

            centroid += atoms[idx].position;
        }

        centroid = centroid / static_cast<float>(group.size());

        return true;
    }

    /// Returns the camera orbit pivot: the focused atoms' centroid when set, otherwise the molecular centroid or the view target.
    vec3 getOrbitPivot() const {
        vec3 pivot;

        if (computeGroupCentroid(focus_atoms, pivot)) return pivot;

        const Geometry* geom = trajectory.currentGeometry();

        return geom && !geom->getAtoms().empty() ? geom->getCenter() : camera.target;
    }

    /// Centers the camera target on the selected atoms and makes their centroid the persistent orbit pivot.
    void focusSelection() {
        vec3 centroid;

        if (!computeGroupCentroid(selected_atoms, centroid)) return;

        focus_atoms = selected_atoms; camera.target = centroid;
    }

    /// Zooms by an exponential wheel step while keeping the scene point under the cursor fixed on screen (exact on the target plane).
    void zoomAtCursor(float delta, float mouse_x, float mouse_y) {
        vec3 anchor;

        bool hit = castRay(mouse_x, mouse_y).intersectPlane(camera.target, camera.getForward(), anchor);

        float old_distance = camera.distance;

        camera.zoom(delta);

        if (hit && old_distance > 0.0f) camera.target += (anchor - camera.target) * (1.0f - camera.distance / old_distance);
    }

    /// Selects every atom whose projected screen position lies inside a cursor rectangle, replacing or extending the selection.
    void boxSelect(float x0, float y0, float x1, float y1, bool additive) {
        const Geometry* geom = trajectory.currentGeometry();

        if (!geom) return;

        if (!additive) selected_atoms.clear();

        float min_x = std::min(x0, x1), max_x = std::max(x0, x1), min_y = std::min(y0, y1), max_y = std::max(y0, y1);

        const auto& atoms = geom->getAtoms();

        for (size_t i = 0; i < atoms.size(); ++i) {
            float sx = 0.0f, sy = 0.0f; int idx = static_cast<int>(i);

            if (!projectToScreen(atoms[i].position, sx, sy) || sx < min_x || sx > max_x || sy < min_y || sy > max_y) continue;

            if (!isAtomSelected(idx)) selected_atoms.push_back(idx);
        }
    }

    /// Toggles the GLFW window between windowed and primary-monitor fullscreen display modes.
    void toggleFullscreen() {
        if (!window) return;

        if (fullscreen) {
            glfwSetWindowMonitor(window, nullptr, windowed_x, windowed_y, windowed_w, windowed_h, 0);
        }

        else {
            glfwGetWindowPos(window, &windowed_x, &windowed_y);

            glfwGetWindowSize(window, &windowed_w, &windowed_h);

            GLFWmonitor* monitor = glfwGetPrimaryMonitor();

            const GLFWvidmode* mode = monitor ? glfwGetVideoMode(monitor) : nullptr;

            if (monitor && mode) glfwSetWindowMonitor(window, monitor, 0, 0, mode->width, mode->height, mode->refreshRate);
        }

        fullscreen = !fullscreen;
    }

    /// Restores covalent bonding parameters, bond style, and bond color to default presets and rebinds trajectories.
    void resetBonds() {
        bonds = {};

        trajectory.rebind(bonds);

        if (style == ViewStyle::Licorice) refreshAutomaticOrbitalIsovalue();
    }

    /// Queues an immediate timestamped PNG screenshot capture without opening a file dialog.
    void triggerQuickScreenshot() {
        std::time_t raw_time = std::time(nullptr);

        std::tm* time_info = std::localtime(&raw_time);

        char time_buf[64];

        std::strftime(time_buf, sizeof(time_buf), "screenshot_%Y%m%d_%H%M%S.png", time_info);

        pending_screenshot_path = time_buf;
    }

private:
    /// Lowers compact contours using field samples outside the rendered atom spheres.
    float computeAutomaticOrbitalIsovalue() {
        auto& field = cube.fields[active_cube_field];

        const auto& range = field.getIsovalueRange();

        const Geometry* geom = trajectory.currentGeometry();

        if (!geom || geom->getAtoms().empty() || style == ViewStyle::Wireframe || range.automatic <= 0.0f) return range.automatic;

        constexpr float kExposedFraction = 0.5f; float exposed_peak = 0.0f;

        const auto& atoms = geom->getAtoms();

        const size_t nz = cube.nz, plane = static_cast<size_t>(cube.ny) * nz;

        for (size_t i = 0; i < field.values.size(); ++i) {
            const float value = field.electron_density ? field.values[i] : std::abs(field.values[i]);

            if (!(value > exposed_peak) || !std::isfinite(value)) continue;

            const vec3 point = cube.gridPos(static_cast<int>(i / plane), static_cast<int>(i % plane / nz), static_cast<int>(i % nz));

            const bool occluded = std::any_of(atoms.begin(), atoms.end(), [&](const Geometry::Atom& atom) {
                const vec3 delta = point - atom.position;

                const float radius = getAtomRenderRadius(atom);

                return dot(delta, delta) <= radius * radius;
            });

            if (occluded) continue;

            exposed_peak = value;

            if (kExposedFraction * exposed_peak >= range.automatic) return range.automatic;
        }

        if (exposed_peak <= range.minimum) return range.lower;

        return std::clamp(kExposedFraction * exposed_peak, range.minimum, range.automatic);
    }

    /// Verifies that the atomic composition and coordinates in a cube file match the active geometry frame.
    bool cubeMatchesGeometry(const CubeData& loaded) const {
        const Geometry* geom = trajectory.currentGeometry();

        if (!geom) return true;

        const auto& cur_atoms  = geom->getAtoms(); const auto& cube_atoms = loaded.geometry.getAtoms();

        if (cur_atoms.size() != cube_atoms.size()) return false;

        const vec3 offset = trajectory.getCenterOffset();

        constexpr float kPosTolSq = 1e-2f * 1e-2f;

        for (size_t i = 0; i < cur_atoms.size(); ++i) {
            if (cur_atoms[i].symbol != cube_atoms[i].symbol) return false;

            vec3 delta = (cube_atoms[i].position + offset) - cur_atoms[i].position;

            if (dot(delta, delta) > kPosTolSq) return false;
        }

        return true;
    }

    /// Computes the camera distance from a target point so the active molecular geometry fills most of the viewport.
    float computeFitCameraDistance(const vec3& target) const {
        const Geometry* geom = trajectory.currentGeometry();

        if (!geom || geom->getAtoms().empty()) return 6.0f;

        float tan_y = std::tan(radians(camera.fov_deg) * 0.5f);

        float aspect = (height > 0) ? static_cast<float>(width) / static_cast<float>(height) : 1.0f;

        float tan_x = tan_y * std::max(0.25f, aspect);

        const vec3 right = camera.getRight(), up = camera.getUp(), back = camera.getBack();

        constexpr float kFillFraction = 0.85f;

        float dist = 0.0f;

        for (const auto& atom : geom->getAtoms()) {
            vec3 rel = atom.position - target;

            float x = std::abs(dot(rel, right)), y = std::abs(dot(rel, up)), z = dot(rel, back);

            float r = getAtomRenderRadius(atom);

            float z_off = (camera.projection == ProjectionMode::Perspective) ? z : 0.0f;

            float req_x = z_off + (x + r) / (kFillFraction * tan_x);
            float req_y = z_off + (y + r) / (kFillFraction * tan_y);

            float req_z = z + r + camera.z_near * 2.0f;

            dist = std::max({ dist, req_x, req_y, req_z });
        }

        return std::max(0.5f, dist);
    }

    /// Computes the initial camera distance around the origin for the default orientation.
    float computeInitialCameraDistance() const {
        return computeFitCameraDistance(vec3(0.0f));
    }

    /// Resets camera framing, filename, and editing history after loading a molecular structure or cube file.
    void resetViewportForTrajectory(const std::string& new_path) {
        if (gui.isDialogOpen(FileDialogKind::SaveGeometry) || gui.isDialogOpen(FileDialogKind::SaveTrajectory)) gui.closeDialog();

        filename = new_path;

        resetCamera();

        float camera_dist = computeInitialCameraDistance();

        camera.distance         = camera_dist;
        camera.initial_distance = camera_dist;

        last_reported_frame = -1;

        add_mode = false;

        clearHistory(); clearSelection();
    }

    /// Captures the active trajectory frame atoms and selection indices into a history snapshot.
    HistorySnapshot captureSnapshot() const {
        HistorySnapshot snap;

        if (const Geometry* geom = trajectory.currentGeometry()) {
            snap.frame_index = trajectory.currentFrame();
            snap.atoms       =          geom->getAtoms();
        }

        snap.selected_atoms = selected_atoms;

        return snap;
    }

    /// Restores geometry atoms, covalent connectivity, and selection state from a history snapshot.
    void applySnapshot(const HistorySnapshot& snap) {
        if (snap.frame_index < 0) {
            trajectory.clear();
        }

        else {
            if (!trajectory.empty()) {
                trajectory.setPaused(true); trajectory.setFrame(snap.frame_index);
            }

            Geometry* geom = trajectory.ensureCurrentGeometry();

            geom->setAtoms(snap.atoms);

            geom->rebind(bonds);
        }

        selected_atoms = snap.selected_atoms;

        mouse.dragging_atoms = false;
        mouse.drag_moved     = false;
    }
};
