#pragma once

#include "viewer_build.hpp"
#include "viewer_cube.hpp"
#include "viewer_forcefield.hpp"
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
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

/// Specifies the geometric rendering topology for atomic spheres and molecular bond cylinders.
enum class ViewStyle {
    BallAndStick = 0,
    SpaceFilling = 1,
    Wireframe    = 2,
    Licorice     = 3,
    Count
};

/// Selects how atoms and bonds are drawn: as exact ray-cast spheres and cylinders, or as tessellated meshes with smooth or flat normals.
enum class AtomGeometry {
    RayCast    = 0,
    SmoothMesh = 1,
    FlatMesh   = 2,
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

    float fov_deg = 0.0f;
    float z_near  = 0.0f;
    float z_far   = 0.0f;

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

/// Sky-ground environment and a camera-relative disk key light on a GGX material, with soft shadows, occlusion, fog, and outlines.
struct LightingSettings {
    float ambient          = 0.0f;
    float key              = 0.0f;
    float specular         = 0.0f;
    float roughness        = 0.0f;
    float hemi             = 0.0f;
    float shadow           = 0.0f;
    float softness         = 0.0f;
    float depth_cueing     = 0.0f;
    float occlusion        = 0.0f;
    float occlusion_radius = 0.0f;
    float outline          = 0.0f;

    vec3 offset = vec3(0.0f);
};

/// Viewport clear color, depth-cueing fog color, selection halo color, and PNG export transparency and supersampling factor.
struct BackgroundSettings {
    static constexpr float kMaxScreenshotScale = 8.0f;

    vec3 color     = vec3(0.0f);
    vec3 fog       = vec3(0.0f);
    vec3 selection = vec3(0.0f);

    bool fog_matches = false;

    bool  transparent      = false;
    float screenshot_scale =  1.0f;
};

/// Face-on and grazing-angle opacity, interior absorption per angstrom, and signed-lobe colors of the orbital or density isosurfaces.
struct OrbitalStyle {
    static constexpr float kOpaque = 0.999f;

    float opacity      = 0.0f;
    float edge_opacity = 0.0f;
    float absorption   = 0.0f;

    vec3 pos_color = vec3(0.0f);
    vec3 neg_color = vec3(0.0f);
};

/// Atoms a click would place in edit mode, the atom they bond to, the hydrogen they replace, and the existing atom they crowd.
struct PlacementPreview {
    bool valid = false; int clash = -1; int base = -1; int replace = -1; std::vector<std::pair<std::string, vec3>> atoms;
};

/// Maintains dynamic state for camera projection, molecular trajectory playback, and GUI overlay.
struct ViewerState {
    static constexpr size_t kMaxHistory = 100;

    GLFWwindow* window = nullptr;

    int width  = 0;
    int height = 0;

    int max_image_size = 16384;

    int win_width  = 1280;
    int win_height =  720;

    int windowed_x =    0;
    int windowed_y =    0;
    int windowed_w = 1280;
    int windowed_h =  720;

    bool fullscreen = false;

    std::string filename; std::string cube_filename; std::string pending_screenshot_path; std::string last_error;

    OrbitCamera camera;
    MouseState   mouse;

    ViewStyle style = ViewStyle::BallAndStick;

    BondSettings               bonds;
    LightingSettings        lighting;
    BackgroundSettings    background;
    OrbitalStyle       orbital_style;

    int sphere_subdivisions = 0;
    int cylinder_sectors    = 0;

    AtomGeometry geometry = AtomGeometry::RayCast;

    bool mesh_dirty = false;

    bool show_atom_labels     = false;
    bool show_measurements_3d =  true;

    float atom_scale = 0.0f;

    Trajectory trajectory;

    CubeData cube;

    Mesh pos_lobe_mesh;
    Mesh neg_lobe_mesh;

    bool show_orbital          = false;
    bool orbital_mesh_dirty    = false;
    bool auto_orbital_isovalue =  true;

    int active_cube_field =  0;
    int cube_charge       =  0;
    int cube_frame        = -1;

    bool cube_generalized = false;

    float automatic_orbital_isovalue = 0.00f;
    float manual_orbital_isovalue    = 0.00f;

    ViewerGui gui;

    const ViewerHost* host = nullptr;

    uint64_t trajectory_generation = 0;

    int   last_reported_frame =    -1;
    float last_reported_wait  =  0.0f;

    bool last_reported_pause = false;

    std::vector<int> selected_atoms;
    std::vector<int>    focus_atoms;

    std::vector<HistorySnapshot> undo_stack;
    std::vector<HistorySnapshot> redo_stack;

    bool add_mode       = false;
    bool move_connected =  true;

    std::string active_element; int active_fragment = -1; bool auto_hydrogens = true;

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
            last_error = "The cube geometry in '" + cube_path + "' does not match the opened molecule.";

            return false;
        }

        loaded.origin += trajectory.getCenterOffset();

        cube = std::move(loaded); cube_filename = cube_path; show_orbital = true; cube_charge = 0; cube_generalized = false;

        cube_frame = trajectory.currentFrame();

        selectHomoField();

        return true;
    }

    /// Copies the camera and graphics from the state to a view when saving, or from a view to the state otherwise.
    void syncView(ViewerView& view, bool saving) {
        const auto link = [saving](auto& own, auto& other) {
            if (saving) other = static_cast<std::decay_t<decltype(other)>>(own);

            else own = static_cast<std::decay_t<decltype(own)>>(other);
        };

        const auto link3 = [&link](vec3& own, float* other) {
            link(own.x, other[0]); link(own.y, other[1]); link(own.z, other[2]);
        };

        link(width, view.size[0]); link(height, view.size[1]);

        link(camera.orientation.w, view.camera.orientation[0]);
        link(camera.orientation.x, view.camera.orientation[1]);
        link(camera.orientation.y, view.camera.orientation[2]);
        link(camera.orientation.z, view.camera.orientation[3]);

        link3(camera.target, view.camera.target);

        link(camera.distance,   view.camera.distance  );
        link(camera.fov_deg,    view.camera.fov       );
        link(camera.z_near,     view.camera.near_plane);
        link(camera.z_far,      view.camera.far_plane );
        link(camera.projection, view.camera.projection);

        link(style,               view.atoms.style              );
        link(atom_scale,          view.atoms.scale              );
        link(geometry,            view.atoms.geometry           );
        link(sphere_subdivisions, view.atoms.sphere_subdivisions);
        link(cylinder_sectors,    view.atoms.cylinder_sectors   );
        link(show_atom_labels,    view.atoms.labels             );

        link(bonds.style,      view.bonds.style     );
        link(bonds.radius,     view.bonds.radius    );
        link(bonds.tolerance,  view.bonds.tolerance );
        link(bonds.blend,      view.bonds.blend     );
        link(bonds.gradient,   view.bonds.gradient  );
        link(bonds.lock_first, view.bonds.lock_first);

        link3(bonds.color, view.bonds.color);

        link(lighting.ambient,          view.lighting.ambient         );
        link(lighting.key,              view.lighting.key             );
        link(lighting.specular,         view.lighting.specular        );
        link(lighting.roughness,        view.lighting.roughness       );
        link(lighting.hemi,             view.lighting.hemi            );
        link(lighting.shadow,           view.lighting.shadow          );
        link(lighting.softness,         view.lighting.softness        );
        link(lighting.depth_cueing,     view.lighting.depth_cueing    );
        link(lighting.occlusion,        view.lighting.occlusion       );
        link(lighting.occlusion_radius, view.lighting.occlusion_radius);
        link(lighting.outline,          view.lighting.outline         );

        link3(lighting.offset, view.lighting.offset);

        link3(background.color,     view.background.color    );
        link3(background.fog,       view.background.fog      );
        link3(background.selection, view.background.selection);

        link(background.fog_matches, view.background.fog_matches);

        link(show_orbital,               view.orbital.visible     );
        link(orbital_style.opacity,      view.orbital.opacity     );
        link(orbital_style.edge_opacity, view.orbital.edge_opacity);
        link(orbital_style.absorption,   view.orbital.absorption  );

        link3(orbital_style.pos_color, view.orbital.positive);
        link3(orbital_style.neg_color, view.orbital.negative);

        link(background.screenshot_scale, view.write.scale      );
        link(background.transparent,      view.write.transparent);
    }

    /// Changes the camera and graphics of the state through a view, such as by copying a group of values from the default one.
    template <typename F> void changeView(const F& change) {
        ViewerView view{}; syncView(view, true); change(view, *host->defaults); syncView(view, false);
    }

    /// Loads the files of a view and applies its camera and graphics, returning the message of an error or an empty string.
    std::string applyView(ViewerView view) {
        syncView(view, false);

        if (view.file && !loadFile(view.file)) return "FAILED TO LOAD INPUT FILE '" + std::string(view.file) + "' FOR VIEWER";

        if (view.frame >= 0 && view.file) {
            const int count = trajectory.frameCount();

            if (view.frame >= count) {
                return "FRAME " + std::to_string(view.frame) + " IS NOT AMONG THE " + std::to_string(count) + " FRAMES OF THE FILE";
            }

            trajectory.setFrame(view.frame); trajectory.setPaused(true);
        }

        if (view.cube && !loadCube(view.cube)) return "FAILED TO LOAD CUBE '" + std::string(view.cube) + "' FOR THE OPENED MOLECULE";

        if (view.orbital.field >= 0 && !cube.empty()) {
            const int field = view.orbital.field, count = static_cast<int>(cube.fields.size());

            if (field >= count) {
                return "FIELD " + std::to_string(field) + " IS NOT AMONG THE " + std::to_string(count) + " FIELDS OF THE CUBE";
            }

            setActiveCubeField(field);
        }

        if (view.orbital.isovalue > 0.0f) setManualOrbitalIsovalue(view.orbital.isovalue);

        syncView(view, false);

        if (std::abs(camera.orientation.length() - 1.0f) > 1e-6f) camera.orientation = normalize(camera.orientation);

        if (camera.distance <= 0.0f) camera.distance = computeFitCameraDistance(camera.target);

        return "";
    }

    /// Writes an input file that reproduces the current view of the opened files, returning whether it succeeded.
    bool saveView(const std::string& path) {
        if (!matchesFile()) {
            last_error = "The molecule differs from its file, so save it with 'Save Geometry...' and open it before saving the view.";

            return false;
        }

        ViewerView view{}; syncView(view, true);

        view.file = filename.c_str(); view.cube = !cube.empty() && cube_filename != filename ? cube_filename.c_str() : nullptr;

        view.frame = trajectory.currentFrame(); view.orbital.field = active_cube_field;

        view.orbital.isovalue = cube.empty() ? 0.0f : getOrbitalIsovalue();

        if (host->save_view(host->ctx, &view, path.c_str())) return true;

        last_error = "The view input '" + path + "' could not be written to disk.";

        return false;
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

        active_cube_field = 0; cube_charge = 0; cube_generalized = false; cube_frame = -1; orbital_mesh_dirty = false;
    }

    /// Clears loaded orbital cube data when trajectory playback or scrubbing moves to a different frame.
    void syncCubeFrame() {
        if (!cube.empty() && cube_frame >= 0 && trajectory.currentFrame() != cube_frame) clearCube();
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

        openTrajectory(std::move(new_traj), new_path);

        return true;
    }

    /// Opens a single structure under a display name, recentering the viewport and clearing previous orbital grids.
    void openGeometry(Geometry geom, const std::string& name) {
        openTrajectory(Trajectory::fromGeometry(std::move(geom), bonds), name);
    }

    /// Replaces the displayed trajectory under a display name, recentering the viewport and clearing previous orbital grids.
    void openTrajectory(Trajectory new_traj, const std::string& name) {
        trajectory = std::move(new_traj); clearCube(); resetViewportForTrajectory(name);
    }

    /// Closes the molecule, trajectory, and cube, which empties the undo history and returns to the start screen.
    void closeMolecule() {
        if (!trajectory.empty()) openTrajectory(Trajectory{}, "");
    }

    /// Copies the selected atoms, or the whole active frame without a selection, as XYZ text in file coordinates to the clipboard.
    void copyXyz() {
        const Geometry* geom = trajectory.currentGeometry();

        if (!geom || geom->getAtoms().empty()) return;

        const int natoms = static_cast<int>(geom->getAtoms().size()); std::vector<size_t> order; std::ostringstream os;

        for (int idx : selected_atoms) if (idx >= 0 && idx < natoms) order.push_back(static_cast<size_t>(idx));

        geom->save(os, -trajectory.getCenterOffset(), order); glfwSetClipboardString(window, os.str().c_str());

        const size_t count = order.empty() ? geom->getAtoms().size() : order.size();

        gui.notify("The XYZ coordinates of " + std::to_string(count) + " atoms were copied to the clipboard.");
    }

    /// Opens XYZ frames, or bare atom lines without the count and comment header, from the clipboard as a new molecule.
    void pasteXyz() {
        const char* text = glfwGetClipboardString(window);

        std::istringstream is(text ? text : ""); Trajectory pasted = Trajectory::load(is, "Clipboard", bonds);

        if (pasted.empty()) {
            Geometry geom = Geometry::loadAtomLines(text ? text : "");

            if (!geom.getAtoms().empty()) pasted = Trajectory::fromGeometry(std::move(geom), bonds);
        }

        if (pasted.empty()) {
            gui.notify("The clipboard holds no XYZ coordinates to paste."); return;
        }

        openTrajectory(std::move(pasted), "Clipboard"); gui.notify("The XYZ coordinates were pasted from the clipboard.");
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
        const bool was_dark = !lightBackground();

        changeView([](ViewerView& view, const ViewerView& defaults) { view.background = defaults.background; });

        if (was_dark) {
            background.color = vec3(0.94f, 0.95f, 0.97f); background.fog = vec3(0.70f, 0.72f, 0.76f);

            background.selection = vec3(0.10f); background.fog_matches = false;
        }

        lighting.depth_cueing = defaultDepthCueing();
    }

    /// Computes the screenshot size of the framebuffer supersampled by the scale, shrunk to the largest image the GPU renders.
    void screenshotSize(int& out_w, int& out_h) const {
        const float s = std::clamp(background.screenshot_scale, 1.0f, BackgroundSettings::kMaxScreenshotScale), limit = max_image_size;

        const float fit = std::min({ 1.0f, limit / (static_cast<float>(width) * s), limit / (static_cast<float>(height) * s) });

        out_w = std::clamp(static_cast<int>(std::lround(static_cast<float>(width)  * s * fit)), 1, max_image_size);
        out_h = std::clamp(static_cast<int>(std::lround(static_cast<float>(height) * s * fit)), 1, max_image_size);
    }

    /// Returns whether the background is light, judged by the sum of its color channels.
    bool lightBackground() const {
        return background.color.x + background.color.y + background.color.z >= 1.5f;
    }

    /// Returns the default depth cueing, which a light background lowers because fading toward its gray fog reads more strongly.
    float defaultDepthCueing() const {
        return (lightBackground() ? 0.6f : 1.0f) * host->defaults->lighting.depth_cueing;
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
        if (Geometry* geom = trajectory.currentGeometry()) refreshBonds(geom);
    }

    /// Perceives the bonds of an edited frame again, or relocks every frame to the first frame's bonds when they are locked.
    void refreshBonds(Geometry* geom) {
        geom->thawBonds();

        if (trajectory.bondsLocked()) trajectory.rebind(bonds); else geom->rebind(bonds);
    }

    /// Aborts an atom drag, restoring the positions recorded when it started without leaving a redo entry.
    void cancelAtomDrag() {
        const bool moved = mouse.drag_moved;

        mouse.dragging_atoms = false; mouse.drag_moved = false; mouse.press_valid = false;

        if (Geometry* geom = trajectory.currentGeometry()) refreshBonds(geom);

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

    /// Sets the element used for atom placement and adds a new element to the front of the recent elements, keeping their order stable.
    void setActiveElement(std::string symbol) {
        active_element = symbol; active_fragment = -1; element_prefix = 0;

        if (std::find(recent_elements.begin(), recent_elements.end(), symbol) != recent_elements.end()) return;

        recent_elements.insert(recent_elements.begin(), std::move(symbol));

        if (recent_elements.size() > 6) recent_elements.resize(6);
    }

    /// Interprets a typed letter as the element symbol to place, with Shift starting a two-letter symbol.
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
        recordUndo(captureSnapshot());
    }

    /// Records a geometry snapshot onto the undo stack, dropping the oldest beyond the history limit, and clears redo history.
    void recordUndo(HistorySnapshot snap) {
        if (undo_stack.size() >= kMaxHistory) undo_stack.erase(undo_stack.begin());

        undo_stack.push_back(std::move(snap)); redo_stack.clear();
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

    /// Places the previewed atoms under the cursor, refusing crowded spots unless placed freely, and optionally saturates a new element.
    void addAtomAtCursor(float mouse_x, float mouse_y, bool free) {
        const PlacementPreview preview = previewPlacement(mouse_x, mouse_y, free);

        if (!preview.valid) return;

        if (preview.clash >= 0 && !free) {
            gui.notify("Atom " + std::to_string(preview.clash + 1) + " is too close, so hold 'Alt' to place the atom anyway."); return;
        }

        pushUndoState();

        Geometry* geom = trajectory.ensureCurrentGeometry(); std::vector<int> placed;

        for (const auto& [symbol, position] : preview.atoms) {
            if (placed.empty() && preview.replace >= 0) {
                geom->setElement(preview.replace, symbol);

                geom->moveAtoms({ preview.replace }, position - geom->getAtoms()[preview.replace].position);

                placed.push_back(preview.replace);
            }

            else {
                placed.push_back(geom->addAtom(symbol, position));
            }
        }

        geom->rebind(bonds);

        if (auto_hydrogens && active_fragment < 0) saturateAtoms(placed);
    }

    /// Predicts the atoms a click places: replacing a clicked hydrogen, bonded to a clicked atom, or free on the target depth plane.
    PlacementPreview previewPlacement(float mouse_x, float mouse_y, bool free) const {
        PlacementPreview preview; const Geometry* geom = trajectory.currentGeometry(); const std::string anchor = anchorSymbol();

        int base = pickAtom(mouse_x, mouse_y); vec3 origin, dir = camera.getRight();

        if (anchor.empty() || (base >= 0 && isAtomSelected(base))) return preview;

        const bool on_plane = castRay(mouse_x, mouse_y).intersectPlane(camera.target, camera.getForward(), origin);

        if (base < 0 && (!selected_atoms.empty() || !on_plane)) return preview;

        if (base >= 0) {
            const auto& atoms = geom->getAtoms(); const auto& neighbors = geom->perceiveValence(bonds.tolerance).neighbors[base];

            if (!free && atoms[base].symbol == "H" && anchor != "H" && neighbors.size() == 1) {
                preview.replace = base; base = neighbors[0]; dir = normalize(atoms[preview.replace].position - atoms[base].position);
            }

            else {
                const vec3 hint = cursorHint(atoms[base].position, mouse_x, mouse_y);

                dir = free ? hint : newBondDirection(*geom, base, hint);
            }

            origin = atoms[base].position + dir * (0.01f * (atoms[base].covalent + get_atom_info(anchor).covalent));
        }

        const vec3 side = camera.getForward() - dir * dot(camera.getForward(), dir);

        const vec3 z = length(side) > 1e-4f ? normalize(side) : camera.getUp(), y = cross(z, dir);

        if (active_fragment < 0) preview.atoms.push_back({ anchor, origin });

        else {
            for (const FragmentAtom& a : fragmentTemplates()[active_fragment].atoms) {
                preview.atoms.push_back({ a.symbol, origin + dir * a.x + y * a.y });
            }
        }

        for (const auto& [symbol, position] : preview.atoms) {
            if (preview.clash < 0 && geom) preview.clash = crowdedAtom(*geom, symbol, position, base, preview.replace);
        }

        preview.valid = true; preview.base = base;

        return preview;
    }

    /// Returns the unit screen-plane direction from an atom center toward the cursor, or the camera right axis over the center.
    vec3 cursorHint(const vec3& center, float mouse_x, float mouse_y) const {
        vec3 cursor;

        const bool hit = castRay(mouse_x, mouse_y).intersectPlane(center, camera.getForward(), cursor) && length(cursor - center) > 1e-4f;

        return hit ? normalize(cursor - center) : camera.getRight();
    }

    /// Returns the unit direction of a new bond on an atom from its perceived neighbors, valence, and a hint direction.
    vec3 newBondDirection(const Geometry& geom, int base, const vec3& hint) const {
        const auto& atoms = geom.getAtoms(); const Geometry::Valence& valence = geom.perceiveValence(bonds.tolerance);

        std::vector<vec3> bonded; vec3 plane_ref(0.0f);

        for (int j : valence.neighbors[base]) {
            bonded.push_back(normalize(atoms[j].position - atoms[base].position));

            for (int k : valence.neighbors[j]) {
                if (k != base && length(plane_ref) == 0.0f) plane_ref = atoms[k].position - atoms[j].position;
            }
        }

        const int domains = electronDomains(atoms[base].symbol, static_cast<int>(bonded.size()), valence.order_sum[base]);

        return bondDirection(bonded, domains, hint, plane_ref);
    }

    /// Returns the first atom other than the two skipped ones closer than 65 % of the covalent contact distance, or -1 if none.
    int crowdedAtom(const Geometry& geom, const std::string& symbol, const vec3& position, int skip_a, int skip_b) const {
        const float covalent = get_atom_info(symbol).covalent; const auto& atoms = geom.getAtoms();

        for (int i = 0; i < static_cast<int>(atoms.size()); ++i) {
            if (i != skip_a && i != skip_b && length(atoms[i].position - position) < 0.0065f * (atoms[i].covalent + covalent)) return i;
        }

        return -1;
    }

    /// Refreshes the placement preview under the cursor once per frame (Alt places freely), cleared while dragging or over the GUI.
    void updatePreview() {
        const bool busy = mouse.dragging_atoms || mouse.box_selecting || gui.wantsCaptureMouse() || gui.isAnyDialogOpen();

        const bool idle = isPlacing() && !busy;

        const bool free = glfwGetKey(window, GLFW_KEY_LEFT_ALT) == GLFW_PRESS || glfwGetKey(window, GLFW_KEY_RIGHT_ALT) == GLFW_PRESS;

        preview = idle ? previewPlacement(mouse.last_x, mouse.last_y, free) : PlacementPreview{};
    }

    /// Checks whether edit mode places atoms on click, which requires a chosen element or fragment.
    bool isPlacing() const {
        return add_mode && (!active_element.empty() || active_fragment >= 0);
    }

    /// Returns the name of the element or fragment placed on click, or an empty string when none is chosen.
    std::string toolName() const {
        return active_fragment >= 0 ? fragmentTemplates()[active_fragment].name : active_element;
    }

    /// Returns the element of the first placed atom, which bonds to the clicked atom, or an empty string without a tool.
    std::string anchorSymbol() const {
        return active_fragment >= 0 ? fragmentTemplates()[active_fragment].atoms[0].symbol : active_element;
    }

    /// Chooses a functional group template as the placement tool instead of an element.
    void setActiveFragment(int index) {
        active_fragment = index; active_element.clear(); element_prefix = 0;
    }

    /// Drops the element or fragment so that clicks in edit mode select atoms instead of placing them.
    void dropTool() {
        active_element.clear(); active_fragment = -1;
    }

    /// Changes the element of every selected atom in one undo step and perceives the covalent bonds of the new elements.
    void replaceSelectedElements(const std::string& symbol) {
        Geometry* geom = trajectory.currentGeometry();

        if (!geom || selected_atoms.empty()) return;

        pushUndoState();

        for (int idx : selected_atoms) geom->setElement(idx, symbol);

        geom->rebind(bonds);

        const std::string count = std::to_string(selected_atoms.size());

        gui.notify("The element of " + count + " atoms was changed to '" + symbol + "', which 'Undo' reverts.");
    }

    /// Adds hydrogens along VSEPR directions to fill the open valences of the given heavy atoms, returning how many were added.
    int saturateAtoms(const std::vector<int>& targets) {
        Geometry* geom = trajectory.currentGeometry();

        if (!geom) return 0;

        const vec3 hint = normalize(camera.getRight() + camera.getUp() * 0.5f); const float covalent = get_atom_info("H").covalent;

        const Geometry::Valence valence = geom->perceiveValence(bonds.tolerance);

        const int natoms = static_cast<int>(valence.order_sum.size());

        int added = 0;

        for (int idx : targets) {
            if (idx < 0 || idx >= natoms || geom->getAtoms()[idx].symbol == "H") continue;

            const int missing = get_atom_info(geom->getAtoms()[idx].symbol).valence - valence.order_sum[idx];

            for (int k = 0; k < missing; ++k, ++added) {
                const Geometry::Atom atom = geom->getAtoms()[idx];

                geom->addAtom("H", atom.position + newBondDirection(*geom, idx, hint) * (0.01f * (atom.covalent + covalent)));
            }
        }

        if (added > 0) geom->rebind(bonds);

        return added;
    }

    /// Counts the bonds still missing to reach the typical valence of every atom with a standard valence rule.
    int openValences() const {
        const Geometry* geom = trajectory.currentGeometry();

        if (!geom) return 0;

        const Geometry::Valence& valence = geom->perceiveValence(bonds.tolerance); int open = 0;

        for (size_t i = 0; i < valence.order_sum.size(); ++i) {
            open += std::max(0, get_atom_info(geom->getAtoms()[i].symbol).valence - valence.order_sum[i]);
        }

        return open;
    }

    /// Saturates the open valences of the selected heavy atoms, or of every atom without a selection, with hydrogens in one undo step.
    void addHydrogens() {
        const Geometry* geom = trajectory.currentGeometry();

        if (!geom) return;

        std::vector<int> targets = selected_atoms;

        if (targets.empty()) for (int i = 0; i < static_cast<int>(geom->getAtoms().size()); ++i) targets.push_back(i);

        HistorySnapshot before = captureSnapshot(); const int added = saturateAtoms(targets);

        if (added > 0) recordUndo(std::move(before));

        const std::string done = "Added " + std::to_string(added) + " hydrogens to the open valences.";

        gui.notify(added > 0 ? done : "All valences are already saturated.");
    }

    /// Relaxes every atom with the building force field in one undo step, then reports and selects what the force field cannot fix.
    void cleanUpGeometry() {
        Geometry* geom = trajectory.currentGeometry();

        if (!geom || geom->getAtoms().empty()) return;

        const Geometry::Valence& valence = geom->perceiveValence(bonds.tolerance); std::vector<int> flagged;

        const std::string warnings = geometryWarnings(*geom, valence, flagged);

        std::vector<Geometry::Atom> atoms = geom->getAtoms(); const int steps = relaxGeometry(atoms, valence);

        if (steps > 0) {
            pushUndoState(); geom->setAtoms(std::move(atoms)); geom->rebind(bonds);
        }

        const std::string done = "The geometry was cleaned up in " + std::to_string(steps) + " steps";

        const std::string result = steps > 0 ? done : "The geometry is already at the force field minimum";

        if (warnings.empty()) {
            gui.notify(result + "."); return;
        }

        if (!flagged.empty()) selected_atoms = flagged;

        gui.notify(result + ", but some problems remain." + warnings + (flagged.empty() ? "" : "\nThe problem atoms are selected."), 10.0);
    }

    /// Describes what the force field cannot fix, separate fragments, unbonded and overbonded atoms, and open valences, flagging atoms.
    std::string geometryWarnings(const Geometry& geom, const Geometry::Valence& valence, std::vector<int>& flagged) const {
        const auto& atoms = geom.getAtoms(); const int n = static_cast<int>(atoms.size());

        std::vector<int> fragment(n, -1); int fragments = 0, open = 0; std::string unbonded, overbonded;

        for (int s = 0; s < n; ++s) {
            if (fragment[s] >= 0 || valence.neighbors[s].empty()) continue;

            std::vector<int> stack = { s }; fragment[s] = fragments++;

            while (!stack.empty()) {
                const int u = stack.back(); stack.pop_back();

                for (int v : valence.neighbors[u]) {
                    if (fragment[v] < 0) {
                        fragment[v] = fragment[s]; stack.push_back(v);
                    }
                }
            }
        }

        for (int i = 0; i < n; ++i) {
            const int typical = get_atom_info(atoms[i].symbol).valence, bonded = valence.order_sum[i];

            const std::string label = atoms[i].symbol + std::to_string(i + 1);

            if (n > 1 && valence.neighbors[i].empty()) {
                unbonded += (unbonded.empty() ? "" : ", ") + label; flagged.push_back(i);
            }

            else if (typical > 0 && bonded > typical) {
                const std::string count = " (" + std::to_string(bonded) + " > " + std::to_string(typical) + ")";

                overbonded += (overbonded.empty() ? "" : ", ") + label + count;

                flagged.push_back(i);
            }

            open += std::max(0, typical - bonded);
        }

        std::string text;

        const std::string nfrag = std::to_string(fragments);

        if (fragments > 1) text += "\n- The molecule has " + nfrag + " separate fragments, so a bond may be too long to be detected.";

        if (!unbonded.empty()) text += "\n- The atoms '" + unbonded + "' have no bonds.";

        if (!overbonded.empty()) text += "\n- The atoms '" + overbonded + "' have too many bonds.";

        if (open > 0) text += "\n- There are " + std::to_string(open) + " open valences, which the 'Add H' button fills.";

        return text;
    }

    /// Sets the distance of two selected atoms to a typical single, double, or triple bond length so that the order is perceived.
    bool setSelectedBondOrder(int order) {
        static constexpr float kLengthFactor[] = { 1.00f, 0.88f, 0.79f };

        const Geometry* geom = trajectory.currentGeometry();

        if (!add_mode || !geom || selected_atoms.size() != 2) return false;

        const Geometry::Atom& a = geom->getAtoms()[selected_atoms[0]]; const Geometry::Atom& b = geom->getAtoms()[selected_atoms[1]];

        setBondDistance(selected_atoms[0], selected_atoms[1], 0.01f * (a.covalent + b.covalent) * kLengthFactor[order - 1]);

        return true;
    }

    /// Moves the atoms of the active frame to the positions of an optimized XYZ file written from it, returning false on a mismatch.
    bool applyOptimizedGeometry(const std::string& path) {
        Geometry* geom = trajectory.currentGeometry(); std::ifstream file(path); std::string line; int natoms = 0;

        if (!geom || !(file >> natoms) || !std::getline(file, line) || !std::getline(file, line)) return false;

        const Geometry optimized = Geometry::load(file, natoms); std::vector<Geometry::Atom> atoms = geom->getAtoms();

        if (optimized.getAtoms().size() != atoms.size()) return false;

        for (size_t i = 0; i < atoms.size(); ++i) {
            if (optimized.getAtoms()[i].symbol != atoms[i].symbol) return false;

            atoms[i].position = optimized.getAtoms()[i].position + trajectory.getCenterOffset();
        }

        pushUndoState(); geom->setAtoms(std::move(atoms)); geom->rebind(bonds);

        return true;
    }

    /// Removes the selected atoms, by default together with the hydrogens bonded to them, and updates covalent bonds.
    void deleteSelectedAtoms(bool with_hydrogens = true) {
        Geometry* geom = trajectory.currentGeometry();

        if (selected_atoms.empty() || !geom) return;

        const int natoms = static_cast<int>(geom->getAtoms().size()); std::vector<int> doomed;

        for (int idx : selected_atoms) if (idx >= 0 && idx < natoms) doomed.push_back(idx);

        if (doomed.empty()) return;

        const Geometry::Valence& valence = geom->perceiveValence(bonds.tolerance);

        for (size_t k = 0, n = doomed.size(); with_hydrogens && k < n; ++k) {
            for (int j : valence.neighbors[doomed[k]]) if (geom->getAtoms()[j].symbol == "H") doomed.push_back(j);
        }

        pushUndoState();

        geom->removeAtoms(doomed);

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

    /// Selects every atom that is not selected and deselects the selected ones.
    void invertSelection() {
        const Geometry* geom = trajectory.currentGeometry();

        if (!geom) return;

        const int natoms = static_cast<int>(geom->getAtoms().size()); std::vector<bool> selected(natoms, false);

        for (int idx : selected_atoms) if (idx >= 0 && idx < natoms) selected[idx] = true;

        clearSelection();

        for (int i = 0; i < natoms; ++i) if (!selected[i]) selected_atoms.push_back(i);
    }

    /// Extends the selection to every atom covalently connected to a selected atom, which selects whole molecules or fragments.
    void selectFragments() {
        const Geometry* geom = trajectory.currentGeometry();

        if (geom && !selected_atoms.empty()) selected_atoms = geom->getConnectedSubtree(selected_atoms, {}, bonds.tolerance);
    }

    /// Selects every atom of the given element in the active frame.
    void selectElement(const std::string& symbol) {
        const Geometry* geom = trajectory.currentGeometry();

        if (!geom) return;

        clearSelection(); const auto& atoms = geom->getAtoms();

        for (size_t i = 0; i < atoms.size(); ++i) if (atoms[i].symbol == symbol) selected_atoms.push_back(static_cast<int>(i));
    }

    /// Enters or leaves the edit mode, discarding a partially typed element symbol on leaving.
    void setEditMode(bool enabled) {
        add_mode = enabled; if (!enabled) element_prefix = 0;
    }

    /// Restores illumination intensities, shading parameters, and light direction offset to default presets.
    void resetLighting() {
        changeView([](ViewerView& view, const ViewerView& defaults) { view.lighting = defaults.lighting; });

        lighting.depth_cueing = defaultDepthCueing();
    }

    /// Restores representation style, atom scale, mesh tessellation, background, and screenshot defaults.
    void resetStyle() {
        const bool labels = show_atom_labels;

        changeView([](ViewerView& view, const ViewerView& defaults) {
            view.atoms = defaults.atoms; view.background = defaults.background; view.write = defaults.write;
        });

        show_atom_labels = labels; lighting.depth_cueing = defaultDepthCueing(); mesh_dirty = true;

        refreshAutomaticOrbitalIsovalue();
    }

    /// Restores orbital opacity, lobe colors, and automatic isovalue calculation to default presets.
    void resetOrbitalStyle() {
        const bool visible = show_orbital; auto_orbital_isovalue = true;

        changeView([](ViewerView& view, const ViewerView& defaults) { view.orbital = defaults.orbital; });

        show_orbital = visible;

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
        changeView([](ViewerView& view, const ViewerView& defaults) { view.bonds = defaults.bonds; });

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
        return matchesGeometry(loaded.geometry, trajectory.getCenterOffset());
    }

    /// Checks whether opening the displayed file again would show the active geometry frame, which fails for edited or pasted molecules.
    bool matchesFile() const {
        const bool is_cube = hasExtension(filename, ".cube");

        Trajectory saved = is_cube ? Trajectory::fromGeometry(CubeData::load(filename).geometry, bonds) : Trajectory::load(filename, bonds);

        saved.setFrame(trajectory.currentFrame()); const Geometry* geom = saved.currentGeometry();

        return geom && saved.frameCount() == trajectory.frameCount() && matchesGeometry(*geom, vec3(0.0f));
    }

    /// Verifies that the elements and shifted coordinates of a geometry match the active geometry frame.
    bool matchesGeometry(const Geometry& other, const vec3& offset) const {
        const Geometry* geom = trajectory.currentGeometry();

        if (!geom) return true;

        const auto& cur_atoms = geom->getAtoms(); const auto& other_atoms = other.getAtoms();

        if (cur_atoms.size() != other_atoms.size()) return false;

        constexpr float kPosTolSq = 1e-2f * 1e-2f;

        for (size_t i = 0; i < cur_atoms.size(); ++i) {
            if (cur_atoms[i].symbol != other_atoms[i].symbol) return false;

            vec3 delta = (other_atoms[i].position + offset) - cur_atoms[i].position;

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
        ++trajectory_generation;

        if (gui.isDialogOpen(FileDialogKind::SaveGeometry) || gui.isDialogOpen(FileDialogKind::SaveTrajectory)) gui.closeDialog();

        filename = new_path;

        resetCamera();

        float camera_dist = computeInitialCameraDistance();

        camera.distance         = camera_dist;
        camera.initial_distance = camera_dist;

        last_reported_frame = -1;

        setEditMode(false);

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
            trajectory.clear(); ++trajectory_generation;
        }

        else {
            if (!trajectory.empty()) {
                trajectory.setPaused(true); trajectory.setFrame(snap.frame_index);
            }

            Geometry* geom = trajectory.ensureCurrentGeometry();

            geom->setAtoms(snap.atoms);

            refreshBonds(geom);
        }

        selected_atoms = snap.selected_atoms;

        mouse.dragging_atoms = false;
        mouse.drag_moved     = false;
    }
};
