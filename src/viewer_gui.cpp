#include "viewer_gui.hpp"
#include "viewer_ptable.hpp"
#include "viewer_state.hpp"

#include <ImGuiFileDialog.h>
#include <imgui.h>
#include <imgui_internal.h>
#include <imgui_impl_glfw.h>
#include <imgui_impl_opengl3.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iterator>
#include <limits>
#include <map>
#include <string>

/// Defines configuration parameters for each modal file browser dialog.
struct FileDialogSpec {
    const char* key; const char* title; const char* filter; const char* default_name; ImGuiFileDialogFlags flags;
};

/// Resets the visible file type when opening a viewer dialog, even after another dialog changed the filter.
class ViewerFileDialog : public ImGuiFileDialog {
public:
    /// Opens a workspace file browser with the first listed extension selected.
    void open(const FileDialogSpec& spec) {
        IGFD::FileDialogConfig config;

        config.path = "."; config.countSelectionMax = 1; config.flags = spec.flags;

        if (spec.default_name) config.fileName = spec.default_name;

        OpenDialog(spec.key, spec.title, spec.filter, config);

        if (!IsOpened(spec.key)) return;

        const std::string filters(spec.filter);

        m_FileDialogInternal.filterManager.SetSelectedFilterWithExt(filters.substr(0, filters.find(',')));
    }
};

static constexpr FileDialogSpec kDialogs[] = {
    { "xyz",             "Open Molecule / Trajectory",         ".xyz,.cube,.*", nullptr,          ImGuiFileDialogFlags_None             },
    { "cube",            "Open Cube",                          ".cube,.xyz,.*", nullptr,          ImGuiFileDialogFlags_None             },
    { "screenshot",      "Save Molecular View Screenshot",     ".png",          "screenshot.png", ImGuiFileDialogFlags_ConfirmOverwrite },
    { "save_geometry",   "Save Molecular Geometry",            ".xyz",          "geometry.xyz",   ImGuiFileDialogFlags_ConfirmOverwrite },
    { "save_trajectory", "Save Molecular Trajectory",          ".xyz",          "trajectory.xyz", ImGuiFileDialogFlags_ConfirmOverwrite },
};

/// Provides the file browser shared by the molecular viewer's open and save actions.
static ViewerFileDialog& fileDialog() {
    static ViewerFileDialog dialog;
    return dialog;
}

/// Releases ImGui backend and context resources.
ViewerGui::~ViewerGui() {
    if (!initialized) return;

    ImGui_ImplOpenGL3_Shutdown(); ImGui_ImplGlfw_Shutdown(); ImGui::DestroyContext();

    initialized = false;
}

/// Applies a dark slate ImGui theme with rounded widgets and HiDPI scaling.
static void applyViewerTheme(float ui_scale) {
    ImGui::StyleColorsDark();

    ImGuiStyle& style = ImGui::GetStyle();

    style.WindowRounding    = 6.0f;
    style.ChildRounding     = 5.0f;
    style.FrameRounding     = 4.0f;
    style.PopupRounding     = 5.0f;
    style.ScrollbarRounding = 6.0f;
    style.GrabRounding      = 4.0f;
    style.TabRounding       = 4.0f;

    style.WindowBorderSize  = 1.0f;
    style.FrameBorderSize   = 0.0f;

    style.WindowPadding     = ImVec2(10.0f, 10.0f);
    style.FramePadding      = ImVec2( 7.0f,  4.0f);
    style.ItemSpacing       = ImVec2( 7.0f,  5.0f);

    ImVec4* colors = style.Colors;

    colors[ImGuiCol_WindowBg]             = ImVec4(0.085f, 0.095f, 0.125f, 0.94f);
    colors[ImGuiCol_PopupBg]              = ImVec4(0.095f, 0.105f, 0.140f, 0.96f);
    colors[ImGuiCol_Border]               = ImVec4(0.240f, 0.270f, 0.340f, 0.65f);
    colors[ImGuiCol_FrameBg]              = ImVec4(0.145f, 0.165f, 0.215f, 1.00f);
    colors[ImGuiCol_FrameBgHovered]       = ImVec4(0.200f, 0.230f, 0.300f, 1.00f);
    colors[ImGuiCol_FrameBgActive]        = ImVec4(0.240f, 0.280f, 0.370f, 1.00f);
    colors[ImGuiCol_TitleBg]              = ImVec4(0.070f, 0.080f, 0.105f, 1.00f);
    colors[ImGuiCol_TitleBgActive]        = ImVec4(0.110f, 0.130f, 0.175f, 1.00f);
    colors[ImGuiCol_Button]               = ImVec4(0.180f, 0.220f, 0.300f, 1.00f);
    colors[ImGuiCol_ButtonHovered]        = ImVec4(0.240f, 0.320f, 0.450f, 1.00f);
    colors[ImGuiCol_ButtonActive]         = ImVec4(0.200f, 0.440f, 0.680f, 1.00f);
    colors[ImGuiCol_Header]               = ImVec4(0.180f, 0.230f, 0.330f, 0.85f);
    colors[ImGuiCol_HeaderHovered]        = ImVec4(0.240f, 0.330f, 0.480f, 1.00f);
    colors[ImGuiCol_HeaderActive]         = ImVec4(0.220f, 0.420f, 0.640f, 1.00f);
    colors[ImGuiCol_Tab]                  = ImVec4(0.120f, 0.140f, 0.190f, 1.00f);
    colors[ImGuiCol_TabHovered]           = ImVec4(0.240f, 0.360f, 0.540f, 1.00f);
    colors[ImGuiCol_TabSelected]          = ImVec4(0.200f, 0.380f, 0.600f, 1.00f);
    colors[ImGuiCol_SliderGrab]           = ImVec4(0.320f, 0.620f, 0.920f, 0.90f);
    colors[ImGuiCol_SliderGrabActive]     = ImVec4(0.420f, 0.720f, 1.000f, 1.00f);
    colors[ImGuiCol_CheckMark]            = ImVec4(0.420f, 0.760f, 1.000f, 1.00f);

    if (ui_scale > 1.0f) style.ScaleAllSizes(ui_scale);
}

/// Initializes Dear ImGui context and attaches GLFW window callbacks and OpenGL3 pipeline.
bool ViewerGui::init(GLFWwindow* window) {
    IMGUI_CHECKVERSION(); ImGui::CreateContext();

    ImGuiIO& io = ImGui::GetIO();

    io.ConfigFlags |= ImGuiConfigFlags_NavEnableKeyboard;

    io.IniFilename              = nullptr;
    io.ConfigNavCaptureKeyboard =   false;

    float xscale = 1.0f, yscale = 1.0f;

    glfwGetWindowContentScale(window, &xscale, &yscale);

    float ui_scale = std::max(1.0f, std::max(xscale, yscale));

    io.FontGlobalScale = ui_scale;

    applyViewerTheme(ui_scale);

    if (!ImGui_ImplGlfw_InitForOpenGL(window, true) ) return false;
    if (!ImGui_ImplOpenGL3_Init("#version 330 core")) return false;

    initialized = true;

    return true;
}

/// Initiates a new ImGui input polling and frame rendering cycle.
void ViewerGui::newFrame() {
    ImGui_ImplOpenGL3_NewFrame(); ImGui_ImplGlfw_NewFrame(); ImGui::NewFrame();
}

/// Toggles a modal file selection dialog of the given kind.
void ViewerGui::toggleDialog(FileDialogKind kind) {
    if (isDialogOpen(kind)) closeDialog();

    else {
        openDialog(kind);
    }
}

/// Opens a modal file selection dialog of the given kind.
void ViewerGui::openDialog(FileDialogKind kind) {
    fileDialog().open(kDialogs[static_cast<int>(kind)]);
}

/// Closes any currently active modal file selection dialog.
void ViewerGui::closeDialog() {
    if (isAnyDialogOpen()) fileDialog().Close();
}

/// Checks whether the specified modal file selection dialog is currently open.
bool ViewerGui::isDialogOpen(FileDialogKind kind) const {
    if (!initialized) return false;

    return fileDialog().IsOpened(kDialogs[static_cast<int>(kind)].key);
}

/// Checks whether any modal file selection dialog is currently open.
bool ViewerGui::isAnyDialogOpen() const {
    if (!initialized) return false;

    for (const auto& spec : kDialogs) {
        if (fileDialog().IsOpened(spec.key)) return true;
    }

    return false;
}

/// Returns whether any part of the graphical user interface overlay is currently displayed.
bool ViewerGui::isVisible(const ViewerState* state) const {
    bool has_sel = state && !state->selected_atoms.empty();

    bool add_active    = state &&         state->add_mode;
    bool labels_active = state && state->show_atom_labels;

    return show_controls || show_ptable || show_fps || show_help || show_hud || has_sel || add_active || labels_active || isAnyDialogOpen();
}

/// Constructs interactive control widgets, trajectory timelines, and rendering configuration panels.
void ViewerGui::render(ViewerState& state, float fps) {
    if (!isVisible(&state)) return;

    const Geometry* geom = state.trajectory.currentGeometry();

    if (geom && (!state.selected_atoms.empty() || state.show_atom_labels)) {
        if (state.show_measurements_3d && state.selected_atoms.size() >= 2 && state.selected_atoms.size() <= 4) {
            renderMeasurementOverlays3D(state, *geom);
        }

        renderFloatingLabels(state, *geom);
    }

    renderControls(state); renderFileDialogs(state); renderPeriodicTable(state); renderHelpOverlay();

    if (!state.last_error.empty()) ImGui::OpenPopup("Error");

    if (ImGui::BeginPopupModal("Error", nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
        ImGui::TextUnformatted(state.last_error.c_str());

        ImGui::Spacing();

        if (ImGui::Button("OK", ImVec2(120.0f, 0.0f))) {
            state.last_error.clear(); ImGui::CloseCurrentPopup();
        }

        ImGui::EndPopup();
    }

    renderCornerHint(state); renderTrajectoryBar(state); renderAddModeBanner(state);

    if (show_fps) renderFpsOverlay(fps);
}

/// Dispatches generated ImGui geometry draw commands to the active OpenGL rasterizer.
void ViewerGui::draw() {
    ImGui::Render(); ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
}

/// Renders a compact bottom-left FPS counter overlay using an exponentially smoothed frame rate.
void ViewerGui::renderFpsOverlay(float fps) {
    constexpr float kPad = 12.0f;

    ImVec2 disp = ImGui::GetIO().DisplaySize;

    ImGui::SetNextWindowPos(ImVec2(kPad, disp.y - kPad), ImGuiCond_Always, ImVec2(0.0f, 1.0f));

    ImGui::SetNextWindowBgAlpha(0.72f);

    ImGuiWindowFlags flags = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoFocusOnAppearing;

    flags |= ImGuiWindowFlags_NoNav | ImGuiWindowFlags_NoMove;

    if (ImGui::Begin("##FpsOverlay", nullptr, flags)) {
        ImGui::Text("%3.0f FPS | %5.2f ms", fps, fps > 0.0f ? 1000.0f / fps : 0.0f);
    }

    ImGui::End();
}

/// Queries whether the Dear ImGui subsystem currently consumes cursor pointing events.
bool ViewerGui::wantsCaptureMouse() const {
    return initialized && ImGui::GetIO().WantCaptureMouse;
}

/// Queries whether the Dear ImGui subsystem currently consumes keyboard text input.
bool ViewerGui::wantsCaptureKeyboard(const ViewerState* state) const {
    return initialized && isVisible(state) && ImGui::GetIO().WantCaptureKeyboard;
}

/// Queries whether an ImGui text input field is actively capturing keyboard characters.
bool ViewerGui::wantsTextInput(const ViewerState* state) const {
    return initialized && isVisible(state) && ImGui::GetIO().WantTextInput;
}

/// Pans an overflowing ImGui tab bar horizontally when the user drags or scrolls over it.
static void scrollActiveTabBar() {
    ImGuiTabBar* bar = ImGui::GetCurrentTabBar();

    if (!bar) return;

    float max_scroll = std::max(0.0f, bar->WidthAllTabs - (bar->ScrollingRectMaxX - bar->ScrollingRectMinX));

    if (max_scroll <= 0.0f || !bar->BarRect.Contains(ImGui::GetIO().MousePos)) return;

    if (ImGui::IsMouseDragging(ImGuiMouseButton_Left, 3.0f)) {
        bar->ScrollingTarget = std::clamp(bar->ScrollingTarget - ImGui::GetIO().MouseDelta.x, 0.0f, max_scroll);

        bar->ScrollingAnim = bar->ScrollingTarget;
    }

    if (ImGui::GetIO().MouseWheel != 0.0f) {
        bar->ScrollingTarget = std::clamp(bar->ScrollingTarget - ImGui::GetIO().MouseWheel * 36.0f, 0.0f, max_scroll);
    }
}

/// Constructs parameter tuning and camera optics control panels.
void ViewerGui::renderControls(ViewerState& state) {
    if (!show_controls) return;

    ImGui::SetNextWindowSize(ImVec2(390, 540), ImGuiCond_FirstUseEver);

    if (ImGui::Begin("Molecular Viewer Controls", &show_controls)) {
        const Geometry* cur_geom = state.trajectory.currentGeometry();

        bool has_atoms = cur_geom && !cur_geom->getAtoms().empty();

        float sp = ImGui::GetStyle().ItemSpacing.x;

        float w3 = (ImGui::GetContentRegionAvail().x - 2.0f * sp) / 3.0f, w2 = (ImGui::GetContentRegionAvail().x - sp) * 0.5f;

        if (ImGui::Button("Open (Ctrl+O)", ImVec2(w3, 0.0f))) openDialog(FileDialogKind::OpenGeometry);

        ImGui::SameLine();

        ImGui::BeginDisabled(!has_atoms);

        if (ImGui::Button("Save (Ctrl+S)", ImVec2(w3, 0.0f))) openDialog(FileDialogKind::SaveGeometry);

        ImGui::SameLine();

        if (ImGui::Button("Save Traj", ImVec2(w3, 0.0f))) openDialog(FileDialogKind::SaveTrajectory);

        ImGui::EndDisabled();

        ImGui::BeginDisabled(!state.canUndo());

        if (ImGui::Button("Undo (Ctrl+Z)", ImVec2(w3, 0.0f))) state.undo();

        ImGui::EndDisabled();

        ImGui::SameLine();

        ImGui::BeginDisabled(!state.canRedo());

        if (ImGui::Button("Redo (Ctrl+Y)", ImVec2(w3, 0.0f))) state.redo();

        ImGui::EndDisabled();

        ImGui::SameLine();

        ImGui::BeginDisabled(!cur_geom || !cur_geom->canReset());

        if (ImGui::Button("Reset Geom", ImVec2(w3, 0.0f))) state.resetGeometry();

        ImGui::EndDisabled();

        std::string add_label = state.add_mode ? ("Mode: Edit (" + state.active_element + ") (E/Esc)") : "Mode: Select / Move (E)";

        if (ImGui::Button(add_label.c_str(), ImVec2(w2, 0.0f))) state.add_mode = !state.add_mode;

        ImGui::SameLine();

        if (ImGui::Button("Periodic Table (F2)", ImVec2(w2, 0.0f))) show_ptable = !show_ptable;

        if (ImGui::Button("Help / Keys (F4)", ImVec2(w2, 0.0f))) show_help = !show_help;

        ImGui::SameLine();

        if (ImGui::Button("Hide Controls (F1)", ImVec2(w2, 0.0f))) show_controls = false;

        ImGui::Separator();

        ImGuiTabBarFlags tab_flags = ImGuiTabBarFlags_TabListPopupButton | ImGuiTabBarFlags_FittingPolicyScroll;

        if (ImGui::BeginTabBar("ControlsTabs", tab_flags)) {
            scrollActiveTabBar();

            if (ImGui::BeginTabItem("Style")) {
                renderStyleTab(state); ImGui::EndTabItem();
            }

            if (ImGui::BeginTabItem("Trajectory")) {
                renderTrajectoryTab(state); ImGui::EndTabItem();
            }

            if (ImGui::BeginTabItem("Light & Cam")) {
                renderLightingTab(state); ImGui::EndTabItem();
            }

            if (ImGui::BeginTabItem("Orbitals")) {
                renderOrbitalControls(state); ImGui::EndTabItem();
            }

            if (ImGui::BeginTabItem("Inspector")) {
                renderSelectionInspector(state); ImGui::EndTabItem();
            }

            ImGui::EndTabBar();
        }
    }

    ImGui::End();
}

/// Constructs the Style & Display tab inside the controls panel.
void ViewerGui::renderStyleTab(ViewerState& state) {
    float sp = ImGui::GetStyle().ItemSpacing.x, w2 = (ImGui::GetContentRegionAvail().x - sp) * 0.5f;

    if (ImGui::CollapsingHeader("Molecule & Bonds", ImGuiTreeNodeFlags_DefaultOpen)) {
        const char* styles[] = { "Ball and Stick", "Space Filling", "Wireframe", "Licorice" };

        int style_idx = static_cast<int>(state.style);

        if (ImGui::Combo("Style (Tab)", &style_idx, styles, 4)) {
            state.style = static_cast<ViewStyle>(style_idx);

            state.refreshAutomaticOrbitalIsovalue();
        }

        bool is_licorice = (state.style == ViewStyle::Licorice);

        if (is_licorice) ImGui::BeginDisabled();

        if (ImGui::SliderFloat("Atom Scale", &state.atom_scale, 0.2f, 3.0f, "%.2f")) state.refreshAutomaticOrbitalIsovalue();

        if (is_licorice) ImGui::EndDisabled();

        const char* bond_styles[] = { "Single", "Multiple (Inferred)", "Dashed" };

        int bstyle_idx = static_cast<int>(state.bond_style);

        if (ImGui::Combo("Bond Style (Shift+Tab)", &bstyle_idx, bond_styles, 3)) {
            state.bond_style = static_cast<BondStyle>(bstyle_idx);

            state.trajectory.rebind(state.bond_tolerance, state.bond_radius, state.bond_style);
        }

        ImGui::Checkbox("Gradient Split-Color (G)", &state.gradient_bonds);

        if (!state.gradient_bonds) ImGui::BeginDisabled();

        ImGui::SliderFloat("Bond Color Blend", &state.bond_blend, 0.0f, 1.0f, "%.2f");

        if (!state.gradient_bonds) ImGui::EndDisabled();

        if (ImGui::SliderFloat("Bond Tolerance", &state.bond_tolerance, 0.00f, 1.00f, "%.2f A")) {
            state.trajectory.rebind(state.bond_tolerance, state.bond_radius, state.bond_style);
        }

        if (ImGui::SliderFloat("Bond Radius", &state.bond_radius, 0.01f, 0.30f, "%.3f")) {
            state.trajectory.rebind(state.bond_tolerance, state.bond_radius, state.bond_style);

            if (state.style == ViewStyle::Licorice) state.refreshAutomaticOrbitalIsovalue();
        }

        if (state.gradient_bonds) ImGui::BeginDisabled();

        ImGui::ColorEdit3("Bond Color", &state.bond_color.x);

        if (state.gradient_bonds) ImGui::EndDisabled();

        if (ImGui::Button("Reset Bonds", ImVec2(w2, 0.0f))) state.resetBonds();

        ImGui::SameLine();

        if (ImGui::Button("Reset Style", ImVec2(w2, 0.0f))) state.resetStyle();
    }

    if (ImGui::CollapsingHeader("Mesh & Quality")) {
        if (ImGui::SliderInt("Sphere Subdiv", &state.sphere_subdivisions, 0, 4)) state.mesh_dirty = true;

        if (ImGui::SliderInt("Cylinder Sectors", &state.cylinder_sectors, 4, 48)) state.mesh_dirty = true;
    }

    if (ImGui::CollapsingHeader("Overlays & HUD")) {
        ImGui::Checkbox("Global Atom Labels (L)", &state.show_atom_labels);

        ImGui::Checkbox("3D Measurement Overlays (M)", &state.show_measurements_3d);

        ImGui::Checkbox("Show FPS Counter (F3)", &show_fps);

        ImGui::Checkbox("Show Viewport HUD (H)", &show_hud);

        bool fs = state.fullscreen;

        if (ImGui::Checkbox("Fullscreen (F11)", &fs)) state.toggleFullscreen();
    }

    if (ImGui::CollapsingHeader("Background & Export", ImGuiTreeNodeFlags_DefaultOpen)) {
        ImGui::ColorEdit3("Background Color", &state.bg_color.x);

        if (ImGui::Button("Toggle Dark / Light Preset (B)", ImVec2(-1.0f, 0.0f))) state.toggleBackground();

        ImGui::ColorEdit3("Outline Color", &state.outline_color.x);

        ImGui::Separator();

        ImGui::Checkbox("Transparent Background", &state.transparent_bg);

        ImGui::SliderFloat("Screenshot Scale", &state.screenshot_scale, 1.0f, 8.0f, "%.2fx");

        state.screenshot_scale = std::clamp(state.screenshot_scale, 0.25f, 16.0f);

        int shot_w = std::max(1, static_cast<int>(std::lround(static_cast<float>(state.width)  * state.screenshot_scale)));
        int shot_h = std::max(1, static_cast<int>(std::lround(static_cast<float>(state.height) * state.screenshot_scale)));

        ImGui::TextDisabled("Screenshot Output: %d x %d px", shot_w, shot_h);

        if (ImGui::Button("Save Screenshot (Shift+S)", ImVec2(w2, 0.0f))) openDialog(FileDialogKind::Screenshot);

        ImGui::SameLine();

        if (ImGui::Button("Quick PNG (F12)", ImVec2(w2, 0.0f))) state.triggerQuickScreenshot();
    }
}

/// Constructs the Trajectory Playback tab inside the controls panel.
void ViewerGui::renderTrajectoryTab(ViewerState& state) {
    int total = state.trajectory.frameCount(), cur = state.trajectory.currentFrame();

    if (total <= 1) {
        ImGui::TextDisabled("Static structure (1 frame)"); return;
    }

    int slider_frame = cur + 1; float wait_ms = state.trajectory.getWaitMs();

    if (ImGui::SliderInt("Frame", &slider_frame, 1, total)) {
        state.trajectory.setFrame(slider_frame - 1); state.trajectory.setPaused(true);
    }

    if (ImGui::Button(" |< ")) {
        state.trajectory.setFrame(0); state.trajectory.setPaused(true);
    }

    ImGui::SetItemTooltip("First frame (Home)");

    ImGui::SameLine();

    if (ImGui::Button(" < ")) {
        state.trajectory.stepFrame(-1); state.trajectory.setPaused(true);
    }

    ImGui::SetItemTooltip("Previous frame (Left)");

    ImGui::SameLine();

    if (ImGui::Button(state.trajectory.isPaused() ? " Play " : " Pause ")) state.trajectory.togglePause();

    ImGui::SetItemTooltip("Play / Pause (Space)");

    ImGui::SameLine();

    if (ImGui::Button(" > ")) {
        state.trajectory.stepFrame(1); state.trajectory.setPaused(true);
    }

    ImGui::SetItemTooltip("Next frame (Right)");

    ImGui::SameLine();

    if (ImGui::Button(" >| ")) {
        state.trajectory.setFrame(total - 1); state.trajectory.setPaused(true);
    }

    ImGui::SetItemTooltip("Last frame (End)");

    int fps = static_cast<int>(std::round(1000.0f / wait_ms));

    if (ImGui::SliderInt("Speed (FPS)", &fps, kMinTrajectoryFps, kMaxTrajectoryFps)) {
        state.trajectory.adjustSpeed((1000.0f / static_cast<float>(fps)) / wait_ms);
    }

    const char* loop_modes[] = { "Loop", "Ping-Pong", "Once" };

    int mode_idx = static_cast<int>(state.trajectory.getLoopMode());

    if (ImGui::Combo("Loop Mode", &mode_idx, loop_modes, 3)) {
        state.trajectory.setLoopMode(static_cast<LoopMode>(mode_idx));
    }
}

/// Constructs the Lighting & Camera tab inside the controls panel.
void ViewerGui::renderLightingTab(ViewerState& state) {
    float sp = ImGui::GetStyle().ItemSpacing.x;

    float w2 = (ImGui::GetContentRegionAvail().x - sp) * 0.5f, w3 = (ImGui::GetContentRegionAvail().x - 2.0f * sp) / 3.0f;

    if (ImGui::CollapsingHeader("Lighting & Shading", ImGuiTreeNodeFlags_DefaultOpen)) {
        if (ImGui::Checkbox("Smooth Shading", &state.smooth_shading)) state.mesh_dirty = true;

        ImGui::SliderFloat("Ambient",         &state.ambient_intensity,  0.0f,   1.0f, "%.2f");
        ImGui::SliderFloat("Diffuse",         &state.diffuse_intensity,  0.0f,   1.0f, "%.2f");
        ImGui::SliderFloat("Specular",        &state.specular_intensity, 0.0f,   1.0f, "%.2f");
        ImGui::SliderFloat("Shininess",       &state.shininess,          1.0f, 128.0f, "%.1f");
        ImGui::SliderFloat("Hemisphere Fill", &state.hemi_intensity,     0.0f,   1.0f, "%.2f");
        ImGui::SliderFloat("Rim Light",       &state.rim_intensity,      0.0f,   1.0f, "%.2f");
        ImGui::SliderFloat("Depth Cueing",    &state.depth_cueing,       0.0f,   1.0f, "%.2f");

        ImGui::SliderFloat("Light Offset X", &state.light_offset.x, -2.0f, 2.0f, "%.2f");
        ImGui::SliderFloat("Light Offset Y", &state.light_offset.y, -2.0f, 2.0f, "%.2f");
        ImGui::SliderFloat("Light Offset Z", &state.light_offset.z, -2.0f, 2.0f, "%.2f");

        if (ImGui::Button("Reset Lighting", ImVec2(-1.0f, 0.0f))) state.resetLighting();
    }

    if (ImGui::CollapsingHeader("Camera & Optics", ImGuiTreeNodeFlags_DefaultOpen)) {
        if (ImGui::Button("Reset Camera (R)", ImVec2(w2, 0.0f))) state.camera.reset();

        ImGui::SameLine();

        if (ImGui::Button("Fit Molecule (F)", ImVec2(w2, 0.0f))) state.fitCamera();

        if (ImGui::Button("XY (+Z)", ImVec2(w3, 0.0f))) state.camera.setViewPreset(0);

        ImGui::SetItemTooltip("Align camera to XY plane (1)");

        ImGui::SameLine();

        if (ImGui::Button("XZ (+Y)", ImVec2(w3, 0.0f))) state.camera.setViewPreset(1);

        ImGui::SetItemTooltip("Align camera to XZ plane (2)");

        ImGui::SameLine();

        if (ImGui::Button("YZ (+X)", ImVec2(w3, 0.0f))) state.camera.setViewPreset(2);

        ImGui::SetItemTooltip("Align camera to YZ plane (3)");

        const char* proj_modes[] = { "Perspective", "Orthographic" };

        int proj_idx = static_cast<int>(state.camera.projection);

        if (ImGui::Combo("Projection (P)", &proj_idx, proj_modes, 2)) {
            state.camera.projection = static_cast<ProjectionMode>(proj_idx);
        }

        ImGui::SliderFloat("Field of View", &state.camera.fov_deg, 10.0f,   120.0f, "%.1f deg");
        ImGui::SliderFloat("Near Plane",    &state.camera.z_near,   0.01f,   10.0f, "%.2f"    );
        ImGui::SliderFloat("Far Plane",     &state.camera.z_far,  100.00f, 5000.0f, "%.0f"    );

        if (ImGui::DragFloat("Distance", &state.camera.distance, 0.05f, 0.2f, state.camera.z_far, "%.2f")) {
            state.camera.distance = std::clamp(state.camera.distance, 0.2f, state.camera.z_far);
        }

        ImGui::DragFloat3("Target", &state.camera.target.x, 0.02f, -1000.0f, 1000.0f, "%.2f");
    }
}

/// Constructs the collapsible orbital and volumetric cube isosurface controls section.
void ViewerGui::renderOrbitalControls(ViewerState& state) {
    float btn_w = (ImGui::GetContentRegionAvail().x - ImGui::GetStyle().ItemSpacing.x) * 0.5f;

    if (ImGui::Button("Load Cube (.cube)", ImVec2(btn_w, 0.0f))) openDialog(FileDialogKind::OpenCube);

    ImGui::SameLine();

    ImGui::BeginDisabled(state.cube.empty());

    if (ImGui::Button("Clear Cube", ImVec2(btn_w, 0.0f))) state.clearCube();

    ImGui::EndDisabled();

    if (state.cube.empty()) {
        ImGui::TextDisabled("No volumetric cube loaded");

        return;
    }

    ImGui::Checkbox("Show Orbital (O)", &state.show_orbital);

    int nfields = static_cast<int>(state.cube.fields.size());

    if (ImGui::BeginCombo("Active Field", state.cube.fields[state.active_cube_field].label.c_str())) {
        for (int k = 0; k < nfields; ++k) {
            bool selected = (k == state.active_cube_field);

            if (ImGui::Selectable(state.cube.fields[k].label.c_str(), selected)) state.setActiveCubeField(k);

            if (selected) ImGui::SetItemDefaultFocus();
        }

        ImGui::EndCombo();
    }

    if (nfields > 1) {
        if (ImGui::Button(" < Prev Field ")) state.stepCubeField(-1);

        ImGui::SetItemTooltip("Previous field ([)");

        ImGui::SameLine();

        if (ImGui::Button(" Next Field > ")) state.stepCubeField(1);

        ImGui::SetItemTooltip("Next field (])");

        bool has_mo_ids = std::any_of(state.cube.fields.begin(), state.cube.fields.end(), [](const CubeField& f) {
            return f.mo_index > 0;
        });

        if (has_mo_ids && state.cube.total_electrons > 0) {
            ImGui::SetNextItemWidth(110.0f);

            if (ImGui::InputInt("Charge", &state.cube_charge)) {
                state.cube_charge = std::clamp(state.cube_charge, -state.cube.total_electrons, state.cube.total_electrons);
            }

            int n_elec = std::max(0, state.cube.total_electrons - state.cube_charge);

            int homo_mo = (n_elec > 0) ? (n_elec + 1) / 2 : 0; int lumo_mo = homo_mo + 1;

            int homo_idx = (homo_mo > 0) ? state.cube.findFieldByMo(homo_mo) : -1, lumo_idx = state.cube.findFieldByMo(lumo_mo);

            ImGui::SameLine();

            ImGui::BeginDisabled(homo_idx < 0);

            if (ImGui::Button("HOMO")) state.setActiveCubeField(homo_idx);

            ImGui::EndDisabled();

            ImGui::SetItemTooltip(homo_mo > 0 ? "MO %d (%d e-)" : "No occupied MO", homo_mo, n_elec);

            ImGui::SameLine();

            ImGui::BeginDisabled(lumo_idx < 0);

            if (ImGui::Button("LUMO")) state.setActiveCubeField(lumo_idx);

            ImGui::EndDisabled();

            ImGui::SetItemTooltip("MO %d (%d e-)", lumo_mo, n_elec);
        }
    }

    bool automatic = state.auto_orbital_isovalue;

    if (ImGui::Checkbox("Auto isovalue", &automatic)) {
        if (!automatic) state.setManualOrbitalIsovalue(state.getOrbitalIsovalue());

        state.auto_orbital_isovalue = automatic; state.orbital_mesh_dirty = true;
    }

    const CubeIsovalueRange& range = state.cube.fields[state.active_cube_field].getIsovalueRange();

    double exact = state.getOrbitalIsovalue();

    const double lower = state.auto_orbital_isovalue && exact > 0 ? std::min<double>(range.lower, exact) : range.lower, upper = range.upper;

    bool edited = false;

    if (lower > 0.0 && lower < upper) {
        ImGuiSliderFlags flags = ImGuiSliderFlags_NoRoundToFormat;

        if (lower >= 1e-9) flags |= ImGuiSliderFlags_Logarithmic;

        edited = ImGui::SliderScalar("Isovalue", ImGuiDataType_Double, &exact, &lower, &upper, "%.9g", flags);

        ImGui::SetItemTooltip("Ctrl-click to enter an exact isovalue.");
    }

    else {
        edited = ImGui::InputDouble("Isovalue", &exact, 0.0, 0.0, "%.9g");
    }

    if (edited && exact >= std::numeric_limits<float>::denorm_min() && exact <= std::numeric_limits<float>::max()) {
        state.setManualOrbitalIsovalue(static_cast<float>(exact));
    }

    ImGui::SliderFloat("Opacity", &state.orbital_opacity, 0.05f, 1.00f, "%.2f");

    ImGui::ColorEdit3("Positive Lobe", &state.pos_lobe_color.x);
    ImGui::ColorEdit3("Negative Lobe", &state.neg_lobe_color.x);

    if (ImGui::Button("Reset Orbital Style", ImVec2(-1.0f, 0.0f))) state.resetOrbitalStyle();
}

/// Manages structure loading and export file browser modals.
void ViewerGui::renderFileDialogs(ViewerState& state) {
    const ImVec2 min_size(500.0f, 350.0f), max_size(1000.0f, 700.0f);
    auto& dialog = fileDialog();

    for (size_t i = 0; i < std::size(kDialogs); ++i) {
        const char* key = kDialogs[i].key;

        if (!dialog.IsOpened(key)) continue;

        if (dialog.Display(key, ImGuiWindowFlags_NoCollapse, min_size, max_size)) {
            if (dialog.IsOk()) {
                const auto kind = static_cast<FileDialogKind>(i);

                const bool opening = kind == FileDialogKind::OpenGeometry || kind == FileDialogKind::OpenCube;

                const auto mode = opening ? IGFD_ResultMode_KeepInputFile : IGFD_ResultMode_AddIfNoFileExt;

                const std::string path = dialog.GetFilePathName(mode);

                switch (kind) {
                    case FileDialogKind::OpenGeometry:
                    case FileDialogKind::OpenCube:       state.loadFile(path);                 break;
                    case FileDialogKind::Screenshot:     state.pending_screenshot_path = path; break;
                    case FileDialogKind::SaveGeometry:   state.saveGeometry(path);             break;
                    case FileDialogKind::SaveTrajectory: state.saveTrajectory(path);           break;
                }
            }

            dialog.Close();
        }
    }
}

/// Formats a Hill-system chemical formula string from the atoms in a molecular geometry.
static std::string formatMolecularFormula(const std::vector<Geometry::Atom>& atoms) {
    std::map<std::string, int> counts;

    for (const auto& a : atoms) counts[a.symbol]++;

    std::string out;

    auto append = [&](const std::string& sym, int n) {
        out += sym; if (n > 1) out += std::to_string(n);
    };

    if (auto it = counts.find("C"); it != counts.end()) {
        append(it->first, it->second); counts.erase(it);

        if (auto h = counts.find("H"); h != counts.end()) {
            append(h->first, h->second); counts.erase(h);
        }
    }

    for (const auto& [sym, n] : counts) append(sym, n);

    return out;
}

/// Constructs the selection inspector and interactive geometry measurement editor inside the controls panel.
void ViewerGui::renderSelectionInspector(ViewerState& state) {
    const Geometry* geom = state.trajectory.currentGeometry();

    if (!geom || geom->getAtoms().empty()) {
        ImGui::TextDisabled("No atoms loaded");

        return;
    }

    const auto& atoms = geom->getAtoms();

    if (state.selected_atoms.empty()) {
        const vec3 center = geom->getCenter();

        const std::string formula = formatMolecularFormula(atoms);

        ImGui::Text("Formula: %s", formula.c_str());

        ImGui::Text("Atoms: %zu   Bonds: %zu", atoms.size(), geom->getBondCount());

        ImGui::Text("Centroid: (%.3f, %.3f, %.3f) A", center.x, center.y, center.z);

        ImGui::Separator();

        ImGui::TextDisabled("Click an atom to inspect, or Shift+Click 2-4 atoms to measure.");

        return;
    }

    size_t count = state.selected_atoms.size();

    bool valid = (count >= 2 && count <= 4);

    for (size_t k = 0; k < count && valid; ++k) {
        if (state.selected_atoms[k] < 0 || state.selected_atoms[k] >= static_cast<int>(atoms.size())) valid = false;
    }

    if (valid) {
        const vec3& p1 = atoms[state.selected_atoms[0]].position;
        const vec3& p2 = atoms[state.selected_atoms[1]].position;

        if (count == 2) {
            float d = length(p2 - p1);

            ImGui::Text("Bond Distance (1-2): %.4f A (%.4f Bohr)", d, d * kAng2Bohr);

            if (ImGui::InputFloat("Set Distance (A)", &d, 0.0f, 0.0f, "%.4f", ImGuiInputTextFlags_EnterReturnsTrue)) {
                state.setBondDistance(state.selected_atoms[0], state.selected_atoms[1], d);
            }
        }

        else if (count == 3) {
            float th_deg = computeAngle(p1, p2, atoms[state.selected_atoms[2]].position) * kRad2Deg;

            ImGui::Text("Bond Angle (1-2-3): %.2f deg (%.4f rad)", th_deg, th_deg / kRad2Deg);

            if (ImGui::InputFloat("Set Angle (deg)", &th_deg, 0.0f, 0.0f, "%.2f", ImGuiInputTextFlags_EnterReturnsTrue)) {
                state.setBondAngle(state.selected_atoms[0], state.selected_atoms[1], state.selected_atoms[2], th_deg);
            }
        }

        else {
            const vec3& p3 = atoms[state.selected_atoms[2]].position;
            const vec3& p4 = atoms[state.selected_atoms[3]].position;

            if (const auto torsion = computeDihedral(p1, p2, p3, p4)) {
                float dih_deg = torsion->angle * kRad2Deg;

                ImGui::Text("Dihedral Angle (1-2-3-4): %.2f deg (%.4f rad)", dih_deg, torsion->angle);

                if (ImGui::InputFloat("Set Dihedral (deg)", &dih_deg, 0.0f, 0.0f, "%.2f", ImGuiInputTextFlags_EnterReturnsTrue)) {
                    state.setDihedralAngle(state.selected_atoms[0], state.selected_atoms[1], state.selected_atoms[2], state.selected_atoms[3], dih_deg);
                }
            }

            else {
                ImGui::TextDisabled("Dihedral angle undefined");
            }
        }

        ImGui::Checkbox("Move Connected", &state.move_connected);

        ImGui::Separator();
    }

    ImGui::TextDisabled("Selected Atoms (%zu) - Enter to commit:", count);

    for (size_t s = 0; s < count; ++s) {
        int idx = state.selected_atoms[s];

        if (idx < 0 || idx >= static_cast<int>(atoms.size())) continue;

        const auto& a = atoms[idx];

        ImGui::PushID(idx);

        ImGui::Text("[%zu] Atom #%d (%s) | r_cov: %.1f pm", s + 1, idx + 1, a.symbol.c_str(), a.covalent);

        float coords[3] = { a.position.x, a.position.y, a.position.z };

        if (ImGui::InputFloat3("XYZ (A)", coords, "%.3f", ImGuiInputTextFlags_EnterReturnsTrue)) {
            state.setAtomPosition(idx, vec3(coords[0], coords[1], coords[2]));
        }

        ImGui::PopID();
    }

    float sp = ImGui::GetStyle().ItemSpacing.x; float w3 = (ImGui::GetContentRegionAvail().x - 2.0f * sp) / 3.0f;

    if (ImGui::Button("Center", ImVec2(w3, 0.0f))) {
        vec3 centroid(0.0f); int nvalid = 0;

        for (int idx : state.selected_atoms) {
            if (idx >= 0 && idx < static_cast<int>(atoms.size())) {
                centroid += atoms[idx].position; ++nvalid;
            }
        }

        if (nvalid > 0) state.camera.target = centroid / static_cast<float>(nvalid);
    }

    ImGui::SameLine();

    if (ImGui::Button("Clear (C)", ImVec2(w3, 0.0f))) state.clearSelection();

    ImGui::SameLine();

    if (ImGui::Button("Delete (Del)", ImVec2(w3, 0.0f))) state.deleteSelectedAtoms();
}

/// Renders the periodic table element picker window for choosing atoms to add.
void ViewerGui::renderPeriodicTable(ViewerState& state) {
    if (!show_ptable) return;

    const AtomInfo* grid[9][18] = {};

    for (const auto& info : kPeriodicTable) {
        grid[info.row][info.col] = &info;
    }

    ImVec2 center(ImGui::GetIO().DisplaySize.x * 0.5f, ImGui::GetIO().DisplaySize.y * 0.5f);

    ImGui::SetNextWindowPos(center, ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));

    if (ImGui::Begin("Select Element to Add (F2)", &show_ptable, ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoCollapse)) {
        const float cell_sz = 34.0f, spacing = 4.0f;

        ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(spacing, spacing));

        for (int r = 0; r < 9; ++r) {
            if (r == 7) ImGui::Spacing();

            for (int c = 0; c < 18; ++c) {
                if (c > 0) ImGui::SameLine();

                const AtomInfo* info = grid[r][c];

                if (!info) {
                    if ((r == 5 || r == 6) && c == 2) {
                        ImGui::BeginDisabled();

                        ImGui::Button(r == 5 ? "Ln" : "An", ImVec2(cell_sz, cell_sz));

                        ImGui::EndDisabled();
                    }

                    else {
                        ImGui::Dummy(ImVec2(cell_sz, cell_sz));
                    }

                    continue;
                }

                ImVec4 bg(info->color.x * 0.85f, info->color.y * 0.85f, info->color.z * 0.85f, 1.0f);

                float minx = std::min(1.0f, info->color.x + 0.12f);
                float miny = std::min(1.0f, info->color.y + 0.12f);
                float minz = std::min(1.0f, info->color.z + 0.12f);

                ImVec4 bg_hov(minx, miny, minz, 1.0f);

                ImVec4 bg_act(info->color.x * 0.70f, info->color.y * 0.70f, info->color.z * 0.70f, 1.0f);

                float lum = 0.299f * info->color.x + 0.587f * info->color.y + 0.114f * info->color.z;

                ImVec4 txt = lum > 0.55f ? ImVec4(0.08f, 0.08f, 0.08f, 1.0f) : ImVec4(0.96f, 0.96f, 0.96f, 1.0f);

                bool is_active = (state.active_element == info->symbol);

                ImGui::PushStyleColor(ImGuiCol_Button,            bg);
                ImGui::PushStyleColor(ImGuiCol_ButtonHovered, bg_hov);
                ImGui::PushStyleColor(ImGuiCol_ButtonActive,  bg_act);
                ImGui::PushStyleColor(ImGuiCol_Text,             txt);

                ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, is_active ? 2.5f : 1.0f);

                if (ImGui::Button(info->symbol, ImVec2(cell_sz, cell_sz))) {
                    state.active_element = info->symbol; state.add_mode = true; show_ptable = false;
                }

                ImGui::PopStyleVar(); ImGui::PopStyleColor(4);

                if (ImGui::IsItemHovered()) {
                    ImGui::SetTooltip("%s (Z=%d) | r_cov: %.0f pm | m: %.3f u", info->symbol, info->z, info->covalent, info->mass);
                }
            }
        }

        ImGui::PopStyleVar();

        if (state.add_mode) {
            ImGui::Spacing();

            if (ImGui::Button("Exit Edit Mode (Esc)")) {
                state.add_mode = false; show_ptable = false;
            }
        }
    }

    ImGui::End();
}

/// Renders the keyboard and mouse shortcuts reference modal window.
void ViewerGui::renderHelpOverlay() {
    if (!show_help) return;

    ImVec2 center(ImGui::GetIO().DisplaySize.x * 0.5f, ImGui::GetIO().DisplaySize.y * 0.5f);

    ImGui::SetNextWindowPos(center, ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));

    ImGui::SetNextWindowSize(ImVec2(520.0f, 0.0f), ImGuiCond_Appearing);

    if (ImGui::Begin("Viewer Shortcuts (F4)", &show_help, ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoCollapse)) {
        struct ShortcutRow { const char* key; const char* action; };

        static constexpr ShortcutRow kRows[] = {
            { "F1 / F2 / F3 / F4", "Toggle Controls / Periodic Table / FPS / Help" },
            { "Left Drag / Right Drag", "Orbit camera / Pan camera" },
            { "Middle Drag / Wheel", "Roll camera / Zoom (or edit in Edit mode)" },
            { "Click / Shift+Click", "Select atom / Multi-select (2-4 for measure)" },
            { "R / F / P / 1-3", "Reset / Fit camera / Perspective-Ortho / XY-XZ-YZ" },
            { "B / H / E", "Toggle bg / Toggle HUD / Toggle Edit mode" },
            { "Tab / Shift+Tab", "Cycle view style / Cycle bond style" },
            { "G / L / M / O", "Gradient bonds / Atom labels / 3D measures / Orbital" },
            { "[ / ]", "Previous / Next volumetric cube field" },
            { "Space / Left / Right", "Play-Pause / Step trajectory frame" },
            { "Home / End / Up / Down", "First-Last frame / Trajectory speed" },
            { "Ctrl+Z / Ctrl+Y / Shift+Z", "Undo / Redo geometry edit" },
            { "Ctrl+A / Del / C", "Select all / Delete selected / Clear selection" },
            { "Ctrl+O / Ctrl+S", "Open file / Save geometry (Shift: trajectory)" },
            { "Shift+S / F12 / F11", "Save screenshot / Quick PNG / Fullscreen" },
        };

        if (ImGui::BeginTable("ShortcutsTable", 2, ImGuiTableFlags_BordersInnerH | ImGuiTableFlags_RowBg)) {
            ImGui::TableSetupColumn("Input",  ImGuiTableColumnFlags_WidthFixed, 175.0f);

            ImGui::TableSetupColumn("Action", ImGuiTableColumnFlags_WidthStretch);

            for (const auto& row : kRows) {
                ImGui::TableNextRow();

                ImGui::TableSetColumnIndex(0); ImGui::TextUnformatted(row.key);

                ImGui::TableSetColumnIndex(1); ImGui::TextUnformatted(row.action);
            }

            ImGui::EndTable();
        }
    }

    ImGui::End();
}

/// Renders a compact top-left HUD bar with quick-access buttons when the controls panel is hidden.
void ViewerGui::renderCornerHint(ViewerState& state) {
    if (!show_hud || show_controls) return;

    constexpr float kPad = 12.0f;

    ImGui::SetNextWindowPos(ImVec2(kPad, kPad), ImGuiCond_Always, ImVec2(0.0f, 0.0f)); ImGui::SetNextWindowBgAlpha(0.76f);

    ImGuiWindowFlags flags = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoFocusOnAppearing;

    flags |= ImGuiWindowFlags_NoNav | ImGuiWindowFlags_NoMove;

    if (ImGui::Begin("##HudHint", nullptr, flags)) {
        if (ImGui::SmallButton("Controls (F1)")) show_controls = true;

        ImGui::SameLine();

        if (ImGui::SmallButton("Elements (F2)")) show_ptable = !show_ptable;

        ImGui::SameLine();

        if (ImGui::SmallButton("FPS (F3)")) show_fps = !show_fps;

        ImGui::SameLine();

        if (ImGui::SmallButton("Help (F4)")) show_help = !show_help;

        ImGui::SameLine();

        if (ImGui::SmallButton("Screenshot (F12)")) state.triggerQuickScreenshot();

        ImGui::SameLine();

        if (ImGui::SmallButton("x")) show_hud = false;

        if (!state.selected_atoms.empty()) {
            ImGui::SameLine(); ImGui::TextDisabled("| %zu sel", state.selected_atoms.size());
        }
    }

    ImGui::End();
}

/// Renders a compact bottom-center trajectory playback bar when a multi-frame trajectory is loaded.
void ViewerGui::renderTrajectoryBar(ViewerState& state) {
    int total = state.trajectory.frameCount();

    if (!show_hud || show_controls || total <= 1) return;

    constexpr float kPad = 12.0f;

    ImVec2 disp = ImGui::GetIO().DisplaySize;

    ImGui::SetNextWindowPos(ImVec2(disp.x * 0.5f, disp.y - kPad), ImGuiCond_Always, ImVec2(0.5f, 1.0f));

    ImGui::SetNextWindowBgAlpha(0.80f);

    ImGuiWindowFlags flags = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoFocusOnAppearing;

    flags |= ImGuiWindowFlags_NoNav | ImGuiWindowFlags_NoMove;

    if (ImGui::Begin("##TrajectoryBar", nullptr, flags)) {
        if (ImGui::SmallButton("|<")) {
            state.trajectory.setFrame(0); state.trajectory.setPaused(true);
        }

        ImGui::SameLine();

        if (ImGui::SmallButton("<")) {
            state.trajectory.stepFrame(-1); state.trajectory.setPaused(true);
        }

        ImGui::SameLine();

        if (ImGui::SmallButton(state.trajectory.isPaused() ? "Play" : "Pause")) state.trajectory.togglePause();

        ImGui::SameLine();

        if (ImGui::SmallButton(">")) {
            state.trajectory.stepFrame(1); state.trajectory.setPaused(true);
        }

        ImGui::SameLine();

        int slider_frame = state.trajectory.currentFrame() + 1;

        ImGui::SetNextItemWidth(180.0f);

        if (ImGui::SliderInt("##TrajScrub", &slider_frame, 1, total, "%d")) {
            state.trajectory.setFrame(slider_frame - 1); state.trajectory.setPaused(true);
        }

        ImGui::SameLine();

        ImGui::TextDisabled("/ %d", total);
    }

    ImGui::End();
}

/// Renders the compact top-right status indicator when add-atom placement mode is active.
void ViewerGui::renderAddModeBanner(ViewerState& state) {
    if (!state.add_mode) return;

    ImVec2 disp = ImGui::GetIO().DisplaySize;

    ImGui::SetNextWindowPos(ImVec2(disp.x - 16.0f, 16.0f), ImGuiCond_Always, ImVec2(1.0f, 0.0f));

    ImGui::SetNextWindowBgAlpha(0.85f);

    ImGuiWindowFlags flags1 =                      ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_AlwaysAutoResize;
    ImGuiWindowFlags flags2 = ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoNav | ImGuiWindowFlags_NoMove;

    ImGuiWindowFlags flags = flags1 | flags2;
                             

    if (ImGui::Begin("##AddAtomBanner", nullptr, flags)) {
        ImGui::Text("Edit Mode: %s (Click to place | Wheel adjusts selection)", state.active_element.c_str());

        ImGui::SameLine();

        if (ImGui::SmallButton("Element (F2)")) show_ptable = true;

        ImGui::SameLine();

        if (ImGui::SmallButton("Done (Esc)")) state.add_mode = false;
    }

    ImGui::End();
}

/// Renders a centered rounded text pill badge at the given screen coordinates.
static void drawPillLabel(ImDrawList* dl, const ImVec2& center, const std::string& text, ImU32 border_col, ImU32 text_col) {
    ImVec2 sz = ImGui::CalcTextSize(text.c_str());

    ImVec2 p_min(center.x - sz.x * 0.5f - 5.0f, center.y - sz.y * 0.5f - 2.0f);
    ImVec2 p_max(center.x + sz.x * 0.5f + 5.0f, center.y + sz.y * 0.5f + 2.0f);

    dl->AddRectFilled(p_min, p_max, IM_COL32(18, 20, 26, 225), 4.0f);
    dl->AddRect      (p_min, p_max, border_col,                4.0f);

    dl->AddText(ImVec2(p_min.x + 5.0f, p_min.y + 2.0f), text_col, text.c_str());
}

/// Projects and draws a 3D dashed line segment onto the background ImGui draw list.
static void drawDashedLine3D(ImDrawList* dl, const ViewerState& state, const vec3& a, const vec3& b, ImU32 col, float thickness) {
    constexpr int kSegments = 16;

    for (int s = 0; s < kSegments; s += 2) {
        float t0 = static_cast<float>(s) / static_cast<float>(kSegments);
        float t1 = static_cast<float>(s + 1) / static_cast<float>(kSegments);

        float x0 = 0.0f, y0 = 0.0f, x1 = 0.0f, y1 = 0.0f;

        if (state.projectToScreen(a + (b - a) * t0, x0, y0) && state.projectToScreen(a + (b - a) * t1, x1, y1)) {
            dl->AddLine(ImVec2(x0, y0), ImVec2(x1, y1), col, thickness);
        }
    }
}

/// Projects and draws a 3D circular arc around an axis, returning the 3D label position near the arc midpoint.
static vec3 drawArc3D(ImDrawList* dl, const ViewerState& state, const vec3& center, const vec3& dir_start, const vec3& axis, float radius, float sweep_rad, ImU32 col) {
    constexpr int kSteps = 24;

    vec3 prev = center + dir_start * radius;

    for (int i = 1; i <= kSteps; ++i) {
        float a = sweep_rad * (static_cast<float>(i) / static_cast<float>(kSteps));

        vec4 rotated = rotate(mat4(1.0f), a, axis) * vec4(dir_start, 0.0f);

        vec3 cur = center + rotated.xyz() * radius;

        float x0 = 0.0f, y0 = 0.0f, x1 = 0.0f, y1 = 0.0f;

        if (state.projectToScreen(prev, x0, y0) && state.projectToScreen(cur, x1, y1)) {
            dl->AddLine(ImVec2(x0, y0), ImVec2(x1, y1), col, 2.0f);
        }

        prev = cur;
    }

    vec4 mid_rot = rotate(mat4(1.0f), sweep_rad * 0.5f, axis) * vec4(dir_start, 0.0f);

    return center + mid_rot.xyz() * (radius * 1.25f);
}

/// Renders 3D dashed guides, angle arcs, and metric pills in the viewport for 2 to 4 selected atoms.
void ViewerGui::renderMeasurementOverlays3D(const ViewerState& state, const Geometry& geom) {
    const auto& atoms = geom.getAtoms();

    size_t count = state.selected_atoms.size();

    if (count < 2 || count > 4) return;

    for (size_t k = 0; k < count; ++k) {
        if (state.selected_atoms[k] < 0 || state.selected_atoms[k] >= static_cast<int>(atoms.size())) return;
    }

    ImDrawList* dl = ImGui::GetBackgroundDrawList();

    const ImU32 line_col = IM_COL32(255, 208,  72, 230);
    const ImU32 arc_col  = IM_COL32( 96, 224, 255, 240);

    const vec3& p1 = atoms[state.selected_atoms[0]].position;
    const vec3& p2 = atoms[state.selected_atoms[1]].position;

    char buf[48];

    if (count == 2) {
        drawDashedLine3D(dl, state, p1, p2, line_col, 2.0f);

        float sx = 0.0f, sy = 0.0f;

        if (state.projectToScreen((p1 + p2) * 0.5f, sx, sy)) {
            std::snprintf(buf, sizeof(buf), "%.3f A", length(p2 - p1));

            drawPillLabel(dl, ImVec2(sx, sy), buf, line_col, line_col);
        }

        return;
    }

    const vec3& p3 = atoms[state.selected_atoms[2]].position;

    if (count == 3) {
        drawDashedLine3D(dl, state, p2, p1, line_col, 2.0f);
        drawDashedLine3D(dl, state, p2, p3, line_col, 2.0f);

        vec3 u = normalize(p1 - p2), v = normalize(p3 - p2), cr = cross(u, v);

        float th = computeAngle(p1, p2, p3);

        float r = std::clamp(std::min(length(p1 - p2), length(p3 - p2)) * 0.35f, 0.25f, 0.85f);

        vec3 label_pos = p2 + normalize(u + v) * (r * 1.25f);

        if (length(cr) > 1e-5f) {
            label_pos = drawArc3D(dl, state, p2, u, normalize(cr), r, th, arc_col);
        }

        float sx = 0.0f, sy = 0.0f;

        if (state.projectToScreen(label_pos, sx, sy)) {
            std::snprintf(buf, sizeof(buf), "%.1f deg", th * kRad2Deg);

            drawPillLabel(dl, ImVec2(sx, sy), buf, arc_col, arc_col);
        }

        return;
    }

    const vec3& p4 = atoms[state.selected_atoms[3]].position;

    drawDashedLine3D(dl, state, p1, p2, line_col, 2.0f);
    drawDashedLine3D(dl, state, p2, p3, line_col, 2.0f);
    drawDashedLine3D(dl, state, p3, p4, line_col, 2.0f);

    const vec3 mid = (p2 + p3) * 0.5f;
    const auto torsion = computeDihedral(p1, p2, p3, p4);
    vec3 label_pos = mid;

    if (torsion) {
        const float r = std::clamp(length(p3 - p2) * 0.45f, 0.25f, 0.85f);

        const vec3 start = torsion->start * r, end = torsion->end * r;

        drawDashedLine3D(dl, state, p2 + start, mid + start, arc_col, 1.5f);
        drawDashedLine3D(dl, state, p3 + end,   mid + end,   arc_col, 1.5f);
        drawDashedLine3D(dl, state, mid,        mid + start, arc_col, 1.5f);
        drawDashedLine3D(dl, state, mid,        mid + end,   arc_col, 1.5f);

        label_pos = drawArc3D(dl, state, mid, torsion->start, torsion->axis, r, torsion->angle, arc_col);

        std::snprintf(buf, sizeof(buf), "%.1f deg", torsion->angle * kRad2Deg);
    }

    else {
        std::snprintf(buf, sizeof(buf), "Undefined dihedral");
    }

    float sx = 0.0f, sy = 0.0f;

    if (state.projectToScreen(label_pos, sx, sy)) {
        drawPillLabel(dl, ImVec2(sx, sy), buf, arc_col, arc_col);
    }
}

/// Renders in-viewport floating atom index and symbol identification badges.
void ViewerGui::renderFloatingLabels(const ViewerState& state, const Geometry& geom) {
    ImDrawList* draw_list = ImGui::GetBackgroundDrawList();

    const auto& atoms = geom.getAtoms();

    if (state.show_atom_labels) {
        struct LabelItem { int idx; float sx; float sy; float depth; };

        std::vector<LabelItem> items;

        items.reserve(atoms.size());

        vec3 eye = state.camera.getEye(), fwd = state.camera.getForward();

        for (size_t i = 0; i < atoms.size(); ++i) {
            if (state.isAtomSelected(static_cast<int>(i))) continue;

            float sx = 0.0f, sy = 0.0f;

            if (!state.projectToScreen(atoms[i].position, sx, sy)) continue;

            float depth = dot(atoms[i].position - eye, fwd);

            items.push_back({ static_cast<int>(i), sx, sy, depth });
        }

        std::sort(items.begin(), items.end(), [](const LabelItem& a, const LabelItem& b) { return a.depth < b.depth; });

        std::vector<ImVec2> placed;

        placed.reserve(items.size());

        float min_d = items.empty() ? 0.0f : items.front().depth;

        float span = items.empty() ? 1.0f : std::max(1.0f, items.back().depth - min_d);

        for (const auto& it : items) {
            bool crowded = std::any_of(placed.begin(), placed.end(), [&](const ImVec2& p) {
                return std::abs(p.x - it.sx) < 38.0f && std::abs(p.y - it.sy) < 18.0f;
            });

            if (crowded) continue;

            placed.emplace_back(it.sx, it.sy);

            float t = std::clamp((it.depth - min_d) / span, 0.0f, 1.0f);

            int alpha = static_cast<int>(240.0f - 135.0f * t);

            std::string tag = atoms[it.idx].symbol + std::to_string(it.idx + 1);

            drawPillLabel(draw_list, ImVec2(it.sx, it.sy), tag, IM_COL32(180, 185, 195, alpha / 2), IM_COL32(235, 240, 245, alpha));
        }
    }

    for (size_t s = 0; s < state.selected_atoms.size(); ++s) {
        int idx = state.selected_atoms[s];

        if (idx >= 0 && idx < static_cast<int>(atoms.size())) {
            const auto& a = atoms[idx]; float sx = 0.0f, sy = 0.0f;

            if (state.projectToScreen(a.position, sx, sy)) {
                ImVec2 center(sx, sy);

                std::string tag = "[" + std::to_string(s + 1) + "] " + a.symbol + std::to_string(idx + 1);

                ImVec2 text_sz = ImGui::CalcTextSize(tag.c_str());

                ImVec2 p_min(center.x + 8.0f, center.y - text_sz.y * 0.5f - 2.0f);

                ImVec2 p_max(p_min.x + text_sz.x + 8.0f, p_min.y + text_sz.y + 4.0f);

                draw_list->AddCircleFilled(center, 3.5f, IM_COL32(255, 255, 255, 255));

                draw_list->AddRectFilled(p_min, p_max, IM_COL32(20, 20, 20, 220), 3.0f);

                draw_list->AddRect(p_min, p_max, IM_COL32(255, 255, 255, 190), 3.0f);

                draw_list->AddText(ImVec2(p_min.x + 4.0f, p_min.y + 2.0f), IM_COL32(255, 255, 255, 255), tag.c_str());
            }
        }
    }
}
