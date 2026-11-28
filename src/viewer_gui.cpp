#include "viewer_gui.hpp"
#include "viewer_ptable.hpp"
#include "viewer_state.hpp"

#include <ImGuiFileDialog.h>
#include <imgui.h>
#include <imgui_impl_glfw.h>
#include <imgui_impl_opengl3.h>

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <string>

/// Defines configuration parameters for each modal file browser dialog.
struct FileDialogSpec {
    const char* key; const char* title; const char* filter; const char* default_name; ImGuiFileDialogFlags flags;
};

static constexpr FileDialogSpec kDialogs[] = {
    { "xyz",             "Open Molecular Structure / Trajectory", ".xyz,.*", nullptr,          ImGuiFileDialogFlags_None             },
    { "screenshot",      "Save Molecular View Screenshot",        ".png",    "screenshot.png", ImGuiFileDialogFlags_ConfirmOverwrite },
    { "save_geometry",   "Save Molecular Geometry",               ".xyz",    "geometry.xyz",   ImGuiFileDialogFlags_ConfirmOverwrite },
    { "save_trajectory", "Save Molecular Trajectory",             ".xyz",    "trajectory.xyz", ImGuiFileDialogFlags_ConfirmOverwrite },
};

ViewerGui::~ViewerGui() {
    if (!initialized) return;

    ImGui_ImplOpenGL3_Shutdown(); ImGui_ImplGlfw_Shutdown(); ImGui::DestroyContext();

    initialized = false;
}

bool ViewerGui::init(GLFWwindow* window) {
    IMGUI_CHECKVERSION(); ImGui::CreateContext();

    ImGuiIO& io = ImGui::GetIO();

    io.ConfigFlags |= ImGuiConfigFlags_NavEnableKeyboard;

    io.IniFilename              = nullptr;
    io.ConfigNavCaptureKeyboard =   false;

    ImGui::StyleColorsDark();

    if (!ImGui_ImplGlfw_InitForOpenGL(window, true) ) return false;
    if (!ImGui_ImplOpenGL3_Init("#version 330 core")) return false;

    initialized = true;

    return true;
}

void ViewerGui::newFrame() {
    ImGui_ImplOpenGL3_NewFrame(); ImGui_ImplGlfw_NewFrame(); ImGui::NewFrame();
}

void ViewerGui::toggleDialog(FileDialogKind kind) {
    if (isDialogOpen(kind)) closeDialog();

    else {
        openDialog(kind);
    }
}

void ViewerGui::openDialog(FileDialogKind kind) {
    const auto& spec = kDialogs[static_cast<int>(kind)];

    IGFD::FileDialogConfig config;

    config.path = "."; config.countSelectionMax = 1; config.flags = spec.flags;

    if (spec.default_name) config.fileName = spec.default_name;

    ImGuiFileDialog::Instance()->OpenDialog(spec.key, spec.title, spec.filter, config);
}

void ViewerGui::closeDialog() {
    if (isAnyDialogOpen()) ImGuiFileDialog::Instance()->Close();
}

bool ViewerGui::isDialogOpen(FileDialogKind kind) const {
    if (!initialized) return false;

    return ImGuiFileDialog::Instance()->IsOpened(kDialogs[static_cast<int>(kind)].key);
}

bool ViewerGui::isAnyDialogOpen() const {
    if (!initialized) return false;

    for (const auto& spec : kDialogs) {
        if (ImGuiFileDialog::Instance()->IsOpened(spec.key)) return true;
    }

    return false;
}

bool ViewerGui::isVisible(const ViewerState* state) const {
    bool has_sel = state && !state->selected_atoms.empty();

    bool add_active = state && state->add_mode;

    return show_controls || show_ptable || has_sel || add_active || isAnyDialogOpen();
}

void ViewerGui::render(ViewerState& state) {
    if (!isVisible(&state)) return;

    renderControls(state); renderFileDialogs(state); renderPeriodicTable(state); renderAddModeBanner(state); renderMeasurements(state);
}

void ViewerGui::draw() {
    ImGui::Render(); ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
}

bool ViewerGui::wantsCaptureMouse() const {
    return initialized && ImGui::GetIO().WantCaptureMouse;
}

bool ViewerGui::wantsCaptureKeyboard() const {
    return initialized && isVisible() && ImGui::GetIO().WantCaptureKeyboard;
}

bool ViewerGui::wantsTextInput() const {
    return initialized && isVisible() && ImGui::GetIO().WantTextInput;
}

void ViewerGui::renderControls(ViewerState& state) {
    if (!show_controls) return;

    ImGui::SetNextWindowSize(ImVec2(380, 560), ImGuiCond_FirstUseEver);

    if (ImGui::Begin("Molecular Viewer Controls", &show_controls)) {
        if (ImGui::Button("Open Molecule / Trajectory (Ctrl+O)", ImVec2(-1.0f, 0.0f))) {
            openDialog(FileDialogKind::Open);
        }

        const Geometry* cur_geom = state.trajectory.currentGeometry();

        bool has_traj = !state.trajectory.empty(), has_atoms = cur_geom && !cur_geom->getAtoms().empty();

        if (!has_atoms) ImGui::BeginDisabled();

        float btn_w = (ImGui::GetContentRegionAvail().x - ImGui::GetStyle().ItemSpacing.x) * 0.5f;

        if (ImGui::Button("Save Geometry (Ctrl+S)", ImVec2(btn_w, 0.0f))) {
            openDialog(FileDialogKind::SaveGeometry);
        }

        ImGui::SameLine();

        if (ImGui::Button("Save Trajectory (Ctrl+Shift+S)", ImVec2(btn_w, 0.0f))) {
            openDialog(FileDialogKind::SaveTrajectory);
        }

        if (!has_atoms) ImGui::EndDisabled();

        if (!has_traj) ImGui::BeginDisabled();

        if (ImGui::Button("Reset Geometry", ImVec2(-1.0f, 0.0f))) {
            state.resetGeometry();
        }

        if (!has_traj) ImGui::EndDisabled();

        std::string add_label = state.add_mode ? ("Mode: Add " + state.active_element + " (Esc)") : "Mode: Select / Move";

        if (ImGui::Button(add_label.c_str(), ImVec2(btn_w, 0.0f))) {
            state.add_mode = !state.add_mode;
        }

        ImGui::SameLine();

        if (ImGui::Button("Periodic Table (F2)", ImVec2(btn_w, 0.0f))) {
            show_ptable = !show_ptable;
        }

        int total = state.trajectory.frameCount(), cur = state.trajectory.currentFrame();

        if (ImGui::CollapsingHeader("Trajectory Playback", ImGuiTreeNodeFlags_DefaultOpen)) {
            if (total > 1) {
                int slider_frame = cur + 1; float wait_ms = state.trajectory.getWaitMs();

                if (ImGui::SliderInt("Frame", &slider_frame, 1, total)) {
                    state.trajectory.setFrame(slider_frame - 1); state.trajectory.setPaused(true);
                }

                if (ImGui::Button(state.trajectory.isPaused() ? "  Play  " : " Pause ")) {
                    state.trajectory.togglePause();
                }

                ImGui::SameLine();

                if (ImGui::Button(" < Prev ")) {
                    state.trajectory.stepFrame(-1); state.trajectory.setPaused(true);
                }

                ImGui::SameLine();

                if (ImGui::Button(" Next > ")) {
                    state.trajectory.stepFrame(1); state.trajectory.setPaused(true);
                }

                int fps = static_cast<int>(std::round(1000.0f / wait_ms));

                if (ImGui::SliderInt("Speed (FPS)", &fps, 1, 120)) {
                    state.trajectory.adjustSpeed((1000.0f / static_cast<float>(fps)) / wait_ms);
                }

                const char* loop_modes[] = { "Loop", "Ping-Pong", "Once" };

                int mode_idx = static_cast<int>(state.trajectory.getLoopMode());

                if (ImGui::Combo("Loop Mode", &mode_idx, loop_modes, 3)) {
                    state.trajectory.setLoopMode(static_cast<LoopMode>(mode_idx));
                }
            }

            else {
                ImGui::TextDisabled("Static structure");
            }
        }

        if (ImGui::CollapsingHeader("Display & Meshing", ImGuiTreeNodeFlags_DefaultOpen)) {
            const char* styles[] = { "Ball and Stick", "Space Filling", "Wireframe", "Licorice" };

            int style_idx = static_cast<int>(state.style);

            if (ImGui::Combo("Style (Tab)", &style_idx, styles, 4)) {
                state.style = static_cast<ViewStyle>(style_idx);
            }

            ImGui::ColorEdit3("Background Color", &state.bg_color.x);

            ImGui::Checkbox("Transparent Background", &state.transparent_bg);

            bool is_licorice = (state.style == ViewStyle::Licorice);

            if (is_licorice) ImGui::BeginDisabled();

            ImGui::SliderFloat("Atom Scale", &state.atom_scale, 0.2f, 3.0f, "%.2f");

            if (is_licorice) ImGui::EndDisabled();

            if (ImGui::Checkbox("Smooth Shading", &state.smooth_shading)) state.mesh_dirty = true;

            if (ImGui::SliderInt("Sphere Subdiv", &state.sphere_subdivisions, 0, 4)) state.mesh_dirty = true;

            if (ImGui::SliderInt("Cylinder Sectors", &state.cylinder_sectors, 4, 48)) state.mesh_dirty = true;

            if (ImGui::Button("Save Screenshot (Shift+S)")) {
                openDialog(FileDialogKind::Screenshot);
            }
        }

        if (ImGui::CollapsingHeader("Lighting & Shading", ImGuiTreeNodeFlags_DefaultOpen)) {
            ImGui::SliderFloat("Ambient",   &state.ambient_intensity,  0.0f,   1.0f, "%.2f");
            ImGui::SliderFloat("Diffuse",   &state.diffuse_intensity,  0.0f,   1.0f, "%.2f");
            ImGui::SliderFloat("Specular",  &state.specular_intensity, 0.0f,   1.0f, "%.2f");
            ImGui::SliderFloat("Shininess", &state.shininess,          1.0f, 128.0f, "%.1f");

            ImGui::SliderFloat("Light Offset X", &state.light_offset.x, -2.0f, 2.0f, "%.2f");
            ImGui::SliderFloat("Light Offset Y", &state.light_offset.y, -2.0f, 2.0f, "%.2f");

            if (ImGui::Button("Reset Lighting")) state.resetLighting();
        }

        if (ImGui::CollapsingHeader("Bonding & Connectivity", ImGuiTreeNodeFlags_DefaultOpen)) {
            const char* bond_styles[] = { "Single", "Multiple (Inferred)", "Dashed" };

            int bstyle_idx = static_cast<int>(state.bond_style);

            if (ImGui::Combo("Bond Style (Shift+Tab)", &bstyle_idx, bond_styles, 3)) {
                state.bond_style = static_cast<BondStyle>(bstyle_idx);

                state.trajectory.rebind(state.binding_factor, state.bond_radius, state.bond_style);
            }

            ImGui::Checkbox("Gradient Split-Color (G)", &state.gradient_bonds);

            if (ImGui::SliderFloat("Binding Factor", &state.binding_factor, 0.005f, 0.035f, "%.4f")) {
                state.trajectory.rebind(state.binding_factor, state.bond_radius, state.bond_style);
            }

            if (ImGui::SliderFloat("Bond Radius", &state.bond_radius, 0.01f, 0.30f, "%.3f")) {
                state.trajectory.rebind(state.binding_factor, state.bond_radius, state.bond_style);
            }

            if (state.gradient_bonds) ImGui::BeginDisabled();

            ImGui::ColorEdit3("Bond Color", &state.bond_color.x);

            if (state.gradient_bonds) ImGui::EndDisabled();

            if (ImGui::Button("Reset Bonds")) state.resetBonds();
        }

        if (ImGui::CollapsingHeader("Camera & Optics", ImGuiTreeNodeFlags_DefaultOpen)) {
            if (ImGui::Button("Reset Camera (R)")) state.camera.reset();

            const char* proj_modes[] = { "Perspective", "Orthographic" };

            int proj_idx = static_cast<int>(state.camera.projection);

            if (ImGui::Combo("Projection (P)", &proj_idx, proj_modes, 2)) {
                state.camera.projection = static_cast<ProjectionMode>(proj_idx);
            }

            ImGui::SliderFloat("Field of View", &state.camera.fov_deg, 10.0f,   120.0f, "%.1f deg");
            ImGui::SliderFloat("Near Plane",    &state.camera.z_near,   0.01f,   10.0f, "%.2f"    );
            ImGui::SliderFloat("Far Plane",     &state.camera.z_far,  100.00f, 5000.0f, "%.0f"    );

            ImGui::Text("Distance: %.2f", state.camera.distance);

            ImGui::Text("Target: (%.2f, %.2f, %.2f)", state.camera.target.x, state.camera.target.y, state.camera.target.z);
        }
    }

    ImGui::End();
}

void ViewerGui::renderFileDialogs(ViewerState& state) {
    const ImVec2 min_size(500.0f, 350.0f), max_size(1000.0f, 700.0f);

    for (size_t i = 0; i < 4; ++i) {
        const char* key = kDialogs[i].key;

        if (!ImGuiFileDialog::Instance()->IsOpened(key)) continue;

        if (ImGuiFileDialog::Instance()->Display(key, ImGuiWindowFlags_NoCollapse, min_size, max_size)) {
            if (ImGuiFileDialog::Instance()->IsOk()) {
                std::string path = ImGuiFileDialog::Instance()->GetFilePathName();

                switch (static_cast<FileDialogKind>(i)) {
                    case FileDialogKind::Open:           state.loadTrajectory(path);           break;
                    case FileDialogKind::Screenshot:     state.pending_screenshot_path = path; break;
                    case FileDialogKind::SaveGeometry:   state.saveGeometry(path);             break;
                    case FileDialogKind::SaveTrajectory: state.saveTrajectory(path);           break;
                }
            }

            ImGuiFileDialog::Instance()->Close();
        }
    }
}

void ViewerGui::renderMeasurements(ViewerState& state) {
    if (state.selected_atoms.empty()) return;

    const Geometry* geom = state.trajectory.currentGeometry();

    if (!geom) return;

    renderFloatingLabels(state, *geom);

    const auto& atoms = geom->getAtoms();

    ImGui::SetNextWindowPos(ImVec2(16.0f, 16.0f), ImGuiCond_FirstUseEver);

    float max_h = std::max(160.0f, ImGui::GetIO().DisplaySize.y - 32.0f);

    ImGui::SetNextWindowSizeConstraints(ImVec2(0.0f, 0.0f), ImVec2(FLT_MAX, max_h));

    ImGui::SetNextWindowBgAlpha(0.85f);

    if (ImGui::Begin("Geometric Measurements & Inspector", nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
        const float kAng2Bohr = 1.8897261246f, kRad2Deg = 180.0f / 3.14159265358979323846f;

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

                ImGui::Text("Bond Distance (1-2):"); ImGui::Text("  %.4f Å  (%.4f Bohr)", d, d * kAng2Bohr);
            }

            else if (count == 3) {
                float th = computeAngle(p1, p2, atoms[state.selected_atoms[2]].position);

                ImGui::Text("Bond Angle (1-2-3):"); ImGui::Text("  %.2f deg  (%.4f rad)", th * kRad2Deg, th);
            }

            else {
                const vec3& p3 = atoms[state.selected_atoms[2]].position;
                const vec3& p4 = atoms[state.selected_atoms[3]].position;

                float ph = computeDihedral(p1, p2, p3, p4);

                ImGui::Text("Dihedral Angle (1-2-3-4):"); ImGui::Text("  %.2f deg  (%.4f rad)", ph * kRad2Deg, ph);
            }

            ImGui::Separator();
        }

        ImGui::TextDisabled("Selected Atoms (%zu):", count);

        for (size_t s = 0; s < count; ++s) {
            int idx = state.selected_atoms[s];

            if (idx >= 0 && idx < static_cast<int>(atoms.size())) {
                const auto& a = atoms[idx];

                ImGui::Text("[%zu] Atom #%d (%s):", s + 1, idx + 1, a.symbol.c_str());

                ImGui::Text("    (%.3f, %.3f, %.3f) Å | r_cov: %.1f pm", a.position.x, a.position.y, a.position.z, a.covalent);
            }
        }

        if (ImGui::Button("Clear Selection (C)")) state.clearSelection();

        ImGui::SameLine();

        if (ImGui::Button("Delete (Del)")) state.deleteSelectedAtoms();

        ImGui::SameLine();

        if (ImGui::Button("Reset Geometry")) state.resetGeometry();
    }

    ImGui::End();
}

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

            if (ImGui::Button("Exit Add Mode (Esc)")) {
                state.add_mode = false; show_ptable = false;
            }
        }
    }

    ImGui::End();
}

void ViewerGui::renderAddModeBanner(ViewerState& state) {
    if (!state.add_mode) return;

    ImVec2 disp = ImGui::GetIO().DisplaySize;

    ImGui::SetNextWindowPos(ImVec2(disp.x - 16.0f, 16.0f), ImGuiCond_Always, ImVec2(1.0f, 0.0f));

    ImGui::SetNextWindowBgAlpha(0.85f);

    ImGuiWindowFlags flags1 =                      ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_AlwaysAutoResize;
    ImGuiWindowFlags flags2 = ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoNav | ImGuiWindowFlags_NoMove;

    ImGuiWindowFlags flags = flags1 | flags2;
                             

    if (ImGui::Begin("##AddAtomBanner", nullptr, flags)) {
        ImGui::Text("Add Atom: %s (Left Click to place)", state.active_element.c_str());

        ImGui::SameLine();

        if (ImGui::SmallButton("Element (F2)")) show_ptable = true;

        ImGui::SameLine();

        if (ImGui::SmallButton("Done (Esc)")) state.add_mode = false;
    }

    ImGui::End();
}

void ViewerGui::renderFloatingLabels(const ViewerState& state, const Geometry& geom) {
    ImDrawList* draw_list = ImGui::GetBackgroundDrawList();

    const auto& atoms = geom.getAtoms();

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

                draw_list->AddRectFilled(p_min, p_max, IM_COL32(20, 20, 20, 210), 3.0f);

                draw_list->AddRect(p_min, p_max, IM_COL32(255, 255, 255, 180), 3.0f);

                draw_list->AddText(ImVec2(p_min.x + 4.0f, p_min.y + 2.0f), IM_COL32(255, 255, 255, 255), tag.c_str());
            }
        }
    }
}
