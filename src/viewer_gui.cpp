/// Renders molecular editing controls, trajectory playback, and structure export dialogs.
#include "viewer_gui.hpp"
#include "viewer_ptable.hpp"
#include "viewer_shortcuts.hpp"
#include "viewer_state.hpp"

#include <ImGuiFileDialog.h>
#include <imgui.h>
#include <imgui_internal.h>
#include <imgui_impl_glfw.h>
#include <imgui_impl_opengl3.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <string>
#include <utility>

/// Documentation URL for the molecular viewer, shown in the Help menu and About window.
static constexpr const char* kDocumentationUrl = "https://tjira.github.io/zinq";

/// Height of the interface text in unscaled pixels.
static constexpr float kFontSize = 15.0f;

/// Default view style and bond style names for the controls panel, used in the View tab and the File / View menu.
static constexpr const char* kViewStyles[] = { "Ball and Stick", "Space Filling", "Wireframe", "Licorice" };

/// Default view style and bond style names for the controls panel, used in the View tab and the File / View menu.
static constexpr const char* kBondStyles[] = { "Single", "Multiple (Inferred)", "Dashed" };

/// Defines configuration parameters for each modal file browser dialog.
struct FileDialogSpec {
    const char* key; const char* title; const char* filter; const char* default_name; ImGuiFileDialogFlags flags;
};

static constexpr FileDialogSpec kDialogs[] = {
    { "xyz",             "Open Molecule / Trajectory",         ".xyz,.cube,.*", nullptr,          ImGuiFileDialogFlags_None             },
    { "cube",            "Open Cube",                          ".cube,.xyz,.*", nullptr,          ImGuiFileDialogFlags_None             },
    { "screenshot",      "Save Molecular View Screenshot",     ".png",          "screenshot.png", ImGuiFileDialogFlags_ConfirmOverwrite },
    { "save_geometry",   "Save Molecular Geometry",            ".xyz",          "geometry.xyz",   ImGuiFileDialogFlags_ConfirmOverwrite },
    { "save_trajectory", "Save Molecular Trajectory",          ".xyz",          "trajectory.xyz", ImGuiFileDialogFlags_ConfirmOverwrite },
    { "save_input",      "Save Calculation Input",             ".json",         "input.json",     ImGuiFileDialogFlags_ConfirmOverwrite },
    { "calc_directory",  "Choose Calculation Directory",       nullptr,         nullptr,          ImGuiFileDialogFlags_None             },
    { "save_plot",       "Save Plot",                          ".png",          "plot.png",       ImGuiFileDialogFlags_ConfirmOverwrite },
    { "save_plot_input", "Export Plot as Input",               ".json",         "plot.json",      ImGuiFileDialogFlags_ConfirmOverwrite },
    { "open_plot_file",  "Open Matrix / Plot Input",           ".mat,.json,.*", nullptr,          ImGuiFileDialogFlags_None             },
    { "save_view",       "Save View as Input",                 ".json",         "view.json",      ImGuiFileDialogFlags_ConfirmOverwrite },
};

/// Resets the visible file type when opening a viewer dialog, even after another dialog changed the filter.
class ViewerFileDialog : public ImGuiFileDialog {
public:
    /// Opens a workspace file browser with the first listed extension selected.
    void open(const FileDialogSpec& spec, IGFD::PaneFun side_pane = {}) {
        IGFD::FileDialogConfig config;

        config.path = "."; config.countSelectionMax = 1; config.flags = spec.flags;

        if (side_pane) {
            config.sidePaneWidth = std::min(300.0f * ImGui::GetStyle().FontScaleDpi, ImGui::GetIO().DisplaySize.x * 0.4f);

            config.sidePane = std::move(side_pane);
        }

        if (spec.default_name) config.fileName = spec.default_name;

        OpenDialog(spec.key, spec.title, spec.filter, config);

        if (!IsOpened(spec.key) || !spec.filter) return;

        const std::string filters(spec.filter);

        m_FileDialogInternal.filterManager.SetSelectedFilterWithExt(filters.substr(0, filters.find(',')));
    }
};

/// Provides the file browser shared by the molecular viewer's open and save actions.
static ViewerFileDialog& fileDialog() {
    static ViewerFileDialog dialog;
    return dialog;
}

/// Converts a layout length in unscaled pixels to physical pixels using the monitor DPI scale.
static float px(float length) {
    return length * ImGui::GetStyle().FontScaleDpi;
}

/// Returns the warm amber accent color that marks edit-mode widgets and the viewport frame.
static ImVec4 editAccent() {
    return ImVec4(1.00f, 0.75f, 0.30f, 1.00f);
}

/// Attaches a tooltip naming the keyboard shortcut of the preceding widget.
static void shortcutHint(Action action) {
    ImGui::SetItemTooltip("The shortcut is '%s'.", shortcutLabel(action));
}

/// Attaches a tooltip naming the two keyboard shortcuts of the preceding widget.
static void shortcutHint(Action first, Action second) {
    ImGui::SetItemTooltip("The shortcuts are '%s' and '%s'.", shortcutLabel(first), shortcutLabel(second));
}

/// Opens a fixed, undecorated translucent overlay anchored to the viewport by a normalized pivot (0,0 top-left to 1,1 bottom-right).
static bool beginOverlay(const char* id, const ImVec2& pivot, ImGuiWindowFlags extra_flags = ImGuiWindowFlags_None) {
    ImVec2 disp = ImGui::GetIO().DisplaySize; float pad = px(12.0f);

    ImGui::SetNextWindowPos(ImVec2(pad + pivot.x * (disp.x - 2.0f * pad), pad + pivot.y * (disp.y - 2.0f * pad)), ImGuiCond_Always, pivot);

    ImGui::SetNextWindowBgAlpha(0.8f);

    ImGuiWindowFlags flags = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoFocusOnAppearing;

    flags |= ImGuiWindowFlags_NoNav | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoSavedSettings | extra_flags;

    return ImGui::Begin(id, nullptr, flags);
}

/// Loads a proportional system UI font when one is installed, falling back to ImGui's embedded scalable vector font.
static void loadUiFont(float size) {
    static constexpr const char* kCandidates[] = {
        "C:/Windows/Fonts/segoeui.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/usr/share/fonts/TTF/DejaVuSans.ttf",
        "/usr/share/fonts/dejavu-sans-fonts/DejaVuSans.ttf",
        "/usr/share/fonts/truetype/noto/NotoSans-Regular.ttf",
        "/usr/share/fonts/noto/NotoSans-Regular.ttf",
        "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
    };

    ImGuiIO& io = ImGui::GetIO();

    for (const char* path : kCandidates) {
        std::FILE* file = std::fopen(path, "rb");

        if (!file) continue;

        std::fclose(file);

        if (io.Fonts->AddFontFromFileTTF(path, size)) return;
    }

    ImFontConfig config; config.SizePixels = size;

    io.Fonts->AddFontDefaultVector(&config);
}

/// Loads a monospaced system font for calculation output and input text, returning null when none is installed.
static ImFont* loadMonoFont(float size) {
    static constexpr const char* kCandidates[] = {
        "C:/Windows/Fonts/consola.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf",
        "/usr/share/fonts/TTF/DejaVuSansMono.ttf",
        "/usr/share/fonts/dejavu-sans-mono-fonts/DejaVuSansMono.ttf",
        "/usr/share/fonts/truetype/noto/NotoSansMono-Regular.ttf",
        "/usr/share/fonts/noto/NotoSansMono-Regular.ttf",
        "/usr/share/fonts/truetype/liberation/LiberationMono-Regular.ttf",
    };

    for (const char* path : kCandidates) {
        std::FILE* file = std::fopen(path, "rb");

        if (!file) continue;

        std::fclose(file);

        if (ImFont* font = ImGui::GetIO().Fonts->AddFontFromFileTTF(path, size)) return font;
    }

    return nullptr;
}

/// Labels a cube field by its molecular orbital and its offset from the frontier orbitals, e.g. "MO 4 (HOMO-1)".
static std::string cubeFieldLabel(const ViewerState& state, int k) {
    const CubeField& field = state.cube.fields[k]; const int homo = state.cubeHomo();

    if (field.mo_index <= 0 || homo <= 0) return field.label;

    const int offset = field.mo_index <= homo ? field.mo_index - homo : field.mo_index - homo - 1;

    std::string tag = field.mo_index <= homo ? "HOMO" : "LUMO";

    if (offset != 0) tag += (offset > 0 ? "+" : "") + std::to_string(offset);

    return field.label + " (" + tag + ")";
}

/// Moves visible top-level windows except backgrounds inside the viewport with a small margin, shrinking resizable ones that do not fit.
static void keepWindowsInViewport() {
    const ImVec2 disp = ImGui::GetIO().DisplaySize; const float margin = px(8.0f);

    ImGuiWindowFlags skipped = ImGuiWindowFlags_ChildWindow | ImGuiWindowFlags_Tooltip | ImGuiWindowFlags_Popup;

    skipped |= ImGuiWindowFlags_NoBringToFrontOnFocus;

    for (ImGuiWindow* window : ImGui::GetCurrentContext()->Windows) {
        if (!window->Active || window->Hidden || (window->Flags & skipped)) continue;

        const ImVec2 room(std::max(0.0f, disp.x - 2.0f * margin), std::max(0.0f, disp.y - 2.0f * margin));

        const bool resizable = !(window->Flags & (ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoResize));

        if (resizable && (window->Size.x > room.x || window->Size.y > room.y)) {
            ImGui::SetWindowSize(window, ImVec2(std::min(window->Size.x, room.x), std::min(window->Size.y, room.y)));
        }

        const ImVec2 size = window->Size;

        const float x = std::clamp(window->Pos.x, margin, std::max(margin, disp.x - margin - size.x));
        const float y = std::clamp(window->Pos.y, margin, std::max(margin, disp.y - margin - size.y));

        if (x != window->Pos.x || y != window->Pos.y) ImGui::SetWindowPos(window, ImVec2(x, y));
    }
}

/// Releases ImGui backend and context resources.
ViewerGui::~ViewerGui() {
    if (!initialized) return;

    closeDialog();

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

    if (ui_scale != 1.0f) style.ScaleAllSizes(ui_scale);
}

/// Loads the proportional font and applies the dark theme to the current ImGui context with all sizes multiplied by a scale.
void applyUiStyle(float ui_scale) {
    loadUiFont(kFontSize); applyViewerTheme(ui_scale);

    ImGui::GetStyle().FontSizeBase = kFontSize; ImGui::GetStyle().FontScaleDpi = ui_scale;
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

    applyUiStyle(std::max(1.0f, std::max(xscale, yscale))); mono_font = loadMonoFont(kFontSize);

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
void ViewerGui::toggleDialog(FileDialogKind kind, const ViewerState& state) {
    if (isDialogOpen(kind)) closeDialog();

    else {
        openDialog(kind, state);
    }
}

/// Opens a modal file selection dialog of the given kind.
void ViewerGui::openDialog(FileDialogKind kind, const ViewerState& state) {
    if (isAnyDialogOpen()) return;

    if (kind == FileDialogKind::SaveGeometry || kind == FileDialogKind::SaveTrajectory) {
        openXyzExport(kind, state.trajectory); return;
    }

    fileDialog().open(kDialogs[static_cast<int>(kind)]);
}

/// Opens the dialog that selects a saved or an opened file of a line plot.
void ViewerGui::openPlotDialog(FileDialogKind kind) {
    if (!isAnyDialogOpen()) fileDialog().open(kDialogs[static_cast<int>(kind)]);
}

/// Renders a centered getting-started hint over a window whose plots have no lines.
void ViewerGui::renderEmptyPlotHint() {
    if (isAnyDialogOpen()) return;

    if (beginOverlay("##EmptyPlotHint", ImVec2(0.5f, 0.5f))) {
        ImGui::TextUnformatted("No File Loaded");

        ImGui::TextDisabled("Drop a '.mat' or '.json' file here to open it.");

        ImGui::Spacing();

        if (ImGui::SmallButton("Open File...")) openPlotDialog(FileDialogKind::OpenPlotFile);

        shortcutHint(Action::OpenFile);
    }

    ImGui::End();
}

/// Renders the open dialog and the toast over a line plot, returning the path and setting the kind once it is confirmed.
std::string ViewerGui::renderPlotOverlays(FileDialogKind& kind) {
    const ImVec2 screen = ImGui::GetIO().DisplaySize; std::string path; ViewerFileDialog& dialog = fileDialog();

    const ImVec2 size(std::min(px(700.0f), screen.x - px(16.0f)), std::min(px(450.0f), screen.y - px(16.0f)));

    ImGui::SetNextWindowPos(ImVec2(0.5f * screen.x, 0.5f * screen.y), ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));

    for (const FileDialogKind shown : { FileDialogKind::SavePlot, FileDialogKind::SavePlotInput, FileDialogKind::OpenPlotFile }) {
        if (!dialog.Display(kDialogs[static_cast<int>(shown)].key, ImGuiWindowFlags_NoCollapse, size)) continue;

        if (dialog.IsOk()) {
            path = dialog.GetFilePathName(IGFD_ResultMode_AddIfNoFileExt); kind = shown;
        }

        closeDialog();
    }

    renderToast();

    return path;
}

/// Closes any currently active modal file selection dialog.
void ViewerGui::closeDialog() {
    if (!isAnyDialogOpen()) return;

    fileDialog().Close();
    export_geometry = {};
    export_order.clear();
}

/// Checks whether the specified modal file selection dialog is currently open.
bool ViewerGui::isDialogOpen(FileDialogKind kind) const {
    if (!initialized) return false;

    return fileDialog().IsOpened(kDialogs[static_cast<int>(kind)].key);
}

/// Checks whether any modal file selection dialog is currently open.
bool ViewerGui::isAnyDialogOpen() const {
    return initialized && fileDialog().IsOpened();
}

/// Returns whether any part of the graphical user interface overlay is currently displayed.
bool ViewerGui::isVisible(const ViewerState* state) const {
    bool has_sel = state && !state->selected_atoms.empty();

    bool add_active    = state &&         state->add_mode;
    bool labels_active = state && state->show_atom_labels;

    const Geometry* geom = state ? state->trajectory.currentGeometry() : nullptr;

    bool empty_scene = state && (!geom || geom->getAtoms().empty());

    bool transient = state && (!state->last_error.empty() || state->mouse.box_selecting);

    bool overlays = transient || has_sel || add_active || labels_active || empty_scene || isToastActive() || isAnyDialogOpen();

    overlays = overlays || pubchem.isOpen();

    bool calculation = calc.show_settings || calc.show_output;

    return show_controls || show_ptable || show_fps || show_help || show_about || show_hud || calculation || overlays;
}

/// Shows a short-lived toast at the top of the viewport for the given seconds, e.g. after a file was saved.
void ViewerGui::notify(const std::string& message, double seconds) {
    toast_text = message; toast_time = glfwGetTime(); toast_seconds = seconds;
}

/// Returns whether a confirmation toast is still within its display lifetime.
bool ViewerGui::isToastActive() const {
    return !toast_text.empty() && glfwGetTime() - toast_time < toast_seconds;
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

    renderEditOverlay(state);

    renderControls(state); calc.render(state); renderFileDialogs(state); renderPeriodicTable(state);

    renderHelpOverlay(); renderAboutWindow(state);

    if (!state.last_error.empty()) ImGui::OpenPopup("Error");

    if (ImGui::BeginPopupModal("Error", nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
        ImGui::TextUnformatted(state.last_error.c_str());

        ImGui::Spacing();

        if (ImGui::Button("OK", ImVec2(px(120.0f), 0.0f))) {
            state.last_error.clear(); ImGui::CloseCurrentPopup();
        }

        ImGui::EndPopup();
    }

    renderCornerHint(state); renderTrajectoryBar(state); renderNavigationHint(state); renderAddModeBanner(state);

    renderEditFrame(state); renderSelectionBox(state); renderEmptyHint(state); renderPubChemSearch(state); renderToast();

    if (show_fps) renderFpsOverlay(fps);
}

/// Renders the fading top-center confirmation toast.
void ViewerGui::renderToast() {
    if (!isToastActive()) return;

    float remaining = static_cast<float>(toast_seconds - (glfwGetTime() - toast_time));

    ImGui::PushStyleVar(ImGuiStyleVar_Alpha, std::clamp(remaining / 0.5f, 0.0f, 1.0f));

    if (beginOverlay("##Toast", ImVec2(0.5f, 0.0f), ImGuiWindowFlags_NoInputs)) {
        ImGui::PushTextWrapPos(ImGui::GetCursorPosX() + px(560.0f)); ImGui::TextUnformatted(toast_text.c_str()); ImGui::PopTextWrapPos();
    }

    ImGui::End(); ImGui::PopStyleVar();
}

/// Renders a centered getting-started hint with a PubChem search when no molecule is loaded.
void ViewerGui::renderEmptyHint(ViewerState& state) {
    const Geometry* geom = state.trajectory.currentGeometry();

    if ((geom && !geom->getAtoms().empty()) || state.add_mode || isAnyDialogOpen()) return;

    if (beginOverlay("##EmptyHint", ImVec2(0.5f, 0.5f))) {
        ImGui::TextUnformatted("No Molecule Loaded");

        ImGui::TextDisabled("Drop an '.xyz' or '.cube' file here to open it.");

        ImGui::Spacing(); pubchem.render(state); ImGui::Spacing();

        if (ImGui::SmallButton("Open File...")) openDialog(FileDialogKind::OpenGeometry, state);

        shortcutHint(Action::OpenFile);

        ImGui::SameLine();

        if (ImGui::SmallButton("Build Molecule")) state.setEditMode(true);

        shortcutHint(Action::ToggleEdit);

        ImGui::SameLine(); ImGui::BeginDisabled(pubchem.isLoading());

        if (ImGui::SmallButton("Surprise Me")) surprise(state);

        ImGui::SetItemTooltip("Loads a random compound from PubChem."); ImGui::EndDisabled();
    }

    ImGui::End();
}

/// Renders the PubChem search as an overlay over a loaded molecule, abandoning a download whose search is no longer shown.
void ViewerGui::renderPubChemSearch(ViewerState& state) {
    const Geometry* geom = state.trajectory.currentGeometry();

    const bool hint = (!geom || geom->getAtoms().empty()) && !state.add_mode && !isAnyDialogOpen();

    if (hint) return;

    if (isAnyDialogOpen()) {
        pubchem.cancel(); return;
    }

    if (!pubchem.isOpen()) {
        pubchem.finishRandom(state); return;
    }

    if (beginOverlay("##PubChemSearch", ImVec2(0.5f, 0.25f))) pubchem.render(state);

    ImGui::End();
}

/// Starts loading a random PubChem compound unless a structure download is running, announcing it when no start screen shows progress.
void ViewerGui::surprise(ViewerState& state) {
    const Geometry* geom = state.trajectory.currentGeometry();

    if (pubchem.isLoading()) return;

    pubchem.surprise(state);

    if (geom && !geom->getAtoms().empty()) notify("A random compound is being loaded from PubChem, and 'Esc' cancels it.");
}

/// Draws the translucent rubber-band rectangle of an in-progress Ctrl+Drag box selection.
void ViewerGui::renderSelectionBox(const ViewerState& state) {
    if (!state.mouse.box_selecting) return;

    ImVec2 a(state.mouse.press_x, state.mouse.press_y), b = ImGui::GetIO().MousePos;

    ImDrawList* dl = ImGui::GetForegroundDrawList();

    dl->AddRectFilled(a, b, IM_COL32(110, 170, 255, 40));

    dl->AddRect(a, b, IM_COL32(110, 170, 255, 200), 0.0f, 0, px(1.0f));
}

/// Outlines the viewport with the edit accent color while edit mode is active.
void ViewerGui::renderEditFrame(const ViewerState& state) {
    if (!state.add_mode) return;

    ImVec2 disp = ImGui::GetIO().DisplaySize; float half = px(1.5f);

    ImU32 color = ImGui::GetColorU32(editAccent());

    ImGui::GetBackgroundDrawList()->AddRect(ImVec2(half, half), ImVec2(disp.x - half, disp.y - half), color, 0.0f, 0, 2.0f * half);
}

/// Dispatches generated ImGui geometry draw commands to the active OpenGL rasterizer.
void ViewerGui::draw() {
    keepWindowsInViewport(); ImGui::Render(); ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
}

/// Renders a compact bottom-left FPS counter overlay using an exponentially smoothed frame rate.
void ViewerGui::renderFpsOverlay(float fps) {
    if (beginOverlay("##FpsOverlay", ImVec2(0.0f, 1.0f), ImGuiWindowFlags_NoInputs)) {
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
        bar->ScrollingTarget = std::clamp(bar->ScrollingTarget - ImGui::GetIO().MouseWheel * px(36.0f), 0.0f, max_scroll);
    }
}

/// Constructs parameter tuning and camera optics control panels.
void ViewerGui::renderControls(ViewerState& state) {
    if (!show_controls) return;

    ImGui::SetNextWindowSize(ImVec2(px(400.0f), px(520.0f)), ImGuiCond_FirstUseEver);

    if (ImGui::Begin("Molecular Viewer Controls", &show_controls, ImGuiWindowFlags_MenuBar)) {
        renderMenuBar(state);

        ImGuiTabBarFlags tab_flags = ImGuiTabBarFlags_TabListPopupButton | ImGuiTabBarFlags_FittingPolicyScroll;

        bool focus_inspector = state.add_mode && !state.selected_atoms.empty() && state.selected_atoms != last_selection;

        last_selection = state.selected_atoms;

        if (ImGui::BeginTabBar("ControlsTabs", tab_flags)) {
            scrollActiveTabBar();

            if (ImGui::BeginTabItem("View")) {
                renderViewTab(state); ImGui::EndTabItem();
            }

            if (ImGui::BeginTabItem("Selection", nullptr, focus_inspector ? ImGuiTabItemFlags_SetSelected : ImGuiTabItemFlags_None)) {
                renderSelectionInspector(state); ImGui::EndTabItem();
            }

            if (state.trajectory.frameCount() > 1 && ImGui::BeginTabItem("Trajectory")) {
                renderTrajectoryTab(state); ImGui::EndTabItem();
            }

            if (!state.cube.empty() && ImGui::BeginTabItem("Orbitals")) {
                renderOrbitalControls(state); ImGui::EndTabItem();
            }

            if (ImGui::BeginTabItem("Render")) {
                renderRenderTab(state); ImGui::EndTabItem();
            }

            ImGui::EndTabBar();
        }
    }

    ImGui::End();
}

/// Constructs the File / Edit / View / Calculation / Help menu bar of the controls panel, listing each action's keyboard shortcut.
void ViewerGui::renderMenuBar(ViewerState& state) {
    if (!ImGui::BeginMenuBar()) return;

    const Geometry* geom = state.trajectory.currentGeometry();

    bool has_atoms = geom && !geom->getAtoms().empty(), has_sel = !state.selected_atoms.empty();

    auto key = [](Action action) { return shortcutLabel(action); };

    if (ImGui::BeginMenu("File")) {
        if (ImGui::MenuItem("Open...", key(Action::OpenFile))) openDialog(FileDialogKind::OpenGeometry, state);
        if (ImGui::MenuItem("Open Cube..."))                   openDialog(FileDialogKind::OpenCube,     state);

        if (ImGui::MenuItem("Clear Cube", nullptr, false, !state.cube.empty())) state.clearCube();

        if (ImGui::MenuItem("Close", key(Action::CloseMolecule), false, !state.trajectory.empty())) state.closeMolecule();

        ImGui::SetItemTooltip("Closes the molecule and its cube and returns to the start screen, which 'Undo' cannot revert.");

        ImGui::Separator();

        if (ImGui::MenuItem("Search PubChem...", key(Action::SearchPubChem))) pubchem.show();

        if (ImGui::MenuItem("Random PubChem Compound", key(Action::RandomPubChem), false, !pubchem.isLoading())) surprise(state);

        ImGui::Separator();

        if (ImGui::MenuItem(has_sel ? "Copy Selection as XYZ" : "Copy as XYZ", key(Action::CopyXyz ), false, has_atoms))  state.copyXyz();
        if (ImGui::MenuItem("Paste XYZ",                                       key(Action::PasteXyz)                  )) state.pasteXyz();

        ImGui::Separator();

        if (ImGui::MenuItem("Save Geometry...", key(Action::SaveGeometry), false, has_atoms)) {
            openDialog(FileDialogKind::SaveGeometry, state);
        }

        if (ImGui::MenuItem("Save Trajectory...", key(Action::SaveTrajectory), false, !state.trajectory.empty())) {
            openDialog(FileDialogKind::SaveTrajectory, state);
        }

        ImGui::Separator();

        if (ImGui::MenuItem("Save Screenshot...", key(Action::ScreenshotDialog))) openDialog(FileDialogKind::Screenshot, state);
        if (ImGui::MenuItem("Quick PNG",          key(Action::QuickScreenshot )))                state.triggerQuickScreenshot();

        if (ImGui::MenuItem("Save View as Input...", nullptr, false, has_atoms)) openDialog(FileDialogKind::SaveView, state);

        ImGui::SetItemTooltip("Saves the opened files, camera, and graphics as a zinq input file that shows the same view.");

        ImGui::Separator();

        if (ImGui::MenuItem("Quit", key(Action::Quit))) glfwSetWindowShouldClose(state.window, GLFW_TRUE);

        ImGui::EndMenu();
    }

    if (ImGui::BeginMenu("Edit")) {
        if (ImGui::MenuItem("Undo", key(Action::Undo), false, state.canUndo())) state.undo();
        if (ImGui::MenuItem("Redo", key(Action::Redo), false, state.canRedo())) state.redo();

        ImGui::Separator();

        if (ImGui::MenuItem("Edit Mode",         key(Action::ToggleEdit), state.add_mode)) state.setEditMode(!state.add_mode);
        if (ImGui::MenuItem("Periodic Table...", nullptr,                 show_ptable   ))         show_ptable = !show_ptable;

        ImGui::Separator();

        renderSelectMenuItems(state);

        ImGui::Separator();

        if (ImGui::MenuItem("Delete Selected", key(Action::DeleteSelection), false, has_sel && state.add_mode  )) state.deleteSelectedAtoms();
        if (ImGui::MenuItem("Add Hydrogens",   key(Action::AddHydrogens),    false, has_atoms && state.add_mode))        state.addHydrogens();

        if (ImGui::MenuItem("Clean Up Geometry", key(Action::CleanUp), false, has_atoms)) state.cleanUpGeometry();

        ImGui::SetItemTooltip("Relaxes bond lengths, angles, torsions, and clashes with a simple force field, which 'Undo' reverts.");

        if (ImGui::MenuItem("Reset Geometry", nullptr, false, state.add_mode && geom && geom->canReset())) state.resetGeometry();

        ImGui::EndMenu();
    }

    if (ImGui::BeginMenu("View")) {
        bool ortho = state.camera.projection == ProjectionMode::Orthographic;

        renderStyleMenu(state);

        ImGui::Separator();

        if (ImGui::MenuItem("Reset Camera",    key(Action::ResetCamera))                   )    state.resetCamera();
        if (ImGui::MenuItem("Fit Molecule",    key(Action::FitCamera))                     )      state.fitCamera();
        if (ImGui::MenuItem("Focus Selection", key(Action::FocusSelection), false, has_sel)) state.focusSelection();

        if (ImGui::BeginMenu("Align View")) {
            if (ImGui::MenuItem("XY Plane (+Z)", key(Action::ViewXY))) state.camera.setViewPreset(0);
            if (ImGui::MenuItem("XZ Plane (+Y)", key(Action::ViewXZ))) state.camera.setViewPreset(1);
            if (ImGui::MenuItem("YZ Plane (+X)", key(Action::ViewYZ))) state.camera.setViewPreset(2);

            ImGui::EndMenu();
        }

        if (ImGui::MenuItem("Orthographic", key(Action::ToggleProjection), ortho)) state.camera.toggleProjection();

        ImGui::MenuItem("Turntable Orbit", key(Action::ToggleTurntable), &state.camera.turntable);

        ImGui::Separator();

        ImGui::MenuItem("Atom Labels",     key(Action::Labels),        &state.show_atom_labels                 );
        ImGui::MenuItem("3D Measurements", key(Action::Measurements),  &state.show_measurements_3d             );
        ImGui::MenuItem("Orbital",         key(Action::Orbital),       &state.show_orbital, !state.cube.empty());

        ImGui::Separator();

        if (ImGui::MenuItem("Dark / Light Background", key(Action::Background)))                   state.toggleBackground();
        if (ImGui::MenuItem("Fullscreen",              key(Action::Fullscreen), state.fullscreen)) state.toggleFullscreen();

        ImGui::Separator();

        ImGui::MenuItem("Viewport HUD", key(Action::Hud), &show_hud);
        ImGui::MenuItem("FPS Counter",  key(Action::Fps), &show_fps);

        if (ImGui::MenuItem("Hide Controls", key(Action::Controls))) show_controls = false;

        ImGui::EndMenu();
    }

    if (ImGui::BeginMenu("Calculation")) {
        ImGui::MenuItem("Setup...", key(Action::Calculation),       &calc.show_settings);
        ImGui::MenuItem("Output",   key(Action::CalculationOutput), &calc.show_output  );

        ImGui::Separator();

        if (ImGui::MenuItem("Run",  key(Action::RunCalculation),  false, calc.canRun(state))) calc.run(state);
        if (ImGui::MenuItem("Stop", key(Action::StopCalculation), false, calc.isRunning() ))      calc.stop();

        ImGui::Separator();

        if (ImGui::MenuItem("Optimize Geometry", key(Action::OptimizeGeometry), false, calc.canRun(state))) calc.optimize(state);

        ImGui::SetItemTooltip("Optimizes the geometry with the method and basis of the setup, which 'Undo' reverts.");

        ImGui::EndMenu();
    }

    if (ImGui::BeginMenu("Help")) {
        ImGui::MenuItem("Keyboard & Mouse Shortcuts", key(Action::Help), &show_help);

        if (ImGui::MenuItem("Documentation", nullptr, false, state.host && state.host->open_url)) {
            state.host->open_url(state.host->ctx, kDocumentationUrl);
        }

        ImGui::SetItemTooltip("Opens the documentation of zinq in the web browser.");

        ImGui::Separator();

        ImGui::MenuItem("About Zinq", nullptr, &show_about);

        ImGui::EndMenu();
    }

    if (calc.isRunning()) calc.renderRunningChip();

    std::string mode = state.isPlacing() ? "Edit (" + state.toolName() + ")" : (state.add_mode ? "Edit" : "Select");

    float mode_w = ImGui::CalcTextSize(mode.c_str()).x + 2.0f * ImGui::GetStyle().ItemSpacing.x;

    float right_x = ImGui::GetCursorPosX() + ImGui::GetContentRegionAvail().x - mode_w;

    if (right_x > ImGui::GetCursorPosX()) ImGui::SetCursorPosX(right_x);

    ImGui::PushStyleColor(ImGuiCol_Text, state.add_mode ? editAccent() : ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));

    if (ImGui::MenuItem(mode.c_str())) state.setEditMode(!state.add_mode);

    ImGui::PopStyleColor();

    ImGui::SetItemTooltip("Toggles the edit mode, also with '%s'.", shortcutLabel(Action::ToggleEdit));

    ImGui::EndMenuBar();
}

/// Constructs the selection commands of the Edit menu: whole molecule, inverse, connected fragments, single elements, and clearing.
void ViewerGui::renderSelectMenuItems(ViewerState& state) {
    const Geometry* geom = state.trajectory.currentGeometry();

    const bool has_atoms = geom && !geom->getAtoms().empty(), has_sel = !state.selected_atoms.empty();

    if (ImGui::MenuItem("Select All",       shortcutLabel(Action::SelectAll),       false, has_atoms))  state.selectAllAtoms();
    if (ImGui::MenuItem("Invert Selection", shortcutLabel(Action::InvertSelection), false, has_atoms)) state.invertSelection();
    if (ImGui::MenuItem("Select Fragments", shortcutLabel(Action::SelectFragments), false, has_sel  )) state.selectFragments();

    ImGui::SetItemTooltip("Extends the selection to every atom bonded to it, which selects whole molecules.");

    if (ImGui::BeginMenu("Select Element", has_atoms)) {
        std::map<std::string, int> counts;

        for (const Geometry::Atom& atom : geom->getAtoms()) counts[atom.symbol]++;

        for (const auto& [symbol, count] : counts) {
            if (ImGui::MenuItem((symbol + " (" + std::to_string(count) + ")").c_str())) state.selectElement(symbol);
        }

        ImGui::EndMenu();
    }

    if (ImGui::MenuItem("Clear Selection", shortcutLabel(Action::Escape), false, has_sel)) state.clearSelection();
}

/// Constructs the Style submenu of the View menu with the molecular drawing styles, the bond styles, and the bond coloring.
void ViewerGui::renderStyleMenu(ViewerState& state) {
    if (!ImGui::BeginMenu("Style")) return;

    for (int k = 0; k < static_cast<int>(ViewStyle::Count); ++k) {
        if (ImGui::MenuItem(kViewStyles[k], nullptr, state.style == static_cast<ViewStyle>(k))) {
            state.style = static_cast<ViewStyle>(k); state.refreshAutomaticOrbitalIsovalue();
        }
    }

    ImGui::Separator();

    for (int k = 0; k < static_cast<int>(BondStyle::Count); ++k) {
        if (ImGui::MenuItem(kBondStyles[k], nullptr, state.bonds.style == static_cast<BondStyle>(k))) {
            state.bonds.style = static_cast<BondStyle>(k); state.trajectory.rebind(state.bonds);
        }
    }

    ImGui::Separator();

    ImGui::MenuItem("Gradient Bonds", shortcutLabel(Action::GradientBonds), &state.bonds.gradient);

    ImGui::EndMenu();
}

/// Renders the about window with the version of zinq, the scope of the viewer, and a link to the documentation.
void ViewerGui::renderAboutWindow(const ViewerState& state) {
    if (!show_about) return;

    ImGui::SetNextWindowPos(ImGui::GetMainViewport()->GetCenter(), ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));

    if (ImGui::Begin("About Zinq", &show_about, ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoCollapse)) {
        ImGui::Text("Zinq %s", state.host && state.host->version ? state.host->version : "");

        ImGui::TextDisabled("Molecular Viewer, Builder, and Electronic Structure Front End");

        ImGui::Spacing();

        ImGui::BeginDisabled(!state.host || !state.host->open_url);

        if (ImGui::Button("Open Documentation")) state.host->open_url(state.host->ctx, kDocumentationUrl);

        ImGui::EndDisabled();

        ImGui::SetItemTooltip("Opens '%s' in the web browser.", kDocumentationUrl);
    }

    ImGui::End();
}

/// Constructs the View tab grouping molecular style, viewport overlays, and camera framing controls.
void ViewerGui::renderViewTab(ViewerState& state) {
    renderMoleculeSection(state); renderOverlaySection(state); renderCameraSection(state);
}

/// Constructs the Render tab grouping lighting, tessellation quality, background, and image export controls.
void ViewerGui::renderRenderTab(ViewerState& state) {
    renderLightingSection(state); renderMeshSection(state); renderBackgroundSection(state);
}

/// Constructs the collapsible molecular drawing style and covalent bond appearance section.
void ViewerGui::renderMoleculeSection(ViewerState& state) {
    float sp = ImGui::GetStyle().ItemSpacing.x, w2 = (ImGui::GetContentRegionAvail().x - sp) * 0.5f;

    if (ImGui::CollapsingHeader("Molecule & Bonds", ImGuiTreeNodeFlags_DefaultOpen)) {
        int style_idx = static_cast<int>(state.style);

        if (ImGui::Combo("Style", &style_idx, kViewStyles, static_cast<int>(ViewStyle::Count))) {
            state.style = static_cast<ViewStyle>(style_idx);

            state.refreshAutomaticOrbitalIsovalue();
        }

        shortcutHint(Action::NextStyle, Action::PreviousStyle);

        bool is_licorice = (state.style == ViewStyle::Licorice);

        if (is_licorice) ImGui::BeginDisabled();

        if (ImGui::SliderFloat("Atom Scale", &state.atom_scale, 0.2f, 3.0f, "%.2f")) state.refreshAutomaticOrbitalIsovalue();

        ImGui::SetItemTooltip("Scales the radii of the drawn atom spheres.");

        if (is_licorice) ImGui::EndDisabled();

        int bstyle_idx = static_cast<int>(state.bonds.style);

        if (ImGui::Combo("Bond Style", &bstyle_idx, kBondStyles, static_cast<int>(BondStyle::Count))) {
            state.bonds.style = static_cast<BondStyle>(bstyle_idx);

            state.trajectory.rebind(state.bonds);
        }

        shortcutHint(Action::CycleBondStyle);

        ImGui::Checkbox("Gradient Split-Color", &state.bonds.gradient);

        shortcutHint(Action::GradientBonds);

        if (!state.bonds.gradient) ImGui::BeginDisabled();

        ImGui::SliderFloat("Bond Color Blend", &state.bonds.blend, 0.0f, 1.0f, "%.2f");

        ImGui::SetItemTooltip("Blends between sharp half-bonds and a smooth gradient across each bond.");

        if (!state.bonds.gradient) ImGui::EndDisabled();

        if (ImGui::SliderFloat("Bond Tolerance", &state.bonds.tolerance, 0.00f, 1.00f, "%.2f A")) {
            state.trajectory.rebind(state.bonds);
        }

        ImGui::SetItemTooltip("Sets the extra distance beyond the covalent radii up to which atoms count as bonded.");

        if (ImGui::Checkbox("Lock Bonds of First Frame", &state.bonds.lock_first)) state.trajectory.rebind(state.bonds);

        ImGui::SetItemTooltip("Draws the bonds of the first frame in every frame, which stops bonds from flickering during playback.");

        if (ImGui::SliderFloat("Bond Radius", &state.bonds.radius, 0.01f, 0.30f, "%.3f")) {
            state.trajectory.rebind(state.bonds);

            if (state.style == ViewStyle::Licorice) state.refreshAutomaticOrbitalIsovalue();
        }

        ImGui::SetItemTooltip("Sets the cylinder radius of the drawn bonds.");

        if (state.bonds.gradient) ImGui::BeginDisabled();

        ImGui::ColorEdit3("Bond Color", &state.bonds.color.x);

        if (state.bonds.gradient) ImGui::EndDisabled();

        if (ImGui::Button("Reset Bonds", ImVec2(w2, 0.0f))) state.resetBonds();

        ImGui::SameLine();

        if (ImGui::Button("Reset Style", ImVec2(w2, 0.0f))) state.resetStyle();
    }
}

/// Constructs the collapsible sphere and cylinder tessellation quality section.
void ViewerGui::renderMeshSection(ViewerState& state) {
    if (ImGui::CollapsingHeader("Mesh & Quality")) {
        const char* geometries[] = { "Ray-Cast", "Smooth Mesh", "Flat Mesh" }; int geometry_idx = static_cast<int>(state.geometry);

        if (ImGui::Combo("Geometry", &geometry_idx, geometries, static_cast<int>(AtomGeometry::Count))) {
            state.geometry = static_cast<AtomGeometry>(geometry_idx); state.mesh_dirty = true;
        }

        ImGui::SetItemTooltip("Draws atoms and bonds as exact spheres and cylinders, or as meshes with smooth or faceted shading.");

        const bool meshes = state.geometry != AtomGeometry::RayCast || state.style == ViewStyle::Wireframe;

        if (!meshes) ImGui::BeginDisabled();

        const ImGuiSliderFlags clamp = ImGuiSliderFlags_AlwaysClamp;

        if (ImGui::SliderInt("Sphere Subdivisions", &state.sphere_subdivisions, 2, 4, "%d", clamp)) state.mesh_dirty = true;

        ImGui::SetItemTooltip("Sets how often the icosahedron of mesh atoms is subdivided, where each step makes it rounder.");

        if (ImGui::SliderInt("Cylinder Sectors", &state.cylinder_sectors, 4, 48, "%d", clamp)) state.mesh_dirty = true;

        ImGui::SetItemTooltip("Sets the number of sides of bonds drawn as meshes.");

        if (!meshes) ImGui::EndDisabled();
    }
}

/// Constructs the collapsible viewport overlay, HUD, and window display section.
void ViewerGui::renderOverlaySection(ViewerState& state) {
    if (ImGui::CollapsingHeader("Overlays & HUD")) {
        ImGui::Checkbox("Global Atom Labels", &state.show_atom_labels);

        shortcutHint(Action::Labels);

        ImGui::Checkbox("3D Measurement Overlays", &state.show_measurements_3d);

        shortcutHint(Action::Measurements);

        ImGui::Checkbox("Show FPS Counter", &show_fps);

        shortcutHint(Action::Fps);

        ImGui::Checkbox("Show Viewport HUD", &show_hud);

        shortcutHint(Action::Hud);

        bool fs = state.fullscreen;

        if (ImGui::Checkbox("Fullscreen", &fs)) state.toggleFullscreen();

        shortcutHint(Action::Fullscreen);
    }
}

/// Constructs the collapsible background color and scaled screenshot export section.
void ViewerGui::renderBackgroundSection(ViewerState& state) {
    float sp = ImGui::GetStyle().ItemSpacing.x, w2 = (ImGui::GetContentRegionAvail().x - sp) * 0.5f;

    if (ImGui::CollapsingHeader("Background & Export", ImGuiTreeNodeFlags_DefaultOpen)) {
        ImGui::ColorEdit3("Background Color", &state.background.color.x);

        ImGui::Checkbox("Fog Matches Background", &state.background.fog_matches);

        ImGui::SetItemTooltip("Makes depth cueing fade toward the background, while a separate gray fog suits light backgrounds.");

        if (!state.background.fog_matches) ImGui::ColorEdit3("Fog Color", &state.background.fog.x);

        if (ImGui::Button("Toggle Dark / Light Preset", ImVec2(-1.0f, 0.0f))) state.toggleBackground();

        shortcutHint(Action::Background);

        ImGui::ColorEdit3("Selection Color", &state.background.selection.x);

        ImGui::SetItemTooltip("Sets the color of the halo around selected atoms.");

        ImGui::Separator();

        ImGui::Checkbox("Transparent Background", &state.background.transparent);

        ImGui::SetItemTooltip("Saves screenshots with a transparent background, while the window keeps showing the background color.");

        const float max_scale = BackgroundSettings::kMaxScreenshotScale; int shot_w = 0, shot_h = 0;

        ImGui::SliderFloat("Screenshot Scale", &state.background.screenshot_scale, 1.0f, max_scale, "%.2fx", ImGuiSliderFlags_AlwaysClamp);

        ImGui::SetItemTooltip("Renders screenshots at this multiple of the window size, up to the largest image the GPU supports.");

        state.screenshotSize(shot_w, shot_h);

        ImGui::TextDisabled("Screenshot Output: %d x %d px", shot_w, shot_h);

        if (ImGui::Button("Save Screenshot...", ImVec2(w2, 0.0f))) openDialog(FileDialogKind::Screenshot, state);

        shortcutHint(Action::ScreenshotDialog);

        ImGui::SameLine();

        if (ImGui::Button("Quick PNG", ImVec2(w2, 0.0f))) state.triggerQuickScreenshot();

        shortcutHint(Action::QuickScreenshot);
    }
}

/// Constructs the Trajectory Playback tab inside the controls panel.
void ViewerGui::renderTrajectoryTab(ViewerState& state) {
    int total = state.trajectory.frameCount(), cur = state.trajectory.currentFrame();

    if (total <= 1) {
        ImGui::TextDisabled("Static Structure (1 Frame)"); return;
    }

    int slider_frame = cur + 1; float wait_ms = state.trajectory.getWaitMs();

    if (ImGui::SliderInt("Frame", &slider_frame, 1, total)) {
        state.trajectory.setFrame(slider_frame - 1); state.trajectory.setPaused(true);
    }

    if (ImGui::Button(" |< ")) {
        state.trajectory.setFrame(0); state.trajectory.setPaused(true);
    }

    ImGui::SetItemTooltip("Goes to the first frame, also with '%s'.", shortcutLabel(Action::FirstFrame));

    ImGui::SameLine();

    if (ImGui::Button(" < ")) {
        state.trajectory.stepFrame(-1); state.trajectory.setPaused(true);
    }

    ImGui::SetItemTooltip("Steps to the previous frame, also with '%s'.", shortcutLabel(Action::StepBackward));

    ImGui::SameLine();

    if (ImGui::Button(state.trajectory.isPaused() ? " Play " : " Pause ")) state.trajectory.togglePause();

    ImGui::SetItemTooltip("Plays or pauses the trajectory, also with '%s'.", shortcutLabel(Action::PlayPause));

    ImGui::SameLine();

    if (ImGui::Button(" > ")) {
        state.trajectory.stepFrame(1); state.trajectory.setPaused(true);
    }

    ImGui::SetItemTooltip("Steps to the next frame, also with '%s'.", shortcutLabel(Action::StepForward));

    ImGui::SameLine();

    if (ImGui::Button(" >| ")) {
        state.trajectory.setFrame(total - 1); state.trajectory.setPaused(true);
    }

    ImGui::SetItemTooltip("Goes to the last frame, also with '%s'.", shortcutLabel(Action::LastFrame));

    int fps = static_cast<int>(std::round(1000.0f / wait_ms));

    if (ImGui::SliderInt("Speed (FPS)", &fps, Trajectory::kMinFps, Trajectory::kMaxFps)) {
        state.trajectory.adjustSpeed((1000.0f / static_cast<float>(fps)) / wait_ms);
    }

    const char* loop_modes[] = { "Loop", "Ping-Pong", "Once" };

    int mode_idx = static_cast<int>(state.trajectory.getLoopMode());

    if (ImGui::Combo("Loop Mode", &mode_idx, loop_modes, 3)) {
        state.trajectory.setLoopMode(static_cast<LoopMode>(mode_idx));
    }
}

/// Constructs the collapsible lighting section: material presets, environment, key light, shadows, occlusion, and depth cueing.
void ViewerGui::renderLightingSection(ViewerState& state) {
    if (ImGui::CollapsingHeader("Lighting & Shading", ImGuiTreeNodeFlags_DefaultOpen)) {
        const float half_w = (ImGui::GetContentRegionAvail().x - ImGui::GetStyle().ItemSpacing.x) * 0.5f;

        LightingSettings& light = state.lighting;

        ImGui::SeparatorText("Material");

        if (ImGui::Button("Matte", ImVec2(half_w, 0.0f))) { light.specular = 0.35f; light.roughness = 0.70f; }

        ImGui::SetItemTooltip("Sets a rough, dull surface with broad, faint highlights.");

        ImGui::SameLine();

        if (ImGui::Button("Glossy", ImVec2(half_w, 0.0f))) { light.specular = 0.60f; light.roughness = 0.20f; }

        ImGui::SetItemTooltip("Sets a smooth, polished surface with small, bright highlights.");

        ImGui::SliderFloat("Specular", &light.specular, 0.0f, 1.0f, "%.2f");

        ImGui::SetItemTooltip("Sets the reflectance at normal incidence, where 0.5 is 4%% like plastic or glass.");

        ImGui::SliderFloat("Roughness", &light.roughness, 0.0f, 1.0f, "%.2f");

        ImGui::SetItemTooltip("Spreads highlights and reflections from a mirror-like 0 to a fully matte 1.");

        ImGui::SeparatorText("Light");

        ImGui::SliderFloat("Ambient", &light.ambient, 0.0f, 1.0f, "%.2f");

        ImGui::SetItemTooltip("Sets the brightness of the surrounding sky and ground light.");

        ImGui::SliderFloat("Hemisphere Fill", &light.hemi, 0.0f, 1.0f, "%.2f");

        ImGui::SetItemTooltip("Tints the surrounding light from a bright sky above to a dark ground below.");

        ImGui::SliderFloat("Key Light", &light.key, 0.0f, 1.0f, "%.2f");

        ImGui::SetItemTooltip("Sets the brightness of the main light, whose direction the 'Light Offset' sets.");

        ImGui::DragFloat3("Light Offset", &light.offset.x, 0.01f, -2.0f, 2.0f, "%.2f", ImGuiSliderFlags_AlwaysClamp);

        ImGui::SetItemTooltip("Moves the main light right (X), up (Y), and toward the viewer (Z).");

        ImGui::SeparatorText("Shadows & Occlusion");

        ImGui::SliderFloat("Shadows", &light.shadow, 0.0f, 1.0f, "%.2f");

        ImGui::SetItemTooltip("Blends in the soft shadows that atoms and bonds cast from the main light.");

        ImGui::SliderFloat("Shadow Softness (deg)", &light.softness, 0.0f, 15.0f, "%.1f");

        ImGui::SetItemTooltip("Sets the angular radius of the main light, which widens the penumbrae of the shadows and the highlights.");

        ImGui::SliderFloat("Ambient Occlusion", &light.occlusion, 0.0f, 3.0f, "%.2f");

        ImGui::SetItemTooltip("Darkens crevices and contacts that surrounding atoms shield from the surrounding light.");

        ImGui::SliderFloat("Occlusion Radius (A)", &light.occlusion_radius, 0.2f, 5.0f, "%.2f");

        ImGui::SetItemTooltip("Sets the distance in angstrom up to which neighboring atoms and bonds occlude the surrounding light.");

        ImGui::SeparatorText("Effects");

        ImGui::SliderFloat("Depth Cueing", &light.depth_cueing, 0.0f, 1.0f, "%.2f");

        ImGui::SetItemTooltip("Fades distant atoms toward the fog color, except in transparent exports whose fog matches the background.");

        ImGui::SliderFloat("Contour Outline", &light.outline, 0.0f, 1.0f, "%.2f");

        ImGui::SetItemTooltip("Draws dark contour lines where nearer geometry overlaps more distant geometry.");

        if (ImGui::Button("Reset Lighting", ImVec2(-1.0f, 0.0f))) state.resetLighting();
    }
}

/// Constructs the collapsible camera framing, axis-aligned view presets, and projection optics section.
void ViewerGui::renderCameraSection(ViewerState& state) {
    float sp = ImGui::GetStyle().ItemSpacing.x;

    float w2 = (ImGui::GetContentRegionAvail().x - sp) * 0.5f, w3 = (ImGui::GetContentRegionAvail().x - 2.0f * sp) / 3.0f;

    if (ImGui::CollapsingHeader("Camera & Optics")) {
        if (ImGui::Button("Reset Camera", ImVec2(w2, 0.0f))) state.resetCamera();

        shortcutHint(Action::ResetCamera);

        ImGui::SameLine();

        if (ImGui::Button("Fit Molecule", ImVec2(w2, 0.0f))) state.fitCamera();

        shortcutHint(Action::FitCamera);

        if (ImGui::Button("XY (+Z)", ImVec2(w3, 0.0f))) state.camera.setViewPreset(0);

        ImGui::SetItemTooltip("Aligns the camera to the XY plane, also with '%s'.", shortcutLabel(Action::ViewXY));

        ImGui::SameLine();

        if (ImGui::Button("XZ (+Y)", ImVec2(w3, 0.0f))) state.camera.setViewPreset(1);

        ImGui::SetItemTooltip("Aligns the camera to the XZ plane, also with '%s'.", shortcutLabel(Action::ViewXZ));

        ImGui::SameLine();

        if (ImGui::Button("YZ (+X)", ImVec2(w3, 0.0f))) state.camera.setViewPreset(2);

        ImGui::SetItemTooltip("Aligns the camera to the YZ plane, also with '%s'.", shortcutLabel(Action::ViewYZ));

        const char* proj_modes[] = { "Perspective", "Orthographic" };

        int proj_idx = static_cast<int>(state.camera.projection);

        if (ImGui::Combo("Projection", &proj_idx, proj_modes, 2)) {
            state.camera.projection = static_cast<ProjectionMode>(proj_idx);
        }

        shortcutHint(Action::ToggleProjection);

        ImGui::Checkbox("Turntable Orbit", &state.camera.turntable);

        const char* turntable_key = shortcutLabel(Action::ToggleTurntable);

        ImGui::SetItemTooltip("Orbits about the vertical axis instead of a free trackball, toggled with '%s'.", turntable_key);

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

    if (ImGui::Button("Load Cube (.cube)", ImVec2(btn_w, 0.0f))) openDialog(FileDialogKind::OpenCube, state);

    ImGui::SameLine();

    if (ImGui::Button("Clear Cube", ImVec2(btn_w, 0.0f))) {
        state.clearCube(); return;
    }

    ImGui::Checkbox("Show Orbital", &state.show_orbital);

    shortcutHint(Action::Orbital);

    int nfields = static_cast<int>(state.cube.fields.size());

    if (ImGui::BeginCombo("Active Field", cubeFieldLabel(state, state.active_cube_field).c_str(), ImGuiComboFlags_HeightLarge)) {
        for (int k = 0; k < nfields; ++k) {
            bool selected = (k == state.active_cube_field);

            if (ImGui::Selectable(cubeFieldLabel(state, k).c_str(), selected)) state.setActiveCubeField(k);

            if (selected) ImGui::SetItemDefaultFocus();
        }

        ImGui::EndCombo();
    }

    if (nfields > 1) {
        if (ImGui::Button(" < Previous Field ")) state.stepCubeField(-1);

        ImGui::SetItemTooltip("Shows the previous field, also with '%s'.", shortcutLabel(Action::PreviousField));

        ImGui::SameLine();

        if (ImGui::Button(" Next Field > ")) state.stepCubeField(1);

        ImGui::SetItemTooltip("Shows the next field, also with '%s'.", shortcutLabel(Action::NextField));

        bool has_mo_ids = std::any_of(state.cube.fields.begin(), state.cube.fields.end(), [](const CubeField& f) {
            return f.mo_index > 0;
        });

        if (has_mo_ids && state.cube.total_electrons > 0) renderFrontierButtons(state);
    }

    bool automatic = state.auto_orbital_isovalue;

    if (ImGui::Checkbox("Auto Isovalue", &automatic)) {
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

        ImGui::SetItemTooltip("A click with 'Ctrl' held enters an exact isovalue.");
    }

    else {
        edited = ImGui::InputDouble("Isovalue", &exact, 0.0, 0.0, "%.9g");
    }

    if (edited && exact >= std::numeric_limits<float>::denorm_min() && exact <= std::numeric_limits<float>::max()) {
        state.setManualOrbitalIsovalue(static_cast<float>(exact));
    }

    ImGui::SliderFloat("Opacity", &state.orbital_style.opacity, 0.05f, 1.00f, "%.2f");

    ImGui::SetItemTooltip("Sets the opacity of the lobes, which are drawn solid at 1.");

    ImGui::BeginDisabled(state.orbital_style.opacity >= OrbitalStyle::kOpaque);

    ImGui::SliderFloat("Edge Opacity", &state.orbital_style.edge_opacity, 0.0f, 1.0f, "%.2f");

    ImGui::SetItemTooltip("Makes translucent lobes more opaque where the surface turns away from the view, outlining their shape.");

    ImGui::SliderFloat("Absorption (1/A)", &state.orbital_style.absorption, 0.0f, 2.0f, "%.2f");

    ImGui::SetItemTooltip("Tints what is seen through translucent lobes by their color, more strongly where the lobes are thicker.");

    ImGui::EndDisabled();

    ImGui::ColorEdit3("Positive Lobe", &state.orbital_style.pos_color.x);
    ImGui::ColorEdit3("Negative Lobe", &state.orbital_style.neg_color.x);

    if (ImGui::Button("Reset Orbital Style", ImVec2(-1.0f, 0.0f))) state.resetOrbitalStyle();
}

/// Renders the molecular charge and spin orbital controls that locate the frontier orbitals, with HOMO and LUMO shortcuts.
void ViewerGui::renderFrontierButtons(ViewerState& state) {
    ImGui::SetNextItemWidth(px(110.0f));

    if (ImGui::InputInt("Charge", &state.cube_charge)) {
        state.cube_charge = std::clamp(state.cube_charge, -state.cube.total_electrons, state.cube.total_electrons);
    }

    ImGui::SameLine(); ImGui::Checkbox("GHF", &state.cube_generalized);

    ImGui::SetItemTooltip("Orbital indices count spin orbitals of a generalized Hartree-Fock reference.");

    const int homo_mo = state.cubeHomo(), n_elec = std::max(0, state.cube.total_electrons - state.cube_charge);

    const int homo_idx = homo_mo > 0 ? state.cube.findFieldByMo(homo_mo) : -1, lumo_idx = state.cube.findFieldByMo(homo_mo + 1);

    ImGui::SameLine(); ImGui::BeginDisabled(homo_idx < 0);

    if (ImGui::Button("HOMO")) state.setActiveCubeField(homo_idx);

    ImGui::EndDisabled();

    if (homo_mo > 0) ImGui::SetItemTooltip("Shows MO %d, the highest occupied orbital of the %d electrons.", homo_mo, n_elec);

    else {
        ImGui::SetItemTooltip("No orbital is occupied by the %d electrons.", n_elec);
    }

    ImGui::SameLine(); ImGui::BeginDisabled(lumo_idx < 0);

    if (ImGui::Button("LUMO")) state.setActiveCubeField(lumo_idx);

    ImGui::EndDisabled();

    ImGui::SetItemTooltip("Shows MO %d, the lowest unoccupied orbital of the %d electrons.", homo_mo + 1, n_elec);
}

/// Manages structure loading and export file browser modals.
void ViewerGui::renderFileDialogs(ViewerState& state) {
    auto& dialog = fileDialog();

    for (size_t i = 0; i < std::size(kDialogs); ++i) {
        const char* key = kDialogs[i].key;

        if (!dialog.IsOpened(key)) continue;

        const auto kind = static_cast<FileDialogKind>(i);

        const bool xyz_export = kind == FileDialogKind::SaveGeometry || kind == FileDialogKind::SaveTrajectory;

        const float width = std::max(1.0f, ImGui::GetIO().DisplaySize.x - px(16.0f));

        const ImVec2 min_size(std::min(px(xyz_export ?  760.0f :  500.0f), width), px(350.0f));
        const ImVec2 max_size(std::min(px(xyz_export ? 1200.0f : 1000.0f), width), px(700.0f));

        if (xyz_export) {
            ImGui::SetNextWindowPos(ImGui::GetMainViewport()->GetCenter(), ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));
        }

        if (dialog.Display(key, ImGuiWindowFlags_NoCollapse, min_size, max_size)) {
            if (dialog.IsOk()) {
                const bool opening = kind == FileDialogKind::OpenGeometry || kind == FileDialogKind::OpenCube;

                const auto mode = opening ? IGFD_ResultMode_KeepInputFile : IGFD_ResultMode_AddIfNoFileExt;

                const std::string path = kind == FileDialogKind::CalcDirectory ? dialog.GetCurrentPath() : dialog.GetFilePathName(mode);

                const std::string name = ViewerState::baseName(path);

                switch (kind) {
                    case FileDialogKind::OpenGeometry:
                    case FileDialogKind::OpenCube:
                        if (state.loadFile(path)) notify("The file '" + name + "' was opened.");

                        break;
                    case FileDialogKind::Screenshot:
                        state.pending_screenshot_path = path; break;
                    case FileDialogKind::SaveInput:
                        if (calc.saveInput(path)) notify("The calculation input '" + name + "' was saved.");

                        else state.last_error = "The calculation input '" + path + "' could not be written to disk.";

                        break;
                    case FileDialogKind::SaveView:
                        if (state.saveView(path)) notify("The view input '" + name + "' was saved.");

                        break;
                    case FileDialogKind::CalcDirectory:
                        calc.setWorkingDirectory(path); break;
                    case FileDialogKind::SavePlot:
                    case FileDialogKind::SavePlotInput:
                    case FileDialogKind::OpenPlotFile:
                        break;
                    case FileDialogKind::SaveGeometry:
                        if (export_geometry.save(path, export_shift, export_order)) notify("The geometry '" + name + "' was saved.");

                        else state.last_error = "The geometry file '" + path + "' could not be written to disk.";

                        break;
                    case FileDialogKind::SaveTrajectory: {
                        bool is_sorted = std::is_sorted(export_order.begin(), export_order.end());

                        const bool edited = export_order.size() != export_geometry.getAtoms().size() || !is_sorted;

                        if (edited && !state.trajectory.hasSameAtomLayout(export_geometry)) {
                            state.last_error = "The atom layout changed while saving the trajectory '" + path + "', so it was not saved.";
                        }

                        else if (edited ? state.trajectory.save(path, export_order) : state.trajectory.save(path)) {
                            notify("The trajectory '" + name + "' was saved.");
                        }

                        else state.last_error = "The trajectory file '" + path + "' could not be written to disk.";

                        break;
                    }
                }
            }

            closeDialog();
        }
    }
}

/// Captures the active geometry and opens the XYZ export browser.
void ViewerGui::openXyzExport(FileDialogKind kind, const Trajectory& trajectory) {
    const Geometry* geom = trajectory.currentGeometry();

    const bool single_frame = kind == FileDialogKind::SaveGeometry;

    if (!geom || (single_frame && geom->getAtoms().empty())) return;

    const bool can_edit = single_frame || (!geom->getAtoms().empty() && trajectory.hasSameAtomLayout(*geom));

    if (can_edit) {
        export_geometry.setAtoms(geom->getAtoms()); export_geometry.setComment(geom->getComment());

        export_shift = -trajectory.getCenterOffset();

        resetExportOrder();
    }

    else {
        export_geometry = Geometry{}; export_order.clear();
    }

    fileDialog().open(kDialogs[static_cast<int>(kind)], [this, can_edit, single_frame](const char*, IGFD::UserDatas, bool* can_save) {
        if (!ViewerState::hasExtension(fileDialog().GetCurrentFileName(), ".xyz")) {
            ImGui::TextWrapped("Use a filename that ends with '.xyz'.");

            *can_save = false;
        }

        if (!can_edit) {
            ImGui::TextWrapped("Atom editing requires the same atom count and element order in every frame.");

            return;
        }

        const char* scope = single_frame ? "The frame is exported as it was when this dialog opened." : "Every frame uses the same atom order.";

        ImGui::TextUnformatted(scope);

        renderExportOrder();
    });
}

/// Displays the XYZ output order and lets the user move or omit atoms.
void ViewerGui::renderExportOrder() {
    constexpr char kPayload[] = "XYZ_EXPORT_ATOM";

    ImGui::Text("%zu Atoms in XYZ", export_order.size());

    ImGui::SameLine();

    ImGui::BeginDisabled(ImGui::GetDragDropPayload() != nullptr);

    if (ImGui::SmallButton("Reset")) resetExportOrder();

    ImGui::EndDisabled();

    if (export_order.size() > 1) ImGui::TextWrapped("Drag the rows to reorder them and click 'X' to remove an atom.");

    if (!ImGui::BeginChild("##XYZOrder", ImVec2(0, 0), ImGuiChildFlags_Borders)) {
        ImGui::EndChild();

        return;
    }

    const auto& atoms = export_geometry.getAtoms(); const int count = static_cast<int>(export_order.size());

    const float height = ImGui::GetFrameHeight(); int from = -1, to = -1, removed = -1;

    ImGuiListClipper clipper;

    clipper.Begin(count, ImGui::GetFrameHeightWithSpacing());

    while (clipper.Step()) {
        for (int row = clipper.DisplayStart; row < clipper.DisplayEnd; ++row) {
            const size_t index = export_order[row]; const char* symbol = atoms[index].symbol.c_str(); char label[48];

            std::snprintf(label, sizeof(label), "%d    %s%zu###atom", row + 1, symbol, index + 1);

            ImGui::PushID(static_cast<int>(index));

            const float width = ImGui::GetContentRegionAvail().x - height - ImGui::GetStyle().ItemSpacing.x;

            ImGui::Selectable(label, false, ImGuiSelectableFlags_None, ImVec2(std::max(1.0f, width), height));

            if (count > 1 && ImGui::BeginDragDropSource()) {
                ImGui::SetDragDropPayload(kPayload, &row, sizeof(row), ImGuiCond_Once);

                ImGui::Text("%s%zu", symbol, index + 1);

                ImGui::EndDragDropSource();
            }

            if (ImGui::BeginDragDropTarget()) {
                if (const auto* payload = ImGui::AcceptDragDropPayload(kPayload)) {
                    std::memcpy(&from, payload->Data, sizeof(from)); to = row;
                }

                ImGui::EndDragDropTarget();
            }

            ImGui::SameLine();

            ImGui::BeginDisabled(count == 1 || ImGui::GetDragDropPayload());

            if (ImGui::Button("X", ImVec2(height, height))) removed = row;

            ImGui::SetItemTooltip("Removes the atom '%s%zu' from the export.", symbol, index + 1);

            ImGui::EndDisabled();

            ImGui::PopID();
        }
    }

    auto first = export_order.begin();

    if (from >= 0 && from < count) {
        if (from < to) {
            std::rotate(first + from, first + from + 1, first + to + 1);
        }

        if (from > to) {
            std::rotate(first + to, first + from, first + from + 1);
        }
    }

    else if (removed >= 0) export_order.erase(first + removed);

    const auto* payload = ImGui::GetDragDropPayload();

    if (payload && payload->IsDataType(kPayload) && ImGui::IsWindowHovered(ImGuiHoveredFlags_AllowWhenBlockedByActiveItem)) {
        const auto& bounds = ImGui::GetCurrentWindow()->InnerClipRect;

        const float edge = std::min(height, bounds.GetHeight() * 0.25f);

        const float y = ImGui::GetIO().MousePos.y, step = px(360.0f) * ImGui::GetIO().DeltaTime;

        if (y < bounds.Min.y + edge) {
            ImGui::SetScrollY(std::max(0.0f, ImGui::GetScrollY() - step));
        }

        if (y > bounds.Max.y - edge) {
            ImGui::SetScrollY(ImGui::GetScrollY() + step);
        }
    }

    ImGui::EndChild();
}

/// Restores every source atom in file order.
void ViewerGui::resetExportOrder() {
    export_order.resize(export_geometry.getAtoms().size());

    std::iota(export_order.begin(), export_order.end(), size_t{0});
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
        ImGui::TextDisabled("No Atoms Loaded");

        return;
    }

    const auto& atoms = geom->getAtoms();

    if (state.selected_atoms.empty()) {
        const vec3 center = geom->getCenter();

        const std::string formula = formatMolecularFormula(atoms);

        ImGui::Text("Formula: %s", formula.c_str());

        double mass = 0.0;

        for (const Geometry::Atom& atom : atoms) mass += get_atom_info(atom.symbol).mass;

        const vec3 file_center = center - state.trajectory.getCenterOffset();

        ImGui::Text("Atoms: %zu   Bonds: %zu", atoms.size(), geom->bondCount(state.bonds.tolerance));

        ImGui::Text("Molecular Mass: %.3f u", mass);

        ImGui::Text("Centroid: (%.3f, %.3f, %.3f) A", file_center.x, file_center.y, file_center.z);

        ImGui::Separator();

        ImGui::TextDisabled("Click an atom to inspect it, 'Shift+Click' 2 to 4 atoms to measure them, or 'Ctrl+Drag' to box select.");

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

            ImGui::Text("Distance (1-2): %.4f A (%.4f Bohr)", d, d / kBohr2Ang);

            ImGui::BeginDisabled(!state.add_mode);

            if (ImGui::InputFloat("Set Distance (A)", &d, 0.0f, 0.0f, "%.4f", ImGuiInputTextFlags_EnterReturnsTrue)) {
                state.setBondDistance(state.selected_atoms[0], state.selected_atoms[1], d);
            }

            ImGui::EndDisabled();
        }

        else if (count == 3) {
            float th_deg = degrees(computeAngle(p1, p2, atoms[state.selected_atoms[2]].position));

            ImGui::Text("Bond Angle (1-2-3): %.2f deg (%.4f rad)", th_deg, radians(th_deg));

            ImGui::BeginDisabled(!state.add_mode);

            if (ImGui::InputFloat("Set Angle (deg)", &th_deg, 0.0f, 0.0f, "%.2f", ImGuiInputTextFlags_EnterReturnsTrue)) {
                state.setBondAngle(state.selected_atoms[0], state.selected_atoms[1], state.selected_atoms[2], th_deg);
            }

            ImGui::EndDisabled();
        }

        else {
            const vec3& p3 = atoms[state.selected_atoms[2]].position;
            const vec3& p4 = atoms[state.selected_atoms[3]].position;

            if (const auto torsion = computeDihedral(p1, p2, p3, p4)) {
                float dih_deg = degrees(torsion->angle);

                ImGui::Text("Dihedral Angle (1-2-3-4): %.2f deg (%.4f rad)", dih_deg, torsion->angle);

                ImGui::BeginDisabled(!state.add_mode);

                if (ImGui::InputFloat("Set Dihedral (deg)", &dih_deg, 0.0f, 0.0f, "%.2f", ImGuiInputTextFlags_EnterReturnsTrue)) {
                    state.setDihedralAngle(state.selected_atoms[0], state.selected_atoms[1], state.selected_atoms[2], state.selected_atoms[3], dih_deg);
                }

                ImGui::EndDisabled();
            }

            else {
                ImGui::TextDisabled("Dihedral Angle Undefined");
            }
        }

        ImGui::BeginDisabled(!state.add_mode);

        ImGui::Checkbox("Move Connected", &state.move_connected);

        ImGui::EndDisabled(); ImGui::Separator();
    }

    ImGui::TextDisabled("Selected Atoms (%zu)%s", count, state.add_mode ? " - Enter to Commit" : "");

    renderSelectionTable(state, *geom);

    float sp = ImGui::GetStyle().ItemSpacing.x; float w3 = (ImGui::GetContentRegionAvail().x - 2.0f * sp) / 3.0f;

    if (ImGui::Button("Focus", ImVec2(w3, 0.0f))) state.focusSelection();

    const char* focus_key = shortcutLabel(Action::FocusSelection);

    ImGui::SetItemTooltip("Centers the camera and orbit pivot on the selection, also with '%s' or a double-click.", focus_key);

    ImGui::SameLine();

    if (ImGui::Button("Clear", ImVec2(w3, 0.0f))) state.clearSelection();

    shortcutHint(Action::Escape);

    ImGui::SameLine();

    ImGui::BeginDisabled(!state.add_mode);

    if (ImGui::Button("Delete", ImVec2(w3, 0.0f))) state.deleteSelectedAtoms();

    shortcutHint(Action::DeleteSelection);

    ImGui::EndDisabled();
}

/// Renders the selected atoms as a scrolling table that only builds visible rows, with editable Cartesian positions in edit mode.
void ViewerGui::renderSelectionTable(ViewerState& state, const Geometry& geom) {
    constexpr int kMaxVisibleRows = 8;

    const auto& atoms = geom.getAtoms();

    int count = static_cast<int>(state.selected_atoms.size());

    float row_h = ImGui::GetFrameHeight() + 2.0f * ImGui::GetStyle().CellPadding.y;

    ImVec2 size(0.0f, row_h * static_cast<float>(std::min(count, kMaxVisibleRows) + 1));

    ImGuiTableFlags flags = ImGuiTableFlags_ScrollY | ImGuiTableFlags_RowBg | ImGuiTableFlags_BordersInnerH;

    if (!ImGui::BeginTable("SelectionTable", 3, flags, size)) return;

    ImGui::TableSetupScrollFreeze(0, 1);

    ImGui::TableSetupColumn("#",            ImGuiTableColumnFlags_WidthFixed, ImGui::CalcTextSize("[00]").x  );
    ImGui::TableSetupColumn("Atom",         ImGuiTableColumnFlags_WidthFixed, ImGui::CalcTextSize("Xx0000").x);
    ImGui::TableSetupColumn("Position (A)", ImGuiTableColumnFlags_WidthStretch                               );

    ImGui::TableHeadersRow();

    ImGuiListClipper clipper; clipper.Begin(count, row_h);

    while (clipper.Step()) {
        for (int s = clipper.DisplayStart; s < clipper.DisplayEnd; ++s) {
            int idx = state.selected_atoms[s];

            if (idx < 0 || idx >= static_cast<int>(atoms.size())) continue;

            const auto& a = atoms[idx];

            ImGui::TableNextRow(ImGuiTableRowFlags_None, row_h); ImGui::PushID(idx);

            ImGui::TableSetColumnIndex(0); ImGui::AlignTextToFramePadding(); ImGui::Text("[%d]", s + 1);

            ImGui::TableSetColumnIndex(1); ImGui::Text("%s%d", a.symbol.c_str(), idx + 1);

            ImGui::SetItemTooltip("Atom %d of the element '%s' has a covalent radius of %.0f pm.", idx + 1, a.symbol.c_str(), a.covalent);

            ImGui::TableSetColumnIndex(2); ImGui::SetNextItemWidth(-FLT_MIN);

            const vec3 offset = state.trajectory.getCenterOffset(), file_pos = a.position - offset;

            float coords[3] = { file_pos.x, file_pos.y, file_pos.z };

            ImGuiInputTextFlags input_flags = ImGuiInputTextFlags_EnterReturnsTrue | (state.add_mode ? 0 : ImGuiInputTextFlags_ReadOnly);

            if (ImGui::InputFloat3("##xyz", coords, "%.3f", input_flags)) {
                state.setAtomPosition(idx, vec3(coords[0], coords[1], coords[2]) + offset);
            }

            ImGui::PopID();
        }
    }

    ImGui::EndTable();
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

    if (ImGui::Begin("Select Element to Add", &show_ptable, ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoCollapse)) {
        const float cell_sz = px(34.0f), spacing = px(4.0f);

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
                    if (is_active) state.active_element.clear();

                    else {
                        state.setActiveElement(info->symbol);
                    }

                    state.setEditMode(true); show_ptable = false;
                }

                ImGui::PopStyleVar(); ImGui::PopStyleColor(4);

                if (ImGui::IsItemHovered()) {
                    const char* tip = "The element '%s' has the atomic number %d, a covalent radius of %.0f pm, and a mass of %.3f u.";

                    ImGui::SetTooltip(tip, info->symbol, info->z, info->covalent, info->mass);
                }
            }
        }

        ImGui::PopStyleVar();

        if (state.add_mode) {
            ImGui::Spacing();

            if (ImGui::Button("Exit Edit Mode")) {
                state.setEditMode(false); show_ptable = false;
            }

            shortcutHint(Action::Escape, Action::ToggleEdit);
        }
    }

    ImGui::End();
}

/// Renders the keyboard and mouse shortcuts reference modal window.
void ViewerGui::renderHelpOverlay() {
    if (!show_help) return;

    ImVec2 center(ImGui::GetIO().DisplaySize.x * 0.5f, ImGui::GetIO().DisplaySize.y * 0.5f);

    ImGui::SetNextWindowPos(center, ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));

    ImGui::SetNextWindowSizeConstraints(ImVec2(0.0f, 0.0f), ImVec2(FLT_MAX, 0.9f * ImGui::GetIO().DisplaySize.y));

    if (ImGui::Begin("Keyboard & Mouse Shortcuts", &show_help, ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoCollapse)) {
        struct MouseRow { const char* group; const char* input; const char* description; };

        struct QuickRow { const char* input; const char* description; };

        static constexpr const char* kGroups[] = { "Camera", "Editing", "Display", "Trajectory", "Calculation", "Files & Window" };

        const QuickRow quick_rows[] = {
            { "Left Drag",                       "Orbit Camera"                   },
            { "Shift+Left / Right Drag",         "Pan Camera"                     },
            { "Wheel",                           "Zoom toward the Cursor"         },
            { "Double-Click",                    "Focus Atom or Fit View"         },
            { shortcutLabel(Action::FitCamera),  "Fit Molecule in View"           },
            { shortcutLabel(Action::OpenFile),   "Open File"                      },
            { shortcutLabel(Action::Controls),   "Controls Panel"                 },
            { shortcutLabel(Action::ToggleEdit), "Toggle Edit Mode"               },
            { shortcutLabel(Action::Undo),       "Undo Geometry Edit"             },
            { shortcutLabel(Action::PlayPause),  "Play / Pause Trajectory"        },
            { shortcutLabel(Action::Calculation),"Calculation Setup"              },
            { shortcutLabel(Action::Escape),     "Cancel, Deselect, or Exit Edit" },
        };

        static constexpr MouseRow kMouseRows[] = {
            { "Camera",  "Left Drag",                "Orbit Camera (Around the Focused Atoms, if Any)"            },
            { "Camera",  "Shift+Left / Right Drag",  "Pan Camera (The Grabbed Point Follows the Cursor)"          },
            { "Camera",  "Shift+Right Drag",         "Roll Camera"                                                },
            { "Camera",  "Wheel",                    "Zoom toward the Cursor"                                     },
            { "Camera",  "Middle Drag",              "Orbit Camera, Also when Starting on an Atom"                },
            { "Camera",  "Double-Click",             "Focus Camera on Atom (Empty Space: Fit), Not in Edit"       },
            { "Editing", "Click",                    "Select Atom (Edit with Element: Bond a New Atom to It)"     },
            { "Editing", "Click Empty Space",        "Clear Selection (Edit: Deselect First, then Place Atom)"    },
            { "Editing", "Click Hydrogen",           "Replace It by the Element or Fragment (Edit)"               },
            { "Editing", "Alt+Click",                "Place Freely, Ignoring Bond Angles and Clashes (Edit)"      },
            { "Editing", "Shift+Click",              "Multi-Select (2-4 Atoms to Measure or Edit)"                },
            { "Editing", "Ctrl+Drag",                "Box Select (Ctrl+Shift+Drag: Add to Selection)"             },
            { "Editing", "Drag Atom / Alt+Drag",     "Move Atom or Selection / Whole Fragment (Edit)"             },
            { "Editing", "Wheel while Dragging",     "Move the Dragged Atoms in Depth (Edit)"                     },
            { "Editing", "Ctrl+Wheel",               "Adjust Selected Distance, Angle or Dihedral (Edit)"         },
            { "Editing", "Letter / Shift+Letter",    "Set Element, e.g. N, or Shift+C then L for Cl"              },
        };

        static ImGuiTextFilter filter;

        ImGui::TextDisabled("In the edit mode, the element letters 'B C F H I K N O P S U V W Y' set the element instead.");

        filter.Draw("##ShortcutFilter", px(260.0f));

        ImGui::SameLine();

        if (filter.IsActive()) {
            if (ImGui::Button("Clear")) filter.Clear();
        }

        else {
            ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("Filter Shortcuts");
        }

        if (ImGui::BeginTable("ShortcutsTable", 2, ImGuiTableFlags_BordersInnerH | ImGuiTableFlags_RowBg)) {
            ImGui::TableSetupColumn("Input",  ImGuiTableColumnFlags_WidthFixed, px(220.0f));

            ImGui::TableSetupColumn("Action", ImGuiTableColumnFlags_WidthStretch);

            auto matches = [&](const char* input, const char* description) {
                return !filter.IsActive() || filter.PassFilter(input) || filter.PassFilter(description);
            };

            auto row = [](const char* input, const char* description) {
                ImGui::TableNextRow();

                ImGui::TableSetColumnIndex(0); ImGui::TextUnformatted(input);

                ImGui::TableSetColumnIndex(1); ImGui::TextUnformatted(description);
            };

            if (!filter.IsActive()) {
                ImGui::TableNextRow(); ImGui::TableSetColumnIndex(0); ImGui::SeparatorText("Quick Start");

                for (const QuickRow& quick : quick_rows) row(quick.input, quick.description);
            }

            for (const char* group : kGroups) {
                bool header_drawn = false;

                auto ensureHeader = [&]() {
                    if (header_drawn) return;

                    ImGui::TableNextRow(); ImGui::TableSetColumnIndex(0); ImGui::SeparatorText(group);

                    header_drawn = true;
                };

                for (const MouseRow& mouse : kMouseRows) {
                    if (std::strcmp(mouse.group, group) == 0 && matches(mouse.input, mouse.description)) {
                        ensureHeader(); row(mouse.input, mouse.description);
                    }
                }

                for (const ShortcutSpec& spec : shortcuts()) {
                    const char* label = shortcutLabel(spec.action);

                    if (std::strcmp(spec.group, group) == 0 && matches(label, spec.description)) {
                        ensureHeader(); row(label, spec.description);
                    }
                }
            }

            ImGui::EndTable();
        }
    }

    ImGui::End();
}

/// Renders a compact top-left HUD bar with quick-access buttons when the controls panel is hidden.
void ViewerGui::renderCornerHint(ViewerState& state) {
    if (!show_hud || show_controls) return;

    if (beginOverlay("##HudHint", ImVec2(0.0f, 0.0f))) {
        if (ImGui::SmallButton("Controls")) show_controls = true;

        shortcutHint(Action::Controls);

        if (calc.isRunning()) {
            ImGui::SameLine(); calc.renderRunningChip();
        }

        ImGui::SameLine();

        if (ImGui::SmallButton("Help")) show_help = !show_help;

        shortcutHint(Action::Help);

        ImGui::SameLine();

        if (ImGui::SmallButton("x")) show_hud = false;

        ImGui::SetItemTooltip("Hides this bar, also with '%s'.", shortcutLabel(Action::Hud));

        ImGui::SameLine();

        const std::string mode_label = state.add_mode ? ("Edit (" + (state.isPlacing() ? state.toolName() : std::string("-")) + ")") : "Select";

        ImGui::PushStyleColor(ImGuiCol_Text, state.add_mode ? editAccent() : ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));

        if (ImGui::SmallButton(mode_label.c_str())) state.setEditMode(!state.add_mode);

        ImGui::PopStyleColor();

        ImGui::SetItemTooltip("Toggles the edit mode, also with '%s'.", shortcutLabel(Action::ToggleEdit));

        if (!state.selected_atoms.empty()) {
            ImGui::SameLine(); ImGui::TextDisabled("| %zu Selected", state.selected_atoms.size());
        }
    }

    ImGui::End();
}

/// Renders a subtle bottom-center navigation hint when a static molecule is viewed without the controls panel.
void ViewerGui::renderNavigationHint(const ViewerState& state) {
    const Geometry* geom = state.trajectory.currentGeometry();

    if (!show_hud || show_controls || state.add_mode || state.trajectory.frameCount() > 1) return;

    if (!geom || geom->getAtoms().empty()) return;

    if (beginOverlay("##NavHint", ImVec2(0.5f, 1.0f), ImGuiWindowFlags_NoInputs)) {
        auto sl1 = shortcutLabel(Action::ToggleEdit), sl2 = shortcutLabel(Action::Help);

        ImGui::TextDisabled("Left Drag: Orbit | Right Drag: Pan | Wheel: Zoom | %s: Edit | %s: Help", sl1, sl2);
    }

    ImGui::End();
}

/// Renders a compact bottom-center trajectory playback bar when a multi-frame trajectory is loaded.
void ViewerGui::renderTrajectoryBar(ViewerState& state) {
    int total = state.trajectory.frameCount();

    if (!show_hud || show_controls || total <= 1) return;

    if (beginOverlay("##TrajectoryBar", ImVec2(0.5f, 1.0f))) {
        if (ImGui::Button("|<")) {
            state.trajectory.setFrame(0); state.trajectory.setPaused(true);
        }

        shortcutHint(Action::FirstFrame);

        ImGui::SameLine();

        if (ImGui::Button("<")) {
            state.trajectory.stepFrame(-1); state.trajectory.setPaused(true);
        }

        shortcutHint(Action::StepBackward);

        ImGui::SameLine();

        if (ImGui::Button(state.trajectory.isPaused() ? "Play" : "Pause")) state.trajectory.togglePause();

        shortcutHint(Action::PlayPause);

        ImGui::SameLine();

        if (ImGui::Button(">")) {
            state.trajectory.stepFrame(1); state.trajectory.setPaused(true);
        }

        shortcutHint(Action::StepForward);

        ImGui::SameLine();

        int slider_frame = state.trajectory.currentFrame() + 1;

        ImGui::SetNextItemWidth(px(180.0f));

        if (ImGui::SliderInt("##TrajScrub", &slider_frame, 1, total, "%d")) {
            state.trajectory.setFrame(slider_frame - 1); state.trajectory.setPaused(true);
        }

        ImGui::SameLine();

        ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("/ %d", total);
    }

    ImGui::End();
}

/// Describes what the mouse would do in edit mode over the atom or empty space under the cursor, or during an atom drag.
static std::string editHint(const ViewerState& state) {
    const std::string tool = state.toolName(), anchor = state.anchorSymbol();

    if (state.mouse.dragging_atoms) return "Wheel: Depth | Alt+Drag: Whole Fragment | Esc: Cancel the Move";

    if (state.preview.clash >= 0) return "Too Close to Atom " + std::to_string(state.preview.clash + 1) + " | Alt+Click: Place Anyway";

    if (ImGui::GetIO().WantCaptureMouse) return state.isPlacing() ? "Click in the Viewport to Place " + tool : "Pick a Tool or Click Atoms";

    const int picked = state.pickAtom(state.mouse.last_x, state.mouse.last_y); const Geometry* geom = state.trajectory.currentGeometry();

    if (picked >= 0 && state.isAtomSelected(picked)) return "Drag: Move Selection | Del: Delete | Shift+Click: Unselect";

    if (picked >= 0 && !state.isPlacing()) return "Click: Select | Shift+Click: Add to Selection | Drag: Move";

    const bool on_hydrogen = picked >= 0 && geom->getAtoms()[picked].symbol == "H" && anchor != "H";

    if (on_hydrogen) return "Click: Replace H with " + tool + " | Drag: Move";

    if (picked >= 0) return "Click: Bond " + tool + " (Aim with the Cursor) | Alt+Click: Free Angle | Drag: Move";

    if (!state.selected_atoms.empty()) return "Click: Deselect | Ctrl+Drag: Box Select | Middle Drag: Rotate";

    return state.isPlacing() ? "Click: Place " + tool + " | Middle Drag: Rotate | 0: Fit View" : "Ctrl+Drag: Box Select | 0: Fit View";
}

/// Renders a button tinted in the element color with contrasting text, highlighted with an accent border when active.
static bool elementButton(const std::string& symbol, bool active) {
    const vec3 c = get_atom_info(symbol).color; const float lum = 0.299f * c.x + 0.587f * c.y + 0.114f * c.z;

    ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(c.x, c.y, c.z, active ? 1.0f : 0.55f));

    ImGui::PushStyleColor(ImGuiCol_Text, lum > 0.55f ? ImVec4(0.08f, 0.08f, 0.08f, 1.0f) : ImVec4(0.96f, 0.96f, 0.96f, 1.0f));

    ImGui::PushStyleColor(ImGuiCol_Border, editAccent());

    ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, active ? 2.0f : 0.0f);

    const bool clicked = ImGui::Button(symbol.c_str());

    ImGui::PopStyleVar(); ImGui::PopStyleColor(3);

    return clicked;
}

/// Renders the edit mode window: status, context hint, tool row, selection measurements and actions, and editing actions.
void ViewerGui::renderAddModeBanner(ViewerState& state) {
    if (!state.add_mode) return;

    if (beginOverlay("##AddAtomBanner", ImVec2(1.0f, 1.0f))) {
        const Geometry* geom = state.trajectory.currentGeometry(); const bool has_atoms = geom && !geom->getAtoms().empty();

        if (ImGui::Button(edit_collapsed ? ">" : "v")) edit_collapsed = !edit_collapsed;

        ImGui::SameLine(); ImGui::AlignTextToFramePadding();

        ImGui::TextColored(editAccent(), "Edit Mode: %s", state.isPlacing() ? state.toolName().c_str() : "Select");

        if (state.element_prefix != 0) {
            ImGui::SameLine(); ImGui::TextColored(editAccent(), "(Typing: %c_)", state.element_prefix);
        }

        if (has_atoms) {
            const int open = state.openValences();

            const ImVec4 color = open > 0 ? editAccent() : ImVec4(0.45f, 0.85f, 0.55f, 1.0f); const auto& atoms = geom->getAtoms();

            ImGui::SameLine(); ImGui::TextDisabled("| %s, %zu Atoms", formatMolecularFormula(atoms).c_str(), atoms.size());

            ImGui::SameLine(); ImGui::TextColored(color, "| %d Open Valence(s)", open);
        }

        ImGui::SameLine(); if (ImGui::Button("?")) show_help = true;

        shortcutHint(Action::Help);

        ImGui::Dummy(ImVec2(px(440.0f), 0.0f)); ImGui::TextDisabled("%s", editHint(state).c_str());

        if (!edit_collapsed) {
            ImGui::Separator(); renderEditTools(state);

            if (!state.selected_atoms.empty()) {
                ImGui::Separator(); renderEditSelection(state);
            }

            ImGui::Separator(); renderEditActions(state);
        }
    }

    ImGui::End();
}

/// Renders the tool row: plain selection, the recent elements in their colors, the fragment templates, and the periodic table.
void ViewerGui::renderEditTools(ViewerState& state) {
    const bool selecting = !state.isPlacing();

    if (selecting) ImGui::PushStyleColor(ImGuiCol_Button, editAccent());

    if (ImGui::Button("Select")) state.dropTool();

    if (selecting) ImGui::PopStyleColor();

    ImGui::SetItemTooltip("Makes clicks select atoms instead of placing new ones, also with '%s'.", shortcutLabel(Action::Escape));

    for (size_t i = 0; i < state.recent_elements.size(); ++i) {
        const std::string symbol = state.recent_elements[i];

        ImGui::SameLine(); ImGui::PushID(static_cast<int>(i));

        if (elementButton(symbol, symbol == state.active_element)) state.setActiveElement(symbol);

        ImGui::PopID();
    }

    const int fragment = state.active_fragment;

    ImGui::SameLine(); ImGui::SetNextItemWidth(px(110.0f));

    if (ImGui::BeginCombo("##Fragment", fragment >= 0 ? fragmentTemplates()[fragment].name : "Fragment...")) {
        for (int k = 0; k < static_cast<int>(fragmentTemplates().size()); ++k) {
            if (ImGui::Selectable(fragmentTemplates()[k].name, k == fragment)) state.setActiveFragment(k);
        }

        ImGui::EndCombo();
    }

    ImGui::SetItemTooltip("Attaches a functional group to the clicked atom, or puts it in place of a clicked hydrogen.");

    ImGui::SameLine(); if (ImGui::Button("Table...")) show_ptable = true;

    ImGui::SetItemTooltip("Picks any element from the periodic table.");
}

/// Renders the measurement of 2 to 4 selected atoms with bond order buttons for a pair, and the delete and hydrogen actions.
void ViewerGui::renderEditSelection(ViewerState& state) {
    const Geometry* geom = state.trajectory.currentGeometry(); const auto& sel = state.selected_atoms;

    const int natoms = geom ? static_cast<int>(geom->getAtoms().size()) : 0;

    if (std::any_of(sel.begin(), sel.end(), [natoms](int i) { return i < 0 || i >= natoms; })) return;

    auto pos = [&](size_t k) { return geom->getAtoms()[sel[k]].position; };

    auto label = [&](size_t k) { return geom->getAtoms()[sel[k]].symbol + std::to_string(sel[k] + 1); };

    if (sel.size() == 2) {
        ImGui::AlignTextToFramePadding(); ImGui::Text("%s-%s  %.3f A", label(0).c_str(), label(1).c_str(), length(pos(1) - pos(0)));
    }

    else if (sel.size() == 3) {
        const float angle = degrees(computeAngle(pos(0), pos(1), pos(2)));

        ImGui::Text("%s-%s-%s  %.1f deg", label(0).c_str(), label(1).c_str(), label(2).c_str(), angle);
    }

    else if (const auto torsion = sel.size() == 4 ? computeDihedral(pos(0), pos(1), pos(2), pos(3)) : std::nullopt) {
        ImGui::Text("Dihedral  %.1f deg", degrees(torsion->angle));
    }

    else {
        ImGui::Text("%zu Atoms Selected", sel.size());
    }

    static constexpr const char* kOrders[] = { "Single", "Double", "Triple" };

    for (int k = 0; sel.size() == 2 && k < 3; ++k) {
        ImGui::SameLine(); if (ImGui::Button(kOrders[k])) state.setSelectedBondOrder(k + 1);

        ImGui::SetItemTooltip("Sets the typical '%s' bond length so that the bond order is perceived.", kOrders[k]);
    }

    if (ImGui::Button("Delete")) state.deleteSelectedAtoms(true);

    shortcutHint(Action::DeleteSelection);

    ImGui::SameLine(); if (ImGui::Button("Delete, Keep H")) state.deleteSelectedAtoms(false);

    shortcutHint(Action::DeleteAtomsOnly);

    ImGui::SameLine(); if (ImGui::Button("Add H to Selection")) state.addHydrogens();

    shortcutHint(Action::AddHydrogens);

    if (const std::string element = state.active_element; !element.empty()) {
        ImGui::SameLine(); if (ImGui::Button(("Change to " + element).c_str())) state.replaceSelectedElements(element);
    }
}

/// Renders the editing actions: hydrogens, automatic hydrogens, geometry clean-up or its progress, undo, redo, and leaving edit mode.
void ViewerGui::renderEditActions(ViewerState& state) {
    if (ImGui::Button("Add H")) state.addHydrogens();

    const char* hydrogen_key = shortcutLabel(Action::AddHydrogens);

    ImGui::SetItemTooltip("Fills the open valences of the selection, or of all atoms, with hydrogens, also with '%s'.", hydrogen_key);

    ImGui::SameLine(); ImGui::Checkbox("Auto H", &state.auto_hydrogens);

    ImGui::SetItemTooltip("Fills the open valences of every newly placed element with hydrogens.");

    ImGui::SameLine();

    if (ImGui::Button("Clean Up")) state.cleanUpGeometry();

    const char* clean_key = shortcutLabel(Action::CleanUp);

    ImGui::SetItemTooltip("Relaxes bond lengths, angles, torsions, and clashes with a simple force field, also with '%s'.", clean_key);

    ImGui::SameLine(); ImGui::BeginDisabled(!state.canUndo());

    if (ImGui::Button("Undo")) state.undo();

    ImGui::EndDisabled(); shortcutHint(Action::Undo); ImGui::SameLine(); ImGui::BeginDisabled(!state.canRedo());

    if (ImGui::Button("Redo")) state.redo();

    ImGui::EndDisabled(); shortcutHint(Action::Redo); ImGui::SameLine();

    if (ImGui::Button("Done")) state.setEditMode(false);

    shortcutHint(Action::ToggleEdit);
}

/// Renders a centered rounded text pill badge at the given screen coordinates.
static void drawPillLabel(ImDrawList* dl, const ImVec2& center, const std::string& text, ImU32 border_col, ImU32 text_col) {
    ImVec2 sz = ImGui::CalcTextSize(text.c_str()), pad(px(5.0f), px(2.0f));

    ImVec2 p_min(center.x - sz.x * 0.5f - pad.x, center.y - sz.y * 0.5f - pad.y);
    ImVec2 p_max(center.x + sz.x * 0.5f + pad.x, center.y + sz.y * 0.5f + pad.y);

    dl->AddRectFilled(p_min, p_max, IM_COL32(18, 20, 26, 225), px(4.0f));
    dl->AddRect      (p_min, p_max, border_col,                px(4.0f));

    dl->AddText(ImVec2(p_min.x + pad.x, p_min.y + pad.y), text_col, text.c_str());
}

/// Projects and draws a 3D dashed line segment onto the background ImGui draw list.
static void drawDashedLine3D(ImDrawList* dl, const ViewerState& state, const vec3& a, const vec3& b, ImU32 col, float thickness) {
    constexpr int kSegments = 16;

    for (int s = 0; s < kSegments; s += 2) {
        float t0 = static_cast<float>(s) / static_cast<float>(kSegments);
        float t1 = static_cast<float>(s + 1) / static_cast<float>(kSegments);

        float x0 = 0.0f, y0 = 0.0f, x1 = 0.0f, y1 = 0.0f;

        if (state.projectToScreen(a + (b - a) * t0, x0, y0) && state.projectToScreen(a + (b - a) * t1, x1, y1)) {
            dl->AddLine(ImVec2(x0, y0), ImVec2(x1, y1), col, px(thickness));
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
            dl->AddLine(ImVec2(x0, y0), ImVec2(x1, y1), col, px(2.0f));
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
            std::snprintf(buf, sizeof(buf), "%.1f deg", degrees(th));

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

        std::snprintf(buf, sizeof(buf), "%.1f deg", degrees(torsion->angle));
    }

    else {
        std::snprintf(buf, sizeof(buf), "Undefined Dihedral");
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
                return std::abs(p.x - it.sx) < px(38.0f) && std::abs(p.y - it.sy) < px(18.0f);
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

                ImVec2 p_min(center.x + px(8.0f), center.y - text_sz.y * 0.5f - px(2.0f));

                ImVec2 p_max(p_min.x + text_sz.x + px(8.0f), p_min.y + text_sz.y + px(4.0f));

                draw_list->AddCircleFilled(center, px(3.5f), IM_COL32(255, 255, 255, 255));

                draw_list->AddRectFilled(p_min, p_max, IM_COL32(20, 20, 20, 220), px(3.0f));

                draw_list->AddRect(p_min, p_max, IM_COL32(255, 255, 255, 190), px(3.0f));

                draw_list->AddText(ImVec2(p_min.x + px(4.0f), p_min.y + px(2.0f)), IM_COL32(255, 255, 255, 255), tag.c_str());
            }
        }
    }
}

/// Draws dashed lines and distance pills from the dragged atom to its three nearest atoms within 3.5 A outside the dragged group.
static void drawDragDistances(ImDrawList* dl, const ViewerState& state, const Geometry& geom) {
    const auto& atoms = geom.getAtoms(); const int pick = state.mouse.drag_pick;

    if (pick < 0 || pick >= static_cast<int>(atoms.size())) return;

    std::vector<std::pair<float, int>> nearest;

    for (int i = 0; i < static_cast<int>(atoms.size()); ++i) {
        const bool dragged = std::find(state.mouse.drag_group.begin(), state.mouse.drag_group.end(), i) != state.mouse.drag_group.end();

        const float dist = length(atoms[i].position - atoms[pick].position);

        if (!dragged && dist < 3.5f) nearest.push_back({ dist, i });
    }

    std::sort(nearest.begin(), nearest.end()); nearest.resize(std::min<size_t>(nearest.size(), 3));

    const ImU32 col = IM_COL32(255, 208, 72, 230); char buf[32];

    for (const auto& [dist, i] : nearest) {
        drawDashedLine3D(dl, state, atoms[pick].position, atoms[i].position, col, 1.5f);

        float sx = 0.0f, sy = 0.0f;

        if (!state.projectToScreen((atoms[pick].position + atoms[i].position) * 0.5f, sx, sy)) continue;

        std::snprintf(buf, sizeof(buf), "%.2f A", dist); drawPillLabel(dl, ImVec2(sx, sy), buf, col, col);
    }
}

/// Labels a crowded placement preview and rings the atom it crowds, and shows live distances around the atoms being dragged.
void ViewerGui::renderEditOverlay(const ViewerState& state) {
    const Geometry* geom = state.trajectory.currentGeometry(); ImDrawList* dl = ImGui::GetBackgroundDrawList();

    if (!state.add_mode || !geom) return;

    if (state.mouse.dragging_atoms) {
        if (state.mouse.drag_moved) drawDragDistances(dl, state, *geom);

        return;
    }

    const int clash = state.preview.clash; const ImU32 red = IM_COL32(255, 90, 90, 255);

    float cx = 0.0f, cy = 0.0f, ex = 0.0f, ey = 0.0f;

    if (clash < 0 || clash >= static_cast<int>(geom->getAtoms().size())) return;

    if (!state.projectToScreen(state.preview.atoms[0].second, cx, cy)) return;

    drawPillLabel(dl, ImVec2(cx, cy + px(24.0f)), "Too Close", red, red);

    const Geometry::Atom& crowded = geom->getAtoms()[clash];

    const vec3 rim = crowded.position + state.camera.getUp() * state.getAtomRenderRadius(crowded);

    if (state.projectToScreen(crowded.position, cx, cy) && state.projectToScreen(rim, ex, ey)) {
        dl->AddCircle(ImVec2(cx, cy), std::hypot(ex - cx, ey - cy), red, 0, px(2.5f));
    }
}
