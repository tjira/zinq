#pragma once

#include <GLFW/glfw3.h>

struct ViewerState; class Geometry;

/// Identifies the active modal file browser dialog mode for opening or exporting files.
enum class FileDialogKind {
    OpenGeometry,
    OpenCube,
    Screenshot,
    SaveGeometry,
    SaveTrajectory
};

/// Manages Dear ImGui context lifecycle, HUD overlay rendering, and user parameter bindings for molecular viewing.
class ViewerGui {
public:
    bool show_controls = false;
    bool show_ptable   = false;
    bool show_fps      = false;
    bool show_help     = false;
    bool show_hud      =  true;

    /// Constructs an uninitialized viewer GUI manager.
    ViewerGui() = default;

    /// Releases ImGui backend and context resources.
    ~ViewerGui();

    /// Initializes Dear ImGui context and attaches GLFW window callbacks and OpenGL3 pipeline.
    bool init(GLFWwindow* window);

    /// Initiates a new ImGui input polling and frame rendering cycle.
    void newFrame();

    /// Constructs interactive control widgets, trajectory timelines, and rendering configuration panels.
    void render(ViewerState& state, float fps);

    /// Dispatches generated ImGui geometry draw commands to the active OpenGL rasterizer.
    void draw();

    /// Toggles a modal file selection dialog of the given kind.
    void toggleDialog(FileDialogKind kind);

    /// Opens a modal file selection dialog of the given kind.
    void openDialog(FileDialogKind kind);

    /// Closes any currently active modal file selection dialog.
    void closeDialog();

    /// Checks whether the specified modal file selection dialog is currently open.
    bool isDialogOpen(FileDialogKind kind) const;

    /// Checks whether any modal file selection dialog is currently open.
    bool isAnyDialogOpen() const;

    /// Returns whether any part of the graphical user interface overlay is currently displayed.
    bool isVisible(const ViewerState* state = nullptr) const;

    /// Queries whether the Dear ImGui subsystem currently consumes cursor pointing events.
    bool wantsCaptureMouse() const;

    /// Queries whether the Dear ImGui subsystem currently consumes keyboard text input.
    bool wantsCaptureKeyboard(const ViewerState* state) const;

    /// Queries whether an ImGui text input field is actively capturing keyboard characters.
    bool wantsTextInput(const ViewerState* state) const;

private:
    bool initialized = false;

    /// Constructs parameter tuning and camera optics control panels.
    void renderControls(ViewerState& state);

    /// Constructs the Style & Display tab inside the controls panel.
    void renderStyleTab(ViewerState& state);

    /// Constructs the Trajectory Playback tab inside the controls panel.
    void renderTrajectoryTab(ViewerState& state);

    /// Constructs the Lighting & Camera tab inside the controls panel.
    void renderLightingTab(ViewerState& state);

    /// Manages structure loading and export file browser modals.
    void renderFileDialogs(ViewerState& state);

    /// Renders the periodic table element picker window for choosing atoms to add.
    void renderPeriodicTable(ViewerState& state);

    /// Renders the keyboard and mouse shortcuts reference modal window.
    void renderHelpOverlay();

    /// Renders a compact top-left HUD bar with quick-access buttons when the controls panel is hidden.
    void renderCornerHint(ViewerState& state);

    /// Renders a compact bottom-center trajectory playback bar when a multi-frame trajectory is loaded.
    void renderTrajectoryBar(ViewerState& state);

    /// Renders the compact top-right status indicator when add-atom placement mode is active.
    void renderAddModeBanner(ViewerState& state);

    /// Constructs the collapsible selection inspector and detailed measurement section inside the controls panel.
    void renderSelectionInspector(ViewerState& state);

    /// Constructs the collapsible orbital and volumetric cube isosurface controls section.
    void renderOrbitalControls(ViewerState& state);

    /// Renders 3D dashed guides, angle arcs, and metric pills in the viewport for 2 to 4 selected atoms.
    void renderMeasurementOverlays3D(const ViewerState& state, const Geometry& geom);

    /// Renders in-viewport floating atom index and symbol identification badges.
    void renderFloatingLabels(const ViewerState& state, const Geometry& geom);

    /// Renders a compact bottom-left FPS counter overlay using an exponentially smoothed frame rate.
    void renderFpsOverlay(float fps);
};
