/// Declares the molecular viewer controls, measurements, and XYZ export interface.
#pragma once

#include "viewer_calc.hpp"
#include "viewer_pubchem.hpp"
#include "viewer_trajectory.hpp"

#include <GLFW/glfw3.h>

#include <string>
#include <vector>

struct ImFont;
struct ViewerState;

/// Identifies the active modal file browser dialog mode for opening or exporting files.
enum class FileDialogKind {
    OpenGeometry,
    OpenCube,
    Screenshot,
    SaveGeometry,
    SaveTrajectory,
    SaveInput,
    CalcDirectory,
    SavePlot,
    SavePlotInput,
    OpenPlotFile,
    SaveView
};

/// Loads the proportional font and applies the dark theme to the current ImGui context with all sizes multiplied by a scale.
void applyUiStyle(float ui_scale);

/// Manages Dear ImGui context lifecycle, HUD overlay rendering, and user parameter bindings for molecular viewing.
class ViewerGui {
public:
    bool show_controls = false;
    bool show_ptable   = false;
    bool show_fps      = false;
    bool show_help     = false;
    bool show_about    = false;
    bool show_hud      =  true;

    CalculationPanel calc; PubChemSearch pubchem; ImFont* mono_font = nullptr;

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
    void toggleDialog(FileDialogKind kind, const ViewerState& state);

    /// Opens a modal file selection dialog of the given kind.
    void openDialog(FileDialogKind kind, const ViewerState& state);

    /// Opens the dialog that selects a saved or an opened file of a line plot.
    void openPlotDialog(FileDialogKind kind);

    /// Renders a centered getting-started hint over a window whose plots have no lines.
    void renderEmptyPlotHint();

    /// Renders the open dialog and the toast over a line plot, returning the path and setting the kind once it is confirmed.
    std::string renderPlotOverlays(FileDialogKind& kind);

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

    /// Shows a short-lived toast at the top of the viewport for the given seconds, e.g. after a file was saved.
    void notify(const std::string& message, double seconds = kToastSeconds);

    /// Returns whether a confirmation toast is still within its display lifetime.
    bool isToastActive() const;

    /// Starts loading a random PubChem compound unless a structure download is running, announcing it when no start screen shows progress.
    void surprise(ViewerState& state);

private:
    static constexpr double kToastSeconds = 3.0;

    bool edit_collapsed = false;

    bool initialized = false; std::vector<int> last_selection; std::string toast_text; double toast_time = -1.0e9;

    double toast_seconds = kToastSeconds;

    Geometry export_geometry; std::vector<size_t> export_order; vec3 export_shift = vec3(0.0f);

    /// Renders the fading top-center confirmation toast.
    void renderToast();

    /// Renders a centered getting-started hint when no molecule is loaded.
    void renderEmptyHint(ViewerState& state);

    /// Renders the PubChem search as an overlay over a loaded molecule, abandoning a download whose search is no longer shown.
    void renderPubChemSearch(ViewerState& state);

    /// Draws the translucent rubber-band rectangle of an in-progress Ctrl+Drag box selection.
    void renderSelectionBox(const ViewerState& state);

    /// Outlines the viewport with the edit accent color while edit mode is active.
    void renderEditFrame(const ViewerState& state);

    /// Constructs parameter tuning and camera optics control panels.
    void renderControls(ViewerState& state);

    /// Constructs the File / Edit / View / Calculation / Help menu bar of the controls panel, listing each action's keyboard shortcut.
    void renderMenuBar(ViewerState& state);

    /// Constructs the selection commands of the Edit menu: whole molecule, inverse, connected fragments, single elements, and clearing.
    void renderSelectMenuItems(ViewerState& state);

    /// Constructs the Style submenu of the View menu with the molecular drawing styles, the bond styles, and the bond coloring.
    void renderStyleMenu(ViewerState& state);

    /// Renders the about window with the version of zinq, the scope of the viewer, and a link to the documentation.
    void renderAboutWindow(const ViewerState& state);

    /// Constructs the View tab grouping molecular style, viewport overlays, and camera framing controls.
    void renderViewTab(ViewerState& state);

    /// Constructs the Render tab grouping lighting, tessellation quality, background, and image export controls.
    void renderRenderTab(ViewerState& state);

    /// Constructs the collapsible molecular drawing style and covalent bond appearance section.
    void renderMoleculeSection(ViewerState& state);

    /// Constructs the collapsible sphere and cylinder tessellation quality section.
    void renderMeshSection(ViewerState& state);

    /// Constructs the collapsible viewport overlay, HUD, and window display section.
    void renderOverlaySection(ViewerState& state);

    /// Constructs the collapsible background color and scaled screenshot export section.
    void renderBackgroundSection(ViewerState& state);

    /// Constructs the collapsible Phong, hemisphere, rim, and depth-cueing lighting section.
    void renderLightingSection(ViewerState& state);

    /// Constructs the collapsible camera framing, axis-aligned view presets, and projection optics section.
    void renderCameraSection(ViewerState& state);

    /// Constructs the Trajectory Playback tab inside the controls panel.
    void renderTrajectoryTab(ViewerState& state);

    /// Manages structure loading and export file browser modals.
    void renderFileDialogs(ViewerState& state);

    /// Captures the active geometry and opens the XYZ export browser.
    void openXyzExport(FileDialogKind kind, const Trajectory& trajectory);

    /// Displays the XYZ output order and lets the user move or omit atoms.
    void renderExportOrder();

    /// Restores every source atom in file order.
    void resetExportOrder();

    /// Renders the periodic table element picker window for choosing atoms to add.
    void renderPeriodicTable(ViewerState& state);

    /// Renders the keyboard and mouse shortcuts reference modal window.
    void renderHelpOverlay();

    /// Renders a compact top-left HUD bar with quick-access buttons when the controls panel is hidden.
    void renderCornerHint(ViewerState& state);

    /// Renders a compact bottom-center trajectory playback bar when a multi-frame trajectory is loaded.
    void renderTrajectoryBar(ViewerState& state);

    /// Renders a subtle bottom-center navigation hint when a static molecule is viewed without the controls panel.
    void renderNavigationHint(const ViewerState& state);

    /// Renders the edit mode window: status, context hint, tool row, selection measurements and actions, and editing actions.
    void renderAddModeBanner(ViewerState& state);

    /// Renders the tool row: plain selection, the recent elements in their colors, the fragment templates, and the periodic table.
    void renderEditTools(ViewerState& state);

    /// Renders the measurement of 2 to 4 selected atoms with bond order buttons for a pair, and the delete and hydrogen actions.
    void renderEditSelection(ViewerState& state);

    /// Renders the editing actions: hydrogens, automatic hydrogens, geometry clean-up or its progress, undo, redo, and leaving edit mode.
    void renderEditActions(ViewerState& state);

    /// Constructs the collapsible selection inspector and detailed measurement section inside the controls panel.
    void renderSelectionInspector(ViewerState& state);

    /// Renders the selected atoms as a scrolling table that only builds visible rows, with editable Cartesian positions in edit mode.
    void renderSelectionTable(ViewerState& state, const Geometry& geom);

    /// Constructs the collapsible orbital and volumetric cube isosurface controls section.
    void renderOrbitalControls(ViewerState& state);

    /// Renders the molecular charge and spin orbital controls that locate the frontier orbitals, with HOMO and LUMO shortcuts.
    void renderFrontierButtons(ViewerState& state);

    /// Labels a crowded placement preview and rings the atom it crowds, and shows live distances around the atoms being dragged.
    void renderEditOverlay(const ViewerState& state);

    /// Renders 3D dashed guides, angle arcs, and metric pills in the viewport for 2 to 4 selected atoms.
    void renderMeasurementOverlays3D(const ViewerState& state, const Geometry& geom);

    /// Renders in-viewport floating atom index and symbol identification badges.
    void renderFloatingLabels(const ViewerState& state, const Geometry& geom);

    /// Renders a compact bottom-left FPS counter overlay using an exponentially smoothed frame rate.
    void renderFpsOverlay(float fps);
};
