/// Keyboard shortcut table, scoped dispatch, and chord label formatting for the molecular viewer.
#include "viewer_shortcuts.hpp"
#include "viewer_state.hpp"

#include <string>

/// Steps the trajectory by one frame and pauses, or nudges the selected atoms horizontally while editing them.
static void stepOrNudgeHorizontal(ViewerState& s, int delta, bool repeat) {
    if (s.add_mode && !s.selected_atoms.empty()) {
        s.nudgeSelection(static_cast<float>(delta), 0.0f, repeat); return;
    }

    s.trajectory.stepFrame(delta); s.trajectory.setPaused(true);
}

/// Scales the playback frame delay, or nudges the selected atoms vertically while editing them.
static void speedOrNudgeVertical(ViewerState& s, float wait_factor, float up, bool repeat) {
    if (s.add_mode && !s.selected_atoms.empty()) s.nudgeSelection(0.0f, up, repeat);

    else {
        s.trajectory.adjustSpeed(wait_factor);
    }
}

/// Jumps to an absolute trajectory frame and pauses playback so the frame stays on screen.
static void jumpToFrame(ViewerState& s, int frame) {
    s.trajectory.setFrame(frame); s.trajectory.setPaused(true);
}

/// Deletes the selected atoms in edit mode, or explains through a toast that deletion requires edit mode.
static void deleteSelection(ViewerState& s) {
    if (s.add_mode) s.deleteSelectedAtoms();

    else if (!s.selected_atoms.empty()) {
        s.gui.notify(std::string("Press ") + shortcutLabel(Action::ToggleEdit) + " to enter Edit mode before deleting atoms");
    }
}

/// Unwinds the innermost interaction layer: file dialog, help windows, element prefix, edit mode, and finally the selection.
static void escape(ViewerState& s) {
    if (s.gui.isAnyDialogOpen()) s.gui.closeDialog();

    else if (s.gui.show_ptable || s.gui.show_help) {
        s.gui.show_ptable = false; s.gui.show_help = false;
    }

    else if (s.element_prefix != 0) s.element_prefix = 0;

    else if (s.add_mode) s.add_mode = false;

    else {
        s.clearSelection();
    }
}

/// Toggles between trackball and turntable orbiting and reports the active mode through a toast.
static void toggleTurntable(ViewerState& s) {
    s.camera.turntable = !s.camera.turntable; s.gui.notify(s.camera.turntable ? "Turntable orbit" : "Trackball orbit");
}

/// Returns the printable name of a GLFW key code used in shortcut labels.
static std::string keyName(int key) {
    if (key >= GLFW_KEY_A && key <= GLFW_KEY_Z) return std::string(1, static_cast<char>('A' + key - GLFW_KEY_A));
    if (key >= GLFW_KEY_0 && key <= GLFW_KEY_9) return std::string(1, static_cast<char>('0' + key - GLFW_KEY_0));

    if (key >= GLFW_KEY_F1 && key <= GLFW_KEY_F25) return "F" + std::to_string(key - GLFW_KEY_F1 + 1);

    switch (key) {
        case GLFW_KEY_SPACE:         return     "Space";
        case GLFW_KEY_ESCAPE:        return       "Esc";
        case GLFW_KEY_TAB:           return       "Tab";
        case GLFW_KEY_DELETE:        return       "Del";
        case GLFW_KEY_BACKSPACE:     return "Backspace";
        case GLFW_KEY_LEFT:          return      "Left";
        case GLFW_KEY_RIGHT:         return     "Right";
        case GLFW_KEY_UP:            return        "Up";
        case GLFW_KEY_DOWN:          return      "Down";
        case GLFW_KEY_HOME:          return      "Home";
        case GLFW_KEY_END:           return       "End";
        case GLFW_KEY_PERIOD:        return         ".";
        case GLFW_KEY_LEFT_BRACKET:  return         "[";
        case GLFW_KEY_RIGHT_BRACKET: return         "]";
        case GLFW_KEY_EQUAL:         return         "=";
        case GLFW_KEY_MINUS:         return         "-";
        case GLFW_KEY_KP_ADD:        return     "Num +";
        case GLFW_KEY_KP_SUBTRACT:   return     "Num -";
        default:                     return         "?";
    }
}

/// Formats a key chord as modifier prefixes followed by the key name, e.g. "Ctrl+Shift+Z".
static std::string chordName(const KeyChord& chord) {
    std::string name;

    if (chord.mods & GLFW_MOD_CONTROL) name +=  "Ctrl+";
    if (chord.mods & GLFW_MOD_SHIFT)   name += "Shift+";
    if (chord.mods & GLFW_MOD_ALT)     name +=   "Alt+";

    return name + keyName(chord.key);
}

/// Returns the ordered shortcut table shared by key dispatch and the help window.
const std::vector<ShortcutSpec>& shortcuts() {
    using S = ViewerState&;

    constexpr int C = GLFW_MOD_CONTROL, H = GLFW_MOD_SHIFT;

    constexpr KeyScope G = KeyScope::Global, M = KeyScope::Command, V = KeyScope::Viewport;

    static const std::vector<ShortcutSpec> table = {
        { Action::ResetCamera,      "Camera",         "Reset camera",                                 V, false,
            { { GLFW_KEY_R } },                               [](S s, bool) { s.resetCamera(); } },
        { Action::FitCamera,        "Camera",         "Fit molecule in view",                         V, false,
            { { GLFW_KEY_F } },                               [](S s, bool) { s.fitCamera(); } },
        { Action::FocusSelection,   "Camera",         "Focus camera on selection",                    V, false,
            { { GLFW_KEY_PERIOD } },                          [](S s, bool) { s.focusSelection(); } },
        { Action::ViewXY,           "Camera",         "View XY plane (along -Z)",                     V, false,
            { { GLFW_KEY_1 } },                               [](S s, bool) { s.camera.setViewPreset(0); } },
        { Action::ViewXZ,           "Camera",         "View XZ plane",                                V, false,
            { { GLFW_KEY_2 } },                               [](S s, bool) { s.camera.setViewPreset(1); } },
        { Action::ViewYZ,           "Camera",         "View YZ plane",                                V, false,
            { { GLFW_KEY_3 } },                               [](S s, bool) { s.camera.setViewPreset(2); } },
        { Action::ToggleProjection, "Camera",         "Perspective / Orthographic projection",        V, false,
            { { GLFW_KEY_P } },                               [](S s, bool) { s.camera.toggleProjection(); } },
        { Action::ToggleTurntable,  "Camera",         "Trackball / Turntable orbit",                  V, false,
            { { GLFW_KEY_T } },                               [](S s, bool) { toggleTurntable(s); } },
        { Action::ZoomIn,           "Camera",         "Zoom in",                                      V, true,
            { { GLFW_KEY_EQUAL, H }, { GLFW_KEY_KP_ADD } },   [](S s, bool) { s.camera.zoom( 1.0f); }, "+ / Num +" },
        { Action::ZoomOut,          "Camera",         "Zoom out",                                     V, true,
            { { GLFW_KEY_MINUS }, { GLFW_KEY_KP_SUBTRACT } }, [](S s, bool) { s.camera.zoom(-1.0f); } },

        { Action::ToggleEdit,       "Editing",        "Toggle Edit mode",                             V, false,
            { { GLFW_KEY_E } },                               [](S s, bool) { s.add_mode = !s.add_mode; } },
        { Action::SelectAll,        "Editing",        "Select all atoms",                             M, false,
            { { GLFW_KEY_A, C } },                            [](S s, bool) { s.selectAllAtoms(); } },
        { Action::DeleteSelection,  "Editing",        "Delete selected atoms (Edit)",                 V, false,
            { { GLFW_KEY_DELETE }, { GLFW_KEY_BACKSPACE } },  [](S s, bool) { deleteSelection(s); } },
        { Action::Undo,             "Editing",        "Undo geometry edit",                           M, true,
            { { GLFW_KEY_Z, C } },                            [](S s, bool) { s.undo(); } },
        { Action::Redo,             "Editing",        "Redo geometry edit",                           M, true,
            { { GLFW_KEY_Y, C }, { GLFW_KEY_Z, C | H } },     [](S s, bool) { s.redo(); } },
        { Action::Escape,           "Editing",        "Close panel, leave Edit, clear selection",     G, false,
            { { GLFW_KEY_ESCAPE } },                          [](S s, bool) { escape(s); } },

        { Action::NextStyle,        "Display",        "Next view style",                              V, false,
            { { GLFW_KEY_TAB } },                             [](S s, bool) { s.cycleViewStyle( 1); } },
        { Action::PreviousStyle,    "Display",        "Previous view style",                          V, false,
            { { GLFW_KEY_TAB, H } },                          [](S s, bool) { s.cycleViewStyle(-1); } },
        { Action::CycleBondStyle,   "Display",        "Cycle bond style",                             V, false,
            { { GLFW_KEY_K } },                               [](S s, bool) { s.cycleBondStyle(); } },
        { Action::GradientBonds,    "Display",        "Gradient bonds",                               V, false,
            { { GLFW_KEY_G } },                               [](S s, bool) { s.bonds.gradient = !s.bonds.gradient; } },
        { Action::Background,       "Display",        "Dark / Light background",                      V, false,
            { { GLFW_KEY_B } },                               [](S s, bool) { s.toggleBackground(); } },
        { Action::Hud,              "Display",        "Viewport HUD",                                 V, false,
            { { GLFW_KEY_H } },                               [](S s, bool) { s.gui.show_hud = !s.gui.show_hud; } },
        { Action::Labels,           "Display",        "Atom labels",                                  V, false,
            { { GLFW_KEY_L } },                               [](S s, bool) { s.show_atom_labels = !s.show_atom_labels; } },
        { Action::Measurements,     "Display",        "3D measurements",                              V, false,
            { { GLFW_KEY_M } },                               [](S s, bool) { s.show_measurements_3d = !s.show_measurements_3d; } },
        { Action::Orbital,          "Display",        "Orbital isosurface",                           V, false,
            { { GLFW_KEY_O } },                               [](S s, bool) { s.show_orbital = !s.show_orbital; } },
        { Action::PreviousField,    "Display",        "Previous volumetric cube field",               V, false,
            { { GLFW_KEY_LEFT_BRACKET } },                    [](S s, bool) { s.stepCubeField(-1); } },
        { Action::NextField,        "Display",        "Next volumetric cube field",                   V, false,
            { { GLFW_KEY_RIGHT_BRACKET } },                   [](S s, bool) { s.stepCubeField( 1); } },
        { Action::Controls,         "Display",        "Controls panel",                               G, false,
            { { GLFW_KEY_F1 } },                              [](S s, bool) { s.gui.show_controls = !s.gui.show_controls; } },
        { Action::PeriodicTable,    "Display",        "Periodic table",                               G, false,
            { { GLFW_KEY_F2 } },                              [](S s, bool) { s.gui.show_ptable = !s.gui.show_ptable; } },
        { Action::Fps,              "Display",        "FPS counter",                                  G, false,
            { { GLFW_KEY_F3 } },                              [](S s, bool) { s.gui.show_fps = !s.gui.show_fps; } },
        { Action::Help,             "Display",        "Keyboard & mouse shortcuts",                   G, false,
            { { GLFW_KEY_F4 } },                              [](S s, bool) { s.gui.show_help = !s.gui.show_help; } },

        { Action::PlayPause,        "Trajectory",     "Play / Pause",                                 V, false,
            { { GLFW_KEY_SPACE } },                           [](S s, bool) { s.trajectory.togglePause(); } },
        { Action::StepBackward,     "Trajectory",     "Previous frame (Edit: nudge selection left)",  V, true,
            { { GLFW_KEY_LEFT } },                            [](S s, bool r) { stepOrNudgeHorizontal(s, -1, r); } },
        { Action::StepForward,      "Trajectory",     "Next frame (Edit: nudge selection right)",     V, true,
            { { GLFW_KEY_RIGHT } },                           [](S s, bool r) { stepOrNudgeHorizontal(s,  1, r); } },
        { Action::Faster,           "Trajectory",     "Faster playback (Edit: nudge selection up)",   V, true,
            { { GLFW_KEY_UP } },                              [](S s, bool r) { speedOrNudgeVertical(s, 0.80f,  1.0f, r); } },
        { Action::Slower,           "Trajectory",     "Slower playback (Edit: nudge selection down)", V, true,
            { { GLFW_KEY_DOWN } },                            [](S s, bool r) { speedOrNudgeVertical(s, 1.25f, -1.0f, r); } },
        { Action::FirstFrame,       "Trajectory",     "First frame",                                  V, false,
            { { GLFW_KEY_HOME } },                            [](S s, bool) { jumpToFrame(s, 0); } },
        { Action::LastFrame,        "Trajectory",     "Last frame",                                   V, false,
            { { GLFW_KEY_END } },                             [](S s, bool) { jumpToFrame(s, s.trajectory.frameCount() - 1); } },

        { Action::OpenFile,         "Files & Window", "Open file",                                    M, false,
            { { GLFW_KEY_O, C } },                            [](S s, bool) { s.gui.toggleDialog(FileDialogKind::OpenGeometry); } },
        { Action::SaveGeometry,     "Files & Window", "Save geometry",                                M, false,
            { { GLFW_KEY_S, C } },                            [](S s, bool) { s.gui.toggleDialog(FileDialogKind::SaveGeometry); } },
        { Action::SaveTrajectory,   "Files & Window", "Save trajectory",                              M, false,
            { { GLFW_KEY_S, C | H } },                        [](S s, bool) { s.gui.toggleDialog(FileDialogKind::SaveTrajectory); } },
        { Action::ScreenshotDialog, "Files & Window", "Screenshot dialog",                            M, false,
            { { GLFW_KEY_S, H } },                            [](S s, bool) { s.gui.toggleDialog(FileDialogKind::Screenshot); } },
        { Action::QuickScreenshot,  "Files & Window", "Quick PNG",                                    M, false,
            { { GLFW_KEY_F12 } },                             [](S s, bool) { s.triggerQuickScreenshot(); } },
        { Action::Fullscreen,       "Files & Window", "Fullscreen",                                   G, false,
            { { GLFW_KEY_F11 } },                             [](S s, bool) { s.toggleFullscreen(); } },
        { Action::Quit,             "Files & Window", "Quit",                                         M, false,
            { { GLFW_KEY_Q, C } },                            [](S s, bool) { glfwSetWindowShouldClose(s.window, GLFW_TRUE); } },
    };

    return table;
}

/// Executes the action bound to a key and modifier mask within the given focus scope, returning whether the key was consumed.
bool dispatchShortcut(ViewerState& state, int key, int mods, bool repeat, KeyScope scope) {
    const int held = mods & (GLFW_MOD_CONTROL | GLFW_MOD_SHIFT | GLFW_MOD_ALT | GLFW_MOD_SUPER);

    for (const ShortcutSpec& spec : shortcuts()) {
        if (spec.scope != scope || (repeat && !spec.repeat)) continue;

        for (const KeyChord& chord : spec.chords) {
            if (chord.key == 0 || chord.key != key || chord.mods != held) continue;

            spec.run(state, repeat); return true;
        }
    }

    return false;
}

/// Returns the human-readable key label of an action, e.g. "Ctrl+Y / Ctrl+Shift+Z", built from its bound chords.
const char* shortcutLabel(Action action) {
    static std::vector<std::string> labels;

    if (labels.empty()) {
        labels.resize(static_cast<size_t>(Action::Quit) + 1);

        for (const ShortcutSpec& spec : shortcuts()) {
            std::string& label = labels[static_cast<size_t>(spec.action)];

            for (const KeyChord& chord : spec.chords) {
                if (chord.key != 0) label += (label.empty() ? "" : " / ") + chordName(chord);
            }

            if (spec.label) label = spec.label;
        }
    }

    return labels[static_cast<size_t>(action)].c_str();
}
