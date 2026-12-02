/// Keyboard shortcut table, scoped dispatch, and chord label formatting for the molecular viewer.
#include "viewer_shortcuts.hpp"
#include "viewer_state.hpp"

#include <string>

/// Applies a matched shortcut to the viewer state.
static void runShortcut(Action action, ViewerState& s, bool r);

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

/// Deletes the selected atoms with or without their hydrogens in edit mode, or explains through a toast that deletion requires edit mode.
static void deleteSelection(ViewerState& s, bool with_hydrogens) {
    if (s.add_mode) s.deleteSelectedAtoms(with_hydrogens);

    else if (!s.selected_atoms.empty()) {
        s.gui.notify(std::string("Press ") + shortcutLabel(Action::ToggleEdit) + " to enter Edit mode before deleting atoms");
    }
}

/// Saturates open valences with hydrogens in edit mode, or explains through a toast that building requires edit mode.
static void addHydrogens(ViewerState& s) {
    if (s.add_mode) s.addHydrogens();

    else {
        s.gui.notify(std::string("Press ") + shortcutLabel(Action::ToggleEdit) + " to enter Edit mode before adding hydrogens");
    }
}

/// Unwinds the innermost interaction layer: atom drag, dialog, help windows, element prefix, selection, element, and finally edit mode.
static void escape(ViewerState& s) {
    if (s.mouse.dragging_atoms) s.cancelAtomDrag();

    else if (s.gui.isAnyDialogOpen()) s.gui.closeDialog();

    else if (s.gui.show_ptable || s.gui.show_help) {
        s.gui.show_ptable = false; s.gui.show_help = false;
    }

    else if (s.element_prefix != 0) s.element_prefix = 0;

    else if (!s.selected_atoms.empty()) s.clearSelection();

    else if (s.isPlacing()) s.dropTool();

    else {
        s.add_mode = false;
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
    constexpr int C = GLFW_MOD_CONTROL, H = GLFW_MOD_SHIFT;

    constexpr KeyScope G = KeyScope::Global, M = KeyScope::Command, V = KeyScope::Viewport;

    using A = Action;

    constexpr const char* camera  =         "Camera";
    constexpr const char* editing =        "Editing";
    constexpr const char* display =        "Display";
    constexpr const char* traj    =     "Trajectory";
    constexpr const char* files   = "Files & Window";
    constexpr const char* calc    =    "Calculation";

    static const std::vector<ShortcutSpec> table = {
        { A::ResetCamera,      camera,  V, false, {{GLFW_KEY_R}},                                                        "Reset camera" },
        { A::FitCamera,        camera,  V, false, {{GLFW_KEY_F}, {GLFW_KEY_0}},                 "Fit molecule in view (0 also in Edit)" },
        { A::FocusSelection,   camera,  V, false, {{GLFW_KEY_PERIOD}},                                      "Focus camera on selection" },
        { A::ViewXY,           camera,  V, false, {{GLFW_KEY_1}},                             "View XY (Edit, 2 selected: single bond)" },
        { A::ViewXZ,           camera,  V, false, {{GLFW_KEY_2}},                             "View XZ (Edit, 2 selected: double bond)" },
        { A::ViewYZ,           camera,  V, false, {{GLFW_KEY_3}},                             "View YZ (Edit, 2 selected: triple bond)" },
        { A::ToggleProjection, camera,  V, false, {{GLFW_KEY_P}},                               "Perspective / Orthographic projection" },
        { A::ToggleTurntable,  camera,  V, false, {{GLFW_KEY_T}},                                         "Trackball / Turntable orbit" },
        { A::ZoomIn,           camera,  V, true,  {{GLFW_KEY_EQUAL, H}, {GLFW_KEY_KP_ADD}},                      "Zoom in", "+ / Num +" },
        { A::ZoomOut,          camera,  V, true,  {{GLFW_KEY_MINUS}, {GLFW_KEY_KP_SUBTRACT}},                                "Zoom out" },

        { A::ToggleEdit,      editing, V, false, {{GLFW_KEY_E}},                                                                             "Toggle Edit mode" },
        { A::SelectAll,       editing, M, false, {{GLFW_KEY_A, C}},                                                                          "Select all atoms" },
        { A::DeleteSelection, editing, V, false, {{GLFW_KEY_DELETE}, {GLFW_KEY_BACKSPACE}},                          "Delete selected atoms and their H (Edit)" },
        { A::DeleteAtomsOnly, editing, V, false, {{GLFW_KEY_DELETE, H}, {GLFW_KEY_BACKSPACE, H}},                           "Delete selected atoms only (Edit)" },
        { A::AddHydrogens,    editing, M, false, {{GLFW_KEY_H, C}},                                            "Add hydrogens to selection or all atoms (Edit)" },
        { A::Undo,            editing, M, true,  {{GLFW_KEY_Z, C}},                                                                        "Undo geometry edit" },
        { A::Redo,            editing, M, true,  {{GLFW_KEY_Y, C}, {GLFW_KEY_Z, C | H}},                                                   "Redo geometry edit" },
        { A::Escape,          editing, G, false, {{GLFW_KEY_ESCAPE}},                             "Cancel drag, close panel, deselect, drop element, exit Edit" },

        { A::NextStyle,      display, V, false, {{GLFW_KEY_TAB}},                          "Next view style" },
        { A::PreviousStyle,  display, V, false, {{GLFW_KEY_TAB, H}},                   "Previous view style" },
        { A::CycleBondStyle, display, V, false, {{GLFW_KEY_K}},                           "Cycle bond style" },
        { A::GradientBonds,  display, V, false, {{GLFW_KEY_G}},                             "Gradient bonds" },
        { A::Background,     display, V, false, {{GLFW_KEY_B}},                    "Dark / Light background" },
        { A::Hud,            display, V, false, {{GLFW_KEY_H}},                               "Viewport HUD" },
        { A::Labels,         display, V, false, {{GLFW_KEY_L}},                                "Atom labels" },
        { A::Measurements,   display, V, false, {{GLFW_KEY_M}},                            "3D measurements" },
        { A::Orbital,        display, V, false, {{GLFW_KEY_O}},                         "Orbital isosurface" },
        { A::PreviousField,  display, V, false, {{GLFW_KEY_LEFT_BRACKET}},  "Previous volumetric cube field" },
        { A::NextField,      display, V, false, {{GLFW_KEY_RIGHT_BRACKET}},     "Next volumetric cube field" },
        { A::Help,           display, G, false, {{GLFW_KEY_F1}},                "Keyboard & mouse shortcuts" },
        { A::Controls,       display, G, false, {{GLFW_KEY_F2}},                            "Controls panel" },
        { A::Fps,            display, G, false, {{GLFW_KEY_F6}},                               "FPS counter" },

        { A::Calculation,       calc, G, false, {{GLFW_KEY_F3}},                   "Calculation setup" },
        { A::CalculationOutput, calc, G, false, {{GLFW_KEY_F4}},                  "Calculation output" },
        { A::RunCalculation,    calc, M, false, {{GLFW_KEY_F5}, {GLFW_KEY_R, C}},    "Run calculation" },

        { A::PlayPause,    traj, V, false, {{GLFW_KEY_SPACE}},                                 "Play / Pause" },
        { A::StepBackward, traj, V, true,  {{GLFW_KEY_LEFT}},   "Previous frame (Edit: nudge selection left)" },
        { A::StepForward,  traj, V, true,  {{GLFW_KEY_RIGHT}},     "Next frame (Edit: nudge selection right)" },
        { A::Faster,       traj, V, true,  {{GLFW_KEY_UP}},      "Faster playback (Edit: nudge selection up)" },
        { A::Slower,       traj, V, true,  {{GLFW_KEY_DOWN}},  "Slower playback (Edit: nudge selection down)" },
        { A::FirstFrame,   traj, V, false, {{GLFW_KEY_HOME}},                                   "First frame" },
        { A::LastFrame,    traj, V, false, {{GLFW_KEY_END}},                                     "Last frame" },

        { A::OpenFile,         files, M, false, {{GLFW_KEY_O, C}},             "Open file" },
        { A::SaveGeometry,     files, M, false, {{GLFW_KEY_S, C}},         "Save geometry" },
        { A::SaveTrajectory,   files, M, false, {{GLFW_KEY_S, C | H}},   "Save trajectory" },
        { A::ScreenshotDialog, files, M, false, {{GLFW_KEY_S, H}},     "Screenshot dialog" },
        { A::QuickScreenshot,  files, M, false, {{GLFW_KEY_F12}},              "Quick PNG" },
        { A::Fullscreen,       files, G, false, {{GLFW_KEY_F11}},             "Fullscreen" },
        { A::Quit,             files, M, false, {{GLFW_KEY_Q, C}},                  "Quit" },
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

            runShortcut(spec.action, state, repeat); return true;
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

/// Applies a matched shortcut to the viewer state.
static void runShortcut(Action action, ViewerState& s, bool r) {
    switch (action) {
        case Action::ResetCamera:       s.resetCamera();                                           return;
        case Action::FitCamera:         s.fitCamera();                                             return;
        case Action::FocusSelection:    s.focusSelection();                                        return;
        case Action::ViewXY:            if (!s.setSelectedBondOrder(1)) s.camera.setViewPreset(0); return;
        case Action::ViewXZ:            if (!s.setSelectedBondOrder(2)) s.camera.setViewPreset(1); return;
        case Action::ViewYZ:            if (!s.setSelectedBondOrder(3)) s.camera.setViewPreset(2); return;
        case Action::ToggleProjection:  s.camera.toggleProjection();                               return;
        case Action::ToggleTurntable:   toggleTurntable(s);                                        return;
        case Action::ZoomIn:            s.camera.zoom( 1.0f);                                      return;
        case Action::ZoomOut:           s.camera.zoom(-1.0f);                                      return;

        case Action::ToggleEdit:        s.add_mode = !s.add_mode;  return;
        case Action::SelectAll:         s.selectAllAtoms();        return;
        case Action::DeleteSelection:   deleteSelection(s, true);  return;
        case Action::DeleteAtomsOnly:   deleteSelection(s, false); return;
        case Action::AddHydrogens:      addHydrogens(s);           return;
        case Action::Undo:              s.undo();                  return;
        case Action::Redo:              s.redo();                  return;
        case Action::Escape:            escape(s);                 return;

        case Action::NextStyle:         s.cycleViewStyle( 1);                             return;
        case Action::PreviousStyle:     s.cycleViewStyle(-1);                             return;
        case Action::CycleBondStyle:    s.cycleBondStyle();                               return;
        case Action::GradientBonds:     s.bonds.gradient = !s.bonds.gradient;             return;
        case Action::Background:        s.toggleBackground();                             return;
        case Action::Hud:               s.gui.show_hud = !s.gui.show_hud;                 return;
        case Action::Labels:            s.show_atom_labels = !s.show_atom_labels;         return;
        case Action::Measurements:      s.show_measurements_3d = !s.show_measurements_3d; return;
        case Action::Orbital:           s.show_orbital = !s.show_orbital;                 return;
        case Action::PreviousField:     s.stepCubeField(-1);                              return;
        case Action::NextField:         s.stepCubeField( 1);                              return;
        case Action::Controls:          s.gui.show_controls = !s.gui.show_controls;       return;
        case Action::Fps:               s.gui.show_fps = !s.gui.show_fps;                 return;
        case Action::Help:              s.gui.show_help = !s.gui.show_help;               return;

        case Action::Calculation:       s.gui.calc.show_settings = !s.gui.calc.show_settings; return;
        case Action::CalculationOutput: s.gui.calc.show_output   = !s.gui.calc.show_output;   return;
        case Action::RunCalculation:    s.gui.calc.run(s);                                    return;

        case Action::PlayPause:         s.trajectory.togglePause();                    return;
        case Action::StepBackward:      stepOrNudgeHorizontal(s, -1, r);               return;
        case Action::StepForward:       stepOrNudgeHorizontal(s,  1, r);               return;
        case Action::Faster:            speedOrNudgeVertical(s, 0.80f,  1.0f, r);      return;
        case Action::Slower:            speedOrNudgeVertical(s, 1.25f, -1.0f, r);      return;
        case Action::FirstFrame:        jumpToFrame(s, 0);                             return;
        case Action::LastFrame:         jumpToFrame(s, s.trajectory.frameCount() - 1); return;

        case Action::OpenFile:          s.gui.toggleDialog(FileDialogKind::OpenGeometry, s);   return;
        case Action::SaveGeometry:      s.gui.toggleDialog(FileDialogKind::SaveGeometry, s);   return;
        case Action::SaveTrajectory:    s.gui.toggleDialog(FileDialogKind::SaveTrajectory, s); return;
        case Action::ScreenshotDialog:  s.gui.toggleDialog(FileDialogKind::Screenshot, s);     return;
        case Action::QuickScreenshot:   s.triggerQuickScreenshot();                            return;
        case Action::Fullscreen:        s.toggleFullscreen();                                  return;
        case Action::Quit:              glfwSetWindowShouldClose(s.window, GLFW_TRUE);         return;
    }
}
