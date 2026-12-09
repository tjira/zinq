/// Single keyboard shortcut table of the molecular viewer that drives key dispatch, the help window, and menu shortcut labels.
#pragma once

#include <vector>

struct ViewerState;

/// Restricts when a binding fires: always, unless an ImGui text field is active, or only when ImGui does not own the keyboard.
enum class KeyScope {
    Global,
    Command,
    Viewport
};

/// Enumerates every keyboard-triggered viewer action so menus and tooltips can query their key labels.
enum class Action {
    ResetCamera, FitCamera, FocusSelection, ViewXY, ViewXZ, ViewYZ, ToggleProjection, ToggleTurntable, ZoomIn, ZoomOut,
    ToggleEdit, SelectAll, InvertSelection, SelectFragments, DeleteSelection, DeleteAtomsOnly, AddHydrogens, CleanUp, Undo, Redo, Escape,
    NextStyle, PreviousStyle, CycleBondStyle, GradientBonds, Background, Hud, Labels, Measurements, Orbital, PreviousField, NextField,
    Controls, Fps, Help, Calculation, CalculationOutput, RunCalculation, StopCalculation, OptimizeGeometry,
    PlayPause, StepBackward, StepForward, Faster, Slower, FirstFrame, LastFrame,
    OpenFile, CloseMolecule, SearchPubChem, RandomPubChem, CopyXyz, PasteXyz,
    SaveGeometry, SaveTrajectory, ScreenshotDialog, QuickScreenshot, Fullscreen, Quit
};

/// A GLFW key code with the exact Ctrl, Shift, Alt, and Super modifier mask that must be held.
struct KeyChord {
    int key = 0; int mods = 0;
};

/// Describes a viewer shortcut's input scope, key chords, and help text.
struct ShortcutSpec {
    Action action; const char* group; KeyScope scope; bool repeat; KeyChord chords[3];

    const char* description; const char* label = nullptr;
};

/// Returns the ordered shortcut table shared by key dispatch and the help window.
const std::vector<ShortcutSpec>& shortcuts();

/// Executes the action bound to a key and modifier mask within the given focus scope, returning whether the key was consumed.
bool dispatchShortcut(ViewerState& state, int key, int mods, bool repeat, KeyScope scope);

/// Returns the human-readable key label of an action, e.g. "Ctrl+Y / Ctrl+Shift+Z", built from its bound chords.
const char* shortcutLabel(Action action);
