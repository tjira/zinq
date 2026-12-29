/// Runs the window and event loop of the molecular viewer and routes the mouse, keyboard, and dropped files to its state.
#include "viewer.h"
#include "viewer_image.hpp"
#include "viewer_math.hpp"
#include "viewer_render.hpp"
#include "viewer_shortcuts.hpp"
#include "viewer_state.hpp"
#include "viewer_trajectory.hpp"
#include "viewer_window.hpp"

#include <glad/gl.h>

#include <GLFW/glfw3.h>

#include <imgui.h>

#include <algorithm>
#include <iostream>
#include <string>

/// Checks whether the cursor travelled beyond the ImGui drag threshold between two screen positions.
static bool exceedsDragThreshold(float dx, float dy) {
    const float threshold = ImGui::GetIO().MouseDragThreshold;

    return dx * dx + dy * dy >= threshold * threshold;
}

/// Applies a completed left click: double-click focusing, Shift multi-selection, deselection or atom placement in edit mode, or selection.
static void handleViewportClick(ViewerState* state, float x, float y, int mods) {
    int picked = state->pickAtom(x, y); bool shift = (mods & GLFW_MOD_SHIFT) != 0; const ImGuiIO& io = ImGui::GetIO();

    float cdx = x - state->mouse.last_click_x, cdy = y - state->mouse.last_click_y;

    bool near = cdx * cdx + cdy * cdy < io.MouseDoubleClickMaxDist * io.MouseDoubleClickMaxDist;

    bool repeat = glfwGetTime() - state->mouse.last_click_time < io.MouseDoubleClickTime && near;

    bool double_click = repeat && !shift && !state->isPlacing();

    state->mouse.last_click_time = double_click ? -1.0 : glfwGetTime(); state->mouse.last_click_x = x; state->mouse.last_click_y = y;

    if (double_click) {
        if (picked < 0) {
            state->fitCamera(); return;
        }

        state->selected_atoms = { picked }; state->focusSelection(); return;
    }

    if (shift) {
        if (picked >= 0) state->toggleAtomSelection(picked);
    }

    else if (state->isPlacing()) {
        if (picked < 0 && !state->selected_atoms.empty()) state->clearSelection();

        else {
            state->addAtomAtCursor(x, y, (mods & GLFW_MOD_ALT) != 0);
        }
    }

    else if (picked >= 0) {
        bool only_this = state->selected_atoms.size() == 1 && state->selected_atoms[0] == picked;

        if (only_this) state->clearSelection();

        else {
            state->selected_atoms = { picked };
        }
    }

    else {
        state->clearSelection();
    }
}

/// Finishes an atom drag, a box selection, or a click when the left button is released.
static void releaseLeftButton(ViewerState* state, float x, float y, int mods) {
    MouseState& mouse = state->mouse; const bool moved = exceedsDragThreshold(x - mouse.press_x, y - mouse.press_y);

    const bool clicked = mouse.press_valid && !mouse.box_selecting && !mouse.drag_moved && !moved;

    if (mouse.box_selecting && moved) state->boxSelect(mouse.press_x, mouse.press_y, x, y, (mods & GLFW_MOD_SHIFT) != 0);

    if (mouse.drag_moved) state->endAtomDrag();

    mouse.press_valid    = false;
    mouse.dragging_left  = false;
    mouse.dragging_atoms = false;
    mouse.drag_moved     = false;
    mouse.box_selecting  = false;

    if (clicked && !state->gui.wantsCaptureMouse()) handleViewportClick(state, x, y, mods);
}

/// Prepares dragging the atom under the cursor in the plane parallel to the screen, returning false when there is none.
static bool pressAtom(ViewerState* state, float x, float y, bool fragment) {
    const Geometry* geom = state->trajectory.currentGeometry(); const int picked = state->pickAtom(x, y); MouseState& mouse = state->mouse;

    if (!geom || picked < 0) return false;

    const vec3 point = geom->getAtoms()[picked].position, normal = state->camera.getForward();

    if (!state->castRay(x, y).intersectPlane(point, normal, mouse.drag_last_hit)) return false;

    mouse.dragging_atoms = true; mouse.drag_moved = false; mouse.drag_fragment = fragment; mouse.drag_pick = picked;

    mouse.drag_plane_point = point; mouse.drag_plane_normal = normal;

    return true;
}

/// Starts a box selection, an atom drag in edit mode, or a camera orbit or pan when the left button is pressed.
static void pressLeftButton(ViewerState* state, float x, float y, int mods) {
    MouseState& mouse = state->mouse; const bool shift = (mods & GLFW_MOD_SHIFT) != 0;

    mouse.press_valid = true;

    if ((mods & GLFW_MOD_CONTROL) != 0) {
        mouse.box_selecting = true; return;
    }

    if (state->add_mode && !shift && pressAtom(state, x, y, (mods & GLFW_MOD_ALT) != 0)) return;

    mouse.orbit_pivot = state->getOrbitPivot(); mouse.dragging_left = true; mouse.drag_pan = shift;
}

/// Handles mouse button press and release events for camera interaction and atom selection.
static void mouseButtonCallback(GLFWwindow* window, int button, int action, int mods) {
    auto* state = static_cast<ViewerState*>(glfwGetWindowUserPointer(window)); double cursor_x = 0, cursor_y = 0;

    if (!state || (action == GLFW_PRESS && state->gui.wantsCaptureMouse())) return;

    glfwGetCursorPos(window, &cursor_x, &cursor_y); MouseState& mouse = state->mouse; const bool pressed = action == GLFW_PRESS;

    const float x = static_cast<float>(cursor_x), y = static_cast<float>(cursor_y);

    if (pressed) {
        mouse.last_x = mouse.press_x = x; mouse.last_y = mouse.press_y = y;
    }

    if (button == GLFW_MOUSE_BUTTON_LEFT) {
        if (pressed) pressLeftButton(state, x, y, mods); else releaseLeftButton(state, x, y, mods);
    }

    else if (button == GLFW_MOUSE_BUTTON_RIGHT || button == GLFW_MOUSE_BUTTON_MIDDLE) {
        (button == GLFW_MOUSE_BUTTON_RIGHT ? mouse.dragging_right : mouse.dragging_middle) = pressed;

        if (pressed) {
            mouse.drag_roll = (mods & GLFW_MOD_SHIFT) != 0; mouse.orbit_pivot = state->getOrbitPivot();
        }
    }
}

/// Handles mouse motion events to orbit or pan the camera.
static void cursorPosCallback(GLFWwindow* window, double xpos, double ypos) {
    auto* state = static_cast<ViewerState*>(glfwGetWindowUserPointer(window));

    if (!state) return;

    float fx = static_cast<float>(xpos);
    float fy = static_cast<float>(ypos);
    float dx = fx - state->mouse.last_x;
    float dy = fy - state->mouse.last_y;

    state->mouse.last_x = fx;
    state->mouse.last_y = fy;

    if (state->mouse.box_selecting) return;

    if (state->mouse.dragging_atoms) {
        if (!state->mouse.drag_moved) {
            float pdx = fx - state->mouse.press_x;
            float pdy = fy - state->mouse.press_y;

            if (!exceedsDragThreshold(pdx, pdy)) return;
        }

        vec3 hit_cur;

        if (state->castRay(fx, fy).intersectPlane(state->mouse.drag_plane_point, state->mouse.drag_plane_normal, hit_cur)) {
            if (!state->mouse.drag_moved) {
                state->mouse.drag_moved = true;

                state->beginAtomDrag();
            }

            state->moveAtomGroup(state->mouse.drag_group, hit_cur - state->mouse.drag_last_hit);

            state->mouse.drag_last_hit = hit_cur;
        }

        return;
    }

    float view_h = static_cast<float>(state->win_height);

    bool panning = state->mouse.dragging_right || (state->mouse.dragging_left && state->mouse.drag_pan);

    if (panning && state->mouse.drag_roll && !state->mouse.dragging_left) state->camera.roll(dx, view_h);

    else if (panning) {
        state->camera.pan(dx, dy, view_h);
    }

    else if (state->mouse.dragging_left || state->mouse.dragging_middle) {
        state->camera.orbit(dx, dy, state->mouse.orbit_pivot, view_h);
    }
}

/// Handles mouse wheel scroll events for cursor-anchored zoom, depth while dragging atoms, or Ctrl+Wheel internal-coordinate editing.
static void scrollCallback(GLFWwindow* window, double, double dy) {
    auto* state = static_cast<ViewerState*>(glfwGetWindowUserPointer(window));

    if (!state || state->gui.wantsCaptureMouse()) return;

    float delta = static_cast<float>(dy);

    bool ctrl = glfwGetKey(window, GLFW_KEY_LEFT_CONTROL) == GLFW_PRESS || glfwGetKey(window, GLFW_KEY_RIGHT_CONTROL) == GLFW_PRESS;

    if (state->mouse.dragging_atoms) {
        state->moveDragDepth(delta); return;
    }

    if (state->add_mode && ctrl) {
        state->adjustSelectedInternalCoord(delta); return;
    }

    double cx = 0, cy = 0;

    glfwGetCursorPos(window, &cx, &cy);

    state->zoomAtCursor(delta, static_cast<float>(cx), static_cast<float>(cy));
}

/// Adjusts the OpenGL viewport on window resize.
static void resizeCallback(GLFWwindow* window, int width, int height) {
    auto* state = static_cast<ViewerState*>(glfwGetWindowUserPointer(window));

    if (state && width > 0 && height > 0) {
        state->width  =  width;
        state->height = height;

        glViewport(0, 0, width, height);
    }
}

/// Tracks the window size in screen coordinates, which cursor positions and ImGui overlays are expressed in.
static void windowSizeCallback(GLFWwindow* window, int width, int height) {
    auto* state = static_cast<ViewerState*>(glfwGetWindowUserPointer(window));

    if (state && width > 0 && height > 0) {
        state->win_width  =  width;
        state->win_height = height;
    }
}

/// Handles OS file drag-and-drop events onto the viewport window to load XYZ or cube files.
static void dropCallback(GLFWwindow* window, int path_count, const char* paths[]) {
    auto* state = static_cast<ViewerState*>(glfwGetWindowUserPointer(window));

    if (!state || path_count <= 0 || !paths) return;

    for (int i = 0; i < path_count; ++i) {
        if (!paths[i]) continue;

        std::string path(paths[i]);

        if (ViewerState::hasExtension(path, ".xyz") || ViewerState::hasExtension(path, ".cube")) {
            if (state->loadFile(path)) {
                state->gui.closeDialog(); state->updateTitle(window);

                state->gui.notify("The file '" + ViewerState::baseName(path) + "' was opened.");
            }

            return;
        }
    }

    if (paths[0]) state->last_error = "The dropped file '" + std::string(paths[0]) + "' is not an XYZ or cube file.";
}

/// Routes key presses through the shortcut table by ImGui focus scope, typing element symbols in edit mode before viewport keys.
static void keyCallback(GLFWwindow* window, int key, int scancode, int action, int mods) {
    auto* state = static_cast<ViewerState*>(glfwGetWindowUserPointer(window));

    if (!state || (action != GLFW_PRESS && action != GLFW_REPEAT)) return;

    bool repeat = action == GLFW_REPEAT;

    if (dispatchShortcut(*state, key, mods, repeat, KeyScope::Global) || state->gui.wantsTextInput()) return;

    bool letter = key >= GLFW_KEY_A && key <= GLFW_KEY_Z, plain = (mods & (GLFW_MOD_CONTROL | GLFW_MOD_ALT)) == 0;

    if (state->add_mode && letter && plain && !repeat && !state->gui.wantsCaptureKeyboard()) {
        const char* name = glfwGetKeyName(key, scancode);

        bool ascii = name && name[0] != '\0' && name[1] == '\0' && std::isalpha(static_cast<unsigned char>(name[0]));

        if (state->typeElementKey(ascii ? name[0] : static_cast<char>('a' + (key - GLFW_KEY_A)), (mods & GLFW_MOD_SHIFT) != 0)) return;
    }

    if (dispatchShortcut(*state, key, mods, repeat, KeyScope::Command) || state->gui.wantsCaptureKeyboard()) return;

    dispatchShortcut(*state, key, mods, repeat, KeyScope::Viewport);
}

/// Renders the scene into a supersampled offscreen framebuffer and exports a PNG image, returning the viewer error or an empty string.
static std::string captureScaledScreenshot(Renderer& renderer, const ViewerState& state) {
    int target_w = 0, target_h = 0; SceneTarget target; state.screenshotSize(target_w, target_h);

    const bool drawn = renderer.drawOffscreen(state, target, target_w, target_h);

    const bool saved = drawn && savePng(state.pending_screenshot_path, target_w, target_h, state.background.transparent);

    glBindFramebuffer(GL_FRAMEBUFFER, 0); glViewport(0, 0, state.width, state.height);

    const std::string size = std::to_string(target_w) + " x " + std::to_string(target_h);

    if (!drawn) return "The screenshot of " + size + " px does not fit into the graphics memory, so a lower 'Screenshot Scale' is needed.";

    return saved ? "" : "The screenshot '" + state.pending_screenshot_path + "' could not be written to disk.";
}

/// Connects the mouse, keyboard, resizing, and dropped files of a window to the state of the viewer.
static void connectWindow(GLFWwindow* window, ViewerState& state) {
    glfwSetWindowUserPointer(window, &state);

    glfwSetMouseButtonCallback    (window, mouseButtonCallback);
    glfwSetCursorPosCallback      (window, cursorPosCallback  );
    glfwSetScrollCallback         (window, scrollCallback     );
    glfwSetFramebufferSizeCallback(window, resizeCallback     );
    glfwSetWindowSizeCallback     (window, windowSizeCallback );
    glfwSetDropCallback           (window, dropCallback       );
    glfwSetKeyCallback            (window, keyCallback        );
}

/// Opens the GLFW window and saves the image of the view or runs the render loop, returning false on any failure.
static bool runViewer(const ViewerView& view, const ViewerHost *host) {
    WindowContext ctx;
    ViewerState state;

    state.host = host; const std::string view_error = state.applyView(view);

    if (!view_error.empty()) {
        std::cerr << "\n" << view_error << std::endl;

        return false;
    }

    if (!ctx.open(state.width, state.height, "Zinq Viewer", !view.write.image)) return false;

    state.window = ctx.window;

    glEnable(GL_DEPTH_TEST); glEnable(GL_CULL_FACE); glfwSwapInterval(1);

    GLint max_texture = 0, max_renderbuffer = 0;

    glGetIntegerv(GL_MAX_TEXTURE_SIZE, &max_texture); glGetIntegerv(GL_MAX_RENDERBUFFER_SIZE, &max_renderbuffer);

    if (max_texture > 0 && max_renderbuffer > 0) state.max_image_size = std::min(max_texture, max_renderbuffer);

    Renderer renderer(state.sphere_subdivisions, state.cylinder_sectors, state.geometry != AtomGeometry::FlatMesh);

    if (!renderer.isValid()) return false;

    if (view.write.image) {
        if (state.orbital_mesh_dirty) state.rebuildOrbitalMeshes();

        state.pending_screenshot_path = view.write.image;

        const std::string error = captureScaledScreenshot(renderer, state);

        if (!error.empty()) std::cerr << "\nIMAGE EXPORT FAILED WITH '" << error << "' ERROR" << std::endl;

        return error.empty();
    }

    glfwGetFramebufferSize(ctx.window, &state.width, &state.height); glfwGetWindowSize(ctx.window, &state.win_width, &state.win_height);

    glViewport(0, 0, state.width, state.height);

    connectWindow(ctx.window, state);

    if (!state.gui.init(ctx.window)) {
        std::cerr << "\nIMGUI INITIALIZATION FAILED FOR VIEWER" << std::endl;

        return false;
    }

    double prev_time = glfwGetTime(); float  fps_smooth = 60.0f;

    while (!glfwWindowShouldClose(ctx.window)) {
        double now = glfwGetTime(); float  dt  = static_cast<float>(now - prev_time);

        prev_time  = now;

        fps_smooth = fps_smooth + 0.1f * (1.0f / std::max(dt, 1e-6f) - fps_smooth);

        if (state.mesh_dirty) {
            renderer.rebuildMeshes(state.sphere_subdivisions, state.cylinder_sectors, state.geometry != AtomGeometry::FlatMesh);

            state.mesh_dirty = false;
        }

        if (state.orbital_mesh_dirty) state.rebuildOrbitalMeshes();

        state.trajectory.advancePlayback(); state.syncCube(); state.gui.calc.poll(state); state.updatePreview();

        renderer.drawWindow(state);

        if (!state.pending_screenshot_path.empty()) {
            const std::string error = captureScaledScreenshot(renderer, state);

            if (error.empty()) state.gui.notify("The screenshot '" + ViewerState::baseName(state.pending_screenshot_path) + "' was saved.");

            else state.last_error = error;

            state.pending_screenshot_path.clear();
        }

        state.gui.newFrame(); state.gui.render(state, fps_smooth); state.gui.draw();

        state.updateTitle(ctx.window);

        glfwSwapBuffers(ctx.window); glfwPollEvents();
    }

    return true;
}

extern "C" {
    /// Saves a molecular view when its image has a path, otherwise shows it in an interactive window until it is closed.
    bool viewer_open_window(const ViewerView *view, const ViewerHost *host) {
        return runGuarded("VIEWER", [&] { return runViewer(*view, host); });
    }
}
