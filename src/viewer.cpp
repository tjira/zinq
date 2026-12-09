#include "viewer.h"
#include "viewer_math.hpp"
#include "viewer_render.hpp"
#include "viewer_shortcuts.hpp"
#include "viewer_state.hpp"
#include "viewer_trajectory.hpp"

#include <glad/gl.h>

#define GLFW_INCLUDE_NONE

#include <GLFW/glfw3.h>

#define STB_IMAGE_WRITE_IMPLEMENTATION

#include <stb_image_write.h>

#include <imgui.h>

#include <algorithm>
#include <cstdlib>
#include <ctime>
#include <exception>
#include <iostream>
#include <string>

/// Manages GLFW window and context lifecycle with automated resource reclamation.
struct WindowContext {
    GLFWwindow* window = nullptr;
    bool glfw_ready    =   false;

    /// Releases GLFW window resources and shuts down the GLFW subsystem.
    ~WindowContext() { reset(); }

    /// Destroys any active GLFW window and terminates the GLFW subsystem.
    void reset() {
        if (window) {
            glfwSetWindowUserPointer(window, nullptr); glfwDestroyWindow(window); window = nullptr;
        }

        if (glfw_ready) {
            glfwTerminate(); glfw_ready = false;
        }
    }
};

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

/// Handles mouse button press and release events for camera interaction and atom selection.
static void mouseButtonCallback(GLFWwindow* window, int button, int action, int mods) {
    auto* state = static_cast<ViewerState*>(glfwGetWindowUserPointer(window));

    if (!state) return;

    if (action == GLFW_RELEASE) {
        if (button == GLFW_MOUSE_BUTTON_LEFT) {
            bool did_move_atoms = state->mouse.drag_moved, had_press = state->mouse.press_valid, boxing = state->mouse.box_selecting;

            state->mouse.press_valid = false;

            state->mouse.dragging_left  = false;
            state->mouse.dragging_atoms = false;
            state->mouse.drag_moved     = false;
            state->mouse.box_selecting  = false;

            double rx = 0, ry = 0;

            glfwGetCursorPos(window, &rx, &ry);

            float fx = static_cast<float>(rx), fy = static_cast<float>(ry);

            float dx = fx - state->mouse.press_x, dy = fy - state->mouse.press_y;

            bool moved = exceedsDragThreshold(dx, dy);

            if (boxing && moved) {
                state->boxSelect(state->mouse.press_x, state->mouse.press_y, fx, fy, (mods & GLFW_MOD_SHIFT) != 0);
            }

            if (did_move_atoms) state->endAtomDrag();

            bool gui_free = !state->gui.isVisible(state) || !state->gui.wantsCaptureMouse();

            if (!boxing && had_press && !did_move_atoms && !moved && gui_free) handleViewportClick(state, fx, fy, mods);
        }

        if (button == GLFW_MOUSE_BUTTON_RIGHT) state->mouse.dragging_right = false;

        if (button == GLFW_MOUSE_BUTTON_MIDDLE) state->mouse.dragging_middle = false;

        return;
    }

    if (state->gui.isVisible(state) && state->gui.wantsCaptureMouse()) return;

    double x = 0, y = 0;

    glfwGetCursorPos(window, &x, &y);

    state->mouse.last_x  = static_cast<float>(x);
    state->mouse.last_y  = static_cast<float>(y);
    state->mouse.press_x = static_cast<float>(x);
    state->mouse.press_y = static_cast<float>(y);

    if (button == GLFW_MOUSE_BUTTON_LEFT) state->mouse.press_valid = true;

    if (button == GLFW_MOUSE_BUTTON_LEFT && (mods & GLFW_MOD_CONTROL) != 0) {
        state->mouse.box_selecting = true; return;
    }

    if (button == GLFW_MOUSE_BUTTON_LEFT) {
        const Geometry* geom = state->trajectory.currentGeometry();

        if (state->add_mode && (mods & GLFW_MOD_SHIFT) == 0) {
            int picked = state->pickAtom(static_cast<float>(x), static_cast<float>(y));

            if (geom && picked >= 0 && picked < static_cast<int>(geom->getAtoms().size())) {
                vec3 plane_point  = geom->getAtoms()[picked].position, plane_normal = state->camera.getForward(), hit;

                if (state->castRay(static_cast<float>(x), static_cast<float>(y)).intersectPlane(plane_point, plane_normal, hit)) {
                    state->mouse.dragging_atoms    =         true;
                    state->mouse.drag_moved        =        false;
                    state->mouse.drag_fragment     = (mods & GLFW_MOD_ALT) != 0;
                    state->mouse.drag_pick         =       picked;
                    state->mouse.drag_plane_point  =  plane_point;
                    state->mouse.drag_plane_normal = plane_normal;
                    state->mouse.drag_last_hit     =          hit;

                    return;
                }
            }
        }

        state->mouse.orbit_pivot = state->getOrbitPivot();

        state->mouse.dragging_left = true; state->mouse.drag_pan = (mods & GLFW_MOD_SHIFT) != 0;
    }

    else if (button == GLFW_MOUSE_BUTTON_RIGHT || button == GLFW_MOUSE_BUTTON_MIDDLE) {
        state->mouse.dragging_right  = state->mouse.dragging_right  || button ==  GLFW_MOUSE_BUTTON_RIGHT;
        state->mouse.dragging_middle = state->mouse.dragging_middle || button == GLFW_MOUSE_BUTTON_MIDDLE;

        state->mouse.drag_roll = (mods & GLFW_MOD_SHIFT) != 0; state->mouse.orbit_pivot = state->getOrbitPivot();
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

    bool any_dragging = state->mouse.dragging_left || state->mouse.dragging_right || state->mouse.dragging_middle || state->mouse.dragging_atoms;

    if (state->gui.isVisible(state) && state->gui.wantsCaptureMouse() && !any_dragging && !state->mouse.box_selecting) {
        return;
    }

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

    if (!state || (state->gui.isVisible(state) && state->gui.wantsCaptureMouse())) return;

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

    if (dispatchShortcut(*state, key, mods, repeat, KeyScope::Global) || state->gui.wantsTextInput(state)) return;

    bool letter = key >= GLFW_KEY_A && key <= GLFW_KEY_Z, plain = (mods & (GLFW_MOD_CONTROL | GLFW_MOD_ALT)) == 0;

    if (state->add_mode && letter && plain && !repeat && !state->gui.wantsCaptureKeyboard(state)) {
        const char* name = glfwGetKeyName(key, scancode);

        bool ascii = name && name[0] != '\0' && name[1] == '\0' && std::isalpha(static_cast<unsigned char>(name[0]));

        if (state->typeElementKey(ascii ? name[0] : static_cast<char>('a' + (key - GLFW_KEY_A)), (mods & GLFW_MOD_SHIFT) != 0)) return;
    }

    if (dispatchShortcut(*state, key, mods, repeat, KeyScope::Command) || state->gui.wantsCaptureKeyboard(state)) return;

    dispatchShortcut(*state, key, mods, repeat, KeyScope::Viewport);
}

/// Captures active OpenGL framebuffer raster pixels and encodes uncompressed RGBA image data to a PNG file.
static bool saveScreenshot(const std::string& filepath, int width, int height, bool transparent) {
    if (width <= 0 || height <= 0) return false;

    std::vector<unsigned char> pixels(static_cast<size_t>(width) * static_cast<size_t>(height) * 4);

    glPixelStorei(GL_PACK_ALIGNMENT, 1);

    glReadPixels(0, 0, width, height, GL_RGBA, GL_UNSIGNED_BYTE, pixels.data());

    for (size_t i = 0; i < pixels.size(); i += 4) {
        if (!transparent) {
            pixels[i + 3] = 255;
        }

        else if (pixels[i + 3] == 0) {
            pixels[i] = 0; pixels[i + 1] = 0; pixels[i + 2] = 0;
        }
    }

    stbi_flip_vertically_on_write(1);

    int stride = width * 4;

    if (!stbi_write_png(filepath.c_str(), width, height, 4, pixels.data(), stride)) {
        std::cerr << "\nFAILED TO WRITE SCREENSHOT TO '" << filepath << "' IMAGE FILE" << std::endl;

        return false;
    }

    return true;
}

/// Renders the scene into a supersampled offscreen framebuffer and exports a PNG image, returning the viewer error or an empty string.
static std::string captureScaledScreenshot(Renderer& renderer, const ViewerState& state) {
    int target_w = 0, target_h = 0; SceneTarget target; state.screenshotSize(target_w, target_h);

    const bool drawn = renderer.drawOffscreen(state, target, target_w, target_h);

    const bool saved = drawn && saveScreenshot(state.pending_screenshot_path, target_w, target_h, state.background.transparent);

    glBindFramebuffer(GL_FRAMEBUFFER, 0); glViewport(0, 0, state.width, state.height);

    const std::string size = std::to_string(target_w) + " x " + std::to_string(target_h);

    if (!drawn) return "The screenshot of " + size + " px does not fit into the graphics memory, so a lower 'Screenshot Scale' is needed.";

    return saved ? "" : "The screenshot '" + state.pending_screenshot_path + "' could not be written to disk.";
}

/// Variable for GLFW error string.
static std::string g_glfw_error;

/// Captures GLFW backend errors so context initialization failures can be diagnosed clearly.
static void glfwErrorCallback(int, const char* description) {
    if (description) g_glfw_error = description;
}

/// Attempts to create a GLFW window with an OpenGL 3.3 core context and load OpenGL function pointers.
static bool tryOpenContext(WindowContext& ctx, const ViewerState& state, int api, bool exact_bits) {
    const int bits = exact_bits ? 8 : GLFW_DONT_CARE;

    glfwDefaultWindowHints();

    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);

    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);

    glfwWindowHint(GLFW_CONTEXT_CREATION_API, api);

    glfwWindowHint(GLFW_SAMPLES, 0);

    glfwWindowHint(GLFW_ALPHA_BITS, bits);

    glfwWindowHint(GLFW_STENCIL_BITS, bits);

#ifdef __APPLE__
    glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GL_TRUE);
#endif

    ctx.window = glfwCreateWindow(state.width, state.height, "Zinq Viewer", nullptr, nullptr);

    if (!ctx.window) return false;

    glfwMakeContextCurrent(ctx.window);

    if (gladLoadGL(reinterpret_cast<GLADloadfunc>(glfwGetProcAddress))) return true;

    glfwDestroyWindow(ctx.window); ctx.window = nullptr;

    return false;
}

/// Opens an OpenGL 3.3 core window, falling back across relaxed alpha and stencil bits, EGL, and software X11 configurations.
static bool openContextWithFallbacks(WindowContext& ctx, const ViewerState& state) {
    if (tryOpenContext(ctx, state, GLFW_NATIVE_CONTEXT_API, true))  return true;
    if (tryOpenContext(ctx, state, GLFW_NATIVE_CONTEXT_API, false)) return true;

#if !defined(_WIN32) && !defined(__APPLE__)
    if (tryOpenContext(ctx, state, GLFW_EGL_CONTEXT_API, false)) return true;

    const char* display = std::getenv("DISPLAY");

    if (!display || display[0] == '\0') return false;

    ctx.reset();

    unsetenv("LIBGL_ALWAYS_INDIRECT");

    setenv("LIBGL_ALWAYS_SOFTWARE", "1", 1); setenv("LIBGL_DRI3_DISABLE", "1", 1); setenv("__GLX_VENDOR_LIBRARY_NAME", "mesa", 1);

    if (!glfwInit()) return false;

    ctx.glfw_ready = true;

    return tryOpenContext(ctx, state, GLFW_NATIVE_CONTEXT_API, false) || tryOpenContext(ctx, state, GLFW_EGL_CONTEXT_API, false);
#endif

#if defined(_WIN32) || defined(__APPLE__)
    return false;
#endif
}

/// Opens the GLFW window, runs the render loop, and returns false on any initialization failure.
static bool runViewer(const char *filename, const ViewerHost *host) {
    WindowContext ctx;
    ViewerState state;

    state.host = host;

    if (filename && filename[0] != '\0' && !state.loadFile(filename)) {
        std::cerr << "\nFAILED TO LOAD INPUT FILE '" << filename << "' FOR VIEWER" << std::endl;

        return false;
    }

    g_glfw_error.clear(); glfwSetErrorCallback(glfwErrorCallback);

    if (!glfwInit()) {
        std::cerr << "\nGLFW INITIALIZATION FAILED WITH '" << g_glfw_error << "' ERROR" << std::endl;

        return false;
    }

    ctx.glfw_ready = true;

    if (!openContextWithFallbacks(ctx, state)) {
        std::cerr << "\nOPENGL CONTEXT CREATION FAILED WITH '" << g_glfw_error << "' ERROR" << std::endl;

        return false;
    }

    state.window = ctx.window;

    glEnable(GL_DEPTH_TEST); glEnable(GL_CULL_FACE); glfwSwapInterval(1);

    glfwGetFramebufferSize(ctx.window, &state.width, &state.height);

    GLint max_texture = 0, max_renderbuffer = 0;

    glGetIntegerv(GL_MAX_TEXTURE_SIZE, &max_texture); glGetIntegerv(GL_MAX_RENDERBUFFER_SIZE, &max_renderbuffer);

    if (max_texture > 0 && max_renderbuffer > 0) state.max_image_size = std::min(max_texture, max_renderbuffer);

    glfwGetWindowSize(ctx.window, &state.win_width, &state.win_height);

    glViewport(0, 0, state.width, state.height);

    glfwSetWindowUserPointer(ctx.window, &state);

    glfwSetMouseButtonCallback(ctx.window, mouseButtonCallback);

    glfwSetCursorPosCallback(ctx.window, cursorPosCallback);

    glfwSetScrollCallback(ctx.window, scrollCallback);

    glfwSetFramebufferSizeCallback(ctx.window, resizeCallback);

    glfwSetWindowSizeCallback(ctx.window, windowSizeCallback);

    glfwSetDropCallback(ctx.window, dropCallback);

    glfwSetKeyCallback(ctx.window, keyCallback);

    if (!state.gui.init(ctx.window)) {
        std::cerr << "\nIMGUI INITIALIZATION FAILED FOR VIEWER" << std::endl;

        return false;
    }

    Renderer renderer(state.sphere_subdivisions, state.cylinder_sectors, state.geometry != AtomGeometry::FlatMesh);

    if (!renderer.isValid()) return false;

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

        state.trajectory.advancePlayback(); state.syncCubeFrame(); state.gui.calc.poll(state); state.updatePreview();

        renderer.drawWindow(state);

        if (!state.pending_screenshot_path.empty()) {
            const std::string error = captureScaledScreenshot(renderer, state);

            if (error.empty()) state.gui.notify("The screenshot '" + ViewerState::baseName(state.pending_screenshot_path) + "' was saved.");

            else state.last_error = error;

            state.pending_screenshot_path.clear();
        }

        if (state.gui.isVisible(&state)) {
            state.gui.newFrame(); state.gui.render(state, fps_smooth); state.gui.draw();
        }

        state.updateTitle(ctx.window);

        glfwSwapBuffers(ctx.window); glfwPollEvents();
    }

    return true;
}

extern "C" {
    /// Opens an interactive OpenGL viewport rendering the molecular system or trajectory at the given file path.
    bool viewer_open_window(const char *filename, const ViewerHost *host) {
        try {
            return runViewer(filename, host);
        }

        catch (const std::exception& err) {
            std::cerr << "\nVIEWER FAILED WITH '" << err.what() << "' EXCEPTION" << std::endl;
        }

        catch (...) {
            std::cerr << "\nVIEWER FAILED WITH AN UNKNOWN EXCEPTION" << std::endl;
        }

        return false;
    }
}
