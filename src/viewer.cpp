#include "viewer.h"
#include "viewer_math.hpp"
#include "viewer_mesh.hpp"
#include "viewer_shader.hpp"
#include "viewer_state.hpp"
#include "viewer_trajectory.hpp"

#include <glad/gl.h>

#define GLFW_INCLUDE_NONE

#include <GLFW/glfw3.h>

#define STB_IMAGE_WRITE_IMPLEMENTATION

#include <stb_image_write.h>

#include <algorithm>
#include <cstdlib>
#include <ctime>
#include <exception>
#include <iostream>
#include <limits>
#include <string>

static const std::string vertex_shader_src = R"(
#version 330 core

layout(location = 0) in vec3 i_position;
layout(location = 1) in vec3   i_normal;
layout(location = 2) in mat4    i_model;
layout(location = 6) in vec3  i_color_a;
layout(location = 7) in vec3  i_color_b;

uniform mat4  u_view;
uniform mat4  u_proj;

out vec3       v_position;
out vec3         v_normal;
flat out vec3   v_color_a;
flat out vec3   v_color_b;
out float        v_bond_t;
out float    v_view_depth;

void main() {
    vec4 world_pos = i_model * vec4(i_position, 1.0);

    vec4 view_pos  = u_view * world_pos;

    v_position = world_pos.xyz; v_normal = mat3(i_model) * i_normal;

    v_color_a = i_color_a;
    v_color_b = i_color_b;

    v_bond_t = clamp(i_position.y * 0.5 + 0.5, 0.0, 1.0); v_view_depth = -view_pos.z;

    gl_Position = u_proj * view_pos;
}
)";

static const std::string fragment_shader_src = R"(
#version 330 core

in vec3       v_position;
in vec3         v_normal;
flat in vec3   v_color_a;
flat in vec3   v_color_b;
in float        v_bond_t;
in float    v_view_depth;

uniform vec3          u_camera;
uniform vec3       u_light_dir;
uniform vec3          u_cam_up;
uniform float        u_ambient;
uniform float        u_diffuse;
uniform float       u_specular;
uniform float      u_shininess;
uniform float u_hemi_intensity;
uniform float  u_rim_intensity;
uniform float     u_bond_blend;
uniform float      u_fog_start;
uniform float        u_fog_end;
uniform float   u_fog_strength;
uniform vec3        u_bg_color;
uniform float          u_alpha;

out vec4 o_color;

vec3 toLinear(vec3 c) {
    return pow(max(c, vec3(0.0)), vec3(2.2));
}

vec3 toSrgb(vec3 c) {
    return pow(max(c, vec3(0.0)), vec3(1.0 / 2.2));
}

void main() {
    vec3 n = normalize(v_normal             );

    if (!gl_FrontFacing) n = -n;

    vec3 l = normalize(u_light_dir          );
    vec3 v = normalize(u_camera - v_position);
    vec3 h = normalize(l + v                );

    vec3 col_a = toLinear(v_color_a);
    vec3 col_b = toLinear(v_color_b);

    float half_w = clamp(u_bond_blend * 0.5, 0.0005, 0.5);

    float mix_t = smoothstep(0.5 - half_w, 0.5 + half_w, v_bond_t);

    vec3 base_color = mix(col_a, col_b, mix_t);

    vec3 up_dir = normalize(u_cam_up); vec3 right_dir = normalize(cross(up_dir, v));

    vec3 l_fill = normalize(-0.75 * right_dir - 0.20 * up_dir + 0.65 * v); float hemi_t = dot(n, up_dir) * 0.5 + 0.5;

    vec3 hemi_fill = mix(vec3(0.06, 0.08, 0.12), vec3(1.00, 0.99, 0.97), hemi_t);

    float diff = max(dot(n, l), 0.0); float fill_diff = max(dot(n, l_fill), 0.0);

    float spec = (diff > 0.0 && u_shininess > 0.0) ? pow(max(dot(n, h), 0.0), u_shininess) : 0.0;

    float rim  = pow(1.0 - max(dot(n, v), 0.0), 4.0) * (0.45 + 0.55 * hemi_t);

    vec3 ambient = u_ambient * mix(vec3(1.0), hemi_fill, u_hemi_intensity) * base_color;

    vec3 fill = (0.08 * hemi_fill + 0.12 * fill_diff * vec3(0.85, 0.92, 1.0)) * u_hemi_intensity * base_color;

    vec3 diffuse  = u_diffuse * diff * base_color;
    vec3 specular = u_specular * spec * vec3(1.0);

    vec3 rim_col  = u_rim_intensity * rim * mix(base_color, vec3(0.95, 0.97, 1.0), 0.18);

    vec3 color = ambient + fill + diffuse + specular + rim_col;

    if (u_fog_strength > 0.0) {
        float fog_t = clamp((v_view_depth - u_fog_start) / max(u_fog_end - u_fog_start, 1e-4), 0.0, 1.0) * u_fog_strength;

        color = mix(color, toLinear(u_bg_color), fog_t);
    }

    o_color = vec4(toSrgb(color), u_alpha);
}
)";

static const std::string outline_fragment_shader_src = R"(
#version 330 core

uniform vec3 u_outline_color;

out vec4 o_color;

void main() {
    o_color = vec4(u_outline_color, 1.0);
}
)";

static constexpr float kDragThresholdSq     = 25.0f;
static constexpr double kDoubleClickSeconds =  0.35;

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

/// Stores camera-projected view depth and instance transform data for individual atom selection outlines.
struct SelectedOutline {
    float depth = 0.0f; InstanceData mask; InstanceData outline;
};

/// Bundles compiled shaders and instanced primitive meshes for scene rendering passes.
struct RenderPipeline {
    const Mesh& sphere; const Mesh& cylinder; const Shader& shader; const Shader& outline_shader;
};

/// Manages multisampled and resolved OpenGL offscreen framebuffers for high-resolution rasterization.
struct OffscreenFramebuffer {
    unsigned int msaa_fbo      = 0;
    unsigned int msaa_color    = 0;
    unsigned int msaa_ds       = 0;
    unsigned int resolve_fbo   = 0;
    unsigned int resolve_color = 0;
    unsigned int resolve_ds    = 0;

    int width  = 0;
    int height = 0;

    /// Releases offscreen OpenGL framebuffer and renderbuffer handles upon destruction.
    ~OffscreenFramebuffer() { deinit(); }

    /// Allocates multisampled and resolved framebuffer attachments for the specified pixel dimensions.
    bool init(int target_w, int target_h) {
        deinit();

        if (target_w <= 0 || target_h <= 0) return false;

        width = target_w; height = target_h;

        glGenFramebuffers(1, &resolve_fbo); glBindFramebuffer(GL_FRAMEBUFFER, resolve_fbo);

        glGenRenderbuffers(1, &resolve_color); glBindRenderbuffer(GL_RENDERBUFFER, resolve_color);

        glRenderbufferStorage(GL_RENDERBUFFER, GL_RGBA8, width, height);

        glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_RENDERBUFFER, resolve_color);

        if (glCheckFramebufferStatus(GL_FRAMEBUFFER) != GL_FRAMEBUFFER_COMPLETE) {
            deinit(); glBindFramebuffer(GL_FRAMEBUFFER, 0); return false;
        }

        GLint max_samples = 0; glGetIntegerv(GL_MAX_SAMPLES, &max_samples);

        int samples = std::min(4, static_cast<int>(max_samples));

        if (samples > 1 && !initMultisample(samples)) releaseMultisample();

        if (msaa_fbo == 0) {
            glBindFramebuffer(GL_FRAMEBUFFER, resolve_fbo);

            glGenRenderbuffers(1, &resolve_ds); glBindRenderbuffer(GL_RENDERBUFFER, resolve_ds);

            glRenderbufferStorage(GL_RENDERBUFFER, GL_DEPTH24_STENCIL8, width, height);

            glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_DEPTH_STENCIL_ATTACHMENT, GL_RENDERBUFFER, resolve_ds);

            if (glCheckFramebufferStatus(GL_FRAMEBUFFER) != GL_FRAMEBUFFER_COMPLETE) {
                deinit(); glBindFramebuffer(GL_FRAMEBUFFER, 0); return false;
            }
        }

        glBindRenderbuffer(GL_RENDERBUFFER, 0); glBindFramebuffer(GL_FRAMEBUFFER, 0);

        return true;
    }

    /// Releases all allocated OpenGL framebuffer and renderbuffer objects.
    void deinit() {
        releaseMultisample();

        if (resolve_ds)    { glDeleteRenderbuffers(1, &resolve_ds);    resolve_ds    = 0; }
        if (resolve_color) { glDeleteRenderbuffers(1, &resolve_color); resolve_color = 0; }
        if (resolve_fbo)   { glDeleteFramebuffers(1, &resolve_fbo);    resolve_fbo   = 0; }

        width = 0; height = 0;
    }

    /// Binds the active draw framebuffer (multisampled when available, otherwise resolved).
    void bindDrawTarget() const {
        glBindFramebuffer(GL_FRAMEBUFFER, msaa_fbo ? msaa_fbo : resolve_fbo);
    }

    /// Resolves multisampled color data and binds the readable resolved framebuffer.
    void resolveToReadTarget() const {
        if (msaa_fbo != 0) {
            glBindFramebuffer(GL_READ_FRAMEBUFFER, msaa_fbo); glBindFramebuffer(GL_DRAW_FRAMEBUFFER, resolve_fbo);

            glBlitFramebuffer(0, 0, width, height, 0, 0, width, height, GL_COLOR_BUFFER_BIT, GL_NEAREST);
        }

        glBindFramebuffer(GL_READ_FRAMEBUFFER, resolve_fbo);
    }

private:
    /// Allocates multisampled color and depth-stencil attachments for anti-aliased offscreen capture.
    bool initMultisample(int samples) {
        glGenFramebuffers(1, &msaa_fbo); glBindFramebuffer(GL_FRAMEBUFFER, msaa_fbo);

        glGenRenderbuffers(1, &msaa_color); glBindRenderbuffer(GL_RENDERBUFFER, msaa_color);

        glRenderbufferStorageMultisample(GL_RENDERBUFFER, samples, GL_RGBA8, width, height);

        glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_RENDERBUFFER, msaa_color);

        glGenRenderbuffers(1, &msaa_ds); glBindRenderbuffer(GL_RENDERBUFFER, msaa_ds);

        glRenderbufferStorageMultisample(GL_RENDERBUFFER, samples, GL_DEPTH24_STENCIL8, width, height);

        glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_DEPTH_STENCIL_ATTACHMENT, GL_RENDERBUFFER, msaa_ds);

        return glCheckFramebufferStatus(GL_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE;
    }

    /// Releases multisampled framebuffer and renderbuffer handles.
    void releaseMultisample() {
        if (msaa_ds)    { glDeleteRenderbuffers(1, &msaa_ds);    msaa_ds    = 0; }
        if (msaa_color) { glDeleteRenderbuffers(1, &msaa_color); msaa_color = 0; }
        if (msaa_fbo)   { glDeleteFramebuffers(1, &msaa_fbo);    msaa_fbo   = 0; }
    }
};

/// Applies a completed left click: double-click focusing, Shift multi-selection, atom placement in edit mode, or single selection.
static void handleViewportClick(ViewerState* state, float x, float y, int mods) {
    int picked = state->pickAtom(x, y); bool shift = (mods & GLFW_MOD_SHIFT) != 0;

    float cdx = x - state->mouse.last_click_x, cdy = y - state->mouse.last_click_y;

    bool repeat = glfwGetTime() - state->mouse.last_click_time < kDoubleClickSeconds && cdx * cdx + cdy * cdy < kDragThresholdSq;

    bool double_click = repeat && !shift && (!state->add_mode || state->isAtomSelected(picked));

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

    else if (state->add_mode) {
        if (!state->isAtomSelected(picked)) state->addAtomAtCursor(x, y);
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

            bool moved = dx * dx + dy * dy >= kDragThresholdSq;

            if (boxing && moved) {
                state->boxSelect(state->mouse.press_x, state->mouse.press_y, fx, fy, (mods & GLFW_MOD_SHIFT) != 0);
            }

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

        state->mouse.dragging_left = true;
    }

    else if (button == GLFW_MOUSE_BUTTON_RIGHT || button == GLFW_MOUSE_BUTTON_MIDDLE) {
        state->mouse.dragging_right  = state->mouse.dragging_right  || button ==  GLFW_MOUSE_BUTTON_RIGHT;
        state->mouse.dragging_middle = state->mouse.dragging_middle || button == GLFW_MOUSE_BUTTON_MIDDLE;

        state->mouse.drag_roll = (mods & GLFW_MOD_SHIFT) != 0;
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

            if (pdx * pdx + pdy * pdy < kDragThresholdSq) return;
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

    if (state->mouse.dragging_right || state->mouse.dragging_middle) {
        if (state->mouse.drag_roll) state->camera.roll(dx);

        else {
            state->camera.pan(dx, dy);
        }
    }

    else if (state->mouse.dragging_left) {
        state->camera.orbit(dx, dy, state->mouse.orbit_pivot);
    }
}

/// Handles mouse wheel scroll events for cursor-anchored zoom, or Ctrl+Wheel internal-coordinate editing in edit mode.
static void scrollCallback(GLFWwindow* window, double, double dy) {
    auto* state = static_cast<ViewerState*>(glfwGetWindowUserPointer(window));

    if (!state || (state->gui.isVisible(state) && state->gui.wantsCaptureMouse())) return;

    float delta = static_cast<float>(dy);

    bool ctrl = glfwGetKey(window, GLFW_KEY_LEFT_CONTROL) == GLFW_PRESS || glfwGetKey(window, GLFW_KEY_RIGHT_CONTROL) == GLFW_PRESS;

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
                state->gui.closeDialog(); state->updateTitle(window); state->gui.notify("Opened " + ViewerState::baseName(path));
            }

            return;
        }
    }

    if (paths[0]) {
        state->last_error = "DROPPED FILE '" + std::string(paths[0]) + "' IS NOT AN XYZ OR CUBE FILE";

        std::cerr << state->last_error << std::endl;
    }
}

/// Handles keyboard input events for trajectory playback and rendering mode.
static void keyCallback(GLFWwindow* window, int key, int scancode, int action, int mods) {
    auto* state = static_cast<ViewerState*>(glfwGetWindowUserPointer(window));

    if (!state || (action != GLFW_PRESS && action != GLFW_REPEAT)) return;

    bool ctrl  = (mods & GLFW_MOD_CONTROL) != 0;
    bool shift = (mods & GLFW_MOD_SHIFT)   != 0;
    bool alt   = (mods & GLFW_MOD_ALT)     != 0;

    bool czcy = ctrl && (key == GLFW_KEY_Z || key == GLFW_KEY_Y);

    bool allow_repeat = key == GLFW_KEY_LEFT || key == GLFW_KEY_RIGHT || key == GLFW_KEY_UP || key == GLFW_KEY_DOWN || czcy;

    if (action == GLFW_REPEAT && !allow_repeat) return;

    if (key == GLFW_KEY_F1) {
        state->gui.show_controls = !state->gui.show_controls; return;
    }

    if (key == GLFW_KEY_F2) {
        state->gui.show_ptable = !state->gui.show_ptable; return;
    }

    if (key == GLFW_KEY_F3) {
        state->gui.show_fps = !state->gui.show_fps; return;
    }

    if (key == GLFW_KEY_F4) {
        state->gui.show_help = !state->gui.show_help; return;
    }

    if (key == GLFW_KEY_F11) {
        state->toggleFullscreen(); return;
    }

    if (key == GLFW_KEY_ESCAPE) {
        if (state->gui.isAnyDialogOpen()) {
            state->gui.closeDialog(); return;
        }

        if (state->gui.show_ptable) {
            state->gui.show_ptable = false; return;
        }

        if (state->gui.show_help) {
            state->gui.show_help = false; return;
        }

        if (state->element_prefix != 0) {
            state->element_prefix = 0; return;
        }

        if (state->add_mode) {
            state->add_mode = false; return;
        }

        state->clearSelection(); return;
    }

    if (state->gui.wantsTextInput(state)) return;

    bool letter = key >= GLFW_KEY_A && key <= GLFW_KEY_Z;

    if (state->add_mode && letter && !ctrl && !alt && !state->gui.wantsCaptureKeyboard(state)) {
        const char* name = glfwGetKeyName(key, scancode);

        bool ascii = name && name[0] != '\0' && name[1] == '\0' && std::isalpha(static_cast<unsigned char>(name[0]));

        if (state->typeElementKey(ascii ? name[0] : static_cast<char>('a' + (key - GLFW_KEY_A)), shift)) return;
    }

    if (key == GLFW_KEY_O && ctrl && !shift && !alt) {
        state->gui.toggleDialog(FileDialogKind::OpenGeometry); return;
    }

    if (key == GLFW_KEY_Z && ctrl && !alt) {
        if (shift) {
            state->redo();
        }

        else {
            state->undo();
        }

        return;
    }

    if (key == GLFW_KEY_Y && ctrl && !shift && !alt) {
        state->redo(); return;
    }

    if (key == GLFW_KEY_A && ctrl && !shift && !alt) {
        state->selectAllAtoms(); return;
    }

    if (key == GLFW_KEY_S && ctrl && !alt) {
        state->gui.toggleDialog(shift ? FileDialogKind::SaveTrajectory : FileDialogKind::SaveGeometry); return;
    }

    if (key == GLFW_KEY_S && !ctrl && shift && !alt) {
        state->gui.toggleDialog(FileDialogKind::Screenshot); return;
    }

    if (key == GLFW_KEY_Q && ctrl && !shift && !alt) {
        glfwSetWindowShouldClose(window, GLFW_TRUE); return;
    }

    if (key == GLFW_KEY_F12) {
        state->triggerQuickScreenshot(); return;
    }

    if (state->gui.wantsCaptureKeyboard(state) || ctrl || alt) return;

    switch (key) {
        case GLFW_KEY_SPACE:
            state->trajectory.togglePause(); break;
        case GLFW_KEY_LEFT:
            state->trajectory.stepFrame(-1); state->trajectory.setPaused(true); break;
        case GLFW_KEY_RIGHT:
            state->trajectory.stepFrame(1); state->trajectory.setPaused(true); break;
        case GLFW_KEY_HOME:
            state->trajectory.setFrame(0); state->trajectory.setPaused(true); break;
        case GLFW_KEY_END:
            state->trajectory.setFrame(state->trajectory.frameCount() - 1); state->trajectory.setPaused(true); break;
        case GLFW_KEY_UP:
            state->trajectory.adjustSpeed(0.8f); break;
        case GLFW_KEY_DOWN:
            state->trajectory.adjustSpeed(1.25f); break;
        case GLFW_KEY_R:
            state->resetCamera(); break;
        case GLFW_KEY_PERIOD:
            state->focusSelection(); break;
        case GLFW_KEY_F:
            state->fitCamera(); break;
        case GLFW_KEY_1:
            state->camera.setViewPreset(0); break;
        case GLFW_KEY_2:
            state->camera.setViewPreset(1); break;
        case GLFW_KEY_3:
            state->camera.setViewPreset(2); break;
        case GLFW_KEY_P:
            state->camera.toggleProjection(); break;
        case GLFW_KEY_B:
            state->toggleBackground(); break;
        case GLFW_KEY_E:
            state->add_mode = !state->add_mode; break;
        case GLFW_KEY_H:
            state->gui.show_hud = !state->gui.show_hud; break;
        case GLFW_KEY_G:
            state->gradient_bonds = !state->gradient_bonds; break;
        case GLFW_KEY_L:
            state->show_atom_labels = !state->show_atom_labels; break;
        case GLFW_KEY_M:
            state->show_measurements_3d = !state->show_measurements_3d; break;
        case GLFW_KEY_O:
            state->show_orbital = !state->show_orbital; break;
        case GLFW_KEY_LEFT_BRACKET:
            state->stepCubeField(-1); break;
        case GLFW_KEY_RIGHT_BRACKET:
            state->stepCubeField(1); break;
        case GLFW_KEY_TAB:
            state->style = static_cast<ViewStyle>((static_cast<int>(state->style) + (shift ? 3 : 1)) % 4);

            state->refreshAutomaticOrbitalIsovalue(); break;
        case GLFW_KEY_K:
            state->bond_style = static_cast<BondStyle>((static_cast<int>(state->bond_style) + 1) % 3);

            state->trajectory.rebind(state->bond_tolerance, state->bond_radius, state->bond_style); break;
        case GLFW_KEY_DELETE:
            if (state->add_mode) state->deleteSelectedAtoms();

            break;
        default:
            break;
    }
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

/// Uploads camera view, projection, and illumination uniforms to the shader for the given viewport dimensions.
static void setUniforms(const Shader& shader, const ViewerState& state, int view_w, int view_h) {
    shader.use();

    shader.set("u_view",        state.camera.getViewMatrix());
    shader.set("u_proj", state.getProjMatrix(view_w, view_h));
    shader.set("u_camera",             state.camera.getEye());

    vec3 f = state.camera.getForward();
    vec3 r =   state.camera.getRight();
    vec3 u =      state.camera.getUp();

    vec3 light_dir = normalize(-f + state.light_offset.x * r + state.light_offset.y * u + state.light_offset.z * (-f));

    shader.set("u_light_dir",      light_dir               );
    shader.set("u_cam_up",         u                       );
    shader.set("u_ambient",        state.ambient_intensity );
    shader.set("u_diffuse",        state.diffuse_intensity );
    shader.set("u_specular",       state.specular_intensity);
    shader.set("u_shininess",      state.shininess         );
    shader.set("u_hemi_intensity", state.hemi_intensity    );
    shader.set("u_rim_intensity",  state.rim_intensity     );
    shader.set("u_bond_blend",     state.bond_blend        );

    float fog_start = state.camera.distance * 0.8f;
    float fog_end   = state.camera.distance * 1.4f;

    if (const Geometry* geom = state.trajectory.currentGeometry()) {
        const auto& atoms = geom->getAtoms();

        if (!atoms.empty()) {
            vec3 eye = state.camera.getEye();

            float min_d =  std::numeric_limits<float>::max();
            float max_d = -std::numeric_limits<float>::max();

            for (const auto& atom : atoms) {
                float d = dot(atom.position - eye, f);

                min_d = std::min(min_d, d);
                max_d = std::max(max_d, d);
            }

            fog_start = std::max(0.05f,            min_d);
            fog_end   = std::max(fog_start + 1.5f, max_d);
        }
    }

    shader.set("u_fog_start",    fog_start         );
    shader.set("u_fog_end",      fog_end           );
    shader.set("u_fog_strength", state.depth_cueing);
    shader.set("u_bg_color",     state.bg_color    );
    shader.set("u_alpha",        1.0f              );
}

/// Renders highlighted outline halos around selected atoms using depth-tested and back-to-front ordered stencil passes.
static void renderSelectionOutlines(const Mesh& sphere_mesh, const Shader& outline_shader, const ViewerState& state, int view_w, int view_h) {
    if (state.selected_atoms.empty()) return;

    const Geometry* geom = state.trajectory.currentGeometry();

    if (!geom) return;

    const auto& atoms = geom->getAtoms();

    vec3 eye = state.camera.getEye(), f = normalize(state.camera.target - eye);

    std::vector<SelectedOutline> items;

    items.reserve(state.selected_atoms.size());

    for (int idx : state.selected_atoms) {
        if (idx >= 0 && idx < static_cast<int>(atoms.size())) {
            const auto& a = atoms[idx];

            mat4 m = translate(mat4(1.0f), a.position);

            float r = state.getAtomRenderRadius(a), outline_r = r * 1.08f;

            float depth = dot(a.position - eye, f);

            InstanceData mask    = { scale(m, vec3(r)),         vec3(1.0f),          vec3(1.0f)          };
            InstanceData outline = { scale(m, vec3(outline_r)), state.outline_color, state.outline_color };

            items.push_back({ depth, mask, outline });
        }
    }

    if (items.empty()) return;

    std::sort(items.begin(), items.end(), [](const SelectedOutline& a, const SelectedOutline& b) {
        return a.depth > b.depth;
    });

    glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);

    glEnable(GL_STENCIL_TEST); glDepthFunc(GL_LEQUAL);

    outline_shader.use();

    outline_shader.set("u_view",        state.camera.getViewMatrix());
    outline_shader.set("u_proj", state.getProjMatrix(view_w, view_h));
    outline_shader.set("u_outline_color",        state.outline_color);

    for (const auto& item : items) {
        glStencilMask(0xFF);

        glClear(GL_STENCIL_BUFFER_BIT);

        glStencilFunc(GL_ALWAYS, 1, 0xFF); glStencilOp(GL_KEEP, GL_KEEP, GL_REPLACE);

        glDepthMask(GL_FALSE); glColorMask(GL_FALSE, GL_FALSE, GL_FALSE, GL_FALSE);

        sphere_mesh.renderInstanced(&item.mask, 1);

        glStencilMask(0x00); glStencilFunc(GL_NOTEQUAL, 1, 0xFF); glStencilOp(GL_KEEP, GL_KEEP, GL_KEEP);

        glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);

        sphere_mesh.renderInstanced(&item.outline, 1);
    }

    glDepthFunc(GL_LESS);
    glDepthMask(GL_TRUE);

    glStencilMask(0xFF); glDisable(GL_STENCIL_TEST);

    if (state.style == ViewStyle::Wireframe) {
        glPolygonMode(GL_FRONT_AND_BACK, GL_LINE);
    }
}

/// Renders both orbital lobes two-sided, drawing all back faces before all front faces so transparent lobes blend in depth order.
static void renderOrbitalSurfaces(const RenderPipeline& pipe, const ViewerState& state) {
    if (!state.show_orbital || state.cube.empty()) return;

    bool blend = state.orbital_opacity < 0.999f;

    InstanceData pos_inst = { mat4(1.0f), state.pos_lobe_color, state.pos_lobe_color };
    InstanceData neg_inst = { mat4(1.0f), state.neg_lobe_color, state.neg_lobe_color };

    glPolygonMode(GL_FRONT_AND_BACK, GL_FILL); pipe.shader.use(); pipe.shader.set("u_alpha", state.orbital_opacity);

    if (blend) {
        glEnable(GL_BLEND); glDepthMask(GL_FALSE);

        glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA);
    }

    for (unsigned int face : { GL_FRONT, GL_BACK }) {
        glCullFace(face); state.pos_lobe_mesh.renderInstanced(&pos_inst, 1); state.neg_lobe_mesh.renderInstanced(&neg_inst, 1);
    }

    glCullFace(GL_BACK);

    if (blend) {
        glDepthMask(GL_TRUE); glDisable(GL_BLEND);
    }

    if (state.style == ViewStyle::Wireframe) glPolygonMode(GL_FRONT_AND_BACK, GL_LINE);
}

/// Executes the 3D molecular geometry, bond, and selection-outline render pass for a target viewport.
static void renderMolecularScene(const RenderPipeline& pipe, const ViewerState& state, int view_w, int view_h) {
    vec3 bg = state.bg_color; float alpha = state.transparent_bg ? 0.0f : 1.0f;

    glClearColor(bg.x, bg.y, bg.z, alpha);

    glStencilMask(0xFF);

    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT | GL_STENCIL_BUFFER_BIT);

    glDisable(GL_STENCIL_TEST);

    glPolygonMode(GL_FRONT_AND_BACK, state.style == ViewStyle::Wireframe ? GL_LINE : GL_FILL);

    setUniforms(pipe.shader, state, view_w, view_h);

    if (const Geometry* geom = state.trajectory.currentGeometry()) {
        geom->render(pipe.sphere, pipe.cylinder, state.getRenderParams());
    }

    renderOrbitalSurfaces(pipe, state);

    renderSelectionOutlines(pipe.sphere, pipe.outline_shader, state, view_w, view_h);
}

/// Computes target screenshot pixel dimensions from framebuffer size, scale factor, and GPU renderbuffer limits.
static void computeScreenshotSize(int fb_w, int fb_h, float scale_factor, int& out_w, int& out_h) {
    float s = std::clamp(scale_factor, 0.25f, 16.0f);

    int w = std::max(1, static_cast<int>(std::lround(static_cast<float>(fb_w) * s)));
    int h = std::max(1, static_cast<int>(std::lround(static_cast<float>(fb_h) * s)));

    GLint max_rb = 0; glGetIntegerv(GL_MAX_RENDERBUFFER_SIZE, &max_rb);

    if (max_rb > 0 && (w > max_rb || h > max_rb)) {
        float rx = static_cast<float>(max_rb) / static_cast<float>(w);
        float ry = static_cast<float>(max_rb) / static_cast<float>(h);

        float clamp_ratio = std::min(rx, ry);

        w = std::max(1, static_cast<int>(std::floor(static_cast<float>(w) * clamp_ratio)));
        h = std::max(1, static_cast<int>(std::floor(static_cast<float>(h) * clamp_ratio)));

        std::cerr << "\nCLAMPED SCREENSHOT RESOLUTION TO '" << w << "x" << h << "' HARDWARE LIMIT" << std::endl;
    }

    out_w = w; out_h = h;
}

/// Renders the current molecular scene into a scaled offscreen framebuffer and exports a PNG image.
static bool captureScaledScreenshot(const RenderPipeline& pipe, const ViewerState& state, int fb_w, int fb_h) {
    int target_w = 0, target_h = 0;

    computeScreenshotSize(fb_w, fb_h, state.screenshot_scale, target_w, target_h);

    OffscreenFramebuffer fbo;

    if (!fbo.init(target_w, target_h)) {
        std::cerr << "\nFAILED TO CREATE OFFSCREEN FRAMEBUFFER OF SIZE '" << target_w << "x" << target_h << "' FOR SCREENSHOT" << std::endl;

        glBindFramebuffer(GL_FRAMEBUFFER, 0); glViewport(0, 0, fb_w, fb_h);

        return false;
    }

    fbo.bindDrawTarget();

    glViewport(0, 0, target_w, target_h);

    renderMolecularScene(pipe, state, target_w, target_h);

    fbo.resolveToReadTarget();

    bool ok = saveScreenshot(state.pending_screenshot_path, target_w, target_h, state.transparent_bg);

    glBindFramebuffer(GL_FRAMEBUFFER, 0); glViewport(0, 0, fb_w, fb_h);

    return ok;
}

/// Variable for GLFW error string.
static std::string g_glfw_error;

/// Captures GLFW backend errors so context initialization failures can be diagnosed clearly.
static void glfwErrorCallback(int, const char* description) {
    if (description) g_glfw_error = description;
}

/// Attempts to create a GLFW window with an OpenGL 3.3 core context and load OpenGL function pointers.
static bool tryOpenContext(WindowContext& ctx, const ViewerState& state, int api, bool msaa) {
    const int bits = msaa ? 8 : GLFW_DONT_CARE;

    glfwDefaultWindowHints();

    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);

    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);

    glfwWindowHint(GLFW_CONTEXT_CREATION_API, api);

    glfwWindowHint(GLFW_SAMPLES, msaa ? 4 : 0);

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

/// Opens an OpenGL 3.3 core window, falling back across relaxed MSAA, EGL, and software X11 configurations.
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
static bool runViewer(const char *filename) {
    WindowContext ctx;
    ViewerState state;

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

    Shader shader(vertex_shader_src, fragment_shader_src);

    if (!shader.isValid()) return false;

    Shader outline_shader(vertex_shader_src, outline_fragment_shader_src);

    if (!outline_shader.isValid()) return false;

    Mesh sphere_mesh   = Mesh::Icosphere(state.sphere_subdivisions, state.smooth_shading);
    Mesh cylinder_mesh = Mesh::Cylinder(state.cylinder_sectors,     state.smooth_shading);

    double prev_time = glfwGetTime(); float  fps_smooth = 60.0f;

    while (!glfwWindowShouldClose(ctx.window)) {
        double now = glfwGetTime(); float  dt  = static_cast<float>(now - prev_time);

        prev_time  = now;

        fps_smooth = fps_smooth + 0.1f * (1.0f / std::max(dt, 1e-6f) - fps_smooth);

        if (state.mesh_dirty) {
            sphere_mesh   = Mesh::Icosphere(state.sphere_subdivisions, state.smooth_shading);
            cylinder_mesh = Mesh::Cylinder(state.cylinder_sectors,     state.smooth_shading);

            state.mesh_dirty = false;
        }

        if (state.orbital_mesh_dirty) state.rebuildOrbitalMeshes();

        RenderPipeline pipe{ sphere_mesh, cylinder_mesh, shader, outline_shader };

        state.trajectory.advancePlayback();

        renderMolecularScene(pipe, state, state.width, state.height);

        if (!state.pending_screenshot_path.empty()) {
            int fb_w = 0, fb_h = 0;

            glfwGetFramebufferSize(ctx.window, &fb_w, &fb_h);

            const std::string& shot = state.pending_screenshot_path;

            if (captureScaledScreenshot(pipe, state, fb_w, fb_h)) state.gui.notify("Saved screenshot " + ViewerState::baseName(shot));

            else state.last_error = "COULD NOT WRITE SCREENSHOT '" + shot + "' TO DISK";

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
    bool viewer_open_window(const char *filename) {
        try {
            return runViewer(filename);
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
