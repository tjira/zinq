/// Opens the GLFW window with an OpenGL context shared by the molecular viewer and the line plots.
#include "viewer_window.hpp"

#include <glad/gl.h>

#define GLFW_INCLUDE_NONE

#include <GLFW/glfw3.h>

#include <cstdlib>
#include <exception>
#include <iostream>
#include <string>

/// Variable for GLFW error string.
static std::string g_glfw_error;

/// Captures GLFW backend errors so context initialization failures can be diagnosed clearly.
static void glfwErrorCallback(int, const char* description) {
    if (description) g_glfw_error = description;
}

/// Attempts to create a GLFW window with an OpenGL 3.3 core context and load OpenGL function pointers.
bool WindowContext::tryOpen(int width, int height, const char* title, int api, bool exact_bits) {
    const int bits = exact_bits ? 8 : GLFW_DONT_CARE;

    glfwDefaultWindowHints();

    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);

    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);

    glfwWindowHint(GLFW_CONTEXT_CREATION_API, api);

    glfwWindowHint(GLFW_VISIBLE, visible ? GLFW_TRUE : GLFW_FALSE);

    glfwWindowHint(GLFW_SAMPLES, 0);

    glfwWindowHint(GLFW_ALPHA_BITS, bits);

    glfwWindowHint(GLFW_STENCIL_BITS, bits);

#ifdef __APPLE__
    glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GL_TRUE);
#endif

    window = glfwCreateWindow(width, height, title, nullptr, nullptr);

    if (!window) return false;

    glfwMakeContextCurrent(window);

    if (gladLoadGL(reinterpret_cast<GLADloadfunc>(glfwGetProcAddress))) return true;

    glfwDestroyWindow(window); window = nullptr;

    return false;
}

/// Opens an OpenGL 3.3 core window, falling back across relaxed alpha and stencil bits, EGL, and software X11 configurations.
bool WindowContext::openWithFallbacks(int width, int height, const char* title) {
    if (tryOpen(width, height, title, GLFW_NATIVE_CONTEXT_API, true))  return true;
    if (tryOpen(width, height, title, GLFW_NATIVE_CONTEXT_API, false)) return true;

#if !defined(_WIN32) && !defined(__APPLE__)
    if (tryOpen(width, height, title, GLFW_EGL_CONTEXT_API, false)) return true;

    const char* display = std::getenv("DISPLAY");

    if (!display || display[0] == '\0') return false;

    reset();

    unsetenv("LIBGL_ALWAYS_INDIRECT");

    setenv("LIBGL_ALWAYS_SOFTWARE", "1", 1); setenv("LIBGL_DRI3_DISABLE", "1", 1); setenv("__GLX_VENDOR_LIBRARY_NAME", "mesa", 1);

    if (!glfwInit()) return false;

    glfw_ready = true;

    return tryOpen(width, height, title, GLFW_NATIVE_CONTEXT_API, false) || tryOpen(width, height, title, GLFW_EGL_CONTEXT_API, false);
#endif

#if defined(_WIN32) || defined(__APPLE__)
    return false;
#endif
}

/// Initializes GLFW and opens a window with an OpenGL 3.3 core context, which may stay hidden, printing the reason of a failure.
bool WindowContext::open(int width, int height, const char* title, bool is_visible) {
    visible = is_visible; g_glfw_error.clear(); glfwSetErrorCallback(glfwErrorCallback);

    if (!glfwInit()) {
        std::cerr << "\nGLFW INITIALIZATION FAILED WITH '" << g_glfw_error << "' ERROR" << std::endl;

        return false;
    }

    glfw_ready = true;

    if (!openWithFallbacks(width, height, title)) {
        std::cerr << "\nOPENGL CONTEXT CREATION FAILED WITH '" << g_glfw_error << "' ERROR" << std::endl;

        return false;
    }

    return true;
}

/// Destroys any active GLFW window and terminates the GLFW subsystem.
void WindowContext::reset() {
    if (window) {
        glfwSetWindowUserPointer(window, nullptr); glfwDestroyWindow(window); window = nullptr;
    }

    if (glfw_ready) {
        glfwTerminate(); glfw_ready = false;
    }
}

/// Runs a window or the saving of its image, printing an exception with the name of the window and returning false on any failure.
bool runGuarded(const char* name, const std::function<bool()>& run) {
    try {
        return run();
    }

    catch (const std::exception& err) {
        std::cerr << "\n" << name << " FAILED WITH '" << err.what() << "' EXCEPTION" << std::endl;
    }

    catch (...) {
        std::cerr << "\n" << name << " FAILED WITH AN UNKNOWN EXCEPTION" << std::endl;
    }

    return false;
}
