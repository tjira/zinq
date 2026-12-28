/// Declares the GLFW window with an OpenGL context shared by the molecular viewer and the line plots.
#pragma once

#include <functional>

struct GLFWwindow;

/// Manages GLFW window and context lifecycle with automated resource reclamation.
struct WindowContext {
    GLFWwindow* window = nullptr;
    bool glfw_ready    =   false;
    bool visible       =    true;

    /// Constructs a context without a window.
    WindowContext() = default;

    /// Releases GLFW window resources and shuts down the GLFW subsystem.
    ~WindowContext() { reset(); }

    /// Forbids copies, since the window has a single owner.
    WindowContext(const WindowContext&) = delete;

    /// Forbids copies, since the window has a single owner.
    WindowContext& operator=(const WindowContext&) = delete;

    /// Initializes GLFW and opens a window with an OpenGL 3.3 core context, which may stay hidden, printing the reason of a failure.
    bool open(int width, int height, const char* title, bool is_visible = true);

    /// Destroys any active GLFW window and terminates the GLFW subsystem.
    void reset();

private:
    /// Attempts to create a GLFW window with an OpenGL 3.3 core context and load OpenGL function pointers.
    bool tryOpen(int width, int height, const char* title, int api, bool exact_bits);

    /// Opens an OpenGL 3.3 core window, falling back across relaxed alpha and stencil bits, EGL, and software X11 configurations.
    bool openWithFallbacks(int width, int height, const char* title);
};

/// Runs a window or the saving of its image, printing an exception with the name of the window and returning false on any failure.
bool runGuarded(const char* name, const std::function<bool()>& run);
