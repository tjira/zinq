/// Compiles GLSL shader programs and sets their uniforms.
#include "viewer_shader.hpp"

#include <glad/gl.h>

#include <algorithm>
#include <iostream>
#include <vector>

/// Queries and verifies shader compilation or program link status, logging diagnostics on failure.
static bool checkStatus(unsigned int handle, bool is_program, const char* stage) {
    int success = 0;

    if (is_program) glGetProgramiv(handle, GL_LINK_STATUS,    &success);
    else            glGetShaderiv (handle, GL_COMPILE_STATUS, &success);

    if (success) return true;

    int length = 0;

    if (is_program) glGetProgramiv(handle, GL_INFO_LOG_LENGTH, &length);
    else            glGetShaderiv (handle, GL_INFO_LOG_LENGTH, &length);

    std::vector<char> log(std::max(1, length));

    if (is_program) glGetProgramInfoLog(handle, length, &length, log.data());
    else            glGetShaderInfoLog (handle, length, &length, log.data());

    if (is_program) std::cerr << "SHADER PROGRAM LINK ERROR '" << log.data() << "' OCCURRED" << std::endl;

    else std::cerr << "SHADER '" << stage << "' COMPILE ERROR '" << log.data() << "' OCCURRED" << std::endl;

    return false;
}

/// Compiles vertex and fragment shaders and links them into an executable shader program.
Shader::Shader(const std::string& vertex_src, const std::string& fragment_src) : id(glCreateProgram()) {
    const char* vs_code =   vertex_src.c_str();
    const char* fs_code = fragment_src.c_str();

    unsigned int vs =   glCreateShader(GL_VERTEX_SHADER);
    unsigned int fs = glCreateShader(GL_FRAGMENT_SHADER);

    glShaderSource(vs, 1, &vs_code, nullptr); glCompileShader(vs);
    glShaderSource(fs, 1, &fs_code, nullptr); glCompileShader(fs);

    bool ok = checkStatus(vs, false, "VERTEX") && checkStatus(fs, false, "FRAGMENT");

    if (ok) {
        glAttachShader(id, vs);
        glAttachShader(id, fs);

        glLinkProgram(id);

        ok = checkStatus(id, true, nullptr);

        glDetachShader(id, vs);
        glDetachShader(id, fs);
    }

    glDeleteShader(vs);
    glDeleteShader(fs);

    if (!ok) {
        glDeleteProgram(id); id = 0;
    }
}

/// Deletes the compiled OpenGL shader program handle.
Shader::~Shader() {
    if (id) glDeleteProgram(id);
}

/// Activates the compiled shader program in the OpenGL rendering pipeline.
void Shader::use() const {
    glUseProgram(id);
}

/// Sets a floating-point scalar uniform variable in the shader program.
void Shader::set(const std::string& name, float value) const {
    glUniform1f(glGetUniformLocation(id, name.c_str()), value);
}

/// Sets an integer uniform variable, such as a texture unit index or a sample count, in the shader program.
void Shader::set(const std::string& name, int value) const {
    glUniform1i(glGetUniformLocation(id, name.c_str()), value);
}

/// Sets a 2D vector uniform variable, such as a viewport size in pixels, in the shader program.
void Shader::set(const std::string& name, float x, float y) const {
    glUniform2f(glGetUniformLocation(id, name.c_str()), x, y);
}

/// Sets a 3D integer vector uniform variable, such as the cell counts of a lookup grid, in the shader program.
void Shader::set(const std::string& name, int x, int y, int z) const {
    glUniform3i(glGetUniformLocation(id, name.c_str()), x, y, z);
}

/// Sets a 3D Cartesian vector uniform variable in the shader program.
void Shader::set(const std::string& name, const vec3& value) const {
    glUniform3f(glGetUniformLocation(id, name.c_str()), value.x, value.y, value.z);
}

/// Sets a 4x4 transformation matrix uniform variable in the shader program.
void Shader::set(const std::string& name, const mat4& value) const {
    glUniformMatrix4fv(glGetUniformLocation(id, name.c_str()), 1, GL_FALSE, value.ptr());
}
