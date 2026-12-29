/// Declares GPU triangle meshes drawn with instanced transforms and colors.
#pragma once

#include "viewer_math.hpp"

#include <cstddef>
#include <vector>

/// Represents a 3D vertex with spatial coordinates and surface normal.
struct Vertex {
    vec3 position; vec3 normal = vec3(0.0f);
};

/// Per-instance model transformation matrix and endpoint RGB colors for instanced mesh rendering.
struct InstanceData {
    mat4 model; vec3 color; vec3 color_end;
};

/// 3D polygonal mesh and GPU vertex buffer container supporting procedural primitives and instanced rendering.
class Mesh {
public:
    /// Constructs an empty unallocated polygonal mesh container.
    Mesh() = default;

    /// Allocates GPU buffers and uploads vertex coordinate and normal data.
    Mesh(const std::vector<Vertex>& data);

    /// Allocates GPU buffers and uploads indexed vertex and triangle element buffers.
    Mesh(const std::vector<Vertex>& vertices, const std::vector<unsigned int>& indices);

    /// Destroys OpenGL buffer objects and releases GPU memory.
    ~Mesh();

    /// Copy constructor is deleted to prevent accidental GPU resource duplication.
    Mesh(const Mesh&) = delete;

    /// Copy assignment operator is deleted to prevent accidental GPU resource duplication.
    Mesh& operator=(const Mesh&) = delete;

    /// Move constructor transferring GPU vertex array and buffer ownership.
    Mesh(Mesh&& other) noexcept;

    /// Move assignment transferring GPU buffer resource handles.
    Mesh& operator=(Mesh&& other) noexcept;

    /// Procedurally generates a cylindrical polygonal mesh for molecular bonds.
    static Mesh Cylinder(int sectors, bool smooth);

    /// Generates the closed unit cube [-1,1]^3 that bounds ray-cast sphere and cylinder impostors of an instance transform.
    static Mesh Box();

    /// Procedurally generates an icosphere mesh for spherical atom centers.
    static Mesh Icosphere(int subdivisions, bool smooth);

    /// Dispatches instanced triangle draw calls using the uploaded instance buffer.
    void renderInstanced(const InstanceData* instances, size_t instance_count, bool dirty = true) const;

private:
    unsigned int vao          = 0;
    unsigned int vbo          = 0;
    unsigned int ebo          = 0;
    unsigned int instance_vbo = 0;

    size_t count = 0;

    mutable const void* last_instances = nullptr;
    mutable size_t last_instance_count =       0;

    /// Configures vertex and instanced attribute bindings on the active VAO and uploads vertex data.
    void upload(const std::vector<Vertex>& vertices, const std::vector<unsigned int>* indices);

    /// Deletes GPU vertex array and vertex buffer resources.
    void destroy();
};
