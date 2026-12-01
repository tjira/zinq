#pragma once

#include "viewer_math.hpp"
#include "viewer_mesh.hpp"

#include <chrono>
#include <istream>
#include <string>
#include <vector>

inline constexpr float kDefaultBondTolerance = 0.400f;
inline constexpr float kMinBondDistance      = 0.400f;
inline constexpr float kDefaultBondRadius    = 0.090f;

inline constexpr vec3  kDefaultBondColor     = vec3(0.65f, 0.65f, 0.65f);

inline constexpr int   kMinTrajectoryFps =   1;
inline constexpr int   kMaxTrajectoryFps = 120;

inline constexpr float kMinFrameWaitMs = 1000.0f / static_cast<float>(kMaxTrajectoryFps);
inline constexpr float kMaxFrameWaitMs = 1000.0f / static_cast<float>(kMinTrajectoryFps);

/// Specifies the geometric topology used to render covalent molecular bonds.
enum class BondStyle {
    Single   = 0,
    Multiple = 1,
    Dashed   = 2
};

inline constexpr BondStyle kDefaultBondStyle = BondStyle::Multiple;

/// Encapsulates atom scaling, bond visibility, and bond coloring parameters for geometry rendering.
struct RenderParams {
    float atom_scale        = 1.0f;
    float fixed_atom_radius = 0.0f;
    bool  show_bonds        = true;
    bool  gradient_bonds    = true;

    vec3  bond_color = kDefaultBondColor;
};

/// Represents a single molecular geometry frame with spatial atom centers and covalent bonds.
class Geometry {
public:
    /// Represents a single molecular atom center with Cartesian coordinates, color, radii, and element symbol.
    struct Atom {
        vec3 position; vec3 color = vec3(1.0f);

        float radius   =  0.5f;
        float covalent = 75.0f;

        std::string symbol = "X";
    };

    /// Represents a rendered covalent bond cylinder transform with endpoint atom colors.
    struct Bond {
        mat4 model; vec3 color_a; vec3 color_b;
    };

    /// Constructs a default empty molecular geometry structure.
    Geometry() = default;

    /// Parses natoms XYZ atom lines from a stream, returning an empty geometry if any line is missing or malformed.
    static Geometry load(std::istream& is, int natoms);

    /// Returns a constant reference to the collection of atoms in the geometry.
    const std::vector<Atom>& getAtoms() const { return atoms; }

    /// Returns the number of inferred or explicit covalent bonds in the geometry.
    size_t getBondCount() const { return bonds.size(); }

    /// Replaces the atom collection in the geometry and marks cached GPU instance buffers dirty.
    void setAtoms(std::vector<Atom> new_atoms);

    /// Calculates the geometric centroid of all atoms in the geometry.
    vec3 getCenter() const;

    /// Translates all atom positions by a spatial offset vector.
    void moveBy(const vec3& offset);

    /// Translates the atoms at the specified indices by a spatial offset vector.
    void moveAtoms(const std::vector<int>& indices, const vec3& offset);

    /// Appends a new atom with the given chemical symbol and Cartesian position, returning its index.
    int addAtom(const std::string& symbol, const vec3& position);

    /// Removes the atoms at the specified indices from the geometry.
    void removeAtoms(const std::vector<int>& indices);

    /// Records the current atom positions as the baseline geometry for resetting.
    void saveInitialPositions();

    /// Restores atom positions to their recorded baseline coordinates.
    void resetPositions();

    /// Checks whether a loaded baseline exists and the current atoms differ from it in count, element, or position.
    bool canReset() const;

    /// Computes covalent bond connectivity models based on pairwise covalent radii, tolerance, and active bond style.
    void rebind(float tolerance, float bond_size = kDefaultBondRadius, BondStyle bond_style = kDefaultBondStyle);

    /// Returns atom indices reachable from seeds in the covalent bond graph without traversing blocked atoms.
    std::vector<int> getConnectedSubtree(const std::vector<int>& seeds, const std::vector<int>& blocked, float tolerance) const;

    /// Sets descriptive comment metadata for the geometry frame.
    void setComment(const std::string& c) { comment = c; }

    /// Exports the molecular geometry coordinates shifted by an offset to an output stream in standard XYZ format.
    void save(std::ostream& os, const vec3& shift = vec3(0.0f)) const;

    /// Writes the molecular geometry coordinates shifted by an offset to an XYZ file on disk with 20.14 precision.
    bool save(const std::string& filename, const vec3& shift = vec3(0.0f)) const;

    /// Renders atoms as spheres and covalent bonds as cylinders using instanced draw calls.
    void render(const Mesh& sphere, const Mesh& cylinder, const RenderParams& params) const;

private:
    std::string comment;

    std::vector<Atom> atoms;
    std::vector<Bond> bonds;

    std::vector<Atom> initial_atoms;

    mutable std::vector<InstanceData> cached_atom_instances;
    mutable std::vector<InstanceData> cached_bond_instances;

    mutable float cached_atom_scale        = -1.0f;
    mutable float cached_fixed_atom_radius = -1.0f;

    mutable bool cached_gradient_bonds = true;

    mutable vec3 cached_bond_color = vec3(-1.0f);

    mutable bool atoms_dirty = true;
    mutable bool bonds_dirty = true;

    /// Marks both cached atom and bond GPU instance buffers for rebuilding on the next render.
    void markDirty() { atoms_dirty = true; bonds_dirty = true; }
};

/// Defines playback loop wrapping behavior for multi-frame molecular trajectory visualization.
enum class LoopMode {
    Loop     = 0,
    PingPong = 1,
    Once     = 2
};

/// Encapsulates a multi-frame molecular trajectory with frame timing, centering, and render dispatch.
class Trajectory {
public:
    /// Constructs a default empty molecular trajectory instance.
    Trajectory() = default;

    /// Reads a multi-frame molecular trajectory file from disk and calculates covalent connectivity.
    static Trajectory load(const std::string& filename, float tolerance = kDefaultBondTolerance, float bond_size = kDefaultBondRadius, BondStyle bond_style = kDefaultBondStyle);

    /// Centers a single molecular geometry and wraps it into a single-frame trajectory with connectivity.
    static Trajectory fromGeometry(Geometry geom, float tolerance, float bond_size, BondStyle bond_style);

    /// Returns the world-space centering translation applied when the trajectory was loaded.
    const vec3& getCenterOffset() const { return center_offset; }

    /// Checks whether the trajectory contains any geometry frames.
    bool empty() const { return geoms.empty(); }

    /// Returns the total number of frames in the trajectory.
    int frameCount() const { return static_cast<int>(geoms.size()); }

    /// Returns the zero-based index of the currently active frame.
    int currentFrame() const { return frame; }

    /// Checks whether trajectory playback is paused.
    bool isPaused() const { return paused; }

    /// Returns the active trajectory playback loop mode.
    LoopMode getLoopMode() const { return loop_mode; }

    /// Sets the trajectory playback loop mode.
    void setLoopMode(LoopMode m) { loop_mode = m; }

    /// Returns the playback wait interval between consecutive frames in milliseconds.
    float getWaitMs() const { return wait_ms; }

    /// Toggles between playback and paused states.
    void togglePause() { paused = !paused; }

    /// Explicitly sets the trajectory playback pause state.
    void setPaused(bool p) { paused = p; }

    /// Advances or rewinds the active frame by the specified frame count.
    void stepFrame(int delta);

    /// Clamps and sets the active trajectory frame index.
    void setFrame(int f);

    /// Multiplies playback frame delay by a scaling factor.
    void adjustSpeed(float factor);

    /// Calculates the maximum radial distance from origin across all atoms in all frames.
    float getMaxRadius() const;

    /// Recomputes covalent bond connectivity models across all trajectory frames using given bonding parameters.
    void rebind(float tolerance, float bond_size = kDefaultBondRadius, BondStyle bond_style = kDefaultBondStyle);

    /// Returns a mutable pointer to the active geometry frame or nullptr if empty.
    Geometry* currentGeometry() { return geoms.empty() ? nullptr : &geoms.at(frame); }

    /// Returns a mutable pointer to the active geometry frame, creating an empty frame if needed.
    Geometry* ensureCurrentGeometry();

    /// Removes all geometry frames and resets trajectory playback state to an empty timeline.
    void clear();

    /// Returns a pointer to the active geometry frame or nullptr if empty.
    const Geometry* currentGeometry() const { return geoms.empty() ? nullptr : &geoms.at(frame); }

    /// Exports all molecular trajectory frames to an output stream in standard XYZ format.
    void save(std::ostream& os) const;

    /// Writes all molecular trajectory frames to an XYZ file on disk with 20.14 precision.
    bool save(const std::string& filename) const;

    /// Advances frame timing to update the active trajectory frame index when unpaused.
    void advancePlayback();

private:
    std::chrono::high_resolution_clock::time_point timestamp;

    std::vector<Geometry> geoms;

    vec3 center_offset = vec3(0.0f);

    bool paused = false; float wait_ms = 16.0f; int frame = 0;

    double time_accumulator_ms = 0.0;

    LoopMode loop_mode = LoopMode::Loop;

    int direction = 1;

    /// Resets the trajectory playback frame timer and sub-frame accumulator.
    void resetClock();
};
