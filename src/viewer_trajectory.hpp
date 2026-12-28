/// Declares molecular geometries with perceived covalent bonds and the trajectories that play them.
#pragma once

#include "viewer_math.hpp"
#include "viewer_mesh.hpp"

#include <chrono>
#include <cstdint>
#include <functional>
#include <istream>
#include <string>
#include <vector>

/// Specifies the geometric topology used to render covalent molecular bonds.
enum class BondStyle {
    Single   = 0,
    Multiple = 1,
    Dashed   = 2,
    Count
};

/// Covalent bond perception tolerance (A beyond the covalent radius sum), cylinder radius, topology, and coloring.
struct BondSettings {
    float tolerance = 0.40f;
    float radius    = 0.09f;
    float blend     = 0.52f;
    bool  gradient  =  true;
    bool lock_first = false;

    BondStyle style = BondStyle::Multiple;

    vec3 color = vec3(0.65f);
};

/// Encapsulates atom scaling, bond visibility, and bond coloring parameters for geometry rendering.
struct RenderParams {
    float atom_scale        = 1.0f;
    float fixed_atom_radius = 0.0f;
    bool  show_bonds        = true;
    bool  gradient_bonds    = true;

    vec3  bond_color;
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

    /// Returns the revision of the ordered elements and Cartesian positions.
    uint64_t geometryRevision() const { return revision; }

    /// Represents a rendered covalent bond cylinder transform with endpoint atom colors.
    struct Bond {
        mat4 model; vec3 color_a; vec3 color_b;
    };

    /// Bonded neighbor lists, summed perceived bond orders, and bonded pairs with their orders, used for building and clean-up.
    struct Valence {
        /// Bonded atom pair with its perceived bond order.
        struct Link {
            int i; int j; int order;
        };

        std::vector<std::vector<int>> neighbors; std::vector<int> order_sum; std::vector<Link> links;
    };

    /// Constructs a default empty molecular geometry structure.
    Geometry() = default;

    /// Returns the unscaled rendered sphere radius of an atom of the given element.
    static float elementRadius(const std::string& symbol);

    /// Parses natoms XYZ atom lines from a stream, returning an empty geometry if any line is missing or malformed.
    static Geometry load(std::istream& is, int natoms);

    /// Parses bare XYZ atom lines without the count and comment header, returning an empty geometry unless every symbol is an element.
    static Geometry loadAtomLines(const std::string& text);

    /// Returns a constant reference to the collection of atoms in the geometry.
    const std::vector<Atom>& getAtoms() const { return atoms; }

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
    void rebind(const BondSettings& settings);

    /// Returns atom indices reachable from seeds in the covalent bond graph without traversing blocked atoms.
    std::vector<int> getConnectedSubtree(const std::vector<int>& seeds, const std::vector<int>& blocked, float tolerance) const;

    /// Perceives the covalent neighbors and bond orders of every atom, cached until the atoms or the bond tolerance change.
    const Valence& perceiveValence(float tolerance) const;

    /// Counts the drawn covalent bonds, which are the fixed bond list while it is frozen and the perceived bonded pairs otherwise.
    size_t bondCount(float tolerance) const { return bonds_frozen ? frozen_bonds.size() : perceiveValence(tolerance).links.size(); }

    /// Replaces the element of an atom, updating its color and radii from the periodic table.
    void setElement(int index, const std::string& symbol);

    /// Fixes the current bond list so that rebinding during a drag only moves the cylinders without changing the topology.
    void freezeBonds(const BondSettings& settings);

    /// Releases a frozen bond list so that the next rebind perceives the topology from the interatomic distances again.
    void thawBonds() { frozen_bonds.clear(); bonds_frozen = false; }

    /// Adopts the frozen bond list of a reference frame with the same atoms, or perceives its own bonds if the atom count differs.
    void copyFrozenBonds(const Geometry& reference);

    /// Sets descriptive comment metadata for the geometry frame.
    void setComment(const std::string& c) { comment = c; }

    /// Returns the XYZ comment describing this frame.
    const std::string& getComment() const { return comment; }

    /// Writes a shifted XYZ frame in the requested atom order, with an empty order writing every atom.
    void save(std::ostream& os, const vec3& shift = vec3(0.0f), const std::vector<size_t>& atom_order = {}) const;

    /// Saves a shifted XYZ frame in the requested atom order at 20.14 precision.
    bool save(const std::string& filename, const vec3& shift = vec3(0.0f), const std::vector<size_t>& atom_order = {}) const;

    /// Rebuilds the cached atom and bond instance transforms when the atoms, bonds, or rendering parameters changed.
    void prepareInstances(const RenderParams& params) const;

    /// Returns the cached atom sphere instances in atom order, valid after preparing the instances.
    const std::vector<InstanceData>& atomInstances() const { return cached_atom_instances; }

    /// Returns the cached bond cylinder instances in bond order, valid after preparing the instances with bonds shown.
    const std::vector<InstanceData>& bondInstances() const { return cached_bond_instances; }

    /// Returns a revision, unique across all geometries, that changes whenever the cached instances are rebuilt.
    uint64_t instanceRevision() const { return instance_revision; }

    /// Renders atoms as spheres and covalent bonds as cylinders using instanced draw calls, invoking the callback before the bonds.
    void render(const Mesh& sphere, const Mesh& cylinder, const RenderParams& params, const std::function<void()>& before_bonds = {}) const;

private:
    /// Atom pair and bond order of a covalent bond kept fixed while atoms are dragged or the bonds are locked to the first frame.
    struct FrozenBond {
        size_t i; size_t j; int order;
    };

    std::string comment;

    std::vector<Atom> atoms;
    std::vector<Bond> bonds;

    std::vector<FrozenBond> frozen_bonds; bool bonds_frozen = false;

    std::vector<Atom> initial_atoms;

    mutable std::vector<InstanceData> cached_atom_instances;
    mutable std::vector<InstanceData> cached_bond_instances;

    mutable float cached_atom_scale        = -1.0f;
    mutable float cached_fixed_atom_radius = -1.0f;

    mutable bool cached_gradient_bonds = true;

    mutable vec3 cached_bond_color = vec3(-1.0f);

    mutable bool atoms_dirty = true;
    mutable bool bonds_dirty = true;

    mutable bool atoms_upload = true;
    mutable bool bonds_upload = true;

    mutable uint64_t instance_revision = 0;

    uint64_t revision = 0;

    mutable Valence cached_valence; mutable uint64_t valence_revision = UINT64_MAX; mutable float valence_tolerance = -1.0f;

    /// Marks the cached GPU instance buffers and perceived valences stale after any change of the atoms.
    void markDirty() { atoms_dirty = true; bonds_dirty = true; ++revision; }
};

/// Returns the transform of a unit bond cylinder spanning two points with the given radius.
mat4 bondModel(const vec3& p0, const vec3& p1, float radius);

/// Defines playback loop wrapping behavior for multi-frame molecular trajectory visualization.
enum class LoopMode {
    Loop     = 0,
    PingPong = 1,
    Once     = 2
};

/// Encapsulates a multi-frame molecular trajectory with frame timing, centering, and render dispatch.
class Trajectory {
public:
    static constexpr int kMinFps =   1;
    static constexpr int kMaxFps = 120;

    /// Constructs a default empty molecular trajectory instance.
    Trajectory() = default;

    /// Reads a multi-frame molecular trajectory file from disk and calculates covalent connectivity.
    static Trajectory load(const std::string& filename, const BondSettings& settings);

    /// Reads the consecutive XYZ frames of a stream, naming the source in warnings, and calculates covalent connectivity.
    static Trajectory load(std::istream& is, const std::string& source, const BondSettings& settings);

    /// Centers a single molecular geometry and wraps it into a single-frame trajectory with connectivity.
    static Trajectory fromGeometry(Geometry geom, const BondSettings& settings);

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

    /// Toggles between playback and paused states, restarting a trajectory that is played once from its last frame.
    void togglePause();

    /// Explicitly sets the trajectory playback pause state.
    void setPaused(bool p) { paused = p; }

    /// Pauses the playback and advances or rewinds the active frame by the specified frame count.
    void stepFrame(int delta);

    /// Pauses the playback and sets the active trajectory frame index clamped to the existing frames.
    void setFrame(int f);

    /// Multiplies playback frame delay by a scaling factor.
    void adjustSpeed(float factor);

    /// Recomputes covalent bond connectivity models across all trajectory frames using given bonding parameters.
    void rebind(const BondSettings& settings);

    /// Checks whether every frame draws the bonds of the first frame instead of perceiving its own.
    bool bondsLocked() const { return bonds_locked; }

    /// Returns a mutable pointer to the active geometry frame or nullptr if empty.
    Geometry* currentGeometry() { return geoms.empty() ? nullptr : &geoms.at(frame); }

    /// Returns a mutable pointer to the active geometry frame, creating an empty frame if needed.
    Geometry* ensureCurrentGeometry();

    /// Removes all geometry frames and resets trajectory playback state to an empty timeline.
    void clear();

    /// Returns a pointer to the active geometry frame or nullptr if empty.
    const Geometry* currentGeometry() const { return geoms.empty() ? nullptr : &geoms.at(frame); }

    /// Checks whether one positional atom mapping can be used across frames with the given reference element sequence.
    bool hasSameAtomLayout(const Geometry& reference) const;

    /// Exports all XYZ frames with the same atom order, with an empty order preserving each frame's own atoms.
    void save(std::ostream& os, const std::vector<size_t>& atom_order = {}) const;

    /// Saves all XYZ frames using the requested atom order at 20.14 precision.
    bool save(const std::string& filename, const std::vector<size_t>& atom_order = {}) const;

    /// Advances frame timing to update the active trajectory frame index when unpaused.
    void advancePlayback();

private:
    std::chrono::high_resolution_clock::time_point timestamp;

    std::vector<Geometry> geoms;

    bool bonds_locked = false;

    vec3 center_offset = vec3(0.0f);

    bool paused = false; float wait_ms = 16.0f; int frame = 0;

    double time_accumulator_ms = 0.0;

    LoopMode loop_mode = LoopMode::Loop;

    int direction = 1;

    /// Resets the trajectory playback frame timer and sub-frame accumulator.
    void resetClock();
};
