/// Perceives covalent bonds of molecular geometries, plays their trajectories, and reads and writes XYZ files.
#include "viewer_trajectory.hpp"
#include "viewer_path.hpp"
#include "viewer_ptable.hpp"

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <queue>
#include <sstream>
#include <utility>

/// Rendered sphere radius in angstrom per picometer of the atomic radius.
static constexpr float kAtomSizeFactor = 0.007f;

/// Shortest interatomic distance in angstrom that counts as a bond.
static constexpr float kMinBondDistance = 0.400f;

/// Smallest sum of three bond angles in radians, just below a full turn, that makes a center planar.
static constexpr float kPlanarAngleSumMin = 6.070f;

/// Smallest bond angle in radians that makes a two-coordinate center linear.
static constexpr float kLinearAngleMin = 2.700f;

/// Largest ratio of a double bond length to the sum of the covalent radii.
static constexpr float kDoubleBondMaxRatio = 0.975f;

/// Largest ratio of a triple bond length to the sum of the covalent radii.
static constexpr float kTripleBondMaxRatio = 0.850f;

/// Neighbor and bond indices of every atom.
using BondAdjacency = std::vector<std::vector<std::pair<size_t, size_t>>>;

/// Stores covalent bond endpoint indices, interatomic vector, distance, and perceived bond order.
struct CovalentBond {
    size_t i; size_t j; float dist; vec3 vec; int order;
};

/// Stores per-atom pi-bond unsaturation demand and geometric maximum bond order capacity.
struct AtomValenceState {
    int unsat = 0; int max_bo = 1; bool terminal_o_only = false;
};

/// Bundles atomic coordinates, covalent bonds, and adjacency lists for bond-order assignment.
struct BondGraph {
    const std::vector<Geometry::Atom>& atoms; std::vector<CovalentBond>& bonds; BondAdjacency adj;
};

/// Bond that may adopt a multiple order, ranked by its length relative to the covalent radii.
struct PromotionCandidate {
    float ratio; size_t idx; int max_bo;
};

/// Constructs an atom of an element at a position with its color and radii from the periodic table.
static Geometry::Atom makeAtom(const std::string& symbol, const vec3& position) {
    const AtomInfo& info = get_atom_info(symbol);

    return { position, info.color, kAtomSizeFactor * info.radius, info.covalent, symbol };
}

/// Computes the 3D rotation matrix aligning the cylinder Y-axis with the normalized bond vector.
static mat4 computeBondRotation(const vec3& v_norm) {
    vec3 up(0.0f, 1.0f, 0.0f); vec3 cr = cross(up, v_norm);

    float cr_len = length(cr);

    if (cr_len > 1e-6f) {
        return rotate(mat4(1.0f), std::atan2(cr_len, dot(up, v_norm)), cr / cr_len);
    }

    if (v_norm.y < 0.0f) {
        return rotate(mat4(1.0f), kPi, vec3(1.0f, 0.0f, 0.0f));
    }

    return mat4(1.0f);
}

/// Evaluates atomic pi-unsaturation demand and hybridization bond-order ceiling from coordination geometry.
static AtomValenceState classifyAtomValence(const std::vector<Geometry::Atom>& atoms, const BondAdjacency& adj, size_t a) {
    const std::string& sym = atoms[a].symbol; const auto& nbs = adj[a]; size_t deg = nbs.size();

    if (sym == "C" || sym == "Si" || sym == "Ge") {
        if (deg == 3) {
            vec3 p = atoms[a].position;

            vec3 p0 = atoms[nbs[0].first].position, p1 = atoms[nbs[1].first].position, p2 = atoms[nbs[2].first].position;

            float angle_sum = computeAngle(p0, p, p1) + computeAngle(p1, p, p2) + computeAngle(p2, p, p0);

            return (angle_sum > kPlanarAngleSumMin) ? AtomValenceState{ 1, 2, false } : AtomValenceState{};
        }

        if (deg == 2) {
            float theta = computeAngle(atoms[nbs[0].first].position, atoms[a].position, atoms[nbs[1].first].position);

            return (theta > kLinearAngleMin) ? AtomValenceState{ 2, 3, false } : AtomValenceState{ 1, 2, false };
        }

        if (deg == 1) return { 2, 3, false };

        return {};
    }

    if (sym == "N" || sym == "P" || sym == "As") {
        if (deg == 3) {
            for (const auto& nb : nbs) {
                if (atoms[nb.first].symbol == "O" && adj[nb.first].size() == 1) return { 1, 2, true };
            }

            return {};
        }

        if (deg == 4 && (sym == "P" || sym == "As")) return { 1, 2, true };

        if (deg == 2) {
            float theta = computeAngle(atoms[nbs[0].first].position, atoms[a].position, atoms[nbs[1].first].position);

            return (theta > kLinearAngleMin) ? AtomValenceState{ 2, 3, false } : AtomValenceState{ 1, 2, false };
        }

        if (deg == 1) return { 2, 3, false };

        return {};
    }

    if (sym == "O" || sym == "S" || sym == "Se") {
        if (deg == 1) return { 1, 2, false };

        if ((deg == 3 || deg == 4) && (sym == "S" || sym == "Se")) {
            return { static_cast<int>(deg) - 2, 2, true };
        }

        return {};
    }

    return {};
}

/// Checks whether a covalent bond may adopt multiple-bond order based on valence state and interatomic distance ratio.
static bool isBondEligibleForPromotion(const BondGraph& g, const std::vector<AtomValenceState>& val, size_t b_idx, float& out_ratio, int& out_max_bo) {
    const auto& bond = g.bonds[b_idx];

    if (g.atoms[bond.i].symbol == "H" || g.atoms[bond.j].symbol == "H") return false;

    if (val[bond.i].unsat <= 0 || val[bond.j].unsat <= 0) return false;

    if (val[bond.i].terminal_o_only && (g.atoms[bond.j].symbol != "O" || g.adj[bond.j].size() != 1)) return false;
    if (val[bond.j].terminal_o_only && (g.atoms[bond.i].symbol != "O" || g.adj[bond.i].size() != 1)) return false;

    float r_sum = 0.01f * (g.atoms[bond.i].covalent + g.atoms[bond.j].covalent);

    out_ratio = r_sum > 0.0f ? bond.dist / r_sum : 1.0f;

    if (out_ratio > kDoubleBondMaxRatio) return false;

    out_max_bo = std::min(val[bond.i].max_bo, val[bond.j].max_bo);

    if (out_max_bo >= 3 && out_ratio >= kTripleBondMaxRatio) out_max_bo = 2;

    return out_max_bo >= 2;
}

/// Runs alternating-path BFS from an unsaturated atom to assign remaining conjugated or aromatic double bonds.
static bool augmentDoubleBondMatching(size_t start, BondGraph& g, const std::vector<int>& edge_max_bo, std::vector<AtomValenceState>& val) {
    size_t n = g.adj.size();

    std::vector<std::pair<size_t, size_t>> parent0(n, { n, n }), parent1(n, { n, n });

    std::vector<bool> vis0(n, false), vis1(n, false);

    std::queue<std::pair<size_t, int>> q;

    q.push({ start, 0 }); vis0[start] = true;

    while (!q.empty()) {
        auto [u, parity] = q.front(); q.pop();

        for (const auto& [v, e] : g.adj[u]) {
            if (edge_max_bo[e] < 2) continue;

            if (parity == 0 && g.bonds[e].order == 1) {
                if (val[v].unsat > 0 && v != start) {
                    g.bonds[e].order = 2;

                    size_t cur_u = u; int cur_par = 0;

                    while (cur_u != start || cur_par != 0) {
                        auto [pu, pe] = (cur_par == 1) ? parent1[cur_u] : parent0[cur_u];

                        g.bonds[pe].order = (cur_par == 1) ? 2 : 1;

                        cur_u = pu; cur_par = 1 - cur_par;
                    }

                    val[start].unsat--; val[v].unsat--;

                    return true;
                }

                if (!vis1[v]) {
                    vis1[v] = true; parent1[v] = { u, e }; q.push({ v, 1 });
                }
            }

            else if (parity == 1 && g.bonds[e].order == 2) {
                if (!vis0[v]) {
                    vis0[v] = true; parent0[v] = { u, e }; q.push({ v, 0 });
                }
            }
        }
    }

    return false;
}

/// Assigns chemically consistent single, double, and triple bond orders via hybridization, distance, and Kekule matching.
static void perceiveBondOrders(const std::vector<Geometry::Atom>& atoms, std::vector<CovalentBond>& bonds) {
    size_t n = atoms.size(), m = bonds.size();

    BondGraph g{ atoms, bonds, BondAdjacency(n) };

    for (size_t e = 0; e < m; ++e) {
        g.adj[bonds[e].i].push_back({ bonds[e].j, e });
        g.adj[bonds[e].j].push_back({ bonds[e].i, e });
    }

    std::vector<AtomValenceState> val(n);

    for (size_t a = 0; a < n; ++a) val[a] = classifyAtomValence(atoms, g.adj, a);

    std::vector<PromotionCandidate> candidates; std::vector<int> edge_max_bo(m, 1);

    for (size_t e = 0; e < m; ++e) {
        float ratio = 1.0f; int max_bo = 1;

        if (isBondEligibleForPromotion(g, val, e, ratio, max_bo)) {
            candidates.push_back({ ratio, e, max_bo }); edge_max_bo[e] = max_bo;
        }
    }

    std::sort(candidates.begin(), candidates.end(), [](const auto& a, const auto& b) { return a.ratio < b.ratio; });

    for (const auto& c : candidates) {
        auto& b = bonds[c.idx];

        bool is_co = g.adj[b.i].size() == 1 && g.adj[b.j].size() == 1 && atoms[b.i].symbol != atoms[b.j].symbol;

        if (is_co && (atoms[b.i].symbol == "O" || atoms[b.j].symbol == "O") && c.ratio < kTripleBondMaxRatio) {
            b.order = 3; val[b.i].unsat = 0; val[b.j].unsat = 0; continue;
        }

        if (c.max_bo >= 3 && val[b.i].unsat >= 2 && val[b.j].unsat >= 2) {
            b.order = 3; val[b.i].unsat -= 2; val[b.j].unsat -= 2;
        }
    }

    for (const auto& c : candidates) {
        auto& b = bonds[c.idx];

        if (b.order == 1 && c.max_bo >= 2 && val[b.i].unsat > 0 && val[b.j].unsat > 0) {
            b.order = 2; val[b.i].unsat--; val[b.j].unsat--;
        }
    }

    for (size_t a = 0; a < n; ++a) {
        while (val[a].unsat > 0 && augmentDoubleBondMatching(a, g, edge_max_bo, val)) {}
    }
}

/// Checks whether two atoms fall within the minimum separation and additive covalent-radii bond cutoff.
static bool isPairBonded(const Geometry::Atom& a, const Geometry::Atom& b, float dist, float tolerance) {
    float r_sum = 0.01f * (a.covalent + b.covalent);

    return dist >= kMinBondDistance && dist < r_sum + tolerance;
}

/// Returns a conservative coordination cap for common light elements, or -1 if uncapped.
static int getMaxCoordination(const std::string& symbol) {
    if (symbol == "H" || symbol == "F") return 2;

    if (symbol == "O") return 3;

    if (symbol == "C" || symbol == "N") return 4;

    return -1;
}

/// Prunes spurious H-H contacts on heavy-bonded hydrogens and caps light-atom over-coordination by bond excess.
static void filterCovalentBonds(const std::vector<Geometry::Atom>& atoms, std::vector<CovalentBond>& raw_bonds) {
    if (raw_bonds.empty()) return;

    std::vector<bool> has_heavy_bond(atoms.size(), false);

    for (const auto& b : raw_bonds) {
        if (atoms[b.i].symbol == "H" && atoms[b.j].symbol != "H") has_heavy_bond[b.i] = true;
        if (atoms[b.j].symbol == "H" && atoms[b.i].symbol != "H") has_heavy_bond[b.j] = true;
    }

    std::sort(raw_bonds.begin(), raw_bonds.end(), [&atoms](const CovalentBond& a, const CovalentBond& b) {
        float ea = a.dist - 0.01f * (atoms[a.i].covalent + atoms[a.j].covalent);
        float eb = b.dist - 0.01f * (atoms[b.i].covalent + atoms[b.j].covalent);

        return ea < eb;
    });

    std::vector<int> degree(atoms.size(), 0); std::vector<CovalentBond> filtered;

    filtered.reserve(raw_bonds.size());

    for (const auto& b : raw_bonds) {
        bool hh_with_heavy = atoms[b.i].symbol == "H" && atoms[b.j].symbol == "H" && (has_heavy_bond[b.i] || has_heavy_bond[b.j]);

        if (hh_with_heavy) continue;

        int max_i = getMaxCoordination(atoms[b.i].symbol);
        int max_j = getMaxCoordination(atoms[b.j].symbol);

        if ((max_i >= 0 && degree[b.i] >= max_i) || (max_j >= 0 && degree[b.j] >= max_j)) continue;

        degree[b.i]++; degree[b.j]++; filtered.push_back(b);
    }

    raw_bonds = std::move(filtered);
}

/// Finds an orthogonal in-plane offset vector for parallel multiple-bond cylinders using bonded neighbors.
static vec3 findBondOffsetAxis(const std::vector<Geometry::Atom>& atoms, size_t i, size_t j, const vec3& v_norm, float tolerance) {
    for (size_t end_idx : { i, j }) {
        for (size_t k = 0; k < atoms.size(); ++k) {
            if (k == i || k == j) continue;

            vec3 ref = atoms[k].position - atoms[end_idx].position;

            float d = length(ref);

            if (isPairBonded(atoms[end_idx], atoms[k], d, tolerance)) {
                vec3 perp = ref - v_norm * dot(ref, v_norm);

                if (length(perp) > 1e-3f) return normalize(perp);
            }
        }
    }

    vec3 fallback = std::abs(v_norm.x) < 0.9f ? vec3(1.0f, 0.0f, 0.0f) : vec3(0.0f, 1.0f, 0.0f);

    return normalize(cross(v_norm, fallback));
}

/// Appends a single cylindrical bond segment transform with endpoint colors between two 3D points.
static void appendBondSegment(std::vector<Geometry::Bond>& bonds, const vec3& p0, const vec3& p1, float radius, const mat4& rot, const vec3& color_a, const vec3& color_b) {
    float half_len = length(p1 - p0) * 0.5f;

    if (half_len < 1e-5f) return;

    mat4 sc = scale(mat4(1.0f), vec3(radius, half_len, radius));

    mat4 tr = translate(mat4(1.0f), (p0 + p1) * 0.5f);

    bonds.push_back({ tr * rot * sc, color_a, color_b });
}

/// Parses natoms XYZ atom lines from a stream, returning an empty geometry if any line is missing or malformed.
Geometry Geometry::load(std::istream& is, int natoms) {
    Geometry geom; std::string line; bool valid = true;

    for (int i = 0; i < natoms; ++i) {
        if (!std::getline(is, line)) return Geometry{};

        std::istringstream iss(line); std::string symbol;

        float x = 0.0f, y = 0.0f, z = 0.0f;

        if (!(iss >> symbol >> x >> y >> z)) { valid = false; continue; }

        geom.atoms.push_back(makeAtom(symbol, vec3(x, y, z)));
    }

    return valid ? geom : Geometry{};
}

/// Parses bare XYZ atom lines without the count and comment header, returning an empty geometry unless every symbol is an element.
Geometry Geometry::loadAtomLines(const std::string& text) {
    std::istringstream is(text); std::string line, lines; int natoms = 0;

    while (std::getline(is, line)) {
        if (line.find_first_not_of(" \t\r") != std::string::npos) { lines += line + '\n'; ++natoms; }
    }

    std::istringstream atom_lines(lines); Geometry geom = load(atom_lines, natoms);

    for (const Atom& atom : geom.atoms) if (get_atom_info(atom.symbol).z == 0) return Geometry{};

    return geom;
}

/// Replaces the atom collection in the geometry and marks cached GPU instance buffers dirty.
void Geometry::setAtoms(std::vector<Atom> new_atoms) {
    atoms = std::move(new_atoms); thawBonds();

    markDirty();
}

/// Calculates the geometric centroid of all atoms in the geometry.
vec3 Geometry::getCenter() const {
    if (atoms.empty()) return vec3(0.0f);

    vec3 center(0.0f);

    for (const auto& atom : atoms) {
        center += atom.position;
    }

    return center / static_cast<float>(atoms.size());
}

/// Translates all atom positions by a spatial offset vector.
void Geometry::moveBy(const vec3& offset) {
    for (auto& atom : atoms) {
        atom.position += offset;
    }

    markDirty();
}

/// Translates the atoms at the specified indices by a spatial offset vector.
void Geometry::moveAtoms(const std::vector<int>& indices, const vec3& offset) {
    bool moved = false;

    for (int idx : indices) {
        if (idx >= 0 && idx < static_cast<int>(atoms.size())) {
            atoms[idx].position += offset; moved = true;
        }
    }

    if (moved) markDirty();
}

/// Appends a new atom with the given chemical symbol and Cartesian position, returning its index.
int Geometry::addAtom(const std::string& symbol, const vec3& position) {
    atoms.push_back(makeAtom(symbol, position)); thawBonds(); markDirty();

    return static_cast<int>(atoms.size()) - 1;
}

/// Returns the unscaled rendered sphere radius of an atom of the given element.
float Geometry::elementRadius(const std::string& symbol) {
    return kAtomSizeFactor * get_atom_info(symbol).radius;
}

/// Replaces the element of an atom, updating its color and radii from the periodic table.
void Geometry::setElement(int index, const std::string& symbol) {
    if (index < 0 || index >= static_cast<int>(atoms.size())) return;

    atoms[index] = makeAtom(symbol, atoms[index].position); markDirty();
}

/// Removes the atoms at the specified indices from the geometry.
void Geometry::removeAtoms(const std::vector<int>& indices) {
    if (indices.empty() || atoms.empty()) return;

    std::vector<bool> remove_mask(atoms.size(), false);

    bool any_removed = false;

    for (int idx : indices) {
        if (idx >= 0 && idx < static_cast<int>(atoms.size())) {
            remove_mask[idx] = true; any_removed = true;
        }
    }

    if (!any_removed) return;

    std::vector<Atom> kept;

    kept.reserve(atoms.size());

    for (size_t i = 0; i < atoms.size(); ++i) {
        if (!remove_mask[i]) kept.push_back(std::move(atoms[i]));
    }

    atoms = std::move(kept); thawBonds();

    markDirty();
}

/// Records the current atom positions as the baseline geometry for resetting.
void Geometry::saveInitialPositions() {
    initial_atoms = atoms;
}

/// Restores atom positions to their recorded baseline coordinates.
void Geometry::resetPositions() {
    atoms = initial_atoms; thawBonds();

    markDirty();
}

/// Checks whether a loaded baseline exists and the current atoms differ from it in count, element, or position.
bool Geometry::canReset() const {
    if (initial_atoms.empty()) return false;

    if (atoms.size() != initial_atoms.size()) return true;

    for (size_t i = 0; i < atoms.size(); ++i) {
        if (atoms[i].symbol != initial_atoms[i].symbol || atoms[i].position != initial_atoms[i].position) return true;
    }

    return false;
}

/// Evaluates pairwise covalent bonds, prunes valence-exceeding contacts, and perceives their orders unless every bond stays single.
static std::vector<CovalentBond> perceiveBonds(const std::vector<Geometry::Atom>& atoms, float tolerance, bool orders) {
    size_t n = atoms.size();

    std::vector<CovalentBond> raw_bonds;

    if (n < 2) return raw_bonds;

    raw_bonds.reserve(n * 2);

    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            vec3 vec = atoms[j].position - atoms[i].position;

            float dist = length(vec);

            if (isPairBonded(atoms[i], atoms[j], dist, tolerance)) {
                raw_bonds.push_back({ i, j, dist, vec, 1 });
            }
        }
    }

    filterCovalentBonds(atoms, raw_bonds);

    if (orders && !raw_bonds.empty()) perceiveBondOrders(atoms, raw_bonds);

    return raw_bonds;
}

/// Returns atom indices reachable from seeds in the covalent bond graph without traversing blocked atoms.
std::vector<int> Geometry::getConnectedSubtree(const std::vector<int>& seeds, const std::vector<int>& blocked, float tolerance) const {
    int n = static_cast<int>(atoms.size());

    std::vector<bool> visited(n, false);

    for (int b : blocked) if (b >= 0 && b < n) visited[b] = true;

    std::vector<int> result; std::queue<int> q;

    for (int s : seeds) if (s >= 0 && s < n && !visited[s]) {
        visited[s] = true; result.push_back(s); q.push(s);
    }

    if (q.empty()) return result;

    const std::vector<std::vector<int>>& neighbors = perceiveValence(tolerance).neighbors;

    while (!q.empty()) {
        int u = q.front(); q.pop();

        for (int v : neighbors[u]) if (!visited[v]) {
            visited[v] = true; result.push_back(v); q.push(v);
        }
    }

    return result;
}

/// Perceives the covalent neighbors and bond orders of every atom, cached until the atoms or the bond tolerance change.
const Geometry::Valence& Geometry::perceiveValence(float tolerance) const {
    if (valence_revision == revision && valence_tolerance == tolerance) return cached_valence;

    Valence& valence = cached_valence; valence_revision = revision; valence_tolerance = tolerance;

    valence = { std::vector<std::vector<int>>(atoms.size()), std::vector<int>(atoms.size(), 0) };

    for (const CovalentBond& bond : perceiveBonds(atoms, tolerance, true)) {
        valence.neighbors[bond.i].push_back(static_cast<int>(bond.j)); valence.order_sum[bond.i] += bond.order;
        valence.neighbors[bond.j].push_back(static_cast<int>(bond.i)); valence.order_sum[bond.j] += bond.order;

        valence.links.push_back({ static_cast<int>(bond.i), static_cast<int>(bond.j), bond.order });
    }

    return valence;
}

/// Fixes the current bond list so that rebinding during a drag only moves the cylinders without changing the topology.
void Geometry::freezeBonds(const BondSettings& settings) {
    const std::vector<CovalentBond> raw_bonds = perceiveBonds(atoms, settings.tolerance, settings.style == BondStyle::Multiple);

    frozen_bonds.clear(); bonds_frozen = true;

    for (const CovalentBond& bond : raw_bonds) frozen_bonds.push_back({ bond.i, bond.j, bond.order });
}

/// Adopts the frozen bond list of a reference frame with the same atoms, or perceives its own bonds if the atom count differs.
void Geometry::copyFrozenBonds(const Geometry& reference) {
    if (atoms.size() != reference.atoms.size()) return thawBonds();

    frozen_bonds = reference.frozen_bonds; bonds_frozen = true;
}

/// Returns the transform of a unit bond cylinder spanning two points with the given radius.
mat4 bondModel(const vec3& p0, const vec3& p1, float radius) {
    const vec3 v = p1 - p0; const float len = length(v);

    return translate(mat4(1.0f), (p0 + p1) * 0.5f) * computeBondRotation(v / len) * scale(mat4(1.0f), vec3(radius, len * 0.5f, radius));
}

/// Computes covalent bond connectivity models based on pairwise covalent radii, tolerance, and active bond style.
void Geometry::rebind(const BondSettings& settings) {
    const float tolerance = settings.tolerance, bond_size = settings.radius; const BondStyle bond_style = settings.style;

    bonds.clear();

    bonds_dirty = true;

    if (atoms.size() < 2) return;

    std::vector<CovalentBond> raw_bonds;

    for (const FrozenBond& frozen : frozen_bonds) {
        const vec3 vec = atoms[frozen.j].position - atoms[frozen.i].position; const float dist = length(vec);

        if (dist > 1e-6f) raw_bonds.push_back({ frozen.i, frozen.j, dist, vec, frozen.order });
    }

    if (!bonds_frozen) raw_bonds = perceiveBonds(atoms, tolerance, bond_style == BondStyle::Multiple);

    constexpr int kDashes = 7; constexpr float kDuty = 0.55f;

    bonds.reserve(raw_bonds.size() * (bond_style == BondStyle::Dashed ? kDashes : 2));

    for (const auto& rb : raw_bonds) {
        vec3 pi = atoms[rb.i].position, pj = atoms[rb.j].position;
        vec3 ca = atoms[rb.i].color,    cb = atoms[rb.j].color;

        vec3 v_norm = rb.vec / rb.dist; mat4 rot = computeBondRotation(v_norm);

        if (bond_style == BondStyle::Dashed) {
            float step = 1.0f / static_cast<float>(kDashes), dash = step * kDuty, margin = (step - dash) * 0.5f;

            for (int s = 0; s < kDashes; ++s) {
                float u0 = static_cast<float>(s) * step + margin, u1 = u0 + dash;

                vec3 c0 = ca + (cb - ca) * u0, c1 = ca + (cb - ca) * u1;

                appendBondSegment(bonds, pi + rb.vec * u0, pi + rb.vec * u1, bond_size * 0.75f, rot, c0, c1);
            }
        }

        else if (bond_style == BondStyle::Multiple && rb.order > 1) {
            vec3 off_dir = findBondOffsetAxis(atoms, rb.i, rb.j, v_norm, tolerance);

            if (rb.order == 2) {
                vec3 off = off_dir * (bond_size * 0.75f);

                appendBondSegment(bonds, pi + off, pj + off, bond_size * 0.55f, rot, ca, cb);
                appendBondSegment(bonds, pi - off, pj - off, bond_size * 0.55f, rot, ca, cb);
            }

            else {
                vec3 off = off_dir * (bond_size * 1.05f);

                appendBondSegment(bonds, pi,       pj,       bond_size * 0.45f, rot, ca, cb);
                appendBondSegment(bonds, pi + off, pj + off, bond_size * 0.45f, rot, ca, cb);
                appendBondSegment(bonds, pi - off, pj - off, bond_size * 0.45f, rot, ca, cb);
            }
        }

        else {
            appendBondSegment(bonds, pi, pj, bond_size, rot, ca, cb);
        }
    }
}

/// Rebuilds the cached atom and bond instance transforms when the atoms, bonds, or rendering parameters changed.
void Geometry::prepareInstances(const RenderParams& params) const {
    static uint64_t next_revision = 0;

    const bool scale_changed = (cached_atom_scale != params.atom_scale) || (cached_fixed_atom_radius != params.fixed_atom_radius);

    if (atoms_dirty || scale_changed || cached_atom_instances.size() != atoms.size()) {
        cached_atom_instances.clear(); cached_atom_instances.reserve(atoms.size());

        for (const auto& atom : atoms) {
            const float r = params.fixed_atom_radius > 0.0f ? params.fixed_atom_radius : atom.radius * params.atom_scale;

            cached_atom_instances.push_back({ scale(translate(mat4(1.0f), atom.position), vec3(r)), atom.color, atom.color });
        }

        cached_atom_scale = params.atom_scale; cached_fixed_atom_radius = params.fixed_atom_radius;

        atoms_dirty = false; atoms_upload = true; instance_revision = ++next_revision;
    }

    if (!params.show_bonds) return;

    const bool style_changed = (cached_gradient_bonds != params.gradient_bonds) || (cached_bond_color != params.bond_color);

    if (bonds_dirty || style_changed || cached_bond_instances.size() != bonds.size()) {
        cached_bond_instances.clear(); cached_bond_instances.reserve(bonds.size());

        for (const auto& bond : bonds) {
            const vec3 ca = params.gradient_bonds ? bond.color_a : params.bond_color;
            const vec3 cb = params.gradient_bonds ? bond.color_b : params.bond_color;

            cached_bond_instances.push_back({ bond.model, ca, cb });
        }

        cached_gradient_bonds = params.gradient_bonds; cached_bond_color = params.bond_color;

        bonds_dirty = false; bonds_upload = true; instance_revision = ++next_revision;
    }
}

/// Renders atoms as spheres and covalent bonds as cylinders using instanced draw calls, invoking the callback before the bonds.
void Geometry::render(const Mesh& sphere, const Mesh& cylinder, const RenderParams& params, const std::function<void()>& before_bonds) const {
    prepareInstances(params);

    if (!atoms.empty()) sphere.renderInstanced(cached_atom_instances.data(), cached_atom_instances.size(), atoms_upload);

    atoms_upload = false;

    if (!params.show_bonds || bonds.empty()) return;

    if (before_bonds) before_bonds();

    cylinder.renderInstanced(cached_bond_instances.data(), cached_bond_instances.size(), bonds_upload); bonds_upload = false;
}

/// Exports the shifted Cartesian coordinates of the requested atoms to an XYZ stream.
void Geometry::save(std::ostream& os, const vec3& shift, const std::vector<size_t>& atom_order) const {
    const size_t count = atom_order.empty() ? atoms.size() : atom_order.size();

    os << count << "\n" << comment << "\n";

    char buf[128];

    for (size_t i = 0; i < count; ++i) {
        const auto& atom = atoms.at(atom_order.empty() ? i : atom_order[i]);

        vec3 p = atom.position + shift;

        double x = static_cast<double>(p.x), y = static_cast<double>(p.y), z = static_cast<double>(p.z);

        std::snprintf(buf, sizeof(buf), "%2s %20.14f %20.14f %20.14f\n", atom.symbol.c_str(), x, y, z);

        os << buf;
    }
}

/// Saves the requested shifted Cartesian coordinates as an XYZ file.
bool Geometry::save(const std::string& filename, const vec3& shift, const std::vector<size_t>& atom_order) const {
    if (!atom_order.empty() && *std::max_element(atom_order.begin(), atom_order.end()) >= atoms.size()) return false;

    std::ofstream file(nativePath(filename));

    if (!file) {
        std::cerr << "FAILED TO OPEN '" << filename << "' GEOMETRY FILE FOR WRITING" << std::endl;

        return false;
    }

    save(file, shift, atom_order);

    file.close();

    return static_cast<bool>(file);
}

/// Reads a multi-frame molecular trajectory file from disk and calculates covalent connectivity.
Trajectory Trajectory::load(const std::string& filename, const BondSettings& settings) {
    std::ifstream file(nativePath(filename));

    return file ? load(file, filename, settings) : Trajectory{};
}

/// Reads the consecutive XYZ frames of a stream, naming the source in warnings, and calculates covalent connectivity.
Trajectory Trajectory::load(std::istream& is, const std::string& source, const BondSettings& settings) {
    Trajectory traj; std::string line;

    while (std::getline(is, line)) {
        std::istringstream iss(line);

        int natoms = 0;

        if (!(iss >> natoms) || natoms <= 0) continue;

        std::string comment;

        if (!std::getline(is, comment)) break;

        Geometry geom = Geometry::load(is, natoms);

        if (static_cast<int>(geom.getAtoms().size()) != natoms) {
            std::cerr << "SKIPPING MALFORMED FRAME " << traj.geoms.size() + 1 << " IN '" << source << "' STRUCTURE FILE" << std::endl;

            continue;
        }

        geom.setComment(comment);

        traj.geoms.push_back(std::move(geom));
    }

    if (!traj.geoms.empty()) {
        vec3 offset = -traj.geoms[0].getCenter();

        traj.center_offset = offset;

        for (auto& g : traj.geoms) {
            g.moveBy(offset);
            g.saveInitialPositions();
        }

        traj.rebind(settings);

        traj.resetClock();
    }

    return traj;
}

/// Centers a single molecular geometry and wraps it into a single-frame trajectory with connectivity.
Trajectory Trajectory::fromGeometry(Geometry geom, const BondSettings& settings) {
    Trajectory traj;

    traj.center_offset = -geom.getCenter();

    geom.moveBy(traj.center_offset); geom.saveInitialPositions();

    geom.rebind(settings);

    traj.geoms.push_back(std::move(geom));

    traj.resetClock();

    return traj;
}

/// Resets the trajectory playback frame timer and sub-frame accumulator.
void Trajectory::resetClock() {
    timestamp = std::chrono::high_resolution_clock::now();

    time_accumulator_ms = 0.0;
}

/// Pauses the playback and advances or rewinds the active frame by the specified frame count.
void Trajectory::stepFrame(int delta) {
    if (geoms.empty()) return;

    int n = static_cast<int>(geoms.size());

    frame = (frame + delta) % n;

    if (frame < 0) frame += n;

    paused = true; resetClock();
}

/// Toggles between playback and paused states, restarting a trajectory that is played once from its last frame.
void Trajectory::togglePause() {
    if (paused && loop_mode == LoopMode::Once && frame == frameCount() - 1) setFrame(0);

    paused = !paused;
}

/// Pauses the playback and sets the active trajectory frame index clamped to the existing frames.
void Trajectory::setFrame(int f) {
    if (geoms.empty()) return;

    int n = static_cast<int>(geoms.size());

    frame = std::clamp(f, 0, n - 1);

    paused = true; resetClock();
}

/// Multiplies playback frame delay by a scaling factor.
void Trajectory::adjustSpeed(float factor) {
    wait_ms = std::clamp(wait_ms * factor, 1000.0f / static_cast<float>(kMaxFps), 1000.0f / static_cast<float>(kMinFps));
}

/// Recomputes covalent bond connectivity models across all frames, locking them to the first frame's bonds if requested.
void Trajectory::rebind(const BondSettings& settings) {
    const bool lock = settings.lock_first && geoms.size() > 1;

    if (lock || bonds_locked) for (auto& g : geoms) g.thawBonds();

    if (lock) geoms[0].freezeBonds(settings);

    for (size_t f = 1; lock && f < geoms.size(); ++f) geoms[f].copyFrozenBonds(geoms[0]);

    bonds_locked = lock;

    for (auto& g : geoms) {
        g.rebind(settings);
    }
}

/// Returns a mutable pointer to the active geometry frame, creating an empty frame if needed.
Geometry* Trajectory::ensureCurrentGeometry() {
    if (geoms.empty()) {
        geoms.emplace_back();

        frame = 0;

        resetClock();
    }

    return &geoms.at(frame);
}

/// Removes all geometry frames and resets trajectory playback state to an empty timeline.
void Trajectory::clear() {
    geoms.clear();

    center_offset = vec3(0.0f);

    frame = 0; paused = false; direction = 1;

    resetClock();
}

/// Advances frame timing to update the active trajectory frame index when unpaused.
void Trajectory::advancePlayback() {
    if (geoms.empty()) return;

    if (!paused && geoms.size() > 1) {
        auto now = std::chrono::high_resolution_clock::now();

        double elapsed = std::chrono::duration<double, std::milli>(now - timestamp).count();

        timestamp = now;

        time_accumulator_ms += elapsed;

        if (time_accumulator_ms >= wait_ms) {
            int advance = static_cast<int>(time_accumulator_ms / wait_ms);
            time_accumulator_ms -= static_cast<double>(advance) * wait_ms;

            int n = static_cast<int>(geoms.size());

            if (loop_mode == LoopMode::Loop) {
                frame = (frame + advance) % n;
            }

            else if (loop_mode == LoopMode::PingPong) {
                int period = 2 * (n - 1), phase = (direction > 0 ? frame : period - frame);

                phase = (phase + advance % period) % period;

                direction = phase < n - 1 ? 1 : -1;

                frame = phase < n - 1 ? phase : period - phase;
            }

            else if (loop_mode == LoopMode::Once) {
                if (frame + advance >= n - 1) {
                    frame = n - 1; paused = true; time_accumulator_ms = 0.0;
                }

                else {
                    frame += advance;
                }
            }
        }
    }

    else {
        resetClock();
    }
}

/// Checks whether every frame has the reference atom count and element at each index.
bool Trajectory::hasSameAtomLayout(const Geometry& reference) const {
    const auto& atoms = reference.getAtoms();

    return std::all_of(geoms.begin(), geoms.end(), [&atoms](const Geometry& geom) {
        const auto& frame_atoms = geom.getAtoms();

        return std::equal(atoms.begin(), atoms.end(), frame_atoms.begin(), frame_atoms.end(), [](const auto& a, const auto& b) {
            return a.symbol == b.symbol;
        });
    });
}

/// Exports every trajectory frame using a common atom order.
void Trajectory::save(std::ostream& os, const std::vector<size_t>& atom_order) const {
    for (const auto& geom : geoms) {
        geom.save(os, -center_offset, atom_order);
    }
}

/// Saves every trajectory frame after checking that its atoms support the requested order.
bool Trajectory::save(const std::string& filename, const std::vector<size_t>& atom_order) const {
    if (geoms.empty()) return false;

    if (!atom_order.empty()) {
        if (*std::max_element(atom_order.begin(), atom_order.end()) >= geoms.front().getAtoms().size()) return false;

        if (!hasSameAtomLayout(geoms.front())) return false;
    }

    std::ofstream file(nativePath(filename));

    if (!file) {
        std::cerr << "FAILED TO OPEN '" << filename << "' TRAJECTORY FILE FOR WRITING" << std::endl;

        return false;
    }

    save(file, atom_order); file.close();

    return static_cast<bool>(file);
}
