/// Implements the valence force field and steepest descent minimizer that tidy molecules built in the viewer edit mode.
#include "viewer_forcefield.hpp"
#include "viewer_build.hpp"
#include "viewer_ptable.hpp"

#include <algorithm>
#include <cmath>

/// Harmonic bond stretch between two atoms toward the covalent length of the perceived bond order.
struct StretchTerm {
    int i; int j; float r0;
};

/// Bend of the angle between two neighbors of a center atom toward the cosine of its VSEPR angle.
struct BendTerm {
    int center; int a; int b; float cos0;
};

/// Periodic torsion i-j-k-l about bond j-k with energy (v/2)(1 + sign cos(n phi)), staggering sp3 (n = 3) or flattening sp2 (n = 2).
struct TorsionTerm {
    int i; int j; int k; int l; float v; float sign; int n;
};

/// Bonded terms, per-atom clash contact radii, and the 1-2 and 1-3 neighbors excluded from clash repulsion.
struct ForceField {
    std::vector<StretchTerm> stretches; std::vector<BendTerm> bends; std::vector<TorsionTerm> torsions;

    std::vector<float> contact; std::vector<std::vector<int>> excluded;
};

static constexpr float kStretch = 1.0f, kBend = 0.5f, kTorsion = 0.05f, kClash = 1.0f;

/// Builds the stretch, bend, and clash terms from the perceived bonds, bond orders, and electron domains of every atom.
static ForceField buildForceField(const std::vector<Geometry::Atom>& atoms, const Geometry::Valence& valence) {
    static constexpr float kOrderFactor[] = { 1.00f, 0.88f, 0.79f };

    ForceField ff; ff.excluded = valence.neighbors; std::vector<int> domains(atoms.size());

    for (const Geometry::Valence::Link& link : valence.links) {
        const float r0 = 0.01f * (atoms[link.i].covalent + atoms[link.j].covalent) * kOrderFactor[std::clamp(link.order, 1, 3) - 1];

        ff.stretches.push_back({ link.i, link.j, r0 });
    }

    for (int c = 0; c < static_cast<int>(atoms.size()); ++c) {
        const std::vector<int>& nb = valence.neighbors[c]; const int deg = static_cast<int>(nb.size());

        const AtomInfo& info = get_atom_info(atoms[c].symbol);

        const int open = std::max(0, info.valence - valence.order_sum[c]);

        domains[c] = info.valence > 0 ? std::clamp(deg + open + info.lone_pairs, deg, std::max(4, deg)) : deg;

        ff.contact.push_back(0.01f * atoms[c].covalent + 0.5f);

        if (deg < 2 || deg > 4) continue;

        const float cos0 = std::cos(idealBondAngle(domains[c]));

        for (int a = 0; a < deg; ++a) for (int b = a + 1; b < deg; ++b) {
            ff.bends.push_back({ c, nb[a], nb[b], cos0 });

            ff.excluded[nb[a]].push_back(nb[b]); ff.excluded[nb[b]].push_back(nb[a]);
        }
    }

    for (const Geometry::Valence::Link& link : valence.links) {
        const std::vector<int>& nj = valence.neighbors[link.i]; const std::vector<int>& nk = valence.neighbors[link.j];

        const int dj = domains[link.i], dk = domains[link.j];

        const bool planar = dj >= 3 && dk >= 3 && (link.order == 2 || (dj == 3 && dk == 3)), staggered = dj == 4 && dk == 4;

        if ((!planar && !staggered) || nj.size() < 2 || nk.size() < 2) continue;

        const float v = kTorsion / static_cast<float>((nj.size() - 1) * (nk.size() - 1));

        for (int a : nj) for (int d : nk) {
            if (a == link.j || d == link.i || a == d) continue;

            ff.torsions.push_back({ a, link.i, link.j, d, v, planar ? -1.0f : 1.0f, planar ? 2 : 3 });
        }
    }

    return ff;
}

/// Adds the energy of a periodic torsion and its gradient from the Blondel-Karplus derivatives of the dihedral angle.
static float addTorsion(const TorsionTerm& t, const std::vector<vec3>& x, std::vector<vec3>& g) {
    const vec3 f = x[t.i] - x[t.j], b2 = x[t.j] - x[t.k], h = x[t.l] - x[t.k];

    const vec3 a = cross(f, b2), b = cross(h, b2); const float aa = dot(a, a), bb = dot(b, b), lg = length(b2);

    if (aa < 1e-8f || bb < 1e-8f || lg < 1e-6f) return 0.0f;

    const float phi = std::atan2(dot(cross(b, a), b2) / lg, dot(a, b)), n = static_cast<float>(t.n);

    const float de = -0.5f * t.v * t.sign * n * std::sin(n * phi), fg = dot(f, b2) / (aa * lg), hg = dot(h, b2) / (bb * lg);

    const vec3 di = a * (-lg / aa), dl = b * (lg / bb), dj = a * (lg / aa + fg) - b * hg, dk = b * (hg - lg / bb) - a * fg;

    g[t.i] += di * de; g[t.j] += dj * de; g[t.k] += dk * de; g[t.l] += dl * de;

    return 0.5f * t.v * (1.0f + t.sign * std::cos(n * phi));
}

/// Evaluates the force field energy at the positions and stores its Cartesian gradient.
static float evaluate(const ForceField& ff, const std::vector<vec3>& x, std::vector<vec3>& g) {
    std::fill(g.begin(), g.end(), vec3(0.0f)); float energy = 0.0f;

    for (const StretchTerm& s : ff.stretches) {
        const vec3 d = x[s.i] - x[s.j]; const float r = length(d), dr = r - s.r0;

        if (r < 1e-6f) continue;

        energy += kStretch * dr * dr; const vec3 f = d * (2.0f * kStretch * dr / r); g[s.i] += f; g[s.j] = g[s.j] - f;
    }

    for (const BendTerm& t : ff.bends) {
        const vec3 u = x[t.a] - x[t.center], v = x[t.b] - x[t.center]; const float lu = length(u), lv = length(v);

        if (lu < 1e-6f || lv < 1e-6f) continue;

        const float c = dot(u, v) / (lu * lv), dc = c - t.cos0, k = 2.0f * kBend * dc;

        const vec3 ga = (v / (lu * lv) - u * (c / (lu * lu))) * k, gb = (u / (lu * lv) - v * (c / (lv * lv))) * k;

        energy += kBend * dc * dc; g[t.a] += ga; g[t.b] += gb; g[t.center] = g[t.center] - ga - gb;
    }

    for (const TorsionTerm& t : ff.torsions) energy += addTorsion(t, x, g);

    for (int i = 0; i < static_cast<int>(x.size()); ++i) for (int j = i + 1; j < static_cast<int>(x.size()); ++j) {
        const vec3 d = x[i] - x[j]; const float r = length(d), dr = ff.contact[i] + ff.contact[j] - r;

        if (dr <= 0.0f || r < 1e-6f || std::find(ff.excluded[i].begin(), ff.excluded[i].end(), j) != ff.excluded[i].end()) continue;

        energy += kClash * dr * dr; const vec3 f = d * (-2.0f * kClash * dr / r); g[i] += f; g[j] = g[j] - f;
    }

    return energy;
}

/// Minimizes bond stretches, VSEPR angle bends, staggering and planarity torsions, and soft clash repulsion, returning the steps taken.
int relaxGeometry(std::vector<Geometry::Atom>& atoms, const Geometry::Valence& valence) {
    const ForceField ff = buildForceField(atoms, valence); const size_t n = atoms.size();

    std::vector<vec3> x(n), g(n), trial(n), trial_g(n);

    for (size_t i = 0; i < n; ++i) x[i] = atoms[i].position;

    float step = 0.05f, energy = evaluate(ff, x, g); int it = 0;

    for (; it < 500; ++it) {
        float gmax = 0.0f;

        for (size_t i = 0; i < n; ++i) gmax = std::max(gmax, length(g[i]));

        if (gmax < 1e-3f) break;

        for (size_t i = 0; i < n; ++i) trial[i] = x[i] - g[i] * (step / gmax);

        const float trial_energy = evaluate(ff, trial, trial_g);

        if (trial_energy < energy) {
            x.swap(trial); g.swap(trial_g); energy = trial_energy; step = std::min(step * 1.2f, 0.2f);
        }

        else if ((step *= 0.5f) < 1e-5f) break;
    }

    for (size_t i = 0; i < n; ++i) atoms[i].position = x[i];

    return it;
}
