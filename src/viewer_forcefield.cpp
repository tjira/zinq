/// Implements the Universal Force Field and the L-BFGS minimizer that tidy molecules built in the viewer edit mode.
#include "viewer_forcefield.hpp"
#include "viewer_ptable.hpp"
#include "viewer_uff_params.hpp"
#include "viewer_uff_typing.hpp"

#include <algorithm>
#include <cmath>

/// Harmonic bond stretch E = (k/2)(r - r0)^2 with the UFF rest length and force constant 2G Zi Zj / r0^3 in kcal/mol and Angstrom.
struct StretchTerm {
    int i; int j; float k; float r0;
};

/// Angle bend between two neighbors of a center atom written as a quartic polynomial in the cosine of the angle.
struct BendTerm {
    int center; int a; int b; float poly[5];
};

/// Periodic torsion i-j-k-l about bond j-k with energy (v/2)(1 + sign cos(n phi)), where sign = -cos(n phi0).
struct TorsionTerm {
    int i; int j; int k; int l; float v; float sign; int n;
};

/// Wilson inversion E = k (c0 + c1 cos w + c2 cos 2w) of the bond center-l against the plane spanned by the bonds center-i and center-k.
struct InversionTerm {
    int i; int center; int k; int l; float k_inv; float c0; float c1; float c2;
};

/// Bonded terms, per-atom vdW distances and well depths, and the sorted 1-2 and 1-3 neighbors excluded from the vdW interaction.
struct ForceField {
    std::vector<StretchTerm> stretches; std::vector<BendTerm> bends;

    std::vector<TorsionTerm> torsions; std::vector<InversionTerm> inversions;

    std::vector<float> vdw_x; std::vector<float> vdw_d; std::vector<std::vector<int>> excluded;
};

/// Last position and gradient differences of the L-BFGS inverse Hessian with their inverse curvatures 1 / (s . y).
struct History {
    std::vector<std::vector<vec3>> s; std::vector<std::vector<vec3>> y; std::vector<float> rho;
};

/// Coulomb constant of the UFF force constants in kcal A / mol, and proportionality constant of the bond order correction.
static constexpr float kG = 332.06f, kLambda = 0.1332f;

/// Multiple of the van der Waals distance x_ij beyond which the van der Waals interaction is neglected.
static constexpr float kVdwCutoff = 4.0f;

/// Largest gradient of a relaxed geometry, largest displacement of an atom per step, and displacement off saddle points.
static constexpr float kGradientTolerance = 0.01f, kMaxDisplacement = 0.3f, kSaddleKick = 0.02f;

/// Energy change in kcal/mol below which the relaxation stops.
static constexpr double kEnergyTolerance = 1e-7;

/// Most relaxation steps, and number of steps remembered by the L-BFGS inverse Hessian.
static constexpr int kMaxSteps = 2000, kMemory = 8;

/// Returns the UFF rest length from the radii, the Pauling bond order correction, and the O'Keefe-Breese electronegativity correction.
static float restLength(const UffType& a, const UffType& b, float order) {
    const float ri = a.r1, rj = b.r1, d = std::sqrt(a.chi) - std::sqrt(b.chi);

    return ri + rj - kLambda * (ri + rj) * std::log(order) - ri * rj * d * d / (a.chi * ri + b.chi * rj);
}

/// Returns the UFF angle force constant from the generalized Badger rule for the 1-3 distance at the natural angle of the center.
static float angleForceConstant(const UffType& a, const UffType& c, const UffType& b, float order_a, float order_b) {
    const float r12 = restLength(a, c, order_a), r23 = restLength(c, b, order_b), cos0 = std::cos(radians(c.theta0));

    const float r13sq = r12 * r12 + r23 * r23 - 2.0f * r12 * r23 * cos0, r13 = std::sqrt(r13sq);

    return 2.0f * kG * a.Z1 * b.Z1 / std::pow(r13, 5.0f) * (3.0f * r12 * r23 * (1.0f - cos0 * cos0) - r13sq * cos0);
}

/// Returns whether an element sits in group 16, whose single bonds get the special UFF torsion barriers.
static bool isGroup16(const std::string& symbol) {
    return symbol == "O" || symbol == "S" || symbol == "Se" || symbol == "Te" || symbol == "Po";
}

/// Adds the bond stretches of all typed bonded pairs.
static void addStretches(ForceField& ff, const UffTyping& typing) {
    for (int a = 0; a < static_cast<int>(typing.types.size()); ++a) for (const UffBond& bond : typing.bonds[a]) {
        if (bond.atom < a || typing.types[a] < 0 || typing.types[bond.atom] < 0) continue;

        const UffType& ta = kUffTypes[typing.types[a]]; const UffType& tb = kUffTypes[typing.types[bond.atom]];

        const float r0 = restLength(ta, tb, bond.order);

        ff.stretches.push_back({ a, bond.atom, 2.0f * kG * ta.Z1 * tb.Z1 / (r0 * r0 * r0), r0 });
    }
}

/// Adds the Fourier bend of a general center, or (1 - cos n theta) / n^2 for linear, trigonal, and square or octahedral centers.
static void addBends(ForceField& ff, const UffTyping& typing) {
    for (int c = 0; c < static_cast<int>(typing.types.size()); ++c) {
        const std::vector<UffBond>& nb = typing.bonds[c]; const int deg = static_cast<int>(nb.size());

        for (int p = 0; p < deg; ++p) for (int q = p + 1; q < deg; ++q) {
            const int a = nb[p].atom, b = nb[q].atom; ff.excluded[a].push_back(b); ff.excluded[b].push_back(a);

            if (typing.types[c] < 0 || typing.types[a] < 0 || typing.types[b] < 0) continue;

            const UffType& tc = kUffTypes[typing.types[c]]; const char geometry = uffGeometry(tc);

            const float k = angleForceConstant(kUffTypes[typing.types[a]], tc, kUffTypes[typing.types[b]], nb[p].order, nb[q].order);

            const float cos0 = std::cos(radians(tc.theta0)), c2 = 1.0f / (4.0f * std::max(1.0f - cos0 * cos0, 1e-8f));

            BendTerm term = { c, a, b, { k * (c2 * (2.0f * cos0 * cos0 + 1.0f) - c2), -4.0f * k * c2 * cos0, 2.0f * k * c2, 0.0f, 0.0f } };

            if (tc.theta0 > 179.0f) term = { c, a, b, { k, k, 0.0f, 0.0f, 0.0f } };

            const bool trigonal = (geometry == '2' || geometry == 'R') && std::fabs(tc.theta0 - 120.0f) < 0.1f;

            if (trigonal) term = { c, a, b, { k / 9.0f, k / 3.0f, 0.0f, -4.0f * k / 9.0f, 0.0f } };

            if (std::fabs(tc.theta0 - 90.0f) < 0.1f && deg >= 4) term = { c, a, b, { 0.0f, 0.0f, 0.5f * k, 0.0f, -0.5f * k } };

            ff.bends.push_back(term);
        }
    }
}

/// Adds the UFF torsion of one dihedral about the bond j-k from the hybridizations, group 16 rules, and the sp2 character of its end atoms.
static void addTorsion(ForceField& ff, const UffTyping& typing, const std::vector<Geometry::Atom>& atoms, const int (&d)[4], float order, float scale) {
    const UffType& tj = kUffTypes[typing.types[d[1]]]; const UffType& tk = kUffTypes[typing.types[d[2]]];

    const auto sp2 = [&](int a) { const char g = uffGeometry(kUffTypes[typing.types[a]]); return g == '2' || g == 'R'; };

    const bool sp2j = sp2(d[1]), sp2k = sp2(d[2]), end_sp2 = (sp2j && sp2(d[0])) || (sp2k && sp2(d[3]));

    const bool o16j = isGroup16(atoms[d[1]].symbol), o16k = isGroup16(atoms[d[2]].symbol);

    const float eq17 = 5.0f * std::sqrt(tj.U1 * tk.U1) * (1.0f + 4.18f * std::log(order));

    TorsionTerm t = { d[0], d[1], d[2], d[3], 1.0f, -1.0f, 6 };

    if (!sp2j && !sp2k) {
        const float vj = atoms[d[1]].symbol == "O" ? 2.0f : 6.8f, vk = atoms[d[2]].symbol == "O" ? 2.0f : 6.8f;

        t.v = std::sqrt(tj.V1 * tk.V1); t.sign = 1.0f; t.n = 3;

        if (order == 1.0f && o16j && o16k) { t.v = std::sqrt(vj * vk); t.n = 2; }
    }

    else if (sp2j && sp2k) { t.v = eq17; t.sign = -1.0f; t.n = 2; }

    else if (order == 1.0f && ((!sp2j && o16j && !o16k) || (!sp2k && o16k && !o16j))) { t.v = eq17; t.sign = 1.0f; t.n = 2; }

    else if (order == 1.0f && end_sp2) { t.v = 2.0f; t.sign = 1.0f; t.n = 3; }

    t.v /= scale; if (t.v > 0.0f) ff.torsions.push_back(t);
}

/// Adds the torsions about every bond between sp2 or sp3 p-block atoms, dividing each barrier by the number of dihedrals about the bond.
static void addTorsions(ForceField& ff, const UffTyping& typing, const std::vector<Geometry::Atom>& atoms) {
    const auto rotor = [&](int a) {
        const char g = typing.types[a] < 0 ? 0 : uffGeometry(kUffTypes[typing.types[a]]);

        return (g == '2' || g == '3' || g == 'R') && get_atom_info(atoms[a].symbol).col >= 12;
    };

    for (int j = 0; j < static_cast<int>(typing.types.size()); ++j) for (const UffBond& bond : typing.bonds[j]) {
        const int k = bond.atom; std::vector<std::pair<int, int>> ends;

        if (k < j || !rotor(j) || !rotor(k)) continue;

        for (const UffBond& bi : typing.bonds[j]) for (const UffBond& bl : typing.bonds[k]) {
            if (bi.atom != k && bl.atom != j && bi.atom != bl.atom && typing.types[bi.atom] >= 0 && typing.types[bl.atom] >= 0) {
                ends.push_back({ bi.atom, bl.atom });
            }
        }

        for (const auto& [i, l] : ends) addTorsion(ff, typing, atoms, { i, j, k, l }, bond.order, static_cast<float>(ends.size()));
    }
}

/// Adds the three inversions of every three-coordinate sp2 carbon, nitrogen, or oxygen and of every three-coordinate group 15 atom.
static void addInversions(ForceField& ff, const UffTyping& typing, const std::vector<Geometry::Atom>& atoms) {
    static constexpr const char* kPnictogens[] = { "P", "As", "Sb", "Bi" };

    static constexpr float kOmega[] = { 84.4339f, 86.9735f, 87.7047f, 90.0f };

    const int o2 = findUffType("O_2");

    for (int c = 0; c < static_cast<int>(typing.types.size()); ++c) {
        const std::vector<UffBond>& nb = typing.bonds[c]; const std::string& el = atoms[c].symbol;

        if (nb.size() != 3 || typing.types[c] < 0) continue;

        const char g = uffGeometry(kUffTypes[typing.types[c]]); const bool organic = el == "C" || el == "N" || el == "O";

        const int p = static_cast<int>(std::find(std::begin(kPnictogens), std::end(kPnictogens), el) - std::begin(kPnictogens));

        if (organic ? (g != '2' && g != 'R') : p == 4) continue;

        const bool carbonyl = el == "C" && std::any_of(nb.begin(), nb.end(), [&](const UffBond& b) { return typing.types[b.atom] == o2; });

        const float w0 = organic ? 0.0f : radians(kOmega[p]), c1 = organic ? -1.0f : -4.0f * std::cos(w0), c2 = organic ? 0.0f : 1.0f;

        const float c0 = organic ? 1.0f : -(c1 * std::cos(w0) + c2 * std::cos(2.0f * w0));

        const float k = (organic ? (carbonyl ? 50.0f : 6.0f) : 22.0f / (c0 + c1 + c2)) / 3.0f;

        ff.inversions.push_back({ nb[0].atom, c, nb[1].atom, nb[2].atom, k, c0, c1, c2 });
        ff.inversions.push_back({ nb[0].atom, c, nb[2].atom, nb[1].atom, k, c0, c1, c2 });
        ff.inversions.push_back({ nb[1].atom, c, nb[2].atom, nb[0].atom, k, c0, c1, c2 });
    }
}

/// Builds every UFF term with the per-atom Lennard-Jones parameters and the sorted vdW exclusion lists from the assigned types.
static ForceField buildForceField(const std::vector<Geometry::Atom>& atoms, const Geometry::Valence& valence, const UffTyping& typing) {
    ForceField ff; ff.excluded = valence.neighbors;

    for (int t : typing.types) {
        ff.vdw_x.push_back(t < 0 ? 0.0f : kUffTypes[t].x1); ff.vdw_d.push_back(t < 0 ? 0.0f : kUffTypes[t].D1);
    }

    addStretches(ff, typing); addBends(ff, typing); addTorsions(ff, typing, atoms); addInversions(ff, typing, atoms);

    for (std::vector<int>& list : ff.excluded) std::sort(list.begin(), list.end());

    return ff;
}

/// Adds the energy of a periodic torsion and its gradient from the Blondel-Karplus derivatives of the dihedral angle.
static double addTorsionEnergy(const TorsionTerm& t, const std::vector<vec3>& x, std::vector<vec3>& g) {
    const vec3 f = x[t.i] - x[t.j], b2 = x[t.j] - x[t.k], h = x[t.l] - x[t.k];

    const vec3 a = cross(f, b2), b = cross(h, b2); const float aa = dot(a, a), bb = dot(b, b), lg = length(b2);

    if (aa < 1e-8f || bb < 1e-8f || lg < 1e-6f) return 0.0;

    const float phi = std::atan2(dot(cross(b, a), b2) / lg, dot(a, b)), n = static_cast<float>(t.n);

    const float de = -0.5f * t.v * t.sign * n * std::sin(n * phi), fg = dot(f, b2) / (aa * lg), hg = dot(h, b2) / (bb * lg);

    const vec3 di = a * (-lg / aa), dl = b * (lg / bb), dj = a * (lg / aa + fg) - b * hg, dk = b * (hg - lg / bb) - a * fg;

    g[t.i] += di * de; g[t.j] += dj * de; g[t.k] += dk * de; g[t.l] += dl * de;

    return 0.5 * t.v * (1.0 + t.sign * std::cos(static_cast<double>(n) * phi));
}

/// Adds the energy of a Wilson inversion and its gradient through the cosine of the angle between the plane normal and the bond center-l.
static double addInversionEnergy(const InversionTerm& t, const std::vector<vec3>& x, std::vector<vec3>& g) {
    const vec3 a = x[t.i] - x[t.center], b = x[t.k] - x[t.center], c = x[t.l] - x[t.center], m = cross(a, b);

    const float lm = length(m), lc = length(c);

    if (lm < 1e-6f || lc < 1e-6f) return 0.0;

    const float cos_y = std::clamp(dot(m, c) / (lm * lc), -1.0f, 1.0f), sin_y = std::sqrt(1.0f - cos_y * cos_y);

    const double sy = std::sqrt(std::max(0.0, 1.0 - static_cast<double>(cos_y) * cos_y));

    const double energy = t.k_inv * (t.c0 + t.c1 * sy + t.c2 * (2.0 * sy * sy - 1.0));

    if (sin_y < 1e-6f) return energy;

    const float de = -t.k_inv * (t.c1 + 4.0f * t.c2 * sin_y) * cos_y / sin_y;

    const vec3 gc = (m / (lm * lc) - c * (cos_y / (lc * lc))) * de, p = (c / (lm * lc) - m * (cos_y / (lm * lm))) * de;

    const vec3 ga = cross(b, p), gb = cross(p, a);

    g[t.i] += ga; g[t.k] += gb; g[t.l] += gc; g[t.center] = g[t.center] - ga - gb - gc;

    return energy;
}

/// Adds the Lennard-Jones 12-6 energy D[(x/r)^12 - 2(x/r)^6], shifted to vanish at the cutoff, and its gradient for non-excluded pairs.
static double addVdwEnergy(const ForceField& ff, const std::vector<vec3>& x, std::vector<vec3>& g) {
    const double c6 = std::pow(static_cast<double>(kVdwCutoff), -6.0), shift = c6 * c6 - 2.0 * c6; double energy = 0.0;

    for (int i = 0; i < static_cast<int>(x.size()); ++i) for (int j = i + 1; j < static_cast<int>(x.size()); ++j) {
        const float xij2 = ff.vdw_x[i] * ff.vdw_x[j], dij = std::sqrt(ff.vdw_d[i] * ff.vdw_d[j]); const vec3 d = x[i] - x[j];

        const float r2 = dot(d, d);

        if (dij <= 0.0f || r2 < 1e-6f || r2 > kVdwCutoff * kVdwCutoff * xij2) continue;

        if (std::binary_search(ff.excluded[i].begin(), ff.excluded[i].end(), j)) continue;

        const float t6 = xij2 * xij2 * xij2 / (r2 * r2 * r2); const vec3 f = d * (12.0f * dij * (t6 - t6 * t6) / r2);

        energy += dij * (static_cast<double>(t6) * t6 - 2.0 * t6 - shift); g[i] += f; g[j] = g[j] - f;
    }

    return energy;
}

/// Evaluates the UFF energy in kcal/mol in double precision at the positions in Angstrom and stores its Cartesian gradient.
static double evaluate(const ForceField& ff, const std::vector<vec3>& x, std::vector<vec3>& g) {
    std::fill(g.begin(), g.end(), vec3(0.0f)); double energy = 0.0;

    for (const StretchTerm& s : ff.stretches) {
        const vec3 d = x[s.i] - x[s.j]; const float r = length(d), dr = r - s.r0;

        if (r < 1e-6f) continue;

        const double drd = static_cast<double>(r) - s.r0; const vec3 f = d * (s.k * dr / r);

        energy += 0.5 * s.k * drd * drd; g[s.i] += f; g[s.j] = g[s.j] - f;
    }

    for (const BendTerm& t : ff.bends) {
        const vec3 u = x[t.a] - x[t.center], v = x[t.b] - x[t.center]; const float lu = length(u), lv = length(v);

        if (lu < 1e-6f || lv < 1e-6f) continue;

        const float c = std::clamp(dot(u, v) / (lu * lv), -1.0f, 1.0f), *p = t.poly;

        const float de = p[1] + c * (2.0f * p[2] + c * (3.0f * p[3] + c * 4.0f * p[4]));

        const vec3 ga = (v / (lu * lv) - u * (c / (lu * lu))) * de, gb = (u / (lu * lv) - v * (c / (lv * lv))) * de;

        const double cd = static_cast<double>(dot(u, v)) / (static_cast<double>(lu) * lv);

        energy += p[0] + cd * (p[1] + cd * (p[2] + cd * (p[3] + cd * p[4])));

        g[t.a] += ga; g[t.b] += gb; g[t.center] = g[t.center] - ga - gb;
    }

    for (const TorsionTerm& t : ff.torsions) energy += addTorsionEnergy(t, x, g);

    for (const InversionTerm& t : ff.inversions) energy += addInversionEnergy(t, x, g);

    return energy + addVdwEnergy(ff, x, g);
}

/// Moves the center of every straight bend whose energy drops on bending off the axis, since bend gradients vanish at 180 degrees.
static void kickStraightBends(const ForceField& ff, std::vector<vec3>& x) {
    for (const BendTerm& t : ff.bends) {
        const vec3 u = x[t.a] - x[t.center], v = x[t.b] - x[t.center]; const float lu = length(u), lv = length(v), *p = t.poly;

        if (lu < 1e-6f || lv < 1e-6f || dot(u, v) > -0.9999f * lu * lv || p[1] - 2.0f * p[2] + 3.0f * p[3] - 4.0f * p[4] >= 0.0f) continue;

        const vec3 axis = std::fabs(u.x) < 0.9f * lu ? vec3(1.0f, 0.0f, 0.0f) : vec3(0.0f, 1.0f, 0.0f);

        x[t.center] += normalize(cross(u, axis)) * kSaddleKick;
    }
}

/// Rotates the end atom of every torsion resting on its barrier top about the central bond, since the torsion gradient vanishes there.
static void kickEclipsedTorsions(const ForceField& ff, std::vector<vec3>& x) {
    for (const TorsionTerm& t : ff.torsions) {
        const vec3 f = x[t.i] - x[t.j], b2 = x[t.j] - x[t.k], h = x[t.l] - x[t.k], a = cross(f, b2), b = cross(h, b2);

        const float aa = dot(a, a), bb = dot(b, b), lg = length(b2);

        if (aa < 1e-8f || bb < 1e-8f || lg < 1e-6f) continue;

        const float phi = std::atan2(dot(cross(b, a), b2) / lg, dot(a, b));

        if (t.sign * std::cos(static_cast<float>(t.n) * phi) > 0.9999f) x[t.l] += b * (kSaddleKick / std::sqrt(bb));
    }
}

/// Moves every planar pyramidal sp3 or group 15 center off its neighbor plane, since bend and inversion gradients vanish there.
static void kickPlanarCenters(const UffTyping& typing, std::vector<vec3>& x) {
    for (int c = 0; c < static_cast<int>(typing.types.size()); ++c) {
        const std::vector<UffBond>& nb = typing.bonds[c]; const int t = typing.types[c];

        if (nb.size() < 3 || t < 0 || uffGeometry(kUffTypes[t]) != '3') continue;

        vec3 n(0.0f); float ln = 0.0f;

        for (size_t i = 0; i < nb.size(); ++i) for (size_t j = i + 1; j < nb.size(); ++j) {
            const vec3 cand = cross(x[nb[i].atom] - x[c], x[nb[j].atom] - x[c]); const float lc = length(cand);

            if (lc > ln) { n = cand; ln = lc; }
        }

        if (ln < 1e-6f) continue;

        const auto flat = [&](const UffBond& u) {
            const vec3 d = x[u.atom] - x[c]; const float ld = length(d);

            return ld < 1e-6f || std::fabs(dot(n, d)) < 1e-3f * ln * ld;
        };

        if (std::all_of(nb.begin(), nb.end(), flat)) x[c] += (n / ln) * kSaddleKick;
    }
}

/// Returns the dot product of two Cartesian configuration vectors.
static float dotAll(const std::vector<vec3>& a, const std::vector<vec3>& b) {
    float sum = 0.0f;

    for (size_t i = 0; i < a.size(); ++i) sum += dot(a[i], b[i]);

    return sum;
}

/// Returns the L-BFGS search direction -H g from the two-loop recursion over the stored position and gradient differences.
static std::vector<vec3> searchDirection(const History& h, const std::vector<vec3>& g) {
    std::vector<vec3> q = g; std::vector<float> alpha(h.s.size());

    for (int m = static_cast<int>(h.s.size()) - 1; m >= 0; --m) {
        alpha[m] = h.rho[m] * dotAll(h.s[m], q);

        for (size_t i = 0; i < q.size(); ++i) q[i] = q[i] - h.y[m][i] * alpha[m];
    }

    const float gamma = h.s.empty() ? 1.0f : dotAll(h.s.back(), h.y.back()) / dotAll(h.y.back(), h.y.back());

    for (vec3& v : q) v = v * gamma;

    for (size_t m = 0; m < h.s.size(); ++m) {
        const float beta = h.rho[m] * dotAll(h.y[m], q);

        for (size_t i = 0; i < q.size(); ++i) q[i] += h.s[m][i] * (alpha[m] - beta);
    }

    for (vec3& v : q) v = -v;

    return q;
}

/// Stores the new position and gradient differences when they satisfy the curvature condition, dropping the oldest beyond the memory.
static void updateHistory(History& h, const std::vector<vec3>& x0, const std::vector<vec3>& x1, const std::vector<vec3>& g0, const std::vector<vec3>& g1) {
    std::vector<vec3> s(x0.size()), y(x0.size());

    for (size_t i = 0; i < x0.size(); ++i) { s[i] = x1[i] - x0[i]; y[i] = g1[i] - g0[i]; }

    const float sy = dotAll(s, y);

    if (sy <= 1e-10f) return;

    h.s.push_back(std::move(s)); h.y.push_back(std::move(y)); h.rho.push_back(1.0f / sy);

    if (h.s.size() > static_cast<size_t>(kMemory)) { h.s.erase(h.s.begin()); h.y.erase(h.y.begin()); h.rho.erase(h.rho.begin()); }
}

/// Minimizes the UFF energy with L-BFGS and Armijo backtracking until the forces or the energy decrease vanish, returning the steps taken.
int relaxGeometry(std::vector<Geometry::Atom>& atoms, const Geometry::Valence& valence) {
    const UffTyping typing = assignUffTypes(atoms, valence); const ForceField ff = buildForceField(atoms, valence, typing);

    const size_t n = atoms.size(); History history;

    std::vector<vec3> x(n), g(n), trial(n), trial_g(n);

    for (size_t i = 0; i < n; ++i) x[i] = atoms[i].position;

    kickStraightBends(ff, x); kickEclipsedTorsions(ff, x); kickPlanarCenters(typing, x);

    double energy = evaluate(ff, x, g); int it = 0;

    for (; it < kMaxSteps; ++it) {
        float gmax = 0.0f, dmax = 0.0f;

        for (size_t i = 0; i < n; ++i) gmax = std::max(gmax, length(g[i]));

        if (gmax < kGradientTolerance) break;

        std::vector<vec3> d = searchDirection(history, g); float slope = dotAll(g, d);

        if (slope >= 0.0f) { history = {}; d = searchDirection(history, g); slope = dotAll(g, d); }

        for (const vec3& v : d) dmax = std::max(dmax, length(v));

        float step = std::min(1.0f, kMaxDisplacement / dmax); double trial_energy = 0.0;

        for (int k = 0; k < 30; ++k, step *= 0.5f) {
            for (size_t i = 0; i < n; ++i) trial[i] = x[i] + d[i] * step;

            if ((trial_energy = evaluate(ff, trial, trial_g)) <= energy + 1e-4 * step * slope) break;
        }

        if (!(trial_energy < energy)) break;

        const double decrease = energy - trial_energy;

        updateHistory(history, x, trial, g, trial_g); x.swap(trial); g.swap(trial_g); energy = trial_energy;

        if (decrease < kEnergyTolerance) { ++it; break; }
    }

    for (size_t i = 0; i < n; ++i) atoms[i].position = x[i];

    return it;
}
