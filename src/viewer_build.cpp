/// Implements the valence rules and VSEPR bond directions that guide atom placement in the molecular viewer edit mode.
#include "viewer_build.hpp"
#include "viewer_ptable.hpp"

#include <algorithm>
#include <cmath>

/// Returns the unit component of a vector perpendicular to a unit axis, or any perpendicular unit vector when they are parallel.
static vec3 perpendicular(const vec3& v, const vec3& axis) {
    vec3 p = v - axis * dot(v, axis);

    if (length(p) > 1e-4f) return normalize(p);

    p = cross(axis, std::abs(axis.x) < 0.9f ? vec3(1.0f, 0.0f, 0.0f) : vec3(0.0f, 1.0f, 0.0f));

    return normalize(p);
}

/// Returns the ideal angle in radians between two bonds of an atom with the given number of VSEPR electron domains.
float idealBondAngle(int domains) {
    if (domains >= 5) return kPi * 0.5f;

    if (domains == 4) return radians(109.47f);

    return domains == 3 ? radians(120.0f) : kPi;
}

/// Counts the VSEPR electron domains of an atom gaining one bond, from its neighbor count, bonded order sum, and lone pairs.
int electronDomains(const std::string& symbol, int nneighbors, int order_sum) {
    const AtomInfo& ev = get_atom_info(symbol);

    if (ev.valence == 0) return nneighbors + 1;

    const int domains = nneighbors + std::max(1, ev.valence - order_sum) + ev.lone_pairs;

    return std::clamp(domains, nneighbors + 1, std::max(4, nneighbors + 1));
}

/// Picks a new bond direction from the neighbors and domains, anti to the plane reference on sp3 atoms so that new bonds stay staggered.
vec3 bondDirection(const std::vector<vec3>& bonded, int domains, const vec3& hint, const vec3& plane_ref) {
    if (bonded.empty()) return hint;

    if (bonded.size() == 1) {
        const vec3& u = bonded[0]; const float theta = idealBondAngle(domains);

        const bool planar = domains == 3 && length(plane_ref) > 1e-4f;

        const bool staggered = domains == 4 && length(plane_ref - u * dot(plane_ref, u)) > 1e-3f;

        vec3 p = staggered ? -perpendicular(plane_ref, u) : perpendicular(planar ? plane_ref : hint, u);

        if (planar && dot(p, hint) < 0.0f) p = -p;

        return normalize(u * std::cos(theta) + p * std::sin(theta));
    }

    vec3 sum(0.0f);

    for (const vec3& u : bonded) sum += u;

    const float sum_len = length(sum);

    if (bonded.size() == 2 && domains >= 4 && sum_len > 1e-3f) {
        const vec3 s = -sum / sum_len, plane = cross(bonded[0], bonded[1]);

        const vec3 n = length(plane) > 1e-4f ? normalize(plane) : perpendicular(hint, s); const float beta = radians(54.74f);

        const vec3 a = s * std::cos(beta) + n * std::sin(beta), b = s * std::cos(beta) - n * std::sin(beta);

        return dot(a, hint) >= dot(b, hint) ? a : b;
    }

    if (sum_len > 1e-3f) return -sum / sum_len;

    if (bonded.size() == 2) return perpendicular(hint, bonded[0]);

    const vec3 plane = cross(bonded[0], bonded[1]);

    const vec3 normal = length(plane) > 1e-4f ? normalize(plane) : perpendicular(hint, bonded[0]);

    return dot(normal, hint) >= 0.0f ? normal : -normal;
}

/// Returns the functional group templates that edit mode can attach to an atom or put in place of a hydrogen.
const std::vector<FragmentTemplate>& fragmentTemplates() {
    static const std::vector<FragmentTemplate> templates = {
        { "Phenyl",   { { "C", 0.000f, 0.000f }, { "C", 0.695f, -1.204f }, { "C", 2.085f, -1.204f }, { "C", 2.780f,  0.000f },
                        { "C", 2.085f, 1.204f }, { "C", 0.695f,  1.204f }, { "H", 0.155f, -2.139f }, { "H", 2.625f, -2.139f },
                        { "H", 3.860f, 0.000f }, { "H", 2.625f,  2.139f }, { "H", 0.155f,  2.139f } } },

        { "Carboxyl", { { "C", 0.000f, 0.000f }, { "O", 0.605f,  1.048f }, { "O", 0.670f, -1.160f }, { "H", 1.640f, -1.160f } } },

        { "Aldehyde", { { "C", 0.000f, 0.000f }, { "O", 0.605f,  1.048f }, { "H", 0.550f, -0.953f } } },

        { "Amide",    { { "C", 0.000f,  0.000f }, { "O", 0.615f,  1.065f }, { "N", 0.675f, -1.169f }, { "H", 0.170f, -2.044f },
                        { "H", 1.685f, -1.169f } } },

        { "Nitrile",  { { "C", 0.000f, 0.000f }, { "N", 1.160f,  0.000f } } },

        { "Nitro",    { { "N", 0.000f, 0.000f }, { "O", 0.610f, -1.057f }, { "O", 0.610f,  1.057f } } },
    };

    return templates;
}
