/// Implements the valence rules and VSEPR bond directions that guide atom placement in the molecular viewer edit mode.
#include "viewer_build.hpp"

#include <algorithm>
#include <cmath>

/// Element symbol with its typical valence and lone pairs.
struct ValenceRule {
    const char* symbol; ElementValence rule;
};

static constexpr ValenceRule kValenceRules[] = {
    { "H",  { 1, 0 } }, { "B",  { 3, 0 } }, { "C",  { 4, 0 } }, { "N",  { 3, 1 } }, { "O",  { 2, 2 } }, { "F",  { 1, 3 } },
    { "Si", { 4, 0 } }, { "P",  { 3, 1 } }, { "S",  { 2, 2 } }, { "Cl", { 1, 3 } }, { "Ge", { 4, 0 } }, { "As", { 3, 1 } },
    { "Se", { 2, 2 } }, { "Br", { 1, 3 } }, { "I",  { 1, 3 } },
};

/// Returns the unit component of a vector perpendicular to a unit axis, or any perpendicular unit vector when they are parallel.
static vec3 perpendicular(const vec3& v, const vec3& axis) {
    vec3 p = v - axis * dot(v, axis);

    if (length(p) > 1e-4f) return normalize(p);

    p = cross(axis, std::abs(axis.x) < 0.9f ? vec3(1.0f, 0.0f, 0.0f) : vec3(0.0f, 1.0f, 0.0f));

    return normalize(p);
}

/// Returns the ideal angle between two bonds of an atom with the given number of VSEPR electron domains.
static float domainAngle(int domains) {
    if (domains >= 5) return kPi * 0.5f;

    if (domains == 4) return radians(109.47f);

    return domains == 3 ? radians(120.0f) : kPi;
}

/// Returns the typical valence and lone pairs of an element, or a zero valence for elements without a standard rule.
ElementValence elementValence(const std::string& symbol) {
    for (const ValenceRule& entry : kValenceRules) if (symbol == entry.symbol) return entry.rule;

    return {};
}

/// Counts the VSEPR electron domains of an atom gaining one bond, from its neighbor count, bonded order sum, and lone pairs.
int electronDomains(const std::string& symbol, int nneighbors, int order_sum) {
    const ElementValence ev = elementValence(symbol);

    if (ev.valence == 0) return nneighbors + 1;

    const int domains = nneighbors + std::max(1, ev.valence - order_sum) + ev.lone_pairs;

    return std::clamp(domains, nneighbors + 1, std::max(4, nneighbors + 1));
}

/// Picks the unit direction of a new bond from unit vectors to the bonded neighbors, the domain count, a hint, and a plane reference.
vec3 bondDirection(const std::vector<vec3>& bonded, int domains, const vec3& hint, const vec3& plane_ref) {
    if (bonded.empty()) return hint;

    if (bonded.size() == 1) {
        const vec3& u = bonded[0]; const float theta = domainAngle(domains);

        const bool planar = domains == 3 && length(plane_ref) > 1e-4f;

        vec3 p = perpendicular(planar ? plane_ref : hint, u);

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
