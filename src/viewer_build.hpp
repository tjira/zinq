/// Declares the valence rules and VSEPR bond directions that guide atom placement in the molecular viewer edit mode.
#pragma once

#include "viewer_math.hpp"

#include <string>
#include <vector>

/// Typical covalent valence and stereochemically active lone pairs of a main group element.
struct ElementValence {
    int valence = 0; int lone_pairs = 0;
};

/// Returns the typical valence and lone pairs of an element, or a zero valence for elements without a standard rule.
ElementValence elementValence(const std::string& symbol);

/// Counts the VSEPR electron domains of an atom gaining one bond, from its neighbor count, bonded order sum, and lone pairs.
int electronDomains(const std::string& symbol, int nneighbors, int order_sum);

/// Picks the unit direction of a new bond from unit vectors to the bonded neighbors, the domain count, a hint, and a plane reference.
vec3 bondDirection(const std::vector<vec3>& bonded, int domains, const vec3& hint, const vec3& plane_ref);
