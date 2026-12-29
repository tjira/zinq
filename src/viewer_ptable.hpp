/// Declares the properties of the chemical elements used for drawing and building.
#pragma once

#include "viewer_math.hpp"

#include <string>

/// Physical, visual, and periodic table layout characteristics of a chemical element, with its typical valence and lone pairs.
struct AtomInfo {
    const char* symbol; int z; int row; int col; float radius; float covalent; vec3 color; double mass; int valence = 0; int lone_pairs = 0;
};

/// Properties of the elements ordered by their atomic number.
extern const AtomInfo kPeriodicTable[118];

/// Retrieves element properties by chemical symbol or atomic number with a fallback for unknown elements.
const AtomInfo& get_atom_info(const std::string& symbol);
