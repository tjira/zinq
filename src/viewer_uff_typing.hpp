/// Declares the UFF atom typing that maps perceived bonds, steric numbers, and aromatic rings of viewer molecules to UFF types.
#pragma once

#include "viewer_trajectory.hpp"

#include <vector>

/// Bonded neighbor of an atom with the UFF bond order, 1.5 in aromatic rings and 1.41 for amide C-N bonds.
struct UffBond {
    int atom; float order;
};

/// UFF type index of every atom, -1 for elements without a type, and the bonded neighbors of every atom with their UFF bond orders.
struct UffTyping {
    std::vector<int> types; std::vector<std::vector<UffBond>> bonds;
};

/// Assigns UFF atom types from element, steric number, conjugation, and aromatic ring membership, together with the UFF bond orders.
UffTyping assignUffTypes(const std::vector<Geometry::Atom>& atoms, const Geometry::Valence& valence);
