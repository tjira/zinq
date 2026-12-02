/// Declares the valence force field that tidies bond lengths, bond angles, torsions, and atomic clashes of molecules built in the viewer.
#pragma once

#include "viewer_trajectory.hpp"

#include <vector>

/// Minimizes bond stretches, VSEPR angle bends, staggering and planarity torsions, and soft clash repulsion, returning the steps taken.
int relaxGeometry(std::vector<Geometry::Atom>& atoms, const Geometry::Valence& valence);
