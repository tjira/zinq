/// Declares the Universal Force Field clean-up that relaxes bond lengths, angles, torsions, inversions, and vdW contacts of viewer molecules.
#pragma once

#include "viewer_trajectory.hpp"

#include <vector>

/// Types the atoms for UFF and minimizes the UFF energy with L-BFGS, returning the steps taken.
int relaxGeometry(std::vector<Geometry::Atom>& atoms, const Geometry::Valence& valence);
