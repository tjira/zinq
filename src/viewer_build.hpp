/// Declares the valence rules and VSEPR bond directions that guide atom placement in the molecular viewer edit mode.
#pragma once

#include "viewer_math.hpp"

#include <string>
#include <vector>

/// Atom of a functional group template in Angstrom, with the attachment bond along -x and the group in the xy-plane.
struct FragmentAtom {
    const char* symbol; float x; float y;
};

/// Rigid functional group template whose first atom bonds to the attachment site.
struct FragmentTemplate {
    const char* name; std::vector<FragmentAtom> atoms;
};

/// Returns the functional group templates that edit mode can attach to an atom or put in place of a hydrogen.
const std::vector<FragmentTemplate>& fragmentTemplates();

/// Returns the ideal angle in radians between two bonds of an atom with the given number of VSEPR electron domains.
float idealBondAngle(int domains);

/// Counts the VSEPR electron domains of an atom gaining one bond, from its neighbor count, bonded order sum, and lone pairs.
int electronDomains(const std::string& symbol, int nneighbors, int order_sum);

/// Picks a new bond direction from the neighbors and domains, anti to the plane reference on sp3 atoms so that new bonds stay staggered.
vec3 bondDirection(const std::vector<vec3>& bonded, int domains, const vec3& hint, const vec3& plane_ref);
