/// Declares the Universal Force Field atom type parameters of Rappé et al. (J. Am. Chem. Soc. 114, 10024, 1992) for the viewer clean-up.
#pragma once

#include <string>

/// UFF atom type with bond radius, natural angle (deg), vdW distance and depth, effective charge, torsion barriers, and electronegativity.
struct UffType {
    const char* symbol; const char* label; float r1; float theta0; float x1; float D1; float Z1; float V1; float U1; float chi;
};

/// Number of the UFF atom types.
inline constexpr int kUffTypeCount = 125;

/// Parameters of the UFF atom types.
extern const UffType kUffTypes[kUffTypeCount];

/// Returns the index of the UFF type with the given label, or -1 when no type carries it.
int findUffType(const std::string& label);

/// Returns the coordination geometry character of a type label, '1', '2', '3', 'R', '4', '6' and others, or 0 for monovalent types.
char uffGeometry(const UffType& type);
