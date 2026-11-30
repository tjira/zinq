//! Defines physical constants and atomic properties according to the CODATA 2022 recommendation.

const std = @import("std");

pub const h = 6.62607015e-34; // PLANCK CONSTANT [J s]
pub const e = 1.602176634e-19; // ELEMENTARY CHARGE [C]
pub const c = 299792458.0; // SPEED OF LIGHT [m/s]
pub const a0 = 5.29177210544e-11; // BOHR RADIUS [m]
pub const Eh = 4.3597447222060e-18; // HARTREE ENERGY [J]
pub const kB = 1.380649e-23; // BOLTZMANN CONSTANT [J/K]
pub const mu = 1.66053906892e-27; // ATOMIC MASS UNIT [kg]
pub const NA = 6.02214076e23; // AVOGADRO CONSTANT [1/mol]
pub const CAL2J = 4.184; // THERMOCHEMICAL CALORIE TO JOULE [J/cal]
pub const R = kB * NA; // GAS CONSTANT [J/(mol K)]

pub const A2BOHR = 1e-10 / a0; // ANGSTROM TO BOHR
pub const AMU2AU = mu * Eh * a0 * a0 / ((h / (2 * std.math.pi)) * (h / (2 * std.math.pi))); // AMU TO ELECTRON MASS
pub const AU2CM = @sqrt(Eh / (mu * a0 * a0)) / (2e2 * c * std.math.pi); // SQRT(EH/(AMU A0^2)) ANGULAR FREQUENCY TO CM^-1
pub const AU2FS = (h / (2 * std.math.pi * Eh)) * 1e15; // ATOMIC UNIT OF TIME TO FEMTOSECOND
pub const AU2K = Eh / kB; // ATOMIC UNIT OF ENERGY TO KELVIN
pub const CM2AU = (1e2 * h * c) / Eh; // CM^-1 TO HARTREE
pub const CM2EV = (1e2 * h * c) / e; // CM^-1 TO EV
pub const EV2AU = e / Eh; // EV TO ATOMIC UNIT OF ENERGY

/// Maps element symbols to their atomic numbers.
pub const AN2SM = std.StaticStringMap(i32).initComptime(.{
    // zig fmt: off
    .{ "H",   1 },
    .{ "He",  2 },
    .{ "Li",  3 },
    .{ "Be",  4 },
    .{ "B",   5 },
    .{ "C",   6 },
    .{ "N",   7 },
    .{ "O",   8 },
    .{ "F",   9 },
    .{ "Ne", 10 },
    .{ "Na", 11 },
    .{ "Mg", 12 },
    .{ "Al", 13 },
    .{ "Si", 14 },
    .{ "P",  15 },
    .{ "S",  16 },
    .{ "Cl", 17 },
    .{ "Ar", 18 },
    .{ "K",  19 },
    .{ "Ca", 20 },
    .{ "Sc", 21 },
    .{ "Ti", 22 },
    .{ "V",  23 },
    .{ "Cr", 24 },
    .{ "Mn", 25 },
    .{ "Fe", 26 },
    .{ "Co", 27 },
    .{ "Ni", 28 },
    .{ "Cu", 29 },
    .{ "Zn", 30 },
    .{ "Ga", 31 },
    .{ "Ge", 32 },
    .{ "As", 33 },
    .{ "Se", 34 },
    .{ "Br", 35 },
    .{ "Kr", 36 },
    .{ "Rb", 37 },
    .{ "Sr", 38 },
    .{ "Y",  39 },
    .{ "Zr", 40 },
    .{ "Nb", 41 },
    .{ "Mo", 42 },
    .{ "Tc", 43 },
    .{ "Ru", 44 },
    .{ "Rh", 45 },
    .{ "Pd", 46 },
    .{ "Ag", 47 },
    .{ "Cd", 48 },
    .{ "In", 49 },
    .{ "Sn", 50 },
    .{ "Sb", 51 },
    .{ "Te", 52 },
    .{ "I",  53 },
    .{ "Xe", 54 },
    .{ "Cs", 55 },
    .{ "Ba", 56 },
    .{ "La", 57 },
    .{ "Ce", 58 },
    .{ "Pr", 59 },
    .{ "Nd", 60 },
    .{ "Pm", 61 },
    .{ "Sm", 62 },
    .{ "Eu", 63 },
    .{ "Gd", 64 },
    .{ "Tb", 65 },
    .{ "Dy", 66 },
    .{ "Ho", 67 },
    .{ "Er", 68 },
    .{ "Tm", 69 },
    .{ "Yb", 70 },
    .{ "Lu", 71 },
    .{ "Hf", 72 },
    .{ "Ta", 73 },
    .{ "W",  74 },
    .{ "Re", 75 },
    .{ "Os", 76 },
    .{ "Ir", 77 },
    .{ "Pt", 78 },
    .{ "Au", 79 },
    .{ "Hg", 80 },
    .{ "Tl", 81 },
    .{ "Pb", 82 },
    .{ "Bi", 83 },
    .{ "Po", 84 },
    .{ "At", 85 },
    .{ "Rn", 86 },
    .{ "Fr", 87 },
    .{ "Ra", 88 },
    .{ "Ac", 89 },
    .{ "Th", 90 },
    .{ "Pa", 91 },
    .{ "U",  92 },
    // zig fmt: on
});

/// Maps element symbols to the atomic masses of their most abundant isotopes in atomic mass units.
pub const AN2M = std.StaticStringMap(f64).initComptime(.{
    // zig fmt: off
    .{ "H",    1.007825 },
    .{ "He",   4.002602 },
    .{ "Li",   7.016004 },
    .{ "Be",   9.012182 },
    .{ "B",   11.009305 },
    .{ "C",   12.000000 },
    .{ "N",   14.003074 },
    .{ "O",   15.994915 },
    .{ "F",   18.998403 },
    .{ "Ne",  19.992440 },
    .{ "Na",  22.989770 },
    .{ "Mg",  23.985040 },
    .{ "Al",  26.981538 },
    .{ "Si",  27.976927 },
    .{ "P",   30.973762 },
    .{ "S",   31.972071 },
    .{ "Cl",  34.968853 },
    .{ "Ar",  39.962383 },
    .{ "K",   38.963706 },
    .{ "Ca",  39.962591 },
    .{ "Sc",  44.955912 },
    .{ "Ti",  47.947946 },
    .{ "V",   50.943960 },
    .{ "Cr",  51.940508 },
    .{ "Mn",  54.938045 },
    .{ "Fe",  55.934938 },
    .{ "Co",  58.933195 },
    .{ "Ni",  57.935343 },
    .{ "Cu",  62.929598 },
    .{ "Zn",  63.929142 },
    .{ "Ga",  68.925574 },
    .{ "Ge",  73.921178 },
    .{ "As",  74.921595 },
    .{ "Se",  79.916521 },
    .{ "Br",  78.918338 },
    .{ "Kr",  83.911498 },
    .{ "Rb",  84.911789 },
    .{ "Sr",  87.905612 },
    .{ "Y",   88.905838 },
    .{ "Zr",  89.904704 },
    .{ "Nb",  92.906373 },
    .{ "Mo",  97.905408 },
    .{ "Tc",  97.907212 },
    .{ "Ru", 101.904344 },
    .{ "Rh", 102.905498 },
    .{ "Pd", 105.903480 },
    .{ "Ag", 106.905092 },
    .{ "Cd", 113.903365 },
    .{ "In", 114.903879 },
    .{ "Sn", 119.902202 },
    .{ "Sb", 120.903816 },
    .{ "Te", 129.906224 },
    .{ "I",  126.904473 },
    .{ "Xe", 131.904155 },
    .{ "Cs", 132.905452 },
    .{ "Ba", 137.905248 },
    .{ "La", 138.906353 },
    .{ "Ce", 139.905439 },
    .{ "Pr", 140.907653 },
    .{ "Nd", 141.907723 },
    .{ "Pm", 144.912749 },
    .{ "Sm", 151.919732 },
    .{ "Eu", 152.921230 },
    .{ "Gd", 157.924104 },
    .{ "Tb", 158.925347 },
    .{ "Dy", 163.929175 },
    .{ "Ho", 164.930322 },
    .{ "Er", 165.930293 },
    .{ "Tm", 168.934213 },
    .{ "Yb", 173.938862 },
    .{ "Lu", 174.940772 },
    .{ "Hf", 179.946550 },
    .{ "Ta", 180.947996 },
    .{ "W",  183.950931 },
    .{ "Re", 186.955753 },
    .{ "Os", 191.961480 },
    .{ "Ir", 192.962924 },
    .{ "Pt", 194.964791 },
    .{ "Au", 196.966569 },
    .{ "Hg", 201.970643 },
    .{ "Tl", 204.974428 },
    .{ "Pb", 207.976652 },
    .{ "Bi", 208.980399 },
    .{ "Po", 208.982430 },
    .{ "At", 209.987148 },
    .{ "Rn", 222.017578 },
    .{ "Fr", 223.019736 },
    .{ "Ra", 226.025410 },
    .{ "Ac", 227.027747 },
    .{ "Th", 232.038055 },
    .{ "Pa", 231.035879 },
    .{ "U",  238.050788 },
    // zig fmt: on
});

/// Returns the mass of the most abundant isotope of an element based on its atomic number.
pub fn getMass(comptime T: type, atomic_number: i32) !T {
    if (std.mem.indexOfScalar(i32, AN2SM.kvs.values[0..AN2SM.kvs.len], atomic_number)) |i| {
        return AN2M.get(AN2SM.kvs.keys[i]) orelse return error.InvalidAtomicNumber;
    }

    return error.InvalidAtomicNumber;
}

/// Returns the standard IUPAC chemical symbol corresponding to a given atomic number.
pub fn getSymbol(atomic_number: i32) ![]const u8 {
    if (std.mem.indexOfScalar(i32, AN2SM.kvs.values[0..AN2SM.kvs.len], atomic_number)) |i| {
        return AN2SM.kvs.keys[i];
    }

    return error.InvalidAtomicNumber;
}
