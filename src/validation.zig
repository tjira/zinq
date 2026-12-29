//! Validates configuration parameters and physical consistency constraints across molecular simulation targets.

const std = @import("std");

const casscf = @import("casscf.zig");
const classical_dynamics = @import("classical_dynamics.zig");
const configuration_interaction = @import("configuration_interaction.zig");
const hartree_fock = @import("hartree_fock.zig");
const line_plot = @import("line_plot.zig");
const molecular_integrals = @import("molecular_integrals.zig");
const moller_plesset = @import("moller_plesset.zig");
const potential_plot = @import("potential_plot.zig");
const prime_numbers = @import("prime_numbers.zig");
const quantum_dynamics = @import("quantum_dynamics.zig");
const tensor = @import("tensor.zig");
const viewer = @import("viewer.zig");

const CouplingOptions = @import("electronic_propagation.zig").CouplingOptions;
const System = @import("molecular_system.zig").System;

const getAtomicNumber = @import("constants.zig").getAtomicNumber;

/// Dispatches configuration validation to target-specific physical constraint checkers based on option types.
pub fn checkInvalidInput(opt: anytype) !void {
    return switch (@TypeOf(opt)) {
        casscf.Options => checkCasscf(opt),
        classical_dynamics.Options => checkClassicalDynamics(opt),
        configuration_interaction.Options => checkConfigurationInteraction(opt),
        hartree_fock.Options => checkHartreeFock(opt),
        line_plot.Options => checkLinePlot(opt),
        molecular_integrals.Options => checkMolecularIntegrals(opt),
        moller_plesset.Options => checkMollerPlesset(opt),
        potential_plot.Options => checkPotentialPlot(opt),
        prime_numbers.CheckOptions => checkPrimeCheck(opt),
        prime_numbers.GenerateOptions => checkPrimeGenerate(opt),
        quantum_dynamics.Options => checkQuantumDynamics(opt),
        tensor.EigOptions, tensor.MatmulOptions => checkTensorThreads(opt),
        viewer.Options => checkMolecularView(opt),
        else => {},
    };
}

/// Validates that the molecular system names an XYZ path or contains atoms with known element symbols.
pub fn checkSystem(system: System) !void {
    switch (system) {
        .path => |path| if (path.len == 0) return fail("MOLECULAR SYSTEM XYZ PATH IS EMPTY"),
        .atoms => |atoms| {
            if (atoms.len == 0) return fail("MOLECULAR SYSTEM CONTAINS NO ATOMS");

            for (atoms) |atom| {
                _ = getAtomicNumber(atom.element) catch return failFmt("UNKNOWN ELEMENT '{s}' IN MOLECULAR SYSTEM", .{atom.element});
            }
        },
    }
}

/// Constructs the Hartree-Fock options of the reference of a post-SCF method, adding the derivatives its analytic gradient needs.
pub fn effectiveHartreeFock(opt: anytype) hartree_fock.Options {
    var hf_opt = opt.hartree_fock;

    hf_opt.optimize, hf_opt.hessian, hf_opt.frequency, hf_opt.write.hessian = .{ null, null, null, null };

    if (@TypeOf(opt) == moller_plesset.Options and hasAnalyticGradient(opt)) hf_opt.gradient = .{ .analytic = .{} };

    if (needsResponse(opt) and hf_opt.response == null) hf_opt.response = .{};

    return hf_opt;
}

/// Returns true if the analytic gradient of a post-SCF method requires the Coupled-Perturbed Hartree-Fock equations of its reference.
pub fn needsResponse(opt: anytype) bool {
    return hasAnalyticGradient(opt) and switch (@TypeOf(opt)) {
        moller_plesset.Options => true,
        configuration_interaction.Options => opt.space == .cas,
        else => false,
    };
}

/// Validates complete active space orbital ranges, electron counts, and multi-state coupling constraints.
fn checkCasscf(opt: casscf.Options) !void {
    try checkHartreeFock(effectiveHartreeFock(opt));

    try checkCasReference("CASSCF", opt.hartree_fock);

    if (opt.hartree_fock.integral_direct != null) return fail("INTEGRAL DIRECT CALCULATION IS NOT SUPPORTED FOR CASSCF");

    try checkReference("CASSCF", opt);

    try checkActiveSpace("CASSCF", opt);

    if (opt.active_indices) |indices| {
        if (indices.len != opt.active_orbitals) return fail("CASSCF ACTIVE INDICES COUNT MUST MATCH ACTIVE ORBITALS");

        for (indices, 0..) |index, i| {
            if (index == 0) return fail("CASSCF ACTIVE INDICES MUST BE 1-BASED");

            if (std.mem.indexOfScalar(u32, indices[0..i], index) != null) return fail("CASSCF ACTIVE INDICES MUST BE UNIQUE");
        }
    }

    const nt, const ni, const ns = .{ (opt.nthreads orelse 1) == 0, opt.iterations == 0, opt.nstate == 0 };

    if (nt or ni or !isPositive(opt.threshold) or !isPositive(opt.orbital_threshold) or ns) {
        return fail("INVALID THREADS, ITERATIONS, THRESHOLD, OR NSTATE");
    }

    if (opt.weights) |weights| {
        if (weights.len != opt.nstate) return fail("CASSCF WEIGHTS COUNT MUST MATCH NUMBER OF STATES");

        var sum: f64 = 0;

        for (weights) |w| {
            if (!isNonNegative(w)) return fail("CASSCF STATE WEIGHTS MUST BE NON-NEGATIVE");

            sum += w;
        }

        if (!isPositive(sum)) return fail("CASSCF STATE WEIGHTS SUM MUST BE GREATER THAN ZERO");
    }

    try checkWriteCalculated(opt);

    try checkMultiState("CASSCF", opt);
}

/// Validates time steps, initial phase space distributions, masses, and potential coupling for trajectories.
fn checkClassicalDynamics(opt: classical_dynamics.Options) !void {
    if (!isPositive(opt.time_step)) return fail("TIME STEP MUST BE GREATER THAN 0");

    if (opt.trajectories == 0) return fail("NUMBER OF TRAJECTORIES MUST BE GREATER THAN 0");

    if (opt.log_interval == 0) return fail("LOG INTERVAL MUST BE GREATER THAN 0");

    if (opt.mass) |mass_vec| {
        if (opt.potential == .ab_initio) return fail("MASS VECTOR MUST NOT BE PROVIDED FOR AB INITIO POTENTIAL");

        for (mass_vec) |m| if (!isPositive(m)) return fail("MASS MUST BE GREATER THAN 0");

        if (opt.initial_conditions.position) |pos| if (mass_vec.len != pos.len) {
            return fail("MASS VECTOR MUST HAVE THE SAME LENGTH AS POSITION VECTOR");
        };
    }

    if (opt.mass == null and opt.potential != .ab_initio) return fail("MASS VECTOR MUST BE PROVIDED FOR MODEL POTENTIALS");

    if (opt.initial_conditions.position) |pos| {
        if (pos.len == 0) return fail("INITIAL POSITION VECTOR MUST NOT BE EMPTY");

        if (opt.initial_conditions.momentum) |mom| if (mom.len != pos.len) {
            return fail("INITIAL MOMENTUM AND POSITION VECTORS MUST HAVE THE SAME LENGTH");
        };
    }

    if (opt.initial_conditions.distribution) |dist| switch (dist) {
        .maxwell_boltzmann => |mb| {
            if (!isNonNegative(mb.temperature)) return fail("MAXWELL-BOLTZMANN TEMPERATURE MUST BE NON-NEGATIVE");
        },

        .wigner => |wig| {
            if (wig.temperature) |t| if (!isNonNegative(t)) return fail("WIGNER TEMPERATURE MUST BE NON-NEGATIVE");

            if (wig.gamma != null and wig.method != null) {
                return fail("GAMMA AND METHOD MUST NOT BE SPECIFIED SIMULTANEOUSLY FOR WIGNER SAMPLING");
            }

            if (wig.gamma == null and wig.method == null and opt.potential != .ab_initio) {
                return fail("EITHER GAMMA OR METHOD MUST BE SPECIFIED FOR WIGNER SAMPLING");
            }

            if (wig.gamma) |gam| {
                if (wig.temperature != null) return fail("TEMPERATURE IS NOT SUPPORTED FOR WIGNER SAMPLING WITH GAMMA");

                if (opt.potential == .ab_initio) return fail("GAMMA VECTOR IS NOT SUPPORTED FOR AB INITIO POTENTIAL");

                if (gam.len == 0) return fail("WIGNER GAMMA VECTOR MUST NOT BE EMPTY");

                for (gam) |g| if (!isPositive(g)) return fail("WIGNER GAMMA VALUES MUST BE GREATER THAN 0");

                if (opt.initial_conditions.position) |pos| if (gam.len != pos.len) {
                    return fail("WIGNER GAMMA VECTOR MUST HAVE THE SAME LENGTH AS POSITION VECTOR");
                };
            }

            if (wig.method != null or opt.potential == .ab_initio) {
                if (opt.initial_conditions.position != null) {
                    return fail("INITIAL POSITION MUST NOT BE SPECIFIED FOR AB INITIO WIGNER SAMPLING");
                }

                if (opt.initial_conditions.momentum != null) {
                    return fail("INITIAL MOMENTUM MUST NOT BE SPECIFIED FOR AB INITIO WIGNER SAMPLING");
                }
            }

            if (wig.method) |mopt| {
                if (opt.potential != .ab_initio) return fail("AB INITIO METHOD FOR WIGNER SAMPLING IS NOT SUPPORTED FOR MODEL POTENTIALS");

                const has_hessian = switch (mopt) {
                    inline else => |m| m.hessian != null,
                };

                if (!has_hessian) return fail("HESSIAN MUST BE CONFIGURED IN ELECTRONIC STRUCTURE METHOD FOR WIGNER SAMPLING");

                const has_gradient = switch (mopt) {
                    inline else => |m| m.gradient != null,
                };

                if (has_gradient) return fail("GRADIENT MUST NOT BE SPECIFIED IN ELECTRONIC STRUCTURE FOR WIGNER SAMPLING");

                switch (mopt) {
                    .hartree_fock => {},
                    inline else => |m| if (m.hartree_fock.gradient != null) {
                        return fail("GRADIENT MUST NOT BE SPECIFIED IN HARTREE-FOCK FOR WIGNER SAMPLING");
                    },
                }

                switch (mopt) {
                    inline .configuration_interaction, .casscf => |m| {
                        if (m.nacv != null) return fail("NACV MUST NOT BE SPECIFIED IN ELECTRONIC STRUCTURE FOR WIGNER SAMPLING");

                        const states = switch (m.hessian.?) {
                            inline else => |h| h.states orelse &[_]u32{0},
                        };

                        if (states.len != 1 or states[0] >= m.nstate) {
                            return fail("WIGNER SAMPLING REQUIRES EXACTLY ONE AVAILABLE HESSIAN STATE");
                        }
                    },
                    else => {},
                }
            }
        },
    };

    if (opt.initial_conditions.position == null and opt.potential != .ab_initio) {
        return fail("INITIAL POSITION VECTOR MUST BE PROVIDED FOR MODEL POTENTIALS");
    }

    if (opt.potential == .ab_initio) {
        switch (opt.potential.ab_initio) {
            inline else => |m| {
                if (m.optimize != null) return fail("GEOMETRY OPTIMIZATION IS NOT SUPPORTED FOR AB INITIO POTENTIAL");

                if (m.frequency != null) return fail("FREQUENCY CALCULATION IS NOT SUPPORTED FOR AB INITIO POTENTIAL");

                if (m.hessian != null) return fail("HESSIAN CALCULATION IS NOT SUPPORTED FOR AB INITIO POTENTIAL");
            },
        }

        const has_grad = switch (opt.potential.ab_initio) {
            inline else => |m| m.gradient != null,
        };

        if (!has_grad) return fail("GRADIENT CALCULATION IS MANDATORY FOR AB INITIO POTENTIAL");
    }

    if (opt.potential == .ab_initio and !opt.adiabatic) return fail("DIABATIC SIMULATION IS NOT SUPPORTED FOR AB INITIO POTENTIAL");

    if (opt.potential == .ab_initio and opt.nonadiabatic != null) {
        if (opt.potential.ab_initio == .configuration_interaction) {
            if (opt.potential.ab_initio.configuration_interaction.space != .cas) {
                return fail("TRUNCATED CI IS NOT SUPPORTED FOR NONADIABATIC DYNAMICS");
            }
        }

        const mult, const penalty, const nstate, const has_nacv = switch (opt.potential.ab_initio) {
            .casscf => |c| .{ c.multiplicity, c.spin_penalty, c.nstate, c.nacv != null },
            .configuration_interaction => |ci| .{ ci.space.cas.multiplicity, ci.space.cas.spin_penalty, ci.nstate, ci.nacv != null },
            else => return fail("AB INITIO NONADIABATIC DYNAMICS IS ONLY SUPPORTED WITH CASSCF OR CONFIGURATION INTERACTION"),
        };

        if (mult != 1 and mult != 3) return fail("ONLY SINGLET AND TRIPLET MULTIPLICITIES ARE SUPPORTED FOR AB INITIO NAMD");

        const lambda = penalty orelse 0;

        if (!std.math.isFinite(lambda) or lambda <= 0) return fail("FINITE POSITIVE SPIN PENALTY IS MANDATORY FOR AB INITIO NAMD");

        if (nstate < 2) return fail("AT LEAST 2 STATES ARE REQUIRED FOR AB INITIO NONADIABATIC DYNAMICS");

        const coupling: ?CouplingOptions, const needs_nacv: bool = switch (opt.nonadiabatic.?) {
            .ehrenfest => |eh| .{ eh.coupling, true },
            .surface_hopping => |sh| switch (sh) {
                .fewest_switches => |fs| .{ fs.coupling, true },
                .landau_zener => .{ null, false },
            },
        };

        if (coupling) |c| if (c != .nacv) return fail("ONLY NACV COUPLING IS SUPPORTED FOR AB INITIO EHRENFEST AND FSSH");

        if (needs_nacv and !has_nacv) return fail("NACV MUST BE CONFIGURED FOR AB INITIO EHRENFEST AND FSSH");
    }

    if (opt.nonadiabatic) |na| switch (na) {
        .surface_hopping => |sh| switch (sh) {
            .fewest_switches => |fs| {
                if (fs.alpha != null and !opt.adiabatic) return fail("DECOHERENCE CORRECTION IS ONLY SUPPORTED FOR ADIABATIC SIMULATIONS");

                if (fs.alpha) |a| if (!isPositive(a)) return fail("DECOHERENCE PARAMETER ALPHA MUST BE POSITIVE");

                if (opt.adiabatic and fs.coupling == null) {
                    return fail("TIME-DERIVATIVE COUPLING MUST BE EXPLICITLY PROVIDED FOR ADIABATIC FSSH");
                }

                if (!opt.adiabatic and fs.coupling != null) {
                    return fail("TIME-DERIVATIVE COUPLING IS NOT SUPPORTED FOR DIABATIC SIMULATIONS");
                }

                const nacv_message = "NACV TDC MISSES THE EXPLICIT TIME DEPENDENCE OF THE POTENTIAL, USE 'hst' OR 'npi' COUPLING";

                if (fs.coupling) |c| if (c == .nacv and isTimeDependent(opt.potential)) return fail(nacv_message);

                if (fs.reflect_frustrated and (fs.coupling == null or fs.coupling.? != .nacv)) {
                    return fail("FRUSTRATED HOP REFLECTION REQUIRES NACV TIME-DERIVATIVE COUPLING");
                }

                if (fs.nstep == 0) return fail("ELECTRONIC SUBSTEP COUNT MUST BE GREATER THAN 0");

                if (fs.norm_tolerance) |tol| if (!isPositive(tol)) return fail("NORM TOLERANCE MUST BE POSITIVE");
            },

            .landau_zener => |lz| {
                if (!opt.adiabatic and lz.multi_state != .normal) {
                    return fail("MULTI-STATE LANDAU-ZENER SELECTION 'NEAREST' AND 'MAXDIFF' ONLY SUPPORT ADIABATIC BASIS");
                }
            },
        },

        .ehrenfest => |eh| {
            if (opt.adiabatic and eh.coupling == null) {
                return fail("TIME-DERIVATIVE COUPLING MUST BE EXPLICITLY PROVIDED FOR ADIABATIC EHRENFEST");
            }

            if (!opt.adiabatic and eh.coupling != null) return fail("TIME-DERIVATIVE COUPLING IS NOT SUPPORTED FOR DIABATIC SIMULATIONS");

            const nacv_message = "NACV TDC MISSES THE EXPLICIT TIME DEPENDENCE OF THE POTENTIAL, USE 'hst' OR 'npi' COUPLING";

            if (eh.coupling) |c| if (c == .nacv and isTimeDependent(opt.potential)) return fail(nacv_message);

            if (eh.nstep == 0) return fail("ELECTRONIC SUBSTEP COUNT MUST BE GREATER THAN 0");

            if (eh.norm_tolerance) |tol| if (!isPositive(tol)) return fail("NORM TOLERANCE MUST BE POSITIVE");
        },
    };

    const has_state_coef = opt.write.state_coefficient != null or opt.stream.state_coefficient != null;

    if (has_state_coef) {
        const has_coefs = if (opt.nonadiabatic) |na| switch (na) {
            .surface_hopping => |sh| sh == .fewest_switches,
            .ehrenfest => true,
        } else false;

        if (!has_coefs) return fail("STATE COEFFICIENT OUTPUT IS ONLY SUPPORTED WITH FEWEST SWITCHES OR EHRENFEST");
    }

    if (opt.potential == .ab_initio) switch (opt.potential.ab_initio) {
        inline .casscf, .configuration_interaction => |cas_or_ci| {
            if (opt.initial_conditions.state >= cas_or_ci.nstate) {
                return fail("REQUESTED ELECTRONIC STATE EXCEEDS NUMBER OF ELECTRONIC STATES");
            }

            if (cas_or_ci.gradient) |grad| {
                const grad_states = switch (grad) {
                    inline else => |g| g.states,
                };

                if (grad_states != null) return fail("GRADIENT STATE MUST NOT BE SPECIFIED FOR AB INITIO POTENTIAL");
            }

            if (cas_or_ci.nacv) |nacv| {
                const nacv_pairs = switch (nacv) {
                    inline else => |n| n.pairs,
                };

                if (nacv_pairs != null) return fail("NACV PAIRS MUST NOT BE SPECIFIED FOR AB INITIO POTENTIAL");
            }

            if (cas_or_ci.nacv != null and cas_or_ci.nstate < 2) return fail("AT LEAST 2 STATES ARE REQUIRED FOR NACV CALCULATION");
        },

        .hartree_fock => if (opt.initial_conditions.state > 0) {
            return fail("REQUESTED ELECTRONIC STATE IS NOT SUPPORTED FOR HARTREE-FOCK POTENTIAL");
        },

        .moller_plesset => if (opt.initial_conditions.state > 0) {
            return fail("REQUESTED ELECTRONIC STATE IS NOT SUPPORTED FOR MOLLER-PLESSET POTENTIAL");
        },
    };

    if (opt.thermostat != null and opt.nonadiabatic != null) return fail("THERMOSTATS ARE NOT SUPPORTED FOR NONADIABATIC DYNAMICS");

    if (opt.thermostat) |topt| switch (topt) {
        .berendsen => |bopt| {
            if (!isNonNegative(bopt.temperature)) return fail("TEMPERATURE MUST BE NON-NEGATIVE");

            if (!isPositive(bopt.tau)) return fail("COUPLING CONSTANT TAU MUST BE POSITIVE");
        },
        .langevin => |lopt| {
            if (!isNonNegative(lopt.temperature)) return fail("TEMPERATURE MUST BE NON-NEGATIVE");

            if (!isNonNegative(lopt.gamma)) return fail("FRICTION COEFFICIENT MUST BE NON-NEGATIVE");
        },
    };
}

/// Validates determinant excitation spaces, state counts, and derivative requests for configuration interaction.
fn checkConfigurationInteraction(opt: configuration_interaction.Options) !void {
    try checkHartreeFock(effectiveHartreeFock(opt));

    if (opt.hartree_fock.integral_direct != null) return fail("INTEGRAL DIRECT CALCULATION IS NOT SUPPORTED FOR CONFIGURATION INTERACTION");

    try checkReference("CI", opt);

    try checkWriteCalculated(opt);

    switch (opt.space) {
        .cas => |c| {
            try checkCasReference("CASCI", opt.hartree_fock);

            try checkActiveSpace("CASCI", c);
        },
        .excitations => |ex| {
            if (ex.levels.len == 0) return fail("CI EXCITATION LEVELS LIST MUST NOT BE EMPTY");

            for (ex.levels) |k| if (k == 0) return fail("CI EXCITATION LEVEL MUST BE GREATER THAN 0");

            for (ex.levels, 0..) |k, i| if (std.mem.indexOfScalar(u32, ex.levels[i + 1 ..], k) != null) {
                return fail("CI EXCITATION LEVELS MUST NOT BE REPEATED");
            };

            if (ex.multiplicity) |m| {
                if (m == 0) return fail("CI TARGET MULTIPLICITY MUST BE GREATER THAN 0");

                if ((m + opt.hartree_fock.multiplicity) % 2 != 0) {
                    return fail("CI TARGET MULTIPLICITY IS INCOMPATIBLE WITH THE REFERENCE SPIN PARITY");
                }
            }

            if (ex.multiplicity != null and ex.spin_penalty == null) return fail("CI TARGET MULTIPLICITY REQUIRES A SPIN PENALTY");

            if (ex.spin_penalty) |pen| {
                if (pen < 0 or !std.math.isFinite(pen)) return fail("CI SPIN PENALTY MUST BE FINITE AND NON-NEGATIVE");

                const ghf = opt.hartree_fock.generalized != null;

                if (ghf) return fail("CI SPIN PENALTY REQUIRES A RESTRICTED INSTEAD OF A GENERALIZED HARTREE-FOCK REFERENCE");
            }
        },
    }

    if ((opt.nthreads orelse 1) == 0) return fail("THREAD COUNT MUST BE GREATER THAN 0");

    if (opt.nstate == 0) return fail("NUMBER OF CI STATES MUST BE GREATER THAN 0");

    if (opt.davidson) |d| {
        if (d.iterations == 0) return fail("DAVIDSON ITERATION COUNT MUST BE GREATER THAN 0");

        if (d.subspace < 2) return fail("DAVIDSON SUBSPACE SIZE PER ROOT MUST BE AT LEAST 2");

        if (!(d.threshold > 0) or !std.math.isFinite(d.threshold)) return fail("DAVIDSON THRESHOLD MUST BE FINITE AND POSITIVE");

        if (!(d.coupling > 0) or !std.math.isFinite(d.coupling)) return fail("DAVIDSON BLOCK COUPLING MUST BE FINITE AND POSITIVE");
    }

    if (opt.hartree_fock.generalized != null and opt.nacv != null) {
        return fail("NONADIABATIC COUPLING REQUIRES A RESTRICTED INSTEAD OF A GENERALIZED HARTREE-FOCK REFERENCE");
    }

    try checkMultiState("CI", opt);
}

/// Validates self-consistent field convergence parameters, spin multiplicity, and integral direct settings.
fn checkHartreeFock(opt: hartree_fock.Options) !void {
    if (opt.cosx) |c| {
        if (c.grid.radial == 0 or !isLebedevSize(c.grid.angular)) {
            return fail("COSX GRID REQUIRES RADIAL POINTS > 0 AND ANGULAR SIZE 50, 74, 110, 302, 590, OR 974");
        }
    }

    const direct_ri = opt.integral_direct != null and opt.aux_basis != null;

    if (direct_ri) return fail("INTEGRAL DIRECT AND DENSITY FITTING (RI) ARE MUTUALLY EXCLUSIVE");

    if (opt.integral_direct) |direct| {
        if (!isPositive(direct.screening)) return fail("INTEGRAL DIRECT SCREENING THRESHOLD MUST BE GREATER THAN 0");

        if (opt.response != null) return fail("CPHF RESPONSE PROPERTIES ARE NOT SUPPORTED FOR INTEGRAL DIRECT HARTREE-FOCK");

        if (opt.write.integrals.coulomb != null or opt.write.integrals.coulomb_d1 != null) {
            return fail("COULOMB INTEGRALS WRITE REQUESTED BUT INTEGRAL DIRECT HARTREE-FOCK IS ENABLED");
        }
    }

    if ((opt.nthreads orelse 1) == 0) return fail("THREAD COUNT MUST BE GREATER THAN 0");

    try checkWriteCalculated(opt);

    try checkOptimize(opt);

    try checkNumericDerivatives(opt);

    const needs_derivs = (opt.gradient != null and opt.gradient.? == .analytic) or opt.response != null;

    if (!needs_derivs) inline for (.{ "coulomb", "hamiltonian", "kinetic", "nuclear", "overlap" }) |name| {
        const upper = comptime blk: {
            var buf: [name.len]u8 = undefined;

            break :blk std.ascii.upperString(&buf, name)[0..name.len].*;
        };

        if (@field(opt.write.integrals, name ++ "_d1") != null) {
            return fail(upper ++ " DERIVATIVE WRITE REQUESTED BUT " ++ upper ++ " DERIVATIVE IS NOT CALCULATED");
        }
    };

    if (opt.multiplicity == 0) return fail("MULTIPLICITY MUST BE GREATER THAN 0");

    const is_open_shell = opt.multiplicity > 1;

    if (is_open_shell and opt.generalized == null) return fail("OPEN SHELL IS NOT SUPPORTED UNLESS GENERALIZED HARTREE-FOCK IS ENABLED");

    try checkSystem(opt.system);

    if (opt.basis.len == 0) return fail("BASIS SET G94 PATH IS EMPTY");

    if (opt.iterations == 0) return fail("SCF ITERATIONS MUST BE GREATER THAN 0");

    if (!isPositive(opt.threshold)) return fail("SCF CONVERGENCE THRESHOLD MUST BE GREATER THAN 0");

    if (opt.dft) |d| {
        if (opt.generalized != null) {
            return fail("GENERALIZED HARTREE-FOCK DFT IS NOT SUPPORTED, THE COLLINEAR TREATMENT WOULD IGNORE THE ALPHA-BETA DENSITY");
        }

        if (opt.gradient) |g| if (g == .analytic) return fail("ANALYTIC GRADIENTS ARE NOT SUPPORTED FOR DFT CALCULATIONS");

        if (opt.hessian) |h| if (h == .seminumeric) return fail("SEMINUMERIC HESSIANS ARE NOT SUPPORTED FOR DFT CALCULATIONS");

        if (opt.response != null) return fail("CPKS RESPONSE PROPERTIES ARE NOT SUPPORTED FOR DFT CALCULATIONS");

        if (d.grid.radial == 0) return fail("DFT RADIAL GRID POINTS MUST BE GREATER THAN 0");

        if (!isLebedevSize(d.grid.angular)) return fail("DFT ANGULAR GRID SIZE IS NOT SUPPORTED. USE 50, 74, 110, 302, 590, OR 974");

        if (d.exchange_correlation != null and (d.exchange != null or d.correlation != null)) {
            return fail("CANNOT SPECIFY BOTH EXCHANGE_CORRELATION AND INDIVIDUAL FUNCTIONALS");
        }

        if (d.exchange_correlation == null and d.exchange == null and d.correlation == null) {
            return fail("MUST SPECIFY EITHER EXCHANGE_CORRELATION OR EXCHANGE AND/OR CORRELATION FUNCTIONALS");
        }
    }

    if (opt.response) |r| {
        if (r.iterations == 0) return fail("CPHF RESPONSE ITERATIONS MUST BE GREATER THAN 0");

        if (!isPositive(r.threshold)) return fail("CPHF RESPONSE THRESHOLD MUST BE GREATER THAN 0");
    }
}

/// Validates atomic basis paths, molecular coordinates, and integral computation versus print requests.
fn checkMolecularIntegrals(opt: molecular_integrals.Options) !void {
    try checkSystem(opt.system);

    if (opt.basis.len == 0) return fail("BASIS SET G94 PATH IS EMPTY");

    if ((opt.nthreads orelse 1) == 0) return fail("THREAD COUNT MUST BE GREATER THAN 0");

    const is_c_ri = opt.calculate.coulomb_ri or opt.calculate.coulomb_ri_d1;
    const is_c_2c = opt.calculate.coulomb_2c or opt.calculate.coulomb_2c_d1;
    const is_c_3c = opt.calculate.coulomb_3c or opt.calculate.coulomb_3c_d1;

    const needs_aux = is_c_ri or is_c_2c or is_c_3c;

    if (needs_aux and opt.aux_basis == null) return fail("DENSITY FITTING REQUIRES AN AUXILIARY BASIS");

    inline for (@typeInfo(@TypeOf(opt.calculate)).@"struct".field_names) |name| {
        const upper = comptime blk: {
            if (std.mem.indexOf(u8, name, "_ri") != null) break :blk "FITTING";

            if (std.mem.indexOf(u8, name, "_2c") != null) break :blk "COULOMB 2-CENTER";
            if (std.mem.indexOf(u8, name, "_3c") != null) break :blk "COULOMB 3-CENTER";

            break :blk switch (name[0]) {
                'c' => "COULOMB",
                'h' => "HAMILTONIAN",
                'k' => "KINETIC",
                'n' => "NUCLEAR",
                'o' => "OVERLAP",
                else => unreachable,
            };
        };

        const kind = comptime if (std.mem.endsWith(u8, name, "_d1")) "DERIVATIVE" else "INTEGRALS";

        const target_name = upper ++ " " ++ kind;

        const msg_print = target_name ++ " PRINT REQUESTED BUT " ++ target_name ++ " ARE NOT CALCULATED";
        const msg_write = target_name ++ " WRITE REQUESTED BUT " ++ target_name ++ " ARE NOT CALCULATED";

        if (@field(opt.log, name) and !@field(opt.calculate, name)) return fail(msg_print);

        if (@field(opt.write, name) != null and !@field(opt.calculate, name)) return fail(msg_write);
    }
}

/// Validates perturbation theory order, reference state compatibility, and correlation energy options.
fn checkMollerPlesset(opt: moller_plesset.Options) !void {
    try checkHartreeFock(effectiveHartreeFock(opt));

    if (opt.hartree_fock.integral_direct != null) {
        return fail("INTEGRAL DIRECT CALCULATION IS NOT SUPPORTED FOR MOLLER-PLESSET PERTURBATION THEORY");
    }

    try checkReference("MPPT", opt);

    try checkWriteCalculated(opt);

    try checkOptimize(opt);

    try checkNumericDerivatives(opt);

    if (opt.order < 2) return fail("MØLLER-PLESSET PERTURBATION ORDER MUST BE AT LEAST 2 (MP2)");

    if (opt.order > 2 and opt.hartree_fock.cosx != null) {
        return fail("MØLLER-PLESSET ORDER ABOVE 2 IS NOT SUPPORTED WITH COSX");
    }

    const hf_aux, const mp_aux = .{ opt.hartree_fock.aux_basis, opt.aux_basis };

    const same_aux = if (hf_aux != null and mp_aux != null) std.mem.eql(u8, hf_aux.?, mp_aux.?) else hf_aux == null and mp_aux == null;

    if (opt.order > 2 and !same_aux) {
        return fail("MØLLER-PLESSET ORDER ABOVE 2 REQUIRES THE SAME AUXILIARY BASIS AS HARTREE-FOCK");
    }

    if ((opt.nthreads orelse 1) == 0) return fail("THREAD COUNT MUST BE GREATER THAN 0");
}

/// Validates multi-state target index bounds, derivative state selections, and nonadiabatic coupling pairs.
fn checkMultiState(comptime method_name: []const u8, opt: anytype) !void {
    try checkOptimize(opt);

    try checkNumericDerivatives(opt);

    if (opt.gradient) |gradopt| {
        const states = switch (gradopt) {
            inline else => |g| g.states orelse &[_]u32{0},
        };

        if (states.len == 0) return fail(method_name ++ " GRADIENT STATES LIST MUST NOT BE EMPTY");

        for (states) |s| if (s >= opt.nstate) return fail("GRADIENT STATE MUST BE LESS THAN NUMBER OF STATES");
    }

    if (opt.hessian) |hessopt| {
        const states = switch (hessopt) {
            inline else => |h| h.states orelse &[_]u32{0},
        };

        if (states.len == 0) return fail(method_name ++ " HESSIAN STATES LIST MUST NOT BE EMPTY");

        for (states) |s| if (s >= opt.nstate) return fail("HESSIAN STATE MUST BE LESS THAN NUMBER OF STATES");
    }

    if (opt.nacv) |nacvopt| {
        if (opt.nstate < 2) return fail("AT LEAST 2 STATES ARE REQUIRED FOR NACV CALCULATION");

        const pairs = switch (nacvopt) {
            inline else => |n| n.pairs orelse &[_][2]u32{.{ 0, 1 }},
        };

        if (pairs.len == 0) return fail(method_name ++ " NACV PAIRS LIST MUST NOT BE EMPTY");

        for (pairs) |pair| {
            if (pair[0] == pair[1]) return fail("NACV STATES MUST BE DISTINCT");

            if (pair[0] >= opt.nstate or pair[1] >= opt.nstate) return fail("NACV STATES MUST BE LESS THAN NUMBER OF STATES");
        }
    }

    if (opt.optimize) |optopt| {
        const gradopt = switch (optopt) {
            .bfgs => |b| b.gradient,
            .steepest_descent => |s| s.gradient,
        };

        const states = switch (gradopt) {
            inline else => |g| g.states orelse &[_]u32{0},
        };

        if (states.len != 1) return fail("EXACTLY ONE STATE MUST BE SPECIFIED FOR GEOMETRY OPTIMIZATION");

        if (states[0] >= opt.nstate) return fail("OPTIMIZATION STATE MUST BE LESS THAN NUMBER OF STATES");
    }
}

/// Validates the geometry optimizer settings: a positive iteration count, BFGS trust radius, steepest descent step, and convergence limits.
fn checkOptimize(opt: anytype) !void {
    const optopt = opt.optimize orelse return;

    const iterations = switch (optopt) {
        inline else => |o| o.iterations,
    };

    if (iterations == 0) return fail("OPTIMIZATION ITERATIONS MUST BE GREATER THAN 0");

    if (optopt == .bfgs and !isPositive(optopt.bfgs.trust_radius)) return fail("BFGS TRUST RADIUS MUST BE GREATER THAN 0");

    if (optopt == .steepest_descent and !isPositive(optopt.steepest_descent.step)) {
        return fail("STEEPEST DESCENT STEP MUST BE GREATER THAN 0");
    }

    const conv = switch (optopt) {
        inline else => |o| o.convergence,
    };

    const limits = [_]f64{ conv.gradient_max, conv.gradient_rms, conv.step_max, conv.step_rms };

    for (limits) |limit| if (!isPositive(limit)) return fail("OPTIMIZATION CONVERGENCE LIMITS MUST BE GREATER THAN 0");

    const gradopt = switch (optopt) {
        inline else => |o| o.gradient,
    };

    if (gradopt == .numeric) try checkFiniteDifference(gradopt.numeric);
}

/// Validates the finite difference step and the optional convergence threshold of one numerical derivative option.
fn checkFiniteDifference(numeric: anytype) !void {
    if (!isPositive(numeric.step)) return fail("FINITE DIFFERENCE STEP MUST BE GREATER THAN 0");

    if (numeric.threshold) |t| if (!isPositive(t)) return fail("FINITE DIFFERENCE CONVERGENCE THRESHOLD MUST BE GREATER THAN 0");
}

/// Validates the numerical gradient, Hessian, and nonadiabatic coupling options of an electronic structure method.
fn checkNumericDerivatives(opt: anytype) !void {
    inline for (.{ "gradient", "hessian", "nacv" }) |field| if (comptime @hasField(@TypeOf(opt), field)) {
        if (@field(opt, field)) |derivative| if (derivative == .numeric) try checkFiniteDifference(derivative.numeric);
    };

    if (comptime @hasField(@TypeOf(opt), "hessian")) if (opt.hessian) |hessopt| {
        if (hessopt == .seminumeric) try checkFiniteDifference(hessopt.seminumeric);
    };
}

/// Validates the plots, their grid, frame rate, and written image of a line plot.
fn checkLinePlot(opt: line_plot.Options) !void {
    if (opt.plots.len == 0) return fail("LINE PLOT REQUIRES AT LEAST ONE PLOT");

    for (opt.plots) |plot| {
        if (opt.write.image != null and plot.files.len == 0) return fail("SAVED LINE PLOT REQUIRES AT LEAST ONE FILE");

        try checkPlotLines(plot);
    }

    if (opt.layout) |layout| {
        for (layout) |count| if (count == 0 or count > opt.plots.len) {
            return failFmt("LINE PLOT LAYOUT MUST HAVE BETWEEN 1 AND {d} ROWS AND COLUMNS", .{opt.plots.len});
        };

        if (layout[0] * layout[1] < opt.plots.len) {
            return failFmt("LINE PLOT LAYOUT OF {d} x {d} HAS NO SPACE FOR {d} PLOTS", .{ layout[0], layout[1], opt.plots.len });
        }
    }

    if (opt.fps == 0) return fail("LINE PLOT FRAMES PER SECOND MUST BE GREATER THAN 0");

    if (opt.write.image) |path| if (!std.ascii.endsWithIgnoreCase(path, ".png")) {
        return failFmt("LINE PLOT IMAGE '{s}' MUST HAVE THE '.png' EXTENSION", .{path});
    };

    if (opt.write.size) |size| for (size) |length| if (!(length >= 2 and length <= line_plot.MAX_IMAGE_SIZE)) {
        return failFmt("LINE PLOT IMAGE SIZE MUST BE BETWEEN 2 AND {d} CENTIMETERS", .{line_plot.MAX_IMAGE_SIZE});
    };

    if (!(opt.write.dpi >= 72 and opt.write.dpi <= 2400)) return fail("LINE PLOT IMAGE RESOLUTION MUST BE BETWEEN 72 AND 2400 DPI");
}

/// Validates the files, columns, animation, line options, and axes of one plot.
fn checkPlotLines(opt: line_plot.PlotOptions) !void {
    if (opt.columns.len != 0 and opt.columns.len != opt.files.len) return fail("LINE PLOT COLUMNS MUST HAVE ONE ENTRY PER FILE");

    for (opt.columns) |selected| if (selected != null and selected.?.len == 0) return fail("LINE PLOT COLUMNS OF A FILE MUST NOT BE EMPTY");

    if (opt.animate.len > opt.files.len) return fail("LINE PLOT ANIMATION MUST NOT HAVE MORE ENTRIES THAN FILES");

    for (opt.alphas) |alpha| if (!((alpha orelse 1) >= 0 and (alpha orelse 1) <= 1)) {
        return fail("LINE PLOT ALPHAS MUST BE BETWEEN 0 AND 1");
    };

    for (opt.colors) |color| if (color) |text| if (line_plot.parseColor(text) == null) {
        return failFmt("LINE PLOT COLOR '{s}' IS NEITHER A KNOWN NAME NOR 6 HEXADECIMAL DIGITS", .{text});
    };

    for (opt.widths) |width| if (!isPositive(width orelse 1)) return fail("LINE PLOT WIDTHS MUST BE FINITE AND GREATER THAN 0");

    for (opt.offsets) |offset| if (!std.math.isFinite(offset orelse 0)) return fail("LINE PLOT OFFSETS MUST BE FINITE");

    for (opt.scales) |scale| if (!std.math.isFinite(scale orelse 1)) return fail("LINE PLOT SCALES MUST BE FINITE");

    for ([_]line_plot.AxisOptions{ opt.x, opt.y }) |axis| if (axis.limits) |limits| {
        if (!std.math.isFinite(limits[0]) or !std.math.isFinite(limits[1]) or !(limits[0] < limits[1])) {
            return fail("LINE PLOT AXIS LIMITS MUST BE FINITE AND INCREASING");
        }

        if (axis.logarithmic and !(limits[0] > 0)) return fail("LIMITS OF A LOGARITHMIC LINE PLOT AXIS MUST BE POSITIVE");
    };
}

/// Validates the size, camera, meshes, and written image of a molecular view.
fn checkMolecularView(opt: viewer.Options) !void {
    if (opt.cube != null and opt.file == null) return fail("MOLECULAR VIEW WITH A CUBE REQUIRES A FILE WITH THE MOLECULE");

    if (opt.write.image) |path| {
        if (opt.file == null) return fail("SAVED MOLECULAR VIEW REQUIRES A FILE WITH THE MOLECULE");

        if (!std.ascii.endsWithIgnoreCase(path, ".png")) {
            return failFmt("MOLECULAR VIEW IMAGE '{s}' MUST HAVE THE '.png' EXTENSION", .{path});
        }
    }

    for (opt.size) |length| if (length == 0 or length > 16384) return fail("MOLECULAR VIEW SIZE MUST BE BETWEEN 1 AND 16384 PIXELS");

    const camera, const q = .{ opt.camera, opt.camera.orientation };

    if (!isPositive(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3])) {
        return fail("MOLECULAR VIEW CAMERA ORIENTATION MUST BE A NONZERO QUATERNION");
    }

    if (!isNonNegative(camera.distance orelse 0)) return fail("MOLECULAR VIEW CAMERA DISTANCE MUST NOT BE NEGATIVE");

    if (!(camera.fov > 0 and camera.fov < 180)) return fail("MOLECULAR VIEW FIELD OF VIEW MUST BE BETWEEN 0 AND 180 DEGREES");

    if (!isPositive(camera.near_plane) or !isPositive(camera.far_plane)) return fail("MOLECULAR VIEW CAMERA PLANES MUST BE GREATER THAN 0");

    const subdivisions, const sectors = .{ opt.atoms.sphere_subdivisions, opt.atoms.cylinder_sectors };

    if (subdivisions < 2 or subdivisions > 4) return fail("MOLECULAR VIEW SPHERE SUBDIVISIONS MUST BE BETWEEN 2 AND 4");

    if (sectors < 4 or sectors > 48) return fail("MOLECULAR VIEW CYLINDER SECTORS MUST BE BETWEEN 4 AND 48");

    if (!isNonNegative(opt.orbital.isovalue orelse 0)) return fail("MOLECULAR VIEW ISOVALUE MUST NOT BE NEGATIVE");

    if (!(opt.write.scale >= 1 and opt.write.scale <= 8)) return fail("MOLECULAR VIEW IMAGE SCALE MUST BE BETWEEN 1 AND 8");
}

/// Validates the evaluation grid of a potential energy surface plot.
fn checkPotentialPlot(opt: potential_plot.Options) !void {
    if (opt.grid.npoint == 0 or opt.grid.bounds.len == 0) return fail("POTENTIAL PLOT GRID MUST HAVE POINTS AND BOUNDS");

    for (opt.grid.bounds) |b| if (!std.math.isFinite(b[0]) or !std.math.isFinite(b[1]) or !(b[0] < b[1])) {
        return fail("GRID BOUNDS MIN MUST BE FINITE AND LESS THAN MAX");
    };
}

/// Validates that a Miller-Rabin test uses at least one random base where its fixed bases are not a proof.
fn checkMillerRabin(algorithm: prime_numbers.PrimalityAlgorithm) !void {
    if (algorithm == .miller_rabin and algorithm.miller_rabin.rounds == 0) return fail("MILLER-RABIN ROUNDS MUST BE GREATER THAN 0");
}

/// Validates that the Lucas-Lehmer test is only requested for Mersenne numbers.
fn checkPrimeCheck(opt: prime_numbers.CheckOptions) !void {
    const algorithm = opt.algorithm orelse return;

    if (algorithm == .lucas_lehmer and opt.number != .mersenne) return fail("LUCAS-LEHMER TEST REQUIRES A MERSENNE NUMBER");

    try checkMillerRabin(algorithm);
}

/// Validates the prime count, logging and export intervals, and the primality test of a prime number sequence.
fn checkPrimeGenerate(opt: prime_numbers.GenerateOptions) !void {
    if (opt.count == 0) return fail("PRIME NUMBER COUNT MUST BE GREATER THAN 0");

    if (opt.log_interval == 0) return fail("LOG INTERVAL MUST BE GREATER THAN 0");

    if (opt.write.interval) |interval| {
        if (interval == 0) return fail("PRIME NUMBER WRITE INTERVAL MUST BE GREATER THAN 0");

        if (opt.write.primes == null) return fail("PRIME NUMBER WRITE INTERVAL REQUIRES AN OUTPUT PATH");
    }

    const algorithm = opt.algorithm orelse return;

    if (algorithm == .lucas_lehmer and opt.sequence != .mersenne) return fail("LUCAS-LEHMER TEST REQUIRES THE MERSENNE SEQUENCE");

    try checkMillerRabin(algorithm);
}

/// Validates coordinate grid boundaries, mass arrays, boundary absorption, and wavepacket initial conditions.
fn checkQuantumDynamics(opt: quantum_dynamics.Options) !void {
    if (opt.partial_waves) |pw| {
        if (opt.grid.bounds.len != 1) return fail("PARTIAL WAVES REQUIRE EXACTLY 1 GRID DIMENSION");

        if (pw.step == 0) return fail("PARTIAL WAVES STEP MUST BE GREATER THAN 0");

        if (pw.log_interval == 0) return fail("PARTIAL WAVES LOG INTERVAL MUST BE GREATER THAN 0");

        if ((pw.threads orelse 1) == 0) return fail("PARTIAL WAVES THREAD COUNT MUST BE GREATER THAN 0");

        if (opt.flux_analysis == null) return fail("PARTIAL WAVES REQUIRE FLUX ANALYSIS TO BE CONFIGURED");

        if (opt.flux_analysis) |fa| if (fa.flux_bounds.len > 0 and fa.flux_bounds[0][1] <= 0) {
            return fail("PARTIAL WAVES REQUIRE POSITIVE FLUX BOUND");
        };
    }

    if (opt.potential == .ab_initio) return fail("AB INITIO POTENTIAL IS NOT SUPPORTED FOR QUANTUM DYNAMICS");

    if (!(opt.time_step > 0) or !std.math.isFinite(opt.time_step)) return fail("TIME STEP MUST BE FINITE AND GREATER THAN 0");

    for (opt.mass) |m| if (!std.math.isFinite(m) or !(m > 0)) return fail("MASS MUST BE FINITE AND GREATER THAN 0");

    if (opt.mass.len != opt.initial_conditions.position.len) return fail("MASS VECTOR MUST HAVE THE SAME LENGTH AS POSITION VECTOR");

    if (opt.log_interval == 0) return fail("LOG INTERVAL MUST BE GREATER THAN 0");

    if (opt.grid.npoint < 2) return fail("GRID POINT COUNT MUST BE AT LEAST 2 SO THE ZERO MODE HAS ZERO MOMENTUM");

    if (!std.math.isPowerOfTwo(opt.grid.npoint)) {
        return failFmt("GRID POINT COUNT {d} MUST BE A POWER OF TWO FOR THE FOURIER TRANSFORM", .{opt.grid.npoint});
    }

    if (opt.grid.bounds.len == 0) return fail("GRID BOUNDS MUST NOT BE EMPTY");

    for (opt.grid.bounds) |b| if (!std.math.isFinite(b[0]) or !std.math.isFinite(b[1]) or !(b[0] < b[1])) {
        return fail("GRID BOUNDS MIN MUST BE FINITE AND LESS THAN MAX");
    };

    if (opt.initial_conditions.position.len == 0) return fail("INITIAL POSITION VECTOR MUST NOT BE EMPTY");

    if (opt.initial_conditions.momentum.len != opt.initial_conditions.position.len) {
        return fail("INITIAL MOMENTUM AND POSITION VECTORS MUST HAVE THE SAME LENGTH");
    }

    if (opt.initial_conditions.gamma.len != opt.initial_conditions.position.len) {
        return fail("INITIAL GAMMA VECTOR MUST HAVE THE SAME LENGTH AS POSITION VECTOR");
    }

    for (opt.initial_conditions.gamma) |g| if (!std.math.isFinite(g) or !(g > 0)) {
        return fail("INITIAL GAMMA VALUES MUST BE FINITE AND GREATER THAN 0");
    };

    if (opt.initial_conditions.position.len != opt.grid.bounds.len) {
        return fail("INITIAL CONDITIONS DIMENSION DOES NOT MATCH GRID DIMENSION");
    }

    for (opt.initial_conditions.momentum, opt.grid.bounds) |p, b| {
        const k_max = std.math.pi * @as(f64, @floatFromInt(opt.grid.npoint)) / (b[1] - b[0]);

        if (!std.math.isFinite(p) or @abs(p) >= k_max) {
            return fail("INITIAL MOMENTUM EXCEEDS THE GRID NYQUIST LIMIT");
        }
    }

    if (opt.absorbing_potential) |cap| {
        if (cap.bounds.len != opt.grid.bounds.len) return fail("ABSORBING POTENTIAL BOUNDS DIMENSION DOES NOT MATCH GRID DIMENSION");

        for (cap.bounds, opt.grid.bounds) |cb, gb| {
            const ok = std.math.isFinite(cb[0]) and std.math.isFinite(cb[1]) and cb[0] >= gb[0] and cb[1] <= gb[1] and cb[0] < cb[1];

            if (!ok) return fail("ABSORBING POTENTIAL BOUNDS MUST LIE WITHIN GRID BOUNDS AND CB[0] < CB[1]");
        }

        if (!std.math.isFinite(cap.exponent) or !(cap.exponent > 0)) return fail("ABSORBING POTENTIAL EXPONENT MUST BE GREATER THAN 0");

        if (cap.stop_norm) |sn| if (!std.math.isFinite(sn) or !(sn > 0 and sn < 1)) {
            return fail("ABSORBING POTENTIAL STOP_NORM MUST BE BETWEEN 0 AND 1");
        };
    }

    if (opt.imaginary) |imag| {
        if (imag.nstate == 0 or opt.iterations == 0) return fail("ITP STATE AND ITERATION COUNTS MUST BE GREATER THAN 0");

        if (!(imag.tolerance > 0) or !std.math.isFinite(imag.tolerance)) return fail("ITP TOLERANCE MUST BE FINITE AND POSITIVE");

        if (isTimeDependent(opt.potential)) return fail("ITP EIGENSTATE SEARCH REQUIRES A TIME-INDEPENDENT POTENTIAL");

        if (opt.absorbing_potential != null) return fail("ABSORBING POTENTIAL IS ONLY SUPPORTED FOR REAL-TIME PROPAGATION");

        if (opt.flux_analysis != null or opt.spectrum != null) return fail("FLUX AND SPECTRUM ANALYSIS REQUIRE REAL-TIME PROPAGATION");
    }

    if (opt.spectrum) |spec| if (!std.math.isFinite(spec.threshold) or !(spec.threshold > 0 and spec.threshold < 1)) {
        return fail("SPECTRUM THRESHOLD MUST BE BETWEEN 0 AND 1");
    };

    if (opt.flux_analysis) |flux| {
        if (isTimeDependent(opt.potential)) return fail("ENERGY-RESOLVED FLUX ANALYSIS IS NOT SUPPORTED FOR TIME-DEPENDENT POTENTIALS");

        for (opt.initial_conditions.momentum[1..]) |m| if (m != 0) {
            return fail("FLUX ANALYSIS REQUIRES ONLY THE FIRST MOMENTUM COORDINATE TO BE NON-ZERO");
        };

        if (flux.flux_bounds.len != opt.grid.bounds.len) return fail("FLUX ANALYSIS BOUNDS DIMENSION DOES NOT MATCH GRID DIMENSION");

        for (flux.flux_bounds, opt.grid.bounds) |fb, gb| {
            const half_dx = 0.5 * (gb[1] - gb[0]) / @as(f64, @floatFromInt(opt.grid.npoint));

            const finite = std.math.isFinite(fb[0]) and std.math.isFinite(fb[1]);

            const ok = finite and fb[0] >= gb[0] and fb[1] < gb[1] - half_dx and fb[0] < fb[1];

            if (!ok) return fail("FLUX BOUNDS MUST LIE WITHIN GRID BOUNDS EXCLUDING THE LAST GRID POINT AND FB[0] < FB[1]");
        }

        if (!std.math.isFinite(flux.e_min) or !(flux.e_min >= 0)) return fail("FLUX ANALYSIS E_MIN MUST BE NON-NEGATIVE");

        if (!std.math.isFinite(flux.e_max) or !(flux.e_max > flux.e_min)) return fail("FLUX ANALYSIS E_MAX MUST BE GREATER THAN E_MIN");

        if (!std.math.isFinite(flux.asymptotic_offset) or !(flux.asymptotic_offset < flux.e_max)) {
            return fail("FLUX ANALYSIS ASYMPTOTIC OFFSET MUST BE LESS THAN E_MAX");
        }

        if (flux.npoint < 2) return fail("FLUX ANALYSIS NPOINT MUST BE AT LEAST 2");

        if (flux.logarithmic and !(flux.e_min > 0)) return fail("LOGARITHMIC FLUX ANALYSIS REQUIRES POSITIVE E_MIN");
    }

    if (opt.j_quantum_number != 0 and opt.grid.bounds.len != 1) return fail("NONZERO J QUANTUM NUMBER REQUIRES EXACTLY 1 GRID DIMENSION");

    if (opt.rotational_coupling and opt.grid.bounds.len != 1) return fail("ROTATIONAL COUPLING REQUIRES EXACTLY 1 GRID DIMENSION");

    if (opt.grid.cylindrical) {
        if (opt.j_quantum_number != 0 or opt.partial_waves != null) {
            return fail("CYLINDRICAL SIMULATION DOES NOT SUPPORT NONZERO J QUANTUM NUMBER");
        }

        if (opt.grid.bounds.len < 2) return fail("CYLINDRICAL SIMULATION REQUIRES AT LEAST 2 GRID DIMENSIONS");

        const radial_dim = opt.grid.bounds.len - 1;

        if (opt.grid.bounds[radial_dim][0] != -opt.grid.bounds[radial_dim][1]) {
            return fail("CYLINDRICAL SIMULATION REQUIRES SYMMETRIC RADIAL GRID BOUNDS");
        }

        if (opt.initial_conditions.position[radial_dim] != 0) return fail("CYLINDRICAL SIMULATION REQUIRES RADIAL POSITION TO BE ZERO");

        if (opt.initial_conditions.momentum[radial_dim] != 0) return fail("CYLINDRICAL SIMULATION REQUIRES RADIAL MOMENTUM TO BE ZERO");

        if (opt.absorbing_potential) |cap| {
            if (cap.bounds[radial_dim][0] != -cap.bounds[radial_dim][1]) {
                return fail("CYLINDRICAL SIMULATION REQUIRES SYMMETRIC RADIAL ABSORBING POTENTIAL BOUNDS");
            }
        }

        if (opt.flux_analysis) |flux| {
            if (flux.flux_bounds[radial_dim][0] != -flux.flux_bounds[radial_dim][1]) {
                return fail("CYLINDRICAL SIMULATION REQUIRES SYMMETRIC RADIAL FLUX BOUNDS");
            }
        }
    }
}

/// Validates that a tensor job requests a positive BLAS thread count when it sets one explicitly.
fn checkTensorThreads(opt: anytype) !void {
    if ((opt.nthreads orelse 1) == 0) return fail("THREAD COUNT MUST BE GREATER THAN 0");
}

/// Verifies that disk export requests have corresponding gradient, Hessian, or nonadiabatic coupling targets.
fn checkWriteCalculated(opt: anytype) !void {
    if (opt.write.gradient != null and opt.gradient == null) return fail("GRADIENT WRITE REQUESTED BUT GRADIENT IS NOT CALCULATED");

    if (opt.write.hessian != null and opt.hessian == null) return fail("HESSIAN WRITE REQUESTED BUT HESSIAN IS NOT CALCULATED");

    if (comptime @hasField(@TypeOf(opt.write), "nacv") and @hasField(@TypeOf(opt), "nacv")) {
        if (opt.write.nacv != null and opt.nacv == null) return fail("NACV WRITE REQUESTED BUT NACV IS NOT CALCULATED");
    }

    if (comptime @hasField(@TypeOf(opt), "frequency") and @hasField(@TypeOf(opt), "hessian")) {
        if (opt.frequency != null and opt.hessian == null) return fail("FREQUENCY CALCULATION REQUESTED BUT HESSIAN IS NOT CALCULATED");

        if (opt.frequency) |freq| try checkThermochemistry(freq);
    }

    if (comptime @hasField(@TypeOf(opt.write), "cube")) {
        try checkCubeWrite(opt.write.cube);
    }
}

/// Validates Gaussian cube grid spacing, padding, output paths, and orbital index specifications.
fn checkCubeWrite(cube: anytype) !void {
    if (!isPositive(cube.spacing)) return fail("CUBE GRID SPACING MUST BE GREATER THAN 0");

    if (!isNonNegative(cube.padding)) return fail("CUBE GRID PADDING MUST BE NON-NEGATIVE");

    if (cube.density) |path| if (path.len == 0) return fail("CUBE DENSITY OUTPUT PATH CANNOT BE EMPTY");

    if (cube.orbitals) |orb| {
        if (orb.path.len == 0) return fail("CUBE ORBITALS OUTPUT PATH CANNOT BE EMPTY");

        if (orb.indices) |indices| {
            if (indices.len == 0) return fail("CUBE ORBITAL INDICES LIST CANNOT BE EMPTY");

            for (indices) |idx| if (idx == 0) return fail("CUBE ORBITAL INDICES MUST BE 1-BASED");
        }
    }
}

/// Requires a finite positive temperature and pressure for the ideal gas partition functions and a nonzero rotational symmetry number.
fn checkThermochemistry(freq: anytype) !void {
    if (!std.math.isFinite(freq.temperature) or !(freq.temperature > 0)) {
        return fail("THERMOCHEMISTRY TEMPERATURE MUST BE FINITE AND GREATER THAN 0");
    }

    if (!std.math.isFinite(freq.pressure) or !(freq.pressure > 0)) {
        return fail("THERMOCHEMISTRY PRESSURE MUST BE FINITE AND GREATER THAN 0");
    }

    if ((freq.symmetry_number orelse 1) == 0) return fail("ROTATIONAL SYMMETRY NUMBER MUST BE GREATER THAN 0");
}

/// Returns true if the options request an analytic nuclear gradient.
fn hasAnalyticGradient(opt: anytype) bool {
    return if (opt.gradient) |g| g == .analytic else false;
}

/// Returns true if the model potential depends explicitly on time, so its couplings are not captured by the velocity-NACV product.
fn isTimeDependent(potential: anytype) bool {
    return switch (potential) {
        .custom => |custom| custom.time_dependent,
        .time_linear => true,
        else => false,
    };
}

/// Returns true if the angular point count matches one of the tabulated Lebedev spherical quadrature grids.
fn isLebedevSize(points: usize) bool {
    return switch (points) {
        50, 74, 110, 302, 590, 974 => true,
        else => false,
    };
}

/// Validates complete active space orbital counts, Pauli capacities, and spin multiplicity bounds.
fn checkActiveSpace(comptime label: []const u8, cas: anytype) !void {
    const n_el: u64, const n_orb: u64, const mult: u64 = .{ cas.active_electrons, cas.active_orbitals, cas.multiplicity };

    if (n_el == 0 or n_orb == 0) {
        return fail(label ++ " ACTIVE ELECTRONS AND ACTIVE ORBITALS MUST BE GREATER THAN 0");
    }

    if (mult == 0) return fail(label ++ " MULTIPLICITY MUST BE GREATER THAN 0");

    if ((n_el + mult - 1) % 2 != 0) return fail(label ++ " ACTIVE ELECTRONS AND MULTIPLICITY ARE INCOMPATIBLE");

    if (n_el > 2 * n_orb) {
        return fail(label ++ " ACTIVE ELECTRONS EXCEED TWICE THE NUMBER OF ACTIVE ORBITALS");
    }

    const max_spin = @min(n_el, 2 * n_orb - n_el) + 1;

    if (mult > max_spin) return fail(label ++ " MULTIPLICITY EXCEEDS MAXIMUM SPIN OF THE ACTIVE SPACE");

    const pen = cas.spin_penalty orelse 0;

    if (pen < 0 or !std.math.isFinite(pen)) return fail(label ++ " SPIN PENALTY MUST BE FINITE AND NON-NEGATIVE");
}

/// Requires the restricted closed-shell singlet Hartree-Fock reference that CASSCF and CASCI build their active space on.
fn checkCasReference(comptime label: []const u8, hf: hartree_fock.Options) !void {
    if (hf.multiplicity != 1) return fail(label ++ " HARTREE-FOCK REFERENCE MUST BE CLOSED-SHELL SINGLET (MULTIPLICITY 1)");

    if (hf.generalized != null) return fail("GENERALIZED HARTREE-FOCK IS NOT SUPPORTED FOR " ++ label);
}

/// Requires a Hartree-Fock (not Kohn-Sham) reference whose fitted integrals, if any, the post-SCF method also fits, and no density cube.
fn checkReference(comptime label: []const u8, opt: anytype) !void {
    if (opt.hartree_fock.dft != null) return fail(label ++ " REQUIRES A HARTREE-FOCK REFERENCE, A DFT REFERENCE IS NOT SUPPORTED");

    if (opt.write.cube.density != null) {
        return fail(label ++ " DENSITY CUBE IS NOT SUPPORTED BECAUSE ONLY THE HARTREE-FOCK REFERENCE DENSITY IS AVAILABLE");
    }

    if (opt.hartree_fock.aux_basis != null and opt.aux_basis == null) {
        return fail("HARTREE-FOCK USES AUX_BASIS BUT " ++ label ++ " AUX_BASIS IS NOT SPECIFIED");
    }
}

/// Logs a configuration error message and returns the invalid input error.
fn fail(comptime msg: []const u8) error{InvalidInput} {
    std.log.err(msg, .{});

    return error.InvalidInput;
}

/// Logs a configuration error message formatted with the offending values and returns the invalid input error.
fn failFmt(comptime msg: []const u8, args: anytype) error{InvalidInput} {
    std.log.err(msg, args);

    return error.InvalidInput;
}

/// Returns whether a floating-point value is finite and strictly greater than zero.
fn isPositive(x: f64) bool {
    return std.math.isFinite(x) and x > 0;
}

/// Returns whether a floating-point value is finite and greater than or equal to zero.
fn isNonNegative(x: f64) bool {
    return std.math.isFinite(x) and x >= 0;
}
