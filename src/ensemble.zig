//! Generates a representation of a classical trajectory ensemble with positions, momenta, and active states.

const std = @import("std");

const Allocator = std.mem.Allocator;

const Matrix = @import("tensor.zig").Matrix;
const Vector = @import("tensor.zig").Vector;

const angularMomentum = @import("rigid_body.zig").angularMomentum;
const centerOfMass = @import("rigid_body.zig").centerOfMass;
const inertiaTensor = @import("rigid_body.zig").inertiaTensor;
const isRotationalAxis = @import("rigid_body.zig").isRotationalAxis;
const seededPrng = @import("random.zig").seededPrng;
const syevd = @import("linear_algebra.zig").syevd;
const totalMass = @import("rigid_body.zig").totalMass;

const AU2K = @import("constants.zig").AU2K;

/// Generates a representation of a classical trajectory ensemble with positions, momenta, and active states.
pub fn Ensemble(comptime T: type) type {
    return struct {
        r: Matrix(T),
        p: Matrix(T),
        a: Matrix(T),
        m: []const T,

        s: Vector(usize),

        ndof: usize,

        rigid_free: bool = false,

        /// Initializes the ensemble trajectories with allocated memory for positions, momenta, and forces.
        pub fn init(ndim: usize, ntraj: usize, mass: []const T, gpa: Allocator) !@This() {
            var r = try Matrix(T).init(ntraj, ndim, gpa);
            errdefer r.deinit(gpa);

            var p = try Matrix(T).init(ntraj, ndim, gpa);
            errdefer p.deinit(gpa);

            var a = try Matrix(T).init(ntraj, ndim, gpa);
            errdefer a.deinit(gpa);

            var s = try Vector(usize).init(ntraj, gpa);
            errdefer s.deinit(gpa);

            const m = try gpa.alloc(T, mass.len);
            errdefer gpa.free(m);

            @memcpy(m, mass);

            return .{ .r = r, .p = p, .a = a, .s = s, .m = m, .ndof = ndim };
        }

        /// Deallocates the positions, momenta, and force vectors of the trajectory ensemble.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.r.deinit(gpa);
            self.p.deinit(gpa);
            self.a.deinit(gpa);
            self.s.deinit(gpa);

            gpa.free(self.m);
        }

        /// Removes the rigid translation and rotation of every trajectory and excludes them from the kinetic degrees of freedom.
        pub fn removeRigidMotion(self: *@This()) void {
            self.ndof -|= self.projectRigidMotion();

            self.rigid_free = true;
        }

        /// Projects the center-of-mass and angular momenta out of every trajectory and returns the number of rigid degrees removed.
        pub fn projectRigidMotion(self: *@This()) usize {
            const natom = self.m.len / 3;

            if (natom == 0 or totalMass(T, self.m, natom, 3) <= 0) return 0;

            self.projectTranslation();

            return 3 + if (natom < 2) 0 else self.projectRotation();
        }

        /// Returns the classical kinetic energy sum p^2 / 2m of trajectory i.
        pub fn kineticEnergy(self: @This(), i: usize) T {
            return classicalKineticEnergy(T, self.p.rowSlice(i), self.m);
        }

        /// Rescales all momenta by one factor so the ensemble-averaged kinetic temperature matches the target, keeping the thermal spread.
        pub fn rescaleTemperature(self: *@This(), temp_k: T) void {
            if (self.ndof == 0 or self.p.nrow() == 0) return;

            const target_ekin = 0.5 * @as(T, @floatFromInt(self.ndof)) * (temp_k / AU2K);

            var mean_ekin: T = 0;

            for (0..self.p.nrow()) |i| mean_ekin += self.kineticEnergy(i);

            mean_ekin /= @floatFromInt(self.p.nrow());

            if (mean_ekin > 1e-12) self.p.muls(@sqrt(target_ekin / mean_ekin));
        }

        /// Samples initial positions and momenta from a Wigner-like Gaussian distribution or reference geometry.
        pub fn sampleGaussian(self: *@This(), ic: anytype, default_pos: ?[]const T) void {
            var rng = seededPrng(ic.seed);

            for (0..self.s.length()) |i| {
                self.s.ptr(i).* = ic.state;
            }

            const gamma = if (ic.distribution) |dist| switch (dist) {
                .wigner => |wig| wig.gamma,
                inline else => null,
            } else null;

            const temperature = if (ic.distribution) |dist| switch (dist) {
                .maxwell_boltzmann => |mb| mb.temperature,
                inline else => null,
            } else null;

            const random = rng.random();

            sampleGaussianCoordinates(T, &self.r, ic.position, default_pos, gamma, random);

            sampleMomenta(T, &self.p, ic.momentum, self.m, temperature, gamma, random);
        }

        /// Subtracts the center-of-mass momentum m_k P / M from every atom of every trajectory.
        fn projectTranslation(self: *@This()) void {
            const natom = self.m.len / 3;

            const m_tot = totalMass(T, self.m, natom, 3);

            for (0..self.r.nrow()) |i| {
                var v_cm = [3]T{ 0, 0, 0 };

                for (0..natom) |k| for (0..3) |c| {
                    v_cm[c] += self.p.at(i, k * 3 + c) / m_tot;
                };

                for (0..natom) |k| for (0..3) |c| {
                    self.p.ptr(i, k * 3 + c).* -= self.m[k * 3 + c] * v_cm[c];
                };
            }
        }

        /// Subtracts the rigid rotation m_k omega x (r_k - r_cm) with omega = I^-1 L from every trajectory and returns the rotational axes.
        fn projectRotation(self: *@This()) usize {
            var axes_removed: usize = 0;

            for (0..self.r.nrow()) |i| {
                const r_row, const p_row = .{ self.r.rowSlice(i), self.p.rowSlice(i) };

                const r_cm = centerOfMass(T, r_row, self.m, 3);

                const L, const inertia = .{ angularMomentum(T, r_row, p_row, r_cm), inertiaTensor(T, r_row, self.m, 3, r_cm) };

                const ang = computeAngularVelocity(T, L, inertia);

                if (i == 0 or axes_removed == 0) axes_removed = ang.axes_removed;

                removeRotationalVelocity(T, p_row, r_row, self.m, r_cm, ang.omega);
            }

            return axes_removed;
        }

        /// Diagonalizes the inertia tensor and projects angular momentum to obtain angular velocity.
        fn computeAngularVelocity(comptime U: type, L: [3]U, I_tensor: [9]U) struct { omega: [3]U, axes_removed: usize } {
            var ev: [3]U, var evec: [9]U = .{ undefined, undefined };

            var I_copy = I_tensor;

            var ev_vec = Vector(U).fromSlice(&ev);

            var evec_mat = Matrix(U).fromSlice(3, 3, &evec);

            syevd(U, &ev_vec, &evec_mat, Matrix(U).fromSlice(3, 3, &I_copy)) catch {
                return .{ .omega = .{ 0, 0, 0 }, .axes_removed = 0 };
            };

            var omega, var cur_axes: usize = .{ [3]U{ 0, 0, 0 }, 0 };

            for (0..3) |axis| if (isRotationalAxis(U, ev, axis)) {
                cur_axes += 1;

                const l_proj = evec[axis] * L[0] + evec[3 + axis] * L[1] + evec[6 + axis] * L[2];

                for (0..3) |c| {
                    omega[c] += (l_proj / ev[axis]) * evec[c * 3 + axis];
                }
            };

            return .{ .omega = omega, .axes_removed = cur_axes };
        }

        /// Subtracts rotational linear momentum from trajectory coordinates.
        fn removeRotationalVelocity(comptime U: type, p: []U, r: []const U, m: []const U, r_cm: [3]U, omega: [3]U) void {
            const natom = m.len / 3;

            for (0..natom) |k| {
                const mk = m[k * 3];

                const rx = r[k * 3 + 0] - r_cm[0];
                const ry = r[k * 3 + 1] - r_cm[1];
                const rz = r[k * 3 + 2] - r_cm[2];

                p[k * 3 + 0] -= mk * (omega[1] * rz - omega[2] * ry);
                p[k * 3 + 1] -= mk * (omega[2] * rx - omega[0] * rz);
                p[k * 3 + 2] -= mk * (omega[0] * ry - omega[1] * rx);
            }
        }

        /// Samples ensemble Cartesian coordinates from reference geometry and optional harmonic widths.
        fn sampleGaussianCoordinates(comptime U: type, r: *Matrix(U), pos_opt: ?[]const f64, def_pos: ?[]const U, gamma: ?[]const f64, random: anytype) void {
            for (0..r.nrow()) |i| for (0..r.ncol()) |j| {
                const r0 = if (pos_opt) |r_pos| @as(U, @floatCast(r_pos[j])) else def_pos.?[j];

                if (gamma) |gam| {
                    const stdev = 1.0 / std.math.sqrt(2.0 * @as(U, @floatCast(gam[j])));

                    r.ptr(i, j).* = r0 + stdev * random.floatNorm(U);
                }

                if (gamma == null) {
                    r.ptr(i, j).* = r0;
                }
            };
        }

        /// Samples ensemble Cartesian momenta from thermal or harmonic phase space distributions.
        fn sampleMomenta(comptime U: type, p: *Matrix(U), mom_opt: ?[]const f64, m: []const U, temp_opt: ?f64, gamma: ?[]const f64, random: anytype) void {
            for (0..p.nrow()) |i| for (0..p.ncol()) |j| {
                const p0 = if (mom_opt) |p_mom| @as(U, @floatCast(p_mom[j])) else 0;

                if (temp_opt) |t_val| {
                    const stdev = std.math.sqrt(m[j] * @as(U, @floatCast(t_val)) / AU2K);

                    p.ptr(i, j).* = p0 + stdev * random.floatNorm(U);

                    continue;
                }

                if (gamma) |gam| {
                    const stdev = std.math.sqrt(@as(U, @floatCast(gam[j])) / 2.0);

                    p.ptr(i, j).* = p0 + stdev * random.floatNorm(U);

                    continue;
                }

                p.ptr(i, j).* = p0;
            };
        }
    };
}

/// Returns the classical kinetic energy sum_j p_j^2 / (2 m_j) of one momentum vector with per-coordinate masses.
pub fn classicalKineticEnergy(comptime T: type, p: []const T, m: []const T) T {
    var ekin: T = 0;

    for (p, m) |pj, mj| ekin += pj * pj / (2 * mj);

    return ekin;
}
