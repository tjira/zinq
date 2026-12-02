"""Regenerates src/lebedev_quadrature.zig from the SciPy Lebedev rules with every orbit ordered like the Lebedev-Laikov generator."""

import itertools, os, numpy as np; from scipy.integrate import lebedev_rule

GRIDS = {50: 11, 74: 13, 110: 17, 302: 29, 590: 41, 974: 53}

HEADER = '''//! Precomputed Lebedev angular quadrature grid nodes and weights for spherical integration.

/// Represents an angular quadrature grid on a unit sphere, storing node coordinates and integration weights.
pub const LebedevGrid = struct {
    nodes: []const [3]f64,
    nweights: []const f64,
};

/// Retrieves the Lebedev quadrature grid containing the requested number of angular points.
pub fn getLebedevGrid(points: usize) !LebedevGrid {
    return switch (points) {
        50 => points_50,
        74 => points_74,

        110 => points_110,
        302 => points_302,
        590 => points_590,
        974 => points_974,

        else => return error.InvalidLebedevGrid,
    };
}
'''


def orbit(base):
    """Expands a positive orbit representative into its Lebedev-Laikov ordered images, permutations first and x signs fastest."""
    perms = list(dict.fromkeys(itertools.permutations(base)))

    if len(perms) == 6 and 0.0 in base: perms = [perms[i] for i in (0, 2, 1, 3, 4, 5)]

    return list(dict.fromkeys(tuple(v * (-1) ** (s >> i & 1) for i, v in enumerate(p)) for p in perms for s in range(8)))


def block(npts):
    """Formats the nodes and the weights normalized to unity of one grid as a Zig constant."""
    x, w = lebedev_rule(GRIDS[npts]); nodes, weights, seen = [], [], set()

    for point, weight in zip(x.T, w):
        if (key := tuple(np.round(np.sort(np.abs(point)), 12))) in seen: continue

        seen.add(key); images = orbit(tuple(np.abs(point))); nodes += images; weights += [weight / (4 * np.pi)] * len(images)

    lines = [f'// zig fmt: off\nconst points_{npts} = LebedevGrid{{\n    .nodes = &[_][3]f64{{']

    lines += ['        .{ ' + ', '.join(f'{c: .16e}' for c in p) + ' },' for p in nodes] + ['    },', '    .nweights = &[_]f64{']

    sign = ' ' if min(weights) < 0 else ''

    return '\n'.join(lines + [f'        {v:{sign}.16e},' for v in weights] + ['    },', '};', '// zig fmt: on'])


path = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src', 'lebedev_quadrature.zig')

open(path, 'w', newline='\n').write(HEADER + '\n' + '\n\n'.join(block(n) for n in GRIDS) + '\n')
