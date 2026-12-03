"""Count partition-function zeros of small open Hubbard rectangles. Requires NumPy and SciPy."""

import argparse
from functools import lru_cache
from itertools import product
from math import ceil, pi

import numpy as np
from scipy.linalg import eigvals, eigvalsh
from scipy.optimize import root


def hopping_blocks(width, height, offset):
    sites = width * height
    edges = []
    for y, x in product(range(height), range(width)):
        i = x + y * width
        if x + 1 < width:
            edges.append((i, i + 1, (x + offset[0]) % 2))
        if y + 1 < height:
            edges.append((i, i + width, (y + offset[1]) % 2))

    blocks = []
    for count in range(sites + 1):
        states = [s for s in range(1 << sites) if s.bit_count() == count]
        index = {s: j for j, s in enumerate(states)}
        hopping = np.zeros((2, len(states), len(states)))
        for j, s in enumerate(states):
            for a, b, weak in edges:
                if ((s >> a) ^ (s >> b)) & 1:
                    mask = (1 << b) - (1 << (a + 1))
                    sign = (-1) ** (s & mask).bit_count()
                    hopping[weak, index[s ^ (1 << a) ^ (1 << b)], j] = -sign
        blocks.append((states, hopping))
    return blocks


def partition_function(size, offset, beta, mu):
    blocks = hopping_blocks(*size, offset)
    sectors = []
    for up, (left, left_hop) in enumerate(blocks):
        for down, (right, right_hop) in enumerate(blocks[: up + 1]):
            # Spin exchange makes sectors (up, down) and (down, up) isospectral.
            h0, v = (
                np.kron(a, np.eye(len(right))) + np.kron(np.eye(len(left)), b)
                for a, b in zip(left_hop, right_hop)
            )
            diagonal = [8 * (s & t).bit_count() - mu * (up + down)
                        for s, t in product(left, right)]
            h0[np.diag_indices_from(h0)] += diagonal
            sectors.append((h0, v, 1 if up == down else 2))

    @lru_cache(maxsize=None)
    def z(value):
        total = 0j
        for h0, v, multiplicity in sectors:
            if value.imag == 0:
                energies = eigvalsh(h0 + value.real * v, check_finite=False)
            else:
                energies = eigvals(h0 + value * v, check_finite=False)
            total += multiplicity * np.exp(-beta * energies).sum()
        return total

    return z


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--size", type=int, nargs=2, default=(2, 2), metavar=("W", "H"))
    parser.add_argument("--offset", type=int, nargs=2, default=(1, 1), metavar=("X", "Y"))
    parser.add_argument("--beta", type=float, default=16, help="inverse temperature in units of 1/t")
    parser.add_argument("--mu", type=float, default=1.75, help="unshifted chemical potential in units of t")
    parser.add_argument("--width", type=float, help="contour margin (default pi/(4 beta))")
    parser.add_argument("--mesh", type=int, default=64, help="samples per unit of edge length")
    parser.add_argument("--root", type=float, nargs=2, metavar=("X", "Y"), help="also seek a zero near X+iY")
    args = parser.parse_args()
    if min(args.size) < 1 or np.prod(args.size) > 6:
        parser.error("this dense checker handles one through six sites")
    if args.beta <= 0 or args.mesh <= 0 or (args.width is not None and args.width <= 0):
        parser.error("beta, mesh and contour width must be positive")

    z = partition_function(args.size, args.offset, args.beta, args.mu)
    margin = args.width if args.width is not None else pi / (4 * args.beta)
    corners = [complex(x, y) for x, y in [
        (-margin, -margin), (1 + margin, -margin),
        (1 + margin, margin), (-margin, margin)]]
    points = []
    for a, b in zip(corners, corners[1:] + corners[:1]):
        n = max(4, ceil(abs(b - a) * args.mesh))
        points.extend(a + (b - a) * j / n for j in range(n))

    # Z is real on the real axis and Z(conj(w)) = conj(Z(w)).
    def relative(value):
        upper = complex(value.real, abs(value.imag))
        result = z(upper) / z(value.real)
        return result if value.imag >= 0 else result.conjugate()

    values = np.array([relative(w) for w in points])
    angles = np.angle(np.roll(values, -1) / values)
    print(f"samples {len(points)}, winding {angles.sum() / (2 * pi):.8f}, "
          f"minimum sampled |Z|/Z(real) {min(abs(values)):.6f}, "
          f"largest phase step {max(abs(angles)):.4f} rad")

    if args.root:
        def residual(xy):
            value = relative(complex(*xy))
            return [value.real, value.imag]

        sol = root(residual, args.root, tol=1e-11)
        if not sol.success:
            raise RuntimeError(sol.message)
        print(f"candidate zero {sol.x[0]:.10f} {sol.x[1]:+.10f}i, "
              f"relative residual {np.linalg.norm(sol.fun):.3g}")


if __name__ == "__main__":
    main()
