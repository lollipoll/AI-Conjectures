# Four scans can hide almost every possible crossing

Let H(n) be the maximum number of vertex-disjoint, edge-sharing, left-to-right open paths in an n-by-n binary grid A, among pairs (A, B) with the same four scans and no left-to-right open path in B. A scan counts open pixels on each individual row, column, and diagonal of either slope.

**Theorem.** For all sufficiently large n, H(n) ≥ n − O(√n). Since every crossing uses a different pixel on the left edge, H(n) ≤ n. Consequently H(n)/n tends to 1. Both grids in the construction have exactly 4n closed pixels.

The idea is to put a closed pixel in each row of B so that these pixels form an unbroken barrier. We can move them by a pattern that preserves all four scans. Choosing the size of that pattern separately in each row makes the closed pixels in A far enough apart that closing a route across A costs nearly a full column of additional pixels.

## A switch that preserves every measurement

Use coordinates (x, y), with y increasing downward. The following are two sets of closed offsets. All other pixels start open.

| In B | In A |
| --- | --- |
| (0, 0) | (1, 0) |
| (2, 1) | (−1, 1) |
| (−1, 2) | (2, 2) |
| (1, 3) | (0, 3) |

For each of x, y, x − y, and x + y, the multisets of values agree in the two columns. A shared translation and multiplication of both coordinates by the same nonzero integer preserve those multiset equalities. We will place copies with disjoint supports, so that we can add the line counts. Switching components of this kind are classical in discrete tomography. [Hajdu and Tijdeman](https://math.unideb.hu/sites/default/files/inline-files/disctom8.pdf)

## Place one switch per row

Number rows from 0 through n − 1. Set m = ⌊√(n/256)⌋, S = 32m², and x₀ = ⌊n/2⌋. It suffices to consider m ≥ 9. In row i take

- the anchor pᵢ = (x₀ + ⌊i/8⌋, i),
- the scale sᵢ = S + m(i mod m),
- the orientation σᵢ = +1 for i < n/2 and −1 otherwise.

Place each offset v at pᵢ + σᵢsᵢv in its respective grid. The sign rotates both coordinates by 180 degrees for bottom-half rows. Since sᵢ ≤ 33m² ≤ 33n/256, the maximum vertical displacement is 3sᵢ < 0.39n and points toward the interior. The anchors lie between columns ⌊n/2⌋ and ⌊n/2⌋ + ⌊(n−1)/8⌋. The maximum horizontal displacement is 2sᵢ < 0.26n. Thus every pixel used lies inside the grid.

## Why the closed pixels in A stay apart

Consider the integer L(x, y) = 8(x − x₀) − y. At an anchor it equals −(i mod 8). For a signed offset σᵢv let h = σᵢ(8vₓ − vᵧ). Its pixel then has

    L = −(i mod 8) + h [S + m(i mod m)].

For the seven nonzero offsets in the table the unrotated h values are 15, −10, 5, 8, −9, 14, −3. Their absolute values are distinct. Thus the fourteen signed offsets all have different h values, and anchors have h = 0.

- **Different h values.** Their center values hS differ by at least S. The two scale corrections together have magnitude at most 30m², and the anchor remainders differ by at most 7. The two L values are therefore at least 2m² − 7 apart.
- **Same nonzero h, different residues modulo m.** The scale terms differ by at least 3m because |h| ≥ 3. The L values differ by at least 3m − 7.
- **Same nonzero h and the same residue.** The signed offsets and scales are identical. Two different rows have indices differing by at least m, so their displaced pixels are at least m apart vertically.

Distinct anchors have distinct rows. Together the three cases prove that every placement is disjoint from every other. They also give a uniform spacing for all A holes, since A has no anchor offset. In the pixel distance that allows a move to any of the eight neighbors, two pixels a distance t apart have |ΔL| ≤ 9t. Thus any two closed pixels in A are at distance at least

    D = ⌈(3m − 7)/9⌉.

This grows proportionally to √n. Disjointness also proves the two full grids have identical line counts and exactly 4n closed pixels each.

## Count the crossings

B is blocked. Its anchors start on the top boundary, end on the bottom boundary, and move by at most one column between successive rows. These closed pixels form an eight-neighbor barrier across every possible edge-sharing left-to-right passage.

In a square pixel grid, closing a set of open pixels destroys all left-to-right passages precisely when the resulting closed pixels contain an eight-neighbor top-to-bottom path. One way to see the converse is to trace the right boundary of the open region reachable from the left edge, including an exterior column on the left. If that region misses the right edge, the adjacent closed squares on its right give a top-to-bottom chain, with corner contacts allowed. Consequently the minimum number of open pixels on any such top-to-bottom path equals the minimum number of open pixels one must close to disconnect the sides. By the vertex form of Menger's theorem this is exactly the maximum number of disjoint open passages. Boundary endpoints count as vertices that may be deleted.

Take any simple eight-neighbor path from top to bottom in A and write ℓ for its number of vertices. It has ℓ ≥ n. Consecutive visits to closed pixels must be at least D steps apart. Thus it contains at most 1 + ⌊(ℓ − 1)/D⌋ closed pixels. Its number of open pixels is at least

    ℓ − 1 − ⌊(ℓ − 1)/D⌋ ≥ n − 1 − ⌊(n − 1)/D⌋.

The inequality holds because the left expression is nondecreasing with ℓ. Paths with loops can be shortened to simple ones without increasing their open-pixel cost. Every cut in A therefore costs at least n − O(√n), as claimed.

## Reproduce a finite instance

Run `python3 -B math/check_construction.py` from the project root. The default n = 20,736 gives m = 9 and D = 3. The checker constructs both sets of 82,944 closed pixels, compares their line counts in all four directions, checks the barrier, and checks spacing using only nearby pairs. The argument then certifies at least **13,824 passages versus zero**. This count is a lower bound obtained from spacing. Computing the exact maximum on that grid is unnecessary for the theorem.
