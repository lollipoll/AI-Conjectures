"""Determine the most disjoint crossings hidden by four scans at side length 6.

Run with python3 math/check_six.py from the project root. The search uses only
the standard library. The algebra and barrier reductions are described below.
"""

from itertools import product

from check_tomography import binary_rank, draw, geometry, has_crossing


def projection_differences(side, lines):
    """Generate every nonzero difference between scan-equivalent binary grids.

    A signed 4-by-4 switching pattern sums to zero on every scan line. Its
    nine translates on a 6-by-6 grid are independent: each has leading entry
    +1 at its own pivot in row-major order. The incidence matrix has rank at
    least 27 over Q (rank 27 even modulo two). This leaves a nullspace of
    dimension at most 9, so the translates are a basis. Choosing the final
    pixel value -1, 0, or 1 at each pivot uniquely determines its coefficient.
    """
    template = (
        (1, 0, 1), (3, 1, 1), (0, 2, 1), (2, 3, 1),
        (2, 0, -1), (0, 1, -1), (3, 2, -1), (1, 3, -1),
    )
    atoms = []
    for y, x in product(range(side - 3), repeat=2):
        atom = [0] * side**2
        for dx, dy, sign in template:
            atom[side * (y + dy) + x + dx] = sign
        pivot = next(i for i, v in enumerate(atom) if v)
        assert atom[pivot] == 1
        assert all(sum(v for i, v in enumerate(atom) if line & (1 << i)) == 0
                   for line in lines)
        atoms.append((pivot, atom))
    assert [p for p, _ in atoms] == sorted({p for p, _ in atoms})
    assert binary_rank(lines) == side**2 - len(atoms)

    def complete(index, delta):
        if index == len(atoms):
            if max(map(abs, delta)) == 1:
                plus = sum(1 << i for i, v in enumerate(delta) if v == 1)
                minus = sum(1 << i for i, v in enumerate(delta) if v == -1)
                yield plus, minus
            return
        pivot, atom = atoms[index]
        for final_value in (-1, 0, 1):
            coefficient = final_value - delta[pivot]
            updated = [v + coefficient * a for v, a in zip(delta, atom)]
            yield from complete(index + 1, updated)

    yield from complete(0, [0] * side**2)


def barriers(side):
    """Enumerate simple chordless 8-neighbor paths from top to bottom.

    The site-crossing alternative for the square grid says that the absence
    of a 4-neighbor open left-right path is equivalent to a closed 8-neighbor
    top-bottom path. To see the reverse implication geometrically, trace the
    exterior right boundary of the open squares reachable from the left edge
    (including an open column just outside that edge). From top to bottom,
    the in-grid squares immediately to its right are closed; consecutive ones
    touch at least at a corner. A shortest closed path has no chords and has
    no interior pixel on the top or bottom row.
    """
    neighbors = []
    for y, x in product(range(side), repeat=2):
        nearby = [
            yy * side + xx for yy in range(max(0, y - 1), min(side, y + 2))
            for xx in range(max(0, x - 1), min(side, x + 2)) if (yy, xx) != (y, x)
        ]
        neighbors.append(sum(1 << pixel for pixel in nearby))

    def extend(last, used, forbidden):
        if last // side == side - 1:
            yield used
            return
        options = neighbors[last] & ~forbidden
        while options:
            added = options & -options
            options ^= added
            yield from extend(added.bit_length() - 1, used | added,
                              forbidden | neighbors[last] | added)

    top = (1 << side) - 1
    for start in range(side):
        yield from extend(start, 1 << start, top)


def optimum(side):
    """For each oriented difference and possible barrier, maximize the open grid.

    Let A be the sheet with routes and B the blocked sheet. The plus pixels
    must be open only in A and the minus pixels only in B. For any barrier W
    in B, W cannot meet minus. Every common pixel outside W may be opened in
    both sheets. This preserves all scan equalities, keeps B blocked and can
    only increase the number of routes in A. Thus checking these maximal
    pairs covers all possible values needed for computing the optimum.

    For an open mask A, the minimum of |W intersect A| over all barriers W is
    exactly the number of disjoint routes: closing those pixels completes a
    barrier, and conversely any blocking deletion completes some barrier.
    Vertex Menger's theorem converts the minimum deletion to a path count.
    """
    lines, columns = geometry(side)
    whole = (1 << side**2) - 1
    walls = list(barriers(side))
    assert all(not has_crossing(whole ^ wall, side, columns) for wall in walls)
    differences = list(projection_differences(side, lines))
    best = candidates = 0
    witness = None
    for plus, minus in differences:
        for wall in walls:
            if wall & minus:
                continue
            candidates += 1
            if (wall & plus).bit_count() <= best:
                continue
            first = whole & ~(minus | (wall & ~plus))
            if any((first & column).bit_count() <= best for column in columns):
                continue
            # A single barrier with at most best open pixels rules this case out.
            value = side
            for other in walls:
                value = min(value, (first & other).bit_count())
                if value <= best:
                    break
            if value > best:
                second = whole & ~(wall | plus)
                assert all((first & line).bit_count() == (second & line).bit_count()
                           for line in lines)
                assert not has_crossing(second, side, columns)
                best, witness = value, (first, second)
    return len(differences), len(walls), candidates, best, witness


if __name__ == "__main__":
    differences, walls, candidates, best, witness = optimum(6)
    print(f"n=6 oriented_differences={differences} barriers={walls} "
          f"compatible_difference_barrier_pairs={candidates} max_hidden_paths={best}")
    for left, right in zip(*(draw(mask, 6) for mask in witness)):
        print(f"  {left}  {right}")
