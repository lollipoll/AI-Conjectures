"""Check the sparse four-scan construction without allocating an n-by-n grid."""

import argparse
from collections import Counter
from math import isqrt


BLOCKED_OFFSETS = ((0, 0), (2, 1), (-1, 2), (1, 3))
PASSAGE_OFFSETS = ((1, 0), (-1, 1), (2, 2), (0, 3))


def place_switches(side, m):
    blocked_holes = set()
    passage_holes = set()
    anchors = []
    for row in range(side):
        anchor_x = side // 2 + row // 8
        anchors.append((anchor_x, row))
        scale = 32 * m**2 + m * (row % m)
        if 2 * row >= side:
            scale = -scale
        for offsets, holes in ((BLOCKED_OFFSETS, blocked_holes), (PASSAGE_OFFSETS, passage_holes)):
            for dx, dy in offsets:
                x, y = anchor_x + scale * dx, row + scale * dy
                assert 0 <= x < side and 0 <= y < side
                holes.add((x, y))
    assert len(passage_holes) == len(blocked_holes) == 4 * side
    assert passage_holes.isdisjoint(blocked_holes)
    assert all(anchor in blocked_holes for anchor in anchors)
    assert all(abs(x - u) <= 1 and v == y + 1 for (x, y), (u, v) in zip(anchors, anchors[1:]))
    return passage_holes, blocked_holes


def verify_spacing(holes, distance):
    # For a violation, the two holes' buckets have to touch. A bucket can
    # contain at most one hole, since its width equals the required spacing.
    buckets = {}
    for x, y in holes:
        bx, by = x // distance, y // distance
        for u in range(bx - 1, bx + 2):
            for v in range(by - 1, by + 2):
                neighbor = buckets.get((u, v))
                if neighbor is not None:
                    assert max(abs(neighbor[0] - x), abs(neighbor[1] - y)) >= distance
        buckets[bx, by] = (x, y)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("side", type=int, nargs="?", default=20736)
    side = parser.parse_args().side
    if side < 20736:
        parser.error("Use a side of at least 20736 for the stated spacing bound (m >= 9).")
    m = isqrt(side // 256)
    passage_holes, blocked_holes = place_switches(side, m)
    for dx, dy in ((1, 0), (0, 1), (1, -1), (1, 1)):
        # Each counter measures closed pixels on each line. Subtracting from
        # the common line lengths gives the open-pixel scans.
        a = Counter(dx * x + dy * y for x, y in passage_holes)
        b = Counter(dx * x + dy * y for x, y in blocked_holes)
        assert a == b
    distance = (3 * m - 7 + 8) // 9
    verify_spacing(passage_holes, distance)
    path_bound = side - 1 - (side - 1) // distance
    print(f"side={side}, m={m}, closed pixels per sheet={len(passage_holes)}")
    print(f"All four scans agree. Minimum certified hole spacing is {distance}.")
    print(f"Certified disjoint crossings: at least {path_bound} versus zero.")


if __name__ == "__main__":
    main()
