"""Check projection ambiguity on binary square images through side length five."""

from collections import defaultdict
from itertools import combinations, product


def geometry(side):
    rows = [0] * side
    columns = [0] * side
    diagonals = [0] * (2 * side - 1)
    antidiagonals = [0] * (2 * side - 1)
    for y in range(side):
        for x in range(side):
            pixel = 1 << (y * side + x)
            rows[y] |= pixel
            columns[x] |= pixel
            diagonals[x - y + side - 1] |= pixel
            antidiagonals[x + y] |= pixel
    return rows + columns + diagonals + antidiagonals, columns


def has_crossing(mask, side, columns):
    reached = mask & columns[0]
    while reached:
        if reached & columns[-1]:
            return True
        neighbors = ((reached & ~columns[-1]) << 1) | ((reached & ~columns[0]) >> 1)
        neighbors |= (reached << side) | (reached >> side)
        extended = reached | (neighbors & mask)
        if extended == reached:
            break
        reached = extended
    return False


def minimum_cut(mask, side, columns):
    # Deleting all open pixels in any column breaks every crossing.
    smallest_column = min((mask & column).bit_count() for column in columns)
    pixels = [1 << index for index in range(side**2) if mask & (1 << index)]
    for count in range(smallest_column):
        for cut in combinations(pixels, count):
            if not has_crossing(mask ^ sum(cut), side, columns):
                return count
    return smallest_column


def exhaustive_check(side):
    lines, columns = geometry(side)
    groups = defaultdict(list)
    for mask in range(1 << (side**2)):
        signature = bytes((mask & line).bit_count() for line in lines)
        groups[signature].append(mask)
    mixed = 0
    strongest = 0
    witness = None
    for group in groups.values():
        if len(group) == 1:
            continue
        blocked = [mask for mask in group if not has_crossing(mask, side, columns)]
        if not blocked or len(blocked) == len(group):
            continue
        mixed += 1
        for mask in group:
            value = minimum_cut(mask, side, columns)
            if value > strongest:
                strongest = value
                witness = (mask, blocked[0])
    return len(groups), mixed, strongest, witness


def draw(mask, side):
    return [
        "".join("#" if mask & (1 << (side * y + x)) else "." for x in range(side))
        for y in range(side)
    ]


def check_five_by_five():
    images = [
        ("###..", "#.###", "##...", ".#.##", ".###."),
        ("##.#.", "####.", "#...#", ".##.#", ".###."),
    ]
    masks = [
        sum(1 << i for i, pixel in enumerate("".join(rows)) if pixel == "#")
        for rows in images
    ]
    lines, columns = geometry(5)
    first, second = masks
    assert all((first & line).bit_count() == (second & line).bit_count() for line in lines)
    cuts = [minimum_cut(mask, 5, columns) for mask in masks]
    assert cuts == [2, 0]
    print("n=5 explicit pair: projections match, minimum cuts are 2 and 0")


def binary_rank(bit_rows):
    basis = {}
    for row in bit_rows:
        while row:
            pivot = row.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return len(basis)


def five_by_five_pairs():
    side = 5
    lines, columns = geometry(side)
    assert binary_rank(lines) == 21
    plus = [(1, 0), (3, 1), (0, 2), (2, 3)]
    minus = [(2, 0), (0, 1), (3, 2), (1, 3)]
    atoms = []
    for y, x in product(range(2), repeat=2):
        atom = [0] * side**2
        for sign, pixels in ((1, plus), (-1, minus)):
            for dx, dy in pixels:
                atom[(y + dy) * side + x + dx] = sign
        assert all(sum(value for i, value in enumerate(atom) if line & (1 << i)) == 0
                   for line in lines)
        atoms.append(atom)
    # Each atom has a coordinate of magnitude one where the other three vanish.
    for i in range(len(atoms)):
        assert any(abs(column[i]) == 1 and sum(map(abs, column)) == 1
                   for column in zip(*atoms))
    pairs = mixed = best = 0
    for coefficients in product((-1, 0, 1), repeat=4):
        # Orient each nonzero difference once.
        if next((c for c in coefficients if c), 0) != 1:
            continue
        delta = [sum(c * value for c, value in zip(coefficients, column))
                 for column in zip(*atoms)]
        if max(map(abs, delta)) > 1:
            continue
        positive = sum(1 << i for i, d in enumerate(delta) if d == 1)
        negative = sum(1 << i for i, d in enumerate(delta) if d == -1)
        free = ((1 << side**2) - 1) ^ (positive | negative)
        common = free
        while True:
            first, second = positive | common, negative | common
            first_crosses = has_crossing(first, side, columns)
            second_crosses = has_crossing(second, side, columns)
            pairs += 1
            if first_crosses != second_crosses:
                mixed += 1
                opened = first if first_crosses else second
                if all((opened & line).bit_count() > best for line in columns):
                    best = max(best, minimum_cut(opened, side, columns))
            if common == 0:
                break
            common = (common - 1) & free
    return pairs, mixed, best


if __name__ == "__main__":
    for side in range(1, 5):
        groups, mixed, strongest, witness = exhaustive_check(side)
        print(f"n={side} images={1 << side**2} signatures={groups} "
              f"mixed_signatures={mixed} max_hidden_paths={strongest}")
        if witness:
            for left, right in zip(*(draw(mask, side) for mask in witness)):
                print(f"  {left}  {right}")
    check_five_by_five()
    pairs, mixed_pairs, best = five_by_five_pairs()
    print(f"n=5 equal_scan_pairs={pairs} mixed_pairs={mixed_pairs} max_hidden_paths={best}")
