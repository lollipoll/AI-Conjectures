"""Search binary deterministic swap/distill protocols on two small square grids."""

import argparse
from decimal import Decimal, getcontext

HALF = Decimal("0.5")


def swap(a, b):
    """Larger Schmidt probability after an equal-concurrence entanglement swap."""
    x, y = (2 * a - 1) ** 2, (2 * b - 1) ** 2
    return (1 + (x + (1 - x) * y).sqrt()) / 2


def distill(a, b):
    """Optimal deterministic concentration of two parallel pure pairs to one."""
    return max(HALF, a * b)


def grid_edges(side):
    for row in range(side):
        for col in range(side):
            u = row * side + col
            if col + 1 < side:
                yield u, u + 1
            if row + 1 < side:
                yield u, u + side


def partitions(mask):
    """All unordered splits into two nonempty sets of edges."""
    first = (mask - 1) & mask
    while first > (mask ^ first):
        yield first, mask ^ first
        first = (first - 1) & mask


def join(left, right, a, b):
    if left == right:
        return left, distill(a, b), "distill"
    outer = set(left).symmetric_difference(right)
    if len(outer) == 2:
        return tuple(sorted(outer)), swap(a, b), "swap"
    return None


def best_protocol(side, weight):
    edges = list(grid_edges(side))
    # Each entry stores the best pair and its recipe for these edges and endpoints.
    plans = [{} for _ in range(1 << len(edges))]
    for i, pair in enumerate(edges):
        plans[1 << i][pair] = weight, f"{pair[0]}-{pair[1]}"

    for mask, destinations in enumerate(plans):
        for first, second in partitions(mask):
            for left, (a, first_plan) in plans[first].items():
                for right, (b, second_plan) in plans[second].items():
                    result = join(left, right, a, b)
                    if result is None:
                        continue
                    ends, value, operation = result
                    if ends not in destinations or value < destinations[ends][0]:
                        recipe = f"{operation}({first_plan}, {second_plan})"
                        destinations[ends] = value, recipe

    corners = (0, side * side - 1)
    return min(
        (pairs[corners][0], mask.bit_count(), pairs[corners][1])
        for mask, pairs in enumerate(plans) if corners in pairs
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--weight", type=Decimal, default=Decimal("0.70"),
                        help="larger input Schmidt probability, between 0.5 and 1")
    parser.add_argument("--show-plan", action="store_true", help="print the best recipes")
    args = parser.parse_args()
    a = args.weight
    if not a.is_finite() or not HALF <= a <= 1:
        parser.error("--weight must be finite and between 0.5 and 1")

    getcontext().prec = 50
    print(f"input weight {a}, corner cut weight {a * a:.10f}")
    three_hops = swap(swap(a, a), a)
    print(f"three routes between interior ports, product before concentration "
          f"{a * three_hops ** 2:.10f}")
    for side in (2, 3):
        value, count, plan = best_protocol(side, a)
        print(f"{side} x {side} corners, best output weight {value:.10f} ({count} edges)")
        if args.show_plan:
            print(plan)


if __name__ == "__main__":
    main()
