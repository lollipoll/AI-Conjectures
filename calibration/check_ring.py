"""Compare every two-chord calibration design, up to symmetries of the ring."""

import argparse
from fractions import Fraction
from itertools import combinations
from math import comb


def quarter_design(n):
    return ((0, n // 2), (n // 4, 3 * n // 4))


def orbit(n, design):
    for sign in (1, -1):
        for shift in range(n):
            transformed = [
                tuple(sorted(((shift + sign * a) % n, (shift + sign * b) % n)))
                for a, b in design
            ]
            yield tuple(sorted(transformed))


def overlap(a, b, c, d):
    return max(0, min(b, d) - max(a, c))


def path_score(n, first, second):
    """Worst contrast variance on a unit path with two additional comparisons."""
    a, b = first
    c, d = second
    first_variance = 1 + b - a
    second_variance = 1 + d - c
    covariance = overlap(a, b, c, d)
    determinant = first_variance * second_variance - covariance**2
    largest = 0
    for left, right in combinations(range(n), 2):
        x = overlap(left, right, a, b)
        y = overlap(left, right, c, d)
        reduction = second_variance * x**2 - 2 * covariance * x * y + first_variance * y**2
        largest = max(largest, (right - left) * determinant - reduction)
    return Fraction(largest, determinant)


def loss_scores(n, design):
    # A missing rim measurement leaves a path starting just after the break.
    for start in range(n):
        intervals = [sorted(((a - start) % n, (b - start) % n)) for a, b in design]
        yield path_score(n, *intervals)
    # If a chord goes missing, use the intact rim as a path plus its closing edge.
    for surviving_chord in design:
        yield path_score(n, (0, n - 1), surviving_chord)


def check(n):
    chords = [(a, b) for a, b in combinations(range(n), 2) if 1 < b - a < n - 1]
    proposed = quarter_design(n)
    best_score = proposed_score = max(loss_scores(n, proposed))
    best_design = proposed
    seen = set()
    classes = 0
    for design in combinations(chords, 2):
        if design in seen:
            continue
        seen.update(orbit(n, design))
        classes += 1
        worst = 0
        for score in loss_scores(n, design):
            worst = max(worst, score)
            if worst >= best_score:
                break
        else:
            best_score, best_design = worst, design
    assert len(seen) == comb(len(chords), 2)
    print(f"n={n} designs={len(seen)} classes={classes} "
          f"quarter={proposed_score} optimum={best_score}", flush=True)
    if best_score < proposed_score:
        print(f"Counterexample: {best_design}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sizes", nargs="*", type=int, default=range(4, 33))
    args = parser.parse_args()
    for n in args.sizes:
        if n < 4:
            parser.error("a ring needs at least four vertices for two distinct chords")
        check(n)
