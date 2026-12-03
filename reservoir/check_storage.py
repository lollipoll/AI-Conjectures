"""Verify exact spectra, spell counts and storage for the example inflow records."""

from collections import Counter
from fractions import Fraction
from itertools import groupby


def inflow(degree, taps, stride):
    period = 2**degree - 1
    state = 1
    word = []
    for _ in range(period):
        word.append(state & 1)
        feedback = (state & taps).bit_count() % 2
        state = (state >> 1) | (feedback << (degree - 1))
    return [word[(stride * i) % period] for i in range(period)]


def verify_spectrum(word):
    n = len(word)
    assert sum(word) == (n + 1) // 2 and n % 4 == 3
    bits = int("".join(map(str, word)), 2)
    for lag in range(1, n // 2 + 1):
        shifted = (bits << lag) | (bits >> (n - lag))
        assert (bits & shifted).bit_count() == (n + 1) // 4
    # The count at n - lag equals the count at lag by exchanging the days.


def spells(word):
    # Start at a transition so the cyclic end cannot split a run.
    start = next(i for i, value in enumerate(word) if value != word[i - 1])
    runs = groupby(word[start:] + word[:start])
    return Counter((value, sum(1 for _ in run)) for value, run in runs)


def storage(word):
    n = len(word)
    wet_days = sum(word)
    balance = lowest = highest = 0
    for wet in word:
        balance += n * wet - wet_days
        lowest = min(lowest, balance)
        highest = max(highest, balance)
    assert balance == 0
    return Fraction(highest - lowest, n)


def storage_with_reserve(word):
    # The greatest cumulative shortfall can cross the end of the record.
    # Two passes cover every circular interval. A full cycle has a surplus.
    n = len(word)
    demand = 19 * sum(word)
    shortfall = greatest = 0
    for _ in range(2):
        for wet in word:
            shortfall = max(0, shortfall + demand - 20 * n * wet)
            greatest = max(greatest, shortfall)
    return Fraction(greatest, 20 * n)


if __name__ == "__main__":
    for degree, taps, strides in [
        (5, 5, (1, 3)), (9, 17, (39, 83)), (12, 83, (233, 307)),
        (17, 9, (1967, 5871)),
    ]:
        first, second = (inflow(degree, taps, s) for s in strides)
        for word in (first, second):
            verify_spectrum(word)
            if degree == 5:
                print("".join(map(str, word)))
        assert spells(first) == spells(second)
        for release, capacity in (("100%", storage), ("95%", storage_with_reserve)):
            low, high = capacity(first), capacity(second)
            print(f"n={len(first)} release={release} capacities={low}, {high} "
                  f"ratio={float(high/low):.4f}")
