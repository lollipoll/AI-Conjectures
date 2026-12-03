"""Check the two-reading certificate for deadline 3 using rational arithmetic."""

from fractions import Fraction
from math import comb


def bernstein_bounds(coefficients, pieces):
    """Enclose the polynomial on [0, 1] by Bernstein bounds on equal pieces."""
    degree = len(coefficients) - 1
    width = Fraction(1, pieces)
    bounds = []
    for piece in range(pieces):
        left = piece * width
        # Substitute x = left + width * t, with 0 <= t <= 1.
        translated = [
            sum(
                coefficients[i] * comb(i, k) * left ** (i - k) * width**k
                for i in range(k, degree + 1)
            )
            for k in range(degree + 1)
        ]
        # Bernstein basis functions are nonnegative and sum to one.
        bounds.extend(
            sum(
                translated[k] * Fraction(comb(j, k), comb(degree, k))
                for k in range(j + 1)
            )
            for j in range(degree + 1)
        )
    return min(bounds), max(bounds)


def moment(mixture, k):
    return sum(weight * x**k for x, weight in mixture)


def main():
    a = [(Fraction(1, 4), Fraction(2, 3)), (1, Fraction(1, 3))]
    b = [(0, Fraction(1, 3)), (Fraction(3, 4), Fraction(2, 3))]
    for k, expected in enumerate([1, Fraction(1, 2), Fraction(3, 8)]):
        assert moment(a, k) == moment(b, k) == expected
    early_lower = moment(a, 6) - moment(b, 6)
    assert early_lower == Fraction(55, 256)

    # Residual for the predictor -(3/2) m(2) + (12/5) m(3).
    residual = [0, 0, Fraction(3, 2), Fraction(-12, 5), 0, 0, 1]
    lo, hi = bernstein_bounds(residual, pieces=4)
    assert (lo, hi) == (Fraction(-9, 400), Fraction(1, 10))
    max_reading_error = Fraction(1, 100)
    late_upper = hi - lo + 2 * max_reading_error * (abs(residual[2]) + abs(residual[3]))
    assert late_upper == Fraction(401, 2000) < early_lower
    print(f"Times 1 and 2: ambiguity >= {early_lower}")
    print(f"Times 2 and 3: ambiguity <= {late_upper} for 0 <= error <= 1/100")
    print("Every optimal pair at deadline 3 includes time 3.")


if __name__ == "__main__":
    main()
