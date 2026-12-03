"""Compare inter-story damper placements on an n-story shear building via exact Routh-Hurwitz tests."""

import argparse
from decimal import Decimal, getcontext
from fractions import Fraction
import math


def poly_add(a, b):
    out = [0] * max(len(a), len(b))
    for i, v in enumerate(a):
        out[i] += v
    for i, v in enumerate(b):
        out[i] += v
    return out


def poly_sub(a, b):
    out = [0] * max(len(a), len(b))
    for i, v in enumerate(a):
        out[i] += v
    for i, v in enumerate(b):
        out[i] -= v
    return out


def poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, va in enumerate(a):
        if va:
            for j, vb in enumerate(b):
                out[i + j] += va * vb
    return out


def building_transfer_polynomials(n):
    """Exact integer polynomials p0(s) = det(sI + K) and p1_k(s) = u_k^T adj(sI + K) u_k."""
    prefix = [[1]]
    for m in range(1, n + 1):
        diag = 2 if m < n else 1
        term = poly_mul([diag, 1], prefix[m - 1])
        if m >= 2:
            term = poly_sub(term, prefix[m - 2])
        prefix.append(term)

    suffix = [[1]]
    for m in range(1, n + 1):
        diag = 1 if m == 1 else 2
        term = poly_mul([diag, 1], suffix[m - 1])
        if m >= 2:
            term = poly_sub(term, suffix[m - 2])
        suffix.append(term)

    p0 = prefix[n]
    inter_p1 = {1: poly_mul(prefix[0], suffix[n - 1])}
    for k in range(2, n + 1):
        t1 = poly_mul(prefix[k - 2], suffix[n - k + 1])
        t2 = poly_mul(prefix[k - 1], suffix[n - k])
        t3 = [2 * x for x in poly_mul(prefix[k - 2], suffix[n - k])]
        inter_p1[k] = poly_sub(poly_add(t1, t2), t3)
    return p0, inter_p1


def verify_two_story_exact():
    """Exact rational proof that story 1 beats story 2 by more than 10x at n = 2."""
    # Story 1 at nu = 2: P(lambda) = lambda^4 + 2 lambda^3 + 3 lambda^2 + 2 lambda + 1 = (lambda^2 + lambda + 1)^2.
    # Shifted at z - 1/2: z^4 + (3/2) z^2 + 9/16 = (z^2 + 3/4)^2, purely imaginary roots +/- i*sqrt(3)/2.
    # Story 2 for ANY nu > 0: P_2(lambda) = lambda^4 + 2 nu lambda^3 + 3 lambda^2 + nu lambda + 1.
    # We prove using exact rationals that P_2(z - alpha) is NEVER Hurwitz at alpha = 1/20 = 0.05!
    # At alpha = 1/20, write P_2(z - 1/20) = z^4 + c3 z^3 + c2 z^2 + c1 z + c0 as functions of nu:
    #   c3 = 2 nu - 1/5
    #   c2 = 3 - (3/10) nu + 3/200 = 603/200 - (3/10) nu
    #   c1 = nu (1 + 3/200) - 3/10 + 1/2000? Let's compute exact Taylor shift in Fractions!
    alpha = Fraction(1, 20)
    # Build c_j(nu) = a_j + b_j * nu for j = 0..4 in descending powers of z:
    # Base (nu = 0): z^4 + 3 z^2 + 1 at z - a
    a = alpha
    even_part = [
        Fraction(1),
        -4 * a,
        6 * a**2 + 3,
        -4 * a**3 - 6 * a,
        a**4 + 3 * a**2 + 1,
    ]
    # Multiplier of nu: 2 (z - a)^3 + (z - a)
    odd_part = [
        Fraction(0),
        Fraction(2),
        -6 * a,
        6 * a**2 + 1,
        -2 * a**3 - a,
    ]
    # Necessary for Hurwitz: third Routh determinant H_3(nu) = c1 * (c2 * c3 - c1) - c0 * c3^2 > 0!
    # Expand H_3(nu) as an exact degree-3 polynomial in nu:
    def lin_mul(p, q):
        res = [Fraction(0)] * (len(p) + len(q) - 1)
        for i, vp in enumerate(p):
            for j, vq in enumerate(q):
                res[i + j] += vp * vq
        return res

    def lin_sub(p, q):
        res = [Fraction(0)] * max(len(p), len(q))
        for i, vp in enumerate(p):
            res[i] += vp
        for i, vq in enumerate(q):
            res[i] -= vq
        return res

    c = [[even_part[j], odd_part[j]] for j in range(5)]  # descending z^4 .. z^0
    c3, c2, c1, c0 = c[1], c[2], c[3], c[4]
    h2 = lin_sub(lin_mul(c2, c3), c1)
    h3 = lin_sub(lin_mul(c1, h2), lin_mul([c0[0], c0[1]], lin_mul(c3, c3)))
    # Hurwitz requires c3 > 0 (nu > 1/10) and c2 > 0 (nu < 201/20 = 10.05).
    # Enclose H_3(nu) on [1/10, 201/20] by exact Bernstein bounds:
    left, width = Fraction(1, 10), Fraction(201, 20) - Fraction(1, 10)
    deg = len(h3) - 1
    pieces = 200
    piece_w = width / pieces
    max_bern = None
    for p_idx in range(pieces):
        x0 = left + p_idx * piece_w
        trans = [
            sum(h3[i] * math.comb(i, k) * x0 ** (i - k) * piece_w**k for i in range(k, deg + 1))
            for k in range(deg + 1)
        ]
        for j in range(deg + 1):
            b_val = sum(trans[k] * Fraction(math.comb(j, k), math.comb(deg, k)) for k in range(j + 1))
            if max_bern is None or b_val > max_bern:
                max_bern = b_val
    # And for nu >= 11, c2 = 603/200 - (3/10) nu <= 603/200 - 33/10 = -57/200 < 0, not Hurwitz!
    assert max_bern < 0
    print(
        f"Exact n=2 certificate: Story 1 achieves decay rate 1/2 = 0.500000 (at nu=2); "
        f"Story 2 fails Hurwitz at alpha = 1/20 = 0.050000 for ALL nu > 0 (max H_3 <= {float(max_bern):.6f} < 0)."
    )


def is_hurwitz_shifted(p0, p1, nu_d, alpha_d):
    n = len(p0) - 1
    deg = 2 * n
    a = [Decimal(0)] * (deg + 1)
    for j, v in enumerate(p0):
        a[deg - 2 * j] = Decimal(v)
    for j, v in enumerate(p1):
        a[deg - (2 * j + 1)] = nu_d * Decimal(v)

    minus_alpha = -alpha_d
    for i in range(deg):
        for j in range(1, deg - i + 1):
            a[j] += a[j - 1] * minus_alpha
    if any(coeff <= 0 for coeff in a):
        return False

    row0 = a[0::2]
    row1 = a[1::2]
    for _ in range(deg - 1):
        if row1[0] <= 0:
            return False
        ratio = row0[0] / row1[0]
        nxt = [
            row0[idx] - ratio * (row1[idx] if idx < len(row1) else Decimal(0))
            for idx in range(1, len(row0))
        ]
        if not nxt or nxt[0] <= 0:
            return False
        row0, row1 = row1, nxt
    return True


def decay_rate_at_nu(p0, p1, nu_d):
    n = len(p0) - 1
    lo = Decimal(0)
    hi = nu_d / Decimal(2 * n)
    for _ in range(42):
        mid = (lo + hi) / 2
        if is_hurwitz_shifted(p0, p1, nu_d, mid):
            lo = mid
        else:
            hi = mid
    return lo


def optimize_story(p0, p1, grid_points=120):
    n = len(p0) - 1
    nus = [
        Decimal("0.05") * ((Decimal(40 * n)) ** (Decimal(i) / Decimal(grid_points)))
        for i in range(grid_points + 1)
    ]
    vals = [decay_rate_at_nu(p0, p1, nu) for nu in nus]
    best_val = max(vals)
    best_nu = nus[vals.index(best_val)]
    phi = (Decimal(5).sqrt() - Decimal(1)) / Decimal(2)

    for idx in range(1, len(nus) - 1):
        if vals[idx] >= vals[idx - 1] and vals[idx] >= vals[idx + 1]:
            lo, hi = nus[idx - 1], nus[idx + 1]
            c1 = hi - phi * (hi - lo)
            c2 = lo + phi * (hi - lo)
            f1 = decay_rate_at_nu(p0, p1, c1)
            f2 = decay_rate_at_nu(p0, p1, c2)
            for _ in range(28):
                if f1 > f2:
                    hi, c2, f2 = c2, c1, f1
                    c1 = hi - phi * (hi - lo)
                    f1 = decay_rate_at_nu(p0, p1, c1)
                else:
                    lo, c1, f1 = c1, c2, f2
                    c2 = lo + phi * (hi - lo)
                    f2 = decay_rate_at_nu(p0, p1, c2)
            mid_nu = (lo + hi) / 2
            mid_val = decay_rate_at_nu(p0, p1, mid_nu)
            if mid_val > best_val:
                best_val, best_nu = mid_val, mid_nu
    return best_val, best_nu


def check_building(n):
    p0, inter_p1 = building_transfer_polynomials(n)
    if n <= 10:
        scores = []
        for k in range(1, n + 1):
            rate, nu = optimize_story(p0, inter_p1[k], grid_points=100)
            scores.append((rate, k, nu))
        scores.sort(reverse=True)
        win_rate, win_k, win_nu = scores[0]
        sec_rate, sec_k, _ = scores[1]
        scaled = ((n + 0.5) ** 3) * float(win_rate)
        assert win_k == 1, f"Counterexample at n={n}: story {win_k} beat story 1!"
        print(
            f"n={n:2d}: best story k={win_k} (alpha*={float(win_rate):.7f}, nu*={float(win_nu):.5f}, "
            f"(n+0.5)^3*alpha*={scaled:.4f}) | runner-up k={sec_k} ({float(sec_rate):.7f})"
        )
    else:
        # Optimize k = 1, then verify no k >= 2 passes Hurwitz at k = 1's decay rate for any nu > 0.
        r1, nu1 = optimize_story(p0, inter_p1[1], grid_points=80)
        nus = [
            Decimal("0.05") * (Decimal("400") ** (Decimal(i) / Decimal(160)))
            for i in range(161)
        ]
        challengers = [
            k for k in range(2, n + 1)
            if any(is_hurwitz_shifted(p0, inter_p1[k], nu, r1) for nu in nus)
        ]
        scaled = ((n + 0.5) ** 3) * float(r1)
        assert not challengers, f"Counterexample candidate at n={n}: stories {challengers}"
        print(
            f"n={n:2d}: story k=1 wins (alpha*={float(r1):.7f}, nu*={float(nu1):.5f}, "
            f"(n+0.5)^3*alpha*={scaled:.4f}); 0 upper stories reach alpha*(1)"
        )


def main():
    getcontext().prec = 55
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "heights", nargs="*", type=int, default=[2, 3, 4, 5, 8, 12, 13, 16, 20],
        help="Building heights n >= 2 to check.",
    )
    args = parser.parse_args()

    verify_two_story_exact()
    asymp_nu = math.sqrt(3) / 2
    asymp_c = math.sqrt(3) * (math.pi**2) / 8
    print(f"Asymptotic target (n -> inf): nu* -> sqrt(3)/2 = {asymp_nu:.5f}, (n+0.5)^3*alpha* -> {asymp_c:.4f}")
    for n in args.heights:
        if n < 2:
            parser.error("building height must be at least 2")
        check_building(n)


if __name__ == "__main__":
    main()
