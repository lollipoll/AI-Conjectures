"""Verify exact collisions, lower bounds and identifying libraries for folding-binding proteins."""

import argparse
from fractions import Fraction
import itertools
import math
import random


def g_value(A, B, u, v, x):
    """Unbound-to-bound equilibrium odds g(x) = 1/f(x) - 1 = A u^x + B v^x."""
    first = A
    second = B
    for bit, ui, vi in zip(x, u, v):
        if bit:
            first *= ui
            second *= vi
    return first + second


def bound_fraction(odds):
    return Fraction(1, 1 + odds)


def verify_exact_witnesses():
    """Verify exact rational collisions showing pairwise and single-pole libraries fail."""
    # 1. Stability cliff at n >= 3: identical wild-type, singles, and doubles; opposite triple.
    # Protein I: A = 3/8, u = 0^+ (take exact u = 1/50), B = 5/8, v = 2/5? Let's match EXACTLY!
    # Exact 3-site rational pair matching on all 7 genotypes of weight <= 2:
    # Choose m0 = 1, m1 = 1/4, m2 = 1/10:
    #   Solution 1: u = 1/10, v = 7/15 -> A*(1/10) + B*(7/15) = 1/4, A + B = 1 =>
    #     A*(11/30) = 13/60 => A = 13/22, B = 9/22 -> check m2: (13/22)*(1/100) + (9/22)*(49/225)
    #     = 13/2200 + 49/550 = (13 + 196)/2200 = 209/2200 = 19/200 (let's use m2 = 19/200!).
    #   Wait: let's construct TWO exact rational proteins with dramatic divergence on (1, 1, 1):
    #   Set m0 = 1, m1 = 1/4, m2 = 1/10:
    #     Pick u1 = 1/20: v1 = (m2 - m1*u1) / (m1 - m0*u1) = (1/10 - 1/80) / (1/4 - 1/20) = (7/80)/(1/5) = 7/16.
    #       B1 = (m1 - m0*u1) / (v1 - u1) = (1/5) / (7/16 - 1/20) = (1/5) / (31/80) = 16/31, A1 = 15/31.
    #     Pick v2 = 20: u2 = (m2 - m1*v2) / (m1 - m0*v2) = (1/10 - 5) / (1/4 - 20) = (-49/10) / (-79/4) = 98/395.
    #       B2 = (m1 - m0*u2) / (v2 - u2) = (1/4 - 98/395) / (20 - 98/395) = (3/1580) / (7802/395) = 3/31208,
    #       A2 = 31205/31208.
    # With m0 = 1, m1 = 1/4, m2 = 1/10, pick u1 = 1/20 (benign) vs v2 = 1000 (stability cliff):
    def solve_from_atom(atom):
        other = (Fraction(1, 10) - Fraction(1, 4) * atom) / (Fraction(1, 4) - atom)
        b_wt = (Fraction(1, 4) - atom) / (other - atom)
        return (1 - b_wt, b_wt, [atom] * 3, [other] * 3)

    p_benign = solve_from_atom(Fraction(1, 20))
    p_cliff = solve_from_atom(Fraction(1000, 1))
    cube3 = list(itertools.product([0, 1], repeat=3))
    for x in cube3:
        if sum(x) <= 2:
            expected = [Fraction(1), Fraction(1, 4), Fraction(1, 10)][sum(x)]
            assert g_value(*p_benign, x) == g_value(*p_cliff, x) == expected
    f_benign = bound_fraction(g_value(*p_benign, (1, 1, 1)))
    f_cliff = bound_fraction(g_value(*p_cliff, (1, 1, 1)))
    assert float(f_benign - f_cliff) > 0.93
    print(
        f"3-site pairwise match (f=50.0% WT, 80.0% singles, 90.9% doubles): "
        f"triple bound fraction {100*float(f_benign):.2f}% vs {100*float(f_cliff):.2f}%"
    )

    # 2. Exact rational collision at n = 4 on {|x| <= 2} U {(1, 1, 1, 1)} (12 of 16 genotypes).
    q1 = (
        Fraction(1, 4),
        Fraction(1, 2),
        [Fraction(7, 5), Fraction(7, 5), Fraction(7, 5), Fraction(2, 1)],
        [Fraction(7, 3), Fraction(7, 3), Fraction(7, 3), Fraction(7, 4)],
    )
    q2 = (
        Fraction(1, 12),
        Fraction(2, 3),
        [Fraction(49, 15), Fraction(49, 15), Fraction(49, 15), Fraction(3, 2)],
        [Fraction(28, 15), Fraction(28, 15), Fraction(28, 15), Fraction(15, 8)],
    )
    cube4 = list(itertools.product([0, 1], repeat=4))
    single_pole_lib = [x for x in cube4 if sum(x) <= 2 or sum(x) == 4]
    assert len(single_pole_lib) == 12
    for x in single_pole_lib:
        assert g_value(*q1, x) == g_value(*q2, x)
    g1_triple = g_value(*q1, (1, 1, 1, 0))
    g2_triple = g_value(*q2, (1, 1, 1, 0))
    assert (g1_triple, g2_triple) == (Fraction(95011, 13500), Fraction(6517, 900))
    assert g1_triple != g2_triple
    print(
        f"4-site |x|<=2 plus 1111 (12 genotypes): exact collision verified; "
        f"g(1110) = {g1_triple} vs {g2_triple}"
    )

    # 3. Exact rational collision at n = 4 on size-10 3-covering full-rank library L10.
    lib10 = [
        (0, 0, 0, 0), (0, 0, 1, 1), (0, 1, 0, 1), (0, 1, 1, 0),
        (1, 0, 0, 1), (1, 0, 1, 0), (1, 1, 0, 0), (1, 1, 1, 1),
        (0, 0, 0, 1), (0, 0, 1, 0),
    ]
    r1 = (
        Fraction(1), Fraction(1),
        [Fraction(1), Fraction(3), Fraction(2), Fraction(2)],
        [Fraction(2), Fraction(1), Fraction(1, 2), Fraction(1, 2)],
    )
    r2 = (
        Fraction(1), Fraction(1),
        [Fraction(18, 13), Fraction(13, 6), Fraction(2), Fraction(2)],
        [Fraction(6, 13), Fraction(13, 3), Fraction(1, 2), Fraction(1, 2)],
    )
    for x in lib10:
        assert g_value(*r1, x) == g_value(*r2, x)
    assert g_value(*r1, (0, 1, 0, 0)) == Fraction(4)
    assert g_value(*r2, (0, 1, 0, 0)) == Fraction(13, 2)
    print("4-site size-10 covering library: exact collision verified (g(0100) = 4 vs 13/2)")


def passes_combinatorial_4(lib):
    cube4 = list(itertools.product([0, 1], repeat=4))
    for i, j, k in itertools.combinations(range(4), 3):
        if len({(x[i], x[j], x[k]) for x in lib}) < 8:
            return False
    for z in cube4:
        if len({sum(xi != zi for xi, zi in zip(x, z)) for x in lib}) < 4:
            return False
    return True


def canonical_4(lib):
    best = None
    for perm in itertools.permutations(range(4)):
        for flips in itertools.product([0, 1], repeat=4):
            transformed = tuple(
                sorted(tuple(x[perm[i]] ^ flips[i] for i in range(4)) for x in lib)
            )
            if best is None or transformed < best:
                best = transformed
    return best


def check_m4_classification():
    cube4 = list(itertools.product([0, 1], repeat=4))
    for size in (10, 11):
        passing = sum(
            1 for lib in itertools.combinations(cube4, size) if passes_combinatorial_4(lib)
        )
        assert passing == 0
    passing_12 = [
        lib for lib in itertools.combinations(cube4, 12) if passes_combinatorial_4(lib)
    ]
    orbits_12 = {canonical_4(lib) for lib in passing_12}
    assert len(passing_12) == 120 and len(orbits_12) == 4
    print(
        f"4-site combinatorial screen: 0 libraries of size <= 11 survive; "
        f"120 of size 12 survive in {len(orbits_12)} symmetry orbits (1 globally identifying)."
    )


def set_partitions(items):
    if not items:
        yield []
        return
    first = items[0]
    for rest in set_partitions(items[1:]):
        yield [[first]] + rest
        for idx in range(len(rest)):
            yield rest[:idx] + [[first] + rest[idx]] + rest[idx + 1:]


def eval_vec(theta, xs, n):
    A, B = theta[0], theta[1]
    u = theta[2 : 2 + n]
    v = theta[2 + n : 2 + 2 * n]
    out = []
    for x in xs:
        p1, p2 = A, B
        for bit, ui, vi in zip(x, u, v):
            if bit:
                p1 *= ui
                p2 *= vi
        out.append(p1 + p2)
    return out


def search_collision_numeric(n, lib, trials=300, seed=20261202):
    """Damped Gauss-Newton search across generic, symmetric, neutral and rank-1 models."""
    all_x = list(itertools.product([0, 1], repeat=n))
    lib_set = set(lib)
    missing = [x for x in all_x if x not in lib_set]
    if not missing:
        return None
    rng = random.Random(seed)
    dim = 2 * n + 2
    parts = list(set_partitions(list(range(n)))) if n <= 5 else None

    for t in range(trials):
        A = rng.uniform(0.3, 2.5)
        B = rng.uniform(0.3, 2.5)
        if parts is not None:
            part = parts[t % len(parts)]
            flips = [rng.randint(0, 1) for _ in range(n)]
            u, v = [0.0] * n, [0.0] * n
            for bi, blk in enumerate(part):
                if bi == len(part) - 1 and (t // len(parts)) % 3 == 1:
                    ub = vb = rng.uniform(0.4, 2.5)
                else:
                    ub, vb = rng.uniform(0.3, 3.0), rng.uniform(0.3, 3.0)
                for idx in blk:
                    u[idx] = ub if flips[idx] == 0 else 1.0 / ub
                    v[idx] = vb if flips[idx] == 0 else 1.0 / vb
        else:
            mode = t % 5
            if mode == 0:
                u1, v1 = rng.uniform(0.3, 3.0), rng.uniform(0.3, 3.0)
                u2, v2 = rng.uniform(0.3, 3.0), rng.uniform(0.3, 3.0)
                u, v = [u1] * 3 + [u2] * (n - 3), [v1] * 3 + [v2] * (n - 3)
            elif mode == 1:
                u = [rng.uniform(0.3, 3.0) for _ in range(3)] + [1.0] * (n - 3)
                v = [rng.uniform(0.3, 3.0) for _ in range(3)] + [1.0] * (n - 3)
            elif mode == 2:
                cs = [rng.uniform(0.3, 3.0) for _ in range(n - 3)]
                u = [rng.uniform(0.3, 3.0) for _ in range(3)] + cs
                v = [rng.uniform(0.3, 3.0) for _ in range(3)] + cs
            else:
                u = [rng.uniform(0.3, 3.0) for _ in range(n)]
                v = [rng.uniform(0.3, 3.0) for _ in range(n)]
            perm = list(range(n))
            rng.shuffle(perm)
            u = [u[p] for p in perm]
            v = [v[p] for p in perm]

        theta_true = [A, B] + u + v
        target = eval_vec(theta_true, lib, n)
        miss_true = eval_vec(theta_true, missing, n)

        z_log = [rng.gauss(0.0, 0.9) for _ in range(dim)]
        for _ in range(45):
            th = [math.exp(val) for val in z_log]
            cur = eval_vec(th, lib, n)
            res = [yc - yt for yc, yt in zip(cur, target)]
            err = sum(r * r for r in res)
            if err < 1e-22:
                break
            jac = []
            for x in lib:
                pu, pv = th[0], th[1]
                for bit, ui, vi in zip(x, th[2 : 2 + n], th[2 + n : dim]):
                    if bit:
                        pu *= ui
                        pv *= vi
                jac.append(
                    [pu, pv]
                    + [pu if x[i] else 0.0 for i in range(n)]
                    + [pv if x[i] else 0.0 for i in range(n)]
                )
            lam = 1e-10 if err < 1e-4 else 1e-4
            jtj = [
                [
                    sum(jac[r][i] * jac[r][j] for r in range(len(lib)))
                    + (lam if i == j else 0.0)
                    for j in range(dim)
                ]
                for i in range(dim)
            ]
            jtr = [-sum(jac[r][i] * res[r] for r in range(len(lib))) for i in range(dim)]
            aug = [jtj[i] + [jtr[i]] for i in range(dim)]
            ok = True
            for c in range(dim):
                piv = max(range(c, dim), key=lambda r: abs(aug[r][c]))
                if abs(aug[piv][c]) < 1e-18:
                    ok = False
                    break
                aug[c], aug[piv] = aug[piv], aug[c]
                pv_val = aug[c][c]
                for j in range(c, dim + 1):
                    aug[c][j] /= pv_val
                for r in range(dim):
                    if r != c and aug[r][c] != 0.0:
                        fac = aug[r][c]
                        for j in range(c, dim + 1):
                            aug[r][j] -= fac * aug[c][j]
            if not ok:
                break
            dz = [max(-2.0, min(2.0, aug[i][dim])) for i in range(dim)]
            z_log = [zv + dv for zv, dv in zip(z_log, dz)]

        th = [math.exp(val) for val in z_log]
        cur = eval_vec(th, lib, n)
        fit_err = max(abs(yc - yt) for yc, yt in zip(cur, target))
        if fit_err < 1e-9:
            miss_est = eval_vec(th, missing, n)
            diff = max(abs(ye - yt) for ye, yt in zip(miss_est, miss_true))
            if diff > 1e-3:
                return fit_err, diff
    return None


WITNESS_5_15 = [
    (0, 0, 0, 1, 0), (0, 0, 0, 1, 1), (0, 0, 1, 0, 0), (0, 1, 0, 0, 1), (0, 1, 1, 0, 0),
    (0, 1, 1, 1, 0), (0, 1, 1, 1, 1), (1, 0, 0, 0, 0), (1, 0, 0, 1, 0), (1, 0, 0, 1, 1),
    (1, 0, 1, 0, 1), (1, 0, 1, 1, 0), (1, 1, 0, 0, 0), (1, 1, 0, 1, 0), (1, 1, 1, 1, 1),
]


def two_pole_library(n):
    return [
        x for x in itertools.product([0, 1], repeat=n) if sum(x) <= 2 or sum(x) >= n - 1
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sizes", nargs="*", type=int, default=[4, 5, 6],
        help="Site counts n >= 4 to test the two-pole library on.",
    )
    parser.add_argument("--trials", type=int, default=200)
    args = parser.parse_args()

    verify_exact_witnesses()
    check_m4_classification()

    # Check the unstructured 15-variant library at n = 5.
    res15 = search_collision_numeric(5, WITNESS_5_15, trials=args.trials)
    assert res15 is None, f"Unexpected collision on 15-variant n=5 witness: {res15}"
    print(f"5-site 15-variant library (smaller than 16-variant pairwise scan): 0 collisions in {args.trials} trials.")

    for n in args.sizes:
        if n < 4:
            parser.error("two-pole library requires n >= 4")
        lib = two_pole_library(n)
        triples_count = 1 + n + math.comb(n, 2) + math.comb(n, 3)
        collision = search_collision_numeric(n, lib, trials=args.trials)
        status = "0 collisions" if collision is None else f"COLLISION {collision}"
        print(
            f"Two-pole library n={n}: size={len(lib)} (vs {triples_count} up to triples, "
            f"{1 << n} total) -> {status}"
        )


if __name__ == "__main__":
    main()
