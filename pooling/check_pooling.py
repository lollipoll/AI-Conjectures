"""Verify simplex lattice pooling designs and search for off-grid continuous improvements."""

import argparse
from fractions import Fraction
from itertools import combinations
from math import comb, exp
from random import Random


def ray_distance_exact(u, v):
    """Exact rational ray separation min_{lam, mu >= 1} ||lam u - mu v||_inf on the simplex."""
    m = len(u)
    best = max(abs(u[r] - v[r]) for r in range(m))

    # Branch 1: ||u - mu v||_inf for mu >= 1.
    mu_candidates = [Fraction(1)]
    for r, s in combinations(range(m), 2):
        denom = v[r] + v[s]
        if denom > 0:
            t = (u[r] + u[s]) / denom
            if t > 1:
                mu_candidates.append(t)
    for mu in mu_candidates:
        val = max(abs(u[r] - mu * v[r]) for r in range(m))
        if val < best:
            best = val

    # Branch 2: ||lam u - v||_inf for lam >= 1.
    lam_candidates = [Fraction(1)]
    for r, s in combinations(range(m), 2):
        denom = u[r] + u[s]
        if denom > 0:
            t = (v[r] + v[s]) / denom
            if t > 1:
                lam_candidates.append(t)
    for lam in lam_candidates:
        val = max(abs(lam * u[r] - v[r]) for r in range(m))
        if val < best:
            best = val

    return best


def ray_distance_float(u, v):
    m = len(u)
    best = max(abs(u[r] - v[r]) for r in range(m))
    for r in range(m):
        for s in range(r + 1, m):
            d_v = v[r] + v[s]
            if d_v > 1e-15:
                mu = (u[r] + u[s]) / d_v
                if mu > 1.0:
                    val = max(abs(u[idx] - mu * v[idx]) for idx in range(m))
                    if val < best:
                        best = val
            d_u = u[r] + u[s]
            if d_u > 1e-15:
                lam = (v[r] + v[s]) / d_u
                if lam > 1.0:
                    val = max(abs(lam * u[idx] - v[idx]) for idx in range(m))
                    if val < best:
                        best = val
    return best


def simplex_lattice(m, k):
    """All comb(m + k - 1, k) splitting recipes using k equal aliquots of 1/k."""
    recipes = []

    def generate(remaining, slots, prefix):
        if slots == 1:
            recipes.append(tuple(Fraction(c, k) for c in prefix + [remaining]))
            return
        for count in range(remaining + 1):
            generate(remaining - count, slots - 1, prefix + [count])

    generate(k, m, [])
    return recipes


def exact_design_score(recipes):
    best = min(max(r) for r in recipes)
    for u, v in combinations(recipes, 2):
        d = ray_distance_exact(u, v)
        if d < best:
            best = d
    return best


def float_design_score(pts):
    best = min(max(p) for p in pts)
    for i in range(len(pts)):
        u = pts[i]
        for j in range(i + 1, len(pts)):
            d = ray_distance_float(u, pts[j])
            if d < best:
                best = d
    return best


def search_continuous(m, n, restarts=50, steps=3000, seed=20261202):
    """Multi-start simulated annealing on the continuous simplex Delta^(m-1)."""
    rng = Random(seed + 1000 * m + n)
    best_overall = 0.0
    for _ in range(restarts):
        pts = []
        for _ in range(n):
            raw = [rng.random() ** 1.5 for _ in range(m)]
            total = sum(raw)
            pts.append([x / total for x in raw])
        cur = float_design_score(pts)
        step_scale = 0.25
        for st in range(steps):
            if st % 500 == 499:
                step_scale *= 0.6
            idx = rng.randrange(n)
            saved = pts[idx]
            cand = [max(0.0, x + rng.gauss(0.0, step_scale)) for x in saved]
            total = sum(cand)
            if total <= 0.0:
                continue
            pts[idx] = [x / total for x in cand]
            sc = float_design_score(pts)
            temp = 0.002 * (1.0 - st / steps)
            if sc >= cur or rng.random() < exp((sc - cur) / max(temp, 1e-9)):
                cur = sc
                if sc > best_overall:
                    best_overall = sc
            else:
                pts[idx] = saved
    return best_overall


def predicted_k(m, n):
    k = 1
    while comb(m + k - 1, k) < n:
        k += 1
    return k


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wells", type=int, default=3, help="Number of destructive wells m.")
    parser.add_argument(
        "--specimens", nargs="*", type=int, default=[3, 4, 6, 7, 10, 11],
        help="Specimen counts n to test continuous optimization on.",
    )
    parser.add_argument("--restarts", type=int, default=40)
    args = parser.parse_args()

    # 1. Exact rational verification of simplex lattice designs and ray shrinkage example.
    u_ex = (Fraction(1, 5), Fraction(1, 5), Fraction(3, 5))
    v_ex = (Fraction(3, 10), Fraction(3, 10), Fraction(2, 5))
    linf_ex = max(abs(a - b) for a, b in zip(u_ex, v_ex))
    dray_ex = ray_distance_exact(u_ex, v_ex)
    assert (linf_ex, dray_ex) == (Fraction(1, 5), Fraction(1, 7))
    print(f"Ray-shrinkage check on Delta^2: ||u - v||_inf = {linf_ex}, d_ray(u, v) = {dray_ex}")

    for m, k in [(2, 4), (3, 1), (3, 2), (3, 3), (3, 4), (4, 2), (4, 3)]:
        recipes = simplex_lattice(m, k)
        assert len(recipes) == comb(m + k - 1, k)
        score = exact_design_score(recipes)
        assert score == Fraction(1, k)
        print(f"Exact lattice (m={m}, k={k}): n={len(recipes):2d} specimens, separation={score} (tau = {2*k} eps)")

    # 2. Continuous search across the staircase jumps.
    m = args.wells
    print(f"\nContinuous simplex search for m={m} wells ({args.restarts} restarts):")
    for n in args.specimens:
        k = predicted_k(m, n)
        conjectured = Fraction(1, k)
        best = search_continuous(m, n, restarts=args.restarts)
        print(
            f"  n={n:2d}: conjectured delta* = {conjectured} ({float(conjectured):.6f}, tau*={2*k} eps) | "
            f"best continuous found = {best:.6f}"
        )
        if best > float(conjectured) + 1e-5:
            print(f"  COUNTEREXAMPLE CANDIDATE at m={m}, n={n}: {best:.6f} > {float(conjectured):.6f}")


if __name__ == "__main__":
    main()
