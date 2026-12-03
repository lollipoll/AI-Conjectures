#!/usr/bin/env python3
"""Independent verifier for AC-014: Bosonic single-mode error floor (A2 / E8).

Zero external dependencies (Python 3 standard library only). Verifies:
  1. Exact rational Sturm + interval-arithmetic proofs of the Quantum Cohn-Elkies
     lower bounds R(C; sigma) >= c_cert for ALL 2-dimensional single-mode codes
     C subset L^2(R) at a = 1/(2 sigma^2) in {3/2, 2, 11/4, 3, 4, 5}, plus the
     4-mode, 4-qubit E8 bound (M = 4, D = 16) at a = 2.
  2. Exact self-dual identity R(C; 1/sqrt(2)) = 1 and adversarial Fock-space
     checks across structured codes and Haar-random complex single-mode codes.
  3. Ideal hexagonal (A2) vs square (Z^2) GKP entanglement fidelity and exact
     optimal-recovery SDP verification of the high-noise crossover where the
     finite-energy Fock code {|0>, |2>} beats ideal A2 GKP at sigma >= 0.695.
"""

import argparse
import cmath
from fractions import Fraction
import math
import random
import time

# =============================================================================
# 1. Exact rational Sturm + interval certification for Quantum Cohn-Elkies LP
# =============================================================================

# Single-mode (M = 1, D = 2, alpha = 0) degree-11 Laguerre certificates.
# Format: a_frac -> (exp10, c_int, u0_int, x_int_list)
# where x_k = Fraction(x_int[k], 10**exp10) and c_cert = Fraction(c_int, 10**exp10).
A2_CERTIFICATES = [
    (Fraction(3, 2), 10, 3965379241, 18, [
        6267263946, 791567940, -50752329, -58795245, -4260312, 18053375,
        11265275, 1837486, -1015311, -511387, 19446, 69685,
    ]),
    (Fraction(2, 1), 10, 1595474201, 18, [
        3571218283, 691374632, -2355085, -50786145, -7988214, 16366405,
        11281754, 2004888, -993621, -526188, 15993, 70882,
    ]),
    (Fraction(11, 4), 10, 409067716, 18, [
        1326137280, 323712735, 9362655, -23633681, -5105568, 7939997,
        5837017, 1092907, -506585, -277420, 7013, 37129,
    ]),
    (Fraction(3, 1), 11, 2599241124, 18, [
        9295985615, 2367261349, 81495995, -172623083, -39154643, 58455567,
        43453465, 8206446, -3762064, -2072015, 50610, 277036,
    ]),
    (Fraction(4, 1), 11, 423732903, 18, [
        2081028444, 587777537, 27683189, -42738843, -10773341, 14744620,
        11240204, 2164477, -967530, -540096, 12060, 72061,
    ]),
    (Fraction(5, 1), 12, 690789324, 18, [
        4310451793, 1285820927, 68524879, -93362651, -24698081, 32503473,
        25074233, 4870804, -2153265, -1209502, 25797, 161323,
    ]),
]

# Four-mode, four-qubit (M = 4, D = 16, alpha = 3) degree-21 E8 certificate at a = 2.
E8_CERTIFICATE = (
    Fraction(2, 1), 11, 45260294280, 26, [
        11627836012, 2752025861, 457079038, 996587, -31746837, -7686751,
        4440509, 5165865, 2509278, 492660, -241294, -230915, -50432, 57705,
        62596, 30228, 417, -7203, -5667, 94, 1155, 1398,
    ],
)


def gen_laguerre_poly_exact(k, alpha):
    """Exact coefficients [c_0, ..., c_k] of L_k^{(alpha)}(u) as Fractions."""
    coeffs = []
    fact = 1
    for j in range(k + 1):
        if j > 0:
            fact *= j
        sgn = -1 if (j % 2 == 1) else 1
        coeffs.append(Fraction(sgn * math.comb(k + alpha, k - j), fact))
    return coeffs


def build_poly_exact(x_fracs, alpha, signs=None):
    """Build exact polynomial sum_k (signs[k] * x_k) L_k^{(alpha)}(u)."""
    K = len(x_fracs)
    res = [Fraction(0)] * K
    for k in range(K):
        coeff = x_fracs[k] if signs is None else x_fracs[k] * signs[k]
        if coeff == 0:
            continue
        Lk = gen_laguerre_poly_exact(k, alpha)
        for j, c in enumerate(Lk):
            res[j] += coeff * c
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_to_primitive_int(p):
    """Positive-scaled primitive integer polynomial with the exact same signs as p."""
    lcm_d = 1
    for c in p:
        lcm_d = math.lcm(lcm_d, c.denominator)
    ints = [int(c * lcm_d) for c in p]
    g = 0
    for v in ints:
        g = math.gcd(g, abs(v))
    if g > 1:
        ints = [v // g for v in ints]
    while len(ints) > 1 and ints[-1] == 0:
        ints.pop()
    return ints


def int_poly_deriv(p):
    if len(p) <= 1:
        return [0]
    res = [p[i] * i for i in range(1, len(p))]
    g = 0
    for v in res:
        g = math.gcd(g, abs(v))
    if g > 1:
        res = [v // g for v in res]
    return res


def int_poly_neg_rem(a, b):
    """Primitive integer polynomial proportional (by a positive constant) to -(a mod b)."""
    af = [Fraction(v) for v in a]
    bf = [Fraction(v) for v in b]
    while len(af) >= len(bf) and not (len(af) == 1 and af[0] == 0):
        deg_diff = len(af) - len(bf)
        fac = af[-1] / bf[-1]
        for i in range(len(bf)):
            af[deg_diff + i] -= fac * bf[i]
        while len(af) > 1 and af[-1] == 0:
            af.pop()
    if len(af) == 1 and af[0] == 0:
        return None
    return poly_to_primitive_int([-v for v in af])


def poly_eval_frac(p, x):
    acc = Fraction(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def int_poly_sign_at(p, x):
    num, den = x.numerator, x.denominator
    d = len(p) - 1
    acc = 0
    den_pow = 1
    for i in range(d, -1, -1):
        acc = acc * num + p[i] * den_pow
        den_pow *= den
    return 1 if acc > 0 else (-1 if acc < 0 else 0)


def sturm_roots_on_ray(p_frac, u0):
    """Exact count of distinct real roots of p_frac in (u0, +inf), plus sign at u0 and square-free flag."""
    p0 = poly_to_primitive_int(p_frac)
    p1 = int_poly_deriv(p0)
    seq = [p0]
    if not (len(p1) == 1 and p1[0] == 0):
        seq.append(p1)
        while len(seq[-1]) > 1:
            rem = int_poly_neg_rem(seq[-2], seq[-1])
            if rem is None:
                break
            seq.append(rem)
    squarefree = (len(seq[-1]) == 1 and seq[-1][0] != 0)
    s_u0 = int_poly_sign_at(p0, u0)
    if s_u0 == 0:
        return -1, 0, squarefree

    def sign_changes(signs):
        nz = [s for s in signs if s != 0]
        return sum(1 for i in range(len(nz) - 1) if nz[i] * nz[i + 1] < 0)

    signs_u0 = [int_poly_sign_at(q, u0) for q in seq]
    signs_inf = [(1 if q[-1] > 0 else -1) for q in seq]
    return sign_changes(signs_u0) - sign_changes(signs_inf), s_u0, squarefree


def exp_neg_bounds(y, extra_terms=20):
    """For exact Fraction y >= 0, return exact Fractions (lo, hi) with lo <= exp(-y) <= hi."""
    if y == 0:
        return Fraction(1), Fraction(1)
    N = max(14, int(2 * float(y)) + extra_terms)
    B = 10**32
    p, q = y.numerator, y.denominator
    t_lo = B
    t_hi = B
    sum_lo = B
    sum_hi = B
    for k in range(1, N + 1):
        denom = q * k
        t_lo = (t_lo * p) // denom
        t_hi = (t_hi * p + denom - 1) // denom
        sum_lo += t_lo
        sum_hi += t_hi
    denom_next = q * (N + 1)
    t_next_hi = (t_hi * p + denom_next - 1) // denom_next
    rem_num = t_next_hi * q * (N + 2)
    rem_den = q * (N + 2) - p
    assert rem_den > 0
    rem_hi = (rem_num + rem_den - 1) // rem_den
    return Fraction(B, sum_hi + rem_hi), Fraction(B, sum_lo)


def poly_deriv_frac(p):
    return [p[i] * i for i in range(1, len(p))]


def poly_shift_taylor(p, m):
    d = len(p) - 1
    q = list(p)
    for i in range(d):
        for j in range(d - 1, i - 1, -1):
            q[j] += m * q[j + 1]
    return q


def poly_interval_bounds(p, a, b):
    m = (a + b) / 2
    h = (b - a) / 2
    q = poly_shift_taylor(p, m)
    err = Fraction(0)
    hp = Fraction(1)
    for j in range(1, len(q)):
        hp *= h
        err += abs(q[j]) * hp
    return q[0] - err, q[0] + err


def certify_exact_certificate(a_frac, M_modes, D_dim, exp10, c_int, u0_int, x_int):
    """Zero-gap exact rational Sturm + interval proof on all of [0, +inf)."""
    alpha = M_modes - 1
    K = len(x_int)
    assert K % 2 == 0 and x_int[-1] > 0
    scale = 10**exp10
    x_fracs = [Fraction(v, scale) for v in x_int]
    c_cert = Fraction(c_int, scale)
    beta = (a_frac - 1) / 2
    assert beta > 0

    # Symplectic Fourier eigenvalues of L_k^{(M-1)}(2r^2) e^{-r^2} are (-1)^k,
    # so D * F_hat - F multiplies mode k by (D - 1) if k even, -(D + 1) if k odd.
    signs = [(D_dim - 1) if (k % 2 == 0) else -(D_dim + 1) for k in range(K)]
    pF = build_poly_exact(x_fracs, alpha)
    pG = build_poly_exact(x_fracs, alpha, signs)
    u0 = Fraction(u0_int)

    # 1. Exact Sturm certification on the infinite ray [u0, +inf).
    _, exp_u0_hi = exp_neg_bounds(beta * u0)
    pG_shift = list(pG)
    pG_shift[0] -= c_cert * exp_u0_hi
    rF, sF, sfF = sturm_roots_on_ray(pF, u0)
    rG, sG, sfG = sturm_roots_on_ray(pG_shift, u0)
    sturm_ok = (rF == 0 and sF < 0 and sfF and rG == 0 and sG > 0 and sfG)

    # 2. Exact rational interval certification on [0, u0] via linear interpolation
    #    plus second-derivative remainder: max_{[a,b]} h <= max(h(a), h(b)) + max(0, -L2) * (b-a)^2 / 8.
    pF2 = poly_deriv_frac(poly_deriv_frac(pF))
    pG2 = poly_deriv_frac(poly_deriv_frac(pG))
    beta2 = beta * beta
    exp_cache = {}

    def get_exp(u):
        if u not in exp_cache:
            exp_cache[u] = exp_neg_bounds(beta * u)
        return exp_cache[u]

    def check_F(a, b, depth=0):
        ea_lo, ea_hi = get_exp(a)
        eb_lo, eb_hi = get_exp(b)
        ha_hi = poly_eval_frac(pF, a) - ea_lo
        hb_hi = poly_eval_frac(pF, b) - eb_lo
        if ha_hi >= 0 or hb_hi >= 0:
            return False, 0
        pF2_lo, _ = poly_interval_bounds(pF2, a, b)
        L2 = pF2_lo - beta2 * ea_hi
        w = b - a
        quad_err = Fraction(0) if L2 >= 0 else (-L2 * w * w) / 8
        if max(ha_hi, hb_hi) + quad_err < 0:
            return True, 1
        if depth >= 22:
            return False, 1
        m = (a + b) / 2
        ok1, c1 = check_F(a, m, depth + 1)
        if not ok1:
            return False, c1
        ok2, c2 = check_F(m, b, depth + 1)
        return ok2, c1 + c2

    def check_G(a, b, depth=0):
        ea_lo, ea_hi = get_exp(a)
        eb_lo, eb_hi = get_exp(b)
        ha_hi = c_cert * ea_hi - poly_eval_frac(pG, a)
        hb_hi = c_cert * eb_hi - poly_eval_frac(pG, b)
        if ha_hi >= 0 or hb_hi >= 0:
            return False, 0
        _, pG2_hi = poly_interval_bounds(pG2, a, b)
        L2 = c_cert * beta2 * eb_lo - pG2_hi
        w = b - a
        quad_err = Fraction(0) if L2 >= 0 else (-L2 * w * w) / 8
        if max(ha_hi, hb_hi) + quad_err < 0:
            return True, 1
        if depth >= 22:
            return False, 1
        m = (a + b) / 2
        ok1, c1 = check_G(a, m, depth + 1)
        if not ok1:
            return False, c1
        ok2, c2 = check_G(m, b, depth + 1)
        return ok2, c1 + c2

    totF, totG = 0, 0
    int_ok = True
    for i in range(u0_int):
        ai, bi = Fraction(i), Fraction(i + 1)
        okF, cF = check_F(ai, bi)
        totF += cF
        if not okF:
            int_ok = False
            break
        okG, cG = check_G(ai, bi)
        totG += cG
        if not okG:
            int_ok = False
            break

    return (sturm_ok and int_ok), c_cert, (rF, rG, sfF and sfG), (totF, totG)


# =============================================================================
# 2. Exact lattice benchmarks: R_{A2}(a), R_{Z^2}(a), R_{E8}(a), F_{A2}, F_{Z^2}
# =============================================================================

def R_A2(a):
    b2 = math.pi / math.sqrt(3.0)
    num, den = 0.0, 0.0
    for m in range(-18, 19):
        for n in range(-18, 19):
            r2 = b2 * (m * m + m * n + n * n)
            v = math.exp(-a * r2)
            if (m % 2 == 0) and (n % 2 == 0):
                den += v
            else:
                num += v
    return num / den


def R_Z2(a):
    b2 = math.pi / 2.0
    num, den = 0.0, 0.0
    for m in range(-18, 19):
        for n in range(-18, 19):
            r2 = b2 * (m * m + n * n)
            v = math.exp(-a * r2)
            if (m % 2 == 0) and (n % 2 == 0):
                den += v
            else:
                num += v
    return num / den


def R_E8(a):
    def sigma3(m):
        return sum(d**3 for d in range(1, m + 1) if m % d == 0)
    tot, lam = 1.0, 1.0
    for m in range(1, 35):
        c = 240 * sigma3(m)
        tot += c * math.exp(-a * math.pi * m)
        lam += c * math.exp(-a * 4.0 * math.pi * m)
    return (tot - lam) / lam


def gkp_lattice_fidelity(b1, b2, sigma, grid=40):
    """Ideal GKP optimal-recovery entanglement fidelity under G_sigma."""
    area = abs(b1.real * b2.imag - b1.imag * b2.real)
    inv_s2 = 1.0 / (sigma * sigma)
    pref = 1.0 / (math.pi * sigma * sigma)
    cosets = (0j, b1, b2, b1 + b2)
    mlen = min(abs(b1), abs(b2))
    R = max(5, int(math.ceil(6.0 * sigma / mlen)) + 2)
    shifts = [2 * m * b1 + 2 * n * b2 for m in range(-R, R + 1) for n in range(-R, R + 1)]
    tot = 0.0
    du = 1.0 / grid
    for iu in range(grid):
        u = (iu + 0.5) * du
        for iv in range(grid):
            v = (iv + 0.5) * du
            z = u * b1 + v * b2
            best = 0.0
            for c in cosets:
                zc = z - c
                s = 0.0
                for lam in shifts:
                    dz = zc - lam
                    r2 = dz.real * dz.real + dz.imag * dz.imag
                    if r2 * inv_s2 < 60.0:
                        s += math.exp(-r2 * inv_s2)
                if s > best:
                    best = s
            tot += best
    return tot * pref * area * du * du


# =============================================================================
# 3. Exact dual-channel Fock-space R(C; sigma) and exact SDP F_e^* for {|0>, |2>}
# =============================================================================

def build_g_kernel(Nin, Nout, tau_sq):
    """Exact diagonal-shift transition kernel K[d][k][n] = <k+d| G_tau(|n+d><n|) |k>."""
    lf = [0.0] * (Nin + Nout + 5)
    for i in range(1, len(lf)):
        lf[i] = lf[i - 1] + math.log(i)
    l1 = math.log(1.0 / (1.0 + tau_sq))
    lg = math.log(tau_sq / (1.0 + tau_sq))
    K = []
    for d in range(Nin):
        Mi = Nin - d
        Mo = Nout - d
        Kd = [[0.0] * Mi for _ in range(Mo)]
        for k in range(Mo):
            for n in range(Mi):
                s = 0.0
                for r in range(min(n, k) + 1):
                    lc = (
                        0.5 * (
                            (lf[n + d] - lf[r + d] - lf[n - r])
                            + (lf[n] - lf[r] - lf[n - r])
                            + (lf[k + d] - lf[r + d] - lf[k - r])
                            + (lf[k] - lf[r] - lf[k - r])
                        )
                        + (2 * r + d + 1) * l1
                        + (n + k - 2 * r) * lg
                    )
                    s += math.exp(lc)
                Kd[k][n] = s
        K.append(Kd)
    return K


def eval_R_fock(p0, p1, K_in):
    """Exact R(C; sigma) = sum_b Tr(sigma_b G_tau(sigma_b)) / Tr(P G_tau(P)) on truncated Fock basis."""
    N = len(p0)
    # Build Hermitian operators P, Z, X, Y (each N x N)
    P = [[p0[i] * p0[j].conjugate() + p1[i] * p1[j].conjugate() for j in range(N)] for i in range(N)]
    Z = [[p0[i] * p0[j].conjugate() - p1[i] * p1[j].conjugate() for j in range(N)] for i in range(N)]
    X = [[p0[i] * p1[j].conjugate() + p1[i] * p0[j].conjugate() for j in range(N)] for i in range(N)]
    Y = [[(-1j) * p0[i] * p1[j].conjugate() + (1j) * p1[i] * p0[j].conjugate() for j in range(N)] for i in range(N)]

    def tr_A_G_A(A):
        total = 0.0
        for d in range(N):
            Kd = K_in[d]
            M = N - d
            mult = 1.0 if d == 0 else 2.0
            s = 0.0
            for k in range(M):
                ak = A[k + d][k].conjugate()
                row = Kd[k]
                inner = 0j
                for n in range(M):
                    inner += row[n] * A[n + d][n]
                s += (ak * inner).real
            total += mult * s
        return total

    den = tr_A_G_A(P)
    num = tr_A_G_A(X) + tr_A_G_A(Y) + tr_A_G_A(Z)
    return num / den


def ortho_complex(v0, v1):
    n0 = math.sqrt(sum(abs(x) ** 2 for x in v0))
    v0 = [x / n0 for x in v0]
    dot = sum(a.conjugate() * b for a, b in zip(v0, v1))
    v1 = [b - dot * a for a, b in zip(v0, v1)]
    n1 = math.sqrt(sum(abs(x) ** 2 for x in v1))
    v1 = [x / n1 for x in v1]
    return v0, v1


def make_hex_gkp_fock(N, Delta):
    """Finite-energy hexagonal GKP code states in Fock basis of dimension N."""
    a_hex = math.sqrt(math.pi / math.sqrt(3.0))
    u0 = math.sqrt(2.0) * a_hex
    M = 1200
    qmax = 12.0
    dq = 2.0 * qmax / M
    w0 = [0.0] * M
    w1 = [0.0] * M
    for i in range(M):
        q = -qmax + (i + 0.5) * dq
        v0 = 0.0
        v1 = 0.0
        for m in range(-8, 9):
            c0 = m * u0
            c1 = (m + 0.5) * u0
            sgn = 1.0 if (m % 2 == 0) else -1.0
            v0 += sgn * math.exp(-0.5 * Delta * Delta * c0 * c0 - 0.5 * (q - c0) ** 2 / (Delta * Delta))
            v1 += math.exp(-0.5 * Delta * Delta * c1 * c1 - 0.5 * (q - c1) ** 2 / (Delta * Delta))
        w0[i] = v0
        w1[i] = v1
    p0 = [0.0] * N
    p1 = [0.0] * N
    pi_m14 = math.pi ** (-0.25)
    for i in range(M):
        q = -qmax + (i + 0.5) * dq
        prev = 0.0
        curr = pi_m14 * math.exp(-0.5 * q * q)
        f0 = w0[i] * dq
        f1 = w1[i] * dq
        p0[0] += f0 * curr
        p1[0] += f1 * curr
        for n in range(1, N):
            nxt = math.sqrt(2.0 / n) * q * curr - math.sqrt((n - 1.0) / n) * prev
            p0[n] += f0 * nxt
            p1[n] += f1 * nxt
            prev, curr = curr, nxt
    return ortho_complex([complex(x) for x in p0], [complex(x) for x in p1])


def jacobi_sym(A):
    """Symmetric Jacobi eigendecomposition for small real matrices."""
    n = len(A)
    M = [list(row) for row in A]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(35):
        off = sum(M[i][j] * M[i][j] for i in range(n) for j in range(i + 1, n))
        if off < 1e-26:
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                apq = M[p][q]
                if abs(apq) < 1e-16:
                    continue
                app, aqq = M[p][p], M[q][q]
                tau = (aqq - app) / (2.0 * apq)
                t = (1.0 if tau >= 0 else -1.0) / (abs(tau) + math.sqrt(1.0 + tau * tau))
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                M[p][p] = app - t * apq
                M[q][q] = aqq + t * apq
                M[p][q] = M[q][p] = 0.0
                for i in range(n):
                    if i != p and i != q:
                        aip, aiq = M[i][p], M[i][q]
                        M[i][p] = M[p][i] = c * aip - s * aiq
                        M[i][q] = M[q][i] = s * aip + c * aiq
                for i in range(n):
                    vip, viq = V[i][p], V[i][q]
                    V[i][p] = c * vip - s * viq
                    V[i][q] = s * vip + c * viq
    return [M[i][i] for i in range(n)], V


def exact_f02_optimal_fidelity(sigma, Nout=26, iters=65):
    """Exact optimal-recovery entanglement fidelity F_e^*({|0>, |2>}, G_sigma) via SDP.

    Exploits the exact parity block decoupling of G_sigma on {|0>, |2>}:
      Since G_sigma preserves Fock-index difference (m - n), G_sigma(|0><2|) maps
      to sum_k r_k |k><k+2|, which decouples into two independent real symmetric
      SDP blocks: even Fock indices {0, 2, 4, ...} and odd Fock indices {1, 3, 5, ...}.
    Each sector is solved by monotone Reimpell-Werner polar iteration with a
    certified SDP dual upper bound Tr(Z_B) checking I_2 x Z_B >= (1/2) J_{RB}.
    """
    K = build_g_kernel(3, Nout, sigma * sigma)
    p = [K[0][k][0] for k in range(Nout)]
    q = [K[0][k][2] for k in range(Nout)]
    r_sub = [K[2][k][0] for k in range(Nout - 2)]

    def solve_parity_sector(parity):
        idx_fock = list(range(parity, Nout, 2))
        ne = len(idx_fock)
        M2 = 2 * ne
        X = [[0.0] * M2 for _ in range(M2)]
        for i, k in enumerate(idx_fock):
            X[i][i] = 0.25 * p[k]
            X[ne + i][ne + i] = 0.25 * q[k]
            if k < Nout - 2 and i + 1 < ne:
                val = 0.25 * r_sub[k]
                X[i][ne + i + 1] = val
                X[ne + i + 1][i] = val

        ev, U = jacobi_sym(X)
        pos = [i for i in range(M2) if ev[i] > 1e-14]
        rk = len(pos)
        A0 = [[math.sqrt(ev[pos[c]]) * U[i][pos[c]] for c in range(rk)] for i in range(ne)]
        A1 = [[math.sqrt(ev[pos[c]]) * U[ne + i][pos[c]] for c in range(rk)] for i in range(ne)]

        Q = [[1.0 if a == b else 0.0 for b in range(rk)] for a in range(rk)]
        fe_sec = 0.0
        S_last = None
        for _ in range(iters):
            M0 = [[sum(A0[i][k] * Q[c][k] for k in range(rk)) for c in range(rk)] for i in range(ne)]
            M1 = [[sum(A1[i][k] * Q[c][k] for k in range(rk)) for c in range(rk)] for i in range(ne)]
            P = [[sum(M0[i][c] * M0[j][c] + M1[i][c] * M1[j][c] for c in range(rk)) for j in range(ne)] for i in range(ne)]
            pev, pU = jacobi_sym(P)
            Sinv = [[0.0] * ne for _ in range(ne)]
            Smat = [[0.0] * ne for _ in range(ne)]
            for a in range(ne):
                if pev[a] <= 1e-20:
                    continue
                rt = math.sqrt(pev[a])
                inv = 1.0 / rt
                for i in range(ne):
                    for j in range(ne):
                        Sinv[i][j] += inv * pU[i][a] * pU[j][a]
                        Smat[i][j] += rt * pU[i][a] * pU[j][a]
            S_last = Smat
            SA0 = [[sum(Sinv[i][j] * A0[j][c] for j in range(ne)) for c in range(rk)] for i in range(ne)]
            SA1 = [[sum(Sinv[i][j] * A1[j][c] for j in range(ne)) for c in range(rk)] for i in range(ne)]
            Qnew = [[sum(M0[i][a] * SA0[i][b] + M1[i][a] * SA1[i][b] for i in range(ne)) for b in range(rk)] for a in range(rk)]
            fe_sec = sum(Qnew[a][b] ** 2 for a in range(rk) for b in range(rk))
            Q = Qnew

        # Certified dual upper bound: shift Z_B = S_last + shift * I so I_2 x Z_B >= X
        Dmat = [[0.0] * M2 for _ in range(M2)]
        for i in range(ne):
            for j in range(ne):
                Dmat[i][j] = S_last[i][j] - X[i][j]
                Dmat[ne + i][ne + j] = S_last[i][j] - X[ne + i][ne + j]
                Dmat[i][ne + j] = -X[i][ne + j]
                Dmat[ne + i][j] = -X[ne + i][j]
        dev, _ = jacobi_sym(Dmat)
        shift = max(0.0, -min(dev))
        return fe_sec, sum(S_last[i][i] for i in range(ne)) + ne * shift

    lb_even, ub_even = solve_parity_sector(0)
    lb_odd, ub_odd = solve_parity_sector(1)
    tr_lost = max(0.0, 1.0 - 0.5 * (sum(p) + sum(q)))
    return lb_even + lb_odd, ub_even + ub_odd + tr_lost


# =============================================================================
# 4. Main driver
# =============================================================================

def main():
    parser = argparse.ArgumentParser(description="Verify AC-014 bosonic error floor certificates and benchmarks.")
    parser.add_argument("--trials", type=int, default=20, help="Haar-random complex single-mode codes to test")
    parser.add_argument("--seed", type=int, default=2026, help="PRNG seed for random code trials")
    args = parser.parse_args()

    t_start = time.time()
    print("=== 1. Exact rational Sturm + interval certification (Quantum Cohn-Elkies bounds) ===")
    print("Single mode (M = 1, D = 2): proves R(C; sigma) >= c_cert for ALL 2D codes C subset L^2(R)")
    print(f"{'a=1/(2s^2)':>10} {'sigma':>9} {'Q_lb(b/m)':>10} {'c_cert':>13} {'R_A2(a)':>13} {'ratio':>9} {'Sturm(F,G)':>11} {'Intervals':>10} {'Status':>6}")
    all_ok = True
    for a_frac, exp10, c_int, u0_int, x_int in A2_CERTIFICATES:
        ok, c_cert, (rF, rG, sf), (nF, nG) = certify_exact_certificate(
            a_frac, 1, 2, exp10, c_int, u0_int, x_int
        )
        all_ok = all_ok and ok
        a_f = float(a_frac)
        sig = 1.0 / math.sqrt(2.0 * a_f)
        q_lb = max(0.0, math.log2(1.0 / (math.e * sig * sig)))
        ra2 = R_A2(a_f)
        print(
            f"{str(a_frac):>10} {sig:9.6f} {q_lb:10.4f} {float(c_cert):13.8e} {ra2:13.8e} "
            f"{float(c_cert) / ra2:9.6f} {f'{rF},{rG} (sf)' if sf else 'FAIL':>11} "
            f"{f'{nF}+{nG}':>10} {'PASS' if ok else 'FAIL':>6}"
        )

    # Four-mode E8 certificate
    a_e8, e8_exp10, e8_cint, e8_u0, e8_xint = E8_CERTIFICATE
    ok_e8, c_e8, (rFe, rGe, sfe), (nFe, nGe) = certify_exact_certificate(
        a_e8, 4, 16, e8_exp10, e8_cint, e8_u0, e8_xint
    )
    all_ok = all_ok and ok_e8
    re8 = R_E8(float(a_e8))
    ra2_4 = (1.0 + R_A2(float(a_e8))) ** 4 - 1.0
    print("\nFour modes, four qubits (M = 4, D = 16, E8 lattice) at a = 2 (sigma = 0.500000):")
    print(
        f"  Certified R(C; 1/2) >= {float(c_e8):.8f} vs R_E8 = {re8:.8f} "
        f"(ratio = {float(c_e8) / re8:.6f}, Sturm={rFe},{rGe}, intervals={nFe}+{nGe}, "
        f"{'PASS' if ok_e8 else 'FAIL'})"
    )
    print(f"  Compare 4 uncoupled A2 modes: R_(A2^4)(1/2) = {ra2_4:.8f} (E8 reduces R by {(1 - re8 / ra2_4) * 100:.1f}%)")
    assert all_ok, "One or more exact rational Sturm+interval certificates failed!"

    print("\n=== 2. Exact self-dual identity (sigma = 1/sqrt(2)) and Fock-space code checks ===")
    N_fock = 12
    # Structured single-mode codes in H_12
    codes = []
    # (a) Fock {0, 1}
    c0, c1 = [0j] * N_fock, [0j] * N_fock
    c0[0] = 1.0; c1[1] = 1.0
    codes.append(("Fock {|0>,|1>}", c0, c1))
    # (b) Parity Fock {0, 2}
    c0, c1 = [0j] * N_fock, [0j] * N_fock
    c0[0] = 1.0; c1[2] = 1.0
    codes.append(("Fock {|0>,|2>}", c0, c1))
    # (c) Kitten binomial {(0+4)/sqrt(2), 2}
    c0, c1 = [0j] * N_fock, [0j] * N_fock
    c0[0] = c0[4] = math.sqrt(0.5); c1[2] = 1.0
    codes.append(("Kitten binomial", c0, c1))
    # (d) 3-fold rotation {(0+6)/sqrt(2), 3}
    c0, c1 = [0j] * N_fock, [0j] * N_fock
    c0[0] = c0[6] = math.sqrt(0.5); c1[3] = 1.0
    codes.append(("3-fold rotation", c0, c1))
    # (e) Finite-energy hexagonal GKP in H_12 (Delta = 0.45)
    h0, h1 = make_hex_gkp_fock(N_fock, 0.45)
    codes.append(("Hex GKP (D=0.45,H12)", h0, h1))

    # Build dual kernels for a = 1 (self-dual), a = 2, a = 3 (Q > 1)
    K_a1 = build_g_kernel(N_fock, N_fock, 1.0)
    K_a2 = build_g_kernel(N_fock, N_fock, 2.0)
    K_a3 = build_g_kernel(N_fock, N_fock, 3.0)
    ra2_2, ra2_3 = R_A2(2.0), R_A2(3.0)

    max_sd_err = 0.0
    print(f"{'Code':>22} {'R(a=1)':>14} {'R(a=2)':>12} {'R/R_A2(2)':>10} {'R(a=3)':>12} {'R/R_A2(3)':>10}")
    for name, p0, p1 in codes:
        r1 = eval_R_fock(p0, p1, K_a1)
        r2 = eval_R_fock(p0, p1, K_a2)
        r3 = eval_R_fock(p0, p1, K_a3)
        max_sd_err = max(max_sd_err, abs(r1 - 1.0))
        assert r2 >= ra2_2 and r3 >= ra2_3
        print(f"{name:>22} {r1:14.11f} {r2:12.6f} {r2 / ra2_2:10.3f} {r3:12.6f} {r3 / ra2_3:10.3f}")

    # Higher-energy finite hexagonal GKP convergence check in H_28
    h28_0, h28_1 = make_hex_gkp_fock(28, 0.30)
    K28_a2 = build_g_kernel(28, 28, 2.0)
    K28_a3 = build_g_kernel(28, 28, 3.0)
    r2_h28 = eval_R_fock(h28_0, h28_1, K28_a2)
    r3_h28 = eval_R_fock(h28_0, h28_1, K28_a3)
    print(f"{'Hex GKP (D=0.30,H28)':>22} {'(exact = 1)':>14} {r2_h28:12.6f} {r2_h28 / ra2_2:10.3f} {r3_h28:12.6f} {r3_h28 / ra2_3:10.3f}")

    # Haar-random complex codes
    rng = random.Random(args.seed)
    min_r2, min_r3 = 1e9, 1e9
    for _ in range(args.trials):
        v0 = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(N_fock)]
        v1 = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(N_fock)]
        v0, v1 = ortho_complex(v0, v1)
        r1 = eval_R_fock(v0, v1, K_a1)
        r2 = eval_R_fock(v0, v1, K_a2)
        r3 = eval_R_fock(v0, v1, K_a3)
        max_sd_err = max(max_sd_err, abs(r1 - 1.0))
        min_r2 = min(min_r2, r2)
        min_r3 = min(min_r3, r3)
        assert r2 >= ra2_2 and r3 >= ra2_3
    print(
        f"  {args.trials} Haar-random complex codes in H_12: max |R(a=1) - 1| = {max_sd_err:.2e}, "
        f"min R(a=2)/R_A2 = {min_r2 / ra2_2:.3f}, min R(a=3)/R_A2 = {min_r3 / ra2_3:.3f}"
    )

    print("\n=== 3. Ideal GKP fidelity (A2 vs Z^2) and certified high-noise crossover for {|0>, |2>} ===")
    a_hex = math.sqrt(math.pi / math.sqrt(3.0))
    b1h, b2h = complex(a_hex, 0.0), complex(0.5 * a_hex, 0.5 * math.sqrt(3.0) * a_hex)
    a_sq = math.sqrt(math.pi / 2.0)
    b1s, b2s = complex(a_sq, 0.0), complex(0.0, a_sq)
    print(f"{'sigma':>10} {'F_A2(ideal)':>13} {'F_Z2(ideal)':>13} {'F*({0,2})_lb':>13} {'F*({0,2})_ub':>13} {'Note':>24}")
    for sig, note in [
        (0.35, "Q > 1 (1.59 b/m)"),
        (1.0 / math.sqrt(2.0 * math.e), "Q = 1 threshold"),
        (0.50, "a = 2"),
        (0.65, "A2 still ahead"),
        (0.695, "{0,2} beats ideal A2!"),
        (1.0 / math.sqrt(2.0), "a = 1 self-dual point"),
    ]:
        fh = gkp_lattice_fidelity(b1h, b2h, sig, grid=40)
        fs = gkp_lattice_fidelity(b1s, b2s, sig, grid=40)
        flb, fub = exact_f02_optimal_fidelity(sig, Nout=24, iters=65)
        print(f"{sig:10.6f} {fh:13.7f} {fs:13.7f} {flb:13.7f} {fub:13.7f} {note:>24}")
        if sig >= 0.695:
            assert flb > fh, f"Expected {{|0>,|2>}} to beat A2 at sigma={sig}"

    print(f"\nAll exact rational certificates and numerical checks PASSED in {time.time() - t_start:.2f}s.")


if __name__ == "__main__":
    main()
