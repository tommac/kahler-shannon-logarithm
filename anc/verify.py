#!/usr/bin/env python3
"""Standalone verification suite for:
Uniform subfield-cone Kahler-Shannon decomposition and algebraic-number rigidity for
log(xy) = log x + log y under bounded Gibbs defect (v3.0.0).

Uses only the Python 3 standard library (fractions, math, platform, sys) with RuntimeError
guards (immune to python -O) so offline container replay in python:3.12.7-slim runs with
zero external dependencies.
"""
from fractions import Fraction
import math
import platform
import sys


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def poly_clean(p: dict) -> dict:
    return {k: v for k, v in p.items() if v != 0}


def poly_add(p: dict, q: dict, scale: Fraction = Fraction(1)) -> dict:
    out = dict(p)
    for k, v in q.items():
        out[k] = out.get(k, Fraction(0)) + scale * v
    return poly_clean(out)


def poly_mul(p: dict, q: dict) -> dict:
    out: dict = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            out[k] = out.get(k, Fraction(0)) + v1 * v2
    return poly_clean(out)


def poly_var(n: int, idx: int) -> dict:
    e = [0] * n
    e[idx] = 1
    return {tuple(e): Fraction(1)}


def poly_const(n: int, val: Fraction) -> dict:
    if val == 0:
        return {}
    return {tuple([0] * n): Fraction(val)}


def qsqrt23_mul(u, v):
    a0, a1, a2, a3 = u
    b0, b1, b2, b3 = v
    return (
        a0 * b0 + 2 * a1 * b1 + 3 * a2 * b2 + 6 * a3 * b3,
        a0 * b1 + a1 * b0 + 3 * a2 * b3 + 3 * a3 * b2,
        a0 * b2 + 2 * a1 * b3 + a2 * b0 + 2 * a3 * b1,
        a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0,
    )


def qsqrt23_add(u, v, scale=Fraction(1)):
    return tuple(a + scale * b for a, b in zip(u, v))


def qcbrt2_mul(u, v):
    """Exact multiplication in Q(2^(1/3)) with basis (1, 2^(1/3), 2^(2/3))."""
    a0, a1, a2 = u
    b0, b1, b2 = v
    return (
        a0 * b0 + 2 * (a1 * b2 + a2 * b1),
        a0 * b1 + a1 * b0 + 2 * a2 * b2,
        a0 * b2 + a1 * b1 + a2 * b0,
    )


def qcbrt2_add(u, v, scale=Fraction(1)):
    return tuple(a + scale * b for a, b in zip(u, v))


def v3_exact(q: Fraction) -> int:
    """Exact 3-adic valuation v_3(q) on Q^+."""
    check(q > 0, f"v_3 requires q > 0, got {q}")
    num, den = q.numerator, q.denominator
    val = 0
    while num % 3 == 0:
        num //= 3
        val += 1
    while den % 3 == 0:
        den //= 3
        val -= 1
    return val


def check_symbolic_coboundary_and_second_order_lift() -> None:
    # 1a. Symbolic 1-homogeneity in Q[lam, x, y, gx, gy, gxy, glam] (7 vars):
    n7 = 7
    lam, x, y, gx, gy, gxy, glam = [poly_var(n7, i) for i in range(n7)]
    lhs_h = poly_add(
        poly_add(
            poly_add(poly_mul(lam, gxy), poly_mul(poly_add(x, y), glam)),
            poly_add(poly_mul(lam, gx), poly_mul(x, glam)),
            Fraction(-1),
        ),
        poly_add(poly_mul(lam, gy), poly_mul(y, glam)),
        Fraction(-1),
    )
    rhs_h = poly_mul(lam, poly_add(poly_add(gxy, gx, Fraction(-1)), gy, Fraction(-1)))
    check(lhs_h == rhs_h, "Symbolic 1-homogeneity failed")

    # 1b. Cleared polynomial identities for the nonlogarithmic second-order lift component
    #     h_lift(x) = d(d(x))/x - d(x)^2/x^2 in Q[x, y, dx, dy, ddx, ddy] (6 vars),
    #     after substituting d(xy) = x*dy + y*dx, d(d(xy)) = x*ddy + 2*dx*dy + y*ddx,
    #     d(x+y) = dx + dy, and d(d(x+y)) = ddx + ddy:
    n6 = 6
    x6, y6, dx6, dy6, ddx6, ddy6 = [poly_var(n6, i) for i in range(n6)]
    xy6 = poly_mul(x6, y6)
    d_xy = poly_add(poly_mul(x6, dy6), poly_mul(y6, dx6))
    dd_xy = poly_add(
        poly_add(poly_mul(x6, ddy6), poly_mul(y6, ddx6)),
        poly_mul(dx6, dy6),
        Fraction(2),
    )
    term_xy = poly_add(poly_mul(xy6, dd_xy), poly_mul(d_xy, d_xy), Fraction(-1))
    term_x = poly_mul(poly_mul(y6, y6), poly_add(poly_mul(x6, ddx6), poly_mul(dx6, dx6), Fraction(-1)))
    term_y = poly_mul(poly_mul(x6, x6), poly_add(poly_mul(y6, ddy6), poly_mul(dy6, dy6), Fraction(-1)))
    check(poly_add(poly_add(term_xy, term_x, Fraction(-1)), term_y, Fraction(-1)) == {},
          "Cleared H1 polynomial identity for d(d(x))/x - d(x)^2/x^2 failed")

    xpy6 = poly_add(x6, y6)
    dxpy6 = poly_add(dx6, dy6)
    cob_num = poly_add(
        poly_add(
            poly_mul(poly_mul(y6, xpy6), poly_mul(dx6, dx6)),
            poly_mul(poly_mul(x6, xpy6), poly_mul(dy6, dy6)),
        ),
        poly_mul(xy6, poly_mul(dxpy6, dxpy6)),
        Fraction(-1),
    )
    diff_ydx = poly_add(poly_mul(y6, dx6), poly_mul(x6, dy6), Fraction(-1))
    check(cob_num == poly_mul(diff_ydx, diff_ydx),
          "Cleared square coboundary numerator identity (y*dx - x*dy)^2 failed")

    unlifted = poly_add(
        poly_add(poly_mul(poly_mul(y6, y6), poly_mul(dx6, dx6)), poly_mul(poly_mul(x6, x6), poly_mul(dy6, dy6))),
        poly_mul(d_xy, d_xy),
        Fraction(-1),
    )
    check(unlifted == poly_add({}, poly_mul(xy6, poly_mul(dx6, dy6)), Fraction(-2)),
          "Cleared unlifted -(d(x)/x)^2 product defect failed")

    # 1c. Exact rational check of the two-derivation non-single-square counterexample:
    #     If d1(a)=1, d1(b)=0 and d2(a)=0, d2(b)=1, then at m = (a+b)/2 one has
    #     d1(m)^2 + d2(m)^2 = (1/2)^2 + (1/2)^2 = 1/2, whereas for any single derivation D
    #     with D(a)^2 = D(b)^2 = 1 (so D(a), D(b) in {-1, +1}), D((a+b)/2)^2 in {0, 1} != 1/2:
    target_mid = Fraction(1, 2) ** 2 + Fraction(1, 2) ** 2
    check(target_mid == Fraction(1, 2), "Two-derivation midpoint square sum != 1/2")
    for da in (Fraction(-1), Fraction(1)):
        for db in (Fraction(-1), Fraction(1)):
            d_mid_sq = (Fraction(1, 2) * (da + db)) ** 2
            check(d_mid_sq in (Fraction(0), Fraction(1)) and d_mid_sq != target_mid,
                  f"Single derivation unexpectedly matched two-derivation midpoint square: {d_mid_sq}")
    print("[PASS] 1. Symbolic 1-homogeneity, cleared second-order lift identities, and 2-derivation midpoint obstruction verified.")


def check_dyadic_peeling() -> None:
    # Finite check (m < 10,000, including K = 0) of the strong-induction dyadic peeling bound:
    max_ratio = Fraction(0)
    for m in range(1, 10000):
        e = m.bit_length() - 1
        top = 1 << e
        m1 = m - top
        if m1 > 0:
            check(1 <= m1 < top, f"Top-bit remainder out of range at m={m}")
            check(m + 2 * m1 <= 2 * m - 1 <= 2 * m, f"Peeling inequality failed at m={m}")
            K0 = 0
            check(K0 * (m + 2 * m1) <= 2 * K0 * m, "K = 0 non-strict peeling check failed")
        cur = m
        acc = 0
        while cur > 0:
            t = 1 << (cur.bit_length() - 1)
            rem = cur - t
            if rem > 0:
                acc += cur
            cur = rem
        r = Fraction(acc, m)
        if r > max_ratio:
            max_ratio = r
    check(max_ratio < Fraction(2), f"Peeling ratio >= 2: {max_ratio}")
    print(f"[PASS] 2. Finite dyadic peeling check (m < 10,000, including K = 0; max ratio = {float(max_ratio):.6f} < 2) verified.")


def check_binary_tree_grothendieck_and_qbar() -> None:
    # Exact polynomial-coefficient check of balanced binary-tree contraction for m = 1..6 (N = 2..64):
    for m in range(1, 7):
        N = 1 << m
        for j in range(N):
            check(math.comb(N, j + 1) * (j + 1) == N * math.comb(N - 1, j), "Binomial dx identity failed")
            check(math.comb(N, j) * (N - j) == N * math.comb(N - 1, j), "Binomial dy identity failed")
        layer = [[math.comb(N, k) if j == k else 0 for j in range(N + 1)] for k in range(N + 1)]
        tree_err = [0] * (N + 1)
        depth = 0
        while len(layer) > 1:
            check(len(layer) == (1 << (m - depth)) + 1, "Binary-tree layer length mismatch")
            depth += 1
            nxt = []
            for idx in range(0, len(layer), 2):
                if idx + 1 < len(layer):
                    s = [a + b for a, b in zip(layer[idx], layer[idx + 1])]
                    tree_err = [a + b for a, b in zip(tree_err, s)]
                    nxt.append(s)
                else:
                    nxt.append(layer[idx])
            layer = nxt
        binom_N = [math.comb(N, k) for k in range(N + 1)]
        check(depth == m + 1 and layer[0] == binom_N, "Binary-tree root sum mismatch")
        check(all((m + 1) * binom_N[k] >= tree_err[k] for k in range(N + 1)), "Binary-tree coefficient bound failed")

    # Symbolic Grothendieck difference-extension Leibniz identity in 8-variable ring Q[x1,y1,x2,y2,dx1,dy1,dx2,dy2]:
    n8 = 8
    x1, y1, x2, y2, dx1, dy1, dx2, dy2 = [poly_var(n8, i) for i in range(n8)]
    lhs_g = poly_add(
        poly_add(
            poly_add(poly_mul(x1, dx2), poly_mul(x2, dx1)),
            poly_add(poly_mul(y1, dy2), poly_mul(y2, dy1)),
        ),
        poly_add(
            poly_add(poly_mul(x1, dy2), poly_mul(y2, dx1)),
            poly_add(poly_mul(y1, dx2), poly_mul(x2, dy1)),
        ),
        Fraction(-1),
    )
    rhs_g = poly_add(
        poly_mul(poly_add(x1, y1, Fraction(-1)), poly_add(dx2, dy2, Fraction(-1))),
        poly_mul(poly_add(x2, y2, Fraction(-1)), poly_add(dx1, dy1, Fraction(-1))),
    )
    check(lhs_g == rhs_g, "Symbolic 8-variable Grothendieck Leibniz identity failed")

    # Exact minimal-polynomial separability checks P(alpha) = 0, P'(alpha) != 0
    # for two concrete algebraic elements: alpha = sqrt(2) + sqrt(3) in Q(sqrt(2), sqrt(3))
    # and beta = 1 + 2^(1/3) + 2^(2/3) (with P_0(2^(1/3)) = (2^(1/3))^3 - 2 = 0) in Q(2^(1/3)):
    one4 = (Fraction(1), Fraction(0), Fraction(0), Fraction(0))
    alpha = (Fraction(0), Fraction(1), Fraction(1), Fraction(0))
    a2 = qsqrt23_mul(alpha, alpha)
    a3 = qsqrt23_mul(a2, alpha)
    a4 = qsqrt23_mul(a2, a2)
    check(qsqrt23_add(qsqrt23_add(a4, a2, Fraction(-10)), one4) == (Fraction(0),) * 4, "P(sqrt2+sqrt3) != 0")
    check(qsqrt23_add(qsqrt23_add((Fraction(0),) * 4, a3, Fraction(4)), alpha, Fraction(-20)) != (Fraction(0),) * 4,
          "P'(sqrt2+sqrt3) == 0")

    cbrt2 = (Fraction(0), Fraction(1), Fraction(0))
    cbrt2_sq = qcbrt2_mul(cbrt2, cbrt2)
    cbrt2_cu = qcbrt2_mul(cbrt2_sq, cbrt2)
    two3 = (Fraction(2), Fraction(0), Fraction(0))
    check(qcbrt2_add(cbrt2_cu, two3, Fraction(-1)) == (Fraction(0),) * 3, "P(2^(1/3)) != 0 in Q(2^(1/3))")
    check(qcbrt2_add((Fraction(0),) * 3, cbrt2_sq, Fraction(3)) != (Fraction(0),) * 3, "P'(2^(1/3)) == 0 in Q(2^(1/3))")
    print("[PASS] 3. Binary-tree contraction (m <= 6), 8-var Grothendieck identity, and Q(sqrt2,sqrt3) & Q(2^(1/3)) examples verified.")


def check_symbolic_dilation_q_pi_examples_and_v3() -> None:
    # 4a. Symbolic dilation identity in Q[n, x, dx] (clearing (n*x)*(n*x + 1)):
    n3 = 3
    nv, xv, dxv = [poly_var(n3, i) for i in range(n3)]
    one3 = poly_const(n3, Fraction(1))
    nx = poly_mul(nv, xv)
    nxp1 = poly_add(nx, one3)
    ndx = poly_mul(nv, dxv)
    lhs_dil = poly_mul(nx, poly_add(poly_mul(ndx, nx), poly_mul(ndx, nxp1), Fraction(-1)))
    rhs_dil = poly_add({}, poly_mul(nx, ndx), Fraction(-1))
    check(lhs_dil == rhs_dil, "Symbolic dilation identity failed")

    # 4b. Cleared polynomial identity in Q[x, y] for f(x) = 1/(x + 1) (positivity uses x, y > 0 in R):
    x2, y2 = poly_var(2, 0), poly_var(2, 1)
    one2 = poly_const(2, Fraction(1))
    xpy = poly_add(x2, y2)
    xp1 = poly_add(x2, one2)
    yp1 = poly_add(y2, one2)
    xpyp1 = poly_add(xpy, one2)
    num_gf = poly_add(
        poly_add(
            poly_mul(xpy, poly_mul(xp1, yp1)),
            poly_mul(x2, poly_mul(yp1, xpyp1)),
            Fraction(-1),
        ),
        poly_mul(y2, poly_mul(xp1, xpyp1)),
        Fraction(-1),
    )
    exp_num_gf = poly_add({}, poly_mul(poly_mul(x2, y2), poly_add(xpy, poly_const(2, Fraction(2)))), Fraction(-1))
    check(num_gf == exp_num_gf, "Symbolic coboundary formula for f(x) = 1/(x+1) failed")
    denom_full = poly_mul(xp1, poly_mul(yp1, xpyp1))
    margin_poly = poly_add(poly_mul(xpy, denom_full), exp_num_gf)
    check(len(margin_poly) > 0 and all(v > 0 for v in margin_poly.values()),
          "Cleared margin polynomial positivity check for f(x)=1/(x+1) failed")

    # 4c. Exact rational-function derivation checks on two concrete elements u(pi), v(pi) and a rational
    #     constant 7/3 in Q(pi) ~= Q(T) under d/dT:
    def u_der(p: list) -> list:
        return [i * p[i] for i in range(1, len(p))] or [Fraction(0)]

    def u_mul(a: list, b: list) -> list:
        out = [Fraction(0)] * (len(a) + len(b) - 1)
        for i, ca in enumerate(a):
            for j, cb in enumerate(b):
                out[i + j] += ca * cb
        return out

    def u_add(a: list, b: list, s: Fraction = Fraction(1)) -> list:
        m = max(len(a), len(b))
        out = [(a[i] if i < len(a) else Fraction(0)) + s * (b[i] if i < len(b) else Fraction(0)) for i in range(m)]
        while len(out) > 1 and out[-1] == 0:
            out.pop()
        return out

    def rat_eq(r1, r2) -> bool:
        return u_add(u_mul(r1[0], r2[1]), u_mul(r2[0], r1[1]), Fraction(-1)) == [Fraction(0)]

    def rat_d(r):
        p, q = r
        return (u_add(u_mul(u_der(p), q), u_mul(p, u_der(q)), Fraction(-1)), u_mul(q, q))

    def rat_mul(r1, r2):
        return (u_mul(r1[0], r2[0]), u_mul(r1[1], r2[1]))

    def rat_add(r1, r2):
        return (u_add(u_mul(r1[0], r2[1]), u_mul(r2[0], r1[1])), u_mul(r1[1], r2[1]))

    inv = lambda r: (r[1], r[0])

    u_pi = ([Fraction(2), Fraction(0), Fraction(3)], [Fraction(5), Fraction(1)])
    v_pi = ([Fraction(4), Fraction(1), Fraction(1)], [Fraction(1), Fraction(2)])
    q_const = ([Fraction(7, 3)], [Fraction(1)])
    check(rat_eq(rat_d(q_const), ([Fraction(0)], [Fraction(1)])), "d(7/3) != 0 on Q(T)")
    check(rat_eq(rat_d(rat_add(u_pi, v_pi)), rat_add(rat_d(u_pi), rat_d(v_pi))), "d(u+v) != du+dv on sample pair")
    leib_rhs = rat_add(rat_mul(u_pi, rat_d(v_pi)), rat_mul(v_pi, rat_d(u_pi)))
    check(rat_eq(rat_d(rat_mul(u_pi, v_pi)), leib_rhs), "d(u*v) != u*dv + v*du on sample pair")
    uv_pi = rat_mul(u_pi, v_pi)
    check(rat_eq(rat_mul(rat_d(uv_pi), inv(uv_pi)),
                 rat_add(rat_mul(rat_d(u_pi), inv(u_pi)), rat_mul(rat_d(v_pi), inv(v_pi)))),
          "d(uv)/(uv) != du/u + dv/v on sample pair")

    # 4d. Exact 3-adic valuation v_3 checks on Q^+: multiplicative additivity, normalized Gibbs defect
    #     G_{v_3}(3^k - 1, 1) / 3^k == k, and dilation subsequence (3^k - 1)*(v_3(3^k) - v_3(3^k - 1)) == (3^k - 1)*k
    #     for k = 1..14:
    check(v3_exact(Fraction(2)) == 0 and v3_exact(Fraction(3)) == 1, "v_3(2) or v_3(3) mismatch")
    for a_test, b_test in ((Fraction(18, 5), Fraction(15, 4)), (Fraction(27, 7), Fraction(14, 9))):
        check(v3_exact(a_test * b_test) == v3_exact(a_test) + v3_exact(b_test), "v_3 multiplicative check failed")
    for k in range(1, 15):
        x_k = Fraction((3 ** k) - 1)
        y_k = Fraction(1)
        s_k = x_k + y_k  # 3^k
        gibbs_v3 = s_k * v3_exact(s_k) - x_k * v3_exact(x_k) - y_k * v3_exact(y_k)
        defect_ratio = gibbs_v3 / s_k
        dil_subseq = int(x_k) * (v3_exact(s_k) - v3_exact(x_k))
        check(defect_ratio == Fraction(k), f"v_3 normalized defect ratio {defect_ratio} != {k} at k={k}")
        check(dil_subseq == ((3 ** k) - 1) * k, f"v_3 dilation subsequence {dil_subseq} != {(3**k - 1)*k} at k={k}")
    print("[PASS] 4. Symbolic dilation, cleared Q[x,y] margin for 1/(x+1), sample Q(pi) rational checks, and exact v_3 defects verified.")


if __name__ == "__main__":
    print(f"Environment: Python {sys.version.split()[0]} on {platform.platform()}")
    check_symbolic_coboundary_and_second_order_lift()
    check_dyadic_peeling()
    check_binary_tree_grothendieck_and_qbar()
    check_symbolic_dilation_q_pi_examples_and_v3()
    print("ALL CHECKS PASSED.")
