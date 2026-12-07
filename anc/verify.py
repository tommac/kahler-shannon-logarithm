#!/usr/bin/env python3
"""Standalone exact and numerical verification suite for:
The Kahler-Shannon phase transition for log(xy) = log x + log y:
algebraic-number rigidity and field-derivation decomposition without regularity.

Uses only the Python 3 standard library (fractions, math) so that offline container replay
runs with zero external dependencies.
"""
from fractions import Fraction
import math


def qsqrt23_mul(u, v):
    # Elements of Q(sqrt(2), sqrt(3)) on basis (1, sqrt(2), sqrt(3), sqrt(6))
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


def check_homogeneity_and_entropy():
    for lam in (Fraction(1, 3), Fraction(5, 2)):
        for x, y in ((Fraction(2, 5), Fraction(7, 3)), (Fraction(1), Fraction(4))):
            for gx, gy, gxy, glam in ((Fraction(-3, 2), Fraction(5, 4), Fraction(7, 6), Fraction(2)),):
                lhs = (lam * gxy + (x + y) * glam) - (lam * gx + x * glam) - (lam * gy + y * glam)
                rhs = lam * (gxy - gx - gy)
                assert lhs == rhs

    for p in range(-12, 13):
        u = 1.35**p
        val = (1.0 + u) * math.log(1.0 + u) - u * math.log(u)
        assert 0.0 < val <= math.log(2.0) * (1.0 + u) + 1e-15

    # Remark on Daroczy-Maksa quadratic term: f_tilde(x) = c ln x - d(x)^2 / x
    # Using d(x^2) = 2*x*d(x), the non-logarithmic part satisfies
    # (- (2*x*dx)^2 / x^2) - 2 * (- dx^2 / x) == 2 * dx^2 * (1/x - 2) over Q:
    for x in (Fraction(1, 3), Fraction(2), Fraction(7, 5)):
        for dx in (Fraction(-3, 4), Fraction(5, 2)):
            defect_quad = -((2 * x * dx) ** 2) / (x * x) - 2 * (-(dx * dx) / x)
            expected_quad = 2 * dx * dx * (Fraction(1) / x - 2)
            assert defect_quad == expected_quad
    print("[PASS] 1. Positive 1-homogeneity, binary entropy bound, and Daroczy-Maksa defect verified.")


def check_dyadic_peeling():
    max_ratio = 0.0
    for m in range(1, 10000):
        e = m.bit_length() - 1
        top = 1 << e
        m1 = m - top
        if m1 > 0:
            assert 1 <= m1 < top
            assert m + 2 * m1 <= 2 * m - 1

        cur = m
        acc = 0
        while cur > 0:
            t = 1 << (cur.bit_length() - 1)
            rem = cur - t
            if rem > 0:
                acc += cur
            cur = rem
        max_ratio = max(max_ratio, acc / m)
    assert max_ratio < 2.0
    print("[PASS] 2. Dyadic top-bit peeling bound |d(m)| < 2*K*m verified for m < 10,000.")


def check_balanced_binary_tree_and_extension():
    for m in (1, 2, 3, 4, 5):
        N = 1 << m
        # Exact coefficient check on degree-(N-1) homogeneous polynomials in (x, y) for dx and dy:
        # Coeff of x^j y^(N-1-j) dx in sum_k C(N,k) k x^(k-1) y^(N-k) dx is C(N, j+1)*(j+1) == N * C(N-1, j)
        for j in range(N):
            assert math.comb(N, j + 1) * (j + 1) == N * math.comb(N - 1, j)
            assert math.comb(N, j) * (N - j) == N * math.comb(N - 1, j)

        # Represent homogeneous degree-N polynomials in (x, y) as vector of N+1 integer coefficients [c_0, ..., c_N]
        layer = [[1 if j == k else 0 for j in range(N + 1)] for k in range(N + 1)]
        for k in range(N + 1):
            layer[k][k] = math.comb(N, k)
        tree_err = [0] * (N + 1)
        depth = 0
        while len(layer) > 1:
            assert len(layer) == (1 << (m - depth)) + 1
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
        assert depth == m + 1 and len(layer) == 1
        binom_N = [math.comb(N, k) for k in range(N + 1)]
        assert layer[0] == binom_N
        assert all((m + 1) * binom_N[k] - tree_err[k] >= 0 for k in range(N + 1))

    # Grothendieck difference extension identity over Q:
    for x1, y1, x2, y2 in ((Fraction(3, 2), Fraction(1, 5), Fraction(-2, 3), Fraction(7, 4)),):
        for dx1, dy1, dx2, dy2 in ((Fraction(5), Fraction(-2), Fraction(1, 3), Fraction(4, 7)),):
            d_pos_prod = (x1 * dx2 + x2 * dx1 + y1 * dy2 + y2 * dy1) - (
                x1 * dy2 + y2 * dx1 + y1 * dx2 + x2 * dy1
            )
            rhs_leibniz = (x1 - y1) * (dx2 - dy2) + (x2 - y2) * (dx1 - dy1)
            assert d_pos_prod == rhs_leibniz

    # Exact verification in Q(sqrt(2), sqrt(3)) of minimal polynomial T^4 - 10*T^2 + 1 at alpha = sqrt(2) + sqrt(3):
    one = (Fraction(1), Fraction(0), Fraction(0), Fraction(0))
    alpha = (Fraction(0), Fraction(1), Fraction(1), Fraction(0))
    a2 = qsqrt23_mul(alpha, alpha)
    a3 = qsqrt23_mul(a2, alpha)
    a4 = qsqrt23_mul(a2, a2)
    val_p = qsqrt23_add(qsqrt23_add(a4, a2, Fraction(-10)), one)
    val_dp = qsqrt23_add(qsqrt23_add((Fraction(0),) * 4, a3, Fraction(4)), alpha, Fraction(-20))
    assert val_p == (Fraction(0),) * 4
    assert val_dp != (Fraction(0),) * 4
    print("[PASS] 3. Balanced binary-tree contraction, Grothendieck extension, and Q-bar vanishing verified.")


def check_dilation_and_counterexamples():
    # Exact algebraic check on derivation part of n*x*(f(n*x + 1) - f(n*x)):
    # n*x * (n*dx/(n*x + 1) - n*dx/(n*x)) == - n*x*dx / (n*x + 1) -> -dx/x
    for x in (Fraction(3, 2), Fraction(2, 5)):
        for dx in (Fraction(7, 3), Fraction(-4)):
            for n in (10, 1000):
                alg_lhs = n * x * ((n * dx) / (n * x + 1) - (n * dx) / (n * x))
                assert alg_lhs == -(n * dx) / (n * x + 1)
            n_big = 10**8
            rat_part = n_big * x * ((n_big * dx) / (n_big * x + 1) - (n_big * dx) / (n_big * x))
            num_seq = float(n_big * x) * 2.5 * math.log1p(1.0 / float(n_big * x)) + float(rat_part)
            assert abs(num_seq - (2.5 - float(dx / x))) < 1e-5

    # Counterexample 1: f(x) = 1 / (x + 1)
    for xv in (0.05, 0.4, 1.0, 2.7, 19.0):
        for yv in (0.1, 0.8, 1.0, 5.3, 25.0):
            gf = (xv + yv) / (xv + yv + 1.0) - xv / (xv + 1.0) - yv / (yv + 1.0)
            assert abs(gf) < xv + yv

    # Counterexample 2: 3-adic valuation v_3 on Q^+
    def v3(n):
        k = 0
        while n % 3 == 0:
            n //= 3
            k += 1
        return k

    for k in range(2, 14):
        m_val = 3**k - 1
        assert v3(m_val) == 0 and v3(1) == 0 and v3(m_val + 1) == k

    # Counterexample 3: formal derivation d/dt on Q(t) at rational functions P(t), Q(t):
    # P(t) = (3*t^2 + 2)/(t + 5), Q(t) = (t^2 - t + 4)/(2*t + 1) -> d(P*Q)/(P*Q) == dP/P + dQ/Q over Q
    for t in (Fraction(1, 2), Fraction(3), Fraction(7, 4)):
        P = (3 * t * t + 2) / (t + 5)
        dP = (6 * t * (t + 5) - (3 * t * t + 2)) / ((t + 5) ** 2)
        Q = (t * t - t + 4) / (2 * t + 1)
        dQ = ((2 * t - 1) * (2 * t + 1) - 2 * (t * t - t + 4)) / ((2 * t + 1) ** 2)
        dPQ = P * dQ + Q * dP
        assert dPQ / (P * Q) == dP / P + dQ / Q

    # Numerical check of dense-graph approximation at (x0, y0) = (2.5, -17.3)
    x0, y0 = 2.5, -17.3
    v0 = x0 * (y0 - math.log(x0))
    q1 = Fraction(v0).limit_denominator(10**6)
    q2 = Fraction(x0 - float(q1) * math.pi).limit_denominator(10**6)
    x_approx = float(q1) * math.pi + float(q2)
    fx_approx = math.log(x_approx) + float(q1) / x_approx
    assert abs(x_approx - x0) < 1e-5
    assert abs(fx_approx - y0) < 1e-5
    print("[PASS] 4. Discrete integer-dilation observable and all 3 counterexamples verified.")


if __name__ == "__main__":
    check_homogeneity_and_entropy()
    check_dyadic_peeling()
    check_balanced_binary_tree_and_extension()
    check_dilation_and_counterexamples()
    print("ALL CHECKS PASSED.")
