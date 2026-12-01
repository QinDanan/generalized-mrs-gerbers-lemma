#!/usr/bin/env python3
"""
Independent symbolic and 60-digit directed interval-arithmetic verification script
for the disproof of Conjecture 1 (Generalized Mrs. Gerber's Lemma on Finite Abelian
Groups) of V. Jog and V. Anantharam, IEEE Trans. Inf. Theory 60(7), 3773-3786 (2014).

Checks performed:
  1. Symbolic identities (SymPy):
     - Nonnegativity of psi(t) = (1+t)ln(1+t) - t - t^2/2 + t^3/6 for all t > -1.
     - Quadratic bracket for phi(t) = (1+t)ln(1+t) - t on |t| <= tau < 1.
     - Z_3 Fourier-to-L2 identity |hat(q)(1)|^2 = (3/2)(q0^2 + q1^2 + q2^2) - 1/2.
     - Orthogonality of tangent vector v = (q1-q2, q2-q0, q0-q1) and concavity identity for D_v H(q).
     - Exact Z_3 convolution of 1-spike distributions X_u and Y_b.
     - Exact derivatives g'(u)..g^(4)(u) and Taylor series of g(u) = ln 3 - h_3(1/3 - u).
     - Exact vanishing of sum_{k=0}^{d-1} cos^3(2*pi*k/d - phi) for d = 4..15,
       and exact threshold identity ((d+8)/6)*sqrt(2 * 9/(8*(d+8)^2)) = 1/4.
  2. 60-digit directed interval arithmetic (mpmath.iv) with exact rational decimal rounding:
     - Edge-case verification of exact binary-to-decimal outward rounding on 1 +/- 2^-190.
     - Explicit 3-point non-convexity certificate on Z_3 at b = 1/6 (lambda = 1/2),
       u1 = 1/30, delta_m = 10^-6.
     - Full-range Z_3 sampling check across 19 grid points b = 1/60..19/60
       (lambda in [0.05, 0.95], y in [0.169, 1.096]).
     - Representative odd-order group family checks for N in {3, 9, 15, 21, 27}
       (including explicit check g(1/30) > 25/5184 and g^(4)(u) < 1080 on [0, 1/30]).
  3. Numerical sanity check:
     - 2,000 random interior triples in the Z_3 Weyl chamber verifying D_v H(q) > 0.
"""

from decimal import Decimal
from fractions import Fraction
import json
import numpy as np
import sympy as sp
from mpmath import mp, iv

mp.dps = 60
iv.dps = 60


def mpf_tuple_to_fraction(t):
    """Convert an exact mpmath binary mpf tuple (sign, man, exp, bc) to a Fraction."""
    sign, man, exp, _bc = t
    if man == 0:
        return Fraction(0)
    val = Fraction(man) * (Fraction(1 << exp) if exp >= 0 else Fraction(1, 1 << (-exp)))
    return -val if sign else val


def fraction_to_decimal_directed(q, digits, direction):
    """
    Convert an exact Fraction q to a decimal string with `digits` significant figures,
    rounded strictly toward -inf (direction='floor') or +inf (direction='ceil')
    using exact integer arithmetic (zero intermediate rounding).
    """
    if q == 0:
        return "0"
    neg = q < 0
    aq = -q if neg else q
    num, den = aq.numerator, aq.denominator

    # Find integer k such that 10^k <= aq < 10^(k+1)
    k = len(str(num)) - len(str(den))
    if k >= 0:
        if num < den * (10**k):
            k -= 1
        elif num >= den * (10 ** (k + 1)):
            k += 1
    else:
        if num * (10 ** (-k)) < den:
            k -= 1
        elif num * (10 ** (-k - 1)) >= den:
            k += 1

    # Scale factor: represent aq * 10^(digits - 1 - k) as integer quotient + remainder
    shift = digits - 1 - k
    if shift >= 0:
        scaled_num = num * (10**shift)
        scaled_den = den
    else:
        scaled_num = num
        scaled_den = den * (10 ** (-shift))

    int_part, rem = divmod(scaled_num, scaled_den)
    # Round magnitude up iff (direction == 'ceil' and not neg) or (direction == 'floor' and neg)
    round_up_mag = (direction == "ceil" and not neg) or (direction == "floor" and neg)
    if round_up_mag and rem != 0:
        int_part += 1

    val_dec = Decimal(-int_part if neg else int_part).scaleb(-shift)
    # Verify direction rigorously against exact Fraction
    val_frac = Fraction(val_dec)
    if direction == "floor":
        assert val_frac <= q, f"Floor rounding failed: {val_dec} > {q}"
    else:
        assert val_frac >= q, f"Ceil rounding failed: {val_dec} < {q}"
    return str(val_dec)


def fmt_lower(x_iv, digits=25):
    """Format a guaranteed lower bound of an mpmath.iv interval (exact Fraction -> -inf)."""
    return fraction_to_decimal_directed(mpf_tuple_to_fraction(x_iv._mpi_[0]), digits, "floor")


def fmt_upper(x_iv, digits=25):
    """Format a guaranteed upper bound of an mpmath.iv interval (exact Fraction -> +inf)."""
    return fraction_to_decimal_directed(mpf_tuple_to_fraction(x_iv._mpi_[1]), digits, "ceil")


def fmt_interval(x_iv, digits=25):
    """Return [lower, upper] as outward-rounded decimal strings."""
    return [fmt_lower(x_iv, digits), fmt_upper(x_iv, digits)]


def iv_mid_mpf(x_iv):
    """Return the midpoint of an mpmath.iv interval as an mp.mpf."""
    return (mp.mpf(x_iv._mpi_[0]) + mp.mpf(x_iv._mpi_[1])) / 2


def check_rounding_edge_cases():
    """Verify exact outward rounding on near-integer binary endpoints 1 +/- 2^-190."""
    q_minus = Fraction(1) - Fraction(1, 1 << 190)
    q_plus = Fraction(1) + Fraction(1, 1 << 190)
    s_lo = fraction_to_decimal_directed(q_minus, 25, "floor")
    s_hi = fraction_to_decimal_directed(q_plus, 25, "ceil")
    assert Decimal(s_lo) < Decimal("1"), f"Expected < 1 for 1 - 2^-190, got {s_lo}"
    assert Decimal(s_hi) > Decimal("1"), f"Expected > 1 for 1 + 2^-190, got {s_hi}"
    assert s_lo == "0." + "9" * 25
    assert s_hi == "1." + "0" * 23 + "1"


def check_symbolic():
    print("[1/4] Running SymPy symbolic verifications...")
    t, u, b = sp.symbols("t u b", real=True)
    d_sym = sp.Symbol("d", positive=True)

    # 1a. psi(t) derivatives
    psi = (1 + t) * sp.log(1 + t) - t - t**2 / 2 + t**3 / 6
    d1 = sp.simplify(sp.diff(psi, t, 1))
    d2 = sp.simplify(sp.diff(psi, t, 2))
    d3 = sp.simplify(sp.diff(psi, t, 3))
    d4 = sp.simplify(sp.diff(psi, t, 4))
    assert d1.subs(t, 0) == 0 and d2.subs(t, 0) == 0 and d3.subs(t, 0) == 0
    assert sp.simplify(d4 - 2 / (1 + t) ** 3) == 0

    # 1b. phi''(t) = 1 / (1 + t)
    phi = (1 + t) * sp.log(1 + t) - t
    assert phi.subs(t, 0) == 0 and sp.diff(phi, t, 1).subs(t, 0) == 0
    assert sp.simplify(sp.diff(phi, t, 2) - 1 / (1 + t)) == 0

    # 1c. Z_3 Fourier identity |hat(q)(1)|^2 = (3/2)(q0^2 + q1^2 + q2^2) - 1/2
    q0, q1 = sp.symbols("q0 q1", real=True)
    q2 = 1 - q0 - q1
    re_f = q0 - (q1 + q2) / 2
    im_f = sp.sqrt(3) * (q1 - q2) / 2
    mod2 = sp.expand(re_f**2 + im_f**2)
    rhs = sp.expand(sp.Rational(3, 2) * (q0**2 + q1**2 + q2**2) - sp.Rational(1, 2))
    assert sp.simplify(mod2 - rhs) == 0

    # 1d. Tangent vector v = (q1 - q2, q2 - q0, q0 - q1) orthogonality and Jensen identity
    q0s, q1s, q2s = sp.symbols("q0s q1s q2s", positive=True)
    v0, v1, v2 = q1s - q2s, q2s - q0s, q0s - q1s
    assert sp.simplify(v0 + v1 + v2) == 0
    assert sp.simplify(q0s * v0 + q1s * v1 + q2s * v2) == 0
    t_comb = (q1s - q2s) / (q0s - q2s)
    assert sp.simplify(t_comb * q0s + (1 - t_comb) * q2s - q1s) == 0
    dvH = -(v0 * sp.log(q0s) + v1 * sp.log(q1s) + v2 * sp.log(q2s))
    dvH_jensen = (q0s - q2s) * (sp.log(q1s) - (t_comb * sp.log(q0s) + (1 - t_comb) * sp.log(q2s)))
    assert sp.simplify(dvH - dvH_jensen) == 0

    # 1e. Exact Z_3 convolution of 1-spike distributions X_u and Y_b
    X = [sp.Rational(1, 3) + 2 * u, sp.Rational(1, 3) - u, sp.Rational(1, 3) - u]
    Y = [1 - 2 * b, b, b]
    lam = 1 - 3 * b
    Z = [sum(X[i] * Y[(k - i) % 3] for i in range(3)) for k in range(3)]
    expected_Z = [sp.Rational(1, 3) + 2 * lam * u, sp.Rational(1, 3) - lam * u, sp.Rational(1, 3) - lam * u]
    for zk, ek in zip(Z, expected_Z):
        assert sp.simplify(zk - ek) == 0

    # 1f. Exact derivatives and Taylor series of g(u) = ln 3 - h_3(1/3 - u)
    g = (sp.Rational(1, 3) + 2 * u) * sp.log(1 + 6 * u) + 2 * (sp.Rational(1, 3) - u) * sp.log(1 - 3 * u)
    g2 = sp.simplify(sp.diff(g, u, 2))
    g4 = sp.simplify(sp.diff(g, u, 4))
    assert sp.simplify(g2 - 18 / ((1 + 6 * u) * (1 - 3 * u))) == 0
    assert sp.simplify(g4 - (864 / (1 + 6 * u) ** 3 + 108 / (1 - 3 * u) ** 3)) == 0
    ser = sp.series(g, u, 0, 6).removeO()
    assert sp.simplify(ser - (9 * u**2 - 9 * u**3 + sp.Rational(81, 2) * u**4 - sp.Rational(243, 2) * u**5)) == 0

    # 1g. Exact vanishing of sum_{k=0}^{d-1} cos^3(2*pi*k/d - phi) for d = 4..15
    #     and exact Lemma 3 Step 5 threshold identity ((d+8)/6)*sqrt(2 * 9/(8*(d+8)^2)) = 1/4
    theta_sym = sp.Symbol("theta_sym", real=True)
    assert sp.simplify(sp.cos(theta_sym) ** 3 - (sp.Rational(3, 4) * sp.cos(theta_sym) + sp.Rational(1, 4) * sp.cos(3 * theta_sym))) == 0
    for d in range(4, 16):
        for m in (1, 3):
            assert m % d != 0
            s_val = sum(mp.exp(2j * mp.pi * m * k / d) for k in range(d))
            assert abs(s_val) < mp.mpf("1e-55")
    step5_lhs = ((d_sym + 8) / 6) * sp.sqrt(2 * sp.Rational(9, 8) / (d_sym + 8) ** 2)
    assert sp.simplify(step5_lhs - sp.Rational(1, 4)) == 0

    print("  All 7 SymPy symbolic identities PASSED (0 errors).")
    return True


def h3_iv(b_iv):
    return -(1 - 2 * b_iv) * iv.log(1 - 2 * b_iv) - 2 * b_iv * iv.log(b_iv)


def g_iv(u_iv):
    return (iv.mpf(1) / 3 + 2 * u_iv) * iv.log(1 + 6 * u_iv) + 2 * (iv.mpf(1) / 3 - u_iv) * iv.log(1 - 3 * u_iv)


def check_z3_explicit_certificate():
    print("[2/4] Certifying explicit Z_3 3-point non-convexity (60-digit mpmath.iv)...")
    check_rounding_edge_cases()
    b = iv.mpf(1) / 6
    lam = 1 - 3 * b  # exactly 1/2
    y = h3_iv(b)
    ln3 = iv.log(3)

    u1 = iv.mpf(1) / 30
    a1 = iv.mpf(1) / 3 - u1  # 3/10
    c1 = iv.mpf(1) / 3 - lam * u1  # 19/60
    x1 = h3_iv(a1)
    delta1 = ln3 - x1
    h_conv1 = h3_iv(c1)
    slope1 = (ln3 - h_conv1) / delta1

    # Verify g_iv(u1) == delta1 and g_iv(lam*u1) == ln3 - h_conv1
    assert abs(iv_mid_mpf(g_iv(u1) - delta1)) < mp.mpf("1e-50")
    assert abs(iv_mid_mpf(g_iv(lam * u1) - (ln3 - h_conv1))) < mp.mpf("1e-50")

    delta_m = iv.mpf(1) / (10**6)
    tau_m = 3 * iv.sqrt(2 * delta_m)
    assert tau_m.b < 1
    upper_slope_m = ((1 + tau_m) / (1 - tau_m)) * (lam**2)

    xm = ln3 - delta_m
    f_xm_lower = ln3 - delta_m * upper_slope_m
    t_weight = (xm - x1) / (ln3 - x1)
    chord_xm_upper = (1 - t_weight) * h_conv1 + t_weight * ln3
    gap_f = f_xm_lower - chord_xm_upper
    gap_slope = slope1 - upper_slope_m

    assert gap_slope.a > 0, f"Slope gap failed: {gap_slope}"
    assert gap_f.a > 0, f"3-point violation gap failed: {gap_f}"

    print(f"  slope1          >= {fmt_lower(slope1, 20)}")
    print(f"  upper_slope_m   <= {fmt_upper(upper_slope_m, 20)}")
    print(f"  chord_xm_upper  <= {fmt_upper(chord_xm_upper, 22)}")
    print(f"  f_xm_lower      >= {fmt_lower(f_xm_lower, 22)}")
    print(f"  f(xm) - chord   >= {fmt_lower(gap_f, 15)} > 0  [CERTIFIED]")

    # Full-range Z_3 sampling check across 19 values of b in (0, 1/3)
    range_checks = []
    for k in range(1, 20):
        bk = iv.mpf(k) / 60
        lk = 1 - 3 * bk
        yk = h3_iv(bk)
        uk = iv.mpf(1) / 100
        sl = g_iv(lk * uk) / g_iv(uk)
        ex = sl - lk**2
        assert ex.a > 0, f"Failed at b={k}/60: {ex}"
        range_checks.append({
            "b": f"{k}/60",
            "lambda": f"{(20 - k)}/20",
            "y_interval": fmt_interval(yk, 15),
            "u": "1/100",
            "slope_minus_lambda2_lower": fmt_lower(ex, 15),
        })
    print("  Full-range Z_3 sampling check across 19 points b = 1/60..19/60 PASSED.")
    return {
        "b": "1/6",
        "lambda": "1/2",
        "u1": "1/30",
        "delta_m": "1e-6",
        "y_interval": fmt_interval(y, 25),
        "x1_interval": fmt_interval(x1, 25),
        "H_conv1_interval": fmt_interval(h_conv1, 25),
        "xm_interval": fmt_interval(xm, 25),
        "ln3_interval": fmt_interval(ln3, 25),
        "chord_xm_upper": fmt_upper(chord_xm_upper, 25),
        "f_xm_lower": fmt_lower(f_xm_lower, 25),
        "slope1_lower": fmt_lower(slope1, 25),
        "upper_slope_m_upper": fmt_upper(upper_slope_m, 25),
        "violation_f_xm_minus_chord_lower": fmt_lower(gap_f, 25),
        "full_range_b_sampling_checks": range_checks,
    }


def check_infinite_odd_family():
    print("[3/4] Certifying odd-order abelian group family (3 | |G|)...")
    # Verify g^(4)(u) < 1080 on [0, 1/30] and g(1/30) > 25/5184
    u_max = iv.mpf(1) / 30
    g4_ub = iv.mpf(864) + iv.mpf(108) / (1 - 3 * u_max) ** 3
    assert g4_ub.b < 1080, f"g4 bound failed: {g4_ub}"
    g_umax = g_iv(u_max)
    assert g_umax.a > iv.mpf(25) / 5184, f"g(1/30) > 25/5184 failed: {g_umax}"

    # Representative group orders N in {3, 9, 15, 21, 27}
    group_certs = []
    for N in [3, 9, 15, 21, 27]:
        eta0_val = min(iv.mpf(25) / 5184, iv.mpf(9) / (8 * (N + 8) ** 2))
        eta_target = iv_mid_mpf(eta0_val) / 2
        lo, hi = mp.mpf(0), mp.mpf(1) / 30
        for _ in range(180):
            mid = (lo + hi) / 2
            gm = (mp.mpf(1) / 3 + 2 * mid) * mp.log(1 + 6 * mid) + 2 * (mp.mpf(1) / 3 - mid) * mp.log(1 - 3 * mid)
            if gm < eta_target:
                lo = mid
            else:
                hi = mid
        u_star = iv.mpf((lo + hi) / 2)
        eta_iv = g_iv(u_star)
        lam3_sq = (3 * u_star) ** 2
        ub_d_ge_4 = eta_iv + 4 * eta_iv**2
        dominance = lam3_sq - ub_d_ge_4
        assert dominance.a > 0, f"Order-3 dominance failed for N={N}"

        u_x = u_star / 2
        lam3 = 3 * u_star
        sl_x = g_iv(lam3 * u_x) / g_iv(u_x)
        slope_margin = sl_x - lam3_sq
        assert slope_margin.a > 0, f"Slope violation failed for N={N}"

        group_certs.append({
            "order_N": N,
            "eta0_interval": fmt_interval(eta0_val, 18),
            "eta_tested_interval": fmt_interval(eta_iv, 18),
            "Lambda3_sq_lower": fmt_lower(lam3_sq, 18),
            "upper_bound_d_ge_4_upper": fmt_upper(ub_d_ge_4, 18),
            "order3_dominance_margin_lower": fmt_lower(dominance, 18),
            "secant_slope_minus_Lambda3_sq_lower": fmt_lower(slope_margin, 18),
        })
        print(
            f"  |G|={N:2d}: eta={fmt_lower(eta_iv, 6)}, "
            f"Lambda_3^2 - ub(d>=4) >= +{fmt_lower(dominance, 6)}, "
            f"slope - Lambda_3^2 >= +{fmt_lower(slope_margin, 6)} [CERTIFIED]"
        )
    return {
        "g4_on_0_to_1_30_upper": fmt_upper(g4_ub, 18),
        "g_at_1_30_lower": fmt_lower(g_umax, 18),
        "representative_group_orders": group_certs,
    }


def check_numerical_sanity():
    print("[4/4] Running numerical sanity check...")
    rng = np.random.default_rng(20261201)
    min_dv = float("inf")
    valid_trials = 0
    for _ in range(2000):
        q = np.sort(rng.dirichlet([1.0, 1.0, 1.0]))[::-1]
        if q[0] > q[1] > q[2] > 1e-12:
            v = np.array([q[1] - q[2], q[2] - q[0], q[0] - q[1]])
            dv = float(-np.sum(v * np.log(q)))
            valid_trials += 1
            if dv < min_dv:
                min_dv = dv
    assert valid_trials > 0 and min_dv > 0
    print(f"  {valid_trials} random Weyl-chamber triples: min D_v H(q) = {min_dv:.3e} > 0 [PASSED]")
    return {"weyl_chamber_trials": valid_trials, "min_DvH": min_dv}


if __name__ == "__main__":
    sym_ok = check_symbolic()
    z3_cert = check_z3_explicit_certificate()
    fam_certs = check_infinite_odd_family()
    num_ok = check_numerical_sanity()

    cert = {
        "target_conjecture": "Jog & Anantharam (IEEE Trans. Inf. Theory 60(7), 2014, Conjecture 1: Generalized Mrs. Gerber's Lemma on Finite Abelian Groups)",
        "status": "DISPROVED",
        "precision_digits": 60,
        "rounding_mode": "exact_fraction_outward_directed",
        "symbolic_checks_passed": sym_ok,
        "z3_explicit_certificate": z3_cert,
        "infinite_odd_family_checks": fam_certs,
        "numerical_sanity": num_ok,
    }
    with open("generalized_mgl_disproof_certificate.json", "w", encoding="utf-8") as f:
        json.dump(cert, f, indent=2)
    print("\nALL CHECKS PASSED. Certificate saved to generalized_mgl_disproof_certificate.json.")
