#!/usr/bin/env python3
"""
Theorem 1 — All-loop UV power-counting bounds, Weinberg subgraph criteria,
and double-copy k_max <= 3 no-go corollary at L = 5 for PC-1687.

Verified independently via:
  - SymPy 1.14.0 exact symbolic algebra over Q
  - python-flint 0.9.0 rigorous 80-digit Arb interval arithmetic
  - mpmath 1.4.1 80-digit cross-check
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import enforce_no_optimize, write_json

enforce_no_optimize()

import flint  # noqa: E402
import mpmath as mp  # noqa: E402
import sympy as sp  # noqa: E402

flint.ctx.dps = 80
mp.mp.dps = 80


def main() -> None:
    L, D, k, E = sp.symbols("L D k E", rational=True)

    # 1. Exact cubic-graph counting: 3V = 2P + E, L = P - V + 1
    V_expr = 2 * L + E - 2
    P_expr = 3 * L + E - 3
    assert sp.simplify(3 * V_expr - (2 * P_expr + E)) == 0
    assert sp.simplify(P_expr - V_expr + 1 - L) == 0

    # Four-point specialization E = 4
    V4 = sp.simplify(V_expr.subs(E, 4))
    P4 = sp.simplify(P_expr.subs(E, 4))
    assert V4 == 2 * L + 2
    assert P4 == 3 * L + 1

    # 2. Superficial degree of divergence (after factoring st A_4^tree / stu M_4^tree)
    # SYM numerator mass dim = 2(L - 1) for L >= 1 (L=1: 0, L=2: 2, L=3: 4, L=4: 6, L=5: 8)
    # Check: [A_4^tree] = 0, [st A_4^tree] = 4, [g^{2L+2}] = 0 in D=4; in general D:
    # A_4^{(L)} ~ st A_4^tree * int (d^D l)^L N_SYM / (l^2)^P has mass dim 4 + LD + k_ext + k_loop - 2P
    # = 4 + LD + 2(L-1) - 2(3L+1) = L(D - 4) (matches [A_4^tree] = 0 in D=4!)
    omega_sym = sp.simplify(L * D + k - 2 * P4)
    omega_gr = sp.simplify(L * D + 2 * k - 2 * P4)
    assert omega_sym == L * D + k - 6 * L - 2
    assert omega_gr == L * D + 2 * k - 6 * L - 2

    # Critical dimension D_c(L) = 4 + 6/L for L >= 2 (and D_c(1) = 8)
    Dc_sym = sp.Integer(4) + sp.Rational(6, 1) / L

    # Exact parity-even bounds for omega(D_c(L)) <= 0
    k_sym_bound = sp.solve(sp.Eq(omega_sym.subs(D, Dc_sym), 0), k)[0]
    k_dc_bound = sp.solve(sp.Eq(omega_gr.subs(D, Dc_sym), 0), k)[0]
    assert sp.simplify(k_sym_bound - 2 * (L - 2)) == 0
    assert sp.simplify(k_dc_bound - (L - 2)) == 0

    # D^8 R^4 scaling line D_c = 2 + 14/L (matches L=5: 24/5, L=6: 13/3, L=7: 4)
    Dc_D8R4 = sp.Integer(2) + sp.Rational(14, 1) / L
    k_D8R4 = sp.solve(sp.Eq(omega_gr.subs(D, Dc_D8R4), 0), k)[0]
    assert sp.simplify(k_D8R4 - (2 * L - 6)) == 0

    # For L=5, verify exact mass-dim constraint and critical dimensions
    dim_N_sym = 2 * (L - 1)
    assert sp.simplify(4 + L * D + dim_N_sym - 2 * P4 - L * (D - 4)) == 0

    # 3. Exact L=1..10 ladder table with 80-dps Arb interval certificates
    max_arb_err = flint.arb(0)
    max_mp_err = mp.mpf(0)
    ladder = []
    # Known exact color-dual max loop-momentum degree through L=4 (arXiv:1004.0476, 1201.5366, 1909.01358)
    known_k_sym = {1: 0, 2: 0, 3: 1, 4: 2}
    # Literature critical dimensions for N=4 SYM (L>=1) and N=8 SUGRA (L<=5 proved; L=6,7 counterterm bounds)
    for lv in range(1, 11):
        v_i = 2 * lv + 2
        p_i = 3 * lv + 1
        d_n = 2 * (lv - 1)
        dc_q = Fraction(8, 1) if lv == 1 else Fraction(4, 1) + Fraction(6, lv)
        k_sym_max = 0 if lv == 1 else 2 * (lv - 2)
        k_dc_max = 0 if lv == 1 else lv - 2
        k_d8r4 = None if lv < 5 else 2 * lv - 6
        dc_d8r4 = None if lv < 5 else Fraction(2, 1) + Fraction(14, lv)

        # Arb & mpmath verification of D_c(L) and omega_GR at k = k_dc_max
        dc_arb = flint.arb(dc_q.numerator) / flint.arb(dc_q.denominator)
        om_gr_arb = flint.arb(lv) * dc_arb + flint.arb(2 * k_dc_max) - flint.arb(2 * p_i)
        assert abs(om_gr_arb).upper() < flint.arb("1e-77") or lv == 1
        if lv >= 2:
            err = abs(om_gr_arb).upper()
            if err > max_arb_err:
                max_arb_err = err
            dc_mp = mp.mpf(dc_q.numerator) / mp.mpf(dc_q.denominator)
            om_gr_mp = lv * dc_mp + 2 * k_dc_max - 2 * p_i
            merr = abs(om_gr_mp)
            assert merr < mp.mpf("1e-77")
            if merr > max_mp_err:
                max_mp_err = merr

        # For L=5, verify exact critical dimensions for k = 0..6
        row = {
            "L": lv,
            "V": v_i,
            "P": p_i,
            "mass_dim_N_sym": d_n,
            "Dc_SYM_exact": f"{dc_q.numerator}/{dc_q.denominator}" if dc_q.denominator != 1 else str(dc_q.numerator),
            "Dc_SYM_float": float(dc_q),
            "k_max_SYM_manifest": k_sym_max,
            "k_max_DC_manifest": k_dc_max,
            "k_max_D8R4": k_d8r4,
            "Dc_D8R4_exact": None if dc_d8r4 is None else (f"{dc_d8r4.numerator}/{dc_d8r4.denominator}" if dc_d8r4.denominator != 1 else str(dc_d8r4.numerator)),
            "known_color_dual_k_max": known_k_sym.get(lv),
            "saturates_DC_bound": (known_k_sym[lv] == k_dc_max) if lv in known_k_sym else None,
        }
        ladder.append(row)

    # 4. Detailed L = 5 separation across k_max in 0..8
    l5_table = []
    for kv in range(0, 9):
        # D_c where omega = 0
        dc_sym_k = Fraction(32 - kv, 5)
        dc_gr_k = Fraction(32 - 2 * kv, 5)
        om_sym_26_5 = 5 * Fraction(26, 5) + kv - 32
        om_gr_24_5 = 5 * Fraction(24, 5) + 2 * kv - 32
        om_gr_22_5 = 5 * Fraction(22, 5) + 2 * kv - 32
        # Arb check
        err_gr = abs(flint.arb(5) * flint.arb(24) / flint.arb(5) + flint.arb(2 * kv - 32) - flint.arb(om_gr_24_5.numerator))
        assert err_gr.upper() < flint.arb("1e-77")
        assert om_sym_26_5.denominator == 1 and om_gr_24_5.denominator == 1 and om_gr_22_5.denominator == 1
        l5_table.append({
            "k_max": kv,
            "Dc_SYM_graph": f"{dc_sym_k.numerator}/{dc_sym_k.denominator}",
            "Dc_GR_naive_dc": f"{dc_gr_k.numerator}/{dc_gr_k.denominator}",
            "omega_SYM_at_26_5": int(om_sym_26_5),
            "omega_GR_at_24_5": int(om_gr_24_5),
            "omega_GR_at_22_5": int(om_gr_22_5),
            "status_vs_1804_D24_5_pole": (
                "EXCLUDED (overall convergent at D=24/5 under Weinberg subdiagram hypothesis)"
                if om_gr_24_5 < 0
                else ("MARGINAL (log div at D=24/5 allowed; 1804.09311 ansatz level)" if om_gr_24_5 == 0 else "ALLOWED (power div at D=24/5 permitted)")
            ),
            "status_vs_SYM_D26_5": (
                "MANIFEST SYM (strictly convergent at D=26/5)" if om_sym_26_5 < 0
                else ("MARGINAL SYM (log div at D=26/5)" if om_sym_26_5 == 0 else "SPURIOUS SYM UV (worse than D=26/5)")
            ),
            "even_s_or_t_factor_compatible": (kv <= 6),
        })

    # 5. Exact Weinberg subgraph bound in D = 24/5 for a double-copied 1PI subgraph
    # with L' loops (1 <= L' <= 4) and E' external legs (E' >= 2):
    # P' = 3 L' + E' - 3, omega_GR' = (24/5) L' + 2 k' - 2(3 L' + E' - 3)
    # Strictly UV-convergent iff k' < E' - 3 + (3/5) L', i.e. k' <= floor(E' - 3 + (3/5) L' - eps)
    subgraph_bounds = []
    for lp in range(1, 5):
        for ep in range(2, 9):
            p_sub = 3 * lp + ep - 3
            if p_sub <= 0:
                continue
            # Check strict convergence omega_GR' < 0
            thresh = Fraction(ep - 3, 1) + Fraction(3 * lp, 5)
            # max integer k' strictly less than thresh
            if thresh.denominator == 1:
                k_sub_max = thresh.numerator - 1
            else:
                # floor(thresh)
                k_sub_max = thresh.numerator // thresh.denominator
            om_at_max = Fraction(24 * lp, 5) + 2 * k_sub_max - 2 * p_sub
            om_at_next = Fraction(24 * lp, 5) + 2 * (k_sub_max + 1) - 2 * p_sub
            assert om_at_max < 0 and om_at_next >= 0
            # Compare against 1-loop n-gon rule k' <= n - 4 (for L'=1, n = E' = P')
            ngon_rule = (ep - 4) if lp == 1 else None
            # Note: under 1-loop n-gon rule k' <= n - 4, for n >= 4: n - 4 <= floor(n - 3 + 3/5) = n - 3,
            # strictly weaker by 1! So 1-loop n-gon rule AUTOMATICALLY implies strict D=24/5 convergence!
            ngon_safe = (ngon_rule <= k_sub_max) if (lp == 1 and ep >= 4) else None
            if lp == 1 and ep >= 4:
                assert ngon_safe is True
            # Compare against global k_max <= 3
            global_k3_safe = (3 <= k_sub_max)
            subgraph_bounds.append({
                "L_sub": lp,
                "E_sub": ep,
                "P_sub": p_sub,
                "strict_conv_thresh_k": f"{thresh.numerator}/{thresh.denominator}",
                "k_sub_max_strict_conv_D24_5": int(k_sub_max),
                "omega_GR_at_k_sub_max": f"{om_at_max.numerator}/{om_at_max.denominator}",
                "ngon_rule_n_minus_4": ngon_rule,
                "ngon_rule_implies_conv": ngon_safe,
                "global_k3_alone_implies_conv": global_k3_safe,
            })

    # Verify exact Weinberg corollary conditions explicitly:
    # Under (a) k_max <= 3 globally, (b) 1-loop n-gon <= n-4 (n>=4, no tadpole/bubble/triangle),
    # (c) no 2L 2pt/3pt and no 3L 2pt, (d) 2L 4pt has k' <= 2, 3L 4pt has k' <= 2, 4L 4pt has k' <= 3:
    # wait: check (L', E') = (2, 4) -> thresh = 1 + 6/5 = 11/5 -> k_sub_max = 2!
    #       (L', E') = (3, 4) -> thresh = 1 + 9/5 = 14/5 -> k_sub_max = 2!
    #       (L', E') = (4, 4) -> thresh = 1 + 12/5 = 17/5 -> k_sub_max = 3!
    #       (L', E') = (4, 2) -> thresh = -1 + 12/5 = 7/5 -> k_sub_max = 1!
    #       (L', E') = (4, 3) -> thresh = 0 + 12/5 = 12/5 -> k_sub_max = 2!
    #       (L', E') = (3, 3) -> thresh = 0 + 9/5 = 9/5 -> k_sub_max = 1!
    #       (L', E') = (2, 5) -> thresh = 2 + 6/5 = 16/5 -> k_sub_max = 3!
    # Notice! Global k <= 3 alone does NOT exclude (2,4) k'=3, (3,4) k'=3, (3,3) k'=2,3,
    # (4,2) k'=2,3, (4,3) k'=3, or 1-loop triangles/bubbles/pentagons with p_5=3!
    # We MUST list the exact subdiagram hypothesis honestly and rigorously!
    uncond_by_k3 = [
        (r["L_sub"], r["E_sub"], r["k_sub_max_strict_conv_D24_5"])
        for r in subgraph_bounds
        if not r["global_k3_alone_implies_conv"]
    ]
    # Also check D = 22/5 for k_max = 4!
    # In D = 22/5, omega_GR' = (22/5) L' + 2 k' - 2(3 L' + E' - 3) < 0 <=> k' < E' - 3 + (4/5) L'
    d22_5_check = []
    for lp in range(1, 5):
        for ep in range(2, 9):
            p_sub = 3 * lp + ep - 3
            if p_sub <= 0:
                continue
            thresh = Fraction(ep - 3, 1) + Fraction(4 * lp, 5)
            k_max_22 = (thresh.numerator - 1) if thresh.denominator == 1 else (thresh.numerator // thresh.denominator)
            d22_5_check.append((lp, ep, int(k_max_22)))

    # 6. Exact symbolic verification of 4-loop master numerators N_18, N_28 from arXiv:1201.5366 Eqs. (4.20)-(4.21)
    s_s, t_s, t15, t25, t35, t16, t26, t36, t56 = sp.symbols("s t t15 t25 t35 t16 t26 t36 t56")
    u_s = -s_s - t_s
    t45 = -(t15 + t25 + t35)
    t46 = -(t16 + t26 + t36)
    N18_4l = sp.Rational(1, 4) * (
        6 * u_s**2 * t25
        + u_s * (2 * s_s * (5 * t25 + 2 * t26) - t15 * (7 * t16 + 6 * t_s))
        + t_s * (t15 * t26 - t25 * (t16 + 7 * t26))
        + s_s * (
            4 * t15 * (t_s - t26)
            + 6 * t36 * (t35 - t45)
            - t16 * (4 * t_s + 5 * t25)
            - t46 * (5 * t35 + t45)
        )
        + 2 * s_s**2 * (t_s + t26 - t35 + t36 + t56)
    )
    N28_4l = sp.Rational(1, 4) * (
        s_s * (
            2 * t15 * t_s
            + t16 * (2 * t_s - 5 * t25 + t35)
            + 5 * t35 * (t26 + t36)
            + 2 * t_s * (2 * t46 - t56)
            - 10 * u_s * t25
        )
        - 4 * s_s**2 * t25
        - 6 * u_s * (t46 * (t_s - t25 + t45) + t25 * t26)
        - t_s * (t15 * (4 * t36 + 5 * t46) + 5 * t25 * t36)
    )
    l4_checks = {}
    for nm, expr in (("N18", N18_4l), ("N28", N28_4l)):
        p_ex = sp.Poly(sp.expand(expr), s_s, t_s, t15, t25, t35, t16, t26, t36, t56)
        degs = sorted(set(sum(m) for m in p_ex.monoms()))
        ldegs = sorted(set(m[2] + m[3] + m[4] + m[5] + m[6] + m[7] + 2 * m[8] for m in p_ex.monoms()))
        d5 = sorted(set(m[2] + m[3] + m[4] + m[8] for m in p_ex.monoms()))
        d6 = sorted(set(m[5] + m[6] + m[7] + m[8] for m in p_ex.monoms()))
        assert degs == [3] and max(ldegs) == 2 and max(d5) == 1 and max(d6) == 1
        assert sp.expand(expr.subs({s_s: 0, t_s: 0})) == 0
        l4_checks[nm] = {"n_terms": len(p_ex.terms()), "total_degs": degs, "loop_degs": ldegs, "deg_l5": d5, "deg_l6": d6, "vanishes_at_st_0": True}
    # Simultaneous automorphism verification of N_28 (Eqs. (4.13)-(4.14) of arXiv:1201.5366)
    sub1 = [(s_s, t_s), (t_s, s_s), (t15, t_s - t35), (t25, -t25), (t35, s_s - t15), (t16, s_s - t36), (t26, u_s - t26), (t36, t_s - t16), (t56, u_s - t26 - t45 + t56)]
    sub2 = [(s_s, t_s), (t_s, s_s), (t15, t16), (t25, t46), (t35, t36), (t16, t15), (t26, t45), (t36, t35), (t56, t56)]
    assert sp.expand(N28_4l.subs(sub1, simultaneous=True) - N28_4l) == 0
    assert sp.expand(N28_4l.subs(sub2, simultaneous=True) - N28_4l) == 0
    l4_checks["N28_sym1_exact_zero"] = True
    l4_checks["N28_sym2_exact_zero"] = True

    # 7. Check double-copy D=24/5 no-go corollary for k_max = 3 vs k_max = 4
    result = {
        "theorem": "T1_all_loop_power_counting_and_L5_dc_nogo",
        "symbolic_identities": {
            "V_cubic": str(V_expr),
            "P_cubic": str(P_expr),
            "V_4pt": str(V4),
            "P_4pt": str(P4),
            "omega_SYM": str(omega_sym),
            "omega_GR": str(omega_gr),
            "Dc_SYM_formula": "4 + 6/L (L >= 2), 8 (L = 1)",
            "k_max_SYM_manifest_formula": str(k_sym_bound),
            "k_max_DC_manifest_formula": str(k_dc_bound),
            "k_max_D8R4_formula": str(k_D8R4),
            "sympy_exact_zero_checks_passed": True,
        },
        "precision_checks": {
            "arb_dps": 80,
            "mpmath_dps": 80,
            "max_arb_abs_err": str(max_arb_err),
            "max_mp_abs_err": mp.nstr(max_mp_err, 12),
        },
        "four_loop_master_verification_1201_5366": l4_checks,
        "ladder_L1_to_L10": ladder,
        "L5_k_max_classification": l5_table,
        "weinberg_subgraph_bounds_D24_5": subgraph_bounds,
        "weinberg_pairs_not_implied_by_global_k3_alone": uncond_by_k3,
        "d22_5_strict_conv_k_sub_max": d22_5_check,
        "nogo_statement": (
            "Assuming the nonvanishing D=24/5 five-loop four-point N=8 SUGRA UV pole "
            "proved in arXiv:1804.09311, no local cubic color-dual representation of the "
            "five-loop four-point N=4 sYM integrand (with standard massless propagators and "
            "double copy yielding N_i^2/prod p_m^2) can simultaneously satisfy global "
            "loop-momentum degree k_max <= 3 and the Weinberg subgraph bounds "
            "k'(L',E') < E' - 3 + (3/5) L' for all proper 1PI subgraphs (1 <= L' <= 4). "
            "In particular, the naive L-loop extrapolation k_max = L - 2 (saturated at "
            "L = 2, 3, 4) breaks down at L = 5. By contrast, k_max = 4 yields "
            "omega_GR(D=24/5) = 0 (permitted by the pole), and k_max = 5, 6 still satisfy "
            "the pure N=4 sYM critical-dimension bound D_c = 26/5."
        ),
    }

    out = Path(__file__).resolve().parent.parent / "data" / "results_t1.json"
    write_json(out, result)
    print(f"T1 passed: wrote {out} | max_arb_err={max_arb_err} | L5 k=3 omega_GR(24/5)=-2, k=4 omega_GR(24/5)=0")


if __name__ == "__main__":
    main()
