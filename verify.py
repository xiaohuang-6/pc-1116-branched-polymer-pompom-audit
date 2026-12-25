#!/usr/bin/env python3
"""Independent pure-stdlib verifier for PC-001116 Pom-Pom / XPP audit & repair.

Usage:
  PYTHONDONTWRITEBYTECODE=1 python3 verify.py
  PYTHONDONTWRITEBYTECODE=1 python3 verify.py --tamper-test
"""

import copy
import gzip
import hashlib
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
SUB = os.path.join(ROOT, "submission")


def load_json(rel):
    p = os.path.join(SUB, rel)
    if rel.endswith(".gz"):
        with gzip.open(p, "rt", encoding="utf-8") as f:
            return json.load(f)
    with open(p, "r", encoding="utf-8") as f:
        return json.load(f)


def file_sha256(rel):
    h = hashlib.sha256()
    with open(os.path.join(SUB, rel), "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def exact_direct_ss(q, rate, arm, back, ext):
    wi = rate * back
    if ext == 0:
        lo, hi = 0.0, max(1.0, wi / 3.0)
        for _ in range(140):
            m = 0.5 * (lo + hi)
            if m * (1.0 + 2.0 * wi * m) ** 2 < wi / 3.0:
                lo = m
            else:
                hi = m
        sxy = 0.5 * (lo + hi)
        c = rate * sxy
        lam = 1.0 / (1.0 - arm * c) if arm * c < 1.0 else q
        lam = min(max(lam, 1.0), q)
        return 3.0 * lam * lam * sxy, lam
    a = 3.0 * wi
    b = -(3.0 * wi - 1.0)
    cc = -1.0 / 3.0
    sxx = (-b + math.sqrt(b * b - 4.0 * a * cc)) / (2.0 * a)
    syy = 0.5 * (1.0 - sxx)
    c = rate * (1.5 * sxx - 0.5)
    lam = 1.0 / (1.0 - arm * c) if arm * c < 1.0 else q
    lam = min(max(lam, 1.0), q)
    return 3.0 * lam * lam * (sxx - syy), lam


def exact_ml98_dpompom_ss(model, q, rate, arm, back, ext):
    """Independent closed-form steady state for ML98 and D-Pom-Pom."""
    wi = rate * back
    if ext == 0:
        tr = 3.0 + 2.0 * wi * wi
        sxy = wi / tr
        sdiff = None
        c = rate * sxy
    else:
        if wi >= 0.5:
            sxx, syy, c = 1.0, 0.0, rate
        else:
            axx = 1.0 / (1.0 - 2.0 * wi)
            ayy = 1.0 / (1.0 + wi)
            tr = axx + 2.0 * ayy
            sxx, syy = axx / tr, ayy / tr
            c = rate * (1.5 * sxx - 0.5)
        sdiff = sxx - syy
    if model == "ml98":
        lam = 1.0 / (1.0 - arm * c) if arm * c < 1.0 else q
        lam = min(max(lam, 1.0), q)
    else:
        nu = 2.0 / q
        def fn(L):
            return ((L - 1.0) / arm) * math.exp(min(40.0, nu * (L - 1.0))) - L * c
        lo, hi = 1.0, 2.0
        while fn(hi) < 0.0 and hi < 1e6:
            hi *= 2.0
        for _ in range(140):
            m = 0.5 * (lo + hi)
            if fn(m) < 0.0:
                lo = m
            else:
                hi = m
        lam = 0.5 * (lo + hi)
    sig = 3.0 * lam * lam * (sxy if ext == 0 else sdiff)
    return sig, lam


def indep_cap_jump(model, wi_b=30.0, wi_s=3.0, q=4.0):
    """Independent Python RK4 cap-crossing locator for direct_hard / ml98."""
    def rhs(y):
        if model == "direct_hard":
            xx, yy, lam = y
            c = 1.5 * xx - 0.5
            return (
                2.0 * xx - 2.0 * c * xx + (1.0 / 3.0 - xx) / wi_b,
                -yy - 2.0 * c * yy + (1.0 / 3.0 - yy) / wi_b,
                lam * c - (lam - 1.0) / wi_s,
            )
        xx, yy, lam, r = y
        c = 1.5 * xx - 0.5
        rel = r / wi_b
        return (
            2.0 * xx - 2.0 * c * xx + (1.0 / 3.0 - xx) * rel,
            -yy - 2.0 * c * yy + (1.0 / 3.0 - yy) * rel,
            lam * c - (lam - 1.0) / wi_s,
            -r * (2.0 * c - (1.0 - r) / wi_b),
        )

    def rk4(y, h):
        k1 = rhs(y)
        k2 = rhs([y[i] + 0.5 * h * k1[i] for i in range(len(y))])
        k3 = rhs([y[i] + 0.5 * h * k2[i] for i in range(len(y))])
        k4 = rhs([y[i] + h * k3[i] for i in range(len(y))])
        return [y[i] + (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) for i in range(len(y))]

    y = [1.0 / 3.0, 1.0 / 3.0, 1.0] if model == "direct_hard" else [1.0 / 3.0, 1.0 / 3.0, 1.0, 1.0]
    eps = 0.0
    h = 2e-3
    while eps < 6.0:
        yn = rk4(y, h)
        if yn[2] >= q:
            if h > 1e-11:
                h *= 0.25
                continue
            xx, yy = y[0], y[1]
            c = 1.5 * xx - 0.5
            dlam = q * c - (q - 1.0) / wi_s
            sdiff = xx - yy
            sig_cap = 3.0 * q * q * sdiff
            jump = -6.0 * q * sdiff * dlam
            return eps, dlam, sig_cap, jump
        y = yn
        eps += h
    raise RuntimeError(f"cap not reached for {model}")


def verify_all(suite, audit, orig, summary, cpp_text, orig_cpp, raw_shards, manifest):
    errors = []

    def check(cond, msg):
        if not cond:
            errors.append(msg)

    # 1. Source sanity checks on solve_fixed.cpp & verbatim original solve.cpp
    check("integrate_dopri5_6" in cpp_text, "missing DOPRI5 integrator")
    check("min_eig_sym3" in cpp_text, "missing SPD eigenvalue check")
    check("xx - 0.5 * (yy + zz)" in cpp_text, "missing explicit K:S contraction")
    check("unbounded_stretch_WiR>=1" in cpp_text, "missing Rolie-Poly unbounded stretch guard")
    check("exact_cap_slope_jump" in cpp_text, "missing exact cap slope jump helper")
    check("exact_ml98_dpompom_ss" in cpp_text, "missing exact ML98/DPomPom steady-state helper")
    check("setprecision(15)" in cpp_text, "missing 15-digit JSON output")

    check("string tube(int idx)" in orig_cpp, "original solve.cpp missing tube()")
    check("stop=small?.1:12/rate;" in orig_cpp, "original solve.cpp missing stop=12/rate")
    check("dt=min(.01/rate,.015*arm);" in orig_cpp, "original solve.cpp missing Euler dt rule")
    check("stretch=clamp(stretch+dt*(stretch*c-(stretch-1)/arm),1.,double(arms));" in orig_cpp,
          "original solve.cpp missing hard stretch clamp")
    tube_block = orig_cpp.split("string tube(int idx)", 1)[1].split("string cluster(int idx)", 1)[0]
    check("setprecision" not in tube_block, "original tube() unexpectedly has setprecision")

    # 2. Analytic ML98 transient accuracy (shear & extension)
    ml_rows = suite["analytic_ml98_transient"]
    check(len(ml_rows) == 6, f"expected 6 ML98 analytic cases, got {len(ml_rows)}")
    max_ml_err = max(r["max_abs_S_err"] for r in ml_rows)
    max_ml_tr = max(r["max_tr_err"] for r in ml_rows)
    min_ml_eig = min(r["min_eig_S"] for r in ml_rows)
    check(max_ml_err < 1e-11, f"ML98 analytic error too large: {max_ml_err}")
    check(max_ml_tr < 1e-14, f"ML98 trace error too large: {max_ml_tr}")
    check(min_ml_eig >= 0.0, f"ML98 negative eigenvalue: {min_ml_eig}")

    # 3. Euler O(dt) convergence study on sh1 rep 198
    ec = suite["euler_convergence_sh1_r198"]
    check(len(ec) == 5, f"expected 5 Euler refinement levels, got {len(ec)}")
    slopes = [
        math.log(ec[i - 1]["max_rel_yy"] / ec[i]["max_rel_yy"]) / math.log(2.0)
        for i in range(1, len(ec))
    ]
    check(ec[0]["max_rel_yy"] > 0.14, f"expected >14% initial Euler yy lag, got {ec[0]['max_rel_yy']}")
    check(all(0.90 <= s <= 1.10 for s in slopes), f"Euler slope out of [0.9,1.1]: {slopes}")
    check(ec[-1]["max_rel_yy"] < ec[0]["max_rel_yy"] / 14.0, "Euler error did not halve cleanly")

    # 4. Linear viscoelastic limits (Wi_b = 1e-3) + finite-rate N2/N1 check
    lin = suite["linear_limits"]
    check(len(lin) == 7, f"expected 7 linear-limit entries, got {len(lin)}")
    for r in lin:
        check(r["ok"], f"linear limit failed for {r['model']}")
        check(abs(r["eta0"] - 1.0) < 1e-4, f"eta0 != 1 for {r['model']}: {r['eta0']}")
        check(abs(r["Trouton"] - 3.0) < 1e-2, f"Trouton != 3 for {r['model']}: {r['Trouton']}")
        check(abs(r["N1_over_Wi2"] - 2.0) < 1e-3, f"N1/Wi^2 != 2 for {r['model']}: {r['N1_over_Wi2']}")
        if r["model"] == "xpp":
            expected_n21 = -0.5 * r["alpha"]
            check(abs(r["N2_over_N1"] - expected_n21) < 1e-4,
                  f"XPP low-rate N2/N1 mismatch at alpha={r['alpha']}: {r['N2_over_N1']} vs {expected_n21}")
        else:
            check(abs(r["N2_over_N1"]) < 1e-12, f"unexpected nonzero N2/N1 for {r['model']}")
    xpp15_wi30 = next(r for r in suite["flow_curves"]["xpp_a015"] if abs(r["Wi_b"] - 30.0) < 1e-12)
    check(abs(xpp15_wi30["N2_over_N1"] - (-0.00164329029291898)) < 1e-6,
          f"unexpected XPP alpha=0.15 Wi_b=30 N2/N1: {xpp15_wi30['N2_over_N1']}")

    # 5. Trace-perturbation damping verification (corrected sign check)
    ti = {r["form"]: r for r in suite["trace_instability"]}
    check(set(ti.keys()) == {"exact_K:S", "1.5xx-0.5"}, "missing trace test forms")
    check(ti["exact_K:S"]["amp_factor"] < 0.2, "exact K:S failed to damp trace perturbation")
    check(ti["1.5xx-0.5"]["amp_factor"] < ti["exact_K:S"]["amp_factor"],
          "expected 1.5xx-0.5 to damp trace perturbation more strongly than exact K:S")

    # 6. Convergent exact hard-cap slope jump & FD grid-refinement diagnostic (Wi_b=30, q=4, tau_b/tau_s=10)
    cj = suite["cap_slope_jump_Wi30"]
    for mod in ("direct_hard", "ml98"):
        row = cj[mod]
        check(row["hard_cap"] and row["hit_cap"], f"{mod} did not hit cap at Wi_b=30")
        eps_i, dlam_i, sig_cap_i, jump_i = indep_cap_jump(mod, 30.0, 3.0, 4.0)
        check(abs(row["eps_cap"] - eps_i) < 1e-5, f"{mod} eps_cap mismatch: {row['eps_cap']} vs {eps_i}")
        check(abs(row["dlam_deps_left"] - dlam_i) < 1e-5, f"{mod} dlam_deps_left mismatch")
        check(abs(row["sig_cap"] - sig_cap_i) < 1e-4, f"{mod} sig_cap mismatch")
        check(abs(row["delta_dsig_deps"] - jump_i) < 1e-3, f"{mod} delta_dsig_deps mismatch")
        check(abs(row["abs_jump_over_sig_cap"] - (2.0 / 4.0) * row["dlam_deps_left"]) < 1e-10,
              f"{mod} abs_jump_over_sig_cap formula mismatch")
        check(abs(row["abs_delta_detaE_deps"] - abs(row["delta_dsig_deps"]) / 30.0) < 1e-10,
              f"{mod} abs_delta_detaE_deps formula mismatch")
        check(1.4 < row["abs_jump_over_sig_max"] < 1.6, f"{mod} unexpected jump/sig_max: {row['abs_jump_over_sig_max']}")

    for mod in ("dpompom", "xpp_a015"):
        row = cj[mod]
        check(not row["hard_cap"] and not row["hit_cap"], f"{mod} unexpectedly flagged hard_cap")
        check(row["exact_slope_jump"] == 0 and row["smooth_C_inf"], f"{mod} not marked smooth zero jump")
        check(not row["exp_clamp_active"] and row["max_exp_arg"] < 10.0,
              f"{mod} overflow clamp active or large exp_arg: {row['max_exp_arg']}")

    fd = suite["fd_refinement_Wi30"]
    check([r["n_pts"] for r in fd] == [60, 240, 960, 1920], "unexpected fd_refinement grids")
    # Smooth models decay as O(1/N) -> ratios ~4, ~4, ~2 when N goes 60->240->960->1920
    for mod in ("dpompom", "xpp_a015"):
        r1 = fd[0][mod] / fd[1][mod]
        r2 = fd[1][mod] / fd[2][mod]
        r3 = fd[2][mod] / fd[3][mod]
        check(3.8 < r1 < 4.2 and 3.8 < r2 < 4.2 and 1.9 < r3 < 2.1,
              f"{mod} FD refinement did not scale as O(1/N): {r1:.3f}, {r2:.3f}, {r3:.3f}")
    ratios = [r["ratio_dh_over_dpompom"] for r in fd]
    check(all(ratios[i] < ratios[i + 1] for i in range(len(ratios) - 1)),
          f"FD ratio failed to diverge monotonically: {ratios}")

    # Cross-check archive_cap_jump_stats against archive_summary.json
    acj = suite["archive_cap_jump_stats"]
    for mod in ("direct_hard", "ml98"):
        check(acj[mod]["n_ext_cap_hits"] == summary["models"][mod]["n_ext_cap_hits"],
              f"{mod} cap hit count mismatch")
        check(abs(acj[mod]["median_abs_jump_over_sig_max"] -
                  summary["models"][mod]["median_abs_cap_jump_over_sig_max"]) < 1e-12,
              f"{mod} median cap jump summary mismatch")
        check(0.0 < acj[mod]["max_abs_jump_over_sig_cap"] < 2.0,
              f"{mod} cap jump/sig_cap exceeded theoretical bound 2")
    for mod in ("dpompom", "xpp"):
        check(acj[mod]["exact_slope_jump"] == 0 and summary["models"][mod]["exact_slope_jump"] == 0,
              f"{mod} missing zero slope jump in summary")

    # 7. Milner-McLeish (1997) dynamic-dilution barrier check
    for r in suite["dilution_tau_a_ablation"]:
        z = r["Z_a"]
        exp_a1 = math.exp((15.0 / (4.0 * 2.0 * 3.0)) * z)
        exp_a43 = math.exp((15.0 / (4.0 * (7.0 / 3.0) * (10.0 / 3.0))) * z)
        check(abs(r["tau_a_alpha1"] - exp_a1) / exp_a1 < 1e-12, f"alpha=1 tau_a mismatch at Z={z}")
        check(abs(r["tau_a_alpha43"] - exp_a43) / exp_a43 < 1e-12, f"alpha=4/3 tau_a mismatch at Z={z}")
        check(abs(r["ratio_a1_over_a43"] - exp_a1 / exp_a43) < 1e-12, f"ratio mismatch at Z={z}")

    # 8. Rolie-Poly linear benchmark: monotonic shear & unbounded stretch at Wi_R >= 1
    rp = suite["flow_curves"]["roliepoly_ccr1"]
    check(all(r["ok_sh"] for r in rp), "Rolie-Poly shear failed")
    check(all(rp[i + 1]["sig_sh"] >= rp[i]["sig_sh"] for i in range(len(rp) - 1)),
          "Rolie-Poly (beta=1) shear curve not monotonic")
    unb = [r for r in rp if not r["ok_ex"] and r["err_ex"] == "unbounded_stretch_WiR>=1"]
    check(len(unb) == 3, f"expected 3 unbounded Rolie-Poly extension points (Wi_R>=1), got {len(unb)}")

    # 9. Illustrative 6-mode hierarchical XPP spectrum
    mm = suite["multimode_xpp"]
    curve = mm["curve"]
    check(mm["n_modes"] == 6, "expected 6 modes in multimode_xpp")
    check(all(r["ok"] for r in curve), "multimode XPP had failed points")
    check(all(curve[i + 1]["sig_sh"] > curve[i]["sig_sh"] for i in range(len(curve) - 1)),
          "multimode XPP shear stress not strictly monotonic")
    check(all(r["N2_over_N1"] < 0.0 for r in curve), "multimode XPP N2/N1 not negative")
    eta_ex_vals = [r["eta_ex"] for r in curve]
    check(max(eta_ex_vals[5:9]) > 1.5 * min(eta_ex_vals[3:6]),
          "multimode XPP missing extensional strain-hardening hump")
    check(curve[0]["eta_sh"] / curve[-1]["eta_sh"] > 500.0, "multimode XPP insufficient shear thinning")

    # 10. Full 1024-case archive audit & independent exact SS re-derivation (direct_hard, ml98, dpompom)
    cases = audit["cases"]
    reps = orig["replicas"]
    check(len(cases) == 1024 and len(reps) == 1024, "archive case count != 1024")
    rep_map = {(r["sh"], r["idx"]): r for r in reps}
    n_sh1 = n_sh10 = n_sh100 = n_ex1 = n_neg_zz_6dig = n_tr_6dig = 0
    max_exact_err = 0.0
    max_ml98_sh_err = 0.0
    max_ml98_ex_err = 0.0
    max_dp_sh_err = 0.0
    max_dp_ex_err = 0.0
    sh1_r84_ml98_sig = None
    sh1_r84_ml98_ex = None
    ml98_dh_sh_diffs = []
    dp_dh_sh_diffs = []
    worst_sh_err = 0.0
    worst_ex_err = 0.0
    for c in cases:
        r = rep_map[(c["sh"], c["idx"])]
        n_neg_zz_6dig += r["n_neg_zz"]
        n_tr_6dig += r["n_ext_tr_gt_1e6"]
        check(abs(c["arms"] - r["arms"]) == 0, "arms mismatch")
        check(abs(c["rate"] - r["rate"]) / r["rate"] < 1e-5, "rate mismatch")
        for mod in ("direct_hard", "ml98", "dpompom", "xpp"):
            for ext in (0, 1):
                b = c["models"][mod][ext]
                check(b["ok12"] and b["okss"], f"{mod} failed at sh={c['sh']} idx={c['idx']} ext={ext}")
                check(b["max_tr_err"] < 1e-13, f"{mod} trace error >1e-13: {b['max_tr_err']}")
                check(b["min_eig_S"] >= -1e-12, f"{mod} negative eigenvalue: {b['min_eig_S']}")
                check(b["resid_ss"] < 1e-5, f"{mod} SS residual too large: {b['resid_ss']}")
        for ext in (0, 1):
            ex_sig, _ = exact_direct_ss(float(c["arms"]), c["rate"], c["arm"], c["back"], ext)
            dh = c["models"]["direct_hard"][ext]
            max_exact_err = max(max_exact_err, abs(dh["sig_ss"] - ex_sig) / ex_sig)
            ex_ml, _ = exact_ml98_dpompom_ss("ml98", float(c["arms"]), c["rate"], c["arm"], c["back"], ext)
            ex_dp, _ = exact_ml98_dpompom_ss("dpompom", float(c["arms"]), c["rate"], c["arm"], c["back"], ext)
            ml_b = c["models"]["ml98"][ext]
            dp_b = c["models"]["dpompom"][ext]
            e_ml = abs(ml_b["sig_ss"] - ex_ml) / ex_ml
            e_dp = abs(dp_b["sig_ss"] - ex_dp) / ex_dp
            if ext == 0:
                max_ml98_sh_err = max(max_ml98_sh_err, e_ml)
                max_dp_sh_err = max(max_dp_sh_err, e_dp)
                ml98_dh_sh_diffs.append(abs(ml_b["sig_ss"] - dh["sig_ss"]) / dh["sig_ss"])
                dp_dh_sh_diffs.append(abs(dp_b["sig_ss"] - dh["sig_ss"]) / dh["sig_ss"])
                if c["sh"] == 1 and c["idx"] == 84:
                    sh1_r84_ml98_sig = ml_b["sig_ss"]
                    sh1_r84_ml98_ex = ex_ml
            else:
                max_ml98_ex_err = max(max_ml98_ex_err, e_ml)
                max_dp_ex_err = max(max_dp_ex_err, e_dp)
            arch_sig = r["sh_end"][1] if ext == 0 else r["ex_end"][1]
            e = abs(arch_sig - ex_sig) / ex_sig
            if ext == 0:
                if e > 0.01:
                    n_sh1 += 1
                if e > 0.10:
                    n_sh10 += 1
                if e > 1.00:
                    n_sh100 += 1
                worst_sh_err = max(worst_sh_err, e)
            else:
                if e > 0.01:
                    n_ex1 += 1
                worst_ex_err = max(worst_ex_err, e)

    check(max_exact_err < 1e-4, f"direct_hard RK45 vs exact SS error: {max_exact_err}")
    check(max_ml98_sh_err < 1e-5, f"ml98 RK45 shear vs closed form error: {max_ml98_sh_err}")
    check(max_ml98_ex_err < 1e-5, f"ml98 RK45 ext vs closed form error: {max_ml98_ex_err}")
    check(max_dp_sh_err < 1e-5, f"dpompom RK45 shear vs closed form error: {max_dp_sh_err}")
    check(max_dp_ex_err < 1e-5, f"dpompom RK45 ext vs closed form error: {max_dp_ex_err}")
    check(sh1_r84_ml98_sig is not None and abs(sh1_r84_ml98_sig - sh1_r84_ml98_ex) / sh1_r84_ml98_ex < 1e-6,
          f"sh1 r84 ml98 shear mismatch: {sh1_r84_ml98_sig} vs {sh1_r84_ml98_ex}")
    ml98_dh_sh_diffs.sort()
    dp_dh_sh_diffs.sort()
    ml98_sh_med = 0.5 * (ml98_dh_sh_diffs[511] + ml98_dh_sh_diffs[512])
    dp_sh_med = 0.5 * (dp_dh_sh_diffs[511] + dp_dh_sh_diffs[512])
    check(abs(ml98_sh_med - 0.922422) < 0.002, f"ml98 vs direct_hard shear median mismatch: {ml98_sh_med}")
    check(abs(dp_sh_med - 0.922422) < 0.002, f"dpompom vs direct_hard shear median mismatch: {dp_sh_med}")

    # Verify ML98 and D-Pom-Pom flow_curves (shear & ext) against closed form, plus crosscheck table
    max_fc_ml_dp_err = 0.0
    for mod in ("ml98", "dpompom"):
        fc_rows = suite["flow_curves"][mod]
        check(len(fc_rows) == 13, f"expected 13 {mod} flow_curve points, got {len(fc_rows)}")
        for row in fc_rows:
            wi = row["Wi_b"]
            ex_sh, _ = exact_ml98_dpompom_ss(mod, 4.0, wi, 0.1, 1.0, 0)
            ex_ex, _ = exact_ml98_dpompom_ss(mod, 4.0, wi, 0.1, 1.0, 1)
            err_sh = abs(row["sig_sh"] - ex_sh) / ex_sh
            err_ex = abs(row["sig_ex"] - ex_ex) / ex_ex
            max_fc_ml_dp_err = max(max_fc_ml_dp_err, err_sh, err_ex)
            check(err_sh < 1e-5, f"{mod} flow_curve shear error at Wi={wi}: {err_sh}")
            check(err_ex < 1e-5, f"{mod} flow_curve ext error at Wi={wi}: {err_ex}")
    sc_rows = suite["ml98_dpompom_shear_ss_crosscheck"]
    check(len(sc_rows) == 16, f"expected 16 ml98_dpompom_shear_ss_crosscheck entries, got {len(sc_rows)}")
    for row in sc_rows:
        check(row["ok"] and row["rel_err"] < 1e-8,
              f"crosscheck failed for {row['case']} {row['model']}: ok={row['ok']} rel={row['rel_err']}")

    check(n_neg_zz_6dig == 133, f"expected 133 archive 6-digit neg_zz points, got {n_neg_zz_6dig}")
    check(n_tr_6dig == 7587, f"expected 7587 archive 6-digit trace points, got {n_tr_6dig}")
    check(n_sh1 == 555 and n_sh10 == 465 and n_sh100 == 272,
          f"unexpected shear SS counts: {n_sh1}, {n_sh10}, {n_sh100}")
    check(n_ex1 == 8, f"expected 8 ext SS>1% cases, got {n_ex1}")

    # 11. Direct verification against the 4 bundled verbatim raw data shards
    check(len(raw_shards) == 4, f"expected 4 raw shards, got {len(raw_shards)}")
    raw_neg_zz = 0
    raw_ext_tr = 0
    raw_neg_detail = {}
    raw_tr_per_sh = []
    raw_min_zz = 1.0
    raw_end_mismatch = 0
    for sh, sd in enumerate(raw_shards):
        check(sd["pc"] == 1116 and sd["shard"] == sh and len(sd["replicas"]) == 256,
              f"raw shard {sh} header/count mismatch")
        sh_tr = 0
        for idx, rep in enumerate(sd["replicas"]):
            expected_seed = 1116 * 1000000000 + sh * 1000000 + idx
            if rep["seed"] != expected_seed:
                errors.append(f"raw shard {sh} rep {idx} seed mismatch")
            b_sh, b_ex = rep["branches"]
            er = rep_map[(sh, idx)]
            if any(abs(a - b) > 1e-15 for a, b in zip(b_sh[-1], er["sh_end"])):
                raw_end_mismatch += 1
            if any(abs(a - b) > 1e-15 for a, b in zip(b_ex[-1], er["ex_end"])):
                raw_end_mismatch += 1
            for row in b_ex:
                zz = 1.0 - row[3] - row[4]
                if zz < 0.0:
                    raw_neg_zz += 1
                    raw_neg_detail[(sh, idx)] = raw_neg_detail.get((sh, idx), 0) + 1
                    raw_min_zz = min(raw_min_zz, zz)
                if abs(row[3] + 2.0 * row[4] - 1.0) > 1e-6:
                    raw_ext_tr += 1
                    sh_tr += 1
        raw_tr_per_sh.append(sh_tr)
    check(raw_end_mismatch == 0, f"raw shard vs orig_archive_ends mismatches: {raw_end_mismatch}")
    check(raw_neg_zz == 133, f"raw shard neg_zz count != 133: {raw_neg_zz}")
    check(raw_neg_detail == {(1, 192): 64, (1, 198): 69},
          f"unexpected raw neg_zz breakdown: {raw_neg_detail}")
    check(raw_ext_tr == 7587, f"raw shard ext trace >1e-6 count != 7587: {raw_ext_tr}")
    check(raw_tr_per_sh == [911, 597, 3126, 2953],
          f"unexpected per-shard trace counts: {raw_tr_per_sh}")

    # Cross-check archive_summary.json & manifest.json consistency
    check(summary["n_replicas"] == 1024, "summary n_replicas != 1024")
    check(sum(s["shear_ss_err_gt_1pct"] for s in summary["shards"]) == n_sh1, "summary shear SS count mismatch")
    check(sum(s["ext_ss_err_gt_1pct"] for s in summary["shards"]) == n_ex1, "summary ext SS count mismatch")
    check(sum(s["neg_zz_6dig"] for s in summary["shards"]) == raw_neg_zz, "summary neg_zz mismatch")
    check(sum(s["ext_tr_gt_1e6_6dig"] for s in summary["shards"]) == raw_ext_tr, "summary trace count mismatch")

    check(manifest["problem"] == "PC-001116" and len(manifest["files"]) == 10,
          "manifest metadata/count mismatch")
    for entry in manifest["files"]:
        rel = entry["path"]
        full = os.path.join(SUB, rel)
        check(os.path.isfile(full), f"manifest missing file: {rel}")
        check(os.path.getsize(full) == entry["bytes"], f"manifest byte mismatch: {rel}")
        check(file_sha256(rel) == entry["sha256"], f"manifest sha256 mismatch: {rel}")

    return errors, {
        "max_ml98_analytic_err": max_ml_err,
        "euler_slopes": slopes,
        "euler_max_yy_err": ec[0]["max_rel_yy"],
        "dh_cap_jump_over_sig_max": cj["direct_hard"]["abs_jump_over_sig_max"],
        "ml98_cap_jump_over_sig_max": cj["ml98"]["abs_jump_over_sig_max"],
        "dh_cap_jump_over_sig_cap": cj["direct_hard"]["abs_jump_over_sig_cap"],
        "ml98_cap_jump_over_sig_cap": cj["ml98"]["abs_jump_over_sig_cap"],
        "fd_ratios_dh_dp": ratios,
        "xpp_a015_Wi30_N2_over_N1": xpp15_wi30["N2_over_N1"],
        "n_sh_ss_gt1": n_sh1,
        "n_sh_ss_gt10": n_sh10,
        "n_sh_ss_gt100": n_sh100,
        "n_ex_ss_gt1": n_ex1,
        "worst_sh_ss_rel_err": worst_sh_err,
        "worst_ex_ss_rel_err": worst_ex_err,
        "max_exact_dh_err": max_exact_err,
        "max_ml98_sh_err": max_ml98_sh_err,
        "max_ml98_ex_err": max_ml98_ex_err,
        "max_dp_sh_err": max_dp_sh_err,
        "max_dp_ex_err": max_dp_ex_err,
        "sh1_r84_ml98_sig": sh1_r84_ml98_sig,
        "sh1_r84_ml98_ex": sh1_r84_ml98_ex,
        "max_fc_ml_dp_err": max_fc_ml_dp_err,
        "ml98_sh_med_pct": 100.0 * ml98_sh_med,
        "dp_sh_med_pct": 100.0 * dp_sh_med,
        "neg_zz_6dig": raw_neg_zz,
        "raw_min_zz": raw_min_zz,
        "ext_tr_6dig": raw_ext_tr,
        "n_cap_hits_dh": acj["direct_hard"]["n_ext_cap_hits"],
        "n_cap_hits_ml98": acj["ml98"]["n_ext_cap_hits"],
    }


def run_tamper_tests(suite, audit, orig, summary, cpp_text, orig_cpp, raw_shards, manifest):
    tests = []

    def mutate(name, fn):
        s2, a2, o2, sm2, c2, oc2, rs2, mf2 = (
            copy.deepcopy(suite),
            copy.deepcopy(audit),
            copy.deepcopy(orig),
            copy.deepcopy(summary),
            cpp_text,
            orig_cpp,
            raw_shards,
            copy.deepcopy(manifest),
        )
        s2, a2, o2, sm2, c2, oc2, rs2, mf2 = fn(s2, a2, o2, sm2, c2, oc2, rs2, mf2)
        errs, _ = verify_all(s2, a2, o2, sm2, c2, oc2, rs2, mf2)
        ok = len(errs) > 0
        tests.append((name, ok, errs[0] if errs else "MISSED"))

    def t1(s, a, o, sm, c, oc, rs, mf):
        s["analytic_ml98_transient"][0]["max_abs_S_err"] = 1e-6
        return s, a, o, sm, c, oc, rs, mf

    def t2(s, a, o, sm, c, oc, rs, mf):
        s["euler_convergence_sh1_r198"][2]["max_rel_yy"] = 0.01
        return s, a, o, sm, c, oc, rs, mf

    def t3(s, a, o, sm, c, oc, rs, mf):
        s["linear_limits"][4]["N2_over_N1"] = 0.0
        return s, a, o, sm, c, oc, rs, mf

    def t4(s, a, o, sm, c, oc, rs, mf):
        s["cap_slope_jump_Wi30"]["direct_hard"]["delta_dsig_deps"] = -10.0
        return s, a, o, sm, c, oc, rs, mf

    def t5(s, a, o, sm, c, oc, rs, mf):
        s["fd_refinement_Wi30"][2]["dpompom"] = 0.0105
        return s, a, o, sm, c, oc, rs, mf

    def t6(s, a, o, sm, c, oc, rs, mf):
        s["multimode_xpp"]["curve"][3]["sig_sh"] = 0.99
        return s, a, o, sm, c, oc, rs, mf

    def t7(s, a, o, sm, c, oc, rs, mf):
        a["cases"][0]["models"]["xpp"][1]["min_eig_S"] = -1e-4
        return s, a, o, sm, c, oc, rs, mf

    def t8(s, a, o, sm, c, oc, rs, mf):
        rs2 = copy.deepcopy(rs)
        rs2[1]["replicas"][192]["branches"][1][57][3] = 0.999999
        return s, a, o, sm, c, oc, rs2, mf

    def t9(s, a, o, sm, c, oc, rs, mf):
        return s, a, o, sm, c.replace("integrate_dopri5_6", "euler_only"), oc, rs, mf

    def t10(s, a, o, sm, c, oc, rs, mf):
        mf["files"][0]["sha256"] = "0" * 64
        return s, a, o, sm, c, oc, rs, mf

    def t11(s, a, o, sm, c, oc, rs, mf):
        # Reproduce the exact Revision-1 unconverged shard 1 rep 84 ML98 shear value.
        a["cases"][256 + 84]["models"]["ml98"][0]["sig_ss"] = 1.87115868282418e-4
        return s, a, o, sm, c, oc, rs, mf

    def t12(s, a, o, sm, c, oc, rs, mf):
        # Reproduce the exact Revision-1 unconverged Wi_b=30 ML98 flow-curve shear overshoot (+9.06%).
        s["flow_curves"]["ml98"][10]["sig_sh"] *= 1.090554
        return s, a, o, sm, c, oc, rs, mf

    mutate("tamper_ml98_analytic_error", t1)
    mutate("tamper_euler_convergence_slope", t2)
    mutate("tamper_xpp_n2_over_n1_sign", t3)
    mutate("tamper_exact_cap_slope_jump", t4)
    mutate("tamper_fd_refinement_scaling", t5)
    mutate("tamper_multimode_nonmonotonic", t6)
    mutate("tamper_spd_eigenvalue_violation", t7)
    mutate("tamper_raw_shard_neg_zz_point", t8)
    mutate("tamper_cpp_integrator_symbol", t9)
    mutate("tamper_manifest_sha256", t10)
    mutate("tamper_ml98_shear_unconverged", t11)
    mutate("tamper_ml98_flow_curve_shear", t12)

    all_caught = True
    for name, caught, msg in tests:
        status = "CAUGHT" if caught else "FAIL"
        print(f"TAMPER [{status}] {name}: {msg}")
        if not caught:
            all_caught = False
    print(f"TAMPER SUMMARY: {sum(c for _, c, _ in tests)}/{len(tests)} caught")
    return 0 if all_caught else 1


def main():
    suite = load_json("suite_results.json")
    audit = load_json("archive_audit.json.gz")
    orig = load_json("orig_archive_ends.json.gz")
    summary = load_json("archive_summary.json")
    manifest = load_json("manifest.json")
    with gzip.open(os.path.join(SUB, "solve_fixed.cpp.gz"), "rt", encoding="utf-8") as f:
        cpp_text = f.read()
    with open(os.path.join(SUB, "original/solve.cpp"), "r", encoding="utf-8") as f:
        orig_cpp = f.read()
    raw_shards = [load_json(f"original/results_{i}.json.gz") for i in range(4)]

    if "--tamper-test" in sys.argv:
        return run_tamper_tests(suite, audit, orig, summary, cpp_text, orig_cpp, raw_shards, manifest)

    errs, metrics = verify_all(suite, audit, orig, summary, cpp_text, orig_cpp, raw_shards, manifest)
    print("PC-001116 VERIFICATION REPORT")
    print("SHA256:")
    for entry in manifest["files"]:
        rel = entry["path"]
        print(f"  {rel}: {file_sha256(rel)}")
    print("METRICS:")
    print(f"  ml98_analytic_max_abs_S_err: {metrics['max_ml98_analytic_err']:.3e}")
    print(f"  euler_sh1_r198_max_yy_rel_err: {metrics['euler_max_yy_err']:.6f}")
    print("  euler_convergence_slopes: " + ", ".join(f"{s:.4f}" for s in metrics["euler_slopes"]))
    print(f"  exact_cap_jump_Wi30_direct_hard_over_sig_max: {metrics['dh_cap_jump_over_sig_max']:.6f}")
    print(f"  exact_cap_jump_Wi30_ml98_over_sig_max: {metrics['ml98_cap_jump_over_sig_max']:.6f}")
    print(f"  exact_cap_jump_Wi30_direct_hard_over_sig_cap: {metrics['dh_cap_jump_over_sig_cap']:.6f}")
    print(f"  exact_cap_jump_Wi30_ml98_over_sig_cap: {metrics['ml98_cap_jump_over_sig_cap']:.6f}")
    print("  fd_ratio_dh_over_dpompom_N60_240_960_1920: " + ", ".join(f"{x:.2f}" for x in metrics["fd_ratios_dh_dp"]))
    print(f"  xpp_a015_Wi30_N2_over_N1: {metrics['xpp_a015_Wi30_N2_over_N1']:.6f}")
    print(f"  archive_ext_cap_hits_dh_ml98: {metrics['n_cap_hits_dh']}/{metrics['n_cap_hits_ml98']} of 1024")
    print(f"  archive_shear_ss_gt_1pct_10pct_100pct: {metrics['n_sh_ss_gt1']}/{metrics['n_sh_ss_gt10']}/{metrics['n_sh_ss_gt100']} of 1024")
    print(f"  archive_ext_ss_gt_1pct: {metrics['n_ex_ss_gt1']} of 1024")
    print(f"  archive_worst_shear_ss_rel_err: {metrics['worst_sh_ss_rel_err']:.6f}")
    print(f"  archive_worst_ext_ss_rel_err: {metrics['worst_ex_ss_rel_err']:.6f}")
    print(f"  rk45_vs_exact_direct_hard_max_rel_err: {metrics['max_exact_dh_err']:.3e}")
    print(f"  rk45_vs_exact_ml98_shear_ext_max_rel_err: {metrics['max_ml98_sh_err']:.3e} / {metrics['max_ml98_ex_err']:.3e}")
    print(f"  rk45_vs_exact_dpompom_shear_ext_max_rel_err: {metrics['max_dp_sh_err']:.3e} / {metrics['max_dp_ex_err']:.3e}")
    print(f"  ml98_sh1_r84_shear_sig_ss_vs_exact: {metrics['sh1_r84_ml98_sig']:.6e} / {metrics['sh1_r84_ml98_ex']:.6e}")
    print(f"  flow_curves_ml98_dpompom_max_rel_err: {metrics['max_fc_ml_dp_err']:.3e}")
    print(f"  vs_direct_hard_shear_median_pct_ml98_dpompom: {metrics['ml98_sh_med_pct']:.2f}% / {metrics['dp_sh_med_pct']:.2f}%")
    print(f"  raw_archive_6dig_ext_1mxxmy_lt0_points: {metrics['neg_zz_6dig']} (min {metrics['raw_min_zz']:.6e})")
    print(f"  raw_archive_6dig_ext_trace_gt_1e6_points: {metrics['ext_tr_6dig']}")
    if errs:
        for e in errs:
            print(f"ERROR: {e}")
        print("VERDICT: FAIL")
        return 1
    print("VERDICT: PASS (11/11 check groups)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
