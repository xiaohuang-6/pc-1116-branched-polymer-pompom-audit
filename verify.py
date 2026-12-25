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


def load_json(name):
    p = os.path.join(SUB, name)
    if name.endswith(".gz"):
        with gzip.open(p, "rt", encoding="utf-8") as f:
            return json.load(f)
    with open(p, "r", encoding="utf-8") as f:
        return json.load(f)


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


def verify_all(suite, audit, orig, summary, cpp_text):
    errors = []

    def check(cond, msg):
        if not cond:
            errors.append(msg)

    # 1. Source sanity checks on solve_fixed.cpp
    check("integrate_dopri5_6" in cpp_text, "missing DOPRI5 integrator")
    check("min_eig_sym3" in cpp_text, "missing SPD eigenvalue check")
    check("xx - 0.5 * (yy + zz)" in cpp_text, "missing explicit K:S contraction")
    check("unbounded_stretch_WiR>=1" in cpp_text, "missing Rolie-Poly unbounded stretch guard")
    check("15" in cpp_text and "setprecision(15)" in cpp_text, "missing 15-digit JSON output")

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

    # 4. Linear viscoelastic limits (Wi_b = 1e-3)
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
                  f"XPP N2/N1 mismatch at alpha={r['alpha']}: {r['N2_over_N1']} vs {expected_n21}")
        else:
            check(abs(r["N2_over_N1"]) < 1e-12, f"unexpected nonzero N2/N1 for {r['model']}")

    # 5. Trace-perturbation damping verification (corrected sign check)
    ti = {r["form"]: r for r in suite["trace_instability"]}
    check(set(ti.keys()) == {"exact_K:S", "1.5xx-0.5"}, "missing trace test forms")
    check(ti["exact_K:S"]["amp_factor"] < 0.2, "exact K:S failed to damp trace perturbation")
    check(ti["1.5xx-0.5"]["amp_factor"] < ti["exact_K:S"]["amp_factor"],
          "expected 1.5xx-0.5 to damp trace perturbation more strongly than exact K:S")

    # 6. Hard-cap kink removal at Wi_b=30, q=4, tau_b/tau_s=10
    sk = suite["startup_kink_Wi30"]
    check(sk["direct_hard"]["kink_ex"] > 0.5, "direct_hard kink unexpectedly small")
    check(sk["ml98"]["kink_ex"] > 0.5, "ml98 kink unexpectedly small")
    check(sk["dpompom"]["kink_ex"] < 0.05, f"dpompom kink too large: {sk['dpompom']['kink_ex']}")
    check(sk["xpp_a015"]["kink_ex"] < 0.05, f"xpp kink too large: {sk['xpp_a015']['kink_ex']}")
    kink_ratio = sk["ml98"]["kink_ex"] / sk["dpompom"]["kink_ex"]
    check(kink_ratio > 50.0, f"kink reduction ratio too small: {kink_ratio}")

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

    # 10. Full 1024-case archive audit & independent exact SS re-derivation
    cases = audit["cases"]
    reps = orig["replicas"]
    check(len(cases) == 1024 and len(reps) == 1024, "archive case count != 1024")
    rep_map = {(r["sh"], r["idx"]): r for r in reps}
    n_sh1 = n_sh10 = n_sh100 = n_ex1 = n_neg_zz_6dig = n_tr_6dig = 0
    max_exact_err = 0.0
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
                check(b["resid_ss"] < 2e-4, f"{mod} SS residual too large: {b['resid_ss']}")
        for ext in (0, 1):
            ex_sig, _ = exact_direct_ss(float(c["arms"]), c["rate"], c["arm"], c["back"], ext)
            dh = c["models"]["direct_hard"][ext]
            max_exact_err = max(max_exact_err, abs(dh["sig_ss"] - ex_sig) / ex_sig)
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
    check(n_neg_zz_6dig == 133, f"expected 133 archive 6-digit neg_zz points, got {n_neg_zz_6dig}")
    check(n_tr_6dig == 7587, f"expected 7587 archive 6-digit trace points, got {n_tr_6dig}")
    check(n_sh1 == 555 and n_sh10 == 465 and n_sh100 == 272,
          f"unexpected shear SS counts: {n_sh1}, {n_sh10}, {n_sh100}")
    check(n_ex1 == 8, f"expected 8 ext SS>1% cases, got {n_ex1}")

    # Cross-check archive_summary.json consistency
    check(summary["n_replicas"] == 1024, "summary n_replicas != 1024")
    check(sum(s["shear_ss_err_gt_1pct"] for s in summary["shards"]) == n_sh1, "summary shear SS count mismatch")
    check(sum(s["ext_ss_err_gt_1pct"] for s in summary["shards"]) == n_ex1, "summary ext SS count mismatch")
    check(sum(s["neg_zz_6dig"] for s in summary["shards"]) == n_neg_zz_6dig, "summary neg_zz mismatch")
    check(sum(s["ext_tr_gt_1e6_6dig"] for s in summary["shards"]) == n_tr_6dig, "summary trace count mismatch")

    return errors, {
        "max_ml98_analytic_err": max_ml_err,
        "euler_slopes": slopes,
        "euler_max_yy_err": ec[0]["max_rel_yy"],
        "kink_ratio_ml98_over_dpompom": kink_ratio,
        "n_sh_ss_gt1": n_sh1,
        "n_sh_ss_gt10": n_sh10,
        "n_sh_ss_gt100": n_sh100,
        "n_ex_ss_gt1": n_ex1,
        "worst_sh_ss_rel_err": worst_sh_err,
        "worst_ex_ss_rel_err": worst_ex_err,
        "max_exact_dh_err": max_exact_err,
        "neg_zz_6dig": n_neg_zz_6dig,
        "ext_tr_6dig": n_tr_6dig,
    }


def run_tamper_tests(suite, audit, orig, summary, cpp_text):
    tests = []

    def mutate(name, fn):
        s2, a2, o2, sm2, c2 = (
            copy.deepcopy(suite),
            copy.deepcopy(audit),
            copy.deepcopy(orig),
            copy.deepcopy(summary),
            cpp_text,
        )
        s2, a2, o2, sm2, c2 = fn(s2, a2, o2, sm2, c2)
        errs, _ = verify_all(s2, a2, o2, sm2, c2)
        ok = len(errs) > 0
        tests.append((name, ok, errs[0] if errs else "MISSED"))

    def t1(s, a, o, sm, c):
        s["analytic_ml98_transient"][0]["max_abs_S_err"] = 1e-6
        return s, a, o, sm, c

    def t2(s, a, o, sm, c):
        s["euler_convergence_sh1_r198"][2]["max_rel_yy"] = 0.01
        return s, a, o, sm, c

    def t3(s, a, o, sm, c):
        s["linear_limits"][4]["N2_over_N1"] = 0.0
        return s, a, o, sm, c

    def t4(s, a, o, sm, c):
        s["startup_kink_Wi30"]["dpompom"]["kink_ex"] = 0.90
        return s, a, o, sm, c

    def t5(s, a, o, sm, c):
        s["multimode_xpp"]["curve"][3]["sig_sh"] = 0.99
        return s, a, o, sm, c

    def t6(s, a, o, sm, c):
        a["cases"][0]["models"]["xpp"][1]["min_eig_S"] = -1e-4
        return s, a, o, sm, c

    def t7(s, a, o, sm, c):
        sm["shards"][1]["neg_zz_6dig"] = 0
        return s, a, o, sm, c

    def t8(s, a, o, sm, c):
        return s, a, o, sm, c.replace("integrate_dopri5_6", "euler_only")

    mutate("tamper_ml98_analytic_error", t1)
    mutate("tamper_euler_convergence_slope", t2)
    mutate("tamper_xpp_n2_over_n1_sign", t3)
    mutate("tamper_dpompom_kink_metric", t4)
    mutate("tamper_multimode_nonmonotonic", t5)
    mutate("tamper_spd_eigenvalue_violation", t6)
    mutate("tamper_summary_neg_zz_count", t7)
    mutate("tamper_cpp_integrator_symbol", t8)

    all_caught = True
    for name, caught, msg in tests:
        status = "CAUGHT" if caught else "FAIL"
        print(f"TAMPER [{status}] {name}: {msg}")
        if not caught:
            all_caught = False
    print(f"TAMPER SUMMARY: {sum(c for _, c, _ in tests)}/{len(tests)} caught")
    return 0 if all_caught else 1


def file_sha256(name):
    h = hashlib.sha256()
    with open(os.path.join(SUB, name), "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    suite = load_json("suite_results.json")
    audit = load_json("archive_audit.json.gz")
    orig = load_json("orig_archive_ends.json.gz")
    summary = load_json("archive_summary.json")
    with gzip.open(os.path.join(SUB, "solve_fixed.cpp.gz"), "rt", encoding="utf-8") as f:
        cpp_text = f.read()

    if "--tamper-test" in sys.argv:
        return run_tamper_tests(suite, audit, orig, summary, cpp_text)

    errs, metrics = verify_all(suite, audit, orig, summary, cpp_text)
    print("PC-001116 VERIFICATION REPORT")
    print("SHA256:")
    for fn in (
        "archive_audit.json.gz",
        "archive_summary.json",
        "orig_archive_ends.json.gz",
        "solve_fixed.cpp.gz",
        "suite_results.json",
    ):
        print(f"  {fn}: {file_sha256(fn)}")
    print("METRICS:")
    print(f"  ml98_analytic_max_abs_S_err: {metrics['max_ml98_analytic_err']:.3e}")
    print(f"  euler_sh1_r198_max_yy_rel_err: {metrics['euler_max_yy_err']:.6f}")
    print("  euler_convergence_slopes: " + ", ".join(f"{s:.4f}" for s in metrics["euler_slopes"]))
    print(f"  kink_ratio_ml98_over_dpompom_Wi30: {metrics['kink_ratio_ml98_over_dpompom']:.2f}")
    print(f"  archive_shear_ss_gt_1pct_10pct_100pct: {metrics['n_sh_ss_gt1']}/{metrics['n_sh_ss_gt10']}/{metrics['n_sh_ss_gt100']} of 1024")
    print(f"  archive_ext_ss_gt_1pct: {metrics['n_ex_ss_gt1']} of 1024")
    print(f"  archive_worst_shear_ss_rel_err: {metrics['worst_sh_ss_rel_err']:.6f}")
    print(f"  archive_worst_ext_ss_rel_err: {metrics['worst_ex_ss_rel_err']:.6f}")
    print(f"  rk45_vs_exact_direct_hard_max_rel_err: {metrics['max_exact_dh_err']:.3e}")
    print(f"  archive_6dig_neg_zz_points: {metrics['neg_zz_6dig']}")
    print(f"  archive_6dig_ext_trace_gt_1e6_points: {metrics['ext_tr_6dig']}")
    if errs:
        for e in errs:
            print(f"ERROR: {e}")
        print("VERDICT: FAIL")
        return 1
    print("VERDICT: PASS (10/10 check groups)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
