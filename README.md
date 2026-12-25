# PC-001116: Audit, Repair, and Constitutive-Closure Extension of the Single-Mode Pom-Pom ODE Solver

**Problem:** [PC-001116](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1116) — *Predicting the nonlinear rheology of entangled branched polymers from molecular architecture*  
**Claim:** `partial result` (numerical audit, bug repair, and comparative constitutive benchmark of the exploratory single-mode `tube()` Pom-Pom ODE baseline; does **not** solve the open frontier problem of parameter-free prediction of arbitrary branched polymer melts without architecture-specific fitting).

## Summary of Bugs Found & Fixed

An audit of the 4 verbatim archived production shards ([`submission/original/results_0.json.gz`](submission/original/results_0.json.gz)–[`results_3.json.gz`](submission/original/results_3.json.gz); `1,024` replicas: `arms = 2..6`, `rate = 10^{-3}..10^{1.75}`, `arm_Z in [0.5, 3.5]`, `dilution in {1, 4/3}`, `hop in {0.025, 1}`, shear + uniaxial extension) and the original single-mode C++ solver ([`submission/original/solve.cpp`](submission/original/solve.cpp), `tube()` at lines 68–91) uncovered three implementation defects (1)–(3) and measured the quantitative impact on this solver of two **known** constitutive-closure properties (4)–(5), all addressed in [`submission/solve_fixed.cpp.gz`](submission/solve_fixed.cpp.gz):

> **Novelty scope:** Defects (1)–(3) are numerical/serialization defects in the archived `fam32` `tube()` implementation and are directly reproducible from the bundled original code and raw shards. Defects (4) and (5) are **known properties of these constitutive closures** previously described in the literature (McLeish & Larson 1998; Blackwell, McLeish & Harlen 2000; Verbeeten, Peters & Baaijens 2001); only their measured quantitative impact on this specific solver and parameter grid is presented as new here.

| # | Defect / known closure property in original `tube()` | Quantitative impact in archived 1,024-replica dataset | Fix / comparison in `solve_fixed.cpp.gz` |
|---|---|---|---|
| 1 | **Non-steady-state stop condition** `stop = 12/rate` (`solve.cpp` line 76) ignores `tau_arm` and `tau_back` | **555/1,024** shear branches (`54.2%`) are `>1%` from steady state (**465** `>10%`, **272** `>100%`). Worst case (shard 1, rep 74: `arms=6`, `rate=3.162`, `arm_Z=3.258`, `dil=4/3`, `hop=0.025`): `sigma_xy = 8.022` (`lambda = 5.731`) vs exact steady state `0.075008` (`lambda = 1.577`) — **10,595.3% error (107× too high)**. In extension, **8/1,024** are `>1%` off (worst: shard 3, rep 244, **15.92%**). | Adaptive horizon `ss_horizon()` covering `O(tau_b)` at low `Wi_b`, `O(tau_b)` in simple shear for `ml98`/`dpompom` at all `Wi_b`, `O(tau_b / |1 - 2 Wi_b|)` near critical extension `Wi_b = 0.5` for `ml98`/`dpompom`, and `O(tau_arm)` stretch relaxation at high `Wi_b`, plus properly normalized residuals and exact closed-form cross-checks. |
| 2 | **1st-order forward Euler** (`dt = min(0.01/rate, 0.015*arm)`, `solve.cpp` line 78) | Matched-timestamp transient error during extensional startup reaches **14.951% in `S_yy`** (`1.936%` in stress, `0.989%` in stretch) on shard 1, rep 198 (`Wi_b = 1.249e6`), converging at exact 1st order (`0.9509 -> 0.9755 -> 0.9878 -> 0.9939`). | Adaptive **Dormand–Prince RK45** (`rtol=1e-9..1e-12`) with explicit `c = K:S` contraction, full `(xx,yy,zz,xy)` tensor, and analytic 3×3 SPD eigenvalue checks. |
| 3 | **6-digit `defaultfloat` JSON truncation** (no `setprecision` in `tube()`, `solve.cpp` line 72) | Creates **133 spurious `1 - S_xx - S_yy < 0` points** in shard 1 **extension** branches (64 in rep 192, 69 in rep 198; down to `-2.43149e-7`, because `S_xx` rounds to `1` while `S_yy ~ 2.4e-7`) and **7,587** extension points with `|S_xx + 2 S_yy - 1| > 1e-6` (`911, 597, 3126, 2953` across shards 0–3), even though internal `tr(S)-1` is `~1.5e-15` and `S_zz = S_yy > 0`. | 15-digit JSON output; all 8,192 repaired branches maintain `min_eig(S) >= 0` (`direct_hard` min `8.90e-8`, `xpp` min `2.63e-10`, `ml98`/`dpompom` min `0`) and `|tr(S)-1| <= 3.30e-14` (`direct_hard` `<= 4.00e-15`, `xpp` `<= 3.33e-16`). |
| 4 | **Known closure property — hard stretch cap & `N2 == 0`:** `clamp(stretch, 1, arms)` (`solve.cpp` line 84); see Verbeeten et al. (2001, p. 826) & Blackwell et al. (2000) | At `Wi_b=30, q=4, tau_b/tau_s=10`, hitting `lambda = q` produces an **exact slope jump** `Delta(d sigma / d eps) = -69.557` (`|Delta|/sigma_cap = 1.4707`, `|Delta|/sigma_max = 1.4653`, `|Delta(d eta_E / d eps)| = 2.3186`) for `direct_hard` and `-71.204` (`1.4905` / `1.4834` / `2.3735`) for `ml98`. Across the archive (`eps in [0, 12]`), **472/1,024** (`direct_hard`) and **474/1,024** (`ml98`) extension branches hit the cap (median `|Delta|/sigma_max = 1.7080` / `1.7076`, max `1.9871`). Eqs. (2)–(4) force `N2 == 0` in shear. | Event-aware cap stepping for hard-cap baselines plus smooth **D-Pom-Pom** (Blackwell et al. 2000) and **XPP** (Verbeeten et al. 2001), which are `C^infty` on the admissible domain and have **zero slope jump** (`Delta = 0` identically). XPP yields `N2/N1 = -alpha/2` in the **low-rate limit (`Wi_b -> 0`)** only (decaying toward zero at high rate; e.g., `-0.001643` at `Wi_b = 30, alpha = 0.15`). |
| 5 | **Known closure property — direct-`S` closure & dilution-free `tau_a`:** see McLeish & Larson (1998), Verbeeten et al. (2001, p. 826, Eq. (7)), & Milner & McLeish (1997) | Original `tube()` solves the constant-trace direct-`S` closure (Eq. (7) of Verbeeten et al. 2001, the `alpha=0, tau_s -> 0` orientation limit of XPP), **not** exact McLeish–Larson (1998) `S = A/tr(A)` (Eqs. (2) and (6)), giving a **median 92.2%** steady shear difference on this archive (high-`Wi_b` shear-stress asymptote `S_xy ~ (12 Wi_b)^{-1/3}` vs `(2 Wi_b)^{-1}`). `arm = exp(0.75*Z_a)` also omits dynamic-dilution dependence (Milner–McLeish 1997 gives `U(1) = 15 Z_a / [4(1+alpha)(2+alpha)]`, a **4.17×** ratio in `tau_a` between `alpha=1` and `4/3` at `Z_a=10`). | Implements 5 closures side by side (`direct_hard`, overflow-free `ml98`, `dpompom`, `xpp`, linear `q=1` `roliepoly`), Milner–McLeish `tau_a(alpha)` ablation, and an illustrative 6-mode hierarchical XPP spectrum. |

### Literature Context for Defects (4) and (5)

- **Direct-`S` closure vs. `A/tr(A)`, shear thinning, cap discontinuity, and `N2 = 0`:** Verbeeten, Peters, and Baaijens (2001, *J. Rheol.* **45**, 823–843, p. 826; [doi:10.1122/1.1380426](https://doi.org/10.1122/1.1380426)) discuss the constant-trace direct-`S` equation in their **Eq. (7)** as almost identical to Eq. (30) of McLeish and Larson (1998, [doi:10.1122/1.550933](https://doi.org/10.1122/1.550933)) — the simplest candidate orientation equation that McLeish and Larson had ruled out. They contrast its weaker shear thinning with Eqs. (2) and (6) (`S_12 ~ rate^{-1}` for Eqs. (2) and (6); Verbeeten et al. p. 826 prints `rate^{-2/3}` for `S_12` of Eq. (7), while exact root-solving of Eq. (7) yields `S_xy ~ (12 Wi_b)^{-1/3}` and `S_yy ~ (12 Wi_b)^{1/3}/(6 Wi_b) ~ Wi_b^{-2/3}`). On the same page, they note both the discontinuity in steady-state extensional viscosity caused by the maximum-stretch condition `lambda <= q` (reduced, but not eliminated when the cap is retained, by local branch-point displacement; XPP drops the hard cap) and the zero second normal stress difference (`Psi_2 = 0`, i.e., `N2 = 0`) of Eqs. (2)–(4) in shear.
- **Smoothing maximum-stretch transitions:** Blackwell, McLeish, and Harlen (2000, *J. Rheol.* **44**, 121–136; [doi:10.1122/1.551081](https://doi.org/10.1122/1.551081)) describe local branch-point displacement / molecular drag–strain coupling to smooth the sharp transitions at maximum stretch (incorporated as `tau_s = tau_s0 exp(-nu (lambda - 1))` with `nu = 2/q`, as adopted in Verbeeten et al. 2001, pp. 824–825 and 842). *Access note:* the full text of Blackwell et al. (2000) is closed-access; its bibliographic record was verified via Crossref/OpenAlex and the exponential drag–strain coupling formulation was verified via the open-access Version of Record of Verbeeten et al. (2001).

### Exact Hard-Cap Slope Jump vs. Retired Finite-Difference Ratio

For `direct_hard` and `ml98` in uniaxial extension at constant Hencky rate (`eps = rate * t`), orientation `S` and `dS/deps` do not depend on `lambda` and are therefore continuous across the cap crossing `lambda(eps_c) = q`. Since `d(lambda)/d(eps)` jumps from `(d lambda / d eps)|_- > 0` to `0` at `eps_c`, the stress `sigma = 3 lambda^2 (S_xx - S_yy)` has the exact, sampling-independent slope jump:

- `Delta(d sigma / d eps) = -6 q (S_xx(eps_c) - S_yy(eps_c)) (d lambda / d eps)|_-`
- `|Delta(d sigma / d eps)| / sigma(eps_c) = (2 / q) (d lambda / d eps)|_- = 2 (S_xx(eps_c) - S_yy(eps_c)) - 2 (q - 1) / (q Wi_s) < 2`
- `|Delta(d eta_E / d eps)| = |Delta(d sigma / d eps)| / Wi_b`

By contrast, `dpompom` and `xpp` have `C^infty` right-hand sides on the admissible domain (`max nu (lambda - 1) = 1.403 << 40` in the `Wi_b = 30` test and `6.676 << 40` across the entire 1,024-case archive, so the numerical overflow guard `min(40.0, ...)` never activates), so their true slope jump is **identically zero**.

An earlier draft reported a finite-difference slope-change ratio between hard-cap and smooth models on a 240-point grid; because the smooth models' adjacent-sample finite-difference slope change shrinks as `O(1/N)` under grid refinement while the hard-cap jump remains `O(1)`, that ratio diverges proportionally to `N` and has been removed. For transparency, `submission/suite_results.json` (`fd_refinement_Wi30`) records the refinement test at `Wi_b = 30, q = 4, tau_b/tau_s = 10` over `eps in [0, 6]`:

| `N` points | `d_eps` | `direct_hard` FD | `ml98` FD | `dpompom` FD | `xpp_a015` FD | `direct_hard / dpompom` |
|---:|---:|---:|---:|---:|---:|---:|
| 60 | 0.100000 | 0.709052 | 0.928144 | 0.041919 | 0.041807 | 16.91 |
| 240 | 0.025000 | 0.921200 | 1.297947 | 0.010542 | 0.010511 | 87.38 |
| 960 | 0.006250 | 0.791125 | 0.854294 | 0.002637 | 0.002629 | 300.01 |
| 1920 | 0.003125 | 1.341310 | 1.234255 | 0.001319 | 0.001314 | 1017.30 |

*(Compare the grid-independent exact values `|Delta(d sigma / d eps)| / sigma_max = 1.465319` for `direct_hard`, `1.483415` for `ml98`, and `0` identically for `dpompom` and `xpp_a015`.)*

> **Note on a checked-and-refuted hypothesis:** We explicitly tested whether writing `c = rate*(1.5*S_xx - 0.5)` instead of `c = rate*(S_xx - 0.5*(S_yy+S_zz))` destabilizes trace perturbations `delta = tr(S)-1` in extension. Linearizing gives `d(delta)/dt = -(rate + 2c + 1/tau_b)*delta`, which is **trace-damping** (`amp = 0.0073x` vs `0.0541x` for exact `K:S` over strain `2.0`). We still use explicit `K:S` for 3D generality, without claiming instability.

## Key Verification & Benchmark Numbers

- **Exact closed-form `ml98` transient benchmark** (`Wi_b = 0.2, 0.5, 1.5, 3.0, 20.0`, shear & extension, using overflow-free `r = 3/tr(A)` ODE): `max|dS| <= 1.223e-12`, `max|tr(S)-1| <= 4.441e-16`.
- **Exact analytic `direct_hard` steady state** (quadratic in extension, cubic in shear) across all `2,048` archive branches: `max rel err = 1.854e-5` (`resid_ss <= 9.52e-7`).
- **Exact closed-form `ml98` and `dpompom` steady states** (`S_xy = Wi_b / (3 + 2 Wi_b^2)`, `S_yy = 1 / (3 + 2 Wi_b^2)`, `S_xx = 1 - 2 S_yy` in shear; `S_xx = 1, S_yy = 0` for `Wi_b >= 0.5` and `A_xx = 1/(1 - 2 Wi_b), A_yy = 1/(1 + Wi_b)` for `Wi_b < 0.5` in extension, with exact steady stretch):
  - Across all `2,048` `ml98` archive branches: `max rel err = 5.74e-9` (shear) / `7.66e-8` (extension), `resid_ss <= 9.81e-9`; worst former Revision-1 case (shard 1, rep 84, `Wi_b = 3.366e5`) is now `4.4578e-6` (exact `4.4578e-6`, `rel err = 1.6e-11` in `ml98_dpompom_shear_ss_crosscheck`, replacing the unconverged `1.871e-4`).
  - Across all `2,048` `dpompom` archive branches: `max rel err = 5.78e-9` (shear) / `5.14e-9` (extension), `resid_ss <= 2.82e-6`.
  - Across all `flow_curves` points (`Wi_b = 0.01..300`, shear & extension; exact `t -> inf` limit reported at critical `Wi_b = 0.5` extension where `A_xx = 1 + t/tau_b` decays algebraically): `max rel err <= 4.78e-10`. (Previously Revision 1 was `3.85%`–`9.08%` too high in shear at `Wi_b >= 10`, and `4.21%`/`4.19%` too low in extension at `Wi_b = 0.5`.)
- **Linear viscoelastic limits (`Wi_b = 10^{-3}`):** all 5 models yield `eta_0 = 1.00000`, `eta_E0 = 3.003`, `Tr = 3.003` (`-> 3.000` as `Wi_b -> 0`), `N1/Wi_b^2 = 2.00000`. In this **low-rate limit (`Wi_b -> 0`)**, XPP yields `N2/N1 = -alpha/2`: `-0.050000` (`alpha=0.10`) and `-0.125000` (`alpha=0.25`). At finite shear rate `|N2/N1|` drops strongly (for `alpha=0.15`, `N2/N1 = -0.074993` at `Wi_b=0.01` vs `-0.001643` at `Wi_b=30` and `-0.000160` at `Wi_b=300`).
- **Archive-wide constitutive sensitivity (1,024 cases at steady state) and exact cap slope jumps (`eps in [0, 12]`):**
  - `direct_hard`: hits `lambda = q` in **472/1,024** extension branches (`median |Delta(d sigma/d eps)| / sigma_max = 1.7080`, `max = 1.9871`).
  - `ml98` vs `direct_hard`: shear median `92.2%` (`92.24%`, p90 `100.0%`), extension median `0.6%` (p90 `34.3%`, max `128.7%`); hits `lambda = q` in **474/1,024** extension branches (`median |Delta|/sigma_max = 1.7076`, `max = 1.9871`).
  - `dpompom` vs `direct_hard`: shear median `92.2%` (`92.24%`, p90 `100.0%`), extension median `33.7%` (p90 `556.6%`, max `1187.5%`); **zero** slope jump (smooth `C^infty`).
  - `xpp (alpha=0.10)` vs `direct_hard`: shear median `5.3%` (p90 `79.1%`), extension median `13.7%` (p90 `556.6%`); **zero** slope jump (smooth `C^infty`).
- **Linear-chain `q=1` benchmark (`roliepoly`, CCR `beta=1, delta=-1/2`):** strictly monotonic steady shear across `Wi_b in [0.01, 300]`, and expected FENE-less unbounded extensional stretch at `Wi_R = Wi_b/10 >= 1` (`Wi_b = 30, 100, 300`).
- **Illustrative 6-mode hierarchical XPP spectrum** (not fitted to a specific polymer): strictly monotonic shear stress (`0.0016 -> 0.5642` over `rate in [1e-4, 30]`, `855×` shear thinning from `eta_0 = 16.092`), extensional strain-hardening hump (`eta_E = 21.46 -> 34.09 -> 4.47`), and negative `N2/N1` (`-0.0408` to `-0.0025`).

## What Remains Open

Single-mode and phenomenologically parameterized multimode Pom-Pom/XPP equations do **not** resolve the core open question of PC-001116: deriving nonlinear shear and extensional rheology of arbitrary entangled branched topologies (stars, combs, H, branch-on-branch) from linear-chain parameters alone with one universal dynamic-dilution exponent `alpha`, hopping factor `p^2`, monomeric friction reduction (Ianniruberto et al. 2012), and quantitative agreement against model-polymer experiments and shear-banding onset.

## Reproduction

```bash
# 1. Verify bundled results, raw archived shards, original solve.cpp, and manifest SHA-256 digests
#    (pure Python 3 stdlib, deterministic)
bash verify.sh

# 2. Run 12 tamper-detection tests (including exact ML98 shear closed form, exact cap jump, FD scaling, raw shard & manifest digests)
PYTHONDONTWRITEBYTECODE=1 python3 verify.py --tamper-test

# 3. Optional: recompile and rerun the C++17 solver (~19 s on 8 OpenMP threads)
gzip -dc submission/solve_fixed.cpp.gz > /tmp/solve_fixed.cpp
g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror -fopenmp /tmp/solve_fixed.cpp -o /tmp/solve_fixed
OMP_NUM_THREADS=8 /tmp/solve_fixed both /tmp/pc1116_out
```

## Contents

- `submission/original/solve.cpp` — Verbatim original multi-problem driver (`tube()` for `pc == 1116` at lines 68–91; unrelated branches `fatigue`, `cluster`, and `packing` share the driver file and are unused for PC-001116).
- `submission/original/results_{0,1,2,3}.json.gz` — Verbatim raw archived production shards (`256` replicas each, `1,024` total, compressed deterministically with `gzip -n -9`).
- `submission/solve_fixed.cpp.gz` — Repaired C++17 DOPRI5 Pom-Pom / ML98 / D-Pom-Pom / XPP / Rolie-Poly solver with `O(tau_b)` shear horizon for `ml98`/`dpompom`, `1/|1 - 2 Wi_b|` near-critical extension horizon, `exact_ml98_dpompom_ss()` cross-check, and exact cap slope-jump diagnostic (zero warnings under `-Wall -Wextra -Wpedantic -Werror`).
- `submission/suite_results.json` — Analytic transient, Euler convergence, linear limits, trace test, flow curves, exact cap slope jumps (`cap_slope_jump_Wi30`, `archive_cap_jump_stats`), FD grid-refinement table (`fd_refinement_Wi30`), dilution ablation, 6-mode XPP outputs, and `ml98_dpompom_shear_ss_crosscheck`.
- `submission/archive_audit.json.gz` — Full 1,024-case × 2-branch × 4-model RK45 audit table (all 8,192 branches converged; `exact_sig` populated for `direct_hard`, `ml98`, and `dpompom`).
- `submission/orig_archive_ends.json.gz` — Compact end-of-branch snapshot extracted from `original/results_{0..3}.json.gz` (cross-checked element-by-element against the raw shards in `verify.py`).
- `submission/archive_summary.json` — Per-shard and per-model summary statistics (using exact cap slope-jump metrics).
- `submission/manifest.json` — SHA-256 checksums, byte sizes, and descriptions for all 10 submission files (`revision-2`).
- `verify.py`, `verify.sh`, `check_output.txt`, `log.md` — Independent stdlib verifier (11/11 check groups, including closed-form `ml98`/`dpompom` steady-state checks, and 12/12 tamper tests), deterministic runner, captured verification output, and chronological work log.

## References

- T. C. B. McLeish and R. G. Larson, *J. Rheol.* **42**, 81–110 (1998), [doi:10.1122/1.550933](https://doi.org/10.1122/1.550933)
- N. J. Inkson, T. C. B. McLeish, O. G. Harlen, and D. J. Groves, *J. Rheol.* **43**, 873–896 (1999), [doi:10.1122/1.551036](https://doi.org/10.1122/1.551036)
- R. J. Blackwell, T. C. B. McLeish, and O. G. Harlen, *J. Rheol.* **44**, 121–136 (2000), [doi:10.1122/1.551081](https://doi.org/10.1122/1.551081)
- W. M. H. Verbeeten, G. W. M. Peters, and F. P. T. Baaijens, *J. Rheol.* **45**, 823–843 (2001), [doi:10.1122/1.1380426](https://doi.org/10.1122/1.1380426)
- S. T. Milner and T. C. B. McLeish, *Macromolecules* **30**, 2159–2166 (1997), [doi:10.1021/ma961559f](https://doi.org/10.1021/ma961559f)
- R. G. Larson, *Macromolecules* **34**, 4556–4571 (2001), [doi:10.1021/ma000700o](https://doi.org/10.1021/ma000700o)
- T. C. B. McLeish, *Adv. Phys.* **51**, 1379–1527 (2002), [doi:10.1080/00018730210153216](https://doi.org/10.1080/00018730210153216)
- A. E. Likhtman and R. S. Graham, *J. Non-Newtonian Fluid Mech.* **114**, 1–12 (2003), [doi:10.1016/S0377-0257(03)00114-9](https://doi.org/10.1016/S0377-0257(03)00114-9)
- C. Das, N. J. Inkson, D. J. Read, M. A. Kelmanson, and T. C. B. McLeish, *J. Rheol.* **50**, 207–234 (2006), [doi:10.1122/1.2167487](https://doi.org/10.1122/1.2167487)
- D. J. Read, D. Auhl, C. Das, J. den Doelder, M. Kapnistos, I. Vittorias, and T. C. B. McLeish, *Science* **333**, 1871–1874 (2011), [doi:10.1126/science.1207060](https://doi.org/10.1126/science.1207060)
- G. Ianniruberto, A. Brasiello, and G. Marrucci, *Macromolecules* **45**, 8058–8066 (2012), [doi:10.1021/ma301368d](https://doi.org/10.1021/ma301368d)
- C. Das, D. J. Read, D. Auhl, M. Kapnistos, J. den Doelder, I. Vittorias, and T. C. B. McLeish, *J. Rheol.* **58**, 737–757 (2014), [doi:10.1122/1.4869485](https://doi.org/10.1122/1.4869485)
- F. Snijkers, R. Pasquino, P. D. Olmsted, and D. Vlassopoulos, *J. Phys.: Condens. Matter* **27**, 473002 (2015), [doi:10.1088/0953-8984/27/47/473002](https://doi.org/10.1088/0953-8984/27/47/473002)
- Y. Masubuchi, *Polym. J.* **58**, 1243–1255 (2026), [doi:10.1038/s41428-026-01206-0](https://doi.org/10.1038/s41428-026-01206-0)

## License

Code is provided under Apache-2.0; text and data under CC BY 4.0.
