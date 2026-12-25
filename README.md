# PC-001116: Audit, Repair, and Constitutive-Closure Extension of the Single-Mode Pom-Pom ODE Solver

**Problem:** [PC-001116](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1116) — *Predicting the nonlinear rheology of entangled branched polymers from molecular architecture*  
**Claim:** `partial result` (numerical audit, bug repair, and comparative constitutive benchmark of the exploratory single-mode `tube()` Pom-Pom ODE baseline; does **not** solve the open frontier problem of parameter-free prediction of arbitrary branched polymer melts without architecture-specific fitting).

## Summary of Bugs Found & Fixed

An audit of the 4 archived production shards (`1,024` replicas: `arms = 2..6`, `rate = 10^{-3}..10^{1.75}`, `arm_Z in [0.5, 3.5]`, `dilution in {1, 4/3}`, `hop in {0.025, 1}`, shear + uniaxial extension) and the original single-mode C++ solver (`tube()`) uncovered five concrete numerical/constitutive defects, all addressed in [`submission/solve_fixed.cpp.gz`](submission/solve_fixed.cpp.gz):

| # | Defect in original `tube()` | Quantitative impact in archived 1,024-replica dataset | Fix in `solve_fixed.cpp.gz` |
|---|---|---|---|
| 1 | **Non-steady-state stop condition** `stop = 12/rate` ignores `tau_arm` and `tau_back` | **555/1,024** shear branches (`54.2%`) are `>1%` from steady state (**465** `>10%`, **272** `>100%`). Worst case (shard 1, rep 74: `arms=6`, `rate=3.162`, `arm_Z=3.258`, `dil=4/3`, `hop=0.025`): `sigma_xy = 8.022` (`lambda = 5.731`) vs exact steady state `0.075008` (`lambda = 1.577`) — **10,595.3% error (107× too high)**. In extension, **8/1,024** are `>1%` off (worst: shard 3, rep 244, **15.92%**). | Adaptive horizon `ss_horizon()` covering both `O(tau_b)` at low `Wi_b` and `O(tau_arm)` stretch relaxation at high `Wi_b`, plus dimensionless residual monitoring. |
| 2 | **1st-order forward Euler** (`dt = min(0.01/rate, 0.015*arm)`) | Matched-timestamp transient error during extensional startup reaches **14.951% in `S_yy`** (`1.936%` in stress, `0.989%` in stretch) on shard 1, rep 198 (`Wi_b = 1.249e6`), converging at exact 1st order (`0.951 -> 0.976 -> 0.988 -> 0.994`). | Adaptive **Dormand–Prince RK45** (`rtol=1e-9..1e-12`) with explicit `c = K:S` contraction, full `(xx,yy,zz,xy)` tensor, and analytic 3×3 SPD eigenvalue checks. |
| 3 | **6-digit `defaultfloat` JSON truncation** (missing `setprecision`) | Creates **133 spurious `S_zz = 1 - S_xx - S_yy < 0` points** in shard 1 (reps 192 & 198, down to `-2.43e-7`) and **7,587** extension points with `|S_xx + 2 S_yy - 1| > 1e-6`, even though internal `tr(S)-1` is `~1.5e-15` and `S_zz > 0`. | 15-digit JSON output; all 8,192 repaired branches maintain `min_eig(S) >= 0` (`direct_hard` min `8.90e-8`, `xpp` min `2.63e-10`) and `|tr(S)-1| <= 5.8e-15`. |
| 4 | **Hard stretch cap kink & missing `N1`, `N2`, viscosity, Trouton diagnostics** | Hard `clamp(stretch, 1, arms)` creates a discontinuous slope kink in startup extension (`kink_ex = 0.921` for `direct_hard`, `1.298` for `ml98` at `Wi_b=30, q=4, tau_b/tau_s=10`); `S_yy == S_zz` forces `N2 == 0` identically. | Event-aware cap stepping for hard-cap baselines plus smooth **drag-strain-coupled D-Pom-Pom** (Blackwell et al. 2000) and **XPP** (Verbeeten et al. 2001): `kink_ex` drops **88×–123×** to `0.0105`, and XPP yields exact linear-limit `N2/N1 = -alpha/2`. |
| 5 | **Constitutive closure & hierarchical-mapping simplifications** | Original `tube()` solves the constant-trace direct-`S` closure (the `alpha=0, tau_s -> 0` orientation limit of XPP), **not** exact McLeish–Larson (1998) `S = A/tr(A)` (median **89.5%** difference in steady shear stress, `Wi_b^{-1/3}` vs `Wi_b^{-1}`). `arm = exp(0.75*Z_a)` also omits dynamic-dilution dependence (Milner–McLeish 1997 gives `U(1) = 15 Z_a / [4(1+alpha)(2+alpha)]`, a **4.17×** ratio in `tau_a` between `alpha=1` and `4/3` at `Z_a=10`). | Implements 5 closures side by side (`direct_hard`, overflow-free `ml98`, `dpompom`, `xpp`, linear `q=1` `roliepoly`), Milner–McLeish `tau_a(alpha)` ablation, and an illustrative 6-mode hierarchical XPP spectrum. |

> **Note on a checked-and-refuted hypothesis:** We explicitly tested whether writing `c = rate*(1.5*S_xx - 0.5)` instead of `c = rate*(S_xx - 0.5*(S_yy+S_zz))` destabilizes trace perturbations `delta = tr(S)-1` in extension. Linearizing gives `d(delta)/dt = -(rate + 2c + 1/tau_b)*delta`, which is **trace-damping** (`amp = 0.0073x` vs `0.0541x` for exact `K:S` over strain `2.0`). We still use explicit `K:S` for 3D generality, without claiming instability.

## Key Verification & Benchmark Numbers

- **Exact closed-form `ml98` transient benchmark** (`Wi_b = 0.2, 0.5, 1.5, 3.0, 20.0`, shear & extension, using overflow-free `r = 3/tr(A)` ODE): `max|dS| <= 1.223e-12`, `max|tr(S)-1| <= 4.441e-16`.
- **Exact analytic `direct_hard` steady state** (quadratic in extension, cubic in shear) across all `2,048` archive branches: `max rel err = 1.85e-5` (`resid_ss <= 9.52e-7`).
- **Linear viscoelastic limits (`Wi_b = 10^{-3}`):** all 5 models yield `eta_0 = 1.00000`, `eta_E0 = 3.003`, `Tr = 3.003` (`-> 3.000` as `Wi_b -> 0`), `N1/Wi_b^2 = 2.00000`, and XPP yields `N2/N1 = -0.050000` (`alpha=0.10`) and `-0.125000` (`alpha=0.25`).
- **Archive-wide constitutive sensitivity (1,024 cases at steady state):**
  - `ml98` vs `direct_hard`: shear median `89.5%` (p90 `99.9%`), extension median `0.6%` (p90 `34.3%`, max `125.0%`).
  - `dpompom` vs `direct_hard`: shear median `89.6%`, extension median `33.7%` (p90 `556.6%`, max `1187.5%`; median `kink_ex` drops `0.519 -> 0.096`).
  - `xpp (alpha=0.10)` vs `direct_hard`: shear median `5.3%` (p90 `79.1%`), extension median `13.7%` (p90 `556.6%`; median `kink_ex` drops `0.519 -> 0.113`).
- **Linear-chain `q=1` benchmark (`roliepoly`, CCR `beta=1, delta=-1/2`):** strictly monotonic steady shear across `Wi_b in [0.01, 300]`, and expected FENE-less unbounded extensional stretch at `Wi_R = Wi_b/10 >= 1` (`Wi_b = 30, 100, 300`).
- **Illustrative 6-mode hierarchical XPP spectrum** (not fitted to a specific polymer): strictly monotonic shear stress (`0.0016 -> 0.5642` over `rate in [1e-4, 30]`, `855×` shear thinning from `eta_0 = 16.092`), extensional strain-hardening hump (`eta_E = 21.46 -> 34.09 -> 4.47`), and negative `N2/N1` (`-0.0408` to `-0.0025`).

## What Remains Open

Single-mode and phenomenologically parameterized multimode Pom-Pom/XPP equations do **not** resolve the core open question of PC-001116: deriving nonlinear shear and extensional rheology of arbitrary entangled branched topologies (stars, combs, H, branch-on-branch) from linear-chain parameters alone with one universal dynamic-dilution exponent `alpha`, hopping factor `p^2`, monomeric friction reduction (Ianniruberto et al. 2012), and quantitative agreement against model-polymer experiments and shear-banding onset.

## Reproduction

```bash
# 1. Verify bundled results and SHA-256 digests (pure Python 3 stdlib, deterministic)
bash verify.sh

# 2. Run 8 tamper-detection tests
PYTHONDONTWRITEBYTECODE=1 python3 verify.py --tamper-test

# 3. Optional: recompile and rerun the C++17 solver (~1.1 s on 8 OpenMP threads)
gzip -dc submission/solve_fixed.cpp.gz > /tmp/solve_fixed.cpp
g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror -fopenmp /tmp/solve_fixed.cpp -o /tmp/solve_fixed
OMP_NUM_THREADS=8 /tmp/solve_fixed both /tmp/pc1116_out
```

## Contents

- `submission/solve_fixed.cpp.gz` — Repaired C++17 DOPRI5 Pom-Pom / ML98 / D-Pom-Pom / XPP / Rolie-Poly solver (zero warnings under `-Wall -Wextra -Wpedantic -Werror`).
- `submission/suite_results.json` — Analytic transient, Euler convergence, linear limits, trace test, flow curves, kink test, dilution ablation, and 6-mode XPP outputs.
- `submission/archive_audit.json.gz` — Full 1,024-case × 2-branch × 4-model RK45 audit table.
- `submission/orig_archive_ends.json.gz` — Compact end-of-branch snapshot of the 1,024 archived replicas used for independent offline verification.
- `submission/archive_summary.json` — Per-shard and per-model summary statistics.
- `verify.py`, `verify.sh`, `check_output.txt`, `log.md` — Independent stdlib verifier, deterministic runner, captured verification output, and chronological work log.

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
