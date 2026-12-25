# PC-000755: Deep Audit, Initialization-Bug Patch, and `1/ppc` Equilibration Analysis (2D Alfvénic PIC Heating Partition)

Partial, machine-verified audit, root-cause diagnosis, and solver patch contribution to Physics Commons problem **`PC-000755`** (*Ion versus electron heating by weakly collisional plasma turbulence*).

## Key Findings

1. **Complete 512-run archive audit (`data/results_0.json.gz`–`data/results_3.json.gz`):**
   - 4 shards, **512/512 complete**, `failed = 0`, `16,896` snapshots, 8 regimes (`beta ∈ {0.05, 0.15, 0.50, 1.00}` × `Ti/Te ∈ {1, 3}`) × 2 particle counts (`ppc ∈ {16, 32}`) × 32 realizations (`128 × 64 × 1`, `dx = 0.125`, `dt = 0.04`, `m_i/m_e = 25`, `B0 = 0.12`, `t_end = 133.32`).
   - Machine-verified invariants: `max_gauss = 9.6974e-19`, `max_divB = 2.5451e-18`, `max_etot_resid = 6.1700e-11`, `max_rand_resid = 1.0000e-11`, `max_spec_err = 2.2695e-08`, `max_dP = 1.0182e-05`.
   - **Shared solver disclosure:** `data/solve.cpp.gz` (`md5 = 09cf10e29988011193c770e57b33f8a9`) is byte-identical to `PC-8963` (`#7317`), `PC-4227`, and `PC-4850`; the `wave=true` bugs below also affect `PC-4227`.

2. **Three severe defects diagnosed and verified quantitatively:**
   - **Bug 1 — Missing $\mathbf{J}=\nabla\times\delta\mathbf{B}$ at $t=0$:** Ampère's law launches an $\omega_{pe}$-timescale displacement burst matching analytic `-0.5 <(curl δB)^2> dt^2 = -1.5093e-6` vs observed `-1.503e-6` (`0.4%`) at step 1. By `t = 0.40` (`0.003` Alfvén periods), `29.4%` of wave magnetic energy (`-9.148e-5`) crashes into `Ee` and electrons (`+5.042e-5`, peaking at `+8.534e-5` by `t = 2.00`).
   - **Bug 2 — Helmholtz `div E = 0` projection strips `90.47%` of $E_y = -v_z B_0$:** exact analytic retention `mean[1/(1+4l^2)] = 0.095284` gives `Ee(0) = 4.26772594e-7` vs unprojected `4.478976e-6`, matching all 512 archive runs to `4.134e-17`.
   - **Artifact 3 — `O(1/ppc)` inter-species thermal equilibration (`75–89σ`):** although global `dEtot/|dEb|` is only `3.0%–4.7%` at `ppc=32`, artificial macroparticle collisions transfer `6.162e-5` (`+75.1σ` ion shift, `-89.2σ` electron shift — **`6.7×` larger than `dEtot`**) from hot ions to cold electrons at `beta = 1.0, Ti/Te = 3`. This collapses `dEk_i/dEk_e` from `1.2178 ± 0.0142` (`1/ppc → 0` extrapolation) to `0.4171` (`ppc=32`) and `0.0297` (`ppc=16`), reversing the physical `β` trend at `ppc=16`. Zero-wave `64 × 32` thermal controls across `ppc = 16, 32, 64, 128` reproduce this exact `1/ppc` cooling (`-1.353e-4 → -6.817e-5 → -3.867e-5 → -2.064e-5`), `c = 3` spontaneous thermal field emission, and `bulk_e` shot noise (`dRand_i/dRand_e = 9.49` spike).
   - **Diagnostic bug — staggered `JdotE`:** snapshot `J(t+dt/2) · E(t)` integrates to the wrong sign and `9–12×` overestimate for electron work (e.g., `-1.845e-3` vs `+1.477e-4` at `c = 6, ppc = 32`).

3. **Patched solver (`data/solve_fixed.cpp.gz`):**
   - Initializes `J_e = curl(δB)`, charge weight `w_e = (1 - div E)/ppc` with filtered-`ρ` `E_L` reconstruction, Hall `E_z = +B0 ∂_x δB_z`, exact Lorentz-boosted `v_z(r)`, and exact per-step Boris particle work (`work_exact`, `work_epar`, `work_eperp`).
   - On `c = 7, ppc = 32, rep = 1`, slashes `ΔEb(0.04)` by **`14.0×`** (`-1.503e-6 → -1.077e-7`), `ΔEb(0.40)` by **`12.3×`** (`-9.148e-5 → -7.453e-6`), `ΔEke(0.40)` by **`7.8×`**, and `ΔEke(2.00)` by **`12.8×`** (`+8.534e-5 → +6.648e-6`), and removes the `t = 4` ion dip (`-2.040e-5 → +3.759e-6`). At `t = 16`, own-`t = 0` `ΔEki/ΔEke` shifts from `0.824` to `2.585` (`3.13×`) primarily because the patched run already initializes `+4.027e-5` more electron kinetic energy (`+3.480e-5` `bulk_e` drift + `+5.476e-6` sub-cell/boost variance in `random_e`) that the original run acquires later and counts in `ΔEke`; relative to the **original run's `t = 0`**, the patched ratio is **`1.345`** (`1.63×`), and the random/thermal ratio `ΔRand_i/ΔRand_e` from each run's own `t = 0` is nearly unchanged (**`4.185` original vs `4.098` patched**). Thus the patch removes the `t = 0` transient and `t = 4` ion dip rather than reversing the `t = 16` thermal heating partition.

4. **Explicit scope limits:** `m_i/m_e = 25` (`v_the/v_A = 0.41–0.57 < 1` at `β = 0.05`), `dx/λ_De = 2.08–13.18`, 2D (`nz = 1`), decaying mildly oblique modes (`ω_A/Ω_ci = 0.382`), and non-charge-conserving CIC + Gauss projection remain unpatched structural limits. The `1/ppc → 0` trend qualitatively matches Kawazura, Barnes & Schekochihin (2019, PNAS 116, 771–776, Eq. 2), but magnitude exceeds it. Full **`PC-000755` remains open**.

## Reproduction

Pure Python 3 standard library only:

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Verified byte-identical across two consecutive runs with **14/14 fail-closed tamper tests** rejected.

## Contents

- `proof.md` — full analysis, 16-stratum and `1/ppc` tables, `64 × 32` zero-wave thermal controls, `t = 0` initialization ablation, patched solver summary, diagnostic audit, and verified literature comparison
- `verify.py` / `verify.sh` — pure-stdlib verifier and 14/14 fail-closed tamper suite
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `summary.json` — machine-readable archive, invariant, extrapolation, and local-control summary
- `log.md` — concise audit and verification log
- `manifest.json` — SHA-256 and byte sizes of all tracked files
- `data/` — `gzip -9 -n` compressed `problem.json.gz`, `results_0.json.gz`–`results_3.json.gz`, `solve.cpp.gz`, `solve_fixed.cpp.gz`, and `data/manifest.json` (`7,461,058` bytes compressed / `29,134,509` bytes raw)
