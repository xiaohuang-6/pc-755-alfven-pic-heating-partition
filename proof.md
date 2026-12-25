# PC-000755: Deep Audit, Initialization-Bug Patch, and `1/ppc` Equilibration Analysis for 2D Alfvénic PIC Heating Partition

## 1. Scope and Problem Statement

Physics Commons problem **`PC-000755`** (*Ion versus electron heating by weakly collisional plasma turbulence*, posed via Howes 2024, J. Plasma Phys. 90, 905900504, [arXiv:2402.12829](https://arxiv.org/abs/2402.12829)) asks what measurable large-scale plasma and turbulence parameters determine the ion-to-electron heating-rate ratio $Q_i/Q_e$ and which kinetic energy-transfer channels (wave–particle resonances, stochastic heating, reconnection) operate in each regime of a magnetized, nonrelativistic, weakly collisional electron–ion plasma.

This submission is a **partial result** and **does not resolve full `PC-000755`**. It provides:
1. A machine-verified audit of a 512-run 2D relativistic spectral-Maxwell PIC archive (`4` shards, `512/512` complete, `16,896` snapshots, `data/results_0.json.gz`–`data/results_3.json.gz`).
2. Quantitative proof of **three severe defects** in the archived `wave=true` configuration and solver (`data/solve.cpp.gz`):
   - **Defect A (Initialization bug — missing $\mathbf{J}=\nabla\times\delta\mathbf{B}$):** omitting the oblique Alfvén wave current launches an $\omega_{pe}$-timescale vacuum displacement burst that destroys `29.4%` of the initial wave magnetic energy and dumps `+5.04e-5` into electrons within `t = 0.40` (`0.003` Alfvén periods, peaking at `+8.53e-5` by `t = 2.00`).
   - **Defect B (Initialization bug — Helmholtz projection removes `90.47%` of $E_y$):** projecting $\nabla\cdot\mathbf{E}=0$ with zero initial charge separation annihilates `90.4716%` of the motional electric field $E_y = -v_z B_0$ while retaining the unprojected particle drift $v_z$ (evaluated at cell corners rather than particle positions).
   - **Defect C (`O(1/ppc)` inter-species thermal equilibration — up to `75–89σ`):** even when global energy drift looks modest (`dEtot/|dEb| = 3.0%–4.7%` at `ppc=32`), artificial finite-macroparticle collisions (Okuda & Birdsall 1970) transfer energy from hot ions to colder electrons at `T_i/T_e = 3` (`6.3–9.1×` larger than `dEtot`!), collapsing `dEk_i/dEk_e` at `beta = 1.0, Ti/Te = 3` from `1.2178 ± 0.0142` (`1/ppc → 0` extrapolation) to `0.4171` (`ppc=32`) and `0.0297` (`ppc=16`).
3. Diagnostic audit showing that the legacy half-step-staggered `JdotE` snapshot diagnostic integrates to the **wrong sign and `9–12×` overestimate** for electron work, and that `bulk_e` carries `O(1/ppc)` thermal shot noise that inflates `dRand_i/dRand_e` up to `9.49` at `beta = 1.0, Ti/Te = 1, ppc = 16`.
4. A patched reference solver **`data/solve_fixed.cpp.gz`** that fixes Defects A, B, and the staggered work diagnostic (exact per-step Boris particle work), verified in local compiled runs.

### Shared-Solver Disclosure

`data/solve.cpp.gz` (`10,803` bytes uncompressed, MD5 `09cf10e29988011193c770e57b33f8a9`, SHA-256 `f43656dbda721baee2961cadf6a0d6cb3a0f2510bede960bf29fa8dc17764c24`) is **byte-identical** to the solver archived in `PC-8963` (issue `#7317`, where the Harris-sheet `!wave` branch was audited), as well as `PC-4227` and `PC-4850`. Because `PC-4227` shares the exact same `wave=true` initialization branch, Defects A and B directly affect `PC-4227` as well.

---

## 2. Archived Model, Normalization, and Numerical Invariants

Units set $c = \varepsilon_0 = \mu_0 = m_i = q_i = n_0 = 1$. Every run uses:
- Grid: `128 × 64 × 1` (`dx = 0.125 = 0.625 d_e`, $L_x = 16\,d_i$, $L_y = 8\,d_i$), `dt = 0.04`, `m_i/m_e = 25`, `B0 = 0.12` (along $\hat{x}$), `guide = 0`, `imbalance = 0`.
- Relativistic Alfvén speed: $v_A = B_0/\sqrt{1 + B_0^2 + m_e/m_i} = 0.116863$. Fundamental frequencies: $\Omega_{ci} = 0.12$, $\Omega_{ce} = 3.0$, $\omega_{pe} = 5.0$ ($\omega_{pe}\Delta t = 0.20$).
- Initial wave spectrum: 6 oblique counterpropagating modes $l \in \{1,2,3\}$, $s \in \{-1,+1\}$ with $k_x = \pm\pi/8 = \pm 0.392699\,d_i^{-1}$, $k_y = l\pi/4$, $\omega_A = k_x v_A = 0.045892 = 0.382\,\Omega_{ci}$, amplitude $a = 0.12 B_0 = 0.0144$:
  $$\delta B_z(x,y) = \sum_{l=1}^3\sum_{s=\pm 1} a\cos(l k_y y + s k_x x + 2.13 l s + 0.38\,\mathrm{rep}), \qquad v_z = \sum_{l,s} s\,a\cos(\cdots), \qquad E_y^{\text{unproj}} = -B_0 v_z.$$
- Control matrix: `8` parameter combinations (`beta ∈ {0.05, 0.15, 0.50, 1.00}` × `Ti/Te ∈ {1, 3}`) × `2` particle counts (`ppc ∈ {16, 32}`, alternating by `rep % 2`) × `32` realizations = **512 runs**, evolved to $t_{\text{end}} = 133.32 \approx L_x/B_0$ (`3,333` steps, `33` snapshots). Total plasma beta satisfies $\beta = 2(T_i+T_e)/B_0^2$, so $\beta_i = \beta \tau/(1+\tau)$ with $\tau = T_i/T_e$.

Machine-verified invariants across all **512/512 complete runs (`failed = 0`, `16,896` snapshots, zero `NaN`/`Inf`)**:
- `max_gauss = 9.6974e-19`, `max_divB = 2.5451e-18` (projected filtered-source spectral equations; not exact trajectory continuity).
- `max |Etot - (Eb + Ee + Ek_i + Ek_e)| = 6.1700e-11`.
- `max |random - (kinetic - bulk)| = 1.0000e-11`.
- `max |sum(spectrum) - 1.0| = 2.2695e-08` (exact uniform unit density).
- `max |P(t) - P(0)|_2 = 1.0182e-05`.
- Exact analytic initial energies verified across all 512 runs:
  - $E_b(0) = \frac{1}{2}B_0^2 + \frac{3}{2}a^2 = 0.007511040$ (`max_err = 0.000e+00`), with wave magnetic energy $E_{b,\text{wave}} = 3.1104\times 10^{-4}$.
  - Unprojected motional electric energy $E_{e,\text{unproj}}(0) = \frac{1}{2}B_0^2(3a^2) = 4.478976\times 10^{-6}$.
  - After Helmholtz projection $\mathbf{E}_k \leftarrow \mathbf{E}_k - \hat{\mathbf{k}}(\hat{\mathbf{k}}\cdot\mathbf{E}_k)$, mode retention is $k_x^2/(k_x^2+l^2 k_y^2) = 1/(1+4l^2) \in \{1/5, 1/17, 1/37\}$, mean **`0.095284`** (`90.4716%` lost!), giving $E_{e,\text{proj}}(0) = 4.26772594\times 10^{-7}$ (`max_err = 4.134e-17` across all 512 runs).

---

## 3. Complete 16-Stratum Archive Results and `1/ppc` Scaling

| `c` | $\beta$ | $T_i/T_e$ | $\beta_i$ | `ppc` | $\Delta E_b$ | $\Delta E_e$ | $\Delta E_{\text{tot}}$ | $\Delta E_{\text{tot}}/|\Delta E_b|$ | $\Delta E_{k,i}$ | $\Delta E_{k,e}$ | $\Delta E_{k,i}/\Delta E_{k,e}$ | $\Delta E_{\text{rand},i}/\Delta E_{\text{rand},e}$ | $\int J_e\!\cdot\!E\,dt$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.05 | 1 | 0.0250 | 16 | -1.960e-4 | +1.645e-5 | +1.535e-5 | 7.83% | +2.820e-5 | +1.667e-4 | 0.1691 | 0.8256 | -1.441e-3 |
| 0 | 0.05 | 1 | 0.0250 | 32 | -1.970e-4 | +1.511e-5 | +8.294e-6 | 4.21% | +3.483e-5 | +1.554e-4 | 0.2242 | 0.9045 | -1.434e-3 |
| 1 | 0.15 | 1 | 0.0750 | 16 | -2.053e-4 | +1.710e-5 | +1.420e-5 | 6.92% | +4.089e-5 | +1.615e-4 | 0.2532 | 1.3924 | -1.491e-3 |
| 1 | 0.15 | 1 | 0.0750 | 32 | -2.047e-4 | +1.414e-5 | +7.271e-6 | 3.55% | +4.662e-5 | +1.512e-4 | 0.3083 | 1.4997 | -1.423e-3 |
| 2 | 0.50 | 1 | 0.2500 | 16 | -2.260e-4 | +2.627e-5 | +1.463e-5 | 6.47% | +6.149e-5 | +1.529e-4 | 0.4021 | 2.4579 | -6.270e-4 |
| 2 | 0.50 | 1 | 0.2500 | 32 | -2.280e-4 | +1.688e-5 | +7.339e-6 | 3.22% | +6.771e-5 | +1.508e-4 | 0.4490 | 2.2391 | -3.104e-4 |
| 3 | 1.00 | 1 | 0.5000 | 16 | -2.300e-4 | +4.140e-5 | +1.439e-5 | 6.26% | +8.017e-5 | +1.228e-4 | 0.6527 | 9.4885 | -1.414e-3 |
| 3 | 1.00 | 1 | 0.5000 | 32 | -2.401e-4 | +2.336e-5 | +7.158e-6 | 2.98% | +9.350e-5 | +1.304e-4 | 0.7171 | 3.5170 | -8.779e-4 |
| 4 | 0.05 | 3 | 0.0375 | 16 | -1.948e-4 | +1.759e-5 | +1.612e-5 | 8.27% | +4.515e-5 | +1.482e-4 | 0.3047 | 0.9673 | -1.673e-3 |
| 4 | 0.05 | 3 | 0.0375 | 32 | -1.967e-4 | +1.712e-5 | +9.025e-6 | 4.59% | +5.516e-5 | +1.334e-4 | 0.4135 | 1.1540 | -1.650e-3 |
| 5 | 0.15 | 3 | 0.1125 | 16 | -1.950e-4 | +1.828e-5 | +1.676e-5 | 8.60% | +4.312e-5 | +1.504e-4 | 0.2867 | 1.3411 | -1.388e-3 |
| 5 | 0.15 | 3 | 0.1125 | 32 | -1.954e-4 | +1.653e-5 | +8.792e-6 | 4.50% | +5.852e-5 | +1.291e-4 | 0.4532 | 1.7862 | -1.435e-3 |
| 6 | 0.50 | 3 | 0.3750 | 16 | -2.093e-4 | +2.226e-5 | +1.901e-5 | 9.08% | +2.183e-5 | +1.843e-4 | 0.1185 | 0.9894 | -1.876e-3 |
| 6 | 0.50 | 3 | 0.3750 | 32 | -2.082e-4 | +1.755e-5 | +9.771e-6 | 4.69% | +5.279e-5 | +1.477e-4 | 0.3575 | 1.8384 | -1.845e-3 |
| 7 | 1.00 | 3 | 0.7500 | 16 | -2.361e-4 | +2.772e-5 | +1.839e-5 | 7.79% | +6.536e-6 | +2.203e-4 | 0.0297 | 0.3479 | -3.471e-4 |
| 7 | 1.00 | 3 | 0.7500 | 32 | -2.409e-4 | +1.850e-5 | +9.206e-6 | 3.82% | +6.816e-5 | +1.634e-4 | 0.4171 | 1.7225 | -7.316e-5 |

### Linear `1/ppc → 0` Extrapolation and Regime Parameters

Using $f(0) = 2f(32) - f(16)$ (since numerical collisions and shot-noise drift scale as $1/\mathrm{ppc}$):

| `c` | $\beta$ | $T_i/T_e$ | $\Delta x/\lambda_{De}$ | $v_{\text{th},e}/v_A$ | $\Delta E_{\text{tot}}(16)/\Delta E_{\text{tot}}(32)$ | $\Delta E_{k,i}(32)-\Delta E_{k,i}(16)$ ($z$) | $\Delta E_{k,e}(32)-\Delta E_{k,e}(16)$ ($z$) | $(\Delta E_{k,i}/\Delta E_{k,e})_0$ | $(\Delta E_{\text{rand},i}/\Delta E_{\text{rand},e})_0$ | K19 Eq. (2) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.05 | 1 | 9.32 | 0.574 | 1.8511 | +6.632e-6 (+11.4σ) | -1.133e-5 (-21.9σ) | 0.2878 ± 0.0065 | 0.9915 ± 0.0092 | 0.0050 |
| 1 | 0.15 | 1 | 5.38 | 0.994 | 1.9527 | +5.729e-6 (+9.7σ) | -1.024e-5 (-22.6σ) | 0.3713 ± 0.0067 | 1.6060 ± 0.0080 | 0.0232 |
| 2 | 0.50 | 1 | 2.95 | 1.815 | 1.9930 | +6.221e-6 (+10.5σ) | -2.121e-6 (-4.7σ) | 0.4973 ± 0.0064 | 2.1056 ± 0.0112 | 0.1249 |
| 3 | 1.00 | 1 | 2.08 | 2.567 | 2.0109 | +1.333e-5 (+20.4σ) | +7.553e-6 (+10.9σ) | 0.7745 ± 0.0078 | 2.6533 ± 0.0189 | 0.3277 |
| 4 | 0.05 | 3 | 13.18 | 0.406 | 1.7862 | +1.001e-5 (+14.2σ) | -1.478e-5 (-39.9σ) | 0.5493 ± 0.0098 | 1.3822 ± 0.0140 | 0.0082 |
| 5 | 0.15 | 3 | 7.61 | 0.703 | 1.9069 | +1.540e-5 (+30.9σ) | -2.128e-5 (-56.9σ) | 0.6855 ± 0.0083 | 2.3695 ± 0.0109 | 0.0383 |
| 6 | 0.50 | 3 | 4.17 | 1.284 | 1.9452 | +3.096e-5 (+55.2σ) | -3.657e-5 (-71.3σ) | 0.7538 ± 0.0087 | 3.0010 ± 0.0209 | 0.2056 |
| 7 | 1.00 | 3 | 2.95 | 1.815 | 1.9980 | +6.162e-5 (+75.1σ) | -5.684e-5 (-89.2σ) | 1.2178 ± 0.0142 | 3.7499 ± 0.0315 | 0.5375 |

Three immediate findings emerge directly from the archive:
1. At $T_i/T_e = 3$, raw `ppc = 16` **inverts the physical trend** (`0.3047 → 0.2867 → 0.1185 → 0.0297` as $\beta$ rises) and `ppc = 32` flattens it (`0.4135 → 0.4532 → 0.3575 → 0.4171`), whereas `1/ppc → 0` extrapolation restores monotonic growth with $\beta_i$ (`0.5493 → 0.6855 → 0.7538 → 1.2178`).
2. The `32 - 16` shift at `c = 7` (`+6.162e-5` ions, `-5.684e-5` electrons) is **`6.7×` larger than `dEtot` (`+9.206e-6`)** and grows strictly linearly in time across `t ∈ [33.32, 133.32]` (OLS slope shift `+4.242e-7` ions vs `-4.699e-7` electrons, sum `-4.572e-8` matching `dEtot` slope shift `-6.894e-8`).
3. At `β = 0.05` (`dx/λ_De = 9.32, 13.18`), `dEtot(16)/dEtot(32)` drops to `1.8511` and `1.7862` (extrapolated floor `+1.235e-6`, `+1.929e-6`), consistent with under-resolved Debye-length self-heating, whereas at `β = 1.0` (`dx/λ_De = 2.08, 2.95`), `dEtot(16)/dEtot(32) = 2.0109, 1.9980` (floor statistically zero).

---

## 4. Zero-Wave Thermal Controls (`64 × 32`, `ppc = 16, 32, 64, 128`, `t = 133.32`)

To isolate pure numerical heating and inter-species collisions from wave physics, we ran zero-wave uniform thermal plasmas ($\delta\mathbf{B}=0$, $\mathbf{E}=0$, $\mathbf{v}_0=0$) at identical `dx = 0.125`, `dt = 0.04`, `B0 = 0.12`, `m_i/m_e = 25` on `64 × 32` grids up to `t = 133.32`:

| `c` | $\beta$ | $T_i/T_e$ | `ppc` | $\Delta E_{\text{tot}}$ | $\Delta E_{k,i}$ | $\Delta E_{k,e}$ | $\Delta E_e$ | $\Delta E_b$ | $\Delta E_{\text{bulk},e}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.05 | 1 | 16 | +1.377e-5 | +5.388e-7 | +1.009e-5 | +2.641e-6 | +4.996e-7 | +7.918e-6 |
| 0 | 0.05 | 1 | 32 | +6.779e-6 | +3.890e-7 | +5.056e-6 | +1.145e-6 | +1.886e-7 | +3.992e-6 |
| 0 | 0.05 | 1 | 64 | +3.857e-6 | +1.164e-7 | +2.714e-6 | +9.247e-7 | +1.019e-7 | +2.064e-6 |
| 0 | 0.05 | 1 | 128 | +1.762e-6 | +6.402e-8 | +1.311e-6 | +3.377e-7 | +4.947e-8 | +1.003e-6 |
| 3 | 1.00 | 1 | 16 | +1.018e-5 | -1.501e-5 | -3.235e-5 | +3.466e-5 | +2.288e-5 | +1.042e-4 |
| 3 | 1.00 | 1 | 32 | +7.923e-6 | -6.736e-6 | -1.491e-5 | +1.682e-5 | +1.275e-5 | +5.150e-5 |
| 3 | 1.00 | 1 | 64 | +3.203e-6 | -5.623e-6 | -5.494e-6 | +8.232e-6 | +6.089e-6 | +2.614e-5 |
| 3 | 1.00 | 1 | 128 | +1.759e-6 | -2.434e-6 | -2.791e-6 | +4.073e-6 | +2.911e-6 | +1.271e-5 |
| 4 | 0.05 | 3 | 16 | +1.390e-5 | -5.178e-6 | +1.599e-5 | +2.751e-6 | +3.454e-7 | +5.179e-6 |
| 4 | 0.05 | 3 | 32 | +8.705e-6 | -2.722e-6 | +9.920e-6 | +1.342e-6 | +1.655e-7 | +3.313e-6 |
| 4 | 0.05 | 3 | 64 | +3.569e-6 | -1.497e-6 | +4.370e-6 | +6.175e-7 | +7.799e-8 | +1.340e-6 |
| 4 | 0.05 | 3 | 128 | +1.831e-6 | -8.706e-7 | +2.262e-6 | +3.977e-7 | +4.170e-8 | +6.323e-7 |
| 7 | 1.00 | 3 | 16 | +1.543e-5 | -1.353e-4 | +1.190e-4 | +1.900e-5 | +1.277e-5 | +6.295e-5 |
| 7 | 1.00 | 3 | 32 | +1.087e-5 | -6.817e-5 | +6.316e-5 | +9.332e-6 | +6.544e-6 | +3.056e-5 |
| 7 | 1.00 | 3 | 64 | +4.878e-6 | -3.867e-5 | +3.551e-5 | +4.882e-6 | +3.160e-6 | +1.608e-5 |
| 7 | 1.00 | 3 | 128 | +2.256e-6 | -2.064e-5 | +1.901e-5 | +2.278e-6 | +1.603e-6 | +7.538e-6 |

Every anomaly in the 512-run archive is quantitatively reproduced without any wave present:
- **Numerical ion-to-electron Coulomb equilibration (`c = 7`):** `dEki` scales cleanly as `1/ppc` (`ppc × dEki = -2.17e-3, -2.18e-3, -2.48e-3, -2.64e-3`), is **`6.3–9.1×` larger than `dEtot`**, and its `32 - 16` shift (`+6.717e-5`) matches the archive shift (`+6.162e-5`) to within `9%` (`archive/thermal = 0.917`). Even at `ppc = 128`, artificial cooling (`-2.064e-5`) remains `~30%` of the archive's `ppc=32` `dEk_i`.
- **Spontaneous thermal field emission (`c = 3`):** with `T_i = T_e`, particles radiate `O(1/ppc)` fluctuation field energy ($\Delta E_e + \Delta E_b = +5.75\times 10^{-5}$ at `ppc=16`, halving cleanly to $+7.0\times 10^{-6}$ at `ppc=128`), draining **both** species (`dEki = -1.501e-5, dEke = -3.235e-5` at `ppc=16`) — explaining why archive `c = 3` is the unique case where `dEk_e` *increases* from `ppc=16` to `ppc=32` (`+7.553e-6`, `+10.9σ`).
- **Low-$\beta$ finite-grid electron self-heating (`c = 0, 4`):** at `dx/λ_De = 9.32`, `c = 0` sends `~73–75%` of `dEtot` into electrons (`dEke/dEki ≈ 13–23×`).
- **Spurious `bulk_e` thermal shot noise:** `dBe` halves cleanly as `2.00×` per doubling of `ppc` and matches the archive `bulk_e(t_f)` difference `16 - 32` at `β = 1.0` to `0.5%` (`c = 3`: `5.27e-5` vs `5.24e-5`) and `2.5%` (`c = 7`: `3.24e-5` vs `3.16e-5`). Subtracting this shot-noise floor from `kinetic_e` collapses `dRand_e` at `c = 3, ppc = 16` and creates the spurious `dRand_i/dRand_e = 9.4885` spike.

---

## 5. Exact First-Principles Analysis of `t = 0` Initialization Bugs and `solve_fixed.cpp.gz`

Even in the `1/ppc → 0` limit, the archived `wave=true` runs do **not** evolve a clean Alfvén wave because `solve.cpp` sets `J = 0` and projects `div E = 0` at `t = 0`.

### Analytic Prediction vs Observed Step-1 Crash

Because $\delta B_z(x,y)$ varies strongly in $y$, $\nabla\times\delta\mathbf{B} = (\partial_y \delta B_z, -\partial_x \delta B_z, 0)$ has RMS squared:
$$\langle(\partial_y \delta B_z)^2\rangle = \sum_{l=1}^3 (l k_y)^2 a^2 = 1.7907\times 10^{-3}, \qquad \langle(\partial_x \delta B_z)^2\rangle = 3 k_x^2 a^2 = 9.593\times 10^{-5}.$$
With $\mathbf{J}(0)=0$, Ampère's law $\partial_t\mathbf{E} = \nabla\times\delta\mathbf{B}$ drives a vacuum displacement field at rate $O(c\,k_y\,\delta B_z)$ rather than $O(v_A k_x \delta B_z)$, predicting step-1 magnetic energy loss:
$$\Delta E_b(t=\Delta t) \approx -\tfrac{1}{2}\langle|\nabla\times\delta\mathbf{B}|^2\rangle\Delta t^2 = -1.5093\times 10^{-6}.$$
Observed `MODE 0` (original `solve.cpp`, `c = 7, rep = 1, ppc = 32`): **`-1.503e-6` (`0.4%` agreement)**. By `t = 0.40` (10 steps = `2 ω_pe^-1` = `0.003` Alfvén periods), electrons rush to screen $E_x$, destroying **`-9.148e-5` (`29.4%` of $E_{b,\text{wave}}$)** and dumping **`+5.042e-5`** into electrons (`+8.534e-5` by `t = 2.00`).

### Ablation Comparison (`128 × 64`, `c = 7`, `ppc = 32`, `rep = 1`)

- **MODE 0 (original `data/solve.cpp.gz`):** `J = 0`, `div E = 0`, corner `v_z`.
- **MODE 2 (toggle of `data/solve_fixed.cpp.gz`):** `div E = 0` fixed via `w_e = (1 - div E)/ppc` + filtered-`ρ` `E_L` reconstruction + `v_z(r)`, still `J = 0`, `E_z = 0`.
- **MODE 4 (toggle of `data/solve_fixed.cpp.gz`):** `J_e = curl(δB)` (`v_e = (-∂_y δB_z, +∂_x δB_z, v_z)`) + `w_e = (1 - div E)/ppc` + filtered-`ρ` `E_L` + Lorentz-boosted `v_e(r)`, `E_z = 0`.
- **MODE 5 (toggle of `data/solve_fixed.cpp.gz`):** `J_e = curl(δB)` + Lorentz-boosted `v_e(r)` only, still `div E = 0`, `E_z = 0`.
- **MODE 6 (shipped `data/solve_fixed.cpp.gz`):** MODE 4 + Hall electric field $E_z = +B_0\,\partial_x \delta B_z$ ($\mathbf{E} = -\mathbf{v}_e\times\mathbf{B}_0$).

*(Revision note: in revision 1, MODE 6 was regenerated directly from the unmodified shipped `data/solve_fixed.cpp.gz` — SHA-256 `3a198096de979251cfe79d36657bd6f37ede09b19997cee6dd8e1fb74bb249a4` — and MODE 2, 4, 5 were regenerated from single-feature compile-time toggles of that same file so every row in the table is mutually consistent and directly reproducible.)*

| Mode | `Ee(0)` | `ΔEb(0.04)` | `ΔEb(0.40)` | `ΔEke(0.40)` | `ΔEki(4.00)` | `ΔEke(2.00)` | `ΔEki(16.0)` | `ΔEke(16.0)` | `ΔEki/ΔEke (16, own t=0)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MODE 0 (orig) | 4.268e-7 | -1.503e-6 | -9.148e-5 | +5.042e-5 | -2.040e-5 | +8.534e-5 | +6.084e-5 | +7.379e-5 | 0.824 |
| MODE 2 (`div E` only) | 4.257e-6 | -1.505e-6 | -9.199e-5 | +5.336e-5 | +2.653e-6 | +7.999e-5 | +7.826e-5 | +6.929e-5 | 1.129 |
| MODE 4 (`curl B + div E`) | 4.257e-6 | -1.114e-7 | -8.243e-6 | +5.933e-6 | +4.186e-6 | +8.529e-6 | +1.128e-4 | +4.342e-5 | 2.597 |
| MODE 5 (`curl B` only) | 4.268e-7 | -1.115e-7 | -8.191e-6 | +2.764e-6 | -1.190e-5 | +1.392e-5 | +1.081e-4 | +4.490e-5 | 2.407 |
| **MODE 6 (`solve_fixed`)** | **4.947e-6** | **-1.077e-7** | **-7.453e-6** | **+6.436e-6** | **+3.759e-6** | **+6.648e-6** | **+1.132e-4** | **+4.380e-5** | **2.585** |

MODE 6 slashes `ΔEb(0.04)` by **`14.0×`** (`-1.503e-6 → -1.077e-7`), `ΔEb(0.40)` by **`12.3×`** (`-9.148e-5 → -7.453e-6`), `ΔEke(0.40)` by **`7.8×`** (`+5.042e-5 → +6.436e-6`), and `ΔEke(2.00)` by **`12.8×`** (`+8.534e-5 → +6.648e-6`), while eliminating the `t = 4` ion dip (`-2.040e-5 → +3.759e-6`). The remaining `-1.077e-7` step-1 `ΔEb` residual exceeds the pure CIC+Gaussian filter-only loss (`-5.914e-8` from $1 - f\,\mathrm{sinc}^2$) because boosting a rest-frame Gaussian momentum distribution at $T_e/m_e = 0.045$ without the relativistic $1 + \mathbf{v}_b\cdot\mathbf{v}'$ Jacobian lowers the mean initial electron drift velocity slightly ($\langle v_e\rangle/v_b \approx 0.9586$, predicting `-1.191e-7` together with the CIC+Gaussian filter before the small thermal-emission and early-push offset).

### `t = 16.0` Heating-Ratio Decomposition (Bulk vs Random and Common `t = 0` Reference)

The apparent `3.13×` shift in `ΔEki/ΔEke` from `0.824` (MODE 0) to `2.585` (MODE 6) when each run is referenced to its **own** `t = 0` is **not** a reversal of the thermal heating partition. Because MODE 6 already initializes the electron current drift $\mathbf{J}_e = \nabla\times\delta\mathbf{B}$ at $t = 0$ (analytic $\frac{1}{2}m_e\langle|\nabla\times\delta\mathbf{B}|^2\rangle = 3.773\times 10^{-5}$), its initial electron kinetic energy is **`+4.027e-5` higher** than MODE 0's (`+3.480e-5` in `bulk_e` and `+5.476e-6` in sub-cell/boost variance counted in `random_e`, while `Eki(0)` shifts by only `-1.403e-7`). MODE 0 acquires that current drift during the early evolution and counts it inside `ΔEke`.

| Run / reference (`t = 16.0`) | `ΔEki` | `ΔBulk_i` | `ΔRand_i` | `ΔEke` | `ΔBulk_e` | `ΔRand_e` | `ΔEki/ΔEke` | `ΔRand_i/ΔRand_e` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| MODE 0 (orig, own `t = 0`) | +6.084e-5 | -8.465e-5 | +1.455e-4 | +7.379e-5 | +3.903e-5 | +3.476e-5 | **0.824** | **4.185** |
| MODE 2 (own `t = 0`) | +7.826e-5 | -7.894e-5 | +1.572e-4 | +6.929e-5 | +3.723e-5 | +3.207e-5 | 1.129 | 4.903 |
| MODE 4 (own `t = 0`) | +1.128e-4 | -7.343e-5 | +1.862e-4 | +4.342e-5 | -1.980e-6 | +4.540e-5 | 2.597 | 4.101 |
| MODE 5 (own `t = 0`) | +1.081e-4 | -7.377e-5 | +1.818e-4 | +4.490e-5 | -8.204e-7 | +4.572e-5 | 2.407 | 3.977 |
| MODE 6 (`solve_fixed`, own `t = 0`) | +1.132e-4 | -7.334e-5 | +1.866e-4 | +4.380e-5 | -1.722e-6 | +4.553e-5 | **2.585** | **4.098** |
| **MODE 6 (common MODE 0 `t = 0`)** | **+1.131e-4** | **-7.229e-5** | **+1.854e-4** | **+8.408e-5** | **+3.308e-5** | **+5.100e-5** | **1.345** | **3.634** |

- Referenced to the **common MODE 0 `t = 0` baseline**, MODE 6's `ΔEki/ΔEke` is **`1.345`** (a **`1.63×`** increase over `0.824`, driven by higher ion energy gain `+6.084e-5 → +1.131e-4` after removing the early ion dip, while total electron energy actually finishes `+1.029e-5` *higher* at `t = 16`).
- Measured as **random (thermal) energy change** from each run's own `t = 0`, the ratio is nearly unchanged: **`4.185`** (MODE 0) vs **`4.098`** (MODE 6, within `2.1%`), confirming that the patch fixes the `t = 0` initialization crash and early `t = 4` ion dip rather than reversing the `t = 16` thermal heating partition. (Relative to MODE 0's `t = 0`, MODE 6 gives `ΔRand_i/ΔRand_e = 3.634` because `random_e(0)` starts `+5.476e-6` higher.)

The patched solver `data/solve_fixed.cpp.gz` also replaces the staggered `JdotE` diagnostic with exact per-step Boris work `work_exact` (plus `work_epar`/`work_eperp`), matching `ΔEk_s` to machine precision in compiled smoke tests (`PC-755` task 3 `c = 6, 7`: `dEki = wex_i`, `dEke = wex_e`, `max_gauss = 3.47e-18`, `max_divB = 1.20e-18`; `PC-8963` `!wave` smoke test: `failed = 0`).

---

## 6. Diagnostic Audit and Literature Context

- **Staggered `JdotE` bias:** `report()` evaluates `J(t+dt/2) · E(t)` instantaneously at snapshots. Integrating across `t ∈ [0, 133.32]` gives **wrong-sign, `9–12×` overestimated** electron work (e.g., `c = 6, ppc = 32`: `int_JdotE_e = -1.845e-3` vs `dEk_e = +1.477e-4`; `c = 0, ppc = 32`: `-1.434e-3` vs `+1.554e-4`).
- **Inapplicable Harris-sheet diagnostics:** `flux_range`, `Ez_sheet_mean`, and `jet_max` remain computed at `y = ny/4` from the shared `PC-8963` codebase and are not reconnection diagnostics in `wave=true`.
- **Literature comparison (verified primary sources):**
  - Kawazura, Barnes & Schekochihin (2019, PNAS 116, 771–776, Eq. 2, `10.1073/pnas.1812491116`, [arXiv:1807.07702](https://arxiv.org/abs/1807.07702)) find in hybrid fluid-gyrokinetic simulations of Alfvénic turbulence that
    $$\frac{Q_i}{Q_e} = \frac{35}{1 + (\beta_i/15)^{-1.4} e^{-0.1\,T_e/T_i}},$$
    yielding `0.0050–0.3277` (`Ti/Te = 1`) and `0.0082–0.5375` (`Ti/Te = 3`) over this archive's `β_i ∈ [0.025, 0.75]`, weak dependence on `Ti/Te`, and strong monotonic growth with `β_i`. Our `1/ppc → 0` extrapolated ratios qualitatively rise with `β_i`, but sit **above** K19 (`0.29–0.77` and `0.55–1.22`) and cannot be used to test K19 quantitatively because of Defects A–B, reduced `m_i/m_e = 25` (`v_the/v_A = 0.406–0.574 < 1` at `β = 0.05` vs `>> 1` for proton–electron plasmas), `ω_A/Ω_ci = 0.382`, mild obliquity (`k_∥/k_⊥ = 0.167–0.5`), 2D geometry (`nz = 1`), and decaying rather than driven stationary cascades.
  - Howes (2010, MNRAS Lett. 409, L104–L108, [arXiv:1009.4212](https://arxiv.org/abs/1009.4212)) and Howes (2024, JPP 90, 905900504, [arXiv:2402.12829](https://arxiv.org/abs/2402.12829)) formulate kinetic-damping prescriptions requiring asymptotic scale separation and realistic $m_i/m_e$; Kawazura et al. (2020, PRX 10, 041050, [arXiv:2004.04922](https://arxiv.org/abs/2004.04922)) extend `Q_i/Q_e` to compressive driving; Arzamasskiy et al. (2019, ApJ 879, 53, [arXiv:1901.11028](https://arxiv.org/abs/1901.11028)) find `75–80%` ion heating in 3D hybrid-kinetic Alfvénic turbulence at solar-wind parameters; Grošelj et al. (2018, PRL 120, 105101, [arXiv:1710.03581](https://arxiv.org/abs/1710.03581)) require 3D critically balanced KAW turbulence; Adkins, Meyrand & Squire (2025, ApJ 990, 138, [arXiv:2504.16177](https://arxiv.org/abs/2504.16177)) demonstrate sharp low-$\beta$ dependence on imbalance (here `imbalance = 0`); Afshari et al. (2024, Nature Commun. 15, 7870, `10.1038/s41467-024-52125-8`) isolate ion cyclotron damping observationally in Earth's magnetosheath; Rowan, Sironi & Narayan (2017, ApJ 850, 29, [arXiv:1708.04627](https://arxiv.org/abs/1708.04627)) benchmark reconnection-driven irreversible vs adiabatic heating; and Okuda & Birdsall (1970, Phys. Fluids 13, 2123–2134, `10.1063/1.1693210`) give the kinetic theory of finite-size macroparticle collisions explaining Defect C.

---

## 7. Unpatched Structural Limits and Open Status

`data/solve_fixed.cpp.gz` fixes Defects A, B, and the staggered `JdotE` diagnostic, but does **not** eliminate: (i) non-charge-conserving CIC deposition with spectral Gauss projection (`O(1/ppc)` self-heating and inter-species thermal equilibration — requiring `ppc >> 128` or charge-conserving Esirkepov deposition with higher-order splines and $\Delta x \lesssim \lambda_{De}$), (ii) `m_i/m_e = 25`, (iii) 2D geometry (`nz = 1`), or (iv) decaying mildly oblique initialization without stationary turbulent driving or irreversible collision operator. A converged production re-run at realistic `m_i/m_e`, 3D driven turbulence, and resolved $\lambda_{De}$ remains required; full **`PC-000755` remains open**.

## 8. Verification

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Pure Python 3 standard library only (`verify.py`). Re-verifies all 7 gzipped files against `data/manifest.json`, checks all `512` runs and `16,896` snapshots, analytic initial energies and step-1 prediction, all 16 strata, 8 extrapolations, `K19` reference values, local control entries (including `MODE 0/2/4/5/6` bulk/random sums, own-`t=0` and common-`MODE 0 t=0` ratios, and reduction factors) in `summary.json`, and rejects **14/14 fail-closed tamper tests**.
