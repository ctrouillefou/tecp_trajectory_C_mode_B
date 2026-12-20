# TECP Trajectory C (mode B) — Phosphorus-stress-activated cooperation

## Description

Companion code, parameters, datasets and analysis outputs for:

**Carbon-budget dynamics of a closed ecological reactor model. III. Phosphorus-stress-activated cooperation increases plant biomass (TECP Trajectory C, mode B)**

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)

This is **Article III** of a three-article series:
- **Article I**: TECP Trajectory A (reference configuration, functionally negligible cooperation)
- **Article II**: TECP Trajectory C, mode C (fungal organic-matter decomposition under P-limitation, no Hill controller)
- **Article III** (this): TECP Trajectory C, mode B (P-stress-gated cooperation controller)

The structure below describes the repository contents.

## Reference configuration

- **Mode:** B (Hill stress law, extensions ON, `stress_law='Hill'`)
- **Scenario:** deficiency (P_i0 = 3.1 × 10⁻⁵, W0 = 0.3), M0 ∈ {0.001, 0.1}
- **Runs (30 d unless stated):** C0/C1 (mode-C reference), B0/B1 (2 × 2 design); ablation (B1_coopOff, B1_transferOff, B1_bothOff, B0_coopOff); n-sweep (n = 3, 10); one-factor sensitivities (γ, K_crit, P_i0 severity, 8 runs); Δt = 180 s check (B1, C1); 12³ spatial check (B1, C1); activation test (3 d, deficiency vs reference); stability test (10 d, B1)
- **Grid:** 17³ = 4913 cells, Δx = 0.05 m, V = 0.614 m³ (12³, Δx = 0.0708 m for the spatial control)
- **Timestep:** Δt = 360 s (Δt = 180 s for the robustness check)
- **Option C feedback:** P_eff = P_i + max(0, P_plant), P_lim = P_eff/(P_eff + K_P)

## Environment

Python 3.10.12, FiPy 4.0.3, NumPy 2.2.6, pandas, matplotlib.

```bash
pip install fipy==4.0.3 numpy==2.2.6 pandas matplotlib
```

## Repository structure (unzipped)

```text
.
├── README.md                            # This file
├── LICENSE                              # GPL-v3 full text
├── params_v10_5d.json                   # V10.5d parameters + _c2_guard (mode='C' default)
├── params_real_A.json                   # Base A params (frozen copy from ~/ds3)
│
├── config.py                            # Global constants (identical to Articles I and II)
├── biology.py                           # V10.5d + compute_stress_P (ratio form, post-fix)
├── equations_v10_5d.py                  # A equations + W, P_i, P_plant, P_fungus
├── phosphorus_v10_5d.py                 # P cycle + compute_P_limitation (Option C: P_eff)
├── build_masks.py                       # Boolean masks (identical)
├── logging_setup.py                     # Provenance logger
├── load_params_v10_5d.py                # Params loader + mode validation
│
├── runner_v10_5d.py                     # Engine: mode ∈ {A, C, B}; passive logging columns
│                                        #   P_i_mask / P_eff_mask; ablation switches coop_on / transfer_on
│
├── D4a_reduction.py                     # Bit-identical reduction to A (mode A) — sanity
├── D4b_carbon_closure.py                # Carbon closure check (mode C)
├── D5_phosphorus_closure.py             # P closure check (mode C)
├── d4b_modeB_carbon.py                  # Post-hoc mode-B carbon-balance audit
│
├── run_plan_2x2_30j.py                  # C0/C1/B0/B1 (30 days each)
├── run_cf_C1B1_30j.py                   # C1/B1 re-runs with mask logging + counterfactual
├── run_ablation_B_30j.py                # Ablation runs (coop_on/transfer_on switches)
├── run_sens3_gamma_kcrit_sev.py         # One-factor sensitivities (γ, K_crit, P_i0)
├── run_sensitivity_n_30j.py             # Hill-exponent sweep n ∈ {3, 10}
├── run_dt180_B1C1.py                    # Timestep robustness (Δt = 180 s)
├── run_spatial_modeB_12cubed.py         # Spatial control (12³ vs 17³)
├── test_activation_B_3j.py              # Controller activation battery (8/8)
├── test_stability_B_10j.py              # Closed-loop stability run (10 d)
├── analyse_stability_B_10j.py           # Post-processing: stability summary (11/11 battery)
├── verify_n10_1d.py                     # 1-day post-fix verification (n = 10)
│
├── decompose_bio_budget.py              # Post-hoc decomposition of Δbio (6 contributions)
├── remetric_peak_v2.py                  # Interpolated CO₂-peak metric (Trajectory A control)
│
├── plot_fig1_activation.py              # Fig. 1 — controller discrimination (3 d)
├── plot_fig2_stability.py               # Fig. 2 — 10-day stability, no flips
├── plot_fig3_2x2.py                     # Fig. 3 — 2×2 trajectories + waterfall
├── plot_fig4_passive_decay.py           # Fig. 4 — σ_P(B1) vs counterfactual + P_i mask
├── plot_fig5_ablation.py                # Fig. 5 — causal ablation ladder
├── plot_fig6_sensitivity.py             # Fig. 6 — one-factor sensitivity gains
│
├── figures/                             # ← produced by plot_fig*.py (PNG 300 dpi + PDF)
│
├── plan_2x2_30j/                        # ← produced by run_plan_2x2_30j.py (C0, C1, B0, B1)
├── cf_C1B1_30j/                         # ← produced by run_cf_C1B1_30j.py (mask columns, cf_summary.json)
├── ablation_30j/                        # ← produced by run_ablation_B_30j.py (ablation_summary.json)
├── sens3_30j/                           # ← produced by run_sens3_gamma_kcrit_sev.py (sens3_summary.json)
├── sensitivity_n_30j/                   # ← produced by run_sensitivity_n_30j.py (summary.json)
├── dt180_B1C1/                          # ← produced by run_dt180_B1C1.py (summary.json)
├── spatial_modeB_12/                    # ← produced by run_spatial_modeB_12cubed.py
├── test_B_activation/                   # ← produced by test_activation_B_3j.py (summary + reference/ + deficiency/)
├── stability_B_10j/                     # ← produced by analyse_stability_B_10j.py (run CSV + stability_summary.json)
│
├── decompose_bio_budget.json            # Six-channel decomposition (4 scenarios)
├── d4b_modeB_summary.json               # Mode-B carbon-balance audit result
│
└── archive/
    └── sensitivity_n_30j_pre_fix/       # pre-fix n-sweep (traceability; see S5 note)
```

**Notes on the tree:**

- **Article II's C0/C1/D6-C outputs are cited from Article II's Zenodo record**; this record carries its own C0/C1 runs for the 2 × 2 contrast.
- `compute_stress_P` is shipped in its corrected ratio form (1/(1 + (P_i/K_crit)^n)); the previous absolute-floor guard (10⁻³⁰) is documented in the manuscript's Supplementary S5.
- Diagnostic scripts (`diag_C_3j_budget.py`) are **not part of the published delivery**.

## Reproduction order

1. **Sanity: reduction to A** (D4a, 43 min)
   ```bash
   python3 D4a_reduction.py   # → PASS (max_rel = 0.0, bit-identical)
   ```

2. **Carbon closure** (D4b, ~50 min)
   ```bash
   python3 D4b_carbon_closure.py   # → PASS (relative residual 1.34 % at dt=180 s)
   ```

3. **P closure** (D5 mode C, 20 min)
   ```bash
   python3 D5_phosphorus_closure.py   # → PASS (drift 3.88 × 10⁻⁷)
   ```

4. **2 × 2 design** (~48 h)
   ```bash
   nohup python3 -u run_plan_2x2_30j.py > plan_2x2_30j.log 2>&1 &
   ```
   - Expected: B1/C1 = 1.122, B1/B0 = 2.240, C1/C0 = 2.287, B0/C0 = 1.145, I = 0.980

5. **Counterfactual re-runs** (~20 h)
   ```bash
   nohup python3 -u run_cf_C1B1_30j.py --archive plan_2x2_30j > cf_C1B1_30j.log 2>&1 &
   ```
   - Expected: C1 bit-identical to archive; B1 ≤ 1.1 × 10⁻⁹; σ_cf(30 d) = 0.111 vs σ_P(B1) = 0.107; t05 268.8 vs 269.2 h

6. **Causal ablation** (~40 h)
   ```bash
   nohup python3 -u run_ablation_B_30j.py > ablation_B_30j.log 2>&1 &
   ```
   - Expected: 0.5725 (coopOff), 0.6189 (transferOff), 0.5628 (bothOff), 0.2478 (B0_coopOff); causal split 82–83 % / 14–15 % / 3 %

7. **One-factor sensitivities** (~80 h)
   ```bash
   nohup python3 -u run_sens3_gamma_kcrit_sev.py > sens3_30j.log 2>&1 &
   ```
   - Expected gains: γ ∈ {0.001, 0.004} → +6.5 %, +29.8 %; K_crit ∈ {1.55, 6.2} × 10⁻⁴ → +4.2 %, +14.7 %; P_i0 ∈ {1.0, 10.0} × 10⁻⁵ → +13.1 %, +8.9 %

8. **Hill-exponent sweep** (~20 h)
   ```bash
   nohup python3 -u run_sensitivity_n_30j.py > sensitivity_n_30j_v2.log 2>&1 &
   ```
   - Expected: B1/C1 = 1.113 (n = 3), 1.124 (n = 10); σ_P(30 d) = 0.257 / 0.028

9. **Timestep robustness** (~24 h)
   ```bash
   nohup python3 -u run_dt180_B1C1.py > dt180.log 2>&1 &
   ```
   - Expected: B1/C1 = 1.12185 (vs 1.12169 at Δt = 360 s)

10. **Spatial control** (~10 h)
    ```bash
    nohup python3 -u run_spatial_modeB_12cubed.py > spatial_modeB_12.log 2>&1 &
    ```
    - Expected: gain +12.24 % at 12³ (vs +12.17 % at 17³)

11. **Mode-B carbon-balance audit** (post-hoc, no run)
    ```bash
    python3 d4b_modeB_carbon.py
    ```
    - Expected: drift +4.8088 × 10⁻³ explained to 0.106 % by Q_crew + C_coop; ∫C_coop dt = 2.668 × 10⁻³

12. **Δbio decomposition** (post-hoc, 5 min)
    ```bash
    python3 decompose_bio_budget.py
    ```
    - Expected: hill_effect net +1.525 × 10⁻³, gross cooperation +2.668 × 10⁻³

## Figure generation

| Fig | Script | Contents |
|-----|--------|----------|
| Fig. 1 | `plot_fig1_activation.py` | Controller discrimination (3 d): σ_P, S, H(S), transfer — deficiency vs reference (`--defi`, `--ref` required) |
| Fig. 2 | `plot_fig2_stability.py` | 10-day stability: bio(t), S(t), sign(dS/dt), sign(dB/dt) |
| Fig. 3 | `plot_fig3_2x2.py` | 2×2 trajectories + six-channel waterfall |
| Fig. 4 | `plot_fig4_passive_decay.py` | σ_P(B1) vs counterfactual σ_cf(C1) + P_i mask vs K_crit |
| Fig. 5 | `plot_fig5_ablation.py` | Causal ablation ladder (high and low M0) |
| Fig. 6 | `plot_fig6_sensitivity.py` | One-factor sensitivity gains vs γ, K_crit, P_i0 |

All scripts output PNG (300 dpi) + PDF (vector) into `figures/`.

## Manuscript item → script → output mapping

| Item | Script | Output |
|------|--------|--------|
| Table 1 (2 × 2) | `run_plan_2x2_30j.py` | `plan_2x2_30j/*/timeseries.csv` |
| Table 2 (decomposition) | `decompose_bio_budget.py` | `decompose_bio_budget.json` |
| Table 3 (ablation) | `run_ablation_B_30j.py` | `ablation_30j/ablation_summary.json` |
| Table 4 (sensitivities) | `run_sens3_gamma_kcrit_sev.py` | `sens3_30j/sens3_summary.json` |
| Supplementary Table 2 (activation) | `test_activation_B_3j.py` | `test_B_activation/test_B_activation_summary.json` |
| Supplementary Table 3 (stability) | `test_stability_B_10j.py` + `analyse_stability_B_10j.py` | `stability_B_10j/stability_summary.json` |
| Supplementary Table 4 (n-sweep) | `run_sensitivity_n_30j.py` | `sensitivity_n_30j/summary.json` |
| Supplementary Table 5 (dt = 180 s) | `run_dt180_B1C1.py` | `dt180_B1C1/summary.json` |
| Supplementary Table 6 (12³) | `run_spatial_modeB_12cubed.py` | `spatial_modeB_12/*.json` |
| Eqs. (1)–(5) | `biology.py::compute_stress_P`, `biology.py::compute_hill_term`, `biology.py::compute_cooperation`, `phosphorus_v10_5d.py` | — |

## Numerical controls — summary

- **D4a (reduction to A)**: `max_rel = 0.0` (bit-identical)
- **D4b (carbon closure)**: relative residual 1.34 % at Δt = 180 s (2.63 % at Δt = 360 s), O(Δt)
- **D5 (P closure)**: P_total drift 3.88 × 10⁻⁷
- **Mode-B carbon audit**: 30-day drift explained to 0.106 % by Q_crew + C_coop
- **Activation battery**: 8/8 PASS (σ_P 1.0 vs 9.85 × 10⁻⁷; transfer discrimination 5.9 × 10⁴)
- **Stability battery**: 11/11 PASS (no sign change of dS/dt or dB/dt over 10 days)
- **2 × 2, ablation, sweeps**: P-total relative drift 1.3 × 10⁻⁹ to 3.4 × 10⁻⁷
- **Discretisation of the gain**: +0.014 % (Δt) and +0.07 % (Δx)

## Known limitations

1. **Uncompensated carbon source**: the cooperation term C_coop enters the biomass equation with no counterpart sink in the CO₂ equation. The carbon-balance audit quantifies it: ∫C_coop dt = 2.668 × 10⁻³ over 30 days (2.45 % of C_total(0)), and the manuscript declares it explicitly.
2. **Phenomenological controller**: γ, n_crit_P, Km, n_hill are fixed choices, not calibrations; the headline gain (+12.2 %) is conditional on γ = 2 × 10⁻³. One-factor sweeps only — no joint parameter exploration.
3. **No microgravity-specific physics**: relevance to space habitats rests on the convection-free (diffusion-dominated) transport regime, stated by construction, not on reduced-gravity physics.
4. **Mesh control is two-level** (12³/17³): the gain metric is shown insensitive (0.07 %); the individual trajectories move by 1–3 % (mask staircasing in the initial condition).
5. **P_plant accounting caveat inherited from Article II**: post-hoc flooring max(0, P_plant) for visualisation; no feedback except through P_eff.
6. **Numerical stabiliser** ε = 10⁻⁸ in the H(S) denominator (negligible: Km² = 10⁻⁴ ≫ ε).
7. **n = 10 transparency**: the initial n = 10 run was invalidated by an absolute denominator floor (10⁻³⁰) and re-run after the ratio-form fix; n = 3 and n = 6 were reproduced at bit level (manuscript Supplementary S5).
8. **SHA256 of `params_real_A.json`**: `b76a545461b5488b6c288409ce09c1b6860017c262b981a2fe99d5ae0bde9809`
9. **SHA256 of `params_v10_5d.json`**: `e9a9121b45b55ac648d077fd2d37ffad76acee6b7f7728f4fb81eeb1370f1606`

## License

GNU General Public License, version 3 (GPL-v3). See `LICENSE`.

## Citation

```bibtex
@software{Trouillefou2026TECP_C_B,
  title   = {Carbon-budget dynamics of a closed ecological reactor model. {III}. Phosphorus-stress-activated cooperation increases plant biomass ({TECP} Trajectory C, mode B)},
  author  = {Trouillefou, Christophe Marcel},
  year    = {2026},
  doi     = {10.5281/zenodo.XXXXXXX}   % placeholder
}
```

## Companion studies

- **Article I** — Manuscript V1.4 (Trajectory A): DOI 10.5281/zenodo.24438100 — Preprint: https://doi.org/10.21203/rs.3.rs-11909098/v1
- **Article II** — Manuscript (Trajectory C, mode C): DOI 10.5281/zenodo.24633748 — Preprint: https://doi.org/10.21203/rs.3.rs-11919329/v1

## Contact

Christophe Marcel Trouillefou  
Lycée Blaise Pascal, Lubumbashi, République démocratique du Congo  
Email: christophe.trouillefou@gmail.com  
GitHub: https://github.com/ctrouillefou/tecp_trajectory_C_mode_B

## Acknowledgements

- Dr. Claude Plassard (INRAE, Université de Montpellier) for discussions on mycorrhizal ecology.
- Computational resources provided by Google Cloud VM instances (VM1 and VM2).
