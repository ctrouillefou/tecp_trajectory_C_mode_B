#!/usr/bin/env python3
# =====================================================================
# verify_n10_1d.py — 1-day re-verification after compute_stress_P fix
#
# Purpose: confirm the +1e-30 denominator floor bug is fixed for n=10.
# Run: deficiency (P_i0=3.1e-5, W0=0.3, M0=0.1, mode B), n_crit_P=10.
# Duration: 1 day (240 steps at dt=360 s). ~30-40 min on VM.
#
# Three control values (expected, post-fix):
#   C1  sigma_P(t=0)   = 1.0        (was 8.196e-6  -> bug)
#   C2  sigma_P(t=1 d) ~ 1.0        (was ~8.19e-6, pinned)
#   C3  S(t=1 d)       > S(0)=1e-5  (signal now reaches S)
# =====================================================================
import os, json
import numpy as np
from fipy import Grid3D
import config as cfg
from build_masks import build_masks
from load_params_v10_5d import load
from runner_v10_5d import run_simulation

DURATION_DAYS = 1
RECORD_STEP = 20          # 240 steps / 20 = 13 records, last = 1 d
SCEN = {'P_i0': 3.1e-5, 'W0': 0.3, 'M0': 0.1}
N_CRIT = 10


def main():
    P_base = load()
    mesh = Grid3D(nx=cfg.NX, ny=cfg.NY, nz=cfg.NZ,
                  dx=cfg.DX, dy=cfg.DY, dz=cfg.DZ)
    masks = build_masks(mesh, {k: P_base[k] for k in [
        'x_split', 'z_ceil', 'z_sol_continental',
        'z_plant_max_continental', 'z_sol_marsh', 'z_plant_max_marsh']})

    P = dict(P_base)
    P['n_crit_P'] = N_CRIT
    P['mode'] = 'B'

    out = 'verify_n10_1d'
    print(f"\n=== B1 n={N_CRIT} — 1-day re-verification (post-fix) ===")
    hist, summary = run_simulation(P, SCEN, mesh, masks,
                                   DURATION_DAYS=DURATION_DAYS,
                                   RECORD_STEP=RECORD_STEP,
                                   extensions=True, output_dir=out)

    sigma = np.array(hist['sigma_P'])
    S = np.array(hist['S'])
    bio = np.array(hist['biomass'])

    sigma_t0 = float(sigma[0])
    sigma_t1 = float(sigma[-1])
    S_t0 = float(S[0])
    S_t1 = float(S[-1])
    bio_ratio = float(bio[-1] / bio[0])

    # --- controls ---
    c1 = abs(sigma_t0 - 1.0) < 1e-6      # decisive: was 8.196e-6
    c2 = sigma_t1 >= 0.999               # not pinned; tracks P_i
    c3 = S_t1 > S_t0                     # functional: signal reaches S

    print("\n--- Control values ---")
    print(f"sigma_P(t=0)  = {sigma_t0:.12e}   expected ~1.0        -> {'PASS' if c1 else 'FAIL'}")
    print(f"sigma_P(t=1d) = {sigma_t1:.12e}   expected ~1.0        -> {'PASS' if c2 else 'FAIL'}")
    print(f"S(t=1d)       = {S_t1:.6e}   expected > {S_t0:.1e} -> {'PASS' if c3 else 'FAIL'}")
    print(f"\nInfo: S(1d)/S(0) = {S_t1 / S_t0:.3f}   bio_ratio(1d) = {bio_ratio:.6f}   "
          f"P_i(1d,global) = {hist['P_i'][-1]:.3e}")

    results = {
        'n_crit_P': N_CRIT,
        'duration_days': DURATION_DAYS,
        'sigma_P_t0': sigma_t0,
        'sigma_P_t1d': sigma_t1,
        'S_t0': S_t0,
        'S_t1d': S_t1,
        'S_ratio_1d': float(S_t1 / S_t0),
        'bio_ratio_1d': bio_ratio,
        'P_i_t1d_global': float(hist['P_i'][-1]),
        'P_total_rel_drift': float(abs(summary['P_total_end'] - summary['P_total_start'])
                                    / max(abs(summary['P_total_start']), 1e-30)),
        'controls': {'C1_sigma_t0_is_1': bool(c1),
                     'C2_sigma_t1d_tracks': bool(c2),
                     'C3_S_grows': bool(c3)},
        'all_pass': bool(c1 and c2 and c3),
    }

    os.makedirs('verify_n10_1d', exist_ok=True)
    with open(os.path.join('verify_n10_1d', 'controls.json'), 'w') as f:
        json.dump(results, f, indent=2)

    verdict = 'ALL PASS' if results['all_pass'] else 'FAIL — inspect before 30-day re-run'
    print(f"\nVerdict: {verdict}")
    return 0 if results['all_pass'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
