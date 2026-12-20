#!/usr/bin/env python3
# =====================================================================
# D4b_carbon_closure.py (v3)
# PASS: |actual_drift - expected_drift| / |expected_drift| < 1e-6
# Diagnostics: integrated fluxes (∫R_dec, ∫R_hyd, ∫litter, ∫turnover,
#              ∫C_coop) for post-hoc leak attribution.
# =====================================================================
import os, json, sys
import numpy as np
from fipy import Grid3D
import config as cfg
from build_masks import build_masks
from load_params_v10_5d import load
from runner_v10_5d import run_simulation

OUT = 'D4b_dt180'
TOL = 1e-6
DURATION_DAYS = 3

def main():
    P = load()
    #P['k_litter'] = 0.0   # patch temporaire: audit
    #P['k_turnover'] = 0.0 # patch temporaire: audit
    cfg.DT = 180  # temporaire, pour test de scaling
    mesh = Grid3D(nx=cfg.NX, ny=cfg.NY, nz=cfg.NZ,
                  dx=cfg.DX, dy=cfg.DY, dz=cfg.DZ)
    masks = build_masks(mesh, {k: P[k] for k in [
        'x_split', 'z_ceil', 'z_sol_continental',
        'z_plant_max_continental', 'z_sol_marsh', 'z_plant_max_marsh']})
    scen = {'P_i0': 3.1e-3, 'W0': 0.03, 'M0': 0.1}
    hist, summary = run_simulation(P, scen, mesh, masks, DURATION_DAYS=DURATION_DAYS,
                                   RECORD_STEP=10, extensions=True, output_dir=OUT)


    # --- Diagnostic integrals: t array defined BEFORE use ---
    t = np.array(hist['time_h']) * 3600.0   # seconds

    C0, C1 = summary['C_total_start'], summary['C_total_end']
    actual_drift = C1 - C0

    Q_crew_vol = 0.85 * P['O2_cons'] * 0.10

    # Coop contribution (mean-weighted integral over the recorded window)
    if 'C_coop' in hist:
        coop_arr = np.array(hist['C_coop'])
        coop_integral = float(np.trapezoid(coop_arr, t))
    else:
        coop_arr = np.zeros_like(t)
        coop_integral = 0.0

    # Off-by-one corrected: C[0] is at t=dt, C[-1] at t=N*dt → duration (N-1)*dt
    duration_effective = t[-1] - t[0]
    expected_drift = Q_crew_vol * duration_effective + coop_integral
    residual = actual_drift - expected_drift
    rel_residual = residual / max(abs(expected_drift), 1e-30)
    verdict = 'PASS' if abs(rel_residual) < TOL else 'FAIL'

    # --- Cumulative fluxes (for leak attribution) ---
    cum = {}
    for key, sign in [('R_dec', -1), ('R_hyd', -1/P['f_org']),
                      ('litter', +1), ('turnover', +1)]:
        if key in hist:
            arr = np.array(hist[key])
            cum[key] = float(np.trapezoid(arr, t))  # mean-weighted, per-second integral
    # C_coop not currently logged; if absent, skip

    summary_diag = {
        'verdict': verdict,
        'C_start': C0, 'C_end': C1,
        'actual_drift': actual_drift,
        'expected_drift': expected_drift,
        'residual': residual,
        'relative_residual': rel_residual,
        'tol': TOL,
        'Q_crew_vol': Q_crew_vol,
        'duration_effective': duration_effective,
        'cumulative_fluxes': cum,
    }
    with open(os.path.join(OUT, 'summary.json'), 'w') as f:
        json.dump(summary_diag, f, indent=2)

    print(f"\nD4b — {verdict}")
    print(f"  C_start = {C0:.6e}, C_end = {C1:.6e}")
    print(f"  actual_drift   = {actual_drift:.6e}")
    print(f"  expected_drift = {expected_drift:.6e}")
    print(f"  residual = {residual:.3e}, relative = {rel_residual:.3e} (tol {TOL:.0e})")
    print(f"\n  Cumulative fluxes (mean-weighted, s^-1):")
    for k, v in cum.items():
        print(f"    ∫{k:10s}dt = {v:.3e}")
    sys.exit(0 if verdict == 'PASS' else 1)

if __name__ == '__main__':
    main()