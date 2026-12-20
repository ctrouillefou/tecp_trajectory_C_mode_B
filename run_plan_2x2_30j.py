#!/usr/bin/env python3
# =====================================================================
# run_plan_2x2_30j.py — Article 2, Option C (WWW feedback loop)
#
# 4 scenarios, deficiency (P_i0=3.1e-5, W0=0.3), 30d, RECORD_STEP=20:
#   C0: mode C, M0=0.001  (baseline: no fungi, no Hill)
#   C1: mode C, M0=0.1    (fungi only, no Hill)
#   B0: mode B, M0=0.001  (Hill only, minimal fungi)
#   B1: mode B, M0=0.1    (Hill + fungi = WWW controller)
#
# Comparisons (no calibration):
#   B1/C1  — controller effect (Hill with full fungi)
#   B1/B0  — fungi effect (M0 sensitivity under Hill)
#   C1/C0  — fungi effect (M0 sensitivity, no Hill)
# =====================================================================
import os, json
import numpy as np
from fipy import Grid3D
import config as cfg
from build_masks import build_masks
from load_params_v10_5d import load
from runner_v10_5d import run_simulation

DURATION_DAYS = 30
RECORD_STEP = 20

BASE_SCEN = {'P_i0': 3.1e-5, 'W0': 0.3}
SCENARIOS = {
    'C0': {**BASE_SCEN, 'M0': 0.001, 'mode': 'C'},
    'C1': {**BASE_SCEN, 'M0': 0.1,   'mode': 'C'},
    'B0': {**BASE_SCEN, 'M0': 0.001, 'mode': 'B'},
    'B1': {**BASE_SCEN, 'M0': 0.1,   'mode': 'B'},
}


def analyse(hist, summary, P):
    bio = np.array(hist['biomass'])
    return {
        'bio_t0': float(bio[0]), 'bio_t30j': float(bio[-1]),
        'bio_ratio': float(bio[-1] / bio[0]),
        'bio_min': float(bio.min()),
        'S_t30j': float(hist['S'][-1]),
        'sigma_P_t30j': float(hist['sigma_P'][-1]),
        'transfer_t30j': float(hist['transfer'][-1]),
        'transfer_cumul': float(np.trapezoid(np.array(hist['transfer']),
                                              np.array(hist['time_h'])*3600.0)),
        'P_plant_t30j': float(hist['P_plant'][-1]),
        'P_plant_min': float(min(hist['P_plant'])),
        'P_plant_photo_t30j': float(hist['P_plant_photo'][-1]),
        'P_eff_t30j': float(hist['P_i'][-1] + max(0.0, hist['P_plant'][-1])),
        'P_i_t30j': float(hist['P_i'][-1]),
        'P_fungus_t30j': float(hist['P_fungus'][-1]),
        'P_total_rel_drift': float(abs(summary['P_total_end'] - summary['P_total_start'])
                                    / max(abs(summary['P_total_start']), 1e-30)),
    }


def main():
    P = load()
    mesh = Grid3D(nx=cfg.NX, ny=cfg.NY, nz=cfg.NZ,
                  dx=cfg.DX, dy=cfg.DY, dz=cfg.DZ)
    masks = build_masks(mesh, {k: P[k] for k in [
        'x_split', 'z_ceil', 'z_sol_continental',
        'z_plant_max_continental', 'z_sol_marsh', 'z_plant_max_marsh']})

    results = {}
    for name, scen in SCENARIOS.items():
        mode = scen['mode']
        scen_params = {k: v for k, v in scen.items() if k != 'mode'}
        out = f'plan_2x2_30j/{name}'
        os.makedirs('plan_2x2_30j', exist_ok=True)
        print(f"\n=== {name}  (mode={mode}, M0={scen_params['M0']}) ===")
        hist, summary = run_simulation(P, scen_params, mesh, masks,
                                        DURATION_DAYS=DURATION_DAYS,
                                        RECORD_STEP=RECORD_STEP,
                                        extensions=True, mode=mode,
                                        output_dir=out)
        results[name] = analyse(hist, summary, P)
        r = results[name]
        print(f"  bio: {r['bio_t0']:.4e} → {r['bio_t30j']:.4e}  ratio={r['bio_ratio']:.4f}")
        print(f"  S={r['S_t30j']:.3e}  sigma_P={r['sigma_P_t30j']:.3e}  transfer={r['transfer_t30j']:.3e}")
        print(f"  P_eff(30j)={r['P_eff_t30j']:.3e}  P_plant(30j)={r['P_plant_t30j']:.3e}  P_plant_min={r['P_plant_min']:.3e}")
        print(f"  P_total rel_drift={r['P_total_rel_drift']:.3e}")

    # Comparison ratios
    comparisons = {
        'B1_over_C1': results['B1']['bio_ratio'] / max(results['C1']['bio_ratio'], 1e-30),
        'B1_over_B0': results['B1']['bio_ratio'] / max(results['B0']['bio_ratio'], 1e-30),
        'C1_over_C0': results['C1']['bio_ratio'] / max(results['C0']['bio_ratio'], 1e-30),
    }
    final = {'scenarios': results, 'comparisons': comparisons}
    with open('plan_2x2_30j/summary.json', 'w') as f:
        json.dump(final, f, indent=2)

    print("\n=== 2x2 COMPARISONS ===")
    print(f"  B1/C1 (controller effect) = {comparisons['B1_over_C1']:.4f}")
    print(f"  B1/B0 (fungi effect in B) = {comparisons['B1_over_B0']:.4f}")
    print(f"  C1/C0 (fungi effect in C) = {comparisons['C1_over_C0']:.4f}")


if __name__ == '__main__':
    main()