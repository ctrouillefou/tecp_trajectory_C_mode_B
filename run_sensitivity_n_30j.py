#!/usr/bin/env python3
# =====================================================================
# run_sensitivity_n_30j.py — Hill exponent sensitivity (Article 2 §4.2)
#
# Two runs at deficiency (P_i0=3.1e-5, W0=0.3, M0=0.1, mode B):
#   n=3  (softer Hill)
#   n=10 (steeper Hill)
#
# Reference: n=6 already available in plan_2x2_30j/B1/timeseries.csv
# Comparison: bio(30j) per n, sigma_P(t) saturation profile, auto-shutoff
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
SCEN = {'P_i0': 3.1e-5, 'W0': 0.3, 'M0': 0.1}
NS = [3, 10]


def main():
    P_base = load()
    mesh = Grid3D(nx=cfg.NX, ny=cfg.NY, nz=cfg.NZ,
                  dx=cfg.DX, dy=cfg.DY, dz=cfg.DZ)
    masks = build_masks(mesh, {k: P_base[k] for k in [
        'x_split', 'z_ceil', 'z_sol_continental',
        'z_plant_max_continental', 'z_sol_marsh', 'z_plant_max_marsh']})

    os.makedirs('sensitivity_n_30j', exist_ok=True)
    results = {}
    for n in NS:
        P = dict(P_base)
        P['n_crit_P'] = n
        P['mode'] = 'B'
        out = f'sensitivity_n_30j/B1_n{n}'
        print(f"\n=== B1 n={n} ===")
        hist, summary = run_simulation(P, SCEN, mesh, masks,
                                        DURATION_DAYS=DURATION_DAYS,
                                        RECORD_STEP=RECORD_STEP,
                                        extensions=True, output_dir=out)
        sigma = np.array(hist['sigma_P'])
        bio = np.array(hist['biomass'])
        S = np.array(hist['S'])
        results[f'n{n}'] = {
            'bio_t0': float(bio[0]), 'bio_t30j': float(bio[-1]),
            'bio_ratio': float(bio[-1] / bio[0]),
            'sigma_P_t0': float(sigma[0]), 'sigma_P_t30j': float(sigma[-1]),
            'S_t30j': float(S[-1]),
            'P_total_rel_drift': float(abs(summary['P_total_end'] - summary['P_total_start'])
                                        / max(abs(summary['P_total_start']), 1e-30)),
        }
        print(f"  bio_ratio={results[f'n{n}']['bio_ratio']:.4f}  "
              f"sigma_P(30j)={results[f'n{n}']['sigma_P_t30j']:.4f}")

    with open('sensitivity_n_30j/summary.json', 'w') as f:
        json.dump(results, f, indent=2)


if __name__ == '__main__':
    main()