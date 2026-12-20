#!/usr/bin/env python3
# =====================================================================
# run_dt180_B1C1.py — Δt=180s reproducibility of B1 vs C1 contrast
#
# Re-run B1 and C1 at dt=180 (D4b reference) to check that B1/C1 ≈ 1.122
# is not an artifact of Euler truncation (which is O(dt) at dt=360).
#
# Expected: B1/C1 ∈ [1.09, 1.16] at dt=180 if robust.
# =====================================================================
import os, json
import numpy as np
from fipy import Grid3D
import config as cfg
from build_masks import build_masks
from load_params_v10_5d import load
from runner_v10_5d import run_simulation

cfg.DT = 180   # override BEFORE mesh creation
DURATION_DAYS = 30
RECORD_STEP = 10   # finer than 20 to preserve time resolution
SCEN = {'P_i0': 3.1e-5, 'W0': 0.3, 'M0': 0.1}
SCENARIOS = {'C1_dt180': 'C', 'B1_dt180': 'B'}


def main():
    P = load()
    mesh = Grid3D(nx=cfg.NX, ny=cfg.NY, nz=cfg.NZ,
                  dx=cfg.DX, dy=cfg.DY, dz=cfg.DZ)
    masks = build_masks(mesh, {k: P[k] for k in [
        'x_split', 'z_ceil', 'z_sol_continental',
        'z_plant_max_continental', 'z_sol_marsh', 'z_plant_max_marsh']})

    os.makedirs('dt180_check', exist_ok=True)
    results = {}
    for name, mode in SCENARIOS.items():
        out = f'dt180_check/{name}'
        P['mode'] = mode
        print(f"\n=== {name}  mode={mode}  dt={cfg.DT} ===")
        hist, summary = run_simulation(P, SCEN, mesh, masks,
                                        DURATION_DAYS=DURATION_DAYS,
                                        RECORD_STEP=RECORD_STEP,
                                        extensions=True, output_dir=out)
        bio = np.array(hist['biomass'])
        results[name] = {
            'bio_t0': float(bio[0]), 'bio_t30j': float(bio[-1]),
            'bio_ratio': float(bio[-1] / bio[0]),
            'P_total_rel_drift': float(abs(summary['P_total_end'] - summary['P_total_start'])
                                        / max(abs(summary['P_total_start']), 1e-30)),
        }
        print(f"  bio_ratio={results[name]['bio_ratio']:.4f}")

    ratio = results['B1_dt180']['bio_ratio'] / max(results['C1_dt180']['bio_ratio'], 1e-30)
    results['B1_over_C1_dt180'] = float(ratio)
    with open('dt180_check/summary.json', 'w') as f:
        json.dump(results, f, indent=2)
    print(f"\nB1/C1 @ dt=180 = {ratio:.4f}   (ref @ dt=360: 1.122)")
    print(f"VERDICT: {'ROBUST' if 1.05 <= ratio <= 1.20 else 'FRAGILE — investigate'}")


if __name__ == '__main__':
    main()