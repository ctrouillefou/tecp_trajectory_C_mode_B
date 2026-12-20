#!/usr/bin/env python3
# =====================================================================
# D5_phosphorus_closure.py — P closure check (3 days, extensions ON)
# PASS: |P_end - P_start| / |P_start| < 1e-6 AND P_plant, P_fungus >= 0
# =====================================================================
import os, json, sys
import numpy as np
from fipy import Grid3D
import config as cfg
from build_masks import build_masks
from load_params_v10_5d import load
from runner_v10_5d import run_simulation

OUT = 'V10_5d/D5'
TOL = 1e-6

def main():
    P = load()
    mesh = Grid3D(nx=cfg.NX, ny=cfg.NY, nz=cfg.NZ,
                  dx=cfg.DX, dy=cfg.DY, dz=cfg.DZ)
    masks = build_masks(mesh, {k: P[k] for k in [
        'x_split', 'z_ceil', 'z_sol_continental',
        'z_plant_max_continental', 'z_sol_marsh', 'z_plant_max_marsh']})
    scen = {'P_i0': 3.1e-3, 'W0': 0.03, 'M0': 0.1}
    hist, summary = run_simulation(P, scen, mesh, masks, DURATION_DAYS=3,
                                   RECORD_STEP=1, extensions=True, output_dir=OUT)
    P0, P1 = summary['P_total_start'], summary['P_total_end']
    drift = abs(P1 - P0) / abs(P0) if abs(P0) > 0 else 0.0
    neg = (min(hist['P_plant']) < -1e-12) or (min(hist['P_fungus']) < -1e-12)
    verdict = 'PASS' if (drift < TOL and not neg) else 'FAIL'
    with open(os.path.join(OUT, 'summary.json'), 'w') as f:
        json.dump({'verdict': verdict, 'P_start': P0, 'P_end': P1,
                   'drift': drift, 'negativity': neg, 'tol': TOL}, f, indent=2)
    print(f"\nD5 — {verdict} (P drift = {drift:.3e}, negativity = {neg})")
    sys.exit(0 if verdict == 'PASS' else 1)

if __name__ == '__main__':
    main()