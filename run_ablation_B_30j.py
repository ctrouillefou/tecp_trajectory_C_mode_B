#!/usr/bin/env python3
# =====================================================================
# run_ablation_B_30j.py — Etape 2 : ablation des chaînes du mode B.
# 4 runs x 30 j (~40 h) : B1_coopOff, B1_transferOff, B1_bothOff, B0_coopOff.
#
# Prédictions écrites (règle DS9) :
#   A1 B1_coopOff     bio_ratio in [0.59, 0.62]   (transfer ~24 % du gain net)
#   A2 B1_transferOff bio_ratio in [0.62, 0.63]   (coop = chaîne dominante)
#   A3 B1_bothOff     bio_ratio in [0.5607, 0.565] (seule chaîne sigma_P->S->M reste)
#   A4 B0_coopOff     bio_ratio in [0.25, 0.27]   (coop isolée à M0 faible)
#   A5 drift P_total <= 6e-8 partout ; A2-OK ; pas d'oscillation.
# =====================================================================
import os, json
import numpy as np
from fipy import Grid3D
import config as cfg
from build_masks import build_masks
from load_params_v10_5d import load
from runner_v10_5d import run_simulation

DURATION_DAYS, RECORD_STEP = 30, 20
RUNS = [
    ('B1_coopOff',     {'P_i0': 3.1e-5, 'W0': 0.3, 'M0': 0.1}, 'B', False, True),
    ('B1_transferOff', {'P_i0': 3.1e-5, 'W0': 0.3, 'M0': 0.1}, 'B', True,  False),
    ('B1_bothOff',     {'P_i0': 3.1e-5, 'W0': 0.3, 'M0': 0.1}, 'B', False, False),
    ('B0_coopOff',     {'P_i0': 3.1e-5, 'W0': 0.3, 'M0': 0.001}, 'B', False, True),
]

def main():
    P_base = load()
    mesh = Grid3D(nx=cfg.NX, ny=cfg.NY, nz=cfg.NZ,
                  dx=cfg.DX, dy=cfg.DY, dz=cfg.DZ)
    masks = build_masks(mesh, {k: P_base[k] for k in [
        'x_split', 'z_ceil', 'z_sol_continental',
        'z_plant_max_continental', 'z_sol_marsh', 'z_plant_max_marsh']})
    results = {}
    for name, scen, mode, coop_on, transfer_on in RUNS:
        P = dict(P_base); P['mode'] = mode
        odir = f'ablation_30j/{name}'
        print(f"\n=== {name} : coop_on={coop_on} transfer_on={transfer_on} ===")
        hist, summary = run_simulation(P, scen, mesh, masks,
                                       DURATION_DAYS=DURATION_DAYS,
                                       RECORD_STEP=RECORD_STEP,
                                       extensions=True, output_dir=odir,
                                       coop_on=coop_on, transfer_on=transfer_on)
        bio = np.array(hist['biomass'])
        results[name] = {
            'coop_on': coop_on, 'transfer_on': transfer_on,
            'bio_t0': float(bio[0]), 'bio_t30j': float(bio[-1]),
            'bio_ratio': float(bio[-1] / bio[0]),
            'sigma_P_t30j': float(hist['sigma_P'][-1]),
            'S_t30j': float(hist['S'][-1]),
            'P_total_rel_drift': float(abs(summary['P_total_end'] - summary['P_total_start'])
                                        / max(abs(summary['P_total_start']), 1e-30)),
        }
        print(f"  bio_ratio={results[name]['bio_ratio']:.4f}  "
              f"sigma_P(30j)={results[name]['sigma_P_t30j']:.4f}")
    os.makedirs('ablation_30j', exist_ok=True)
    with open('ablation_30j/ablation_summary.json', 'w') as f:
        json.dump(results, f, indent=2)

if __name__ == '__main__':
    main()
