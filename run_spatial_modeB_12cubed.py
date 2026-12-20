#!/usr/bin/env python3
# =====================================================================
# run_spatial_modeB_12cubed.py — Étape 4 : convergence spatiale mode C/B
# 2 runs x 30 j à 12^3 (~10 h) : C1 et B1, M0=0.1, deficiency.
#
# Métriques : bio_ratio, CO2(30j), drift P_total, sigma_P(30j), t05 (B1).
# PAS d'argmax ni de plateau-centre (leçon Traj A) ; pas de t_qpr
# (QPR ne croise pas 1 en mode C/B dans les 30 j : CO2 croît).
# Références 17^3 : plan_2x2_30j + cf_C1B1_30j (t05 = 269.16 h).
#
# Prédictions écrites (règle DS9) :
#   E1 bio_ratio : |d| <= 1.5 %   (Traj A : delta_B 0.22-0.72 %)
#   E2 CO2(30j)  : |d| <= 2 %
#   E3 t05 (B1)  : |d| <= 3 %
#   E4 drift     : <= 1e-7 (les deux)
#   Verdict attendu : PASS sur bio_ratio (seuil 2 %) ; discuter si WARN sur t05.
# =====================================================================
import os, json
import numpy as np

import config as cfg
cfg.NX = cfg.NY = cfg.NZ = 12
cfg.DX = cfg.DY = cfg.DZ = 0.85 / 12.0

from fipy import Grid3D
from build_masks import build_masks
from load_params_v10_5d import load
from runner_v10_5d import run_simulation

DURATION_DAYS, RECORD_STEP = 30, 20
SCEN = {'P_i0': 3.1e-5, 'W0': 0.3, 'M0': 0.1}

def t05(hist):
    sig = np.asarray(hist['sigma_P'])
    t_h = np.asarray(hist['time_h'])
    d = sig - 0.5
    idx = np.where(np.diff(np.sign(d)) != 0)[0]
    if not len(idx):
        return np.nan
    i = int(idx[0])
    return float(t_h[i] + (0.5 - d[i]) * (t_h[i+1] - t_h[i]) / (d[i+1] - d[i]))

def main():
    P_base = load()
    print(f"[12^3] dx = {cfg.DX:.6f} m, domaine = {12*cfg.DX:.4f} m", flush=True)
    mesh = Grid3D(nx=12, ny=12, nz=12, dx=cfg.DX, dy=cfg.DY, dz=cfg.DZ)
    masks = build_masks(mesh, {k: P_base[k] for k in [
        'x_split', 'z_ceil', 'z_sol_continental',
        'z_plant_max_continental', 'z_sol_marsh', 'z_plant_max_marsh']})

    results = {}
    for mode, ref in [('C', 'C1'), ('B', 'B1')]:
        P = dict(P_base); P['mode'] = mode
        odir = f'spatial_modeB_12/{mode}1'
        print(f"\n=== {mode}1 à 12^3 ===", flush=True)
        hist, summary = run_simulation(P, SCEN, mesh, masks,
                                       DURATION_DAYS=DURATION_DAYS,
                                       RECORD_STEP=RECORD_STEP,
                                       extensions=True, output_dir=odir)
        bio = np.array(hist['biomass'])
        results[mode] = {
            'bio_ratio': float(bio[-1] / bio[0]),
            'CO2_t30j': float(hist['CO2'][-1]),
            'sigma_P_t30j': float(hist['sigma_P'][-1]),
            'S_t30j': float(hist['S'][-1]),
            'P_i_t30j': float(hist['P_i'][-1]),
            'P_eff_mask_t30j': float(hist['P_eff_mask'][-1]),
            't05_h': t05(hist) if mode == 'B' else None,
            'P_total_rel_drift': float(abs(summary['P_total_end'] - summary['P_total_start'])
                                        / max(abs(summary['P_total_start']), 1e-30)),
        }
        print(f"  bio_ratio={results[mode]['bio_ratio']:.4f}  "
              f"CO2(30j)={results[mode]['CO2_t30j']:.4e}  "
              f"t05={results[mode].get('t05_h')}", flush=True)

    os.makedirs('spatial_modeB_12', exist_ok=True)
    with open('spatial_modeB_12/spatial_summary.json', 'w') as f:
        json.dump(results, f, indent=2, default=float)

    ref17 = {
        'C': dict(bio_ratio=0.5607291016787933, CO2_t30j=0.011230704091690597,
                  drift=5.9598289415477845e-08),
        'B': dict(bio_ratio=0.6289619676695546, CO2_t30j=0.01196414864129327,
                  t05_h=269.1647785014179, drift=5.6758349917416164e-08),
    }
    cmp = {}
    for mode in ['C', 'B']:
        r12, r17 = results[mode], ref17[mode]
        cmp[mode] = dict(
            bio_ratio_d_pct=100*(r12['bio_ratio']-r17['bio_ratio'])/r17['bio_ratio'],
            CO2_d_pct=100*(r12['CO2_t30j']-r17['CO2_t30j'])/r17['CO2_t30j'],
            t05_d_pct=(100*(r12['t05_h']-r17['t05_h'])/r17['t05_h']
                       if mode == 'B' else None),
            drift12=r12['P_total_rel_drift'],
        )
        print(f"{mode}1 12^3 vs 17^3 : bio_ratio {cmp[mode]['bio_ratio_d_pct']:+.2f} %  "
              f"CO2 {cmp[mode]['CO2_d_pct']:+.2f} %  "
              f"t05 {cmp[mode]['t05_d_pct']}", flush=True)
    with open('spatial_modeB_12/comparison_vs_17.json', 'w') as f:
        json.dump(cmp, f, indent=2, default=float)
    m = max(abs(cmp[k]['bio_ratio_d_pct']) for k in cmp)
    verdict = 'PASS' if m < 2 else ('WARN' if m < 5 else 'ALARM')
    print(f"\nVERDICT (bio_ratio) : {verdict} — max |d| = {m:.2f} %", flush=True)

if __name__ == '__main__':
    main()
