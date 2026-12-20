#!/usr/bin/env python3
# =====================================================================
# run_sens3_gamma_kcrit_sev.py — Étape 3 : sensibilités univariées
# (Article III consolidation). 8 runs x 30 j (17^3) ~80 h.
#
# (1) gamma x0.5 / x2.0   (gain de coopération ; pas de pendant C1 : C ignore gamma)
# (2) K_crit x0.5 / x2.0  (seuil du contrôleur ; K_P inchangé = 3.1e-4 : on isole
#                          le paramètre contrôleur, pas le seuil photosynthétique)
# (3) sévérité P_i0 = 1e-5 / 1e-4, en paires B1+C1 (le "gain" n'est défini
#                          que contre le C1 à la même sévérité)
#
# Prédictions écrites (règle DS9) :
#   S1 gamma=0.001    bio_ratio in [0.59, 0.62]   (coop ~ linéaire en gamma)
#   S2 gamma=0.004    bio_ratio in [0.68, 0.75]
#   S3 K_crit=1.55e-4 bio_ratio in [0.59, 0.62]   (extinction plus précoce)
#   S4 K_crit=6.2e-4  bio_ratio in [0.64, 0.68]   (pas d'extinction : P_i(30j)<K_crit)
#   S5 sévère 1e-5    B1 in [0.52, 0.60], C1 in [0.45, 0.52], gain in [1.13, 1.18]
#   S6 modérée 1e-4   B1 in [0.68, 0.74], C1 in [0.62, 0.68], gain in [1.08, 1.11]
#   S7 drift <= 6e-8 partout ; A2-OK ; sigma_P(30j) monotone croissant en K_crit.
# =====================================================================
import os, json
import numpy as np
from fipy import Grid3D
import config as cfg
from build_masks import build_masks
from load_params_v10_5d import load
from runner_v10_5d import run_simulation

DURATION_DAYS, RECORD_STEP = 30, 20
BASE_SCEN = {'P_i0': 3.1e-5, 'W0': 0.3, 'M0': 0.1}
SEVERE = {'P_i0': 1.0e-5, 'W0': 0.3, 'M0': 0.1}
MILD   = {'P_i0': 1.0e-4, 'W0': 0.3, 'M0': 0.1}

RUNS = [
    ('gamma_x0.50',   dict(kind='gamma', val=0.001),    'B', BASE_SCEN),
    ('gamma_x2.00',   dict(kind='gamma', val=0.004),    'B', BASE_SCEN),
    ('Kcrit_x0.50',   dict(kind='kcrit', val=1.55e-4),  'B', BASE_SCEN),
    ('Kcrit_x2.00',   dict(kind='kcrit', val=6.2e-4),   'B', BASE_SCEN),
    ('Pi0_severe_B1', dict(kind='pi0',   val=1.0e-5),   'B', SEVERE),
    ('Pi0_severe_C1', dict(kind='pi0',   val=1.0e-5),   'C', SEVERE),
    ('Pi0_mild_B1',   dict(kind='pi0',   val=1.0e-4),   'B', MILD),
    ('Pi0_mild_C1',   dict(kind='pi0',   val=1.0e-4),   'C', MILD),
]

def main():
    P_base = load()
    mesh = Grid3D(nx=cfg.NX, ny=cfg.NY, nz=cfg.NZ,
                  dx=cfg.DX, dy=cfg.DY, dz=cfg.DZ)
    masks = build_masks(mesh, {k: P_base[k] for k in [
        'x_split', 'z_ceil', 'z_sol_continental',
        'z_plant_max_continental', 'z_sol_marsh', 'z_plant_max_marsh']})

    results = {}
    for name, spec, mode, scen in RUNS:
        P = dict(P_base); P['mode'] = mode
        if spec['kind'] == 'gamma':
            P['gamma'] = spec['val']
        elif spec['kind'] == 'kcrit':
            P['k_crit_P'] = spec['val']
        odir = f'sens3_30j/{name}'
        print(f"\n=== {name} : mode={mode} {spec['kind']}={spec['val']} ===")
        hist, summary = run_simulation(P, scen, mesh, masks,
                                       DURATION_DAYS=DURATION_DAYS,
                                       RECORD_STEP=RECORD_STEP,
                                       extensions=True, output_dir=odir)
        bio = np.array(hist['biomass'])
        results[name] = {
            'mode': mode, 'kind': spec['kind'], 'val': spec['val'],
            'P_i0': scen['P_i0'],
            'bio_t0': float(bio[0]), 'bio_t30j': float(bio[-1]),
            'bio_ratio': float(bio[-1] / bio[0]),
            'sigma_P_t0': float(hist['sigma_P'][0]),
            'sigma_P_t30j': float(hist['sigma_P'][-1]),
            'S_t30j': float(hist['S'][-1]),
            'CO2_t30j': float(hist['CO2'][-1]),
            'P_total_rel_drift': float(abs(summary['P_total_end'] - summary['P_total_start'])
                                        / max(abs(summary['P_total_start']), 1e-30)),
        }
        print(f"  bio_ratio={results[name]['bio_ratio']:.4f}  "
              f"sigma_P(30j)={results[name]['sigma_P_t30j']:.4f}")

    for sev in ['Pi0_severe', 'Pi0_mild']:
        rB = results[f'{sev}_B1']; rC = results[f'{sev}_C1']
        print(f"{sev}: gain B1/C1 = {rB['bio_ratio']/rC['bio_ratio']:.4f}")

    os.makedirs('sens3_30j', exist_ok=True)
    with open('sens3_30j/sens3_summary.json', 'w') as f:
        json.dump(results, f, indent=2)

if __name__ == '__main__':
    main()
