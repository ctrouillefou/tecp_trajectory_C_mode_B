#!/usr/bin/env python3
# =====================================================================
# run_cf_C1B1_30j.py — Etape 1 : re-run C1/B1 (logging masque) +
# contrefactuel sigma_cf. ~20 h (2 x 30 j a 17^3).
#
# Prédictions écrites (règle DS9) :
#   P1 : C1 bit-identique à l'archive (max_rel = 0.0) ; B1 max_rel <= 1e-7
#        (le fix du dénominateur change sigma_P(n=6) de ~1.1e-9 relatif).
#   P2 : sigma_cf(30j) in [0.05, 0.12] ; sigma_P(B1,30j) = 0.1069.
#   P3 : |t_cf(0.5) - t_B1(0.5)| < 4 j -> extinction dominée par le recyclage.
# =====================================================================
import os, json, argparse
import numpy as np
import pandas as pd
from fipy import Grid3D
import config as cfg
from build_masks import build_masks
from load_params_v10_5d import load
from runner_v10_5d import run_simulation

DURATION_DAYS, RECORD_STEP = 30, 20
SCEN = {'P_i0': 3.1e-5, 'W0': 0.3, 'M0': 0.1}
K_CRIT, N = 3.1e-4, 6

def hill(p):
    return 1.0 / (1.0 + (np.asarray(p) / K_CRIT) ** N)

def t_cross(t_h, sig, thr):
    d = sig - thr
    s = np.sign(d)
    idx = np.where(np.diff(s) != 0)[0]
    if not len(idx):
        return np.nan
    i = int(idx[0])
    return float(t_h[i] + (thr - d[i]) * (t_h[i+1] - t_h[i]) / (d[i+1] - d[i]))

def bitcheck(name, path_new, path_arch):
    new = pd.read_csv(path_new)
    arch = pd.read_csv(path_arch)
    res = {}
    for c in ['biomass', 'CO2', 'P_i', 'sigma_P']:
        if c in new and c in arch:
            n = min(len(new), len(arch))
            res[c] = float(np.max(np.abs(new[c].values[:n] - arch[c].values[:n]))
                           / max(np.max(np.abs(arch[c].values)), 1e-30))
    return res

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--archive', default='plan_2x2_30j')
    a = ap.parse_args()
    P_base = load()
    mesh = Grid3D(nx=cfg.NX, ny=cfg.NY, nz=cfg.NZ,
                  dx=cfg.DX, dy=cfg.DY, dz=cfg.DZ)
    masks = build_masks(mesh, {k: P_base[k] for k in [
        'x_split', 'z_ceil', 'z_sol_continental',
        'z_plant_max_continental', 'z_sol_marsh', 'z_plant_max_marsh']})

    out = {}
    for mode in ['C', 'B']:
        P = dict(P_base); P['mode'] = mode
        odir = f'cf_C1B1_30j/{mode}1'
        print(f"\n=== {mode}1 re-run (logging masque) ===")
        hist, summary = run_simulation(P, SCEN, mesh, masks,
                                       DURATION_DAYS=DURATION_DAYS,
                                       RECORD_STEP=RECORD_STEP,
                                       extensions=True, output_dir=odir)
        out[mode] = dict(summary=summary, csv=f'{odir}/timeseries.csv',
                         bio_ratio=float(hist['biomass'][-1] / hist['biomass'][0]))

    # --- bit-identité vs archives ---
    print("\n--- Bit-identity vs archive ---")
    for mode, ref in [('C', 'C1'), ('B', 'B1')]:
        try:
            res = bitcheck(ref, out[mode]['csv'],
                           f"{a.archive}/{ref}/timeseries.csv")
            print(f"{ref}: " + ", ".join(f"{k}={v:.3e}" for k, v in res.items()))
            out[mode]['bitcheck'] = res
        except FileNotFoundError as e:
            print(f"{ref}: archive introuvable ({e})")

    # --- contrefactuel sigma_cf(C1) vs sigma_P(B1) ---
    c1 = pd.read_csv(out['C']['csv'])
    b1 = pd.read_csv(out['B']['csv'])
    t_h = np.asarray(c1['time_h'])
    sig_cf = hill(c1['P_i_mask'])
    sig_b1 = np.asarray(b1['sigma_P'])
    t05_cf = t_cross(t_h, sig_cf, 0.5)
    t05_b1 = t_cross(t_h, sig_b1, 0.5)
    print(f"\n--- Contrefactuel sigma_P ---")
    print(f"sigma_cf(0)  = {sig_cf[0]:.6f}   sigma_B1(0)  = {sig_b1[0]:.6f}")
    print(f"sigma_cf(30j)= {sig_cf[-1]:.4f}   sigma_B1(30j)= {sig_b1[-1]:.4f}")
    print(f"t(sigma=0.5) cf = {t05_cf:.1f} h   B1 = {t05_b1:.1f} h   "
          f"delta = {abs(t05_cf - t05_b1) / 24.0:.2f} j")

    res = dict(bio_ratio=out,
               sigma_cf_t0=float(sig_cf[0]), sigma_cf_t30=float(sig_cf[-1]),
               sigma_b1_t0=float(sig_b1[0]), sigma_b1_t30=float(sig_b1[-1]),
               t05_cf_h=t05_cf, t05_b1_h=t05_b1)
    with open('cf_C1B1_30j/cf_summary.json', 'w') as f:
        json.dump(res, f, indent=2, default=float)

if __name__ == '__main__':
    main()
